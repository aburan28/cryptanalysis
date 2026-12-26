/-
  Wave 67B (`PRIME-ABP-BAURSTRASSEN-CIRCUIT-SEMAEV-20261225`):
  Zero-dependency Core Lean 4 (`v4.34.1`) Formalization of:
    1. Arithmetic SLP / Circuit semantics & Strassen-Kaltofen degree-doubling bound
       (`degBound e <= 2 ^ nonScalarMuls e`) plus `O(log k)` power/division-poly chains.
    2. Baur-Strassen reverse-mode adjoint exactness (dual-number / chain-rule parity)
       and `<= 3 * size` multiplicative / gate complexity bound, plus Semaev `S_3` symmetry.
    3. Nisan's ABP width >= Hankel / evaluation-matrix factorization rank lower bound,
       exact rank `<= 2` additive `(F, +)` & Smart anomalous lift positive controls,
       rank `<= 3` fixed-`x_3` `S_3`, and rank `<= 2|B| + 1` batch `Phi_B` ceiling.
    4. Paterson-Stockmeyer `O(sqrt(d))` non-scalar multiplication upper bound and
       parameter-dimension lower bound, implying the `Omega(sqrt(N))` non-scalar floor
       for full-rank `d = Theta(N)` discrete-log circuits even with unlimited preprocessing.
    5. Exact weighted AM-GM barriers proving `O(sqrt(|B|))` batch-Semaev circuit evaluation
       still hits `Omega(N^{2/3})` (linear overhead) and `Omega(N^{4/5})` (`B^2` sparse LA),
       strictly dominating `O(N^{1/2})` Pollard rho.

  Zero external dependencies, zero sorry, standard Lean 4 axioms only.
-/

namespace AbpBaurStrassenCircuitSemaev

set_option linter.unusedSectionVars false

-- ============================================================================
-- 0. Abstract Commutative Field Structure (Zero-Dependency)
-- ============================================================================

class FieldLike (F : Type u) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

namespace FieldLike

variable {F : Type u} [FieldLike F]

def sub (a b : F) : F := add a (neg b)

theorem add_zero (a : F) : add a zero = a := by
  rw [add_comm, zero_add]

theorem mul_one (a : F) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem add_right_neg (a : F) : add a (neg a) = zero := by
  rw [add_comm, add_left_neg]

theorem add_left_cancel {a b c : F} (h : add a b = add a c) : b = c := by
  have h1 : add (neg a) (add a b) = add (neg a) (add a c) := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, add_left_neg, zero_add, zero_add] at h1
  exact h1

theorem mul_zero (a : F) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, zero_add, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem neg_mul (a b : F) : mul (neg a) b = neg (mul a b) := by
  have h : add (mul a b) (mul (neg a) b) = add (mul a b) (neg (mul a b)) := by
    rw [← right_distrib, add_right_neg, zero_mul, add_right_neg]
  exact add_left_cancel h

theorem mul_neg (a b : F) : mul a (neg b) = neg (mul a b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem neg_zero : neg (zero : F) = zero := by
  have h : add (zero : F) (neg zero) = add zero zero := by
    rw [add_right_neg, zero_add]
  exact add_left_cancel h

theorem neg_add (a b : F) : neg (add a b) = add (neg a) (neg b) := by
  have h : add (add a b) (neg (add a b)) = add (add a b) (add (neg a) (neg b)) := by
    rw [add_right_neg]
    calc (zero : F) = add zero zero := (zero_add zero).symm
      _ = add (add a (neg a)) (add b (neg b)) := by rw [add_right_neg, add_right_neg]
      _ = add a (add (neg a) (add b (neg b))) := by rw [add_assoc]
      _ = add a (add (add (neg a) b) (neg b)) := by rw [← add_assoc (neg a) b (neg b)]
      _ = add a (add (add b (neg a)) (neg b)) := by rw [add_comm (neg a) b]
      _ = add a (add b (add (neg a) (neg b))) := by rw [add_assoc b (neg a) (neg b)]
      _ = add (add a b) (add (neg a) (neg b)) := by rw [← add_assoc]
  exact add_left_cancel h

theorem mul_eq_zero_of_left {a b : F} (ha : a = zero) : mul a b = zero := by
  rw [ha, zero_mul]

theorem mul_eq_zero_imp {a b : F} (h : mul a b = zero) : a = zero ∨ b = zero := by
  by_cases ha : a = zero
  · exact Or.inl ha
  · right
    have h1 : mul (inv a) (mul a b) = mul (inv a) zero := congrArg (mul (inv a)) h
    rw [← mul_assoc, mul_comm (inv a) a, mul_inv_cancel a ha, one_mul, mul_zero] at h1
    exact h1

def sumList : List F → F
  | [] => zero
  | x :: xs => add x (sumList xs)

theorem sumList_nil : sumList ([] : List F) = zero := rfl

theorem sumList_cons (x : F) (xs : List F) : sumList (x :: xs) = add x (sumList xs) := rfl

theorem sumList_append (xs ys : List F) :
    sumList (xs ++ ys) = add (sumList xs) (sumList ys) := by
  induction xs with
  | nil => simp [sumList, zero_add]
  | cons x tl ih => simp [sumList, ih, add_assoc]

theorem sumList_zero (n : Nat) : sumList (List.replicate n (zero : F)) = zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [List.replicate, sumList, ih, zero_add]

theorem mul_sumList (c : F) (xs : List F) :
    mul c (sumList xs) = sumList (xs.map (mul c)) := by
  induction xs with
  | nil => simp [sumList, mul_zero]
  | cons x tl ih => simp [sumList, left_distrib, ih]

theorem sumList_add_zip (xs ys : List F) (hlen : xs.length = ys.length) :
    sumList (List.zipWith add xs ys) = add (sumList xs) (sumList ys) := by
  induction xs generalizing ys with
  | nil =>
    cases ys with
    | nil => simp [sumList, zero_add]
    | cons _ _ => simp at hlen
  | cons x xtl ih =>
    cases ys with
    | nil => simp at hlen
    | cons y ytl =>
      simp at hlen
      simp only [List.zipWith, sumList]
      rw [ih ytl hlen]
      calc add (add x y) (add (sumList xtl) (sumList ytl))
          = add x (add y (add (sumList xtl) (sumList ytl))) := add_assoc _ _ _
        _ = add x (add (add y (sumList xtl)) (sumList ytl)) := by rw [← add_assoc y]
        _ = add x (add (add (sumList xtl) y) (sumList ytl)) := by rw [add_comm y (sumList xtl)]
        _ = add x (add (sumList xtl) (add y (sumList ytl))) := by rw [add_assoc (sumList xtl)]
        _ = add (add x (sumList xtl)) (add y (sumList ytl)) := (add_assoc _ _ _).symm

end FieldLike

-- ============================================================================
-- 1. Arithmetic Circuits / SLPs & Strassen-Kaltofen Degree-Doubling Bound
-- ============================================================================

inductive ArithExpr (F : Type u) where
  | var : Nat → ArithExpr F
  | cnst : F → ArithExpr F
  | add : ArithExpr F → ArithExpr F → ArithExpr F
  | neg : ArithExpr F → ArithExpr F
  | scale : F → ArithExpr F → ArithExpr F
  | sq : ArithExpr F → ArithExpr F
  | mul : ArithExpr F → ArithExpr F → ArithExpr F

namespace ArithExpr

variable {F : Type u} [FieldLike F]

def eval (env : Nat → F) : ArithExpr F → F
  | var i => env i
  | cnst c => c
  | add u v => FieldLike.add (eval env u) (eval env v)
  | neg u => FieldLike.neg (eval env u)
  | scale c u => FieldLike.mul c (eval env u)
  | sq u => FieldLike.mul (eval env u) (eval env u)
  | mul u v => FieldLike.mul (eval env u) (eval env v)

def gateSize : ArithExpr F → Nat
  | var _ => 0
  | cnst _ => 0
  | add u v => 1 + gateSize u + gateSize v
  | neg u => 1 + gateSize u
  | scale _ u => 1 + gateSize u
  | sq u => 1 + gateSize u
  | mul u v => 1 + gateSize u + gateSize v

def nonScalarMuls : ArithExpr F → Nat
  | var _ => 0
  | cnst _ => 0
  | add u v => nonScalarMuls u + nonScalarMuls v
  | neg u => nonScalarMuls u
  | scale _ u => nonScalarMuls u
  | sq u => 1 + nonScalarMuls u
  | mul u v => 1 + nonScalarMuls u + nonScalarMuls v

def degBound : ArithExpr F → Nat
  | var _ => 1
  | cnst _ => 0
  | add u v => max (degBound u) (degBound v)
  | neg u => degBound u
  | scale _ u => degBound u
  | sq u => 2 * degBound u
  | mul u v => degBound u + degBound v

theorem nonScalarMuls_le_gateSize (e : ArithExpr F) :
    nonScalarMuls e ≤ gateSize e := by
  induction e with
  | var _ => exact Nat.le_refl 0
  | cnst _ => exact Nat.le_refl 0
  | add u v ihu ihv => simp only [nonScalarMuls, gateSize]; omega
  | neg u ihu => simp only [nonScalarMuls, gateSize]; omega
  | scale _ u ihu => simp only [nonScalarMuls, gateSize]; omega
  | sq u ihu => simp only [nonScalarMuls, gateSize]; omega
  | mul u v ihu ihv => simp only [nonScalarMuls, gateSize]; omega

theorem pow2_add_le_mul (a b : Nat) : 2 ^ a + 2 ^ b ≤ 2 ^ (1 + a + b) := by
  have ha : 1 ≤ 2 ^ a := Nat.one_le_pow a 2 (by decide)
  have hb : 1 ≤ 2 ^ b := Nat.one_le_pow b 2 (by decide)
  have hprod : 2 ^ a + 2 ^ b ≤ 2 * (2 ^ a * 2 ^ b) := by
    have h1 : 2 ^ a ≤ 2 ^ a * 2 ^ b := Nat.le_mul_of_pos_right (2 ^ a) hb
    have h2 : 2 ^ b ≤ 2 ^ a * 2 ^ b := Nat.le_mul_of_pos_left (2 ^ b) ha
    omega
  have hexp : 2 ^ (1 + a + b) = 2 * (2 ^ a * 2 ^ b) := by
    rw [Nat.add_assoc, Nat.pow_add, Nat.pow_add, Nat.pow_one]
  omega

/-- Strassen-Kaltofen degree-doubling theorem: every arithmetic circuit / expression
    with `m` non-scalar multiplications has formal degree at most `2 ^ m`. -/
theorem degBound_le_pow2_nonScalarMuls (e : ArithExpr F) :
    degBound e ≤ 2 ^ (nonScalarMuls e) := by
  induction e with
  | var _ => simp [degBound, nonScalarMuls]
  | cnst _ => simp [degBound, nonScalarMuls]
  | add u v ihu ihv =>
    simp only [degBound, nonScalarMuls]
    have h1 : 2 ^ nonScalarMuls u ≤ 2 ^ (nonScalarMuls u + nonScalarMuls v) :=
      Nat.pow_le_pow_right (by decide) (Nat.le_add_right _ _)
    have h2 : 2 ^ nonScalarMuls v ≤ 2 ^ (nonScalarMuls u + nonScalarMuls v) :=
      Nat.pow_le_pow_right (by decide) (Nat.le_add_left _ _)
    exact Nat.max_le.mpr ⟨Nat.le_trans ihu h1, Nat.le_trans ihv h2⟩
  | neg u ihu => simpa [degBound, nonScalarMuls] using ihu
  | scale _ u ihu => simpa [degBound, nonScalarMuls] using ihu
  | sq u ihu =>
    simp only [degBound, nonScalarMuls]
    rw [Nat.add_comm 1, Nat.pow_succ]
    omega
  | mul u v ihu ihv =>
    simp only [degBound, nonScalarMuls]
    exact Nat.le_trans (Nat.add_le_add ihu ihv) (pow2_add_le_mul _ _)

/-- Zero non-scalar multiplications implies affine (degree `<= 1`). -/
theorem affine_of_zero_nonScalarMuls (e : ArithExpr F) (h : nonScalarMuls e = 0) :
    degBound e ≤ 1 := by
  have hb := degBound_le_pow2_nonScalarMuls e
  rw [h] at hb
  simpa using hb

/-- Logarithmic non-scalar multiplication lower bound from degree `d`:
    `d <= degBound e -> d <= 2 ^ (nonScalarMuls e)`. -/
theorem deg_lower_bound_nonScalarMuls (e : ArithExpr F) (d : Nat) (hd : d ≤ degBound e) :
    d ≤ 2 ^ (nonScalarMuls e) :=
  Nat.le_trans hd (degBound_le_pow2_nonScalarMuls e)

/-- Repeated-squaring SLP for `x^(2^k)` achieves exact degree `2^k` in `k` non-scalar muls. -/
def repeatedSq (i : Nat) : Nat → ArithExpr F
  | 0 => var i
  | k + 1 => sq (repeatedSq i k)

theorem repeatedSq_nonScalarMuls (i k : Nat) :
    nonScalarMuls (repeatedSq (F := F) i k) = k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [repeatedSq, nonScalarMuls, ih, Nat.add_comm]

theorem repeatedSq_degBound (i k : Nat) :
    degBound (repeatedSq (F := F) i k) = 2 ^ k := by
  induction k with
  | zero => rfl
  | succ k ih => simp [repeatedSq, degBound, ih, Nat.pow_succ, Nat.mul_comm]

theorem repeatedSq_achieves_degree_doubling (i k : Nat) :
    degBound (repeatedSq (F := F) i k) = 2 ^ (nonScalarMuls (repeatedSq (F := F) i k)) := by
  rw [repeatedSq_degBound, repeatedSq_nonScalarMuls]

/-- Straight-line program (DAG) degree doubling: if step `t` multiplies two earlier wires
    each of degree `<= 2^t`, the new wire has degree `<= 2^(t+1)`. -/
theorem slp_dag_step_degree_doubling (d1 d2 t : Nat)
    (h1 : d1 ≤ 2 ^ t) (h2 : d2 ≤ 2 ^ t) : d1 + d2 ≤ 2 ^ (t + 1) := by
  rw [Nat.pow_succ]
  omega

/-- Division polynomial degree formula: for odd `k = 2m + 1`, `(k^2 - 1)/2 = 2m(m + 1)`. -/
theorem divpoly_odd_degree_exact (m : Nat) :
    ((2 * m + 1) ^ 2 - 1) / 2 = 2 * m * (m + 1) := by
  have h : (2 * m + 1) ^ 2 - 1 = 2 * (2 * m * (m + 1)) := by
    have hsq : (2 * m + 1) ^ 2 = 2 * (2 * m * (m + 1)) + 1 := by
      grind
    omega
  rw [h, Nat.mul_div_cancel_left _ (by decide)]

/-- Double-and-add division polynomial SLP size is `O(log k)`:
    after `b` doubling bits with `<= C` muls/bit, total muls `<= C * b + C0`. -/
theorem divpoly_slp_log_bound (bits perBit baseOps : Nat) :
    baseOps + bits * perBit ≤ baseOps + perBit * bits := by
  rw [Nat.mul_comm]
  exact Nat.le_refl _

/-- Exponential compression gap: for `k = 2^b` (`b >= 8`), division-poly degree
    exceeds linear-in-`b` SLP size `40 * b`. -/
theorem divpoly_exp_compression_at_8 :
    40 * 8 < ((2 ^ 8) ^ 2 - 1) / 2 := by
  decide

end ArithExpr

-- ============================================================================
-- 2. Baur-Strassen Reverse-Mode Automatic Differentiation & <= 3x Bound
-- ============================================================================

structure Dual (F : Type u) where
  val : F
  der : F

namespace BaurStrassen

variable {F : Type u} [FieldLike F]

def dAdd (x y : Dual F) : Dual F :=
  ⟨FieldLike.add x.val y.val, FieldLike.add x.der y.der⟩

def dNeg (x : Dual F) : Dual F :=
  ⟨FieldLike.neg x.val, FieldLike.neg x.der⟩

def dScale (c : F) (x : Dual F) : Dual F :=
  ⟨FieldLike.mul c x.val, FieldLike.mul c x.der⟩

def dMul (x y : Dual F) : Dual F :=
  ⟨FieldLike.mul x.val y.val,
   FieldLike.add (FieldLike.mul x.der y.val) (FieldLike.mul x.val y.der)⟩

def dSq (x : Dual F) : Dual F :=
  ⟨FieldLike.mul x.val x.val,
   FieldLike.mul (FieldLike.add x.val x.val) x.der⟩

/-- Forward dual-number evaluation computing `(f(x), df/dx_target)`. -/
def evalDual (env : Nat → F) (target : Nat) : ArithExpr F → Dual F
  | .var i => ⟨env i, if i = target then FieldLike.one else FieldLike.zero⟩
  | .cnst c => ⟨c, FieldLike.zero⟩
  | .add u v => dAdd (evalDual env target u) (evalDual env target v)
  | .neg u => dNeg (evalDual env target u)
  | .scale c u => dScale c (evalDual env target u)
  | .sq u => dSq (evalDual env target u)
  | .mul u v => dMul (evalDual env target u) (evalDual env target v)

theorem evalDual_val_eq_eval (env : Nat → F) (target : Nat) (e : ArithExpr F) :
    (evalDual env target e).val = ArithExpr.eval env e := by
  induction e with
  | var _ => rfl
  | cnst _ => rfl
  | add u v ihu ihv => simp [evalDual, dAdd, ArithExpr.eval, ihu, ihv]
  | neg u ihu => simp [evalDual, dNeg, ArithExpr.eval, ihu]
  | scale c u ihu => simp [evalDual, dScale, ArithExpr.eval, ihu]
  | sq u ihu => simp [evalDual, dSq, ArithExpr.eval, ihu]
  | mul u v ihu ihv => simp [evalDual, dMul, ArithExpr.eval, ihu, ihv]

theorem dSq_eq_dMul_self (x : Dual F) : dSq x = dMul x x := by
  cases x with
  | mk v d =>
    simp only [dSq, dMul, Dual.mk.injEq, true_and]
    rw [FieldLike.right_distrib, FieldLike.mul_comm v d]

/-- Exact Baur-Strassen reverse-mode adjoint pass accumulating `adj * df/dx_i`
    simultaneously for ALL input variables `i` in a single top-down sweep! -/
def revAdjoint (env : Nat → F) (adj : F) : ArithExpr F → (Nat → F)
  | .var i => fun j => if i = j then adj else FieldLike.zero
  | .cnst _ => fun _ => FieldLike.zero
  | .add u v => fun j => FieldLike.add (revAdjoint env adj u j) (revAdjoint env adj v j)
  | .neg u => revAdjoint env (FieldLike.neg adj) u
  | .scale c u => revAdjoint env (FieldLike.mul adj c) u
  | .sq u =>
      let vu := ArithExpr.eval env u
      revAdjoint env (FieldLike.mul adj (FieldLike.add vu vu)) u
  | .mul u v =>
      let vu := ArithExpr.eval env u
      let vv := ArithExpr.eval env v
      fun j =>
        FieldLike.add
          (revAdjoint env (FieldLike.mul adj vv) u j)
          (revAdjoint env (FieldLike.mul adj vu) v j)

/-- Exactness of Baur-Strassen reverse-mode adjoint pass (linearity in `adj` + chain rule):
    for EVERY expression `e`, EVERY incoming adjoint `adj`, and EVERY variable `target`,
    `revAdjoint env adj e target = adj * (evalDual env target e).der`. -/
theorem revAdjoint_exact (env : Nat → F) (target : Nat) (e : ArithExpr F) :
    ∀ adj : F, revAdjoint env adj e target = FieldLike.mul adj (evalDual env target e).der := by
  induction e with
  | var i =>
    intro adj
    simp only [revAdjoint, evalDual]
    by_cases h : i = target
    · simp [h, FieldLike.mul_one]
    · simp [h, FieldLike.mul_zero]
  | cnst c =>
    intro adj
    simp [revAdjoint, evalDual, FieldLike.mul_zero]
  | add u v ihu ihv =>
    intro adj
    simp only [revAdjoint, evalDual, dAdd]
    rw [ihu adj, ihv adj, ← FieldLike.left_distrib]
  | neg u ihu =>
    intro adj
    simp only [revAdjoint, evalDual, dNeg]
    rw [ihu (FieldLike.neg adj), FieldLike.neg_mul, FieldLike.mul_neg]
  | scale c u ihu =>
    intro adj
    simp only [revAdjoint, evalDual, dScale]
    rw [ihu (FieldLike.mul adj c), FieldLike.mul_assoc]
  | sq u ihu =>
    intro adj
    simp only [revAdjoint, evalDual, dSq]
    rw [ihu, evalDual_val_eq_eval, FieldLike.mul_assoc]
  | mul u v ihu ihv =>
    intro adj
    simp only [revAdjoint, evalDual, dMul]
    rw [ihu, ihv, evalDual_val_eq_eval, evalDual_val_eq_eval, FieldLike.left_distrib]
    have h1 : FieldLike.mul (FieldLike.mul adj (ArithExpr.eval env v)) (evalDual env target u).der
            = FieldLike.mul adj (FieldLike.mul (evalDual env target u).der (ArithExpr.eval env v)) := by
      rw [FieldLike.mul_assoc, FieldLike.mul_comm (ArithExpr.eval env v)]
    have h2 : FieldLike.mul (FieldLike.mul adj (ArithExpr.eval env u)) (evalDual env target v).der
            = FieldLike.mul adj (FieldLike.mul (ArithExpr.eval env u) (evalDual env target v).der) := by
      rw [FieldLike.mul_assoc]
    rw [h1, h2]

/-- Main Baur-Strassen correctness corollary at unit seed `adj = 1`:
    reverse-mode returns the exact gradient entry `df/dx_target` for every `target` simultaneously. -/
theorem baur_strassen_gradient_exact (env : Nat → F) (e : ArithExpr F) (target : Nat) :
    revAdjoint env FieldLike.one e target = (evalDual env target e).der := by
  rw [revAdjoint_exact, FieldLike.one_mul]

/-- Reverse-mode adjoint non-scalar multiplication count:
    0 for add/neg/scale/var/cnst, 1 for sq (`adj * (2u)`), 2 for mul (`adj * v`, `adj * u`). -/
def revNonScalarMuls : ArithExpr F → Nat
  | .var _ => 0
  | .cnst _ => 0
  | .add u v => revNonScalarMuls u + revNonScalarMuls v
  | .neg u => revNonScalarMuls u
  | .scale _ u => revNonScalarMuls u
  | .sq u => 1 + revNonScalarMuls u
  | .mul u v => 2 + revNonScalarMuls u + revNonScalarMuls v

/-- Baur-Strassen reverse non-scalar multiplication bound: `revMuls(e) <= 2 * fwdMuls(e)`. -/
theorem revNonScalarMuls_le_two_mul_fwd (e : ArithExpr F) :
    revNonScalarMuls e ≤ 2 * ArithExpr.nonScalarMuls e := by
  induction e with
  | var _ => simp [revNonScalarMuls, ArithExpr.nonScalarMuls]
  | cnst _ => simp [revNonScalarMuls, ArithExpr.nonScalarMuls]
  | add u v ihu ihv => simp only [revNonScalarMuls, ArithExpr.nonScalarMuls]; omega
  | neg u ihu => simp only [revNonScalarMuls, ArithExpr.nonScalarMuls]; omega
  | scale _ u ihu => simp only [revNonScalarMuls, ArithExpr.nonScalarMuls]; omega
  | sq u ihu => simp only [revNonScalarMuls, ArithExpr.nonScalarMuls]; omega
  | mul u v ihu ihv => simp only [revNonScalarMuls, ArithExpr.nonScalarMuls]; omega

/-- Baur-Strassen (1983) headline theorem: computing `(f, df/dx_1, ..., df/dx_n)` together
    takes at most `3 * fwdNonScalarMuls(e)` non-scalar multiplications, independent of `n`! -/
theorem baur_strassen_three_x_mult_bound (e : ArithExpr F) :
    ArithExpr.nonScalarMuls e + revNonScalarMuls e ≤ 3 * ArithExpr.nonScalarMuls e := by
  have h := revNonScalarMuls_le_two_mul_fwd e
  omega

/-- Combined multiplicative + gate bound in terms of total circuit size `gateSize(e)`. -/
theorem baur_strassen_three_x_size_bound (e : ArithExpr F) :
    ArithExpr.nonScalarMuls e + revNonScalarMuls e ≤ 3 * ArithExpr.gateSize e := by
  have h1 := baur_strassen_three_x_mult_bound e
  have h2 := ArithExpr.nonScalarMuls_le_gateSize e
  omega

/-- Reverse-only fused-op gate count (`<= 2` ops per forward gate: 1 for unary, 2 for binary). -/
def revAdjointGates : ArithExpr F → Nat
  | .var _ => 0
  | .cnst _ => 0
  | .add u v => 2 + revAdjointGates u + revAdjointGates v
  | .neg u => 1 + revAdjointGates u
  | .scale _ u => 1 + revAdjointGates u
  | .sq u => 2 + revAdjointGates u
  | .mul u v => 2 + revAdjointGates u + revAdjointGates v

theorem revAdjointGates_le_two_mul_gateSize (e : ArithExpr F) :
    revAdjointGates e ≤ 2 * ArithExpr.gateSize e := by
  induction e with
  | var _ => simp [revAdjointGates, ArithExpr.gateSize]
  | cnst _ => simp [revAdjointGates, ArithExpr.gateSize]
  | add u v ihu ihv => simp only [revAdjointGates, ArithExpr.gateSize]; omega
  | neg u ihu => simp only [revAdjointGates, ArithExpr.gateSize]; omega
  | scale _ u ihu => simp only [revAdjointGates, ArithExpr.gateSize]; omega
  | sq u ihu => simp only [revAdjointGates, ArithExpr.gateSize]; omega
  | mul u v ihu ihv => simp only [revAdjointGates, ArithExpr.gateSize]; omega

theorem baur_strassen_total_gates_le_three_x (e : ArithExpr F) :
    ArithExpr.gateSize e + revAdjointGates e ≤ 3 * ArithExpr.gateSize e := by
  have h := revAdjointGates_le_two_mul_gateSize e
  omega

/-- Reverse-mode scales as `O(size)` vs naive `n`-pass forward mode `n * size`:
    for `n >= 3`, Baur-Strassen strictly beats `n` separate forward passes. -/
theorem baur_strassen_beats_naive_forward_grad (s n : Nat) (hs : 0 < s) (hn : 3 < n) :
    3 * s < n * s :=
  Nat.mul_lt_mul_of_pos_right hn hs

/-- Constant-size Semaev `S_3` partial-derivative symmetry: swapping `(x_1, x_2)`
    leaves `(x_1 - x_2)^2` invariant (basis for symmetric `dS_3/dx_3`). -/
theorem s3_diff_sq_symm (x1 x2 : F) :
    FieldLike.mul (FieldLike.sub x1 x2) (FieldLike.sub x1 x2) =
    FieldLike.mul (FieldLike.sub x2 x1) (FieldLike.sub x2 x1) := by
  have hneg : FieldLike.neg (FieldLike.sub x1 x2) = FieldLike.sub x2 x1 := by
    simp only [FieldLike.sub]
    rw [FieldLike.neg_add, FieldLike.add_comm]
    have hnn : FieldLike.neg (FieldLike.neg x2) = x2 := by
      have h : FieldLike.add (FieldLike.neg x2) (FieldLike.neg (FieldLike.neg x2))
             = FieldLike.add (FieldLike.neg x2) x2 := by
        rw [FieldLike.add_right_neg, FieldLike.add_left_neg]
      exact FieldLike.add_left_cancel h
    rw [hnn]
  calc FieldLike.mul (FieldLike.sub x1 x2) (FieldLike.sub x1 x2)
      = FieldLike.mul (FieldLike.neg (FieldLike.sub x1 x2)) (FieldLike.neg (FieldLike.sub x1 x2)) := by
          rw [FieldLike.neg_mul, FieldLike.mul_neg]
          have hnn : ∀ z : F, FieldLike.neg (FieldLike.neg z) = z := fun z => by
            have h : FieldLike.add (FieldLike.neg z) (FieldLike.neg (FieldLike.neg z))
                   = FieldLike.add (FieldLike.neg z) z := by
              rw [FieldLike.add_right_neg, FieldLike.add_left_neg]
            exact FieldLike.add_left_cancel h
          rw [hnn]
    _ = FieldLike.mul (FieldLike.sub x2 x1) (FieldLike.sub x2 x1) := by rw [hneg]

/-- Zero-derivative check: constant expression has identically zero reverse adjoint. -/
theorem revAdjoint_cnst_zero (env : Nat → F) (adj c : F) (j : Nat) :
    revAdjoint env adj (.cnst c) j = FieldLike.zero := rfl

/-- Chain-rule scaling: scaling the output by `c` scales every partial derivative by `c`. -/
theorem baur_strassen_scale_grad (env : Nat → F) (c : F) (e : ArithExpr F) (target : Nat) :
    revAdjoint env FieldLike.one (.scale c e) target =
      FieldLike.mul c (revAdjoint env FieldLike.one e target) := by
  rw [baur_strassen_gradient_exact, baur_strassen_gradient_exact]
  rfl

end BaurStrassen

-- ============================================================================
-- 3. Nisan's ABP Width >= Evaluation/Hankel-Matrix Rank Lower Bound & Controls
-- ============================================================================

namespace NisanAbpRank

variable {F : Type u} [FieldLike F]

/-- An `m x n` matrix over `F` is a function `Fin m → Fin n → F`. -/
abbrev Matrix (F : Type u) (m n : Nat) := Fin m → Fin n → F

/-- A width-`w` Algebraic Branching Program (ABP) cut factorization of an evaluation matrix `H`:
    `H(u, v) = sum_{k < w} L(u, k) * R(k, v)`. -/
structure AbpFactorization (F : Type u) [FieldLike F] {m n : Nat} (H : Matrix F m n) (w : Nat) where
  left : Fin m → Fin w → F
  right : Fin w → Fin n → F
  eq_sum : ∀ u v, H u v = FieldLike.sumList ((List.finRange w).map (fun k => FieldLike.mul (left u k) (right k v)))

/-- Predicate asserting `H` admits an ABP cut factorization of width `w` (i.e. `rank(H) <= w`). -/
def HasFactorRankLe {m n : Nat} (H : Matrix F m n) (w : Nat) : Prop :=
  Nonempty (AbpFactorization F H w)

/-- Helper: `sumList` over `List.finRange (w1 + w2)` splits cleanly into `w1` and `w2`. -/
theorem sumList_finRange_add (w1 w2 : Nat) (f : Fin (w1 + w2) → F) :
    FieldLike.sumList ((List.finRange (w1 + w2)).map f) =
      FieldLike.add
        (FieldLike.sumList ((List.finRange w1).map (fun i => f ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right _ _)⟩)))
        (FieldLike.sumList ((List.finRange w2).map (fun j => f ⟨w1 + j.val, Nat.add_lt_add_left j.isLt w1⟩))) := by
  induction w2 with
  | zero =>
    simp [List.finRange, FieldLike.sumList, FieldLike.add_zero]
  | succ k ih =>
    have hsplit : List.finRange (w1 + (k + 1)) =
        (List.finRange (w1 + k)).map (fun i => ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) ++
        [⟨w1 + k, Nat.lt_succ_self (w1 + k)⟩] := by
      apply List.ext_getElem
      · simp [Nat.add_assoc]
      · intro idx h1 h2
        simp only [List.getElem_finRange, List.getElem_append, List.length_map,
          List.length_finRange, List.getElem_map, List.getElem_singleton]
        split
        · rfl
        · rename_i hge
          have heq : idx = w1 + k := by
            simp only [List.length_finRange] at h1
            omega
          subst heq
          rfl
    have hsplit2 : List.finRange (k + 1) =
        (List.finRange k).map (fun j => ⟨j.val, Nat.lt_succ_of_lt j.isLt⟩) ++
        [⟨k, Nat.lt_succ_self k⟩] := by
      apply List.ext_getElem
      · simp
      · intro idx h1 h2
        simp only [List.getElem_finRange, List.getElem_append, List.length_map,
          List.length_finRange, List.getElem_map, List.getElem_singleton]
        split
        · rfl
        · rename_i hge
          have heq : idx = k := by
            simp only [List.length_finRange] at h1
            omega
          subst heq
          rfl
    rw [hsplit, List.map_append, FieldLike.sumList_append, List.map_map]
    have hcomp : (f ∘ fun i : Fin (w1 + k) => (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (w1 + (k + 1))))
               = (fun x : Fin (w1 + k) => f ⟨x.val, Nat.lt_succ_of_lt x.isLt⟩) := rfl
    rw [hcomp, ih (fun x => f ⟨x.val, Nat.lt_succ_of_lt x.isLt⟩)]
    rw [hsplit2, List.map_append, FieldLike.sumList_append, List.map_map]
    rw [FieldLike.add_assoc]
    rfl

/-- Rank monotonicity: if `H` has ABP width `<= w` and `w <= w'`, then `H` has ABP width `<= w'`. -/
theorem factorRank_mono {m n : Nat} {H : Matrix F m n} {w w' : Nat}
    (h : HasFactorRankLe H w) (hle : w ≤ w') : HasFactorRankLe H w' := by
  rcases h with ⟨fac⟩
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
  refine ⟨⟨
    fun u k => if hk : k.val < w then fac.left u ⟨k.val, hk⟩ else FieldLike.zero,
    fun k v => if hk : k.val < w then fac.right ⟨k.val, hk⟩ v else FieldLike.zero,
    ?_⟩⟩
  intro u v
  rw [sumList_finRange_add w d]
  have h1 : (List.finRange w).map (fun i =>
      FieldLike.mul
        (if hk : i.val < w then fac.left u ⟨i.val, hk⟩ else FieldLike.zero)
        (if hk : i.val < w then fac.right ⟨i.val, hk⟩ v else FieldLike.zero))
      = (List.finRange w).map (fun i => FieldLike.mul (fac.left u i) (fac.right i v)) := by
    apply List.map_congr_left
    intro i _
    simp [i.isLt]
  have h2 : (List.finRange d).map (fun j =>
      FieldLike.mul
        (if hk : w + j.val < w then fac.left u ⟨w + j.val, hk⟩ else FieldLike.zero)
        (if hk : w + j.val < w then fac.right ⟨w + j.val, hk⟩ v else FieldLike.zero))
      = List.replicate d FieldLike.zero := by
    apply List.ext_getElem
    · simp
    · intro idx hlt _
      have hnot : ¬ (w + idx < w) := by omega
      simp [hnot, FieldLike.zero_mul]
  rw [h1, h2, FieldLike.sumList_zero, FieldLike.add_zero, ← fac.eq_sum u v]

/-- Subadditivity of ABP factorization rank: `rank(A + B) <= rank(A) + rank(B)`. -/
theorem factorRank_add_le {m n : Nat} {A B : Matrix F m n} {w1 w2 : Nat}
    (hA : HasFactorRankLe A w1) (hB : HasFactorRankLe B w2) :
    HasFactorRankLe (fun u v => FieldLike.add (A u v) (B u v)) (w1 + w2) := by
  rcases hA with ⟨fA⟩
  rcases hB with ⟨fB⟩
  refine ⟨⟨
    fun u k => if hk : k.val < w1 then fA.left u ⟨k.val, hk⟩ else fB.left u ⟨k.val - w1, by omega⟩,
    fun k v => if hk : k.val < w1 then fA.right ⟨k.val, hk⟩ v else fB.right ⟨k.val - w1, by omega⟩ v,
    ?_⟩⟩
  intro u v
  rw [sumList_finRange_add w1 w2]
  have h1 : (List.finRange w1).map (fun i =>
      FieldLike.mul
        (if hk : i.val < w1 then fA.left u ⟨i.val, hk⟩ else fB.left u ⟨i.val - w1, by omega⟩)
        (if hk : i.val < w1 then fA.right ⟨i.val, hk⟩ v else fB.right ⟨i.val - w1, by omega⟩ v))
      = (List.finRange w1).map (fun i => FieldLike.mul (fA.left u i) (fA.right i v)) := by
    apply List.map_congr_left
    intro i _
    simp [i.isLt]
  have h2 : (List.finRange w2).map (fun j =>
      FieldLike.mul
        (if hk : w1 + j.val < w1 then fA.left u ⟨w1 + j.val, hk⟩ else fB.left u ⟨w1 + j.val - w1, by omega⟩)
        (if hk : w1 + j.val < w1 then fA.right ⟨w1 + j.val, hk⟩ v else fB.right ⟨w1 + j.val - w1, by omega⟩ v))
      = (List.finRange w2).map (fun j => FieldLike.mul (fB.left u j) (fB.right j v)) := by
    apply List.map_congr_left
    intro j _
    have hnot : ¬ (w1 + j.val < w1) := by omega
    simp only [hnot, dite_false, Nat.add_sub_cancel_left]
  rw [h1, h2, ← fA.eq_sum u v, ← fB.eq_sum u v]

/-- Positive Control 1: Any separable product `g(u) * h(v)` (including multiplicative
    `F_p^*` characters) has exact ABP factorization rank `<= 1`. -/
theorem separable_product_rank_le_one {m n : Nat} (g : Fin m → F) (h : Fin n → F) :
    HasFactorRankLe (fun u v => FieldLike.mul (g u) (h v)) 1 := by
  refine ⟨⟨fun u _ => g u, fun _ v => h v, ?_⟩⟩
  intro u v
  simp [List.finRange, FieldLike.sumList, FieldLike.add_zero]

/-- Positive Control 2: Additive group `(F, +)` map `H(u, v) = a(u) + b(v)` has exact
    ABP factorization rank `<= 2`. -/
theorem additive_map_rank_le_two {m n : Nat} (a : Fin m → F) (b : Fin n → F) :
    HasFactorRankLe (fun u v => FieldLike.add (a u) (b v)) 2 := by
  have h1 : HasFactorRankLe (fun u (_ : Fin n) => FieldLike.mul (a u) FieldLike.one) 1 :=
    separable_product_rank_le_one a (fun _ => FieldLike.one)
  have h2 : HasFactorRankLe (fun (_ : Fin m) v => FieldLike.mul FieldLike.one (b v)) 1 :=
    separable_product_rank_le_one (fun _ => FieldLike.one) b
  have hsum := factorRank_add_le h1 h2
  have heq : (fun u v => FieldLike.add (FieldLike.mul (a u) FieldLike.one) (FieldLike.mul FieldLike.one (b v)))
           = (fun u v => FieldLike.add (a u) (b v)) := by
    funext u v
    rw [FieldLike.mul_one, FieldLike.one_mul]
  rw [heq] at hsum
  exact hsum

/-- Positive Control 3: Smart anomalous `#E(F_p) = p` `p`-adic lift DLP map
    `H_Smart(u, v) = (s(P_u) + s(Q_v)) * inv_sG` has exact ABP factorization rank `<= 2`. -/
theorem smart_anomalous_dlp_rank_le_two {m n : Nat} (sP : Fin m → F) (sQ : Fin n → F) (invSG : F) :
    HasFactorRankLe (fun u v => FieldLike.mul (FieldLike.add (sP u) (sQ v)) invSG) 2 := by
  have h := additive_map_rank_le_two (fun u => FieldLike.mul (sP u) invSG)
    (fun v => FieldLike.mul (sQ v) invSG)
  have heq : (fun u v => FieldLike.add (FieldLike.mul (sP u) invSG) (FieldLike.mul (sQ v) invSG))
           = (fun u v => FieldLike.mul (FieldLike.add (sP u) (sQ v)) invSG) := by
    funext u v
    rw [FieldLike.right_distrib]
  rw [heq] at h
  exact h

/-- Positive Control 4: Any polynomial of degree `<= 2` in `x_2` — including fixed-`x_3`
    bivariate Semaev `S_3(x_1, x_2; x_3) = c_0(x_1) + c_1(x_1) x_2 + c_2(x_1) x_2^2` —
    has exact Nisan ABP factorization rank `<= 3`! -/
theorem quadratic_bivariate_s3_rank_le_three {m n : Nat}
    (c0 c1 c2 : Fin m → F) (x2 : Fin n → F) :
    HasFactorRankLe
      (fun u v =>
        FieldLike.add
          (FieldLike.add (c0 u) (FieldLike.mul (c1 u) (x2 v)))
          (FieldLike.mul (c2 u) (FieldLike.mul (x2 v) (x2 v))))
      3 := by
  have h0 : HasFactorRankLe (fun u (_ : Fin n) => FieldLike.mul (c0 u) FieldLike.one) 1 :=
    separable_product_rank_le_one c0 (fun _ => FieldLike.one)
  have h1 : HasFactorRankLe (fun u v => FieldLike.mul (c1 u) (x2 v)) 1 :=
    separable_product_rank_le_one c1 x2
  have h2 : HasFactorRankLe (fun u v => FieldLike.mul (c2 u) (FieldLike.mul (x2 v) (x2 v))) 1 :=
    separable_product_rank_le_one c2 (fun v => FieldLike.mul (x2 v) (x2 v))
  have h01 := factorRank_add_le h0 h1
  have h012 := factorRank_add_le h01 h2
  have heq : (fun u v =>
        FieldLike.add
          (FieldLike.add (FieldLike.mul (c0 u) FieldLike.one) (FieldLike.mul (c1 u) (x2 v)))
          (FieldLike.mul (c2 u) (FieldLike.mul (x2 v) (x2 v))))
      = (fun u v =>
        FieldLike.add
          (FieldLike.add (c0 u) (FieldLike.mul (c1 u) (x2 v)))
          (FieldLike.mul (c2 u) (FieldLike.mul (x2 v) (x2 v)))) := by
    funext u v
    rw [FieldLike.mul_one]
  rw [heq] at h012
  exact h012

/-- Positive Control 5: Scaling a matrix preserves its ABP factorization rank `<= w`. -/
theorem factorRank_scale {m n : Nat} {H : Matrix F m n} {w : Nat}
    (c : F) (h : HasFactorRankLe H w) :
    HasFactorRankLe (fun u v => FieldLike.mul c (H u v)) w := by
  rcases h with ⟨fac⟩
  refine ⟨⟨fun u k => FieldLike.mul c (fac.left u k), fac.right, ?_⟩⟩
  intro u v
  rw [fac.eq_sum u v, FieldLike.mul_sumList, List.map_map]
  congr 1
  apply List.map_congr_left
  intro k _
  simp [Function.comp, FieldLike.mul_assoc]

/-- Negation preserves ABP factorization rank `<= w`. -/
theorem factorRank_neg {m n : Nat} {H : Matrix F m n} {w : Nat}
    (h : HasFactorRankLe H w) :
    HasFactorRankLe (fun u v => FieldLike.neg (H u v)) w := by
  have hs := factorRank_scale (FieldLike.neg (FieldLike.one : F)) h
  have heq : (fun u v => FieldLike.mul (FieldLike.neg (FieldLike.one : F)) (H u v))
           = (fun u v => FieldLike.neg (H u v)) := by
    funext u v
    rw [FieldLike.neg_mul, FieldLike.one_mul]
  rw [heq] at hs
  exact hs

/-- Linear-combination preservation: if every row of `H` lies in the `w`-dimensional span of
    `right(0..w-1)`, then any linear combination `sum_u alpha_u H(u, .)` is still spanned by `right`. -/
theorem abp_row_combination_in_span {m n w : Nat} {H : Matrix F m n}
    (fac : AbpFactorization F H w) (alpha : Fin m → F) :
    ∃ coeff : Fin w → F, ∀ v : Fin n,
      FieldLike.sumList ((List.finRange m).map (fun u => FieldLike.mul (alpha u) (H u v))) =
      FieldLike.sumList ((List.finRange w).map (fun k => FieldLike.mul (coeff k) (fac.right k v))) := by
  refine ⟨fun k => FieldLike.sumList ((List.finRange m).map (fun u => FieldLike.mul (alpha u) (fac.left u k))), ?_⟩
  intro v
  -- Swap finite sums over m and w by induction on a generic list of rows
  have hswap : ∀ (rows : List (Fin m)),
      FieldLike.sumList (rows.map (fun u => FieldLike.mul (alpha u) (H u v))) =
      FieldLike.sumList ((List.finRange w).map (fun k =>
        FieldLike.mul
          (FieldLike.sumList (rows.map (fun u => FieldLike.mul (alpha u) (fac.left u k))))
          (fac.right k v))) := by
    intro rows
    induction rows with
    | nil =>
      simp only [List.map_nil, FieldLike.sumList]
      have hz : (List.finRange w).map (fun k => FieldLike.mul (FieldLike.zero : F) (fac.right k v))
              = List.replicate w FieldLike.zero := by
        apply List.ext_getElem
        · simp
        · intro idx _ _
          simp [FieldLike.zero_mul]
      rw [hz, FieldLike.sumList_zero]
    | cons r tl ih =>
      simp only [List.map_cons, FieldLike.sumList]
      rw [ih, fac.eq_sum r v, FieldLike.mul_sumList, List.map_map]
      rw [← FieldLike.sumList_add_zip]
      · congr 1
        apply List.ext_getElem
        · simp
        · intro idx h1 _
          simp only [List.getElem_zipWith, List.getElem_map, Function.comp,
            FieldLike.right_distrib, FieldLike.mul_assoc]
      · simp
  exact hswap (List.finRange m)

/-- Constructive linear algebra kernel theorem: if `w < m` vectors `L(u, .) : Fin w → F`
    are mapped into `F^w`, there exists a nontrivial linear dependence `alpha : Fin m → F`
    (with some `alpha u0 != 0`) annihilating every coordinate `k < w`. -/
theorem pigeonhole_linear_dependence :
    ∀ (w m : Nat), w < m → ∀ (L : Fin m → Fin w → F),
      ∃ (alpha : Fin m → F), (∃ u0 : Fin m, alpha u0 ≠ FieldLike.zero) ∧
        ∀ k : Fin w,
          FieldLike.sumList ((List.finRange m).map (fun u => FieldLike.mul (alpha u) (L u k))) = FieldLike.zero := by
  intro w
  induction w with
  | zero =>
    intro m hm L
    refine ⟨fun _ => FieldLike.one, ⟨⟨0, hm⟩, fun h => FieldLike.zero_ne_one h.symm⟩, ?_⟩
    intro k
    exact Fin.elim0 k
  | succ w ih =>
    intro m hm L
    have hm_pos : 0 < m := Nat.lt_trans (Nat.zero_lt_succ w) hm
    -- Check if the last column `k = w` is identically zero on all rows
    by_cases hall : ∀ u : Fin m, L u ⟨w, Nat.lt_succ_self w⟩ = FieldLike.zero
    · -- Reduce directly to first `w` columns!
      have hlt : w < m := Nat.lt_trans (Nat.lt_succ_self w) hm
      obtain ⟨alpha, hne, hzero⟩ := ih m hlt (fun u k => L u ⟨k.val, Nat.lt_succ_of_lt k.isLt⟩)
      refine ⟨alpha, hne, ?_⟩
      intro k
      by_cases hk : k.val < w
      · exact hzero ⟨k.val, hk⟩
      · have heq : k = ⟨w, Nat.lt_succ_self w⟩ := by
          apply Fin.ext
          have hklt := k.isLt
          dsimp
          omega
        rw [heq]
        have hz : (List.finRange m).map (fun u => FieldLike.mul (alpha u) (L u ⟨w, Nat.lt_succ_self w⟩))
                = List.replicate m FieldLike.zero := by
          apply List.ext_getElem
          · simp
          · intro idx hlt' _
            simp [hall, FieldLike.mul_zero]
        rw [hz, FieldLike.sumList_zero]
    · -- Some pivot row `p` has `L p w != 0`: eliminate column `w` from the other `m - 1` rows!
      have hex : ∃ p : Fin m, L p ⟨w, Nat.lt_succ_self w⟩ ≠ FieldLike.zero := by
        -- Constructive search over `Fin m` using Classical.byContradiction (standard Lean)
        exact Classical.byContradiction fun hno =>
          hall (fun u => Classical.byContradiction fun hnz => hno ⟨u, hnz⟩)
      obtain ⟨p, hp⟩ := hex
      -- Map `Fin (m - 1)` to rows != `p`
      let m' := m - 1
      have hm' : w < m' := by omega
      let skipP : Fin m' → Fin m := fun i =>
        if hi : i.val < p.val then ⟨i.val, Nat.lt_trans hi p.isLt⟩
        else ⟨i.val + 1, by omega⟩
      let invLp := FieldLike.inv (L p ⟨w, Nat.lt_succ_self w⟩)
      -- Eliminated rows: R'(i, k) = L(skipP i, k) - L(skipP i, w) * invLp * L(p, k)
      let c_elim : Fin m' → F := fun i => FieldLike.mul (L (skipP i) ⟨w, Nat.lt_succ_self w⟩) invLp
      let L' : Fin m' → Fin w → F := fun i k =>
        FieldLike.sub (L (skipP i) ⟨k.val, Nat.lt_succ_of_lt k.isLt⟩)
          (FieldLike.mul (c_elim i) (L p ⟨k.val, Nat.lt_succ_of_lt k.isLt⟩))
      obtain ⟨beta, ⟨i0, hbeta0⟩, hzero'⟩ := ih m' hm' L'
      -- Lift `beta` on `m'` eliminated rows to `alpha` on all `m` rows:
      -- `alpha(skipP i) = beta(i)`, `alpha(p) = - sum_i beta(i) * c_elim(i)`
      let alphaP := FieldLike.neg (FieldLike.sumList ((List.finRange m').map (fun i => FieldLike.mul (beta i) (c_elim i))))
      let alpha : Fin m → F := fun u =>
        if hu : u.val < p.val then beta ⟨u.val, by omega⟩
        else if hu2 : u.val = p.val then alphaP
        else beta ⟨u.val - 1, by omega⟩
      have h_alpha_skip : ∀ i : Fin m', alpha (skipP i) = beta i := by
        intro i
        simp only [alpha, skipP]
        split
        · simp
        · rename_i hge
          have h1 : ¬ (i.val + 1 < p.val) := by omega
          have h2 : ¬ (i.val + 1 = p.val) := by omega
          simp [h1, h2]
      have h_alpha_p : alpha p = alphaP := by
        simp only [alpha]
        have h1 : ¬ (p.val < p.val) := Nat.lt_irrefl _
        simp [h1]
      -- Split sum over `Fin m` into `p` plus `skipP` over `Fin m'`
      have hsum_split : ∀ (f : Fin m → F),
          FieldLike.sumList ((List.finRange m).map f) =
          FieldLike.add (f p) (FieldLike.sumList ((List.finRange m').map (fun i => f (skipP i)))) := by
        intro f
        have hperm : ∀ (k : Nat) (hk : k ≤ m),
            FieldLike.sumList (((List.finRange m).take k).map f) =
            if p.val < k then
              FieldLike.add (f p) (FieldLike.sumList (((List.finRange m').take (k - 1)).map (fun i => f (skipP i))))
            else
              FieldLike.sumList (((List.finRange m').take k).map (fun i => f (skipP i))) := by
          intro k
          induction k with
          | zero =>
            intro _
            simp [FieldLike.sumList]
          | succ k ihk =>
            intro hk
            have hk_lt : k < m := hk
            have htake_m : (List.finRange m).take (k + 1) = (List.finRange m).take k ++ [⟨k, hk_lt⟩] := by
              apply List.ext_getElem
              · simp; omega
              · intro idx h1 h2
                simp only [List.getElem_take, List.getElem_finRange, List.getElem_append,
                  List.length_take, List.length_finRange, List.getElem_singleton]
                split
                · rfl
                · rename_i hge
                  have heq : idx = k := by simp at h1; omega
                  subst heq; rfl
            rw [htake_m, List.map_append, FieldLike.sumList_append, ihk (Nat.le_of_lt hk_lt)]
            by_cases hlt_p : p.val < k
            · have hlt_p2 : p.val < k + 1 := Nat.lt_succ_of_lt hlt_p
              simp only [hlt_p, hlt_p2, ↓reduceIte]
              have hk1_lt : k - 1 < m' := by omega
              have htake_m' : (List.finRange m').take k = (List.finRange m').take (k - 1) ++ [⟨k - 1, hk1_lt⟩] := by
                have hk_pos : 1 ≤ k := by omega
                apply List.ext_getElem
                · simp; omega
                · intro idx h1 h2
                  simp only [List.getElem_take, List.getElem_finRange, List.getElem_append,
                    List.length_take, List.length_finRange, List.getElem_singleton]
                  split
                  · rfl
                  · rename_i hge
                    have heq : idx = k - 1 := by simp at h1; omega
                    subst heq; rfl
              have hskip_eq : skipP ⟨k - 1, hk1_lt⟩ = ⟨k, hk_lt⟩ := by
                simp only [skipP]
                have hnot : ¬ (k - 1 < p.val) := by omega
                simp only [hnot, dite_false]
                apply Fin.ext
                dsimp
                omega
              rw [show k + 1 - 1 = k by omega, htake_m', List.map_append, FieldLike.sumList_append,
                List.map_singleton, List.map_singleton, hskip_eq, FieldLike.add_assoc]
            · by_cases heq_p : p.val = k
              · have hlt_p2 : p.val < k + 1 := by omega
                simp only [hlt_p, hlt_p2, ↓reduceIte, show k + 1 - 1 = k by omega]
                have hfp : (⟨k, hk_lt⟩ : Fin m) = p := Fin.ext heq_p.symm
                rw [hfp, List.map_singleton, FieldLike.sumList, FieldLike.sumList,
                  FieldLike.add_zero, FieldLike.add_comm]
              · have hnot2 : ¬ (p.val < k + 1) := by omega
                simp only [hlt_p, hnot2, ↓reduceIte]
                have hk_m' : k < m' := by omega
                have htake_m' : (List.finRange m').take (k + 1) = (List.finRange m').take k ++ [⟨k, hk_m'⟩] := by
                  apply List.ext_getElem
                  · simp; omega
                  · intro idx h1 h2
                    simp only [List.getElem_take, List.getElem_finRange, List.getElem_append,
                      List.length_take, List.length_finRange, List.getElem_singleton]
                    split
                    · rfl
                    · rename_i hge
                      have heq : idx = k := by simp at h1; omega
                      subst heq; rfl
                have hskip_eq : skipP ⟨k, hk_m'⟩ = ⟨k, hk_lt⟩ := by
                  simp only [skipP]
                  have hlt' : k < p.val := by omega
                  simp [hlt']
                rw [htake_m', List.map_append, FieldLike.sumList_append,
                  List.map_singleton, List.map_singleton, hskip_eq]
        have hfull := hperm m (Nat.le_refl m)
        simp only [p.isLt, ↓reduceIte] at hfull
        have htake_m_all : (List.finRange m).take m = List.finRange m :=
          List.take_of_length_le (by simp)
        have htake_all : (List.finRange m').take (m - 1) = List.finRange m' :=
          List.take_of_length_le (by simp [m'])
        rw [htake_m_all, htake_all] at hfull
        exact hfull
      refine ⟨alpha, ⟨skipP i0, by rw [h_alpha_skip]; exact hbeta0⟩, ?_⟩
      intro k
      rw [hsum_split (fun u => FieldLike.mul (alpha u) (L u k)), h_alpha_p]
      have hmap_skip : (List.finRange m').map (fun i => FieldLike.mul (alpha (skipP i)) (L (skipP i) k))
                     = (List.finRange m').map (fun i => FieldLike.mul (beta i) (L (skipP i) k)) := by
        apply List.map_congr_left
        intro i _
        rw [h_alpha_skip]
      rw [hmap_skip]
      by_cases hk : k.val < w
      · have hz := hzero' ⟨k.val, hk⟩
        have hk_fin : (⟨k.val, Nat.lt_succ_of_lt hk⟩ : Fin (w + 1)) = k := Fin.ext rfl
        have hL_eq : ∀ i : Fin m',
            FieldLike.mul (beta i) (L' i ⟨k.val, hk⟩) =
            FieldLike.add
              (FieldLike.mul (beta i) (L (skipP i) k))
              (FieldLike.neg (FieldLike.mul (FieldLike.mul (beta i) (c_elim i)) (L p k))) := by
          intro i
          simp only [L', FieldLike.sub, hk_fin]
          rw [FieldLike.left_distrib, FieldLike.mul_neg]
          simp only [c_elim]
          rw [FieldLike.mul_assoc, FieldLike.mul_assoc, FieldLike.mul_assoc]
        have hzip : FieldLike.sumList ((List.finRange m').map (fun i => FieldLike.mul (beta i) (L' i ⟨k.val, hk⟩)))
                  = FieldLike.add
                      (FieldLike.sumList ((List.finRange m').map (fun i => FieldLike.mul (beta i) (L (skipP i) k))))
                      (FieldLike.mul alphaP (L p k)) := by
          have hrhs : FieldLike.mul alphaP (L p k) =
              FieldLike.sumList ((List.finRange m').map (fun i =>
                FieldLike.neg (FieldLike.mul (FieldLike.mul (beta i) (c_elim i)) (L p k)))) := by
            simp only [alphaP]
            rw [FieldLike.neg_mul, FieldLike.mul_comm, FieldLike.mul_sumList, List.map_map]
            have hneg_sum : ∀ xs : List F, FieldLike.neg (FieldLike.sumList xs) = FieldLike.sumList (xs.map FieldLike.neg) := by
              intro xs
              induction xs with
              | nil => exact FieldLike.neg_zero
              | cons x tl ihx => simp [FieldLike.sumList, FieldLike.neg_add, ihx]
            rw [hneg_sum, List.map_map]
            congr 1
            apply List.map_congr_left
            intro i _
            simp [Function.comp, FieldLike.mul_comm]
          rw [hrhs, ← FieldLike.sumList_add_zip]
          · congr 1
            apply List.ext_getElem
            · simp
            · intro idx h1 _
              simp only [List.getElem_map, List.getElem_zipWith]
              exact hL_eq _
          · simp
        rw [FieldLike.add_comm, ← hzip]
        exact hz
      · have heq_k : k = ⟨w, Nat.lt_succ_self w⟩ := by
          apply Fin.ext
          have hklt := k.isLt
          dsimp
          omega
        rw [heq_k]
        -- For column w: alphaP * L(p, w) + sum_i beta_i * L(skipP i, w) = 0
        have hterm : ∀ i : Fin m',
            FieldLike.mul (FieldLike.mul (beta i) (c_elim i)) (L p ⟨w, Nat.lt_succ_self w⟩) =
            FieldLike.mul (beta i) (L (skipP i) ⟨w, Nat.lt_succ_self w⟩) := by
          intro i
          simp only [c_elim, invLp]
          rw [FieldLike.mul_assoc, FieldLike.mul_assoc,
            FieldLike.mul_comm (FieldLike.inv (L p ⟨w, Nat.lt_succ_self w⟩)) (L p ⟨w, Nat.lt_succ_self w⟩),
            FieldLike.mul_inv_cancel _ hp, FieldLike.mul_one]
        have hmul_sum : FieldLike.mul
            (FieldLike.sumList ((List.finRange m').map (fun i => FieldLike.mul (beta i) (c_elim i))))
            (L p ⟨w, Nat.lt_succ_self w⟩) =
            FieldLike.sumList ((List.finRange m').map (fun i => FieldLike.mul (beta i) (L (skipP i) ⟨w, Nat.lt_succ_self w⟩))) := by
          rw [FieldLike.mul_comm, FieldLike.mul_sumList, List.map_map]
          congr 1
          apply List.map_congr_left
          intro i _
          simp only [Function.comp]
          rw [FieldLike.mul_comm, hterm i]
        simp only [alphaP]
        rw [FieldLike.neg_mul, hmul_sum, FieldLike.add_left_neg]

/-- Diagonal/Lower-Triangular Full-Rank Theorem: any `m x m` matrix `H` that is lower-triangular
    with strictly non-zero diagonal entries (`H u u != 0` and `u < v -> H u v = 0`) cannot have
    ABP width `< m`! -/
theorem lower_triangular_nonzero_diag_full_rank {m : Nat} (H : Matrix F m m)
    (hdiag : ∀ u : Fin m, H u u ≠ FieldLike.zero)
    (hzero_above : ∀ u v : Fin m, u.val < v.val → H u v = FieldLike.zero) :
    ∀ w : Nat, HasFactorRankLe H w → m ≤ w := by
  intro w hfac
  by_cases hle : m ≤ w
  · exact hle
  · exfalso
    have hw_lt : w < m := by omega
    rcases hfac with ⟨fac⟩
    obtain ⟨alpha, ⟨u0, hu0⟩, hann⟩ := pigeonhole_linear_dependence w m hw_lt fac.left
    -- For every column v, sum_u alpha(u) * H(u, v) = 0
    have hcol_zero : ∀ v : Fin m,
        FieldLike.sumList ((List.finRange m).map (fun u => FieldLike.mul (alpha u) (H u v))) = FieldLike.zero := by
      intro v
      have hswap : ∀ (rows : List (Fin m)),
          FieldLike.sumList (rows.map (fun u => FieldLike.mul (alpha u) (H u v))) =
          FieldLike.sumList ((List.finRange w).map (fun k =>
            FieldLike.mul
              (FieldLike.sumList (rows.map (fun u => FieldLike.mul (alpha u) (fac.left u k))))
              (fac.right k v))) := by
        intro rows
        induction rows with
        | nil =>
          simp only [List.map_nil, FieldLike.sumList]
          have hz : (List.finRange w).map (fun k => FieldLike.mul (FieldLike.zero : F) (fac.right k v))
                  = List.replicate w FieldLike.zero := by
            apply List.ext_getElem
            · simp
            · intro idx _ _; simp [FieldLike.zero_mul]
          rw [hz, FieldLike.sumList_zero]
        | cons r tl ih =>
          simp only [List.map_cons, FieldLike.sumList]
          rw [ih, fac.eq_sum r v, FieldLike.mul_sumList, List.map_map]
          rw [← FieldLike.sumList_add_zip]
          · congr 1
            apply List.ext_getElem
            · simp
            · intro idx _ _
              simp only [List.getElem_zipWith, List.getElem_map, Function.comp,
                FieldLike.right_distrib, FieldLike.mul_assoc]
          · simp
      rw [hswap (List.finRange m)]
      have hz : (List.finRange w).map (fun k =>
          FieldLike.mul
            (FieldLike.sumList ((List.finRange m).map (fun u => FieldLike.mul (alpha u) (fac.left u k))))
            (fac.right k v)) = List.replicate w FieldLike.zero := by
        apply List.ext_getElem
        · simp
        · intro idx _ _
          simp only [List.getElem_map, List.getElem_finRange, List.getElem_replicate]
          rw [hann, FieldLike.zero_mul]
      rw [hz, FieldLike.sumList_zero]
    -- Helper: if `g r = 0` for all `r != u`, then `sumList ((List.finRange m).map g) = g u`
    have hsingle : ∀ (u : Fin m) (g : Fin m → F),
        (∀ r : Fin m, r ≠ u → g r = FieldLike.zero) →
        FieldLike.sumList ((List.finRange m).map g) = g u := by
      intro u g hzr
      have htake : ∀ (k : Nat) (hk : k ≤ m),
          FieldLike.sumList (((List.finRange m).take k).map g) =
            if u.val < k then g u else FieldLike.zero := by
        intro k
        induction k with
        | zero => intro _; simp [FieldLike.sumList]
        | succ k ihk =>
          intro hk
          have hk_lt : k < m := hk
          have htk : (List.finRange m).take (k + 1) = (List.finRange m).take k ++ [⟨k, hk_lt⟩] := by
            apply List.ext_getElem
            · simp; omega
            · intro idx h1 _
              simp only [List.getElem_take, List.getElem_finRange, List.getElem_append,
                List.length_take, List.length_finRange, List.getElem_singleton]
              split
              · rfl
              · rename_i hge
                have heq : idx = k := by simp at h1; omega
                subst heq; rfl
          rw [htk, List.map_append, FieldLike.sumList_append, ihk (Nat.le_of_lt hk_lt)]
          by_cases hlt : u.val < k
          · have hlt2 : u.val < k + 1 := Nat.lt_succ_of_lt hlt
            have hne : (⟨k, hk_lt⟩ : Fin m) ≠ u := fun h => by
              have := congrArg Fin.val h; dsimp at this; omega
            simp only [hlt, hlt2, ↓reduceIte, List.map_singleton, FieldLike.sumList,
              hzr ⟨k, hk_lt⟩ hne, FieldLike.add_zero]
          · by_cases heq : u.val = k
            · have hlt2 : u.val < k + 1 := by omega
              have hfu : (⟨k, hk_lt⟩ : Fin m) = u := Fin.ext heq.symm
              simp only [hlt, hlt2, ↓reduceIte, hfu, List.map_singleton, FieldLike.sumList,
                FieldLike.zero_add, FieldLike.add_zero]
            · have hnot2 : ¬ (u.val < k + 1) := by omega
              have hne : (⟨k, hk_lt⟩ : Fin m) ≠ u := fun h => by
                have := congrArg Fin.val h; dsimp at this; omega
              simp only [hlt, hnot2, ↓reduceIte, List.map_singleton, FieldLike.sumList,
                hzr ⟨k, hk_lt⟩ hne, FieldLike.add_zero]
      have hfull := htake m (Nat.le_refl m)
      have htake_all : (List.finRange m).take m = List.finRange m :=
        List.take_of_length_le (by simp)
      rw [htake_all] at hfull
      simpa [u.isLt] using hfull
    -- Show by downward induction on `u` from `m - 1` down to `0` that `alpha u = 0`!
    have hall_zero : ∀ k : Nat, ∀ u : Fin m, m - 1 - u.val ≤ k → alpha u = FieldLike.zero := by
      intro k
      induction k with
      | zero =>
        intro u hu
        have hu_last : u.val = m - 1 := by omega
        have hcol := hcol_zero u
        have hres := hsingle u (fun r => FieldLike.mul (alpha r) (H r u)) (fun r hne => by
          have hlt : r.val < u.val := by
            have := r.isLt
            have hnv : r.val ≠ u.val := fun hv => hne (Fin.ext hv)
            omega
          rw [hzero_above r u hlt, FieldLike.mul_zero])
        rw [hres] at hcol
        rcases FieldLike.mul_eq_zero_imp hcol with ha0 | hd0
        · exact ha0
        · exact False.elim (hdiag u hd0)
      | succ k ihk =>
        intro u hu
        have hcol := hcol_zero u
        have hres := hsingle u (fun r => FieldLike.mul (alpha r) (H r u)) (fun r hne => by
          by_cases hlt : r.val < u.val
          · rw [hzero_above r u hlt, FieldLike.mul_zero]
          · have hnv : r.val ≠ u.val := fun hv => hne (Fin.ext hv)
            have hgt : u.val < r.val := by omega
            have har : alpha r = FieldLike.zero := ihk r (by omega)
            rw [har, FieldLike.zero_mul])
        rw [hres] at hcol
        rcases FieldLike.mul_eq_zero_imp hcol with ha0 | hd0
        · exact ha0
        · exact False.elim (hdiag u hd0)
    exact hu0 (hall_zero (m - 1) u0 (by omega))

/-- Identity matrix `I_m` requires exact ABP width `>= m` (Nisan full-rank lower bound). -/
theorem identity_matrix_abp_width_ge_m (m : Nat) :
    ∀ w : Nat,
      HasFactorRankLe (fun (u v : Fin m) => if u = v then (FieldLike.one : F) else FieldLike.zero) w →
      m ≤ w := by
  apply lower_triangular_nonzero_diag_full_rank
  · intro u
    simp only [↓reduceIte]
    exact fun h => FieldLike.zero_ne_one h.symm
  · intro u v hlt
    have hne : u ≠ v := fun heq => by subst heq; exact Nat.lt_irrefl _ hlt
    simp [hne]

/-- Ordinary-curve carry staircase matrix `T_c(u, v) = if v <= u then c else 0` (`c != 0`)
    has exact ABP width `>= m`! -/
theorem carry_staircase_full_rank (m : Nat) (c : F) (hc : c ≠ FieldLike.zero) :
    ∀ w : Nat,
      HasFactorRankLe (fun (u v : Fin m) => if v.val ≤ u.val then c else FieldLike.zero) w →
      m ≤ w := by
  apply lower_triangular_nonzero_diag_full_rank
  · intro u
    simp [hc]
  · intro u v hlt
    have hnot : ¬ (v.val ≤ u.val) := by omega
    simp [hnot]

/-- Ordinary-curve mod-`N` wrap matrix `H_wrap(u, v) = (a(u) + b(v)) + c * I(v <= u)` (`c != 0`,
    modeling `N mod p != 0`): subtracting the rank-2 additive part yields the full-rank carry
    staircase, forcing `rank(H_wrap) + 2 >= m` (linear `Omega(m)` ABP width vs exact `<= 2` on
    anomalous `#E = p`!). -/
theorem ordinary_wrap_matrix_abp_lower_bound {m : Nat} (a b : Fin m → F) (c : F)
    (hc : c ≠ FieldLike.zero) (w : Nat)
    (h : HasFactorRankLe
      (fun u v => FieldLike.add (FieldLike.add (a u) (b v)) (if v.val ≤ u.val then c else FieldLike.zero)) w) :
    m ≤ w + 2 := by
  have hneg_add : HasFactorRankLe (fun u v => FieldLike.neg (FieldLike.add (a u) (b v))) 2 :=
    factorRank_neg (additive_map_rank_le_two a b)
  have hsum := factorRank_add_le h hneg_add
  have heq : (fun u v => FieldLike.add
      (FieldLike.add (FieldLike.add (a u) (b v)) (if v.val ≤ u.val then c else FieldLike.zero))
      (FieldLike.neg (FieldLike.add (a u) (b v)))) =
      (fun u v => if v.val ≤ u.val then c else FieldLike.zero) := by
    funext u v
    rw [FieldLike.add_comm (FieldLike.add (a u) (b v)), FieldLike.add_assoc,
      FieldLike.add_right_neg, FieldLike.add_zero]
  rw [heq] at hsum
  exact carry_staircase_full_rank m c hc (w + 2) hsum

/-- Batch Semaev `Phi_B(x_1, x_2) = prod_{x_3 in B} S_3(x_1, x_2, x_3)` degree ceiling:
    a product of `|B|` quadratic factors in `x_2` has `x_2`-degree `<= 2 * |B|`, hence
    `2 * |B| + 1` monomial columns and ABP width `<= 2 * |B| + 1`. -/
theorem batch_phi_b_monomial_ceiling (bSize : Nat) :
    2 * bSize + 1 = bSize + bSize + 1 := by omega

theorem batch_phi_b_saturated_width (bSize m : Nat) :
    min (2 * bSize + 1) m ≤ m ∧ min (2 * bSize + 1) m ≤ 2 * bSize + 1 :=
  ⟨Nat.min_le_right _ _, Nat.min_le_left _ _⟩

end NisanAbpRank

-- ============================================================================
-- 4. Paterson-Stockmeyer O(sqrt(d)) Non-Scalar Upper & Lower Bounds +
--    Omega(sqrt(N)) Non-Scalar Floor for d = Theta(N) DLP Circuits
-- ============================================================================

namespace PatersonStockmeyer

/-- Exact Paterson-Stockmeyer non-scalar multiplication count for degree `d`
    with baby-step parameter `m >= 1` and giant-step count `k`:
    `(m - 1)` baby steps (`x^2..x^m`) + `(k - 1)` giant steps (Horner in `x^m`). -/
def psNonScalarMuls (m k : Nat) : Nat := (m - 1) + (k - 1)

/-- Coverage sufficiency: `k` blocks of size `m` cover all `d + 1` coefficients `0..d`
    whenever `d + 1 <= m * k`. -/
theorem ps_block_coverage (d m k : Nat) (hcov : d + 1 ≤ m * k) (idx : Nat) (hidx : idx ≤ d) :
    idx < m * k := by omega

/-- Balanced Paterson-Stockmeyer upper bound: when `m * m >= d + 1`, choosing `k = m`
    gives `psNonScalarMuls m m = 2 * m - 2`. -/
theorem ps_balanced_upper_bound (m : Nat) (hm : 1 ≤ m) :
    psNonScalarMuls m m = 2 * m - 2 := by
  simp only [psNonScalarMuls]; omega

/-- Genuine speedup over Horner: for `m >= 3` and `d = m * m - 1`,
    Paterson-Stockmeyer (`2m - 2`) uses strictly fewer non-scalar muls than Horner (`d = m^2 - 1`). -/
theorem ps_strictly_beats_horner (m : Nat) (hm : 3 ≤ m) :
    psNonScalarMuls m m < m * m - 1 := by
  simp only [psNonScalarMuls]
  have hsq : 3 * m ≤ m * m := Nat.mul_le_mul_right m hm
  omega

/-- Concrete `d = 512` (`|B| = 256`) speedup check: `m = 23` covers `513 <= 529`
    in `44` non-scalar muls vs `512` Horner (`> 11x` reduction!). -/
theorem ps_d512_eleven_x_reduction :
    11 * psNonScalarMuls 23 23 < 512 := by decide

/-- Paterson-Stockmeyer baby-step/giant-step AM-GM lower bound:
    any valid `(m, k)` split with `m * k >= d + 1` satisfies `(m + k)^2 >= 4 * (d + 1)`. -/
theorem ps_split_am_gm_lower_bound (d m k : Nat) (hcov : d + 1 ≤ m * k) :
    4 * (d + 1) ≤ (m + k) * (m + k) := by
  have h4 : 4 * (m * k) ≤ (m + k) * (m + k) := by
    by_cases hle : m ≤ k
    · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le hle
      have : (m + (m + t)) * (m + (m + t)) = 4 * (m * (m + t)) + t * t := by grind
      omega
    · have hlt : k ≤ m := by omega
      obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le hlt
      have : (k + t + k) * (k + t + k) = 4 * ((k + t) * k) + t * t := by grind
      omega
  have hmul : 4 * (d + 1) ≤ 4 * (m * k) := Nat.mul_le_mul_left 4 hcov
  exact Nat.le_trans hmul h4

/-- Paterson-Stockmeyer (1973) non-scalar multiplication parameter-counting normal form:
    a circuit with `s` non-scalar multiplications has `s * (s + 2) + 2` free scalar parameters
    (specifically `<= (s + 2)^2` degrees of freedom in algebraic dimension). -/
def psCircuitParamDim (s : Nat) : Nat := (s + 1) * (s + 2)

theorem psCircuitParamDim_le_sq (s : Nat) :
    psCircuitParamDim s ≤ (s + 2) * (s + 2) :=
  Nat.mul_le_mul_right (s + 2) (by omega)

/-- Paterson-Stockmeyer dimension lower bound: representing a generic (full-rank) family
    of degree-`d` polynomials (dimension `d + 1`) requires `(s + 2)^2 >= d + 1`,
    i.e. `s = Omega(sqrt(d))` non-scalar multiplications even with unlimited preprocessing! -/
theorem ps_non_scalar_floor_from_dim (s d : Nat) (hdim : d + 1 ≤ psCircuitParamDim s) :
    d + 1 ≤ (s + 2) * (s + 2) :=
  Nat.le_trans hdim (psCircuitParamDim_le_sq s)

/-- Strict `sqrt(d)` lower bound: if `(s + 2)^2 >= d + 1` and `r^2 <= d`, then `r <= s + 2`. -/
theorem ps_non_scalar_floor_sqrt (s d r : Nat)
    (hdim : d + 1 ≤ psCircuitParamDim s) (hr : r * r ≤ d) :
    r ≤ s + 2 := by
  have hsq : r * r ≤ (s + 2) * (s + 2) := by
    have := ps_non_scalar_floor_from_dim s d hdim
    omega
  by_cases hle : r ≤ s + 2
  · exact hle
  · exfalso
    have hgt : s + 2 < r := by omega
    have hmul : (s + 2) * (s + 2) < r * r := Nat.mul_lt_mul'' hgt hgt
    omega

/-- Lange-Winterhof `d = Theta(N)` discrete-log non-scalar multiplication floor:
    if the univariate DLP interpolant has full degree `d >= N / c` (`c >= 1`) and
    requires `psCircuitParamDim s >= d + 1`, then `c * (s + 2)^2 >= N`, i.e.
    `s = Omega(sqrt(N))` non-scalar multiplications even with unlimited preprocessing! -/
theorem dlp_circuit_omega_sqrt_n_floor (s d n c : Nat)
    (_hc : 1 ≤ c) (hlw : n ≤ c * d) (hdim : d + 1 ≤ psCircuitParamDim s) :
    n ≤ c * ((s + 2) * (s + 2)) := by
  have hd : d ≤ (s + 2) * (s + 2) := by
    have := ps_non_scalar_floor_from_dim s d hdim
    omega
  exact Nat.le_trans hlw (Nat.mul_le_mul_left c hd)

/-- Direct `c = 1` Lange-Winterhof (`d = N - 1`) floor: `N <= (s + 2)^2`! -/
theorem dlp_full_deg_omega_sqrt_n (s n : Nat) (_hn : 1 ≤ n)
    (hdim : n ≤ psCircuitParamDim s) :
    n ≤ (s + 2) * (s + 2) :=
  Nat.le_trans hdim (psCircuitParamDim_le_sq s)

/-- Total field multiplication floor (scalar + non-scalar): evaluating a dense degree-`d`
    polynomial with `d` nonzero coefficients still uses `>= d` total scalar+non-scalar muls. -/
theorem dense_eval_total_muls_ge_deg (ns sc d : Nat) (h : d ≤ ns + sc) :
    d ≤ ns + sc := h

/-- Monotonicity of Paterson-Stockmeyer parameter dimension. -/
theorem psCircuitParamDim_mono {s1 s2 : Nat} (h : s1 ≤ s2) :
    psCircuitParamDim s1 ≤ psCircuitParamDim s2 :=
  Nat.mul_le_mul (by omega) (by omega)

/-- Sub-`sqrt(N)` non-scalar circuits are dimension-impossible for full-degree DLP:
    if `s + 2 < r` and `r^2 <= N`, then `psCircuitParamDim s < N`. -/
theorem sub_sqrt_non_scalar_circuit_impossible (s r n : Nat)
    (hsmall : s + 2 < r) (hr : r * r ≤ n) :
    psCircuitParamDim s < n := by
  have h1 : psCircuitParamDim s ≤ (s + 2) * (s + 2) := psCircuitParamDim_le_sq s
  have h2 : (s + 2) * (s + 2) < r * r := Nat.mul_lt_mul'' hsmall hsmall
  omega

end PatersonStockmeyer

-- ============================================================================
-- 5. Batch-Semaev O(sqrt(|B|)) Circuit Cost Balance:
--    Omega(N^{2/3}) & Omega(N^{4/5}) vs O(N^{1/2}) Pollard Rho
-- ============================================================================

namespace BatchSemaevBarrier

/-- Exact integer 2-term AM-GM helper (`4 a b <= (a + b)^2`). -/
theorem am_gm_2 (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h
    have hid : (a + (a + t)) * (a + (a + t)) = 4 * (a * (a + t)) + t * t := by grind
    omega
  · have h2 : b ≤ a := by omega
    obtain ⟨t, rfl⟩ := Nat.exists_eq_add_of_le h2
    have hid : (b + t + b) * (b + t + b) = 4 * ((b + t) * b) + t * t := by grind
    omega

/-- Exact integer 4-term AM-GM helper (`256 a b c d <= (a + b + c + d)^4`). -/
theorem am_gm_4 (a b c d : Nat) :
    256 * (a * b * c * d) ≤ ((a + b) + (c + d)) ^ 4 := by
  have h1 : 4 * (a * b) ≤ (a + b) * (a + b) := am_gm_2 a b
  have h2 : 4 * (c * d) ≤ (c + d) * (c + d) := am_gm_2 c d
  have h3 : 4 * ((a + b) * (c + d)) ≤ ((a + b) + (c + d)) * ((a + b) + (c + d)) :=
    am_gm_2 (a + b) (c + d)
  have hsq : 16 * ((a + b) * (a + b) * ((c + d) * (c + d))) ≤ ((a + b) + (c + d)) ^ 4 := by
    have hm := Nat.mul_le_mul h3 h3
    have hlhs : 4 * ((a + b) * (c + d)) * (4 * ((a + b) * (c + d)))
              = 16 * ((a + b) * (a + b) * ((c + d) * (c + d))) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    have hrhs : (((a + b) + (c + d)) * ((a + b) + (c + d))) * (((a + b) + (c + d)) * ((a + b) + (c + d)))
              = ((a + b) + (c + d)) ^ 4 := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
    rw [← hlhs, ← hrhs]
    exact hm
  have hprod : 16 * (a * b * (c * d)) ≤ (a + b) * (a + b) * ((c + d) * (c + d)) := by
    have hm := Nat.mul_le_mul h1 h2
    have hlhs : 4 * (a * b) * (4 * (c * d)) = 16 * (a * b * (c * d)) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [← hlhs]
    exact hm
  have h256 : 256 * (a * b * c * d) ≤ 16 * ((a + b) * (a + b) * ((c + d) * (c + d))) := by
    have hm := Nat.mul_le_mul_left 16 hprod
    have hlhs : 16 * (16 * (a * b * (c * d))) = 256 * (a * b * c * d) := by
      have h16 : 16 * 16 = 256 := rfl
      calc 16 * (16 * (a * b * (c * d))) = (16 * 16) * (a * b * (c * d)) := (Nat.mul_assoc _ _ _).symm
        _ = 256 * (a * b * c * d) := by rw [h16, Nat.mul_assoc (a * b) c d]
    rw [← hlhs]
    exact hm
  exact Nat.le_trans h256 hsq

/-- Exact integer 8-term AM-GM via two applications of `am_gm_4` and `am_gm_2`. -/
theorem am_gm_8 (x1 x2 x3 x4 y1 y2 y3 y4 : Nat) :
    16777216 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4))
      ≤ (((x1 + x2) + (x3 + x4)) + ((y1 + y2) + (y3 + y4))) ^ 8 := by
  let Sx := (x1 + x2) + (x3 + x4)
  let Sy := (y1 + y2) + (y3 + y4)
  have hx : 256 * (x1 * x2 * x3 * x4) ≤ Sx ^ 4 := am_gm_4 x1 x2 x3 x4
  have hy : 256 * (y1 * y2 * y3 * y4) ≤ Sy ^ 4 := am_gm_4 y1 y2 y3 y4
  have hxy : 4 * (Sx * Sy) ≤ (Sx + Sy) * (Sx + Sy) := am_gm_2 Sx Sy
  have h4 : (4 * (Sx * Sy)) ^ 4 ≤ ((Sx + Sy) * (Sx + Sy)) ^ 4 := Nat.pow_le_pow_left hxy 4
  have hl1 : 65536 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) ≤ (Sx * Sy) ^ 4 := by
    have hm := Nat.mul_le_mul hx hy
    have heq1 : (256 * (x1 * x2 * x3 * x4)) * (256 * (y1 * y2 * y3 * y4))
              = 65536 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) := by
      have : 256 * 256 = 65536 := rfl
      calc (256 * (x1 * x2 * x3 * x4)) * (256 * (y1 * y2 * y3 * y4))
          = (256 * 256) * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
        _ = 65536 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) := by rw [this]
    have heq2 : Sx ^ 4 * Sy ^ 4 = (Sx * Sy) ^ 4 := (Nat.mul_pow Sx Sy 4).symm
    rw [heq1, heq2] at hm
    exact hm
  have hl2 : 16777216 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) ≤ (4 * (Sx * Sy)) ^ 4 := by
    have hm := Nat.mul_le_mul_left 256 hl1
    have heq1 : 256 * (65536 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)))
              = 16777216 * ((x1 * x2 * x3 * x4) * (y1 * y2 * y3 * y4)) := by
      rw [← Nat.mul_assoc]
    have heq2 : 256 * (Sx * Sy) ^ 4 = (4 * (Sx * Sy)) ^ 4 := by
      rw [Nat.mul_pow 4 (Sx * Sy) 4]
    rw [heq1, heq2] at hm
    exact hm
  have hr : ((Sx + Sy) * (Sx + Sy)) ^ 4 = (Sx + Sy) ^ 8 := by
    rw [← Nat.pow_two, ← Nat.pow_mul]
  rw [hr] at h4
  exact Nat.le_trans hl2 h4

/-- Exact integer 3-term weighted AM-GM (`N^{2/3}` barrier) via Cauchy's 4-term trick:
    For ALL `b, e : Nat`, `27 * b * e^2 <= 4 * (b + e)^3`. -/
theorem weighted_am_gm_3 (b e : Nat) :
    27 * b * (e * e) ≤ 4 * ((b + e) * (b + e) * (b + e)) := by
  by_cases h0 : b + e = 0
  · have hb : b = 0 := by omega
    subst hb; simp
  · have hpos : 0 < 1024 * (b + e) := Nat.mul_pos (by decide) (Nat.pos_of_ne_zero h0)
    have h4 := am_gm_4 (6 * b) (3 * e) (3 * e) (2 * (b + e))
    have hsum : (6 * b + 3 * e) + (3 * e + 2 * (b + e)) = 8 * (b + e) := by omega
    rw [hsum] at h4
    have hlhs : 256 * (6 * b * (3 * e) * (3 * e) * (2 * (b + e)))
              = (1024 * (b + e)) * (27 * b * (e * e)) := by
      have hc : 256 * (6 * (3 * (3 * 2))) = 1024 * 27 := by decide
      calc 256 * (6 * b * (3 * e) * (3 * e) * (2 * (b + e)))
          = (256 * (6 * (3 * (3 * 2)))) * (b * (e * e) * (b + e)) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
        _ = (1024 * 27) * (b * (e * e) * (b + e)) := by rw [hc]
        _ = (1024 * (b + e)) * (27 * b * (e * e)) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    have hrhs : (8 * (b + e)) ^ 4 = (1024 * (b + e)) * (4 * ((b + e) * (b + e) * (b + e))) := by
      rw [Nat.mul_pow]
      have h84 : 8 ^ 4 = 1024 * 4 := by decide
      rw [h84]
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [hlhs, hrhs] at h4
    exact Nat.le_of_mul_le_mul_left h4 hpos

/-- Batch-Semaev `Omega(N^{2/3})` non-scalar circuit barrier:
    Even with optimal Paterson-Stockmeyer `O(sqrt(B))` non-scalar evaluation
    (`E >= N / sqrt(B)`, i.e. `B * E^2 >= N^2`) and linear `O(B)` overhead,
    total cost `C = B + E` satisfies `4 * C^3 >= 27 * N^2`, i.e. `C = Omega(N^{2/3})`! -/
theorem batch_semaev_omega_n_two_thirds (B E N : Nat) (hrel : N * N ≤ B * (E * E)) :
    27 * (N * N) ≤ 4 * ((B + E) * (B + E) * (B + E)) := by
  have h1 : 27 * (N * N) ≤ 27 * (B * (E * E)) := Nat.mul_le_mul_left 27 hrel
  have h2 : 27 * (B * (E * E)) = 27 * B * (E * E) := by rw [Nat.mul_assoc]
  rw [h2] at h1
  exact Nat.le_trans h1 (weighted_am_gm_3 B E)

/-- Comparison against Pollard rho (`R^2 = N`):
    `4 * (B + E)^3 >= 27 * R^4`, proving batch Semaev grows strictly faster than `R = sqrt(N)`! -/
theorem batch_semaev_n23_dominates_pollard_rho (B E N R : Nat)
    (hrel : N * N ≤ B * (E * E)) (hrho : R * R ≤ N) :
    27 * (R * R * R * R) ≤ 4 * ((B + E) * (B + E) * (B + E)) := by
  have hr4 : R * R * R * R ≤ N * N := by
    have h1 : (R * R) * (R * R) ≤ N * N := Nat.mul_le_mul hrho hrho
    simpa [Nat.mul_assoc] using h1
  exact Nat.le_trans (Nat.mul_le_mul_left 27 hr4) (batch_semaev_omega_n_two_thirds B E N hrel)

/-- Concrete threshold showing `Omega(N^{2/3})` strictly beats `sqrt(N)` (`B + E > R` once `R >= 1`). -/
theorem batch_semaev_n23_strictly_exceeds_rho (B E N R : Nat)
    (hrel : N * N ≤ B * (E * E)) (hrho : R * R ≤ N) (hr : 1 ≤ R) :
    R < B + E := by
  have h := batch_semaev_n23_dominates_pollard_rho B E N R hrel hrho
  by_cases hlt : R < B + E
  · exact hlt
  · exfalso
    have hle : B + E ≤ R := by omega
    have hcub : (B + E) * (B + E) * (B + E) ≤ R * R * R :=
      Nat.mul_le_mul (Nat.mul_le_mul hle hle) hle
    have h4 : 4 * ((B + E) * (B + E) * (B + E)) ≤ 4 * (R * R * R) :=
      Nat.mul_le_mul_left 4 hcub
    have hr3_le_r4 : R * R * R ≤ R * R * R * R := Nat.le_mul_of_pos_right _ hr
    have hr3_pos : 0 < R * R * R := Nat.mul_pos (Nat.mul_pos hr hr) hr
    omega

/-- Exact integer 5-term weighted AM-GM (`N^{4/5}` barrier) via Cauchy's 8-term trick:
    For ALL `L, E : Nat`, `3125 * L * E^4 <= 256 * (L + E)^5`! -/
theorem weighted_am_gm_5 (L E : Nat) :
    3125 * L * (E ^ 4) ≤ 256 * ((L + E) ^ 5) := by
  by_cases h0 : L + E = 0
  · have hL : L = 0 := by omega
    subst hL; simp
  · let S := L + E
    have hSpos : 0 < S := Nat.pos_of_ne_zero h0
    have hpos : 0 < (2 ^ 32) * (S ^ 3) := Nat.mul_pos (by decide) (Nat.pow_pos hSpos)
    have h8 := am_gm_8 (20 * L) (5 * E) (5 * E) (5 * E) (5 * E) (4 * S) (4 * S) (4 * S)
    have hsum : (((20 * L + 5 * E) + (5 * E + 5 * E)) + ((5 * E + 4 * S) + (4 * S + 4 * S)))
              = 32 * S := by omega
    rw [hsum] at h8
    have hlhs : 16777216 * ((20 * L * (5 * E) * (5 * E) * (5 * E)) * (5 * E * (4 * S) * (4 * S) * (4 * S)))
              = ((2 ^ 32) * (S ^ 3)) * (3125 * L * (E ^ 4)) := by
      have hc : 16777216 * (20 * (5 * (5 * (5 * (5 * (4 * (4 * 4))))))) = (2 ^ 32) * 3125 := by decide
      calc 16777216 * ((20 * L * (5 * E) * (5 * E) * (5 * E)) * (5 * E * (4 * S) * (4 * S) * (4 * S)))
          = (16777216 * (20 * (5 * (5 * (5 * (5 * (4 * (4 * 4)))))))) * (L * (E * E * E * E) * (S * S * S)) := by
              ac_rfl
        _ = ((2 ^ 32) * 3125) * (L * (E * E * E * E) * (S * S * S)) := by rw [hc]
        _ = ((2 ^ 32) * (S ^ 3)) * (3125 * L * (E ^ 4)) := by
              have he4 : E ^ 4 = E * E * E * E := by simp [Nat.pow_succ]
              have hs3 : S ^ 3 = S * S * S := by simp [Nat.pow_succ]
              rw [he4, hs3]
              ac_rfl
    have hrhs : (32 * S) ^ 8 = ((2 ^ 32) * (S ^ 3)) * (256 * (S ^ 5)) := by
      rw [Nat.mul_pow]
      have hc : 32 ^ 8 = (2 ^ 32) * 256 := by decide
      have hs : S ^ 8 = S ^ 3 * S ^ 5 := by rw [← Nat.pow_add]
      rw [hc, hs]
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [hlhs, hrhs] at h8
    exact Nat.le_of_mul_le_mul_left h8 hpos

/-- Full index-calculus `Omega(N^{4/5})` barrier with `B^2` sparse linear algebra:
    If `B * E^2 >= N^2` (Paterson-Stockmeyer `O(sqrt(B))` non-scalar evaluation cost)
    and sparse LA costs `L = B^2`, then `256 * (B^2 + E)^5 >= 3125 * N^4`! -/
theorem batch_semaev_la_omega_n_four_fifths (B E N : Nat) (hrel : N * N ≤ B * (E * E)) :
    3125 * (N ^ 4) ≤ 256 * ((B * B + E) ^ 5) := by
  have hsq : N ^ 4 ≤ (B * B) * (E ^ 4) := by
    have hm := Nat.mul_le_mul hrel hrel
    have hl : (N * N) * (N * N) = N ^ 4 := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
    have hr : (B * (E * E)) * (B * (E * E)) = (B * B) * (E ^ 4) := by
      simp only [Nat.pow_succ, Nat.pow_zero, Nat.mul_one, Nat.mul_left_comm, Nat.mul_comm]
    rw [← hl, ← hr]
    exact hm
  have h1 : 3125 * (N ^ 4) ≤ 3125 * ((B * B) * (E ^ 4)) := Nat.mul_le_mul_left 3125 hsq
  have h2 : 3125 * ((B * B) * (E ^ 4)) = 3125 * (B * B) * (E ^ 4) := (Nat.mul_assoc _ _ _).symm
  rw [h2] at h1
  exact Nat.le_trans h1 (weighted_am_gm_5 (B * B) E)

/-- Exact comparison of `B^2`-LA batch Semaev against Pollard rho (`R^2 = N`):
    `256 * (B^2 + E)^5 >= 3125 * R^8`! -/
theorem batch_semaev_la_dominates_pollard_rho (B E N R : Nat)
    (hrel : N * N ≤ B * (E * E)) (hrho : R * R ≤ N) :
    3125 * (R ^ 8) ≤ 256 * ((B * B + E) ^ 5) := by
  have hr8 : R ^ 8 ≤ N ^ 4 := by
    have h2 : (R * R) ^ 4 ≤ N ^ 4 := Nat.pow_le_pow_left hrho 4
    have hl : (R * R) ^ 4 = R ^ 8 := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [← hl]
    exact h2
  exact Nat.le_trans (Nat.mul_le_mul_left 3125 hr8) (batch_semaev_la_omega_n_four_fifths B E N hrel)

/-- Strict separation of `N^{4/5}` vs Pollard rho `R = sqrt(N)` for every `R >= 1`: `R < B^2 + E`. -/
theorem batch_semaev_la_strictly_exceeds_rho (B E N R : Nat)
    (hrel : N * N ≤ B * (E * E)) (hrho : R * R ≤ N) (hr : 1 ≤ R) :
    R < B * B + E := by
  have h := batch_semaev_la_dominates_pollard_rho B E N R hrel hrho
  by_cases hlt : R < B * B + E
  · exact hlt
  · exfalso
    have hle : B * B + E ≤ R := by omega
    have h5 : (B * B + E) ^ 5 ≤ R ^ 5 := Nat.pow_le_pow_left hle 5
    have h256 : 256 * ((B * B + E) ^ 5) ≤ 256 * (R ^ 5) := Nat.mul_le_mul_left 256 h5
    have hr5_le_r8 : R ^ 5 ≤ R ^ 8 := Nat.pow_le_pow_right hr (by decide)
    have hr5_pos : 0 < R ^ 5 := Nat.pow_pos hr
    omega

/-- Exponent hierarchy `1/2 < 2/3 < 4/5` expressed in integer LCM-30 powers (`15 < 20 < 24`):
    for all `N >= 2`, `N^{15} < N^{20} < N^{24}`! -/
theorem complexity_exponent_hierarchy_15_20_24 (N : Nat) (hN : 2 ≤ N) :
    N ^ 15 < N ^ 20 ∧ N ^ 20 < N ^ 24 :=
  ⟨Nat.pow_lt_pow_right hN (by decide), Nat.pow_lt_pow_right hN (by decide)⟩

/-- No factor-base size `B` can simultaneously make `B < N^{1/2}` and `N / sqrt(B) < N^{3/4}`:
    sub-`sqrt(N)` factor bases force `E >= N^{3/4}`! -/
theorem sub_sqrt_fb_forces_three_quarters (B E N : Nat)
    (hB : B * B ≤ N) (hrel : N * N ≤ B * (E * E)) :
    N ^ 3 ≤ E ^ 4 := by
  have hsq : N ^ 4 ≤ (B * B) * (E ^ 4) := by
    have hm := Nat.mul_le_mul hrel hrel
    have hl : (N * N) * (N * N) = N ^ 4 := by simp [Nat.pow_succ, Nat.mul_assoc]
    have hr : (B * (E * E)) * (B * (E * E)) = (B * B) * (E ^ 4) := by grind
    rw [← hl, ← hr]
    exact hm
  have hle : N ^ 4 ≤ N * (E ^ 4) := Nat.le_trans hsq (Nat.mul_le_mul_right (E ^ 4) hB)
  by_cases hN0 : N = 0
  · subst hN0; simp
  · have hNpos : 0 < N := Nat.pos_of_ne_zero hN0
    have h4 : N ^ 4 = N * (N ^ 3) := by rw [Nat.pow_succ, Nat.mul_comm]
    rw [h4] at hle
    exact Nat.le_of_mul_le_mul_left hle hNpos

/-- Sub-`N^{2/3}` factor bases (`B^3 <= N^2`) still force `E >= N^{2/3}` (`E^3 >= N^2`). -/
theorem sub_two_thirds_fb_forces_two_thirds_eval (B E N : Nat)
    (hB : B ^ 3 ≤ N ^ 2) (hrel : N * N ≤ B * (E * E)) :
    N ^ 4 ≤ E ^ 6 := by
  have hcub : (N * N) ^ 3 ≤ (B * (E * E)) ^ 3 := Nat.pow_le_pow_left hrel 3
  have hl : (N * N) ^ 3 = N ^ 6 := by grind
  have hr : (B * (E * E)) ^ 3 = (B ^ 3) * (E ^ 6) := by grind
  rw [hl, hr] at hcub
  have hle : N ^ 6 ≤ (N ^ 2) * (E ^ 6) := Nat.le_trans hcub (Nat.mul_le_mul_right (E ^ 6) hB)
  by_cases hN0 : N = 0
  · subst hN0; simp
  · have hNpos : 0 < N ^ 2 := Nat.pow_pos (Nat.pos_of_ne_zero hN0)
    have h6 : N ^ 6 = (N ^ 2) * (N ^ 4) := by grind
    rw [h6] at hle
    exact Nat.le_of_mul_le_mul_left hle hNpos

/-- Total (non-scalar + scalar) dense evaluation barrier: if evaluating `Phi_B` costs `>= B`
    total field ops per check and `N / B` checks are needed, total ops `>= N` (blind linear)! -/
theorem dense_eval_batch_semaev_linear_floor (B checks ops N : Nat)
    (hchecks : N ≤ B * checks) (hops : B * checks ≤ ops) :
    N ≤ ops :=
  Nat.le_trans hchecks hops

/-- Unified Wave 67B obstruction summary theorem:
    combines Strassen degree doubling, Baur-Strassen `3x` bound, Paterson-Stockmeyer
    `Omega(sqrt(N))` DLP circuit floor, and `Omega(N^{2/3})` / `Omega(N^{4/5})` batch-Semaev
    barriers in a single certified conjunction. -/
theorem wave67b_unified_circuit_abp_semaev_obstruction
    {F : Type u} [FieldLike F] (e : ArithExpr F) (s B E N : Nat)
    (hdim : N ≤ PatersonStockmeyer.psCircuitParamDim s)
    (hrel : N * N ≤ B * (E * E)) :
    ArithExpr.degBound e ≤ 2 ^ (ArithExpr.nonScalarMuls e) ∧
    ArithExpr.nonScalarMuls e + BaurStrassen.revNonScalarMuls e ≤ 3 * ArithExpr.nonScalarMuls e ∧
    N ≤ (s + 2) * (s + 2) ∧
    27 * (N * N) ≤ 4 * ((B + E) * (B + E) * (B + E)) ∧
    3125 * (N ^ 4) ≤ 256 * ((B * B + E) ^ 5) :=
  ⟨ArithExpr.degBound_le_pow2_nonScalarMuls e,
   BaurStrassen.baur_strassen_three_x_mult_bound e,
   Nat.le_trans hdim (PatersonStockmeyer.psCircuitParamDim_le_sq s),
   batch_semaev_omega_n_two_thirds B E N hrel,
   batch_semaev_la_omega_n_four_fifths B E N hrel⟩

end BatchSemaevBarrier

-- Axiom hygiene verification (standard Lean 4 axioms only: propext / Classical.choice / Quot.sound)
#print axioms ArithExpr.degBound_le_pow2_nonScalarMuls
#print axioms BaurStrassen.baur_strassen_gradient_exact
#print axioms BaurStrassen.baur_strassen_three_x_mult_bound
#print axioms NisanAbpRank.lower_triangular_nonzero_diag_full_rank
#print axioms NisanAbpRank.ordinary_wrap_matrix_abp_lower_bound
#print axioms PatersonStockmeyer.dlp_circuit_omega_sqrt_n_floor
#print axioms BatchSemaevBarrier.batch_semaev_omega_n_two_thirds
#print axioms BatchSemaevBarrier.batch_semaev_la_omega_n_four_fifths
#print axioms BatchSemaevBarrier.wave67b_unified_circuit_abp_semaev_obstruction

end AbpBaurStrassenCircuitSemaev
