/-
  BooleanMacaulay.lean — Core Lean 4 (zero external dependencies)
  Formalizes Boolean idempotence (b * b = b -> b^(k + 1) = b for all k : Nat),
  univariate polynomial collapse modulo b^2 - b to affine form of degree <= 1,
  multivariate polynomial reduction modulo {b_i^2 = b_i} to squarefree
  multilinear normal form (per-variable degree <= 1), the bitwise-OR product law
  for squarefree Boolean monomials, and Polynomial-Calculus / Boolean-Macaulay
  UNSAT refutation soundness over any commutative ring R.
-/

namespace BooleanMacaulay

open Lean.Grind

/-! ## 1. Boolean idempotence power collapse: `b * b = b -> b^(k + 1) = b` -/

/-- Recursive ring power `rpow b k = b^k` over any `CommRing R`. -/
def rpow {R : Type u} [CommRing R] (b : R) : Nat → R
  | 0 => 1
  | k + 1 => b * rpow b k

/-- Under `b * b = b`, every positive recursive power `rpow b (k + 1)` equals `b`. -/
theorem bool_rpow_succ {R : Type u} [CommRing R] (b : R) (hb : b * b = b) :
    ∀ k : Nat, rpow b (k + 1) = b
  | 0 => by
    simp [rpow]
    grind
  | k + 1 => by
    have ih : rpow b (k + 1) = b := bool_rpow_succ b hb k
    show b * rpow b (k + 1) = b
    rw [ih, hb]

/-- Built-in `HPow` version: under `b * b = b`, `b ^ (k + 1) = b` for all `k : Nat`. -/
theorem bool_pow_succ {R : Type u} [CommRing R] (b : R) (hb : b * b = b) :
    ∀ k : Nat, b ^ (k + 1) = b
  | 0 => by grind
  | k + 1 => by
    have ih : b ^ (k + 1) = b := bool_pow_succ b hb k
    have hstep : b ^ (k + 2) = b ^ (k + 1) * b := by grind
    rw [hstep, ih, hb]

/-- Under `b * b = b`, reducing any exponent `e` to `0` (if `e = 0`) or `1` (if `e > 0`)
    preserves `rpow b e`. -/
def collapseExp (e : Nat) : Nat :=
  if e == 0 then 0 else 1

theorem collapseExp_le_one (e : Nat) : collapseExp e ≤ 1 := by
  unfold collapseExp
  cases e <;> simp

theorem collapseExp_idempotent (e : Nat) :
    collapseExp (collapseExp e) = collapseExp e := by
  cases e <;> rfl

theorem rpow_collapseExp {R : Type u} [CommRing R] (b : R) (hb : b * b = b) (e : Nat) :
    rpow b (collapseExp e) = rpow b e := by
  cases e with
  | zero => rfl
  | succ k =>
    have hc : collapseExp (k + 1) = 1 := rfl
    rw [hc, bool_rpow_succ b hb k]
    simp [rpow]
    grind

/-! ## 2. Univariate polynomial reduction modulo `b^2 - b` to degree `<= 1` -/

/-- Univariate polynomial `[c_0, c_1, ..., c_d]` representing `sum_{k} c_k X^k`. -/
abbrev UniPoly (R : Type u) := List R

/-- Horner evaluation of a univariate polynomial at `x : R`. -/
def uniEval {R : Type u} [CommRing R] : UniPoly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * uniEval cs x

/-- Sum of a list of ring coefficients. -/
def coeffSum {R : Type u} [CommRing R] : List R → R
  | [] => 0
  | c :: cs => c + coeffSum cs

/-- Collapse any univariate polynomial modulo `X^2 - X` to affine pair `(a_0, a_1)`
    representing `a_0 + a_1 X` (degree `<= 1`). -/
def uniReduce {R : Type u} [CommRing R] : UniPoly R → R × R
  | [] => (0, 0)
  | c0 :: cs => (c0, coeffSum cs)

/-- Auxiliary lemma: `b * uniEval cs b = (coeffSum cs) * b` whenever `b * b = b`. -/
theorem mul_uniEval_eq_coeffSum_mul {R : Type u} [CommRing R]
    (b : R) (hb : b * b = b) (cs : List R) :
    b * uniEval cs b = coeffSum cs * b := by
  induction cs with
  | nil =>
    simp [uniEval, coeffSum]
    grind
  | cons c tail ih =>
    simp only [uniEval, coeffSum]
    have hdistrib : b * (c + b * uniEval tail b) = b * c + b * (b * uniEval tail b) := by grind
    have hassoc : b * (b * uniEval tail b) = (b * b) * uniEval tail b := by grind
    rw [hdistrib, hassoc, hb, ih]
    grind

/-- Soundness of univariate Boolean reduction: for every `p : UniPoly R` and Boolean `b`,
    `p(b) = a_0 + a_1 * b` where `(a_0, a_1) = uniReduce p` has degree `<= 1`. -/
theorem uniReduce_sound {R : Type u} [CommRing R]
    (p : UniPoly R) (b : R) (hb : b * b = b) :
    uniEval p b = (uniReduce p).1 + (uniReduce p).2 * b := by
  cases p with
  | nil =>
    simp [uniEval, uniReduce]
    grind
  | cons c0 cs =>
    simp only [uniEval, uniReduce, mul_uniEval_eq_coeffSum_mul b hb cs]

/-- Uniqueness of affine normal form on `{0, 1}`: if `a_0 + a_1 * b = d_0 + d_1 * b`
    holds at `b = 0` and `b = 1`, then `a_0 = d_0` and `a_1 = d_1`. -/
theorem affine_unique_on_zero_one {R : Type u} [CommRing R]
    (a0 a1 d0 d1 : R)
    (h0 : a0 + a1 * 0 = d0 + d1 * 0)
    (h1 : a0 + a1 * 1 = d0 + d1 * 1) :
    a0 = d0 ∧ a1 = d1 := by
  constructor <;> grind

/-! ## 3. Multivariate polynomial reduction modulo `{b_i^2 = b_i}` to multilinear form -/

/-- Exponent vector `[e_0, e_1, ..., e_{n-1}]` of a multivariate monomial. -/
abbrev Exps := List Nat

/-- Predicate asserting a monomial is squarefree / multilinear (every variable has degree `<= 1`). -/
def isMultilinearExps (es : Exps) : Prop :=
  ∀ e ∈ es, e ≤ 1

/-- Boolean environment: every coordinate `env i` satisfies `env i * env i = env i`. -/
def isBoolEnv {R : Type u} [CommRing R] (env : Nat → R) : Prop :=
  ∀ i : Nat, env i * env i = env i

/-- Evaluate an exponent vector starting at variable index `idx`. -/
def monomEvalAt {R : Type u} [CommRing R] (env : Nat → R) (idx : Nat) : Exps → R
  | [] => 1
  | e :: es => rpow (env idx) e * monomEvalAt env (idx + 1) es

/-- Evaluate a monomial starting at variable `0`. -/
def monomEval {R : Type u} [CommRing R] (env : Nat → R) (es : Exps) : R :=
  monomEvalAt env 0 es

/-- Multilinearize an exponent vector by collapsing every positive exponent to `1`. -/
def multilinearizeExps : Exps → Exps
  | [] => []
  | e :: es => collapseExp e :: multilinearizeExps es

/-- Every variable in `multilinearizeExps es` has degree `<= 1`. -/
theorem multilinearizeExps_isMultilinear : ∀ (es : Exps), isMultilinearExps (multilinearizeExps es)
  | [] => by intro _ h; cases h
  | e :: es => by
    intro x hx
    simp only [multilinearizeExps, List.mem_cons] at hx
    rcases hx with rfl | htail
    · exact collapseExp_le_one e
    · exact multilinearizeExps_isMultilinear es x htail

/-- Multilinearization is idempotent. -/
theorem multilinearizeExps_idempotent (es : Exps) :
    multilinearizeExps (multilinearizeExps es) = multilinearizeExps es := by
  induction es with
  | nil => rfl
  | cons e tail ih =>
    simp [multilinearizeExps, collapseExp_idempotent, ih]

/-- Total degree of an exponent vector. -/
def totalDeg : Exps → Nat
  | [] => 0
  | e :: es => e + totalDeg es

theorem collapseExp_le_self (e : Nat) : collapseExp e ≤ e := by
  cases e with
  | zero => simp [collapseExp]
  | succ k =>
    have hc : collapseExp (k + 1) = 1 := rfl
    omega

/-- Multilinearization never increases total degree. -/
theorem totalDeg_multilinearize_le (es : Exps) :
    totalDeg (multilinearizeExps es) ≤ totalDeg es := by
  induction es with
  | nil => simp [multilinearizeExps, totalDeg]
  | cons e tail ih =>
    simp only [multilinearizeExps, totalDeg]
    have he : collapseExp e ≤ e := collapseExp_le_self e
    omega

/-- Monomial evaluation is invariant under `multilinearizeExps` on any Boolean environment. -/
theorem monomEvalAt_multilinearize {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) (idx : Nat) (es : Exps) :
    monomEvalAt env idx (multilinearizeExps es) = monomEvalAt env idx es := by
  induction es generalizing idx with
  | nil => rfl
  | cons e tail ih =>
    simp only [multilinearizeExps, monomEvalAt]
    rw [rpow_collapseExp (env idx) (hbool idx) e, ih (idx + 1)]

theorem monomEval_multilinearize {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) (es : Exps) :
    monomEval env (multilinearizeExps es) = monomEval env es :=
  monomEvalAt_multilinearize env hbool 0 es

/-! ## 4. Bitwise-OR product law for squarefree Boolean monomials -/

/-- Componentwise OR (`0/1` union of variable supports) of two exponent vectors. -/
def zipBoolOr : Exps → Exps → Exps
  | [], ys => multilinearizeExps ys
  | xs, [] => multilinearizeExps xs
  | x :: xs, y :: ys => collapseExp (x + y) :: zipBoolOr xs ys

theorem zipBoolOr_isMultilinear : ∀ (xs ys : Exps), isMultilinearExps (zipBoolOr xs ys)
  | [], ys => multilinearizeExps_isMultilinear ys
  | x :: xs, [] => multilinearizeExps_isMultilinear (x :: xs)
  | x :: xs, y :: ys => by
    intro e he
    simp only [zipBoolOr, List.mem_cons] at he
    rcases he with rfl | htail
    · exact collapseExp_le_one (x + y)
    · exact zipBoolOr_isMultilinear xs ys e htail

theorem rpow_add {R : Type u} [CommRing R] (b : R) :
    ∀ (m n : Nat), rpow b (m + n) = rpow b m * rpow b n
  | 0, n => by simp [rpow]; grind
  | m + 1, n => by
    have ih := rpow_add b m n
    simp only [Nat.succ_add, rpow, ih]
    grind

/-- Multiplying two monomials and reducing modulo `{b_i^2 = b_i}` corresponds to
    `zipBoolOr` on exponent vectors, matching the Rust bitmask-OR Macaulay shift. -/
theorem monomEvalAt_zipBoolOr {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) :
    ∀ (idx : Nat) (xs ys : Exps),
      monomEvalAt env idx (zipBoolOr xs ys) =
        monomEvalAt env idx xs * monomEvalAt env idx ys
  | idx, [], ys => by
    simp [zipBoolOr, monomEvalAt, monomEvalAt_multilinearize env hbool idx ys]
    grind
  | idx, x :: xs, [] => by
    simp only [zipBoolOr]
    rw [monomEvalAt_multilinearize env hbool idx (x :: xs)]
    simp [monomEvalAt]
    grind
  | idx, x :: xs, y :: ys => by
    simp only [zipBoolOr, monomEvalAt]
    rw [rpow_collapseExp (env idx) (hbool idx) (x + y)]
    rw [rpow_add (env idx) x y]
    rw [monomEvalAt_zipBoolOr env hbool (idx + 1) xs ys]
    grind

/-! ## 5. Multivariate polynomial reduction and Macaulay refutation soundness -/

/-- Multivariate polynomial as a list of `(coefficient, exponent_vector)` terms. -/
abbrev MvPoly (R : Type u) := List (R × Exps)

/-- Evaluate a multivariate polynomial at `env : Nat -> R`. -/
def mvEval {R : Type u} [CommRing R] (env : Nat → R) : MvPoly R → R
  | [] => 0
  | (c, es) :: rest => c * monomEval env es + mvEval env rest

/-- Insert or accumulate `(c, es)` into a deduplicated multilinear polynomial. -/
def insertTerm {R : Type u} [CommRing R] (c : R) (es : Exps) : MvPoly R → MvPoly R
  | [] => [(c, es)]
  | (c', es') :: rest =>
    if es == es' then
      (c + c', es') :: rest
    else
      (c', es') :: insertTerm c es rest

/-- Reduce an arbitrary multivariate polynomial modulo `{b_i^2 = b_i}` to a
    deduplicated squarefree multilinear polynomial (`per-variable degree <= 1`). -/
def mvMultilinearize {R : Type u} [CommRing R] : MvPoly R → MvPoly R
  | [] => []
  | (c, es) :: rest => insertTerm c (multilinearizeExps es) (mvMultilinearize rest)

theorem mvEval_insertTerm {R : Type u} [CommRing R]
    (env : Nat → R) (c : R) (es : Exps) (P : MvPoly R) :
    mvEval env (insertTerm c es P) = c * monomEval env es + mvEval env P := by
  induction P with
  | nil =>
    simp [insertTerm, mvEval]
  | cons term rest ih =>
    rcases term with ⟨c', es'⟩
    by_cases h : (es == es') = true
    · have heq : es = es' := LawfulBEq.eq_of_beq h
      simp only [insertTerm, h, ite_true, mvEval]
      rw [heq]
      grind
    · simp only [insertTerm, h, Bool.false_eq_true, ite_false, mvEval, ih]
      grind

theorem insertTerm_preserves_multilinear {R : Type u} [CommRing R]
    (c : R) (es : Exps) (hes : isMultilinearExps es) (P : MvPoly R)
    (hP : ∀ t ∈ P, isMultilinearExps t.2) :
    ∀ t ∈ insertTerm c es P, isMultilinearExps t.2 := by
  induction P with
  | nil =>
    intro t ht
    simp only [insertTerm, List.mem_singleton] at ht
    subst ht
    exact hes
  | cons term rest ih =>
    rcases term with ⟨c', es'⟩
    intro t ht
    simp only [insertTerm] at ht
    by_cases h : (es == es') = true
    · simp only [h, ite_true, List.mem_cons] at ht
      rcases ht with rfl | hrest
      · exact hP (c', es') (List.mem_cons_self ..)
      · exact hP t (List.mem_cons_of_mem _ hrest)
    · simp only [h, Bool.false_eq_true, ite_false, List.mem_cons] at ht
      rcases ht with rfl | hrest
      · exact hP (c', es') (List.mem_cons_self ..)
      · exact ih (fun t' ht' => hP t' (List.mem_cons_of_mem _ ht')) t hrest

/-- Main structural theorem: `mvMultilinearize P` is squarefree multilinear
    (`<= 1` in every bit variable). -/
theorem mvMultilinearize_isMultilinear {R : Type u} [CommRing R] (P : MvPoly R) :
    ∀ t ∈ mvMultilinearize P, isMultilinearExps t.2 := by
  induction P with
  | nil =>
    intro t ht
    cases ht
  | cons term rest ih =>
    rcases term with ⟨c, es⟩
    simp only [mvMultilinearize]
    exact insertTerm_preserves_multilinear c (multilinearizeExps es)
      (multilinearizeExps_isMultilinear es) (mvMultilinearize rest) ih

/-- Main evaluation theorem: `mvMultilinearize P` agrees identically with `P`
    on every Boolean assignment `env : Nat -> R` (`env i * env i = env i`). -/
theorem mvEval_mvMultilinearize {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) (P : MvPoly R) :
    mvEval env (mvMultilinearize P) = mvEval env P := by
  induction P with
  | nil => rfl
  | cons term rest ih =>
    rcases term with ⟨c, es⟩
    simp only [mvMultilinearize, mvEval, mvEval_insertTerm,
      monomEval_multilinearize env hbool es, ih]

/-- Polynomial addition and multiplication on `MvPoly R`. -/
def mvScaleMonom {R : Type u} [CommRing R] (c : R) (es : Exps) : MvPoly R → MvPoly R
  | [] => []
  | (c', es') :: rest => (c * c', zipBoolOr es es') :: mvScaleMonom c es rest

def mvMulBool {R : Type u} [CommRing R] : MvPoly R → MvPoly R → MvPoly R
  | [], _ => []
  | (c, es) :: rest, Q => mvScaleMonom c es Q ++ mvMulBool rest Q

theorem mvEval_append {R : Type u} [CommRing R] (env : Nat → R) (P Q : MvPoly R) :
    mvEval env (P ++ Q) = mvEval env P + mvEval env Q := by
  induction P with
  | nil => simp [mvEval]; grind
  | cons term rest ih =>
    rcases term with ⟨c, es⟩
    simp only [List.cons_append, mvEval, ih]
    grind

theorem mvEval_mvScaleMonom {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) (c : R) (es : Exps) (Q : MvPoly R) :
    mvEval env (mvScaleMonom c es Q) = (c * monomEval env es) * mvEval env Q := by
  induction Q with
  | nil => simp [mvScaleMonom, mvEval]; grind
  | cons term rest ih =>
    rcases term with ⟨c', es'⟩
    simp only [mvScaleMonom, mvEval, ih]
    have hmul : monomEval env (zipBoolOr es es') = monomEval env es * monomEval env es' :=
      monomEvalAt_zipBoolOr env hbool 0 es es'
    rw [hmul]
    grind

theorem mvEval_mvMulBool {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env) (P Q : MvPoly R) :
    mvEval env (mvMulBool P Q) = mvEval env P * mvEval env Q := by
  induction P with
  | nil => simp [mvMulBool, mvEval]; grind
  | cons term rest ih =>
    rcases term with ⟨c, es⟩
    simp only [mvMulBool, mvEval, mvEval_append, mvEval_mvScaleMonom env hbool c es Q, ih]
    grind

/-- Evaluate a Macaulay combination `sum_l H_l * F_l` modulo Boolean reduction. -/
def macaulayComb {R : Type u} [CommRing R] : List (MvPoly R × MvPoly R) → MvPoly R
  | [] => []
  | (H, F) :: rest => mvMultilinearize (mvMulBool H F ++ macaulayComb rest)

theorem mvEval_macaulayComb_zero_on_roots {R : Type u} [CommRing R]
    (env : Nat → R) (hbool : isBoolEnv env)
    (pairs : List (MvPoly R × MvPoly R))
    (hroots : ∀ p ∈ pairs, mvEval env p.2 = 0) :
    mvEval env (macaulayComb pairs) = 0 := by
  induction pairs with
  | nil => rfl
  | cons pair rest ih =>
    rcases pair with ⟨H, F⟩
    simp only [macaulayComb]
    rw [mvEval_mvMultilinearize env hbool, mvEval_append, mvEval_mvMulBool env hbool]
    have hF : mvEval env F = 0 := hroots (H, F) (List.mem_cons_self ..)
    have hrest : mvEval env (macaulayComb rest) = 0 :=
      ih (fun p hp => hroots p (List.mem_cons_of_mem _ hp))
    rw [hF, hrest]
    grind

/-- Soundness of Boolean-Macaulay UNSAT refutation: if a Boolean-reduced Macaulay
    combination `macaulayComb pairs` evaluates identically to `1` on Boolean inputs
    (e.g., equals the constant polynomial `[(1, [])]`) in a nontrivial ring `(1 : R) != 0`,
    then the system `{F_l = 0}` has no Boolean solution. -/
theorem boolean_macaulay_refutation_sound {R : Type u} [CommRing R]
    (hne : (1 : R) ≠ 0)
    (pairs : List (MvPoly R × MvPoly R))
    (hrefute : ∀ env : Nat → R, isBoolEnv env → mvEval env (macaulayComb pairs) = 1) :
    ¬ ∃ env : Nat → R, isBoolEnv env ∧ ∀ p ∈ pairs, mvEval env p.2 = 0 := by
  intro ⟨env, hbool, hroots⟩
  have h1 : mvEval env (macaulayComb pairs) = 1 := hrefute env hbool
  have h0 : mvEval env (macaulayComb pairs) = 0 :=
    mvEval_macaulayComb_zero_on_roots env hbool pairs hroots
  rw [h1] at h0
  exact hne h0

end BooleanMacaulay
