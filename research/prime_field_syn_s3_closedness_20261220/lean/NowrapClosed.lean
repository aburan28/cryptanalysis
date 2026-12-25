/-!
# NowrapClosed: Variable-multiplication closure implies monomial and polynomial ideal closure

Core Lean 4 (`v4.34.1`, zero external dependencies, `0 sorry`, standard axioms only).

Formalizes the algebraic criterion behind the SYN-S3 no-wrap closedness screen:
if a subspace `W` of the polynomial evaluation algebra over a commutative ring `R`
is closed under multiplication by every coordinate variable `x_i` (`i : Fin n`),
then `W` is closed under multiplication by every monomial (proved by induction on
monomial degree) and hence by every polynomial (so `W` is an ideal).
-/

namespace NowrapClosed

/-- Minimal commutative ring with `0` and `1` (core Lean 4, zero external imports). -/
class CommRing (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  mul : R → R → R
  neg : R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  zero_add : ∀ a : R, add zero a = a
  add_comm : ∀ a b : R, add a b = add b a
  add_left_neg : ∀ a : R, add (neg a) a = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : R, mul one a = a
  mul_one : ∀ a : R, mul a one = a
  mul_comm : ∀ a b : R, mul a b = mul b a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)
  zero_mul : ∀ a : R, mul zero a = zero

section EvalAlgebra

variable {R : Type u} [CommRing R] {n : Nat}

/-- Evaluation functions on `Fin n → R` (the coordinate ring of `R^n`). -/
abbrev EvalFn (n : Nat) (R : Type u) := (Fin n → R) → R

def fnZero : EvalFn n R := fun _ => CommRing.zero
def fnOne : EvalFn n R := fun _ => CommRing.one
def fnAdd (f g : EvalFn n R) : EvalFn n R := fun pt => CommRing.add (f pt) (g pt)
def fnMul (f g : EvalFn n R) : EvalFn n R := fun pt => CommRing.mul (f pt) (g pt)
def fnSmul (c : R) (f : EvalFn n R) : EvalFn n R := fun pt => CommRing.mul c (f pt)
def coord (i : Fin n) : EvalFn n R := fun pt => pt i

theorem fnMul_assoc (f g h : EvalFn n R) :
    fnMul (fnMul f g) h = fnMul f (fnMul g h) := by
  funext pt
  exact CommRing.mul_assoc (f pt) (g pt) (h pt)

theorem fnOne_mul (f : EvalFn n R) :
    fnMul fnOne f = f := by
  funext pt
  exact CommRing.one_mul (f pt)

theorem fnZero_mul (f : EvalFn n R) :
    fnMul fnZero f = fnZero := by
  funext pt
  exact CommRing.zero_mul (f pt)

theorem fnAdd_mul (f g h : EvalFn n R) :
    fnMul (fnAdd f g) h = fnAdd (fnMul f h) (fnMul g h) := by
  funext pt
  exact CommRing.right_distrib (f pt) (g pt) (h pt)

theorem fnSmul_mul (c : R) (f g : EvalFn n R) :
    fnMul (fnSmul c f) g = fnSmul c (fnMul f g) := by
  funext pt
  exact CommRing.mul_assoc c (f pt) (g pt)

/-- An `R`-linear subspace of `EvalFn n R`. -/
structure Subspace (n : Nat) (R : Type u) [CommRing R] where
  mem : EvalFn n R → Prop
  zero_mem : mem fnZero
  add_mem : ∀ {f g}, mem f → mem g → mem (fnAdd f g)
  smul_mem : ∀ (c : R) {f}, mem f → mem (fnSmul c f)

/-- A subspace `W` is variable-closed if multiplying by every `x_i` preserves `W`. -/
def VarClosed (W : Subspace n R) : Prop :=
  ∀ (i : Fin n) {f : EvalFn n R}, W.mem f → W.mem (fnMul (coord i) f)

/-- A monomial represented as a word (list) of variable indices; its length is its degree. -/
def monoEval : List (Fin n) → EvalFn n R
  | [] => fnOne
  | i :: rest => fnMul (coord i) (monoEval rest)

/-- Main Lemma (induction on monomial degree `m.length`):
    if `W` is closed under multiplication by every variable `x_i`,
    then `W` is closed under multiplication by every monomial `m`. -/
theorem varClosed_imp_monoClosed
    (W : Subspace n R) (hvc : VarClosed W) :
    ∀ (m : List (Fin n)) {f : EvalFn n R}, W.mem f → W.mem (fnMul (monoEval m) f)
  | [], _, hf => by
      simp only [monoEval, fnOne_mul]
      exact hf
  | i :: rest, f, hf => by
      simp only [monoEval]
      rw [fnMul_assoc]
      exact hvc i (varClosed_imp_monoClosed W hvc rest hf)

/-- A polynomial represented as a finite list of `(coefficient, monomial)` terms. -/
abbrev Poly (n : Nat) (R : Type u) := List (R × List (Fin n))

def polyEval : Poly n R → EvalFn n R
  | [] => fnZero
  | (c, m) :: rest => fnAdd (fnSmul c (monoEval m)) (polyEval rest)

/-- Main Theorem: if a subspace `W` is closed under multiplication by every
    coordinate variable `x_i`, then `W` is closed under multiplication by every
    polynomial `P` (i.e. `W` is an ideal of the polynomial evaluation algebra). -/
theorem varClosed_imp_ideal
    (W : Subspace n R) (hvc : VarClosed W) :
    ∀ (P : Poly n R) {f : EvalFn n R}, W.mem f → W.mem (fnMul (polyEval P) f)
  | [], _, _ => by
      simp only [polyEval, fnZero_mul]
      exact W.zero_mem
  | (c, m) :: rest, f, hf => by
      simp only [polyEval]
      rw [fnAdd_mul, fnSmul_mul]
      have hTerm : W.mem (fnSmul c (fnMul (monoEval m) f)) :=
        W.smul_mem c (varClosed_imp_monoClosed W hvc m hf)
      have hRest : W.mem (fnMul (polyEval rest) f) :=
        varClosed_imp_ideal W hvc rest hf
      exact W.add_mem hTerm hRest

/-- Power of a single coordinate variable `x_i^k`. -/
def varPow (i : Fin n) : Nat → EvalFn n R
  | 0 => fnOne
  | k + 1 => fnMul (coord i) (varPow i k)

/-- Corollary: variable-closed subspaces are closed under multiplication by any power `x_i^k`. -/
theorem varClosed_imp_powClosed
    (W : Subspace n R) (hvc : VarClosed W) (i : Fin n) :
    ∀ (k : Nat) {f : EvalFn n R}, W.mem f → W.mem (fnMul (varPow i k) f)
  | 0, _, hf => by
      simp only [varPow, fnOne_mul]
      exact hf
  | k + 1, f, hf => by
      simp only [varPow]
      rw [fnMul_assoc]
      exact hvc i (varClosed_imp_powClosed W hvc i k hf)

end EvalAlgebra

#print axioms varClosed_imp_monoClosed
#print axioms varClosed_imp_ideal
#print axioms varClosed_imp_powClosed

end NowrapClosed
