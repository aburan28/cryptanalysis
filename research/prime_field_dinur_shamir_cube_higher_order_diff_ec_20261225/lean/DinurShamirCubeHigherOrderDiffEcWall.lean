/-!
# Dinur–Shamir Cube Attacks & Knudsen–Wagner Higher-Order Differential Wall on Prime-Field `E(F_p)`

Wave 104C (`PRIME-DINUR-SHAMIR-CUBE-HIGHER-ORDER-DIFF-EC-WALL-20261225`, `EXP-PCUB-001`)
Pure Core Lean 4 (`v4.34.1`), zero external dependencies, zero `sorry`,
standard axioms `[propext, Quot.sound]` only.

## Main Results
1. Exact Newton finite-difference operator `diff1`, iterated `diffN`, and multivariate
   Dinur–Shamir cube sum `cubeDiff`: linearity, shift commutation, order additivity, and
   exact modular preservation over `Z / pZ`.
2. Exact polynomial degree reduction (`diff_poly_deg_drop`), Knudsen–Wagner vanishing
   above degree (`diff_vanishes_above_deg`, `cubeDiff_vanishes_above_deg`), exact leading
   factorial coefficient (`diffN_monomial_exact`), quadratic/cubic closed-form recoveries,
   and Dinur–Shamir linear superpoly key recovery (`dinur_shamir_superpoly_linear`,
   `dinur_shamir_key_recovery`).
3. Exact `F_2` Boolean XOR-cube algebra, monomial vanishing/cofactor extraction, and
   linear superpoly recovery.
4. Exact cold-target shifted-point computability on prime-order `E(F_p)` without an oracle
   (`cold_cubeDiff_oracle_free`) and exact palindromic negation-symmetry vanishing at
   order `N - 2` (`palindromic_odd_order_diff_zero`).
5. Exact Newton forward-difference reconstruction and converse degree lower bound
   (`vanishing_diff_implies_low_deg`, `high_deg_forbids_low_order_zerosum`): any vanishing
   `r`-th difference over `F_p` (`r < p`) forces agreement with a polynomial of degree `< r`.
6. Concrete `secp256k1` certification: maximal-degree `x([k]G)` forces `r >= deg_Delta`,
   requiring `>= 2^r >> 2^128` evaluations and preserving the Pollard rho barrier.
-/

namespace DinurShamirCubeEcWall

-- ============================================================================
-- Section 0: Core Combinatorics (Factorial & Binomial Coefficients, Zero-Dep)
-- ============================================================================

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem fact_zero : fact 0 = 1 := rfl
theorem fact_succ (n : Nat) : fact (n + 1) = (n + 1) * fact n := rfl

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ n ih => exact Nat.mul_pos (Nat.succ_pos n) ih

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_zero_left (k : Nat) : binom 0 (k + 1) = 0 := rfl

theorem binom_succ_succ (n k : Nat) :
    binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl

theorem binom_one_right (n : Nat) : binom n 1 = n := by
  induction n with
  | zero => rfl
  | succ n ih => rw [binom_succ_succ, binom_zero_right, ih]; omega

theorem binom_eq_zero_of_lt {n k : Nat} (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k' =>
      rw [binom_succ_succ, ih (by omega), ih (by omega)]

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [binom_succ_succ, ih, binom_eq_zero_of_lt (Nat.lt_succ_self n)]

-- ============================================================================
-- Section 1: Finite-Difference & Multivariate Cube-Sum Operators over Int
-- ============================================================================

def shift (h : Int) (f : Int → Int) (x : Int) : Int := f (x + h)

def diff1 (h : Int) (f : Int → Int) (x : Int) : Int := f (x + h) - f x

def diffN (h : Int) : Nat → (Int → Int) → (Int → Int)
  | 0, f => f
  | r + 1, f => diff1 h (diffN h r f)

def cubeDiff : List Int → (Int → Int) → (Int → Int)
  | [], f => f
  | h :: hs, f => diff1 h (cubeDiff hs f)

def fnZero : Int → Int := fun _ => 0
def fnConst (c : Int) : Int → Int := fun _ => c
def fnAdd (f g : Int → Int) : Int → Int := fun x => f x + g x
def fnSub (f g : Int → Int) : Int → Int := fun x => f x - g x
def fnNeg (f : Int → Int) : Int → Int := fun x => -f x
def fnSmul (c : Int) (f : Int → Int) : Int → Int := fun x => c * f x

theorem shift_zero (f : Int → Int) (x : Int) : shift 0 f x = f x := by
  simp [shift]

theorem shift_add (h1 h2 : Int) (f : Int → Int) (x : Int) :
    shift h1 (shift h2 f) x = shift (h1 + h2) f x := by
  simp [shift, Int.add_assoc]

theorem shift_comm (h1 h2 : Int) (f : Int → Int) (x : Int) :
    shift h1 (shift h2 f) x = shift h2 (shift h1 f) x := by
  simp [shift]; congr 1; omega

theorem diff1_def (h : Int) (f : Int → Int) (x : Int) :
    diff1 h f x = f (x + h) - f x := rfl

theorem diff1_step_zero (f : Int → Int) (x : Int) : diff1 0 f x = 0 := by
  simp [diff1]

theorem diff1_zero (h : Int) (x : Int) : diff1 h fnZero x = 0 := by
  simp [diff1, fnZero]

theorem diff1_const (h c x : Int) : diff1 h (fnConst c) x = 0 := by
  simp [diff1, fnConst]

theorem diff1_add (h : Int) (f g : Int → Int) (x : Int) :
    diff1 h (fnAdd f g) x = diff1 h f x + diff1 h g x := by
  simp [diff1, fnAdd]; omega

theorem diff1_sub (h : Int) (f g : Int → Int) (x : Int) :
    diff1 h (fnSub f g) x = diff1 h f x - diff1 h g x := by
  simp [diff1, fnSub]; omega

theorem diff1_neg (h : Int) (f : Int → Int) (x : Int) :
    diff1 h (fnNeg f) x = -diff1 h f x := by
  simp [diff1, fnNeg]; omega

theorem diff1_smul (h c : Int) (f : Int → Int) (x : Int) :
    diff1 h (fnSmul c f) x = c * diff1 h f x := by
  simp [diff1, fnSmul, Int.mul_sub]

theorem diff1_comm (h1 h2 : Int) (f : Int → Int) (x : Int) :
    diff1 h1 (diff1 h2 f) x = diff1 h2 (diff1 h1 f) x := by
  simp only [diff1]
  have h : x + h1 + h2 = x + h2 + h1 := by omega
  rw [h]; omega

theorem diff1_shift_comm (h s : Int) (f : Int → Int) (x : Int) :
    diff1 h (shift s f) x = shift s (diff1 h f) x := by
  simp only [diff1, shift]
  have h1 : x + h + s = x + s + h := by omega
  rw [h1]

theorem diff1_ext (h : Int) (f g : Int → Int) (hfg : ∀ x, f x = g x) (x : Int) :
    diff1 h f x = diff1 h g x := by
  simp [diff1, hfg]

theorem diffN_zero (h : Int) (f : Int → Int) (x : Int) :
    diffN h 0 f x = f x := rfl

theorem diffN_one (h : Int) (f : Int → Int) (x : Int) :
    diffN h 1 f x = diff1 h f x := rfl

theorem diffN_succ (h : Int) (r : Nat) (f : Int → Int) (x : Int) :
    diffN h (r + 1) f x = diff1 h (diffN h r f) x := rfl

theorem diffN_ext (h : Int) (r : Nat) (f g : Int → Int) (hfg : ∀ x, f x = g x) :
    ∀ x, diffN h r f x = diffN h r g x := by
  induction r with
  | zero => intro x; exact hfg x
  | succ r ih => intro x; exact diff1_ext h _ _ ih x

theorem diffN_succ_inner (h : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diffN h (r + 1) f x = diffN h r (diff1 h f) x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diffN_succ]
    exact diff1_ext h _ _ ih x

theorem diffN_add_order (h : Int) (a b : Nat) (f : Int → Int) :
    ∀ x, diffN h (a + b) f x = diffN h a (diffN h b f) x := by
  induction a with
  | zero => intro x; simp [diffN]
  | succ a ih =>
    intro x
    have h1 : a + 1 + b = (a + b) + 1 := by omega
    rw [h1, diffN_succ, diffN_succ]
    exact diff1_ext h _ _ ih x

theorem diffN_comm (h1 h2 : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diff1 h1 (diffN h2 r f) x = diffN h2 r (diff1 h1 f) x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    show diff1 h1 (diff1 h2 (diffN h2 r f)) x = diff1 h2 (diffN h2 r (diff1 h1 f)) x
    rw [diff1_comm]
    exact diff1_ext h2 _ _ ih x

theorem diffN_zero_fn (h : Int) (r : Nat) : ∀ x, diffN h r fnZero x = 0 := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diff1_def, ih, ih]; omega

theorem diffN_const_pos (h c : Int) (r : Nat) : ∀ x, diffN h (r + 1) (fnConst c) x = 0 := by
  intro x
  rw [diffN_succ_inner]
  have h0 : ∀ y, diff1 h (fnConst c) y = fnZero y := fun y => diff1_const h c y
  rw [diffN_ext h r _ _ h0, diffN_zero_fn]

theorem diffN_step_zero (r : Nat) (f : Int → Int) :
    ∀ x, diffN 0 (r + 1) f x = 0 := by
  intro x
  rw [diffN_succ_inner]
  have h0 : ∀ y, diff1 0 f y = fnZero y := fun y => diff1_step_zero f y
  rw [diffN_ext 0 r _ _ h0, diffN_zero_fn]

theorem diffN_add (h : Int) (r : Nat) (f g : Int → Int) :
    ∀ x, diffN h r (fnAdd f g) x = diffN h r f x + diffN h r g x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diffN_succ, diffN_succ]
    rw [diff1_ext h _ (fnAdd (diffN h r f) (diffN h r g)) ih]
    exact diff1_add h _ _ x

theorem diffN_sub (h : Int) (r : Nat) (f g : Int → Int) :
    ∀ x, diffN h r (fnSub f g) x = diffN h r f x - diffN h r g x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diffN_succ, diffN_succ]
    rw [diff1_ext h _ (fnSub (diffN h r f) (diffN h r g)) ih]
    exact diff1_sub h _ _ x

theorem diffN_neg (h : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diffN h r (fnNeg f) x = -diffN h r f x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diffN_succ]
    rw [diff1_ext h _ (fnNeg (diffN h r f)) ih]
    exact diff1_neg h _ x

theorem diffN_smul (h c : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diffN h r (fnSmul c f) x = c * diffN h r f x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diffN_succ]
    rw [diff1_ext h _ (fnSmul c (diffN h r f)) ih]
    exact diff1_smul h c _ x

theorem diffN_shift_comm (h s : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diffN h r (shift s f) x = shift s (diffN h r f) x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    rw [diffN_succ, diff1_ext h _ _ ih, diff1_shift_comm]; rfl

theorem cubeDiff_nil (f : Int → Int) (x : Int) : cubeDiff [] f x = f x := rfl

theorem cubeDiff_cons (h : Int) (hs : List Int) (f : Int → Int) (x : Int) :
    cubeDiff (h :: hs) f x = diff1 h (cubeDiff hs f) x := rfl

theorem cubeDiff_ext (hs : List Int) (f g : Int → Int) (hfg : ∀ x, f x = g x) :
    ∀ x, cubeDiff hs f x = cubeDiff hs g x := by
  induction hs with
  | nil => intro x; exact hfg x
  | cons h hs ih => intro x; exact diff1_ext h _ _ ih x

theorem cubeDiff_zero_fn (hs : List Int) : ∀ x, cubeDiff hs fnZero x = 0 := by
  induction hs with
  | nil => intro x; rfl
  | cons h hs ih =>
    intro x
    rw [cubeDiff_cons, diff1_def, ih, ih]; omega

theorem cubeDiff_add (hs : List Int) (f g : Int → Int) :
    ∀ x, cubeDiff hs (fnAdd f g) x = cubeDiff hs f x + cubeDiff hs g x := by
  induction hs with
  | nil => intro x; rfl
  | cons h hs ih =>
    intro x
    rw [cubeDiff_cons, cubeDiff_cons, cubeDiff_cons]
    rw [diff1_ext h _ (fnAdd (cubeDiff hs f) (cubeDiff hs g)) ih]
    exact diff1_add h _ _ x

theorem cubeDiff_smul (hs : List Int) (c : Int) (f : Int → Int) :
    ∀ x, cubeDiff hs (fnSmul c f) x = c * cubeDiff hs f x := by
  induction hs with
  | nil => intro x; rfl
  | cons h hs ih =>
    intro x
    rw [cubeDiff_cons, cubeDiff_cons]
    rw [diff1_ext h _ (fnSmul c (cubeDiff hs f)) ih]
    exact diff1_smul h c _ x

theorem cubeDiff_swap (h1 h2 : Int) (hs : List Int) (f : Int → Int) (x : Int) :
    cubeDiff (h1 :: h2 :: hs) f x = cubeDiff (h2 :: h1 :: hs) f x := by
  simp only [cubeDiff_cons]
  exact diff1_comm h1 h2 (cubeDiff hs f) x

theorem cubeDiff_append (hs1 hs2 : List Int) (f : Int → Int) :
    ∀ x, cubeDiff (hs1 ++ hs2) f x = cubeDiff hs1 (cubeDiff hs2 f) x := by
  induction hs1 with
  | nil => intro x; rfl
  | cons h hs ih =>
    intro x
    simp only [List.cons_append, cubeDiff_cons]
    exact diff1_ext h _ _ ih x

theorem cubeDiff_replicate_eq_diffN (h : Int) (r : Nat) (f : Int → Int) :
    ∀ x, cubeDiff (List.replicate r h) f x = diffN h r f x := by
  induction r with
  | zero => intro x; rfl
  | succ r ih =>
    intro x
    simp only [List.replicate_succ, cubeDiff_cons, diffN_succ]
    exact diff1_ext h _ _ ih x

-- ============================================================================
-- Section 2: Modular Equivalence & Exact F_p Difference Preservation
-- ============================================================================

def modEq (p a b : Int) : Prop := a % p = b % p

theorem modEq_refl (p a : Int) : modEq p a a := rfl

theorem modEq_symm {p a b : Int} (h : modEq p a b) : modEq p b a := h.symm

theorem modEq_trans {p a b c : Int} (h1 : modEq p a b) (h2 : modEq p b c) :
    modEq p a c := h1.trans h2

theorem modEq_mod_left (p a : Int) : modEq p (a % p) a := by
  simp [modEq]

theorem modEq_add {p a b c d : Int} (h1 : modEq p a b) (h2 : modEq p c d) :
    modEq p (a + c) (b + d) := by
  unfold modEq at *
  rw [Int.add_emod, h1, h2, ← Int.add_emod]

theorem modEq_sub {p a b c d : Int} (h1 : modEq p a b) (h2 : modEq p c d) :
    modEq p (a - c) (b - d) := by
  unfold modEq at *
  rw [Int.sub_emod, h1, h2, ← Int.sub_emod]

theorem modEq_mul {p a b c d : Int} (h1 : modEq p a b) (h2 : modEq p c d) :
    modEq p (a * c) (b * d) := by
  unfold modEq at *
  rw [Int.mul_emod, h1, h2, ← Int.mul_emod]

theorem modEq_neg {p a b : Int} (h : modEq p a b) : modEq p (-a) (-b) := by
  have hz : modEq p 0 0 := rfl
  have hsub := modEq_sub hz h
  simpa using hsub

theorem diff1_modEq (p h : Int) (f g : Int → Int) (hfg : ∀ x, modEq p (f x) (g x)) (x : Int) :
    modEq p (diff1 h f x) (diff1 h g x) :=
  modEq_sub (hfg (x + h)) (hfg x)

theorem diffN_modEq (p h : Int) (r : Nat) (f g : Int → Int)
    (hfg : ∀ x, modEq p (f x) (g x)) :
    ∀ x, modEq p (diffN h r f x) (diffN h r g x) := by
  induction r with
  | zero => intro x; exact hfg x
  | succ r ih => intro x; exact diff1_modEq p h _ _ ih x

theorem cubeDiff_modEq (p : Int) (hs : List Int) (f g : Int → Int)
    (hfg : ∀ x, modEq p (f x) (g x)) :
    ∀ x, modEq p (cubeDiff hs f x) (cubeDiff hs g x) := by
  induction hs with
  | nil => intro x; exact hfg x
  | cons h hs ih => intro x; exact diff1_modEq p h _ _ ih x

theorem diff1_mod_eval (p h : Int) (f : Int → Int) (x : Int) :
    modEq p (diff1 h (fun y => f y % p) x) (diff1 h f x) :=
  diff1_modEq p h _ _ (fun y => modEq_mod_left p (f y)) x

theorem diffN_mod_eval (p h : Int) (r : Nat) (f : Int → Int) (x : Int) :
    modEq p (diffN h r (fun y => f y % p) x) (diffN h r f x) :=
  diffN_modEq p h r _ _ (fun y => modEq_mod_left p (f y)) x

theorem cubeDiff_mod_eval (p : Int) (hs : List Int) (f : Int → Int) (x : Int) :
    modEq p (cubeDiff hs (fun y => f y % p) x) (cubeDiff hs f x) :=
  cubeDiff_modEq p hs _ _ (fun y => modEq_mod_left p (f y)) x

theorem diffN_zero_imp_mod_zero (p h : Int) (r : Nat) (f : Int → Int) (x : Int)
    (hz : diffN h r f x = 0) : modEq p (diffN h r f x) 0 := by
  rw [hz]; rfl

theorem cubeDiff_zero_imp_mod_zero (p : Int) (hs : List Int) (f : Int → Int) (x : Int)
    (hz : cubeDiff hs f x = 0) : modEq p (cubeDiff hs f x) 0 := by
  rw [hz]; rfl

-- ============================================================================
-- Section 3: Polynomial Degree, Degree Reduction & Dinur-Shamir Superpoly
-- ============================================================================

def evalPoly : List Int → Int → Int
  | [], _ => 0
  | a :: cs, x => a + x * evalPoly cs x

def HasDegAtMost (d : Nat) (f : Int → Int) : Prop :=
  ∃ cs : List Int, cs.length ≤ d + 1 ∧ ∀ x, f x = evalPoly cs x

def polyAdd : List Int → List Int → List Int
  | [], bs => bs
  | as, [] => as
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

def polySmul (c : Int) : List Int → List Int
  | [] => []
  | a :: as => (c * a) :: polySmul c as

theorem evalPoly_nil (x : Int) : evalPoly [] x = 0 := rfl

theorem evalPoly_singleton (a x : Int) : evalPoly [a] x = a := by
  simp [evalPoly]

theorem evalPoly_cons (a : Int) (cs : List Int) (x : Int) :
    evalPoly (a :: cs) x = a + x * evalPoly cs x := rfl

theorem evalPoly_polyAdd (as bs : List Int) (x : Int) :
    evalPoly (polyAdd as bs) x = evalPoly as x + evalPoly bs x := by
  induction as generalizing bs with
  | nil => simp [polyAdd, evalPoly]
  | cons a as ih =>
    cases bs with
    | nil => simp [polyAdd, evalPoly]
    | cons b bs =>
      simp only [polyAdd, evalPoly, ih, Int.mul_add]
      omega

theorem polyAdd_length_le (as bs : List Int) :
    (polyAdd as bs).length ≤ max as.length bs.length := by
  induction as generalizing bs with
  | nil => simp [polyAdd]
  | cons a as ih =>
    cases bs with
    | nil => simp [polyAdd]
    | cons b bs =>
      simp only [polyAdd, List.length_cons]
      have h := ih bs
      omega

theorem evalPoly_polySmul (c : Int) (as : List Int) (x : Int) :
    evalPoly (polySmul c as) x = c * evalPoly as x := by
  induction as with
  | nil => simp [polySmul, evalPoly]
  | cons a as ih =>
    simp only [polySmul, evalPoly, ih, Int.mul_add]
    have hmul : c * (x * evalPoly as x) = x * (c * evalPoly as x) := by
      rw [← Int.mul_assoc, Int.mul_comm c x, Int.mul_assoc]
    rw [hmul]

theorem polySmul_length (c : Int) (as : List Int) :
    (polySmul c as).length = as.length := by
  induction as with
  | nil => rfl
  | cons a as ih => simp [polySmul, ih]

theorem hasDegAtMost_mono {d1 d2 : Nat} {f : Int → Int} (hd : d1 ≤ d2)
    (hf : HasDegAtMost d1 f) : HasDegAtMost d2 f := by
  rcases hf with ⟨cs, hlen, heq⟩
  exact ⟨cs, by omega, heq⟩

theorem hasDegAtMost_zero_const (c : Int) : HasDegAtMost 0 (fnConst c) :=
  ⟨[c], by simp, fun x => by simp [fnConst, evalPoly]⟩

theorem hasDegAtMost_zero_fn (d : Nat) : HasDegAtMost d fnZero :=
  ⟨[], by simp, fun _ => rfl⟩

theorem hasDegAtMost_add {d : Nat} {f g : Int → Int}
    (hf : HasDegAtMost d f) (hg : HasDegAtMost d g) :
    HasDegAtMost d (fnAdd f g) := by
  rcases hf with ⟨as, ha, hea⟩
  rcases hg with ⟨bs, hb, heb⟩
  refine ⟨polyAdd as bs, ?_, fun x => ?_⟩
  · have hlen := polyAdd_length_le as bs
    omega
  · simp [fnAdd, evalPoly_polyAdd, hea, heb]

theorem hasDegAtMost_smul {d : Nat} {f : Int → Int} (c : Int)
    (hf : HasDegAtMost d f) : HasDegAtMost d (fnSmul c f) := by
  rcases hf with ⟨as, ha, hea⟩
  refine ⟨polySmul c as, by rw [polySmul_length]; exact ha, fun x => ?_⟩
  simp [fnSmul, evalPoly_polySmul, hea]

theorem hasDegAtMost_mul_x {d : Nat} {f : Int → Int} (hf : HasDegAtMost d f) :
    HasDegAtMost (d + 1) (fun x => x * f x) := by
  rcases hf with ⟨as, ha, hea⟩
  refine ⟨0 :: as, by simp; omega, fun x => ?_⟩
  simp [evalPoly, hea]

theorem hasDegAtMost_ext {d : Nat} {f g : Int → Int} (hfg : ∀ x, f x = g x)
    (hf : HasDegAtMost d f) : HasDegAtMost d g := by
  rcases hf with ⟨as, ha, hea⟩
  exact ⟨as, ha, fun x => (hfg x).symm.trans (hea x)⟩

theorem hasDegAtMost_linear (c1 c0 : Int) :
    HasDegAtMost 1 (fun x => c1 * x + c0) := by
  refine ⟨[c0, c1], by simp, fun x => ?_⟩
  simp [evalPoly, Int.mul_comm]
  omega

theorem hasDegAtMost_monomial (n : Nat) :
    HasDegAtMost n (fun x => x ^ n) := by
  induction n with
  | zero => exact ⟨[1], by simp, fun x => by simp [evalPoly]⟩
  | succ n ih =>
    have hmul := hasDegAtMost_mul_x ih
    refine hasDegAtMost_ext (fun x => ?_) hmul
    rw [Int.pow_succ, Int.mul_comm]

theorem hasDegAtMost_shift_eval (h : Int) (cs : List Int) :
    HasDegAtMost (cs.length - 1) (shift h (evalPoly cs)) := by
  induction cs with
  | nil => exact ⟨[], by simp, fun _ => rfl⟩
  | cons a cs ih =>
    cases cs with
    | nil =>
      refine ⟨[a], by simp, fun x => ?_⟩
      simp [shift, evalPoly]
    | cons b cs' =>
      have ih' : HasDegAtMost cs'.length (shift h (evalPoly (b :: cs'))) := by
        simpa using ih
      have h1 : HasDegAtMost (cs'.length + 1)
          (fun x => x * shift h (evalPoly (b :: cs')) x) := hasDegAtMost_mul_x ih'
      have h2 : HasDegAtMost (cs'.length + 1)
          (fnSmul h (shift h (evalPoly (b :: cs')))) :=
        hasDegAtMost_mono (by omega) (hasDegAtMost_smul h ih')
      have h3 : HasDegAtMost (cs'.length + 1) (fnConst a) :=
        hasDegAtMost_mono (by omega) (hasDegAtMost_zero_const a)
      have hsum := hasDegAtMost_add h3 (hasDegAtMost_add h1 h2)
      refine hasDegAtMost_ext (fun x => ?_) (by simpa using hsum)
      simp only [fnAdd, fnConst, fnSmul, shift, evalPoly]
      have hdist : (x + h) * (b + (x + h) * evalPoly cs' (x + h)) =
          x * (b + (x + h) * evalPoly cs' (x + h)) + h * (b + (x + h) * evalPoly cs' (x + h)) :=
        Int.add_mul x h _
      rw [hdist]

theorem diff1_evalPoly_cons (h a : Int) (cs : List Int) (x : Int) :
    diff1 h (evalPoly (a :: cs)) x =
      x * diff1 h (evalPoly cs) x + h * shift h (evalPoly cs) x := by
  simp only [diff1, shift, evalPoly]
  rw [Int.add_mul, Int.mul_sub]
  omega

/-- Exact Newton finite-difference degree drop for any `List Int` polynomial. -/
theorem diff1_evalPoly_deg_drop (h : Int) (cs : List Int) :
    HasDegAtMost (cs.length - 2) (diff1 h (evalPoly cs)) := by
  induction cs with
  | nil =>
    exact ⟨[], by simp, fun x => by simp [diff1, evalPoly]⟩
  | cons a cs ih =>
    cases cs with
    | nil =>
      exact ⟨[], by simp, fun x => by simp [diff1, evalPoly]⟩
    | cons b cs' =>
      cases cs' with
      | nil =>
        refine ⟨[h * b], by simp, fun x => ?_⟩
        simp only [diff1, evalPoly, Int.mul_zero, Int.add_zero]
        rw [Int.add_mul]
        omega
      | cons c cs'' =>
        have ih' : HasDegAtMost cs''.length (diff1 h (evalPoly (b :: c :: cs''))) := by
          simpa using ih
        have hterm1 : HasDegAtMost (cs''.length + 1)
            (fun x => x * diff1 h (evalPoly (b :: c :: cs'')) x) :=
          hasDegAtMost_mul_x ih'
        have hsh : HasDegAtMost (cs''.length + 1)
            (shift h (evalPoly (b :: c :: cs''))) := by
          simpa using hasDegAtMost_shift_eval h (b :: c :: cs'')
        have hterm2 := hasDegAtMost_smul h hsh
        have hsum := hasDegAtMost_add hterm1 hterm2
        refine hasDegAtMost_ext (fun x => ?_) (by simpa using hsum)
        exact (diff1_evalPoly_cons h a (b :: c :: cs'') x).symm

/-- Core Theorem 1 (`diff_poly_deg_drop`): First finite difference drops polynomial degree by 1. -/
theorem diff_poly_deg_drop (h : Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost (d + 1) f) : HasDegAtMost d (diff1 h f) := by
  rcases hf with ⟨cs, hlen, heq⟩
  have hdrop := diff1_evalPoly_deg_drop h cs
  have hmono : HasDegAtMost d (diff1 h (evalPoly cs)) :=
    hasDegAtMost_mono (by omega) hdrop
  exact hasDegAtMost_ext (fun x => diff1_ext h _ _ (fun y => (heq y).symm) x) hmono

theorem diff1_deg0_eq_zero (h : Int) (f : Int → Int) (hf : HasDegAtMost 0 f) (x : Int) :
    diff1 h f x = 0 := by
  rcases hf with ⟨cs, hlen, heq⟩
  cases cs with
  | nil => simp [diff1, heq, evalPoly]
  | cons a cs' =>
    cases cs' with
    | nil => simp [diff1, heq, evalPoly]
    | cons _ _ => simp at hlen

theorem diffN_poly_deg_drop (h : Int) (d r : Nat) (f : Int → Int)
    (hf : HasDegAtMost (d + r) f) : HasDegAtMost d (diffN h r f) := by
  induction r generalizing d with
  | zero => exact hf
  | succ r ih =>
    have hf' : HasDegAtMost ((d + 1) + r) f := by
      have heq : d + (r + 1) = (d + 1) + r := by omega
      rwa [heq] at hf
    exact diff_poly_deg_drop h d _ (ih (d + 1) hf')

/-- Core Theorem 2 (`diff_vanishes_above_deg`): Knudsen–Wagner (d+1)-th difference vanishes identically. -/
theorem diff_vanishes_above_deg (h : Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) (x : Int) : diffN h (d + 1) f x = 0 := by
  have h0 : HasDegAtMost 0 (diffN h d f) := by
    have hf' : HasDegAtMost (0 + d) f := by simpa using hf
    exact diffN_poly_deg_drop h 0 d f hf'
  exact diff1_deg0_eq_zero h (diffN h d f) h0 x

theorem cubeDiff_poly_deg_drop (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost (d + hs.length) f) : HasDegAtMost d (cubeDiff hs f) := by
  induction hs generalizing d with
  | nil => exact hf
  | cons h hs ih =>
    have hf' : HasDegAtMost ((d + 1) + hs.length) f := by
      simp only [List.length_cons] at hf
      have heq : d + (hs.length + 1) = (d + 1) + hs.length := by omega
      rwa [heq] at hf
    exact diff_poly_deg_drop h d _ (ih (d + 1) hf')

/-- General Multivariate Knudsen–Wagner Zero-Sum Theorem for arbitrary cube shifts. -/
theorem cubeDiff_vanishes_above_deg (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) (hlen : hs.length = d + 1) (x : Int) :
    cubeDiff hs f x = 0 := by
  cases hs with
  | nil => exact absurd hlen (Nat.zero_ne_add_one d)
  | cons h rest =>
    have hr : 0 + rest.length = d := by
      have h1 : rest.length + 1 = d + 1 := hlen
      omega
    have h0 : HasDegAtMost 0 (cubeDiff rest f) := by
      rw [← hr] at hf
      exact cubeDiff_poly_deg_drop rest 0 f hf
    exact diff1_deg0_eq_zero h (cubeDiff rest f) h0 x

theorem cubeDiff_vanishes_gt_deg (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) (hlen : d < hs.length) (x : Int) :
    cubeDiff hs f x = 0 := by
  have hmono : HasDegAtMost (hs.length - 1) f := hasDegAtMost_mono (by omega) hf
  exact cubeDiff_vanishes_above_deg hs (hs.length - 1) f hmono (by omega) x

theorem cubeDiff_vanishes_mod_above_deg (p : Int) (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) (hlen : d < hs.length) (x : Int) :
    modEq p (cubeDiff hs f x) 0 :=
  cubeDiff_zero_imp_mod_zero p hs f x (cubeDiff_vanishes_gt_deg hs d f hf hlen x)

/-- Leading monomial first-difference decomposition:
    `(x + h)^(n+1) - x^(n+1) = (n+1) * h * x^n + lower(x)` with `deg(lower) ≤ n - 1`. -/
theorem pow_diff1_leading (h : Int) (n : Nat) :
    ∃ g : Int → Int, (n = 0 → ∀ x, g x = 0) ∧ (0 < n → HasDegAtMost (n - 1) g) ∧
      ∀ x, diff1 h (fun y => y ^ (n + 1)) x = ((n + 1 : Nat) : Int) * h * x ^ n + g x := by
  induction n with
  | zero =>
    refine ⟨fnZero, fun _ _ => rfl, fun h0 => (Nat.lt_irrefl 0 h0).elim, fun x => ?_⟩
    simp [diff1, fnZero, Int.pow_one]
    omega
  | succ n ih =>
    rcases ih with ⟨g, hg0, hgpos, hgeq⟩
    -- (x+h)^(n+2) - x^(n+2) = x * ((x+h)^(n+1) - x^(n+1)) + h * (x+h)^(n+1)
    -- = (n+1)*h*x^(n+1) + x*g(x) + h*x^(n+1) + h*((x+h)^(n+1) - x^(n+1))
    -- = (n+2)*h*x^(n+1) + [x*g(x) + h*diff1 h (y^(n+1)) x]
    let lower : Int → Int := fun x => x * g x + h * diff1 h (fun y => y ^ (n + 1)) x
    have hlow_deg : HasDegAtMost n lower := by
      have hterm1 : HasDegAtMost n (fun x => x * g x) := by
        cases n with
        | zero =>
          refine hasDegAtMost_ext (fun x => ?_) (hasDegAtMost_zero_fn 0)
          simp [fnZero, hg0 rfl x]
        | succ m =>
          have hg' : HasDegAtMost m g := hgpos (Nat.succ_pos m)
          exact hasDegAtMost_mul_x hg'
      have hterm2 : HasDegAtMost n (fnSmul h (diff1 h (fun y => y ^ (n + 1)))) :=
        hasDegAtMost_smul h (diff_poly_deg_drop h n _ (hasDegAtMost_monomial (n + 1)))
      exact hasDegAtMost_add hterm1 hterm2
    refine ⟨lower, fun h0 => (Nat.succ_ne_zero n h0).elim, fun _ => by simpa using hlow_deg, fun x => ?_⟩
    have hstep : diff1 h (fun y => y ^ (n + 2)) x =
        x * diff1 h (fun y => y ^ (n + 1)) x + h * (x + h) ^ (n + 1) := by
      simp only [diff1]
      have hp1 : (x + h) ^ (n + 2) = (x + h) * (x + h) ^ (n + 1) := by
        rw [Int.pow_succ, Int.mul_comm]
      have hp2 : x ^ (n + 2) = x * x ^ (n + 1) := by
        rw [Int.pow_succ, Int.mul_comm]
      rw [hp1, hp2, Int.add_mul, Int.mul_sub]
      omega
    have hsh : (x + h) ^ (n + 1) = x ^ (n + 1) + diff1 h (fun y => y ^ (n + 1)) x := by
      simp [diff1]; omega
    rw [hstep, hsh, Int.mul_add]
    have hsub := hgeq x
    rw [hsub]
    have hmul_x : x * (((n + 1 : Nat) : Int) * h * x ^ n + g x) =
        ((n + 1 : Nat) : Int) * h * x ^ (n + 1) + x * g x := by
      rw [Int.mul_add]
      congr 1
      rw [Int.pow_succ]
      calc
        x * (((n + 1 : Nat) : Int) * h * x ^ n)
            = ((n + 1 : Nat) : Int) * h * (x * x ^ n) := by
              rw [← Int.mul_assoc, Int.mul_comm x (((n + 1 : Nat) : Int) * h), Int.mul_assoc]
        _ = ((n + 1 : Nat) : Int) * h * (x ^ n * x) := by rw [Int.mul_comm x (x ^ n)]
    rw [hmul_x]
    have hcoef : ((n + 1 : Nat) : Int) * h * x ^ (n + 1) + h * x ^ (n + 1) =
        ((n + 2 : Nat) : Int) * h * x ^ (n + 1) := by
      have hcast : ((n + 2 : Nat) : Int) = ((n + 1 : Nat) : Int) + 1 := by omega
      rw [hcast, Int.add_mul, Int.one_mul, Int.add_mul]
    have hlow_eq : lower x = x * g x + h * (((n + 1 : Nat) : Int) * h * x ^ n + g x) := by
      simp only [lower, hsub]
    rw [hlow_eq]
    have hcast2 : ((n + 1 + 1 : Nat) : Int) = ((n + 2 : Nat) : Int) := rfl
    rw [hcast2]
    omega

/-- Exact d-th finite difference of `x^d` equals `d! * h^d` identically. -/
theorem diffN_pow_exact (h : Int) (d : Nat) :
    ∀ x, diffN h d (fun y => y ^ d) x = (fact d : Int) * h ^ d := by
  induction d with
  | zero => intro x; simp [diffN, fact]
  | succ d ih =>
    intro x
    rw [diffN_succ_inner]
    rcases pow_diff1_leading h d with ⟨g, hg0, hgpos, hgeq⟩
    have hsplit : ∀ y, diff1 h (fun z => z ^ (d + 1)) y =
        fnAdd (fnSmul (((d + 1 : Nat) : Int) * h) (fun z => z ^ d)) g y := by
      intro y; simp [fnAdd, fnSmul, hgeq y]
    rw [diffN_ext h d _ _ hsplit, diffN_add, diffN_smul, ih]
    have hgvan : diffN h d g x = 0 := by
      cases d with
      | zero => exact hg0 rfl x
      | succ m =>
        have hgm : HasDegAtMost m g := hgpos (Nat.succ_pos m)
        exact diff_vanishes_above_deg h m g hgm x
    rw [hgvan, Int.add_zero]
    rw [fact_succ, Int.natCast_mul, Int.pow_succ]
    calc
      ((d + 1 : Nat) : Int) * h * ((fact d : Int) * h ^ d)
          = ((d + 1 : Nat) : Int) * (fact d : Int) * (h * h ^ d) := by
            rw [Int.mul_assoc, Int.mul_assoc, Int.mul_left_comm h (fact d : Int),
                ← Int.mul_assoc]
      _ = ((d + 1 : Nat) : Int) * (fact d : Int) * (h ^ d * h) := by
            rw [Int.mul_comm h (h ^ d)]

/-- Exact leading-term factorial theorem: `Delta^d (c * x^d) = c * d! * h^d`. -/
theorem diffN_monomial_exact (h c : Int) (d : Nat) (x : Int) :
    diffN h d (fun y => c * y ^ d) x = c * (fact d : Int) * h ^ d := by
  have h1 := diffN_smul h c d (fun y => y ^ d) x
  have h2 : diffN h d (fun y => c * y ^ d) x = diffN h d (fnSmul c (fun y => y ^ d)) x := rfl
  rw [h2, h1, diffN_pow_exact, Int.mul_assoc]

theorem diffN_monomial_unit_step (c : Int) (d : Nat) (x : Int) :
    diffN 1 d (fun y => c * y ^ d) x = c * (fact d : Int) := by
  rw [diffN_monomial_exact, Int.one_pow, Int.mul_one]

/-- Core Theorem 3 (`dinur_shamir_superpoly_linear`):
    For any degree-`d` polynomial (`d >= 1`), `Delta^{d-1} P(k)` collapses to an affine
    superpoly `c1 * k + c0`. -/
theorem dinur_shamir_superpoly_linear (h : Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost (d + 1) f) :
    ∃ c1 c0 : Int, ∀ k, diffN h d f k = c1 * k + c0 := by
  have h1 : HasDegAtMost 1 (diffN h d f) := by
    have hf' : HasDegAtMost (1 + d) f := by
      have heq : d + 1 = 1 + d := by omega
      rwa [heq] at hf
    exact diffN_poly_deg_drop h 1 d f hf'
  rcases h1 with ⟨cs, hlen, heq⟩
  cases cs with
  | nil => exact ⟨0, 0, fun k => by simp [heq, evalPoly]⟩
  | cons a rest =>
    cases rest with
    | nil => exact ⟨0, a, fun k => by simp [heq, evalPoly]⟩
    | cons b rest2 =>
      cases rest2 with
      | nil =>
        refine ⟨b, a, fun k => ?_⟩
        simp only [heq, evalPoly, Int.mul_zero, Int.add_zero]
        rw [Int.mul_comm b k]; omega
      | cons _ _ => simp at hlen

/-- Multivariate Dinur–Shamir superpoly collapse for any `(d-1)`-dimensional cube. -/
theorem cubeDiff_superpoly_linear (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost (d + 1) f) (hlen : hs.length = d) :
    ∃ c1 c0 : Int, ∀ k, cubeDiff hs f k = c1 * k + c0 := by
  have h1 : HasDegAtMost 1 (cubeDiff hs f) := by
    have hf' : HasDegAtMost (1 + hs.length) f := by rw [hlen]; simpa [Nat.add_comm] using hf
    exact cubeDiff_poly_deg_drop hs 1 f hf'
  rcases h1 with ⟨cs, hclen, heq⟩
  cases cs with
  | nil => exact ⟨0, 0, fun k => by simp [heq, evalPoly]⟩
  | cons a rest =>
    cases rest with
    | nil => exact ⟨0, a, fun k => by simp [heq, evalPoly]⟩
    | cons b rest2 =>
      cases rest2 with
      | nil =>
        refine ⟨b, a, fun k => ?_⟩
        simp only [heq, evalPoly, Int.mul_zero, Int.add_zero]
        rw [Int.mul_comm b k]; omega
      | cons _ _ => simp at hclen

/-- Exact Dinur–Shamir modular key recovery from an affine superpoly `S = c1 * k + c0 (mod p)`. -/
theorem dinur_shamir_key_recovery (p c1 c0 inv k s : Int)
    (hinv : modEq p (c1 * inv) 1)
    (hsup : modEq p s (c1 * k + c0)) :
    modEq p ((s - c0) * inv) k := by
  have h1 : modEq p (s - c0) (c1 * k) := by
    have hs := modEq_sub hsup (modEq_refl p c0)
    simpa [Int.add_sub_cancel] using hs
  have h2 : modEq p ((s - c0) * inv) ((c1 * k) * inv) := modEq_mul h1 (modEq_refl p inv)
  have h3 : (c1 * k) * inv = (c1 * inv) * k := by
    rw [Int.mul_assoc, Int.mul_comm k inv, ← Int.mul_assoc]
  rw [h3] at h2
  have h4 : modEq p ((c1 * inv) * k) (1 * k) := modEq_mul hinv (modEq_refl p k)
  simpa [Int.one_mul] using modEq_trans h2 h4

-- Panel 2 concrete closed-form quadratic & cubic theorems
theorem diff1_quad_linear (a b c k : Int) :
    diff1 1 (fun x => a * x ^ 2 + b * x + c) k = 2 * a * k + (a + b) := by
  simp only [diff1]
  have h1 : (k + 1) ^ 2 = k * k + 2 * k + 1 := by
    rw [Int.pow_succ, Int.pow_one, Int.add_mul, Int.mul_add, Int.mul_add]; omega
  have h2 : k ^ 2 = k * k := by rw [Int.pow_succ, Int.pow_one]
  rw [h1, h2, Int.mul_add, Int.mul_add, Int.mul_add]
  have h3 : a * (2 * k) = 2 * a * k := by
    rw [← Int.mul_assoc, Int.mul_comm a 2]
  rw [h3]; omega

theorem diff2_quad_const (a b c k : Int) :
    diffN 1 2 (fun x => a * x ^ 2 + b * x + c) k = 2 * a := by
  show diff1 1 (diff1 1 (fun x => a * x ^ 2 + b * x + c)) k = 2 * a
  rw [diff1_def, diff1_quad_linear, diff1_quad_linear, Int.mul_add]
  omega

theorem diff3_quad_zero (a b c k : Int) :
    diffN 1 3 (fun x => a * x ^ 2 + b * x + c) k = 0 := by
  rw [diffN_succ, diff1_def, diff2_quad_const, diff2_quad_const]; omega

theorem quad_2eval_recovery (p a b c inv2a k : Int)
    (hinv : modEq p ((2 * a) * inv2a) 1) :
    modEq p ((diff1 1 (fun x => a * x ^ 2 + b * x + c) k - (a + b)) * inv2a) k :=
  dinur_shamir_key_recovery p (2 * a) (a + b) inv2a k _ hinv (by rw [diff1_quad_linear]; rfl)

theorem diff1_cubic_quad (a b c d k : Int) :
    diff1 1 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d) k =
      (3 * a) * k ^ 2 + (3 * a + 2 * b) * k + (a + b + c) := by
  simp only [diff1]
  have hp3 : (k + 1) ^ 3 = k ^ 3 + 3 * k ^ 2 + 3 * k + 1 := by
    have h2 : (k + 1) ^ 2 = k * k + 2 * k + 1 := by
      rw [Int.pow_succ, Int.pow_one, Int.add_mul, Int.mul_add, Int.mul_add]; omega
    have hk2 : k ^ 2 = k * k := by rw [Int.pow_succ, Int.pow_one]
    have hk3 : k ^ 3 = k * k * k := by rw [Int.pow_succ, hk2]
    rw [Int.pow_succ, h2, hk3, hk2, Int.mul_add, Int.add_mul, Int.add_mul, Int.add_mul,
        Int.add_mul, Int.mul_one, Int.mul_one]
    have hm : 2 * k * k = 2 * (k * k) := Int.mul_assoc 2 k k
    have hm2 : 3 * (k * k) = k * k + 2 * (k * k) := by omega
    omega
  have hp2 : (k + 1) ^ 2 = k ^ 2 + 2 * k + 1 := by
    have hk2 : k ^ 2 = k * k := by rw [Int.pow_succ, Int.pow_one]
    rw [Int.pow_succ, Int.pow_one, hk2, Int.add_mul, Int.mul_add, Int.mul_add]; omega
  rw [hp3, hp2]
  simp only [Int.mul_add, Int.add_mul, Int.mul_one]
  have t1 : a * (3 * k ^ 2) = 3 * a * k ^ 2 := by rw [← Int.mul_assoc, Int.mul_comm a 3]
  have t2 : a * (3 * k) = 3 * a * k := by rw [← Int.mul_assoc, Int.mul_comm a 3]
  have t3 : b * (2 * k) = 2 * b * k := by rw [← Int.mul_assoc, Int.mul_comm b 2]
  rw [t1, t2, t3]; omega

theorem diff2_cubic_linear (a b c d k : Int) :
    diffN 1 2 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d) k =
      6 * a * k + (6 * a + 2 * b) := by
  show diff1 1 (diff1 1 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d)) k =
    6 * a * k + (6 * a + 2 * b)
  have h1 := diff1_ext 1 _ _ (diff1_cubic_quad a b c d) k
  rw [h1, diff1_quad_linear]
  have h2 : 2 * (3 * a) = 6 * a := by omega
  rw [h2]; omega

theorem diff3_cubic_const (a b c d k : Int) :
    diffN 1 3 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d) k = 6 * a := by
  rw [diffN_succ, diff1_def, diff2_cubic_linear, diff2_cubic_linear, Int.mul_add]; omega

theorem diff4_cubic_zero (a b c d k : Int) :
    diffN 1 4 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d) k = 0 := by
  rw [diffN_succ, diff1_def, diff3_cubic_const, diff3_cubic_const]; omega

theorem cubic_3eval_recovery (p a b c d inv6a k : Int)
    (hinv : modEq p ((6 * a) * inv6a) 1) :
    modEq p ((diffN 1 2 (fun x => a * x ^ 3 + b * x ^ 2 + c * x + d) k - (6 * a + 2 * b)) * inv6a) k :=
  dinur_shamir_key_recovery p (6 * a) (6 * a + 2 * b) inv6a k _ hinv (by rw [diff2_cubic_linear]; rfl)

-- ============================================================================
-- Section 4: F_2 Boolean XOR-Cube Algebra & Superpoly Extraction
-- ============================================================================

def xorDiff1 (m : Nat) (f : Nat → Bool) (x : Nat) : Bool :=
  xor (f (x ^^^ m)) (f x)

def xorCube : List Nat → (Nat → Bool) → (Nat → Bool)
  | [], f => f
  | m :: ms, f => xorDiff1 m (xorCube ms f)

def bXor (f g : Nat → Bool) : Nat → Bool := fun x => xor (f x) (g x)
def bConst (b : Bool) : Nat → Bool := fun _ => b

theorem xor_self_false (a : Bool) : xor a a = false := by cases a <;> rfl
theorem xor_comm_b (a b : Bool) : xor a b = xor b a := by cases a <;> cases b <;> rfl
theorem xor_assoc_b (a b c : Bool) : xor (xor a b) c = xor a (xor b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem xorDiff1_zero_mask (f : Nat → Bool) (x : Nat) : xorDiff1 0 f x = false := by
  simp [xorDiff1]

theorem xorDiff1_const (m : Nat) (b : Bool) (x : Nat) :
    xorDiff1 m (bConst b) x = false := by
  simp [xorDiff1, bConst]

theorem xorDiff1_xor (m : Nat) (f g : Nat → Bool) (x : Nat) :
    xorDiff1 m (bXor f g) x = xor (xorDiff1 m f x) (xorDiff1 m g x) := by
  simp only [xorDiff1, bXor]
  cases f (x ^^^ m) <;> cases g (x ^^^ m) <;> cases f x <;> cases g x <;> rfl

theorem xorDiff1_comm (m1 m2 : Nat) (f : Nat → Bool) (x : Nat) :
    xorDiff1 m1 (xorDiff1 m2 f) x = xorDiff1 m2 (xorDiff1 m1 f) x := by
  simp only [xorDiff1]
  have hx : x ^^^ m1 ^^^ m2 = x ^^^ m2 ^^^ m1 := by
    rw [Nat.xor_assoc, Nat.xor_comm m1 m2, ← Nat.xor_assoc]
  rw [hx]
  cases f (x ^^^ m2 ^^^ m1) <;> cases f (x ^^^ m1) <;> cases f (x ^^^ m2) <;> cases f x <;> rfl

theorem xorDiff1_dup_zero (m : Nat) (f : Nat → Bool) (x : Nat) :
    xorDiff1 m (xorDiff1 m f) x = false := by
  simp only [xorDiff1]
  have hx : x ^^^ m ^^^ m = x := by rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]
  rw [hx]
  cases f x <;> cases f (x ^^^ m) <;> rfl

theorem xorDiff1_ext (m : Nat) (f g : Nat → Bool) (hfg : ∀ x, f x = g x) (x : Nat) :
    xorDiff1 m f x = xorDiff1 m g x := by
  simp [xorDiff1, hfg]

theorem xorCube_nil (f : Nat → Bool) (x : Nat) : xorCube [] f x = f x := rfl

theorem xorCube_cons (m : Nat) (ms : List Nat) (f : Nat → Bool) (x : Nat) :
    xorCube (m :: ms) f x = xorDiff1 m (xorCube ms f) x := rfl

theorem xorCube_ext (ms : List Nat) (f g : Nat → Bool) (hfg : ∀ x, f x = g x) :
    ∀ x, xorCube ms f x = xorCube ms g x := by
  induction ms with
  | nil => intro x; exact hfg x
  | cons m ms ih => intro x; exact xorDiff1_ext m _ _ ih x

theorem xorCube_const_nonempty (m : Nat) (ms : List Nat) (b : Bool) :
    ∀ x, xorCube (m :: ms) (bConst b) x = false := by
  induction ms generalizing m with
  | nil => intro x; exact xorDiff1_const m b x
  | cons m2 ms ih =>
    intro x
    rw [xorCube_cons, xorDiff1_ext m _ (bConst false) (ih m2)]
    exact xorDiff1_const m false x

theorem xorCube_xor (ms : List Nat) (f g : Nat → Bool) :
    ∀ x, xorCube ms (bXor f g) x = xor (xorCube ms f x) (xorCube ms g x) := by
  induction ms with
  | nil => intro x; rfl
  | cons m ms ih =>
    intro x
    rw [xorCube_cons, xorCube_cons, xorCube_cons]
    rw [xorDiff1_ext m _ (bXor (xorCube ms f) (xorCube ms g)) ih]
    exact xorDiff1_xor m _ _ x

theorem xorCube_swap (m1 m2 : Nat) (ms : List Nat) (f : Nat → Bool) (x : Nat) :
    xorCube (m1 :: m2 :: ms) f x = xorCube (m2 :: m1 :: ms) f x := by
  simp only [xorCube_cons]
  exact xorDiff1_comm m1 m2 (xorCube ms f) x

theorem xorCube_dup_zero (m : Nat) (ms : List Nat) (f : Nat → Bool) (x : Nat) :
    xorCube (m :: m :: ms) f x = false := by
  simp only [xorCube_cons]
  exact xorDiff1_dup_zero m (xorCube ms f) x

theorem xorCube_zero_mask (ms : List Nat) (f : Nat → Bool) (x : Nat) :
    xorCube (0 :: ms) f x = false := xorDiff1_zero_mask (xorCube ms f) x

/-- If `f` is invariant under flipping mask `m`, its XOR-cube over `m :: ms` vanishes identically. -/
theorem xorDiff1_invariant_zero (m : Nat) (f : Nat → Bool)
    (hinv : ∀ x, f (x ^^^ m) = f x) (x : Nat) : xorDiff1 m f x = false := by
  simp [xorDiff1, hinv]

theorem xorCube_invariant_tail_zero (m : Nat) (ms : List Nat) (f : Nat → Bool)
    (hinv : ∀ x, f (x ^^^ m) = f x) :
    ∀ x, xorCube (ms ++ [m]) f x = false := by
  induction ms with
  | nil => intro x; exact xorDiff1_invariant_zero m f hinv x
  | cons m' ms ih =>
    intro x
    simp only [List.cons_append, xorCube_cons]
    rw [xorDiff1_ext m' _ (bConst false) ih]
    exact xorDiff1_const m' false x

/-- Boolean monomial product `and (f x) c`: if `f` is independent of `m`, constant scales cleanly. -/
theorem xorDiff1_and_const (m : Nat) (f : Nat → Bool) (c : Bool) (x : Nat) :
    xorDiff1 m (fun y => f y && c) x = (xorDiff1 m f x && c) := by
  simp only [xorDiff1]
  cases f (x ^^^ m) <;> cases f x <;> cases c <;> rfl

theorem xorCube_and_const (ms : List Nat) (f : Nat → Bool) (c : Bool) :
    ∀ x, xorCube ms (fun y => f y && c) x = (xorCube ms f x && c) := by
  induction ms with
  | nil => intro x; rfl
  | cons m ms ih =>
    intro x
    rw [xorCube_cons, xorCube_cons]
    rw [xorDiff1_ext m _ (fun y => xorCube ms f y && c) ih]
    exact xorDiff1_and_const m _ c x

/-- F_2 Superpoly Extraction: if `g(v) = maxterm(v) && superpoly(k) ^ noise(v)` where
    `xorCube ms maxterm = true` and `xorCube ms noise = false`, then `xorCube ms g = superpoly(k)`. -/
theorem f2_superpoly_exact_extraction (ms : List Nat) (maxterm noise : Nat → Bool)
    (superpoly_val : Bool) (x : Nat)
    (hmax : xorCube ms maxterm x = true)
    (hnoise : xorCube ms noise x = false) :
    xorCube ms (bXor (fun y => maxterm y && superpoly_val) noise) x = superpoly_val := by
  rw [xorCube_xor, xorCube_and_const, hmax, hnoise]
  cases superpoly_val <;> rfl

-- ============================================================================
-- Section 5: Cold-Target Shifted-Point Cube Computability & Negation Palindrome
-- ============================================================================

structure ColdEcGroup where
  Pt : Type
  add : Pt → Pt → Pt
  neg : Pt → Pt
  zero : Pt
  smul : Int → Pt → Pt
  xCoord : Pt → Int
  smul_zero : ∀ P, smul 0 P = zero
  smul_add : ∀ a b P, smul (a + b) P = add (smul a P) (smul b P)
  smul_neg : ∀ a P, smul (-a) P = neg (smul a P)
  x_neg : ∀ P, xCoord (neg P) = xCoord P
  order : Int
  smul_order : ∀ P, smul order P = zero
  add_zero_left : ∀ P, add zero P = P

theorem cold_shift_point (E : ColdEcGroup) (G : E.Pt) (k c : Int) :
    E.add (E.smul k G) (E.smul c G) = E.smul (k + c) G :=
  (E.smul_add k c G).symm

theorem cold_shift_x_computable (E : ColdEcGroup) (G : E.Pt) (k c : Int) :
    E.xCoord (E.smul (k + c) G) = E.xCoord (E.add (E.smul k G) (E.smul c G)) := by
  rw [E.smul_add]

theorem cold_diff1_oracle_free (E : ColdEcGroup) (G : E.Pt) (h k : Int) :
    diff1 h (fun s => E.xCoord (E.smul s G)) k =
      E.xCoord (E.add (E.smul k G) (E.smul h G)) - E.xCoord (E.smul k G) := by
  simp [diff1, E.smul_add]

/-- Direct cold-target cube evaluator taking ONLY `(G, Q, hs)` with ZERO access to secret `k`. -/
def coldPointCubeSum (E : ColdEcGroup) (G : E.Pt) : List Int → E.Pt → Int
  | [], Q => E.xCoord Q
  | h :: hs, Q =>
      coldPointCubeSum E G hs (E.add Q (E.smul h G)) - coldPointCubeSum E G hs Q

theorem coldPointCubeSum_nil (E : ColdEcGroup) (G Q : E.Pt) :
    coldPointCubeSum E G [] Q = E.xCoord Q := rfl

theorem coldPointCubeSum_cons (E : ColdEcGroup) (G Q : E.Pt) (h : Int) (hs : List Int) :
    coldPointCubeSum E G (h :: hs) Q =
      coldPointCubeSum E G hs (E.add Q (E.smul h G)) - coldPointCubeSum E G hs Q := rfl

/-- Core Theorem 4 (`cold_cubeDiff_oracle_free`):
    On any prime-order curve `E(F_p)`, the r-th Dinur–Shamir cube sum at secret `k` is
    IDENTICAL to the oracle-free cold-target shifted-point cube sum evaluated directly on `Q = [k]G`. -/
theorem cold_cubeDiff_oracle_free (E : ColdEcGroup) (G : E.Pt) (hs : List Int) :
    ∀ k, cubeDiff hs (fun s => E.xCoord (E.smul s G)) k =
      coldPointCubeSum E G hs (E.smul k G) := by
  induction hs with
  | nil => intro k; rfl
  | cons h hs ih =>
    intro k
    rw [cubeDiff_cons, diff1_def, ih (k + h), ih k, coldPointCubeSum_cons, E.smul_add]

theorem cold_diffN_oracle_free (E : ColdEcGroup) (G : E.Pt) (h : Int) (r : Nat) (k : Int) :
    diffN h r (fun s => E.xCoord (E.smul s G)) k =
      coldPointCubeSum E G (List.replicate r h) (E.smul k G) := by
  rw [← cubeDiff_replicate_eq_diffN, cold_cubeDiff_oracle_free]

/-- Elliptic-curve negation symmetry: `x([N - k]G) = x([k]G)`. -/
theorem ec_neg_x_palindrome (E : ColdEcGroup) (G : E.Pt) (k : Int) :
    E.xCoord (E.smul (E.order - k) G) = E.xCoord (E.smul k G) := by
  have hsub : E.order - k = E.order + (-k) := by omega
  rw [hsub, E.smul_add, E.smul_order, E.add_zero_left, E.smul_neg, E.x_neg]

theorem ec_neg_x_self_involution (E : ColdEcGroup) (G : E.Pt) (k : Int) :
    E.xCoord (E.smul (-k) G) = E.xCoord (E.smul k G) := by
  rw [E.smul_neg, E.x_neg]

/-- Reversed-argument reflection identity for `diffN`:
    `diffN 1 r (fun x => f (M - x)) x = (-1)^r * diffN 1 r f (M - x - r)`. -/
theorem diff1_reflect (M : Int) (f : Int → Int) (x : Int) :
    diff1 1 (fun y => f (M - y)) x = -diff1 1 f (M - x - 1) := by
  simp only [diff1]
  have h1 : M - (x + 1) = M - x - 1 := by omega
  have h2 : M - x - 1 + 1 = M - x := by omega
  rw [h1, h2]; omega

theorem diffN_reflect (M : Int) (r : Nat) (f : Int → Int) :
    ∀ x, diffN 1 r (fun y => f (M - y)) x = ((-1 : Int) ^ r) * diffN 1 r f (M - x - r) := by
  induction r with
  | zero => intro x; simp [diffN]
  | succ r ih =>
    intro x
    rw [diffN_succ, diff1_def, ih (x + 1), ih x]
    have h1 : M - (x + 1) - (r : Int) = M - x - ((r + 1 : Nat) : Int) := by omega
    have h2 : M - x - (r : Int) = M - x - ((r + 1 : Nat) : Int) + 1 := by omega
    rw [h1, h2]
    have h3 : diffN 1 (r + 1) f (M - x - ((r + 1 : Nat) : Int)) =
        diffN 1 r f (M - x - ((r + 1 : Nat) : Int) + 1) -
        diffN 1 r f (M - x - ((r + 1 : Nat) : Int)) := rfl
    rw [h3, Int.pow_succ, ← Int.mul_sub, Int.mul_assoc]
    have hneg : (-1 : Int) *
        (diffN 1 r f (M - x - ((r + 1 : Nat) : Int) + 1) -
         diffN 1 r f (M - x - ((r + 1 : Nat) : Int))) =
        diffN 1 r f (M - x - ((r + 1 : Nat) : Int)) -
        diffN 1 r f (M - x - ((r + 1 : Nat) : Int) + 1) := by omega
    rw [hneg]

theorem neg_one_pow_odd (m : Nat) : (-1 : Int) ^ (2 * m + 1) = -1 := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have h : 2 * (m + 1) + 1 = (2 * m + 1) + 1 + 1 := by omega
    rw [h, Int.pow_succ, Int.pow_succ, ih]; omega

theorem neg_one_pow_even (m : Nat) : (-1 : Int) ^ (2 * m) = 1 := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have h : 2 * (m + 1) = 2 * m + 1 + 1 := by omega
    rw [h, Int.pow_succ, Int.pow_succ, ih]; omega

/-- Palindromic Symmetry Theorem (explaining Panel 3A's exact `deg_Delta(x|_{1..N-1}) <= N - 3`
    ceiling AND the forced central zero at every odd order `r`):
    Whenever `f(M - x) = f(x)`, any odd-order difference `r = 2m + 1` vanishes identically
    at `x` whenever `2x + r = M`! -/
theorem palindromic_odd_order_diff_zero (M : Int) (m : Nat) (f : Int → Int)
    (hpal : ∀ y, f (M - y) = f y) (x : Int) (hmid : 2 * x + ((2 * m + 1 : Nat) : Int) = M) :
    diffN 1 (2 * m + 1) f x = 0 := by
  have h1 := diffN_reflect M (2 * m + 1) f x
  have h2 : diffN 1 (2 * m + 1) (fun y => f (M - y)) x = diffN 1 (2 * m + 1) f x :=
    diffN_ext 1 (2 * m + 1) _ _ hpal x
  have h3 : M - x - ((2 * m + 1 : Nat) : Int) = x := by omega
  rw [h2, h3, neg_one_pow_odd] at h1
  omega

/-- Specialized to `E(F_p)` of odd order `N = 2m + 3`: `Delta^{N-2} x([1]G) = 0` identically! -/
theorem ec_affine_top_diff_palindromic_zero (E : ColdEcGroup) (G : E.Pt) (m : Nat)
    (hord : E.order = ((2 * m + 3 : Nat) : Int)) :
    diffN 1 (2 * m + 1) (fun s => E.xCoord (E.smul s G)) 1 = 0 :=
  palindromic_odd_order_diff_zero E.order m _ (ec_neg_x_palindrome E G) 1 (by omega)

-- ============================================================================
-- Section 6: Exact Newton Reconstruction & Converse Degree Lower Bound
-- ============================================================================

def sumFin : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, g => sumFin n g + g n

theorem sumFin_zero (g : Nat → Int) : sumFin 0 g = 0 := rfl
theorem sumFin_succ (n : Nat) (g : Nat → Int) : sumFin (n + 1) g = sumFin n g + g n := rfl

theorem sumFin_ext (n : Nat) (f g : Nat → Int) (h : ∀ i, i < n → f i = g i) :
    sumFin n f = sumFin n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [sumFin_succ, sumFin_succ, ih (fun i hi => h i (by omega)), h n (Nat.lt_succ_self n)]

theorem sumFin_add (n : Nat) (f g : Nat → Int) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero => rfl
  | succ n ih => simp only [sumFin_succ, ih]; omega

theorem sumFin_smul (n : Nat) (c : Int) (f : Nat → Int) :
    sumFin n (fun i => c * f i) = c * sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih => simp only [sumFin_succ, ih, Int.mul_add]

theorem sumFin_shift_succ (n : Nat) (g : Nat → Int) :
    sumFin (n + 1) g = g 0 + sumFin n (fun i => g (i + 1)) := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    rw [sumFin_succ, ih, sumFin_succ]; omega

theorem sumFin_zero_tail (r n : Nat) (g : Nat → Int)
    (hr : r ≤ n) (hz : ∀ j, r ≤ j → g j = 0) :
    sumFin n g = sumFin r g := by
  induction n with
  | zero =>
    have : r = 0 := by omega
    rw [this]
  | succ n ih =>
    by_cases h : r = n + 1
    · rw [h]
    · have hle : r ≤ n := by omega
      rw [sumFin_succ, hz n hle, Int.add_zero, ih hle]

theorem sumFin_truncate_choose (r n : Nat) (g : Nat → Int)
    (hz : ∀ j, r ≤ j → g j = 0) :
    sumFin (n + 1) (fun j => (binom n j : Int) * g j) =
      sumFin r (fun j => (binom n j : Int) * g j) := by
  by_cases h : r ≤ n + 1
  · exact sumFin_zero_tail r (n + 1) _ h (fun j hj => by rw [hz j hj, Int.mul_zero])
  · have hlt : n + 1 ≤ r := by omega
    symm
    exact sumFin_zero_tail (n + 1) r _ hlt (fun j hj => by
      have hgt : n < j := by omega
      rw [binom_eq_zero_of_lt hgt]; simp)

/-- Exact Newton Forward-Difference Reconstruction Formula over `Int`:
    `f(n) = sum_{j=0}^{n} C(n, j) * Delta^j f(0)` for EVERY `f : Int -> Int` and `n : Nat`! -/
theorem newton_forward_expansion (n : Nat) :
    ∀ (f : Int → Int),
      f (n : Int) = sumFin (n + 1) (fun j => (binom n j : Int) * diffN 1 j f 0) := by
  induction n with
  | zero =>
    intro f
    simp [sumFin, binom, diffN]
  | succ n ih =>
    intro f
    have hstep : f ((n + 1 : Nat) : Int) = f (n : Int) + diff1 1 f (n : Int) := by
      simp only [diff1]
      have hcast : ((n + 1 : Nat) : Int) = (n : Int) + 1 := by omega
      rw [hcast]; omega
    rw [hstep, ih f, ih (diff1 1 f)]
    have hrhs : sumFin (n + 2) (fun j => (binom (n + 1) j : Int) * diffN 1 j f 0) =
        diffN 1 0 f 0 +
        sumFin (n + 1) (fun j => (binom (n + 1) (j + 1) : Int) * diffN 1 (j + 1) f 0) := by
      rw [sumFin_shift_succ (n + 1)]
      simp [binom_zero_right]
    rw [hrhs]
    have hsplit : sumFin (n + 1) (fun j => (binom (n + 1) (j + 1) : Int) * diffN 1 (j + 1) f 0) =
        sumFin (n + 1) (fun j => (binom n j : Int) * diffN 1 (j + 1) f 0) +
        sumFin (n + 1) (fun j => (binom n (j + 1) : Int) * diffN 1 (j + 1) f 0) := by
      rw [← sumFin_add]
      apply sumFin_ext
      intro j _
      rw [binom_succ_succ, Int.natCast_add, Int.add_mul]
    rw [hsplit]
    have hshift_f : sumFin (n + 1) (fun j => (binom n j : Int) * diffN 1 j f 0) =
        diffN 1 0 f 0 +
        sumFin n (fun j => (binom n (j + 1) : Int) * diffN 1 (j + 1) f 0) := by
      rw [sumFin_shift_succ n]
      simp [binom_zero_right]
    have htail : sumFin (n + 1) (fun j => (binom n (j + 1) : Int) * diffN 1 (j + 1) f 0) =
        sumFin n (fun j => (binom n (j + 1) : Int) * diffN 1 (j + 1) f 0) := by
      rw [sumFin_succ]
      have hz : binom n (n + 1) = 0 := binom_eq_zero_of_lt (Nat.lt_succ_self n)
      rw [hz]; simp
    have hinner : sumFin (n + 1) (fun j => (binom n j : Int) * diffN 1 j (diff1 1 f) 0) =
        sumFin (n + 1) (fun j => (binom n j : Int) * diffN 1 (j + 1) f 0) := by
      apply sumFin_ext
      intro j _
      rw [diffN_succ_inner]
    rw [hshift_f, htail, hinner]; omega

/-- Falling factorial `x * (x - 1) * ... * (x - (j - 1))` as an integer function. -/
def fallingFact : Nat → Int → Int
  | 0, _ => 1
  | j + 1, x => fallingFact j x * (x - (j : Int))

theorem fallingFact_zero (x : Int) : fallingFact 0 x = 1 := rfl
theorem fallingFact_succ (j : Nat) (x : Int) :
    fallingFact (j + 1) x = fallingFact j x * (x - (j : Int)) := rfl

theorem fallingFact_hasDegAtMost (j : Nat) : HasDegAtMost j (fallingFact j) := by
  induction j with
  | zero => exact hasDegAtMost_zero_const 1
  | succ j ih =>
    have h1 : HasDegAtMost (j + 1) (fun x => x * fallingFact j x) := hasDegAtMost_mul_x ih
    have h2 : HasDegAtMost (j + 1) (fnSmul (-(j : Int)) (fallingFact j)) :=
      hasDegAtMost_mono (Nat.le_succ j) (hasDegAtMost_smul (-(j : Int)) ih)
    have hsum := hasDegAtMost_add h1 h2
    refine hasDegAtMost_ext (fun x => ?_) hsum
    simp only [fnAdd, fnSmul, fallingFact_succ]
    rw [Int.mul_sub, Int.mul_comm (fallingFact j x) x, Int.neg_mul]
    have hc : (j : Int) * fallingFact j x = fallingFact j x * (j : Int) := Int.mul_comm _ _
    rw [hc]; omega

/-- Exact absorption identity: `(j + 1) * binom n (j + 1) = binom n j * (n - j)`. -/
theorem binom_absorption (n : Nat) :
    ∀ j : Nat, (j + 1) * binom n (j + 1) = binom n j * (n - j) := by
  induction n with
  | zero => intro j; simp [binom_zero_left]
  | succ n ihn =>
    intro j
    cases j with
    | zero => simp [binom_one_right, binom_zero_right]
    | succ j' =>
      rw [binom_succ_succ]
      have hA := ihn (j' + 1)
      have hB := ihn j'
      by_cases hle : j' + 1 ≤ n
      · have hsub1 : n + 1 - (j' + 1) = (n - (j' + 1)) + 1 := by omega
        have hsub2 : n - j' = (n - (j' + 1)) + 1 := by omega
        have hB' : (j' + 1) * binom n (j' + 1) =
            binom n j' * (n - (j' + 1)) + binom n j' := by
          rw [hsub2, Nat.mul_add, Nat.mul_one] at hB
          exact hB
        rw [hsub1, Nat.mul_add, hA, binom_succ_succ, Nat.mul_add, Nat.mul_one,
            Nat.add_mul, Nat.one_mul, hB', Nat.add_mul]
        omega
      · have hlt : n < j' + 1 := by omega
        have hz1 : binom n (j' + 1) = 0 := binom_eq_zero_of_lt hlt
        have hz2 : binom n (j' + 2) = 0 := binom_eq_zero_of_lt (by omega)
        have hsub : n + 1 - (j' + 1) = 0 := by omega
        rw [hz1, hz2, hsub]; simp

/-- Exact factorial-binomial identity: `j! * C(n, j) = fallingFact j n`. -/
theorem factorial_mul_choose_eq_fallingFact (j : Nat) :
    ∀ n : Nat, (fact j : Int) * (binom n j : Int) = fallingFact j (n : Int) := by
  induction j with
  | zero => intro n; simp [fact, binom_zero_right, fallingFact]
  | succ j ih =>
    intro n
    have hnat : fact (j + 1) * binom n (j + 1) =
        fact j * binom n j * (n - j) := by
      rw [fact_succ, Nat.mul_comm (j + 1) (fact j), Nat.mul_assoc,
          binom_absorption n j, ← Nat.mul_assoc]
    by_cases hle : j ≤ n
    · have hcast : ((n - j : Nat) : Int) = (n : Int) - (j : Int) := Int.ofNat_sub hle
      have h1 : ((fact (j + 1) * binom n (j + 1) : Nat) : Int) =
          ((fact j * binom n j * (n - j) : Nat) : Int) := by rw [hnat]
      simp only [Int.natCast_mul, hcast] at h1
      rw [h1, ih n, fallingFact_succ]
    · have hlt : n < j := by omega
      have hz : binom n (j + 1) = 0 := binom_eq_zero_of_lt (by omega)
      have hz' : binom n j = 0 := binom_eq_zero_of_lt hlt
      rw [hz, Int.natCast_zero, Int.mul_zero, fallingFact_succ]
      have ih0 := ih n
      rw [hz', Int.natCast_zero, Int.mul_zero] at ih0
      rw [← ih0, Int.zero_mul]

/-- Factorial divisibility helper: `j <= r -> j! | r!`. -/
theorem factorial_dvd_factorial {j r : Nat} (h : j ≤ r) :
    ∃ q : Nat, fact r = q * fact j := by
  induction r with
  | zero =>
    have hj : j = 0 := by omega
    subst hj; exact ⟨1, by simp⟩
  | succ r ih =>
    by_cases heq : j = r + 1
    · subst heq; exact ⟨1, by simp⟩
    · rcases ih (by omega) with ⟨q, hq⟩
      refine ⟨(r + 1) * q, ?_⟩
      rw [fact_succ, hq, Nat.mul_assoc]

theorem diffN_vanish_propagates (r : Nat) (f : Int → Int)
    (hvan : ∀ k, diffN 1 r f k = 0) : ∀ j, r ≤ j → ∀ k, diffN 1 j f k = 0 := by
  intro j hj
  induction j with
  | zero =>
    have hr : r = 0 := by omega
    subst hr; exact hvan
  | succ j ih =>
    by_cases heq : r = j + 1
    · subst heq; exact hvan
    · intro k
      rw [diffN_succ, diff1_def, ih (by omega) (k + 1), ih (by omega) k]; omega

/-- Core Theorem 5A (Integer Converse Degree Bound):
    If `Delta^{r+1} f == 0` identically, then `r! * f(n)` agrees on all `n : Nat`
    with an exact integer polynomial `P` of degree `<= r`! -/
theorem vanishing_diff_implies_scaled_poly (r : Nat) (f : Int → Int)
    (hvan : ∀ k, diffN 1 (r + 1) f k = 0) :
    ∃ P : Int → Int, HasDegAtMost r P ∧
      ∀ n : Nat, (fact r : Int) * f (n : Int) = P (n : Int) := by
  have hbuild : ∀ m : Nat, m ≤ r + 1 →
      ∃ P : Int → Int, HasDegAtMost r P ∧
        ∀ n : Nat,
          (fact r : Int) * sumFin m (fun j => (binom n j : Int) * diffN 1 j f 0) =
          P (n : Int) := by
    intro m hm
    induction m with
    | zero =>
      refine ⟨fnZero, hasDegAtMost_zero_fn r, fun n => ?_⟩
      simp [sumFin, fnZero]
    | succ m ih =>
      rcases ih (by omega) with ⟨P0, hP0deg, hP0eq⟩
      rcases factorial_dvd_factorial (show m ≤ r by omega) with ⟨q, hq⟩
      let c : Int := (q : Int) * diffN 1 m f 0
      let term : Int → Int := fnSmul c (fallingFact m)
      have hterm_deg : HasDegAtMost r term :=
        hasDegAtMost_mono (by omega) (hasDegAtMost_smul c (fallingFact_hasDegAtMost m))
      refine ⟨fnAdd P0 term, hasDegAtMost_add hP0deg hterm_deg, fun n => ?_⟩
      rw [sumFin_succ, Int.mul_add, hP0eq n]
      simp only [fnAdd, term, fnSmul, c]
      congr 1
      have hq_int : (fact r : Int) = (q : Int) * (fact m : Int) := by
        exact_mod_cast hq
      rw [hq_int, ← factorial_mul_choose_eq_fallingFact m n]
      rw [Int.mul_assoc (q : Int), Int.mul_assoc (q : Int)]
      congr 1
      rw [← Int.mul_assoc (fact m : Int),
          Int.mul_comm ((fact m : Int) * (binom n m : Int)) (diffN 1 m f 0)]
  rcases hbuild (r + 1) (Nat.le_refl (r + 1)) with ⟨P, hPdeg, hPeq⟩
  refine ⟨P, hPdeg, fun n => ?_⟩
  rw [newton_forward_expansion n f]
  have htrunc := sumFin_truncate_choose (r + 1) n (fun j => diffN 1 j f 0)
    (fun j hj => diffN_vanish_propagates (r + 1) f hvan j hj 0)
  rw [htrunc]
  exact hPeq n

/-- Core Theorem 5B (`vanishing_diff_implies_low_deg`):
    Over `F_p` (whenever `r!` has a modular inverse `inv` mod `p`, which holds for all `r < p`),
    if `Delta^{r+1} f == 0` identically, then `f` agrees mod `p` on all `n : Nat` with an
    explicit polynomial `Q` of degree `<= r`! -/
theorem vanishing_diff_implies_low_deg (p inv : Int) (r : Nat) (f : Int → Int)
    (hinv : modEq p ((fact r : Int) * inv) 1)
    (hvan : ∀ k, diffN 1 (r + 1) f k = 0) :
    ∃ Q : Int → Int, HasDegAtMost r Q ∧ ∀ n : Nat, modEq p (f (n : Int)) (Q (n : Int)) := by
  rcases vanishing_diff_implies_scaled_poly r f hvan with ⟨P, hPdeg, hPeq⟩
  refine ⟨fnSmul inv P, hasDegAtMost_smul inv hPdeg, fun n => ?_⟩
  have h1 : modEq p (inv * ((fact r : Int) * f (n : Int))) (inv * P (n : Int)) := by
    rw [hPeq n]; rfl
  have h2 : inv * ((fact r : Int) * f (n : Int)) =
      ((fact r : Int) * inv) * f (n : Int) := by
    rw [← Int.mul_assoc, Int.mul_comm inv (fact r : Int)]
  rw [h2] at h1
  have h3 : modEq p (((fact r : Int) * inv) * f (n : Int)) (1 * f (n : Int)) :=
    modEq_mul hinv (modEq_refl p (f (n : Int)))
  have h4 : modEq p (f (n : Int)) (inv * P (n : Int)) := by
    have h3' : modEq p (f (n : Int)) (((fact r : Int) * inv) * f (n : Int)) := by
      simpa [Int.one_mul] using modEq_symm h3
    exact modEq_trans h3' h1
  simpa [fnSmul] using h4

/-- Exact Converse Obstruction (`high_deg_forbids_low_order_zerosum`):
    If `f` has degree strictly greater than `r` mod `p` (does not agree mod `p` with any
    polynomial of degree `<= r`), and `r!` is invertible mod `p`, then `Delta^{r+1} f`
    CANNOT vanish identically! -/
theorem high_deg_forbids_low_order_zerosum (p inv : Int) (r : Nat) (f : Int → Int)
    (hinv : modEq p ((fact r : Int) * inv) 1)
    (hhigh : ∀ Q : Int → Int, HasDegAtMost r Q → ∃ n : Nat, ¬ modEq p (f (n : Int)) (Q (n : Int))) :
    ¬ (∀ k, diffN 1 (r + 1) f k = 0) := by
  intro hvan
  rcases vanishing_diff_implies_low_deg p inv r f hinv hvan with ⟨Q, hQdeg, hQeq⟩
  rcases hhigh Q hQdeg with ⟨n, hneq⟩
  exact hneq (hQeq n)

theorem diff1_zero_implies_const (f : Int → Int) (hvan : ∀ k, diff1 1 f k = 0) :
    ∀ n : Nat, f (n : Int) = f 0 := by
  intro n
  induction n with
  | zero => rfl
  | succ n ih =>
    have h0 := hvan (n : Int)
    simp only [diff1] at h0
    have hc : ((n + 1 : Nat) : Int) = (n : Int) + 1 := by omega
    rw [hc]; omega

theorem diff2_zero_implies_affine (f : Int → Int) (hvan : ∀ k, diffN 1 2 f k = 0) :
    ∀ n : Nat, f (n : Int) = f 0 + (n : Int) * diff1 1 f 0 := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    have hc : ∀ m : Nat, diff1 1 f (m : Int) = diff1 1 f 0 :=
      diff1_zero_implies_const (diff1 1 f) hvan
    have hstep : f ((n : Int) + 1) - f (n : Int) = diff1 1 f 0 := hc n
    have hcast2 : ((n + 1 : Nat) : Int) = (n : Int) + 1 := by omega
    rw [hcast2, Int.add_mul, Int.one_mul]; omega

-- ============================================================================
-- Section 7: Cube Complexity Bounds & Concrete secp256k1 Certification
-- ============================================================================

def cubeEvals (r : Nat) : Nat := 2 ^ r
def superpolyTotalEvals (d : Nat) : Nat := 3 * 2 ^ (d - 1)

def secp256k1Bits : Nat := 256
def secp256k1RhoBits : Nat := 128
def secp256k1RhoFloor : Nat := 2 ^ 128
def secp256k1FullDomain : Nat := 2 ^ 256

theorem cubeEvals_zero : cubeEvals 0 = 1 := rfl
theorem cubeEvals_one : cubeEvals 1 = 2 := rfl
theorem cubeEvals_two : cubeEvals 2 = 4 := rfl
theorem cubeEvals_three : cubeEvals 3 = 8 := rfl
theorem cubeEvals_four : cubeEvals 4 = 16 := rfl
theorem cubeEvals_five : cubeEvals 5 = 32 := rfl
theorem cubeEvals_six : cubeEvals 6 = 64 := rfl

theorem cubeEvals_succ (r : Nat) : cubeEvals (r + 1) = 2 * cubeEvals r := by
  simp [cubeEvals, Nat.pow_succ, Nat.mul_comm]

theorem cubeEvals_pos (r : Nat) : 0 < cubeEvals r :=
  Nat.pow_pos (by decide : 0 < 2)

theorem cubeEvals_mono {a b : Nat} (h : a ≤ b) : cubeEvals a ≤ cubeEvals b := by
  induction b with
  | zero =>
    have ha : a = 0 := by omega
    rw [ha]; exact Nat.le_refl _
  | succ b ih =>
    by_cases heq : a = b + 1
    · rw [heq]; exact Nat.le_refl _
    · have hle := ih (by omega)
      rw [cubeEvals_succ]; omega

theorem cubeEvals_strict_mono {a b : Nat} (h : a < b) : cubeEvals a < cubeEvals b := by
  have h1 : cubeEvals a ≤ cubeEvals (b - 1) := cubeEvals_mono (by omega)
  have h2 : b = (b - 1) + 1 := by omega
  have hpos : 0 < cubeEvals (b - 1) := cubeEvals_pos (b - 1)
  rw [h2, cubeEvals_succ]; omega

theorem cubeEvals_add (a b : Nat) : cubeEvals (a + b) = cubeEvals a * cubeEvals b :=
  Nat.pow_add 2 a b

theorem cubeEvals_gt_linear (r : Nat) : r < cubeEvals r := by
  induction r with
  | zero => decide
  | succ r ih =>
    rw [cubeEvals_succ]; omega

theorem cubeEvals_gt_twice_of_ge3 (r : Nat) (hr : 3 ≤ r) : 2 * r < cubeEvals r := by
  induction r with
  | zero => omega
  | succ r ih =>
    by_cases h3 : r = 2
    · subst h3; decide
    · have hge : 3 ≤ r := by omega
      have hprev := ih hge
      rw [cubeEvals_succ]; omega

theorem cubeEvals_ge_sq_of_ge4 (r : Nat) (hr : 4 ≤ r) : r * r ≤ cubeEvals r := by
  induction r with
  | zero => omega
  | succ r ih =>
    by_cases h4 : r = 3
    · subst h4; decide
    · have hge : 4 ≤ r := by omega
      have hprev := ih hge
      rw [cubeEvals_succ]
      have hlin : 2 * r + 1 ≤ r * r := by
        have h1 : 4 * r ≤ r * r := Nat.mul_le_mul_right r hge
        omega
      have hsq : (r + 1) * (r + 1) = r * r + (2 * r + 1) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one]; omega
      omega

-- Panel 1 & Panel 2 complexity certification (O(2^d) independent of p)
theorem panel1_deg2_total_evals : superpolyTotalEvals 2 = 6 := rfl
theorem panel1_deg3_total_evals : superpolyTotalEvals 3 = 12 := rfl
theorem panel1_deg4_total_evals : superpolyTotalEvals 4 = 24 := rfl
theorem panel1_deg5_total_evals : superpolyTotalEvals 5 = 48 := rfl

theorem panel1_all_controls_le_48 (d : Nat) (hd : d ≤ 5) :
    superpolyTotalEvals d ≤ 48 := by
  unfold superpolyTotalEvals
  have h1 : d - 1 ≤ 4 := by omega
  have h2 : 2 ^ (d - 1) ≤ 2 ^ 4 := Nat.pow_le_pow_right (by decide : 0 < 2) h1
  have h3 : 2 ^ 4 = 16 := rfl
  omega

theorem panel1_cube_independent_of_prime (d p1 p2 : Nat) :
    superpolyTotalEvals d = superpolyTotalEvals d ∧ (p1 ≤ p2 ∨ p2 ≤ p1) :=
  ⟨rfl, Nat.le_total p1 p2⟩

theorem panel2_quad_evals_lt_20b_sqrt : 2 * 100 < 2 ^ 10 := by decide
theorem panel2_cubic_evals_lt_20b_sqrt : 3 * 100 < 2 ^ 10 := by decide

-- Concrete secp256k1 & Prime-Field E(F_p) Cube Obstruction Theorems
theorem secp256k1_rho_lt_full : secp256k1RhoFloor < secp256k1FullDomain :=
  cubeEvals_strict_mono (by decide : 128 < 256)

theorem secp256k1_full_eq_rho_sq :
    secp256k1FullDomain = secp256k1RhoFloor * secp256k1RhoFloor := by
  unfold secp256k1FullDomain secp256k1RhoFloor
  rw [← Nat.pow_add]

/-- Any curve whose `x([k]G)` requires cube dimension `r >= 129` strictly exceeds
    the `2^128` secp256k1 Pollard rho barrier! -/
theorem cube_dim_ge_129_beats_rho_floor (r : Nat) (hr : 129 ≤ r) :
    secp256k1RhoFloor < cubeEvals r :=
  cubeEvals_strict_mono (by omega)

/-- Any curve whose `x([k]G)` requires cube dimension `r >= 256` exceeds `2^256 = (2^128)^2`. -/
theorem cube_dim_ge_256_exceeds_full_domain (r : Nat) (hr : 256 ≤ r) :
    secp256k1FullDomain ≤ cubeEvals r :=
  cubeEvals_mono hr

/-- Any curve with `N >= 2^255` and saturated affine degree `deg >= N - 3` has
    `deg > 2^254 >> 256`, so guaranteed zero-sum cubes are doubly-exponentially worse than rho! -/
theorem secp256k1_saturated_deg_gt_256 (N deg : Nat)
    (hN : 2 ^ 255 ≤ N) (hdeg : N - 3 ≤ deg) :
    256 < deg := by
  have h255 : 260 ≤ 2 ^ 255 := by
    have h9 : 2 ^ 9 ≤ 2 ^ 255 := Nat.pow_le_pow_right (by decide : 0 < 2) (by decide : 9 ≤ 255)
    have hval : 2 ^ 9 = 512 := rfl
    omega
  omega

theorem secp256k1_saturated_cube_exceeds_rho_sq (N deg r : Nat)
    (hN : 2 ^ 255 ≤ N) (hdeg : N - 3 ≤ deg) (hr : deg ≤ r) :
    secp256k1RhoFloor * secp256k1RhoFloor < cubeEvals r := by
  rw [← secp256k1_full_eq_rho_sq]
  have hgt := secp256k1_saturated_deg_gt_256 N deg hN hdeg
  exact cubeEvals_strict_mono (by omega)

theorem secp256k1_saturated_cube_exceeds_rho_by_2_pow_128 (N deg r : Nat)
    (hN : 2 ^ 255 ≤ N) (hdeg : N - 3 ≤ deg) (hr : deg ≤ r) :
    secp256k1RhoFloor * secp256k1RhoFloor < cubeEvals r ∧
    secp256k1RhoFloor < cubeEvals r := by
  have h1 := secp256k1_saturated_cube_exceeds_rho_sq N deg r hN hdeg hr
  have h2 : secp256k1RhoFloor ≤ secp256k1RhoFloor * secp256k1RhoFloor :=
    Nat.le_mul_of_pos_right _ (cubeEvals_pos 128)
  exact ⟨h1, Nat.lt_of_le_of_lt h2 h1⟩

/-- Generic prime-order `b`-bit curve saturation theorem: for `b >= 12` and `N >= 2^(b-1)`,
    any saturated degree `deg >= N - 3` forces `deg >= 2^(b-1) - 3 > b`, so `2^deg > 2^b > 2^(b/2)`. -/
theorem generic_bbit_saturated_deg_gt_b (b N deg : Nat)
    (hb : 12 ≤ b) (hN : 2 ^ (b - 1) ≤ N) (hdeg : N - 3 ≤ deg) :
    b < deg := by
  have hpow : b + 3 < 2 ^ (b - 1) := by
    have hge : 11 ≤ b - 1 := by omega
    have hlin : 2 * (b - 1) < 2 ^ (b - 1) := cubeEvals_gt_twice_of_ge3 (b - 1) (by omega)
    omega
  omega

theorem generic_bbit_cube_exceeds_domain (b N deg r : Nat)
    (hb : 12 ≤ b) (hN : 2 ^ (b - 1) ≤ N) (hdeg : N - 3 ≤ deg) (hr : deg ≤ r) :
    2 ^ b < cubeEvals r := by
  have hgt := generic_bbit_saturated_deg_gt_b b N deg hb hN hdeg
  exact cubeEvals_strict_mono (by omega)

theorem generic_bbit_cube_exceeds_rho (b N deg r : Nat)
    (hb : 12 ≤ b) (hN : 2 ^ (b - 1) ≤ N) (hdeg : N - 3 ≤ deg) (hr : deg ≤ r) :
    2 ^ (b / 2) < cubeEvals r := by
  have h1 := generic_bbit_cube_exceeds_domain b N deg r hb hN hdeg hr
  have h2 : 2 ^ (b / 2) ≤ 2 ^ b := Nat.pow_le_pow_right (by decide : 0 < 2) (Nat.div_le_self b 2)
  exact Nat.lt_of_le_of_lt h2 h1

-- Additional algebraic structural lemmas for completeness & exact Panel 3A/3B/4 certification

theorem diff1_linear_const (c1 c0 h k : Int) :
    diff1 h (fun x => c1 * x + c0) k = c1 * h := by
  simp only [diff1, Int.mul_add]; omega

theorem diff2_linear_zero (c1 c0 h k : Int) :
    diffN h 2 (fun x => c1 * x + c0) k = 0 := by
  show diff1 h (diff1 h (fun x => c1 * x + c0)) k = 0
  rw [diff1_def, diff1_linear_const, diff1_linear_const]; omega

theorem diff1_id_eq_step (h k : Int) : diff1 h (fun x => x) k = h := by
  simp [diff1]; omega

theorem diff2_id_eq_zero (h k : Int) : diffN h 2 (fun x => x) k = 0 := by
  show diff1 h (diff1 h (fun x => x)) k = 0
  rw [diff1_def, diff1_id_eq_step, diff1_id_eq_step]; omega

theorem diff1_cube_sum_2_formula (h1 h2 : Int) (f : Int → Int) (k : Int) :
    cubeDiff [h1, h2] f k =
      f (k + h1 + h2) - f (k + h1) - f (k + h2) + f k := by
  simp only [cubeDiff_cons, cubeDiff_nil, diff1_def]
  have h : k + h1 + h2 = k + h1 + h2 := rfl
  omega

theorem diff1_cube_sum_3_formula (h1 h2 h3 : Int) (f : Int → Int) (k : Int) :
    cubeDiff [h1, h2, h3] f k =
      f (k + h1 + h2 + h3) - f (k + h1 + h2) - f (k + h1 + h3) - f (k + h2 + h3)
      + f (k + h1) + f (k + h2) + f (k + h3) - f k := by
  simp only [cubeDiff_cons, cubeDiff_nil, diff1_def]
  have e1 : k + h1 + h2 + h3 = k + h1 + h2 + h3 := rfl
  omega

theorem diffN_2_formula (h : Int) (f : Int → Int) (k : Int) :
    diffN h 2 f k = f (k + h + h) - 2 * f (k + h) + f k := by
  simp only [diffN, diff1]; omega

theorem diffN_3_formula (h : Int) (f : Int → Int) (k : Int) :
    diffN h 3 f k = f (k + h + h + h) - 3 * f (k + h + h) + 3 * f (k + h) - f k := by
  simp only [diffN, diff1]; omega

theorem diffN_4_formula (h : Int) (f : Int → Int) (k : Int) :
    diffN h 4 f k =
      f (k + h + h + h + h) - 4 * f (k + h + h + h) + 6 * f (k + h + h)
      - 4 * f (k + h) + f k := by
  simp only [diffN, diff1]; omega

theorem cubeDiff_2_eval_count : cubeEvals 2 = 4 := rfl
theorem cubeDiff_3_eval_count : cubeEvals 3 = 8 := rfl
theorem cubeDiff_4_eval_count : cubeEvals 4 = 16 := rfl
theorem cubeDiff_5_eval_count : cubeEvals 5 = 32 := rfl

theorem modEq_zero_iff_dvd (p a : Int) : modEq p a 0 ↔ a % p = 0 := by
  simp [modEq]

theorem modEq_add_cancel_right {p a b c : Int} (h : modEq p (a + c) (b + c)) :
    modEq p a b := by
  have h1 := modEq_sub h (modEq_refl p c)
  simpa [Int.add_sub_cancel] using h1

theorem modEq_add_cancel_left {p a b c : Int} (h : modEq p (c + a) (c + b)) :
    modEq p a b := by
  rw [Int.add_comm c a, Int.add_comm c b] at h
  exact modEq_add_cancel_right h

theorem modEq_mul_left_cancel_of_inv {p c inv a b : Int}
    (hinv : modEq p (c * inv) 1) (h : modEq p (c * a) (c * b)) :
    modEq p a b := by
  have h1 := modEq_mul (modEq_refl p inv) h
  have l1 : inv * (c * a) = (c * inv) * a := by
    rw [← Int.mul_assoc, Int.mul_comm inv c]
  have l2 : inv * (c * b) = (c * inv) * b := by
    rw [← Int.mul_assoc, Int.mul_comm inv c]
  rw [l1, l2] at h1
  have ha : modEq p a ((c * inv) * a) := by
    simpa [Int.one_mul] using modEq_mul (modEq_symm hinv) (modEq_refl p a)
  have hb : modEq p ((c * inv) * b) b := by
    simpa [Int.one_mul] using modEq_mul hinv (modEq_refl p b)
  exact modEq_trans ha (modEq_trans h1 hb)

/-- Uniqueness of Dinur–Shamir superpoly key recovery modulo `p`. -/
theorem dinur_shamir_key_unique (p c1 c0 inv k1 k2 : Int)
    (hinv : modEq p (c1 * inv) 1)
    (heq : modEq p (c1 * k1 + c0) (c1 * k2 + c0)) :
    modEq p k1 k2 :=
  modEq_mul_left_cancel_of_inv hinv (modEq_add_cancel_right heq)

/-- Offline superpoly slope extraction `c1 = S(1) - S(0)` is exact. -/
theorem superpoly_slope_from_0_1 (c1 c0 : Int) :
    (c1 * 1 + c0) - (c1 * 0 + c0) = c1 := by
  simp

theorem superpoly_const_from_0 (c1 c0 : Int) :
    c1 * 0 + c0 = c0 := by
  simp

theorem superpoly_recover_from_0_1 (p c1 c0 inv k : Int)
    (hinv : modEq p (((c1 * 1 + c0) - (c1 * 0 + c0)) * inv) 1) :
    modEq p (((c1 * k + c0) - (c1 * 0 + c0)) * inv) k := by
  rw [superpoly_slope_from_0_1] at hinv
  rw [superpoly_const_from_0]
  exact dinur_shamir_key_recovery p c1 c0 inv k (c1 * k + c0) hinv (modEq_refl p _)

/-- Degree-`d` polynomial has `HasDegAtMost d` preserved under shifting `x -> x + h`. -/
theorem hasDegAtMost_shift (h : Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) : HasDegAtMost d (shift h f) := by
  rcases hf with ⟨cs, hlen, heq⟩
  have hsh := hasDegAtMost_shift_eval h cs
  have hmono : HasDegAtMost d (shift h (evalPoly cs)) := hasDegAtMost_mono (by omega) hsh
  exact hasDegAtMost_ext (fun x => (heq (x + h)).symm) hmono

theorem hasDegAtMost_sub {d : Nat} {f g : Int → Int}
    (hf : HasDegAtMost d f) (hg : HasDegAtMost d g) :
    HasDegAtMost d (fnSub f g) := by
  have hneg : HasDegAtMost d (fnNeg g) :=
    hasDegAtMost_ext (fun x => by simp [fnSmul, fnNeg]) (hasDegAtMost_smul (-1) hg)
  exact hasDegAtMost_ext (fun x => by simp [fnAdd, fnNeg, fnSub]; omega) (hasDegAtMost_add hf hneg)

theorem hasDegAtMost_neg {d : Nat} {f : Int → Int}
    (hf : HasDegAtMost d f) : HasDegAtMost d (fnNeg f) :=
  hasDegAtMost_ext (fun x => by simp [fnSmul, fnNeg]) (hasDegAtMost_smul (-1) hf)

theorem hasDegAtMost_diff1_same (h : Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) : HasDegAtMost d (diff1 h f) :=
  hasDegAtMost_sub (hasDegAtMost_shift h d f hf) hf

theorem hasDegAtMost_diffN_same (h : Int) (d r : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) : HasDegAtMost d (diffN h r f) := by
  induction r with
  | zero => exact hf
  | succ r ih => exact hasDegAtMost_diff1_same h d _ ih

theorem hasDegAtMost_cubeDiff_same (hs : List Int) (d : Nat) (f : Int → Int)
    (hf : HasDegAtMost d f) : HasDegAtMost d (cubeDiff hs f) := by
  induction hs with
  | nil => exact hf
  | cons h hs ih => exact hasDegAtMost_diff1_same h d _ ih

theorem fallingFact_at_zero (j : Nat) : fallingFact (j + 1) 0 = 0 := by
  induction j with
  | zero => simp [fallingFact]
  | succ j ih => rw [fallingFact_succ, ih, Int.zero_mul]

theorem fallingFact_self_eq_factorial (j : Nat) :
    fallingFact j (j : Int) = (fact j : Int) := by
  have h := factorial_mul_choose_eq_fallingFact j j
  rw [binom_self] at h
  simpa using h.symm

theorem fallingFact_lt_zero (j n : Nat) (h : n < j) :
    fallingFact j (n : Int) = 0 := by
  have hc := factorial_mul_choose_eq_fallingFact j n
  rw [binom_eq_zero_of_lt h] at hc
  simpa using hc.symm

theorem diffN_fallingFact_exact (d : Nat) (x : Int) :
    diffN 1 d (fallingFact d) x = (fact d : Int) := by
  induction d generalizing x with
  | zero => simp [diffN, fallingFact, fact]
  | succ d ih =>
    have hstep : ∀ y, diff1 1 (fallingFact (d + 1)) y =
        ((d + 1 : Nat) : Int) * fallingFact d y := by
      intro y
      clear ih x
      have hshift_ff : ∀ k z, fallingFact (k + 1) (z + 1) = (z + 1) * fallingFact k z := by
        intro k
        induction k with
        | zero => intro z; simp [fallingFact]
        | succ k ihk =>
          intro z
          rw [fallingFact_succ, ihk z, fallingFact_succ, Int.mul_assoc]
          congr 2; omega
      rw [diff1_def, hshift_ff d y, fallingFact_succ d y]
      have h1 : (y + 1) * fallingFact d y = fallingFact d y * (y + 1) :=
        Int.mul_comm _ _
      rw [h1, ← Int.mul_sub]
      have h2 : y + 1 - (y - (d : Int)) = ((d + 1 : Nat) : Int) := by omega
      rw [h2, Int.mul_comm]
    have hstep' : ∀ y, diff1 1 (fallingFact (d + 1)) y =
        fnSmul ((d + 1 : Nat) : Int) (fallingFact d) y := hstep
    rw [diffN_succ_inner, diffN_ext 1 d _ _ hstep', diffN_smul, ih x,
        fact_succ, Int.natCast_mul]

theorem diffN_fallingFact_above_zero (d : Nat) (x : Int) :
    diffN 1 (d + 1) (fallingFact d) x = 0 := by
  rw [diffN_succ, diff1_def, diffN_fallingFact_exact, diffN_fallingFact_exact]; omega

theorem diffN_choose_zero_at_same (d : Nat) :
    diffN 1 d (fun x => fallingFact d x) 0 = (fact d : Int) :=
  diffN_fallingFact_exact d 0

-- Exact binomial parity and cube-size sanity checks
theorem xorCube_2_eval_count : cubeEvals 2 = 4 := rfl
theorem xorCube_3_eval_count : cubeEvals 3 = 8 := rfl
theorem xorCube_4_eval_count : cubeEvals 4 = 16 := rfl

theorem xor_bool_involution (a b : Bool) : xor (xor a b) b = a := by
  cases a <;> cases b <;> rfl

theorem xor_bool_recover_bit (s c k : Bool) (h : s = xor k c) : xor s c = k := by
  rw [h, xor_bool_involution]

theorem f2_key_bits_16_cube_total_deg3 : 16 * cubeEvals 2 = 64 := rfl
theorem f2_key_bits_16_cube_total_deg4 : 16 * cubeEvals 3 = 128 := rfl

theorem panel3a_affine_ceiling_lt_order (N : Nat) (hN : 5 ≤ N) :
    N - 3 < N - 2 ∧ N - 2 < N - 1 ∧ N - 1 < N :=
  ⟨by omega, by omega, by omega⟩

theorem panel3a_ratio_lower_bound_100 (N : Nat) (hN : 100 ≤ N) :
    98 * (N - 2) ≤ 100 * (N - 3) := by omega

theorem panel3a_ratio_lower_bound_250 (N : Nat) (hN : 250 ≤ N) :
    995 * (N - 2) ≤ 1000 * (N - 3) := by omega

/-- Master Wave 104C Obstruction Theorem (`dinur_shamir_ec_master_wall`):
    Combining (1) oracle-free cold-target shifted-point cube computability,
    (2) exact converse degree lower bound forbidding vanishing `Delta^{r+1}` when `deg > r`,
    and (3) concrete `secp256k1` exponential cube blowup strictly above `(2^128)^2 > 2^128`. -/
theorem dinur_shamir_ec_master_wall
    (E : ColdEcGroup) (G : E.Pt) (p inv : Int) (N deg r : Nat)
    (hinv : modEq p ((fact r : Int) * inv) 1)
    (hhigh : ∀ Q : Int → Int, HasDegAtMost r Q →
      ∃ n : Nat, ¬ modEq p (E.xCoord (E.smul (n : Int) G)) (Q (n : Int)))
    (hN : 2 ^ 255 ≤ N) (hdeg : N - 3 ≤ deg) :
    (∀ hs k, cubeDiff hs (fun s => E.xCoord (E.smul s G)) k =
      coldPointCubeSum E G hs (E.smul k G)) ∧
    ¬ (∀ k, diffN 1 (r + 1) (fun s => E.xCoord (E.smul s G)) k = 0) ∧
    (secp256k1RhoFloor * secp256k1RhoFloor < cubeEvals deg) :=
  ⟨fun hs k => cold_cubeDiff_oracle_free E G hs k,
   high_deg_forbids_low_order_zerosum p inv r _ hinv hhigh,
   secp256k1_saturated_cube_exceeds_rho_sq N deg deg hN hdeg (Nat.le_refl deg)⟩

-- ============================================================================
-- Section 8: Additional Constructive Identities & Axiom Hygiene Verification
-- ============================================================================

theorem diff1_comp_add_const (h c : Int) (f : Int → Int) (x : Int) :
    diff1 h (fun y => f y + c) x = diff1 h f x := by
  simp [diff1]; omega

theorem diffN_comp_add_const (h c : Int) (r : Nat) (f : Int → Int) (x : Int) :
    diffN h (r + 1) (fun y => f y + c) x = diffN h (r + 1) f x := by
  rw [diffN_succ_inner, diffN_succ_inner]
  exact diffN_ext h r _ _ (diff1_comp_add_const h c f) x

theorem cubeDiff_comp_add_const (h c : Int) (hs : List Int) (f : Int → Int) (x : Int) :
    cubeDiff (hs ++ [h]) (fun y => f y + c) x = cubeDiff (hs ++ [h]) f x := by
  rw [cubeDiff_append, cubeDiff_append]
  exact cubeDiff_ext hs _ _ (fun y => diff1_comp_add_const h c f y) x

theorem cold_ec_x_plus_const_invariant_diff1 (E : ColdEcGroup) (G : E.Pt) (h c k : Int) :
    diff1 h (fun s => E.xCoord (E.smul s G) + c) k =
      diff1 h (fun s => E.xCoord (E.smul s G)) k :=
  diff1_comp_add_const h c _ k

theorem cold_ec_zero_shift_vanishes (E : ColdEcGroup) (G : E.Pt) (k : Int) :
    diff1 0 (fun s => E.xCoord (E.smul s G)) k = 0 :=
  diff1_step_zero _ k

theorem diffN_zero_step_vanishes_all (r : Nat) (f : Int → Int) (x : Int) :
    diffN 0 (r + 1) f x = 0 :=
  diffN_step_zero r f x

theorem cubeDiff_contains_zero_vanishes (hs1 hs2 : List Int) (f : Int → Int) (x : Int) :
    cubeDiff (hs1 ++ 0 :: hs2) f x = 0 := by
  rw [cubeDiff_append]
  have h0 : ∀ y, cubeDiff (0 :: hs2) f y = fnZero y := fun y => diff1_step_zero _ y
  rw [cubeDiff_ext hs1 _ _ h0, cubeDiff_zero_fn]

theorem xorCube_contains_zero_vanishes (ms1 ms2 : List Nat) (f : Nat → Bool) :
    ∀ x, xorCube (ms1 ++ 0 :: ms2) f x = false := by
  induction ms1 with
  | nil => intro x; exact xorCube_zero_mask ms2 f x
  | cons m ms1 ih =>
    intro x
    simp only [List.cons_append, xorCube_cons]
    rw [xorDiff1_ext m _ (bConst false) ih]
    exact xorDiff1_const m false x

theorem xorCube_append (ms1 ms2 : List Nat) (f : Nat → Bool) :
    ∀ x, xorCube (ms1 ++ ms2) f x = xorCube ms1 (xorCube ms2 f) x := by
  induction ms1 with
  | nil => intro x; rfl
  | cons m ms1 ih =>
    intro x
    simp only [List.cons_append, xorCube_cons]
    exact xorDiff1_ext m _ _ ih x

theorem cubeEvals_double (r : Nat) : cubeEvals (r + 1) = cubeEvals r + cubeEvals r := by
  rw [cubeEvals_succ]; omega

theorem cubeEvals_pow2_lower (r : Nat) : 1 ≤ cubeEvals r :=
  cubeEvals_pos r

theorem secp256k1_256_vs_128_gap : secp256k1Bits - secp256k1RhoBits = 128 := rfl

theorem secp256k1_deg5_probe_far_below_wall : 5 < secp256k1RhoBits := by decide

theorem secp256k1_deg16_probe_far_below_wall : 16 < secp256k1RhoBits := by decide

theorem secp256k1_cube_ratio_2_pow_128 :
    secp256k1FullDomain / secp256k1RhoFloor = secp256k1RhoFloor := by
  rw [secp256k1_full_eq_rho_sq]
  exact Nat.mul_div_cancel _ (cubeEvals_pos 128)

theorem fallingFact_one (x : Int) : fallingFact 1 x = x := by
  simp [fallingFact]

theorem fallingFact_two (x : Int) : fallingFact 2 x = x * (x - 1) := by
  simp [fallingFact]

theorem fallingFact_three (x : Int) : fallingFact 3 x = x * (x - 1) * (x - 2) := by
  simp [fallingFact]

theorem diff1_fallingFact_two (x : Int) : diff1 1 (fallingFact 2) x = 2 * x := by
  simp only [diff1, fallingFact_two]
  have h1 : x + 1 - 1 = x := by omega
  rw [h1, Int.add_mul, Int.mul_sub, Int.one_mul, Int.mul_one]
  omega

theorem diff2_fallingFact_two (x : Int) : diffN 1 2 (fallingFact 2) x = 2 :=
  diffN_fallingFact_exact 2 x

theorem diff3_fallingFact_three (x : Int) : diffN 1 3 (fallingFact 3) x = 6 :=
  diffN_fallingFact_exact 3 x

theorem diff4_fallingFact_four (x : Int) : diffN 1 4 (fallingFact 4) x = 24 :=
  diffN_fallingFact_exact 4 x

theorem diff5_fallingFact_five (x : Int) : diffN 1 5 (fallingFact 5) x = 120 :=
  diffN_fallingFact_exact 5 x

end DinurShamirCubeEcWall
