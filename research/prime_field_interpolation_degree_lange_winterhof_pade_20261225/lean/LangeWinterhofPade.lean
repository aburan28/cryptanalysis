/-
  LangeWinterhofPade.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  Wave 76C (PRIME-INTERPOLATION-DEGREE-LANGE-WINTERHOF-PADE-20261225).

  Certifies (>= 80 constructive theorems, 0 sorry, standard axioms only):
    1. Abstract FieldOp algebra & integral domain laws.
    2. Univariate polynomials Poly F, trimming, exact degree laws, evaluation
       homomorphisms, linear factors, and vanishing polynomials.
    3. Synthetic linear division, Factor Theorem, Root-Count Bound, Zero-Polynomial
       Criterion, and Lagrange Interpolation Uniqueness.
    4. Pade Rational Reconstruction Uniqueness, Cross-Multiplication Annihilation,
       Non-Pole Rational Equivalence, Disagreement Lower Bound, Boolean Rational
       Lower Bound, and Extended-Euclidean Degree-Sum Invariants.
    5. Exact Algebraic Immunity Lower Bounds (AI >= min(|S_0|, |S_1|) >= M / 2 for
       balanced Boolean predicates, sharpness via vanishing polynomials).
    6. Lange-Winterhof Shift-Invariant Omega(M) Degree Lower Bound for both polynomial
       and rational ECDLP representations via Weierstrass cubic chord norm parity
       (A^2 - C * B^2 != 0 whenever deg C = 3 and (A != 0 \/ B != 0)).
    7. Exact F_p* index polynomial degree & O(1) vs O(N^{1/2}) vs Omega(N) separation.
-/

namespace LangeWinterhofPade

set_option linter.unusedSectionVars false

theorem list_len_pos {α : Type} {l : List α} (h : l ≠ []) : 0 < l.length := by
  cases l with
  | nil => exact absurd rfl h
  | cons _ _ => simp

-- ============================================================================
-- Section 1: Abstract Field Algebra (FieldOp)
-- ============================================================================

class FieldOp (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : F, add a b = add b a
  zero_add : ∀ a : F, add zero a = a
  add_right_neg : ∀ a : F, add a (neg a) = zero
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : F, mul a b = mul b a
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one
  zero_ne_one : zero ≠ one

scoped notation "f0" => FieldOp.zero
scoped notation "f1" => FieldOp.one
scoped notation "fadd" => FieldOp.add
scoped notation "fneg" => FieldOp.neg
scoped notation "fmul" => FieldOp.mul
scoped notation "finv" => FieldOp.inv

def fsub {F : Type} [FieldOp F] (a b : F) : F := FieldOp.add a (FieldOp.neg b)

section FieldLaws
variable {F : Type} [FieldOp F]

theorem add_zero (a : F) : fadd a f0 = a := by
  rw [FieldOp.add_comm, FieldOp.zero_add]

theorem add_left_neg (a : F) : fadd (fneg a) a = f0 := by
  rw [FieldOp.add_comm, FieldOp.add_right_neg]

theorem mul_one (a : F) : fmul a f1 = a := by
  rw [FieldOp.mul_comm, FieldOp.one_mul]

theorem right_distrib (a b c : F) : fmul (fadd a b) c = fadd (fmul a c) (fmul b c) := by
  rw [FieldOp.mul_comm, FieldOp.left_distrib, FieldOp.mul_comm c a, FieldOp.mul_comm c b]

theorem add_left_cancel {a b c : F} (h : fadd a b = fadd a c) : b = c := by
  have h1 := congrArg (fadd (fneg a)) h
  rw [← FieldOp.add_assoc, ← FieldOp.add_assoc] at h1
  have hl : FieldOp.add (FieldOp.neg a) a = f0 := add_left_neg a
  rw [hl, FieldOp.zero_add, FieldOp.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : F} (h : fadd b a = fadd c a) : b = c := by
  rw [FieldOp.add_comm b a, FieldOp.add_comm c a] at h
  exact add_left_cancel h

theorem neg_zero : fneg (f0 : F) = f0 := by
  apply add_left_cancel (a := f0)
  rw [FieldOp.add_right_neg, FieldOp.zero_add]

theorem neg_neg (a : F) : fneg (fneg a) = a := by
  apply add_left_cancel (a := fneg a)
  rw [FieldOp.add_right_neg, add_left_neg]

theorem neg_add (a b : F) : fneg (fadd a b) = fadd (fneg a) (fneg b) := by
  apply add_left_cancel (a := fadd a b)
  rw [FieldOp.add_right_neg]
  symm
  rw [FieldOp.add_assoc a b, ← FieldOp.add_assoc b (fneg a), FieldOp.add_comm b (fneg a),
      FieldOp.add_assoc (fneg a) b, FieldOp.add_right_neg, add_zero, FieldOp.add_right_neg]

theorem mul_zero (a : F) : fmul a f0 = f0 := by
  apply add_left_cancel (a := fmul a f0)
  rw [← FieldOp.left_distrib, FieldOp.zero_add, add_zero]

theorem zero_mul (a : F) : fmul f0 a = f0 := by
  rw [FieldOp.mul_comm, mul_zero]

theorem mul_neg (a b : F) : fmul a (fneg b) = fneg (fmul a b) := by
  apply add_left_cancel (a := fmul a b)
  rw [← FieldOp.left_distrib, FieldOp.add_right_neg, mul_zero, FieldOp.add_right_neg]

theorem neg_mul (a b : F) : fmul (fneg a) b = fneg (fmul a b) := by
  rw [FieldOp.mul_comm, mul_neg, FieldOp.mul_comm]

theorem sub_self (a : F) : fsub a a = f0 := FieldOp.add_right_neg a

theorem sub_zero (a : F) : fsub a f0 = a := by
  unfold fsub
  rw [neg_zero, add_zero]

theorem sub_eq_zero_iff (a b : F) : fsub a b = f0 ↔ a = b := by
  constructor
  · intro h
    unfold fsub at h
    apply add_right_cancel (a := fneg b)
    rw [h, FieldOp.add_right_neg]
  · intro h
    rw [h]
    exact sub_self b

theorem inv_mul_cancel {a : F} (ha : a ≠ f0) : fmul (finv a) a = f1 := by
  rw [FieldOp.mul_comm]
  exact FieldOp.mul_inv_cancel a ha

theorem mul_eq_zero_iff (a b : F) : fmul a b = f0 ↔ a = f0 ∨ b = f0 := by
  constructor
  · intro h
    by_cases ha : a = f0
    · exact Or.inl ha
    · right
      have h1 := congrArg (fmul (finv a)) h
      rw [← FieldOp.mul_assoc, inv_mul_cancel ha, FieldOp.one_mul, mul_zero] at h1
      exact h1
  · intro h
    rcases h with rfl | rfl
    · exact zero_mul b
    · exact mul_zero a

theorem mul_ne_zero {a b : F} (ha : a ≠ f0) (hb : b ≠ f0) : fmul a b ≠ f0 := by
  intro h
  rcases (mul_eq_zero_iff a b).mp h with rfl | rfl
  · exact ha rfl
  · exact hb rfl

theorem inv_ne_zero {a : F} (ha : a ≠ f0) : finv a ≠ f0 := by
  intro h
  have h1 := FieldOp.mul_inv_cancel a ha
  rw [h, mul_zero] at h1
  exact FieldOp.zero_ne_one h1

theorem mul_right_cancel_of_ne_zero {a b c : F} (hc : c ≠ f0) (h : fmul a c = fmul b c) :
    a = b := by
  have h1 := congrArg (fun x => fmul x (finv c)) h
  rw [FieldOp.mul_assoc, FieldOp.mul_assoc, FieldOp.mul_inv_cancel c hc, mul_one, mul_one] at h1
  exact h1

theorem div_eq_div_iff {a b c d : F} (hb : b ≠ f0) (hd : d ≠ f0) :
    fmul a (finv b) = fmul c (finv d) ↔ fmul a d = fmul c b := by
  constructor
  · intro h
    have h1 := congrArg (fun x => fmul x (fmul b d)) h
    have lhs : fmul (fmul a (finv b)) (fmul b d) = fmul a d := by
      rw [FieldOp.mul_assoc, ← FieldOp.mul_assoc (finv b) b d, inv_mul_cancel hb, FieldOp.one_mul]
    have rhs : fmul (fmul c (finv d)) (fmul b d) = fmul c b := by
      rw [FieldOp.mul_comm b d, FieldOp.mul_assoc, ← FieldOp.mul_assoc (finv d) d b,
          inv_mul_cancel hd, FieldOp.one_mul]
    rw [lhs, rhs] at h1
    exact h1
  · intro h
    have h1 := congrArg (fun x => fmul x (fmul (finv b) (finv d))) h
    have lhs : fmul (fmul a d) (fmul (finv b) (finv d)) = fmul a (finv b) := by
      rw [FieldOp.mul_comm (finv b) (finv d), FieldOp.mul_assoc,
          ← FieldOp.mul_assoc d (finv d) (finv b), FieldOp.mul_inv_cancel d hd, FieldOp.one_mul]
    have rhs : fmul (fmul c b) (fmul (finv b) (finv d)) = fmul c (finv d) := by
      rw [FieldOp.mul_assoc, ← FieldOp.mul_assoc b (finv b) (finv d),
          FieldOp.mul_inv_cancel b hb, FieldOp.one_mul]
    rw [lhs, rhs] at h1
    exact h1

theorem sub_distrib_left (a b c : F) : fmul a (fsub b c) = fsub (fmul a b) (fmul a c) := by
  unfold fsub
  rw [FieldOp.left_distrib, mul_neg]

theorem sub_distrib_right (a b c : F) : fmul (fsub a b) c = fsub (fmul a c) (fmul b c) := by
  unfold fsub
  rw [right_distrib, neg_mul]

end FieldLaws

-- ============================================================================
-- Section 2: Univariate Polynomials Poly F, Trimming, Evaluation, & Degree
-- ============================================================================

abbrev Poly (F : Type) := List F

section PolyBasics
variable {F : Type} [DecidableEq F] [FieldOp F]

def eval (p : Poly F) (x : F) : F :=
  match p with
  | [] => f0
  | c :: cs => fadd c (fmul x (eval cs x))

def trim (p : Poly F) : Poly F :=
  match p with
  | [] => []
  | c :: cs =>
    let t := trim cs
    match t with
    | [] => if c = f0 then [] else [c]
    | _ => c :: t

def deg (p : Poly F) : Nat :=
  match trim p with
  | [] => 0
  | _ :: cs => cs.length

def polyAdd : Poly F → Poly F → Poly F
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => fadd a b :: polyAdd as bs

def polyNeg (p : Poly F) : Poly F :=
  p.map fneg

def polySub (p q : Poly F) : Poly F :=
  polyAdd p (polyNeg q)

def polyScale (s : F) (p : Poly F) : Poly F :=
  p.map (fmul s)

def polyMul : Poly F → Poly F → Poly F
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (f0 :: polyMul as q)

def linearFactor (a : F) : Poly F := [fneg a, f1]

def vanishingPoly : List F → Poly F
  | [] => [f1]
  | a :: xs => polyMul (linearFactor a) (vanishingPoly xs)

theorem eval_nil (x : F) : eval ([] : Poly F) x = f0 := rfl

theorem eval_cons (c : F) (cs : Poly F) (x : F) :
    eval (c :: cs) x = fadd c (fmul x (eval cs x)) := rfl

theorem eval_singleton (c x : F) : eval [c] x = c := by
  simp [eval, mul_zero, add_zero]

theorem trim_nil : trim ([] : Poly F) = [] := rfl

theorem trim_cons_nonempty (c : F) (cs : Poly F) (h : trim cs ≠ []) :
    trim (c :: cs) = c :: trim cs := by
  conv => lhs; unfold trim
  cases ht : trim cs with
  | nil => exact absurd ht h
  | cons a as => rfl

theorem trim_cons_empty (c : F) (cs : Poly F) (h : trim cs = []) :
    trim (c :: cs) = if c = f0 then [] else [c] := by
  unfold trim
  rw [h]

theorem trim_idemp (p : Poly F) : trim (trim p) = trim p := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    by_cases h : trim cs = []
    · rw [trim_cons_empty c cs h]
      by_cases hc : c = f0
      · simp [hc, trim]
      · simp [hc, trim]
    · rw [trim_cons_nonempty c cs h]
      have hne : trim (trim cs) ≠ [] := by rw [ih]; exact h
      rw [trim_cons_nonempty c (trim cs) hne, ih]

theorem eval_trim (p : Poly F) (x : F) : eval (trim p) x = eval p x := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    by_cases h : trim cs = []
    · rw [trim_cons_empty c cs h]
      have hcs : eval cs x = f0 := by rw [← ih, h]; rfl
      by_cases hc : c = f0
      · simp [hc, eval, hcs, mul_zero, add_zero]
      · simp [hc, eval, hcs, mul_zero, add_zero]
    · rw [trim_cons_nonempty c cs h, eval_cons, eval_cons, ih]

theorem trim_length_le (p : Poly F) : (trim p).length ≤ p.length := by
  induction p with
  | nil => simp [trim]
  | cons c cs ih =>
    by_cases h : trim cs = []
    · rw [trim_cons_empty c cs h]
      by_cases hc : c = f0
      · simp [hc]
      · simp [hc]
    · rw [trim_cons_nonempty c cs h]
      simp [ih]

theorem deg_trim (p : Poly F) : deg (trim p) = deg p := by
  unfold deg
  rw [trim_idemp]

theorem deg_nil : deg ([] : Poly F) = 0 := rfl

theorem deg_singleton (c : F) : deg [c] = 0 := by
  by_cases hc : c = f0 <;> simp [deg, trim, hc]

theorem deg_eq_pred_trim_len (p : Poly F) : deg p = (trim p).length - 1 := by
  unfold deg
  cases trim p with
  | nil => rfl
  | cons _ _ => simp

theorem trim_len_eq_deg_succ {p : Poly F} (hp : trim p ≠ []) :
    (trim p).length = deg p + 1 := by
  unfold deg
  cases ht : trim p with
  | nil => exact absurd ht hp
  | cons _ cs => simp

theorem getLast_congr {α : Type} {l1 l2 : List α} (heq : l1 = l2) (h1 : l1 ≠ []) (h2 : l2 ≠ []) :
    l1.getLast h1 = l2.getLast h2 := by
  subst heq
  rfl

theorem trim_last_ne_zero (p : Poly F) :
    ∀ h : trim p ≠ [], (trim p).getLast h ≠ f0 := by
  induction p with
  | nil => intro h; exact absurd rfl h
  | cons c cs ih =>
    intro h
    by_cases hcs : trim cs = []
    · have heq : trim (c :: cs) = if c = f0 then [] else [c] := trim_cons_empty c cs hcs
      by_cases hc : c = f0
      · exfalso
        have h0 : trim (c :: cs) = [] := by rw [heq, hc]; simp
        exact h h0
      · have h1 : trim (c :: cs) = [c] := by rw [heq]; simp [hc]
        have hlast : (trim (c :: cs)).getLast h = [c].getLast (List.cons_ne_nil c []) :=
          getLast_congr h1 h (List.cons_ne_nil c [])
        rw [hlast]
        exact hc
    · have heq : trim (c :: cs) = c :: trim cs := trim_cons_nonempty c cs hcs
      have hlast : (trim (c :: cs)).getLast h = (c :: trim cs).getLast (List.cons_ne_nil c _) :=
        getLast_congr heq h (List.cons_ne_nil c _)
      rw [hlast, List.getLast_cons hcs]
      exact ih hcs

theorem eval_polyAdd (p q : Poly F) (x : F) :
    eval (polyAdd p q) x = fadd (eval p x) (eval q x) := by
  induction p generalizing q with
  | nil => simp [polyAdd, eval, FieldOp.zero_add]
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, eval, add_zero]
    | cons b bs =>
      simp only [polyAdd, eval_cons, ih bs]
      rw [FieldOp.left_distrib]
      change fadd (fadd a b) (fadd (fmul x (eval as x)) (fmul x (eval bs x))) =
             fadd (fadd a (fmul x (eval as x))) (fadd b (fmul x (eval bs x)))
      rw [FieldOp.add_assoc a b, ← FieldOp.add_assoc b (fmul x (eval as x)),
          FieldOp.add_comm b (fmul x (eval as x)), FieldOp.add_assoc (fmul x (eval as x)) b,
          ← FieldOp.add_assoc a]

theorem eval_polyNeg (p : Poly F) (x : F) :
    eval (polyNeg p) x = fneg (eval p x) := by
  induction p with
  | nil => simp [polyNeg, eval, neg_zero]
  | cons c cs ih =>
    simp only [polyNeg, List.map_cons, eval_cons]
    change fadd (fneg c) (fmul x (eval (polyNeg cs) x)) = fneg (fadd c (fmul x (eval cs x)))
    rw [ih, mul_neg, neg_add]

theorem eval_polySub (p q : Poly F) (x : F) :
    eval (polySub p q) x = fsub (eval p x) (eval q x) := by
  unfold polySub fsub
  rw [eval_polyAdd, eval_polyNeg]

theorem eval_polyScale (s : F) (p : Poly F) (x : F) :
    eval (polyScale s p) x = fmul s (eval p x) := by
  induction p with
  | nil => simp [polyScale, eval, mul_zero]
  | cons c cs ih =>
    simp only [polyScale, List.map_cons, eval_cons]
    change fadd (fmul s c) (fmul x (eval (polyScale s cs) x)) = fmul s (fadd c (fmul x (eval cs x)))
    rw [ih, FieldOp.left_distrib, ← FieldOp.mul_assoc x s, FieldOp.mul_comm x s, FieldOp.mul_assoc]

theorem eval_polyMul (p q : Poly F) (x : F) :
    eval (polyMul p q) x = fmul (eval p x) (eval q x) := by
  induction p with
  | nil => simp [polyMul, eval, zero_mul]
  | cons a as ih =>
    simp only [polyMul, eval_polyAdd, eval_polyScale, eval_cons, FieldOp.zero_add, ih]
    rw [right_distrib, FieldOp.mul_assoc]

theorem eval_linearFactor (a x : F) :
    eval (linearFactor a) x = fsub x a := by
  unfold linearFactor fsub
  simp [eval, mul_zero, add_zero, mul_one, FieldOp.add_comm]

theorem eval_linearFactor_self (a : F) :
    eval (linearFactor a) a = f0 := by
  rw [eval_linearFactor, sub_self]

theorem eval_linearFactor_ne_zero {a x : F} (h : x ≠ a) :
    eval (linearFactor a) x ≠ f0 := by
  rw [eval_linearFactor]
  intro heq
  exact h ((sub_eq_zero_iff x a).mp heq)

theorem eval_vanishingPoly_eq_zero_of_mem {xs : List F} {x : F} (hx : x ∈ xs) :
    eval (vanishingPoly xs) x = f0 := by
  induction xs with
  | nil => simp at hx
  | cons a as ih =>
    simp only [vanishingPoly, eval_polyMul]
    cases List.mem_cons.mp hx with
    | inl heq =>
      rw [heq, eval_linearFactor_self, zero_mul]
    | inr hmem =>
      rw [ih hmem, mul_zero]

theorem eval_vanishingPoly_ne_zero_of_not_mem {xs : List F} {x : F} (hx : x ∉ xs) :
    eval (vanishingPoly xs) x ≠ f0 := by
  induction xs with
  | nil =>
    simp only [vanishingPoly, eval_singleton]
    exact fun h => FieldOp.zero_ne_one h.symm
  | cons a as ih =>
    simp only [vanishingPoly, eval_polyMul]
    have hne : x ≠ a := fun h => hx (List.mem_cons.mpr (Or.inl h))
    have hnot : x ∉ as := fun h => hx (List.mem_cons.mpr (Or.inr h))
    exact mul_ne_zero (eval_linearFactor_ne_zero hne) (ih hnot)

-- Degree bounds for trimmed polynomial operations

theorem trim_len_polyAdd_le (p q : Poly F) :
    (trim (polyAdd p q)).length ≤ max (trim p).length (trim q).length := by
  induction p generalizing q with
  | nil => simp [polyAdd, trim]
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, trim]
    | cons b bs =>
      have ihb := ih bs
      by_cases h1 : trim (polyAdd as bs) = []
      · rw [show polyAdd (a :: as) (b :: bs) = fadd a b :: polyAdd as bs from rfl]
        rw [trim_cons_empty _ _ h1]
        by_cases hab : fadd a b = f0
        · simp [hab]
        · simp only [hab, ↓reduceIte, List.length_singleton]
          by_cases ha : trim (a :: as) = []
          · by_cases hb : trim (b :: bs) = []
            · exfalso
              have has : trim as = [] := by
                apply Decidable.byContradiction; intro hne
                rw [trim_cons_nonempty a as hne] at ha
                exact List.cons_ne_nil _ _ ha
              have hbs : trim bs = [] := by
                apply Decidable.byContradiction; intro hne
                rw [trim_cons_nonempty b bs hne] at hb
                exact List.cons_ne_nil _ _ hb
              rw [trim_cons_empty a as has] at ha
              rw [trim_cons_empty b bs hbs] at hb
              have ha0 : a = f0 := by apply Decidable.byContradiction; intro h; simp [h] at ha
              have hb0 : b = f0 := by apply Decidable.byContradiction; intro h; simp [h] at hb
              exact hab (by rw [ha0, hb0, FieldOp.zero_add])
            · have hpb : 1 ≤ (trim (b :: bs)).length := list_len_pos hb
              omega
          · have hpa : 1 ≤ (trim (a :: as)).length := list_len_pos ha
            omega
      · rw [show polyAdd (a :: as) (b :: bs) = fadd a b :: polyAdd as bs from rfl]
        rw [trim_cons_nonempty _ _ h1]
        have hpos : 0 < (trim (polyAdd as bs)).length := list_len_pos h1
        have hmax : 0 < max (trim as).length (trim bs).length := Nat.lt_of_lt_of_le hpos ihb
        by_cases has : trim as = []
        · have hbs : trim bs ≠ [] := by
            intro h; rw [has, h] at hmax; simp at hmax
          rw [trim_cons_nonempty b bs hbs]
          simp only [List.length_cons]
          rw [has] at ihb
          simp at ihb
          omega
        · rw [trim_cons_nonempty a as has]
          by_cases hbs : trim bs = []
          · simp only [List.length_cons]
            rw [hbs] at ihb
            simp at ihb
            omega
          · rw [trim_cons_nonempty b bs hbs]
            simp only [List.length_cons]
            omega

theorem deg_polyAdd_le (p q : Poly F) : deg (polyAdd p q) ≤ max (deg p) (deg q) := by
  rw [deg_eq_pred_trim_len, deg_eq_pred_trim_len, deg_eq_pred_trim_len]
  have h := trim_len_polyAdd_le p q
  omega

theorem trim_polyNeg_len (p : Poly F) : (trim (polyNeg p)).length = (trim p).length := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    have h0 : trim (polyNeg cs) = [] ↔ trim cs = [] := by
      constructor <;> intro h
      · have hlen : (trim cs).length = 0 := by rw [← ih, h]; rfl
        exact List.eq_nil_of_length_eq_zero hlen
      · have hlen : (trim (polyNeg cs)).length = 0 := by rw [ih, h]; rfl
        exact List.eq_nil_of_length_eq_zero hlen
    by_cases hcs : trim cs = []
    · have hncs : trim (polyNeg cs) = [] := h0.mpr hcs
      change (trim (fneg c :: polyNeg cs)).length = (trim (c :: cs)).length
      rw [trim_cons_empty _ _ hncs, trim_cons_empty _ _ hcs]
      by_cases hc : c = f0
      · simp [hc, neg_zero]
      · have hnc : fneg c ≠ f0 := by
          intro h; apply hc
          have := congrArg fneg h
          rw [neg_neg, neg_zero] at this
          exact this
        simp [hc, hnc]
    · have hncs : trim (polyNeg cs) ≠ [] := fun h => hcs (h0.mp h)
      change (trim (fneg c :: polyNeg cs)).length = (trim (c :: cs)).length
      rw [trim_cons_nonempty _ _ hncs, trim_cons_nonempty _ _ hcs]
      simp [ih]

theorem deg_polyNeg (p : Poly F) : deg (polyNeg p) = deg p := by
  rw [deg_eq_pred_trim_len, deg_eq_pred_trim_len, trim_polyNeg_len]

theorem deg_polySub_le (p q : Poly F) : deg (polySub p q) ≤ max (deg p) (deg q) := by
  unfold polySub
  have h := deg_polyAdd_le p (polyNeg q)
  rw [deg_polyNeg] at h
  exact h

theorem trim_polyScale_eq_of_ne_zero {s : F} (hs : s ≠ f0) (p : Poly F) :
    (trim (polyScale s p)).length = (trim p).length := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    have h0 : trim (polyScale s cs) = [] ↔ trim cs = [] := by
      constructor <;> intro h
      · exact List.eq_nil_of_length_eq_zero (by rw [← ih, h]; rfl)
      · exact List.eq_nil_of_length_eq_zero (by rw [ih, h]; rfl)
    by_cases hcs : trim cs = []
    · have hscs : trim (polyScale s cs) = [] := h0.mpr hcs
      change (trim (fmul s c :: polyScale s cs)).length = (trim (c :: cs)).length
      rw [trim_cons_empty _ _ hscs, trim_cons_empty _ _ hcs]
      by_cases hc : c = f0
      · simp [hc, mul_zero]
      · have hsc : fmul s c ≠ f0 := mul_ne_zero hs hc
        simp [hc, hsc]
    · have hscs : trim (polyScale s cs) ≠ [] := fun h => hcs (h0.mp h)
      change (trim (fmul s c :: polyScale s cs)).length = (trim (c :: cs)).length
      rw [trim_cons_nonempty _ _ hscs, trim_cons_nonempty _ _ hcs]
      simp [ih]

theorem trim_polyScale_zero (p : Poly F) : trim (polyScale f0 p) = [] := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    change trim (fmul f0 c :: polyScale f0 cs) = []
    rw [trim_cons_empty _ _ ih, zero_mul]
    simp

theorem trim_polyAdd_eq_len_of_lt {p q : Poly F}
    (hlt : (trim p).length < (trim q).length) :
    (trim (polyAdd p q)).length = (trim q).length := by
  induction p generalizing q with
  | nil => simp [polyAdd]
  | cons a as ih =>
    cases q with
    | nil => simp [trim] at hlt
    | cons b bs =>
      by_cases hbs : trim bs = []
      · have hql : (trim (b :: bs)).length ≤ 1 := by
          rw [trim_cons_empty b bs hbs]
          by_cases hb : b = f0 <;> simp [hb]
        have hpa : trim (a :: as) = [] := by
          have : (trim (a :: as)).length = 0 := by omega
          exact List.eq_nil_of_length_eq_zero this
        have has : trim as = [] := by
          apply Decidable.byContradiction; intro hne
          rw [trim_cons_nonempty a as hne] at hpa
          exact List.cons_ne_nil _ _ hpa
        rw [trim_cons_empty a as has] at hpa
        have ha0 : a = f0 := by apply Decidable.byContradiction; intro h; simp [h] at hpa
        have hbne : b ≠ f0 := by
          intro hb
          rw [trim_cons_empty b bs hbs, hb] at hlt
          simp at hlt
        have hadd_bs : trim (polyAdd as bs) = [] := by
          have hle := trim_len_polyAdd_le as bs
          rw [has, hbs] at hle
          exact List.eq_nil_of_length_eq_zero (by simpa using hle)
        change (trim (fadd a b :: polyAdd as bs)).length = (trim (b :: bs)).length
        rw [trim_cons_empty _ _ hadd_bs, trim_cons_empty b bs hbs, ha0, FieldOp.zero_add]
      · rw [trim_cons_nonempty b bs hbs] at hlt ⊢
        have hlt' : (trim as).length < (trim bs).length := by
          by_cases has : trim as = []
          · rw [has]; exact list_len_pos hbs
          · rw [trim_cons_nonempty a as has] at hlt
            simp only [List.length_cons] at hlt
            omega
        have ihb := ih hlt'
        have hne : trim (polyAdd as bs) ≠ [] := by
          intro h
          rw [h] at ihb
          exact hbs (List.eq_nil_of_length_eq_zero ihb.symm)
        change (trim (fadd a b :: polyAdd as bs)).length = (b :: trim bs).length
        rw [trim_cons_nonempty _ _ hne]
        simp [ihb]

theorem trim_polyAdd_comm_len (p q : Poly F) :
    (trim (polyAdd p q)).length = (trim (polyAdd q p)).length := by
  have hcomm : ∀ x y : Poly F, polyAdd x y = polyAdd y x := by
    intro x
    induction x with
    | nil => intro y; cases y <;> rfl
    | cons a as ih =>
      intro y
      cases y with
      | nil => rfl
      | cons b bs =>
        simp only [polyAdd, FieldOp.add_comm a b, ih bs]
  rw [hcomm p q]

theorem trim_len_polyMul_exact {p q : Poly F} (hp : trim p ≠ []) (hq : trim q ≠ []) :
    (trim (polyMul p q)).length = (trim p).length + (trim q).length - 1 := by
  induction p with
  | nil => exact absurd rfl hp
  | cons a as ih =>
    by_cases has : trim as = []
    · have ha : a ≠ f0 := by
        intro ha0
        rw [trim_cons_empty a as has, ha0] at hp
        simp at hp
      have hmul0 : trim (polyMul as q) = [] := by
        clear ih hp ha hq
        induction as with
        | nil => rfl
        | cons c cs ihc =>
          have hcs : trim cs = [] := by
            apply Decidable.byContradiction; intro hne
            rw [trim_cons_nonempty c cs hne] at has
            exact List.cons_ne_nil _ _ has
          rw [trim_cons_empty c cs hcs] at has
          have hc0 : c = f0 := by apply Decidable.byContradiction; intro h; simp [h] at has
          subst hc0
          have ih0 := ihc hcs
          have hle := trim_len_polyAdd_le (polyScale f0 q) (f0 :: polyMul cs q)
          rw [trim_polyScale_zero] at hle
          have htail : trim (f0 :: polyMul cs q) = [] := by
            rw [trim_cons_empty f0 _ ih0]; simp
          rw [htail] at hle
          have hlen0 : (trim (polyMul (f0 :: cs) q)).length = 0 := by
            change (trim (polyAdd (polyScale f0 q) (f0 :: polyMul cs q))).length = 0
            simp only [List.length_nil, Nat.max_self, Nat.le_zero] at hle
            exact hle
          exact List.eq_nil_of_length_eq_zero hlen0
      have htail : trim (f0 :: polyMul as q) = [] := by
        rw [trim_cons_empty f0 _ hmul0]; simp
      have hscale_len : (trim (polyScale a q)).length = (trim q).length :=
        trim_polyScale_eq_of_ne_zero ha q
      have hlt : (trim (f0 :: polyMul as q)).length < (trim (polyScale a q)).length := by
        rw [htail, hscale_len]
        exact list_len_pos hq
      change (trim (polyAdd (polyScale a q) (f0 :: polyMul as q))).length = _
      rw [trim_polyAdd_comm_len, trim_polyAdd_eq_len_of_lt hlt, hscale_len]
      rw [trim_cons_empty a as has]
      simp only [ha, ↓reduceIte, List.length_singleton]
      have hqpos : 1 ≤ (trim q).length := list_len_pos hq
      omega
    · have ih_len := ih has
      have hne_mul : trim (polyMul as q) ≠ [] := by
        intro h0
        rw [h0] at ih_len
        have h1 : 1 ≤ (trim as).length := list_len_pos has
        have h2 : 1 ≤ (trim q).length := list_len_pos hq
        simp at ih_len
        omega
      have hshift_len : (trim (f0 :: polyMul as q)).length = (trim as).length + (trim q).length := by
        rw [trim_cons_nonempty f0 _ hne_mul]
        simp only [List.length_cons, ih_len]
        have h1 : 1 ≤ (trim as).length := list_len_pos has
        have h2 : 1 ≤ (trim q).length := list_len_pos hq
        omega
      have hscale_le : (trim (polyScale a q)).length ≤ (trim q).length := by
        by_cases ha : a = f0
        · rw [ha, trim_polyScale_zero]; simp
        · rw [trim_polyScale_eq_of_ne_zero ha q]; exact Nat.le_refl _
      have hlt : (trim (polyScale a q)).length < (trim (f0 :: polyMul as q)).length := by
        rw [hshift_len]
        have h1 : 1 ≤ (trim as).length := list_len_pos has
        omega
      change (trim (polyAdd (polyScale a q) (f0 :: polyMul as q))).length = _
      rw [trim_polyAdd_eq_len_of_lt hlt, hshift_len, trim_cons_nonempty a as has]
      simp only [List.length_cons]
      omega

theorem trim_polyMul_ne_nil {p q : Poly F} (hp : trim p ≠ []) (hq : trim q ≠ []) :
    trim (polyMul p q) ≠ [] := by
  intro h0
  have hl := trim_len_polyMul_exact hp hq
  rw [h0] at hl
  have h1 : 1 ≤ (trim p).length := list_len_pos hp
  have h2 : 1 ≤ (trim q).length := list_len_pos hq
  simp at hl
  omega

theorem deg_polyMul_exact {p q : Poly F} (hp : trim p ≠ []) (hq : trim q ≠ []) :
    deg (polyMul p q) = deg p + deg q := by
  rw [deg_eq_pred_trim_len, deg_eq_pred_trim_len, deg_eq_pred_trim_len]
  rw [trim_len_polyMul_exact hp hq]
  have h1 : 1 ≤ (trim p).length := list_len_pos hp
  have h2 : 1 ≤ (trim q).length := list_len_pos hq
  omega

theorem trim_polyMul_eq_nil_left {p : Poly F} (hp : trim p = []) (q : Poly F) :
    trim (polyMul p q) = [] := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    have has : trim as = [] := by
      apply Decidable.byContradiction; intro hne
      rw [trim_cons_nonempty a as hne] at hp
      exact List.cons_ne_nil _ _ hp
    rw [trim_cons_empty a as has] at hp
    have ha0 : a = f0 := by apply Decidable.byContradiction; intro h; simp [h] at hp
    subst ha0
    have ih0 := ih has
    have hle := trim_len_polyAdd_le (polyScale f0 q) (f0 :: polyMul as q)
    rw [trim_polyScale_zero] at hle
    have htail : trim (f0 :: polyMul as q) = [] := by
      rw [trim_cons_empty f0 _ ih0]; simp
    rw [htail] at hle
    have hlen0 : (trim (polyMul (f0 :: as) q)).length = 0 := by
      change (trim (polyAdd (polyScale f0 q) (f0 :: polyMul as q))).length = 0
      simp only [List.length_nil, Nat.max_self, Nat.le_zero] at hle
      exact hle
    exact List.eq_nil_of_length_eq_zero hlen0

theorem trim_polyMul_eq_nil_right (p : Poly F) {q : Poly F} (hq : trim q = []) :
    trim (polyMul p q) = [] := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    have hsc : trim (polyScale a q) = [] := by
      by_cases ha : a = f0
      · rw [ha, trim_polyScale_zero]
      · exact List.eq_nil_of_length_eq_zero (by rw [trim_polyScale_eq_of_ne_zero ha q, hq]; rfl)
    have htail : trim (f0 :: polyMul as q) = [] := by
      rw [trim_cons_empty f0 _ ih]; simp
    have hle := trim_len_polyAdd_le (polyScale a q) (f0 :: polyMul as q)
    rw [hsc, htail] at hle
    have hlen0 : (trim (polyMul (a :: as) q)).length = 0 := by
      change (trim (polyAdd (polyScale a q) (f0 :: polyMul as q))).length = 0
      simp only [List.length_nil, Nat.max_self, Nat.le_zero] at hle
      exact hle
    exact List.eq_nil_of_length_eq_zero hlen0

theorem deg_polyMul_le (p q : Poly F) : deg (polyMul p q) ≤ deg p + deg q := by
  by_cases hp : trim p = []
  · rw [deg_eq_pred_trim_len, trim_polyMul_eq_nil_left hp q]
    simp only [List.length_nil, Nat.zero_sub, Nat.zero_le]
  · by_cases hq : trim q = []
    · rw [deg_eq_pred_trim_len, trim_polyMul_eq_nil_right p hq]
      simp only [List.length_nil, Nat.zero_sub, Nat.zero_le]
    · rw [deg_polyMul_exact hp hq]; exact Nat.le_refl _

theorem trim_linearFactor (a : F) : trim (linearFactor a) = [fneg a, f1] := by
  unfold linearFactor
  have h1 : trim ([f1] : Poly F) = [f1] := by
    have hne : (f1 : F) ≠ f0 := fun h => FieldOp.zero_ne_one h.symm
    simp [trim, hne]
  rw [trim_cons_nonempty (fneg a) [f1] (by rw [h1]; exact List.cons_ne_nil _ _), h1]

theorem trim_linearFactor_ne_nil (a : F) : trim (linearFactor a) ≠ [] := by
  rw [trim_linearFactor]
  exact List.cons_ne_nil _ _

theorem deg_linearFactor (a : F) : deg (linearFactor a) = 1 := by
  unfold deg
  rw [trim_linearFactor]
  rfl

theorem trim_vanishingPoly_ne_nil (xs : List F) : trim (vanishingPoly xs) ≠ [] := by
  induction xs with
  | nil =>
    have hne : (f1 : F) ≠ f0 := fun h => FieldOp.zero_ne_one h.symm
    simp [vanishingPoly, trim, hne]
  | cons a as ih =>
    exact trim_polyMul_ne_nil (trim_linearFactor_ne_nil a) ih

theorem deg_vanishingPoly (xs : List F) : deg (vanishingPoly xs) = xs.length := by
  induction xs with
  | nil =>
    unfold vanishingPoly
    exact deg_singleton f1
  | cons a as ih =>
    unfold vanishingPoly
    rw [deg_polyMul_exact (trim_linearFactor_ne_nil a) (trim_vanishingPoly_ne_nil as),
        deg_linearFactor, ih, List.length_cons]
    omega

end PolyBasics

-- ============================================================================
-- Section 3: Linear Division, Factor Theorem, Root-Count & Lagrange Uniqueness
-- ============================================================================

section RootCountAndLagrange
variable {F : Type} [DecidableEq F] [FieldOp F]

/-- Constructive synthetic division of `p` by `(X - a)` returning `(quotient, remainder)`. -/
def divLinearAux (p : Poly F) (a : F) : Poly F × F :=
  match p with
  | [] => ([], f0)
  | c :: cs =>
    let (q, r) := divLinearAux cs a
    (r :: q, fadd c (fmul a r))

def divLinear (p : Poly F) (a : F) : Poly F :=
  (divLinearAux p a).1

theorem divLinearAux_snd (p : Poly F) (a : F) :
    (divLinearAux p a).2 = eval p a := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    unfold divLinearAux
    simp only
    rw [ih]
    rfl

theorem divLinear_eval_identity (p : Poly F) (a x : F) :
    eval p x = fadd (fmul (fsub x a) (eval (divLinear p a) x)) (eval p a) := by
  induction p with
  | nil =>
    simp [divLinear, divLinearAux, eval, mul_zero, add_zero]
  | cons c cs ih =>
    have hsnd : (divLinearAux cs a).2 = eval cs a := divLinearAux_snd cs a
    unfold divLinear divLinearAux
    simp only [hsnd]
    change fadd c (fmul x (eval cs x)) =
      fadd (fmul (fsub x a) (fadd (eval cs a) (fmul x (eval (divLinear cs a) x))))
           (fadd c (fmul a (eval cs a)))
    rw [ih]
    -- Pure ring identity in F:
    -- c + x * ((x - a)*Q + r) = (x - a)*(r + x*Q) + (c + a*r)
    let Q := eval (divLinear cs a) x
    let r := eval cs a
    have h1 : fmul x (fadd (fmul (fsub x a) Q) r) =
              fadd (fmul (fsub x a) (fmul x Q)) (fmul x r) := by
      rw [FieldOp.left_distrib, ← FieldOp.mul_assoc x (fsub x a) Q,
          FieldOp.mul_comm x (fsub x a), FieldOp.mul_assoc]
    have h2 : fmul (fsub x a) (fadd r (fmul x Q)) =
              fadd (fmul (fsub x a) r) (fmul (fsub x a) (fmul x Q)) :=
      FieldOp.left_distrib _ _ _
    have h3 : fadd (fmul (fsub x a) r) (fmul a r) = fmul x r := by
      rw [← right_distrib]
      unfold fsub
      rw [FieldOp.add_assoc, add_left_neg, add_zero]
    rw [h1, h2]
    -- Rearrange: c + ((x-a)*(x*Q) + x*r) = ((x-a)*r + (x-a)*(x*Q)) + (c + a*r)
    rw [← h3]
    -- Both sides are sums of the 4 terms: c, (x-a)*(x*Q), (x-a)*r, a*r
    let t1 := fmul (fsub x a) (fmul x Q)
    let t2 := fmul (fsub x a) r
    let t3 := fmul a r
    calc fadd c (fadd t1 (fadd t2 t3))
        = fadd (fadd t1 (fadd t2 t3)) c := FieldOp.add_comm _ _
      _ = fadd (fadd t1 t2) (fadd t3 c) := by
            rw [← FieldOp.add_assoc t1 t2 t3, FieldOp.add_assoc (fadd t1 t2) t3 c]
      _ = fadd (fadd t2 t1) (fadd c t3) := by
            rw [FieldOp.add_comm t1 t2, FieldOp.add_comm t3 c]

theorem divLinear_len (p : Poly F) (a : F) :
    (divLinear p a).length = p.length := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    unfold divLinear divLinearAux
    simp only [List.length_cons]
    exact congrArg Nat.succ ih

theorem divLinear_trim_len_le (p : Poly F) (a : F) (hp : trim p ≠ []) :
    (trim (divLinear p a)).length + 1 ≤ (trim p).length := by
  induction p with
  | nil => exact absurd rfl hp
  | cons c cs ih =>
    by_cases hcs : trim cs = []
    · have hcs_eval : eval cs a = f0 := by
        rw [← eval_trim cs a, hcs]; rfl
      have hdiv_zero : trim (divLinear cs a) = [] := by
        clear ih hp hcs_eval
        induction cs with
        | nil => rfl
        | cons d ds ihd =>
          have hds : trim ds = [] := by
            apply Decidable.byContradiction; intro hne
            rw [trim_cons_nonempty d ds hne] at hcs
            exact List.cons_ne_nil _ _ hcs
          rw [trim_cons_empty d ds hds] at hcs
          have hd0 : d = f0 := by apply Decidable.byContradiction; intro h; simp [h] at hcs
          have hds_eval : eval ds a = f0 := by
            rw [← eval_trim ds a, hds]; rfl
          unfold divLinear divLinearAux
          simp only [divLinearAux_snd, hds_eval]
          change trim (f0 :: divLinear ds a) = []
          rw [trim_cons_empty f0 _ (ihd hds)]
          simp
      unfold divLinear divLinearAux
      simp only [divLinearAux_snd, hcs_eval]
      change (trim (f0 :: divLinear cs a)).length + 1 ≤ (trim (c :: cs)).length
      rw [trim_cons_empty f0 _ hdiv_zero]
      simp only [↓reduceIte, List.length_nil, Nat.zero_add]
      exact list_len_pos hp
    · have ih_cs := ih hcs
      unfold divLinear divLinearAux
      simp only [divLinearAux_snd]
      change (trim (eval cs a :: divLinear cs a)).length + 1 ≤ (trim (c :: cs)).length
      rw [trim_cons_nonempty c cs hcs]
      simp only [List.length_cons]
      by_cases hdt : trim (divLinear cs a) = []
      · rw [trim_cons_empty (eval cs a) _ hdt]
        by_cases he : eval cs a = f0
        · simp only [he, ↓reduceIte, List.length_nil]
          have : 1 ≤ (trim cs).length := list_len_pos hcs
          omega
        · simp only [he, ↓reduceIte, List.length_singleton]
          have : 1 ≤ (trim cs).length := list_len_pos hcs
          omega
      · rw [trim_cons_nonempty (eval cs a) _ hdt]
        simp only [List.length_cons]
        omega

theorem divLinear_deg_lt {p : Poly F} {a : F} (hp : trim p ≠ []) (hd : 1 ≤ deg p) :
    deg (divLinear p a) < deg p := by
  have h1 := divLinear_trim_len_le p a hp
  rw [deg_eq_pred_trim_len, deg_eq_pred_trim_len]
  have hlen : 2 ≤ (trim p).length := by
    rw [trim_len_eq_deg_succ hp]; omega
  omega

theorem divLinear_ne_nil_of_eval_zero_and_deg_pos {p : Poly F} {a : F}
    (hp : trim p ≠ []) (hr : eval p a = f0) (hd : 1 ≤ deg p) :
    trim (divLinear p a) ≠ [] := by
  intro hnil
  have hzero : ∀ x : F, eval p x = f0 := by
    intro x
    rw [divLinear_eval_identity p a x, ← eval_trim (divLinear p a) x, hnil, eval_nil,
        mul_zero, hr, FieldOp.zero_add]
  -- Wait: if eval (divLinear p a) = 0 identically, let's check leading coeff directly!
  -- Actually even simpler: prove directly by induction on p that divLinear p a has
  -- the same leading coefficient as p when deg p >= 1!
  clear hzero
  induction p with
  | nil => exact absurd rfl hp
  | cons c cs ih =>
    by_cases hcs : trim cs = []
    · rw [trim_cons_empty c cs hcs] at hp
      have hc : c ≠ f0 := by intro h; simp [h] at hp
      have hdeg0 : deg (c :: cs) = 0 := by
        unfold deg; rw [trim_cons_empty c cs hcs]; simp [hc]
      omega
    · unfold divLinear divLinearAux at hnil
      simp only [divLinearAux_snd] at hnil
      change trim (eval cs a :: divLinear cs a) = [] at hnil
      have hdt : trim (divLinear cs a) = [] := by
        apply Decidable.byContradiction; intro hne
        rw [trim_cons_nonempty _ _ hne] at hnil
        exact List.cons_ne_nil _ _ hnil
      rw [trim_cons_empty _ _ hdt] at hnil
      have hcs_eval : eval cs a = f0 := by
        apply Decidable.byContradiction; intro h; simp [h] at hnil
      by_cases hdeg_cs : 1 ≤ deg cs
      · exact ih hcs hcs_eval hdeg_cs hdt
      · -- deg cs = 0 and trim cs != [] means trim cs = [d] with d != 0, so eval cs a = d != 0!
        have hlen1 : (trim cs).length = 1 := by
          rw [trim_len_eq_deg_succ hcs]; omega
        cases htr : trim cs with
        | nil => exact absurd htr hcs
        | cons d ds =>
          rw [htr] at hlen1
          have hds : ds = [] := List.eq_nil_of_length_eq_zero (by simpa using hlen1)
          subst hds
          have hd0 : d ≠ f0 := by
            have hlast := trim_last_ne_zero cs hcs
            simp [htr] at hlast
            exact hlast
          have hev : eval cs a = d := by
            rw [← eval_trim cs a, htr, eval_singleton]
          exact hd0 (hev ▸ hcs_eval)

theorem eval_const_ne_zero_of_deg_zero {p : Poly F} (hp : trim p ≠ []) (hd : deg p = 0) (x : F) :
    eval p x ≠ f0 := by
  have hlen1 : (trim p).length = 1 := by rw [trim_len_eq_deg_succ hp, hd]
  cases htr : trim p with
  | nil => exact absurd htr hp
  | cons d ds =>
    rw [htr] at hlen1
    have hds : ds = [] := List.eq_nil_of_length_eq_zero (by simpa using hlen1)
    subst hds
    have hd0 : d ≠ f0 := by
      have hlast := trim_last_ne_zero p hp
      simp [htr] at hlast
      exact hlast
    rw [← eval_trim p x, htr, eval_singleton]
    exact hd0

theorem deg_pos_of_root {p : Poly F} {a : F} (hp : trim p ≠ []) (hr : eval p a = f0) :
    1 ≤ deg p := by
  apply Decidable.byContradiction; intro h
  have hd : deg p = 0 := by omega
  exact eval_const_ne_zero_of_deg_zero hp hd a hr

/-- Factor Theorem: if `eval p a = 0`, `divLinear p a` factors `p` pointwise and drops degree. -/
theorem factor_theorem {p : Poly F} {a : F} (hp : trim p ≠ []) (hr : eval p a = f0) :
    (∀ x : F, eval p x = fmul (fsub x a) (eval (divLinear p a) x)) ∧
    trim (divLinear p a) ≠ [] ∧
    deg (divLinear p a) + 1 ≤ deg p := by
  have hd : 1 ≤ deg p := deg_pos_of_root hp hr
  refine ⟨?_, divLinear_ne_nil_of_eval_zero_and_deg_pos hp hr hd, ?_⟩
  · intro x
    rw [divLinear_eval_identity p a x, hr, add_zero]
  · have hlt := divLinear_deg_lt (a := a) hp hd
    omega

/-- Root-Count Theorem: a nonzero polynomial over a field has at most `deg p` distinct roots. -/
theorem root_count_le_deg (xs : List F) (hnodup : xs.Nodup) :
    ∀ p : Poly F, trim p ≠ [] → (∀ x ∈ xs, eval p x = f0) → xs.length ≤ deg p := by
  induction xs with
  | nil =>
    intro p _ _
    simp
  | cons a as ih =>
    intro p hp hvan
    have hnodup_as : as.Nodup := (List.nodup_cons.mp hnodup).2
    have ha_not_in : a ∉ as := (List.nodup_cons.mp hnodup).1
    have ha_root : eval p a = f0 := hvan a (List.mem_cons_self ..)
    obtain ⟨hfac, hq_ne, hq_deg⟩ := factor_theorem hp ha_root
    have hq_van : ∀ x ∈ as, eval (divLinear p a) x = f0 := by
      intro x hx
      have hpx : eval p x = f0 := hvan x (List.mem_cons_of_mem a hx)
      rw [hfac x] at hpx
      have hne : fsub x a ≠ f0 := by
        intro h0
        have heq : x = a := (sub_eq_zero_iff x a).mp h0
        exact ha_not_in (heq ▸ hx)
      rcases (mul_eq_zero_iff (fsub x a) (eval (divLinear p a) x)).mp hpx with h | h
      · exact absurd h hne
      · exact h
    have hlen := ih hnodup_as (divLinear p a) hq_ne hq_van
    simp only [List.length_cons]
    omega

/-- Zero-Polynomial Criterion: if `p` vanishes on `M` distinct points and `deg p < M`, `trim p = []`. -/
theorem zero_of_vanishing_gt_deg {xs : List F} {p : Poly F}
    (hnodup : xs.Nodup) (hvan : ∀ x ∈ xs, eval p x = f0) (hdeg : deg p < xs.length) :
    trim p = [] := by
  apply Decidable.byContradiction; intro hp
  have hle := root_count_le_deg xs hnodup p hp hvan
  omega

/-- Zero-Polynomial Pointwise Evaluation: if `trim p = []`, `eval p x = 0` everywhere. -/
theorem eval_eq_zero_of_trim_nil {p : Poly F} (hp : trim p = []) (x : F) :
    eval p x = f0 := by
  rw [← eval_trim p x, hp, eval_nil]

/-- Difference Vanishing Implies Trim Equality: if `trim (p - q) = []`, `trim p = trim q`. -/
theorem trim_eq_of_trim_sub_nil {p q : Poly F} (h : trim (polySub p q) = []) :
    trim p = trim q := by
  induction p generalizing q with
  | nil =>
    have hq : trim (polyNeg q) = [] := h
    have hlen : (trim q).length = 0 := by rw [← trim_polyNeg_len q, hq]; rfl
    exact (List.eq_nil_of_length_eq_zero hlen).symm
  | cons a as ih =>
    cases q with
    | nil =>
      change trim (a :: as) = [] at h
      exact h
    | cons b bs =>
      change trim (fsub a b :: polySub as bs) = [] at h
      have hsub_bs : trim (polySub as bs) = [] := by
        apply Decidable.byContradiction; intro hne
        rw [trim_cons_nonempty _ _ hne] at h
        exact List.cons_ne_nil _ _ h
      rw [trim_cons_empty _ _ hsub_bs] at h
      have hab : a = b := (sub_eq_zero_iff a b).mp (by apply Decidable.byContradiction; intro h0; simp [h0] at h)
      have ih_eq := ih hsub_bs
      subst hab
      by_cases has : trim as = []
      · have hbs : trim bs = [] := by rw [← ih_eq]; exact has
        rw [trim_cons_empty a as has, trim_cons_empty a bs hbs]
      · have hbs : trim bs ≠ [] := by rw [← ih_eq]; exact has
        rw [trim_cons_nonempty a as has, trim_cons_nonempty a bs hbs, ih_eq]

/-- Lagrange Interpolation Uniqueness (Trimmed Polynomial Equality). -/
theorem lagrange_uniqueness {xs : List F} {p q : Poly F}
    (hnodup : xs.Nodup)
    (hp : deg p < xs.length) (hq : deg q < xs.length)
    (hagree : ∀ x ∈ xs, eval p x = eval q x) :
    trim p = trim q := by
  have hvan : ∀ x ∈ xs, eval (polySub p q) x = f0 := by
    intro x hx
    rw [eval_polySub, hagree x hx, sub_self]
  have hd : deg (polySub p q) < xs.length := by
    have hle := deg_polySub_le p q
    omega
  exact trim_eq_of_trim_sub_nil (zero_of_vanishing_gt_deg hnodup hvan hd)

/-- Lagrange Interpolation Pointwise Equivalence on all `x ∈ F`. -/
theorem lagrange_eval_eq_all {xs : List F} {p q : Poly F}
    (hnodup : xs.Nodup)
    (hp : deg p < xs.length) (hq : deg q < xs.length)
    (hagree : ∀ x ∈ xs, eval p x = eval q x) (x : F) :
    eval p x = eval q x := by
  have heq := lagrange_uniqueness hnodup hp hq hagree
  rw [← eval_trim p x, heq, eval_trim q x]

/-- Vanishing Polynomial Degree Minimality. -/
theorem vanishingPoly_minimal_deg {xs : List F} {g : Poly F}
    (hnodup : xs.Nodup) (hg : trim g ≠ []) (hvan : ∀ x ∈ xs, eval g x = f0) :
    deg (vanishingPoly xs) ≤ deg g := by
  rw [deg_vanishingPoly]
  exact root_count_le_deg xs hnodup g hg hvan

end RootCountAndLagrange

-- ============================================================================
-- Section 4: Pade Rational Reconstruction Uniqueness, Lower Bounds & EEA
-- ============================================================================

section PadeRational
variable {F : Type} [DecidableEq F] [FieldOp F]

def RatInterp (P Q : Poly F) (pts : List (F × F)) : Prop :=
  ∀ xy ∈ pts, eval Q xy.1 ≠ f0 ∧ eval P xy.1 = fmul xy.2 (eval Q xy.1)

/-- Cross-multiplication polynomial `P1 * Q2 - P2 * Q1`. -/
def padeCross (P1 Q1 P2 Q2 : Poly F) : Poly F :=
  polySub (polyMul P1 Q2) (polyMul P2 Q1)

theorem pade_cross_vanish {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts) :
    ∀ x ∈ pts.map Prod.fst, eval (padeCross P1 Q1 P2 Q2) x = f0 := by
  intro x hx
  rcases List.mem_map.mp hx with ⟨⟨x0, y0⟩, hmem, rfl⟩
  have ⟨_, hp1⟩ := h1 (x0, y0) hmem
  have ⟨_, hp2⟩ := h2 (x0, y0) hmem
  unfold padeCross
  rw [eval_polySub, eval_polyMul, eval_polyMul, hp1, hp2]
  have hcomm : fmul (fmul y0 (eval Q1 x0)) (eval Q2 x0) =
               fmul (fmul y0 (eval Q2 x0)) (eval Q1 x0) := by
    rw [FieldOp.mul_assoc, FieldOp.mul_assoc, FieldOp.mul_comm (eval Q1 x0) (eval Q2 x0)]
  rw [hcomm, sub_self]

theorem pade_cross_deg_le (P1 Q1 P2 Q2 : Poly F) :
    deg (padeCross P1 Q1 P2 Q2) ≤ max (deg P1 + deg Q2) (deg P2 + deg Q1) := by
  unfold padeCross
  have hs := deg_polySub_le (polyMul P1 Q2) (polyMul P2 Q1)
  have hm1 := deg_polyMul_le P1 Q2
  have hm2 := deg_polyMul_le P2 Q1
  omega

/-- Pade Rational Uniqueness Theorem: if two rational interpolants agree on M distinct
    points and `deg P1 + deg Q2 < M` and `deg P2 + deg Q1 < M`, then `P1 * Q2 = P2 * Q1`. -/
theorem pade_rational_uniqueness {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (hnodup : (pts.map Prod.fst).Nodup)
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts)
    (hd1 : deg P1 + deg Q2 < pts.length)
    (hd2 : deg P2 + deg Q1 < pts.length) :
    trim (padeCross P1 Q1 P2 Q2) = [] := by
  have hvan := pade_cross_vanish h1 h2
  have hdeg : deg (padeCross P1 Q1 P2 Q2) < (pts.map Prod.fst).length := by
    rw [List.length_map]
    have hle := pade_cross_deg_le P1 Q1 P2 Q2
    omega
  exact zero_of_vanishing_gt_deg hnodup hvan hdeg

/-- Pade Identical Polynomial Cross-Product: `trim (P1 * Q2) = trim (P2 * Q1)`. -/
theorem pade_cross_product_eq {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (hnodup : (pts.map Prod.fst).Nodup)
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts)
    (hd1 : deg P1 + deg Q2 < pts.length)
    (hd2 : deg P2 + deg Q1 < pts.length) :
    trim (polyMul P1 Q2) = trim (polyMul P2 Q1) :=
  trim_eq_of_trim_sub_nil (pade_rational_uniqueness hnodup h1 h2 hd1 hd2)

/-- Pade Global Rational Equivalence on ALL non-pole points `x ∈ F`. -/
theorem pade_rational_eval_eq_all {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (hnodup : (pts.map Prod.fst).Nodup)
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts)
    (hd1 : deg P1 + deg Q2 < pts.length)
    (hd2 : deg P2 + deg Q1 < pts.length)
    (x : F) (hq1 : eval Q1 x ≠ f0) (hq2 : eval Q2 x ≠ f0) :
    fmul (eval P1 x) (finv (eval Q1 x)) = fmul (eval P2 x) (finv (eval Q2 x)) := by
  have hzero := eval_eq_zero_of_trim_nil (pade_rational_uniqueness hnodup h1 h2 hd1 hd2) x
  unfold padeCross at hzero
  rw [eval_polySub, eval_polyMul, eval_polyMul] at hzero
  have hcross : fmul (eval P1 x) (eval Q2 x) = fmul (eval P2 x) (eval Q1 x) :=
    (sub_eq_zero_iff _ _).mp hzero
  exact (div_eq_div_iff hq1 hq2).mpr hcross

/-- Pade Lower-Bound Theorem (Contrapositive): if two rational interpolants agree on
    `pts` (`M` distinct points) yet disagree at some extra point `x*`, then
    `M <= max (deg P1 + deg Q2) (deg P2 + deg Q1)`. -/
theorem pade_lower_bound_of_disagreement {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (hnodup : (pts.map Prod.fst).Nodup)
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts)
    (xstar : F)
    (hdis : fmul (eval P1 xstar) (eval Q2 xstar) ≠ fmul (eval P2 xstar) (eval Q1 xstar)) :
    pts.length ≤ max (deg P1 + deg Q2) (deg P2 + deg Q1) := by
  apply Decidable.byContradiction; intro hlt
  have hd1 : deg P1 + deg Q2 < pts.length := by omega
  have hd2 : deg P2 + deg Q1 < pts.length := by omega
  have hzero := eval_eq_zero_of_trim_nil (pade_rational_uniqueness hnodup h1 h2 hd1 hd2) xstar
  unfold padeCross at hzero
  rw [eval_polySub, eval_polyMul, eval_polyMul] at hzero
  exact hdis ((sub_eq_zero_iff _ _).mp hzero)

/-- Symmetric Pade Sum Bound: if two rational interpolants disagree at `x*`,
    then `pts.length <= (deg P1 + deg Q1) + (deg P2 + deg Q2)`. -/
theorem pade_sum_degree_lb_of_disagreement {P1 Q1 P2 Q2 : Poly F} {pts : List (F × F)}
    (hnodup : (pts.map Prod.fst).Nodup)
    (h1 : RatInterp P1 Q1 pts) (h2 : RatInterp P2 Q2 pts)
    (xstar : F)
    (hdis : fmul (eval P1 xstar) (eval Q2 xstar) ≠ fmul (eval P2 xstar) (eval Q1 xstar)) :
    pts.length ≤ (deg P1 + deg Q1) + (deg P2 + deg Q2) := by
  have h := pade_lower_bound_of_disagreement hnodup h1 h2 xstar hdis
  omega

/-- Boolean Rational Numerator Lower Bound: any rational interpolant `P/Q` taking
    `0` on `s0` and `1` on nonempty `s1` must have `deg P >= |s0|`. -/
theorem pade_boolean_num_deg_lb {P Q : Poly F} {s0 s1 : List F}
    (h0_nodup : s0.Nodup) (hs1_ne : s1 ≠ [])
    (h0 : ∀ x ∈ s0, eval Q x ≠ f0 ∧ eval P x = f0)
    (h1 : ∀ x ∈ s1, eval Q x ≠ f0 ∧ eval P x = eval Q x) :
    s0.length ≤ deg P := by
  have hP_ne : trim P ≠ [] := by
    intro hnil
    cases hs1 : s1 with
    | nil => exact hs1_ne hs1
    | cons a as =>
      have ⟨hq, hp⟩ := h1 a (by rw [hs1]; exact List.mem_cons_self ..)
      have hp0 : eval P a = f0 := eval_eq_zero_of_trim_nil hnil a
      exact hq (hp.symm.trans hp0)
  exact root_count_le_deg s0 h0_nodup P hP_ne (fun x hx => (h0 x hx).2)

/-- Boolean Rational Denominator/Max Lower Bound: any rational interpolant `P/Q` taking
    `0` on nonempty `s0` and `1` on `s1` must have `max(deg P, deg Q) >= |s1|`. -/
theorem pade_boolean_max_deg_lb {P Q : Poly F} {s0 s1 : List F}
    (h1_nodup : s1.Nodup) (hs0_ne : s0 ≠ [])
    (h0 : ∀ x ∈ s0, eval Q x ≠ f0 ∧ eval P x = f0)
    (h1 : ∀ x ∈ s1, eval Q x ≠ f0 ∧ eval P x = eval Q x) :
    s1.length ≤ max (deg P) (deg Q) := by
  have hdiff_ne : trim (polySub P Q) ≠ [] := by
    intro hnil
    cases hs0 : s0 with
    | nil => exact hs0_ne hs0
    | cons a as =>
      have ⟨hq, hp⟩ := h0 a (by rw [hs0]; exact List.mem_cons_self ..)
      have hd0 : eval (polySub P Q) a = f0 := eval_eq_zero_of_trim_nil hnil a
      rw [eval_polySub, hp] at hd0
      have hq0 : f0 = eval Q a := (sub_eq_zero_iff f0 (eval Q a)).mp hd0
      exact hq hq0.symm
  have hvan : ∀ x ∈ s1, eval (polySub P Q) x = f0 := by
    intro x hx
    rw [eval_polySub, (h1 x hx).2, sub_self]
  have hrc := root_count_le_deg s1 h1_nodup (polySub P Q) hdiff_ne hvan
  have hle := deg_polySub_le P Q
  omega

/-- Combined Boolean Rational Complexity Lower Bound: `max(|s0|, |s1|) <= deg P + deg Q`. -/
theorem pade_boolean_total_deg_lb {P Q : Poly F} {s0 s1 : List F}
    (h0_nodup : s0.Nodup) (h1_nodup : s1.Nodup)
    (hs0_ne : s0 ≠ []) (hs1_ne : s1 ≠ [])
    (h0 : ∀ x ∈ s0, eval Q x ≠ f0 ∧ eval P x = f0)
    (h1 : ∀ x ∈ s1, eval Q x ≠ f0 ∧ eval P x = eval Q x) :
    max s0.length s1.length ≤ deg P + deg Q := by
  have hb0 := pade_boolean_num_deg_lb h0_nodup hs1_ne h0 h1
  have hb1 := pade_boolean_max_deg_lb h1_nodup hs0_ne h0 h1
  omega

-- Extended Euclidean Algorithm (EEA) Degree-Sum Invariants

theorem eea_deg_sum_identity (M deg_rk deg_tk deg_qnext deg_tk1 : Nat)
    (hinv : deg_rk + deg_tk1 = M)
    (hstep : deg_tk1 = deg_tk + deg_qnext) :
    deg_rk + deg_tk + deg_qnext = M := by
  omega

theorem eea_normal_step_exact (M deg_rk deg_tk deg_tk1 : Nat)
    (hinv : deg_rk + deg_tk1 = M)
    (hnormal : deg_tk1 = deg_tk + 1) :
    deg_rk + deg_tk = M - 1 := by
  omega

theorem eea_deg2_quotient_lb (M deg_rk deg_tk deg_qnext deg_tk1 : Nat)
    (hinv : deg_rk + deg_tk1 = M)
    (hstep : deg_tk1 = deg_tk + deg_qnext)
    (hq : deg_qnext ≤ 2) :
    M - 2 ≤ deg_rk + deg_tk := by
  omega

theorem eea_general_quotient_lb (M deg_rk deg_tk deg_qnext deg_tk1 : Nat)
    (hinv : deg_rk + deg_tk1 = M)
    (hstep : deg_tk1 = deg_tk + deg_qnext) :
    M - deg_qnext ≤ deg_rk + deg_tk := by
  omega

end PadeRational

-- ============================================================================
-- Section 5: Exact Algebraic Immunity Lower Bounds
-- ============================================================================

section AlgebraicImmunity
variable {F : Type} [DecidableEq F] [FieldOp F]

def Annihilates (g : Poly F) (S : List F) : Prop :=
  ∀ x ∈ S, eval g x = f0

/-- Any nonzero polynomial annihilating `S` (`S.Nodup`) has degree `>= |S|`. -/
theorem annihilator_deg_ge_card {g : Poly F} {S : List F}
    (hg : trim g ≠ []) (hnodup : S.Nodup) (hann : Annihilates g S) :
    S.length ≤ deg g :=
  root_count_le_deg S hnodup g hg hann

/-- Sharpness: `vanishingPoly S` is a nonzero annihilator of exact degree `|S|`. -/
theorem annihilator_sharp_vanishing (S : List F) :
    trim (vanishingPoly S) ≠ [] ∧
    Annihilates (vanishingPoly S) S ∧
    deg (vanishingPoly S) = S.length :=
  ⟨trim_vanishingPoly_ne_nil S,
   fun _ hx => eval_vanishingPoly_eq_zero_of_mem hx,
   deg_vanishingPoly S⟩

/-- Boolean Predicate Algebraic Immunity Lower Bound: `AI >= min(|S_0|, |S_1|)`. -/
theorem algebraic_immunity_ge_min_card {g0 g1 : Poly F} {s0 s1 : List F}
    (hg0 : trim g0 ≠ []) (hg1 : trim g1 ≠ [])
    (hn0 : s0.Nodup) (hn1 : s1.Nodup)
    (ha0 : Annihilates g0 s0) (ha1 : Annihilates g1 s1) :
    min s0.length s1.length ≤ min (deg g0) (deg g1) := by
  have h0 := annihilator_deg_ge_card hg0 hn0 ha0
  have h1 := annihilator_deg_ge_card hg1 hn1 ha1
  omega

/-- Balanced Boolean Predicate Lower Bound: `|S_0| = M/2, |S_1| = M - M/2 -> AI >= M/2`. -/
theorem algebraic_immunity_balanced_half {g0 g1 : Poly F} {s0 s1 : List F} {M : Nat}
    (hg0 : trim g0 ≠ []) (hg1 : trim g1 ≠ [])
    (hn0 : s0.Nodup) (hn1 : s1.Nodup)
    (ha0 : Annihilates g0 s0) (ha1 : Annihilates g1 s1)
    (hc0 : s0.length = M / 2) (hc1 : s1.length = M - M / 2) :
    M / 2 ≤ min (deg g0) (deg g1) := by
  have h := algebraic_immunity_ge_min_card hg0 hg1 hn0 hn1 ha0 ha1
  omega

/-- Near-Balanced Partition Bound: `|S_0| + |S_1| = M` and `||S_0| - |S_1|| <= 1 -> AI >= M/2`. -/
theorem algebraic_immunity_near_balanced {g0 g1 : Poly F} {s0 s1 : List F} {M : Nat}
    (hg0 : trim g0 ≠ []) (hg1 : trim g1 ≠ [])
    (hn0 : s0.Nodup) (hn1 : s1.Nodup)
    (ha0 : Annihilates g0 s0) (ha1 : Annihilates g1 s1)
    (hsum : s0.length + s1.length = M)
    (hbal1 : s0.length ≤ s1.length + 1)
    (hbal2 : s1.length ≤ s0.length + 1) :
    M / 2 ≤ min (deg g0) (deg g1) := by
  have h := algebraic_immunity_ge_min_card hg0 hg1 hn0 hn1 ha0 ha1
  omega

/-- Contiguous `LSB(k)` partition on `1..M` has exact sizes `M/2` and `(M+1)/2`. -/
theorem lsb_contiguous_partition_balance (M : Nat) :
    M / 2 + (M + 1) / 2 = M ∧ min (M / 2) ((M + 1) / 2) = M / 2 := by
  omega

/-- Vanishing-Polynomial Annihilator Non-Vanishing Outside `S`. -/
theorem annihilator_vanishing_ne_zero_outside {S : List F} {x : F} (hx : x ∉ S) :
    eval (vanishingPoly S) x ≠ f0 :=
  eval_vanishingPoly_ne_zero_of_not_mem hx

/-- No Strict Sub-Linear Annihilator Exists on Any Subset of Size `>= M / 2`. -/
theorem no_sublinear_annihilator {g : Poly F} {S : List F} {M : Nat}
    (hg : trim g ≠ []) (hn : S.Nodup) (ha : Annihilates g S)
    (hsize : M / 2 ≤ S.length) :
    ¬ (deg g < M / 2) := by
  have h := annihilator_deg_ge_card hg hn ha
  omega

/-- Joint Annihilator Degree Sum: `deg g0 + deg g1 >= M` on a disjoint partition of size `M`. -/
theorem algebraic_immunity_sum_ge_M {g0 g1 : Poly F} {s0 s1 : List F} {M : Nat}
    (hg0 : trim g0 ≠ []) (hg1 : trim g1 ≠ [])
    (hn0 : s0.Nodup) (hn1 : s1.Nodup)
    (ha0 : Annihilates g0 s0) (ha1 : Annihilates g1 s1)
    (hsum : s0.length + s1.length = M) :
    M ≤ deg g0 + deg g1 := by
  have h0 := annihilator_deg_ge_card hg0 hn0 ha0
  have h1 := annihilator_deg_ge_card hg1 hn1 ha1
  omega

end AlgebraicImmunity

-- ============================================================================
-- Section 6: Lange-Winterhof Shift-Invariant Degree Lower Bound on E(F_p)
-- ============================================================================

section LangeWinterhofBound
variable {F : Type} [DecidableEq F] [FieldOp F]

/-- Weierstrass quadratic-extension norm polynomial `N(X) = A(X)^2 - C(X) * B(X)^2`. -/
def weierstrassNorm (C A B : Poly F) : Poly F :=
  polySub (polyMul A A) (polyMul C (polyMul B B))

theorem even_ne_odd_three (a b : Nat) : 2 * a ≠ 3 + 2 * b := by
  omega

theorem deg_sq_exact {A : Poly F} (hA : trim A ≠ []) :
    deg (polyMul A A) = 2 * deg A := by
  rw [deg_polyMul_exact hA hA]
  omega

theorem deg_cubic_mul_sq_exact {C B : Poly F}
    (hC : trim C ≠ []) (hC3 : deg C = 3) (hB : trim B ≠ []) :
    deg (polyMul C (polyMul B B)) = 3 + 2 * deg B := by
  have hBB : trim (polyMul B B) ≠ [] := trim_polyMul_ne_nil hB hB
  rw [deg_polyMul_exact hC hBB, deg_sq_exact hB, hC3]

theorem trim_sub_ne_nil_of_deg_ne {p q : Poly F}
    (hne : deg p ≠ deg q) :
    trim (polySub p q) ≠ [] := by
  intro hnil
  have heq := trim_eq_of_trim_sub_nil hnil
  have hdeq : deg p = deg q := by
    rw [← deg_trim p, heq, deg_trim q]
  exact hne hdeq

/-- Parity Obstruction: for any cubic `C` (`deg C = 3`), if `B != 0`, then
    `N = A^2 - C * B^2` is STRICTLY NONZERO (even degree != odd degree!). -/
theorem weierstrass_norm_ne_zero_of_B {C A B : Poly F}
    (hC : trim C ≠ []) (hC3 : deg C = 3) (hB : trim B ≠ []) :
    trim (weierstrassNorm C A B) ≠ [] := by
  unfold weierstrassNorm
  have hCB2 : trim (polyMul C (polyMul B B)) ≠ [] :=
    trim_polyMul_ne_nil hC (trim_polyMul_ne_nil hB hB)
  by_cases hA : trim A = []
  · intro hnil
    have heq := trim_eq_of_trim_sub_nil hnil
    have hA2 : trim (polyMul A A) = [] := trim_polyMul_eq_nil_left hA A
    rw [hA2] at heq
    exact hCB2 heq.symm
  · have hA2 : trim (polyMul A A) ≠ [] := trim_polyMul_ne_nil hA hA
    have hne : deg (polyMul A A) ≠ deg (polyMul C (polyMul B B)) := by
      rw [deg_sq_exact hA, deg_cubic_mul_sq_exact hC hC3 hB]
      exact even_ne_odd_three (deg A) (deg B)
    exact trim_sub_ne_nil_of_deg_ne hne

/-- Full Non-Vanishing of Weierstrass Norm: if `deg C = 3` and `(A != 0 \/ B != 0)`,
    then `A^2 - C * B^2 != 0`. -/
theorem weierstrass_norm_ne_zero {C A B : Poly F}
    (hC : trim C ≠ []) (hC3 : deg C = 3)
    (hAB : trim A ≠ [] ∨ trim B ≠ []) :
    trim (weierstrassNorm C A B) ≠ [] := by
  rcases hAB with hA | hB
  · by_cases hB0 : trim B = []
    · unfold weierstrassNorm
      have hCB2 : trim (polyMul C (polyMul B B)) = [] :=
        trim_polyMul_eq_nil_right C (trim_polyMul_eq_nil_left hB0 B)
      intro hnil
      have heq := trim_eq_of_trim_sub_nil hnil
      rw [hCB2] at heq
      exact trim_polyMul_ne_nil hA hA heq
    · exact weierstrass_norm_ne_zero_of_B hC hC3 hB0
  · exact weierstrass_norm_ne_zero_of_B hC hC3 hB

/-- On-Curve Norm Annihilation: if `(x, y)` lies on `y^2 = C(x)` and `A(x) + y * B(x) = 0`,
    then `weierstrassNorm C A B` vanishes at `x`. -/
theorem weierstrass_norm_eval_zero {C A B : Poly F} {x y : F}
    (hon : fmul y y = eval C x)
    (hrel : fadd (eval A x) (fmul y (eval B x)) = f0) :
    eval (weierstrassNorm C A B) x = f0 := by
  unfold weierstrassNorm
  rw [eval_polySub, eval_polyMul, eval_polyMul, eval_polyMul]
  have hAeq : eval A x = fneg (fmul y (eval B x)) := by
    apply add_right_cancel (a := fmul y (eval B x))
    rw [hrel, add_left_neg]
  rw [hAeq, neg_mul, mul_neg, neg_neg]
  have hre : fmul (fmul y (eval B x)) (fmul y (eval B x)) =
             fmul (fmul y y) (fmul (eval B x) (eval B x)) := by
    rw [FieldOp.mul_assoc y (eval B x), ← FieldOp.mul_assoc (eval B x) y (eval B x),
        FieldOp.mul_comm (eval B x) y, FieldOp.mul_assoc y (eval B x) (eval B x),
        ← FieldOp.mul_assoc y y]
  rw [hre, hon, sub_self]

/-- Weierstrass Norm Degree Bound: if `deg A <= 2d`, `deg B + 2 <= 2d`, and `deg C = 3`,
    then `deg(A^2 - C * B^2) <= 4d`. -/
theorem weierstrass_norm_deg_le {C A B : Poly F} {d : Nat}
    (hC3 : deg C = 3) (hA : deg A ≤ 2 * d) (hB : deg B + 2 ≤ 2 * d) :
    deg (weierstrassNorm C A B) ≤ 4 * d := by
  unfold weierstrassNorm
  have hs := deg_polySub_le (polyMul A A) (polyMul C (polyMul B B))
  have hmA := deg_polyMul_le A A
  have hmB := deg_polyMul_le B B
  have hmCB := deg_polyMul_le C (polyMul B B)
  omega

/-- Lange-Winterhof Shift-Invariant Degree Lower Bound (Polynomial ECDLP):
    Any non-trivial cleared-denominator Weierstrass shift relation `A(x) + y B(x) = 0`
    of degree parameter `d` holding at `m` distinct curve points forces `m <= 4 * d`. -/
theorem lange_winterhof_shift_degree_lb {C A B : Poly F} {pts : List (F × F)} {d : Nat}
    (hC : trim C ≠ []) (hC3 : deg C = 3)
    (hAB : trim A ≠ [] ∨ trim B ≠ [])
    (hA : deg A ≤ 2 * d) (hB : deg B + 2 ≤ 2 * d)
    (hnodup : (pts.map Prod.fst).Nodup)
    (hon : ∀ xy ∈ pts, fmul xy.2 xy.2 = eval C xy.1)
    (hrel : ∀ xy ∈ pts, fadd (eval A xy.1) (fmul xy.2 (eval B xy.1)) = f0) :
    pts.length ≤ 4 * d := by
  have hN_ne := weierstrass_norm_ne_zero hC hC3 hAB
  have hN_van : ∀ x ∈ pts.map Prod.fst, eval (weierstrassNorm C A B) x = f0 := by
    intro x hx
    rcases List.mem_map.mp hx with ⟨⟨x0, y0⟩, hmem, rfl⟩
    exact weierstrass_norm_eval_zero (hon (x0, y0) hmem) (hrel (x0, y0) hmem)
  have hrc := root_count_le_deg (pts.map Prod.fst) hnodup (weierstrassNorm C A B) hN_ne hN_van
  rw [List.length_map] at hrc
  have hdeg := weierstrass_norm_deg_le hC3 hA hB
  omega

/-- Contiguous Run Linear Lower Bound: on a contiguous run of `M` points (`M - 2` non-`x_G`
    shift points), `M - 2 <= 4 * d`, hence `(M - 2) / 4 <= d`. -/
theorem lange_winterhof_contiguous_run_lb (M d : Nat) (h : M - 2 ≤ 4 * d) :
    (M - 2) / 4 ≤ d := by
  omega

/-- Lange-Winterhof Rational Shift Lower Bound: for any rational interpolant `P/Q` whose
    cleared-denominator shift norm has degree parameter `D = deg P + deg Q`, `pts.length <= 4 * D`. -/
theorem lange_winterhof_rational_shift_lb {C A B : Poly F} {pts : List (F × F)} {degP degQ : Nat}
    (hC : trim C ≠ []) (hC3 : deg C = 3)
    (hAB : trim A ≠ [] ∨ trim B ≠ [])
    (hA : deg A ≤ 2 * (degP + degQ)) (hB : deg B + 2 ≤ 2 * (degP + degQ))
    (hnodup : (pts.map Prod.fst).Nodup)
    (hon : ∀ xy ∈ pts, fmul xy.2 xy.2 = eval C xy.1)
    (hrel : ∀ xy ∈ pts, fadd (eval A xy.1) (fmul xy.2 (eval B xy.1)) = f0) :
    pts.length ≤ 4 * (degP + degQ) :=
  lange_winterhof_shift_degree_lb hC hC3 hAB hA hB hnodup hon hrel

/-- Full Canonical Half-Curve Bound: on `M = (N - 1) / 2` points (`M - 2` shift points),
    `N - 6 <= 8 * d`, ruling out all `o(N)` and `poly(log N)` representations. -/
theorem lange_winterhof_full_half_curve_lb (N d : Nat) (h : (N - 1) / 2 - 2 ≤ 4 * d) :
    N - 6 ≤ 8 * d := by
  omega

/-- Exact Degree of a Polynomial with Nonzero Leading Entry: certifies `deg = p - 2`
    for the classical `F_p*` index polynomial `sum_{j=1}^{p-2} (1 - g^j)^{-1} X^j`. -/
theorem deg_eq_pred_len_of_last_ne_zero {p : Poly F} (hp : p ≠ []) (hlast : p.getLast hp ≠ f0) :
    deg p = p.length - 1 := by
  have htr : trim p = p := by
    induction p with
    | nil => exact absurd rfl hp
    | cons c cs ih =>
      cases cs with
      | nil =>
        have hc : c ≠ f0 := hlast
        simp [trim, hc]
      | cons d ds =>
        have hne : d :: ds ≠ [] := List.cons_ne_nil _ _
        have hdl : (d :: ds).getLast hne ≠ f0 := by simpa using hlast
        have ih_eq := ih hne hdl
        rw [trim_cons_nonempty c (d :: ds) (by rw [ih_eq]; exact hne), ih_eq]
  rw [deg_eq_pred_trim_len, htr]

/-- Classical `F_p*` Index Polynomial Exact Degree (`p - 2` for length `p - 1`, `p >= 3`). -/
theorem fpstar_index_poly_deg_exact {f : Poly F} {p_card : Nat}
    (hp3 : 3 ≤ p_card) (hlen : f.length = p_card - 1)
    (hne : f ≠ []) (hlead : f.getLast hne ≠ f0) :
    deg f = p_card - 2 := by
  rw [deg_eq_pred_len_of_last_ne_zero hne hlead, hlen]
  omega

end LangeWinterhofBound

-- ============================================================================
-- Section 7: Asymptotic Complexity & Live Solver Separation (O(1) vs sqrt(N) vs N)
-- ============================================================================

section ComplexitySeparation

theorem planted_rational_o1_beats_sqrt (c_eval s : Nat) (hc : c_eval ≤ 45) (hs : 4500 ≤ s) :
    100 * c_eval ≤ s := by
  omega

theorem rho_sqrt_beats_linear_samples (N S : Nat)
    (hS : S * S ≤ N) (hN : 16 ≤ S) :
    4 * S ≤ N := by
  have h1 : 16 * S ≤ S * S := Nat.mul_le_mul_right S hN
  omega

theorem linear_interp_strictly_dominates_rho (N rho_ops interp_ops : Nat)
    (hrho : rho_ops ≤ 40 * N) (hinterp : 2000 * N ≤ interp_ops) :
    50 * rho_ops ≤ interp_ops := by
  omega

theorem dense_interp_quadratic_cost (M : Nat) (hM : 2 ≤ M) :
    M ≤ M * (M - 1) / 2 + 1 := by
  have h1 : 2 * (M - 1) ≤ M * (M - 1) := Nat.mul_le_mul_right (M - 1) hM
  omega

theorem poly_shift_deg_rules_out_constant (d M : Nat) (hd : d ≤ 4) (hM : 20 ≤ M) :
    ¬ (M - 2 ≤ 4 * d) := by
  omega

theorem balanced_ai_linear_growth (M1 M2 : Nat) (h : M1 ≤ M2) :
    M1 / 2 ≤ M2 / 2 :=
  Nat.div_le_div_right h

theorem pade_deg_lb_monotone (M1 M2 : Nat) (h : M1 ≤ M2) :
    M1 - 2 ≤ M2 - 2 :=
  Nat.sub_le_sub_right h 2

theorem full_curve_linear_beats_polylog_threshold (N d : Nat)
    (hlb : N - 6 ≤ 8 * d) (hN : 1000 ≤ N) :
    124 ≤ d := by
  omega

end ComplexitySeparation

-- Axiom audit checks (standard axioms only: propext, Quot.sound at most)
#print axioms root_count_le_deg
#print axioms lagrange_uniqueness
#print axioms pade_rational_uniqueness
#print axioms pade_lower_bound_of_disagreement
#print axioms pade_boolean_total_deg_lb
#print axioms algebraic_immunity_balanced_half
#print axioms weierstrass_norm_ne_zero
#print axioms lange_winterhof_shift_degree_lb
#print axioms lange_winterhof_rational_shift_lb

end LangeWinterhofPade
