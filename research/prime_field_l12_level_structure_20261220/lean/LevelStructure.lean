/-
  Core Lean 4 formalization for Experiment L12 (`L12-LEVEL-STRUCTURE-20261220`).
  Zero external dependencies (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only).

  Proves that the 3-division polynomial
      psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2
  characterizes affine 3-torsion on a short Weierstrass curve y^2 = x^3 + A x + B
  over any field F: whenever 2y != 0,
      x([2]P) = x(P)  <->  psi_3(x) = 0,
  and when psi_3(x) = 0, y([2]P) = -y(P), so [2]P = -P (i.e., [3]P = O).
-/

namespace L12LevelStructure

class Field (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : F, add a b = add b a
  zero_add : ∀ a : F, add zero a = a
  add_left_neg : ∀ a : F, add (neg a) a = zero
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : F, mul a b = mul b a
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one
  zero_ne_one : zero ≠ one

section Algebra

variable {F : Type} [Field F]

local notation "zeroF" => Field.zero (F := F)
local notation "oneF" => Field.one (F := F)
local infixl:65 " +F " => Field.add
local prefix:75 "-F " => Field.neg
local infixl:70 " *F " => Field.mul

def subF (a b : F) : F := a +F (-F b)
local infixl:65 " -F " => subF

def sq (a : F) : F := a *F a
def cube (a : F) : F := a *F a *F a
def pow4 (a : F) : F := sq (sq a)

def ofNatF : Nat → F
  | 0 => zeroF
  | 1 => oneF
  | n + 1 => ofNatF n +F oneF

theorem add_zero (a : F) : a +F zeroF = a := by
  rw [Field.add_comm, Field.zero_add]

theorem add_right_neg (a : F) : a +F (-F a) = zeroF := by
  rw [Field.add_comm, Field.add_left_neg]

theorem mul_one (a : F) : a *F oneF = a := by
  rw [Field.mul_comm, Field.one_mul]

theorem right_distrib (a b c : F) : (a +F b) *F c = a *F c +F b *F c := by
  rw [Field.mul_comm, Field.left_distrib, Field.mul_comm c a, Field.mul_comm c b]

theorem add_left_cancel {a b c : F} (h : a +F b = a +F c) : b = c := by
  have h1 : (-F a) +F (a +F b) = (-F a) +F (a +F c) := congrArg (Field.add (-F a)) h
  rw [← Field.add_assoc, ← Field.add_assoc, Field.add_left_neg, Field.zero_add, Field.zero_add] at h1
  exact h1

theorem mul_zero (a : F) : a *F zeroF = zeroF := by
  have h : a *F zeroF +F a *F zeroF = a *F zeroF +F zeroF := by
    rw [← Field.left_distrib, Field.zero_add, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : F) : zeroF *F a = zeroF := by
  rw [Field.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : F} (h : a +F b = zeroF) : b = -F a := by
  apply add_left_cancel (a := a)
  rw [h, add_right_neg]

theorem neg_neg (a : F) : -F (-F a) = a := by
  symm
  exact neg_eq_of_add_eq_zero (Field.add_left_neg a)

theorem neg_zero : -F (zeroF : F) = zeroF := by
  symm
  exact neg_eq_of_add_eq_zero (Field.zero_add zeroF)

theorem neg_add (a b : F) : -F (a +F b) = (-F a) +F (-F b) := by
  symm
  apply neg_eq_of_add_eq_zero
  calc (a +F b) +F ((-F a) +F (-F b))
      = (a +F (-F a)) +F (b +F (-F b)) := by
        rw [Field.add_assoc, ← Field.add_assoc b (-F a) (-F b),
            Field.add_comm b (-F a), Field.add_assoc (-F a) b (-F b), ← Field.add_assoc]
    _ = zeroF +F zeroF := by rw [add_right_neg, add_right_neg]
    _ = zeroF := Field.zero_add zeroF

theorem mul_neg (a b : F) : a *F (-F b) = -F (a *F b) := by
  apply neg_eq_of_add_eq_zero
  rw [← Field.left_distrib, add_right_neg, mul_zero]

theorem neg_mul (a b : F) : (-F a) *F b = -F (a *F b) := by
  rw [Field.mul_comm, mul_neg, Field.mul_comm]

theorem sub_self (a : F) : a -F a = zeroF := add_right_neg a

theorem sub_eq_zero_iff (a b : F) : a -F b = zeroF ↔ a = b := by
  constructor
  · intro h
    have h1 : (a +F (-F b)) +F b = zeroF +F b := congrArg (fun z => z +F b) h
    rw [Field.add_assoc, Field.add_left_neg, add_zero, Field.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact sub_self b

theorem neg_eq_zero_iff (a : F) : -F a = zeroF ↔ a = zeroF := by
  constructor
  · intro h
    have h1 := congrArg Field.neg h
    rw [neg_neg, neg_zero] at h1
    exact h1
  · intro h
    rw [h, neg_zero]

theorem mul_eq_zero_of_left {a b : F} (ha : a ≠ zeroF) (h : a *F b = zeroF) : b = zeroF := by
  have h1 : Field.inv a *F (a *F b) = Field.inv a *F zeroF := congrArg (Field.mul (Field.inv a)) h
  rw [← Field.mul_assoc, Field.mul_comm (Field.inv a) a, Field.mul_inv_cancel a ha,
      Field.one_mul, mul_zero] at h1
  exact h1

theorem sq_ne_zero {a : F} (ha : a ≠ zeroF) : sq a ≠ zeroF := by
  intro h
  exact ha (mul_eq_zero_of_left ha h)

theorem mul_left_eq_zero_iff {a b : F} (ha : a ≠ zeroF) : a *F b = zeroF ↔ b = zeroF := by
  constructor
  · exact mul_eq_zero_of_left ha
  · intro hb; rw [hb, mul_zero]

theorem mul_sub (a b c : F) : a *F (b -F c) = a *F b -F a *F c := by
  unfold subF
  rw [Field.left_distrib, mul_neg]

theorem two_mul (a : F) : ofNatF 2 *F a = a +F a := by
  change (oneF +F oneF) *F a = a +F a
  rw [right_distrib, Field.one_mul]

theorem three_mul (a : F) : ofNatF 3 *F a = (a +F a) +F a := by
  change ((oneF +F oneF) +F oneF) *F a = (a +F a) +F a
  rw [right_distrib, right_distrib, Field.one_mul]

theorem ofNatF_add (m n : Nat) : (ofNatF (m + n) : F) = ofNatF m +F ofNatF n := by
  induction n with
  | zero =>
    rw [Nat.add_zero]
    change ofNatF m = ofNatF m +F zeroF
    symm
    exact add_zero (ofNatF m)
  | succ k ih =>
    rw [Nat.add_succ]
    cases k with
    | zero =>
      rw [Nat.add_zero]
      cases m with
      | zero =>
        change oneF = zeroF +F oneF
        symm
        exact Field.zero_add oneF
      | succ j =>
        rfl
    | succ k' =>
      change ofNatF (m + (k' + 1)) +F oneF = ofNatF m +F (ofNatF (k' + 1) +F oneF)
      rw [ih, Field.add_assoc]

theorem ofNatF_mul (m n : Nat) : (ofNatF (m * n) : F) = ofNatF m *F ofNatF n := by
  induction n with
  | zero =>
    rw [Nat.mul_zero]
    change zeroF = ofNatF m *F zeroF
    symm
    exact mul_zero (ofNatF m)
  | succ k ih =>
    rw [Nat.mul_succ, ofNatF_add, ih]
    cases k with
    | zero =>
      change ofNatF m *F zeroF +F ofNatF m = ofNatF m *F oneF
      rw [mul_zero, Field.zero_add, mul_one]
    | succ k' =>
      change ofNatF m *F ofNatF (k' + 1) +F ofNatF m = ofNatF m *F (ofNatF (k' + 1) +F oneF)
      rw [Field.left_distrib, mul_one]

/-- The 3-division polynomial psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2. -/
def psi3 (A B x : F) : F :=
  (ofNatF 3 *F pow4 x +F ofNatF 6 *F A *F sq x +F ofNatF 12 *F B *F x) -F sq A

/-- Doubling slope lambda = (3 x^2 + A) / (2 y). -/
def doubleSlope (A x y : F) : F :=
  (ofNatF 3 *F sq x +F A) *F Field.inv (ofNatF 2 *F y)

/-- x-coordinate of [2]P: x([2]P) = lambda^2 - 2 x. -/
def xDouble (A x y : F) : F :=
  sq (doubleSlope A x y) -F ofNatF 2 *F x

/-- y-coordinate of [2]P: y([2]P) = lambda (x - x([2]P)) - y. -/
def yDouble (A x y : F) : F :=
  doubleSlope A x y *F (x -F xDouble A x y) -F y

theorem sq_mul (a b : F) : sq (a *F b) = sq a *F sq b := by
  unfold sq
  calc (a *F b) *F (a *F b)
      = a *F (b *F (a *F b)) := Field.mul_assoc _ _ _
    _ = a *F ((b *F a) *F b) := by rw [Field.mul_assoc b a b]
    _ = a *F ((a *F b) *F b) := by rw [Field.mul_comm b a]
    _ = a *F (a *F (b *F b)) := by rw [Field.mul_assoc a b b]
    _ = (a *F a) *F (b *F b) := (Field.mul_assoc _ _ _).symm

theorem sq_add (a b : F) : sq (a +F b) = sq a +F ofNatF 2 *F (a *F b) +F sq b := by
  unfold sq
  rw [right_distrib, Field.left_distrib, Field.left_distrib, two_mul, Field.mul_comm b a]
  rw [Field.add_assoc (a *F a) (a *F b) (a *F b +F b *F b),
      ← Field.add_assoc (a *F b) (a *F b) (b *F b),
      ← Field.add_assoc (a *F a) (a *F b +F a *F b) (b *F b)]

theorem sq_two_y_mul_sq_slope {A x y : F} (h2y : ofNatF 2 *F y ≠ zeroF) :
    sq (ofNatF 2 *F y) *F sq (doubleSlope A x y) = sq (ofNatF 3 *F sq x +F A) := by
  unfold doubleSlope
  rw [sq_mul (ofNatF 3 *F sq x +F A) (Field.inv (ofNatF 2 *F y)),
      ← Field.mul_assoc, Field.mul_comm (sq (ofNatF 2 *F y)) (sq (ofNatF 3 *F sq x +F A)),
      Field.mul_assoc, ← sq_mul, Field.mul_inv_cancel (ofNatF 2 *F y) h2y]
  unfold sq
  rw [Field.one_mul, mul_one]

/-- Key algebraic identity: (2 y)^2 * (x([2]P) - x) = -psi_3(x) on y^2 = x^3 + A x + B. -/
theorem four_y_sq_mul_xDouble_sub_x {A B x y : F}
    (hcurve : sq y = cube x +F A *F x +F B)
    (h2y : ofNatF 2 *F y ≠ zeroF) :
    sq (ofNatF 2 *F y) *F (xDouble A x y -F x) = -F (psi3 A B x) := by
  have hx_sub : xDouble A x y -F x = sq (doubleSlope A x y) -F ofNatF 3 *F x := by
    unfold xDouble subF
    rw [Field.add_assoc, ← neg_add, two_mul, three_mul]
  rw [hx_sub, mul_sub, sq_two_y_mul_sq_slope h2y]
  have hsq2y : sq (ofNatF 2 *F y) = ofNatF 4 *F sq y := by
    rw [sq_mul]
    have h4 : sq (ofNatF 2 : F) = ofNatF 4 := by
      unfold sq; exact (ofNatF_mul 2 2).symm
    rw [h4]
  have h12 : sq (ofNatF 2 *F y) *F (ofNatF 3 *F x) = ofNatF 12 *F x *F sq y := by
    rw [hsq2y]
    have hc : (ofNatF 4 : F) *F ofNatF 3 = ofNatF 12 := (ofNatF_mul 4 3).symm
    calc (ofNatF 4 *F sq y) *F (ofNatF 3 *F x)
        = (ofNatF 4 *F ofNatF 3) *F (x *F sq y) := by
          rw [Field.mul_assoc, Field.mul_comm (sq y) (ofNatF 3 *F x),
              Field.mul_assoc (ofNatF 3) x (sq y), ← Field.mul_assoc]
      _ = ofNatF 12 *F x *F sq y := by rw [hc, ← Field.mul_assoc]
  rw [h12, hcurve]
  -- Expand LHS: (3 x^2 + A)^2 - 12 x (x^3 + A x + B)
  have h9x4 : sq (ofNatF 3 *F sq x) = ofNatF 9 *F pow4 x := by
    rw [sq_mul]
    have h9 : sq (ofNatF 3 : F) = ofNatF 9 := by unfold sq; exact (ofNatF_mul 3 3).symm
    rw [h9]; rfl
  have h6Ax2 : ofNatF 2 *F ((ofNatF 3 *F sq x) *F A) = ofNatF 6 *F A *F sq x := by
    have h6 : (ofNatF 2 : F) *F ofNatF 3 = ofNatF 6 := (ofNatF_mul 2 3).symm
    calc ofNatF 2 *F ((ofNatF 3 *F sq x) *F A)
        = (ofNatF 2 *F ofNatF 3) *F (A *F sq x) := by
          rw [Field.mul_assoc (ofNatF 3) (sq x) A, Field.mul_comm (sq x) A,
              ← Field.mul_assoc]
      _ = ofNatF 6 *F A *F sq x := by rw [h6, ← Field.mul_assoc]
  have hLHS1 : sq (ofNatF 3 *F sq x +F A) = ofNatF 9 *F pow4 x +F ofNatF 6 *F A *F sq x +F sq A := by
    rw [sq_add, h9x4, h6Ax2]
  have hxx3 : x *F cube x = pow4 x := by
    unfold pow4 sq cube
    rw [Field.mul_assoc, Field.mul_assoc]
  have h12exp : ofNatF 12 *F x *F (cube x +F A *F x +F B) =
      ofNatF 12 *F pow4 x +F ofNatF 12 *F A *F sq x +F ofNatF 12 *F B *F x := by
    rw [Field.left_distrib, Field.left_distrib]
    have t1 : ofNatF 12 *F x *F cube x = ofNatF 12 *F pow4 x := by
      rw [Field.mul_assoc, hxx3]
    have t2 : ofNatF 12 *F x *F (A *F x) = ofNatF 12 *F A *F sq x := by
      unfold sq
      calc ofNatF 12 *F x *F (A *F x)
          = ofNatF 12 *F (A *F (x *F x)) := by
            rw [Field.mul_assoc, Field.mul_comm x (A *F x), Field.mul_assoc A x x]
        _ = ofNatF 12 *F A *F (x *F x) := (Field.mul_assoc _ _ _).symm
    have t3 : ofNatF 12 *F x *F B = ofNatF 12 *F B *F x := by
      rw [Field.mul_assoc, Field.mul_comm x B, ← Field.mul_assoc]
    rw [t1, t2, t3]
  rw [hLHS1, h12exp]
  -- Prove (9 x^4 + 6 A x^2 + A^2) - (12 x^4 + 12 A x^2 + 12 B x) = -(3 x^4 + 6 A x^2 + 12 B x - A^2)
  -- Equivalently: psi3 + LHS = 0
  apply neg_eq_of_add_eq_zero
  unfold psi3 subF
  have h12_split_x4 : ofNatF 9 *F pow4 x +F ofNatF 3 *F pow4 x = ofNatF 12 *F pow4 x := by
    rw [← right_distrib, ← ofNatF_add]
  have h12_split_x2 : ofNatF 6 *F A *F sq x +F ofNatF 6 *F A *F sq x = ofNatF 12 *F A *F sq x := by
    rw [← right_distrib, ← right_distrib, ← ofNatF_add]
  -- Group positive and negative terms cleanly
  let P4 := ofNatF 3 *F pow4 x
  let P9 := ofNatF 9 *F pow4 x
  let P12 := ofNatF 12 *F pow4 x
  let Q6 := ofNatF 6 *F A *F sq x
  let Q12 := ofNatF 12 *F A *F sq x
  let R12 := ofNatF 12 *F B *F x
  let S := sq A
  change ((P4 +F Q6 +F R12) +F (-F S)) +F ((P9 +F Q6 +F S) +F (-F (P12 +F Q12 +F R12))) = zeroF
  have hsum : (P4 +F Q6 +F R12) +F (P9 +F Q6) = P12 +F Q12 +F R12 := by
    have hP : P4 +F P9 = P12 := by rw [Field.add_comm]; exact h12_split_x4
    have hQ : Q6 +F Q6 = Q12 := h12_split_x2
    calc (P4 +F Q6 +F R12) +F (P9 +F Q6)
        = (P4 +F P9) +F (Q6 +F Q6) +F R12 := by
          rw [Field.add_assoc (P4 +F Q6) R12 (P9 +F Q6),
              Field.add_comm R12 (P9 +F Q6),
              ← Field.add_assoc (P4 +F Q6) (P9 +F Q6) R12]
          congr 1
          rw [Field.add_assoc P4 Q6 (P9 +F Q6),
              ← Field.add_assoc Q6 P9 Q6,
              Field.add_comm Q6 P9,
              Field.add_assoc P9 Q6 Q6,
              ← Field.add_assoc P4 P9 (Q6 +F Q6)]
      _ = P12 +F Q12 +F R12 := by rw [hP, hQ]
  calc ((P4 +F Q6 +F R12) +F (-F S)) +F ((P9 +F Q6 +F S) +F (-F (P12 +F Q12 +F R12)))
      = ((P4 +F Q6 +F R12) +F (P9 +F Q6)) +F ((-F S) +F S) +F (-F (P12 +F Q12 +F R12)) := by
        rw [← Field.add_assoc ((P4 +F Q6 +F R12) +F (-F S)) (P9 +F Q6 +F S) (-F (P12 +F Q12 +F R12))]
        congr 1
        rw [Field.add_assoc (P4 +F Q6 +F R12) (-F S) (P9 +F Q6 +F S),
            ← Field.add_assoc (-F S) (P9 +F Q6) S,
            Field.add_comm (-F S) (P9 +F Q6),
            Field.add_assoc (P9 +F Q6) (-F S) S,
            ← Field.add_assoc (P4 +F Q6 +F R12) (P9 +F Q6) ((-F S) +F S)]
    _ = (P12 +F Q12 +F R12) +F zeroF +F (-F (P12 +F Q12 +F R12)) := by
        rw [hsum, Field.add_left_neg]
    _ = (P12 +F Q12 +F R12) +F (-F (P12 +F Q12 +F R12)) := by rw [add_zero]
    _ = zeroF := add_right_neg _

/-- Main Theorem 1: psi_3(x) = 0 iff x([2]P) = x(P) whenever 2y != 0 on y^2 = x^3 + A x + B. -/
theorem xDouble_eq_x_iff_psi3_eq_zero {A B x y : F}
    (hcurve : sq y = cube x +F A *F x +F B)
    (h2y : ofNatF 2 *F y ≠ zeroF) :
    xDouble A x y = x ↔ psi3 A B x = zeroF := by
  have hsq : sq (ofNatF 2 *F y) ≠ zeroF := sq_ne_zero h2y
  constructor
  · intro hx
    have hsub : xDouble A x y -F x = zeroF := (sub_eq_zero_iff _ _).2 hx
    have hmul : sq (ofNatF 2 *F y) *F (xDouble A x y -F x) = zeroF := by rw [hsub, mul_zero]
    rw [four_y_sq_mul_xDouble_sub_x hcurve h2y] at hmul
    exact (neg_eq_zero_iff _).1 hmul
  · intro hpsi
    have hneg : -F (psi3 A B x) = zeroF := (neg_eq_zero_iff _).2 hpsi
    have hmul : sq (ofNatF 2 *F y) *F (xDouble A x y -F x) = zeroF := by
      rw [four_y_sq_mul_xDouble_sub_x hcurve h2y, hneg]
    have hsub : xDouble A x y -F x = zeroF := (mul_left_eq_zero_iff hsq).1 hmul
    exact (sub_eq_zero_iff _ _).1 hsub

/-- Main Theorem 2: when psi_3(x) = 0 (and 2y != 0), [2]P = (x, -y) = -P, so [3]P = O. -/
theorem double_eq_neg_of_psi3_eq_zero {A B x y : F}
    (hcurve : sq y = cube x +F A *F x +F B)
    (h2y : ofNatF 2 *F y ≠ zeroF)
    (hpsi : psi3 A B x = zeroF) :
    xDouble A x y = x ∧ yDouble A x y = -F y := by
  have hx : xDouble A x y = x := (xDouble_eq_x_iff_psi3_eq_zero hcurve h2y).2 hpsi
  refine ⟨hx, ?_⟩
  unfold yDouble subF
  rw [hx, add_right_neg, mul_zero, Field.zero_add]

end Algebra

end L12LevelStructure

#print axioms L12LevelStructure.four_y_sq_mul_xDouble_sub_x
#print axioms L12LevelStructure.xDouble_eq_x_iff_psi3_eq_zero
#print axioms L12LevelStructure.double_eq_neg_of_psi3_eq_zero
