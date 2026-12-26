/-
  EquivariantPropagator.lean
  Formal core-Lean 4 verification for L6-ORBIT-PROPAGATOR-20261221:
    (a) G-equivariance of Boolean literal and clause evaluation under group
        permutations of Boolean variables:
          evalClause (actClause A g C) v = evalClause C (actAssign A (A.inv g) v)
    (b) Soundness of full G-orbit clause propagation for any G-invariant
        constraint system, together with exact S_3 slot-permutation invariance
        of Semaev polynomials and the m = 3 Boolean indicator Semaev system.
    (c) Index-shift obstruction theorem: cyclic shift orbits i -> (i + 1) mod B
        preserve clause soundness for fixed x_R if and only if the induced
        evaluation predicate / coordinate map x(P_i) is constant on cyclic orbits.
-/

namespace EquivariantPropagator

/-! ### 1. Group Permutation Action on Boolean Variables, Literals & Clauses -/

structure Lit (V : Type) where
  var : V
  pol : Bool
  deriving DecidableEq, Repr

abbrev Clause (V : Type) := List (Lit V)
abbrev Assign (V : Type) := V → Bool

def evalLit {V : Type} (l : Lit V) (v : Assign V) : Bool :=
  if l.pol then v l.var else !(v l.var)

def evalClause {V : Type} (c : Clause V) (v : Assign V) : Bool :=
  c.any (fun l => evalLit l v)

/-- A left group action by variable permutations on `V`. -/
structure GroupAction (G : Type) (V : Type) where
  one : G
  mul : G → G → G
  inv : G → G
  act : G → V → V
  act_one : ∀ x : V, act one x = x
  act_mul : ∀ g h : G, ∀ x : V, act (mul g h) x = act g (act h x)
  mul_left_inv : ∀ g : G, mul (inv g) g = one
  mul_right_inv : ∀ g : G, mul g (inv g) = one

theorem act_inv_cancel_left {G V : Type} (A : GroupAction G V) (g : G) (x : V) :
    A.act (A.inv g) (A.act g x) = x := by
  rw [← A.act_mul, A.mul_left_inv, A.act_one]

theorem act_inv_cancel_right {G V : Type} (A : GroupAction G V) (g : G) (x : V) :
    A.act g (A.act (A.inv g) x) = x := by
  rw [← A.act_mul, A.mul_right_inv, A.act_one]

def actLit {G V : Type} (A : GroupAction G V) (g : G) (l : Lit V) : Lit V :=
  { var := A.act g l.var, pol := l.pol }

def actClause {G V : Type} (A : GroupAction G V) (g : G) (c : Clause V) : Clause V :=
  c.map (actLit A g)

/-- Standard left group action `(g • v)(x) = v(g⁻¹ • x)` on assignments `V → Bool`. -/
def actAssign {G V : Type} (A : GroupAction G V) (g : G) (v : Assign V) : Assign V :=
  fun x => v (A.act (A.inv g) x)

/-- Theorem (a1): Literal evaluation is G-equivariant: `eval (g • l) v = eval l (g⁻¹ • v)`. -/
theorem evalLit_equivariant {G V : Type} (A : GroupAction G V)
    (g : G) (l : Lit V) (v : Assign V) :
    evalLit (actLit A g l) v = evalLit l (actAssign A (A.inv g) v) := by
  unfold evalLit actLit actAssign
  have hcancel : A.act (A.inv (A.inv g)) l.var = A.act g l.var := by
    have h1 := act_inv_cancel_left A (A.inv g) (A.act g l.var)
    have h2 := act_inv_cancel_left A g l.var
    rw [h2] at h1
    exact h1
  rw [hcancel]

/-- Theorem (a2): Clause evaluation is G-equivariant: `eval (g • C) v = eval C (g⁻¹ • v)`. -/
theorem evalClause_equivariant {G V : Type} (A : GroupAction G V)
    (g : G) (c : Clause V) (v : Assign V) :
    evalClause (actClause A g c) v = evalClause c (actAssign A (A.inv g) v) := by
  induction c with
  | nil => rfl
  | cons l rest ih =>
    simp only [actClause, List.map_cons, evalClause, List.any_cons]
    rw [evalLit_equivariant A g l v]
    exact congrArg (evalLit l (actAssign A (A.inv g) v) || ·) ih

/-! ### 2. Soundness of Full G-Orbit Propagation & S_3 Slot Symmetry of Semaev Systems -/

def ClauseSoundFor {V : Type} (Phi : Assign V → Bool) (c : Clause V) : Prop :=
  ∀ v : Assign V, Phi v = true → evalClause c v = true

def SystemInvariant {G V : Type} (A : GroupAction G V) (Phi : Assign V → Bool) : Prop :=
  ∀ g : G, ∀ v : Assign V, Phi (actAssign A g v) = Phi v

/-- Theorem (b1): Full G-orbit clause propagation is sound for every G-invariant system. -/
theorem orbit_propagation_sound {G V : Type} (A : GroupAction G V)
    (Phi : Assign V → Bool) (hInv : SystemInvariant A Phi)
    (c : Clause V) (hSound : ClauseSoundFor Phi c) (g : G) :
    ClauseSoundFor Phi (actClause A g c) := by
  intro v hv
  rw [evalClause_equivariant A g c v]
  apply hSound
  rw [hInv (A.inv g) v]
  exact hv

/-- Exact integer Semaev 3-point summation polynomial `f_3(x_1, x_2, x_3)` for `y^2 = x^3 + a x + b`. -/
def semaev3 (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
  - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
  + (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

/-- Theorem (b2): Semaev `f_3(x_1, x_2, x_3)` is identically invariant under slot swaps `1 <-> 2` and `2 <-> 3`. -/
theorem semaev3_swap12 (a b x1 x2 x3 : Int) :
    semaev3 a b x2 x1 x3 = semaev3 a b x1 x2 x3 := by
  unfold semaev3
  grind

theorem semaev3_swap23 (a b x1 x2 x3 : Int) :
    semaev3 a b x1 x3 x2 = semaev3 a b x1 x2 x3 := by
  unfold semaev3
  grind

/-- Elementary symmetric polynomials `e_1, e_2, e_3` in the 3 slot coordinates `(x_1, x_2, x_3)`.
    Every S_3-symmetric target polynomial `S_3(x_1, x_2, x_3, x_R)` factors through `(e_1, e_2, e_3, x_R)`. -/
def elemSym1 (x1 x2 x3 : Int) : Int := x1 + x2 + x3
def elemSym2 (x1 x2 x3 : Int) : Int := x1 * x2 + x2 * x3 + x1 * x3
def elemSym3 (x1 x2 x3 : Int) : Int := x1 * x2 * x3

theorem elemSym_swap12 (F : Int → Int → Int → Int → Bool) (x1 x2 x3 xR : Int) :
    F (elemSym1 x2 x1 x3) (elemSym2 x2 x1 x3) (elemSym3 x2 x1 x3) xR =
      F (elemSym1 x1 x2 x3) (elemSym2 x1 x2 x3) (elemSym3 x1 x2 x3) xR := by
  have h1 : elemSym1 x2 x1 x3 = elemSym1 x1 x2 x3 := by unfold elemSym1; omega
  have h2 : elemSym2 x2 x1 x3 = elemSym2 x1 x2 x3 := by unfold elemSym2; grind
  have h3 : elemSym3 x2 x1 x3 = elemSym3 x1 x2 x3 := by unfold elemSym3; grind
  rw [h1, h2, h3]

theorem elemSym_swap23 (F : Int → Int → Int → Int → Bool) (x1 x2 x3 xR : Int) :
    F (elemSym1 x1 x3 x2) (elemSym2 x1 x3 x2) (elemSym3 x1 x3 x2) xR =
      F (elemSym1 x1 x2 x3) (elemSym2 x1 x2 x3) (elemSym3 x1 x2 x3) xR := by
  have h1 : elemSym1 x1 x3 x2 = elemSym1 x1 x2 x3 := by unfold elemSym1; omega
  have h2 : elemSym2 x1 x3 x2 = elemSym2 x1 x2 x3 := by unfold elemSym2; grind
  have h3 : elemSym3 x1 x3 x2 = elemSym3 x1 x2 x3 := by unfold elemSym3; grind
  rw [h1, h2, h3]

/-- The 3 slots and the 6 elements of the symmetric group `S_3`. -/
inductive Slot3 where
  | s0 | s1 | s2
  deriving DecidableEq, Repr

inductive Sym3 where
  | id | sw01 | sw12 | sw02 | cyc012 | cyc021
  deriving DecidableEq, Repr

def sym3Act : Sym3 → Slot3 → Slot3
  | .id, s => s
  | .sw01, .s0 => .s1 | .sw01, .s1 => .s0 | .sw01, .s2 => .s2
  | .sw12, .s0 => .s0 | .sw12, .s1 => .s2 | .sw12, .s2 => .s1
  | .sw02, .s0 => .s2 | .sw02, .s1 => .s1 | .sw02, .s2 => .s0
  | .cyc012, .s0 => .s1 | .cyc012, .s1 => .s2 | .cyc012, .s2 => .s0
  | .cyc021, .s0 => .s2 | .cyc021, .s1 => .s0 | .cyc021, .s2 => .s1

def sym3Inv : Sym3 → Sym3
  | .id => .id
  | .sw01 => .sw01
  | .sw12 => .sw12
  | .sw02 => .sw02
  | .cyc012 => .cyc021
  | .cyc021 => .cyc012

def sym3Mul (g h : Sym3) : Sym3 :=
  match sym3Act g (sym3Act h .s0), sym3Act g (sym3Act h .s1) with
  | .s0, .s1 => .id
  | .s1, .s0 => .sw01
  | .s0, .s2 => .sw12
  | .s2, .s1 => .sw02
  | .s1, .s2 => .cyc012
  | .s2, .s0 => .cyc021
  | _, _ => .id

def slotIndAction (B : Nat) : GroupAction Sym3 (Slot3 × Fin B) where
  one := .id
  mul := sym3Mul
  inv := sym3Inv
  act := fun g (s, j) => (sym3Act g s, j)
  act_one := by intro ⟨s, j⟩; cases s <;> rfl
  act_mul := by intro g h ⟨s, j⟩; cases g <;> cases h <;> cases s <;> rfl
  mul_left_inv := by intro g; cases g <;> rfl
  mul_right_inv := by intro g; cases g <;> rfl

/-- One-hot Boolean indicator encoding of `S_3(x(P_{i_1}), x(P_{i_2}), x(P_{i_3}), x_R) = 0`. -/
def slotExactOne {B : Nat} (v : Assign (Slot3 × Fin B)) (s : Slot3) (idx : Fin B) : Bool :=
  v (s, idx) && (List.finRange B).all (fun j => if j == idx then v (s, j) else !(v (s, j)))

def semaevIndicatorSystem {B : Nat} {α : Type}
    (S3 : α → α → α → α → Bool) (xR : α) (xCoord : Fin B → α)
    (v : Assign (Slot3 × Fin B)) : Bool :=
  (List.finRange B).any fun i0 =>
    (List.finRange B).any fun i1 =>
      (List.finRange B).any fun i2 =>
        slotExactOne v .s0 i0 &&
        slotExactOne v .s1 i1 &&
        slotExactOne v .s2 i2 &&
        S3 (xCoord i0) (xCoord i1) (xCoord i2) xR

theorem slotExactOne_actAssign {B : Nat} (g : Sym3)
    (v : Assign (Slot3 × Fin B)) (s : Slot3) (idx : Fin B) :
    slotExactOne (actAssign (slotIndAction B) g v) s idx =
      slotExactOne v (sym3Act (sym3Inv g) s) idx := by
  rfl

theorem actAssign_comp {B : Nat} (g h : Sym3) (v : Assign (Slot3 × Fin B)) :
    actAssign (slotIndAction B) (sym3Mul g h) v =
      actAssign (slotIndAction B) g (actAssign (slotIndAction B) h v) := by
  funext ⟨s, j⟩
  unfold actAssign slotIndAction
  cases g <;> cases h <;> cases s <;> rfl

theorem semaevIndicatorSystem_sw01 {B : Nat} {α : Type}
    (S3 : α → α → α → α → Bool) (xR : α) (xCoord : Fin B → α)
    (h12 : ∀ x1 x2 x3 : α, S3 x2 x1 x3 xR = S3 x1 x2 x3 xR)
    (v : Assign (Slot3 × Fin B)) :
    semaevIndicatorSystem S3 xR xCoord (actAssign (slotIndAction B) .sw01 v) =
      semaevIndicatorSystem S3 xR xCoord v := by
  apply Bool.eq_iff_iff.mpr
  unfold semaevIndicatorSystem
  simp only [slotExactOne_actAssign, sym3Inv, sym3Act, List.any_eq_true, Bool.and_eq_true]
  constructor
  · rintro ⟨i0, hi0, i1, hi1, i2, hi2, ⟨⟨⟨h0, h1⟩, h2⟩, hsem⟩⟩
    refine ⟨i1, hi1, i0, hi0, i2, hi2, ⟨⟨⟨h1, h0⟩, h2⟩, ?_⟩⟩
    rw [h12]; exact hsem
  · rintro ⟨i0, hi0, i1, hi1, i2, hi2, ⟨⟨⟨h0, h1⟩, h2⟩, hsem⟩⟩
    refine ⟨i1, hi1, i0, hi0, i2, hi2, ⟨⟨⟨h1, h0⟩, h2⟩, ?_⟩⟩
    rw [h12]; exact hsem

theorem semaevIndicatorSystem_sw12 {B : Nat} {α : Type}
    (S3 : α → α → α → α → Bool) (xR : α) (xCoord : Fin B → α)
    (h23 : ∀ x1 x2 x3 : α, S3 x1 x3 x2 xR = S3 x1 x2 x3 xR)
    (v : Assign (Slot3 × Fin B)) :
    semaevIndicatorSystem S3 xR xCoord (actAssign (slotIndAction B) .sw12 v) =
      semaevIndicatorSystem S3 xR xCoord v := by
  apply Bool.eq_iff_iff.mpr
  unfold semaevIndicatorSystem
  simp only [slotExactOne_actAssign, sym3Inv, sym3Act, List.any_eq_true, Bool.and_eq_true]
  constructor
  · rintro ⟨i0, hi0, i1, hi1, i2, hi2, ⟨⟨⟨h0, h1⟩, h2⟩, hsem⟩⟩
    refine ⟨i0, hi0, i2, hi2, i1, hi1, ⟨⟨⟨h0, h2⟩, h1⟩, ?_⟩⟩
    rw [h23]; exact hsem
  · rintro ⟨i0, hi0, i1, hi1, i2, hi2, ⟨⟨⟨h0, h1⟩, h2⟩, hsem⟩⟩
    refine ⟨i0, hi0, i2, hi2, i1, hi1, ⟨⟨⟨h0, h2⟩, h1⟩, ?_⟩⟩
    rw [h23]; exact hsem

/-- Theorem (b3): Any slot-symmetric Semaev relation `S_3(x_1, x_2, x_3, x_R) = 0` yields an
    `S_3`-invariant Boolean indicator system, so full `S_3`-orbit clause propagation is sound. -/
theorem semaev_s3_orbit_sound {B : Nat} {α : Type}
    (S3 : α → α → α → α → Bool) (xR : α) (xCoord : Fin B → α)
    (h12 : ∀ x1 x2 x3 : α, S3 x2 x1 x3 xR = S3 x1 x2 x3 xR)
    (h23 : ∀ x1 x2 x3 : α, S3 x1 x3 x2 xR = S3 x1 x2 x3 xR) :
    ∀ c : Clause (Slot3 × Fin B),
      ClauseSoundFor (semaevIndicatorSystem S3 xR xCoord) c →
      ∀ g : Sym3, ClauseSoundFor (semaevIndicatorSystem S3 xR xCoord)
        (actClause (slotIndAction B) g c) := by
  have hInv : SystemInvariant (slotIndAction B) (semaevIndicatorSystem S3 xR xCoord) := by
    intro g v
    cases g with
    | id =>
      have hid : actAssign (slotIndAction B) .id v = v := by
        funext ⟨s, j⟩; unfold actAssign slotIndAction; cases s <;> rfl
      rw [hid]
    | sw01 => exact semaevIndicatorSystem_sw01 S3 xR xCoord h12 v
    | sw12 => exact semaevIndicatorSystem_sw12 S3 xR xCoord h23 v
    | cyc012 =>
      have hdecomp : Sym3.cyc012 = sym3Mul .sw01 .sw12 := rfl
      rw [hdecomp, actAssign_comp, semaevIndicatorSystem_sw01 S3 xR xCoord h12,
          semaevIndicatorSystem_sw12 S3 xR xCoord h23]
    | cyc021 =>
      have hdecomp : Sym3.cyc021 = sym3Mul .sw12 .sw01 := rfl
      rw [hdecomp, actAssign_comp, semaevIndicatorSystem_sw12 S3 xR xCoord h23,
          semaevIndicatorSystem_sw01 S3 xR xCoord h12]
    | sw02 =>
      have hdecomp : Sym3.sw02 = sym3Mul .sw01 .cyc021 := rfl
      have hdecomp2 : Sym3.cyc021 = sym3Mul .sw12 .sw01 := rfl
      rw [hdecomp, actAssign_comp, semaevIndicatorSystem_sw01 S3 xR xCoord h12,
          hdecomp2, actAssign_comp, semaevIndicatorSystem_sw12 S3 xR xCoord h23,
          semaevIndicatorSystem_sw01 S3 xR xCoord h12]
  intro c hc g
  exact orbit_propagation_sound (slotIndAction B) (semaevIndicatorSystem S3 xR xCoord) hInv c hc g

/-! ### 3. Obstruction Theorem for Z/B Z Index-Shift Orbits -/

def shiftFin {B : Nat} (hB : 0 < B) (d : Nat) (i : Fin B) : Fin B :=
  ⟨(i.val + d) % B, Nat.mod_lt _ hB⟩

/-- One-hot indicator assignment picking index `i` on `Fin B`. -/
def indicatorAssign {B : Nat} (i : Fin B) : Assign (Fin B) :=
  fun j => decide (j = i)

/-- System constraining a single-slot or diagonal factor-base index `i` via coordinate evaluation
    `xCoord : Fin B → α` and fixed-target predicate `targetPred : α → Bool`. -/
def evalSystem {B : Nat} {α : Type} (xCoord : Fin B → α) (targetPred : α → Bool)
    (v : Assign (Fin B)) : Bool :=
  (List.finRange B).any fun i =>
    (v i && (List.finRange B).all (fun j => if j == i then v j else !(v j))) &&
    targetPred (xCoord i)

def forbidIndex {B : Nat} (i : Fin B) : Clause (Fin B) :=
  [{ var := i, pol := false }]

def shiftClause {B : Nat} (hB : 0 < B) (d : Nat) (c : Clause (Fin B)) : Clause (Fin B) :=
  c.map fun l => { var := shiftFin hB d l.var, pol := l.pol }

theorem mem_finRange {B : Nat} (i : Fin B) : i ∈ List.finRange B := by
  exact List.mem_finRange i

theorem evalSystem_indicator {B : Nat} {α : Type} (xCoord : Fin B → α)
    (targetPred : α → Bool) (i : Fin B) :
    evalSystem xCoord targetPred (indicatorAssign i) = targetPred (xCoord i) := by
  unfold evalSystem indicatorAssign
  cases hpred : targetPred (xCoord i) with
  | false =>
    apply Bool.eq_false_iff.mpr
    intro hany
    rw [List.any_eq_true] at hany
    rcases hany with ⟨k, _, hk⟩
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hk
    rcases hk with ⟨⟨hki, _⟩, hkp⟩
    subst hki
    rw [hpred] at hkp
    contradiction
  | true =>
    rw [List.any_eq_true]
    refine ⟨i, mem_finRange i, ?_⟩
    simp only [Bool.and_eq_true, decide_true, true_and, hpred, and_true]
    rw [List.all_eq_true]
    intro j _
    by_cases hji : j = i
    · subst hji; simp
    · have hbeq : (j == i) = false := beq_false_of_ne hji
      rw [hbeq]; simp [hji]

theorem evalClause_forbidIndex {B : Nat} (i : Fin B) (v : Assign (Fin B)) :
    evalClause (forbidIndex i) v = !(v i) := by
  unfold evalClause forbidIndex evalLit
  exact Bool.or_false (!(v i))

/-- Theorem (c1): An exclusion clause `forbidIndex i` (`~z_i`) is sound for `evalSystem`
    if and only if `targetPred (xCoord i) = false`. -/
theorem forbidIndex_sound_iff {B : Nat} {α : Type} (xCoord : Fin B → α)
    (targetPred : α → Bool) (i : Fin B) :
    ClauseSoundFor (evalSystem xCoord targetPred) (forbidIndex i) ↔
      targetPred (xCoord i) = false := by
  constructor
  · intro hSound
    cases hp : targetPred (xCoord i) with
    | false => rfl
    | true =>
      have hv : evalSystem xCoord targetPred (indicatorAssign i) = true := by
        rw [evalSystem_indicator]; exact hp
      have hc := hSound (indicatorAssign i) hv
      rw [evalClause_forbidIndex] at hc
      unfold indicatorAssign at hc
      simp at hc
  · intro hFalse v hv
    unfold evalSystem at hv
    rw [List.any_eq_true] at hv
    rcases hv with ⟨k, _, hk⟩
    simp only [Bool.and_eq_true] at hk
    rcases hk with ⟨⟨hvk, hall⟩, hpk⟩
    have hne : i ≠ k := by
      intro hik; subst hik; rw [hFalse] at hpk; contradiction
    rw [List.all_eq_true] at hall
    have hi := hall i (mem_finRange i)
    have hbeq : (i == k) = false := beq_false_of_ne hne
    rw [hbeq] at hi
    rw [evalClause_forbidIndex]
    cases hvi : v i
    · rfl
    · rw [hvi] at hi
      simp at hi

theorem shiftFin_reach {B : Nat} (hB : 0 < B) (src dst : Fin B) :
    shiftFin hB (dst.val + B - src.val) src = dst := by
  apply Fin.ext
  dsimp [shiftFin]
  have hsum : src.val + (dst.val + B - src.val) = dst.val + B := by
    have hlt : src.val < B := src.isLt
    omega
  rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt dst.isLt]

/-- Theorem (c2 — Index-Shift Obstruction Theorem):
    Full cyclic shift-orbit propagation (`i ↦ (i + d) mod B` generated by `i ↦ (i + 1) mod B`)
    is sound for every valid exclusion clause of a fixed target predicate `targetPred`
    if and only if `targetPred ∘ xCoord` is constant across all `i, j ∈ Fin B`. -/
theorem cyclic_shift_orbit_sound_iff_pred_constant {B : Nat} (hB : 0 < B) {α : Type}
    (xCoord : Fin B → α) (targetPred : α → Bool) :
    (∀ i : Fin B, ClauseSoundFor (evalSystem xCoord targetPred) (forbidIndex i) →
      ∀ d : Nat, ClauseSoundFor (evalSystem xCoord targetPred) (shiftClause hB d (forbidIndex i)))
    ↔ (∀ i j : Fin B, targetPred (xCoord i) = targetPred (xCoord j)) := by
  constructor
  · intro hOrbit i j
    cases hi : targetPred (xCoord i) with
    | false =>
      cases hj : targetPred (xCoord j) with
      | false => rfl
      | true =>
        have hSound_i : ClauseSoundFor (evalSystem xCoord targetPred) (forbidIndex i) :=
          (forbidIndex_sound_iff xCoord targetPred i).mpr hi
        have hShifted := hOrbit i hSound_i (j.val + B - i.val)
        unfold shiftClause forbidIndex at hShifted
        simp only [List.map_cons, List.map_nil, shiftFin_reach hB i j] at hShifted
        have hj_false := (forbidIndex_sound_iff xCoord targetPred j).mp hShifted
        rw [hj] at hj_false
        contradiction
    | true =>
      cases hj : targetPred (xCoord j) with
      | true => rfl
      | false =>
        have hSound_j : ClauseSoundFor (evalSystem xCoord targetPred) (forbidIndex j) :=
          (forbidIndex_sound_iff xCoord targetPred j).mpr hj
        have hShifted := hOrbit j hSound_j (i.val + B - j.val)
        unfold shiftClause forbidIndex at hShifted
        simp only [List.map_cons, List.map_nil, shiftFin_reach hB j i] at hShifted
        have hi_false := (forbidIndex_sound_iff xCoord targetPred i).mp hShifted
        rw [hi] at hi_false
        contradiction
  · intro hConst i hSound d
    have hi_false := (forbidIndex_sound_iff xCoord targetPred i).mp hSound
    have hsd_false : targetPred (xCoord (shiftFin hB d i)) = false := by
      rw [← hConst i (shiftFin hB d i)]; exact hi_false
    unfold shiftClause forbidIndex
    simp only [List.map_cons, List.map_nil]
    exact (forbidIndex_sound_iff xCoord targetPred (shiftFin hB d i)).mpr hsd_false

/-- Corollary (c3 — Exact Coordinate Constancy Obstruction):
    Cyclic shift-orbit propagation is sound for fixed-target point matching
    `fun u => decide (u = xR)` across `xR : α` if and only if the evaluation map
    `xCoord : Fin B → α` (`i ↦ x(P_i)`) is constant on the cyclic orbit `Fin B`. -/
theorem cyclic_shift_orbit_sound_for_all_targets_iff_x_constant {B : Nat} (hB : 0 < B)
    {α : Type} [DecidableEq α] (xCoord : Fin B → α) :
    (∀ xR : α, ∀ i : Fin B,
      ClauseSoundFor (evalSystem xCoord (fun u => decide (u = xR))) (forbidIndex i) →
      ∀ d : Nat, ClauseSoundFor (evalSystem xCoord (fun u => decide (u = xR)))
        (shiftClause hB d (forbidIndex i)))
    ↔ (∀ i j : Fin B, xCoord i = xCoord j) := by
  constructor
  · intro hAll i j
    have hConst := (cyclic_shift_orbit_sound_iff_pred_constant hB xCoord
      (fun u => decide (u = xCoord j))).mp (hAll (xCoord j))
    have hij := hConst i j
    simp only [decide_true] at hij
    exact of_decide_eq_true hij
  · intro hConst xR
    apply (cyclic_shift_orbit_sound_iff_pred_constant hB xCoord (fun u => decide (u = xR))).mpr
    intro i j
    rw [hConst i j]

#print axioms act_inv_cancel_left
#print axioms act_inv_cancel_right
#print axioms evalLit_equivariant
#print axioms evalClause_equivariant
#print axioms orbit_propagation_sound
#print axioms semaev3_swap12
#print axioms semaev3_swap23
#print axioms elemSym_swap12
#print axioms elemSym_swap23
#print axioms slotExactOne_actAssign
#print axioms actAssign_comp
#print axioms semaevIndicatorSystem_sw01
#print axioms semaevIndicatorSystem_sw12
#print axioms semaev_s3_orbit_sound
#print axioms mem_finRange
#print axioms evalSystem_indicator
#print axioms evalClause_forbidIndex
#print axioms forbidIndex_sound_iff
#print axioms shiftFin_reach
#print axioms cyclic_shift_orbit_sound_iff_pred_constant
#print axioms cyclic_shift_orbit_sound_for_all_targets_iff_x_constant

end EquivariantPropagator
