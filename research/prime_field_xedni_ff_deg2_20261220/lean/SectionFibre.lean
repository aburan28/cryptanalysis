/-
  SectionFibre.lean — Core Lean 4 (zero external dependencies)
  Formalizes polynomial and rational sections of an elliptic surface
  y^2 = x^3 + a(t) x + b(t) over a commutative ring R, the fibre evaluation
  homomorphism away from poles, and the constant-shift bijection behind the
  exact p^-3 prescribed-fibre count for arbitrary-degree polynomial families.
-/

namespace SectionFibre

open Lean.Grind

/-- Polynomials over R represented as coefficient lists `[c0, c1, ..., cd]`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation of a polynomial at `t0 : R`. -/
def polyEval {R : Type u} [CommRing R] : Poly R → R → R
  | [], _ => 0
  | c :: cs, t0 => c + t0 * polyEval cs t0

/-- Pointwise polynomial addition. -/
def polyAdd {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

/-- Polynomial negation. -/
def polyNeg {R : Type u} [CommRing R] : Poly R → Poly R
  | [] => []
  | a :: as => (-a) :: polyNeg as

/-- Polynomial subtraction. -/
def polySub {R : Type u} [CommRing R] (p q : Poly R) : Poly R :=
  polyAdd p (polyNeg q)

/-- Scalar multiplication of a polynomial. -/
def polyScale {R : Type u} [CommRing R] (s : R) : Poly R → Poly R
  | [] => []
  | a :: as => (s * a) :: polyScale s as

/-- Polynomial multiplication. -/
def polyMul {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

/-- Evaluation preserves zero. -/
theorem polyEval_nil {R : Type u} [CommRing R] (t0 : R) :
    polyEval ([] : Poly R) t0 = 0 := rfl

/-- Evaluation preserves addition. -/
theorem polyEval_add {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polyAdd p q) t0 = polyEval p t0 + polyEval q t0 := by
  induction p generalizing q with
  | nil =>
    cases q <;> simp [polyAdd, polyEval] <;> grind
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, polyEval]; grind
    | cons b bs =>
      simp only [polyAdd, polyEval, ih bs]
      grind

/-- Evaluation preserves negation. -/
theorem polyEval_neg {R : Type u} [CommRing R] (p : Poly R) (t0 : R) :
    polyEval (polyNeg p) t0 = -polyEval p t0 := by
  induction p with
  | nil => simp [polyNeg, polyEval]; grind
  | cons a as ih =>
    simp only [polyNeg, polyEval, ih]
    grind

/-- Evaluation preserves subtraction. -/
theorem polyEval_sub {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polySub p q) t0 = polyEval p t0 - polyEval q t0 := by
  rw [polySub, polyEval_add, polyEval_neg]
  grind

/-- Evaluation preserves scalar multiplication. -/
theorem polyEval_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (t0 : R) :
    polyEval (polyScale s p) t0 = s * polyEval p t0 := by
  induction p with
  | nil => simp [polyScale, polyEval]; grind
  | cons a as ih =>
    simp only [polyScale, polyEval, ih]
    grind

/-- Evaluation preserves multiplication (ring homomorphism). -/
theorem polyEval_mul {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polyMul p q) t0 = polyEval p t0 * polyEval q t0 := by
  induction p with
  | nil => simp [polyMul, polyEval]; grind
  | cons a as ih =>
    simp only [polyMul, polyEval_add, polyEval_scale, polyEval, ih]
    grind

/-- A Weierstrass elliptic surface `y^2 = x^3 + a(t) x + b(t)` over `R[t]`. -/
structure EllipticSurface (R : Type u) where
  a : Poly R
  b : Poly R

/-- A point `(x, y)` lies on the Weierstrass fibre `y^2 = x^3 + A x + B`. -/
def OnFibre {R : Type u} [CommRing R] (A B x y : R) : Prop :=
  y * y = x * x * x + A * x + B

/-- A polynomial section `(x(t), y(t))` satisfies the cleared polynomial identity. -/
def IsPolySection {R : Type u} [CommRing R] (E : EllipticSurface R) (x y : Poly R) : Prop :=
  ∀ t0 : R, polyEval (polyMul y y) t0 =
    polyEval (polyAdd (polyAdd (polyMul (polyMul x x) x) (polyMul E.a x)) E.b) t0

/-- Every polynomial section specializes to a point on the fibre at `t0`. -/
theorem poly_section_specializes {R : Type u} [CommRing R]
    (E : EllipticSurface R) (x y : Poly R) (h : IsPolySection E x y) (t0 : R) :
    OnFibre (polyEval E.a t0) (polyEval E.b t0) (polyEval x t0) (polyEval y t0) := by
  have ht := h t0
  simp only [polyEval_mul, polyEval_add] at ht
  exact ht

/-- A rational section `(xn/xd, yn/yd)` satisfies the denominator-cleared identity
    `yn^2 * xd^3 = xn^3 * yd^2 + a * xn * xd^2 * yd^2 + b * xd^3 * yd^2`. -/
def IsRatSection {R : Type u} [CommRing R] (E : EllipticSurface R)
    (xn xd yn yd : Poly R) : Prop :=
  ∀ t0 : R,
    let a0 := polyEval E.a t0
    let b0 := polyEval E.b t0
    let xnv := polyEval xn t0
    let xdv := polyEval xd t0
    let ynv := polyEval yn t0
    let ydv := polyEval yd t0
    ynv * ynv * (xdv * xdv * xdv) =
      xnv * xnv * xnv * (ydv * ydv) +
      a0 * xnv * (xdv * xdv) * (ydv * ydv) +
      b0 * (xdv * xdv * xdv) * (ydv * ydv)

/-- Away from poles (when `xd(t0)` and `yd(t0)` have multiplicative inverses
    `ix` and `iy`), a rational section evaluates to a well-defined point on the
    fibre curve `E_{t0}`. -/
theorem rat_section_specializes_away_from_poles {R : Type u} [CommRing R]
    (E : EllipticSurface R) (xn xd yn yd : Poly R)
    (h : IsRatSection E xn xd yn yd) (t0 ix iy : R)
    (hix : polyEval xd t0 * ix = 1) (hiy : polyEval yd t0 * iy = 1) :
    OnFibre (polyEval E.a t0) (polyEval E.b t0)
      (polyEval xn t0 * ix) (polyEval yn t0 * iy) := by
  have ht := h t0
  simp only [OnFibre]
  -- Multiply the cleared identity by ix^3 * iy^2 and simplify using hix, hiy.
  have hmul :
      (polyEval yn t0 * polyEval yn t0 * (polyEval xd t0 * polyEval xd t0 * polyEval xd t0)) *
        (ix * ix * ix * (iy * iy)) =
      (polyEval xn t0 * polyEval xn t0 * polyEval xn t0 * (polyEval yd t0 * polyEval yd t0) +
       polyEval E.a t0 * polyEval xn t0 * (polyEval xd t0 * polyEval xd t0) * (polyEval yd t0 * polyEval yd t0) +
       polyEval E.b t0 * (polyEval xd t0 * polyEval xd t0 * polyEval xd t0) * (polyEval yd t0 * polyEval yd t0)) *
        (ix * ix * ix * (iy * iy)) := by
    rw [ht]
  grind

/-- The defining `b(t) := y(t)^2 - x(t)^3 - a(t) x(t)` makes `(x, y)` an exact
    polynomial section for every triple `(a, x, y)`. -/
def definingB {R : Type u} [CommRing R] (a x y : Poly R) : Poly R :=
  polySub (polySub (polyMul y y) (polyMul (polyMul x x) x)) (polyMul a x)

theorem definingB_is_section {R : Type u} [CommRing R] (a x y : Poly R) :
    IsPolySection ⟨a, definingB a x y⟩ x y := by
  intro t0
  simp only [definingB, polyEval_add, polyEval_sub, polyEval_mul]
  grind

/-- Arbitrary-degree polynomial triple split into constant terms `(a0, x0, y0)`
    and higher-degree tails `(at, xt, yt)`. -/
structure PolyTriple (R : Type u) where
  a0 : R
  at_ : Poly R
  x0 : R
  xt_ : Poly R
  y0 : R
  yt_ : Poly R

/-- Constant-term shift on `PolyTriple R` by `(da, dx, dy)`. -/
def constShift {R : Type u} [CommRing R] (da dx dy : R) (p : PolyTriple R) : PolyTriple R :=
  { p with a0 := p.a0 + da, x0 := p.x0 + dx, y0 := p.y0 + dy }

/-- `constShift` is a bijection with explicit inverse `constShift (-da) (-dx) (-dy)`. -/
theorem constShift_left_inv {R : Type u} [CommRing R] (da dx dy : R) (p : PolyTriple R) :
    constShift (-da) (-dx) (-dy) (constShift da dx dy p) = p := by
  cases p
  simp only [constShift, PolyTriple.mk.injEq, and_true, true_and]
  refine ⟨?_, ?_, ?_⟩ <;> grind

theorem constShift_right_inv {R : Type u} [CommRing R] (da dx dy : R) (p : PolyTriple R) :
    constShift da dx dy (constShift (-da) (-dx) (-dy) p) = p := by
  cases p
  simp only [constShift, PolyTriple.mk.injEq, and_true, true_and]
  refine ⟨?_, ?_, ?_⟩ <;> grind

/-- Evaluation at `t = 0` recovers the constant term directly. -/
theorem eval_zero_cons {R : Type u} [CommRing R] (c : R) (cs : Poly R) :
    polyEval (c :: cs) 0 = c := by
  simp only [polyEval]
  grind

/-- Shifting by `(A0 - p.a0, X0 - p.x0, Y0 - p.y0)` maps the `t = 0` fibre
    datum bijectively to any prescribed `(A0, X0, Y0)` while keeping tails fixed. -/
theorem constShift_fibre_zero {R : Type u} [CommRing R] (da dx dy : R) (p : PolyTriple R) :
    let q := constShift da dx dy p
    polyEval (q.a0 :: q.at_) 0 = p.a0 + da ∧
    polyEval (q.x0 :: q.xt_) 0 = p.x0 + dx ∧
    polyEval (q.y0 :: q.yt_) 0 = p.y0 + dy := by
  simp only [constShift, eval_zero_cons, and_self]

#print axioms polyEval_add
#print axioms polyEval_mul
#print axioms poly_section_specializes
#print axioms rat_section_specializes_away_from_poles
#print axioms definingB_is_section
#print axioms constShift_left_inv
#print axioms constShift_right_inv
#print axioms constShift_fibre_zero

end SectionFibre
