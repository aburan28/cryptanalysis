/-
  XedniE8ShiodaSurface.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  XEDNI-E8-SHIODA-SURFACE-20261223 (LEAD-TRF-function-field-xedni-lift / LEAD-EXO-global-lift-height):

  (i)   Exact jet-by-jet linear elimination at degrees t^1, t^2, t^3 reducing the
        (5k + 10)-variable, 6k-equation degree-(2, 3) rational elliptic surface section
        system over R[t] to the (2k + 10)-variable, 3k-equation reduced system
        (R_{i,4}, R_{i,5}, R_{i,6}) = 0 whenever 2*y_i is invertible in R, plus
        exact parameter/codimension counts modulo the 2-dimensional Mobius gauge group
        Aut(P^1, 0) (square 24 = 24 at k = 8, codimension-1 overdetermined 26 < 27 at k = 9).
  (ii)  Isotrivial twist locus X_i(t) = (1 + alpha*t)^2 x_i, Y_i(t) = (1 + alpha*t)^3 y_i,
        a(t) = (1 + alpha*t)^4 A, b(t) = (1 + alpha*t)^6 B solving ALL 6k raw equations
        and ALL 3k reduced equations identically for EVERY k >= 0 while scaling the
        discriminant by (1 + alpha*t)^12 and preserving constant j(t) = j(0), together
        with exact 2-dimensional cleared Mobius gauge invariance (t -> lam*t / (1 + mu*t))
        and first-order dual-ring (eps^2 = 0) Jacobian collapse to the 4 coordinates
        (da4, db4, db5, db6).
  (iii) Specialization t = 0 homomorphism: evaluation at t = 0 is a ring homomorphism on R[t],
        commutes with section negation, chord addition, and tangent doubling away from t = 0
        poles, and satisfies the Z-linear combination specialization law
        sum_{i=1}^k c_i s_i = O  ==>  sum_{i=1}^k c_i P_i = O,
        together with concrete verification of the rank-8 smooth 12-I_1 Shioda E_8 9x9 Gram
        matrix kernel c = [2, 2, -1, -1, -1, -1, -1, -1, 3].
-/

namespace XedniE8ShiodaSurface

open Lean.Grind

/-! ## Section 1: Parameter, Equation, and 2D Mobius Gauge Codimension Counts -/

/-- Raw variable count: `10` surface parameters `(a1..a4, b1..b6)` + `5` vars per section. -/
def rawVarCount (k : Nat) : Nat := 5 * k + 10

/-- Raw equation count: `6` polynomial coefficients `(t^1 .. t^6)` per section. -/
def rawEqCount (k : Nat) : Nat := 6 * k

/-- Reduced variable count after eliminating `(v_{i,1}, v_{i,2}, v_{i,3})`: `2k + 10`. -/
def redVarCount (k : Nat) : Nat := 2 * k + 10

/-- Reduced equation count `(t^4, t^5, t^6)` per section: `3k`. -/
def redEqCount (k : Nat) : Nat := 3 * k

/-- Effective moduli variable count modulo the 2-dimensional Mobius gauge group `(lam, mu)`. -/
def gaugeFixedVarCount (k : Nat) : Nat := redVarCount k - 2

/-- Linear `t^1..t^3` elimination removes `3k` variables (`5k + 10 -> 2k + 10`). -/
theorem jet_elimination_var_drop (k : Nat) :
    rawVarCount k - 3 * k = redVarCount k := by
  unfold rawVarCount redVarCount
  omega

/-- Linear `t^1..t^3` elimination removes `3k` equations (`6k -> 3k`). -/
theorem jet_elimination_eq_drop (k : Nat) :
    rawEqCount k - 3 * k = redEqCount k := by
  unfold rawEqCount redEqCount
  omega

/-- Naive 1D `t -> lam * t` scaling count falsely makes `k = 9` appear square (`27 = 27`). -/
theorem naive_1d_scaling_appears_square_at_k9 :
    redVarCount 9 - 1 = redEqCount 9 ∧ redEqCount 9 = 27 := by
  unfold redVarCount redEqCount
  omega

/-- Subtracting the true 2D cleared Mobius gauge `Aut(P^1, 0)` leaves `2k + 8` effective unknowns. -/
theorem mobius_gauge_effective_vars (k : Nat) :
    gaugeFixedVarCount k = 2 * k + 8 := by
  unfold gaugeFixedVarCount redVarCount
  omega

/-- Modulo the 2D Mobius gauge, `k = 8` is the true square system (`24` unknowns vs `24` equations). -/
theorem mobius_gauge_square_at_k8 :
    gaugeFixedVarCount 8 = redEqCount 8 ∧ redEqCount 8 = 24 := by
  unfold gaugeFixedVarCount redVarCount redEqCount
  omega

/-- Modulo the 2D Mobius gauge, `k = 9` is overdetermined by 1 equation (`26` unknowns vs `27` eqs). -/
theorem mobius_gauge_codim1_at_k9 :
    gaugeFixedVarCount 9 + 1 = redEqCount 9 ∧ gaugeFixedVarCount 9 = 26 ∧ redEqCount 9 = 27 := by
  unfold gaugeFixedVarCount redVarCount redEqCount
  omega

/-- Smooth non-isotrivial Jacobian rank formula `min(3k, 2k + 8)` across `k in {6, 7, 8, 9, 10}`. -/
theorem non_isotrivial_jacobian_rank_table :
    Nat.min (redEqCount 6) (gaugeFixedVarCount 6) = 18 ∧
    Nat.min (redEqCount 7) (gaugeFixedVarCount 7) = 21 ∧
    Nat.min (redEqCount 8) (gaugeFixedVarCount 8) = 24 ∧
    Nat.min (redEqCount 9) (gaugeFixedVarCount 9) = 26 ∧
    Nat.min (redEqCount 10) (gaugeFixedVarCount 10) = 28 := by
  decide

/-! ## Section 2: Polynomial Evaluation Ring Homomorphism (`t = 0` Specialization Foundation) -/

/-- Univariate polynomials over `R` represented low-degree first `[c0, c1, ..., cd]`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation at `t0 : R`. -/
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

/-- Cauchy polynomial multiplication. -/
def polyMul {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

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

theorem polyEval_neg {R : Type u} [CommRing R] (p : Poly R) (t0 : R) :
    polyEval (polyNeg p) t0 = -polyEval p t0 := by
  induction p with
  | nil => simp [polyNeg, polyEval]; grind
  | cons a as ih =>
    simp only [polyNeg, polyEval, ih]
    grind

theorem polyEval_sub {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polySub p q) t0 = polyEval p t0 - polyEval q t0 := by
  rw [polySub, polyEval_add, polyEval_neg]
  grind

theorem polyEval_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (t0 : R) :
    polyEval (polyScale s p) t0 = s * polyEval p t0 := by
  induction p with
  | nil => simp [polyScale, polyEval]; grind
  | cons a as ih =>
    simp only [polyScale, polyEval, ih]
    grind

theorem polyEval_mul {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polyMul p q) t0 = polyEval p t0 * polyEval q t0 := by
  induction p with
  | nil => simp [polyMul, polyEval]; grind
  | cons a as ih =>
    simp only [polyMul, polyEval_add, polyEval_scale, polyEval, ih]
    grind

theorem polyEval_zero_at_t0 {R : Type u} [CommRing R] (c : R) (cs : Poly R) :
    polyEval (c :: cs) 0 = c := by
  simp only [polyEval]
  grind

/-! ## Section 3: Exact `t^1..t^3` Linear Elimination (`5k + 10 -> 2k + 10`, `6k -> 3k`) -/

/-- Pinned rational elliptic surface `Y^2 = X^3 + a(t) X + b(t)` (`deg a <= 4, deg b <= 6`)
    with `t = 0` fiber `y^2 = x^3 + A x + B`. -/
structure SurfaceParams (R : Type u) where
  A : R
  B : R
  a1 : R
  a2 : R
  a3 : R
  a4 : R
  b1 : R
  b2 : R
  b3 : R
  b4 : R
  b5 : R
  b6 : R

/-- Prescribed `t = 0` fiber point `P_i = (x_i, y_i)` together with `inv2y` witnessing `(2*y_i)*inv2y = 1`. -/
structure FiberPoint (R : Type u) where
  x : R
  y : R
  inv2y : R

/-- Raw `5` parameters `(u1, u2, v1, v2, v3)` of a degree-`(2, 3)` section through `(x, y)` at `t = 0`. -/
structure RawSec (R : Type u) where
  u1 : R
  u2 : R
  v1 : R
  v2 : R
  v3 : R

/-- Reduced `2` parameters `(u1, u2)` of a section after eliminating `(v1, v2, v3)`. -/
structure RedSec (R : Type u) where
  u1 : R
  u2 : R

/-- Point `(x, y)` lies on `E : y^2 = x^3 + A x + B`. -/
def OnCurve {R : Type u} [CommRing R] (A B x y : R) : Prop :=
  y * y = x * x * x + A * x + B

/-- Surface polynomial `a(t)` evaluated at `t`. -/
def evalA {R : Type u} [CommRing R] (S : SurfaceParams R) (t : R) : R :=
  S.A + S.a1 * t + S.a2 * (t * t) + S.a3 * (t * t * t) + S.a4 * (t * t * t * t)

/-- Surface polynomial `b(t)` evaluated at `t`. -/
def evalB {R : Type u} [CommRing R] (S : SurfaceParams R) (t : R) : R :=
  S.B + S.b1 * t + S.b2 * (t * t) + S.b3 * (t * t * t) +
    S.b4 * (t * t * t * t) + S.b5 * (t * t * t * t * t) + S.b6 * (t * t * t * t * t * t)

/-- Degree-2 section `X(t)` evaluated at `t`. -/
def evalX {R : Type u} [CommRing R] (x u1 u2 t : R) : R :=
  x + u1 * t + u2 * (t * t)

/-- Degree-3 section `Y(t)` evaluated at `t`. -/
def evalY {R : Type u} [CommRing R] (y v1 v2 v3 t : R) : R :=
  y + v1 * t + v2 * (t * t) + v3 * (t * t * t)

/-- `[t^1..t^6]` coefficients `g1..g6` of `X(t)^3 + a(t) X(t) + b(t)`. -/
def rhsG1 {R : Type u} [CommRing R] (S : SurfaceParams R) (x u1 : R) : R :=
  (3 * x * x + S.A) * u1 + S.a1 * x + S.b1

def rhsG2 {R : Type u} [CommRing R] (S : SurfaceParams R) (x u1 u2 : R) : R :=
  (3 * x * x + S.A) * u2 + 3 * x * u1 * u1 + S.a1 * u1 + S.a2 * x + S.b2

def rhsG3 {R : Type u} [CommRing R] (S : SurfaceParams R) (x u1 u2 : R) : R :=
  u1 * u1 * u1 + 6 * x * u1 * u2 + S.a1 * u2 + S.a2 * u1 + S.a3 * x + S.b3

def rhsG4 {R : Type u} [CommRing R] (S : SurfaceParams R) (x u1 u2 : R) : R :=
  3 * x * u2 * u2 + 3 * u1 * u1 * u2 + S.a2 * u2 + S.a3 * u1 + S.a4 * x + S.b4

def rhsG5 {R : Type u} [CommRing R] (S : SurfaceParams R) (u1 u2 : R) : R :=
  3 * u1 * u2 * u2 + S.a3 * u2 + S.a4 * u1 + S.b5

def rhsG6 {R : Type u} [CommRing R] (S : SurfaceParams R) (u2 : R) : R :=
  u2 * u2 * u2 + S.a4 * u2 + S.b6

/-- The `6` raw coefficient residuals `[t^1..t^6]` of `Y(t)^2 - X(t)^3 - a(t) X(t) - b(t)`. -/
def rawRes1 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) : R :=
  2 * P.y * s.v1 - rhsG1 S P.x s.u1

def rawRes2 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) : R :=
  2 * P.y * s.v2 + s.v1 * s.v1 - rhsG2 S P.x s.u1 s.u2

def rawRes3 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) : R :=
  2 * P.y * s.v3 + 2 * s.v1 * s.v2 - rhsG3 S P.x s.u1 s.u2

def rawRes4 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) : R :=
  s.v2 * s.v2 + 2 * s.v1 * s.v3 - rhsG4 S P.x s.u1 s.u2

def rawRes5 {R : Type u} [CommRing R] (S : SurfaceParams R) (_P : FiberPoint R) (s : RawSec R) : R :=
  2 * s.v2 * s.v3 - rhsG5 S s.u1 s.u2

def rawRes6 {R : Type u} [CommRing R] (S : SurfaceParams R) (_P : FiberPoint R) (s : RawSec R) : R :=
  s.v3 * s.v3 - rhsG6 S s.u2

/-- Exact polynomial expansion identity: `Y(t)^2 - X(t)^3 - a(t) X(t) - b(t)` decomposes into
    `(y^2 - x^3 - A x - B) + sum_{m=1}^6 rawRes_m * t^m`. -/
theorem section_poly_expansion_identity {R : Type u} [CommRing R]
    (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) (t : R) :
    let Y := evalY P.y s.v1 s.v2 s.v3 t
    let X := evalX P.x s.u1 s.u2 t
    Y * Y - (X * X * X + evalA S t * X + evalB S t) =
      (P.y * P.y - (P.x * P.x * P.x + S.A * P.x + S.B)) +
      rawRes1 S P s * t +
      rawRes2 S P s * (t * t) +
      rawRes3 S P s * (t * t * t) +
      rawRes4 S P s * (t * t * t * t) +
      rawRes5 S P s * (t * t * t * t * t) +
      rawRes6 S P s * (t * t * t * t * t * t) := by
  simp only [evalY, evalX, evalA, evalB, rawRes1, rawRes2, rawRes3, rawRes4, rawRes5, rawRes6,
             rhsG1, rhsG2, rhsG3, rhsG4, rhsG5, rhsG6]
  grind

/-- Closed-form jet eliminations for `(v1, v2, v3)` in terms of `(S, u1, u2)`. -/
def solveV1 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  rhsG1 S P.x u.u1 * P.inv2y

def solveV2 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  let v1 := solveV1 S P u
  (rhsG2 S P.x u.u1 u.u2 - v1 * v1) * P.inv2y

def solveV3 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  let v1 := solveV1 S P u
  let v2 := solveV2 S P u
  (rhsG3 S P.x u.u1 u.u2 - 2 * v1 * v2) * P.inv2y

/-- Reconstructed `5`-parameter `RawSec` from reduced `2`-parameter `RedSec`. -/
def liftRedSec {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : RawSec R :=
  { u1 := u.u1, u2 := u.u2, v1 := solveV1 S P u, v2 := solveV2 S P u, v3 := solveV3 S P u }

/-- Reduced `3` polynomial equations `(R_4, R_5, R_6)` in `(S, u1, u2)`. -/
def redRes4 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  rawRes4 S P (liftRedSec S P u)

def redRes5 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  rawRes5 S P (liftRedSec S P u)

def redRes6 {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : R :=
  rawRes6 S P (liftRedSec S P u)

/-- All `6` raw section equations vanish for a single section. -/
def RawSecHolds {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R) : Prop :=
  rawRes1 S P s = 0 ∧ rawRes2 S P s = 0 ∧ rawRes3 S P s = 0 ∧
  rawRes4 S P s = 0 ∧ rawRes5 S P s = 0 ∧ rawRes6 S P s = 0

/-- All `3` reduced section equations vanish for a single section. -/
def RedSecHolds {R : Type u} [CommRing R] (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) : Prop :=
  redRes4 S P u = 0 ∧ redRes5 S P u = 0 ∧ redRes6 S P u = 0

/-- Elementary 2-equation linear elimination helper when `(2 * y) * inv2y = 1`. -/
theorem linear_solve_2y_sub {R : Type u} [CommRing R]
    (y inv2y v rhs : R) (hinv : (2 * y) * inv2y = 1) (heq : 2 * y * v - rhs = 0) :
    v = rhs * inv2y := by
  have hm : (2 * y * v - rhs) * inv2y = 0 := by rw [heq]; grind
  have h1 : (2 * y * v - rhs) * inv2y = ((2 * y) * inv2y) * v - rhs * inv2y := by grind
  rw [hinv] at h1
  grind

theorem linear_solve_2y_add_sub {R : Type u} [CommRing R]
    (y inv2y v extra rhs : R) (hinv : (2 * y) * inv2y = 1) (heq : 2 * y * v + extra - rhs = 0) :
    v = (rhs - extra) * inv2y := by
  have hm : (2 * y * v + extra - rhs) * inv2y = 0 := by rw [heq]; grind
  have h1 : (2 * y * v + extra - rhs) * inv2y = ((2 * y) * inv2y) * v - (rhs - extra) * inv2y := by grind
  rw [hinv] at h1
  grind

theorem linear_backsub_2y_sub {R : Type u} [CommRing R]
    (y inv2y rhs : R) (hinv : (2 * y) * inv2y = 1) :
    2 * y * (rhs * inv2y) - rhs = 0 := by
  have h1 : 2 * y * (rhs * inv2y) = ((2 * y) * inv2y) * rhs := by grind
  rw [h1, hinv]
  grind

theorem linear_backsub_2y_add_sub {R : Type u} [CommRing R]
    (y inv2y extra rhs : R) (hinv : (2 * y) * inv2y = 1) :
    2 * y * ((rhs - extra) * inv2y) + extra - rhs = 0 := by
  have h1 : 2 * y * ((rhs - extra) * inv2y) = ((2 * y) * inv2y) * (rhs - extra) := by grind
  rw [h1, hinv]
  grind

/-- Exact equivalence for one section: when `(2 * y) * inv2y = 1`, the `6` raw equations hold
    if and only if `(v1, v2, v3)` equal their closed-form jet eliminations AND the `3` reduced
    equations `(redRes4, redRes5, redRes6) = 0` hold. -/
theorem single_section_6eq_iff_reduced_3eq {R : Type u} [CommRing R]
    (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R)
    (hinv : (2 * P.y) * P.inv2y = 1) :
    RawSecHolds S P s ↔
      (s.v1 = solveV1 S P ⟨s.u1, s.u2⟩ ∧
       s.v2 = solveV2 S P ⟨s.u1, s.u2⟩ ∧
       s.v3 = solveV3 S P ⟨s.u1, s.u2⟩ ∧
       RedSecHolds S P ⟨s.u1, s.u2⟩) := by
  unfold RawSecHolds RedSecHolds redRes4 redRes5 redRes6 liftRedSec
  constructor
  · intro h
    rcases h with ⟨h1, h2, h3, h4, h5, h6⟩
    have hv1 : s.v1 = solveV1 S P ⟨s.u1, s.u2⟩ :=
      linear_solve_2y_sub P.y P.inv2y s.v1 (rhsG1 S P.x s.u1) hinv h1
    have hv2 : s.v2 = solveV2 S P ⟨s.u1, s.u2⟩ := by
      unfold solveV2
      rw [← hv1]
      exact linear_solve_2y_add_sub P.y P.inv2y s.v2 (s.v1 * s.v1) (rhsG2 S P.x s.u1 s.u2) hinv h2
    have hv3 : s.v3 = solveV3 S P ⟨s.u1, s.u2⟩ := by
      unfold solveV3
      rw [← hv1, ← hv2]
      exact linear_solve_2y_add_sub P.y P.inv2y s.v3 (2 * s.v1 * s.v2) (rhsG3 S P.x s.u1 s.u2) hinv h3
    have hsec_eq : ({ u1 := s.u1, u2 := s.u2, v1 := solveV1 S P ⟨s.u1, s.u2⟩,
                      v2 := solveV2 S P ⟨s.u1, s.u2⟩, v3 := solveV3 S P ⟨s.u1, s.u2⟩ } : RawSec R) = s := by
      cases s
      dsimp only at hv1 hv2 hv3 ⊢
      rw [← hv1, ← hv2, ← hv3]
    rw [hsec_eq]
    exact ⟨hv1, hv2, hv3, h4, h5, h6⟩
  · intro h
    rcases h with ⟨hv1, hv2, hv3, h4, h5, h6⟩
    have hsec_eq : ({ u1 := s.u1, u2 := s.u2, v1 := solveV1 S P ⟨s.u1, s.u2⟩,
                      v2 := solveV2 S P ⟨s.u1, s.u2⟩, v3 := solveV3 S P ⟨s.u1, s.u2⟩ } : RawSec R) = s := by
      cases s
      dsimp only at hv1 hv2 hv3 ⊢
      rw [← hv1, ← hv2, ← hv3]
    rw [hsec_eq] at h4 h5 h6
    have h1 : rawRes1 S P s = 0 := by
      unfold rawRes1
      rw [hv1]
      exact linear_backsub_2y_sub P.y P.inv2y (rhsG1 S P.x s.u1) hinv
    have h2 : rawRes2 S P s = 0 := by
      unfold rawRes2
      rw [hv2]
      unfold solveV2
      rw [← hv1]
      exact linear_backsub_2y_add_sub P.y P.inv2y (s.v1 * s.v1) (rhsG2 S P.x s.u1 s.u2) hinv
    have h3 : rawRes3 S P s = 0 := by
      unfold rawRes3
      rw [hv3]
      unfold solveV3
      rw [← hv1, ← hv2]
      exact linear_backsub_2y_add_sub P.y P.inv2y (2 * s.v1 * s.v2) (rhsG3 S P.x s.u1 s.u2) hinv
    exact ⟨h1, h2, h3, h4, h5, h6⟩

/-- Inductive `6k`-equation predicate across an arbitrary `k`-tuple of sections. -/
def AllRawSecsHold {R : Type u} [CommRing R] (S : SurfaceParams R) :
    List (FiberPoint R × RawSec R) → Prop
  | [] => True
  | (P, s) :: rest => RawSecHolds S P s ∧ AllRawSecsHold S rest

/-- Inductive `3k`-equation reduced predicate across an arbitrary `k`-tuple of sections. -/
def AllRedSecsHold {R : Type u} [CommRing R] (S : SurfaceParams R) :
    List (FiberPoint R × RedSec R) → Prop
  | [] => True
  | (P, u) :: rest => RedSecHolds S P u ∧ AllRedSecsHold S rest

/-- All prescribed points have invertible `2 * y_i`. -/
def AllInv2Y {R : Type u} [CommRing R] : List (FiberPoint R × RawSec R) → Prop
  | [] => True
  | (P, _) :: rest => ((2 * P.y) * P.inv2y = 1) ∧ AllInv2Y rest

/-- All `(v_{i,1}, v_{i,2}, v_{i,3})` match their unique linear jet eliminations. -/
def AllJetsEliminated {R : Type u} [CommRing R] (S : SurfaceParams R) :
    List (FiberPoint R × RawSec R) → Prop
  | [] => True
  | (P, s) :: rest =>
      (s.v1 = solveV1 S P ⟨s.u1, s.u2⟩ ∧
       s.v2 = solveV2 S P ⟨s.u1, s.u2⟩ ∧
       s.v3 = solveV3 S P ⟨s.u1, s.u2⟩) ∧ AllJetsEliminated S rest

/-- Pillar (i) Theorem: Across ANY `k` sections (`5k + 10` raw vars, `6k` raw eqs), the full
    `6k` system holds iff `(v_{i,1}, v_{i,2}, v_{i,3})` are uniquely eliminated by `t^1..t^3`
    AND the reduced `(2k + 10)`-variable, `3k`-equation system holds. -/
theorem full_6k_iff_reduced_3k {R : Type u} [CommRing R]
    (S : SurfaceParams R) (items : List (FiberPoint R × RawSec R))
    (hinv : AllInv2Y items) :
    AllRawSecsHold S items ↔
      (AllJetsEliminated S items ∧
       AllRedSecsHold S (items.map (fun (P, s) => (P, ⟨s.u1, s.u2⟩)))) := by
  induction items with
  | nil =>
    simp [AllRawSecsHold, AllJetsEliminated, AllRedSecsHold]
  | cons hd tl ih =>
    rcases hd with ⟨P, s⟩
    rcases hinv with ⟨hP, htl⟩
    simp only [AllRawSecsHold, AllJetsEliminated, AllRedSecsHold, List.map]
    rw [single_section_6eq_iff_reduced_3eq S P s hP, ih htl]
    constructor
    · intro h
      rcases h with ⟨⟨hv1, hv2, hv3, hred⟩, hjet_tl, hred_tl⟩
      exact ⟨⟨⟨hv1, hv2, hv3⟩, hjet_tl⟩, ⟨hred, hred_tl⟩⟩
    · intro h
      rcases h with ⟨⟨⟨hv1, hv2, hv3⟩, hjet_tl⟩, ⟨hred, hred_tl⟩⟩
      exact ⟨⟨hv1, hv2, hv3, hred⟩, hjet_tl, hred_tl⟩

/-- Furthermore, the `4` top surface coefficients `(a4, b4, b5, b6)` never appear in `(v1, v2, v3)`. -/
theorem jet_eliminations_independent_of_a4_b4_b5_b6 {R : Type u} [CommRing R]
    (S : SurfaceParams R) (P : FiberPoint R) (u : RedSec R) (a4' b4' b5' b6' : R) :
    let S' := { S with a4 := a4', b4 := b4', b5 := b5', b6 := b6' }
    solveV1 S' P u = solveV1 S P u ∧
    solveV2 S' P u = solveV2 S P u ∧
    solveV3 S' P u = solveV3 S P u := by
  simp [solveV1, solveV2, solveV3, rhsG1, rhsG2, rhsG3]

/-! ## Section 4: Isotrivial Twist `(1 + alpha t)^2 x_i, (1 + alpha t)^3 y_i`, Constant `j(t) = j(0)`,
    2D Cleared Mobius Gauge Symmetry, and First-Order Rank-4 Jacobian Collapse -/

/-- The 1D isotrivial surface `a(t) = (1 + alpha t)^4 A, b(t) = (1 + alpha t)^6 B`. -/
def isoSurface {R : Type u} [CommRing R] (A B α : R) : SurfaceParams R :=
  { A := A
    B := B
    a1 := 4 * α * A
    a2 := 6 * (α * α) * A
    a3 := 4 * (α * α * α) * A
    a4 := (α * α * α * α) * A
    b1 := 6 * α * B
    b2 := 15 * (α * α) * B
    b3 := 20 * (α * α * α) * B
    b4 := 15 * (α * α * α * α) * B
    b5 := 6 * (α * α * α * α * α) * B
    b6 := (α * α * α * α * α * α) * B }

/-- Isotrivial degree-`(2, 3)` section `X(t) = (1 + alpha t)^2 x, Y(t) = (1 + alpha t)^3 y`. -/
def isoRawSec {R : Type u} [CommRing R] (x y α : R) : RawSec R :=
  { u1 := 2 * α * x
    u2 := (α * α) * x
    v1 := 3 * α * y
    v2 := 3 * (α * α) * y
    v3 := (α * α * α) * y }

def isoRedSec {R : Type u} [CommRing R] (x α : R) : RedSec R :=
  { u1 := 2 * α * x, u2 := (α * α) * x }

theorem isoSurface_evalA {R : Type u} [CommRing R] (A B α t : R) :
    evalA (isoSurface A B α) t = ((1 + α * t) * (1 + α * t) * (1 + α * t) * (1 + α * t)) * A := by
  simp only [isoSurface, evalA]
  grind

theorem isoSurface_evalB {R : Type u} [CommRing R] (A B α t : R) :
    evalB (isoSurface A B α) t =
      ((1 + α * t) * (1 + α * t) * (1 + α * t) * (1 + α * t) * (1 + α * t) * (1 + α * t)) * B := by
  simp only [isoSurface, evalB]
  grind

/-- Discriminant `4 a(t)^3 + 27 b(t)^2` scales by `(1 + alpha t)^12` on the isotrivial locus. -/
theorem isoSurface_disc_scales_by_12 {R : Type u} [CommRing R] (A B α t : R) :
    let a_t := evalA (isoSurface A B α) t
    let b_t := evalB (isoSurface A B α) t
    let w := 1 + α * t
    let w6 := w * w * w * w * w * w
    4 * (a_t * a_t * a_t) + 27 * (b_t * b_t) =
      (w6 * w6) * (4 * (A * A * A) + 27 * (B * B)) := by
  simp only [isoSurface_evalA, isoSurface_evalB]
  grind

/-- Cleared `j`-invariant constancy: `j(t)` numerator * `disc(0)` = `j(0)` numerator * `disc(t)`. -/
theorem isoSurface_j_cross_mul_const {R : Type u} [CommRing R] (A B α t : R) :
    let a_t := evalA (isoSurface A B α) t
    let b_t := evalB (isoSurface A B α) t
    (1728 * 4 * (a_t * a_t * a_t)) * (4 * (A * A * A) + 27 * (B * B)) =
    (1728 * 4 * (A * A * A)) * (4 * (a_t * a_t * a_t) + 27 * (b_t * b_t)) := by
  simp only [isoSurface_evalA, isoSurface_evalB]
  grind

/-- Helper for fraction equality `n1 * id1 = n2 * id2` from cross-multiplication `n1 * d2 = n2 * d1`. -/
theorem cross_mul_eq_frac {R : Type u} [CommRing R]
    (n1 d1 id1 n2 d2 id2 : R)
    (hd1 : d1 * id1 = 1) (hd2 : d2 * id2 = 1) (hcross : n1 * d2 = n2 * d1) :
    n1 * id1 = n2 * id2 := by
  calc
    n1 * id1 = n1 * id1 * (d2 * id2) := by rw [hd2]; grind
    _ = (n1 * d2) * (id1 * id2) := by grind
    _ = (n2 * d1) * (id1 * id2) := by rw [hcross]
    _ = n2 * id2 * (d1 * id1) := by grind
    _ = n2 * id2 := by rw [hd1]; grind

/-- Exact `j(t) = j(0)` equality whenever `disc(0)` and `disc(t)` have inverses `id0` and `idt`. -/
theorem isoSurface_j_invariant_const {R : Type u} [CommRing R]
    (A B α t id0 idt : R)
    (hd0 : (4 * (A * A * A) + 27 * (B * B)) * id0 = 1)
    (hdt : (4 * (evalA (isoSurface A B α) t * evalA (isoSurface A B α) t * evalA (isoSurface A B α) t) +
            27 * (evalB (isoSurface A B α) t * evalB (isoSurface A B α) t)) * idt = 1) :
    (1728 * 4 * (evalA (isoSurface A B α) t * evalA (isoSurface A B α) t * evalA (isoSurface A B α) t)) * idt =
    (1728 * 4 * (A * A * A)) * id0 :=
  cross_mul_eq_frac
    (1728 * 4 * (evalA (isoSurface A B α) t * evalA (isoSurface A B α) t * evalA (isoSurface A B α) t))
    (4 * (evalA (isoSurface A B α) t * evalA (isoSurface A B α) t * evalA (isoSurface A B α) t) +
     27 * (evalB (isoSurface A B α) t * evalB (isoSurface A B α) t))
    idt
    (1728 * 4 * (A * A * A))
    (4 * (A * A * A) + 27 * (B * B))
    id0
    hdt hd0 (isoSurface_j_cross_mul_const A B α t)

/-- Isotrivial section solves all `6` raw equations for any curve point `(x, y)` on `E`. -/
theorem isoRawSec_solves_all_6 {R : Type u} [CommRing R]
    (A B α : R) (P : FiberPoint R) (hP : OnCurve A B P.x P.y) :
    RawSecHolds (isoSurface A B α) P (isoRawSec P.x P.y α) := by
  have hy2 : P.y * P.y = P.x * P.x * P.x + A * P.x + B := hP
  have hB : B = P.y * P.y - P.x * P.x * P.x - A * P.x := by grind
  clear hP hy2
  unfold RawSecHolds rawRes1 rawRes2 rawRes3 rawRes4 rawRes5 rawRes6
  unfold rhsG1 rhsG2 rhsG3 rhsG4 rhsG5 rhsG6 isoSurface isoRawSec
  simp only [hB]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> grind

/-- Isotrivial reduced section solves all `3` reduced equations `(R_4, R_5, R_6) = 0`. -/
theorem isoRedSec_solves_reduced_3 {R : Type u} [CommRing R]
    (A B α : R) (P : FiberPoint R)
    (hP : OnCurve A B P.x P.y) (hinv : (2 * P.y) * P.inv2y = 1) :
    RedSecHolds (isoSurface A B α) P (isoRedSec P.x α) := by
  have hraw := isoRawSec_solves_all_6 A B α P hP
  have hiff := (single_section_6eq_iff_reduced_3eq (isoSurface A B α) P (isoRawSec P.x P.y α) hinv).mp hraw
  exact hiff.2.2.2

/-- All points in a list lie on `E(R)` and have `(2 * y_i) * inv2y_i = 1`. -/
def ValidFiberList {R : Type u} [CommRing R] (A B : R) : List (FiberPoint R) → Prop
  | [] => True
  | P :: rest => OnCurve A B P.x P.y ∧ ((2 * P.y) * P.inv2y = 1) ∧ ValidFiberList A B rest

/-- Pillar (ii) Theorem: For ANY `k` and ANY list of `k` valid fiber points `P_1, ..., P_k in E(R)`,
    the isotrivial twist `(1 + alpha t)` solves all `3k` reduced equations identically while
    keeping `j(t) = j(0)` constant! -/
theorem iso_solves_all_3k_for_any_k {R : Type u} [CommRing R]
    (A B α : R) (pts : List (FiberPoint R)) (hpts : ValidFiberList A B pts) :
    AllRedSecsHold (isoSurface A B α) (pts.map (fun P => (P, isoRedSec P.x α))) := by
  induction pts with
  | nil =>
    simp [AllRedSecsHold]
  | cons P rest ih =>
    rcases hpts with ⟨hcurve, hinv, hrest⟩
    simp only [List.map, AllRedSecsHold]
    exact ⟨isoRedSec_solves_reduced_3 A B α P hcurve hinv, ih hrest⟩

/-- Exact 2-dimensional cleared Mobius gauge action `(lam, mu)` on `SurfaceParams R`. -/
def mobiusSurfaceClean {R : Type u} [CommRing R] (lam mu : R) (S : SurfaceParams R) : SurfaceParams R :=
  { A := S.A
    B := S.B
    a1 := 4 * mu * S.A + lam * S.a1
    a2 := 6 * (mu * mu) * S.A + 3 * lam * mu * S.a1 + (lam * lam) * S.a2
    a3 := 4 * (mu * mu * mu) * S.A + 3 * lam * (mu * mu) * S.a1 + 2 * (lam * lam) * mu * S.a2 + (lam * lam * lam) * S.a3
    a4 := (mu * mu * mu * mu) * S.A + lam * (mu * mu * mu) * S.a1 + (lam * lam) * (mu * mu) * S.a2 +
          (lam * lam * lam) * mu * S.a3 + (lam * lam * lam * lam) * S.a4
    b1 := 6 * mu * S.B + lam * S.b1
    b2 := 15 * (mu * mu) * S.B + 5 * lam * mu * S.b1 + (lam * lam) * S.b2
    b3 := 20 * (mu * mu * mu) * S.B + 10 * lam * (mu * mu) * S.b1 + 4 * (lam * lam) * mu * S.b2 + (lam * lam * lam) * S.b3
    b4 := 15 * (mu * mu * mu * mu) * S.B + 10 * lam * (mu * mu * mu) * S.b1 + 6 * (lam * lam) * (mu * mu) * S.b2 +
          3 * (lam * lam * lam) * mu * S.b3 + (lam * lam * lam * lam) * S.b4
    b5 := 6 * (mu * mu * mu * mu * mu) * S.B + 5 * lam * (mu * mu * mu * mu) * S.b1 +
          4 * (lam * lam) * (mu * mu * mu) * S.b2 + 3 * (lam * lam * lam) * (mu * mu) * S.b3 +
          2 * (lam * lam * lam * lam) * mu * S.b4 + (lam * lam * lam * lam * lam) * S.b5
    b6 := (mu * mu * mu * mu * mu * mu) * S.B + lam * (mu * mu * mu * mu * mu) * S.b1 +
          (lam * lam) * (mu * mu * mu * mu) * S.b2 + (lam * lam * lam) * (mu * mu * mu) * S.b3 +
          (lam * lam * lam * lam) * (mu * mu) * S.b4 + (lam * lam * lam * lam * lam) * mu * S.b5 +
          (lam * lam * lam * lam * lam * lam) * S.b6 }

/-- Exact 2-dimensional cleared Mobius gauge action `(lam, mu)` on `RawSec R`. -/
def mobiusRawSec {R : Type u} [CommRing R] (lam mu x y : R) (s : RawSec R) : RawSec R :=
  { u1 := 2 * mu * x + lam * s.u1
    u2 := (mu * mu) * x + lam * mu * s.u1 + (lam * lam) * s.u2
    v1 := 3 * mu * y + lam * s.v1
    v2 := 3 * (mu * mu) * y + 2 * lam * mu * s.v1 + (lam * lam) * s.v2
    v3 := (mu * mu * mu) * y + lam * (mu * mu) * s.v1 + (lam * lam) * mu * s.v2 + (lam * lam * lam) * s.v3 }

/-- Exact invariance of all `6` section equations under the 2D cleared Mobius gauge group `(lam, mu)`.
    Expressing `S.B, S.b1 .. S.b6` directly eliminates all nonlinear ideal Gröbner basis searches! -/
theorem mobius_gauge_preserves_raw_6eq {R : Type u} [CommRing R]
    (lam mu : R) (S : SurfaceParams R) (P : FiberPoint R) (s : RawSec R)
    (hcurve : OnCurve S.A S.B P.x P.y) (hsec : RawSecHolds S P s) :
    RawSecHolds (mobiusSurfaceClean lam mu S) P (mobiusRawSec lam mu P.x P.y s) := by
  rcases hsec with ⟨h1, h2, h3, h4, h5, h6⟩
  have hB : S.B = P.y * P.y - P.x * P.x * P.x - S.A * P.x := by
    unfold OnCurve at hcurve
    clear h1 h2 h3 h4 h5 h6
    grind
  have hb1 : S.b1 = 2 * P.y * s.v1 - ((3 * P.x * P.x + S.A) * s.u1 + S.a1 * P.x) := by
    unfold rawRes1 rhsG1 at h1
    clear hcurve hB h2 h3 h4 h5 h6
    grind
  have hb2 : S.b2 = 2 * P.y * s.v2 + s.v1 * s.v1 -
      ((3 * P.x * P.x + S.A) * s.u2 + 3 * P.x * s.u1 * s.u1 + S.a1 * s.u1 + S.a2 * P.x) := by
    unfold rawRes2 rhsG2 at h2
    clear hcurve hB h1 hb1 h3 h4 h5 h6
    grind
  have hb3 : S.b3 = 2 * P.y * s.v3 + 2 * s.v1 * s.v2 -
      (s.u1 * s.u1 * s.u1 + 6 * P.x * s.u1 * s.u2 + S.a1 * s.u2 + S.a2 * s.u1 + S.a3 * P.x) := by
    unfold rawRes3 rhsG3 at h3
    clear hcurve hB h1 hb1 h2 hb2 h4 h5 h6
    grind
  have hb4 : S.b4 = s.v2 * s.v2 + 2 * s.v1 * s.v3 -
      (3 * P.x * s.u2 * s.u2 + 3 * s.u1 * s.u1 * s.u2 + S.a2 * s.u2 + S.a3 * s.u1 + S.a4 * P.x) := by
    unfold rawRes4 rhsG4 at h4
    clear hcurve hB h1 hb1 h2 hb2 h3 hb3 h5 h6
    grind
  have hb5 : S.b5 = 2 * s.v2 * s.v3 - (3 * s.u1 * s.u2 * s.u2 + S.a3 * s.u2 + S.a4 * s.u1) := by
    unfold rawRes5 rhsG5 at h5
    clear hcurve hB h1 hb1 h2 hb2 h3 hb3 h4 hb4 h6
    grind
  have hb6 : S.b6 = s.v3 * s.v3 - (s.u2 * s.u2 * s.u2 + S.a4 * s.u2) := by
    unfold rawRes6 rhsG6 at h6
    clear hcurve hB h1 hb1 h2 hb2 h3 hb3 h4 hb4 h5 hb5
    grind
  clear hcurve h1 h2 h3 h4 h5 h6
  unfold RawSecHolds rawRes1 rawRes2 rawRes3 rawRes4 rawRes5 rawRes6
  unfold rhsG1 rhsG2 rhsG3 rhsG4 rhsG5 rhsG6 mobiusSurfaceClean mobiusRawSec
  simp only [hB, hb1, hb2, hb3, hb4, hb5, hb6]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> grind

/-- Exact Jacobian Rank-4 Collapse Theorem at the Isotrivial Point `I(0)`:
    In ANY commutative ring `R` containing a square-zero dual element `eps` (`eps * eps = 0`),
    perturbing `I(0)` by `(eps * da1 .. eps * da4, eps * db1 .. eps * db6, eps * du1, eps * du2)`
    produces reduced residuals `(-(x * da4 + db4) * eps, -db5 * eps, -db6 * eps)`, proving that
    all `2k + 6` partial derivatives wrt `(a1, a2, a3, b1, b2, b3, u_{i,1}, u_{i,2})` vanish
    identically and the entire Jacobian image is spanned by the `4` columns `(a4, b4, b5, b6)`! -/
theorem isotrivial_jacobian_collapses_to_4_coords {R : Type u} [CommRing R]
    (A B x y inv2y eps da1 da2 da3 da4 db1 db2 db3 db4 db5 db6 du1 du2 : R)
    (heps : eps * eps = 0) :
    let S : SurfaceParams R :=
      { A := A, B := B
        a1 := eps * da1, a2 := eps * da2, a3 := eps * da3, a4 := eps * da4
        b1 := eps * db1, b2 := eps * db2, b3 := eps * db3,
        b4 := eps * db4, b5 := eps * db5, b6 := eps * db6 }
    let P : FiberPoint R := ⟨x, y, inv2y⟩
    let u : RedSec R := ⟨eps * du1, eps * du2⟩
    redRes4 S P u = -(x * da4 + db4) * eps ∧
    redRes5 S P u = -db5 * eps ∧
    redRes6 S P u = -db6 * eps := by
  let S : SurfaceParams R :=
    { A := A, B := B
      a1 := eps * da1, a2 := eps * da2, a3 := eps * da3, a4 := eps * da4
      b1 := eps * db1, b2 := eps * db2, b3 := eps * db3,
      b4 := eps * db4, b5 := eps * db5, b6 := eps * db6 }
  let P : FiberPoint R := ⟨x, y, inv2y⟩
  let u : RedSec R := ⟨eps * du1, eps * du2⟩
  let w1 : R := ((3 * x * x + A) * du1 + da1 * x + db1) * inv2y
  have hv1 : solveV1 S P u = eps * w1 := by
    dsimp [solveV1, rhsG1, S, P, u, w1]
    clear heps
    grind
  let w2 : R := ((3 * x * x + A) * du2 + da2 * x + db2) * inv2y
  have hv2 : solveV2 S P u = eps * w2 := by
    unfold solveV2
    rw [hv1]
    dsimp [rhsG2, S, P, u, w2]
    have hsq : (eps * w1) * (eps * w1) = (eps * eps) * (w1 * w1) := by clear heps; grind
    have hu1 : 3 * x * (eps * du1) * (eps * du1) + eps * da1 * (eps * du1) =
        (eps * eps) * (3 * x * du1 * du1 + da1 * du1) := by clear heps hsq; grind
    rw [heps] at hsq hu1
    grind
  let w3 : R := (da3 * x + db3) * inv2y
  have hv3 : solveV3 S P u = eps * w3 := by
    unfold solveV3
    rw [hv1, hv2]
    dsimp [rhsG3, S, P, u, w3]
    have h12 : 2 * (eps * w1) * (eps * w2) = (eps * eps) * (2 * w1 * w2) := by clear heps; grind
    have hg3 : eps * du1 * (eps * du1) * (eps * du1) + 6 * x * (eps * du1) * (eps * du2) +
        eps * da1 * (eps * du2) + eps * da2 * (eps * du1) =
        (eps * eps) * (eps * du1 * du1 * du1 + 6 * x * du1 * du2 + da1 * du2 + da2 * du1) := by
      clear heps h12; grind
    rw [heps] at h12 hg3
    grind
  show redRes4 S P u = -(x * da4 + db4) * eps ∧
       redRes5 S P u = -db5 * eps ∧
       redRes6 S P u = -db6 * eps
  unfold redRes4 redRes5 redRes6 liftRedSec rawRes4 rawRes5 rawRes6
  dsimp only
  rw [hv1, hv2, hv3]
  dsimp [rhsG4, rhsG5, rhsG6, S, P, u]
  refine ⟨?_, ?_, ?_⟩
  · have h4a : (eps * w2) * (eps * w2) + 2 * (eps * w1) * (eps * w3) =
        (eps * eps) * (w2 * w2 + 2 * w1 * w3) := by clear heps; grind
    have h4b : 3 * x * (eps * du2) * (eps * du2) + 3 * (eps * du1) * (eps * du1) * (eps * du2) +
        eps * da2 * (eps * du2) + eps * da3 * (eps * du1) =
        (eps * eps) * (3 * x * du2 * du2 + 3 * eps * du1 * du1 * du2 + da2 * du2 + da3 * du1) := by
      clear heps h4a; grind
    rw [heps] at h4a h4b
    grind
  · have h5a : 2 * (eps * w2) * (eps * w3) = (eps * eps) * (2 * w2 * w3) := by clear heps; grind
    have h5b : 3 * (eps * du1) * (eps * du2) * (eps * du2) + eps * da3 * (eps * du2) + eps * da4 * (eps * du1) =
        (eps * eps) * (3 * eps * du1 * du2 * du2 + da3 * du2 + da4 * du1) := by
      clear heps h5a; grind
    rw [heps] at h5a h5b
    grind
  · have h6a : (eps * w3) * (eps * w3) = (eps * eps) * (w3 * w3) := by clear heps; grind
    have h6b : eps * du2 * (eps * du2) * (eps * du2) + eps * da4 * (eps * du2) =
        (eps * eps) * (eps * du2 * du2 * du2 + da4 * du2) := by
      clear heps h6a; grind
    rw [heps] at h6a h6b
    grind

/-! ## Section 5: `t = 0` Specialization Group Homomorphism & Shioda `E_8` Kernel Relation -/

/-- Polynomial section specializes at `t = 0` to a point on `E : y^2 = x^3 + A x + B`. -/
theorem poly_section_specializes_t0 {R : Type u} [CommRing R]
    (a b X Y : Poly R)
    (hsec : ∀ t0 : R, polyEval (polyMul Y Y) t0 =
      polyEval (polyAdd (polyAdd (polyMul (polyMul X X) X) (polyMul a X)) b) t0) :
    OnCurve (polyEval a 0) (polyEval b 0) (polyEval X 0) (polyEval Y 0) := by
  have h0 := hsec 0
  simp only [polyEval_mul, polyEval_add] at h0
  exact h0

/-- Negation of a section `(X(t), -Y(t))` commutes with `t = 0` specialization. -/
theorem section_neg_commutes_t0 {R : Type u} [CommRing R] (X Y : Poly R) :
    (polyEval X 0, polyEval (polyNeg Y) 0) = (polyEval X 0, -(polyEval Y 0)) := by
  rw [polyEval_neg]

/-- Cleared rational chord-addition of two sections `(X1, Y1)` and `(X2, Y2)` in `E(R(t))`
    specializes at `t = 0` to exact affine chord-addition on `E(R)` whenever `X2(0) - X1(0)`
    has multiplicative inverse `invDx0`. -/
theorem section_chord_add_commutes_t0 {R : Type u} [CommRing R]
    (X1 Y1 X2 Y2 : Poly R) (invDx0 : R)
    (hinv : (polyEval X2 0 - polyEval X1 0) * invDx0 = 1) :
    let dx := polySub X2 X1
    let dy := polySub Y2 Y1
    let x3_num := polySub (polyMul dy dy) (polyMul (polyAdd X1 X2) (polyMul dx dx))
    let y3_num := polySub (polyMul dy (polySub (polyMul X1 (polyMul dx dx)) x3_num))
                          (polyMul Y1 (polyMul dx (polyMul dx dx)))
    let lam0 := (polyEval Y2 0 - polyEval Y1 0) * invDx0
    let x3_0 := lam0 * lam0 - polyEval X1 0 - polyEval X2 0
    let y3_0 := lam0 * (polyEval X1 0 - x3_0) - polyEval Y1 0
    polyEval x3_num 0 * (invDx0 * invDx0) = x3_0 ∧
    polyEval y3_num 0 * (invDx0 * invDx0 * invDx0) = y3_0 := by
  dsimp only
  simp only [polyEval_sub, polyEval_add, polyEval_mul]
  have hx :
      ((polyEval Y2 0 - polyEval Y1 0) * (polyEval Y2 0 - polyEval Y1 0) -
        (polyEval X1 0 + polyEval X2 0) * ((polyEval X2 0 - polyEval X1 0) * (polyEval X2 0 - polyEval X1 0))) *
        (invDx0 * invDx0) =
      ((polyEval Y2 0 - polyEval Y1 0) * invDx0) * ((polyEval Y2 0 - polyEval Y1 0) * invDx0) -
        (polyEval X1 0 + polyEval X2 0) *
          (((polyEval X2 0 - polyEval X1 0) * invDx0) * ((polyEval X2 0 - polyEval X1 0) * invDx0)) := by
    clear hinv; grind
  have hy :
      ((polyEval Y2 0 - polyEval Y1 0) *
        (polyEval X1 0 * ((polyEval X2 0 - polyEval X1 0) * (polyEval X2 0 - polyEval X1 0)) -
          ((polyEval Y2 0 - polyEval Y1 0) * (polyEval Y2 0 - polyEval Y1 0) -
            (polyEval X1 0 + polyEval X2 0) * ((polyEval X2 0 - polyEval X1 0) * (polyEval X2 0 - polyEval X1 0)))) -
        polyEval Y1 0 *
          ((polyEval X2 0 - polyEval X1 0) * ((polyEval X2 0 - polyEval X1 0) * (polyEval X2 0 - polyEval X1 0)))) *
        (invDx0 * invDx0 * invDx0) =
      ((polyEval Y2 0 - polyEval Y1 0) * invDx0) *
        (polyEval X1 0 * (((polyEval X2 0 - polyEval X1 0) * invDx0) * ((polyEval X2 0 - polyEval X1 0) * invDx0)) -
          (((polyEval Y2 0 - polyEval Y1 0) * invDx0) * ((polyEval Y2 0 - polyEval Y1 0) * invDx0) -
            (polyEval X1 0 + polyEval X2 0) *
              (((polyEval X2 0 - polyEval X1 0) * invDx0) * ((polyEval X2 0 - polyEval X1 0) * invDx0)))) -
        polyEval Y1 0 *
          (((polyEval X2 0 - polyEval X1 0) * invDx0) *
           ((polyEval X2 0 - polyEval X1 0) * invDx0) *
           ((polyEval X2 0 - polyEval X1 0) * invDx0)) := by
    clear hinv hx; grind
  rw [hinv] at hx hy
  constructor <;> grind

/-- Cleared rational tangent-doubling of a section `(X1, Y1)` on `Y^2 = X^3 + a(t) X + b(t)`
    specializes at `t = 0` to exact affine doubling on `E(R)` whenever `2 * Y1(0)` is invertible. -/
theorem section_tangent_double_commutes_t0 {R : Type u} [CommRing R]
    (a X1 Y1 : Poly R) (inv2y0 : R)
    (hinv : (2 * polyEval Y1 0) * inv2y0 = 1) :
    let num := polyAdd (polyScale 3 (polyMul X1 X1)) a
    let den := polyScale 2 Y1
    let x3_num := polySub (polyMul num num) (polyMul (polyScale 2 X1) (polyMul den den))
    let y3_num := polySub (polyMul num (polySub (polyMul X1 (polyMul den den)) x3_num))
                          (polyMul Y1 (polyMul den (polyMul den den)))
    let lam0 := (3 * polyEval X1 0 * polyEval X1 0 + polyEval a 0) * inv2y0
    let x3_0 := lam0 * lam0 - 2 * polyEval X1 0
    let y3_0 := lam0 * (polyEval X1 0 - x3_0) - polyEval Y1 0
    polyEval x3_num 0 * (inv2y0 * inv2y0) = x3_0 ∧
    polyEval y3_num 0 * (inv2y0 * inv2y0 * inv2y0) = y3_0 := by
  dsimp only
  simp only [polyEval_sub, polyEval_add, polyEval_mul, polyEval_scale]
  have hx :
      ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) *
        (3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) -
        2 * polyEval X1 0 * ((2 * polyEval Y1 0) * (2 * polyEval Y1 0))) * (inv2y0 * inv2y0) =
      ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) * inv2y0) *
        ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) * inv2y0) -
        2 * polyEval X1 0 * (((2 * polyEval Y1 0) * inv2y0) * ((2 * polyEval Y1 0) * inv2y0)) := by
    clear hinv; grind
  have hy :
      ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) *
        (polyEval X1 0 * ((2 * polyEval Y1 0) * (2 * polyEval Y1 0)) -
          ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) *
            (3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) -
            2 * polyEval X1 0 * ((2 * polyEval Y1 0) * (2 * polyEval Y1 0)))) -
        polyEval Y1 0 * ((2 * polyEval Y1 0) * ((2 * polyEval Y1 0) * (2 * polyEval Y1 0)))) *
        (inv2y0 * inv2y0 * inv2y0) =
      ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) * inv2y0) *
        (polyEval X1 0 * (((2 * polyEval Y1 0) * inv2y0) * ((2 * polyEval Y1 0) * inv2y0)) -
          (((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) * inv2y0) *
            ((3 * (polyEval X1 0 * polyEval X1 0) + polyEval a 0) * inv2y0) -
            2 * polyEval X1 0 * (((2 * polyEval Y1 0) * inv2y0) * ((2 * polyEval Y1 0) * inv2y0)))) -
        polyEval Y1 0 *
          (((2 * polyEval Y1 0) * inv2y0) *
           ((2 * polyEval Y1 0) * inv2y0) *
           ((2 * polyEval Y1 0) * inv2y0)) := by
    clear hinv hx; grind
  rw [hinv] at hx hy
  constructor <;> grind

/-- Abstract additive group homomorphism packaging `t = 0` specialization `ev0 : MW(E_t) -> E(F_p)`. -/
structure SpecHom (G H : Type u) [AddCommGroup G] [AddCommGroup H] where
  toFun : G → H
  map_zero : toFun 0 = 0
  map_add : ∀ x y : G, toFun (x + y) = toFun x + toFun y
  map_neg : ∀ x : G, toFun (-x) = -toFun x

/-- Scalar multiplication `n • g` by `n : Nat` in an `AddCommGroup`. -/
def nsmulRec {G : Type u} [AddCommGroup G] : Nat → G → G
  | 0, _ => 0
  | n + 1, g => g + nsmulRec n g

/-- Integer scalar multiplication `c • g` by `c : Int` in an `AddCommGroup`. -/
def zsmulRec {G : Type u} [AddCommGroup G] (c : Int) (g : G) : G :=
  match c with
  | Int.ofNat n => nsmulRec n g
  | Int.negSucc n => -nsmulRec (n + 1) g

/-- Integer linear combination `sum_{i=1}^k c_i s_i` of a list of pairs `(c_i, s_i)`. -/
def zlinComb {G : Type u} [AddCommGroup G] : List (Int × G) → G
  | [] => 0
  | (c, s) :: rest => zsmulRec c s + zlinComb rest

theorem SpecHom.map_nsmul {G H : Type u} [AddCommGroup G] [AddCommGroup H]
    (φ : SpecHom G H) (n : Nat) (g : G) :
    φ.toFun (nsmulRec n g) = nsmulRec n (φ.toFun g) := by
  induction n with
  | zero => exact φ.map_zero
  | succ n ih =>
    simp only [nsmulRec, φ.map_add, ih]

theorem SpecHom.map_zsmul {G H : Type u} [AddCommGroup G] [AddCommGroup H]
    (φ : SpecHom G H) (c : Int) (g : G) :
    φ.toFun (zsmulRec c g) = zsmulRec c (φ.toFun g) := by
  cases c with
  | ofNat n =>
    simp only [zsmulRec, SpecHom.map_nsmul]
  | negSucc n =>
    simp only [zsmulRec, φ.map_neg, SpecHom.map_nsmul]

/-- `t = 0` specialization commutes with arbitrary `Z`-linear combinations `sum_{i=1}^k c_i s_i`. -/
theorem SpecHom.map_zlinComb {G H : Type u} [AddCommGroup G] [AddCommGroup H]
    (φ : SpecHom G H) (terms : List (Int × G)) :
    φ.toFun (zlinComb terms) = zlinComb (terms.map (fun (c, s) => (c, φ.toFun s))) := by
  induction terms with
  | nil =>
    simp only [zlinComb, List.map, φ.map_zero]
  | cons hd tl ih =>
    rcases hd with ⟨c, s⟩
    simp only [zlinComb, List.map, φ.map_add, SpecHom.map_zsmul, ih]

/-- Pillar (iii) Theorem: Any integer Mordell-Weil dependency `sum_{i=1}^k c_i s_i(t) = O` in
    the surface group specializes via `t = 0` to `sum_{i=1}^k c_i P_i = O` on the target curve! -/
theorem mwl_relation_specializes_to_t0 {G H : Type u} [AddCommGroup G] [AddCommGroup H]
    (φ : SpecHom G H) (terms : List (Int × G))
    (hrel : zlinComb terms = 0) :
    zlinComb (terms.map (fun (c, s) => (c, φ.toFun s))) = 0 := by
  rw [← SpecHom.map_zlinComb φ terms, hrel, φ.map_zero]

/-- Smooth `12-I_1` Shioda `E_8` `9 x 9` Gram matrix for `(E_1..E_8, L_{12})`. -/
def smoothE8Gram9 : List (List Int) :=
  [ [2, 1, 1, 1, 1, 1, 1, 1, 0],
    [1, 2, 1, 1, 1, 1, 1, 1, 0],
    [1, 1, 2, 1, 1, 1, 1, 1, 1],
    [1, 1, 1, 2, 1, 1, 1, 1, 1],
    [1, 1, 1, 1, 2, 1, 1, 1, 1],
    [1, 1, 1, 1, 1, 2, 1, 1, 1],
    [1, 1, 1, 1, 1, 1, 2, 1, 1],
    [1, 1, 1, 1, 1, 1, 1, 2, 1],
    [0, 0, 1, 1, 1, 1, 1, 1, 2] ]

/-- Canonical integer `E_8` dependency `c = [2, 2, -1, -1, -1, -1, -1, -1, 3]`. -/
def smoothE8Kernel9 : List Int :=
  [2, 2, -1, -1, -1, -1, -1, -1, 3]

def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotInt as bs

def matVecInt (M : List (List Int)) (v : List Int) : List Int :=
  M.map (fun row => dotInt row v)

/-- The `9 x 9` Shioda `E_8` Gram matrix annihilates `[2, 2, -1, -1, -1, -1, -1, -1, 3]` identically. -/
theorem smoothE8Gram9_kernel_exact :
    matVecInt smoothE8Gram9 smoothE8Kernel9 = [0, 0, 0, 0, 0, 0, 0, 0, 0] := by
  decide

/-- JKSSS Compatibility Identity on `E(F_p)` (in any commutative ring / `Z/nZ` discrete-log module `R`):
    whenever `9 * Q9 = -(P1 + ... + P8)` and `P9 = -P1 - P2 - 3 * Q9`, the bounded-height relation
    `2 * P1 + 2 * P2 - P3 - P4 - P5 - P6 - P7 - P8 + 3 * P9 = 0` MUST already hold! -/
theorem jksss_line_root_relation_holds {R : Type u} [CommRing R]
    (P1 P2 P3 P4 P5 P6 P7 P8 P9 Q9 : R)
    (hQ9 : 9 * Q9 = -(P1 + P2 + P3 + P4 + P5 + P6 + P7 + P8))
    (hP9 : P9 = -P1 - P2 - 3 * Q9) :
    2 * P1 + 2 * P2 - P3 - P4 - P5 - P6 - P7 - P8 + 3 * P9 = 0 := by
  rw [hP9]
  have h3 : 3 * (-P1 - P2 - 3 * Q9) = -3 * P1 - 3 * P2 - 9 * Q9 := by clear hQ9 hP9; grind
  rw [h3, hQ9]
  grind

#print axioms full_6k_iff_reduced_3k
#print axioms iso_solves_all_3k_for_any_k
#print axioms isoSurface_j_invariant_const
#print axioms mobius_gauge_preserves_raw_6eq
#print axioms isotrivial_jacobian_collapses_to_4_coords
#print axioms section_chord_add_commutes_t0
#print axioms section_tangent_double_commutes_t0
#print axioms mwl_relation_specializes_to_t0
#print axioms smoothE8Gram9_kernel_exact
#print axioms jksss_line_root_relation_holds

end XedniE8ShiodaSurface
