/-
  ExtensionDescentSlope.lean
  Zero-dependency core Lean 4 (v4.34.1, no Mathlib) formalization for
  FQ2-FQ3-DESCENT-VS-RHO-20261222:
    1. Exact exponent comparison: F_{q^3} Diem O(r^{4/9}) vs F_{q^2}/rho O(r^{1/2}).
    2. 2-torsion kernel identity: x0^3 + a*x0 + b = 0 => (x0, 0) lies on E and -T = T.
    3. Denominator-cleared Velu 2-isogeny codomain identity:
       With u = x - x0, t = 3*x0^2 + a, A' = a - 5*t, B' = b - 7*x0*t,
       U = x + t/u, V = y*(1 - t/u^2), we have V^2 = U^3 + A'*U + B'
       whenever y^2 = x^3 + a*x + b and x0^3 + a*x0 + b = 0.
-/

namespace ExtensionDescentSlope

/-- Exact rational comparison structure (numerator / positive denominator). -/
structure PosRat where
  num : Nat
  den : Nat
  den_pos : 0 < den

def PosRat.lt (p q : PosRat) : Prop := p.num * q.den < q.num * p.den

/-- Asymptotic complexity exponent of F_{q^2} Weil descent and Pollard rho: 1/2. -/
def expFq2Rho : PosRat := ⟨1, 2, by decide⟩

/-- Asymptotic complexity exponent of balanced F_{q^3} Diem (2,2,2) descent: 4/9. -/
def expFq3Diem : PosRat := ⟨4, 9, by decide⟩

/-- Asymptotic complexity exponent of unbalanced F_{q^3} S_4 linear algebra: 2/3. -/
def expFq3La : PosRat := ⟨2, 3, by decide⟩

/-- Core exponent inequality: 4/9 < 1/2 (equivalently 8 < 9 over common denominator 18). -/
theorem fq3_diem_exponent_lt_fq2_rho : PosRat.lt expFq3Diem expFq2Rho := by
  unfold PosRat.lt expFq3Diem expFq2Rho
  decide

/-- Balanced F_{q^3} Diem (4/9) strictly improves over unbalanced F_{q^3} LA (2/3). -/
theorem fq3_diem_exponent_lt_fq3_la : PosRat.lt expFq3Diem expFq3La := by
  unfold PosRat.lt expFq3Diem expFq3La
  decide

/-- Strict gap: 1/2 - 4/9 = 1/18. -/
theorem exponent_gap_num_eq_one : 1 * 9 - 4 * 2 = 1 := by decide
theorem exponent_gap_den_eq_eighteen : 2 * 9 = 18 := by decide

/-- Short Weierstrass curve predicate over Int: y^2 = x^3 + a*x + b. -/
def OnCurve (a b x y : Int) : Prop :=
  y * y = x * x * x + a * x + b

/-- If x0 is a root of the 2-division polynomial x^3 + a*x + b = 0,
    then T = (x0, 0) lies on E and satisfies the 2-torsion condition -y = y. -/
theorem two_torsion_on_curve (a b x0 : Int) (hroot : x0 * x0 * x0 + a * x0 + b = 0) :
    OnCurve a b x0 0 ∧ (- (0 : Int) = 0) := by
  constructor
  · unfold OnCurve
    simp [hroot]
  · simp

/-- Velu 2-isogeny parameter t = 3*x0^2 + a. -/
def veluT (a x0 : Int) : Int := 3 * x0 * x0 + a

/-- Velu 2-isogeny codomain A' = a - 5*t. -/
def veluA (a x0 : Int) : Int := a - 5 * veluT a x0

/-- Velu 2-isogeny codomain B' = b - 7*x0*t. -/
def veluB (a b x0 : Int) : Int := b - 7 * x0 * veluT a x0

/-- Shifted curve identity: setting x = u + x0 with x0^3 + a*x0 + b = 0 gives
    x^3 + a*x + b = u^3 + 3*x0*u^2 + t*u where t = 3*x0^2 + a. -/
theorem shifted_weierstrass_eq (a b x0 u : Int)
    (hroot : x0 * x0 * x0 + a * x0 + b = 0) :
    (u + x0) * (u + x0) * (u + x0) + a * (u + x0) + b =
      u * u * u + 3 * x0 * u * u + veluT a x0 * u := by
  unfold veluT
  grind

/-- Denominator-cleared Velu 2-isogeny codomain identity (general form):
    For any u, c2, c4 over Int, with U_num = u^2 + c4 (U = U_num / u)
    and V_factor = u^2 - c4 (V = y * V_factor / u^2):
    u * (U_num^3 + c2*u*U_num^2 - 4*c4*u^2*U_num - 4*c2*c4*u^3)
    = (u^3 + c2*u^2 + c4*u) * (u^2 - c4)^2. -/
theorem velu_two_isogeny_shifted_identity (u c2 c4 : Int) :
    u * ((u * u + c4) * (u * u + c4) * (u * u + c4)
         + c2 * u * (u * u + c4) * (u * u + c4)
         - 4 * c4 * u * u * (u * u + c4)
         - 4 * c2 * c4 * u * u * u)
    = (u * u * u + c2 * u * u + c4 * u) * ((u * u - c4) * (u * u - c4)) := by
  grind

/-- Exact parameter match between shifted codomain and Weierstrass (A', B'):
    For x0^3 + a*x0 + b = 0, t = 3*x0^2 + a, A' = a - 5*t, B' = b - 7*x0*t:
    (X - x0)^3 + 3*x0*(X - x0)^2 - 4*t*(X - x0) - 12*x0*t = X^3 + A'*X + B'. -/
theorem velu_codomain_short_weierstrass (a b x0 X : Int)
    (hroot : x0 * x0 * x0 + a * x0 + b = 0) :
    (X - x0) * (X - x0) * (X - x0)
      + 3 * x0 * (X - x0) * (X - x0)
      - 4 * veluT a x0 * (X - x0)
      - 12 * x0 * veluT a x0
    = X * X * X + veluA a x0 * X + veluB a b x0 := by
  unfold veluA veluB veluT
  grind

/-- S_3(e1, e2; x3) homogeneous degree-2 separation lemma:
    The quadratic terms in (e1, e2) are exactly e1^2 * x3^2 + e1*e2*(-2*x3) + e2^2 * 1,
    leaving only linear and constant terms in (e1, e2). -/
def semaev3Sym (A B x3 e1 e2 : Int) : Int :=
  (e1 * e1 - 4 * e2) * x3 * x3
  - 2 * (e1 * e2 + A * e1 + 2 * B) * x3
  + (e2 - A) * (e2 - A)
  - 4 * B * e1

theorem semaev3_quadratic_separation (A B x3 e1 e2 : Int) :
    semaev3Sym A B x3 e1 e2
    = (e1 * e1) * (x3 * x3)
      + (e1 * e2) * (-2 * x3)
      + (e2 * e2) * 1
      + (e1 * (-2 * A * x3 - 4 * B)
         + e2 * (-4 * x3 * x3 - 2 * A)
         + (-4 * B * x3 + A * A)) := by
  unfold semaev3Sym
  grind

end ExtensionDescentSlope
