import CM19.Lift
open Lean.Grind
namespace CM19
variable {R : Type} [CommRing R]

theorem traceFour (x:R) (h : x^2+3*x+7=0) :
    1+x+x^2+x^3 = 15 := by grind

-- Specialize to the commutative algebra acting on quartic points.
theorem quarticExponent (x:R) (h : x^2+3*x+7=0) (fixed : x^4=1) :
    (165:R) = 0 := by
  have pair := fourthFactor x h
  calc
    (165:R) = 3*(5*(x-1)*(-4-x)) := by rw [pair.2]; grind
    _ = (x^4-1)*(-4-x) := by rw [pair.1]; grind
    _ = 0 := by rw [fixed]; grind

theorem quarticProjectors (x:R) (h : x^2+3*x+7=0) (fixed : x^4=1) :
    let p := 3*(1+x+x^2+x^3)
    p*p = p ∧ (1-p)*(1-p) = 1-p ∧ p*(1-p) = 0 ∧
      11*p = 0 ∧ 15*(1-p) = 0 ∧ x*p = p := by
  have annihilator := quarticExponent x h fixed
  have eq := (fourthFactor x h).1
  rw [traceFour x h]
  dsimp
  grind

#print axioms traceFour
#print axioms quarticExponent
#print axioms quarticProjectors

-- An obstruction that does not require the candidate map to commute with Frobenius.
def repeatAdd {A : Type} (zero:A) (add:A → A → A) (p:A) : Nat → A
  | 0 => zero
  | n+1 => add (repeatAdd zero add p n) p

theorem mapRepeat {A B:Type} (za:A) (zb:B) (aa:A → A → A) (ab:B → B → B)
    (f:A → B) (hz:f za = zb) (ha:∀ p q, f (aa p q) = ab (f p) (f q))
    (p:A) (n:Nat) :
    f (repeatAdd za aa p n) = repeatAdd zb ab (f p) n := by
  induction n with
  | zero => exact hz
  | succ n ih => rw [repeatAdd,ha,ih,repeatAdd]

theorem divisionObstruction {A B:Type} (za:A) (zb:B) (aa:A → A → A) (ab:B → B → B)
    (inc:B → A) (p:A) (q:B) (n:Nat) (nonzero:q ≠ zb)
    (division:repeatAdd za aa p n = inc q)
    (killed:∀ y, repeatAdd zb ab y n = zb)
    (f:A → B) (hz:f za = zb) (ha:∀ u v, f (aa u v) = ab (f u) (f v)) :
    f (inc q) ≠ q := by
  rw [← division, mapRepeat za zb aa ab f hz ha, killed]
  exact Ne.symm nonzero

theorem scaledTraceIdentity (e k t x:R) (bezout:k*e = 1+11*t) (torsion:11*x=0) :
    k*(e*x) = x := by
  rw [← Semiring.mul_assoc,bezout]
  grind

#print axioms mapRepeat
#print axioms divisionObstruction
#print axioms scaledTraceIdentity

-- A unit correction after extracting eleven from the geometric sum.
def correctionEleven (t:R) :=
  5*t + 15*t^2 + 30*t^3 + 42*t^4 + 42*t^5 + 30*t^6 +
    15*t^7 + 5*t^8 + t^9

theorem liftEleven (s:R) :
    (1+11*s)^11 - 1 =
    11*(11*s)*(1 + correctionEleven (11*s) + (11*s)^9*s) := by
  unfold correctionEleven
  grind

theorem correctionResidue (s:R) (h:(11:R)=0) :
    1 + correctionEleven (11*s) + (11*s)^9*s = 1 := by
  rw [h]
  unfold correctionEleven
  grind

#print axioms liftEleven
#print axioms correctionResidue

def trace11 (x:R) := 1+x+x^2+x^3+x^4+x^5+x^6+x^7+x^8+x^9+x^10

theorem shortTrace (x:R) :
    let two := 1+x
    let four := two+x^2*two
    let five := 1+x*four
    let ten := five+x^5*five
    1+x*ten = trace11 x := by
  unfold trace11
  dsimp
  grind

theorem quotientTrace (x:R) (h:x^2+3*x+7=0) :
    (x-1)*(4535+388*x) = trace11 x := by
  unfold trace11
  grind

theorem quotientNorm (x:R) (h:x^2+3*x+7=0) :
    (4535+388*x)*(4535+388*(-3-x)) = 16341293 := by grind

theorem quotientOnFixed (x p:R) (fixed:x*p=p) (torsion:11*p=0) :
    2*((4535+388*x)*p)=p := by grind

theorem quotientAdmit (x p:R) (h:x^2+3*x+7=0) :
    x*((4535+388*x)*p)=(4535+388*x)*p ↔ trace11 x*p=0 := by
  rw [← quotientTrace x h]
  have cancel (y:R) : x*y=y ↔ (x-1)*y=0 := by clear h; constructor <;> intro h1 <;> grind
  rw [Semiring.mul_assoc (x-1) (4535+388*x) p]
  exact cancel _

#print axioms shortTrace
#print axioms quotientTrace
#print axioms quotientNorm
#print axioms quotientOnFixed
#print axioms quotientAdmit

-- The last term of the binomial sum has coefficient one.
def nextQuotient (x t:R) :=
  let z := (x-1)*t
  0-4-x + t*(55+165*z+330*z^2+462*z^3+462*z^4+330*z^5+
    165*z^6+55*z^7+11*z^8+z^9)

theorem sumExpansion (z:R) :
    trace11 (1+z) = 11+z*(55+165*z+330*z^2+462*z^3+462*z^4+
      330*z^5+165*z^6+55*z^7+11*z^8+z^9) := by
  unfold trace11
  grind

theorem quotientFactor (x t:R) (h:x^2+3*x+7=0) :
    trace11 (1+(x-1)*t) = (x-1)*nextQuotient x t := by
  rw [sumExpansion]
  have dist (a:R) : 11+(x-1)*t*a = (x-1)*(0-4-x+t*a) := by grind
  exact dist _

theorem quotientResidue (t:R) (h:(11:R)=0) :
    nextQuotient 1 t = 6 := by
  unfold nextQuotient
  dsimp
  grind

theorem quotientLift (x y t a q:R) (h:x^2+3*x+7=0)
    (cong:y=1+(x-1)*t) (factor:y-1=a*q) :
    y^11-1 = (a*(x-1))*(q*nextQuotient x t) := by
  have telescoping : y^11-1=(y-1)*trace11 y := by unfold trace11; grind
  have step : trace11 y = (x-1)*nextQuotient x t := by
    rw [cong,quotientFactor x t h]
  rw [telescoping,factor,step]
  clear h cong factor step telescoping
  grind

#print axioms sumExpansion
#print axioms quotientFactor
#print axioms quotientResidue
#print axioms quotientLift

def cmDegree (a b:Int) := a*a-3*a*b+7*b*b

theorem degreeSquare (a b:Int) :
    4*cmDegree a b=(2*a-3*b)*(2*a-3*b)+19*(b*b) := by
  unfold cmDegree
  grind

theorem degreeNormalizeTwo (a b:Int) (h:(a+b)%11=2) : 4 ≤ cmDegree a b := by
  by_cases hb : b=0
  · subst b
    simp only [cmDegree,Int.mul_zero,Int.sub_zero,Int.add_zero] at *
    have ha : a≤ -2 ∨ 2≤a := by omega
    rcases ha with ha | ha
    · have hs := Int.mul_self_le_mul_self (a:=2) (b:= -a) (by decide) (by omega)
      simpa [Int.neg_mul,Int.mul_neg] using hs
    · exact Int.mul_self_le_mul_self (a:=2) (by decide) ha
  · have bound : 1 ≤ b*b := by
      by_cases pos : 1 ≤ b
      · exact Int.mul_self_le_mul_self (a:=1) (by decide) pos
      · have hs := Int.mul_self_le_mul_self (a:=1) (b:= -b) (by decide) (by omega)
        simpa [Int.neg_mul,Int.mul_neg] using hs
    have sq : 0 ≤ (2*a-3*b)*(2*a-3*b) := by
      by_cases pos : 0 ≤ 2*a-3*b
      · exact Int.mul_nonneg pos pos
      · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    have eq := degreeSquare a b
    omega

#print axioms degreeSquare
#print axioms degreeNormalizeTwo

theorem productLiftDet (r s t:R) :
    r*(s*(2-r*s)*t)-(r*s-1)*((1-r*s)*t)=t := by grind

theorem productLiftResidue (r s t:R) (inv:r*s=1) (res:t=r*r) :
    r*s-1=0 ∧ (1-r*s)*t=0 ∧ s*(2-r*s)*t=r := by grind

theorem productLiftAction (r s t p q:R) (inv:r*s=1) (res:t=r*r) :
    r*(s*p)+(r*s-1)*(s*q)=p ∧
    (1-r*s)*t*(s*p)+s*(2-r*s)*t*(s*q)=q := by
  obtain ⟨h1,h2,h3⟩ := productLiftResidue r s t inv res
  rw [h1,h2,h3]
  grind

#print axioms productLiftDet
#print axioms productLiftResidue
#print axioms productLiftAction
end CM19
