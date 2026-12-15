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
end CM19
