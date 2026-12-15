import Init

open Lean.Grind
namespace CM19

section Coordinates
variable {R : Type} [CommRing R] [IsCharP R 7]

def F (x : R) := x^3 + x^2 + 3*x + 1
def G (x : R) := 6*x^3 + x^2 + 4*x + 1
def N (x : R) := 6*x^3 + 5
def V (x : R) := 2*x^3 + x^2 + 6*x + 1

theorem sextic (x : R) : F x * G x = 6*x^6 + 2*x^4 + 1 := by
  unfold F G
  grind

theorem target (x : R) :
    N x ^ 3 + 2*N x * F x ^ 2 + 6*F x ^ 3 = G x * V x ^ 2 := by
  unfold N F G V
  grind

theorem differentialNumerator (x : R) :
    18*x^2 * F x - N x * (3*x^2 + 2*x + 3) = (3*x - 1) * V x := by
  unfold N F V
  grind

theorem doubleFibre (x : R) : N x - 4*F x = 2*(x-5)^2*(x-6) := by
  unfold N F
  grind
end Coordinates

#print axioms sextic
#print axioms target
#print axioms differentialNumerator
#print axioms doubleFibre
end CM19
