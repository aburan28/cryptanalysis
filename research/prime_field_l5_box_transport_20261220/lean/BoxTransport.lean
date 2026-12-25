/-
Core Lean 4 formalization for Experiment L5 (Box Transport by Translation).
Zero external dependencies (`leanprover/lean4:v4.34.1`, standard axioms only).

Proves over any commutative ring `R` (`Lean.Grind.CommRing R`):
1. The short-Weierstrass chord addition abscissa identity:
   `x(P + S) * (x_P - x_S)^2 = (y_P - y_S)^2 - (x_P + x_S) * (x_P - x_S)^2`
   (both in denominator-cleared form and from explicit inverse `dx_inv * (x_P - x_S) = 1`).
2. The sign-flip sum relation eliminating `y_P` (and `y_S`):
   `(x(P + S) + x((-P) + S)) * (x_P - x_S)^2 = 2 * ((x_P + x_S) * (x_P * x_S + a) + 2 * b)`
   as a rational function of `x_P` alone for fixed `S` on `y^2 = x^3 + a x + b`.
3. The sign-flip product relation (Kummer-line biquadratic):
   `x(P + S) * x((-P) + S) * (x_P - x_S)^2 = (x_P * x_S - a)^2 - 4 * b * (x_P + x_S)`.
-/

open Lean.Grind

namespace BoxTransport

variable {R : Type} [CommRing R]

/-- Short-Weierstrass curve predicate `y^2 = x^3 + a * x + b`. -/
def OnWeierstrass (a b x y : R) : Prop :=
  y * y = x * x * x + a * x + b

/-- Chord-slope abscissa `x(P + S) = ((y_P - y_S) * dx_inv)^2 - x_P - x_S`,
    where `dx_inv` is the multiplicative inverse of `x_P - x_S`. -/
def addAbscissa (xP yP xS yS dxInv : R) : R :=
  let lam := (yP - yS) * dxInv
  lam * lam - xP - xS

/-- 1. Short-Weierstrass addition abscissa formula (denominator-cleared):
    given `dxInv * (xP - xS) = 1`, we have
    `x(P + S) * (xP - xS)^2 = (yP - yS)^2 - (xP + xS) * (xP - xS)^2`. -/
theorem addAbscissa_mul_sq (xP yP xS yS dxInv : R)
    (hinv : dxInv * (xP - xS) = 1) :
    addAbscissa xP yP xS yS dxInv * ((xP - xS) * (xP - xS)) =
      (yP - yS) * (yP - yS) - (xP + xS) * ((xP - xS) * (xP - xS)) := by
  unfold addAbscissa
  grind

/-- 2. Sign-flip sum relation eliminating `y_P` and `y_S`:
    for `P = (xP, yP)`, `-P = (xP, -yP)`, and `S = (xS, yS)` on `y^2 = x^3 + a*x + b`
    with `dxInv * (xP - xS) = 1`,
    `(x(P + S) + x((-P) + S)) * (xP - xS)^2 = 2 * ((xP + xS) * (xP * xS + a) + 2 * b)`. -/
theorem signFlip_sum_rational (a b xP yP xS yS dxInv : R)
    (hP : OnWeierstrass a b xP yP)
    (hS : OnWeierstrass a b xS yS)
    (hinv : dxInv * (xP - xS) = 1) :
    (addAbscissa xP yP xS yS dxInv + addAbscissa xP (-yP) xS yS dxInv) *
      ((xP - xS) * (xP - xS)) =
      2 * ((xP + xS) * (xP * xS + a) + 2 * b) := by
  unfold OnWeierstrass at hP hS
  unfold addAbscissa
  grind

/-- 3. Sign-flip product relation (Kummer-line biquadratic):
    `x(P + S) * x((-P) + S) * (xP - xS)^2 = (xP * xS - a)^2 - 4 * b * (xP + xS)`. -/
theorem signFlip_prod_rational (a b xP yP xS yS dxInv : R)
    (hP : OnWeierstrass a b xP yP)
    (hS : OnWeierstrass a b xS yS)
    (hinv : dxInv * (xP - xS) = 1) :
    addAbscissa xP yP xS yS dxInv * addAbscissa xP (-yP) xS yS dxInv *
      ((xP - xS) * (xP - xS)) =
      (xP * xS - a) * (xP * xS - a) - 4 * b * (xP + xS) := by
  unfold OnWeierstrass at hP hS
  unfold addAbscissa
  grind

end BoxTransport

#print axioms BoxTransport.addAbscissa_mul_sq
#print axioms BoxTransport.signFlip_sum_rational
#print axioms BoxTransport.signFlip_prod_rational
