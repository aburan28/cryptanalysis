/-
  Core Lean 4 formal verification of Kuhn's explicit non-Galois degree-3
  genus-2 cover `pi: C_{w,s} -> E_{w,s}` (zero external dependencies).

  Curves (over any commutative ring, proved universally over `Int` and
  projected modulo any modulus `p`):
    E_{w,s}: V^2 = (U - s) * (U^2 + (2*w + 4)*U + w*(4*w^2 - 11*w + 16))
    C_{w,s}: y^2 = w * (w*x^2 + (4 - 2*w)*x + w) * (w*x^3 - s*x^2 + w*(4 - w)*x + w^2)

  Degree-3 rational morphism `pi(x, y) = (U(x), V(x, y))` for `x != 0`:
    U(x)    = w * (x^3 + (4 - w)*x + w) / x^2
    V(x, y) = y * (x^2 + 2*x + w) / x^3
-/

namespace Deg3Cover

/-- Numerator of `U(x) / w`: `N(w, x) = x^3 + (4 - w)*x + w`. -/
def uNum (w x : Int) : Int :=
  x ^ 3 + (4 - w) * x + w

/-- Squared factor in the pullback of the quadratic part of `E_{w,s}`: `q(w, x) = x^2 + 2*x + w`. -/
def qFactor (w x : Int) : Int :=
  x ^ 2 + 2 * x + w

/-- Remaining quadratic factor of `C_{w,s}`: `h(w, x) = w*x^2 + (4 - 2*w)*x + w`. -/
def hFactor (w x : Int) : Int :=
  w * x ^ 2 + (4 - 2 * w) * x + w

/-- Cubic factor of `C_{w,s}` coming from `U(x) - s`: `c(w, s, x) = w*x^3 - s*x^2 + w*(4-w)*x + w^2`. -/
def cFactor (w s x : Int) : Int :=
  w * x ^ 3 - s * x ^ 2 + w * (4 - w) * x + w ^ 2

/-- Right-hand side of the genus-2 curve `C_{w,s}: y^2 = f5(w, s, x)`. -/
def curveC_rhs (w s x : Int) : Int :=
  w * hFactor w x * cFactor w s x

/-- Right-hand side of the elliptic curve `E_{w,s}: V^2 = g(w, s, U)`. -/
def curveE_rhs (w s U : Int) : Int :=
  (U - s) * (U ^ 2 + (2 * w + 4) * U + w * (4 * w ^ 2 - 11 * w + 16))

/-- Key quadratic factorization identity (cleared denominator `x^4`):
    `w^2*N^2 + (2*w+4)*w*x^2*N + w*(4*w^2 - 11*w + 16)*x^4 = w * (x^2 + 2*x + w)^2 * (w*x^2 + (4-2*w)*x + w)`. -/
theorem quad_pullback_factorization (w x : Int) :
    w ^ 2 * (uNum w x) ^ 2
      + (2 * w + 4) * w * x ^ 2 * uNum w x
      + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4
    = w * (qFactor w x) ^ 2 * hFactor w x := by
  unfold uNum qFactor hFactor
  grind

/-- Linear factor identity: `w * N(w, x) - s * x^2 = cFactor(w, s, x)`. -/
theorem linear_pullback_factorization (w s x : Int) :
    w * uNum w x - s * x ^ 2 = cFactor w s x := by
  unfold uNum cFactor
  grind

/-- Cleared-denominator universal morphism identity:
    if `(x, y)` lies on `C_{w,s}`, then `(U(x), V(x,y))` satisfies the cleared-denominator
    equation of `E_{w,s}` identically over `Int` (hence over every commutative ring). -/
theorem kuhn_deg3_morphism_cleared (w s x y : Int)
    (hC : y ^ 2 = curveC_rhs w s x) :
    (y * qFactor w x) ^ 2
      = (w * uNum w x - s * x ^ 2)
        * (w ^ 2 * (uNum w x) ^ 2
            + (2 * w + 4) * w * x ^ 2 * uNum w x
            + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) := by
  rw [quad_pullback_factorization, linear_pullback_factorization]
  have h1 : (y * qFactor w x) ^ 2 = y ^ 2 * (qFactor w x) ^ 2 := by grind
  rw [h1, hC]
  unfold curveC_rhs
  grind

/-- Helper: if `a % p = 0` then `(a * b) % p = 0`. -/
private theorem mul_mod_zero (p a b : Int) (ha : a % p = 0) : (a * b) % p = 0 := by
  rw [Int.mul_emod, ha]
  simp

/-- Helper: if `(a - b) % p = 0` then `a % p = b % p`. -/
private theorem mod_eq_of_sub_mod_zero (p a b : Int) (h : (a - b) % p = 0) : a % p = b % p := by
  have h1 : a = (a - b) + b := by grind
  rw [h1, Int.add_emod, h]
  simp

/-- Exact modular-field corollary: for any modulus `p` and any `x` with modular inverse `x_inv`
    (`x * x_inv ≡ 1 [mod p]`), if `(x, y)` lies on `C_{w,s}` mod `p`, then
    `U = w * uNum(w, x) * x_inv^2` and `V = y * qFactor(w, x) * x_inv^3`
    lie on `E_{w,s}` mod `p`. -/
theorem kuhn_deg3_morphism_mod (p : Int) (w s x y x_inv : Int)
    (hC : (y ^ 2 - curveC_rhs w s x) % p = 0)
    (hInv : (x * x_inv - 1) % p = 0) :
    let U := w * uNum w x * x_inv ^ 2
    let V := y * qFactor w x * x_inv ^ 3
    (V ^ 2 - curveE_rhs w s U) % p = 0 := by
  intro U V
  -- First, t := x * x_inv satisfies t % p = 1 % p, hence t^2 % p = 1 % p and t^4 % p = 1 % p.
  have ht : (x * x_inv) % p = 1 % p := mod_eq_of_sub_mod_zero p (x * x_inv) 1 hInv
  have ht2 : (x ^ 2 * x_inv ^ 2) % p = 1 % p := by
    have heq : x ^ 2 * x_inv ^ 2 = (x * x_inv) * (x * x_inv) := by grind
    rw [heq, Int.mul_emod, ht, ← Int.mul_emod]
    simp
  have ht4 : (x ^ 4 * x_inv ^ 4) % p = 1 % p := by
    have heq : x ^ 4 * x_inv ^ 4 = (x ^ 2 * x_inv ^ 2) * (x ^ 2 * x_inv ^ 2) := by grind
    rw [heq, Int.mul_emod, ht2, ← Int.mul_emod]
    simp
  -- Compare each factor of curveE_rhs w s U with the cleared-denominator factor times x_inv^2 / x_inv^4.
  have hLin : ((w * uNum w x - s * x ^ 2) * x_inv ^ 2) % p = (U - s) % p := by
    have heq : (w * uNum w x - s * x ^ 2) * x_inv ^ 2 = U - s * (x ^ 2 * x_inv ^ 2) := by
      dsimp only [U]; grind
    rw [heq, Int.sub_emod, Int.mul_emod s, ht2, ← Int.mul_emod, Int.mul_one, ← Int.sub_emod]
  have hQuad :
      ((w ^ 2 * (uNum w x) ^ 2
          + (2 * w + 4) * w * x ^ 2 * uNum w x
          + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) * x_inv ^ 4) % p =
      (U ^ 2 + (2 * w + 4) * U + w * (4 * w ^ 2 - 11 * w + 16)) % p := by
    have heq :
        (w ^ 2 * (uNum w x) ^ 2
            + (2 * w + 4) * w * x ^ 2 * uNum w x
            + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) * x_inv ^ 4
        = U ^ 2 + (2 * w + 4) * U * (x ^ 2 * x_inv ^ 2)
            + w * (4 * w ^ 2 - 11 * w + 16) * (x ^ 4 * x_inv ^ 4) := by
      dsimp only [U]; grind
    rw [heq]
    have h1 : ((2 * w + 4) * U * (x ^ 2 * x_inv ^ 2)) % p = ((2 * w + 4) * U) % p := by
      rw [Int.mul_emod, ht2, ← Int.mul_emod, Int.mul_one]
    have h2 : (w * (4 * w ^ 2 - 11 * w + 16) * (x ^ 4 * x_inv ^ 4)) % p =
        (w * (4 * w ^ 2 - 11 * w + 16)) % p := by
      rw [Int.mul_emod, ht4, ← Int.mul_emod, Int.mul_one]
    rw [Int.add_emod, h2, Int.add_emod (U ^ 2), h1, ← Int.add_emod (U ^ 2), ← Int.add_emod]
  have hE : (curveE_rhs w s U) % p =
      (((w * uNum w x - s * x ^ 2)
          * (w ^ 2 * (uNum w x) ^ 2
              + (2 * w + 4) * w * x ^ 2 * uNum w x
              + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4)) * x_inv ^ 6) % p := by
    have heq :
        ((w * uNum w x - s * x ^ 2)
            * (w ^ 2 * (uNum w x) ^ 2
                + (2 * w + 4) * w * x ^ 2 * uNum w x
                + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4)) * x_inv ^ 6
        = ((w * uNum w x - s * x ^ 2) * x_inv ^ 2)
            * ((w ^ 2 * (uNum w x) ^ 2
                + (2 * w + 4) * w * x ^ 2 * uNum w x
                + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) * x_inv ^ 4) := by
      grind
    unfold curveE_rhs
    symm
    rw [heq, Int.mul_emod, hLin, hQuad, ← Int.mul_emod]
  have hId :
      (y * qFactor w x) ^ 2
        - (w * uNum w x - s * x ^ 2)
          * (w ^ 2 * (uNum w x) ^ 2
              + (2 * w + 4) * w * x ^ 2 * uNum w x
              + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4)
      = (y ^ 2 - curveC_rhs w s x) * (qFactor w x) ^ 2 := by
    rw [quad_pullback_factorization, linear_pullback_factorization]
    unfold curveC_rhs
    grind
  have hV : V ^ 2 = (y * qFactor w x) ^ 2 * x_inv ^ 6 := by
    dsimp only [V]; grind
  rw [Int.sub_emod, hE, hV, ← Int.sub_emod]
  have hFactor :
      (y * qFactor w x) ^ 2 * x_inv ^ 6
        - (w * uNum w x - s * x ^ 2)
            * (w ^ 2 * (uNum w x) ^ 2
                + (2 * w + 4) * w * x ^ 2 * uNum w x
                + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) * x_inv ^ 6
      = (y ^ 2 - curveC_rhs w s x) * ((qFactor w x) ^ 2 * x_inv ^ 6) := by
    have hSub :
        (y * qFactor w x) ^ 2 * x_inv ^ 6
          - (w * uNum w x - s * x ^ 2)
              * (w ^ 2 * (uNum w x) ^ 2
                  + (2 * w + 4) * w * x ^ 2 * uNum w x
                  + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4) * x_inv ^ 6
        = ((y * qFactor w x) ^ 2
            - (w * uNum w x - s * x ^ 2)
                * (w ^ 2 * (uNum w x) ^ 2
                    + (2 * w + 4) * w * x ^ 2 * uNum w x
                    + w * (4 * w ^ 2 - 11 * w + 16) * x ^ 4)) * x_inv ^ 6 := by
      grind
    rw [hSub, hId]
    grind
  rw [hFactor]
  exact mul_mod_zero p (y ^ 2 - curveC_rhs w s x) ((qFactor w x) ^ 2 * x_inv ^ 6) hC

/-- Ramification derivative identity: numerator of `d/dx (uNum(w,x) / x^2)` factors cleanly as
    `x * (x - 2) * (x^2 + 2*x + w)`, showing `x = 2` is the unique finite non-2-torsion
    critical abscissa (giving `deg(R_pi) = 2` on `C -> E`). -/
theorem ramification_derivative_identity (w x : Int) :
    (3 * x ^ 2 + (4 - w)) * x ^ 2 - uNum w x * (2 * x)
      = x * (x - 2) * qFactor w x := by
  unfold uNum qFactor
  grind

/-- Unramified fiber above `O_E` at `x = 0`: `f5(w, s, 0) = (w^2)^2` is always a square,
    giving the two rational points `(0, +-w^2)` alongside `inf_C`. -/
theorem fiber_above_infinity_x0 (w s : Int) :
    curveC_rhs w s 0 = (w ^ 2) ^ 2 := by
  unfold curveC_rhs hFactor cFactor
  grind

#print axioms quad_pullback_factorization
#print axioms kuhn_deg3_morphism_cleared
#print axioms kuhn_deg3_morphism_mod
#print axioms ramification_derivative_identity
#print axioms fiber_above_infinity_x0

end Deg3Cover
