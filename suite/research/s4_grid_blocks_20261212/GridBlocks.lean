module

public import Mathlib.Data.Matrix.Mul
public import Mathlib.Tactic.Abel

/-! Block residual, generator compression, and descending coefficient update.
All dimensions are finite, including possibly empty index sets. -/
@[expose] public section
namespace GridBlocks

variable {K b t k n : Type} [Ring K] [Fintype t] [Fintype k]

theorem schur [Fintype b] (e x : Matrix b n K) (u v : Matrix t n K)
    (d : Matrix b b K) (a : Matrix t t K) (l : Matrix b t K)
    (g : Matrix b k K) (f : Matrix t k K) (h : Matrix k n K)
    (hb : e - d*x = g*h) (ht : u - a*v = f*h) :
    e - l*u - d*(x - l*v) =
      (g - l*f)*h + (d*l - l*a)*v := by
  rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.sub_mul,
      Matrix.mul_assoc l f, ← hb, ← ht, Matrix.mul_sub,
      Matrix.mul_assoc d l, Matrix.mul_assoc l a]
  abel

/-- Select generator slots with i, insert columns with j, and let p
be an inverse of the selected minor of y. -/
theorem reuse [DecidableEq t] (w : Matrix b k K) (y : Matrix k t K)
    (h : Matrix k n K) (i : Matrix t k K) (j : Matrix k t K)
    (p : Matrix t t K) (r : Matrix b t K) (v : Matrix t n K)
    (hw : w*y = 0) (hs : i*j = 1) (hp : i*y*p = 1) :
    (w + (r-w*j)*i) * (h-y*(p*(i*h)) + j*v) = w*h + r*v := by
  have hz : i*(h-y*(p*(i*h))) = 0 := by
    rw [Matrix.mul_sub, ← Matrix.mul_assoc i y, ← Matrix.mul_assoc (i*y) p,
        hp, Matrix.one_mul, sub_self]
  have he : (w+(r-w*j)*i)*j = r := by
    rw [Matrix.add_mul, Matrix.mul_assoc, hs, Matrix.mul_one]
    abel
  rw [Matrix.mul_add, ← Matrix.mul_assoc _ j, he,
      Matrix.add_mul, Matrix.mul_assoc _ i, hz, Matrix.mul_zero, add_zero,
      Matrix.mul_sub, ← Matrix.mul_assoc w y, hw, Matrix.zero_mul, sub_zero]

/-- Already accumulated upper-degree contributions remain fixed while
the pivot coefficients at the current degree are filled in. -/
theorem backward (u : Matrix b k K) (c : Matrix k t K) (x : Matrix k n K)
    (z : Matrix t n K) (higher : Matrix b n K)
    (solve : (u*c)*z = -(u*x + higher)) :
    u*(x+c*z) + higher = 0 := by
  rw [Matrix.mul_add, ← Matrix.mul_assoc, solve]
  abel

#print axioms schur
#print axioms reuse
#print axioms backward
end GridBlocks
