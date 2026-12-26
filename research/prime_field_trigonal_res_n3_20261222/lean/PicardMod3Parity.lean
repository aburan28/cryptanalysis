/-
  PicardMod3Parity.lean
  Zero-dependency core Lean 4 proof of the mod-3 point-count congruence
  for smooth Picard (cyclic C_3 trigonal genus-3) curves y^3 = f(x) over F_q
  with 3 | (q - 1), and its implication for the L-polynomial coefficient a_1.
-/

namespace PicardMod3Parity

/-- Fiber size of the cyclic C_3 cover y^3 = v over F_q (3 | q - 1):
    `root` gives 1 point (y = 0), `cubicResidue` gives 3 points, `nonResidue` gives 0 points. -/
inductive CubicFiber where
  | root
  | cubicResidue
  | nonResidue
  deriving DecidableEq, Repr

/-- Number of F_q-rational points in the fiber above x. -/
def fiberSize : CubicFiber → Nat
  | .root => 1
  | .cubicResidue => 3
  | .nonResidue => 0

/-- Indicator of whether x is a root of f (fiber size 1). -/
def isRoot : CubicFiber → Nat
  | .root => 1
  | .cubicResidue => 0
  | .nonResidue => 0

/-- Every fiber has size congruent modulo 3 to its root indicator. -/
theorem fiberSize_mod3 (c : CubicFiber) : fiberSize c % 3 = isRoot c % 3 := by
  cases c <;> decide

/-- Total affine point count of y^3 = f(x) over a finite list of x-values. -/
def affineCount (fibers : List CubicFiber) : Nat :=
  match fibers with
  | [] => 0
  | c :: cs => fiberSize c + affineCount cs

/-- Total number of F_q-rational roots of f over a finite list of x-values. -/
def rootCount (fibers : List CubicFiber) : Nat :=
  match fibers with
  | [] => 0
  | c :: cs => isRoot c + rootCount cs

/-- Projective point count including the unique totally ramified point at infinity. -/
def picardCount (fibers : List CubicFiber) : Nat :=
  1 + affineCount fibers

/-- The affine point count satisfies `#C_aff(F_q) ≡ #roots(f) (mod 3)`. -/
theorem affineCount_mod3 (fibers : List CubicFiber) :
    affineCount fibers % 3 = rootCount fibers % 3 := by
  induction fibers with
  | nil => rfl
  | cons c cs ih =>
    simp only [affineCount, rootCount]
    have hc := fiberSize_mod3 c
    omega

/-- The projective Picard point count satisfies `#C(F_q) ≡ 1 + #roots(f) (mod 3)`. -/
theorem picardCount_mod3 (fibers : List CubicFiber) :
    picardCount fibers % 3 = (1 + rootCount fibers) % 3 := by
  simp only [picardCount]
  have h := affineCount_mod3 fibers
  omega

/-- The Frobenius L-polynomial coefficient `a_1 = #C(F_q) - (q + 1)` as an integer. -/
def a1Coeff (fibers : List CubicFiber) (q : Nat) : Int :=
  (picardCount fibers : Int) - ((q + 1 : Nat) : Int)

/-- Main congruence for `a_1`:
    `a_1 = #C(F_q) - (q + 1) ≡ #roots(f) - q (mod 3)`. -/
theorem a1_mod3_general (fibers : List CubicFiber) (q : Nat) :
    a1Coeff fibers q % 3 = ((rootCount fibers : Int) - (q : Int)) % 3 := by
  unfold a1Coeff
  have h := picardCount_mod3 fibers
  omega

/-- For `q ≡ 1 (mod 3)` (the cyclic C_3 Picard regime `3 | q - 1`),
    `a_1 ≡ #roots(f) - 1 (mod 3)`. -/
theorem a1_mod3_of_q_eq_1_mod_3 (fibers : List CubicFiber) (q : Nat) (hq : q % 3 = 1) :
    a1Coeff fibers q % 3 = ((rootCount fibers : Int) - 1) % 3 := by
  have h := a1_mod3_general fibers q
  omega

/-- Corollary: on the `(a_1, a_2) = (0, 0)` slice over `F_q` with `q ≡ 1 (mod 3)`,
    `#roots(f) ≡ 1 (mod 3)`. -/
theorem rootCount_mod3_of_a1_zero (fibers : List CubicFiber) (q : Nat)
    (hq : q % 3 = 1) (ha1 : a1Coeff fibers q = 0) :
    rootCount fibers % 3 = 1 := by
  have h := a1_mod3_of_q_eq_1_mod_3 fibers q hq
  rw [ha1] at h
  omega

#print axioms fiberSize_mod3
#print axioms affineCount_mod3
#print axioms picardCount_mod3
#print axioms a1_mod3_general
#print axioms a1_mod3_of_q_eq_1_mod_3
#print axioms rootCount_mod3_of_a1_zero

end PicardMod3Parity
