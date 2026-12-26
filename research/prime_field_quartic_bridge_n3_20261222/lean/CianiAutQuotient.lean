/-!
  CianiAutQuotient.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization for QUARTIC-ISOGENY-BRIDGE-N3-20261222.

  Proves:
  1. Ciani plane quartic equation
       F(X,Y,Z) = a0*X^4 + a1*Y^4 + a2*Z^4 + b0*Y^2*Z^2 + b1*X^2*Z^2 + b2*X^2*Y^2
     is invariant under the three coordinate involutions sigma_x, sigma_y, sigma_z.
  2. The set {id, sigma_x, sigma_y, sigma_z} forms a Klein four-group V_4 (involutions,
     commutative, and sigma_x * sigma_y = sigma_z projectively via negation).
  3. The degree-2 quotient map (X, Y, Z) -> (u, v) = (Y/Z, (2*a0*X^2 + b2*Y^2 + b1*Z^2)/Z^2)
     maps every point on the Ciani quartic (with Z = 1) onto the elliptic curve
       E_x : v^2 = (b2*u^2 + b1)^2 - 4*a0*(a1*u^4 + b0*u^2 + a2),
     and symmetrically for sigma_y -> E_y.
  4. The Ciani V_4 L-polynomial slice identity: if Jac(C) ~ E_1 x E_2 x E_3 has
     L(E_i) = 1 - t_i*T + q*T^2, then a_1 = 0 and a_2 = 0 imply
     t_1 + t_2 + t_3 = 0, t_1*t_2 + t_2*t_3 + t_3*t_1 = -3*q,
     t_1^2 + t_2^2 + t_3^2 = 6*q, and a_3 = -(t_1*t_2*t_3).
-/

namespace CianiAutQuotient

/-- Homogeneous Ciani plane quartic over `Int`. -/
def ciani (a0 a1 a2 b0 b1 b2 x y z : Int) : Int :=
  a0 * x ^ 4 + a1 * y ^ 4 + a2 * z ^ 4
    + b0 * y ^ 2 * z ^ 2 + b1 * x ^ 2 * z ^ 2 + b2 * x ^ 2 * y ^ 2

/-- Projective coordinate triples. -/
structure Pt3 where
  x : Int
  y : Int
  z : Int
deriving DecidableEq

/-- Coordinate involutions generating the Ciani V_4 subgroup. -/
def sigmaX (p : Pt3) : Pt3 := ⟨-p.x, p.y, p.z⟩
def sigmaY (p : Pt3) : Pt3 := ⟨p.x, -p.y, p.z⟩
def sigmaZ (p : Pt3) : Pt3 := ⟨p.x, p.y, -p.z⟩

/-- Projective equality (up to sign `±1` on affine representatives). -/
def projEq (p q : Pt3) : Prop :=
  p = q ∨ (p.x = -q.x ∧ p.y = -q.y ∧ p.z = -q.z)

/-- Helper: even powers kill negation. -/
private theorem neg_sq (x : Int) : (-x) ^ 2 = x ^ 2 := by
  simp [Int.pow_succ, Int.neg_mul_neg]

private theorem neg_pow4 (x : Int) : (-x) ^ 4 = x ^ 4 := by
  have h2 : (-x) ^ 2 = x ^ 2 := neg_sq x
  have h4a : (-x) ^ 4 = ((-x) ^ 2) * ((-x) ^ 2) := by
    simp [Int.pow_succ, Int.mul_assoc]
  have h4b : x ^ 4 = (x ^ 2) * (x ^ 2) := by
    simp [Int.pow_succ, Int.mul_assoc]
  rw [h4a, h4b, h2]

/-- Completing the square identity: if `a*w^2 + b*w + c = 0`, then `(2*a*w + b)^2 = b^2 - 4*a*c`. -/
private theorem complete_square (a b c w : Int)
    (h : a * w ^ 2 + b * w + c = 0) :
    (2 * a * w + b) ^ 2 = b ^ 2 - 4 * a * c := by
  have hsub : (2 * a * w + b) ^ 2 - (b ^ 2 - 4 * a * c) =
      4 * a * (a * w ^ 2 + b * w + c) := by
    grind
  rw [h, Int.mul_zero] at hsub
  omega

theorem ciani_invariant_sigmaX (a0 a1 a2 b0 b1 b2 : Int) (p : Pt3) :
    ciani a0 a1 a2 b0 b1 b2 (sigmaX p).x (sigmaX p).y (sigmaX p).z =
    ciani a0 a1 a2 b0 b1 b2 p.x p.y p.z := by
  simp [ciani, sigmaX, neg_sq, neg_pow4]

theorem ciani_invariant_sigmaY (a0 a1 a2 b0 b1 b2 : Int) (p : Pt3) :
    ciani a0 a1 a2 b0 b1 b2 (sigmaY p).x (sigmaY p).y (sigmaY p).z =
    ciani a0 a1 a2 b0 b1 b2 p.x p.y p.z := by
  simp [ciani, sigmaY, neg_sq, neg_pow4]

theorem ciani_invariant_sigmaZ (a0 a1 a2 b0 b1 b2 : Int) (p : Pt3) :
    ciani a0 a1 a2 b0 b1 b2 (sigmaZ p).x (sigmaZ p).y (sigmaZ p).z =
    ciani a0 a1 a2 b0 b1 b2 p.x p.y p.z := by
  simp [ciani, sigmaZ, neg_sq, neg_pow4]

theorem sigmaX_invol (p : Pt3) : sigmaX (sigmaX p) = p := by
  cases p; simp [sigmaX]

theorem sigmaY_invol (p : Pt3) : sigmaY (sigmaY p) = p := by
  cases p; simp [sigmaY]

theorem sigmaZ_invol (p : Pt3) : sigmaZ (sigmaZ p) = p := by
  cases p; simp [sigmaZ]

theorem sigmaX_sigmaY_comm (p : Pt3) :
    sigmaX (sigmaY p) = sigmaY (sigmaX p) := by
  cases p; simp [sigmaX, sigmaY]

/-- Projectively in P^2, sigmaX ∘ sigmaY = sigmaZ since (-x, -y, z) = -(x, y, -z). -/
theorem sigmaX_sigmaY_eq_sigmaZ_proj (p : Pt3) :
    projEq (sigmaX (sigmaY p)) (sigmaZ p) := by
  right
  cases p
  simp [sigmaX, sigmaY, sigmaZ]

/-- Degree-2 quotient map C -> E_x (in the affine chart Z = 1). -/
theorem ciani_quotient_Ex (a0 a1 a2 b0 b1 b2 x y : Int)
    (h : ciani a0 a1 a2 b0 b1 b2 x y 1 = 0) :
    (2 * a0 * x ^ 2 + (b2 * y ^ 2 + b1)) ^ 2 =
    (b2 * y ^ 2 + b1) ^ 2 - 4 * a0 * (a1 * y ^ 4 + b0 * y ^ 2 + a2) := by
  apply complete_square a0 (b2 * y ^ 2 + b1) (a1 * y ^ 4 + b0 * y ^ 2 + a2) (x ^ 2)
  have heq : a0 * (x ^ 2) ^ 2 + (b2 * y ^ 2 + b1) * x ^ 2 + (a1 * y ^ 4 + b0 * y ^ 2 + a2) =
      ciani a0 a1 a2 b0 b1 b2 x y 1 := by
    simp only [ciani]
    grind
  rw [heq, h]

/-- The quotient map factors through sigmaX: (x, y) and (-x, y) have the same image. -/
theorem ciani_quotient_Ex_invariant (a0 b1 b2 x y : Int) :
    2 * a0 * (-x) ^ 2 + (b2 * y ^ 2 + b1) = 2 * a0 * x ^ 2 + (b2 * y ^ 2 + b1) := by
  rw [neg_sq]

/-- Symmetric quotient map C -> E_y (in the affine chart Z = 1). -/
theorem ciani_quotient_Ey (a0 a1 a2 b0 b1 b2 x y : Int)
    (h : ciani a0 a1 a2 b0 b1 b2 x y 1 = 0) :
    (2 * a1 * y ^ 2 + (b2 * x ^ 2 + b0)) ^ 2 =
    (b2 * x ^ 2 + b0) ^ 2 - 4 * a1 * (a0 * x ^ 4 + b1 * x ^ 2 + a2) := by
  apply complete_square a1 (b2 * x ^ 2 + b0) (a0 * x ^ 4 + b1 * x ^ 2 + a2) (y ^ 2)
  have heq : a1 * (y ^ 2) ^ 2 + (b2 * x ^ 2 + b0) * y ^ 2 + (a0 * x ^ 4 + b1 * x ^ 2 + a2) =
      ciani a0 a1 a2 b0 b1 b2 x y 1 := by
    simp only [ciani]
    grind
  rw [heq, h]

/-- Ciani L-polynomial slice identity for L(C) = prod_{i=1}^3 (1 - t_i T + q T^2). -/
theorem ciani_lpoly_slice_identities (q t1 t2 t3 : Int)
    (ha1 : -(t1 + t2 + t3) = 0)
    (ha2 : t1 * t2 + t2 * t3 + t3 * t1 + 3 * q = 0) :
    t1 + t2 + t3 = 0 ∧
    t1 * t2 + t2 * t3 + t3 * t1 = -(3 * q) ∧
    t1 ^ 2 + t2 ^ 2 + t3 ^ 2 = 6 * q ∧
    (-(t1 * t2 * t3) - 2 * q * (t1 + t2 + t3)) = -(t1 * t2 * t3) := by
  have hs : t1 + t2 + t3 = 0 := by omega
  have hp : t1 * t2 + t2 * t3 + t3 * t1 = -(3 * q) := by omega
  refine ⟨hs, hp, ?_, ?_⟩
  · have hid : (t1 + t2 + t3) ^ 2 - 2 * (t1 * t2 + t2 * t3 + t3 * t1) =
        t1 ^ 2 + t2 ^ 2 + t3 ^ 2 := by
      grind
    rw [hs, hp] at hid
    omega
  · rw [hs]; simp

#print axioms CianiAutQuotient.ciani_invariant_sigmaX
#print axioms CianiAutQuotient.sigmaX_sigmaY_eq_sigmaZ_proj
#print axioms CianiAutQuotient.ciani_quotient_Ex
#print axioms CianiAutQuotient.ciani_quotient_Ey
#print axioms CianiAutQuotient.ciani_lpoly_slice_identities

end CianiAutQuotient
