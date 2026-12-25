/-
  OrbitCanonical.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  (i)   j = 0 curve preservation under order-3 `(beta * x, y)` and order-6
        `(beta * x, -y)` automorphisms when `beta^3 = 1`, plus the fast
        `beta^2 * x = -x - beta * x` coordinate identity when `1 + beta + beta^2 = 0`;
  (ii)  j = 1728 curve preservation under the order-4 `(-x, iota * y)`
        automorphism when `iota^2 = -1`;
  (iii) soundness of canonical-orbit collision linear congruence recovery:
        if `Q = d * G` and `phi(P) = lam * P`, then any orbit collision
        `a1 * G + b1 * Q = phi^[e](a2 * G + b2 * Q)` yields
        `(a1 - lam^e * a2) + d * (b1 - lam^e * b2) = 0` (mod r) and exact
        scalar recovery `d = (a1 - lam^e * a2) * (lam^e * b2 - b1)^(-1)`,
        together with the algebraic mechanism of same-partition 2-, 3-, and 4-cycles.
-/

namespace OrbitCanonical

open Lean.Grind

/-- General short-Weierstrass curve `y^2 = x^3 + a x + b` over a commutative ring `R`. -/
def OnWeierstrass {R : Type u} [CommRing R] (a b x y : R) : Prop :=
  y * y = x * x * x + a * x + b

/-- `j = 0` curve `y^2 = x^3 + b` over `R`. -/
def OnJ0 {R : Type u} [CommRing R] (b x y : R) : Prop :=
  y * y = x * x * x + b

/-- `j = 1728` curve `y^2 = x^3 + a x` over `R`. -/
def OnJ1728 {R : Type u} [CommRing R] (a x y : R) : Prop :=
  y * y = x * x * x + a * x

/-- Negation `(x, -y)` preserves any short-Weierstrass curve. -/
theorem weierstrass_neg_on_curve {R : Type u} [CommRing R]
    (a b x y : R) (h : OnWeierstrass a b x y) :
    OnWeierstrass a b x (-y) := by
  simp only [OnWeierstrass] at *
  grind

/-- (i) `(beta * x, y)` lies on `y^2 = x^3 + b` whenever `(x, y)` lies on it and `beta^3 = 1`. -/
theorem j0_beta_on_curve {R : Type u} [CommRing R]
    (b x y beta : R) (hcurve : OnJ0 b x y) (hbeta : beta * beta * beta = 1) :
    OnJ0 b (beta * x) y := by
  simp only [OnJ0] at *
  grind

/-- Order-6 generator `(beta * x, -y)` also lies on `y^2 = x^3 + b` when `beta^3 = 1`. -/
theorem j0_phi6_on_curve {R : Type u} [CommRing R]
    (b x y beta : R) (hcurve : OnJ0 b x y) (hbeta : beta * beta * beta = 1) :
    OnJ0 b (beta * x) (-y) := by
  simp only [OnJ0] at *
  grind

/-- Fast canonicalization identity: `1 + beta + beta^2 = 0` implies `beta^2 * x = -x - beta * x`
    (eliminating the second field multiplication during order-6 canonicalization). -/
theorem j0_fast_third_x {R : Type u} [CommRing R]
    (beta x : R) (hcyclo : 1 + beta + beta * beta = 0) :
    (beta * beta) * x = -x - beta * x := by
  grind

/-- Order-6 coordinate map `phi6(x, y) = (beta * x, -y)`. -/
def phi6Coord {R : Type u} [CommRing R] (beta : R) (pt : R × R) : R × R :=
  (beta * pt.1, -pt.2)

/-- `phi6Coord` has exact period dividing 6 when `beta^3 = 1`, with `phi6Coord^3 = neg`. -/
theorem phi6Coord_cube_eq_neg {R : Type u} [CommRing R]
    (beta : R) (pt : R × R) (hbeta : beta * beta * beta = 1) :
    phi6Coord beta (phi6Coord beta (phi6Coord beta pt)) = (pt.1, -pt.2) := by
  cases pt
  simp only [phi6Coord, Prod.mk.injEq]
  refine ⟨?_, ?_⟩ <;> grind

theorem phi6Coord_pow6_id {R : Type u} [CommRing R]
    (beta : R) (pt : R × R) (hbeta : beta * beta * beta = 1) :
    phi6Coord beta (phi6Coord beta (phi6Coord beta
      (phi6Coord beta (phi6Coord beta (phi6Coord beta pt))))) = pt := by
  cases pt
  simp only [phi6Coord, Prod.mk.injEq]
  refine ⟨?_, ?_⟩ <;> grind

/-- (ii) `(-x, iota * y)` lies on `y^2 = x^3 + a * x` whenever `(x, y)` lies on it and `iota^2 = -1`. -/
theorem j1728_iota_on_curve {R : Type u} [CommRing R]
    (a x y iota : R) (hcurve : OnJ1728 a x y) (hiota : iota * iota = -1) :
    OnJ1728 a (-x) (iota * y) := by
  simp only [OnJ1728] at *
  grind

/-- Order-4 coordinate map `phi4(x, y) = (-x, iota * y)`. -/
def phi4Coord {R : Type u} [CommRing R] (iota : R) (pt : R × R) : R × R :=
  (-pt.1, iota * pt.2)

/-- `phi4Coord` squares to negation and has period dividing 4 when `iota^2 = -1`. -/
theorem phi4Coord_sq_eq_neg {R : Type u} [CommRing R]
    (iota : R) (pt : R × R) (hiota : iota * iota = -1) :
    phi4Coord iota (phi4Coord iota pt) = (pt.1, -pt.2) := by
  cases pt
  simp only [phi4Coord, Prod.mk.injEq]
  refine ⟨?_, ?_⟩ <;> grind

theorem phi4Coord_pow4_id {R : Type u} [CommRing R]
    (iota : R) (pt : R × R) (hiota : iota * iota = -1) :
    phi4Coord iota (phi4Coord iota (phi4Coord iota (phi4Coord iota pt))) = pt := by
  cases pt
  simp only [phi4Coord, Prod.mk.injEq]
  refine ⟨?_, ?_⟩ <;> grind

/-- Monomial power `lam^e` in any commutative ring `R` (e.g., `Z/rZ`). -/
def powNat {R : Type u} [CommRing R] (lam : R) : Nat → R
  | 0 => 1
  | n + 1 => lam * powNat lam n

/-- `e`-fold iterate of an endomorphism `phi`. -/
def iterPhi {M : Type v} (phi : M → M) : Nat → M → M
  | 0, x => x
  | n + 1, x => phi (iterPhi phi n x)

/-- Iterating `phi` with `phi(P) = lam * P` scales by `lam^e`. -/
theorem iterPhi_eq_powNat {R : Type u} [CommRing R]
    (phi : R → R) (lam : R) (hphi : ∀ P : R, phi P = lam * P) :
    ∀ (e : Nat) (P : R), iterPhi phi e P = powNat lam e * P := by
  intro e
  induction e with
  | zero =>
    intro P
    simp only [iterPhi, powNat]
    grind
  | succ n ih =>
    intro P
    simp only [iterPhi, powNat, hphi, ih P]
    grind

/-- (iii-a) Module-level orbit collision identity over `Z/rZ` (modeled as any `CommRing R`):
    if `Q = d * G` and `phi(P) = lam * P`, then any orbit collision
    `a1 * G + b1 * Q = phi^[e](a2 * G + b2 * Q)` annihilates
    `((a1 - lam^e * a2) + d * (b1 - lam^e * b2)) * G = 0`. -/
theorem orbit_collision_annihilates_generator {R : Type u} [CommRing R]
    (phi : R → R) (G Q d lam a1 b1 a2 b2 : R) (e : Nat)
    (hd : Q = d * G)
    (hphi : ∀ P : R, phi P = lam * P)
    (hcoll : a1 * G + b1 * Q = iterPhi phi e (a2 * G + b2 * Q)) :
    ((a1 - powNat lam e * a2) + d * (b1 - powNat lam e * b2)) * G = 0 := by
  rw [iterPhi_eq_powNat phi lam hphi e (a2 * G + b2 * Q)] at hcoll
  grind

/-- (iii-b) Scalar congruence `(a1 - lam^e * a2) + d * (b1 - lam^e * b2) = 0` in `Z/rZ`
    whenever `G` is a unit generator (`G * invG = 1`, e.g., `G = 1` in `<G> ≅ Z/rZ`). -/
theorem orbit_collision_scalar_zero {R : Type u} [CommRing R]
    (phi : R → R) (G invG Q d lam a1 b1 a2 b2 : R) (e : Nat)
    (hd : Q = d * G)
    (hG : G * invG = 1)
    (hphi : ∀ P : R, phi P = lam * P)
    (hcoll : a1 * G + b1 * Q = iterPhi phi e (a2 * G + b2 * Q)) :
    (a1 - powNat lam e * a2) + d * (b1 - powNat lam e * b2) = 0 := by
  have hann := orbit_collision_annihilates_generator phi G Q d lam a1 b1 a2 b2 e hd hphi hcoll
  have hmul : (((a1 - powNat lam e * a2) + d * (b1 - powNat lam e * b2)) * G) * invG = 0 * invG := by
    rw [hann]
  grind

/-- (iii-c) Explicit discrete-logarithm recovery formula when `lam^e * b2 - b1` is invertible
    modulo `r`: `d = (a1 - lam^e * a2) * invDen`. -/
theorem orbit_collision_recovers_d {R : Type u} [CommRing R]
    (phi : R → R) (G invG Q d lam a1 b1 a2 b2 invDen : R) (e : Nat)
    (hd : Q = d * G)
    (hG : G * invG = 1)
    (hphi : ∀ P : R, phi P = lam * P)
    (hcoll : a1 * G + b1 * Q = iterPhi phi e (a2 * G + b2 * Q))
    (hden : (powNat lam e * b2 - b1) * invDen = 1) :
    d = (a1 - powNat lam e * a2) * invDen := by
  have hzero := orbit_collision_scalar_zero phi G invG Q d lam a1 b1 a2 b2 e hd hG hphi hcoll
  grind

/-- Algebraic root cause of fruitless same-partition short cycles when `h(Z_next) = h(Z) = i`:
    (1) Order-2 negation (`lam = -1`): two consecutive `Z ↦ -(Z + R_i)` steps return identically to `Z`.
    (2) Order-3 `j = 0` (`1 + lam + lam^2 = 0`, `lam^3 = 1`): three consecutive `Z ↦ lam * (Z + R_i)` steps return identically to `Z`.
    (3) Order-4 `j = 1728` (`1 + lam + lam^2 + lam^3 = 0`, `lam^4 = 1`): four consecutive `Z ↦ lam * (Z + R_i)` steps return identically to `Z`. -/
theorem fruitless_same_step_two_cycle {R : Type u} [CommRing R] (z ri : R) :
    -(-(z + ri) + ri) = z := by
  grind

theorem fruitless_same_step_three_cycle {R : Type u} [CommRing R]
    (lam z ri : R) (_h3 : lam * lam * lam = 1) (_hsum : 1 + lam + lam * lam = 0) :
    lam * (lam * (lam * (z + ri) + ri) + ri) = z := by
  grind

theorem fruitless_same_step_four_cycle {R : Type u} [CommRing R]
    (lam z ri : R) (_h4 : lam * lam * lam * lam = 1)
    (_hsum : 1 + lam + lam * lam + lam * lam * lam = 0) :
    lam * (lam * (lam * (lam * (z + ri) + ri) + ri) + ri) = z := by
  grind

#print axioms weierstrass_neg_on_curve
#print axioms j0_beta_on_curve
#print axioms j0_phi6_on_curve
#print axioms j0_fast_third_x
#print axioms phi6Coord_pow6_id
#print axioms j1728_iota_on_curve
#print axioms phi4Coord_pow4_id
#print axioms iterPhi_eq_powNat
#print axioms orbit_collision_annihilates_generator
#print axioms orbit_collision_scalar_zero
#print axioms orbit_collision_recovers_d
#print axioms fruitless_same_step_two_cycle
#print axioms fruitless_same_step_three_cycle
#print axioms fruitless_same_step_four_cycle

end OrbitCanonical
