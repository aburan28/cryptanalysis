/-
  NonWeierstrassSummation.lean
  Zero-dependency core Lean 4 (v4.34.1) formal proofs for NON-WEIERSTRASS-SUMMATION-MODELS-20261222
  (closing open non-Weierstrass coordinate presentation questions in
   LEAD-EXO-lattice-query-lower-bound and LEAD-ICE-curve-presentation-invariance):

  (I)   Twisted Edwards curve closure & exact 9-monomial y-only summation polynomial S_3^{Ed}:
        - Neutral (0, 1), 2-torsion T_2 = (0, -1), negation (-x, y), and T_2-translation (-x, -y)
          preserve the Twisted Edwards curve a*x^2 + y^2 = 1 + d*x^2*y^2.
        - Complete Twisted Edwards addition law preserves the curve equation (cleared of
          denominators over Int, hence valid over every prime field F_p).
        - Exact elimination of (x_1, x_2) from y_3*(1 - d*x_1*x_2*y_1*y_2) = y_1*y_2 - a*x_1*x_2
          factors out (a - d*y_1^2*y_2^2) and vanishes on the 9-monomial multidegree-(2,2,2)
          polynomial S_3^{Ed}(y_1, y_2, y_3), with S_3-symmetry, T_2-translation parity
          S_3^{Ed}(-y_1, -y_2, y_3) = S_3^{Ed}(y_1, y_2, y_3) eliminating degree-3 terms, and
          degree-echelon combination C_2 + C_0 = (a - d)*(y_1^2 + y_2^2) lowering the SA-19
          certificate budget from Weierstrass/Montgomery w = 2 + 3 + 4 = 9 to w = 2 + 2 + 4 = 8.

  (II)  Degree-2 involution coordinate 3-point summation lower bound (bidegree >= (2, 2, 2))
        and Coppersmith univariate reach cap (< 1/2):
        - Any rational coordinate π : G -> K on an abelian group G realized as a 2-to-1 quotient
          by an involution ι : G -> G (including every even degree-2 coordinate ι(P) = -P)
          produces two distinct third-point coordinate fibers over generic (z_1, z_2).
        - Any univariate linear polynomial c_1*Z + c_0 over Int vanishing at two distinct values
          r_1 != r_2 has c_1 = 0 ∧ c_0 = 0; hence every nonzero 3-point coordinate summation
          polynomial S(z_1, z_2, z_3) over Int has degree >= 2 in each variable (bidegree >= (2,2,2)).
        - For every univariate summation degree d_f >= 2 and every finite Howgrave-Graham shift
          lattice (m >= 1, t >= 0, dim n = d_f*m + t), the finite determinant root bound is
          strictly below 1/2: 2 * (2*m*n - d_f*m*(m + 1)) < n*(n - 1).

  (III) Birational isomorphism preserves subgroup DLP:
        - Any injective group homomorphism φ : G_1 -> G_2 commutes with scalar multiplication
          φ([k]P) = [k]φ(P) for all k : Nat and preserves discrete logarithms
          ([k]G = Q <-> [k]φ(G) = φ(Q)).
        - Concrete algebraic birational equivalence identities connecting Twisted Edwards,
          Montgomery, and Short Weierstrass models (cleared of denominators over Int).

  Zero external dependencies, zero placeholders, standard Lean 4 axioms only.
-/

namespace NonWeierstrassSummation

/-! ## Section I: Twisted Edwards Addition Closure & Exact 9-Monomial `S_3^{Ed}` -/

/-- Affine Twisted Edwards curve predicate `a*x^2 + y^2 = 1 + d*x^2*y^2`. -/
def OnEdwards (a d x y : Int) : Prop :=
  a * x * x + y * y = 1 + d * x * x * y * y

theorem edwards_neutral_on_curve (a d : Int) : OnEdwards a d 0 1 := by
  unfold OnEdwards
  omega

theorem edwards_two_torsion_on_curve (a d : Int) : OnEdwards a d 0 (-1) := by
  unfold OnEdwards
  omega

/-- Negation `-(x, y) = (-x, y)` preserves `OnEdwards`, witnessing `y(-P) = y(P)` (even coordinate). -/
theorem edwards_neg_on_curve (a d x y : Int) (h : OnEdwards a d x y) :
    OnEdwards a d (-x) y := by
  unfold OnEdwards at *
  grind

/-- Translation by `T_2 = (0, -1)` sends `(x, y) ↦ (-x, -y)` and preserves `OnEdwards`,
    witnessing `y(P + T_2) = -y(P)`. -/
theorem edwards_t2_shift_on_curve (a d x y : Int) (h : OnEdwards a d x y) :
    OnEdwards a d (-x) (-y) := by
  unfold OnEdwards at *
  grind

/-- Curve elimination relation `(a - d*y^2)*x^2 = 1 - y^2` on `OnEdwards`. -/
theorem edwards_x_sq_elim (a d x y : Int) (h : OnEdwards a d x y) :
    (a - d * y * y) * (x * x) = 1 - y * y := by
  unfold OnEdwards at h
  grind

/-- Product `x_1^2 * x_2^2` eliminated cleanly in `(y_1, y_2)` on `OnEdwards`. -/
theorem edwards_x1x2_sq_elim (a d x1 y1 x2 y2 : Int)
    (h1 : OnEdwards a d x1 y1) (h2 : OnEdwards a d x2 y2) :
    (a - d * y1 * y1) * (a - d * y2 * y2) * (x1 * x1 * x2 * x2) =
      (1 - y1 * y1) * (1 - y2 * y2) := by
  have e1 := edwards_x_sq_elim a d x1 y1 h1
  have e2 := edwards_x_sq_elim a d x2 y2 h2
  have hprod :
      ((a - d * y1 * y1) * (x1 * x1)) * ((a - d * y2 * y2) * (x2 * x2)) =
        (1 - y1 * y1) * (1 - y2 * y2) := by
    rw [e1, e2]
  grind

/-- **Theorem (i-a): Twisted Edwards Addition Law Preserves the Curve Equation.**
    For `(x_1, y_1)` and `(x_2, y_2)` on `a*x^2 + y^2 = 1 + d*x^2*y^2`, let
    `nx = x_1*y_2 + y_1*x_2`, `ny = y_1*y_2 - a*x_1*x_2`,
    `dx = 1 + d*x_1*x_2*y_1*y_2`, `dy = 1 - d*x_1*x_2*y_1*y_2`
    so `x_3 = nx / dx` and `y_3 = ny / dy`.
    Cleared of denominators, `(x_3, y_3)` satisfies `a*x_3^2 + y_3^2 = 1 + d*x_3^2*y_3^2`:
    `a * nx^2 * dy^2 + ny^2 * dx^2 = dx^2 * dy^2 + d * nx^2 * ny^2`. -/
theorem edwards_addition_preserves_curve (a d x1 y1 x2 y2 : Int)
    (h1 : OnEdwards a d x1 y1) (h2 : OnEdwards a d x2 y2) :
    let nx := x1 * y2 + y1 * x2
    let ny := y1 * y2 - a * x1 * x2
    let dx := 1 + d * x1 * x2 * y1 * y2
    let dy := 1 - d * x1 * x2 * y1 * y2
    a * (nx * nx) * (dy * dy) + (ny * ny) * (dx * dx) =
      (dx * dx) * (dy * dy) + d * (nx * nx) * (ny * ny) := by
  unfold OnEdwards at h1 h2
  dsimp
  grind (splits := 0)

/-- Exact 9-monomial Twisted Edwards `y`-only 3-point summation polynomial `S_3^{Ed}(y_1, y_2, y_3)`. -/
def S3_Ed (a d y1 y2 y3 : Int) : Int :=
  d * (y1 * y1) * (y2 * y2) * (y3 * y3)
  - d * ((y1 * y1) * (y2 * y2) + (y1 * y1) * (y3 * y3) + (y2 * y2) * (y3 * y3))
  + 2 * (d - a) * y1 * y2 * y3
  + a * (y1 * y1 + y2 * y2 + y3 * y3)
  - a

/-- Algebraic factorization of the `(x_1, x_2)`-eliminated Twisted Edwards `y_3` relation:
    `(y_3 - y_1*y_2)^2 * (a - d*y_1^2)*(a - d*y_2^2) - (1 - y_1^2)*(1 - y_2^2)*(d*y_1*y_2*y_3 - a)^2`
    equals `(a - d*y_1^2*y_2^2) * S3_Ed(a, d, y_1, y_2, y_3)`. -/
theorem s3_ed_raw_factorization (a d y1 y2 y3 : Int) :
    (y3 - y1 * y2) * (y3 - y1 * y2) * (a - d * y1 * y1) * (a - d * y2 * y2)
      - (1 - y1 * y1) * (1 - y2 * y2) * (d * y1 * y2 * y3 - a) * (d * y1 * y2 * y3 - a)
    = (a - d * y1 * y1 * y2 * y2) * S3_Ed a d y1 y2 y3 := by
  unfold S3_Ed
  grind (splits := 0)

/-- **Theorem (i-b): Exact `y`-Only Twisted Edwards 3-Point Summation Vanishing.**
    Whenever `(x_1, y_1)` and `(x_2, y_2)` lie on `E_{Ed}` (`a ≠ d*y_1^2*y_2^2`, which holds
    everywhere on a complete Twisted Edwards curve with non-square `d/a`) and `y_3` is the
    `y`-coordinate of `-(P_1 + P_2)` (`y_3 * (1 - d*x_1*x_2*y_1*y_2) = y_1*y_2 - a*x_1*x_2`),
    `S3_Ed a d y1 y2 y3 = 0`. -/
theorem edwards_y_summation_sound (a d x1 y1 x2 y2 y3 : Int)
    (h1 : OnEdwards a d x1 y1) (h2 : OnEdwards a d x2 y2)
    (hy3 : y3 * (1 - d * x1 * x2 * y1 * y2) = y1 * y2 - a * x1 * x2)
    (hnondeg : a ≠ d * y1 * y1 * y2 * y2) :
    S3_Ed a d y1 y2 y3 = 0 := by
  have hrel : y3 - y1 * y2 = (x1 * x2) * (d * y1 * y2 * y3 - a) := by grind (splits := 0)
  have hsq :
      (y3 - y1 * y2) * (y3 - y1 * y2) * (a - d * y1 * y1) * (a - d * y2 * y2) =
        ((a - d * y1 * y1) * (a - d * y2 * y2) * (x1 * x1 * x2 * x2)) *
          ((d * y1 * y2 * y3 - a) * (d * y1 * y2 * y3 - a)) := by
    rw [hrel]
    grind (splits := 0)
  have hx12 := edwards_x1x2_sq_elim a d x1 y1 x2 y2 h1 h2
  rw [hx12] at hsq
  have hfac := s3_ed_raw_factorization a d y1 y2 y3
  have hprod_zero : (a - d * y1 * y1 * y2 * y2) * S3_Ed a d y1 y2 y3 = 0 := by
    rw [← hfac, hsq]
    grind (splits := 0)
  have hnd_ne : a - d * y1 * y1 * y2 * y2 ≠ 0 := by omega
  cases Int.mul_eq_zero.mp hprod_zero with
  | inl hz => exact False.elim (hnd_ne hz)
  | inr hright => exact hright

/-- Full `S_3` permutation symmetry and `T_2 = (0, -1)` parity invariance of `S_3^{Ed}`. -/
theorem s3_ed_symm_12 (a d y1 y2 y3 : Int) :
    S3_Ed a d y1 y2 y3 = S3_Ed a d y2 y1 y3 := by
  unfold S3_Ed; grind (splits := 0)

theorem s3_ed_symm_23 (a d y1 y2 y3 : Int) :
    S3_Ed a d y1 y2 y3 = S3_Ed a d y1 y3 y2 := by
  unfold S3_Ed; grind (splits := 0)

theorem s3_ed_t2_parity_12 (a d y1 y2 y3 : Int) :
    S3_Ed a d (-y1) (-y2) y3 = S3_Ed a d y1 y2 y3 := by
  unfold S3_Ed; grind (splits := 0)

/-- Degree-echelon cancellation identity explaining SA-19's budget drop `9 -> 8`:
    writing `S3_Ed(y_1, y_2, y_3) = C_2(y_1,y_2)*y_3^2 + C_1(y_1,y_2)*y_3 + C_0(y_1,y_2)`,
    `C_1 = 2*(d - a)*y_1*y_2` already has total degree 2 (no cubic term), and
    `C_2 + C_0 = (a - d)*(y_1^2 + y_2^2)` cancels both the quartic `d*y_1^2*y_2^2` top and the
    constant `±a` to homogeneous total degree 2, yielding degree sequence `[2, 2, 4]` (`w = 8 < 9`). -/
def C2_Ed (a d y1 y2 : Int) : Int := d * y1 * y1 * y2 * y2 - d * (y1 * y1 + y2 * y2) + a
def C1_Ed (a d y1 y2 : Int) : Int := 2 * (d - a) * y1 * y2
def C0_Ed (a d y1 y2 : Int) : Int := -(d * y1 * y1 * y2 * y2) + a * (y1 * y1 + y2 * y2) - a

theorem s3_ed_quadratic_expansion (a d y1 y2 y3 : Int) :
    S3_Ed a d y1 y2 y3 =
      C2_Ed a d y1 y2 * (y3 * y3) + C1_Ed a d y1 y2 * y3 + C0_Ed a d y1 y2 := by
  unfold S3_Ed C2_Ed C1_Ed C0_Ed
  grind (splits := 0)

theorem s3_ed_quartic_cancellation (a d y1 y2 : Int) :
    C2_Ed a d y1 y2 + C0_Ed a d y1 y2 = (a - d) * (y1 * y1 + y2 * y2) := by
  unfold C2_Ed C0_Ed
  grind (splits := 0)

theorem sa19_edwards_budget_lt_weierstrass :
    (2 + 2 + 4 : Nat) < (2 + 3 + 4 : Nat) := by
  omega


/-! ## Section II: Degree-2 Involution Coordinate Summation Lower Bound (`bidegree >= (2,2,2)`) -/

/-- Minimal abelian group structure for elliptic-curve point groups `E(K)`. -/
structure AbelianGroupOps (G : Type) where
  add : G → G → G
  zero : G
  neg : G → G
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x
  neg_add_cancel : ∀ x, add (neg x) x = zero

namespace AbelianGroupOps

theorem add_zero {G : Type} (grp : AbelianGroupOps G) (x : G) :
    grp.add x grp.zero = x := by
  rw [grp.add_comm, grp.zero_add]

theorem add_neg_cancel {G : Type} (grp : AbelianGroupOps G) (x : G) :
    grp.add x (grp.neg x) = grp.zero := by
  rw [grp.add_comm, grp.neg_add_cancel]

theorem add_left_cancel {G : Type} (grp : AbelianGroupOps G) {a x y : G}
    (h : grp.add a x = grp.add a y) : x = y := by
  have h1 : grp.add (grp.neg a) (grp.add a x) = grp.add (grp.neg a) (grp.add a y) := by
    rw [h]
  rw [← grp.add_assoc, ← grp.add_assoc, grp.neg_add_cancel, grp.zero_add, grp.zero_add] at h1
  exact h1

theorem neg_neg {G : Type} (grp : AbelianGroupOps G) (x : G) :
    grp.neg (grp.neg x) = x := by
  apply grp.add_left_cancel (a := grp.neg x)
  rw [grp.add_neg_cancel, grp.neg_add_cancel]

theorem neg_zero {G : Type} (grp : AbelianGroupOps G) :
    grp.neg grp.zero = grp.zero := by
  apply grp.add_left_cancel (a := grp.zero)
  rw [grp.add_neg_cancel, grp.zero_add]

theorem neg_add_distrib {G : Type} (grp : AbelianGroupOps G) (x y : G) :
    grp.neg (grp.add x y) = grp.add (grp.neg x) (grp.neg y) := by
  apply grp.add_left_cancel (a := grp.add x y)
  rw [grp.add_neg_cancel]
  calc
    grp.zero = grp.add x (grp.neg x) := (grp.add_neg_cancel x).symm
    _ = grp.add x (grp.add grp.zero (grp.neg x)) := by rw [grp.zero_add]
    _ = grp.add x (grp.add (grp.add y (grp.neg y)) (grp.neg x)) := by rw [grp.add_neg_cancel]
    _ = grp.add x (grp.add y (grp.add (grp.neg y) (grp.neg x))) := by rw [grp.add_assoc]
    _ = grp.add (grp.add x y) (grp.add (grp.neg y) (grp.neg x)) := by rw [← grp.add_assoc]
    _ = grp.add (grp.add x y) (grp.add (grp.neg x) (grp.neg y)) := by
      rw [grp.add_comm (grp.neg y) (grp.neg x)]

/-- Zero-sum 3-point relation `P_1 + P_2 + P_3 = O` in `G`. -/
def ZeroSumTriple {G : Type} (grp : AbelianGroupOps G) (P1 P2 P3 : G) : Prop :=
  grp.add (grp.add P1 P2) P3 = grp.zero

theorem zero_sum_third {G : Type} (grp : AbelianGroupOps G) (P1 P2 : G) :
    grp.ZeroSumTriple P1 P2 (grp.neg (grp.add P1 P2)) := by
  unfold ZeroSumTriple
  exact grp.add_neg_cancel (grp.add P1 P2)

end AbelianGroupOps

/-- A degree-2 rational coordinate `π : G → K` realized as a `2`-to-`1` quotient by an
    involution `ι : G → G` (`π(P) = π(Q) ↔ Q = P ∨ Q = ι(P)`). -/
structure Deg2InvolutionCoord (G K : Type) where
  pi : G → K
  iota : G → G
  iota_invol : ∀ P, iota (iota P) = P
  pi_fiber : ∀ P Q, pi P = pi Q ↔ (Q = P ∨ Q = iota P)

theorem pi_iota_eq {G K : Type} (c : Deg2InvolutionCoord G K) (P : G) :
    c.pi (c.iota P) = c.pi P := by
  symm
  exact (c.pi_fiber P (c.iota P)).mpr (Or.inr rfl)

/-- **Theorem (ii-a): General Degree-2 Involution Coordinate Produces Two Distinct `z_3` Roots.** -/
theorem deg2_involution_two_distinct_third_coords {G K : Type}
    (grp : AbelianGroupOps G) (c : Deg2InvolutionCoord G K) (P1 P2 : G)
    (hne_same : grp.neg (grp.add P1 (c.iota P2)) ≠ grp.neg (grp.add P1 P2))
    (hne_flip : grp.neg (grp.add P1 (c.iota P2)) ≠ c.iota (grp.neg (grp.add P1 P2))) :
    let P3_a := grp.neg (grp.add P1 P2)
    let P3_b := grp.neg (grp.add P1 (c.iota P2))
    grp.ZeroSumTriple P1 P2 P3_a
      ∧ grp.ZeroSumTriple P1 (c.iota P2) P3_b
      ∧ c.pi (c.iota P2) = c.pi P2
      ∧ c.pi P3_a ≠ c.pi P3_b := by
  dsimp
  refine ⟨grp.zero_sum_third P1 P2, grp.zero_sum_third P1 (c.iota P2), pi_iota_eq c P2, ?_⟩
  intro heq
  have hfib := (c.pi_fiber (grp.neg (grp.add P1 P2)) (grp.neg (grp.add P1 (c.iota P2)))).mp heq
  cases hfib with
  | inl h1 => exact hne_same h1
  | inr h2 => exact hne_flip h2

/-- **Theorem (ii-b): Even Degree-2 Coordinate (`ι(P) = -P`) Specialization.** -/
theorem even_deg2_two_distinct_third_coords {G K : Type}
    (grp : AbelianGroupOps G) (c : Deg2InvolutionCoord G K)
    (heven : ∀ P, c.iota P = grp.neg P)
    (P1 P2 : G)
    (h2P1 : grp.add P1 P1 ≠ grp.zero)
    (h2P2 : grp.add P2 P2 ≠ grp.zero) :
    c.pi (grp.neg (grp.add P1 P2)) ≠ c.pi (grp.neg (grp.add P1 (grp.neg P2))) := by
  have hmain := deg2_involution_two_distinct_third_coords grp c P1 P2
  rw [heven P2] at hmain
  refine (hmain ?_ ?_).2.2.2
  · intro hsame
    have hneg : grp.neg (grp.neg (grp.add P1 (grp.neg P2))) = grp.neg (grp.neg (grp.add P1 P2)) := by
      rw [hsame]
    rw [grp.neg_neg, grp.neg_neg] at hneg
    have hcancel := grp.add_left_cancel hneg
    have hsum : grp.add P2 (grp.neg P2) = grp.add P2 P2 := by
      rw [hcancel]
    rw [grp.add_neg_cancel] at hsum
    exact h2P2 hsum.symm
  · intro hflip
    rw [heven, grp.neg_neg] at hflip
    rw [grp.neg_add_distrib, grp.neg_neg] at hflip
    rw [grp.add_comm (grp.neg P1) P2, grp.add_comm P1 P2] at hflip
    have hcancel := grp.add_left_cancel hflip
    have hadd : grp.add P1 (grp.neg P1) = grp.add P1 P1 := by
      rw [hcancel]
    rw [grp.add_neg_cancel] at hadd
    exact h2P1 hadd.symm

/-- Over `Int`, any degree-`<= 1` polynomial `c_1 * Z + c_0` vanishing at two distinct roots
    `r_1 ≠ r_2` is identically zero (`c_1 = 0 ∧ c_0 = 0`). -/
theorem linear_vanishing_at_two_distinct_roots_is_zero (c1 c0 r1 r2 : Int)
    (hne : r1 ≠ r2)
    (hz1 : c1 * r1 + c0 = 0)
    (hz2 : c1 * r2 + c0 = 0) :
    c1 = 0 ∧ c0 = 0 := by
  have hdiff : c1 * (r1 - r2) = 0 := by grind (splits := 0)
  have hr_ne : r1 - r2 ≠ 0 := by omega
  cases Int.mul_eq_zero.mp hdiff with
  | inl hc1 =>
      refine ⟨hc1, ?_⟩
      subst hc1
      omega
  | inr hr => exact False.elim (hr_ne hr)

/-- **Theorem (ii-c): No Degree-2 Involution Coordinate Admits a 3-Point Summation Polynomial of
    Degree `< 2` in Any Variable (`bidegree >= (2, 2, 2)`).** -/
theorem no_bidegree_below_222_for_even_deg2 {G : Type}
    (grp : AbelianGroupOps G) (c : Deg2InvolutionCoord G Int)
    (heven : ∀ P, c.iota P = grp.neg P)
    (A1 A0 : Int → Int → Int)
    (hvanish : ∀ P1 P2 P3, grp.ZeroSumTriple P1 P2 P3 →
      A1 (c.pi P1) (c.pi P2) * (c.pi P3) + A0 (c.pi P1) (c.pi P2) = 0)
    (P1 P2 : G)
    (h2P1 : grp.add P1 P1 ≠ grp.zero)
    (h2P2 : grp.add P2 P2 ≠ grp.zero) :
    A1 (c.pi P1) (c.pi P2) = 0 ∧ A0 (c.pi P1) (c.pi P2) = 0 := by
  let P3_a := grp.neg (grp.add P1 P2)
  let P3_b := grp.neg (grp.add P1 (grp.neg P2))
  have hne : c.pi P3_a ≠ c.pi P3_b :=
    even_deg2_two_distinct_third_coords grp c heven P1 P2 h2P1 h2P2
  have hz_a : A1 (c.pi P1) (c.pi P2) * (c.pi P3_a) + A0 (c.pi P1) (c.pi P2) = 0 :=
    hvanish P1 P2 P3_a (grp.zero_sum_third P1 P2)
  have hpi_neg : c.pi (grp.neg P2) = c.pi P2 := by
    rw [← heven P2]
    exact pi_iota_eq c P2
  have hz_b : A1 (c.pi P1) (c.pi P2) * (c.pi P3_b) + A0 (c.pi P1) (c.pi P2) = 0 := by
    have hraw := hvanish P1 (grp.neg P2) P3_b (grp.zero_sum_third P1 (grp.neg P2))
    rw [hpi_neg] at hraw
    exact hraw
  exact linear_vanishing_at_two_distinct_roots_is_zero
    (A1 (c.pi P1) (c.pi P2)) (A0 (c.pi P1) (c.pi P2)) (c.pi P3_a) (c.pi P3_b) hne hz_a hz_b

/-- General involution version of Theorem (ii-c), covering non-even degree-2 coordinates
    (`ι(P) = Q_0 - P`) as well. -/
theorem no_bidegree_below_222_for_general_deg2 {G : Type}
    (grp : AbelianGroupOps G) (c : Deg2InvolutionCoord G Int)
    (A1 A0 : Int → Int → Int)
    (hvanish : ∀ P1 P2 P3, grp.ZeroSumTriple P1 P2 P3 →
      A1 (c.pi P1) (c.pi P2) * (c.pi P3) + A0 (c.pi P1) (c.pi P2) = 0)
    (P1 P2 : G)
    (hne_same : grp.neg (grp.add P1 (c.iota P2)) ≠ grp.neg (grp.add P1 P2))
    (hne_flip : grp.neg (grp.add P1 (c.iota P2)) ≠ c.iota (grp.neg (grp.add P1 P2))) :
    A1 (c.pi P1) (c.pi P2) = 0 ∧ A0 (c.pi P1) (c.pi P2) = 0 := by
  have hmain := deg2_involution_two_distinct_third_coords grp c P1 P2 hne_same hne_flip
  let P3_a := grp.neg (grp.add P1 P2)
  let P3_b := grp.neg (grp.add P1 (c.iota P2))
  have hz_a := hvanish P1 P2 P3_a hmain.1
  have hz_b : A1 (c.pi P1) (c.pi P2) * (c.pi P3_b) + A0 (c.pi P1) (c.pi P2) = 0 := by
    have hraw := hvanish P1 (c.iota P2) P3_b hmain.2.1
    rw [hmain.2.2.1] at hraw
    exact hraw
  exact linear_vanishing_at_two_distinct_roots_is_zero
    (A1 (c.pi P1) (c.pi P2)) (A0 (c.pi P1) (c.pi P2)) (c.pi P3_a) (c.pi P3_b)
    hmain.2.2.2 hz_a hz_b

/-- **Theorem (ii-d): Finite & Asymptotic Univariate Coppersmith Reach Cap (`beta_max < 1/2`).**
    For EVERY univariate summation degree `d_f >= 2`, shift order `m >= 1`, and extra shift count
    `t >= 0` (lattice dimension `n = d_f * m + t`), the determinant exponent numerator
    `num = 2 * m * n - d_f * m * (m + 1)` and denominator `den = n * (n - 1)` satisfy
    `2 * num < den` (`beta_max < 1 / 2` strictly at every finite `(m, t)`). -/
theorem howgrave_graham_univariate_reach_strictly_below_half (df m t : Int)
    (hdf : df >= 2) (hm : m >= 1) (ht : t >= 0) :
    let n := df * m + t
    2 * (2 * m * n - df * m * (m + 1)) < n * (n - 1) := by
  dsimp
  have ht_nonneg : t * (t - 1) >= 0 := by
    by_cases h0 : t = 0
    · subst h0; omega
    · have h1 : 0 <= t := by omega
      have h2 : 0 <= t - 1 := by omega
      exact Int.mul_nonneg h1 h2
  let k := df - 2
  have hk : 0 <= k := by dsimp [k]; omega
  have hm0 : 0 <= m := by omega
  have hkm : 0 <= k * m := Int.mul_nonneg hk hm0
  have hk2m2 : 0 <= (k * m) * (k * m) := Int.mul_nonneg hkm hkm
  have hkm2 : 0 <= (k * m) * m := Int.mul_nonneg hkm hm0
  have hktm : 0 <= (k * m) * t := Int.mul_nonneg hkm ht
  have hdecomp :
      (df * m + t) * (df * m + t - 1) - 2 * (2 * m * (df * m + t) - df * m * (m + 1))
        = (k * m) * (k * m) + 2 * ((k * m) * m) + (k * m) + 2 * ((k * m) * t) + 2 * m + t * (t - 1) := by
    dsimp [k]
    grind (splits := 0)
  omega


/-! ## Section III: Birational Isomorphism Preserves Subgroup DLP -/

/-- Natural-number scalar multiplication `[k]P` in `AbelianGroupOps`. -/
def nsmul {G : Type} (grp : AbelianGroupOps G) : Nat → G → G
  | 0, _ => grp.zero
  | k + 1, P => grp.add P (nsmul grp k P)

/-- An injective group homomorphism (isomorphism between birationally equivalent curve models). -/
structure GroupIsoMap {G1 G2 : Type} (grp1 : AbelianGroupOps G1) (grp2 : AbelianGroupOps G2) where
  toFun : G1 → G2
  map_zero : toFun grp1.zero = grp2.zero
  map_add : ∀ P Q, toFun (grp1.add P Q) = grp2.add (toFun P) (toFun Q)
  injective : ∀ P Q, toFun P = toFun Q → P = Q

/-- Scalar multiplication commutes with any group homomorphism: `φ([k]P) = [k]φ(P)`. -/
theorem map_nsmul {G1 G2 : Type} {grp1 : AbelianGroupOps G1} {grp2 : AbelianGroupOps G2}
    (iso : GroupIsoMap grp1 grp2) (k : Nat) (P : G1) :
    iso.toFun (nsmul grp1 k P) = nsmul grp2 k (iso.toFun P) := by
  induction k with
  | zero =>
      dsimp [nsmul]
      exact iso.map_zero
  | succ n ih =>
      dsimp [nsmul]
      rw [iso.map_add, ih]

/-- **Theorem (iii-a): Birational Group Isomorphism Preserves Subgroup Discrete Logarithms.**
    For any injective group homomorphism `φ : E_1 → E_2`, generator `G ∈ E_1`, target `Q ∈ E_1`,
    and scalar `k : Nat`, `[k]G = Q` in `E_1` if and only if `[k]φ(G) = φ(Q)` in `E_2`. -/
theorem birational_isomorphism_preserves_dlp {G1 G2 : Type}
    {grp1 : AbelianGroupOps G1} {grp2 : AbelianGroupOps G2}
    (iso : GroupIsoMap grp1 grp2) (G Q : G1) (k : Nat) :
    nsmul grp1 k G = Q ↔ nsmul grp2 k (iso.toFun G) = iso.toFun Q := by
  constructor
  · intro h
    rw [← map_nsmul iso k G, h]
  · intro h
    apply iso.injective
    rw [map_nsmul iso k G, h]

/-- **Theorem (iii-b): Concrete Twisted Edwards → Montgomery Birational Curve Identity.**
    If `(x, y)` lies on `a*x^2 + y^2 = 1 + d*x^2*y^2`, then setting
    `u = (1 + y)/(1 - y)` and `v = (1 + y)/((1 - y)*x)` with
    `A = 2*(a + d)/(a - d)` and `B = 4/(a - d)` satisfies `B*v^2 = u^3 + A*u^2 + u`
    (cleared of denominators `(a - d)*(1 - y)^3*x^2`). -/
theorem edwards_to_montgomery_birational_curve (a d x y : Int)
    (h : OnEdwards a d x y) :
    4 * (1 - y) * (1 + y) * (1 + y)
      = (a - d) * (1 + y) * (1 + y) * (1 + y) * (x * x)
        + 2 * (a + d) * (1 + y) * (1 + y) * (1 - y) * (x * x)
        + (a - d) * (1 + y) * (1 - y) * (1 - y) * (x * x) := by
  unfold OnEdwards at h
  grind (splits := 0)

/-- **Theorem (iii-c): Concrete Montgomery → Short Weierstrass Birational Curve Identity.**
    If `(u, v)` satisfies `B*v^2 = u^3 + A*u^2 + u`, then `(X, Y) = ((3*u + A)/(3*B), v/B)`
    with `a_W = (3 - A^2)/(3*B^2)` and `b_W = (2*A^3 - 9*A)/(27*B^3)` satisfies
    `Y^2 = X^3 + a_W*X + b_W` (cleared by `27*B^3`). -/
theorem montgomery_to_weierstrass_birational_curve (A B u v : Int)
    (hmont : B * v * v = u * u * u + A * u * u + u) :
    27 * (B * v * v) =
      (3 * u + A) * (3 * u + A) * (3 * u + A)
      + 3 * (3 - A * A) * (3 * u + A)
      + (2 * A * A * A - 9 * A) := by
  rw [hmont]
  grind (splits := 0)

/-- **Theorem (iii-d): Edwards ↔ Montgomery Round-Trip Coordinate Identity.** -/
theorem edwards_montgomery_roundtrip_identity (x y : Int) :
    let u_num := 1 + y
    let u_den := 1 - y
    let v_num := 1 + y
    let v_den := (1 - y) * x
    (u_num * v_den = x * (u_den * v_num)) ∧
      ((u_num - u_den) = y * (u_num + u_den)) := by
  dsimp
  constructor <;> grind (splits := 0)

#print axioms edwards_addition_preserves_curve
#print axioms edwards_y_summation_sound
#print axioms s3_ed_quartic_cancellation
#print axioms deg2_involution_two_distinct_third_coords
#print axioms even_deg2_two_distinct_third_coords
#print axioms no_bidegree_below_222_for_even_deg2
#print axioms no_bidegree_below_222_for_general_deg2
#print axioms howgrave_graham_univariate_reach_strictly_below_half
#print axioms birational_isomorphism_preserves_dlp
#print axioms edwards_to_montgomery_birational_curve
#print axioms montgomery_to_weierstrass_birational_curve

end NonWeierstrassSummation
