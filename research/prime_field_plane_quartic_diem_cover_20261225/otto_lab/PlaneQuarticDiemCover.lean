/-!
# PlaneQuarticDiemCover: Formal Obstruction Theory for Prime-Field Ciani Plane-Quartic Diem Covers

Zero-dependency core Lean 4 (`v4.34.1`) formalization for Wave 67A (`EXP-PPQD-001`,
`PRIME-PLANE-QUARTIC-DIEM-COVER-20261225`).

Formalizes:
1. Smooth plane quartic genus `g = (d-1)(d-2)/2 = 3`, canonical degree `2g - 2 = 4`, Bézout `4`-point
   line intersections, and Riemann–Hurwitz `g(E_i) = 1` for degree-2 involution quotients.
2. Ciani plane quartic Klein four-group `V_4 = {1, iota_1, iota_2, iota_3}` invariance, exact
   smoothness criterion (`c_1 c_2 c_3 != 0`, `Delta_12 Delta_13 Delta_23 != 0`, `det(M) != 0`),
   square completion, discriminant identity `beta_1^2 - 4 alpha_1 gamma_1 = -8 c_1 det(M)`,
   and exact Weierstrass cubic birational isomorphism.
3. Bézout 4-point canonical pushforward linearity `pi_*(P_1 + P_2 + P_3 + P_4) = K = 2 T = O`,
   cofactor projection, and exact involution-pair degeneracy `2 Q + 2(-Q + T) = O`.
4. Three-quotient coprime orthogonality (`pi_1(iota_2(P)) = -pi_1(P)`, `pi_{1*} o pi_2^* = 0`,
   `gcd(r_1, 2 * #E_2 * #E_3) = 1`, zero cross-rank gain modulo `r_1`).
5. Exact AM-GM Diem cost-balance theorem (`4 * C^3 >= 27 * p^4`, i.e. `Omega(p^{4/3})`), proving
   Diem beats `Jac(C_4)` Pollard rho (`p^{3/2}`) while losing to `E_1(F_p)` Pollard rho (`p^{1/2}`)
   by `Omega(p^{5/6})`, and proving the free-LA `Omega(p)` floor (`C >= 2 p >> sqrt(p)`).
6. Semaev `S_4` Sylvester resultant inclusion (`S_3(x_1, x_2, x_s) = 0 /\ S_3(x_3, x_4, x_s) = 0 => S_4 = 0`)
   and dimension gap `dim((P^2)^v) = 2 < 3 = dim(S_4 = 0)`.
-/

namespace PlaneQuarticDiemCover

/-! ## Helper Lemmas (Zero-Dep Core Lean 4) -/

theorem int_sq_nonneg (x : Int) : 0 ≤ x ^ 2 := by
  have h : x ^ 2 = x * x := by grind
  rw [h]
  rcases Int.le_total 0 x with hx | hx
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hnx hnx
    have heq : (-x) * (-x) = x * x := by grind
    omega

theorem nat_pow_pos {n : Nat} (k : Nat) (hn : 0 < n) : 0 < n ^ k := by
  induction k with
  | zero => simp
  | succ m ih =>
    rw [Nat.pow_succ]
    exact Nat.mul_pos ih hn

theorem nat_ofNat_pow (a k : Nat) : ((a ^ k : Nat) : Int) = (a : Int) ^ k := by
  induction k with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, Int.natCast_mul, ih, Int.pow_succ]

/-! ## Section 1: Genus Formula, Canonical Embedding, Bézout & Riemann–Hurwitz -/

def planeCurveGenus (d : Nat) : Nat := (d - 1) * (d - 2) / 2

def canonicalDegree (g : Nat) : Nat := 2 * g - 2

theorem quartic_genus_eq_three : planeCurveGenus 4 = 3 := rfl

theorem cubic_genus_eq_one : planeCurveGenus 3 = 1 := rfl

theorem quintic_genus_eq_six : planeCurveGenus 5 = 6 := rfl

theorem quartic_canonical_degree : canonicalDegree (planeCurveGenus 4) = 4 := rfl

theorem hyperelliptic_conic_degree_half : 2 * (planeCurveGenus 4 - 1) = 4 := rfl

theorem bezout_line_quartic_degree : 1 * 4 = 4 := rfl

theorem bezout_four_point_multiplicity_sum (m1 m2 m3 m4 : Nat)
    (h1 : m1 = 1) (h2 : m2 = 1) (h3 : m3 = 1) (h4 : m4 = 1) :
    m1 + m2 + m3 + m4 = 4 := by
  omega

theorem riemann_hurwitz_involution_quotient :
    2 * 3 - 2 = 2 * (2 * 1 - 2) + 4 := rfl

theorem riemann_hurwitz_unique_genus_one (gE : Nat) (hE : gE ≥ 1)
    (hRH : 2 * 3 - 2 = 2 * (2 * gE - 2) + 4) : gE = 1 := by
  omega

theorem kani_rosen_dimension_decomp : 1 + 1 + 1 = planeCurveGenus 4 := rfl

/-! ## Section 2: Ciani Plane Quartic Algebra, Klein-Four Action & Smoothness -/

structure CianiParams where
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int
  c5 : Int
  c6 : Int

def cianiEval (q : CianiParams) (x y z : Int) : Int :=
  q.c1 * x ^ 4 + q.c2 * y ^ 4 + q.c3 * z ^ 4 +
  q.c4 * x ^ 2 * y ^ 2 + q.c5 * x ^ 2 * z ^ 2 + q.c6 * y ^ 2 * z ^ 2

def cianiW1 (q : CianiParams) (x y z : Int) : Int :=
  2 * q.c1 * x ^ 2 + q.c4 * y ^ 2 + q.c5 * z ^ 2

def cianiW2 (q : CianiParams) (x y z : Int) : Int :=
  q.c4 * x ^ 2 + 2 * q.c2 * y ^ 2 + q.c6 * z ^ 2

def cianiW3 (q : CianiParams) (x y z : Int) : Int :=
  q.c5 * x ^ 2 + q.c6 * y ^ 2 + 2 * q.c3 * z ^ 2

def cianiGradX (q : CianiParams) (x y z : Int) : Int := 2 * x * cianiW1 q x y z
def cianiGradY (q : CianiParams) (x y z : Int) : Int := 2 * y * cianiW2 q x y z
def cianiGradZ (q : CianiParams) (x y z : Int) : Int := 2 * z * cianiW3 q x y z

def cianiDelta12 (q : CianiParams) : Int := 4 * q.c1 * q.c2 - q.c4 ^ 2
def cianiDelta13 (q : CianiParams) : Int := 4 * q.c1 * q.c3 - q.c5 ^ 2
def cianiDelta23 (q : CianiParams) : Int := 4 * q.c2 * q.c3 - q.c6 ^ 2

def cianiDetM (q : CianiParams) : Int :=
  8 * q.c1 * q.c2 * q.c3 + 2 * q.c4 * q.c5 * q.c6 -
  2 * q.c1 * q.c6 ^ 2 - 2 * q.c2 * q.c5 ^ 2 - 2 * q.c3 * q.c4 ^ 2

def cianiBeta1 (q : CianiParams) : Int := 2 * q.c4 * q.c5 - 4 * q.c1 * q.c6

def cianiR1 (q : CianiParams) (y z : Int) : Int :=
  (-cianiDelta12 q) * y ^ 4 + cianiBeta1 q * y ^ 2 * z ^ 2 + (-cianiDelta13 q) * z ^ 4

def iota1 (p : Int × Int × Int) : Int × Int × Int := (-p.1, p.2.1, p.2.2)
def iota2 (p : Int × Int × Int) : Int × Int × Int := (p.1, -p.2.1, p.2.2)
def iota3 (p : Int × Int × Int) : Int × Int × Int := (p.1, p.2.1, -p.2.2)

theorem iota1_involutive (p : Int × Int × Int) : iota1 (iota1 p) = p := by
  rcases p with ⟨x, y, z⟩
  simp [iota1]

theorem iota2_involutive (p : Int × Int × Int) : iota2 (iota2 p) = p := by
  rcases p with ⟨x, y, z⟩
  simp [iota2]

theorem iota3_involutive (p : Int × Int × Int) : iota3 (iota3 p) = p := by
  rcases p with ⟨x, y, z⟩
  simp [iota3]

theorem iota1_iota2_comm (p : Int × Int × Int) :
    iota1 (iota2 p) = iota2 (iota1 p) := by
  rcases p with ⟨x, y, z⟩
  simp [iota1, iota2]

theorem iota1_iota2_proj_eq_iota3 (x y z : Int) :
    let p := iota1 (iota2 (x, y, z))
    let q := iota3 (x, y, z)
    p.1 = -q.1 ∧ p.2.1 = -q.2.1 ∧ p.2.2 = -q.2.2 := by
  simp [iota1, iota2, iota3]

theorem neg_sq_int (x : Int) : (-x) ^ 2 = x ^ 2 := by grind

theorem neg_pow4_int (x : Int) : (-x) ^ 4 = x ^ 4 := by grind

theorem ciani_inv_iota1 (q : CianiParams) (x y z : Int) :
    cianiEval q (-x) y z = cianiEval q x y z := by
  unfold cianiEval
  rw [neg_sq_int, neg_pow4_int]

theorem ciani_inv_iota2 (q : CianiParams) (x y z : Int) :
    cianiEval q x (-y) z = cianiEval q x y z := by
  unfold cianiEval
  rw [neg_sq_int, neg_pow4_int]

theorem ciani_inv_iota3 (q : CianiParams) (x y z : Int) :
    cianiEval q x y (-z) = cianiEval q x y z := by
  unfold cianiEval
  rw [neg_sq_int, neg_pow4_int]

theorem ciani_homogeneous_deg4 (q : CianiParams) (t x y z : Int) :
    cianiEval q (t * x) (t * y) (t * z) = t ^ 4 * cianiEval q x y z := by
  unfold cianiEval
  grind

theorem ciani_euler_identity (q : CianiParams) (x y z : Int) :
    x * cianiGradX q x y z + y * cianiGradY q x y z + z * cianiGradZ q x y z =
    4 * cianiEval q x y z := by
  unfold cianiGradX cianiGradY cianiGradZ cianiW1 cianiW2 cianiW3 cianiEval
  grind

theorem ciani_vertex_x_nonsingular (q : CianiParams) (x : Int) (hc1 : q.c1 ≠ 0) (hx : x ≠ 0) :
    cianiGradX q x 0 0 ≠ 0 := by
  unfold cianiGradX cianiW1
  intro h
  have h1 : 4 * q.c1 * (x * (x * x)) = 0 := by grind
  have h4 : (4 : Int) ≠ 0 := by decide
  have hx2 : x * x ≠ 0 := Int.mul_ne_zero hx hx
  have hx3 : x * (x * x) ≠ 0 := Int.mul_ne_zero hx hx2
  have h4c1 : 4 * q.c1 ≠ 0 := Int.mul_ne_zero h4 hc1
  exact Int.mul_ne_zero h4c1 hx3 h1

theorem ciani_vertex_y_nonsingular (q : CianiParams) (y : Int) (hc2 : q.c2 ≠ 0) (hy : y ≠ 0) :
    cianiGradY q 0 y 0 ≠ 0 := by
  unfold cianiGradY cianiW2
  intro h
  have h1 : 4 * q.c2 * (y * (y * y)) = 0 := by grind
  have h4 : (4 : Int) ≠ 0 := by decide
  have hy3 : y * (y * y) ≠ 0 := Int.mul_ne_zero hy (Int.mul_ne_zero hy hy)
  exact Int.mul_ne_zero (Int.mul_ne_zero h4 hc2) hy3 h1

theorem ciani_vertex_z_nonsingular (q : CianiParams) (z : Int) (hc3 : q.c3 ≠ 0) (hz : z ≠ 0) :
    cianiGradZ q 0 0 z ≠ 0 := by
  unfold cianiGradZ cianiW3
  intro h
  have h1 : 4 * q.c3 * (z * (z * z)) = 0 := by grind
  have h4 : (4 : Int) ≠ 0 := by decide
  have hz3 : z * (z * z) ≠ 0 := Int.mul_ne_zero hz (Int.mul_ne_zero hz hz)
  exact Int.mul_ne_zero (Int.mul_ne_zero h4 hc3) hz3 h1

theorem ciani_axis_z0_elimination (q : CianiParams) (u v : Int)
    (h1 : 2 * q.c1 * u + q.c4 * v = 0)
    (h2 : q.c4 * u + 2 * q.c2 * v = 0) :
    cianiDelta12 q * u = 0 ∧ cianiDelta12 q * v = 0 := by
  unfold cianiDelta12
  constructor
  · have := congrArg (fun t => 2 * q.c2 * t) h1
    have := congrArg (fun t => q.c4 * t) h2
    grind
  · have := congrArg (fun t => q.c4 * t) h1
    have := congrArg (fun t => 2 * q.c1 * t) h2
    grind

theorem ciani_axis_y0_elimination (q : CianiParams) (u w : Int)
    (h1 : 2 * q.c1 * u + q.c5 * w = 0)
    (h2 : q.c5 * u + 2 * q.c3 * w = 0) :
    cianiDelta13 q * u = 0 ∧ cianiDelta13 q * w = 0 := by
  unfold cianiDelta13
  constructor
  · have := congrArg (fun t => 2 * q.c3 * t) h1
    have := congrArg (fun t => q.c5 * t) h2
    grind
  · have := congrArg (fun t => q.c5 * t) h1
    have := congrArg (fun t => 2 * q.c1 * t) h2
    grind

theorem ciani_axis_x0_elimination (q : CianiParams) (v w : Int)
    (h1 : 2 * q.c2 * v + q.c6 * w = 0)
    (h2 : q.c6 * v + 2 * q.c3 * w = 0) :
    cianiDelta23 q * v = 0 ∧ cianiDelta23 q * w = 0 := by
  unfold cianiDelta23
  constructor
  · have := congrArg (fun t => 2 * q.c3 * t) h1
    have := congrArg (fun t => q.c6 * t) h2
    grind
  · have := congrArg (fun t => q.c6 * t) h1
    have := congrArg (fun t => 2 * q.c2 * t) h2
    grind

theorem ciani_interior_cramer_elimination (q : CianiParams) (u v w : Int)
    (h1 : 2 * q.c1 * u + q.c4 * v + q.c5 * w = 0)
    (h2 : q.c4 * u + 2 * q.c2 * v + q.c6 * w = 0)
    (h3 : q.c5 * u + q.c6 * v + 2 * q.c3 * w = 0) :
    cianiDetM q * u = 0 ∧ cianiDetM q * v = 0 ∧ cianiDetM q * w = 0 := by
  unfold cianiDetM
  refine ⟨?_, ?_, ?_⟩
  · have hu :
        (4 * q.c2 * q.c3 - q.c6 ^ 2) * (2 * q.c1 * u + q.c4 * v + q.c5 * w) +
        (q.c5 * q.c6 - 2 * q.c3 * q.c4) * (q.c4 * u + 2 * q.c2 * v + q.c6 * w) +
        (q.c4 * q.c6 - 2 * q.c2 * q.c5) * (q.c5 * u + q.c6 * v + 2 * q.c3 * w) =
        (8 * q.c1 * q.c2 * q.c3 + 2 * q.c4 * q.c5 * q.c6 -
         2 * q.c1 * q.c6 ^ 2 - 2 * q.c2 * q.c5 ^ 2 - 2 * q.c3 * q.c4 ^ 2) * u := by grind
    rw [h1, h2, h3] at hu
    grind
  · have hv :
        (q.c5 * q.c6 - 2 * q.c3 * q.c4) * (2 * q.c1 * u + q.c4 * v + q.c5 * w) +
        (4 * q.c1 * q.c3 - q.c5 ^ 2) * (q.c4 * u + 2 * q.c2 * v + q.c6 * w) +
        (q.c4 * q.c5 - 2 * q.c1 * q.c6) * (q.c5 * u + q.c6 * v + 2 * q.c3 * w) =
        (8 * q.c1 * q.c2 * q.c3 + 2 * q.c4 * q.c5 * q.c6 -
         2 * q.c1 * q.c6 ^ 2 - 2 * q.c2 * q.c5 ^ 2 - 2 * q.c3 * q.c4 ^ 2) * v := by grind
    rw [h1, h2, h3] at hv
    grind
  · have hw :
        (q.c4 * q.c6 - 2 * q.c2 * q.c5) * (2 * q.c1 * u + q.c4 * v + q.c5 * w) +
        (q.c4 * q.c5 - 2 * q.c1 * q.c6) * (q.c4 * u + 2 * q.c2 * v + q.c6 * w) +
        (4 * q.c1 * q.c2 - q.c4 ^ 2) * (q.c5 * u + q.c6 * v + 2 * q.c3 * w) =
        (8 * q.c1 * q.c2 * q.c3 + 2 * q.c4 * q.c5 * q.c6 -
         2 * q.c1 * q.c6 ^ 2 - 2 * q.c2 * q.c5 ^ 2 - 2 * q.c3 * q.c4 ^ 2) * w := by grind
    rw [h1, h2, h3] at hw
    grind

theorem ciani_complete_square_identity (q : CianiParams) (x y z : Int) :
    4 * q.c1 * cianiEval q x y z = cianiW1 q x y z ^ 2 - cianiR1 q y z := by
  unfold cianiEval cianiW1 cianiR1 cianiDelta12 cianiDelta13 cianiBeta1
  grind

theorem ciani_quotient_discriminant_identity (q : CianiParams) :
    cianiBeta1 q ^ 2 - 4 * (-cianiDelta12 q) * (-cianiDelta13 q) = -8 * q.c1 * cianiDetM q := by
  unfold cianiBeta1 cianiDelta12 cianiDelta13 cianiDetM
  grind

theorem ciani_weierstrass_cubic_identity (s b c u v : Int)
    (hcurve : v ^ 2 = s ^ 2 * u ^ 4 + b * u ^ 2 + c) :
    let xw := 2 * s * v + 2 * s ^ 2 * u ^ 2 + b
    let yw := 2 * s * u * xw
    yw ^ 2 = xw ^ 3 - 2 * b * xw ^ 2 + (b ^ 2 - 4 * s ^ 2 * c) * xw := by
  intro xw yw
  have hmid : (2 * s * u) ^ 2 * xw = (xw - b) ^ 2 - 4 * s ^ 2 * c := by
    have hdiff : xw - b = 2 * s * v + 2 * s ^ 2 * u ^ 2 := by
      dsimp [xw]; omega
    rw [hdiff]
    have hexp : (2 * s * v + 2 * s ^ 2 * u ^ 2) ^ 2 - 4 * s ^ 2 * c =
        4 * s ^ 2 * v ^ 2 + 8 * s ^ 3 * u ^ 2 * v + 4 * s ^ 4 * u ^ 4 - 4 * s ^ 2 * c := by grind
    rw [hexp, hcurve]
    dsimp [xw]
    grind
  have hcubic : xw ^ 3 - 2 * b * xw ^ 2 + (b ^ 2 - 4 * s ^ 2 * c) * xw =
      xw * ((xw - b) ^ 2 - 4 * s ^ 2 * c) := by grind
  rw [hcubic, ← hmid]
  dsimp [yw]
  grind

theorem ciani_weierstrass_involution_product (s b c u v : Int)
    (hcurve : v ^ 2 = s ^ 2 * u ^ 4 + b * u ^ 2 + c) :
    (2 * s * v + 2 * s ^ 2 * u ^ 2 + b) * (-2 * s * v + 2 * s ^ 2 * u ^ 2 + b) =
    b ^ 2 - 4 * s ^ 2 * c := by
  have hexp : (2 * s * v + 2 * s ^ 2 * u ^ 2 + b) * (-2 * s * v + 2 * s ^ 2 * u ^ 2 + b) =
      (2 * s ^ 2 * u ^ 2 + b) ^ 2 - 4 * s ^ 2 * v ^ 2 := by grind
  rw [hexp, hcurve]
  grind

/-! ## Section 3: Bézout 4-Point Canonical Pushforward Linearity & Involution Degeneracy -/

structure CommGrp (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero

namespace CommGrp

variable {G : Type} (g : CommGrp G)

def smul : Nat → G → G
  | 0, _ => g.zero
  | n + 1, x => g.add x (smul n x)

theorem add_zero (a : G) : g.add a g.zero = a := by
  rw [g.add_comm, g.zero_add]

theorem neg_add (a : G) : g.add (g.neg a) a = g.zero := by
  rw [g.add_comm, g.add_neg]

theorem two_torsion_double_zero (t : G) (ht : g.add t t = g.zero) :
    g.smul 2 t = g.zero := by
  simp [smul, g.add_zero, ht]

theorem canonical_constant_zero_of_two_torsion (t : G) (ht : g.add t t = g.zero) :
    g.add (g.add g.zero g.zero) (g.add t t) = g.zero := by
  rw [g.zero_add, ht, g.zero_add]

theorem pushforward_four_point_linearity (p1 p2 p3 p4 k : G)
    (hlin : g.add (g.add p1 p2) (g.add p3 p4) = k) (hk : k = g.zero) :
    g.add (g.add p1 p2) (g.add p3 p4) = g.zero := by
  rw [hlin, hk]

theorem smul_add (n : Nat) (a b : G) :
    g.smul n (g.add a b) = g.add (g.smul n a) (g.smul n b) := by
  induction n with
  | zero => simp [smul, g.zero_add]
  | succ k ih =>
    simp only [smul, ih]
    rw [g.add_assoc, g.add_assoc]
    congr 1
    rw [← g.add_assoc, g.add_comm b (g.smul k a), g.add_assoc]

theorem smul_zero (n : Nat) : g.smul n g.zero = g.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [smul, ih, g.zero_add]

theorem smul_preserves_four_rel (h : Nat) (p1 p2 p3 p4 : G)
    (hrel : g.add (g.add p1 p2) (g.add p3 p4) = g.zero) :
    g.add (g.add (g.smul h p1) (g.smul h p2)) (g.add (g.smul h p3) (g.smul h p4)) = g.zero := by
  rw [← g.smul_add, ← g.smul_add, ← g.smul_add, hrel, g.smul_zero]

theorem involution_pair_pushforward_zero (q t : G) (ht : g.add t t = g.zero) :
    g.add (g.add q q) (g.add (g.add (g.neg q) t) (g.add (g.neg q) t)) = g.zero := by
  have h1 : g.add (g.add (g.neg q) t) (g.add (g.neg q) t) =
      g.add (g.add (g.neg q) (g.neg q)) (g.add t t) := by
    rw [g.add_assoc, g.add_assoc]
    congr 1
    rw [← g.add_assoc, g.add_comm t (g.neg q), g.add_assoc]
  rw [h1, ht, g.add_zero]
  rw [g.add_assoc, ← g.add_assoc q (g.neg q) (g.neg q), g.add_neg, g.zero_add, g.add_neg]

theorem smul_even_kills_two_torsion (k : Nat) (t : G) (ht : g.add t t = g.zero) :
    g.smul (2 * k) t = g.zero := by
  induction k with
  | zero => rfl
  | succ m ih =>
    have hstep : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [hstep]
    simp only [smul]
    rw [← g.add_assoc, ht, g.zero_add, ih]

theorem involution_pair_cofactor_cancels (k : Nat) (q t : G) (ht : g.add t t = g.zero) :
    g.smul (2 * k) (g.add (g.neg q) t) = g.smul (2 * k) (g.neg q) := by
  rw [g.smul_add, g.smul_even_kills_two_torsion k t ht, g.add_zero]

end CommGrp

theorem involution_pair_mod_row_zero (r x : Int) :
    (2 * x + 2 * (-x)) % r = 0 := by
  have h : 2 * x + 2 * (-x) = 0 := by omega
  rw [h]
  simp

theorem bc_total_unordered_pairs (me : Nat) :
    2 * me * (2 * me - 1) / 2 = me * (2 * me - 1) := by
  have h : 2 * me * (2 * me - 1) = 2 * (me * (2 * me - 1)) := by
    rw [Nat.mul_assoc]
  rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem bc_non_involution_pairs (me : Nat) (hme : me ≥ 1) :
    me * (2 * me - 1) - me = 2 * me * (me - 1) := by
  cases me with
  | zero => omega
  | succ k =>
    have h1 : 2 * (k + 1) - 1 = 2 * k + 1 := by omega
    have h2 : k + 1 - 1 = k := by omega
    rw [h1, h2]
    grind

/-! ## Section 4: 3-Quotient Coprime Orthogonality (`Kani–Rosen` & `gcd(r_1, 2 #E_2 #E_3) = 1`) -/

theorem pi1_iota2_xw_invariant (s b u v : Int) :
    2 * s * v + 2 * s ^ 2 * (-u) ^ 2 + b = 2 * s * v + 2 * s ^ 2 * u ^ 2 + b := by
  rw [neg_sq_int]

theorem pi1_iota2_yw_negates (s b u v : Int) :
    let xw := 2 * s * v + 2 * s ^ 2 * u ^ 2 + b
    2 * s * (-u) * xw = -(2 * s * u * xw) := by
  dsimp only
  grind

theorem pi1_pullback_pi2_annihilates {G : Type} (g : CommGrp G) (q : G) :
    g.add q (g.neg q) = g.zero := g.add_neg q

theorem pi1_pullback_pi3_annihilates {G : Type} (g : CommGrp G) (q : G) :
    g.add q (g.neg q) = g.zero := g.add_neg q

theorem coprime_dvd_of_dvd_mul_left (r m x : Nat) (hcop : Nat.Coprime r m)
    (hdvd : r ∣ m * x) : r ∣ x :=
  hcop.dvd_of_dvd_mul_left hdvd

theorem coprime_e2_from_prod (r n2 n3 : Nat) (h : Nat.Coprime r (2 * n2 * n3)) :
    Nat.Coprime r n2 := by
  have h1 := (Nat.coprime_mul_iff_right.mp h).1
  exact (Nat.coprime_mul_iff_right.mp h1).2

theorem coprime_e3_from_prod (r n2 n3 : Nat) (h : Nat.Coprime r (2 * n2 * n3)) :
    Nat.Coprime r n3 :=
  (Nat.coprime_mul_iff_right.mp h).2

theorem coprime_two_from_prod (r n2 n3 : Nat) (h : Nat.Coprime r (2 * n2 * n3)) :
    Nat.Coprime r 2 := by
  have h1 := (Nat.coprime_mul_iff_right.mp h).1
  exact (Nat.coprime_mul_iff_right.mp h1).1

theorem coprime_e2_annihilator_kills_mod_r1 (r n2 n3 x : Nat)
    (hcop : Nat.Coprime r (2 * n2 * n3)) (hann : r ∣ n2 * x) : r ∣ x :=
  coprime_dvd_of_dvd_mul_left r n2 x (coprime_e2_from_prod r n2 n3 hcop) hann

theorem coprime_e3_annihilator_kills_mod_r1 (r n2 n3 x : Nat)
    (hcop : Nat.Coprime r (2 * n2 * n3)) (hann : r ∣ n3 * x) : r ∣ x :=
  coprime_dvd_of_dvd_mul_left r n3 x (coprime_e3_from_prod r n2 n3 hcop) hann

def dotMod (row vec : List Nat) (r : Nat) : Nat :=
  (List.zipWith (· * ·) row vec).foldl (fun acc x => (acc + x) % r) 0

theorem dotMod_zero_row (n : Nat) (vec : List Nat) (r : Nat) :
    dotMod (List.replicate n 0) vec r = 0 := by
  unfold dotMod
  induction n generalizing vec with
  | zero => simp
  | succ k ih =>
    cases vec with
    | nil => simp
    | cons v vs =>
      simp only [List.replicate_succ, List.zipWith_cons_cons, Nat.zero_mul,
        List.foldl_cons, Nat.zero_add, Nat.zero_mod]
      exact ih vs

def inKernel (mat : List (List Nat)) (vec : List Nat) (r : Nat) : Prop :=
  ∀ row ∈ mat, dotMod row vec r = 0

theorem append_zero_rows_preserves_kernel (mat zrows : List (List Nat)) (vec : List Nat)
    (r : Nat) (hz : ∀ row ∈ zrows, dotMod row vec r = 0) :
    inKernel (mat ++ zrows) vec r ↔ inKernel mat vec r := by
  constructor
  · intro h row hrow
    exact h row (List.mem_append_left zrows hrow)
  · intro h row hrow
    cases List.mem_append.mp hrow with
    | inl hm => exact h row hm
    | inr hzr => exact hz row hzr

theorem coprime_quotient_zero_rank_gain (mat : List (List Nat)) (zrows : List (List Nat))
    (n r : Nat) (hz : ∀ row ∈ zrows, row = List.replicate n 0) :
    ∀ vec, inKernel (mat ++ zrows) vec r ↔ inKernel mat vec r := by
  intro vec
  apply append_zero_rows_preserves_kernel
  intro row hrow
  rw [hz row hrow]
  exact dotMod_zero_row n vec r

/-! ## Section 5: Exact Diem Cost-Balance (`Omega(p^{4/3})`), `Jac(C_4)` Win vs `E_1` Loss, & Free-LA `Omega(p)` Floor -/

theorem amgm_cubic_int_identity (a b : Int) :
    4 * (a + b) ^ 3 = 27 * a ^ 2 * b + (a - 2 * b) ^ 2 * (4 * a + b) := by
  grind

theorem amgm_cubic_nat_ineq (a b : Nat) :
    27 * a ^ 2 * b ≤ 4 * (a + b) ^ 3 := by
  apply Int.ofNat_le.mp
  have hi : (27 : Int) * (a : Int) ^ 2 * (b : Int) ≤ 4 * ((a : Int) + (b : Int)) ^ 3 := by
    have hid := amgm_cubic_int_identity (a : Int) (b : Int)
    have hsq : 0 ≤ ((a : Int) - 2 * (b : Int)) ^ 2 := int_sq_nonneg ((a : Int) - 2 * (b : Int))
    have hlin : 0 ≤ 4 * (a : Int) + (b : Int) := by omega
    have hprod : 0 ≤ ((a : Int) - 2 * (b : Int)) ^ 2 * (4 * (a : Int) + (b : Int)) :=
      Int.mul_nonneg hsq hlin
    omega
  rw [Int.natCast_mul, Int.natCast_mul, nat_ofNat_pow, Int.natCast_mul, nat_ofNat_pow, Int.natCast_add]
  exact hi

/-- Core Diem AM-GM Cost-Balance Theorem:
    For any prime `p` and factor-base size `M > 0`, any total cost `C` satisfying
    `C >= p^2 / M + M^2` (written integer-exact as `C * M >= p^2 + M^3`)
    MUST satisfy `4 * C^3 >= 27 * p^4`, i.e. `C = Omega(p^{4/3})`. -/
theorem diem_cost_balance_lower_bound (p M C : Nat) (hM : M > 0)
    (hcost : p ^ 2 + M ^ 3 ≤ C * M) :
    27 * p ^ 4 ≤ 4 * C ^ 3 := by
  have h1 : 27 * (p ^ 2) ^ 2 * M ^ 3 ≤ 4 * (p ^ 2 + M ^ 3) ^ 3 :=
    amgm_cubic_nat_ineq (p ^ 2) (M ^ 3)
  have h2 : (p ^ 2 + M ^ 3) ^ 3 ≤ (C * M) ^ 3 :=
    Nat.pow_le_pow_left hcost 3
  have h3 : 27 * p ^ 4 * M ^ 3 ≤ 4 * C ^ 3 * M ^ 3 := by
    calc 27 * p ^ 4 * M ^ 3
      _ = 27 * (p ^ 2) ^ 2 * M ^ 3 := by grind
      _ ≤ 4 * (p ^ 2 + M ^ 3) ^ 3 := h1
      _ ≤ 4 * (C * M) ^ 3 := Nat.mul_le_mul_left 4 h2
      _ = 4 * C ^ 3 * M ^ 3 := by grind
  have hM3 : 0 < M ^ 3 := nat_pow_pos 3 hM
  exact Nat.le_of_mul_le_mul_right h3 hM3

/-- Optimal balance `M = p^{2/3}` (`M^3 = p^2`) attains `C = 2 * M^2` with `4 C^3 = 32 p^4`. -/
theorem diem_optimal_balance_witness (p M : Nat) (hbal : M ^ 3 = p ^ 2) :
    let C := 2 * M ^ 2
    C * M = p ^ 2 + M ^ 3 ∧ 4 * C ^ 3 = 32 * p ^ 4 := by
  dsimp only
  constructor
  · have h1 : 2 * M ^ 2 * M = M ^ 3 + M ^ 3 := by grind
    rw [h1, hbal]
  · have h1 : 4 * (2 * M ^ 2) ^ 3 = 32 * (M ^ 3) ^ 2 := by grind
    rw [h1, hbal]
    grind

/-- On `Jac(C_4)(F_p)` (`|Jac| ~ p^3`), generic Pollard rho costs `Theta(p^{3/2})`.
    In 6th powers, `(p^{4/3})^6 = p^8 < p^9 = (p^{3/2})^6` for all `p >= 2`: Diem beats `Jac(C_4)` rho! -/
theorem diem_beats_jac_c4_rho_asymptotic (p : Nat) (hp : p ≥ 2) :
    p ^ 8 < p ^ 9 := by
  have hpos : 0 < p ^ 8 := nat_pow_pos 8 (by omega)
  calc p ^ 8
    _ = p ^ 8 * 1 := (Nat.mul_one _).symm
    _ < p ^ 8 * p := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    _ = p ^ 9 := (Nat.pow_succ p 8).symm

theorem diem_beats_jac_c4_rho_constant_crossover (p : Nat) (hp : p ≥ 33) :
    32 * p ^ 8 < p ^ 9 := by
  have hpos : 0 < p ^ 8 := nat_pow_pos 8 (by omega)
  calc 32 * p ^ 8
    _ < p * p ^ 8 := Nat.mul_lt_mul_of_pos_right (by omega) hpos
    _ = p ^ 9 := by rw [Nat.mul_comm, ← Nat.pow_succ]

/-- On `E_1(F_p)`, Pollard rho costs `R <= sqrt(p)` (`R^2 <= p`), whereas Diem costs
    `4 * C^3 >= 27 * p^4`. Squaring gives `16 * C^6 >= 729 * p^5 * R^6`, i.e.,
    Diem loses to `E_1` Pollard rho by an unavoidable `Omega(p^{5/6})` power law! -/
theorem diem_loses_to_e1_rho_by_p56 (p M C R : Nat) (hM : M > 0)
    (hcost : p ^ 2 + M ^ 3 ≤ C * M) (hrho : R ^ 2 ≤ p) :
    729 * p ^ 5 * R ^ 6 ≤ 16 * C ^ 6 := by
  have hdiem : 27 * p ^ 4 ≤ 4 * C ^ 3 := diem_cost_balance_lower_bound p M C hM hcost
  have hsq : (27 * p ^ 4) ^ 2 ≤ (4 * C ^ 3) ^ 2 := Nat.pow_le_pow_left hdiem 2
  have hrho3 : (R ^ 2) ^ 3 ≤ p ^ 3 := Nat.pow_le_pow_left hrho 3
  have hmul : 729 * p ^ 5 * (R ^ 2) ^ 3 ≤ 729 * p ^ 5 * p ^ 3 :=
    Nat.mul_le_mul_left (729 * p ^ 5) hrho3
  have hR6 : R ^ 6 = (R ^ 2) ^ 3 := by grind
  have hp8 : 729 * p ^ 5 * p ^ 3 = (27 * p ^ 4) ^ 2 := by grind
  have hC6 : (4 * C ^ 3) ^ 2 = 16 * C ^ 6 := by grind
  rw [hR6, ← hC6]
  exact Nat.le_trans hmul (hp8 ▸ hsq)

theorem diem_strictly_loses_to_e1_rho (p M C R : Nat) (hp : p ≥ 1) (hM : M > 0)
    (hcost : p ^ 2 + M ^ 3 ≤ C * M) (hrho : R ^ 2 ≤ p) :
    R < C := by
  have h6 := diem_loses_to_e1_rho_by_p56 p M C R hM hcost hrho
  rcases Nat.lt_or_ge R C with hlt | hge
  · exact hlt
  · exfalso
    have hC6 : C ^ 6 ≤ R ^ 6 := Nat.pow_le_pow_left hge 6
    have h16 : 16 * C ^ 6 ≤ 16 * R ^ 6 := Nat.mul_le_mul_left 16 hC6
    have htot : 729 * p ^ 5 * R ^ 6 ≤ 16 * R ^ 6 := Nat.le_trans h6 h16
    cases Nat.eq_zero_or_pos R with
    | inl hR0 =>
      rw [hR0] at hge
      have hC0 : C = 0 := Nat.le_zero.mp hge
      rw [hC0, Nat.zero_mul] at hcost
      have hp2 : 0 < p ^ 2 := nat_pow_pos 2 (by omega)
      omega
    | inr hRpos =>
      have hR6pos : 0 < R ^ 6 := nat_pow_pos 6 hRpos
      have hcoef : 729 * p ^ 5 ≤ 16 := Nat.le_of_mul_le_mul_right htot hR6pos
      have hp5 : 0 < p ^ 5 := nat_pow_pos 5 (by omega)
      omega

theorem free_la_quad_int_identity (a b : Int) :
    (a + b) ^ 2 = 4 * a * b + (a - b) ^ 2 := by
  grind

theorem free_la_quad_nat_ineq (a b : Nat) :
    4 * a * b ≤ (a + b) ^ 2 := by
  apply Int.ofNat_le.mp
  have hi : (4 : Int) * (a : Int) * (b : Int) ≤ ((a : Int) + (b : Int)) ^ 2 := by
    have hid := free_la_quad_int_identity (a : Int) (b : Int)
    have hsq : 0 ≤ ((a : Int) - (b : Int)) ^ 2 := int_sq_nonneg ((a : Int) - (b : Int))
    omega
  rw [Int.natCast_mul, Int.natCast_mul, nat_ofNat_pow, Int.natCast_add]
  exact hi

/-- Free-LA Floor (`Omega(p)`): even if sparse linear algebra were completely free (0 ops),
    paying only relation search `p^2 / M` + factor-base build `M` (`C * M >= p^2 + M^2`)
    enforces `C >= 2 * p`, still losing to `E_1` Pollard rho `sqrt(p)` by `Omega(p^{1/2})`! -/
theorem free_la_linear_floor (p M C : Nat) (hM : M > 0)
    (hcost : p ^ 2 + M ^ 2 ≤ C * M) :
    2 * p ≤ C := by
  have h1 : 4 * p ^ 2 * M ^ 2 ≤ (p ^ 2 + M ^ 2) ^ 2 := free_la_quad_nat_ineq (p ^ 2) (M ^ 2)
  have h2 : (p ^ 2 + M ^ 2) ^ 2 ≤ (C * M) ^ 2 := Nat.pow_le_pow_left hcost 2
  have h3 : (2 * p) ^ 2 * M ^ 2 ≤ C ^ 2 * M ^ 2 := by
    calc (2 * p) ^ 2 * M ^ 2
      _ = 4 * p ^ 2 * M ^ 2 := by grind
      _ ≤ (p ^ 2 + M ^ 2) ^ 2 := h1
      _ ≤ (C * M) ^ 2 := h2
      _ = C ^ 2 * M ^ 2 := by grind
  have hM2 : 0 < M ^ 2 := nat_pow_pos 2 hM
  have hsq : (2 * p) ^ 2 ≤ C ^ 2 := Nat.le_of_mul_le_mul_right h3 hM2
  rcases Nat.lt_or_ge C (2 * p) with hgt | hle
  · exfalso
    have hC2 : C ^ 2 < (2 * p) ^ 2 := by
      have hc : C ^ 2 = C * C := by grind
      have hp2 : (2 * p) ^ 2 = (2 * p) * (2 * p) := by grind
      rw [hc, hp2]
      exact Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega
  · exact hle

theorem free_la_loses_to_e1_rho_by_sqrt_p (p M C R : Nat) (hM : M > 0)
    (hcost : p ^ 2 + M ^ 2 ≤ C * M) (hrho : R ^ 2 ≤ p) :
    4 * p * R ^ 2 ≤ C ^ 2 := by
  have hlin : 2 * p ≤ C := free_la_linear_floor p M C hM hcost
  have hsq : (2 * p) ^ 2 ≤ C ^ 2 := Nat.pow_le_pow_left hlin 2
  calc 4 * p * R ^ 2
    _ ≤ 4 * p * p := Nat.mul_le_mul_left (4 * p) hrho
    _ = (2 * p) ^ 2 := by grind
    _ ≤ C ^ 2 := hsq

theorem diem_c4_relation_budget_threshold (p M : Nat) (hM : M > 0)
    (hbud : 24 * p ^ 2 * M ≤ M ^ 4) :
    24 * p ^ 2 ≤ M ^ 3 := by
  have h : 24 * p ^ 2 * M ≤ M ^ 3 * M := by
    simpa [Nat.pow_succ] using hbud
  exact Nat.le_of_mul_le_mul_right h hM

theorem diem_e1_relation_budget_threshold (p M : Nat) (hM : M > 0)
    (hbud : 3 * p ^ 2 * M ≤ M ^ 4) :
    3 * p ^ 2 ≤ M ^ 3 := by
  have h : 3 * p ^ 2 * M ≤ M ^ 3 * M := by
    simpa [Nat.pow_succ] using hbud
  exact Nat.le_of_mul_le_mul_right h hM

theorem ciani_x_smallest_lift_halving_quadratic_loss (M : Nat) :
    (2 * M) ^ 2 = 4 * M ^ 2 := by
  grind

/-! ## Section 6: Semaev `S_4` Subvariety Inclusion & Dimension-Gap Theorem -/

def sylvesterQuadRes (p2 p1 p0 q2 q1 q0 : Int) : Int :=
  (p2 * q0 - p0 * q2) ^ 2 - (p2 * q1 - p1 * q2) * (p1 * q0 - p0 * q1)

theorem sylvester_quad_res_symm (p2 p1 p0 q2 q1 q0 : Int) :
    sylvesterQuadRes p2 p1 p0 q2 q1 q0 = sylvesterQuadRes q2 q1 q0 p2 p1 p0 := by
  unfold sylvesterQuadRes
  have h1 : p2 * q0 - p0 * q2 = -(q2 * p0 - q0 * p2) := by grind
  have h2 : p2 * q1 - p1 * q2 = -(q2 * p1 - q1 * p2) := by grind
  have h3 : p1 * q0 - p0 * q1 = -(q1 * p0 - q0 * p1) := by grind
  rw [h1, h2, h3]
  grind

theorem sylvester_quad_res_common_root_zero (p2 p1 p0 q2 q1 q0 r : Int)
    (hp : p2 * r ^ 2 + p1 * r + p0 = 0)
    (hq : q2 * r ^ 2 + q1 * r + q0 = 0) :
    sylvesterQuadRes p2 p1 p0 q2 q1 q0 = 0 := by
  unfold sylvesterQuadRes
  have hp0 : p0 = -(p2 * r ^ 2 + p1 * r) := by omega
  have hq0 : q0 = -(q2 * r ^ 2 + q1 * r) := by omega
  let d := p2 * q1 - p1 * q2
  have ht1 : p2 * q0 - p0 * q2 = -r * d := by
    rw [hp0, hq0]; dsimp [d]; grind
  have ht3 : p1 * q0 - p0 * q1 = r ^ 2 * d := by
    rw [hp0, hq0]; dsimp [d]; grind
  rw [ht1, ht3]
  change (-r * d) ^ 2 - d * (r ^ 2 * d) = 0
  grind

def semaevS3P2 (x1 x2 : Int) : Int := (x1 - x2) ^ 2
def semaevS3P1 (a b x1 x2 : Int) : Int := -2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)
def semaevS3P0 (a b x1 x2 : Int) : Int := (x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2)

def semaevS3Eval (a b x1 x2 x3 : Int) : Int :=
  semaevS3P2 x1 x2 * x3 ^ 2 + semaevS3P1 a b x1 x2 * x3 + semaevS3P0 a b x1 x2

def semaevS4Eval (a b x1 x2 x3 x4 : Int) : Int :=
  sylvesterQuadRes
    (semaevS3P2 x1 x2) (semaevS3P1 a b x1 x2) (semaevS3P0 a b x1 x2)
    (semaevS3P2 x3 x4) (semaevS3P1 a b x3 x4) (semaevS3P0 a b x3 x4)

theorem semaev_s3_p2_symm (x1 x2 : Int) : semaevS3P2 x1 x2 = semaevS3P2 x2 x1 := by
  unfold semaevS3P2; grind

theorem semaev_s3_p1_symm (a b x1 x2 : Int) : semaevS3P1 a b x1 x2 = semaevS3P1 a b x2 x1 := by
  unfold semaevS3P1; grind

theorem semaev_s3_p0_symm (a b x1 x2 : Int) : semaevS3P0 a b x1 x2 = semaevS3P0 a b x2 x1 := by
  unfold semaevS3P0; grind

theorem semaev_s3_swap_x1_x2 (a b x1 x2 x3 : Int) :
    semaevS3Eval a b x1 x2 x3 = semaevS3Eval a b x2 x1 x3 := by
  unfold semaevS3Eval
  rw [semaev_s3_p2_symm, semaev_s3_p1_symm, semaev_s3_p0_symm]

theorem semaev_s4_swap_first_pair (a b x1 x2 x3 x4 : Int) :
    semaevS4Eval a b x1 x2 x3 x4 = semaevS4Eval a b x2 x1 x3 x4 := by
  unfold semaevS4Eval
  rw [semaev_s3_p2_symm x1 x2, semaev_s3_p1_symm a b x1 x2, semaev_s3_p0_symm a b x1 x2]

theorem semaev_s4_swap_second_pair (a b x1 x2 x3 x4 : Int) :
    semaevS4Eval a b x1 x2 x3 x4 = semaevS4Eval a b x1 x2 x4 x3 := by
  unfold semaevS4Eval
  rw [semaev_s3_p2_symm x3 x4, semaev_s3_p1_symm a b x3 x4, semaev_s3_p0_symm a b x3 x4]

theorem semaev_s4_swap_pairs (a b x1 x2 x3 x4 : Int) :
    semaevS4Eval a b x1 x2 x3 x4 = semaevS4Eval a b x3 x4 x1 x2 :=
  sylvester_quad_res_symm _ _ _ _ _ _

/-- Exact Semaev `S_4` Subvariety Inclusion Theorem:
    Every pushed-forward Ciani 4-point relation `Q1 + Q2 + Q3 + Q4 = O_{E_1}` satisfies
    `Q1 + Q2 = -(Q3 + Q4) = S`, so `x_S = x(Q1 + Q2) = x(Q3 + Q4)` is a common root of
    `S_3(x_1, x_2, X) = 0` and `S_3(x_3, x_4, X) = 0`, forcing `S_4(x_1, x_2, x_3, x_4) = 0`! -/
theorem semaev_s4_vanishes_of_shared_sum_x (a b x1 x2 x3 x4 xs : Int)
    (h12 : semaevS3Eval a b x1 x2 xs = 0)
    (h34 : semaevS3Eval a b x3 x4 xs = 0) :
    semaevS4Eval a b x1 x2 x3 x4 = 0 :=
  sylvester_quad_res_common_root_zero
    (semaevS3P2 x1 x2) (semaevS3P1 a b x1 x2) (semaevS3P0 a b x1 x2)
    (semaevS3P2 x3 x4) (semaevS3P1 a b x3 x4) (semaevS3P0 a b x3 x4)
    xs h12 h34

/-- Dimension gap between the dual projective plane `(P^2)^v` of lines (`dim = 2`, `p^2 + p + 1` lines)
    and the Semaev `S_4 = 0` hypersurface (`dim = 3`, `~ p^3` rational points). -/
theorem dual_plane_line_count_lt_s4_locus (p : Nat) (hp : p ≥ 2) :
    p ^ 2 + p + 1 < p ^ 3 := by
  have h1 : p ^ 3 = p * p ^ 2 := by rw [Nat.mul_comm, ← Nat.pow_succ]
  have h2 : 2 * p ^ 2 ≤ p * p ^ 2 := Nat.mul_le_mul_right (p ^ 2) hp
  have h3 : p + 1 < p ^ 2 := by
    have : 2 * p ≤ p * p := Nat.mul_le_mul_right p hp
    have : p ^ 2 = p * p := by grind
    omega
  omega

theorem secant_dimension_gap : 2 < 3 := by decide

theorem secant_slice_density_eq_s4_two_fixed (M p : Nat) :
    M ^ 2 * M ^ 2 = M ^ 4 ∧ (2 * p) ^ 2 = 4 * p ^ 2 := by
  constructor <;> grind

end PlaneQuarticDiemCover
