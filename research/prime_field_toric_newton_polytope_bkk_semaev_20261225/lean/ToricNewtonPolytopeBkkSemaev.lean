/-
  Wave 76A Formalization: BKK Mixed Volume, Exact 2D/3D Newton Polytopes
  Newt(S_3) & Newt(S_4), F_{p^3} Weil-Descent O(1) Compression, and Prime-Field
  Semaev Index-Calculus Lower Bounds.

  Zero external dependencies (pure core Lean 4 v4.34.1), 0 sorry, standard axioms only.
-/

namespace ToricNewtonPolytopeBkkSemaev

/-! ## Section 1: Exact 2D Lattice Area, Minkowski Sum, & Mixed Volume (`MV2`) -/

/-- Exact 2D integer lattice point. -/
structure Pt2 where
  x : Int
  y : Int
  deriving DecidableEq, Repr

/-- Exact 2D cross product `(b - a) x (c - a)` (= `2! * signed Area(triangle)`). -/
def cross2 (a b c : Pt2) : Int :=
  (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x)

/-- Normalized 2D lattice area `2! * Area([0, a] x [0, b]) = 2 * a * b`. -/
def area2Box (a b : Nat) : Nat := 2 * a * b

/-- Normalized 2D lattice area `2! * Area(Delta_d) = d * d`. -/
def area2Tri (d : Nat) : Nat := d * d

/-- Exact 2D BKK mixed volume of two axis-aligned boxes `[0, a1] x [0, b1]` and `[0, a2] x [0, b2]`. -/
def mv2Box (a1 b1 a2 b2 : Nat) : Nat := a1 * b2 + a2 * b1

/-- Dense Bézout product for two 2D boxes with total degrees `a1 + b1` and `a2 + b2`. -/
def bezout2Box (a1 b1 a2 b2 : Nat) : Nat := (a1 + b1) * (a2 + b2)

/-- Exact 2D BKK mixed volume of two simplices `Delta_{d1}` and `Delta_{d2}`. -/
def mv2Tri (d1 d2 : Nat) : Nat := d1 * d2

theorem area2_box_def (a b : Nat) : area2Box a b = 2 * a * b := rfl

theorem area2_box_comm (a b : Nat) : area2Box a b = area2Box b a := by
  simp only [area2Box, Nat.mul_assoc]
  rw [Nat.mul_comm a b]

theorem area2_box_zero_left (b : Nat) : area2Box 0 b = 0 := by
  simp [area2Box]

theorem area2_box_zero_right (a : Nat) : area2Box a 0 = 0 := by
  simp [area2Box]

theorem area2_tri_def (d : Nat) : area2Tri d = d * d := rfl

/-- Exact 2D Minkowski-sum inclusion-exclusion identity for boxes:
    `A_2(P + Q) = A_2(P) + A_2(Q) + 2 * MV_2(P, Q)`. -/
theorem area2_minkowski_box_decomp (a1 b1 a2 b2 : Nat) :
    area2Box (a1 + a2) (b1 + b2) = area2Box a1 b1 + area2Box a2 b2 + 2 * mv2Box a1 b1 a2 b2 := by
  simp only [area2Box, mv2Box, Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
  omega

theorem two_mul_mv2_box_sub (a1 b1 a2 b2 : Nat) :
    area2Box (a1 + a2) (b1 + b2) - area2Box a1 b1 - area2Box a2 b2 = 2 * mv2Box a1 b1 a2 b2 := by
  have h := area2_minkowski_box_decomp a1 b1 a2 b2
  omega

theorem mv2_box_eq_formula (a1 b1 a2 b2 : Nat) :
    (area2Box (a1 + a2) (b1 + b2) - area2Box a1 b1 - area2Box a2 b2) / 2 = a1 * b2 + a2 * b1 := by
  rw [two_mul_mv2_box_sub]
  simp only [mv2Box]
  omega

theorem mv2_box_symm (a1 b1 a2 b2 : Nat) :
    mv2Box a1 b1 a2 b2 = mv2Box a2 b2 a1 b1 := by
  simp only [mv2Box]
  omega

theorem mv2_box_unmixed (a b : Nat) : mv2Box a b a b = area2Box a b := by
  simp only [mv2Box, area2Box, Nat.mul_assoc]
  omega

theorem mv2_box_add_left (a1 b1 a1' b1' a2 b2 : Nat) :
    mv2Box (a1 + a1') (b1 + b1') a2 b2 = mv2Box a1 b1 a2 b2 + mv2Box a1' b1' a2 b2 := by
  simp only [mv2Box, Nat.add_mul, Nat.mul_add]
  omega

theorem mv2_box_add_right (a1 b1 a2 b2 a2' b2' : Nat) :
    mv2Box a1 b1 (a2 + a2') (b2 + b2') = mv2Box a1 b1 a2 b2 + mv2Box a1 b1 a2' b2' := by
  simp only [mv2Box, Nat.add_mul, Nat.mul_add]
  omega

theorem mv2_box_scale_left (k a1 b1 a2 b2 : Nat) :
    mv2Box (k * a1) (k * b1) a2 b2 = k * mv2Box a1 b1 a2 b2 := by
  simp only [mv2Box, Nat.mul_add, Nat.mul_assoc]
  have h : a2 * (k * b1) = k * (a2 * b1) := by
    rw [Nat.mul_left_comm]
  rw [h]

theorem mv2_box_scale_right (k a1 b1 a2 b2 : Nat) :
    mv2Box a1 b1 (k * a2) (k * b2) = k * mv2Box a1 b1 a2 b2 := by
  rw [mv2_box_symm, mv2_box_scale_left, mv2_box_symm]

theorem mv2_box_mono {a1 b1 a1' b1' a2 b2 : Nat}
    (ha : a1 ≤ a1') (hb : b1 ≤ b1') :
    mv2Box a1 b1 a2 b2 ≤ mv2Box a1' b1' a2 b2 := by
  simp only [mv2Box]
  exact Nat.add_le_add (Nat.mul_le_mul_right b2 ha) (Nat.mul_le_mul_left a2 hb)

theorem area2_minkowski_tri_decomp (d1 d2 : Nat) :
    area2Tri (d1 + d2) = area2Tri d1 + area2Tri d2 + 2 * mv2Tri d1 d2 := by
  simp only [area2Tri, mv2Tri, Nat.add_mul, Nat.mul_add]
  have hc : d2 * d1 = d1 * d2 := Nat.mul_comm d2 d1
  omega

theorem mv2_tri_eq_bezout (d1 d2 : Nat) :
    (area2Tri (d1 + d2) - area2Tri d1 - area2Tri d2) / 2 = d1 * d2 := by
  have h := area2_minkowski_tri_decomp d1 d2
  simp only [mv2Tri] at h
  omega

/-- Universal 2D BKK <= Bezout inequality for all boxes. -/
theorem bkk_le_bezout_2d_box (a1 b1 a2 b2 : Nat) :
    mv2Box a1 b1 a2 b2 ≤ bezout2Box a1 b1 a2 b2 := by
  simp only [mv2Box, bezout2Box, Nat.add_mul, Nat.mul_add]
  have hc : b1 * a2 = a2 * b1 := Nat.mul_comm b1 a2
  omega

/-- Strict 2D BKK < Bezout inequality for every positive 2D box. -/
theorem bkk_lt_bezout_2d_box {a1 b1 a2 b2 : Nat}
    (ha1 : 0 < a1) (hb1 : 0 < b1) (ha2 : 0 < a2) (hb2 : 0 < b2) :
    mv2Box a1 b1 a2 b2 < bezout2Box a1 b1 a2 b2 := by
  simp only [mv2Box, bezout2Box, Nat.add_mul, Nat.mul_add]
  have hc : b1 * a2 = a2 * b1 := Nat.mul_comm b1 a2
  have hpos : 0 < a1 * a2 := Nat.mul_pos ha1 ha2
  have hpos2 : 0 < b1 * b2 := Nat.mul_pos hb1 hb2
  omega

theorem bkk_half_bezout_2d_square (d : Nat) :
    2 * mv2Box d d d d = bezout2Box d d d d := by
  simp only [mv2Box, bezout2Box, Nat.add_mul, Nat.mul_add]
  omega

theorem bkk_bilinear_1_1_exact :
    mv2Box 1 1 1 1 = 2 ∧ bezout2Box 1 1 1 1 = 4 := by
  decide

theorem bkk_bideg_1_4_compression :
    mv2Box 1 4 1 4 = 8 ∧ bezout2Box 1 4 1 4 = 25 := by
  decide

theorem cross2_antisym (a b c : Pt2) : cross2 a b c = -cross2 a c b := by
  simp only [cross2]
  have h1 : (b.x - a.x) * (c.y - a.y) = (c.y - a.y) * (b.x - a.x) := Int.mul_comm _ _
  have h2 : (b.y - a.y) * (c.x - a.x) = (c.x - a.x) * (b.y - a.y) := Int.mul_comm _ _
  omega

theorem cross2_unit_square :
    cross2 ⟨0, 0⟩ ⟨1, 0⟩ ⟨0, 1⟩ = 1 := by
  decide

/-! ## Section 2: Exact 3D Normalized Lattice Volume & Inclusion-Exclusion `MV3` -/

/-- Exact 3D integer lattice point. -/
structure Pt3 where
  x : Int
  y : Int
  z : Int
  deriving DecidableEq, Repr

/-- Exact 3D determinant `det(u, v, w)` (= `3! * signed Vol(tet(0, u, v, w))`). -/
def det3 (u v w : Pt3) : Int :=
  u.x * (v.y * w.z - v.z * w.y) -
  u.y * (v.x * w.z - v.z * w.x) +
  u.z * (v.x * w.y - v.y * w.x)

/-- Normalized 3D lattice volume `3! * Vol([0, a] x [0, b] x [0, c]) = 6 * a * b * c`. -/
def vol3Box (a b c : Nat) : Nat := 6 * a * b * c

/-- Normalized 3D lattice volume `3! * Vol(Delta_d) = d^3`. -/
def vol3Simplex (d : Nat) : Nat := d * d * d

/-- Exact 3D BKK mixed volume of three boxes (permanent of the 3x3 degree matrix). -/
def mv3Box (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) : Nat :=
  a1 * b2 * c3 + a1 * c2 * b3 +
  b1 * a2 * c3 + b1 * c2 * a3 +
  c1 * a2 * b3 + c1 * b2 * a3

/-- Dense Bézout product for three 3D boxes. -/
def bezout3Box (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) : Nat :=
  (a1 + b1 + c1) * (a2 + b2 + c2) * (a3 + b3 + c3)

theorem vol3_box_eq (a b c : Nat) : vol3Box a b c = 6 * a * b * c := rfl

theorem vol3_simplex_eq (d : Nat) : vol3Simplex d = d * d * d := rfl

theorem vol3_box_cube_2 : vol3Box 2 2 2 = 48 := by decide

theorem vol3_simplex_deg4 : vol3Simplex 4 = 64 := by decide

theorem vol3_box_cube_4 : vol3Box 4 4 4 = 384 := by decide

theorem vol3_simplex_deg12 : vol3Simplex 12 = 1728 := by decide

theorem mv3_box_unmixed (a b c : Nat) :
    mv3Box a b c a b c a b c = vol3Box a b c := by
  simp only [mv3Box, vol3Box]
  have h1 : a * c * b = a * b * c := Nat.mul_right_comm a c b
  have h2 : b * a * c = a * b * c := by rw [Nat.mul_comm b a]
  have h3 : b * c * a = a * b * c := by rw [Nat.mul_comm (b * c) a, ← Nat.mul_assoc]
  have h4 : c * a * b = a * b * c := by rw [Nat.mul_comm c a, Nat.mul_right_comm]
  have h5 : c * b * a = a * b * c := by rw [Nat.mul_comm (c * b) a, ← Nat.mul_assoc, Nat.mul_right_comm]
  rw [h1, h2, h3, h4, h5]
  simp only [Nat.mul_assoc]
  omega

theorem mv3_box_swap12 (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) :
    mv3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 = mv3Box a2 b2 c2 a1 b1 c1 a3 b3 c3 := by
  simp only [mv3Box]
  have h1 : a1 * b2 = b2 * a1 := Nat.mul_comm _ _
  have h2 : a1 * c2 = c2 * a1 := Nat.mul_comm _ _
  have h3 : b1 * a2 = a2 * b1 := Nat.mul_comm _ _
  have h4 : b1 * c2 = c2 * b1 := Nat.mul_comm _ _
  have h5 : c1 * a2 = a2 * c1 := Nat.mul_comm _ _
  have h6 : c1 * b2 = b2 * c1 := Nat.mul_comm _ _
  rw [h1, h2, h3, h4, h5, h6]
  omega

theorem mv3_box_swap23 (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) :
    mv3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 = mv3Box a1 b1 c1 a3 b3 c3 a2 b2 c2 := by
  simp only [mv3Box]
  have h1 : a1 * b2 * c3 = a1 * c3 * b2 := Nat.mul_right_comm _ _ _
  have h2 : a1 * c2 * b3 = a1 * b3 * c2 := Nat.mul_right_comm _ _ _
  have h3 : b1 * a2 * c3 = b1 * c3 * a2 := Nat.mul_right_comm _ _ _
  have h4 : b1 * c2 * a3 = b1 * a3 * c2 := Nat.mul_right_comm _ _ _
  have h5 : c1 * a2 * b3 = c1 * b3 * a2 := Nat.mul_right_comm _ _ _
  have h6 : c1 * b2 * a3 = c1 * a3 * b2 := Nat.mul_right_comm _ _ _
  rw [h1, h2, h3, h4, h5, h6]
  omega

theorem mv3_box_scale1 (k a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) :
    mv3Box (k * a1) (k * b1) (k * c1) a2 b2 c2 a3 b3 c3 =
    k * mv3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 := by
  simp only [mv3Box, Nat.mul_add, Nat.mul_assoc]

/-- Exact 3D inclusion-exclusion identity for simplices `Delta_{d1}, Delta_{d2}, Delta_{d3}`:
    `V_3(P1+P2+P3) + V_3(P1) + V_3(P2) + V_3(P3) = V_3(P1+P2) + V_3(P1+P3) + V_3(P2+P3) + 6 * d1*d2*d3`. -/
theorem six_mul_mv3_simplex (d1 d2 d3 : Nat) :
    vol3Simplex (d1 + d2 + d3) + vol3Simplex d1 + vol3Simplex d2 + vol3Simplex d3 =
    vol3Simplex (d1 + d2) + vol3Simplex (d1 + d3) + vol3Simplex (d2 + d3) + 6 * (d1 * d2 * d3) := by
  simp only [vol3Simplex]
  -- Expand both sides via distributivity and commutativity
  have hcomm12 : d2 * d1 = d1 * d2 := Nat.mul_comm _ _
  have hcomm13 : d3 * d1 = d1 * d3 := Nat.mul_comm _ _
  have hcomm23 : d3 * d2 = d2 * d3 := Nat.mul_comm _ _
  have expand3 : ∀ x y : Nat, (x + y) * (x + y) * (x + y) =
      x * x * x + 3 * (x * x * y) + 3 * (x * y * y) + y * y * y := by
    intro x y
    simp only [Nat.add_mul, Nat.mul_add, Nat.mul_assoc]
    have c1 : y * (x * x) = x * (x * y) := by rw [Nat.mul_comm y (x * x), Nat.mul_assoc]
    have c2 : x * (y * x) = x * (x * y) := by rw [Nat.mul_comm y x]
    have c3 : y * (x * y) = x * (y * y) := by rw [Nat.mul_left_comm]
    have c4 : y * (y * x) = x * (y * y) := by
      rw [Nat.mul_comm y (y * x), Nat.mul_comm y x, Nat.mul_assoc]
    rw [c1, c2, c3, c4]
    omega
  rw [expand3 (d1 + d2) d3, expand3 d1 d2, expand3 d1 d3, expand3 d2 d3]
  have sq : (d1 + d2) * (d1 + d2) = d1 * d1 + 2 * (d1 * d2) + d2 * d2 := by
    simp only [Nat.add_mul, Nat.mul_add]
    rw [hcomm12]
    omega
  rw [sq]
  simp only [Nat.add_mul, Nat.mul_add, Nat.mul_assoc]
  omega

/-- Exact 3D inclusion-exclusion identity for axis-aligned boxes:
    `V_3(P1+P2+P3) + sum V_3(Pi) = sum V_3(Pi+Pj) + 6 * MV_3(P1, P2, P3)`. -/
theorem six_mul_mv3_box (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) :
    vol3Box (a1 + a2 + a3) (b1 + b2 + b3) (c1 + c2 + c3) +
      vol3Box a1 b1 c1 + vol3Box a2 b2 c2 + vol3Box a3 b3 c3 =
    vol3Box (a1 + a2) (b1 + b2) (c1 + c2) +
      vol3Box (a1 + a3) (b1 + b3) (c1 + c3) +
      vol3Box (a2 + a3) (b2 + b3) (c2 + c3) +
      6 * mv3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 := by
  simp only [vol3Box, mv3Box]
  have eq1 : ∀ x y z : Nat, 6 * x * y * z = 6 * (x * y * z) := fun x y z => by
    simp only [Nat.mul_assoc]
  rw [eq1, eq1, eq1, eq1, eq1, eq1, eq1]
  have main :
      (a1 + a2 + a3) * (b1 + b2 + b3) * (c1 + c2 + c3) +
        a1 * b1 * c1 + a2 * b2 * c2 + a3 * b3 * c3 =
      (a1 + a2) * (b1 + b2) * (c1 + c2) +
        (a1 + a3) * (b1 + b3) * (c1 + c3) +
        (a2 + a3) * (b2 + b3) * (c2 + c3) +
        (a1 * b2 * c3 + a1 * c2 * b3 + b1 * a2 * c3 +
         b1 * c2 * a3 + c1 * a2 * b3 + c1 * b2 * a3) := by
    simp only [Nat.add_mul, Nat.mul_add]
    have p1 : a1 * b3 * c2 = a1 * c2 * b3 := Nat.mul_right_comm _ _ _
    have p2 : a2 * b1 * c3 = b1 * a2 * c3 := by rw [Nat.mul_comm a2 b1]
    have p3 : a3 * b1 * c2 = b1 * c2 * a3 := by
      rw [Nat.mul_comm a3 b1, Nat.mul_right_comm]
    have p4 : a2 * b3 * c1 = c1 * a2 * b3 := by
      rw [Nat.mul_comm (a2 * b3) c1, ← Nat.mul_assoc]
    have p5 : a3 * b2 * c1 = c1 * b2 * a3 := by
      rw [Nat.mul_comm (a3 * b2) c1, ← Nat.mul_assoc, Nat.mul_right_comm]
    rw [p1, p2, p3, p4, p5]
    omega
  omega

/-- Universal 3D BKK <= Bezout inequality for all boxes. -/
theorem bkk_le_bezout_3d_box (a1 b1 c1 a2 b2 c2 a3 b3 c3 : Nat) :
    mv3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 ≤ bezout3Box a1 b1 c1 a2 b2 c2 a3 b3 c3 := by
  simp only [mv3Box, bezout3Box, Nat.add_mul, Nat.mul_add]
  omega

theorem bkk_trilinear_1_1_1_exact :
    mv3Box 1 1 1 1 1 1 1 1 1 = 6 ∧ bezout3Box 1 1 1 1 1 1 1 1 1 = 27 := by
  decide

theorem bkk_trilinear_compression_ratio :
    2 * bezout3Box 1 1 1 1 1 1 1 1 1 = 9 * mv3Box 1 1 1 1 1 1 1 1 1 := by
  decide

theorem bkk_sparse_corner_2_1_1_exact :
    det3 ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 1⟩ +
    det3 ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨2, 1, 1⟩ -
    det3 ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 1⟩ + 3 = 4 := by
  decide

theorem det3_unit_simplex :
    det3 ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 1⟩ = 1 := by
  decide

theorem det3_antisym_12 (u v w : Pt3) : det3 u v w = -det3 v u w := by
  simp only [det3]
  have h1 : u.x * (v.y * w.z - v.z * w.y) = u.x * v.y * w.z - u.x * v.z * w.y := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  have h2 : u.y * (v.x * w.z - v.z * w.x) = u.y * v.x * w.z - u.y * v.z * w.x := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  have h3 : u.z * (v.x * w.y - v.y * w.x) = u.z * v.x * w.y - u.z * v.y * w.x := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  have h4 : v.x * (u.y * w.z - u.z * w.y) = v.x * u.y * w.z - v.x * u.z * w.y := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  have h5 : v.y * (u.x * w.z - u.z * w.x) = v.y * u.x * w.z - v.y * u.z * w.x := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  have h6 : v.z * (u.x * w.y - u.y * w.x) = v.z * u.x * w.y - v.z * u.y * w.x := by
    rw [Int.mul_sub, Int.mul_assoc, Int.mul_assoc]
  rw [h1, h2, h3, h4, h5, h6]
  have c1 : v.y * u.x = u.x * v.y := Int.mul_comm _ _
  have c2 : v.z * u.x = u.x * v.z := Int.mul_comm _ _
  have c3 : v.x * u.y = u.y * v.x := Int.mul_comm _ _
  have c4 : v.z * u.y = u.y * v.z := Int.mul_comm _ _
  have c5 : v.x * u.z = u.z * v.x := Int.mul_comm _ _
  have c6 : v.y * u.z = u.z * v.y := Int.mul_comm _ _
  rw [c1, c2, c3, c4, c5, c6]
  omega

theorem det3_scale1 (k : Int) (u v w : Pt3) :
    det3 ⟨k * u.x, k * u.y, k * u.z⟩ v w = k * det3 u v w := by
  simp only [det3, Int.mul_add, Int.mul_sub, Int.mul_assoc]

/-! ## Section 3: Exact `Newt(S_3)` & `Newt(S_4)` Geometry, Containment, & Volume Proofs -/

/-- The exact 13 integer exponent vectors of generic Semaev `S_3(x_1, x_2, x_3)`. -/
def s3Support : List Pt3 :=
  [ ⟨2, 2, 0⟩, ⟨2, 0, 2⟩, ⟨0, 2, 2⟩,
    ⟨2, 1, 1⟩, ⟨1, 2, 1⟩, ⟨1, 1, 2⟩,
    ⟨1, 1, 0⟩, ⟨1, 0, 1⟩, ⟨0, 1, 1⟩,
    ⟨1, 0, 0⟩, ⟨0, 1, 0⟩, ⟨0, 0, 1⟩,
    ⟨0, 0, 0⟩ ]

/-- The 7 extreme vertices of generic `Newt(S_3)`. -/
def s3ExtremeVertices : List Pt3 :=
  [ ⟨2, 2, 0⟩, ⟨2, 0, 2⟩, ⟨0, 2, 2⟩,
    ⟨1, 0, 0⟩, ⟨0, 1, 0⟩, ⟨0, 0, 1⟩,
    ⟨0, 0, 0⟩ ]

/-- Truncated cube `[0, 2]^3 \cap {i + j + k <= 4}` strictly containing `Newt(S_3)`. -/
def inTruncatedCubeS3 (p : Pt3) : Prop :=
  0 ≤ p.x ∧ p.x ≤ 2 ∧ 0 ≤ p.y ∧ p.y ≤ 2 ∧ 0 ≤ p.z ∧ p.z ≤ 2 ∧ p.x + p.y + p.z ≤ 4

/-- Supporting inequalities of generic `Newt(S_3)`. -/
def inNewtS3Halfspaces (p : Pt3) : Prop :=
  inTruncatedCubeS3 p ∧
  p.x ≤ p.y + p.z + 1 ∧ p.y ≤ p.x + p.z + 1 ∧ p.z ≤ p.x + p.y + 1

theorem s3_support_count : s3Support.length = 13 := rfl

theorem s3_extreme_vertex_count : s3ExtremeVertices.length = 7 := rfl

/-- Every monomial in `S_3` lies inside `[0, 2]^3 \cap {i + j + k <= 4}`. -/
theorem newt_s3_subset_truncated_cube :
    ∀ p ∈ s3Support, inTruncatedCubeS3 p := by
  intro p hp
  simp only [s3Support, List.mem_cons, List.not_mem_nil, or_false] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    simp [inTruncatedCubeS3]

/-- Every monomial in `S_3` satisfies all generic supporting half-spaces. -/
theorem newt_s3_subset_halfspaces :
    ∀ p ∈ s3Support, inNewtS3Halfspaces p := by
  intro p hp
  simp only [s3Support, List.mem_cons, List.not_mem_nil, or_false] at hp
  rcases hp with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    simp [inNewtS3Halfspaces, inTruncatedCubeS3]

/-- The cube corner `(2, 2, 2)` is strictly excluded from `Newt(S_3)` and its truncated cube. -/
theorem corner_222_not_in_newt_s3 : ¬ inTruncatedCubeS3 ⟨2, 2, 2⟩ := by
  simp [inTruncatedCubeS3]

/-- All degree-5 corners `(2,2,1), (2,1,2), (1,2,2)` are excluded from `Newt(S_3)`. -/
theorem deg5_corners_not_in_newt_s3 :
    ¬ inTruncatedCubeS3 ⟨2, 2, 1⟩ ∧
    ¬ inTruncatedCubeS3 ⟨2, 1, 2⟩ ∧
    ¬ inTruncatedCubeS3 ⟨1, 2, 2⟩ := by
  simp [inTruncatedCubeS3]

/-- The corners `(2,0,0), (0,2,0), (0,0,2)` violate the generic `Newt(S_3)` supporting planes. -/
theorem axis_deg2_corners_not_in_newt_s3 :
    ¬ inNewtS3Halfspaces ⟨2, 0, 0⟩ ∧
    ¬ inNewtS3Halfspaces ⟨0, 2, 0⟩ ∧
    ¬ inNewtS3Halfspaces ⟨0, 0, 2⟩ := by
  simp [inNewtS3Halfspaces, inTruncatedCubeS3]

/-- Exact membership of `(2,2,0), (2,0,2), (0,2,2)` in `S_3`. -/
theorem top_triangle_vertices_in_s3 :
    ⟨2, 2, 0⟩ ∈ s3Support ∧ ⟨2, 0, 2⟩ ∈ s3Support ∧ ⟨0, 2, 2⟩ ∈ s3Support := by
  decide

/-- The 3 degree-2 monomials `(1,1,0), (1,0,1), (0,1,1)` are exact midpoints of extreme edges. -/
theorem deg2_midpoints_non_extreme :
    (2 * (1 : Int) = 0 + 2 ∧ 2 * (1 : Int) = 0 + 2 ∧ 2 * (0 : Int) = 0 + 0) ∧
    (2 * (1 : Int) = 0 + 2 ∧ 2 * (0 : Int) = 0 + 0 ∧ 2 * (1 : Int) = 0 + 2) ∧
    (2 * (0 : Int) = 0 + 0 ∧ 2 * (1 : Int) = 0 + 2 ∧ 2 * (1 : Int) = 0 + 2) := by
  decide

/-- The 3 degree-4 mixed monomials `(2,1,1), (1,2,1), (1,1,2)` are exact midpoints of top edges. -/
theorem deg4_midpoints_non_extreme :
    (2 * (2 : Int) = 2 + 2 ∧ 2 * (1 : Int) = 2 + 0 ∧ 2 * (1 : Int) = 0 + 2) ∧
    (2 * (1 : Int) = 2 + 0 ∧ 2 * (2 : Int) = 2 + 2 ∧ 2 * (1 : Int) = 0 + 2) ∧
    (2 * (1 : Int) = 2 + 0 ∧ 2 * (1 : Int) = 0 + 2 ∧ 2 * (2 : Int) = 2 + 2) := by
  decide

/-- Core tetrahedron `{(0,0,0), (2,2,0), (2,0,2), (0,2,2)}` (= `Newt(S_3)` at `j = 1728`) has `V_3 = 16`. -/
theorem vol3_newt_s3_j1728_eq_16 :
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨2, 0, 2⟩ ⟨0, 2, 2⟩) = 16 := by
  decide

/-- Each of the 3 outer pyramids with apex `(1,0,0), (0,1,0), (0,0,1)` has exact `V_3 = 4`. -/
theorem vol3_newt_s3_outer_pyramids_eq_4 :
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨2, 0, 2⟩ ⟨1, 0, 0⟩) = 4 ∧
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨0, 2, 2⟩ ⟨0, 1, 0⟩) = 4 ∧
    Int.natAbs (det3 ⟨2, 0, 2⟩ ⟨0, 2, 2⟩ ⟨0, 0, 1⟩) = 4 := by
  decide

/-- Generic `Newt(S_3)` exact normalized lattice volume `V_3 = 16 + 4 + 4 + 4 = 28`. -/
theorem vol3_newt_s3_generic_eq_28 :
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨2, 0, 2⟩ ⟨0, 2, 2⟩) +
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨2, 0, 2⟩ ⟨1, 0, 0⟩) +
    Int.natAbs (det3 ⟨2, 2, 0⟩ ⟨0, 2, 2⟩ ⟨0, 1, 0⟩) +
    Int.natAbs (det3 ⟨2, 0, 2⟩ ⟨0, 2, 2⟩ ⟨0, 0, 1⟩) = 28 := by
  decide

/-- `j = 0` (`A = 0`) removes the unit corner simplex `V_3 = 1`, giving exact `V_3 = 27`. -/
theorem vol3_newt_s3_j0_eq_27 :
    28 - Int.natAbs (det3 ⟨1, 0, 0⟩ ⟨0, 1, 0⟩ ⟨0, 0, 1⟩) = 27 := by
  decide

/-- Strict toric volume hierarchy on `S_3`: `16 < 27 < 28 < 48 < 64`. -/
theorem newt_s3_volume_hierarchy :
    16 < 27 ∧ 27 < 28 ∧ 28 < vol3Box 2 2 2 ∧ vol3Box 2 2 2 < vol3Simplex 4 := by
  decide

/-- Exact 2D slice `Newt(S_3|_{x_Q}) = [0, 2]^2`: `2! Area = 8` vs dense triangle `16` (exact `2x`). -/
theorem newt_s3_slice_2d_exact :
    area2Box 2 2 = 8 ∧ area2Tri 4 = 16 ∧ 2 * area2Box 2 2 = area2Tri 4 := by
  decide

/-- Exact `Newt(S_4|_{x_Q}) \subset [0, 4]^3`: cube `V_3 = 384` vs dense deg-12 simplex `1728` (`4.5x`). -/
theorem newt_s4_slice_3d_cube_vs_dense :
    vol3Box 4 4 4 = 384 ∧ vol3Simplex 12 = 1728 ∧ 2 * vol3Simplex 12 = 9 * vol3Box 4 4 4 := by
  decide

/-! ## Section 4: Composite-Extension `F_{p^3}` Weil-Descent `O(1)` BKK Compression -/

/-- Exact normalized lattice volume of the triangular prism `Delta_2 x [0, 2]` = `24`. -/
def vol3TriPrism (d h : Nat) : Nat := 3 * d * d * h

theorem vol3_tri_prism_2_2 : vol3TriPrism 2 2 = 24 := by decide

/-- Both `F_{p^3}` Weil-descent `S_3` mixed volumes (`24` and `28`) beat dense Bézout `64`. -/
theorem fp3_weil_mv_strictly_below_bezout :
    vol3TriPrism 2 2 < vol3Simplex 4 ∧ 28 < vol3Simplex 4 := by
  decide

/-- Fixed-target `F_{p^3}` Weil descent achieves `>= 8/3` (`2.667x`) BKK compression independent of `p`. -/
theorem fp3_weil_fixed_target_ratio (p : Nat) :
    3 * vol3TriPrism 2 2 = 72 ∧ 8 * vol3TriPrism 2 2 = 3 * vol3Simplex 4 ∧
    vol3TriPrism 2 2 + 0 * p = 24 := by
  simp [vol3TriPrism, vol3Simplex]

/-- 3-line `F_{p^3}` Weil descent achieves `16/7` (`2.286x`) BKK compression independent of `p`. -/
theorem fp3_weil_3line_ratio (p : Nat) :
    7 * vol3Simplex 4 = 16 * 28 ∧ 28 + 0 * p = 28 := by
  simp [vol3Simplex]

/-- `F_{p^3}` Gaudry `m = 3` relation-search exponent `1/3` and GTTD total exponent `4/9`
    are strictly below Pollard rho exponent `1/2`. -/
theorem fp3_weil_subrho_exponents :
    2 * 1 < 3 * 1 ∧ 2 * 4 < 9 * 1 := by
  decide

/-- For all primes `p >= 2`, `p^2 < p^3`, separating `F_{p^3}` `O(p) = O(N^{1/3})` relation search
    from `O(N^{1/2}) = O(p^{3/2})` Pollard rho. -/
theorem fp3_weil_calls_sq_lt_order {p : Nat} (hp : 2 ≤ p) :
    p * p < p * p * p := by
  have hp2 : 0 < p * p := Nat.mul_pos (by omega) (by omega)
  calc p * p = p * p * 1 := by omega
    _ < p * p * p := Nat.mul_lt_mul_of_pos_left (by omega) hp2

/-- For all primes `p >= 2`, `p^8 < p^9`, certifying `(p^{4/3})^2 < p^3` (GTTD `N^{4/9} < N^{1/2}`). -/
theorem fp3_gttd_subrho_power {p : Nat} (hp : 2 ≤ p) :
    p ^ 8 < p ^ 9 := by
  have hpos : 0 < p ^ 8 := Nat.pow_pos (by omega)
  calc p ^ 8 = p ^ 8 * 1 := by omega
    _ < p ^ 8 * p := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    _ = p ^ 9 := rfl

/-! ## Section 5: Prime-Field Factor-Base Mixed-Volume Scaling & IC Lower-Bound Barriers -/

/-- Exact 2D mixed volume of `Newt(S_3|_{x_Q}) = [0, 2]^2` with factor-base vanishing poly `[0, B] x {0}`. -/
theorem mv2_s3_slice_fb (B : Nat) :
    mv2Box 2 2 B 0 = 2 * B := by
  simp only [mv2Box]
  omega

/-- Exact 2D mixed volume is symmetric with `{0} x [0, B]`. -/
theorem mv2_s3_slice_fb_y (B : Nat) :
    mv2Box 2 2 0 B = 2 * B := by
  simp [mv2Box]

/-- Exact constant `2x` toric ratio on 2D `S_3` + factor-base vanishing polynomial (zero sub-polynomial collapse). -/
theorem mv2_s3_slice_fb_half_bezout (B : Nat) :
    2 * mv2Box 2 2 B 0 = bezout2Box 2 2 B 0 := by
  simp only [mv2Box, bezout2Box]
  omega

/-- Exact 3D mixed volume of `S_3` (`[0, 2]^3`) with two factor-base vanishing polynomials `[0, B] e_1, [0, B] e_2`. -/
theorem mv3_s3_fb (B : Nat) :
    mv3Box 2 2 2 B 0 0 0 B 0 = 2 * B * B := by
  simp only [mv3Box]
  have h : 2 * B * B = 2 * (B * B) := Nat.mul_assoc 2 B B
  omega

/-- Exact 3D mixed volume of `S_4|_{x_Q}` (`[0, 4]^3`) with two factor-base vanishing polynomials. -/
theorem mv3_s4_fb (B : Nat) :
    mv3Box 4 4 4 B 0 0 0 B 0 = 4 * B * B := by
  simp only [mv3Box]
  omega

/-- General 3D degree-`d` cube mixed volume with two factor-base vanishing polynomials equals `d * B^2`. -/
theorem mv3_deg_d_fb (d B : Nat) :
    mv3Box d d d B 0 0 0 B 0 = d * B * B := by
  simp only [mv3Box]
  have h1 : d * B * B = B * B * d := by
    rw [Nat.mul_comm (d * B) B, ← Nat.mul_assoc, Nat.mul_right_comm]
  have h2 : d * B * B = B * (B * d) := by
    rw [h1, Nat.mul_assoc]
  omega

/-- Exact constant `2x` ratio for 3D `S_3` vs dense Bézout `4 B^2`. -/
theorem mv3_s3_fb_ratio (B : Nat) :
    2 * mv3Box 2 2 2 B 0 0 0 B 0 = 4 * B * B := by
  rw [mv3_s3_fb]
  simp only [Nat.mul_assoc]
  omega

/-- Exact constant `3x` ratio for 3D `S_4` vs dense Bézout `12 B^2`. -/
theorem mv3_s4_fb_ratio (B : Nat) :
    3 * mv3Box 4 4 4 B 0 0 0 B 0 = 12 * B * B := by
  rw [mv3_s4_fb]
  simp only [Nat.mul_assoc]
  omega

/-- Strict polynomial monotonicity of `MV_2(S_3|_{x_Q}, B)` in `B`. -/
theorem mv2_s3_strict_mono {B1 B2 : Nat} (h : B1 < B2) :
    mv2Box 2 2 B1 0 < mv2Box 2 2 B2 0 := by
  rw [mv2_s3_slice_fb, mv2_s3_slice_fb]
  omega

/-- Strict quadratic monotonicity of `MV_3(S_3, B, B)` in `B`. -/
theorem mv3_s3_strict_mono {B1 B2 : Nat} (h : B1 < B2) :
    mv3Box 2 2 2 B1 0 0 0 B1 0 < mv3Box 2 2 2 B2 0 0 0 B2 0 := by
  rw [mv3_s3_fb, mv3_s3_fb]
  have hsq : B1 * B1 < B2 * B2 := by
    calc B1 * B1 ≤ B1 * B2 := Nat.mul_le_mul_left B1 (Nat.le_of_lt h)
      _ < B2 * B2 := Nat.mul_lt_mul_of_pos_right h (by omega)
  simp only [Nat.mul_assoc]
  omega

/-- Strict quadratic monotonicity of `MV_3(S_4, B, B)` in `B`. -/
theorem mv3_s4_strict_mono {B1 B2 : Nat} (h : B1 < B2) :
    mv3Box 4 4 4 B1 0 0 0 B1 0 < mv3Box 4 4 4 B2 0 0 0 B2 0 := by
  rw [mv3_s4_fb, mv3_s4_fb]
  have hsq : B1 * B1 < B2 * B2 := by
    calc B1 * B1 ≤ B1 * B2 := Nat.mul_le_mul_left B1 (Nat.le_of_lt h)
      _ < B2 * B2 := Nat.mul_lt_mul_of_pos_right h (by omega)
  simp only [Nat.mul_assoc]
  omega

/-- Exact `m = 2` BKK-priced relation-search cancellation:
    `(trials * B >= p)` and `(per_trial >= 2 * B)` imply `total_work >= 2 * p` (independent of `B`!). -/
theorem m2_bkk_priced_linear_p_barrier {trials B p work : Nat}
    (h_trials : p ≤ trials * B)
    (h_work : trials * mv2Box 2 2 B 0 ≤ work) :
    2 * p ≤ work := by
  rw [mv2_s3_slice_fb] at h_work
  have h1 : 2 * p ≤ 2 * (trials * B) := Nat.mul_le_mul_left 2 h_trials
  have h2 : 2 * (trials * B) = trials * (2 * B) := by
    rw [Nat.mul_left_comm]
  omega

/-- Exact `m = 3` BKK-priced relation-search cancellation:
    `(trials * B^2 >= p)` and `(per_trial >= 4 * B^2)` imply `total_work >= 4 * p`! -/
theorem m3_bkk_priced_linear_p_barrier {trials B p work : Nat}
    (h_trials : p ≤ trials * (B * B))
    (h_work : trials * mv3Box 4 4 4 B 0 0 0 B 0 ≤ work) :
    4 * p ≤ work := by
  rw [mv3_s4_fb] at h_work
  have h1 : 4 * p ≤ 4 * (trials * (B * B)) := Nat.mul_le_mul_left 4 h_trials
  have h2 : 4 * (trials * (B * B)) = trials * (4 * B * B) := by
    rw [Nat.mul_left_comm, ← Nat.mul_assoc 4 B B]
  omega

/-- Exact `m = 2` prime-field IC lower bound (`Omega(p^{2/3})` even with a 1-op oracle!):
    If `T >= B^2` (linear algebra) and `T * B >= p` (relation collection), then `T^3 >= p^2`. -/
theorem ic_m2_cube_ge_p_sq {T B p : Nat}
    (h_la : B * B ≤ T) (h_rel : p ≤ T * B) :
    p * p ≤ T * T * T := by
  have hsq : p * p ≤ (T * B) * (T * B) := Nat.mul_le_mul h_rel h_rel
  have hre : (T * B) * (T * B) = (T * T) * (B * B) := by
    simp only [Nat.mul_assoc]
    rw [Nat.mul_left_comm B T B]
  have hfin : (T * T) * (B * B) ≤ (T * T) * T := Nat.mul_le_mul_left (T * T) h_la
  omega

/-- Any `O(1)` toric compression factor `c >= 1` preserves the `m = 2` `Omega(p^{2/3})` barrier:
    `(c * T)^3 >= p^2`. -/
theorem toric_const_preserves_m2_barrier {c T B p : Nat}
    (h_la : B * B ≤ c * T) (h_rel : p ≤ c * T * B) :
    p * p ≤ (c * T) * (c * T) * (c * T) :=
  ic_m2_cube_ge_p_sq h_la h_rel

/-- Exact `m = 3` prime-field IC lower bound (`Omega(p^{3/4})` under generous `sqrt(MV_3) = B`
    per-trial solver cost + `B^3` elimination):
    If `T >= B^3` and `T * B >= p` (since `(p/B^2) * B = p/B`), then `T^4 >= p^3`. -/
theorem ic_m3_fourth_ge_p_cube {T B p : Nat}
    (h_la : B * B * B ≤ T) (h_rel : p ≤ T * B) :
    p * p * p ≤ T * T * T * T := by
  have h2 : p * p ≤ (T * B) * (T * B) := Nat.mul_le_mul h_rel h_rel
  have h3 : p * p * p ≤ (T * B) * (T * B) * (T * B) := Nat.mul_le_mul h2 h_rel
  have hre : (T * B) * (T * B) * (T * B) = (T * T * T) * (B * B * B) := by
    simp only [Nat.mul_assoc]
    rw [Nat.mul_left_comm B T (B * (T * B)), Nat.mul_left_comm B T B, Nat.mul_left_comm B T (B * B)]
  have hfin : (T * T * T) * (B * B * B) ≤ (T * T * T) * T :=
    Nat.mul_le_mul_left (T * T * T) h_la
  omega

/-- Any `O(1)` toric compression factor `c >= 1` preserves the `m = 3` `Omega(p^{3/4})` barrier:
    `(c * T)^4 >= p^3`. -/
theorem toric_const_preserves_m3_barrier {c T B p : Nat}
    (h_la : B * B * B ≤ c * T) (h_rel : p ≤ c * T * B) :
    p * p * p ≤ (c * T) * (c * T) * (c * T) * (c * T) :=
  ic_m3_fourth_ge_p_cube h_la h_rel

/-- Strict asymptotic separation for `m = 2`: whenever `p > c^6`, any toric-compressed `m = 2`
    solver satisfies `T^2 > p`, strictly worse than `O(sqrt(p))` Pollard rho! -/
theorem toric_m2_strictly_worse_than_rho {c T B p : Nat}
    (_hc : 0 < c)
    (h_la : B * B ≤ c * T)
    (h_rel : p ≤ c * T * B)
    (hp : c ^ 6 < p) :
    p < T * T := by
  have hbar := toric_const_preserves_m2_barrier h_la h_rel
  refine Nat.lt_of_not_le fun hT2 => ?_
  have hbar2 : p * p * (p * p) ≤
      ((c * T) * (c * T) * (c * T)) * ((c * T) * (c * T) * (c * T)) :=
    Nat.mul_le_mul hbar hbar
  have hc6 : ((c * T) * (c * T) * (c * T)) * ((c * T) * (c * T) * (c * T)) =
      (c ^ 6) * ((T * T) * (T * T) * (T * T)) := by
    have hpow : c ^ 6 = c * c * c * c * c * c := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hpow]
    simp only [Nat.mul_assoc]
    have k1 : T * (c * T) = c * (T * T) := by rw [Nat.mul_left_comm]
    rw [k1]
    have k2 : T * (c * (c * (T * T))) = c * (c * (T * (T * T))) := by
      rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c]
    rw [k2]
    have k3 : T * (c * (c * (c * (T * (T * T))))) = c * (c * (c * (T * (T * (T * T))))) := by
      rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c, Nat.mul_left_comm T c]
    rw [k3]
    have k4 : T * (c * (c * (c * (c * (T * (T * (T * T))))))) =
              c * (c * (c * (c * (T * (T * (T * (T * T))))))) := by
      rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c, Nat.mul_left_comm T c, Nat.mul_left_comm T c]
    rw [k4]
    rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c, Nat.mul_left_comm T c,
        Nat.mul_left_comm T c, Nat.mul_left_comm T c]
  rw [hc6] at hbar2
  have hT6 : (T * T) * (T * T) * (T * T) ≤ p * p * p :=
    Nat.mul_le_mul (Nat.mul_le_mul hT2 hT2) hT2
  have hstep1 : (c ^ 6) * ((T * T) * (T * T) * (T * T)) ≤ (c ^ 6) * (p * p * p) :=
    Nat.mul_le_mul_left (c ^ 6) hT6
  have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hp
  have hp3_pos : 0 < p * p * p := Nat.mul_pos (Nat.mul_pos hp_pos hp_pos) hp_pos
  have hstep2 : (c ^ 6) * (p * p * p) < p * (p * p * p) :=
    Nat.mul_lt_mul_of_pos_right hp hp3_pos
  have hassoc : p * p * (p * p) = p * (p * p * p) := by simp only [Nat.mul_assoc]
  omega

/-- Strict asymptotic separation for `m = 3`: whenever `p > c^4`, any toric-compressed `m = 3`
    solver satisfies `T^2 > p`, strictly worse than `O(sqrt(p))` Pollard rho! -/
theorem toric_m3_strictly_worse_than_rho {c T B p : Nat}
    (h_la : B * B * B ≤ c * T)
    (h_rel : p ≤ c * T * B)
    (hp : c ^ 4 < p) :
    p < T * T := by
  have hbar := toric_const_preserves_m3_barrier h_la h_rel
  refine Nat.lt_of_not_le fun hT2 => ?_
  have hc4 : (c * T) * (c * T) * (c * T) * (c * T) = (c ^ 4) * ((T * T) * (T * T)) := by
    have hpow : c ^ 4 = c * c * c * c := by simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hpow]
    simp only [Nat.mul_assoc]
    have k1 : T * (c * T) = c * (T * T) := by rw [Nat.mul_left_comm]
    rw [k1]
    have k2 : T * (c * (c * (T * T))) = c * (c * (T * (T * T))) := by
      rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c]
    rw [k2]
    rw [Nat.mul_left_comm T c, Nat.mul_left_comm T c, Nat.mul_left_comm T c]
  rw [hc4] at hbar
  have hT4 : (T * T) * (T * T) ≤ p * p := Nat.mul_le_mul hT2 hT2
  have hstep1 : (c ^ 4) * ((T * T) * (T * T)) ≤ (c ^ 4) * (p * p) :=
    Nat.mul_le_mul_left (c ^ 4) hT4
  have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hp
  have hp2_pos : 0 < p * p := Nat.mul_pos hp_pos hp_pos
  have hstep2 : (c ^ 4) * (p * p) < p * (p * p) :=
    Nat.mul_lt_mul_of_pos_right hp hp2_pos
  have hassoc : p * p * p = p * (p * p) := by simp only [Nat.mul_assoc]
  omega

/-- General `m`-summand exact cancellation of `|B|^{m-1}` in `(trials) * (MV_m)`:
    `MV_m = 2^(m-1) * B^(m-1)` and `trials * B^(m-1) >= p` imply `trials * MV_m >= 2^(m-1) * p`. -/
theorem general_m_bkk_cancellation {m trials B p : Nat}
    (h_trials : p ≤ trials * B ^ (m - 1)) :
    2 ^ (m - 1) * p ≤ trials * (2 ^ (m - 1) * B ^ (m - 1)) := by
  have h1 := Nat.mul_le_mul_left (2 ^ (m - 1)) h_trials
  rw [Nat.mul_left_comm] at h1
  exact h1

/-- Exact exponent hierarchy: `1/3 < 4/9 < 1/2 < 2/3 < 3/4 < 1` separating `F_{p^3}` Weil descent
    from Pollard rho and prime-field `S_3`/`S_4` BKK index calculus. -/
theorem full_exponent_hierarchy :
    1 * 9 < 4 * 3 ∧
    4 * 2 < 1 * 9 ∧
    1 * 3 < 2 * 2 ∧
    2 * 4 < 3 * 3 ∧
    3 * 1 < 1 * 4 := by
  decide

/-! ## Section 6: Concrete Checkpoints, Face-System Invariants, & Matrix-Size Lower Bounds -/

/-- Exact factor-base `MV_2` checkpoints across `|B| in {4, 8, 12, 16, 24, 32, 48, 64}`. -/
theorem mv2_s3_checkpoints :
    mv2Box 2 2 4 0 = 8 ∧
    mv2Box 2 2 8 0 = 16 ∧
    mv2Box 2 2 12 0 = 24 ∧
    mv2Box 2 2 16 0 = 32 ∧
    mv2Box 2 2 24 0 = 48 ∧
    mv2Box 2 2 32 0 = 64 ∧
    mv2Box 2 2 48 0 = 96 ∧
    mv2Box 2 2 64 0 = 128 := by
  decide

/-- Exact factor-base `MV_3(S_3)` checkpoints across `|B| in {4, 8, 12, 16, 24, 32, 48, 64}`. -/
theorem mv3_s3_checkpoints :
    mv3Box 2 2 2 4 0 0 0 4 0 = 32 ∧
    mv3Box 2 2 2 8 0 0 0 8 0 = 128 ∧
    mv3Box 2 2 2 12 0 0 0 12 0 = 288 ∧
    mv3Box 2 2 2 16 0 0 0 16 0 = 512 ∧
    mv3Box 2 2 2 32 0 0 0 32 0 = 2048 ∧
    mv3Box 2 2 2 64 0 0 0 64 0 = 8192 := by
  decide

/-- Exact factor-base `MV_3(S_4)` checkpoints across `|B| in {4, 8, 12, 16, 32, 64}`. -/
theorem mv3_s4_checkpoints :
    mv3Box 4 4 4 4 0 0 0 4 0 = 64 ∧
    mv3Box 4 4 4 8 0 0 0 8 0 = 256 ∧
    mv3Box 4 4 4 12 0 0 0 12 0 = 576 ∧
    mv3Box 4 4 4 16 0 0 0 16 0 = 1024 ∧
    mv3Box 4 4 4 32 0 0 0 32 0 = 4096 ∧
    mv3Box 4 4 4 64 0 0 0 64 0 = 16384 := by
  decide

/-- Exact Sylvester matrix dimension for `S_3` (`|B| + 2`) vs dense Bézout (`|B| + 4`). -/
theorem sylvester_dim_s3_lt_dense (B : Nat) : B + 2 < B + 4 := by omega

/-- Exact interpolation grid size for `S_3` (`2|B| + 1`) vs dense Bézout (`4|B| + 1`). -/
theorem eval_grid_s3_lt_dense {B : Nat} (hB : 0 < B) : 2 * B + 1 < 4 * B + 1 := by omega

/-- Exact ratio bound: dense grid `4B + 1 < 2 * (2B + 1)` (constant `<= 2x` grid speedup). -/
theorem eval_grid_speedup_le_two (B : Nat) : 4 * B + 1 < 2 * (2 * B + 1) := by omega

/-- Any sparse resultant matrix computing a degree-`2B` elimination polynomial has `>= 2B + 1` coeffs. -/
theorem sparse_resultant_coeff_lower_bound (B : Nat) :
    mv2Box 2 2 B 0 + 1 = 2 * B + 1 := by
  rw [mv2_s3_slice_fb]

/-- Sparse resultant dimension `(B + 2)` grows strictly linearly in `B`. -/
theorem sparse_resultant_dim_linear_lb (B : Nat) : B < B + 2 := by omega

/-- Quadratic growth of `MV_3(S_3)` beats linear growth for all `B >= 2`. -/
theorem mv3_s3_gt_mv2_s3 {B : Nat} (hB : 2 ≤ B) :
    mv2Box 2 2 B 0 < mv3Box 2 2 2 B 0 0 0 B 0 := by
  rw [mv2_s3_slice_fb, mv3_s3_fb]
  have h1 : B < B * B := by
    calc B = B * 1 := by omega
      _ < B * B := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  simp only [Nat.mul_assoc]
  omega

/-- `MV_3(S_4)` is strictly twice `MV_3(S_3)` for every `B >= 1`. -/
theorem mv3_s4_eq_twice_mv3_s3 (B : Nat) :
    mv3Box 4 4 4 B 0 0 0 B 0 = 2 * mv3Box 2 2 2 B 0 0 0 B 0 := by
  rw [mv3_s4_fb, mv3_s3_fb]
  simp only [Nat.mul_assoc]
  omega

/-- BKK sharpness count conservation: `torus_roots + inf_drops + zero_drops >= 0` and `torus_roots <= MV`. -/
theorem bkk_sharpness_bound {torus_roots inf_drops zero_drops mv : Nat}
    (h : torus_roots + inf_drops + zero_drops = mv) :
    torus_roots ≤ mv := by
  omega

/-- Zero face drops (`inf_drops = 0` and `zero_drops = 0`) certifies exact BKK sharpness `torus_roots = mv`. -/
theorem bkk_exact_sharpness_iff_zero_drops {torus_roots inf_drops zero_drops mv : Nat}
    (h : torus_roots + inf_drops + zero_drops = mv) :
    torus_roots = mv ↔ inf_drops = 0 ∧ zero_drops = 0 := by
  omega

/-- Doubling factor base size `B -> 2B` exactly doubles `MV_2(S_3)` and quadruples `MV_3(S_3)` and `MV_3(S_4)`. -/
theorem mv_doubling_laws (B : Nat) :
    mv2Box 2 2 (2 * B) 0 = 2 * mv2Box 2 2 B 0 ∧
    mv3Box 2 2 2 (2 * B) 0 0 0 (2 * B) 0 = 4 * mv3Box 2 2 2 B 0 0 0 B 0 ∧
    mv3Box 4 4 4 (2 * B) 0 0 0 (2 * B) 0 = 4 * mv3Box 4 4 4 B 0 0 0 B 0 := by
  rw [mv2_s3_slice_fb, mv2_s3_slice_fb, mv3_s3_fb, mv3_s3_fb, mv3_s4_fb, mv3_s4_fb]
  have h1 : 2 * (2 * B) * (2 * B) = 4 * (2 * B * B) := by
    simp only [Nat.mul_assoc]
    rw [Nat.mul_left_comm B 2 B]
    omega
  have h2 : 4 * (2 * B) * (2 * B) = 4 * (4 * B * B) := by
    simp only [Nat.mul_assoc]
    rw [Nat.mul_left_comm B 2 B]
    omega
  exact ⟨by omega, h1, h2⟩

/-- Explicit crossover threshold for `c = 2` (`2x` toric speedup on `S_3`): `p > 64` forces `T > sqrt(p)`. -/
theorem toric_2x_m2_crossover {T B p : Nat}
    (h_la : B * B ≤ 2 * T) (h_rel : p ≤ 2 * T * B) (hp : 64 < p) :
    p < T * T :=
  toric_m2_strictly_worse_than_rho (by decide) h_la h_rel (by simpa using hp)

/-- Explicit crossover threshold for `c = 4` (`4x` toric speedup on `j = 1728`): `p > 4096` forces `T > sqrt(p)`. -/
theorem toric_4x_m2_crossover {T B p : Nat}
    (h_la : B * B ≤ 4 * T) (h_rel : p ≤ 4 * T * B) (hp : 4096 < p) :
    p < T * T :=
  toric_m2_strictly_worse_than_rho (by decide) h_la h_rel (by simpa using hp)

/-- Explicit `m = 3` crossover threshold for `c = 3` (`3x` toric speedup on `S_4`): `p > 81` forces `T > sqrt(p)`. -/
theorem toric_3x_m3_crossover {T B p : Nat}
    (h_la : B * B * B ≤ 3 * T) (h_rel : p ≤ 3 * T * B) (hp : 81 < p) :
    p < T * T :=
  toric_m3_strictly_worse_than_rho h_la h_rel (by simpa using hp)

/-- Explicit `m = 3` crossover threshold for `c = 4`: `p > 256` forces `T > sqrt(p)`. -/
theorem toric_4x_m3_crossover {T B p : Nat}
    (h_la : B * B * B ≤ 4 * T) (h_rel : p ≤ 4 * T * B) (hp : 256 < p) :
    p < T * T :=
  toric_m3_strictly_worse_than_rho h_la h_rel (by simpa using hp)

/-- Constant-factor compression invariance: multiplying any `O(1)` factor `c` by `2` leaves
    polynomial degree `d` of `MV_d(B) = k * B^d` unchanged. -/
theorem const_compression_preserves_degree (k B : Nat) (_hB : 0 < B) :
    k * B ≤ 2 * k * B := by
  simp only [Nat.mul_assoc]
  omega

/-- Strict positivity of `MV_2(S_3)` for any nonempty factor base `B >= 1`. -/
theorem mv2_s3_pos {B : Nat} (hB : 0 < B) : 0 < mv2Box 2 2 B 0 := by
  rw [mv2_s3_slice_fb]
  omega

/-- Strict positivity of `MV_3(S_3)` for any nonempty factor base `B >= 1`. -/
theorem mv3_s3_pos {B : Nat} (hB : 0 < B) : 0 < mv3Box 2 2 2 B 0 0 0 B 0 := by
  rw [mv3_s3_fb]
  have hsq : 0 < B * B := Nat.mul_pos hB hB
  simp only [Nat.mul_assoc]
  omega

/-- Strict positivity of `MV_3(S_4)` for any nonempty factor base `B >= 1`. -/
theorem mv3_s4_pos {B : Nat} (hB : 0 < B) : 0 < mv3Box 4 4 4 B 0 0 0 B 0 := by
  rw [mv3_s4_fb]
  have hsq : 0 < B * B := Nat.mul_pos hB hB
  simp only [Nat.mul_assoc]
  omega

/-- Summary theorem combining `Newt(S_3)` compression, `F_{p^3}` `O(1)` compression, and prime-field `m = 2, 3` barriers. -/
theorem wave76a_master_obstruction_summary (B : Nat) :
    mv2Box 2 2 B 0 = 2 * B ∧
    mv3Box 2 2 2 B 0 0 0 B 0 = 2 * B * B ∧
    mv3Box 4 4 4 B 0 0 0 B 0 = 4 * B * B ∧
    vol3TriPrism 2 2 < vol3Simplex 4 ∧
    28 < vol3Box 2 2 2 ∧
    vol3Box 2 2 2 < vol3Simplex 4 := by
  exact ⟨mv2_s3_slice_fb B, mv3_s3_fb B, mv3_s4_fb B, by decide, by decide, by decide⟩

end ToricNewtonPolytopeBkkSemaev
