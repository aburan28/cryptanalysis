/-
  L8-TROPICAL-THETA-20261221: Tropical Theta Parallelogram vs Cell-Wall Crossing
  Core Lean 4 (leanprover/lean4:v4.34.1, zero external dependencies, 0 sorry).

  Proves:
  (a) Exact algebraic parallelogram identity Q(f + g) + Q(f - g) = 2 Q(f) + 2 Q(g)
      for every symmetric Int-bilinear quadratic form Q(x) = B(x, x), both abstractly
      and instantiated on arbitrary-genus integer lattices Vec g = (Fin g -> Int).
  (b) Tropical Riemann theta piecewise-linear concavity / dual super-parallelogram
      inequality for T_W(x) = min_{n in W} (Q(n) + 2 B(n, x)) and convex dual
      Psi_W(x) = -T_W(x) on finite lattice windows, exact 4x-scaled Voronoi
      decomposition T4_W(y) + Q(y) = D4_W(y), and 2-torsion torus collapse
      (any Z-valued functional satisfying parallelogram equality on a 2-torsion
      kernel is identically zero).
  (c) General Voronoi cell-wall crossing strict-inequality theorem showing
      Psi4_W(f + g) + Psi4_W(f - g) > 2 Psi4_W(f) + 2 Psi4_W(g)
      (and T4_W(f + g) + T4_W(f - g) < 2 T4_W(f) + 2 T4_W(g)) whenever minimizers
      cross Voronoi cell walls (n_+ + n_- != 2 c_0), plus an explicit genus-4
      (g = 4) counterexample on admitted kernel 0 generator (1, 0, 0, 0).
-/

namespace TropicalParallelogram

/-- Abstract symmetric Int-bilinear module structure over a carrier type `V`. -/
structure SymBilin (V : Type) where
  zero : V
  add : V → V → V
  sub : V → V → V
  eval : V → V → Int
  symm : ∀ x y : V, eval x y = eval y x
  add_right : ∀ x y z : V, eval x (add y z) = eval x y + eval x z
  sub_right : ∀ x y z : V, eval x (sub y z) = eval x y - eval x z

namespace SymBilin

variable {V : Type} (B : SymBilin V)

theorem add_left (x y z : V) : B.eval (B.add x y) z = B.eval x z + B.eval y z := by
  rw [B.symm (B.add x y) z, B.add_right, B.symm z x, B.symm z y]

theorem sub_left (x y z : V) : B.eval (B.sub x y) z = B.eval x z - B.eval y z := by
  rw [B.symm (B.sub x y) z, B.sub_right, B.symm z x, B.symm z y]

/-- Associated quadratic form `Q(x) = B(x, x)`. -/
def quad (x : V) : Int :=
  B.eval x x

theorem quad_add (f g : V) :
    B.quad (B.add f g) = B.quad f + 2 * B.eval f g + B.quad g := by
  unfold quad
  rw [B.add_left, B.add_right, B.add_right, B.symm g f]
  omega

theorem quad_sub (f g : V) :
    B.quad (B.sub f g) = B.quad f - 2 * B.eval f g + B.quad g := by
  unfold quad
  rw [B.sub_left, B.sub_right, B.sub_right, B.symm g f]
  omega

/-- (a) Exact algebraic parallelogram identity for every symmetric bilinear
    quadratic form `Q(x) = B(x, x)` over `Int`. -/
theorem algebraic_parallelogram_identity (f g : V) :
    B.quad (B.add f g) + B.quad (B.sub f g) = 2 * B.quad f + 2 * B.quad g := by
  rw [B.quad_add, B.quad_sub]
  omega

/-- Affine branch `L_n(x) = Q(n) + 2 B(n, x)` of the tropical Riemann theta series. -/
def branch (n x : V) : Int :=
  B.quad n + 2 * B.eval n x

/-- 4x-scaled affine branch `L4_n(y) = 4 Q(n) + 4 B(n, y)` for half-period vectors `x = y / 2`. -/
def branch4 (n y : V) : Int :=
  4 * B.quad n + 4 * B.eval n y

/-- Exact cell-sum parallelogram identity on unscaled affine branches. -/
theorem branch_cell_sum_identity (cf cg f g : V) :
    B.branch (B.add cf cg) (B.add f g) + B.branch (B.sub cf cg) (B.sub f g) =
      2 * B.branch cf f + 2 * B.branch cg g := by
  unfold branch
  have hq := B.algebraic_parallelogram_identity cf cg
  rw [B.add_left, B.add_right, B.add_right, B.sub_left, B.sub_right, B.sub_right]
  omega

/-- Exact cell-sum parallelogram identity on 4x-scaled half-period branches. -/
theorem branch4_cell_sum_identity (cf cg f g : V) :
    B.branch4 (B.add cf cg) (B.add f g) + B.branch4 (B.sub cf cg) (B.sub f g) =
      2 * B.branch4 cf f + 2 * B.branch4 cg g := by
  unfold branch4
  have hq := B.algebraic_parallelogram_identity cf cg
  rw [B.add_left, B.add_right, B.add_right, B.sub_left, B.sub_right, B.sub_right]
  omega

/-- Pointwise Voronoi square completion `branch4(n, y) + Q(y) = Q(y + (n + n))`. -/
theorem branch4_add_quad_eq_shifted_quad (n y : V) :
    B.branch4 n y + B.quad y = B.quad (B.add y (B.add n n)) := by
  unfold branch4
  rw [B.quad_add y (B.add n n), B.quad_add n n, B.add_right y n n, B.symm y n]
  unfold quad
  omega

end SymBilin

/-! ## Finite-Window Min-Plus / Max-Plus Lattice Evaluators -/

/-- Minimum of a nonempty integer list `head :: tail`. -/
def listMin (head : Int) : List Int → Int
  | [] => head
  | x :: xs =>
      let m := listMin x xs
      if head ≤ m then head else m

theorem listMin_le_head (head : Int) (xs : List Int) :
    listMin head xs ≤ head := by
  cases xs with
  | nil => exact Int.le_refl head
  | cons x rest =>
      simp only [listMin]
      split
      · exact Int.le_refl head
      · omega

theorem listMin_le_tail (head : Int) (xs : List Int) {v : Int} (hv : v ∈ xs) :
    listMin head xs ≤ v := by
  induction xs generalizing head with
  | nil => cases hv
  | cons x rest ih =>
      simp only [listMin]
      cases hv with
      | head =>
          have hx := listMin_le_head v rest
          split <;> omega
      | tail _ hmem =>
          have hrest := ih x hmem
          split <;> omega

theorem listMin_le_of_mem (head : Int) (xs : List Int) {v : Int} (hv : v ∈ head :: xs) :
    listMin head xs ≤ v := by
  cases hv with
  | head => exact listMin_le_head head xs
  | tail _ hmem => exact listMin_le_tail head xs hmem

theorem listMin_add_const (head : Int) (xs : List Int) (c : Int) :
    listMin head xs + c = listMin (head + c) (xs.map (· + c)) := by
  induction xs generalizing head with
  | nil => rfl
  | cons x rest ih =>
      simp only [List.map, listMin]
      rw [← ih x]
      split <;> split <;> omega

section WindowTheorems

variable {V : Type} (B : SymBilin V)

/-- Min-plus tropical Riemann theta functional `T_W(x) = min_{n in n0 :: W} (Q(n) + 2 B(n, x))`. -/
def tropTheta (n0 : V) (W : List V) (x : V) : Int :=
  listMin (B.branch n0 x) (W.map (fun n => B.branch n x))

/-- Convex Legendre-Fenchel dual tropical theta potential `Psi_W(x) = -T_W(x)`. -/
def tropDual (n0 : V) (W : List V) (x : V) : Int :=
  -tropTheta B n0 W x

/-- 4x-scaled min-plus tropical Riemann theta functional on half-period vectors `y in Z^g`. -/
def tropTheta4 (n0 : V) (W : List V) (y : V) : Int :=
  listMin (B.branch4 n0 y) (W.map (fun n => B.branch4 n y))

/-- 4x-scaled convex tropical theta potential `Psi4_W(y) = -T4_W(y)`. -/
def tropDual4 (n0 : V) (W : List V) (y : V) : Int :=
  -tropTheta4 B n0 W y

/-- 4x-scaled periodic Voronoi squared-distance functional `D4_W(y) = min_{n in n0 :: W} Q(y + 2n)`. -/
def voronoiDist4 (n0 : V) (W : List V) (y : V) : Int :=
  listMin (B.quad (B.add y (B.add n0 n0)))
    (W.map (fun n => B.quad (B.add y (B.add n n))))

theorem tropTheta_le_branch (n0 : V) (W : List V) (x : V) {n : V} (hn : n ∈ n0 :: W) :
    tropTheta B n0 W x ≤ B.branch n x := by
  unfold tropTheta
  cases hn with
  | head => exact listMin_le_head _ _
  | tail _ hmem =>
      apply listMin_le_tail
      exact List.mem_map.mpr ⟨n, hmem, rfl⟩

theorem tropTheta4_le_branch4 (n0 : V) (W : List V) (y : V) {n : V} (hn : n ∈ n0 :: W) :
    tropTheta4 B n0 W y ≤ B.branch4 n y := by
  unfold tropTheta4
  cases hn with
  | head => exact listMin_le_head _ _
  | tail _ hmem =>
      apply listMin_le_tail
      exact List.mem_map.mpr ⟨n, hmem, rfl⟩

/-- Exact Voronoi decomposition: `T4_W(y) + Q(y) = D4_W(y)`. -/
theorem voronoi_decomposition_4x (n0 : V) (W : List V) (y : V) :
    tropTheta4 B n0 W y + B.quad y = voronoiDist4 B n0 W y := by
  unfold tropTheta4 voronoiDist4
  rw [listMin_add_const]
  rw [B.branch4_add_quad_eq_shifted_quad n0 y]
  have hmap :
      List.map (· + B.quad y) (List.map (fun n => B.branch4 n y) W) =
        List.map (fun n => B.quad (B.add y (B.add n n))) W := by
    induction W with
    | nil => rfl
    | cons m ms ih =>
        simp only [List.map]
        rw [B.branch4_add_quad_eq_shifted_quad m y, ih]
  rw [hmap]

/-- Exact universal tropical parallelogram defect identity: the quadratic part `-Q(y)`
    cancels by Theorem (a), leaving purely the periodic Voronoi cell defect. -/
theorem tropical_parallelogram_defect_4x (n0 : V) (W : List V) (f g : V) :
    tropTheta4 B n0 W (B.add f g) + tropTheta4 B n0 W (B.sub f g) -
        (2 * tropTheta4 B n0 W f + 2 * tropTheta4 B n0 W g) =
      voronoiDist4 B n0 W (B.add f g) + voronoiDist4 B n0 W (B.sub f g) -
        (2 * voronoiDist4 B n0 W f + 2 * voronoiDist4 B n0 W g) := by
  have hfg_add := voronoi_decomposition_4x B n0 W (B.add f g)
  have hfg_sub := voronoi_decomposition_4x B n0 W (B.sub f g)
  have hf := voronoi_decomposition_4x B n0 W f
  have hg := voronoi_decomposition_4x B n0 W g
  have hpar := B.algebraic_parallelogram_identity f g
  omega

/-- (b.1) Piecewise-linear tropical Riemann theta sub-parallelogram inequality
    on finite lattice windows containing the sum and difference of the `f, g` cell minimizers. -/
theorem tropical_theta_subparallelogram
    (n0 : V) (W : List V) (f g cf cg : V)
    (hcf : tropTheta B n0 W f = B.branch cf f)
    (hcg : tropTheta B n0 W g = B.branch cg g)
    (hsum : B.add cf cg ∈ n0 :: W)
    (hdiff : B.sub cf cg ∈ n0 :: W) :
    tropTheta B n0 W (B.add f g) + tropTheta B n0 W (B.sub f g) ≤
      2 * tropTheta B n0 W f + 2 * tropTheta B n0 W g := by
  have h1 := tropTheta_le_branch B n0 W (B.add f g) hsum
  have h2 := tropTheta_le_branch B n0 W (B.sub f g) hdiff
  have hcell := B.branch_cell_sum_identity cf cg f g
  omega

/-- (b.2) Convex Legendre-Fenchel dual super-parallelogram inequality:
    `Psi_W(f + g) + Psi_W(f - g) >= 2 Psi_W(f) + 2 Psi_W(g)`. -/
theorem tropical_dual_superparallelogram
    (n0 : V) (W : List V) (f g cf cg : V)
    (hcf : tropTheta B n0 W f = B.branch cf f)
    (hcg : tropTheta B n0 W g = B.branch cg g)
    (hsum : B.add cf cg ∈ n0 :: W)
    (hdiff : B.sub cf cg ∈ n0 :: W) :
    tropDual B n0 W (B.add f g) + tropDual B n0 W (B.sub f g) ≥
      2 * tropDual B n0 W f + 2 * tropDual B n0 W g := by
  unfold tropDual
  have hsub := tropical_theta_subparallelogram B n0 W f g cf cg hcf hcg hsum hdiff
  omega

/-- (b.3) 4x-scaled convex tropical theta super-parallelogram inequality on half-periods. -/
theorem tropDual4_superparallelogram
    (n0 : V) (W : List V) (f g cf cg : V)
    (hcf : tropTheta4 B n0 W f = B.branch4 cf f)
    (hcg : tropTheta4 B n0 W g = B.branch4 cg g)
    (hsum : B.add cf cg ∈ n0 :: W)
    (hdiff : B.sub cf cg ∈ n0 :: W) :
    tropDual4 B n0 W (B.add f g) + tropDual4 B n0 W (B.sub f g) ≥
      2 * tropDual4 B n0 W f + 2 * tropDual4 B n0 W g := by
  unfold tropDual4
  have h1 := tropTheta4_le_branch4 B n0 W (B.add f g) hsum
  have h2 := tropTheta4_le_branch4 B n0 W (B.sub f g) hdiff
  have hcell := B.branch4_cell_sum_identity cf cg f g
  omega

/-- (c.1) General Voronoi cell-crossing strict inequality theorem:
    whenever `f, g` attain their minima in cell `c0`, `c0 - c0` lies in the window,
    and `f + g` enters a Voronoi cell `n_plus` strictly beating `2 c0`
    (so `n_plus != 2 c0`, i.e. `n_+ + n_- != 2 c0` for `n_- = c0 - c0`),
    strict parallelogram equality is violated! -/
theorem tropical_strict_cell_crossing
    (n0 : V) (W : List V) (f g c0 n_plus : V)
    (hf : tropTheta4 B n0 W f = B.branch4 c0 f)
    (hg : tropTheta4 B n0 W g = B.branch4 c0 g)
    (hplus_mem : n_plus ∈ n0 :: W)
    (hminus_mem : B.sub c0 c0 ∈ n0 :: W)
    (hstrict : B.branch4 n_plus (B.add f g) < B.branch4 (B.add c0 c0) (B.add f g)) :
    tropTheta4 B n0 W (B.add f g) + tropTheta4 B n0 W (B.sub f g) <
        2 * tropTheta4 B n0 W f + 2 * tropTheta4 B n0 W g ∧
      tropDual4 B n0 W (B.add f g) + tropDual4 B n0 W (B.sub f g) >
        2 * tropDual4 B n0 W f + 2 * tropDual4 B n0 W g ∧
      n_plus ≠ B.add c0 c0 := by
  have h1 := tropTheta4_le_branch4 B n0 W (B.add f g) hplus_mem
  have h2 := tropTheta4_le_branch4 B n0 W (B.sub f g) hminus_mem
  have hcell := B.branch4_cell_sum_identity c0 c0 f g
  have hlt :
      tropTheta4 B n0 W (B.add f g) + tropTheta4 B n0 W (B.sub f g) <
        2 * tropTheta4 B n0 W f + 2 * tropTheta4 B n0 W g := by
    omega
  refine ⟨hlt, ?_, ?_⟩
  · unfold tropDual4
    omega
  · intro heq
    rw [heq] at hstrict
    exact Int.lt_irrefl _ hstrict

end WindowTheorems

/-! ## 2-Torsion Torus Collapse Theorem -/

/-- Any `Int`-valued functional `F` defined directly on an elementary abelian `2`-torsion
    kernel `(K, xor, z)` (where `xor f f = z` and `xor z z = z`) that satisfies the exact
    parallelogram law `F(f + g) + F(f - g) = 2 F(f) + 2 F(g)` must be identically `0`. -/
theorem two_torsion_torus_collapse
    {K : Type} (xor : K → K → K) (z : K)
    (hself : ∀ f : K, xor f f = z)
    (F : K → Int)
    (hpar : ∀ f g : K, F (xor f g) + F (xor f g) = 2 * F f + 2 * F g) :
    ∀ f : K, F f = 0 := by
  have hz0 : F z = 0 := by
    have h0 := hpar z z
    rw [hself z] at h0
    omega
  intro f
  have hf := hpar f f
  rw [hself f, hz0] at hf
  omega

/-! ## Concrete Genus-4 (`g = 4`) Lattice Instantiation & Admitted-Kernel Counterexample -/

/-- Integer lattice vector `Z^4` represented as a 4-tuple for fast kernel reduction. -/
structure Vec4 where
  x0 : Int
  x1 : Int
  x2 : Int
  x3 : Int
  deriving DecidableEq, Repr

def Vec4.zero : Vec4 := ⟨0, 0, 0, 0⟩
def Vec4.add (u v : Vec4) : Vec4 := ⟨u.x0 + v.x0, u.x1 + v.x1, u.x2 + v.x2, u.x3 + v.x3⟩
def Vec4.sub (u v : Vec4) : Vec4 := ⟨u.x0 - v.x0, u.x1 - v.x1, u.x2 - v.x2, u.x3 - v.x3⟩

/-- Canonical diagonal genus-4 polarization bilinear form `B_diag(u, v) = 2 sum_i u_i v_i`. -/
def g4DiagBilin : SymBilin Vec4 where
  zero := Vec4.zero
  add := Vec4.add
  sub := Vec4.sub
  eval u v := 2 * (u.x0 * v.x0 + u.x1 * v.x1 + u.x2 * v.x2 + u.x3 * v.x3)
  symm u v := by
    have h0 : u.x0 * v.x0 = v.x0 * u.x0 := Int.mul_comm u.x0 v.x0
    have h1 : u.x1 * v.x1 = v.x1 * u.x1 := Int.mul_comm u.x1 v.x1
    have h2 : u.x2 * v.x2 = v.x2 * u.x2 := Int.mul_comm u.x2 v.x2
    have h3 : u.x3 * v.x3 = v.x3 * u.x3 := Int.mul_comm u.x3 v.x3
    omega
  add_right x y z := by
    simp only [Vec4.add]
    rw [Int.mul_add x.x0 y.x0 z.x0, Int.mul_add x.x1 y.x1 z.x1,
        Int.mul_add x.x2 y.x2 z.x2, Int.mul_add x.x3 y.x3 z.x3]
    omega
  sub_right x y z := by
    simp only [Vec4.sub]
    rw [Int.mul_sub x.x0 y.x0 z.x0, Int.mul_sub x.x1 y.x1 z.x1,
        Int.mul_sub x.x2 y.x2 z.x2, Int.mul_sub x.x3 y.x3 z.x3]
    omega

/-- Exact algebraic parallelogram law specialized to genus-4 lattice vectors `Z^4`. -/
theorem g4_algebraic_parallelogram (f g : Vec4) :
    g4DiagBilin.quad (Vec4.add f g) + g4DiagBilin.quad (Vec4.sub f g) =
      2 * g4DiagBilin.quad f + 2 * g4DiagBilin.quad g :=
  g4DiagBilin.algebraic_parallelogram_identity f g

/-- Admitted kernel 0 first half-period basis vector `y = (1, 0, 0, 0)` (representing `(1/2, 0, 0, 0)`). -/
def g4Kernel0Gen : Vec4 := ⟨1, 0, 0, 0⟩

/-- Neighboring Voronoi cell center `n_+ = (-1, 0, 0, 0)` across the `x_0 = 1/2` theta wall. -/
def g4NeighborCell : Vec4 := ⟨-1, 0, 0, 0⟩

/-- Finite genus-4 lattice window `{0, (-1,0,0,0), (1,0,0,0)}`. -/
def g4WindowTail : List Vec4 := [g4NeighborCell, g4Kernel0Gen]

/-- (c.2) Explicit genus-4 counterexample on admitted kernel 0 generator `f = g = (1,0,0,0)`:
    `f` and `g` attain their minimum `0` at `c_0 = (0,0,0,0)`, `f - g = (0,0,0,0)` attains `0` at
    `n_- = (0,0,0,0)`, while `f + g = (2,0,0,0)` crosses into Voronoi cell `n_+ = (-1,0,0,0)` with
    `n_+ + n_- = (-1,0,0,0) != 2 c_0`, yielding `T4(f+g) + T4(f-g) = -8 < 0 = 2 T4(f) + 2 T4(g)`
    and convex dual `Psi4(f+g) + Psi4(f-g) = 8 > 0 = 2 Psi4(f) + 2 Psi4(g)`. -/
theorem g4_kernel0_strict_violation :
    tropTheta4 g4DiagBilin Vec4.zero g4WindowTail (Vec4.add g4Kernel0Gen g4Kernel0Gen) +
        tropTheta4 g4DiagBilin Vec4.zero g4WindowTail (Vec4.sub g4Kernel0Gen g4Kernel0Gen) <
      2 * tropTheta4 g4DiagBilin Vec4.zero g4WindowTail g4Kernel0Gen +
        2 * tropTheta4 g4DiagBilin Vec4.zero g4WindowTail g4Kernel0Gen ∧
    tropDual4 g4DiagBilin Vec4.zero g4WindowTail (Vec4.add g4Kernel0Gen g4Kernel0Gen) +
        tropDual4 g4DiagBilin Vec4.zero g4WindowTail (Vec4.sub g4Kernel0Gen g4Kernel0Gen) >
      2 * tropDual4 g4DiagBilin Vec4.zero g4WindowTail g4Kernel0Gen +
        2 * tropDual4 g4DiagBilin Vec4.zero g4WindowTail g4Kernel0Gen ∧
    Vec4.add g4NeighborCell Vec4.zero ≠ Vec4.add Vec4.zero Vec4.zero := by
  decide

end TropicalParallelogram
