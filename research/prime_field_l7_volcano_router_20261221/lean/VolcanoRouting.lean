/-
  VolcanoRouting.lean — Core Lean 4 (zero external dependencies)
  Formalizes three structural theorems for priced isogeny-volcano routing
  (`L7-VOLCANO-ROUTER-20261221`):
    (1) Group-homomorphism discrete-logarithm transport (`phi([k]G) = [k]phi(G)`)
        and exact bidirectional DLP equivalence / injectivity on the `r`-torsion
        subgroup `E[r]` under separable prime-to-`r` isogenies (`u * deg(phi) = 1 + v * r`),
        extended across arbitrary multi-hop volcano paths.
    (2) Multiplicativity of composed isogeny degrees (`deg(psi ∘ phi) = deg(psi) * deg(phi)`)
        and quadratic canonical-height scaling (`h_hat(phi_P(X)) = deg(P) * h_hat(X)`,
        with dual round-trip `[D]` scaling `D^2 * h_hat(X)`) along volcano paths.
    (3) Global optimality of non-negative edge-cost Dijkstra volcano routing for
        the combined transfer-plus-descent objective `cost(path) + terminalCost(v)`.
-/

namespace VolcanoRouting

/-! ## 1. Additive Abelian Groups, Homomorphisms, and Prime-to-`r` Isogeny DLP Transport -/

/-- An additive abelian group modelling an elliptic-curve point group `E(F_p)`. -/
structure AbelianGroup (A : Type u) where
  zero : A
  add : A → A → A
  neg : A → A
  add_assoc : ∀ x y z : A, add (add x y) z = add x (add y z)
  zero_add : ∀ x : A, add zero x = x
  add_zero : ∀ x : A, add x zero = x
  neg_add_cancel : ∀ x : A, add (neg x) x = zero
  add_comm : ∀ x y : A, add x y = add y x

/-- Natural-number scalar multiplication `[k] P` in an additive abelian group. -/
def nsmul {A : Type u} (E : AbelianGroup A) : Nat → A → A
  | 0, _ => E.zero
  | k + 1, P => E.add P (nsmul E k P)

theorem nsmul_zero_right {A : Type u} (E : AbelianGroup A) (k : Nat) :
    nsmul E k E.zero = E.zero := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [nsmul, ih]
    exact E.zero_add E.zero

theorem nsmul_one {A : Type u} (E : AbelianGroup A) (P : A) :
    nsmul E 1 P = P := by
  simp only [nsmul]
  exact E.add_zero P

theorem nsmul_add {A : Type u} (E : AbelianGroup A) (m n : Nat) (P : A) :
    nsmul E (m + n) P = E.add (nsmul E m P) (nsmul E n P) := by
  induction m with
  | zero =>
    simp only [Nat.zero_add, nsmul]
    exact (E.zero_add (nsmul E n P)).symm
  | succ m ih =>
    have hstep : m + 1 + n = (m + n) + 1 := Nat.succ_add m n
    rw [hstep]
    simp only [nsmul, ih]
    exact (E.add_assoc P (nsmul E m P) (nsmul E n P)).symm

theorem nsmul_mul {A : Type u} (E : AbelianGroup A) (m n : Nat) (P : A) :
    nsmul E (m * n) P = nsmul E m (nsmul E n P) := by
  induction m with
  | zero =>
    simp [nsmul]
  | succ m ih =>
    rw [Nat.succ_mul, nsmul_add, ih, Nat.add_comm]
    rw [nsmul_add, nsmul_one, E.add_comm]

/-- A group homomorphism `phi : E1 → E2` (every isogeny is a group homomorphism). -/
structure GroupHom {A : Type u} {B : Type v} (E1 : AbelianGroup A) (E2 : AbelianGroup B) where
  map : A → B
  map_zero : map E1.zero = E2.zero
  map_add : ∀ x y : A, map (E1.add x y) = E2.add (map x) (map y)

/-- Identity homomorphism on `E`. -/
def GroupHom.id {A : Type u} (E : AbelianGroup A) : GroupHom E E where
  map := fun x => x
  map_zero := rfl
  map_add := fun _ _ => rfl

/-- Composition of group homomorphisms `psi ∘ phi`. -/
def GroupHom.comp {A : Type u} {B : Type v} {C : Type w}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B} {E3 : AbelianGroup C}
    (psi : GroupHom E2 E3) (phi : GroupHom E1 E2) : GroupHom E1 E3 where
  map := fun x => psi.map (phi.map x)
  map_zero := by rw [phi.map_zero, psi.map_zero]
  map_add := fun x y => by rw [phi.map_add, psi.map_add]

/-- Every group homomorphism commutes with scalar multiplication: `phi([k] G) = [k] phi(G)`. -/
theorem GroupHom.map_nsmul {A : Type u} {B : Type v}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B}
    (phi : GroupHom E1 E2) (k : Nat) (G : A) :
    phi.map (nsmul E1 k G) = nsmul E2 k (phi.map G) := by
  induction k with
  | zero => exact phi.map_zero
  | succ k ih =>
    simp only [nsmul, phi.map_add, ih]

/-- Forward discrete-logarithm transport: `[k] G = Q` implies `[k] phi(G) = phi(Q)`. -/
theorem GroupHom.dlp_forward {A : Type u} {B : Type v}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B}
    (phi : GroupHom E1 E2) (k : Nat) (G Q : A)
    (h : nsmul E1 k G = Q) :
    nsmul E2 k (phi.map G) = phi.map Q := by
  rw [← phi.map_nsmul, h]

/-- If `P ∈ E[r]` (`[r] P = 0`), then `[k] P ∈ E[r]` for every scalar `k`. -/
theorem r_torsion_nsmul {A : Type u} (E : AbelianGroup A) (r k : Nat) (P : A)
    (hr : nsmul E r P = E.zero) :
    nsmul E r (nsmul E k P) = E.zero := by
  rw [← nsmul_mul, Nat.mul_comm, nsmul_mul, hr, nsmul_zero_right]

/-- A separable isogeny `phi : E1 → E2` of degree `deg` paired with its dual isogeny
    `dual : E2 → E1` satisfying `dual(phi(P)) = [deg] P`. -/
structure DualIsogenyPair {A : Type u} {B : Type v}
    (E1 : AbelianGroup A) (E2 : AbelianGroup B) where
  phi : GroupHom E1 E2
  dual : GroupHom E2 E1
  deg : Nat
  dual_comp_phi : ∀ P : A, dual.map (phi.map P) = nsmul E1 deg P

/-- Composition of dual-equipped isogeny pairs multiplies degrees:
    `(dual_1 ∘ dual_2)(psi(phi(P))) = [deg(psi) * deg(phi)] P`. -/
def DualIsogenyPair.comp {A : Type u} {B : Type v} {C : Type w}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B} {E3 : AbelianGroup C}
    (iso2 : DualIsogenyPair E2 E3) (iso1 : DualIsogenyPair E1 E2) :
    DualIsogenyPair E1 E3 where
  phi := GroupHom.comp iso2.phi iso1.phi
  dual := GroupHom.comp iso1.dual iso2.dual
  deg := iso2.deg * iso1.deg
  dual_comp_phi := fun P => by
    simp only [GroupHom.comp]
    rw [iso2.dual_comp_phi (iso1.phi.map P)]
    rw [iso1.dual.map_nsmul]
    rw [iso1.dual_comp_phi P]
    rw [← nsmul_mul]

/-- Injectivity on `E1[r]` when `gcd(deg phi, r) = 1`, witnessed by `u * deg = 1 + v * r`. -/
theorem isogeny_injective_on_r_torsion {A : Type u} {B : Type v}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B}
    (iso : DualIsogenyPair E1 E2) (r u v : Nat)
    (hcop : u * iso.deg = 1 + v * r)
    {x y : A} (hx : nsmul E1 r x = E1.zero) (hy : nsmul E1 r y = E1.zero)
    (heq : iso.phi.map x = iso.phi.map y) :
    x = y := by
  have h1 : nsmul E1 u (iso.dual.map (iso.phi.map x)) =
            nsmul E1 u (iso.dual.map (iso.phi.map y)) := by
    rw [heq]
  rw [iso.dual_comp_phi x, iso.dual_comp_phi y] at h1
  rw [← nsmul_mul, ← nsmul_mul, hcop] at h1
  rw [nsmul_add, nsmul_add, nsmul_one, nsmul_one] at h1
  rw [nsmul_mul E1 v r x, nsmul_mul E1 v r y, hx, hy] at h1
  rw [nsmul_zero_right, E1.add_zero, E1.add_zero] at h1
  exact h1

/-- Trivial kernel intersection `ker(phi) ∩ E1[r] = {0}` when `u * deg = 1 + v * r`. -/
theorem isogeny_trivial_kernel_on_r_torsion {A : Type u} {B : Type v}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B}
    (iso : DualIsogenyPair E1 E2) (r u v : Nat)
    (hcop : u * iso.deg = 1 + v * r)
    {P : A} (hP : nsmul E1 r P = E1.zero)
    (hker : iso.phi.map P = E2.zero) :
    P = E1.zero := by
  apply isogeny_injective_on_r_torsion iso r u v hcop hP (nsmul_zero_right E1 r)
  rw [hker, iso.phi.map_zero]

/-- Exact bidirectional DLP invariance under prime-to-`r` isogeny transport:
    for `G, Q ∈ E1[r]`, `[k] phi(G) = phi(Q)` if and only if `[k] G = Q`. -/
theorem isogeny_dlp_iff {A : Type u} {B : Type v}
    {E1 : AbelianGroup A} {E2 : AbelianGroup B}
    (iso : DualIsogenyPair E1 E2) (r u v k : Nat)
    (hcop : u * iso.deg = 1 + v * r)
    {G Q : A} (hG : nsmul E1 r G = E1.zero) (hQ : nsmul E1 r Q = E1.zero) :
    (nsmul E2 k (iso.phi.map G) = iso.phi.map Q) ↔ (nsmul E1 k G = Q) := by
  constructor
  · intro h_img
    rw [← iso.phi.map_nsmul] at h_img
    exact isogeny_injective_on_r_torsion iso r u v hcop (r_torsion_nsmul E1 r k G hG) hQ h_img
  · intro h_src
    exact iso.phi.dlp_forward k G Q h_src

/-- Coprimality witnesses `u_i * d_i = 1 + v_i * r` compose multiplicatively along paths. -/
theorem coprime_witness_mul (d2 d1 r u2 v2 u1 v1 : Nat)
    (h2 : u2 * d2 = 1 + v2 * r) (h1 : u1 * d1 = 1 + v1 * r) :
    (u1 * u2) * (d2 * d1) = 1 + (v1 + u1 * d1 * v2) * r := by
  have hcomm : (u1 * u2) * (d2 * d1) = (u1 * d1) * (u2 * d2) := by
    rw [Nat.mul_assoc u1 u2 (d2 * d1)]
    rw [← Nat.mul_assoc u2 d2 d1]
    rw [Nat.mul_comm (u2 * d2) d1]
    rw [← Nat.mul_assoc u1 d1 (u2 * d2)]
  rw [hcomm, h2, Nat.mul_add, Nat.mul_one]
  rw [h1]
  rw [Nat.add_assoc, ← Nat.mul_assoc (1 + v1 * r) v2 r, ← Nat.add_mul, ← h1]

/-! ## 2. Canonical-Height Degree Scaling Along Composed Volcano Paths -/

/-- A degree-weighted morphism between vertex curve types scaling canonical height by `deg`. -/
structure HeightIsogeny {V : Type u} (Point : V → Type v)
    (hHat : ∀ w : V, Point w → Int) (u w : V) where
  map : Point u → Point w
  deg : Nat
  height_scale : ∀ P : Point u, hHat w (map P) = Int.ofNat deg * hHat u P

/-- Composition of height-scaling isogenies multiplies degrees. -/
def HeightIsogeny.comp {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u x w : V}
    (psi : HeightIsogeny Point hHat x w) (phi : HeightIsogeny Point hHat u x) :
    HeightIsogeny Point hHat u w where
  map := fun P => psi.map (phi.map P)
  deg := psi.deg * phi.deg
  height_scale := fun P => by
    rw [psi.height_scale (phi.map P), phi.height_scale P]
    change (psi.deg : Int) * ((phi.deg : Int) * hHat u P) = ((psi.deg * phi.deg : Nat) : Int) * hHat u P
    rw [Int.natCast_mul, Int.mul_assoc]

theorem HeightIsogeny.comp_deg {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u x w : V}
    (psi : HeightIsogeny Point hHat x w) (phi : HeightIsogeny Point hHat u x) :
    (HeightIsogeny.comp psi phi).deg = psi.deg * phi.deg := rfl

/-- Multi-hop isogeny path across an isogeny volcano. -/
inductive VolcanoIsogenyPath {V : Type u} (Point : V → Type v)
    (hHat : ∀ w : V, Point w → Int) : V → V → Type (max u v) where
  | nil (u : V) : VolcanoIsogenyPath Point hHat u u
  | cons {u x w : V} (edge : HeightIsogeny Point hHat u x)
      (rest : VolcanoIsogenyPath Point hHat x w) : VolcanoIsogenyPath Point hHat u w

/-- Total composed degree of a volcano path (product of edge degrees). -/
def pathDegree {V : Type u} {Point : V → Type v} {hHat : ∀ w : V, Point w → Int}
    {u w : V} : VolcanoIsogenyPath Point hHat u w → Nat
  | .nil _ => 1
  | .cons edge rest => pathDegree rest * edge.deg

/-- Point transport along a multi-hop volcano path. -/
def evalVolcanoPath {V : Type u} {Point : V → Type v} {hHat : ∀ w : V, Point w → Int}
    {u w : V} : VolcanoIsogenyPath Point hHat u w → Point u → Point w
  | .nil _, P => P
  | .cons edge rest, P => evalVolcanoPath rest (edge.map P)

/-- Path concatenation across volcano vertices. -/
def VolcanoIsogenyPath.append {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u x w : V} :
    VolcanoIsogenyPath Point hHat u x → VolcanoIsogenyPath Point hHat x w →
    VolcanoIsogenyPath Point hHat u w
  | .nil _, q => q
  | .cons edge rest, q => .cons edge (rest.append q)

/-- Composed degree is multiplicative under path concatenation. -/
theorem pathDegree_append {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u x w : V}
    (p : VolcanoIsogenyPath Point hHat u x) (q : VolcanoIsogenyPath Point hHat x w) :
    pathDegree (p.append q) = pathDegree q * pathDegree p := by
  induction p with
  | nil _ =>
    simp [VolcanoIsogenyPath.append, pathDegree]
  | cons edge rest ih =>
    simp only [VolcanoIsogenyPath.append, pathDegree, ih]
    exact Nat.mul_assoc (pathDegree q) (pathDegree rest) edge.deg

/-- Canonical height scales by the exact product of edge degrees along any volcano path:
    `h_hat(phi_P(X)) = deg(P) * h_hat(X)`. -/
theorem volcano_path_height_scaling {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u w : V}
    (p : VolcanoIsogenyPath Point hHat u w) (X : Point u) :
    hHat w (evalVolcanoPath p X) = Int.ofNat (pathDegree p) * hHat u X := by
  induction p with
  | nil _ =>
    simp [evalVolcanoPath, pathDegree]
  | @cons u' x' w' edge rest ih =>
    simp only [evalVolcanoPath, pathDegree]
    rw [ih (edge.map X), edge.height_scale X]
    change (pathDegree rest : Int) * ((edge.deg : Int) * hHat u' X) =
      ((pathDegree rest * edge.deg : Nat) : Int) * hHat u' X
    rw [Int.natCast_mul, Int.mul_assoc]

/-- Round-trip composition of a path `p : u ~> w` of degree `D` with a dual path `pDual : w ~> u`
    of degree `D` multiplying points by `[D]` induces quadratic `D^2` height scaling. -/
theorem dual_roundtrip_quadratic_height {V : Type u} {Point : V → Type v}
    {hHat : ∀ w : V, Point w → Int} {u w : V}
    (p : VolcanoIsogenyPath Point hHat u w)
    (pDual : VolcanoIsogenyPath Point hHat w u)
    (hDeg : pathDegree pDual = pathDegree p)
    (mulD : Point u → Point u)
    (hRound : ∀ X : Point u, evalVolcanoPath pDual (evalVolcanoPath p X) = mulD X)
    (X : Point u) :
    hHat u (mulD X) = Int.ofNat (pathDegree p * pathDegree p) * hHat u X := by
  rw [← hRound X]
  rw [volcano_path_height_scaling pDual (evalVolcanoPath p X)]
  rw [volcano_path_height_scaling p X, hDeg]
  change (pathDegree p : Int) * ((pathDegree p : Int) * hHat u X) =
    ((pathDegree p * pathDegree p : Nat) : Int) * hHat u X
  rw [Int.natCast_mul, Int.mul_assoc]

/-! ## 3. Global Optimality of Non-Negative Edge-Cost Dijkstra Volcano Routing -/

/-- A non-negatively priced directed isogeny edge `src → dst` with `Nat` cost. -/
structure PricedEdge (V : Type u) where
  src : V
  dst : V
  cost : Nat

/-- A valid directed path in `edges` from `u` to `w` (built by appending edges at the tail). -/
inductive ValidRoute {V : Type u} (edges : List (PricedEdge V)) : V → V → Type u where
  | nil (u : V) : ValidRoute edges u u
  | snoc {u x w : V} (pref : ValidRoute edges u x) (e : PricedEdge V)
      (hMem : e ∈ edges) (hSrc : e.src = x) (hDst : e.dst = w) : ValidRoute edges u w

/-- Sum of non-negative edge prices along a valid route. -/
def routeTransferCost {V : Type u} {edges : List (PricedEdge V)} {u w : V} :
    ValidRoute edges u w → Nat
  | .nil _ => 0
  | .snoc pref e _ _ _ => routeTransferCost pref + e.cost

/-- Total priced routing objective: transfer edge cost plus terminal target-descent cost `tau(w)`. -/
def totalPricedCost {V : Type u} {edges : List (PricedEdge V)} (tau : V → Nat)
    {u w : V} (route : ValidRoute edges u w) : Nat :=
  routeTransferCost route + tau w

/-- A verified Dijkstra shortest-path distance table from `src` over `edges`. -/
structure DijkstraTable {V : Type u} (edges : List (PricedEdge V)) (src : V) where
  dist : V → Nat
  dist_src : dist src = 0
  relax : ∀ e : PricedEdge V, e ∈ edges → dist e.dst ≤ dist e.src + e.cost

/-- Core Bellman–Dijkstra lower bound: for every valid path `src ~> w`,
    `dist(w) ≤ routeTransferCost(route)`. -/
theorem dijkstra_dist_le_route_cost {V : Type u} {edges : List (PricedEdge V)} {src : V}
    (tbl : DijkstraTable edges src) :
    ∀ {w : V} (route : ValidRoute edges src w), tbl.dist w ≤ routeTransferCost route := by
  intro w route
  induction route with
  | nil =>
    simp [routeTransferCost, tbl.dist_src]
  | snoc pref e hMem hSrc hDst ih =>
    simp only [routeTransferCost]
    have hRel : tbl.dist e.dst ≤ tbl.dist e.src + e.cost := tbl.relax e hMem
    rw [hSrc, hDst] at hRel
    exact Nat.le_trans hRel (Nat.add_le_add_right ih e.cost)

/-- Global optimality of Dijkstra volcano routing: if `bestRoute` realizes `dist(vStar)` and
    `vStar` minimizes `dist(w) + tau(w)`, then `bestRoute` achieves the global minimum of
    `routeTransferCost(P) + tau(w)` across all vertices `w` and all valid paths `P : src ~> w`. -/
theorem dijkstra_router_globally_optimal {V : Type u} {edges : List (PricedEdge V)} {src : V}
    (tbl : DijkstraTable edges src) (tau : V → Nat)
    (vStar : V) (bestRoute : ValidRoute edges src vStar)
    (hExact : routeTransferCost bestRoute = tbl.dist vStar)
    (hMin : ∀ w : V, tbl.dist vStar + tau vStar ≤ tbl.dist w + tau w) :
    ∀ (w : V) (route : ValidRoute edges src w),
      totalPricedCost tau bestRoute ≤ totalPricedCost tau route := by
  intro w route
  unfold totalPricedCost
  rw [hExact]
  have h1 : tbl.dist vStar + tau vStar ≤ tbl.dist w + tau w := hMin w
  have h2 : tbl.dist w ≤ routeTransferCost route := dijkstra_dist_le_route_cost tbl route
  exact Nat.le_trans h1 (Nat.add_le_add_right h2 (tau w))

/-- Strict improvement on a planted weighted volcano whenever climbing to `vCrater` costs less
    in `ISO1` transfer than the saved terminal target-descent cost `tau(src) - tau(vCrater)`. -/
theorem planted_volcano_strict_improvement {V : Type u} {edges : List (PricedEdge V)} {src : V}
    (tbl : DijkstraTable edges src) (tau : V → Nat)
    (vCrater : V) (craterRoute : ValidRoute edges src vCrater)
    (hExact : routeTransferCost craterRoute = tbl.dist vCrater)
    (hGain : tbl.dist vCrater + tau vCrater < tau src) :
    totalPricedCost tau craterRoute < totalPricedCost tau (ValidRoute.nil (edges := edges) src) := by
  unfold totalPricedCost
  rw [hExact]
  have hnil : routeTransferCost (ValidRoute.nil (edges := edges) src) = 0 := rfl
  rw [hnil, Nat.zero_add]
  exact hGain

end VolcanoRouting
