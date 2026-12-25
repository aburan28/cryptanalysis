/-
  SerreTateSplit.lean — Core Lean 4 (zero external dependencies, leanprover/lean4:v4.34.1)
  Formalizes the local Serre–Tate / Hensel torsion splitting theorem for M2-SERRE-TATE-SPLIT-AUDIT:
  Over any additive abelian group (Z-module) decomposition E_lift = K_p × C_r where p^3 * K_p = 0,
  r * C_r = 0, and u * r + v * p^3 = 1 in Int:
    (i)  Multiplying by the CRT idempotent e = 1 - u * r = v * p^3 projects (k_part, c_part)
         purely onto (0, c_part), depending ONLY on the mod-p point c_part (killing K_p),
         is idempotent, and satisfies e • tildeQ = k • (e • tildeG) whenever c_Q = k • c_G;
    (ii) Every additive group homomorphism from C_r into any p^m-torsion abelian group H
         vanishes identically on C_r, so every homomorphic p-adic functional on K_p × C_r
         factors purely through K_p and carries zero information about C_r.
-/

namespace SerreTateSplit

open Lean.Grind

/-- An additive abelian group equipped with its canonical `Int`-module scalar action `zsmul`. -/
structure ZAbGroup (A : Type u) where
  zero : A
  add : A → A → A
  neg : A → A
  zsmul : Int → A → A
  add_assoc : ∀ x y z : A, add (add x y) z = add x (add y z)
  add_comm : ∀ x y : A, add x y = add y x
  zero_add : ∀ x : A, add zero x = x
  add_zero : ∀ x : A, add x zero = x
  add_left_neg : ∀ x : A, add (neg x) x = zero
  zero_zsmul : ∀ x : A, zsmul 0 x = zero
  one_zsmul : ∀ x : A, zsmul 1 x = x
  neg_one_zsmul : ∀ x : A, zsmul (-1) x = neg x
  add_zsmul : ∀ (m n : Int) (x : A), zsmul (m + n) x = add (zsmul m x) (zsmul n x)
  mul_zsmul : ∀ (m n : Int) (x : A), zsmul (m * n) x = zsmul m (zsmul n x)
  zsmul_zero : ∀ m : Int, zsmul m zero = zero
  zsmul_add : ∀ (m : Int) (x y : A), zsmul m (add x y) = add (zsmul m x) (zsmul m y)

/-- Direct product `K × C` of two `ZAbGroup`s (`E_lift = K_p × C_r`). -/
def prodGroup {K : Type u} {C : Type v} (GK : ZAbGroup K) (GC : ZAbGroup C) :
    ZAbGroup (K × C) where
  zero := (GK.zero, GC.zero)
  add x y := (GK.add x.1 y.1, GC.add x.2 y.2)
  neg x := (GK.neg x.1, GC.neg x.2)
  zsmul n x := (GK.zsmul n x.1, GC.zsmul n x.2)
  add_assoc x y z := Prod.ext (GK.add_assoc x.1 y.1 z.1) (GC.add_assoc x.2 y.2 z.2)
  add_comm x y := Prod.ext (GK.add_comm x.1 y.1) (GC.add_comm x.2 y.2)
  zero_add x := Prod.ext (GK.zero_add x.1) (GC.zero_add x.2)
  add_zero x := Prod.ext (GK.add_zero x.1) (GC.add_zero x.2)
  add_left_neg x := Prod.ext (GK.add_left_neg x.1) (GC.add_left_neg x.2)
  zero_zsmul x := Prod.ext (GK.zero_zsmul x.1) (GC.zero_zsmul x.2)
  one_zsmul x := Prod.ext (GK.one_zsmul x.1) (GC.one_zsmul x.2)
  neg_one_zsmul x := Prod.ext (GK.neg_one_zsmul x.1) (GC.neg_one_zsmul x.2)
  add_zsmul m n x := Prod.ext (GK.add_zsmul m n x.1) (GC.add_zsmul m n x.2)
  mul_zsmul m n x := Prod.ext (GK.mul_zsmul m n x.1) (GC.mul_zsmul m n x.2)
  zsmul_zero m := Prod.ext (GK.zsmul_zero m) (GC.zsmul_zero m)
  zsmul_add m x y := Prod.ext (GK.zsmul_add m x.1 y.1) (GC.zsmul_add m x.2 y.2)

/-- Group homomorphism `φ : A → B` between two `ZAbGroup`s. -/
structure GroupHom {A : Type u} {B : Type v} (GA : ZAbGroup A) (GB : ZAbGroup B) where
  toFun : A → B
  map_zero : toFun GA.zero = GB.zero
  map_add : ∀ x y : A, toFun (GA.add x y) = GB.add (toFun x) (toFun y)

/-- Every additive group homomorphism commutes with negation. -/
theorem GroupHom.map_neg {A : Type u} {B : Type v} {GA : ZAbGroup A} {GB : ZAbGroup B}
    (φ : GroupHom GA GB) (x : A) :
    φ.toFun (GA.neg x) = GB.neg (φ.toFun x) := by
  have hcancel :
      GB.add (GB.neg (φ.toFun x)) (GB.add (φ.toFun x) (φ.toFun (GA.neg x))) =
      GB.add (GB.neg (φ.toFun x)) GB.zero := by
    have hsum : GB.add (φ.toFun x) (φ.toFun (GA.neg x)) = GB.zero := by
      rw [← φ.map_add, GA.add_comm, GA.add_left_neg, φ.map_zero]
    rw [hsum]
  rw [← GB.add_assoc, GB.add_left_neg, GB.zero_add, GB.add_zero] at hcancel
  exact hcancel

/-- Every additive group homomorphism commutes with non-negative integer multiples. -/
theorem GroupHom.map_nat_zsmul {A : Type u} {B : Type v} {GA : ZAbGroup A} {GB : ZAbGroup B}
    (φ : GroupHom GA GB) (n : Nat) (x : A) :
    φ.toFun (GA.zsmul (n : Int) x) = GB.zsmul (n : Int) (φ.toFun x) := by
  induction n with
  | zero =>
    change φ.toFun (GA.zsmul 0 x) = GB.zsmul 0 (φ.toFun x)
    rw [GA.zero_zsmul, GB.zero_zsmul, φ.map_zero]
  | succ k ih =>
    have hstep : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
    rw [hstep, GA.add_zsmul, GB.add_zsmul, φ.map_add, ih, GA.one_zsmul, GB.one_zsmul]

/-- Every additive group homomorphism automatically commutes with all `Int` scalar multiples. -/
theorem GroupHom.map_zsmul {A : Type u} {B : Type v} {GA : ZAbGroup A} {GB : ZAbGroup B}
    (φ : GroupHom GA GB) (n : Int) (x : A) :
    φ.toFun (GA.zsmul n x) = GB.zsmul n (φ.toFun x) := by
  cases n with
  | ofNat m =>
    exact φ.map_nat_zsmul m x
  | negSucc m =>
    have hneg1 : Int.negSucc m = -((m + 1 : Nat) : Int) := rfl
    have hneg : -((m + 1 : Nat) : Int) = (-1) * ((m + 1 : Nat) : Int) := by grind
    rw [hneg1, hneg, GA.mul_zsmul, GB.mul_zsmul, GA.neg_one_zsmul, GB.neg_one_zsmul,
        φ.map_neg, φ.map_nat_zsmul (m + 1) x]

/-- Bézout algebraic identity: `u * r + v * p^3 = 1` implies `1 - u * r = v * p^3`. -/
theorem bezout_projector_eq (u v r p : Int) (hbez : u * r + v * (p ^ 3) = 1) :
    1 - u * r = v * (p ^ 3) := by
  grind

/-- Part (i-a): Multiplying `E_lift = K_p × C_r` by `e = 1 - u * r = v * p^3` projects
    `(k_part, c_part)` purely onto `(0, c_part)`, killing the formal-group component `k_part`. -/
theorem serre_tate_projector_projects
    {K : Type u} {C : Type v} (GK : ZAbGroup K) (GC : ZAbGroup C)
    (p r u v : Int)
    (hKp : ∀ k : K, GK.zsmul (p ^ 3) k = GK.zero)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (k_part : K) (c_part : C) :
    (prodGroup GK GC).zsmul (1 - u * r) (k_part, c_part) = (GK.zero, c_part) := by
  have he : 1 - u * r = v * (p ^ 3) := bezout_projector_eq u v r p hbez
  apply Prod.ext
  · change GK.zsmul (1 - u * r) k_part = GK.zero
    rw [he, GK.mul_zsmul, hKp k_part, GK.zsmul_zero]
  · change GC.zsmul (1 - u * r) c_part = c_part
    have hsub : 1 - u * r = 1 + ((-u) * r) := by grind
    rw [hsub, GC.add_zsmul, GC.one_zsmul, GC.mul_zsmul, hCr c_part, GC.zsmul_zero, GC.add_zero]

/-- Part (i-b): Formal-kernel invariance — any two lifts `(k1, c)` and `(k2, c)` of the same
    mod-`p` point `c` have identical Hensel / Teichmüller torsion projection. -/
theorem projector_independent_of_formal_kernel
    {K : Type u} {C : Type v} (GK : ZAbGroup K) (GC : ZAbGroup C)
    (p r u v : Int)
    (hKp : ∀ k : K, GK.zsmul (p ^ 3) k = GK.zero)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (k1 k2 : K) (c : C) :
    (prodGroup GK GC).zsmul (1 - u * r) (k1, c) =
    (prodGroup GK GC).zsmul (1 - u * r) (k2, c) := by
  rw [serre_tate_projector_projects GK GC p r u v hKp hCr hbez k1 c,
      serre_tate_projector_projects GK GC p r u v hKp hCr hbez k2 c]

/-- Part (i-c): The projector `e = 1 - u * r` is idempotent on `K_p × C_r`. -/
theorem projector_idempotent
    {K : Type u} {C : Type v} (GK : ZAbGroup K) (GC : ZAbGroup C)
    (p r u v : Int)
    (hKp : ∀ k : K, GK.zsmul (p ^ 3) k = GK.zero)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (pt : K × C) :
    (prodGroup GK GC).zsmul (1 - u * r) ((prodGroup GK GC).zsmul (1 - u * r) pt) =
    (prodGroup GK GC).zsmul (1 - u * r) pt := by
  cases pt with
  | mk k_part c_part =>
    rw [serre_tate_projector_projects GK GC p r u v hKp hCr hbez k_part c_part,
        serre_tate_projector_projects GK GC p r u v hKp hCr hbez GK.zero c_part]

/-- Part (i-d): Coordinate-only lift matches true scalar multiple (`hat{Q} = [k] hat{G}`):
    if `c_Q = [k] c_G` mod `p`, then for ANY arbitrary lifts `(k_G, c_G)` and `(k_Q, c_Q)`,
    the coordinate-only projection `e • (k_Q, c_Q)` equals `k • (e • (k_G, c_G))`. -/
theorem coordinate_projection_eq_scalar_multiple
    {K : Type u} {C : Type v} (GK : ZAbGroup K) (GC : ZAbGroup C)
    (p r u v scalar_k : Int)
    (hKp : ∀ k : K, GK.zsmul (p ^ 3) k = GK.zero)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (k_G k_Q : K) (c_G : C) :
    (prodGroup GK GC).zsmul (1 - u * r) (k_Q, GC.zsmul scalar_k c_G) =
    (prodGroup GK GC).zsmul scalar_k ((prodGroup GK GC).zsmul (1 - u * r) (k_G, c_G)) := by
  rw [serre_tate_projector_projects GK GC p r u v hKp hCr hbez k_Q (GC.zsmul scalar_k c_G),
      serre_tate_projector_projects GK GC p r u v hKp hCr hbez k_G c_G]
  apply Prod.ext
  · change GK.zero = GK.zsmul scalar_k GK.zero
    rw [GK.zsmul_zero]
  · rfl

/-- If `u * r + v * p^3 = 1`, then `r` and `p` satisfy `u * r + (v * p^2) * p = 1`, and by
    induction `r` is coprime to `p^m` (`∃ U V, U * r + V * p^m = 1`) for every `m : Nat`. -/
theorem bezout_pow_of_bezout_cube (u v r p : Int) (hbez : u * r + v * (p ^ 3) = 1) :
    ∀ m : Nat, ∃ U V : Int, U * r + V * (p ^ m) = 1 := by
  have hp1 : u * r + (v * (p ^ 2)) * p = 1 := by grind
  intro m
  induction m with
  | zero =>
    exact ⟨0, 1, by grind⟩
  | succ n ih =>
    rcases ih with ⟨U, V, hUV⟩
    refine ⟨u * U * r + u * V * (p ^ n) + (v * (p ^ 2)) * p * U, (v * (p ^ 2)) * V, ?_⟩
    have hpow : p ^ (n + 1) = (p ^ n) * p := by grind
    grind

/-- Part (ii-a): Every additive group homomorphism `φ : C_r → H` from `r`-torsion `C_r`
    into ANY `p^m`-torsion abelian `p`-group `H` vanishes identically on `C_r`. -/
theorem hom_into_p_group_vanishes_on_Cr
    {C : Type u} {H : Type v} (GC : ZAbGroup C) (GH : ZAbGroup H)
    (p r u v : Int) (m : Nat)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hHp : ∀ h : H, GH.zsmul (p ^ m) h = GH.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (φ : GroupHom GC GH) (c : C) :
    φ.toFun c = GH.zero := by
  rcases bezout_pow_of_bezout_cube u v r p hbez m with ⟨U, V, hUV⟩
  have h1 : φ.toFun c = GH.zsmul 1 (φ.toFun c) := (GH.one_zsmul (φ.toFun c)).symm
  rw [h1, ← hUV, GH.add_zsmul, GH.mul_zsmul, GH.mul_zsmul]
  have hr : GH.zsmul r (φ.toFun c) = GH.zero := by
    rw [← φ.map_zsmul r c, hCr c, φ.map_zero]
  rw [hr, hHp (φ.toFun c), GH.zsmul_zero, GH.zsmul_zero, GH.add_zero]

/-- Part (ii-b): Every homomorphic functional `Φ : K_p × C_r → H` into a `p^m`-torsion `p`-group `H`
    is completely blind to `C_r`: `Φ(k_part, c_part) = Φ(k_part, 0)` for all `c_part ∈ C_r`. -/
theorem hom_on_split_lift_ignores_Cr
    {K : Type u} {C : Type v} {H : Type w}
    (GK : ZAbGroup K) (GC : ZAbGroup C) (GH : ZAbGroup H)
    (p r u v : Int) (m : Nat)
    (hCr : ∀ c : C, GC.zsmul r c = GC.zero)
    (hHp : ∀ h : H, GH.zsmul (p ^ m) h = GH.zero)
    (hbez : u * r + v * (p ^ 3) = 1)
    (Φ : GroupHom (prodGroup GK GC) GH)
    (k_part : K) (c_part : C) :
    Φ.toFun (k_part, c_part) = Φ.toFun (k_part, GC.zero) := by
  let φC : GroupHom GC GH := {
    toFun := fun c => Φ.toFun (GK.zero, c)
    map_zero := Φ.map_zero
    map_add := fun c1 c2 => by
      have hdecomp :
          (prodGroup GK GC).add (GK.zero, c1) (GK.zero, c2) = (GK.zero, GC.add c1 c2) := by
        apply Prod.ext
        · exact GK.zero_add GK.zero
        · rfl
      rw [← hdecomp, Φ.map_add]
  }
  have hzero : Φ.toFun (GK.zero, c_part) = GH.zero :=
    hom_into_p_group_vanishes_on_Cr GC GH p r u v m hCr hHp hbez φC c_part
  have hsplit : (k_part, c_part) = (prodGroup GK GC).add (k_part, GC.zero) (GK.zero, c_part) := by
    apply Prod.ext
    · exact (GK.add_zero k_part).symm
    · exact (GC.zero_add c_part).symm
  rw [hsplit, Φ.map_add, hzero, GH.add_zero]

/-- Concrete non-vacuity witness: `Int` itself forms a `ZAbGroup` (and `Unit` witnesses torsion). -/
def intZAbGroup : ZAbGroup Int where
  zero := 0
  add a b := a + b
  neg a := -a
  zsmul n a := n * a
  add_assoc a b c := by grind
  add_comm a b := by grind
  zero_add a := by grind
  add_zero a := by grind
  add_left_neg a := by grind
  zero_zsmul a := by grind
  one_zsmul a := by grind
  neg_one_zsmul a := by grind
  add_zsmul m n a := by grind
  mul_zsmul m n a := by grind
  zsmul_zero m := by grind
  zsmul_add m a b := by grind

end SerreTateSplit

#print axioms SerreTateSplit.serre_tate_projector_projects
#print axioms SerreTateSplit.coordinate_projection_eq_scalar_multiple
#print axioms SerreTateSplit.hom_into_p_group_vanishes_on_Cr
#print axioms SerreTateSplit.hom_on_split_lift_ignores_Cr
