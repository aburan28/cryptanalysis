/-
  Wave 62C (`PRIME-MULTI-MODEL-BIRATIONAL-INVARIANCE-20261225`)
  Zero-Dependency Core Lean 4 (`v4.34.1`) Formal Verification:
    Part 1: Abstract Commutative Group Isomorphisms & Exact m-Summand Relation-Set Bijection
    Part 2: Constructive Commutative Ring & Field Algebra
    Part 3: Exact Algebraic Birational Curve-Model Identities:
            Short Weierstrass <-> Montgomery <-> Twisted Edwards <-> Jacobi Quartic,
            Hessian <-> Short Weierstrass, Montgomery S_3, and Mobius Fractional-Linear Charts
    Part 4: Shoup/Nechaev Generic-Group Encoding-Invariance & Omega(sqrt(r)) Lower Bound

  Zero external dependencies, zero `sorry`, zero custom axioms, zero `native_decide`.
-/

namespace PrimeMultiModelBirational

-- ============================================================================
-- PART 1: Abstract Commutative Group Isomorphisms & Relation-Set Bijection
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G -> G -> G
  neg : G -> G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_left_neg : ∀ a, add (neg a) a = zero
  add_comm : ∀ a b, add a b = add b a

def AbGroup.sub {G : Type} (grp : AbGroup G) (a b : G) : G :=
  grp.add a (grp.neg b)

def AbGroup.nsmul {G : Type} (grp : AbGroup G) : Nat -> G -> G
  | 0, _ => grp.zero
  | n + 1, x => grp.add x (grp.nsmul n x)

def AbGroup.gsum {G : Type} (grp : AbGroup G) : List G -> G
  | [] => grp.zero
  | x :: xs => grp.add x (grp.gsum xs)

structure GroupIso {G1 G2 : Type} (g1 : AbGroup G1) (g2 : AbGroup G2) where
  toFun : G1 -> G2
  invFun : G2 -> G1
  left_inv : ∀ x, invFun (toFun x) = x
  right_inv : ∀ y, toFun (invFun y) = y
  map_add : ∀ x y, toFun (g1.add x y) = g2.add (toFun x) (toFun y)

theorem ab_add_right_neg {G : Type} (g : AbGroup G) (a : G) :
    g.add a (g.neg a) = g.zero := by
  rw [g.add_comm, g.add_left_neg]

theorem ab_add_left_cancel {G : Type} (g : AbGroup G) {a b c : G}
    (h : g.add a b = g.add a c) : b = c := by
  have h1 := congrArg (g.add (g.neg a)) h
  rw [← g.add_assoc, ← g.add_assoc, g.add_left_neg, g.zero_add, g.zero_add] at h1
  exact h1

theorem ab_neg_unique {G : Type} (g : AbGroup G) {a b : G}
    (h : g.add a b = g.zero) : b = g.neg a := by
  apply ab_add_left_cancel g (a := a)
  rw [h, ab_add_right_neg]

theorem ab_neg_neg {G : Type} (g : AbGroup G) (a : G) :
    g.neg (g.neg a) = a := by
  symm
  apply ab_neg_unique g
  exact g.add_left_neg a

theorem ab_sub_self {G : Type} (g : AbGroup G) (a : G) :
    g.sub a a = g.zero :=
  ab_add_right_neg g a

theorem iso_injective {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) {x y : G1} (h : phi.toFun x = phi.toFun y) : x = y := by
  have h1 := congrArg phi.invFun h
  rw [phi.left_inv, phi.left_inv] at h1
  exact h1

theorem iso_surjective {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (y : G2) : ∃ x : G1, phi.toFun x = y :=
  ⟨phi.invFun y, phi.right_inv y⟩

theorem iso_map_zero {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) : phi.toFun g1.zero = g2.zero := by
  have h : g2.add (phi.toFun g1.zero) (phi.toFun g1.zero) = g2.add (phi.toFun g1.zero) g2.zero := by
    rw [← phi.map_add, g1.zero_add, g2.add_zero]
  exact ab_add_left_cancel g2 h

theorem iso_map_neg {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (x : G1) : phi.toFun (g1.neg x) = g2.neg (phi.toFun x) := by
  apply ab_neg_unique g2
  rw [← phi.map_add, ab_add_right_neg, iso_map_zero]

theorem iso_map_sub {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (x y : G1) :
    phi.toFun (g1.sub x y) = g2.sub (phi.toFun x) (phi.toFun y) := by
  unfold AbGroup.sub
  rw [phi.map_add, iso_map_neg]

theorem iso_map_nsmul {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (k : Nat) (x : G1) :
    phi.toFun (g1.nsmul k x) = g2.nsmul k (phi.toFun x) := by
  induction k with
  | zero => exact iso_map_zero phi
  | succ n ih =>
    simp only [AbGroup.nsmul]
    rw [phi.map_add, ih]

theorem iso_map_gsum {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (ps : List G1) :
    phi.toFun (g1.gsum ps) = g2.gsum (ps.map phi.toFun) := by
  induction ps with
  | nil => exact iso_map_zero phi
  | cons p rest ih =>
    simp only [List.map, AbGroup.gsum]
    rw [phi.map_add, ih]

def GroupIso.symm {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) : GroupIso g2 g1 where
  toFun := phi.invFun
  invFun := phi.toFun
  left_inv := phi.right_inv
  right_inv := phi.left_inv
  map_add := fun x y => by
    apply iso_injective phi
    rw [phi.right_inv, phi.map_add, phi.right_inv, phi.right_inv]

def GroupIso.comp {G1 G2 G3 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2} {g3 : AbGroup G3}
    (psi : GroupIso g2 g3) (phi : GroupIso g1 g2) : GroupIso g1 g3 where
  toFun := fun x => psi.toFun (phi.toFun x)
  invFun := fun z => phi.invFun (psi.invFun z)
  left_inv := fun x => by rw [psi.left_inv, phi.left_inv]
  right_inv := fun z => by rw [phi.right_inv, psi.right_inv]
  map_add := fun x y => by rw [phi.map_add, psi.map_add]

theorem iso_inv_map_add {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (x y : G2) :
    phi.invFun (g2.add x y) = g1.add (phi.invFun x) (phi.invFun y) :=
  phi.symm.map_add x y

theorem iso_inv_map_zero {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) : phi.invFun g2.zero = g1.zero :=
  iso_map_zero phi.symm

theorem iso_inv_map_gsum {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (ps : List G2) :
    phi.invFun (g2.gsum ps) = g1.gsum (ps.map phi.invFun) :=
  iso_map_gsum phi.symm ps

theorem iso_symm_symm {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (x : G1) : phi.symm.symm.toFun x = phi.toFun x := rfl

theorem iso_comp_apply {G1 G2 G3 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2} {g3 : AbGroup G3}
    (psi : GroupIso g2 g3) (phi : GroupIso g1 g2) (x : G1) :
    (psi.comp phi).toFun x = psi.toFun (phi.toFun x) := rfl

/-- Exact m-summand relation-set bijection theorem under ANY group isomorphism. -/
theorem birational_relation_bijection {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (ps : List G1) (q : G1) :
    g2.gsum (ps.map phi.toFun) = phi.toFun q ↔ g1.gsum ps = q := by
  rw [← iso_map_gsum phi ps]
  constructor
  · intro h; exact iso_injective phi h
  · intro h; rw [h]

/-- Explicit m = 2 relation-set bijection theorem. -/
theorem birational_m2_relation_iff {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (p1 p2 q : G1) :
    g2.add (phi.toFun p1) (phi.toFun p2) = phi.toFun q ↔ g1.add p1 p2 = q := by
  rw [← phi.map_add]
  constructor
  · intro h; exact iso_injective phi h
  · intro h; rw [h]

/-- Explicit m = 3 relation-set bijection theorem. -/
theorem birational_m3_relation_iff {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (p1 p2 p3 q : G1) :
    g2.add (g2.add (phi.toFun p1) (phi.toFun p2)) (phi.toFun p3) = phi.toFun q ↔
      g1.add (g1.add p1 p2) p3 = q := by
  rw [← phi.map_add, ← phi.map_add]
  constructor
  · intro h; exact iso_injective phi h
  · intro h; rw [h]

/-- Exact discrete-log invariance under ANY group isomorphism. -/
theorem birational_dlog_iff {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (k : Nat) (gen q : G1) :
    g2.nsmul k (phi.toFun gen) = phi.toFun q ↔ g1.nsmul k gen = q := by
  rw [← iso_map_nsmul phi k gen]
  constructor
  · intro h; exact iso_injective phi h
  · intro h; rw [h]

/-- Exact relation cardinality / multiplicity preservation over ANY candidate tuple list. -/
theorem birational_relation_count_eq {G1 G2 : Type} [DecidableEq G1] [DecidableEq G2]
    {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (tuples : List (List G1)) (q : G1) :
    ((tuples.map (List.map phi.toFun)).filter (fun ps => decide (g2.gsum ps = phi.toFun q))).length =
      (tuples.filter (fun ps => decide (g1.gsum ps = q))).length := by
  induction tuples with
  | nil => rfl
  | cons t ts ih =>
    simp only [List.map, List.filter]
    have hiff : (g2.gsum (List.map phi.toFun t) = phi.toFun q) ↔ (g1.gsum t = q) :=
      birational_relation_bijection phi t q
    by_cases h : g1.gsum t = q
    · have h2 : g2.gsum (List.map phi.toFun t) = phi.toFun q := hiff.mpr h
      simp only [h, h2, decide_true, List.length_cons, ih]
    · have h2 : ¬ (g2.gsum (List.map phi.toFun t) = phi.toFun q) := fun hc => h (hiff.mp hc)
      simp only [h, h2, decide_false, ih]

/-- Factor-base membership invariance under any group isomorphism. -/
theorem birational_fb_mem_iff {G1 G2 : Type} {g1 : AbGroup G1} {g2 : AbGroup G2}
    (phi : GroupIso g1 g2) (fb : List G1) (p : G1) :
    phi.toFun p ∈ fb.map phi.toFun ↔ p ∈ fb := by
  constructor
  · intro hm
    rw [List.mem_map] at hm
    rcases hm with ⟨x, hx, heq⟩
    have hxp : x = p := iso_injective phi heq
    rw [← hxp]; exact hx
  · intro hp
    exact List.mem_map_of_mem hp

-- ============================================================================
-- PART 2: Constructive Commutative Ring & Field Algebra
-- ============================================================================

structure CRing (R : Type) where
  zero : R
  one : R
  add : R -> R -> R
  neg : R -> R
  mul : R -> R -> R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_comm : ∀ a b, add a b = add b a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  mul_comm : ∀ a b, mul a b = mul b a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

structure CField (F : Type) extends CRing F where
  inv : F -> F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero -> mul a (inv a) = one

section RingOps
variable {R : Type} (r : CRing R)

def CRing.sub (a b : R) : R := r.add a (r.neg b)
def CRing.sq (a : R) : R := r.mul a a
def CRing.cube (a : R) : R := r.mul (r.mul a a) a

theorem ring_add_zero (a : R) : r.add a r.zero = a := by
  rw [r.add_comm, r.zero_add]

theorem ring_add_right_neg (a : R) : r.add a (r.neg a) = r.zero := by
  rw [r.add_comm, r.add_left_neg]

theorem ring_mul_one (a : R) : r.mul a r.one = a := by
  rw [r.mul_comm, r.one_mul]

theorem ring_right_distrib (a b c : R) : r.mul (r.add a b) c = r.add (r.mul a c) (r.mul b c) := by
  rw [r.mul_comm, r.left_distrib, r.mul_comm c a, r.mul_comm c b]

theorem ring_add_left_cancel {a b c : R} (h : r.add a b = r.add a c) : b = c := by
  have h1 := congrArg (r.add (r.neg a)) h
  rw [← r.add_assoc, ← r.add_assoc, r.add_left_neg, r.zero_add, r.zero_add] at h1
  exact h1

theorem ring_neg_unique {a b : R} (h : r.add a b = r.zero) : b = r.neg a := by
  apply ring_add_left_cancel r (a := a)
  rw [h, ring_add_right_neg]

theorem ring_neg_neg (a : R) : r.neg (r.neg a) = a := by
  symm
  apply ring_neg_unique r
  exact r.add_left_neg a

theorem ring_mul_zero (a : R) : r.mul a r.zero = r.zero := by
  have h : r.add (r.mul a r.zero) (r.mul a r.zero) = r.add (r.mul a r.zero) r.zero := by
    rw [← r.left_distrib, r.zero_add, ring_add_zero]
  exact ring_add_left_cancel r h

theorem ring_zero_mul (a : R) : r.mul r.zero a = r.zero := by
  rw [r.mul_comm, ring_mul_zero]

theorem ring_mul_neg (a b : R) : r.mul a (r.neg b) = r.neg (r.mul a b) := by
  apply ring_neg_unique r
  rw [← r.left_distrib, ring_add_right_neg, ring_mul_zero]

theorem ring_neg_mul (a b : R) : r.mul (r.neg a) b = r.neg (r.mul a b) := by
  rw [r.mul_comm, ring_mul_neg, r.mul_comm]

theorem ring_neg_mul_neg (a b : R) : r.mul (r.neg a) (r.neg b) = r.mul a b := by
  rw [ring_neg_mul, ring_mul_neg, ring_neg_neg]

theorem ring_sub_self (a : R) : r.sub a a = r.zero :=
  ring_add_right_neg r a

theorem ring_sub_add_cancel (a b : R) : r.add (r.sub a b) b = a := by
  unfold CRing.sub
  rw [r.add_assoc, r.add_left_neg, ring_add_zero]

theorem ring_add_sub_cancel (a b : R) : r.sub (r.add a b) b = a := by
  unfold CRing.sub
  rw [r.add_assoc, ring_add_right_neg, ring_add_zero]

theorem ring_mul_sub (a b c : R) : r.mul a (r.sub b c) = r.sub (r.mul a b) (r.mul a c) := by
  unfold CRing.sub
  rw [r.left_distrib, ring_mul_neg]

theorem ring_sub_mul (a b c : R) : r.mul (r.sub a b) c = r.sub (r.mul a c) (r.mul b c) := by
  unfold CRing.sub
  rw [ring_right_distrib, ring_neg_mul]

theorem ring_sq_neg (a : R) : r.sq (r.neg a) = r.sq a :=
  ring_neg_mul_neg r a a

end RingOps

section FieldOps
variable {F : Type} (f : CField F)

def CField.div (a b : F) : F := f.mul a (f.inv b)

theorem field_inv_mul_cancel {a : F} (ha : a ≠ f.zero) : f.mul (f.inv a) a = f.one := by
  rw [f.mul_comm, f.mul_inv_cancel a ha]

theorem field_div_mul_cancel (a : F) {b : F} (hb : b ≠ f.zero) :
    f.mul (f.div a b) b = a := by
  unfold CField.div
  rw [f.mul_assoc, field_inv_mul_cancel f hb, ring_mul_one f.toCRing]

theorem field_mul_div_cancel (a : F) {b : F} (hb : b ≠ f.zero) :
    f.div (f.mul a b) b = a := by
  unfold CField.div
  rw [f.mul_assoc, f.mul_inv_cancel b hb, ring_mul_one f.toCRing]

theorem field_mul_left_cancel {a b c : F} (ha : a ≠ f.zero) (h : f.mul a b = f.mul a c) :
    b = c := by
  have h1 := congrArg (f.mul (f.inv a)) h
  rw [← f.mul_assoc, ← f.mul_assoc, field_inv_mul_cancel f ha, f.one_mul, f.one_mul] at h1
  exact h1

theorem field_mul_ne_zero {a b : F} (ha : a ≠ f.zero) (hb : b ≠ f.zero) :
    f.mul a b ≠ f.zero := by
  intro h
  have h1 := congrArg (f.mul (f.inv a)) h
  rw [← f.mul_assoc, field_inv_mul_cancel f ha, f.one_mul, ring_mul_zero f.toCRing] at h1
  exact hb h1

theorem field_div_eq_iff {a b c : F} (hb : b ≠ f.zero) :
    f.div a b = c ↔ a = f.mul c b := by
  constructor
  · intro h; rw [← h, field_div_mul_cancel f a hb]
  · intro h; rw [h, field_mul_div_cancel f c hb]

/-- Exact invertibility of Mobius fractional-linear chart in ANY field F:
    u = (c1*x + c2)/(c3*x + c4) -> (c4*u - c2)/(c1 - c3*u) = x when det = c1*c4 - c2*c3 != 0. -/
theorem mobius_cleared_roundtrip_fwd (c1 c2 c3 c4 x u : F)
    (hmap : f.mul u (f.add (f.mul c3 x) c4) = f.add (f.mul c1 x) c2) :
    f.sub (f.mul c4 u) c2 = f.mul x (f.sub c1 (f.mul c3 u)) := by
  have h1 : f.add (f.mul (f.mul u c3) x) (f.mul u c4) = f.add (f.mul c1 x) c2 := by
    rw [f.left_distrib, ← f.mul_assoc] at hmap
    exact hmap
  have h2 : f.add (f.sub (f.mul c4 u) c2) (f.add c2 (f.mul (f.mul u c3) x)) =
      f.add (f.mul x (f.sub c1 (f.mul c3 u))) (f.add c2 (f.mul (f.mul u c3) x)) := by
    have lhs_eq : f.add (f.sub (f.mul c4 u) c2) (f.add c2 (f.mul (f.mul u c3) x)) =
        f.add (f.mul (f.mul u c3) x) (f.mul u c4) := by
      rw [← f.add_assoc, ring_sub_add_cancel f.toCRing, f.mul_comm c4 u, f.add_comm]
    have rhs_eq : f.add (f.mul x (f.sub c1 (f.mul c3 u))) (f.add c2 (f.mul (f.mul u c3) x)) =
        f.add (f.mul c1 x) c2 := by
      rw [ring_mul_sub f.toCRing, f.add_comm c2, ← f.add_assoc]
      have hc : f.mul x (f.mul c3 u) = f.mul (f.mul u c3) x := by
        rw [f.mul_comm x, f.mul_comm c3 u]
      rw [hc, ring_sub_add_cancel f.toCRing, f.mul_comm x c1]
    rw [lhs_eq, rhs_eq, h1]
  have h3 : f.add (f.add c2 (f.mul (f.mul u c3) x)) (f.sub (f.mul c4 u) c2) =
      f.add (f.add c2 (f.mul (f.mul u c3) x)) (f.mul x (f.sub c1 (f.mul c3 u))) := by
    rw [f.add_comm, h2, f.add_comm]
  exact ring_add_left_cancel f.toCRing h3

theorem mobius_roundtrip_div (c1 c2 c3 c4 x : F)
    (hden1 : f.add (f.mul c3 x) c4 ≠ f.zero)
    (hden2 : f.sub c1 (f.mul c3 (f.div (f.add (f.mul c1 x) c2) (f.add (f.mul c3 x) c4))) ≠ f.zero) :
    let u := f.div (f.add (f.mul c1 x) c2) (f.add (f.mul c3 x) c4)
    f.div (f.sub (f.mul c4 u) c2) (f.sub c1 (f.mul c3 u)) = x := by
  intro u
  rw [field_div_eq_iff f hden2]
  exact mobius_cleared_roundtrip_fwd f c1 c2 c3 c4 x u (field_div_mul_cancel f _ hden1)

end FieldOps

-- ============================================================================
-- PART 3: Exact Algebraic Birational Curve-Model Identities (6 Models)
-- ============================================================================

-- 3A. Montgomery <-> Short Weierstrass

/-- Exact cleared-denominator Montgomery <-> Short Weierstrass polynomial identity:
    27*(u^3 + A*u^2 + u) = (3*u + A)^3 + (9 - 3*A^2)*(3*u + A) + A*(2*A^2 - 9). -/
theorem mont_weier_cubic_identity (A u : Int) :
    27 * (u ^ 3 + A * u ^ 2 + u) =
      (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9) := by
  grind

/-- Exact curve-equation preservation Montgomery -> Short Weierstrass (cleared by 27). -/
theorem mont_to_weier_curve_eq (A u v : Int) (h : v ^ 2 = u ^ 3 + A * u ^ 2 + u) :
    27 * v ^ 2 = (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9) := by
  grind

/-- Exact converse Short Weierstrass -> Montgomery (cleared by 27). -/
theorem weier_to_mont_curve_eq (A u v : Int)
    (h : 27 * v ^ 2 = (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9)) :
    v ^ 2 = u ^ 3 + A * u ^ 2 + u := by
  grind

/-- Bidirectional Montgomery <-> Short Weierstrass equivalence. -/
theorem mont_iff_weier_curve_eq (A u v : Int) :
    v ^ 2 = u ^ 3 + A * u ^ 2 + u ↔
      27 * v ^ 2 = (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9) := by
  constructor
  · exact mont_to_weier_curve_eq A u v
  · exact weier_to_mont_curve_eq A u v

/-- General B != 0 Montgomery scaling to Weierstrass-form cubic:
    B*v^2 = u^3 + A*u^2 + u -> (B^2*v)^2 = (B*u)^3 + (A*B)*(B*u)^2 + B^2*(B*u). -/
theorem mont_general_b_to_monic (A B u v : Int)
    (h : B * v ^ 2 = u ^ 3 + A * u ^ 2 + u) :
    (B ^ 2 * v) ^ 2 = (B * u) ^ 3 + (A * B) * (B * u) ^ 2 + B ^ 2 * (B * u) := by
  grind

/-- Montgomery x-only 3rd summation polynomial S_3^Mont(u1, u2, u3). -/
def s3Mont (A u1 u2 u3 : Int) : Int :=
  (u1 - u2) ^ 2 * u3 ^ 2 - 2 * ((u1 + u2) * (u1 * u2 + 1) + 2 * A * u1 * u2) * u3 + (u1 * u2 - 1) ^ 2

theorem mont_s3_symm_12 (A u1 u2 u3 : Int) :
    s3Mont A u1 u2 u3 = s3Mont A u2 u1 u3 := by
  unfold s3Mont; grind

theorem mont_s3_symm_23 (A u1 u2 u3 : Int) :
    s3Mont A u1 u2 u3 = s3Mont A u1 u3 u2 := by
  unfold s3Mont; grind

theorem mont_s3_symm_13 (A u1 u2 u3 : Int) :
    s3Mont A u1 u2 u3 = s3Mont A u3 u2 u1 := by
  unfold s3Mont; grind

/-- Specialization of S_3^Mont at u1 = u2 recovers exact Montgomery doubling equation. -/
theorem mont_s3_doubling_formula (A u u3 : Int) :
    s3Mont A u u u3 = (u ^ 2 - 1) ^ 2 - 4 * u * (u ^ 2 + A * u + 1) * u3 := by
  unfold s3Mont; grind

/-- Short Weierstrass 3rd Semaev polynomial S_3(x1, x2, x3). -/
def s3Weier (alpha beta x1 x2 x3 : Int) : Int :=
  (x1 - x2) ^ 2 * x3 ^ 2
    - 2 * ((x1 + x2) * (x1 * x2 + alpha) + 2 * beta) * x3
    + (x1 * x2 - alpha) ^ 2 - 4 * beta * (x1 + x2)

theorem weier_s3_symm_12 (alpha beta x1 x2 x3 : Int) :
    s3Weier alpha beta x1 x2 x3 = s3Weier alpha beta x2 x1 x3 := by
  unfold s3Weier; grind

theorem weier_s3_symm_23 (alpha beta x1 x2 x3 : Int) :
    s3Weier alpha beta x1 x2 x3 = s3Weier alpha beta x1 x3 x2 := by
  unfold s3Weier; grind

/-- Exact linear-shift equivalence between Montgomery S_3^Mont and Short Weierstrass S_3:
    Under x_i = 3*u_i + A (cleared of /3), S_3(x1, x2, x3) = 81 * S_3^Mont(u1, u2, u3)! -/
theorem s3_weier_eq_81_s3_mont (A u1 u2 u3 : Int) :
    s3Weier (9 - 3 * A ^ 2) (A * (2 * A ^ 2 - 9)) (3 * u1 + A) (3 * u2 + A) (3 * u3 + A) =
      81 * s3Mont A u1 u2 u3 := by
  unfold s3Weier s3Mont; grind

-- 3B. Montgomery <-> Twisted Edwards (Bernstein-Birkner-Joye-Lange-Peters)

/-- Exact cleared-denominator algebraic identity linking Montgomery B*v^2 = u^3 + A*u^2 + u
    and Twisted Edwards a*xe^2 + ye^2 = 1 + d*xe^2*ye^2 for a=(A+2)/B, d=(A-2)/B,
    xe = u/v, ye = (u-1)/(u+1). -/
theorem mont_edwards_cleared_identity (A B u v : Int) :
    (A + 2) * u ^ 2 * (u + 1) ^ 2 + B * v ^ 2 * (u - 1) ^ 2 -
      (B * v ^ 2 * (u + 1) ^ 2 + (A - 2) * u ^ 2 * (u - 1) ^ 2) =
    4 * u * (u ^ 3 + A * u ^ 2 + u - B * v ^ 2) := by
  grind

/-- Forward Montgomery -> Twisted Edwards curve equation (cleared denominators). -/
theorem mont_to_edwards_cleared (A B u v : Int)
    (h : B * v ^ 2 = u ^ 3 + A * u ^ 2 + u) :
    (A + 2) * u ^ 2 * (u + 1) ^ 2 + B * v ^ 2 * (u - 1) ^ 2 =
      B * v ^ 2 * (u + 1) ^ 2 + (A - 2) * u ^ 2 * (u - 1) ^ 2 := by
  grind

/-- Converse Twisted Edwards -> Montgomery curve equation (cleared denominators, u != 0). -/
theorem edwards_to_mont_cleared (A B u v : Int) (hu : u ≠ 0)
    (h : (A + 2) * u ^ 2 * (u + 1) ^ 2 + B * v ^ 2 * (u - 1) ^ 2 =
      B * v ^ 2 * (u + 1) ^ 2 + (A - 2) * u ^ 2 * (u - 1) ^ 2) :
    B * v ^ 2 = u ^ 3 + A * u ^ 2 + u := by
  have h1 : 4 * u * (u ^ 3 + A * u ^ 2 + u - B * v ^ 2) = 0 := by grind
  have h4u : 4 * u ≠ 0 := by omega
  have h2 : u ^ 3 + A * u ^ 2 + u - B * v ^ 2 = 0 := by
    rcases Int.mul_eq_zero.mp h1 with hzero | hzero
    · exact absurd hzero h4u
    · exact hzero
  omega

/-- Reverse rational map identity (Twisted Edwards (xe, ye) -> Montgomery (u, v)). -/
theorem edwards_to_mont_reverse_identity (A B xe ye : Int) :
    xe ^ 2 * ((1 + ye) ^ 3 + A * (1 + ye) ^ 2 * (1 - ye) + (1 + ye) * (1 - ye) ^ 2) -
      B * (1 + ye) ^ 2 * (1 - ye) =
    (1 + ye) * (xe ^ 2 * (A + 2) + B * ye ^ 2 - (B + xe ^ 2 * ye ^ 2 * (A - 2))) := by
  grind

/-- Exact round-trip identity for y_e = (u - 1)/(u + 1) <-> u = (1 + y_e)/(1 - y_e). -/
theorem mont_edwards_y_roundtrip_cleared (u ye : Int)
    (hy : ye * (u + 1) = u - 1) :
    u * (1 - ye) = 1 + ye := by
  grind

theorem edwards_mont_u_roundtrip_cleared (u ye : Int)
    (hu : u * (1 - ye) = 1 + ye) :
    ye * (u + 1) = u - 1 := by
  grind

/-- Twisted Edwards negation (-x, y) preserves the curve equation. -/
theorem edwards_neg_on_curve (a d x y : Int)
    (h : a * x ^ 2 + y ^ 2 = 1 + d * x ^ 2 * y ^ 2) :
    a * (-x) ^ 2 + y ^ 2 = 1 + d * (-x) ^ 2 * y ^ 2 := by
  grind

-- 3C. Jacobi Quartic <-> Weierstrass, Hessian <-> Weierstrass, Mobius

/-- Exact cleared-denominator Jacobi Quartic w^2 = t^4 + 2*aJ*t^2 + 1 <-> Weierstrass cubic
    Y^2 = (X + 2*aJ)*(X^2 - 4) under X = 2*(w+1)/t^2, Y = 2*(X + 2*aJ)/t (cleared by t^6). -/
theorem jacobi_weier_cleared_identity (aJ t w : Int)
    (h : w ^ 2 = t ^ 4 + 2 * aJ * t ^ 2 + 1) :
    (2 * (w + 1) + 2 * aJ * t ^ 2) * ((2 * (w + 1)) ^ 2 - 4 * t ^ 4) =
      4 * (2 * (w + 1) + 2 * aJ * t ^ 2) ^ 2 := by
  grind

/-- Exact Jacobi Quartic factor identity: (2*(w+1))^2 - 4*t^4 = 4*(2*(w+1) + 2*aJ*t^2). -/
theorem jacobi_weier_factor_identity (aJ t w : Int)
    (h : w ^ 2 = t ^ 4 + 2 * aJ * t ^ 2 + 1) :
    (2 * (w + 1)) ^ 2 - 4 * t ^ 4 = 4 * (2 * (w + 1) + 2 * aJ * t ^ 2) := by
  grind

/-- Exact root equivalence between Montgomery S_3^Mont and Short Weierstrass S_3 (char != 3). -/
theorem s3_weier_zero_iff_s3_mont_zero (A u1 u2 u3 : Int) :
    s3Weier (9 - 3 * A ^ 2) (A * (2 * A ^ 2 - 9)) (3 * u1 + A) (3 * u2 + A) (3 * u3 + A) = 0 ↔
      s3Mont A u1 u2 u3 = 0 := by
  rw [s3_weier_eq_81_s3_mont]
  omega

/-- Jacobi Quartic negation (-t, w) preserves the curve equation. -/
theorem jacobi_neg_on_curve (aJ t w : Int)
    (h : w ^ 2 = t ^ 4 + 2 * aJ * t ^ 2 + 1) :
    w ^ 2 = (-t) ^ 4 + 2 * aJ * (-t) ^ 2 + 1 := by
  grind

/-- Exact cleared-denominator Hessian X^3 + Y^3 + 1 = 3*d*X*Y <-> Weierstrass quadratic form
    3*(u + d)*v^2 = -u^3 + 3*d*u^2 - 4 for u = X + Y, v = X - Y. -/
theorem hessian_weier_uv_identity (d X Y : Int)
    (h : X ^ 3 + Y ^ 3 + 1 = 3 * d * X * Y) :
    3 * (X + Y + d) * (X - Y) ^ 2 = -((X + Y) ^ 3) + 3 * d * (X + Y) ^ 2 - 4 := by
  grind

/-- Exact Hessian Smart (2001) Short Weierstrass depression identity:
    (x + 9*d^2)^3 - 27*d^2*(x + 9*d^2)^2 + 216*d*(d^3 - 1)*(x + 9*d^2) - 432*(d^3 - 1)^2
    = x^3 - 27*d*(d^3 + 8)*x + 54*(d^6 - 20*d^3 - 8). -/
theorem hessian_smart_weier_depress (d x : Int) :
    (x + 9 * d ^ 2) ^ 3 - 27 * d ^ 2 * (x + 9 * d ^ 2) ^ 2
      + 216 * d * (d ^ 3 - 1) * (x + 9 * d ^ 2) - 432 * (d ^ 3 - 1) ^ 2 =
    x ^ 3 - 27 * d * (d ^ 3 + 8) * x + 54 * (d ^ 6 - 20 * d ^ 3 - 8) := by
  grind

/-- Hessian negation (Y, X, Z) preserves X^3 + Y^3 + Z^3 = 3*d*X*Y*Z. -/
theorem hessian_neg_on_curve (d X Y Z : Int)
    (h : X ^ 3 + Y ^ 3 + Z ^ 3 = 3 * d * X * Y * Z) :
    Y ^ 3 + X ^ 3 + Z ^ 3 = 3 * d * Y * X * Z := by
  grind

/-- Mobius determinant non-vanishing identity (cleared denominator check):
    (c1 - c3*u)*(c3*x + c4) = c1*c4 - c2*c3 whenever u*(c3*x + c4) = c1*x + c2. -/
theorem mobius_det_denom_identity (c1 c2 c3 c4 x u : Int)
    (h : u * (c3 * x + c4) = c1 * x + c2) :
    (c1 - c3 * u) * (c3 * x + c4) = c1 * c4 - c2 * c3 := by
  grind

-- ============================================================================
-- PART 4: Shoup/Nechaev Generic-Group Encoding-Invariance & Omega(sqrt(r)) Bound
-- ============================================================================

/-- A deterministic `q`-query discrete-log algorithm interacting with an encoding oracle
    `enc : Fin r -> L` (representing any curve model / coordinate representation). -/
structure DlogAlg (L : Type) (r : Nat) where
  queries : Nat
  run : (Fin r -> L) -> Fin r -> Nat

def DlogAlg.succeeds {L : Type} {r : Nat} (A : DlogAlg L r)
    (enc : Fin r -> L) (secret : Fin r) : Prop :=
  A.run enc secret = secret.val

/-- Transport ANY `q`-query algorithm `A2` attacking encoding `enc2 = phi ∘ enc1`
    into a `q`-query algorithm attacking `enc1`, by applying `phi` locally to every label. -/
def transportAlg {L1 L2 : Type} {r : Nat} (phi : L1 -> L2) (A2 : DlogAlg L2 r) : DlogAlg L1 r where
  queries := A2.queries
  run := fun enc1 secret => A2.run (fun idx => phi (enc1 idx)) secret

theorem transport_preserves_queries {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (A2 : DlogAlg L2 r) :
    (transportAlg phi A2).queries = A2.queries := rfl

theorem transport_preserves_output {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (A2 : DlogAlg L2 r) (enc1 : Fin r -> L1) (secret : Fin r) :
    (transportAlg phi A2).run enc1 secret = A2.run (fun idx => phi (enc1 idx)) secret := rfl

theorem transport_preserves_success_iff {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (A2 : DlogAlg L2 r) (enc1 : Fin r -> L1) (secret : Fin r) :
    (transportAlg phi A2).succeeds enc1 secret ↔ A2.succeeds (fun idx => phi (enc1 idx)) secret :=
  Iff.rfl

/-- Exact solved-secret count over all `r` secrets in `Fin r`. -/
def solvedCount {L : Type} {r : Nat} (A : DlogAlg L r) (enc : Fin r -> L) : Nat :=
  ((List.finRange r).filter (fun s => decide (A.run enc s = s.val))).length

/-- Shoup/Nechaev Encoding-Invariance Theorem:
    Applying ANY deterministic map `phi : L1 -> L2` (e.g., any birational curve isomorphism
    among Weierstrass, Montgomery, Twisted Edwards, Jacobi Quartic, Hessian, or Mobius)
    preserves the exact solved-secret count and query count identically. -/
theorem encoding_invariance_solved_count {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (A2 : DlogAlg L2 r) (enc1 : Fin r -> L1) :
    solvedCount (transportAlg phi A2) enc1 = solvedCount A2 (fun idx => phi (enc1 idx)) := rfl

/-- Transitive encoding invariance across chains of birational maps (e.g. W -> M -> E -> J). -/
theorem encoding_invariance_chain {L1 L2 L3 : Type} {r : Nat}
    (phi : L1 -> L2) (psi : L2 -> L3) (A3 : DlogAlg L3 r) (enc1 : Fin r -> L1) :
    solvedCount (transportAlg phi (transportAlg psi A3)) enc1 =
      solvedCount A3 (fun idx => psi (phi (enc1 idx))) := rfl

/-- Bijective encoding invariance: the maximum achievable solved count over all `q`-query
    algorithms is identical for `enc1` and `phi ∘ enc1`. -/
theorem encoding_invariance_bijection_upper_bound {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (enc1 : Fin r -> L1) (q B : Nat)
    (hbound : ∀ A1 : DlogAlg L1 r, A1.queries = q -> solvedCount A1 enc1 ≤ B) :
    ∀ A2 : DlogAlg L2 r, A2.queries = q -> solvedCount A2 (fun idx => phi (enc1 idx)) ≤ B := by
  intro A2 hq
  rw [← encoding_invariance_solved_count phi A2 enc1]
  exact hbound (transportAlg phi A2) hq

-- Constructive Shoup/Nechaev Generic-Group Collision Counting & Omega(sqrt(r)) Bound

/-- Number of unordered pairs `(i < j)` among `q` queries satisfies `q*(q-1)/2 + 1 <= q^2` for `q >= 1`. -/
theorem collision_pairs_plus_one_le_sq (q : Nat) (hq : 1 ≤ q) :
    q * (q - 1) / 2 + 1 ≤ q * q := by
  cases q with
  | zero => omega
  | succ k =>
    have hm : (k + 1) * k + 2 ≤ 2 * ((k + 1) * (k + 1)) := by
      have : (k + 1) * (k + 1) = (k + 1) * k + (k + 1) := by rw [Nat.mul_succ]
      omega
    have hk : (k + 1) * k / 2 + 1 ≤ (k + 1) * (k + 1) := by omega
    simpa [Nat.add_sub_cancel] using hk

theorem filter_length_le_of_subset {α : Type} (l : List α) (p q : α -> Bool)
    (h : ∀ x, x ∈ l -> p x = true -> q x = true) :
    (l.filter p).length ≤ (l.filter q).length := by
  induction l with
  | nil => exact Nat.le_refl 0
  | cons a as ih =>
    simp only [List.filter]
    have ih' := ih (fun x hx hp => h x (List.mem_cons_of_mem a hx) hp)
    cases hpa : p a
    · cases hqa : q a
      · exact ih'
      · exact Nat.le_trans ih' (Nat.le_succ _)
    · have hqa : q a = true := h a List.mem_cons_self hpa
      rw [hqa]
      exact Nat.succ_le_succ ih'

theorem filter_or_length_le {α : Type} (l : List α) (p q : α -> Bool) :
    (l.filter (fun x => p x || q x)).length ≤ (l.filter p).length + (l.filter q).length := by
  induction l with
  | nil => exact Nat.le_refl 0
  | cons a as ih =>
    simp only [List.filter]
    cases p a <;> cases q a <;> simp only [Bool.false_or, Bool.true_or, List.length_cons] <;> omega

theorem finRange_filter_eq_length_le_one (r k : Nat) :
    ((List.finRange r).filter (fun s : Fin r => decide (s.val = k))).length ≤ 1 := by
  have hnodup : (List.finRange r).Nodup := List.nodup_finRange r
  have hsub : ((List.finRange r).filter (fun s : Fin r => decide (s.val = k))).Nodup :=
    hnodup.filter _
  match hm : (List.finRange r).filter (fun s : Fin r => decide (s.val = k)) with
  | [] => exact Nat.zero_le 1
  | [_] => exact Nat.le_refl 1
  | a :: b :: rest =>
    rw [hm] at hsub
    have ha : a ∈ (List.finRange r).filter (fun s : Fin r => decide (s.val = k)) := by
      rw [hm]; exact List.mem_cons_self
    have hb : b ∈ (List.finRange r).filter (fun s : Fin r => decide (s.val = k)) := by
      rw [hm]; exact List.mem_cons_of_mem a List.mem_cons_self
    have hav : a.val = k := of_decide_eq_true (List.mem_filter.mp ha).2
    have hbv : b.val = k := of_decide_eq_true (List.mem_filter.mp hb).2
    have hab : a = b := Fin.ext (hav.trans hbv.symm)
    rw [List.nodup_cons] at hsub
    exact absurd (hab ▸ List.mem_cons_self) hsub.1

/-- Constructive Shoup/Nechaev Generic-Group Collision Counting Theorem:
    If every secret outside a collision set `coll` (of size `<= C`) receives the same
    collision-free deterministic guess `k0`, then `solvedCount A enc <= C + 1`. -/
theorem shoup_collision_counting_bound {L : Type} {r : Nat}
    (A : DlogAlg L r) (enc : Fin r -> L) (coll : Fin r -> Bool) (k0 C : Nat)
    (hcoll_card : ((List.finRange r).filter coll).length ≤ C)
    (hdet : ∀ s : Fin r, coll s = false -> A.run enc s = k0) :
    solvedCount A enc ≤ C + 1 := by
  unfold solvedCount
  have hsub :
      ((List.finRange r).filter (fun s => decide (A.run enc s = s.val))).length ≤
        ((List.finRange r).filter (fun s => coll s || decide (s.val = k0))).length := by
    apply filter_length_le_of_subset
    intro s _ hrun
    cases hc : coll s
    · have hval : A.run enc s = s.val := of_decide_eq_true hrun
      have hk : s.val = k0 := hval.symm.trans (hdet s hc)
      simp [hk]
    · simp
  have hor := filter_or_length_le (List.finRange r) coll (fun s => decide (s.val = k0))
  have hone := finRange_filter_eq_length_le_one r k0
  omega

/-- Shoup `q^2` upper bound: with `<= q*(q-1)/2` collision-hit secrets and `q >= 1`,
    total solved secrets is at most `q^2`. -/
theorem shoup_q_squared_bound {L : Type} {r : Nat}
    (A : DlogAlg L r) (enc : Fin r -> L) (coll : Fin r -> Bool) (k0 : Nat)
    (hq : 1 ≤ A.queries)
    (hcoll_card : ((List.finRange r).filter coll).length ≤ A.queries * (A.queries - 1) / 2)
    (hdet : ∀ s : Fin r, coll s = false -> A.run enc s = k0) :
    solvedCount A enc ≤ A.queries * A.queries := by
  have h1 := shoup_collision_counting_bound A enc coll k0 (A.queries * (A.queries - 1) / 2) hcoll_card hdet
  have h2 := collision_pairs_plus_one_le_sq A.queries hq
  exact Nat.le_trans h1 h2

/-- Achieving >= 50% success probability (`2 * solvedCount >= r`) requires `2 * q^2 >= r`
    (i.e. `q = Omega(sqrt(r))`). -/
theorem shoup_half_success_requires_sqrt (r q solved : Nat)
    (hbound : solved ≤ q * q) (hhalf : r ≤ 2 * solved) :
    r ≤ 2 * (q * q) := by
  omega

/-- Master Combined Theorem (Birational Encoding-Invariance + Shoup Omega(sqrt(r)) Barrier):
    For ANY deterministic curve-model isomorphism `phi : L1 -> L2`, any `q`-query discrete-log
    algorithm attacking `phi ∘ enc1` that obeys the generic collision bound on `enc1`
    requires `2 * q^2 >= r` to achieve >= 50% success probability. -/
theorem birational_model_change_cannot_beat_sqrt {L1 L2 : Type} {r : Nat}
    (phi : L1 -> L2) (enc1 : Fin r -> L1) (A2 : DlogAlg L2 r)
    (coll : Fin r -> Bool) (k0 : Nat)
    (hq : 1 ≤ A2.queries)
    (hcoll_card : ((List.finRange r).filter coll).length ≤ A2.queries * (A2.queries - 1) / 2)
    (hdet : ∀ s : Fin r, coll s = false -> (transportAlg phi A2).run enc1 s = k0)
    (hhalf : r ≤ 2 * solvedCount A2 (fun idx => phi (enc1 idx))) :
    r ≤ 2 * (A2.queries * A2.queries) := by
  have hinv := encoding_invariance_solved_count phi A2 enc1
  have hbound : solvedCount (transportAlg phi A2) enc1 ≤ A2.queries * A2.queries :=
    shoup_q_squared_bound (transportAlg phi A2) enc1 coll k0 hq hcoll_card hdet
  rw [hinv] at hbound
  exact shoup_half_success_requires_sqrt r A2.queries _ hbound hhalf

/-- Constant-Factor Arithmetic Speedup Invariance Theorem:
    Even if switching curve model reduces per-step field multiplications from `c1` to `c2 > 0`,
    total field multiplications `fmuls = c2 * q` still satisfy `2 * fmuls^2 >= c2^2 * r`,
    preserving the exact Omega(sqrt(r)) asymptotic exponent. -/
theorem constant_factor_arithmetic_preserves_sqrt_exponent (r q c2 : Nat)
    (hsqrt : r ≤ 2 * (q * q)) :
    c2 * c2 * r ≤ 2 * ((c2 * q) * (c2 * q)) := by
  have h1 : c2 * c2 * r ≤ c2 * c2 * (2 * (q * q)) := Nat.mul_le_mul_left (c2 * c2) hsqrt
  have h2 : c2 * c2 * (2 * (q * q)) = 2 * ((c2 * q) * (c2 * q)) := by grind
  omega

/-- Ratio preservation under constant-factor speedup: `c2 * q <= c1 * q` whenever `c2 <= c1`. -/
theorem constant_factor_fmul_ratio_monotone (q c1 c2 : Nat) (hc : c2 ≤ c1) :
    c2 * q ≤ c1 * q :=
  Nat.mul_le_mul_right q hc

/-- Exact linear-congruence uniqueness mod prime `r` (core step of Shoup collision bound):
    If `r` is prime, `b1 != b2 (mod r)`, and both `x1, x2 < r` satisfy
    `a1 + b1 * x ≡ a2 + b2 * x (mod r)`, then `x1 = x2`. -/
theorem unique_collision_root_mod_prime (r a1 b1 a2 b2 x1 x2 : Nat)
    (hprime : ∀ u v : Nat, r ∣ u * v -> r ∣ u ∨ r ∣ v)
    (hx1 : x1 < r) (hx2 : x2 < r)
    (hb : ¬ r ∣ (if b1 ≥ b2 then b1 - b2 else b2 - b1))
    (h1 : (a1 + b1 * x1) % r = (a2 + b2 * x1) % r)
    (h2 : (a1 + b1 * x2) % r = (a2 + b2 * x2) % r) :
    x1 = x2 := by
  have hdiv : (r : Int) ∣ ((b1 : Int) - (b2 : Int)) * ((x1 : Int) - (x2 : Int)) := by
    have hz1 : (r : Int) ∣ ((a1 : Int) + (b1 : Int) * (x1 : Int)) - ((a2 : Int) + (b2 : Int) * (x1 : Int)) := by
      refine ⟨(((a1 + b1 * x1) / r : Nat) : Int) - (((a2 + b2 * x1) / r : Nat) : Int), ?_⟩
      have hm1 := Nat.div_add_mod (a1 + b1 * x1) r
      have hn1 := Nat.div_add_mod (a2 + b2 * x1) r
      have hm1i : ((r * ((a1 + b1 * x1) / r) + (a1 + b1 * x1) % r : Nat) : Int) = ((a1 + b1 * x1 : Nat) : Int) :=
        congrArg Int.ofNat hm1
      have hn1i : ((r * ((a2 + b2 * x1) / r) + (a2 + b2 * x1) % r : Nat) : Int) = ((a2 + b2 * x1 : Nat) : Int) :=
        congrArg Int.ofNat hn1
      have heq : (((a1 + b1 * x1) % r : Nat) : Int) = (((a2 + b2 * x1) % r : Nat) : Int) :=
        congrArg Int.ofNat h1
      push_cast at hm1i hn1i
      grind
    have hz2 : (r : Int) ∣ ((a1 : Int) + (b1 : Int) * (x2 : Int)) - ((a2 : Int) + (b2 : Int) * (x2 : Int)) := by
      refine ⟨(((a1 + b1 * x2) / r : Nat) : Int) - (((a2 + b2 * x2) / r : Nat) : Int), ?_⟩
      have hm2 := Nat.div_add_mod (a1 + b1 * x2) r
      have hn2 := Nat.div_add_mod (a2 + b2 * x2) r
      have hm2i : ((r * ((a1 + b1 * x2) / r) + (a1 + b1 * x2) % r : Nat) : Int) = ((a1 + b1 * x2 : Nat) : Int) :=
        congrArg Int.ofNat hm2
      have hn2i : ((r * ((a2 + b2 * x2) / r) + (a2 + b2 * x2) % r : Nat) : Int) = ((a2 + b2 * x2 : Nat) : Int) :=
        congrArg Int.ofNat hn2
      have heq : (((a1 + b1 * x2) % r : Nat) : Int) = (((a2 + b2 * x2) % r : Nat) : Int) :=
        congrArg Int.ofNat h2
      push_cast at hm2i hn2i
      grind
    rcases hz1 with ⟨k1, hk1⟩
    rcases hz2 with ⟨k2, hk2⟩
    refine ⟨k1 - k2, ?_⟩
    grind
  have hnat : r ∣ ((b1 : Int) - (b2 : Int)).natAbs * ((x1 : Int) - (x2 : Int)).natAbs := by
    rcases hdiv with ⟨k, hk⟩
    refine ⟨k.natAbs, ?_⟩
    have hmul : (((b1 : Int) - (b2 : Int)) * ((x1 : Int) - (x2 : Int))).natAbs = ((r : Int) * k).natAbs :=
      congrArg Int.natAbs hk
    rw [Int.natAbs_mul, Int.natAbs_mul, Int.natAbs_natCast] at hmul
    exact hmul
  have hb_abs : ((b1 : Int) - (b2 : Int)).natAbs = (if b1 ≥ b2 then b1 - b2 else b2 - b1) := by
    split <;> omega
  rcases hprime _ _ hnat with hdb | hdx
  · rw [hb_abs] at hdb
    exact absurd hdb hb
  · have hlt : ((x1 : Int) - (x2 : Int)).natAbs < r := by omega
    have hzero : ((x1 : Int) - (x2 : Int)).natAbs = 0 := Nat.eq_zero_of_dvd_of_lt hdx hlt
    omega

end PrimeMultiModelBirational
