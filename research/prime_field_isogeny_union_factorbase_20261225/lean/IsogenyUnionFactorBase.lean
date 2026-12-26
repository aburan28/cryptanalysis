/-
  Wave 58D: PRIME-ISOGENY-UNION-FACTORBASE-20261225
  Zero-dependency core Lean 4 (v4.34.1) formalization of:
    1. Finite Abelian group isomorphisms & relation-set invariance (0 new relations)
    2. Multi-curve isogeny-union factor base cardinality & exact K-cancellation
    3. Dual-isogeny identity (hat_psi ∘ psi = [ell]) & prime-order bijectivity
    4. Algebraic redundancy of pullback S_m equations & Macaulay monomial blowup
  Zero `sorry`, standard axioms only.
-/

namespace IsogenyUnionFactorBase

-- ============================================================================
-- Section 1: Abelian Groups, Homomorphisms, Isomorphisms, and Scalar Mult
-- ============================================================================

structure AbGrp where
  A : Type
  zero : A
  add : A → A → A
  neg : A → A
  add_assoc : ∀ x y z : A, add (add x y) z = add x (add y z)
  add_comm : ∀ x y : A, add x y = add y x
  zero_add : ∀ x : A, add zero x = x
  add_left_neg : ∀ x : A, add (neg x) x = zero

theorem add_zero (G : AbGrp) (x : G.A) : G.add x G.zero = x := by
  rw [G.add_comm, G.zero_add]

theorem add_right_neg (G : AbGrp) (x : G.A) : G.add x (G.neg x) = G.zero := by
  rw [G.add_comm, G.add_left_neg]

theorem add_left_cancel (G : AbGrp) {x y z : G.A} (h : G.add x y = G.add x z) : y = z := by
  have h1 := congrArg (G.add (G.neg x)) h
  rw [← G.add_assoc, ← G.add_assoc, G.add_left_neg, G.zero_add, G.zero_add] at h1
  exact h1

theorem add_right_cancel (G : AbGrp) {x y z : G.A} (h : G.add x z = G.add y z) : x = y := by
  rw [G.add_comm x z, G.add_comm y z] at h
  exact add_left_cancel G h

theorem eq_neg_of_add_eq_zero (G : AbGrp) {x y : G.A} (h : G.add x y = G.zero) : y = G.neg x := by
  apply add_left_cancel G (x := x)
  rw [h, add_right_neg]

theorem neg_neg (G : AbGrp) (x : G.A) : G.neg (G.neg x) = x := by
  symm
  exact eq_neg_of_add_eq_zero G (G.add_left_neg x)

theorem neg_zero (G : AbGrp) : G.neg G.zero = G.zero := by
  symm
  exact eq_neg_of_add_eq_zero G (G.zero_add G.zero)

theorem neg_add (G : AbGrp) (x y : G.A) : G.neg (G.add x y) = G.add (G.neg x) (G.neg y) := by
  symm
  apply eq_neg_of_add_eq_zero G
  calc
    G.add (G.add x y) (G.add (G.neg x) (G.neg y))
        = G.add x (G.add y (G.add (G.neg x) (G.neg y))) := G.add_assoc _ _ _
    _   = G.add x (G.add (G.neg x) (G.add y (G.neg y))) := by
            rw [← G.add_assoc y (G.neg x) (G.neg y), G.add_comm y (G.neg x), G.add_assoc]
    _   = G.add x (G.add (G.neg x) G.zero) := by rw [add_right_neg]
    _   = G.add x (G.neg x) := by rw [add_zero]
    _   = G.zero := add_right_neg G x

structure GrpHom (G₁ G₂ : AbGrp) where
  toFun : G₁.A → G₂.A
  map_add : ∀ x y : G₁.A, toFun (G₁.add x y) = G₂.add (toFun x) (toFun y)

theorem hom_map_zero {G₁ G₂ : AbGrp} (φ : GrpHom G₁ G₂) : φ.toFun G₁.zero = G₂.zero := by
  apply add_left_cancel G₂ (x := φ.toFun G₁.zero)
  rw [← φ.map_add, G₁.zero_add, add_zero]

theorem hom_map_neg {G₁ G₂ : AbGrp} (φ : GrpHom G₁ G₂) (x : G₁.A) :
    φ.toFun (G₁.neg x) = G₂.neg (φ.toFun x) := by
  apply eq_neg_of_add_eq_zero G₂
  rw [← φ.map_add, add_right_neg, hom_map_zero]

def GrpHom.comp {G₁ G₂ G₃ : AbGrp} (ψ : GrpHom G₂ G₃) (φ : GrpHom G₁ G₂) : GrpHom G₁ G₃ where
  toFun x := ψ.toFun (φ.toFun x)
  map_add x y := by rw [φ.map_add, ψ.map_add]

structure GrpIso (G₁ G₂ : AbGrp) extends GrpHom G₁ G₂ where
  invFun : G₂.A → G₁.A
  left_inv : ∀ x : G₁.A, invFun (toFun x) = x
  right_inv : ∀ y : G₂.A, toFun (invFun y) = y

theorem iso_injective {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) : Function.Injective ψ.toFun := by
  intro x y h
  have := congrArg ψ.invFun h
  rwa [ψ.left_inv, ψ.left_inv] at this

theorem iso_surjective {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) : Function.Surjective ψ.toFun := by
  intro y
  exact ⟨ψ.invFun y, ψ.right_inv y⟩

theorem iso_inv_map_add {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (y₁ y₂ : G₂.A) :
    ψ.invFun (G₂.add y₁ y₂) = G₁.add (ψ.invFun y₁) (ψ.invFun y₂) := by
  apply iso_injective ψ
  rw [ψ.right_inv, ψ.map_add, ψ.right_inv, ψ.right_inv]

def GrpIso.symm {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) : GrpIso G₂ G₁ where
  toFun := ψ.invFun
  map_add := iso_inv_map_add ψ
  invFun := ψ.toFun
  left_inv := ψ.right_inv
  right_inv := ψ.left_inv

def GrpIso.comp {G₁ G₂ G₃ : AbGrp} (ψ : GrpIso G₂ G₃) (φ : GrpIso G₁ G₂) : GrpIso G₁ G₃ where
  toFun x := ψ.toFun (φ.toFun x)
  map_add x y := by rw [φ.map_add, ψ.map_add]
  invFun z := φ.invFun (ψ.invFun z)
  left_inv x := by rw [ψ.left_inv, φ.left_inv]
  right_inv z := by rw [φ.right_inv, ψ.right_inv]

theorem iso_symm_symm {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (x : G₁.A) :
    ψ.symm.symm.toFun x = ψ.toFun x := rfl

-- ============================================================================
-- Section 2: Isomorphism Relation-Set Invariance & Pushforward Tautology
-- ============================================================================

def sumList (G : AbGrp) : List G.A → G.A
  | [] => G.zero
  | x :: xs => G.add x (sumList G xs)

theorem sumList_nil (G : AbGrp) : sumList G [] = G.zero := rfl

theorem sumList_cons (G : AbGrp) (x : G.A) (xs : List G.A) :
    sumList G (x :: xs) = G.add x (sumList G xs) := rfl

theorem sumList_append (G : AbGrp) (xs ys : List G.A) :
    sumList G (xs ++ ys) = G.add (sumList G xs) (sumList G ys) := by
  induction xs with
  | nil => simp [sumList, G.zero_add]
  | cons x xs ih => simp [sumList, ih, G.add_assoc]

theorem hom_sumList {G₁ G₂ : AbGrp} (φ : GrpHom G₁ G₂) (xs : List G₁.A) :
    φ.toFun (sumList G₁ xs) = sumList G₂ (xs.map φ.toFun) := by
  induction xs with
  | nil => exact hom_map_zero φ
  | cons x xs ih => simp [sumList, φ.map_add, ih]

theorem iso_inv_sumList {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (ys : List G₂.A) :
    ψ.invFun (sumList G₂ ys) = sumList G₁ (ys.map ψ.invFun) :=
  hom_sumList ψ.symm.toGrpHom ys

def InBase {α : Type} (B : α → Prop) (xs : List α) : Prop :=
  ∀ x, x ∈ xs → B x

def pushBase {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B : G₁.A → Prop) : G₂.A → Prop :=
  fun y => B (ψ.invFun y)

def pullBase {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B₂ : G₂.A → Prop) : G₁.A → Prop :=
  fun x => B₂ (ψ.toFun x)

def IsRelation (G : AbGrp) (R : G.A) (B : G.A → Prop) (xs : List G.A) : Prop :=
  sumList G xs = R ∧ InBase B xs

theorem pushBase_apply {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B : G₁.A → Prop) (x : G₁.A) :
    pushBase ψ B (ψ.toFun x) ↔ B x := by
  simp [pushBase, ψ.left_inv]

theorem pullBase_pushBase {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B : G₁.A → Prop) (x : G₁.A) :
    pullBase ψ (pushBase ψ B) x ↔ B x := by
  simp [pullBase, pushBase, ψ.left_inv]

theorem pushBase_pullBase {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B₂ : G₂.A → Prop) (y : G₂.A) :
    pushBase ψ (pullBase ψ B₂) y ↔ B₂ y := by
  simp [pullBase, pushBase, ψ.right_inv]

theorem map_iso_left_inv {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (xs : List G₁.A) :
    (xs.map ψ.toFun).map ψ.invFun = xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [ψ.left_inv, ih]

theorem map_iso_right_inv {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (ys : List G₂.A) :
    (ys.map ψ.invFun).map ψ.toFun = ys := by
  induction ys with
  | nil => rfl
  | cons y ys ih => simp [ψ.right_inv, ih]

theorem inBase_map_push {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B : G₁.A → Prop) (xs : List G₁.A) :
    InBase (pushBase ψ B) (xs.map ψ.toFun) ↔ InBase B xs := by
  constructor
  · intro h x hx
    have hmem : ψ.toFun x ∈ xs.map ψ.toFun := List.mem_map_of_mem hx
    exact (pushBase_apply ψ B x).mp (h (ψ.toFun x) hmem)
  · intro h y hy
    rcases List.mem_map.mp hy with ⟨x, hx, rfl⟩
    exact (pushBase_apply ψ B x).mpr (h x hx)

theorem inBase_map_pull {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (B₂ : G₂.A → Prop) (ys : List G₂.A) :
    InBase (pullBase ψ B₂) (ys.map ψ.invFun) ↔ InBase B₂ ys := by
  constructor
  · intro h y hy
    have hmem : ψ.invFun y ∈ ys.map ψ.invFun := List.mem_map_of_mem hy
    have hb := h (ψ.invFun y) hmem
    simpa [pullBase, ψ.right_inv] using hb
  · intro h x hx
    rcases List.mem_map.mp hx with ⟨y, hy, rfl⟩
    simpa [pullBase, ψ.right_inv] using h y hy

/-- Core Theorem 1A: Exact Isomorphism Relation-Set Invariance.
    A tuple `xs` is a relation for `R` over `B` in `G₁` IF AND ONLY IF
    `xs.map ψ` is a relation for `ψ(R)` over `ψ(B)` in `G₂`. -/
theorem isomorphism_relation_invariance {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂)
    (R : G₁.A) (B : G₁.A → Prop) (xs : List G₁.A) :
    IsRelation G₂ (ψ.toFun R) (pushBase ψ B) (xs.map ψ.toFun) ↔ IsRelation G₁ R B xs := by
  constructor
  · rintro ⟨hsum, hbase⟩
    refine ⟨?_, (inBase_map_push ψ B xs).mp hbase⟩
    apply iso_injective ψ
    rw [hom_sumList ψ.toGrpHom xs, hsum]
  · rintro ⟨hsum, hbase⟩
    refine ⟨?_, (inBase_map_push ψ B xs).mpr hbase⟩
    rw [← hom_sumList ψ.toGrpHom xs, hsum]

/-- Core Theorem 1B: Exact Pullback Relation-Set Invariance. -/
theorem isomorphism_relation_pullback_invariance {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂)
    (R : G₁.A) (B₂ : G₂.A → Prop) (ys : List G₂.A) :
    IsRelation G₁ R (pullBase ψ B₂) (ys.map ψ.invFun) ↔ IsRelation G₂ (ψ.toFun R) B₂ ys := by
  constructor
  · rintro ⟨hsum, hbase⟩
    refine ⟨?_, (inBase_map_pull ψ B₂ ys).mp hbase⟩
    have h1 := congrArg ψ.toFun hsum
    rw [← iso_inv_sumList ψ ys, ψ.right_inv] at h1
    exact h1
  · rintro ⟨hsum, hbase⟩
    refine ⟨?_, (inBase_map_pull ψ B₂ ys).mpr hbase⟩
    rw [← iso_inv_sumList ψ ys, hsum, ψ.left_inv]

/-- Core Theorem 1C: Existential m-relation invariance (0 new relations under pushforward). -/
theorem isomorphism_relation_existence_equiv {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂)
    (R : G₁.A) (B : G₁.A → Prop) (m : Nat) :
    (∃ ys : List G₂.A, ys.length = m ∧ IsRelation G₂ (ψ.toFun R) (pushBase ψ B) ys) ↔
    (∃ xs : List G₁.A, xs.length = m ∧ IsRelation G₁ R B xs) := by
  constructor
  · rintro ⟨ys, hlen, hrel⟩
    refine ⟨ys.map ψ.invFun, by simp [hlen], ?_⟩
    have h := (isomorphism_relation_invariance ψ R B (ys.map ψ.invFun)).mp
    rw [map_iso_right_inv ψ ys] at h
    exact h hrel
  · rintro ⟨xs, hlen, hrel⟩
    refine ⟨xs.map ψ.toFun, by simp [hlen], ?_⟩
    exact (isomorphism_relation_invariance ψ R B xs).mpr hrel

/-- Core Theorem 1D: Same-Base Pushforward 2-Sum Tautology (Panel 2B). -/
theorem same_base_pushforward_two_sum_tautology {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂)
    (R : G₁.A) (B : G₁.A → Prop) :
    (∃ y₁ y₂ : G₂.A, pushBase ψ B y₁ ∧ pushBase ψ B y₂ ∧ G₂.add y₁ y₂ = ψ.toFun R) ↔
    (∃ x₁ x₂ : G₁.A, B x₁ ∧ B x₂ ∧ G₁.add x₁ x₂ = R) := by
  constructor
  · rintro ⟨y₁, y₂, h1, h2, hsum⟩
    refine ⟨ψ.invFun y₁, ψ.invFun y₂, h1, h2, ?_⟩
    apply iso_injective ψ
    rw [ψ.map_add, ψ.right_inv, ψ.right_inv, hsum]
  · rintro ⟨x₁, x₂, h1, h2, hsum⟩
    refine ⟨ψ.toFun x₁, ψ.toFun x₂, (pushBase_apply ψ B x₁).mpr h1,
      (pushBase_apply ψ B x₂).mpr h2, ?_⟩
    rw [← ψ.map_add, hsum]

/-- Core Theorem 1E: Signed (negation-symmetric) 2-Sum Pushforward Tautology. -/
theorem same_base_pushforward_signed_tautology {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂)
    (R : G₁.A) (B : G₁.A → Prop) :
    (∃ y₁ y₂ : G₂.A, pushBase ψ B y₁ ∧ pushBase ψ B y₂ ∧
      (G₂.add y₁ y₂ = ψ.toFun R ∨ G₂.add y₁ (G₂.neg y₂) = ψ.toFun R)) ↔
    (∃ x₁ x₂ : G₁.A, B x₁ ∧ B x₂ ∧
      (G₁.add x₁ x₂ = R ∨ G₁.add x₁ (G₁.neg x₂) = R)) := by
  constructor
  · rintro ⟨y₁, y₂, h1, h2, hsum | hdiff⟩
    · refine ⟨ψ.invFun y₁, ψ.invFun y₂, h1, h2, Or.inl ?_⟩
      apply iso_injective ψ
      rw [ψ.map_add, ψ.right_inv, ψ.right_inv, hsum]
    · refine ⟨ψ.invFun y₁, ψ.invFun y₂, h1, h2, Or.inr ?_⟩
      apply iso_injective ψ
      rw [ψ.map_add, hom_map_neg ψ.toGrpHom, ψ.right_inv, ψ.right_inv, hdiff]
  · rintro ⟨x₁, x₂, h1, h2, hsum | hdiff⟩
    · refine ⟨ψ.toFun x₁, ψ.toFun x₂, (pushBase_apply ψ B x₁).mpr h1,
        (pushBase_apply ψ B x₂).mpr h2, Or.inl ?_⟩
      rw [← ψ.map_add, hsum]
    · refine ⟨ψ.toFun x₁, ψ.toFun x₂, (pushBase_apply ψ B x₁).mpr h1,
        (pushBase_apply ψ B x₂).mpr h2, Or.inr ?_⟩
      rw [← hom_map_neg ψ.toGrpHom, ← ψ.map_add, hdiff]

-- ============================================================================
-- Section 3: Multi-Curve Union Factor Base & Exact K-Cancellation
-- ============================================================================

def listUnion {α : Type} [DecidableEq α] (a b : List α) : List α :=
  a ++ b.filter (fun x => !(a.contains x))

def listInter {α : Type} [DecidableEq α] (a b : List α) : List α :=
  b.filter (fun x => a.contains x)

theorem filter_len_add_compl {α : Type} (p : α → Bool) (xs : List α) :
    (xs.filter p).length + (xs.filter (fun x => !p x)).length = xs.length := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    cases h : p x <;> simp [List.filter, h] <;> omega

theorem card_union_add_inter {α : Type} [DecidableEq α] (a b : List α) :
    (listUnion a b).length + (listInter a b).length = a.length + b.length := by
  unfold listUnion listInter
  rw [List.length_append]
  have h := filter_len_add_compl (fun x => a.contains x) b
  omega

theorem card_union_le_add {α : Type} [DecidableEq α] (a b : List α) :
    (listUnion a b).length ≤ a.length + b.length := by
  have h := card_union_add_inter a b
  omega

theorem card_union_strict_lt_of_overlap {α : Type} [DecidableEq α] (a b : List α)
    (hov : 0 < (listInter a b).length) :
    (listUnion a b).length < a.length + b.length := by
  have h := card_union_add_inter a b
  omega

theorem mem_listUnion_left {α : Type} [DecidableEq α] {a b : List α} {x : α} (hx : x ∈ a) :
    x ∈ listUnion a b := by
  unfold listUnion
  exact List.mem_append_left _ hx

theorem mem_listUnion_right {α : Type} [DecidableEq α] {a b : List α} {x : α} (hx : x ∈ b) :
    x ∈ listUnion a b := by
  unfold listUnion
  by_cases ha : x ∈ a
  · exact List.mem_append_left _ ha
  · apply List.mem_append_right
    rw [List.mem_filter]
    refine ⟨hx, ?_⟩
    simp [ha]

def unionFamily {α : Type} [DecidableEq α] : List (List α) → List α
  | [] => []
  | u :: us => listUnion u (unionFamily us)

theorem card_unionFamily_le_sum {α : Type} [DecidableEq α] (fs : List (List α)) :
    (unionFamily fs).length ≤ (fs.map List.length).sum := by
  induction fs with
  | nil => simp [unionFamily]
  | cons u us ih =>
    simp only [unionFamily, List.map_cons, List.sum_cons]
    have h1 := card_union_le_add u (unionFamily us)
    omega

theorem sum_lengths_le_mul {α : Type} (fs : List (List α)) (L : Nat)
    (hL : ∀ u, u ∈ fs → u.length ≤ L) :
    (fs.map List.length).sum ≤ fs.length * L := by
  induction fs with
  | nil => simp
  | cons u us ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons]
    have hu : u.length ≤ L := hL u (List.mem_cons_self ..)
    have hus : (us.map List.length).sum ≤ us.length * L :=
      ih (fun v hv => hL v (List.mem_cons_of_mem u hv))
    have hm : (us.length + 1) * L = L + us.length * L := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
    omega

/-- Core Theorem 2A: K-curve union cardinality bound `|B_union| ≤ K * L`. -/
theorem card_unionFamily_le_mul {α : Type} [DecidableEq α] (fs : List (List α)) (L : Nat)
    (hL : ∀ u, u ∈ fs → u.length ≤ L) :
    (unionFamily fs).length ≤ fs.length * L := by
  have h1 := card_unionFamily_le_sum fs
  have h2 := sum_lengths_le_mul fs L hL
  omega

theorem nat_pow_le_pow_left {a b : Nat} (h : a ≤ b) (m : Nat) : a ^ m ≤ b ^ m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [Nat.pow_succ, Nat.pow_succ]
    exact Nat.mul_le_mul ih h

/-- Core Theorem 2B: Exact m-sumset coverage dominance `|B_union|^m ≤ (K * L)^m = M^m`. -/
theorem sumset_coverage_dominated_by_single_curve {α : Type} [DecidableEq α]
    (fs : List (List α)) (L m : Nat) (hL : ∀ u, u ∈ fs → u.length ≤ L) :
    (unionFamily fs).length ^ m ≤ (fs.length * L) ^ m :=
  nat_pow_le_pow_left (card_unionFamily_le_mul fs L hL) m

theorem two_sum_coverage_dominated {α : Type} [DecidableEq α]
    (fs : List (List α)) (L : Nat) (hL : ∀ u, u ∈ fs → u.length ≤ L) :
    (unionFamily fs).length * (unionFamily fs).length ≤ (fs.length * L) * (fs.length * L) := by
  have h := card_unionFamily_le_mul fs L hL
  exact Nat.mul_le_mul h h

/-- Core Theorem 2C: Strict per-trial cost inflation `c_K = K * c_1 > c_1` for every `K ≥ 2`. -/
theorem strict_cost_inflation_mul (K c₁ : Nat) (hK : 2 ≤ K) (hc : 1 ≤ c₁) :
    c₁ < K * c₁ := by
  have h1 : 1 * c₁ < K * c₁ := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  simpa using h1

/-- Core Theorem 2D: Strict per-trial Velu transport overhead `c_1 + (K-1)*c_v > c_1`. -/
theorem strict_cost_inflation_velu (K c₁ c_velu : Nat) (hK : 2 ≤ K) (hv : 1 ≤ c_velu) :
    c₁ < c₁ + (K - 1) * c_velu := by
  have hpos : 0 < (K - 1) * c_velu := Nat.mul_pos (by omega) (by omega)
  omega

/-- Core Theorem 2E: Strict monotone K-cost ladder `K₁ < K₂ → work(K₁) < work(K₂)`. -/
theorem monotone_k_cost_ladder (K₁ K₂ c₁ c_velu : Nat)
    (h1 : 1 ≤ K₁) (h12 : K₁ < K₂) (hv : 1 ≤ c_velu) :
    c₁ + (K₁ - 1) * c_velu < c₁ + (K₂ - 1) * c_velu := by
  have hlt : (K₁ - 1) * c_velu < (K₂ - 1) * c_velu :=
    Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

/-- Core Theorem 2F: Exact K-Cancellation & Total Work Dominance at Fixed Budget `M = K * L`. -/
theorem exact_k_cancellation_work_dominance (trials₁ trialsK K c₁ : Nat)
    (ht : 1 ≤ trials₁) (hrel : trials₁ ≤ trialsK) (hK : 2 ≤ K) (hc : 1 ≤ c₁) :
    trials₁ * c₁ < trialsK * (K * c₁) := by
  have h1 : trials₁ * c₁ ≤ trialsK * c₁ := Nat.mul_le_mul_right c₁ hrel
  have h2 : trialsK * c₁ < trialsK * (K * c₁) :=
    Nat.mul_lt_mul_of_pos_left (strict_cost_inflation_mul K c₁ hK hc) (by omega)
  omega

theorem exact_k_cancellation_velu_work_dominance (trials₁ trialsK K c₁ c_velu : Nat)
    (ht : 1 ≤ trials₁) (hrel : trials₁ ≤ trialsK) (hK : 2 ≤ K) (hv : 1 ≤ c_velu) :
    trials₁ * c₁ < trialsK * (c₁ + (K - 1) * c_velu) := by
  have h1 : trials₁ * c₁ ≤ trialsK * c₁ := Nat.mul_le_mul_right c₁ hrel
  have h2 : trialsK * c₁ < trialsK * (c₁ + (K - 1) * c_velu) :=
    Nat.mul_lt_mul_of_pos_left (strict_cost_inflation_velu K c₁ c_velu hK hv) (by omega)
  omega

theorem total_work_factor_identity (trials K c₁ : Nat) :
    trials * (K * c₁) = K * (trials * c₁) := by
  rw [← Nat.mul_assoc, Nat.mul_comm trials K, Nat.mul_assoc]

-- ============================================================================
-- Section 4: Dual-Isogeny Identity (hat_psi ∘ psi = [ell]) & Prime-Order Bijectivity
-- ============================================================================

def smul (G : AbGrp) : Nat → G.A → G.A
  | 0, _ => G.zero
  | n + 1, x => G.add (smul G n x) x

theorem smul_zero_nat (G : AbGrp) (x : G.A) : smul G 0 x = G.zero := rfl

theorem smul_one (G : AbGrp) (x : G.A) : smul G 1 x = x := by
  simp [smul, G.zero_add]

theorem smul_zero_elem (G : AbGrp) (n : Nat) : smul G n G.zero = G.zero := by
  induction n with
  | zero => rfl
  | succ n ih => simp [smul, ih, G.zero_add]

theorem smul_add_nat (G : AbGrp) (a b : Nat) (x : G.A) :
    smul G (a + b) x = G.add (smul G a x) (smul G b x) := by
  induction b with
  | zero => simp [smul, add_zero]
  | succ b ih =>
    rw [Nat.add_succ, smul, ih, smul, G.add_assoc]

theorem smul_mul_nat (G : AbGrp) (a b : Nat) (x : G.A) :
    smul G (a * b) x = smul G b (smul G a x) := by
  induction b with
  | zero => simp [smul]
  | succ b ih =>
    rw [Nat.mul_succ, smul_add_nat, ih, smul]

theorem smul_add_elem (G : AbGrp) (n : Nat) (x y : G.A) :
    smul G n (G.add x y) = G.add (smul G n x) (smul G n y) := by
  induction n with
  | zero => simp [smul, G.zero_add]
  | succ n ih =>
    simp only [smul, ih]
    calc
      G.add (G.add (smul G n x) (smul G n y)) (G.add x y)
          = G.add (smul G n x) (G.add (smul G n y) (G.add x y)) := G.add_assoc _ _ _
      _   = G.add (smul G n x) (G.add x (G.add (smul G n y) y)) := by
              rw [← G.add_assoc (smul G n y) x y, G.add_comm (smul G n y) x, G.add_assoc]
      _   = G.add (G.add (smul G n x) x) (G.add (smul G n y) y) := (G.add_assoc _ _ _).symm

theorem hom_smul {G₁ G₂ : AbGrp} (φ : GrpHom G₁ G₂) (n : Nat) (x : G₁.A) :
    φ.toFun (smul G₁ n x) = smul G₂ n (φ.toFun x) := by
  induction n with
  | zero => exact hom_map_zero φ
  | succ n ih => simp [smul, φ.map_add, ih]

def OrderBound (G : AbGrp) (N : Nat) : Prop :=
  ∀ x : G.A, smul G N x = G.zero

theorem smul_mul_order_zero (G : AbGrp) {N : Nat} (hN : OrderBound G N) (q : Nat) (x : G.A) :
    smul G (N * q) x = G.zero := by
  rw [smul_mul_nat, hN x, smul_zero_elem]

theorem smul_mod_order (G : AbGrp) {N : Nat} (hN : OrderBound G N) (k : Nat) (x : G.A) :
    smul G (k % N) x = smul G k x := by
  have hdiv : N * (k / N) + k % N = k := Nat.div_add_mod k N
  conv => rhs; rw [← hdiv]
  rw [smul_add_nat, smul_mul_order_zero G hN, G.zero_add]

theorem smul_eq_of_mod_eq (G : AbGrp) {N : Nat} (hN : OrderBound G N) {a b : Nat}
    (h : a % N = b % N) (x : G.A) : smul G a x = smul G b x := by
  rw [← smul_mod_order G hN a x, ← smul_mod_order G hN b x, h]

/-- Constructive extended Euclidean Bezout coefficients in core Lean 4. -/
def extGcd : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
    let q : Int := ((b / (a + 1) : Nat) : Int)
    let r : Nat := b % (a + 1)
    let p := extGcd r (a + 1)
    (p.2 - q * p.1, p.1)
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos a)

theorem extGcd_spec (a b : Nat) :
    (extGcd a b).1 * (a : Int) + (extGcd a b).2 * (b : Int) = (Nat.gcd a b : Int) := by
  induction a using Nat.strongRecOn generalizing b with
  | ind a ih =>
    cases a with
    | zero =>
      simp [extGcd, Nat.gcd_zero_left]
    | succ a' =>
      have hlt : b % (a' + 1) < a' + 1 := Nat.mod_lt b (Nat.succ_pos a')
      have hih := ih (b % (a' + 1)) hlt (a' + 1)
      have hgcd : Nat.gcd (a' + 1) b = Nat.gcd (b % (a' + 1)) (a' + 1) :=
        Nat.gcd_rec (a' + 1) b
      have hdiv : ((b / (a' + 1) : Nat) : Int) * ((a' + 1 : Nat) : Int) +
          ((b % (a' + 1) : Nat) : Int) = (b : Int) := by
        have hd := Nat.div_add_mod b (a' + 1)
        have hmul : (a' + 1) * (b / (a' + 1)) = (b / (a' + 1)) * (a' + 1) := Nat.mul_comm _ _
        rw [hmul] at hd
        have hc := congrArg (fun n : Nat => (n : Int)) hd
        simpa [Int.natCast_add, Int.natCast_mul] using hc
      rw [extGcd, hgcd]
      simp only []
      have hrw :
          ((extGcd (b % (a' + 1)) (a' + 1)).2 -
            ((b / (a' + 1) : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1) *
            ((a' + 1 : Nat) : Int) +
          (extGcd (b % (a' + 1)) (a' + 1)).1 * (b : Int)
          = (extGcd (b % (a' + 1)) (a' + 1)).1 * ((b % (a' + 1) : Nat) : Int) +
            (extGcd (b % (a' + 1)) (a' + 1)).2 * ((a' + 1 : Nat) : Int) := by
        have hstep : (b : Int) - ((b / (a' + 1) : Nat) : Int) * ((a' + 1 : Nat) : Int) =
            ((b % (a' + 1) : Nat) : Int) := by omega
        calc
          ((extGcd (b % (a' + 1)) (a' + 1)).2 -
            ((b / (a' + 1) : Nat) : Int) * (extGcd (b % (a' + 1)) (a' + 1)).1) *
            ((a' + 1 : Nat) : Int) +
          (extGcd (b % (a' + 1)) (a' + 1)).1 * (b : Int)
              = (extGcd (b % (a' + 1)) (a' + 1)).2 * ((a' + 1 : Nat) : Int) +
                (extGcd (b % (a' + 1)) (a' + 1)).1 *
                  ((b : Int) - ((b / (a' + 1) : Nat) : Int) * ((a' + 1 : Nat) : Int)) := by
                rw [Int.sub_mul, Int.mul_sub, Int.mul_assoc,
                    Int.mul_left_comm ((b / (a' + 1) : Nat) : Int)]
                omega
          _   = (extGcd (b % (a' + 1)) (a' + 1)).1 * ((b % (a' + 1) : Nat) : Int) +
                (extGcd (b % (a' + 1)) (a' + 1)).2 * ((a' + 1 : Nat) : Int) := by
                rw [hstep, Int.add_comm]
      rw [hrw]
      exact hih

/-- Constructive Bezout inverse mod N when `gcd(ℓ, N) = 1` and `N > 1`. -/
theorem coprime_exists_mod_inv (ℓ N : Nat) (hN : 1 < N) (hg : Nat.gcd ℓ N = 1) :
    ∃ d : Nat, (ℓ * d) % N = 1 := by
  have hbez := extGcd_spec ℓ N
  rw [hg] at hbez
  let a : Int := (extGcd ℓ N).1
  let b : Int := (extGcd ℓ N).2
  let d : Nat := (a % (N : Int)).toNat
  have hmod_nonneg : 0 ≤ a % (N : Int) := Int.emod_nonneg a (by omega)
  have hd_cast : (d : Int) = a % (N : Int) := Int.toNat_of_nonneg hmod_nonneg
  have hd_congr : ((ℓ : Int) * (d : Int)) % (N : Int) = ((ℓ : Int) * a) % (N : Int) := by
    rw [hd_cast, Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
  have h1 : ((ℓ : Int) * a) % (N : Int) = 1 := by
    have hcomm : (ℓ : Int) * a = a * (ℓ : Int) := Int.mul_comm _ _
    have hrew : (ℓ : Int) * a = 1 + (N : Int) * (-b) := by
      have : a * (ℓ : Int) + b * (N : Int) = 1 := hbez
      have hb : b * (N : Int) = (N : Int) * b := Int.mul_comm _ _
      rw [Int.mul_neg]
      omega
    rw [hrew, Int.add_mul_emod_self_left]
    exact Int.emod_eq_of_lt (by omega) (by omega)
  have h2 : (((ℓ * d : Nat) : Int)) % (N : Int) = 1 := by
    simpa [Int.natCast_mul] using hd_congr.trans h1
  refine ⟨d, ?_⟩
  have h3 : (((ℓ * d) % N : Nat) : Int) = 1 := by
    simpa [Int.natCast_emod] using h2
  exact Int.ofNat.inj h3

/-- Core Theorem 3A: Dual-isogeny identity `hat_ψ(ψ(x)) = [ℓ]x` with `gcd(ℓ, N) = 1`
    forces `ψ` to be injective on an order-N group. -/
theorem dual_isogeny_injective {G₁ G₂ : AbGrp} {N ℓ : Nat}
    (hN1 : 1 < N) (hOrd : OrderBound G₁ N) (hCop : Nat.gcd ℓ N = 1)
    (ψ : GrpHom G₁ G₂) (hatψ : GrpHom G₂ G₁)
    (hDual : ∀ x : G₁.A, hatψ.toFun (ψ.toFun x) = smul G₁ ℓ x) :
    Function.Injective ψ.toFun := by
  rcases coprime_exists_mod_inv ℓ N hN1 hCop with ⟨d, hd⟩
  intro x₁ x₂ hEq
  have h1 := congrArg (fun y => smul G₁ d (hatψ.toFun y)) hEq
  simp only [hDual, ← smul_mul_nat] at h1
  have hmod : (ℓ * d) % N = 1 % N := by rw [hd, Nat.mod_eq_of_lt hN1]
  rw [smul_eq_of_mod_eq G₁ hOrd hmod x₁, smul_eq_of_mod_eq G₁ hOrd hmod x₂,
      smul_one, smul_one] at h1
  exact h1

/-- Core Theorem 3B: Dual-isogeny identity `ψ(hat_ψ(y)) = [ℓ]y` with `gcd(ℓ, N) = 1`
    forces `ψ` to be surjective on an order-N group. -/
theorem dual_isogeny_surjective {G₁ G₂ : AbGrp} {N ℓ : Nat}
    (hN1 : 1 < N) (hOrd : OrderBound G₂ N) (hCop : Nat.gcd ℓ N = 1)
    (ψ : GrpHom G₁ G₂) (hatψ : GrpHom G₂ G₁)
    (hDual : ∀ y : G₂.A, ψ.toFun (hatψ.toFun y) = smul G₂ ℓ y) :
    Function.Surjective ψ.toFun := by
  rcases coprime_exists_mod_inv ℓ N hN1 hCop with ⟨d, hd⟩
  intro y
  refine ⟨smul G₁ d (hatψ.toFun y), ?_⟩
  rw [hom_smul ψ, hDual, ← smul_mul_nat]
  have hmod : (ℓ * d) % N = 1 % N := by rw [hd, Nat.mod_eq_of_lt hN1]
  rw [smul_eq_of_mod_eq G₂ hOrd hmod y, smul_one]

/-- Core Theorem 3C: Explicit inverse isomorphism `ψ⁻¹(y) = [d](hat_ψ(y))` where `ℓ*d ≡ 1 (mod N)`. -/
def dual_isogeny_to_iso {G₁ G₂ : AbGrp} {N ℓ d : Nat}
    (hN1 : 1 < N) (hOrd₁ : OrderBound G₁ N) (hOrd₂ : OrderBound G₂ N)
    (hd : (ℓ * d) % N = 1)
    (ψ : GrpHom G₁ G₂) (hatψ : GrpHom G₂ G₁)
    (hDual₁ : ∀ x : G₁.A, hatψ.toFun (ψ.toFun x) = smul G₁ ℓ x)
    (hDual₂ : ∀ y : G₂.A, ψ.toFun (hatψ.toFun y) = smul G₂ ℓ y) : GrpIso G₁ G₂ where
  toFun := ψ.toFun
  map_add := ψ.map_add
  invFun y := smul G₁ d (hatψ.toFun y)
  left_inv x := by
    rw [hDual₁, ← smul_mul_nat]
    have hmod : (ℓ * d) % N = 1 % N := by rw [hd, Nat.mod_eq_of_lt hN1]
    rw [smul_eq_of_mod_eq G₁ hOrd₁ hmod x, smul_one]
  right_inv y := by
    rw [hom_smul ψ, hDual₂, ← smul_mul_nat]
    have hmod : (ℓ * d) % N = 1 % N := by rw [hd, Nat.mod_eq_of_lt hN1]
    rw [smul_eq_of_mod_eq G₂ hOrd₂ hmod y, smul_one]

/-- Core Theorem 3D: Exact ECDLP invariance across any isogenous neighbor (`0` scalar change). -/
theorem isogeny_preserves_dlog {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (k : Nat) (P Q : G₁.A) :
    Q = smul G₁ k P ↔ ψ.toFun Q = smul G₂ k (ψ.toFun P) := by
  constructor
  · intro h
    rw [h, hom_smul ψ.toGrpHom]
  · intro h
    apply iso_injective ψ
    rw [h, hom_smul ψ.toGrpHom]

-- ============================================================================
-- Section 5: Algebraic Redundancy of Pullback S_m & Monomial Space Blowup
-- ============================================================================

def SumEq (G : AbGrp) (Q : G.A) (xs : List G.A) : Prop :=
  sumList G xs = Q

def CoupledSumEq {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (Q : G₁.A) (xs : List G₁.A) : Prop :=
  SumEq G₁ Q xs ∧ SumEq G₂ (ψ.toFun Q) (xs.map ψ.toFun)

/-- Core Theorem 4A: Every zero-sum tuple on `E_0` automatically satisfies `S_m^{(E_i)} ∘ ψ_i`. -/
theorem pullback_sm_automatic {G₁ G₂ : AbGrp} (ψ : GrpHom G₁ G₂) (Q : G₁.A) (xs : List G₁.A)
    (h : SumEq G₁ Q xs) : SumEq G₂ (ψ.toFun Q) (xs.map ψ.toFun) := by
  unfold SumEq at *
  rw [← hom_sumList ψ xs, h]

/-- Core Theorem 4B: Algebraic Redundancy of Coupled Cross-Curve S_m (0 new constraints). -/
theorem coupled_sm_redundant {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (Q : G₁.A) (xs : List G₁.A) :
    CoupledSumEq ψ Q xs ↔ SumEq G₁ Q xs := by
  constructor
  · exact And.left
  · intro h
    exact ⟨h, pullback_sm_automatic ψ.toGrpHom Q xs h⟩

/-- Core Theorem 4C: Multi-Curve K-Neighbor S_m Coupling Variety Preservation. -/
theorem multi_curve_coupled_sm_redundant {G₀ : AbGrp} {ι : Type}
    (Gs : ι → AbGrp) (ψs : ∀ i : ι, GrpIso G₀ (Gs i)) (Q : G₀.A) (xs : List G₀.A) :
    (SumEq G₀ Q xs ∧ ∀ i : ι, SumEq (Gs i) ((ψs i).toFun Q) (xs.map (ψs i).toFun)) ↔
    SumEq G₀ Q xs := by
  constructor
  · exact And.left
  · intro h
    exact ⟨h, fun i => pullback_sm_automatic (ψs i).toGrpHom Q xs h⟩

/-- Core Theorem 4D: Graph-Variable Lifting (`u_j = ψ(x_j)`) Preserves Solution Variety. -/
theorem graph_coupled_sm_equiv {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (Q : G₁.A)
    (xs : List G₁.A) (us : List G₂.A) :
    (SumEq G₁ Q xs ∧ us = xs.map ψ.toFun ∧ SumEq G₂ (ψ.toFun Q) us) ↔
    (SumEq G₁ Q xs ∧ us = xs.map ψ.toFun) := by
  constructor
  · rintro ⟨h1, h2, _⟩
    exact ⟨h1, h2⟩
  · rintro ⟨h1, h2⟩
    refine ⟨h1, h2, ?_⟩
    rw [h2]
    exact pullback_sm_automatic ψ.toGrpHom Q xs h1

theorem graph_coupled_projection_unique {G₁ G₂ : AbGrp} (ψ : GrpIso G₁ G₂) (Q : G₁.A)
    (xs : List G₁.A) :
    (∃ us : List G₂.A, SumEq G₁ Q xs ∧ us = xs.map ψ.toFun ∧ SumEq G₂ (ψ.toFun Q) us) ↔
    SumEq G₁ Q xs := by
  constructor
  · rintro ⟨_, h1, _, _⟩
    exact h1
  · intro h1
    exact ⟨xs.map ψ.toFun, h1, rfl, pullback_sm_automatic ψ.toGrpHom Q xs h1⟩

theorem graph_coupled_ambient_vars_doubled (m : Nat) (hm : 1 ≤ m) : m < 2 * m := by
  omega

/-- Constructive binomial coefficient in core Lean 4. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_pos_of_le (n k : Nat) (h : k ≤ n) : 0 < binom n k := by
  induction n generalizing k with
  | zero =>
    have hk : k = 0 := by omega
    subst hk
    decide
  | succ n ih =>
    cases k with
    | zero => simp [binom]
    | succ k' =>
      simp only [binom]
      have h1 : 0 < binom n k' := ih k' (by omega)
      omega

theorem binom_le_succ_left (n k : Nat) : binom n k ≤ binom (n + 1) k := by
  cases k with
  | zero => simp [binom]
  | succ k' =>
    simp only [binom]
    omega

theorem binom_strict_lt_succ {n k : Nat} (hk : 1 ≤ k) (hkn : k ≤ n) :
    binom n k < binom (n + 1) k := by
  cases k with
  | zero => omega
  | succ k' =>
    simp only [binom]
    have hpos : 0 < binom n k' := binom_pos_of_le n k' (by omega)
    omega

theorem binom_monotone_left {n₁ n₂ k : Nat} (h : n₁ ≤ n₂) :
    binom n₁ k ≤ binom n₂ k := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih =>
    exact Nat.le_trans ih (binom_le_succ_left _ _)

/-- Core Theorem 4E: Strict Macaulay Monomial-Space Blowup when Doubling Variables (m -> 2m). -/
theorem macaulay_monomial_space_strict_blowup (m D : Nat) (hm : 1 ≤ m) (hD : 1 ≤ D) :
    binom (m + D) D < binom (2 * m + D) D := by
  have h1 : binom (m + D) D < binom (m + D + 1) D :=
    binom_strict_lt_succ hD (by omega)
  have h2 : binom (m + D + 1) D ≤ binom (2 * m + D) D :=
    binom_monotone_left (by omega)
  omega

-- Concrete regime certificates matching Wave 58D parameters
theorem concrete_s3_macaulay_blowup_deg4 :
    binom (2 + 4) 4 < binom (4 + 4) 4 := by decide

theorem concrete_s3_macaulay_blowup_deg6 :
    binom (2 + 6) 6 < binom (4 + 6) 6 := by decide

theorem concrete_velu_primes_coprime_gt_7 (N : Nat) (hPrime : N = 4099) :
    Nat.gcd 3 N = 1 ∧ Nat.gcd 5 N = 1 ∧ Nat.gcd 7 N = 1 := by
  subst hPrime
  decide

theorem concrete_k_ladder_strict_costs :
    1 < 2 ∧ 2 < 4 ∧ 4 < 8 := by decide

-- Axiom hygiene verification (standard axioms only: propext, Quot.sound, Classical.choice at most)
#print axioms isomorphism_relation_invariance
#print axioms same_base_pushforward_two_sum_tautology
#print axioms sumset_coverage_dominated_by_single_curve
#print axioms exact_k_cancellation_work_dominance
#print axioms dual_isogeny_injective
#print axioms dual_isogeny_surjective
#print axioms dual_isogeny_to_iso
#print axioms coupled_sm_redundant
#print axioms macaulay_monomial_space_strict_blowup

end IsogenyUnionFactorBase
