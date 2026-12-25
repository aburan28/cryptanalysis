/-
  PencilSpecialization.lean — Core Lean 4 (zero external dependencies)
  Formalizes the two core theoretical pillars of Wave 8E (M4-CUBIC-PENCIL-NOGO):
  (i) Specialization group homomorphism obstruction: for any abelian groups M, G
      and group homomorphism sp : M → G (sp(x + y) = sp(x) + sp(y), sp(0) = 0),
      any integer linear relation ∑_i n_i σ_i = 0 in M pushes forward to the
      identical relation ∑_i n_i (sp σ_i) = 0 in G (lifting never creates a
      relation not already satisfied on E(F_q)).
  (ii) Exact l_∞ coefficient-box counting identity: #([-B, B]^r) = (2 * B + 1)^r,
       and #([-B, B]^r \ {0}) = (2 * B + 1)^r - 1 nonzero integer vectors of
       l_∞ norm ≤ B.
-/

namespace PencilSpecialization

/-! ## Part I: Specialization Group Homomorphism Pushforward -/

/-- Minimal additive commutative group structure (zero external dependencies). -/
class AbGroup (A : Type u) extends Zero A, Add A, Neg A where
  add_assoc : ∀ a b c : A, (a + b) + c = a + (b + c)
  zero_add : ∀ a : A, 0 + a = a
  add_zero : ∀ a : A, a + 0 = a
  neg_add_cancel : ∀ a : A, (-a) + a = 0
  add_comm : ∀ a b : A, a + b = b + a

namespace AbGroup

theorem add_neg_cancel {A : Type u} [AbGroup A] (a : A) : a + (-a) = 0 := by
  rw [AbGroup.add_comm]
  exact AbGroup.neg_add_cancel a

theorem add_left_cancel {A : Type u} [AbGroup A] {a b c : A} (h : a + b = a + c) : b = c := by
  have h1 : (-a) + (a + b) = (-a) + (a + c) := congrArg (fun x => (-a) + x) h
  rw [← AbGroup.add_assoc, ← AbGroup.add_assoc, AbGroup.neg_add_cancel,
      AbGroup.zero_add, AbGroup.zero_add] at h1
  exact h1

end AbGroup

/-- An additive group homomorphism `sp : M → G` satisfying `sp(0) = 0` and
    `sp(x + y) = sp(x) + sp(y)`. Preservation of negation is derived directly. -/
structure GroupHom (M : Type u) (G : Type v) [AbGroup M] [AbGroup G] where
  toFun : M → G
  map_zero : toFun 0 = 0
  map_add : ∀ x y : M, toFun (x + y) = toFun x + toFun y

/-- Natural-number scalar multiplication `n • x` in an `AbGroup`. -/
def nsmul {A : Type u} [AbGroup A] : Nat → A → A
  | 0, _ => 0
  | n + 1, x => x + nsmul n x

/-- Integer scalar multiplication `n • x` in an `AbGroup`. -/
def zsmul {A : Type u} [AbGroup A] : Int → A → A
  | Int.ofNat n, x => nsmul n x
  | Int.negSucc n, x => -(nsmul (n + 1) x)

/-- Every group homomorphism preserves negation: `sp(-x) = -sp(x)`. -/
theorem GroupHom.map_neg {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (x : M) : sp.toFun (-x) = -(sp.toFun x) := by
  apply AbGroup.add_left_cancel (a := sp.toFun x)
  rw [← sp.map_add, AbGroup.add_neg_cancel, sp.map_zero, AbGroup.add_neg_cancel]

/-- Every group homomorphism commutes with `nsmul`. -/
theorem GroupHom.map_nsmul {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (n : Nat) (x : M) :
    sp.toFun (nsmul n x) = nsmul n (sp.toFun x) := by
  induction n with
  | zero => exact sp.map_zero
  | succ k ih =>
    simp only [nsmul, sp.map_add, ih]

/-- Every group homomorphism commutes with `zsmul`. -/
theorem GroupHom.map_zsmul {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (n : Int) (x : M) :
    sp.toFun (zsmul n x) = zsmul n (sp.toFun x) := by
  cases n with
  | ofNat k =>
    simp only [zsmul]
    exact sp.map_nsmul k x
  | negSucc k =>
    simp only [zsmul, sp.map_neg, sp.map_nsmul]

/-- List-indexed integer linear combination `∑ (n_i, σ_i)`. -/
def listLinComb {A : Type u} [AbGroup A] : List (Int × A) → A
  | [] => 0
  | (n, s) :: rest => zsmul n s + listLinComb rest

/-- `sp` commutes with arbitrary list-indexed integer linear combinations. -/
theorem GroupHom.map_listLinComb {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (terms : List (Int × M)) :
    sp.toFun (listLinComb terms) =
      listLinComb (terms.map (fun p => (p.1, sp.toFun p.2))) := by
  induction terms with
  | nil => exact sp.map_zero
  | cons hd tl ih =>
    cases hd with
    | mk n s =>
      simp only [listLinComb, List.map, sp.map_add, sp.map_zsmul, ih]

/-- Pushforward of any list-indexed linear relation `∑ n_i σ_i = 0`. -/
theorem list_relation_pushforward {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (terms : List (Int × M))
    (hrel : listLinComb terms = 0) :
    listLinComb (terms.map (fun p => (p.1, sp.toFun p.2))) = 0 := by
  rw [← sp.map_listLinComb, hrel, sp.map_zero]

/-- `Fin r`-indexed integer linear combination `∑_{i=0}^{r-1} n_i • σ_i`. -/
def finLinComb {A : Type u} [AbGroup A] : (r : Nat) → (Fin r → Int) → (Fin r → A) → A
  | 0, _, _ => 0
  | r + 1, n, sigma =>
    zsmul (n ⟨0, Nat.zero_lt_succ r⟩) (sigma ⟨0, Nat.zero_lt_succ r⟩) +
      finLinComb r (fun i => n ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩)
                   (fun i => sigma ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩)

/-- `sp` commutes with `Fin r`-indexed integer linear combinations. -/
theorem GroupHom.map_finLinComb {M : Type u} {G : Type v} [AbGroup M] [AbGroup G]
    (sp : GroupHom M G) (r : Nat) (n : Fin r → Int) (sigma : Fin r → M) :
    sp.toFun (finLinComb r n sigma) =
      finLinComb r n (fun i => sp.toFun (sigma i)) := by
  induction r with
  | zero => exact sp.map_zero
  | succ k ih =>
    simp only [finLinComb, sp.map_add, sp.map_zsmul, ih]

/-- Core Specialization Obstruction Theorem: any integer relation
    `∑_{i=1}^r n_i σ_i = 0` in `M` (e.g. `MW(S) = E(F_q(t))`) pushes forward
    along `sp` to the identical relation `∑_{i=1}^r n_i (sp σ_i) = 0` in `G`
    (e.g. `E(F_q)`). -/
theorem specialization_pushes_relation {M : Type u} {G : Type v}
    [AbGroup M] [AbGroup G] (sp : GroupHom M G)
    (r : Nat) (n : Fin r → Int) (sigma : Fin r → M)
    (hrel : finLinComb r n sigma = 0) :
    finLinComb r n (fun i => sp.toFun (sigma i)) = 0 := by
  rw [← sp.map_finLinComb, hrel, sp.map_zero]

/-- Contrapositive: lifting to an elliptic surface NEVER creates an integer
    relation among sections whose base-fibre specializations do not already
    satisfy that exact relation on `E(F_q)`. -/
theorem lifting_creates_no_new_relation {M : Type u} {G : Type v}
    [AbGroup M] [AbGroup G] (sp : GroupHom M G)
    (r : Nat) (n : Fin r → Int) (sigma : Fin r → M)
    (hno : finLinComb r n (fun i => sp.toFun (sigma i)) ≠ 0) :
    finLinComb r n sigma ≠ 0 := by
  intro hrel
  exact hno (specialization_pushes_relation sp r n sigma hrel)

/-! ## Part II: Exact Counting Bound `#([-B, B]^r) = (2 * B + 1)^r` -/

/-- Pairwise distinctness of a list (core Lean 4 definition). -/
inductive Nodup {α : Type u} : List α → Prop where
  | nil : Nodup []
  | cons {x : α} {xs : List α} : (x ∉ xs) → Nodup xs → Nodup (x :: xs)

/-- Exact enumeration of `[-B, B] ∩ ℤ` as `(List.range (2 * B + 1)).map (fun k => (k : Int) - B)`. -/
def intInterval (B : Nat) : List Int :=
  (List.range (2 * B + 1)).map (fun k : Nat => (k : Int) - (B : Int))

/-- `#([-B, B]) = 2 * B + 1`. -/
theorem length_intInterval (B : Nat) : (intInterval B).length = 2 * B + 1 := by
  simp [intInterval]

/-- Membership characterization of `intInterval B`. -/
theorem mem_intInterval_iff (B : Nat) (z : Int) :
    z ∈ intInterval B ↔ -(B : Int) ≤ z ∧ z ≤ (B : Int) := by
  simp only [intInterval, List.mem_map, List.mem_range]
  constructor
  · rintro ⟨k, hk, rfl⟩
    omega
  · intro ⟨hlo, hhi⟩
    refine ⟨(z + (B : Int)).toNat, ?_, ?_⟩
    · omega
    · omega

private theorem nodup_map_of_inj {α : Type u} {β : Type v} {f : α → β}
    (hinj : ∀ x y, f x = f y → x = y) :
    ∀ {xs : List α}, Nodup xs → Nodup (xs.map f)
  | [], Nodup.nil => Nodup.nil
  | x :: xs, Nodup.cons hnot hnd => by
    refine Nodup.cons ?_ (nodup_map_of_inj hinj hnd)
    intro hmem
    rw [List.mem_map] at hmem
    rcases hmem with ⟨y, hy, hfy⟩
    exact hnot (hinj y x hfy ▸ hy)

private theorem nodup_append {α : Type u} :
    ∀ {xs ys : List α}, Nodup xs → Nodup ys → (∀ x ∈ xs, x ∉ ys) → Nodup (xs ++ ys)
  | [], ys, _, hy, _ => hy
  | x :: xs, ys, Nodup.cons hx hxs, hy, hdisj => by
    simp only [List.cons_append]
    refine Nodup.cons ?_ (nodup_append hxs hy (fun z hz => hdisj z (List.mem_cons_of_mem x hz)))
    intro hmem
    rw [List.mem_append] at hmem
    cases hmem with
    | inl h1 => exact hx h1
    | inr h2 => exact hdisj x List.mem_cons_self h2

private theorem nodup_range : ∀ n : Nat, Nodup (List.range n)
  | 0 => Nodup.nil
  | n + 1 => by
    rw [List.range_succ]
    refine nodup_append (nodup_range n) (Nodup.cons (by simp) Nodup.nil) ?_
    intro x hx hmem
    simp only [List.mem_singleton] at hmem
    rw [List.mem_range] at hx
    omega

/-- `intInterval B` contains no duplicate integers. -/
theorem nodup_intInterval (B : Nat) : Nodup (intInterval B) := by
  unfold intInterval
  refine nodup_map_of_inj ?_ (nodup_range (2 * B + 1))
  intro x y hxy
  omega

/-- Prepend every element of `heads` onto every vector in `tails`. -/
def prodCons {α : Type u} (heads : List α) (tails : List (List α)) : List (List α) :=
  heads.flatMap (fun h => tails.map (fun t => h :: t))

theorem length_prodCons {α : Type u} (heads : List α) (tails : List (List α)) :
    (prodCons heads tails).length = heads.length * tails.length := by
  induction heads with
  | nil => simp [prodCons]
  | cons h hs ih =>
    simp only [prodCons, List.flatMap_cons, List.length_append, List.length_map, List.length_cons]
    rw [← prodCons, ih, Nat.succ_mul, Nat.add_comm]

theorem mem_prodCons_iff {α : Type u} (heads : List α) (tails : List (List α)) (v : List α) :
    v ∈ prodCons heads tails ↔ ∃ h t, h ∈ heads ∧ t ∈ tails ∧ v = h :: t := by
  simp only [prodCons, List.mem_flatMap, List.mem_map]
  constructor
  · rintro ⟨h, hh, t, ht, hEq⟩
    exact ⟨h, t, hh, ht, hEq.symm⟩
  · rintro ⟨h, t, hh, ht, rfl⟩
    exact ⟨h, hh, t, ht, rfl⟩

theorem nodup_prodCons {α : Type u} {heads : List α} {tails : List (List α)}
    (hh : Nodup heads) (ht : Nodup tails) : Nodup (prodCons heads tails) := by
  induction hh with
  | nil => exact Nodup.nil
  | @cons h hs hnot hhs ih =>
    simp only [prodCons, List.flatMap_cons]
    have hmap : Nodup (tails.map (fun t => h :: t)) := by
      apply nodup_map_of_inj _ ht
      intro x y hEq
      injection hEq
    refine nodup_append hmap ih ?_
    intro v hv hmem
    rw [List.mem_map] at hv
    rcases hv with ⟨t1, _, rfl⟩
    rw [ ← prodCons, mem_prodCons_iff] at hmem
    rcases hmem with ⟨h2, t2, hh2, _, hEq⟩
    injection hEq with hhEq _
    subst hhEq
    exact hnot hh2

/-- Exact enumeration of the `r`-dimensional integer `l_∞` box `[-B, B]^r`. -/
def coeffBox (B : Nat) : Nat → List (List Int)
  | 0 => [[]]
  | r + 1 => prodCons (intInterval B) (coeffBox B r)

/-- Exact box cardinality theorem: `#([-B, B]^r) = (2 * B + 1)^r`. -/
theorem card_coeffBox (B r : Nat) : (coeffBox B r).length = (2 * B + 1) ^ r := by
  induction r with
  | zero => simp [coeffBox]
  | succ k ih =>
    simp only [coeffBox, length_prodCons, length_intInterval, ih, Nat.pow_succ, Nat.mul_comm]

/-- `coeffBox B r` is duplicate-free. -/
theorem nodup_coeffBox (B r : Nat) : Nodup (coeffBox B r) := by
  induction r with
  | zero => exact Nodup.cons (by simp) Nodup.nil
  | succ k ih =>
    exact nodup_prodCons (nodup_intInterval B) ih

/-- Predicate for `l_∞` norm `≤ B` on an `r`-vector `v : List Int`. -/
def InLInfBox (B r : Nat) (v : List Int) : Prop :=
  v.length = r ∧ ∀ z ∈ v, -(B : Int) ≤ z ∧ z ≤ (B : Int)

/-- Exact bijective membership equivalence: `v ∈ coeffBox B r ↔ InLInfBox B r v`. -/
theorem mem_coeffBox_iff (B : Nat) :
    ∀ (r : Nat) (v : List Int), v ∈ coeffBox B r ↔ InLInfBox B r v
  | 0, [] => by simp [coeffBox, InLInfBox]
  | 0, _ :: _ => by simp [coeffBox, InLInfBox]
  | r + 1, [] => by
    simp only [coeffBox, mem_prodCons_iff, InLInfBox, List.length_nil]
    constructor
    · rintro ⟨_, _, _, _, hEq⟩; cases hEq
    · rintro ⟨hLen, _⟩; omega
  | r + 1, z :: zs => by
    simp only [coeffBox, mem_prodCons_iff, InLInfBox, List.length_cons, List.mem_cons]
    constructor
    · rintro ⟨h, t, hh, ht, hEq⟩
      injection hEq with hz hzs
      subst hz; subst hzs
      rw [mem_intInterval_iff] at hh
      rw [mem_coeffBox_iff B r zs] at ht
      have hzl : zs.length = r := ht.1
      refine ⟨by omega, ?_⟩
      intro w hw
      cases hw with
      | inl hwz => subst hwz; exact hh
      | inr hwzs => exact ht.2 w hwzs
    · rintro ⟨hLen, hAll⟩
      refine ⟨z, zs, ?_, ?_, rfl⟩
      · rw [mem_intInterval_iff]
        exact hAll z (Or.inl rfl)
      · rw [mem_coeffBox_iff B r zs]
        exact ⟨by omega, fun w hw => hAll w (Or.inr hw)⟩

/-- The `r`-dimensional zero vector `(0, ..., 0)`. -/
def zeroVec (r : Nat) : List Int := List.replicate r 0

/-- The zero vector always belongs to `[-B, B]^r`. -/
theorem zeroVec_mem_coeffBox (B r : Nat) : zeroVec r ∈ coeffBox B r := by
  rw [mem_coeffBox_iff]
  refine ⟨by simp [zeroVec], ?_⟩
  intro z hz
  have hz0 : z = 0 := List.eq_of_mem_replicate hz
  subst hz0
  omega

/-- All nonzero integer coefficient vectors in `[-B, B]^r \ {0}`. -/
def nonzeroCoeffBox (B r : Nat) : List (List Int) :=
  (coeffBox B r).filter (fun v => decide (v ≠ zeroVec r))

private theorem length_filter_ne_of_nodup {α : Type u} [DecidableEq α]
    (a : α) : ∀ {xs : List α}, Nodup xs → a ∈ xs →
      (xs.filter (fun x => decide (x ≠ a))).length + 1 = xs.length
  | [], _, hmem => nomatch hmem
  | x :: xs, Nodup.cons hx hnd, hmem => by
    cases Decidable.em (x = a) with
    | inl hEq =>
      subst hEq
      have hAllNe : xs.filter (fun y => decide (y ≠ x)) = xs := by
        rw [List.filter_eq_self]
        intro y hy
        simp only [decide_eq_true_eq]
        intro hyx
        subst hyx
        exact hx hy
      have hxx : decide (x ≠ x) = false := by simp
      simp only [List.filter, hxx, hAllNe, List.length_cons]
    | inr hNe =>
      have ha : a ∈ xs := by
        cases List.mem_cons.mp hmem with
        | inl hxa => exact absurd hxa.symm hNe
        | inr hxs => exact hxs
      have ih := length_filter_ne_of_nodup a hnd ha
      simp only [List.filter, decide_eq_true hNe, List.length_cons]
      omega

/-- Exact nonzero coefficient count: `#([-B, B]^r \ {0}) = (2 * B + 1)^r - 1`. -/
theorem card_nonzeroCoeffBox (B r : Nat) :
    (nonzeroCoeffBox B r).length = (2 * B + 1) ^ r - 1 := by
  have h1 := length_filter_ne_of_nodup (zeroVec r) (nodup_coeffBox B r) (zeroVec_mem_coeffBox B r)
  unfold nonzeroCoeffBox
  rw [card_coeffBox] at h1
  omega

/-- Membership characterization of `nonzeroCoeffBox B r`. -/
theorem mem_nonzeroCoeffBox_iff (B r : Nat) (v : List Int) :
    v ∈ nonzeroCoeffBox B r ↔ InLInfBox B r v ∧ v ≠ zeroVec r := by
  simp only [nonzeroCoeffBox, List.mem_filter, mem_coeffBox_iff, decide_eq_true_eq]

#print axioms GroupHom.map_zsmul
#print axioms GroupHom.map_finLinComb
#print axioms specialization_pushes_relation
#print axioms lifting_creates_no_new_relation
#print axioms card_coeffBox
#print axioms nodup_coeffBox
#print axioms mem_coeffBox_iff
#print axioms card_nonzeroCoeffBox
#print axioms mem_nonzeroCoeffBox_iff

end PencilSpecialization
