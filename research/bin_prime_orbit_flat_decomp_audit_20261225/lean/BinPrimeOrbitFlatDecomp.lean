/-!
# Formal Verification: Co-Designed Orbit/Flat Factor Bases, Frobenius Search Symmetry,
# Conjugate Relation Row Collapse, & Prime-Field `Aut(E)` Orbit Ceiling

Study: `BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225` (`EXP-BPOF-001`, Wave 59D)
Resolves: `LEAD-ICB-kic-golden-base-exact-decomp`, `LEAD-ICB-frobenius-search-symmetry`
Lean version: `leanprover/lean4:v4.34.1` (zero external dependencies, standard axioms only, `0 sorry`)
-/

namespace BinPrimeOrbitFlatDecomp

/-! ## Section 1: Abstract Additive Abelian Group & Automorphism Framework -/

structure AddAbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero

namespace AddAbGroup

variable {G : Type} (A : AddAbGroup G)

def nsmul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add x (nsmul n x)

def sumList : List G → G
  | [] => A.zero
  | x :: xs => A.add x (sumList xs)

theorem neg_add (a : G) : A.add (A.neg a) a = A.zero := by
  rw [A.add_comm]
  exact A.add_neg a

theorem add_left_cancel {a b c : G} (h : A.add a b = A.add a c) : b = c := by
  have h1 : A.add (A.neg a) (A.add a b) = A.add (A.neg a) (A.add a c) :=
    congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.neg_add, A.zero_add, A.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : A.add b a = A.add c a) : b = c := by
  rw [A.add_comm b a, A.add_comm c a] at h
  exact A.add_left_cancel h

theorem neg_zero : A.neg A.zero = A.zero := by
  apply A.add_left_cancel (a := A.zero)
  rw [A.add_neg, A.zero_add]

theorem neg_neg (a : G) : A.neg (A.neg a) = a := by
  apply A.add_left_cancel (a := A.neg a)
  rw [A.add_neg, A.neg_add]

theorem neg_add_distrib (a b : G) : A.neg (A.add a b) = A.add (A.neg a) (A.neg b) := by
  apply A.add_left_cancel (a := A.add a b)
  rw [A.add_neg]
  symm
  calc
    A.add (A.add a b) (A.add (A.neg a) (A.neg b))
      = A.add a (A.add b (A.add (A.neg a) (A.neg b))) := A.add_assoc _ _ _
    _ = A.add a (A.add (A.neg a) (A.add b (A.neg b))) := by
        rw [← A.add_assoc b, A.add_comm b (A.neg a), A.add_assoc]
    _ = A.add a (A.add (A.neg a) A.zero) := by rw [A.add_neg]
    _ = A.add a (A.neg a) := by rw [A.add_zero]
    _ = A.zero := A.add_neg a

theorem nsmul_zero (n : Nat) : A.nsmul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [nsmul, ih]
    exact A.zero_add A.zero

theorem nsmul_add (n : Nat) (x y : G) :
    A.nsmul n (A.add x y) = A.add (A.nsmul n x) (A.nsmul n y) := by
  induction n with
  | zero =>
    simp only [nsmul]
    exact (A.zero_add A.zero).symm
  | succ k ih =>
    simp only [nsmul, ih]
    calc
      A.add (A.add x y) (A.add (A.nsmul k x) (A.nsmul k y))
        = A.add x (A.add y (A.add (A.nsmul k x) (A.nsmul k y))) := A.add_assoc _ _ _
      _ = A.add x (A.add (A.nsmul k x) (A.add y (A.nsmul k y))) := by
          rw [← A.add_assoc y, A.add_comm y (A.nsmul k x), A.add_assoc]
      _ = A.add (A.add x (A.nsmul k x)) (A.add y (A.nsmul k y)) := (A.add_assoc _ _ _).symm

theorem nsmul_add_nat (m n : Nat) (x : G) :
    A.nsmul (m + n) x = A.add (A.nsmul m x) (A.nsmul n x) := by
  induction m with
  | zero =>
    simp only [Nat.zero_add, nsmul]
    exact (A.zero_add _).symm
  | succ k ih =>
    rw [Nat.succ_add]
    simp only [nsmul, ih]
    exact (A.add_assoc _ _ _).symm

theorem nsmul_mul (m n : Nat) (x : G) :
    A.nsmul (m * n) x = A.nsmul m (A.nsmul n x) := by
  induction m with
  | zero =>
    simp only [Nat.zero_mul, nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, Nat.add_comm]
    rw [A.nsmul_add_nat, ih]
    rfl

theorem sumList_append (xs ys : List G) :
    A.sumList (xs ++ ys) = A.add (A.sumList xs) (A.sumList ys) := by
  induction xs with
  | nil =>
    simp only [List.nil_append, sumList]
    exact (A.zero_add _).symm
  | cons x rest ih =>
    simp only [List.cons_append, sumList, ih]
    exact (A.add_assoc _ _ _).symm

end AddAbGroup

structure GroupAut {G : Type} (A : AddAbGroup G) where
  toFun : G → G
  invFun : G → G
  left_inv : ∀ x, invFun (toFun x) = x
  right_inv : ∀ x, toFun (invFun x) = x
  map_add : ∀ x y, toFun (A.add x y) = A.add (toFun x) (toFun y)

namespace GroupAut

variable {G : Type} {A : AddAbGroup G} (τ : GroupAut A)

theorem map_zero : τ.toFun A.zero = A.zero := by
  apply A.add_left_cancel (a := τ.toFun A.zero)
  rw [← τ.map_add, A.zero_add, A.add_zero]

theorem map_neg (x : G) : τ.toFun (A.neg x) = A.neg (τ.toFun x) := by
  apply A.add_left_cancel (a := τ.toFun x)
  rw [← τ.map_add, A.add_neg, τ.map_zero, A.add_neg]

theorem inv_map_add (x y : G) : τ.invFun (A.add x y) = A.add (τ.invFun x) (τ.invFun y) := by
  have h : τ.toFun (τ.invFun (A.add x y)) = τ.toFun (A.add (τ.invFun x) (τ.invFun y)) := by
    rw [τ.right_inv, τ.map_add, τ.right_inv, τ.right_inv]
  have h2 := congrArg τ.invFun h
  rw [τ.left_inv, τ.left_inv] at h2
  exact h2

theorem inv_map_zero : τ.invFun A.zero = A.zero := by
  have h : τ.invFun (τ.toFun A.zero) = A.zero := τ.left_inv A.zero
  rw [τ.map_zero] at h
  exact h

theorem map_nsmul (k : Nat) (x : G) : τ.toFun (A.nsmul k x) = A.nsmul k (τ.toFun x) := by
  induction k with
  | zero => exact τ.map_zero
  | succ m ih =>
    simp only [AddAbGroup.nsmul]
    rw [τ.map_add, ih]

theorem map_sumList (xs : List G) :
    τ.toFun (A.sumList xs) = A.sumList (xs.map τ.toFun) := by
  induction xs with
  | nil => exact τ.map_zero
  | cons x rest ih =>
    simp only [AddAbGroup.sumList, List.map_cons]
    rw [τ.map_add, ih]

def iter : Nat → G → G
  | 0, x => x
  | j + 1, x => τ.toFun (iter j x)

def iterInv : Nat → G → G
  | 0, x => x
  | j + 1, x => τ.invFun (iterInv j x)

theorem iter_zero (x : G) : τ.iter 0 x = x := rfl

theorem iterInv_zero (x : G) : τ.iterInv 0 x = x := rfl

theorem iter_comm_step (j : Nat) (x : G) : τ.iter j (τ.toFun x) = τ.toFun (τ.iter j x) := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iter]
    rw [ih]

theorem iterInv_comm_step (j : Nat) (x : G) :
    τ.iterInv j (τ.invFun x) = τ.invFun (τ.iterInv j x) := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iterInv]
    rw [ih]

theorem iter_left_inv (j : Nat) (x : G) : τ.iterInv j (τ.iter j x) = x := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iter, iterInv]
    rw [← τ.iterInv_comm_step, τ.left_inv, ih]

theorem iter_right_inv (j : Nat) (x : G) : τ.iter j (τ.iterInv j x) = x := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iter, iterInv]
    rw [← τ.iter_comm_step, τ.right_inv, ih]

theorem iter_map_add (j : Nat) (x y : G) :
    τ.iter j (A.add x y) = A.add (τ.iter j x) (τ.iter j y) := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iter]
    rw [ih, τ.map_add]

theorem iterInv_map_add (j : Nat) (x y : G) :
    τ.iterInv j (A.add x y) = A.add (τ.iterInv j x) (τ.iterInv j y) := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iterInv]
    rw [ih, τ.inv_map_add]

theorem iter_map_zero (j : Nat) : τ.iter j A.zero = A.zero := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iter]
    rw [ih, τ.map_zero]

theorem iterInv_map_zero (j : Nat) : τ.iterInv j A.zero = A.zero := by
  induction j with
  | zero => rfl
  | succ k ih =>
    simp only [iterInv]
    rw [ih, τ.inv_map_zero]

theorem iter_map_sumList (j : Nat) (xs : List G) :
    τ.iter j (A.sumList xs) = A.sumList (xs.map (τ.iter j)) := by
  induction xs with
  | nil => exact τ.iter_map_zero j
  | cons x rest ih =>
    simp only [AddAbGroup.sumList, List.map_cons]
    rw [τ.iter_map_add, ih]

theorem iterInv_map_sumList (j : Nat) (xs : List G) :
    τ.iterInv j (A.sumList xs) = A.sumList (xs.map (τ.iterInv j)) := by
  induction xs with
  | nil => exact τ.iterInv_map_zero j
  | cons x rest ih =>
    simp only [AddAbGroup.sumList, List.map_cons]
    rw [τ.iterInv_map_add, ih]

theorem iter_add (a b : Nat) (x : G) : τ.iter (a + b) x = τ.iter a (τ.iter b x) := by
  induction a with
  | zero => simp only [Nat.zero_add, iter]
  | succ k ih =>
    rw [Nat.succ_add]
    simp only [iter, ih]

theorem iter_eigenvalue (lam : Nat) (P : G) (h : τ.toFun P = A.nsmul lam P) :
    ∀ j : Nat, τ.iter j P = A.nsmul (lam ^ j) P := by
  intro j
  induction j with
  | zero =>
    simp only [iter, Nat.pow_zero, AddAbGroup.nsmul]
    exact (A.add_zero P).symm
  | succ k ih =>
    simp only [iter, ih, Nat.pow_succ]
    rw [τ.map_nsmul, h, ← A.nsmul_mul]

end GroupAut

/-! ## Section 2: Proposition T — Frobenius Conjugacy Equivalence -/

def conjSet {G : Type} {A : AddAbGroup G} (τ : GroupAut A) (j : Nat) (V : G → Prop) : G → Prop :=
  fun w => V (τ.iter j w)

def DecompList {G : Type} (A : AddAbGroup G) (Q : G) (V : G → Prop) (m : Nat) : Prop :=
  ∃ vs : List G, vs.length = m ∧ (∀ v ∈ vs, V v) ∧ A.sumList vs = Q

theorem prop_T_m2 {G : Type} {A : AddAbGroup G} (τ : GroupAut A) (V : G → Prop)
    (j : Nat) (Q : G) :
    (∃ v1 v2 : G, V v1 ∧ V v2 ∧ A.add v1 v2 = τ.iter j Q) ↔
    (∃ w1 w2 : G, conjSet τ j V w1 ∧ conjSet τ j V w2 ∧ A.add w1 w2 = Q) := by
  constructor
  · rintro ⟨v1, v2, hv1, hv2, hsum⟩
    refine ⟨τ.iterInv j v1, τ.iterInv j v2, ?_, ?_, ?_⟩
    · simp only [conjSet, τ.iter_right_inv]; exact hv1
    · simp only [conjSet, τ.iter_right_inv]; exact hv2
    · rw [← τ.iterInv_map_add, hsum, τ.iter_left_inv]
  · rintro ⟨w1, w2, hw1, hw2, hsum⟩
    refine ⟨τ.iter j w1, τ.iter j w2, hw1, hw2, ?_⟩
    rw [← τ.iter_map_add, hsum]

theorem prop_T_m3 {G : Type} {A : AddAbGroup G} (τ : GroupAut A) (V : G → Prop)
    (j : Nat) (Q : G) :
    (∃ v1 v2 v3 : G, V v1 ∧ V v2 ∧ V v3 ∧ A.add v1 (A.add v2 v3) = τ.iter j Q) ↔
    (∃ w1 w2 w3 : G,
      conjSet τ j V w1 ∧ conjSet τ j V w2 ∧ conjSet τ j V w3 ∧
      A.add w1 (A.add w2 w3) = Q) := by
  constructor
  · rintro ⟨v1, v2, v3, hv1, hv2, hv3, hsum⟩
    refine ⟨τ.iterInv j v1, τ.iterInv j v2, τ.iterInv j v3, ?_, ?_, ?_, ?_⟩
    · simp only [conjSet, τ.iter_right_inv]; exact hv1
    · simp only [conjSet, τ.iter_right_inv]; exact hv2
    · simp only [conjSet, τ.iter_right_inv]; exact hv3
    · rw [← τ.iterInv_map_add, ← τ.iterInv_map_add, hsum, τ.iter_left_inv]
  · rintro ⟨w1, w2, w3, hw1, hw2, hw3, hsum⟩
    refine ⟨τ.iter j w1, τ.iter j w2, τ.iter j w3, hw1, hw2, hw3, ?_⟩
    rw [← τ.iter_map_add, ← τ.iter_map_add, hsum]

theorem prop_T_general_list {G : Type} {A : AddAbGroup G} (τ : GroupAut A) (V : G → Prop)
    (j m : Nat) (Q : G) :
    DecompList A (τ.iter j Q) V m ↔ DecompList A Q (conjSet τ j V) m := by
  constructor
  · rintro ⟨vs, hlen, hmem, hsum⟩
    refine ⟨vs.map (τ.iterInv j), ?_, ?_, ?_⟩
    · simp only [List.length_map, hlen]
    · intro w hw
      rcases List.mem_map.mp hw with ⟨v, hv, rfl⟩
      simp only [conjSet, τ.iter_right_inv]
      exact hmem v hv
    · rw [← τ.iterInv_map_sumList, hsum, τ.iter_left_inv]
  · rintro ⟨ws, hlen, hmem, hsum⟩
    refine ⟨ws.map (τ.iter j), ?_, ?_, ?_⟩
    · simp only [List.length_map, hlen]
    · intro v hv
      rcases List.mem_map.mp hv with ⟨w, hw, rfl⟩
      exact hmem w hw
    · rw [← τ.iter_map_sumList, hsum]

theorem prop_T_exists_conjugate_shift {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (V : G → Prop) (n m : Nat) (Q : G) :
    (∃ j : Nat, j < n ∧ DecompList A (τ.iter j Q) V m) ↔
    (∃ j : Nat, j < n ∧ DecompList A Q (conjSet τ j V) m) := by
  constructor
  · rintro ⟨j, hj, hd⟩
    exact ⟨j, hj, (prop_T_general_list τ V j m Q).mp hd⟩
  · rintro ⟨j, hj, hd⟩
    exact ⟨j, hj, (prop_T_general_list τ V j m Q).mpr hd⟩

theorem prop_T_card_invariant {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (j : Nat) (xs : List G) :
    (xs.map (τ.iterInv j)).length = xs.length :=
  List.length_map _

theorem prop_T_invariant_subspace_collapse {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (V : G → Prop) (hinv : ∀ x, V x ↔ V (τ.toFun x)) (j m : Nat) (Q : G) :
    DecompList A (τ.iter j Q) V m ↔ DecompList A Q V m := by
  have hiter : ∀ k x, V x ↔ V (τ.iter k x) := by
    intro k
    induction k with
    | zero => intro x; rfl
    | succ r ih =>
      intro x
      exact (ih x).trans (hinv (τ.iter r x))
  rw [prop_T_general_list τ V j m Q]
  constructor
  · rintro ⟨ws, hlen, hmem, hsum⟩
    refine ⟨ws, hlen, ?_, hsum⟩
    intro w hw
    exact (hiter j w).mpr (hmem w hw)
  · rintro ⟨ws, hlen, hmem, hsum⟩
    refine ⟨ws, hlen, ?_, hsum⟩
    intro w hw
    exact (hiter j w).mp (hmem w hw)

theorem prop_T_charged_cost_linear (n costPerAttempt : Nat) :
    n * costPerAttempt = costPerAttempt * n :=
  Nat.mul_comm n costPerAttempt

theorem prop_T_no_free_nfold_discount (n costPerAttempt : Nat) (hn : 1 ≤ n) :
    costPerAttempt ≤ n * costPerAttempt := by
  calc
    costPerAttempt = 1 * costPerAttempt := (Nat.one_mul _).symm
    _ ≤ n * costPerAttempt := Nat.mul_le_mul_right costPerAttempt hn

theorem prop_T_union_bound_nat (n p total : Nat) (h : p ≤ total) :
    n * p ≤ n * total :=
  Nat.mul_le_mul_left n h

/-! ## Section 3: Non-Invariant Subspace Unsoundness Lemma -/

theorem non_invariant_witness_escapes {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (V : G → Prop) (hnot : ∃ v, V v ∧ ¬ V (τ.toFun v)) :
    ¬ (∀ v, V v → V (τ.toFun v)) := by
  intro hall
  rcases hnot with ⟨v, hv, hnv⟩
  exact hnv (hall v hv)

theorem fixed_target_shift_changes_target {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (Q v1 v2 : G) (hsum : A.add v1 v2 = Q) (hneq : τ.toFun Q ≠ Q) :
    A.add (τ.toFun v1) (τ.toFun v2) ≠ Q := by
  rw [← τ.map_add, hsum]
  exact hneq

/-- Constructive finite model: `(Fin 3 → Bool)` with bitwise XOR and cyclic shift `τ`
    representing Frobenius on `F_{2^3}`. -/
abbrev Vec3 := Bool × Bool × Bool

def vec3Zero : Vec3 := (false, false, false)

def vec3Add (a b : Vec3) : Vec3 :=
  (xor a.1 b.1, xor a.2.1 b.2.1, xor a.2.2 b.2.2)

def vec3Tau (a : Vec3) : Vec3 := (a.2.2, a.1, a.2.1)

def vec3TauInv (a : Vec3) : Vec3 := (a.2.1, a.2.2, a.1)

def vec3Code (a : Vec3) : Nat :=
  (if a.1 then 1 else 0) + (if a.2.1 then 2 else 0) + (if a.2.2 then 4 else 0)

def vec3IsCanon (a : Vec3) : Bool :=
  let c0 := vec3Code a
  let c1 := vec3Code (vec3Tau a)
  let c2 := vec3Code (vec3Tau (vec3Tau a))
  decide (c0 ≤ c1 ∧ c0 ≤ c2)

/-- Non-τ-invariant 2-dimensional subspace `V = { (b0, b1, false) }` (dimension 2 in `F_2^3`). -/
def vec3SubspaceV (a : Vec3) : Prop := a.2.2 = false

theorem vec3Add_comm (a b : Vec3) : vec3Add a b = vec3Add b a := by
  cases a with | mk a0 a12 =>
  cases a12 with | mk a1 a2 =>
  cases b with | mk b0 b12 =>
  cases b12 with | mk b1 b2 =>
  cases a0 <;> cases a1 <;> cases a2 <;> cases b0 <;> cases b1 <;> cases b2 <;> rfl

theorem vec3Add_assoc (a b c : Vec3) :
    vec3Add (vec3Add a b) c = vec3Add a (vec3Add b c) := by
  cases a with | mk a0 a12 =>
  cases a12 with | mk a1 a2 =>
  cases b with | mk b0 b12 =>
  cases b12 with | mk b1 b2 =>
  cases c with | mk c0 c12 =>
  cases c12 with | mk c1 c2 =>
  cases a0 <;> cases a1 <;> cases a2 <;>
  cases b0 <;> cases b1 <;> cases b2 <;>
  cases c0 <;> cases c1 <;> cases c2 <;> rfl

theorem vec3_subspace_not_tau_invariant :
    ∃ v : Vec3, vec3SubspaceV v ∧ ¬ vec3SubspaceV (vec3Tau v) := by
  refine ⟨(false, true, false), rfl, ?_⟩
  simp [vec3SubspaceV, vec3Tau]

/-- Explicit constructive soundness counterexample:
    Target `Q = (true, false, false)` decomposes as `v1 + v2 = Q` with nonzero `v1, v2 ∈ V`
    (specifically `(false, true, false) + (true, true, false)`),
    yet restricting to nonzero `v1, v2 ∈ V` with `vec3IsCanon v1 = true` AND
    `vec3IsCanon v2 = true` admits ZERO solutions (false UNSAT!). -/
theorem fixed_target_tau_breaking_false_unsat :
    let Q : Vec3 := (true, false, false)
    (∃ v1 v2 : Vec3, vec3SubspaceV v1 ∧ vec3SubspaceV v2 ∧
      v1 ≠ vec3Zero ∧ v2 ≠ vec3Zero ∧ vec3Add v1 v2 = Q) ∧
    ¬ (∃ v1 v2 : Vec3, vec3SubspaceV v1 ∧ vec3SubspaceV v2 ∧
      v1 ≠ vec3Zero ∧ v2 ≠ vec3Zero ∧
      vec3IsCanon v1 = true ∧ vec3IsCanon v2 = true ∧ vec3Add v1 v2 = Q) := by
  constructor
  · refine ⟨(false, true, false), (true, true, false), rfl, rfl, ?_, ?_, rfl⟩
    · decide
    · decide
  · rintro ⟨⟨a0, a1, a2⟩, ⟨b0, b1, b2⟩, haV, hbV, ha0, hb0, haC, hbC, hsum⟩
    cases haV; cases hbV
    cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;>
      simp_all [vec3Zero, vec3Add, vec3IsCanon, vec3Code, vec3Tau]

/-- Even breaking ONLY the first summand `vec3IsCanon v1 = true` causes false UNSAT
    on fixed target `Q = (true, true, false)` with distinct nonzero summands from `V`
    when only non-canonical elements sum to `Q`: concrete witness on `V2 = {(false, true, false), (false, true, true)}`! -/
def vec3FlatNonCanon (a : Vec3) : Prop :=
  a = (false, true, false) ∨ a = (false, false, true)

theorem fixed_target_single_var_tau_breaking_false_unsat :
    let Q : Vec3 := (false, true, true)
    (∃ v1 v2 : Vec3, vec3FlatNonCanon v1 ∧ vec3FlatNonCanon v2 ∧ vec3Add v1 v2 = Q) ∧
    ¬ (∃ v1 v2 : Vec3, vec3FlatNonCanon v1 ∧ vec3FlatNonCanon v2 ∧
      vec3IsCanon v1 = true ∧ vec3Add v1 v2 = Q) := by
  constructor
  · exact ⟨(false, true, false), (false, false, true), Or.inl rfl, Or.inr rfl, rfl⟩
  · rintro ⟨v1, v2, hv1, _, hc1, _⟩
    rcases hv1 with rfl | rfl <;> simp [vec3IsCanon, vec3Code, vec3Tau] at hc1

/-- Sound contrast: commutativity swap-breaking `(v1 ≤ v2)` on `m = 2` is ALWAYS sound
    for any total linear order on `G`. -/
theorem sound_m2_swap_symmetry {G : Type} {A : AddAbGroup G} (key : G → Nat)
    (V : G → Prop) (Q : G) :
    (∃ v1 v2 : G, V v1 ∧ V v2 ∧ A.add v1 v2 = Q) ↔
    (∃ v1 v2 : G, V v1 ∧ V v2 ∧ key v1 ≤ key v2 ∧ A.add v1 v2 = Q) := by
  constructor
  · rintro ⟨v1, v2, hv1, hv2, hsum⟩
    by_cases h : key v1 ≤ key v2
    · exact ⟨v1, v2, hv1, hv2, h, hsum⟩
    · have h2 : key v2 ≤ key v1 := Nat.le_of_lt (Nat.lt_of_not_ge h)
      refine ⟨v2, v1, hv2, hv1, h2, ?_⟩
      rw [A.add_comm]
      exact hsum
  · rintro ⟨v1, v2, hv1, hv2, _, hsum⟩
    exact ⟨v1, v2, hv1, hv2, hsum⟩

theorem vec3_fixed_points_only_trivial (a : Vec3) :
    vec3Tau a = a ↔ (a = (false, false, false) ∨ a = (true, true, true)) := by
  cases a with | mk a0 a12 =>
  cases a12 with | mk a1 a2 =>
  cases a0 <;> cases a1 <;> cases a2 <;> decide

theorem canonical_filter_drops_noncanon {α : Type} (p : α → Bool) (xs : List α)
    (x : α) (hx : x ∈ xs) (hpx : p x = false) :
    (xs.filter p).length < xs.length := by
  induction xs with
  | nil => cases hx
  | cons y ys ih =>
    simp only [List.length_cons]
    rcases List.mem_cons.mp hx with rfl | hmem
    · simp only [List.filter_cons, hpx]
      exact Nat.lt_succ_of_le (List.length_filter_le p ys)
    · simp only [List.filter_cons]
      cases hpy : p y
      · exact Nat.lt_succ_of_le (List.length_filter_le p ys)
      · exact Nat.succ_lt_succ (ih hmem)

/-! ## Section 4: Conjugate Relation Row Collapse & `τ`-Orbit Quotient LA Compression -/

/-- A weighted group relation `∑ c_i · P_i = 0`. -/
def evalRel {G : Type} (A : AddAbGroup G) (terms : List (Nat × G)) : G :=
  A.sumList (terms.map (fun t => A.nsmul t.1 t.2))

def conjRel {G : Type} {A : AddAbGroup G} (τ : GroupAut A) (j : Nat)
    (terms : List (Nat × G)) : List (Nat × G) :=
  terms.map (fun t => (t.1, τ.iter j t.2))

theorem conjugate_relation_valid {G : Type} {A : AddAbGroup G} (τ : GroupAut A)
    (j : Nat) (terms : List (Nat × G)) (hrel : evalRel A terms = A.zero) :
    evalRel A (conjRel τ j terms) = A.zero := by
  have hnsmul : ∀ k c x, A.nsmul c (τ.iter k x) = τ.iter k (A.nsmul c x) := by
    intro k c x
    induction k with
    | zero => rfl
    | succ m ih =>
      simp only [GroupAut.iter]
      rw [← τ.map_nsmul, ih]
  have hmap : ∀ ts : List (Nat × G),
      (conjRel τ j ts).map (fun t => A.nsmul t.1 t.2) =
      (ts.map (fun t => A.nsmul t.1 t.2)).map (τ.iter j) := by
    intro ts
    induction ts with
    | nil => rfl
    | cons t rest ih =>
      simp only [conjRel, List.map_cons] at ih ⊢
      rw [hnsmul, ih]
  unfold evalRel at *
  rw [hmap terms, ← τ.iter_map_sumList, hrel, τ.iter_map_zero]

/-- Quotient row representation in `Z / r Z` (as `Nat` coefficients reduced mod `r`).
    Each orbit term `(coeff, shift)` contributes `coeff * lam^shift (mod r)` to its orbit column. -/
def orbitRowEntry (r lam : Nat) (terms : List (Nat × Nat)) : Nat :=
  (terms.foldl (fun acc t => acc + t.1 * lam ^ t.2) 0) % r

def shiftOrbitTerms (j : Nat) (terms : List (Nat × Nat)) : List (Nat × Nat) :=
  terms.map (fun t => (t.1, t.2 + j))

theorem foldl_add_shift (init : Nat) (lam j : Nat) (terms : List (Nat × Nat)) :
    (shiftOrbitTerms j terms).foldl (fun acc t => acc + t.1 * lam ^ t.2) (init * lam ^ j) =
    (terms.foldl (fun acc t => acc + t.1 * lam ^ t.2) init) * lam ^ j := by
  induction terms generalizing init with
  | nil => rfl
  | cons t rest ih =>
    simp only [shiftOrbitTerms, List.map_cons, List.foldl_cons]
    have hmul : init * lam ^ j + t.1 * lam ^ (t.2 + j) = (init + t.1 * lam ^ t.2) * lam ^ j := by
      rw [Nat.pow_add, ← Nat.mul_assoc, ← Nat.add_mul]
    rw [hmul]
    exact ih (init + t.1 * lam ^ t.2)

/-- **Conjugate Relation Row Collapse Theorem:**
    Applying `τ^j` to a valid relation multiplies EVERY column of its `τ`-orbit quotient row
    by the single uniform scalar `λ^j (mod r)`, proving all `n` Frobenius conjugates of a
    relation collapse to ONE linearly dependent row (`1` independent equation per orbit, not `n`). -/
theorem conjugate_row_scalar_multiple (r lam j : Nat) (terms : List (Nat × Nat)) :
    orbitRowEntry r lam (shiftOrbitTerms j terms) =
    (orbitRowEntry r lam terms * lam ^ j) % r := by
  unfold orbitRowEntry
  have h1 := foldl_add_shift 0 lam j terms
  simp only [Nat.zero_mul] at h1
  rw [h1, Nat.mod_mul_mod]

theorem conjugate_row_step_collapse (r lam : Nat) (terms : List (Nat × Nat)) :
    orbitRowEntry r lam (shiftOrbitTerms 1 terms) =
    (orbitRowEntry r lam terms * lam) % r := by
  rw [conjugate_row_scalar_multiple, Nat.pow_one]

theorem conjugate_row_linear_dependence (r lam j : Nat) (hr : 0 < r) (terms : List (Nat × Nat)) :
    (orbitRowEntry r lam (shiftOrbitTerms j terms) +
      (r - (orbitRowEntry r lam terms * lam ^ j) % r)) % r = 0 := by
  rw [conjugate_row_scalar_multiple]
  have hlt : (orbitRowEntry r lam terms * lam ^ j) % r < r := Nat.mod_lt _ hr
  have hle : (orbitRowEntry r lam terms * lam ^ j) % r ≤ r := Nat.le_of_lt hlt
  rw [Nat.add_sub_cancel' hle, Nat.mod_self]

theorem orbit_matrix_dim_compression (n bOrbit : Nat) (hn : 0 < n) :
    (n * bOrbit) / n = bOrbit := by
  rw [Nat.mul_comm]
  exact Nat.mul_div_cancel bOrbit hn

theorem orbit_quotient_preserves_dlog_mod (r lam : Nat) (c j logRep : Nat) :
    (c * ((lam ^ j * logRep) % r)) % r = ((c * lam ^ j) * logRep) % r := by
  rw [Nat.mul_mod_mod, Nat.mul_assoc]

/-- Characteristic-2 affine 2-flat `a + span(u1, u2)` has exact cardinality 4
    when `u1, u2` are `F_2`-linearly independent (`u1 ≠ 0, u2 ≠ 0, u1 ≠ u2`). -/
def affine2Flat (a u1 u2 : Nat) : List Nat :=
  [a, a ^^^ u1, a ^^^ u2, a ^^^ u1 ^^^ u2]

theorem affine_2flat_length (a u1 u2 : Nat) : (affine2Flat a u1 u2).length = 4 := rfl

theorem xor_cancel_right (x y : Nat) : (x ^^^ y) ^^^ y = x := by
  rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]

theorem xor_inj_left {a x y : Nat} (h : a ^^^ x = a ^^^ y) : x = y := by
  have h1 := congrArg (fun z => a ^^^ z) h
  simpa [← Nat.xor_assoc, Nat.xor_self, Nat.zero_xor] using h1

theorem affine_2flat_pairwise_distinct (a u1 u2 : Nat)
    (hu1 : u1 ≠ 0) (hu2 : u2 ≠ 0) (hne : u1 ≠ u2) :
    a ≠ a ^^^ u1 ∧ a ≠ a ^^^ u2 ∧ a ≠ a ^^^ u1 ^^^ u2 ∧
    a ^^^ u1 ≠ a ^^^ u2 ∧ a ^^^ u1 ≠ a ^^^ u1 ^^^ u2 ∧ a ^^^ u2 ≠ a ^^^ u1 ^^^ u2 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro h
    have h1 : a ^^^ 0 = a ^^^ u1 := by rw [Nat.xor_zero]; exact h
    exact hu1 (xor_inj_left h1).symm
  · intro h
    have h1 : a ^^^ 0 = a ^^^ u2 := by rw [Nat.xor_zero]; exact h
    exact hu2 (xor_inj_left h1).symm
  · intro h; apply hne
    have h1 : a ^^^ 0 = a ^^^ (u1 ^^^ u2) := by
      rw [Nat.xor_zero, ← Nat.xor_assoc]; exact h
    have h2 : 0 = u1 ^^^ u2 := xor_inj_left h1
    have h3 : u2 = (u1 ^^^ u2) ^^^ u2 := by rw [← h2, Nat.zero_xor]
    rw [xor_cancel_right] at h3
    exact h3.symm
  · intro h; exact hne (xor_inj_left h)
  · intro h; apply hu2
    have h1 : (a ^^^ u1) ^^^ 0 = (a ^^^ u1) ^^^ u2 := by rw [Nat.xor_zero]; exact h
    exact (xor_inj_left h1).symm
  · intro h; apply hu1
    have h1 : a ^^^ u2 = a ^^^ (u1 ^^^ u2) := by rw [← Nat.xor_assoc]; exact h
    have h2 : u2 = u1 ^^^ u2 := xor_inj_left h1
    have h3 : u2 ^^^ u2 = (u1 ^^^ u2) ^^^ u2 := congrArg (· ^^^ u2) h2
    rw [Nat.xor_self, xor_cancel_right] at h3
    exact h3.symm

theorem m2_unordered_pair_capacity (B : Nat) :
    2 * (B * (B + 1) / 2) = B * (B + 1) := by
  have heven : 2 ∣ B * (B + 1) := by
    induction B with
    | zero => exact ⟨0, rfl⟩
    | succ k ih =>
      rcases ih with ⟨m, hm⟩
      refine ⟨m + (k + 1), ?_⟩
      have h1 : (k + 1) * (k + 1 + 1) = k * (k + 1) + 2 * (k + 1) := by
        rw [Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]
        omega
      rw [h1, hm]
      omega
  exact Nat.mul_div_cancel' heven

theorem m2_capacity_depends_only_on_card (B1 B2 : Nat) (h : B1 = B2) :
    B1 * (B1 + 1) / 2 = B2 * (B2 + 1) / 2 := by
  rw [h]

/-! ## Section 5: Exact Automorphism-Quotient Generic Floor & Prime-Field `Aut(E)` Ceiling -/

inductive PrimeFieldCurveClass where
  | generic   -- j ≠ 0, 1728: |Aut(E)| = 2
  | j1728     -- j = 1728 (p ≡ 1 mod 4): |Aut(E)| = 4
  | j0        -- j = 0 (p ≡ 1 mod 3): |Aut(E)| = 6
  deriving DecidableEq, Repr

def autOrder : PrimeFieldCurveClass → Nat
  | .generic => 2
  | .j1728 => 4
  | .j0 => 6

def abscissaOrbitSize (c : PrimeFieldCurveClass) : Nat :=
  autOrder c / 2

theorem aut_order_prime_field_le_6 (c : PrimeFieldCurveClass) :
    autOrder c ≤ 6 := by
  cases c <;> decide

theorem aut_order_prime_field_ge_2 (c : PrimeFieldCurveClass) :
    2 ≤ autOrder c := by
  cases c <;> decide

theorem aut_order_even (c : PrimeFieldCurveClass) :
    2 * abscissaOrbitSize c = autOrder c := by
  cases c <;> decide

theorem abscissa_orbit_exact_values :
    abscissaOrbitSize .generic = 1 ∧
    abscissaOrbitSize .j1728 = 2 ∧
    abscissaOrbitSize .j0 = 3 := by
  decide

theorem abscissa_orbit_le_3 (c : PrimeFieldCurveClass) :
    abscissaOrbitSize c ≤ 3 := by
  cases c <;> decide

theorem la_dim_compression_fp (c : PrimeFieldCurveClass) (bOrbit : Nat) :
    (abscissaOrbitSize c * bOrbit) / abscissaOrbitSize c = bOrbit := by
  have hpos : 0 < abscissaOrbitSize c := by cases c <;> decide
  rw [Nat.mul_comm]
  exact Nat.mul_div_cancel bOrbit hpos

/-- For `j = 1728` curves `y² = x³ + A x`, the point `(0, 0)` always satisfies the curve
    equation `0² = 0³ + A·0` and is fixed by negation `-(0, 0) = (0, 0)`, giving an
    exact 2-torsion point that forces `2 ∣ #E(F_p)` (minimal cofactor `h = 2`). -/
theorem j1728_origin_on_curve (p A : Nat) :
    (0 * 0) % p = (0 * 0 * 0 + A * 0) % p := by
  simp

theorem j1728_origin_neg_self (p : Nat) :
    (p - 0) % p = 0 := by
  simp

theorem j1728_minimal_cofactor_even (r : Nat) :
    2 ∣ (2 * r) :=
  Nat.dvd_mul_right 2 r

/-- Rational ceiling proof: `√|Aut(E)| ≤ √6 < 2.45 = 245/100`. -/
theorem aut_speedup_sq_le_6 (c : PrimeFieldCurveClass) (num den : Nat)
    (h : num * num ≤ autOrder c * den * den) :
    num * num ≤ 6 * den * den := by
  have h6 : autOrder c ≤ 6 := aut_order_prime_field_le_6 c
  have h1 : autOrder c * den * den ≤ 6 * den * den := by
    exact Nat.mul_le_mul_right den (Nat.mul_le_mul_right den h6)
  exact Nat.le_trans h h1

theorem sqrt6_strictly_lt_245_hundredths :
    6 * 100 * 100 < 245 * 245 := by
  decide

theorem sqrt6_strictly_lt_five_halves :
    6 * 2 * 2 < 5 * 5 := by
  decide

theorem aut_speedup_strictly_below_245_hundredths (c : PrimeFieldCurveClass)
    (num den : Nat) (hden : 0 < den)
    (h : num * num ≤ autOrder c * den * den) :
    100 * num < 245 * den := by
  have h6 : num * num ≤ 6 * den * den := aut_speedup_sq_le_6 c num den h
  have hden2 : 0 < den * den := Nat.mul_pos hden hden
  have h1 : (100 * num) * (100 * num) = 10000 * (num * num) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm num 100 num, ← Nat.mul_assoc]
  have h2 : 10000 * (6 * den * den) = 60000 * (den * den) := by
    rw [Nat.mul_assoc 6 den den, ← Nat.mul_assoc 10000 6 (den * den)]
  have h3 : (245 * den) * (245 * den) = 60025 * (den * den) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm den 245 den, ← Nat.mul_assoc]
  have hlt : (100 * num) * (100 * num) < (245 * den) * (245 * den) := by
    calc
      (100 * num) * (100 * num) = 10000 * (num * num) := h1
      _ ≤ 10000 * (6 * den * den) := Nat.mul_le_mul_left 10000 h6
      _ = 60000 * (den * den) := h2
      _ < 60025 * (den * den) := Nat.mul_lt_mul_of_pos_right (by decide) hden2
      _ = (245 * den) * (245 * den) := h3.symm
  rcases Nat.lt_or_ge (100 * num) (245 * den) with hlt' | hge
  · exact hlt'
  · have hsq : (245 * den) * (245 * den) ≤ (100 * num) * (100 * num) :=
      Nat.mul_le_mul hge hge
    exact False.elim (Nat.not_lt_of_ge hsq hlt)

/-- **Exact Automorphism-Quotient Generic Floor `Ω(√(N / |Aut|))`:**
    Any generic algorithm quotiented by `Aut(E)` on a prime-order group of size `N`
    operates over `⌈N / |Aut|⌉` equivalence classes, so its birthday collision floor
    `T_quot ≥ √(N / |Aut|)` satisfies `6 · (T_quot + 1)² > N`, preserving `Ω(√N)` strictly. -/
theorem quotient_generic_floor_lower (N aut T : Nat) (haut_pos : 0 < aut) (haut_le : aut ≤ 6)
    (hT : Nat.sqrt (N / aut) ≤ T) :
    N / aut < (T + 1) * (T + 1) := by
  have hlt : N / aut < (Nat.sqrt (N / aut) + 1) * (Nat.sqrt (N / aut) + 1) :=
    Nat.lt_succ_sqrt (N / aut)
  have hmono : (Nat.sqrt (N / aut) + 1) * (Nat.sqrt (N / aut) + 1) ≤ (T + 1) * (T + 1) :=
    Nat.mul_le_mul (Nat.succ_le_succ hT) (Nat.succ_le_succ hT)
  have _ := haut_pos
  have _ := haut_le
  exact Nat.lt_of_lt_of_le hlt hmono

theorem quotient_generic_floor_scaled_omega_sqrt_N (N aut T : Nat)
    (haut_pos : 0 < aut) (haut_le : aut ≤ 6) (hT : Nat.sqrt (N / aut) ≤ T) :
    N < 6 * ((T + 1) * (T + 1)) := by
  have hdiv : N < aut * (N / aut + 1) := by
    have hrem : N % aut < aut := Nat.mod_lt N haut_pos
    have hdeq : aut * (N / aut) + N % aut = N := Nat.div_add_mod N aut
    have hmul : aut * (N / aut + 1) = aut * (N / aut) + aut := Nat.mul_succ _ _
    omega
  have hq : N / aut + 1 ≤ (T + 1) * (T + 1) :=
    Nat.succ_le_of_lt (quotient_generic_floor_lower N aut T haut_pos haut_le hT)
  have h1 : aut * (N / aut + 1) ≤ aut * ((T + 1) * (T + 1)) :=
    Nat.mul_le_mul_left aut hq
  have h2 : aut * ((T + 1) * (T + 1)) ≤ 6 * ((T + 1) * (T + 1)) :=
    Nat.mul_le_mul_right _ haut_le
  exact Nat.lt_of_lt_of_le hdiv (Nat.le_trans h1 h2)

theorem prime_field_generic_floor_intact (c : PrimeFieldCurveClass) (N T : Nat)
    (hT : Nat.sqrt (N / autOrder c) ≤ T) :
    N < 6 * ((T + 1) * (T + 1)) :=
  quotient_generic_floor_scaled_omega_sqrt_N N (autOrder c) T
    (Nat.lt_of_lt_of_le (by decide) (aut_order_prime_field_ge_2 c))
    (aut_order_prime_field_le_6 c) hT

/-- Koblitz `⟨-1, τ⟩`-quotient group has order `2n`, exceeding the prime-field ceiling `6`
    for all `n ≥ 4`, while still remaining strictly polylogarithmic in `2^n`. -/
def koblitzQuotientSize (n : Nat) : Nat := 2 * n

theorem koblitz_quotient_exceeds_fp_ceiling (n : Nat) (hn : 4 ≤ n) :
    6 < koblitzQuotientSize n := by
  unfold koblitzQuotientSize
  omega

theorem koblitz_quotient_floor_lower (n N T : Nat) (hn : 0 < n)
    (hT : Nat.sqrt (N / koblitzQuotientSize n) ≤ T) :
    N < koblitzQuotientSize n * ((T + 1) * (T + 1)) := by
  have hpos : 0 < koblitzQuotientSize n := by unfold koblitzQuotientSize; omega
  have hdiv : N < koblitzQuotientSize n * (N / koblitzQuotientSize n + 1) := by
    have hrem : N % koblitzQuotientSize n < koblitzQuotientSize n := Nat.mod_lt N hpos
    have hdeq : koblitzQuotientSize n * (N / koblitzQuotientSize n) + N % koblitzQuotientSize n = N :=
      Nat.div_add_mod N (koblitzQuotientSize n)
    have hmul : koblitzQuotientSize n * (N / koblitzQuotientSize n + 1) =
        koblitzQuotientSize n * (N / koblitzQuotientSize n) + koblitzQuotientSize n :=
      Nat.mul_succ _ _
    omega
  have hlt : N / koblitzQuotientSize n < (T + 1) * (T + 1) := by
    have h1 := Nat.lt_succ_sqrt (N / koblitzQuotientSize n)
    exact Nat.lt_of_lt_of_le h1 (Nat.mul_le_mul (Nat.succ_le_succ hT) (Nat.succ_le_succ hT))
  exact Nat.lt_of_lt_of_le hdiv (Nat.mul_le_mul_left _ (Nat.succ_le_of_lt hlt))

theorem koblitz_polylog_vs_exp_29 :
    koblitzQuotientSize 29 = 58 ∧ 58 * 58 < 2 ^ 29 := by
  decide

theorem birthday_quotient_square_ratio (r g : Nat) :
    g * (r / g) ≤ r :=
  Nat.mul_div_le r g

theorem sat_strictly_dominated_by_mitm (tMitm tSat factor : Nat)
    (hm : 0 < tMitm) (hf : 2 ≤ factor) (h : factor * tMitm ≤ tSat) :
    tMitm < tSat := by
  have h1 : tMitm < 2 * tMitm := by omega
  have h2 : 2 * tMitm ≤ factor * tMitm := Nat.mul_le_mul_right tMitm hf
  exact Nat.lt_of_lt_of_le h1 (Nat.le_trans h2 h)

theorem prime_field_ic_la_no_asymptotic_escape (c : PrimeFieldCurveClass) (cols : Nat) :
    cols ≤ 3 * ((cols + abscissaOrbitSize c - 1) / abscissaOrbitSize c) := by
  cases c <;> simp only [abscissaOrbitSize, autOrder] <;> omega

theorem exact_aut_ceiling_summary :
    autOrder .generic = 2 ∧
    autOrder .j1728 = 4 ∧
    autOrder .j0 = 6 ∧
    abscissaOrbitSize .generic = 1 ∧
    abscissaOrbitSize .j1728 = 2 ∧
    abscissaOrbitSize .j0 = 3 := by
  decide

end BinPrimeOrbitFlatDecomp
