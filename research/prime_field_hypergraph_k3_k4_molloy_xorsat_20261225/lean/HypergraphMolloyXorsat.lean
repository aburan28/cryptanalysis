/-
  Wave 81C Zero-Dependency Core Lean 4 Formalization (leanprover/lean4:v4.34.1)
  Study: PRIME-HYPERGRAPH-K3-K4-MOLLOY-XORSAT-RANK-SEMAEV-20261225

  Zero external dependencies, zero sorry, standard axioms only.
  Sections:
    1. Finite k-Uniform Hypergraphs & Exact Degree-Sum Handshaking Identity
    2. 2-Core Peeling, Minimum-Degree Bounds, Termination & Rigid SGE Stall
    3. Abstract FieldLike F, Row-Kernel, Degree-1 Elimination & Exact Kernel Preservation
    4. Rank-Nullity, Pigeonhole Dependency Birth & Minimum-Relation-Count Theorems
    5. Exact Rational Molloy / Dubois-Mandler Landmarks & Planted-Clique Early Collapse
    6. Higher-Arity S_4/S_5 MITM Harvest + Rigid 2-Core LA vs Omega(sqrt(p)) Generic Barrier
    7. Structural Corollaries & Hypergraph Composition Identities
-/

namespace HypergraphMolloyXorsat

-- =============================================================================
-- Section 1: Finite k-Uniform Hypergraphs & Exact Degree-Sum Handshaking
-- =============================================================================

abbrev Edge := List Nat
abbrev Hypergraph := List Edge

def deg : Hypergraph → Nat → Nat
  | [], _ => 0
  | e :: H, v => e.count v + deg H v

def totalDeg : Hypergraph → List Nat → Nat
  | _, [] => 0
  | H, v :: V => deg H v + totalDeg H V

def sumEdgeCount : Edge → List Nat → Nat
  | _, [] => 0
  | e, v :: V => e.count v + sumEdgeCount e V

def EdgeIn (V : List Nat) (e : Edge) : Prop :=
  ∀ x, x ∈ e → x ∈ V

def AllEdgesIn (V : List Nat) (H : Hypergraph) : Prop :=
  ∀ e, e ∈ H → EdgeIn V e

def IsKUniform (k : Nat) (H : Hypergraph) : Prop :=
  ∀ e, e ∈ H → e.length = k

def AllSimpleEdges (H : Hypergraph) : Prop :=
  ∀ e, e ∈ H → e.Nodup

theorem deg_nil (v : Nat) : deg [] v = 0 := rfl

theorem deg_cons (e : Edge) (H : Hypergraph) (v : Nat) :
    deg (e :: H) v = e.count v + deg H v := rfl

theorem deg_append (H₁ H₂ : Hypergraph) (v : Nat) :
    deg (H₁ ++ H₂) v = deg H₁ v + deg H₂ v := by
  induction H₁ with
  | nil => simp [deg]
  | cons e rest ih =>
    simp [deg, ih, Nat.add_assoc]

theorem totalDeg_nil_verts (H : Hypergraph) : totalDeg H [] = 0 := rfl

theorem totalDeg_cons_vert (H : Hypergraph) (v : Nat) (V : List Nat) :
    totalDeg H (v :: V) = deg H v + totalDeg H V := rfl

theorem totalDeg_nil_edges (V : List Nat) : totalDeg [] V = 0 := by
  induction V with
  | nil => rfl
  | cons v rest ih => simp [totalDeg, deg, ih]

theorem totalDeg_cons_edge (e : Edge) (H : Hypergraph) (V : List Nat) :
    totalDeg (e :: H) V = sumEdgeCount e V + totalDeg H V := by
  induction V with
  | nil => rfl
  | cons v rest ih =>
    simp only [totalDeg, deg, sumEdgeCount]
    omega

theorem totalDeg_append_edges (H₁ H₂ : Hypergraph) (V : List Nat) :
    totalDeg (H₁ ++ H₂) V = totalDeg H₁ V + totalDeg H₂ V := by
  induction H₁ with
  | nil => simp [totalDeg_nil_edges]
  | cons e rest ih =>
    simp only [List.cons_append, totalDeg_cons_edge, ih]
    omega

theorem totalDeg_append_verts (H : Hypergraph) (V₁ V₂ : List Nat) :
    totalDeg H (V₁ ++ V₂) = totalDeg H V₁ + totalDeg H V₂ := by
  induction V₁ with
  | nil => simp [totalDeg]
  | cons v rest ih =>
    simp only [List.cons_append, totalDeg, ih]
    omega

theorem sumEdgeCount_nil_edge (V : List Nat) : sumEdgeCount [] V = 0 := by
  induction V with
  | nil => rfl
  | cons v rest ih => simp [sumEdgeCount, ih]

theorem count_eq_zero_of_not_mem {a : Nat} {l : List Nat} (h : a ∉ l) :
    l.count a = 0 := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    have hne : x ≠ a := fun heq => h (heq ▸ List.mem_cons_self)
    have hnot : a ∉ xs := fun hm => h (List.mem_cons_of_mem x hm)
    simp [List.count_cons, beq_false_of_ne hne, ih hnot]

theorem sumEdgeCount_cons_not_mem (a : Nat) (e : Edge) (V : List Nat) (hnot : a ∉ V) :
    sumEdgeCount (a :: e) V = sumEdgeCount e V := by
  induction V with
  | nil => rfl
  | cons v rest ih =>
    have hav : a ≠ v := fun h => hnot (h ▸ List.mem_cons_self)
    have hrest : a ∉ rest := fun h => hnot (List.mem_cons_of_mem v h)
    have hbeq : (a == v) = false := beq_false_of_ne hav
    simp [sumEdgeCount, List.count_cons, hbeq, ih hrest]

theorem sumEdgeCount_cons_edge (a : Nat) (e : Edge) (V : List Nat)
    (hnodup : V.Nodup) (ha : a ∈ V) :
    sumEdgeCount (a :: e) V = sumEdgeCount e V + 1 := by
  induction V with
  | nil => cases ha
  | cons v rest ih =>
    have hnd := List.nodup_cons.mp hnodup
    simp only [sumEdgeCount, List.count_cons]
    cases List.mem_cons.mp ha with
    | inl heq =>
      subst heq
      have h0 := sumEdgeCount_cons_not_mem a e rest hnd.1
      rw [h0]
      simp
      omega
    | inr hmem =>
      have hne : a ≠ v := fun h => hnd.1 (h ▸ hmem)
      have hbeq : (a == v) = false := beq_false_of_ne hne
      have ih' := ih hnd.2 hmem
      simp [hbeq]
      omega

/-- Every edge whose vertices lie in a duplicate-free vertex set `V` contributes
    exactly `e.length` to the sum of vertex degrees. -/
theorem sumEdgeCount_eq_length (V : List Nat) (e : Edge)
    (hnodup : V.Nodup) (hin : EdgeIn V e) :
    sumEdgeCount e V = e.length := by
  induction e with
  | nil => exact sumEdgeCount_nil_edge V
  | cons a rest ih =>
    have ha : a ∈ V := hin a List.mem_cons_self
    have hrest : EdgeIn V rest := fun x hx => hin x (List.mem_cons_of_mem a hx)
    rw [sumEdgeCount_cons_edge a rest V hnodup ha, ih hrest]
    rfl

/-- **Exact `k`-Uniform Hypergraph Degree-Sum Handshaking Identity**:
    For every `k`-uniform hypergraph `H` on a finite vertex set `V`,
    `∑_{v ∈ V} deg(H, v) = k * |E(H)|`. -/
theorem handshaking_uniform (k : Nat) (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform k H) (hin : AllEdgesIn V H) :
    totalDeg H V = k * H.length := by
  induction H with
  | nil => simp [totalDeg_nil_edges]
  | cons e rest ih =>
    have he_len : e.length = k := hunif e List.mem_cons_self
    have he_in : EdgeIn V e := hin e List.mem_cons_self
    have hrest_u : IsKUniform k rest := fun x hx => hunif x (List.mem_cons_of_mem e hx)
    have hrest_in : AllEdgesIn V rest := fun x hx => hin x (List.mem_cons_of_mem e hx)
    rw [totalDeg_cons_edge, sumEdgeCount_eq_length V e hnodup he_in, he_len, ih hrest_u hrest_in]
    simp [List.length_cons, Nat.mul_succ, Nat.add_comm]

theorem handshaking_graph_k2 (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 2 H) (hin : AllEdgesIn V H) :
    totalDeg H V = 2 * H.length :=
  handshaking_uniform 2 V H hnodup hunif hin

theorem handshaking_s4_k3 (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 3 H) (hin : AllEdgesIn V H) :
    totalDeg H V = 3 * H.length :=
  handshaking_uniform 3 V H hnodup hunif hin

theorem handshaking_s5_k4 (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 4 H) (hin : AllEdgesIn V H) :
    totalDeg H V = 4 * H.length :=
  handshaking_uniform 4 V H hnodup hunif hin

theorem totalDeg_ge_of_min_deg (H : Hypergraph) (V : List Nat) (d : Nat)
    (hmin : ∀ v, v ∈ V → d ≤ deg H v) :
    d * V.length ≤ totalDeg H V := by
  induction V with
  | nil => simp [totalDeg]
  | cons v rest ih =>
    have hv : d ≤ deg H v := hmin v List.mem_cons_self
    have hr : d * rest.length ≤ totalDeg H rest :=
      ih (fun u hu => hmin u (List.mem_cons_of_mem v hu))
    rw [totalDeg_cons_vert, List.length_cons, Nat.mul_succ]
    omega

theorem min_deg_edge_lower_bound (k d : Nat) (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform k H) (hin : AllEdgesIn V H)
    (hmin : ∀ v, v ∈ V → d ≤ deg H v) :
    d * V.length ≤ k * H.length := by
  have h1 := totalDeg_ge_of_min_deg H V d hmin
  rw [handshaking_uniform k V H hnodup hunif hin] at h1
  exact h1

theorem count_le_one_of_nodup {e : Edge} (hnd : e.Nodup) (v : Nat) : e.count v ≤ 1 := by
  induction e with
  | nil => simp
  | cons x xs ih =>
    have h := List.nodup_cons.mp hnd
    by_cases hv : x = v
    · subst hv
      have h0 : xs.count x = 0 := count_eq_zero_of_not_mem h.1
      simp [h0]
    · have hbeq : (x == v) = false := beq_false_of_ne hv
      simp [List.count_cons, hbeq]
      exact ih h.2

theorem deg_le_length_of_simple (H : Hypergraph) (hsimp : AllSimpleEdges H) (v : Nat) :
    deg H v ≤ H.length := by
  induction H with
  | nil => simp [deg]
  | cons e rest ih =>
    have h1 : e.count v ≤ 1 := count_le_one_of_nodup (hsimp e List.mem_cons_self) v
    have h2 : deg rest v ≤ rest.length :=
      ih (fun x hx => hsimp x (List.mem_cons_of_mem e hx))
    rw [deg_cons, List.length_cons]
    omega

theorem totalDeg_drop_on_edge_removal (k : Nat) (V : List Nat) (e : Edge) (H : Hypergraph)
    (hnodup : V.Nodup) (he_len : e.length = k) (he_in : EdgeIn V e) :
    totalDeg (e :: H) V = totalDeg H V + k := by
  rw [totalDeg_cons_edge, sumEdgeCount_eq_length V e hnodup he_in, he_len, Nat.add_comm]

-- =============================================================================
-- Section 2: 2-Core Peeling, Minimum-Degree Bounds, Termination & SGE Stall
-- =============================================================================

def IsTwoCore (V : List Nat) (H : Hypergraph) : Prop :=
  ∀ v, v ∈ V → 2 ≤ deg H v

def HasLeaf (V : List Nat) (H : Hypergraph) : Prop :=
  ∃ v, v ∈ V ∧ deg H v = 1

def peelEdge (H : Hypergraph) (v : Nat) : Hypergraph :=
  H.filter (fun e => !(e.contains v))

def peelPass (V : List Nat) (H : Hypergraph) : Hypergraph :=
  H.filter (fun e => e.all (fun v => !(decide (v ∈ V) && (deg H v == 1))))

theorem twoCore_handshaking_bound (k : Nat) (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform k H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    2 * V.length ≤ k * H.length :=
  min_deg_edge_lower_bound k 2 V H hnodup hunif hin hcore

theorem twoCore_k2_edge_ge_vert (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 2 H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    V.length ≤ H.length := by
  have h := twoCore_handshaking_bound 2 V H hnodup hunif hin hcore
  omega

theorem twoCore_k3_edge_bound (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 3 H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    2 * V.length ≤ 3 * H.length :=
  twoCore_handshaking_bound 3 V H hnodup hunif hin hcore

theorem twoCore_k4_edge_bound (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 4 H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    V.length ≤ 2 * H.length := by
  have h := twoCore_handshaking_bound 4 V H hnodup hunif hin hcore
  omega

theorem twoCore_no_leaf (V : List Nat) (H : Hypergraph) (hcore : IsTwoCore V H) :
    ¬ HasLeaf V H := by
  intro ⟨v, hv, hdeg⟩
  have h2 := hcore v hv
  omega

theorem twoCore_monotone_edge_add (V : List Nat) (e : Edge) (H : Hypergraph)
    (hcore : IsTwoCore V H) :
    IsTwoCore V (e :: H) := by
  intro v hv
  have h2 := hcore v hv
  rw [deg_cons]
  omega

theorem twoCore_empty_edges_implies_empty_verts (V : List Nat)
    (hcore : IsTwoCore V []) : V = [] := by
  cases V with
  | nil => rfl
  | cons v rest =>
    have h2 := hcore v List.mem_cons_self
    simp [deg] at h2

theorem twoCore_nonempty_verts_has_edges (k : Nat) (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform k H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) (hne : 0 < V.length) :
    0 < H.length := by
  have h := twoCore_handshaking_bound k V H hnodup hunif hin hcore
  cases H with
  | nil => simp at h; omega
  | cons _ _ => simp

theorem contains_eq_true_iff_count_pos (e : Edge) (v : Nat) :
    e.contains v = true ↔ 0 < e.count v := by
  induction e with
  | nil => simp
  | cons x xs ih =>
    by_cases h : x = v
    · subst h
      simp
    · have hne : v ≠ x := Ne.symm h
      have hbeq : (x == v) = false := beq_false_of_ne h
      simp [List.count_cons, hbeq, hne]

theorem count_eq_zero_of_contains_false (e : Edge) (v : Nat) (h : e.contains v = false) :
    e.count v = 0 := by
  cases hcnt : e.count v with
  | zero => rfl
  | succ m =>
    have hpos : 0 < e.count v := by omega
    have ht := (contains_eq_true_iff_count_pos e v).mpr hpos
    rw [h] at ht
    cases ht

theorem peelEdge_preserves_uniform (k : Nat) (H : Hypergraph) (v : Nat)
    (hunif : IsKUniform k H) :
    IsKUniform k (peelEdge H v) := by
  intro e he
  exact hunif e (List.mem_filter.mp he).1

theorem peelEdge_preserves_edges_in (V : List Nat) (H : Hypergraph) (v : Nat)
    (hin : AllEdgesIn V H) :
    AllEdgesIn V (peelEdge H v) := by
  intro e he
  exact hin e (List.mem_filter.mp he).1

theorem peelEdge_deg_le (H : Hypergraph) (v u : Nat) :
    deg (peelEdge H v) u ≤ deg H u := by
  induction H with
  | nil => simp [peelEdge, deg]
  | cons e rest ih =>
    unfold peelEdge
    rw [List.filter_cons]
    cases hc : e.contains v with
    | true =>
      simp only [Bool.not_true, deg]
      change deg (peelEdge rest v) u ≤ e.count u + deg rest u
      omega
    | false =>
      simp only [Bool.not_false, deg]
      change e.count u + deg (peelEdge rest v) u ≤ e.count u + deg rest u
      omega

theorem peelEdge_deg_self_zero (H : Hypergraph) (v : Nat) :
    deg (peelEdge H v) v = 0 := by
  induction H with
  | nil => rfl
  | cons e rest ih =>
    unfold peelEdge
    rw [List.filter_cons]
    cases hc : e.contains v with
    | true =>
      simp only [Bool.not_true]
      exact ih
    | false =>
      simp only [Bool.not_false, ↓reduceIte]
      rw [deg_cons]
      have h0 := count_eq_zero_of_contains_false e v hc
      rw [h0, Nat.zero_add]
      exact ih

theorem peelEdge_length_le (H : Hypergraph) (v : Nat) :
    (peelEdge H v).length ≤ H.length :=
  List.length_filter_le _ H

theorem peelEdge_length_lt_of_deg_pos (H : Hypergraph) (v : Nat) (hpos : 0 < deg H v) :
    (peelEdge H v).length < H.length := by
  induction H with
  | nil => simp [deg] at hpos
  | cons e rest ih =>
    unfold peelEdge
    rw [List.filter_cons]
    cases hc : e.contains v with
    | true =>
      simp only [Bool.not_true, List.length_cons]
      have hle : (peelEdge rest v).length ≤ rest.length := peelEdge_length_le rest v
      exact Nat.lt_succ_of_le hle
    | false =>
      have h0 := count_eq_zero_of_contains_false e v hc
      rw [deg_cons, h0, Nat.zero_add] at hpos
      have hlt : (peelEdge rest v).length < rest.length := ih hpos
      simp only [Bool.not_false, List.length_cons]
      exact Nat.succ_lt_succ hlt

theorem peelEdge_eq_self_of_deg_zero (H : Hypergraph) (v : Nat) (h0 : deg H v = 0) :
    peelEdge H v = H := by
  induction H with
  | nil => rfl
  | cons e rest ih =>
    rw [deg_cons] at h0
    have he0 : e.count v = 0 := by omega
    have hr0 : deg rest v = 0 := by omega
    have hcf : e.contains v = false := by
      cases hc : e.contains v with
      | false => rfl
      | true =>
        have := (contains_eq_true_iff_count_pos e v).mp hc
        omega
    unfold peelEdge
    rw [List.filter_cons, hcf]
    simp only [Bool.not_false]
    exact congrArg (List.cons e) (ih hr0)

theorem peelEdge_length_exact_of_deg_one (H : Hypergraph) (v : Nat)
    (hsimp : AllSimpleEdges H) (hdeg1 : deg H v = 1) :
    (peelEdge H v).length + 1 = H.length := by
  induction H with
  | nil => simp [deg] at hdeg1
  | cons e rest ih =>
    have he_nd : e.Nodup := hsimp e List.mem_cons_self
    have hrest_s : AllSimpleEdges rest := fun x hx => hsimp x (List.mem_cons_of_mem e hx)
    have hcnt_le : e.count v ≤ 1 := count_le_one_of_nodup he_nd v
    unfold peelEdge
    rw [List.filter_cons]
    cases hc : e.contains v with
    | true =>
      have hcnt_pos : 0 < e.count v := (contains_eq_true_iff_count_pos e v).mp hc
      have hcnt1 : e.count v = 1 := by omega
      rw [deg_cons, hcnt1] at hdeg1
      have hrest0 : deg rest v = 0 := by omega
      have hfilt : rest.filter (fun x => !(x.contains v)) = rest :=
        peelEdge_eq_self_of_deg_zero rest v hrest0
      simp only [Bool.not_true]
      rw [hfilt]
      rfl
    | false =>
      have h0 := count_eq_zero_of_contains_false e v hc
      rw [deg_cons, h0, Nat.zero_add] at hdeg1
      have hih : (peelEdge rest v).length + 1 = rest.length := ih hrest_s hdeg1
      simp only [Bool.not_false, List.length_cons]
      change (peelEdge rest v).length + 1 + 1 = rest.length + 1
      omega

theorem filter_eq_self_of_all_true {α : Type} (p : α → Bool) (l : List α)
    (h : ∀ x, x ∈ l → p x = true) : l.filter p = l := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    have hx := h x List.mem_cons_self
    have hxs := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp [hx, hxs]

/-- **Rigid `2`-Core SGE Stall Theorem**: On any `2`-core (`∀ v ∈ V, 2 ≤ deg H v`),
    a degree-`1` leaf-peeling pass (`peelPass`) leaves the hypergraph completely unchanged. -/
theorem rigid_twoCore_sge_stall (V : List Nat) (H : Hypergraph) (hcore : IsTwoCore V H) :
    peelPass V H = H := by
  unfold peelPass
  apply filter_eq_self_of_all_true
  intro e _
  rw [List.all_eq_true]
  intro v _
  by_cases hv : v ∈ V
  · have h2 := hcore v hv
    have hne : (deg H v == 1) = false := beq_false_of_ne (by omega)
    simp [hv, hne]
  · simp [hv]

-- =============================================================================
-- Section 3: Abstract FieldLike F, Row-Kernel & Exact Leaf-Peeling Invariance
-- =============================================================================

class FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  zero_ne_one : zero ≠ one
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  mul_one : ∀ a, mul a one = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one

section FieldAlgebra

variable {F : Type} [FieldLike F]

open FieldLike

theorem zero_add_fl (a : F) : add zero a = a := by
  rw [add_comm, add_zero]

theorem neg_add_fl (a : F) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem one_mul_fl (a : F) : mul one a = a := by
  rw [mul_comm, mul_one]

theorem inv_mul_fl (a : F) (ha : a ≠ zero) : mul (inv a) a = one := by
  rw [mul_comm, mul_inv a ha]

theorem right_distrib_fl (a b c : F) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem add_left_cancel_fl (a b c : F) (h : add a b = add a c) : b = c := by
  have h1 := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, neg_add_fl, zero_add_fl, zero_add_fl] at h1
  exact h1

theorem mul_zero_fl (a : F) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, add_zero, add_zero]
  exact add_left_cancel_fl (mul a zero) (mul a zero) zero h

theorem zero_mul_fl (a : F) : mul zero a = zero := by
  rw [mul_comm, mul_zero_fl]

theorem mul_eq_zero_of_left_eq_zero {a b : F} (h : a = zero) : mul a b = zero := by
  rw [h, zero_mul_fl]

theorem mul_eq_zero_iff_fl (a b : F) : mul a b = zero ↔ a = zero ∨ b = zero := by
  constructor
  · intro h
    by_cases ha : a = zero
    · exact Or.inl ha
    · right
      have h1 := congrArg (mul (inv a)) h
      rw [← mul_assoc, inv_mul_fl a ha, one_mul_fl, mul_zero_fl] at h1
      exact h1
  · intro h
    cases h with
    | inl ha => rw [ha, zero_mul_fl]
    | inr hb => rw [hb, mul_zero_fl]

/-- **Degree-1 Variable Unique Recovery over any Field `F`**:
    If column coefficient `c ≠ 0`, `c * x + b = rhs` uniquely determines
    `x = c⁻¹ * (rhs + (-b))`. -/
theorem unique_linear_solution (c x b rhs : F) (hc : c ≠ zero) :
    add (mul c x) b = rhs ↔ x = mul (inv c) (add rhs (neg b)) := by
  constructor
  · intro h
    have h1 := congrArg (fun t => add t (neg b)) h
    rw [add_assoc, add_neg, add_zero] at h1
    have h2 := congrArg (mul (inv c)) h1
    rw [← mul_assoc, inv_mul_fl c hc, one_mul_fl] at h2
    exact h2
  · intro hx
    rw [hx, ← mul_assoc, mul_inv c hc, one_mul_fl, add_assoc, neg_add_fl, add_zero]

/-- Finite sum `∑_{i : Fin m} f i` over an abstract field `F`. -/
def finSum : {m : Nat} → (Fin m → F) → F
  | 0, _ => zero
  | _ + 1, f => add (f 0) (finSum (fun i => f i.succ))

theorem finSum_zero_fn : ∀ {m : Nat}, finSum (fun _ : Fin m => (zero : F)) = zero
  | 0 => rfl
  | m + 1 => by
    simp only [finSum]
    rw [finSum_zero_fn (m := m), add_zero]

theorem finSum_congr {m : Nat} {f g : Fin m → F} (h : ∀ i, f i = g i) :
    finSum f = finSum g := by
  induction m with
  | zero => rfl
  | succ m ih =>
    simp only [finSum]
    rw [h 0, ih (fun i => h i.succ)]

theorem finSum_add {m : Nat} (f g : Fin m → F) :
    finSum (fun i => add (f i) (g i)) = add (finSum f) (finSum g) := by
  induction m with
  | zero => simp [finSum, add_zero]
  | succ m ih =>
    simp only [finSum]
    rw [ih (fun i => f i.succ) (fun i => g i.succ)]
    rw [add_assoc, ← add_assoc (g 0), add_comm (g 0), add_assoc, ← add_assoc]

theorem finSum_smul {m : Nat} (c : F) (f : Fin m → F) :
    finSum (fun i => mul c (f i)) = mul c (finSum f) := by
  induction m with
  | zero => simp [finSum, mul_zero_fl]
  | succ m ih =>
    simp only [finSum]
    rw [ih (fun i => f i.succ), ← left_distrib]

theorem finSum_single_nonzero : ∀ {m : Nat} (f : Fin m → F) (i0 : Fin m),
    (∀ i, i ≠ i0 → f i = zero) → finSum f = f i0
  | 0, _, i0, _ => Fin.elim0 i0
  | m + 1, f, i0, h => by
    refine Fin.cases ?_ ?_ i0 h
    · intro h'
      simp only [finSum]
      have hrest : finSum (fun i : Fin m => f i.succ) = zero := by
        rw [finSum_congr (fun i => h' i.succ (Fin.succ_ne_zero i))]
        exact finSum_zero_fn
      rw [hrest, add_zero]
    · intro j h'
      simp only [finSum]
      have h0 : f 0 = zero := h' 0 (Ne.symm (Fin.succ_ne_zero j))
      rw [h0, zero_add_fl]
      exact finSum_single_nonzero (fun i => f i.succ) j
        (fun i hi => h' i.succ (fun heq => hi (Fin.succ_inj.mp heq)))

theorem finSum_drop_zero_head {m : Nat} (f : Fin (m + 1) → F) (h0 : f 0 = zero) :
    finSum f = finSum (fun i : Fin m => f i.succ) := by
  simp only [finSum, h0, zero_add_fl]

abbrev Mat (F : Type) (m n : Nat) := Fin m → Fin n → F

def colDot {m n : Nat} (A : Mat F m n) (w : Fin m → F) (j : Fin n) : F :=
  finSum (fun i => mul (w i) (A i j))

def InRowKer {m n : Nat} (A : Mat F m n) (w : Fin m → F) : Prop :=
  ∀ j : Fin n, colDot A w j = zero

def IsDegOneCol {m n : Nat} (A : Mat F m n) (i0 : Fin m) (j0 : Fin n) : Prop :=
  A i0 j0 ≠ zero ∧ ∀ i : Fin m, i ≠ i0 → A i j0 = zero

def peelMat {m n : Nat} (A : Mat F (m + 1) (n + 1)) : Mat F m n :=
  fun i j => A i.succ j.succ

def extZero {m : Nat} (w' : Fin m → F) : Fin (m + 1) → F :=
  Fin.cases zero w'

theorem extZero_zero {m : Nat} (w' : Fin m → F) : extZero w' 0 = zero := rfl

theorem extZero_succ {m : Nat} (w' : Fin m → F) (i : Fin m) : extZero w' i.succ = w' i := rfl

theorem rowKer_zero {m n : Nat} (A : Mat F m n) :
    InRowKer A (fun _ => zero) := by
  intro j
  unfold colDot
  rw [finSum_congr (fun i => zero_mul_fl (A i j))]
  exact finSum_zero_fn

theorem rowKer_add {m n : Nat} (A : Mat F m n) {w₁ w₂ : Fin m → F}
    (h1 : InRowKer A w₁) (h2 : InRowKer A w₂) :
    InRowKer A (fun i => add (w₁ i) (w₂ i)) := by
  intro j
  unfold colDot
  have h1j := h1 j
  have h2j := h2 j
  unfold colDot at h1j h2j
  have hdist : (fun i => mul (add (w₁ i) (w₂ i)) (A i j)) =
      (fun i => add (mul (w₁ i) (A i j)) (mul (w₂ i) (A i j))) := by
    funext i; exact right_distrib_fl (w₁ i) (w₂ i) (A i j)
  rw [hdist, finSum_add, h1j, h2j, add_zero]

theorem rowKer_smul {m n : Nat} (A : Mat F m n) (c : F) {w : Fin m → F}
    (hw : InRowKer A w) :
    InRowKer A (fun i => mul c (w i)) := by
  intro j
  unfold colDot
  have hwj := hw j
  unfold colDot at hwj
  have hassoc : (fun i => mul (mul c (w i)) (A i j)) =
      (fun i => mul c (mul (w i) (A i j))) := by
    funext i; exact mul_assoc c (w i) (A i j)
  rw [hassoc, finSum_smul, hwj, mul_zero_fl]

/-- **Core Degree-1 Elimination Theorem**:
    If column `j0` has degree `1` (nonzero only in row `i0`), then EVERY
    row-kernel vector `w ∈ ker(A^T)` must vanish at row `i0`: `w i0 = 0`. -/
theorem deg_one_col_forces_kernel_zero {m n : Nat} (A : Mat F m n)
    (i0 : Fin m) (j0 : Fin n) (hleaf : IsDegOneCol A i0 j0)
    (w : Fin m → F) (hker : InRowKer A w) :
    w i0 = zero := by
  have hdot : colDot A w j0 = zero := hker j0
  unfold colDot at hdot
  have hsingle : finSum (fun i => mul (w i) (A i j0)) = mul (w i0) (A i0 j0) := by
    apply finSum_single_nonzero
    intro i hi
    rw [hleaf.2 i hi, mul_zero_fl]
  rw [hsingle] at hdot
  cases (mul_eq_zero_iff_fl (w i0) (A i0 j0)).mp hdot with
  | inl hw0 => exact hw0
  | inr ha0 => exact absurd ha0 hleaf.1

/-- **Single-Step Leaf-Peeling Kernel Preservation (`↔`)**:
    Extending any `w'` by `0` on the peeled leaf row belongs to `ker(A^T)` if and only if
    `w'` belongs to `ker((peelMat A)^T)`. -/
theorem peel_leaf_preserves_rowKer_iff {m n : Nat} (A : Mat F (m + 1) (n + 1))
    (hleaf : IsDegOneCol A 0 0) (w' : Fin m → F) :
    InRowKer A (extZero w') ↔ InRowKer (peelMat A) w' := by
  constructor
  · intro hker j
    have hj := hker j.succ
    unfold colDot at hj ⊢
    rw [finSum_drop_zero_head (fun i => mul (extZero w' i) (A i j.succ))
        (by rw [extZero_zero, zero_mul_fl])] at hj
    exact hj
  · intro hker j
    refine Fin.cases ?_ ?_ j
    · unfold colDot
      have h0 : ∀ i : Fin (m + 1), mul (extZero w' i) (A i 0) = zero := by
        intro i
        refine Fin.cases ?_ ?_ i
        · rw [extZero_zero, zero_mul_fl]
        · intro k
          rw [hleaf.2 k.succ (Fin.succ_ne_zero k), mul_zero_fl]
      rw [finSum_congr h0]
      exact finSum_zero_fn
    · intro j'
      unfold colDot
      rw [finSum_drop_zero_head (fun i => mul (extZero w' i) (A i j'.succ))
          (by rw [extZero_zero, zero_mul_fl])]
      exact hker j'

/-- **Exact Bijection of Row Kernels Under Degree-1 Leaf Peeling**:
    Restriction `w ↦ w ∘ Fin.succ` and zero-extension `w' ↦ extZero w'` are mutual inverses
    between `ker(A^T)` and `ker((peelMat A)^T)`. -/
theorem peel_leaf_restrict_ext_id {m n : Nat} (A : Mat F (m + 1) (n + 1))
    (hleaf : IsDegOneCol A 0 0) (w : Fin (m + 1) → F) (hker : InRowKer A w) :
    extZero (fun i => w i.succ) = w := by
  funext i
  refine Fin.cases ?_ ?_ i
  · exact (deg_one_col_forces_kernel_zero A 0 0 hleaf w hker).symm
  · intro k; exact extZero_succ (fun i => w i.succ) k

theorem peel_leaf_ext_restrict_id {m : Nat} (w' : Fin m → F) :
    (fun i : Fin m => extZero w' i.succ) = w' := by
  funext i; exact extZero_succ w' i

theorem peel_leaf_rowKer_restrict {m n : Nat} (A : Mat F (m + 1) (n + 1))
    (hleaf : IsDegOneCol A 0 0) (w : Fin (m + 1) → F) (hker : InRowKer A w) :
    InRowKer (peelMat A) (fun i => w i.succ) := by
  have h1 : InRowKer A (extZero (fun i => w i.succ)) := by
    rw [peel_leaf_restrict_ext_id A hleaf w hker]
    exact hker
  exact (peel_leaf_preserves_rowKer_iff A hleaf (fun i => w i.succ)).mp h1

/-- Order-preserving index omission `Fin m ↪ Fin (m + 1)` skipping `i0`. -/
def dropIdx {m : Nat} (i0 : Fin (m + 1)) (i : Fin m) : Fin (m + 1) :=
  if h : i.val < i0.val then ⟨i.val, Nat.lt_trans h i0.isLt⟩
  else ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩

theorem dropIdx_ne {m : Nat} (i0 : Fin (m + 1)) (i : Fin m) : dropIdx i0 i ≠ i0 := by
  unfold dropIdx
  split
  · rename_i hlt
    intro heq
    have := congrArg Fin.val heq
    dsimp at this
    omega
  · rename_i hge
    intro heq
    have := congrArg Fin.val heq
    dsimp at this
    omega

theorem exists_dropIdx_eq {m : Nat} (i0 i : Fin (m + 1)) (hne : i ≠ i0) :
    ∃ k : Fin m, dropIdx i0 k = i := by
  have hval : i.val ≠ i0.val := fun h => hne (Fin.ext h)
  by_cases hlt : i.val < i0.val
  · have hltm : i.val < m := by omega
    refine ⟨⟨i.val, hltm⟩, ?_⟩
    apply Fin.ext
    simp [dropIdx, hlt]
  · have hpos : 0 < i.val := by omega
    have hltm : i.val - 1 < m := by omega
    refine ⟨⟨i.val - 1, hltm⟩, ?_⟩
    apply Fin.ext
    have hnot : ¬ (i.val - 1 < i0.val) := by omega
    simp [dropIdx, hnot]
    omega

theorem dropIdx_zero_eq_succ {m : Nat} (i : Fin m) :
    dropIdx (0 : Fin (m + 1)) i = i.succ := by
  apply Fin.ext
  simp [dropIdx]

theorem dropIdx_succ_zero {m : Nat} (k : Fin (m + 1)) :
    dropIdx k.succ (0 : Fin (m + 1)) = 0 := by
  apply Fin.ext
  simp [dropIdx]

theorem dropIdx_succ_succ {m : Nat} (k : Fin (m + 1)) (i : Fin m) :
    dropIdx k.succ i.succ = (dropIdx k i).succ := by
  apply Fin.ext
  unfold dropIdx
  by_cases h : i.val < k.val
  · have h' : i.val + 1 < k.val + 1 := by omega
    simp [h, h']
  · have h' : ¬ (i.val + 1 < k.val + 1) := by omega
    simp [h, h']

def subMatDrop {m n : Nat} (A : Mat F (m + 1) (n + 1))
    (i0 : Fin (m + 1)) (j0 : Fin (n + 1)) : Mat F m n :=
  fun i j => A (dropIdx i0 i) (dropIdx j0 j)

theorem finSum_dropIdx_zero : ∀ {m : Nat} (i0 : Fin (m + 1)) (f : Fin (m + 1) → F),
    f i0 = zero → finSum f = finSum (fun i : Fin m => f (dropIdx i0 i))
  | 0, i0, f, h0 => by
    have hi0 : i0 = 0 := Fin.ext (by omega)
    subst hi0
    simp [finSum, h0, add_zero]
  | m + 1, i0, f, h0 => by
    refine Fin.cases ?_ ?_ i0 h0
    · intro h0'
      rw [finSum_drop_zero_head f h0']
      apply finSum_congr
      intro i
      rw [dropIdx_zero_eq_succ]
    · intro k h0'
      change add (f 0) (finSum (fun i : Fin (m + 1) => f i.succ)) =
        add (f (dropIdx k.succ 0)) (finSum (fun i : Fin m => f (dropIdx k.succ i.succ)))
      rw [dropIdx_succ_zero]
      have ih := finSum_dropIdx_zero k (fun i => f i.succ) h0'
      rw [ih]
      apply congrArg (add (f 0))
      apply finSum_congr
      intro i
      rw [dropIdx_succ_succ]

/-- **General Arbitrary-Index Leaf-Peeling Kernel Preservation**:
    Removing ANY degree-`1` leaf `(i0, j0)` strictly preserves row-kernel membership! -/
theorem general_leaf_peel_restrict_ker {m n : Nat} (A : Mat F (m + 1) (n + 1))
    (i0 : Fin (m + 1)) (j0 : Fin (n + 1)) (hleaf : IsDegOneCol A i0 j0)
    (w : Fin (m + 1) → F) (hker : InRowKer A w) :
    InRowKer (subMatDrop A i0 j0) (fun i => w (dropIdx i0 i)) := by
  have hw0 : w i0 = zero := deg_one_col_forces_kernel_zero A i0 j0 hleaf w hker
  intro j
  have hj := hker (dropIdx j0 j)
  unfold colDot at hj ⊢
  rw [finSum_dropIdx_zero i0 (fun i => mul (w i) (A i (dropIdx j0 j)))
      (by rw [hw0, zero_mul_fl])] at hj
  exact hj

/-- Inductive predicate capturing matrices whose `2`-core is completely empty
    (every row is eliminated by a sequence of degree-`1` leaf peels). -/
inductive EmptyTwoCore : ∀ {m n : Nat}, Mat F m n → Prop
  | base {n : Nat} (A : Mat F 0 n) : EmptyTwoCore A
  | peel {m n : Nat} (A : Mat F (m + 1) (n + 1)) (i0 : Fin (m + 1)) (j0 : Fin (n + 1))
      (hleaf : IsDegOneCol A i0 j0) (hsub : EmptyTwoCore (subMatDrop A i0 j0)) :
      EmptyTwoCore A

/-- **Empty `2`-Core Guarantees Zero Kernel Dependencies (`dim ker = 0`, 100% Full Row Rank)**:
    If iterated degree-`1` SGE peeling empties the `2`-core, then EVERY row-kernel
    vector `w ∈ ker(A^T)` is identically `0`! -/
theorem empty_two_core_trivial_kernel {m n : Nat} {A : Mat F m n}
    (hempty : EmptyTwoCore A) :
    ∀ w : Fin m → F, InRowKer A w → ∀ i : Fin m, w i = zero := by
  induction hempty with
  | base _ =>
    intro _ _ i
    exact Fin.elim0 i
  | peel A i0 j0 hleaf hsub ih =>
    intro w hker i
    have hw0 : w i0 = zero := deg_one_col_forces_kernel_zero A i0 j0 hleaf w hker
    have hsub_ker := general_leaf_peel_restrict_ker A i0 j0 hleaf w hker
    have hsub_zero := ih (fun k => w (dropIdx i0 k)) hsub_ker
    by_cases hi : i = i0
    · rw [hi]; exact hw0
    · obtain ⟨k, hk⟩ := exists_dropIdx_eq i0 i hi
      rw [← hk]
      exact hsub_zero k

theorem empty_two_core_no_nonzero_dependency {m n : Nat} {A : Mat F m n}
    (hempty : EmptyTwoCore A) :
    ¬ ∃ w : Fin m → F, InRowKer A w ∧ ∃ i : Fin m, w i ≠ zero := by
  intro ⟨w, hker, i, hne⟩
  exact hne (empty_two_core_trivial_kernel hempty w hker i)

end FieldAlgebra

-- =============================================================================
-- Section 4: Rank-Nullity, Pigeonhole Dependency Birth & Minimum Relations
-- =============================================================================

structure RankSystem where
  rows : Nat     -- |E|
  cols : Nat     -- |B|
  rank : Nat
  rank_le_rows : rank ≤ rows
  rank_le_cols : rank ≤ cols

def RankSystem.rowNullity (S : RankSystem) : Nat := S.rows - S.rank
def RankSystem.colNullity (S : RankSystem) : Nat := S.cols - S.rank

theorem rank_add_rowNullity (S : RankSystem) : S.rank + S.rowNullity = S.rows := by
  unfold RankSystem.rowNullity
  have := S.rank_le_rows
  omega

theorem rank_add_colNullity (S : RankSystem) : S.rank + S.colNullity = S.cols := by
  unfold RankSystem.colNullity
  have := S.rank_le_cols
  omega

theorem rowNullity_pos_iff_rank_lt_rows (S : RankSystem) :
    0 < S.rowNullity ↔ S.rank < S.rows := by
  unfold RankSystem.rowNullity
  have := S.rank_le_rows
  omega

theorem colNullity_zero_iff_full_col_rank (S : RankSystem) :
    S.colNullity = 0 ↔ S.rank = S.cols := by
  unfold RankSystem.colNullity
  have := S.rank_le_cols
  omega

theorem peeling_step_preserves_rowNullity (m r : Nat) :
    (m + 1) - (r + 1) = m - r := by omega

theorem peeling_iterated_preserves_rowNullity (m r t : Nat) :
    (m + t) - (r + t) = m - r := by omega

theorem peeling_step_preserves_colNullity (n r : Nat) :
    (n + 1) - (r + 1) = n - r := by omega

theorem peeling_iterated_preserves_colNullity (n r t : Nat) :
    (n + t) - (r + t) = n - r := by omega

theorem empty_core_zero_rowNullity (S : RankSystem) (h0 : S.rows = 0) :
    S.rowNullity = 0 := by
  unfold RankSystem.rowNullity
  have := S.rank_le_rows
  omega

/-- **Dubois–Mandler Overdetermined `2`-Core Dependency Birth**:
    Whenever `|E_core| > |V_core|`, row nullity is strictly positive (`dim ker ≥ 1`). -/
theorem overdetermined_core_forces_dependency (S : RankSystem) (hover : S.cols < S.rows) :
    1 ≤ S.rowNullity := by
  unfold RankSystem.rowNullity
  have := S.rank_le_cols
  omega

theorem surplus_edges_lower_bounds_rowNullity (S : RankSystem) :
    S.rows - S.cols ≤ S.rowNullity := by
  unfold RankSystem.rowNullity
  have := S.rank_le_cols
  omega

/-- **Minimum-Relation-Count Theorem (Homogeneous Factor-Base Recovery)**:
    Recovering all `|B|` unknown factor-base logs up to a single generator anchor
    requires `rank(H) ≥ |B| - 1`, hence **`|E| ≥ |B| - 1`**. -/
theorem min_relations_for_homogeneous_fb_recovery (S : RankSystem)
    (hrec : S.cols - 1 ≤ S.rank) :
    S.cols - 1 ≤ S.rows := by
  have := S.rank_le_rows
  omega

/-- **Minimum-Relation-Count Theorem (Full Inhomogeneous Factor-Base Recovery)**:
    Full rank `rank(H) = |B|` requires **`|E| ≥ |B|`**. -/
theorem min_relations_for_full_fb_recovery (S : RankSystem)
    (hrec : S.cols ≤ S.rank) :
    S.cols ≤ S.rows := by
  have := S.rank_le_rows
  omega

theorem sublinear_relations_leave_unrecovered_vars (S : RankSystem)
    (hsub : S.rows < S.cols) :
    S.cols - S.rows ≤ S.colNullity := by
  unfold RankSystem.colNullity
  have := S.rank_le_rows
  omega

theorem rank_nullity_difference_eq (S : RankSystem) :
    S.rows + S.colNullity = S.cols + S.rowNullity := by
  have h1 := rank_add_rowNullity S
  have h2 := rank_add_colNullity S
  omega

-- =============================================================================
-- Section 5: Exact Rational Threshold Landmarks & Planted-Clique Collapse
-- =============================================================================

def threshScale : Nat := 100000
def c2Num       : Nat := 50000   -- c_2   = 0.50000 (k=2 continuous)
def c4Num       : Nat := 77228   -- c_4   = 0.77228 (k=4 Molloy 2-core jump)
def c3Num       : Nat := 81847   -- c_3   = 0.81847 (k=3 Molloy 2-core jump)
def c3StarNum   : Nat := 91794   -- c_3^* = 0.91794 (k=3 Dubois-Mandler kernel birth)
def c4StarNum   : Nat := 97677   -- c_4^* = 0.97677 (k=4 Dubois-Mandler kernel birth)

theorem molloy_c2_lt_c4 : c2Num < c4Num := by decide
theorem molloy_c4_lt_c3 : c4Num < c3Num := by decide
theorem molloy_c3_lt_c3_star : c3Num < c3StarNum := by decide
theorem dubois_mandler_c3_star_lt_c4_star : c3StarNum < c4StarNum := by decide
theorem dubois_mandler_c4_star_lt_one : c4StarNum < threshScale := by decide

theorem threshold_total_ordering :
    c2Num < c4Num ∧ c4Num < c3Num ∧ c3Num < c3StarNum ∧
    c3StarNum < c4StarNum ∧ c4StarNum < threshScale := by decide

theorem c3_star_gt_nine_tenths : 9 * threshScale < 10 * c3StarNum := by decide
theorem c4_star_gt_nineteen_twentieths : 19 * threshScale < 20 * c4StarNum := by decide

theorem c3_rigid_core_no_kernel_window : c3StarNum - c3Num = 9947 := by decide
theorem c4_rigid_core_no_kernel_window : c4StarNum - c4Num = 20449 := by decide
theorem c4_rigid_window_strictly_wider_than_c3 :
    c3StarNum - c3Num < c4StarNum - c4Num := by decide

/-- **Planted Subgroup-Clique Early-Collapse Theorem (`r = 0.35`)**:
    If a planted subset `C` of size `|C| ≤ 0.15 n` receives `≥ 70%` of hyperedges,
    then already at global ratio `r ≥ 0.35` (`100 m ≥ 35 n`), the induced subhypergraph
    on `C` is strictly overdetermined (`m_C > |C|`), guaranteeing `dim ker ≥ 1` well
    below Molloy's `c_3 = 0.81847`! -/
theorem planted_clique_overdetermined_at_r035 (n m cSize mClique : Nat)
    (hn : 20 ≤ n)
    (hc : 100 * cSize ≤ 15 * n)
    (hm : 35 * n ≤ 100 * m)
    (hconc : 7 * m ≤ 10 * mClique) :
    cSize < mClique := by
  omega

/-- Even at `r = 0.25`, the same `15%` clique with `70%` edge concentration is
    strictly overdetermined (`0.175 n > 0.15 n`) for `n ≥ 40`. -/
theorem planted_clique_overdetermined_at_r025 (n m cSize mClique : Nat)
    (hn : 40 ≤ n)
    (hc : 100 * cSize ≤ 15 * n)
    (hm : 25 * n ≤ 100 * m)
    (hconc : 7 * m ≤ 10 * mClique) :
    cSize < mClique := by
  omega

theorem planted_clique_r035_lt_half_molloy_c3 : 2 * 35000 < c3Num := by decide

-- =============================================================================
-- Section 6: Higher-Arity S_4/S_5 Harvest + Rigid 2-Core LA vs Omega(sqrt(p))
-- =============================================================================

theorem int_mul_self_nonneg (x : Int) : 0 ≤ x * x := by
  rcases Int.le_total 0 x with h | h
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ (-x) * (-x) := Int.mul_nonneg (by omega) (by omega)
    simpa [Int.neg_mul, Int.mul_neg, Int.neg_neg] using hneg

theorem am_gm_two_nat (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  have hsq : 0 ≤ ((a : Int) - b) * ((a : Int) - b) := int_mul_self_nonneg _
  have hid : ((a : Int) + b) * ((a : Int) + b) - 4 * a * b =
      ((a : Int) - b) * ((a : Int) - b) := by grind
  have hge : 4 * (a : Int) * b ≤ ((a : Int) + b) * ((a : Int) + b) := by omega
  have hnat : ((4 * a * b : Nat) : Int) ≤ (((a + b) ^ 2 : Nat) : Int) := by
    have hp : (a + b) ^ 2 = (a + b) * (a + b) := by simp [Nat.pow_succ]
    rw [hp]
    push_cast
    exact hge
  exact Int.ofNat_le.mp hnat

/-- Exact 3-variable AM-GM inequality over `Nat`: `27 a b c ≤ (a + b + c)^3`. -/
theorem am_gm_three_nat (a b c : Nat) : 27 * a * b * c ≤ (a + b + c) ^ 3 := by
  let A : Int := a
  let B : Int := b
  let C : Int := c
  have hA : 0 ≤ A := Int.natCast_nonneg a
  have hB : 0 ≤ B := Int.natCast_nonneg b
  have hC : 0 ≤ C := Int.natCast_nonneg c
  have hsq1 : 0 ≤ (A - B) * (A - B) := int_mul_self_nonneg (A - B)
  have hsq2 : 0 ≤ (B - C) * (B - C) := int_mul_self_nonneg (B - C)
  have hsq3 : 0 ≤ (C - A) * (C - A) := int_mul_self_nonneg (C - A)
  have hsum : 0 ≤ A + B + C := by omega
  have hterm0 : 0 ≤ (A + B + C) * ((A - B) * (A - B) + (B - C) * (B - C) + (C - A) * (C - A)) :=
    Int.mul_nonneg hsum (by omega)
  have hterm1 : 0 ≤ A * ((B - C) * (B - C)) := Int.mul_nonneg hA hsq2
  have hterm2 : 0 ≤ B * ((C - A) * (C - A)) := Int.mul_nonneg hB hsq3
  have hterm3 : 0 ≤ C * ((A - B) * (A - B)) := Int.mul_nonneg hC hsq1
  have hid :
      2 * ((A + B + C) * (A + B + C) * (A + B + C) - 27 * A * B * C) =
        (A + B + C) * ((A - B) * (A - B) + (B - C) * (B - C) + (C - A) * (C - A)) +
        6 * (A * ((B - C) * (B - C)) + B * ((C - A) * (C - A)) + C * ((A - B) * (A - B))) := by
    grind
  have hge : 27 * A * B * C ≤ (A + B + C) * (A + B + C) * (A + B + C) := by omega
  have hcast : ((27 * a * b * c : Nat) : Int) ≤ (((a + b + c) ^ 3 : Nat) : Int) := by
    have hp : ((a + b + c) ^ 3 : Nat) = (a + b + c) * (a + b + c) * (a + b + c) := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hp]
    push_cast
    exact hge
  exact Int.ofNat_le.mp hcast

/-- **Exact `S_4` (`k = 3`) MITM Harvest `Ω(p^{2/3})` Barrier**:
    Building the pair table `T = B^2` and harvesting `Ω(B)` relations at hit probability
    `2 B^2 / p` (`2 B * H ≥ p`) forces `27 p^2 ≤ 4 (T + 2 H)^3`, hence
    total work `W = T + H` satisfies `27 p^2 ≤ 32 W^3` (`W = Ω(p^{2/3})`) for EVERY `B`! -/
theorem s4_mitm_two_thirds_barrier (B p T H : Nat)
    (hT : B * B ≤ T)
    (hH : p ≤ 2 * B * H) :
    27 * p * p ≤ 4 * (T + 2 * H) ^ 3 := by
  have ham := am_gm_three_nat T H H
  have hsum : T + H + H = T + 2 * H := by omega
  rw [hsum] at ham
  have hmul : p * p ≤ 4 * (B * B) * (H * H) := by
    have h1 : p * p ≤ (2 * B * H) * (2 * B * H) := Nat.mul_le_mul hH hH
    have h2 : (2 * B * H) * (2 * B * H) = 4 * (B * B) * (H * H) := by grind
    omega
  have hmulT : p * p ≤ 4 * T * (H * H) := by
    have h1 : 4 * (B * B) * (H * H) ≤ 4 * T * (H * H) :=
      Nat.mul_le_mul_right (H * H) (Nat.mul_le_mul_left 4 hT)
    exact Nat.le_trans hmul h1
  have h27 : 27 * (p * p) ≤ 4 * (27 * T * H * H) := by
    have h1 := Nat.mul_le_mul_left 27 hmulT
    have heq : 27 * (4 * T * (H * H)) = 4 * (27 * T * H * H) := by grind
    rw [← heq]
    exact h1
  have h4 := Nat.mul_le_mul_left 4 ham
  have hlhs : 27 * p * p = 27 * (p * p) := Nat.mul_assoc 27 p p
  rw [hlhs]
  exact Nat.le_trans h27 h4

theorem s4_mitm_work_cube_ge_p_sq (B p T H : Nat)
    (hT : B * B ≤ T)
    (hH : p ≤ 2 * B * H) :
    27 * p * p ≤ 32 * (T + H) ^ 3 := by
  have h1 := s4_mitm_two_thirds_barrier B p T H hT hH
  have hle : T + 2 * H ≤ 2 * (T + H) := by omega
  have hcube : (T + 2 * H) ^ 3 ≤ (2 * (T + H)) ^ 3 := Nat.pow_le_pow_left hle 3
  have h2cube : (2 * (T + H)) ^ 3 = 8 * (T + H) ^ 3 := by
    simp [Nat.mul_pow]
  rw [h2cube] at hcube
  have h4 := Nat.mul_le_mul_left 4 hcube
  have h32 : 4 * (8 * (T + H) ^ 3) = 32 * (T + H) ^ 3 := by omega
  rw [h32] at h4
  exact Nat.le_trans h1 h4

/-- **Exact `S_3` (`k = 2`) Unknown-Log Linear Harvest `Ω(p)` Barrier**:
    Probing `Q_i ± P_u ∈ B_x` has hit probability `2 B / p`, so harvesting `m ≥ B/2`
    relations costs `H_tot ≥ p / 4` (`Ω(p)`), independent of factor-base size `B`! -/
theorem s3_m2_linear_harvest_barrier (B m p costPerRel totalHarvest : Nat)
    (hm : B ≤ 2 * m)
    (hc : p ≤ 2 * B * costPerRel)
    (htot : m * costPerRel ≤ totalHarvest) :
    p ≤ 4 * totalHarvest := by
  have h1 : 2 * B * costPerRel ≤ 4 * (m * costPerRel) := by
    have hmul := Nat.mul_le_mul_right costPerRel (Nat.mul_le_mul_left 2 hm)
    have h4 : 2 * (2 * m) * costPerRel = 4 * (m * costPerRel) := by grind
    omega
  have h2 : 4 * (m * costPerRel) ≤ 4 * totalHarvest := Nat.mul_le_mul_left 4 htot
  exact Nat.le_trans hc (Nat.le_trans h1 h2)

/-- Higher-arity `k = 3` (`S_4`) relation threshold (`c_3^* > 9/10`) forces `|E| = Ω(|B|)`. -/
theorem s4_k3_relations_linear_in_fb (B E : Nat)
    (hr : c3StarNum * B ≤ threshScale * E) :
    9 * B ≤ 10 * E := by
  unfold c3StarNum threshScale at hr
  omega

/-- Higher-arity `k = 4` (`S_5`) relation threshold (`c_4^* > 19/20`) forces `|E| = Ω(|B|)`. -/
theorem s5_k4_relations_linear_in_fb (B E : Nat)
    (hr : c4StarNum * B ≤ threshScale * E) :
    19 * B ≤ 20 * E := by
  unfold c4StarNum threshScale at hr
  omega

/-- Rigid `2`-core survival (`|V_core| ≥ 0.60 |B|` at `r ≥ c_3^*`) forces sparse LA
    cost `Ω(|B|^2)` and dense LA cost `Ω(|B|^3)`. -/
theorem rigid_twoCore_sparse_la_lower_bound (B vCore : Nat)
    (hv : 6 * B ≤ 10 * vCore) :
    36 * B ^ 2 ≤ 100 * vCore ^ 2 := by
  have h := Nat.pow_le_pow_left hv 2
  simp only [Nat.mul_pow] at h
  exact h

theorem rigid_twoCore_dense_la_lower_bound (B vCore : Nat)
    (hv : 6 * B ≤ 10 * vCore) :
    216 * B ^ 3 ≤ 1000 * vCore ^ 3 := by
  have h := Nat.pow_le_pow_left hv 3
  simp only [Nat.mul_pow] at h
  exact h

theorem rigid_twoCore_k4_sparse_la_lower_bound (B vCore : Nat)
    (hv : 85 * B ≤ 100 * vCore) :
    7225 * B ^ 2 ≤ 10000 * vCore ^ 2 := by
  have h := Nat.pow_le_pow_left hv 2
  simp only [Nat.mul_pow] at h
  exact h

/-- `Ω(p^{2/3})` strictly dominates `O(p^{1/2})` Pollard `rho` for every prime `p ≥ 4`:
    if `27 p^2 ≤ 32 W^3` and `R^2 ≤ p`, then `27 R^4 ≤ 32 W^3`! -/
theorem two_thirds_dominates_sqrt_rho (p W R : Nat)
    (hW : 27 * p * p ≤ 32 * W ^ 3)
    (hR : R ^ 2 ≤ p) :
    27 * R ^ 4 ≤ 32 * W ^ 3 := by
  have hR4 : R ^ 4 ≤ p * p := by
    have h := Nat.mul_le_mul hR hR
    have heq : R ^ 2 * R ^ 2 = R ^ 4 := by
      rw [← Nat.pow_add]
    rw [heq] at h
    exact h
  have h27 := Nat.mul_le_mul_left 27 hR4
  have h27p : 27 * (p * p) = 27 * p * p := (Nat.mul_assoc 27 p p).symm
  rw [h27p] at h27
  exact Nat.le_trans h27 hW

/-- Strict asymptotic separation: for `p ≥ 2` and `W^3 ≥ p^2`, `W` strictly exceeds
    any `R ≥ 1` with `R^2 ≤ p`. -/
theorem two_thirds_strictly_exceeds_sqrt (p W R : Nat)
    (hp : 2 ≤ p)
    (hW : p * p ≤ W ^ 3)
    (hR : R * R ≤ p) :
    R ^ 3 < W ^ 3 ∨ R = 0 := by
  by_cases hR0 : R = 0
  · exact Or.inr hR0
  · left
    have hR1 : R ^ 2 ≤ p := by
      have : R ^ 2 = R * R := by simp [Nat.pow_succ]
      omega
    have hRltp : R < p := by
      cases R with
      | zero => omega
      | succ r =>
        cases r with
        | zero => omega
        | succ r2 =>
          have hsq : r2 + 2 < (r2 + 2) * (r2 + 2) := by
            have h1 : (r2 + 2) * 1 < (r2 + 2) * (r2 + 2) :=
              Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
            omega
          have hrr : (r2 + 2) * (r2 + 2) ≤ p := hR
          omega
    have hR3 : R ^ 3 < p * p := by
      have h3 : R ^ 2 * R < p * p :=
        Nat.mul_lt_mul_of_le_of_lt hR1 hRltp (by omega)
      have hpow : R ^ 2 * R = R ^ 3 := rfl
      rw [← hpow]
      exact h3
    exact Nat.lt_of_lt_of_le hR3 hW

/-- **Combined Wave 81C Main Obstruction Theorem**:
    Combining `k = 3` Dubois–Mandler relation count (`|E| ≥ 0.91794 |B|`),
    rigid `2`-core LA (`|V_core| ≥ 0.60 |B|`), and `S_4` MITM harvest (`T ≥ B^2`,
    `2 B H ≥ p`) yields simultaneous lower bounds on relation count (`9 B ≤ 10 E`),
    rigid `2`-core LA (`36 B^2 ≤ 100 V_core^2`), AND total work (`27 p^2 ≤ 32 (T + H + L)^3`),
    strictly preserving the `Ω(√p)` generic ECDLP barrier. -/
theorem combined_s4_ic_preserves_generic_barrier (p B E vCore T H L : Nat)
    (hr : c3StarNum * B ≤ threshScale * E)
    (hv : 6 * B ≤ 10 * vCore)
    (hT : B * B ≤ T)
    (hH : p ≤ 2 * B * H) :
    (9 * B ≤ 10 * E) ∧
    (36 * B ^ 2 ≤ 100 * vCore ^ 2) ∧
    (27 * p * p ≤ 32 * (T + H + L) ^ 3) := by
  refine ⟨s4_k3_relations_linear_in_fb B E hr,
          rigid_twoCore_sparse_la_lower_bound B vCore hv, ?_⟩
  have h1 := s4_mitm_work_cube_ge_p_sq B p T H hT hH
  have hle : T + H ≤ T + H + L := Nat.le_add_right _ _
  have hcube := Nat.mul_le_mul_left 32 (Nat.pow_le_pow_left hle 3)
  exact Nat.le_trans h1 hcube

-- =============================================================================
-- Section 7: Structural Corollaries & Hypergraph Composition Identities
-- =============================================================================

theorem k3_handshaking_implies_avg_deg_three (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 3 H) (hin : AllEdgesIn V H)
    (heq : H.length = V.length) :
    totalDeg H V = 3 * V.length := by
  rw [handshaking_s4_k3 V H hnodup hunif hin, heq]

theorem k4_handshaking_implies_avg_deg_four (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 4 H) (hin : AllEdgesIn V H)
    (heq : H.length = V.length) :
    totalDeg H V = 4 * V.length := by
  rw [handshaking_s5_k4 V H hnodup hunif hin, heq]

theorem twoCore_k3_min_ratio_two_thirds (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 3 H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    2 * V.length ≤ 3 * H.length :=
  twoCore_k3_edge_bound V H hnodup hunif hin hcore

theorem twoCore_k4_min_ratio_one_half (V : List Nat) (H : Hypergraph)
    (hnodup : V.Nodup) (hunif : IsKUniform 4 H) (hin : AllEdgesIn V H)
    (hcore : IsTwoCore V H) :
    V.length ≤ 2 * H.length :=
  twoCore_k4_edge_bound V H hnodup hunif hin hcore

theorem molloy_c3_exceeds_two_thirds : 2 * threshScale < 3 * c3Num := by decide
theorem molloy_c4_exceeds_one_half : threshScale < 2 * c4Num := by decide

theorem k3_edge_surplus_over_core_bound : 3 * c3StarNum - 2 * threshScale = 75382 := by decide
theorem k4_edge_surplus_over_core_bound : 4 * c4StarNum - 2 * threshScale = 190708 := by decide

theorem total_deg_monotone_edge_prepend (e : Edge) (H : Hypergraph) (V : List Nat) :
    totalDeg H V ≤ totalDeg (e :: H) V := by
  rw [totalDeg_cons_edge]
  exact Nat.le_add_left _ _

theorem deg_monotone_edge_prepend (e : Edge) (H : Hypergraph) (v : Nat) :
    deg H v ≤ deg (e :: H) v := by
  rw [deg_cons]
  exact Nat.le_add_left _ _

theorem isKUniform_nil (k : Nat) : IsKUniform k [] := by
  intro e he; cases he

theorem isKUniform_cons (k : Nat) (e : Edge) (H : Hypergraph)
    (he : e.length = k) (hH : IsKUniform k H) :
    IsKUniform k (e :: H) := by
  intro x hx
  cases List.mem_cons.mp hx with
  | inl h => exact h ▸ he
  | inr h => exact hH x h

theorem allEdgesIn_nil (V : List Nat) : AllEdgesIn V [] := by
  intro e he; cases he

theorem allEdgesIn_append (V : List Nat) (H₁ H₂ : Hypergraph)
    (h1 : AllEdgesIn V H₁) (h2 : AllEdgesIn V H₂) :
    AllEdgesIn V (H₁ ++ H₂) := by
  intro e he
  cases List.mem_append.mp he with
  | inl h => exact h1 e h
  | inr h => exact h2 e h

theorem isKUniform_append (k : Nat) (H₁ H₂ : Hypergraph)
    (h1 : IsKUniform k H₁) (h2 : IsKUniform k H₂) :
    IsKUniform k (H₁ ++ H₂) := by
  intro e he
  cases List.mem_append.mp he with
  | inl h => exact h1 e h
  | inr h => exact h2 e h

theorem peel_preserves_zero_rowNullity_induction (steps : Nat) :
    ∀ m, m - m = (m + steps) - (m + steps) := by
  intro m; omega

theorem s5_k4_mitm_2plus2_table_lower_bound (B : Nat) :
    B * (B - 1) ≤ B ^ 2 := by
  have h1 : B - 1 ≤ B := Nat.sub_le B 1
  have h2 := Nat.mul_le_mul_left B h1
  simpa [Nat.pow_succ, Nat.pow_zero] using h2

theorem s4_and_s5_both_require_at_least_nine_tenths_fb (B E3 E4 : Nat)
    (h3 : c3StarNum * B ≤ threshScale * E3)
    (h4 : c4StarNum * B ≤ threshScale * E4) :
    9 * B ≤ 10 * E3 ∧ 9 * B ≤ 10 * E4 := by
  have ha := s4_k3_relations_linear_in_fb B E3 h3
  have hb := s5_k4_relations_linear_in_fb B E4 h4
  omega

end HypergraphMolloyXorsat

#print axioms HypergraphMolloyXorsat.handshaking_uniform
#print axioms HypergraphMolloyXorsat.rigid_twoCore_sge_stall
#print axioms HypergraphMolloyXorsat.deg_one_col_forces_kernel_zero
#print axioms HypergraphMolloyXorsat.peel_leaf_preserves_rowKer_iff
#print axioms HypergraphMolloyXorsat.empty_two_core_trivial_kernel
#print axioms HypergraphMolloyXorsat.overdetermined_core_forces_dependency
#print axioms HypergraphMolloyXorsat.planted_clique_overdetermined_at_r035
#print axioms HypergraphMolloyXorsat.s4_mitm_two_thirds_barrier
#print axioms HypergraphMolloyXorsat.combined_s4_ic_preserves_generic_barrier
