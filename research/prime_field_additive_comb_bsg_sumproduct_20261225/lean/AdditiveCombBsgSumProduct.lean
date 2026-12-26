/-
  Wave 76B: Additive Combinatorics on Prime-Field E(F_p)
  Study ID: PRIME-ADDITIVE-COMB-BSG-SUMPRODUCT-FACTORBASE-20261225
  Zero-dependency Core Lean 4 (v4.34.1) constructive formalization.
  Zero sorry, zero custom axioms, zero native_decide.
-/

namespace AdditiveCombBsgSumProduct

-- ============================================================================
-- Section 1: Finite List Summations & Constructive Cauchy-Schwarz
-- ============================================================================

def listSum : List Nat → Nat
  | [] => 0
  | x :: xs => x + listSum xs

def listSumSq : List Nat → Nat
  | [] => 0
  | x :: xs => x * x + listSumSq xs

def listSumProd : List (Nat × Nat) → Nat
  | [] => 0
  | (a, b) :: xs => a * b + listSumProd xs

theorem listSum_nil : listSum [] = 0 := rfl

theorem listSum_cons (x : Nat) (xs : List Nat) :
    listSum (x :: xs) = x + listSum xs := rfl

theorem listSum_append (l1 l2 : List Nat) :
    listSum (l1 ++ l2) = listSum l1 + listSum l2 := by
  induction l1 with
  | nil => simp [listSum]
  | cons x xs ih => simp [listSum, ih, Nat.add_assoc]

theorem listSum_replicate (n c : Nat) :
    listSum (List.replicate n c) = n * c := by
  induction n with
  | zero => simp [listSum]
  | succ k ih =>
    simp [List.replicate_succ, listSum, ih, Nat.succ_mul, Nat.add_comm]

theorem listSum_map_const {α : Type} (l : List α) (c : Nat) :
    listSum (l.map (fun _ => c)) = l.length * c := by
  induction l with
  | nil => simp [listSum]
  | cons _ xs ih => simp [listSum, ih, Nat.succ_mul, Nat.add_comm]

theorem listSum_map_add {α : Type} (l : List α) (f g : α → Nat) :
    listSum (l.map (fun x => f x + g x)) = listSum (l.map f) + listSum (l.map g) := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih =>
    simp only [List.map_cons, listSum, ih]
    omega

theorem listSum_le_of_forall_le {α : Type} (l : List α) (f g : α → Nat)
    (h : ∀ x ∈ l, f x ≤ g x) :
    listSum (l.map f) ≤ listSum (l.map g) := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih =>
    simp only [List.map_cons, listSum]
    have hx : f x ≤ g x := h x (List.mem_cons_self ..)
    have hxs : listSum (xs.map f) ≤ listSum (xs.map g) :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    omega

theorem listSum_le_length_mul_bound (l : List Nat) (M : Nat) (h : ∀ x ∈ l, x ≤ M) :
    listSum l ≤ l.length * M := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih =>
    have hx : x ≤ M := h x (List.mem_cons_self ..)
    have hxs : listSum xs ≤ xs.length * M :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp only [listSum, List.length_cons, Nat.succ_mul]
    omega

theorem listSum_ge_length_mul_bound (l : List Nat) (m : Nat) (h : ∀ x ∈ l, m ≤ x) :
    l.length * m ≤ listSum l := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih =>
    have hx : m ≤ x := h x (List.mem_cons_self ..)
    have hxs : xs.length * m ≤ listSum xs :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp only [listSum, List.length_cons, Nat.succ_mul]
    omega

theorem listSum_mul_left (c : Nat) (l : List Nat) :
    c * listSum l = listSum (l.map (fun x => c * x)) := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih => simp [listSum, Nat.mul_add, ih]

theorem listSumSq_nil : listSumSq [] = 0 := rfl

theorem listSumSq_cons (x : Nat) (xs : List Nat) :
    listSumSq (x :: xs) = x * x + listSumSq xs := rfl

theorem listSumSq_append (l1 l2 : List Nat) :
    listSumSq (l1 ++ l2) = listSumSq l1 + listSumSq l2 := by
  induction l1 with
  | nil => simp [listSumSq]
  | cons x xs ih => simp [listSumSq, ih, Nat.add_assoc]

theorem listSumSq_replicate (n c : Nat) :
    listSumSq (List.replicate n c) = n * (c * c) := by
  induction n with
  | zero => simp [listSumSq]
  | succ k ih =>
    simp [List.replicate_succ, listSumSq, ih, Nat.succ_mul, Nat.add_comm]

theorem listSumSq_reverse (l : List Nat) :
    listSumSq l.reverse = listSumSq l := by
  induction l with
  | nil => simp [listSumSq]
  | cons x xs ih =>
    simp only [List.reverse_cons, listSumSq_append, listSumSq, ih, Nat.add_zero]
    omega

theorem listSumSq_le_bound_mul_sum (l : List Nat) (M : Nat) (h : ∀ x ∈ l, x ≤ M) :
    listSumSq l ≤ M * listSum l := by
  induction l with
  | nil => simp [listSum, listSumSq]
  | cons x xs ih =>
    have hx : x ≤ M := h x (List.mem_cons_self ..)
    have hxs : listSumSq xs ≤ M * listSum xs :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    have hmul : x * x ≤ M * x := Nat.mul_le_mul_right x hx
    simp only [listSumSq, listSum, Nat.mul_add]
    omega

theorem two_mul_le_sq_add_sq (a b : Nat) :
    2 * (a * b) ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    grind
  · have h2 : b ≤ a := Nat.le_of_not_ge h
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h2
    grind

theorem two_mul_sum_le_len_sq_add_sumSq (x : Nat) (xs : List Nat) :
    2 * (x * listSum xs) ≤ xs.length * (x * x) + listSumSq xs := by
  induction xs with
  | nil => simp [listSum, listSumSq]
  | cons y ys ih =>
    have hpair : 2 * (x * y) ≤ x * x + y * y := two_mul_le_sq_add_sq x y
    simp only [listSum, listSumSq, List.length_cons]
    grind

/-- Constructive Cauchy-Schwarz inequality over finite lists of natural numbers. -/
theorem cauchy_schwarz_list (l : List Nat) :
    listSum l * listSum l ≤ l.length * listSumSq l := by
  induction l with
  | nil => simp [listSum, listSumSq]
  | cons x xs ih =>
    have hcross : 2 * (x * listSum xs) ≤ xs.length * (x * x) + listSumSq xs :=
      two_mul_sum_le_len_sq_add_sumSq x xs
    simp only [listSum, listSumSq, List.length_cons]
    grind

theorem two_mul_cross_weighted (a b : Nat) (xs : List (Nat × Nat)) :
    2 * (a * b * listSumProd xs) ≤
      b * b * listSumSq (xs.map Prod.fst) + a * a * listSumSq (xs.map Prod.snd) := by
  induction xs with
  | nil => simp [listSumProd, listSumSq]
  | cons p ys ih =>
    rcases p with ⟨c, d⟩
    have hpair : 2 * ((a * d) * (b * c)) ≤ (a * d) * (a * d) + (b * c) * (b * c) :=
      two_mul_le_sq_add_sq (a * d) (b * c)
    simp only [listSumProd, listSumSq, List.map_cons]
    grind

/-- Weighted Cauchy-Schwarz inequality over finite lists of pairs. -/
theorem cauchy_schwarz_weighted (l : List (Nat × Nat)) :
    listSumProd l * listSumProd l ≤
      listSumSq (l.map Prod.fst) * listSumSq (l.map Prod.snd) := by
  induction l with
  | nil => simp [listSumProd, listSumSq]
  | cons p ys ih =>
    rcases p with ⟨a, b⟩
    have hcross := two_mul_cross_weighted a b ys
    simp only [listSumProd, listSumSq, List.map_cons]
    grind

theorem listSum_filter_pos_eq (l : List Nat) :
    listSum (l.filter (fun x => decide (x > 0))) = listSum l := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    by_cases hx : x > 0
    · simp [hx, listSum, ih]
    · have hx0 : x = 0 := by omega
      simp [hx0, listSum, ih]

theorem listSumSq_filter_pos_eq (l : List Nat) :
    listSumSq (l.filter (fun x => decide (x > 0))) = listSumSq l := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    by_cases hx : x > 0
    · simp [hx, listSumSq, ih]
    · have hx0 : x = 0 := by omega
      simp [hx0, listSumSq, ih]

/-- Support-filtered Cauchy-Schwarz: (sum r_s)^2 <= |supp(r)| * sum r_s^2. -/
theorem cauchy_schwarz_support (l : List Nat) :
    listSum l * listSum l ≤ (l.filter (fun x => decide (x > 0))).length * listSumSq l := by
  have h := cauchy_schwarz_list (l.filter (fun x => decide (x > 0)))
  rw [listSum_filter_pos_eq, listSumSq_filter_pos_eq] at h
  exact h

-- ============================================================================
-- Section 2: Finite Abelian Group Pair-Sums, Sumsets & Exact Additive Energy
-- ============================================================================

def dedup {α : Type} [BEq α] : List α → List α
  | [] => []
  | x :: xs => if xs.contains x then dedup xs else x :: dedup xs

theorem mem_dedup_iff {α : Type} [BEq α] [LawfulBEq α] (l : List α) (x : α) :
    x ∈ dedup l ↔ x ∈ l := by
  induction l with
  | nil => simp [dedup]
  | cons y ys ih =>
    unfold dedup
    by_cases hc : ys.contains y
    · have hy : y ∈ ys := List.contains_iff_mem.mp hc
      simp only [hc, ↓reduceIte, ih, List.mem_cons]
      constructor
      · intro h; exact Or.inr h
      · rintro (rfl | h); exact hy; exact h
    · simp only [hc, Bool.false_eq_true, ↓reduceIte, List.mem_cons, ih]

theorem nodup_dedup {α : Type} [BEq α] [LawfulBEq α] (l : List α) :
    (dedup l).Nodup := by
  induction l with
  | nil => simp [dedup]
  | cons y ys ih =>
    unfold dedup
    by_cases hc : ys.contains y
    · simp only [hc, ↓reduceIte]
      exact ih
    · have hnot : y ∉ ys := fun hmem => hc (List.contains_iff_mem.mpr hmem)
      simp only [hc, Bool.false_eq_true, ↓reduceIte, List.nodup_cons]
      exact ⟨fun h => hnot ((mem_dedup_iff ys y).mp h), ih⟩

theorem nodup_map_inj {α β : Type} (f : α → β) (l : List α)
    (hinj : ∀ x y, f x = f y → x = y) (hl : l.Nodup) :
    (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hl
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hl.2⟩
    intro hmem
    obtain ⟨y, hy, hfy⟩ := List.mem_map.mp hmem
    have hyx : y = x := hinj y x hfy
    exact hl.1 (hyx ▸ hy)

def pairSums {α : Type} (op : α → α → α) (A : List α) : List α :=
  A.flatMap (fun a => A.map (fun b => op a b))

def repCount {α : Type} [BEq α] (op : α → α → α) (A : List α) (s : α) : Nat :=
  (pairSums op A).count s

def sumset {α : Type} [BEq α] (op : α → α → α) (A : List α) : List α :=
  dedup (pairSums op A)

def addEnergy {α : Type} [BEq α] (op : α → α → α) (A : List α) : Nat :=
  listSumSq ((sumset op A).map (repCount op A))

theorem flatMap_length_const {α β : Type} (l : List α) (f : α → List β) (k : Nat)
    (h : ∀ x ∈ l, (f x).length = k) :
    (l.flatMap f).length = l.length * k := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_cons, Nat.succ_mul]
    rw [h x (List.mem_cons_self ..), ih (fun y hy => h y (List.mem_cons_of_mem x hy)), Nat.add_comm]

theorem pairSums_length {α : Type} (op : α → α → α) (A : List α) :
    (pairSums op A).length = A.length * A.length := by
  unfold pairSums
  exact flatMap_length_const A _ A.length (fun _ _ => List.length_map ..)

theorem mem_pairSums_iff {α : Type} (op : α → α → α) (A : List α) (s : α) :
    s ∈ pairSums op A ↔ ∃ a ∈ A, ∃ b ∈ A, op a b = s := by
  unfold pairSums
  simp [List.mem_flatMap, List.mem_map]

theorem count_flatMap {α β : Type} [BEq β] [LawfulBEq β]
    (l : List α) (f : α → List β) (s : β) :
    (l.flatMap f).count s = listSum (l.map (fun x => (f x).count s)) := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih => simp [List.flatMap_cons, List.count_append, listSum, ih]

theorem sum_count_over_superset {α : Type} [BEq α] [LawfulBEq α]
    (u l : List α) (hu : u.Nodup) (hsub : ∀ x ∈ l, x ∈ u) :
    listSum (u.map (fun s => l.count s)) = l.length := by
  induction l generalizing u with
  | nil =>
    simp only [List.count_nil, List.length_nil]
    rw [listSum_map_const, Nat.mul_zero]
  | cons y ys ih =>
    have hyu : y ∈ u := hsub y (List.mem_cons_self ..)
    have hsub_ys : ∀ x ∈ ys, x ∈ u := fun x hx => hsub x (List.mem_cons_of_mem y hx)
    have hstep : listSum (u.map (fun s => (y :: ys).count s)) =
        listSum (u.map (fun s => ys.count s)) + 1 := by
      clear ih hsub hsub_ys
      induction u with
      | nil => cases hyu
      | cons z zs ihu =>
        rw [List.nodup_cons] at hu
        simp only [List.map_cons, listSum, List.count_cons]
        by_cases hzy : y = z
        · subst hzy
          have hnot : ∀ w ∈ zs, (y == w) = false := by
            intro w hw
            rw [beq_eq_false_iff_ne]
            intro heq
            exact hu.1 (heq ▸ hw)
          have htail : listSum (zs.map (fun s => ys.count s + if (y == s) then 1 else 0)) =
              listSum (zs.map (fun s => ys.count s)) := by
            congr 1
            apply List.map_congr_left
            intro w hw
            simp [hnot w hw]
          have hbeq_self : (y == y) = true := beq_self_eq_true y
          simp only [hbeq_self, ↓reduceIte]
          have hmap_eq : (zs.map (fun s => ys.count s + if (y == s) = true then 1 else 0)) =
              zs.map (fun s => ys.count s) := by
            apply List.map_congr_left
            intro w hw
            simp [hnot w hw]
          rw [hmap_eq]
          omega
        · have hyzs : y ∈ zs := by
            cases List.mem_cons.mp hyu with
            | inl h => exact absurd h hzy
            | inr h => exact h
          have hbeq : (y == z) = false := beq_eq_false_iff_ne.mpr hzy
          have hrec := ihu hu.2 hyzs
          simp only [List.count_cons, hbeq, Bool.false_eq_true, ↓reduceIte, Nat.add_zero] at hrec ⊢
          omega
    rw [hstep, ih u hu hsub_ys, List.length_cons]

/-- Sum of representation multiplicities over the sumset equals |A|^2. -/
theorem sum_repCount_eq_sq {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) :
    listSum ((sumset op A).map (repCount op A)) = A.length * A.length := by
  unfold sumset repCount
  rw [sum_count_over_superset (dedup (pairSums op A)) (pairSums op A)
        (nodup_dedup _) (fun x hx => (mem_dedup_iff _ x).mpr hx)]
  exact pairSums_length op A

/-- Constructive Cauchy-Schwarz Additive-Energy Bound: |A|^4 <= |A + A| * E(A). -/
theorem cauchy_schwarz_additive_energy {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) :
    A.length ^ 4 ≤ (sumset op A).length * addEnergy op A := by
  have hcs := cauchy_schwarz_list ((sumset op A).map (repCount op A))
  rw [sum_repCount_eq_sq, List.length_map] at hcs
  have hpow : A.length ^ 4 = (A.length * A.length) * (A.length * A.length) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  exact hcs

/-- Small doubling (|A+A| <= K*|A|) forces large additive energy (|A|^3 <= K * E(A)). -/
theorem doubling_implies_energy_lower_bound {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (K : Nat)
    (hdoub : (sumset op A).length ≤ K * A.length) :
    A.length ^ 3 ≤ K * addEnergy op A := by
  by_cases h0 : A.length = 0
  · simp [h0]
  · have hcs := cauchy_schwarz_additive_energy op A
    have hmul : (sumset op A).length * addEnergy op A ≤ (K * A.length) * addEnergy op A :=
      Nat.mul_le_mul_right _ hdoub
    have hcomb : A.length * A.length ^ 3 ≤ A.length * (K * addEnergy op A) := by
      have h1 : A.length * A.length ^ 3 = A.length ^ 4 := by
        simp [Nat.pow_succ, Nat.mul_comm]
      have h2 : A.length * (K * addEnergy op A) = (K * A.length) * addEnergy op A := by grind
      omega
    exact Nat.le_of_mul_le_mul_left hcomb (Nat.pos_of_ne_zero h0)

/-- Random-level additive energy (E(A) <= C*|A|^2) forces linear-in-|A| doubling (|A|^2 <= C*|A+A|). -/
theorem small_energy_implies_large_doubling {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (C : Nat)
    (he : addEnergy op A ≤ C * (A.length * A.length)) :
    A.length * A.length ≤ C * (sumset op A).length := by
  by_cases h0 : A.length = 0
  · simp [h0]
  · have hpos : 0 < A.length * A.length :=
      Nat.mul_pos (Nat.pos_of_ne_zero h0) (Nat.pos_of_ne_zero h0)
    have hcs := cauchy_schwarz_additive_energy op A
    have hmul : (sumset op A).length * addEnergy op A ≤
        (sumset op A).length * (C * (A.length * A.length)) :=
      Nat.mul_le_mul_left _ he
    have hpow : A.length ^ 4 = (A.length * A.length) * (A.length * A.length) := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    have hcomm : (sumset op A).length * (C * (A.length * A.length)) =
        (C * (sumset op A).length) * (A.length * A.length) := by grind
    have hcomb : (A.length * A.length) * (A.length * A.length) ≤
        (C * (sumset op A).length) * (A.length * A.length) := by omega
    exact Nat.le_of_mul_le_mul_right hcomb hpos

theorem count_map_inj_le_one {α β : Type} [BEq β] [LawfulBEq β]
    (l : List α) (f : α → β) (s : β)
    (hnodup : l.Nodup) (hinj : ∀ x y, f x = f y → x = y) :
    (l.map f).count s ≤ 1 := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hnodup
    simp only [List.map_cons, List.count_cons]
    by_cases hfx : f x = s
    · have hnot : s ∉ xs.map f := by
        intro hmem
        obtain ⟨y, hy, hfy⟩ := List.mem_map.mp hmem
        have hxy : y = x := hinj y x (hfy.trans hfx.symm)
        exact hnodup.1 (hxy ▸ hy)
      rw [List.count_eq_zero.mpr hnot]
      simp [hfx]
    · have hbeq : (f x == s) = false := beq_eq_false_iff_ne.mpr hfx
      simp [hbeq]
      exact ih hnodup.2

/-- In any cancellative group, every representation multiplicity is bounded by |A|. -/
theorem repCount_le_card {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (s : α)
    (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2) :
    repCount op A s ≤ A.length := by
  unfold repCount pairSums
  rw [count_flatMap]
  have hle : ∀ a ∈ A, (A.map (fun b => op a b)).count s ≤ 1 := fun a _ =>
    count_map_inj_le_one A (fun b => op a b) s hnodup (fun b1 b2 h => hcancel a b1 b2 h)
  have hbound : listSum (A.map (fun a => (A.map (fun b => op a b)).count s)) ≤
      (A.map (fun a => (A.map (fun b => op a b)).count s)).length * 1 := by
    apply listSum_le_length_mul_bound
    intro v hv
    obtain ⟨a, ha, rfl⟩ := List.mem_map.mp hv
    exact hle a ha
  simpa [List.length_map] using hbound

/-- Trivial additive-energy upper bound: E(A) <= |A|^3 in any cancellative group. -/
theorem additive_energy_le_cube {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α)
    (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2) :
    addEnergy op A ≤ A.length ^ 3 := by
  unfold addEnergy
  have h1 := listSumSq_le_bound_mul_sum ((sumset op A).map (repCount op A)) A.length (by
    intro v hv
    obtain ⟨s, _, rfl⟩ := List.mem_map.mp hv
    exact repCount_le_card op A s hnodup hcancel)
  rw [sum_repCount_eq_sq] at h1
  have hcube : A.length ^ 3 = A.length * (A.length * A.length) := by
    simp [Nat.pow_succ, Nat.mul_comm]
  omega

theorem length_pos_of_ne_nil_aux {α : Type} (l : List α) (hne : l ≠ []) : 0 < l.length := by
  cases l with
  | nil => exact absurd rfl hne
  | cons _ _ => exact Nat.succ_pos _

/-- Trivial sumset cardinality lower bound: |A| <= |A + A| for nonempty A in a cancellative group. -/
theorem sumset_card_ge_card {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hne : A ≠ [])
    (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2) :
    A.length ≤ (sumset op A).length := by
  have hpos : 0 < A.length := length_pos_of_ne_nil_aux A hne
  have hsum := sum_repCount_eq_sq op A
  have hle : listSum ((sumset op A).map (repCount op A)) ≤
      ((sumset op A).map (repCount op A)).length * A.length := by
    apply listSum_le_length_mul_bound
    intro v hv
    obtain ⟨s, _, rfl⟩ := List.mem_map.mp hv
    exact repCount_le_card op A s hnodup hcancel
  rw [hsum, List.length_map] at hle
  exact Nat.le_of_mul_le_mul_right hle hpos

def upperPairSums {α : Type} (op : α → α → α) : List α → List α
  | [] => []
  | a :: xs => (a :: xs).map (fun b => op a b) ++ upperPairSums op xs

theorem two_mul_upperPairSums_length {α : Type} (op : α → α → α) (A : List α) :
    2 * (upperPairSums op A).length = A.length * (A.length + 1) := by
  induction A with
  | nil => simp [upperPairSums]
  | cons a xs ih =>
    simp only [upperPairSums, List.length_append, List.length_map, List.length_cons]
    grind

theorem mem_upperPairSums_of_comm {α : Type} (op : α → α → α)
    (hcomm : ∀ x y, op x y = op y x) (A : List α) (a b : α)
    (ha : a ∈ A) (hb : b ∈ A) :
    op a b ∈ upperPairSums op A := by
  induction A with
  | nil => cases ha
  | cons x xs ih =>
    simp only [upperPairSums, List.mem_append, List.mem_map]
    rcases List.mem_cons.mp ha with rfl | ha'
    · left
      exact ⟨b, hb, rfl⟩
    · rcases List.mem_cons.mp hb with rfl | hb'
      · left
        exact ⟨a, List.mem_cons_of_mem b ha', hcomm b a⟩
      · right
        exact ih ha' hb'

theorem nodup_length_le_of_subset {α : Type} [BEq α] [LawfulBEq α]
    (u v : List α) (hu : u.Nodup) (hsub : ∀ x ∈ u, x ∈ v) :
    u.length ≤ v.length := by
  induction u generalizing v with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hu
    have hxv : x ∈ v := hsub x (List.mem_cons_self ..)
    have hsub' : ∀ y ∈ xs, y ∈ v.erase x := by
      intro y hy
      have hyx : y ≠ x := fun h => hu.1 (h ▸ hy)
      exact (List.mem_erase_of_ne hyx).mpr (hsub y (List.mem_cons_of_mem x hy))
    have hlen : xs.length ≤ (v.erase x).length := ih (v.erase x) hu.2 hsub'
    have herase : (v.erase x).length + 1 = v.length := by
      have h1 := List.length_erase_of_mem hxv
      have hvpos : 0 < v.length := List.length_pos_of_mem hxv
      omega
    simp only [List.length_cons]
    omega

theorem nodup_length_eq_of_iff {α : Type} [BEq α] [LawfulBEq α]
    (u v : List α) (hu : u.Nodup) (hv : v.Nodup) (hiff : ∀ x, x ∈ u ↔ x ∈ v) :
    u.length = v.length := by
  have h1 := nodup_length_le_of_subset u v hu (fun x hx => (hiff x).mp hx)
  have h2 := nodup_length_le_of_subset v u hv (fun x hx => (hiff x).mpr hx)
  omega

/-- Abelian Sumset Upper Bound: |A + A| <= |A|*(|A| + 1)/2 (exact integer form). -/
theorem sumset_card_le_triangular {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hcomm : ∀ x y, op x y = op y x) :
    2 * (sumset op A).length ≤ A.length * (A.length + 1) := by
  have hsub : ∀ s ∈ sumset op A, s ∈ upperPairSums op A := by
    intro s hs
    have hmem : s ∈ pairSums op A := (mem_dedup_iff _ s).mp hs
    obtain ⟨a, ha, b, hb, rfl⟩ := (mem_pairSums_iff op A s).mp hmem
    exact mem_upperPairSums_of_comm op hcomm A a b ha hb
  have hle := nodup_length_le_of_subset (sumset op A) (upperPairSums op A) (nodup_dedup _) hsub
  have hlen := two_mul_upperPairSums_length op A
  omega

theorem sum_map_count_eq_sumSq_aux {α : Type} [BEq α] [LawfulBEq α]
    (u l : List α) (hu : u.Nodup) (f : α → Nat) (hsub : ∀ x ∈ l, x ∈ u) :
    listSum (l.map f) = listSum (u.map (fun s => l.count s * f s)) := by
  induction l generalizing u with
  | nil =>
    simp only [List.map_nil, listSum, List.count_nil, Nat.zero_mul]
    rw [listSum_map_const, Nat.mul_zero]
  | cons y ys ih =>
    have hyu : y ∈ u := hsub y (List.mem_cons_self ..)
    have hsub_ys : ∀ x ∈ ys, x ∈ u := fun x hx => hsub x (List.mem_cons_of_mem y hx)
    have hstep : listSum (u.map (fun s => (y :: ys).count s * f s)) =
        f y + listSum (u.map (fun s => ys.count s * f s)) := by
      clear ih hsub hsub_ys
      induction u with
      | nil => cases hyu
      | cons z zs ihu =>
        rw [List.nodup_cons] at hu
        simp only [List.map_cons, listSum, List.count_cons]
        by_cases hzy : y = z
        · subst hzy
          have hnot : ∀ w ∈ zs, (y == w) = false := by
            intro w hw
            rw [beq_eq_false_iff_ne]
            intro heq
            exact hu.1 (heq ▸ hw)
          have hbeq_self : (y == y) = true := beq_self_eq_true y
          simp only [hbeq_self, ↓reduceIte]
          have htail : zs.map (fun s => (ys.count s + if (y == s) = true then 1 else 0) * f s) =
              zs.map (fun s => ys.count s * f s) := by
            apply List.map_congr_left
            intro w hw
            simp [hnot w hw]
          rw [htail, Nat.add_mul, Nat.one_mul]
          omega
        · have hyzs : y ∈ zs := by
            cases List.mem_cons.mp hyu with
            | inl h => exact absurd h hzy
            | inr h => exact h
          have hbeq : (y == z) = false := beq_eq_false_iff_ne.mpr hzy
          have hrec := ihu hu.2 hyzs
          simp only [List.count_cons, hbeq, Bool.false_eq_true, ↓reduceIte, Nat.add_zero] at hrec ⊢
          omega
    simp only [List.map_cons, listSum]
    rw [hstep, ih u hu hsub_ys]

theorem sum_map_count_eq_sumSq {α : Type} [BEq α] [LawfulBEq α] (l : List α) :
    listSum (l.map (fun x => l.count x)) = listSumSq ((dedup l).map (fun s => l.count s)) := by
  have h := sum_map_count_eq_sumSq_aux (dedup l) l (nodup_dedup l) (fun x => l.count x)
    (fun x hx => (mem_dedup_iff l x).mpr hx)
  rw [h]
  clear h
  induction dedup l with
  | nil => simp [listSum, listSumSq]
  | cons s ss ih => simp [listSum, listSumSq, ih]

theorem not_mem_erase_of_nodup {α : Type} [BEq α] [LawfulBEq α]
    (l : List α) (x : α) (hl : l.Nodup) : x ∉ l.erase x := by
  induction l with
  | nil => simp
  | cons y ys ih =>
    rw [List.nodup_cons] at hl
    by_cases hxy : y = x
    · subst hxy
      simp [List.erase_cons_head, hl.1]
    · have hbeq : (y == x) = false := beq_eq_false_iff_ne.mpr hxy
      simp only [List.erase_cons, hbeq, Bool.false_eq_true, ↓reduceIte, List.mem_cons]
      rintro (rfl | hmem)
      · exact hxy rfl
      · exact ih hl.2 hmem

theorem listSumSq_nodup_perm_eq {α : Type} [BEq α] [LawfulBEq α]
    (u v : List α) (f : α → Nat) (hu : u.Nodup) (hv : v.Nodup)
    (hiff : ∀ x, x ∈ u ↔ x ∈ v) :
    listSumSq (u.map f) = listSumSq (v.map f) := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => rfl
    | cons y ys => exact absurd ((hiff y).mpr (List.mem_cons_self ..)) (by simp)
  | cons x xs ih =>
    rw [List.nodup_cons] at hu
    have hxv : x ∈ v := (hiff x).mp (List.mem_cons_self ..)
    have hsplit : ∀ (L : List α), L.Nodup → x ∈ L →
        listSumSq (L.map f) = f x * f x + listSumSq ((L.erase x).map f) := by
      intro L hL hxL
      induction L with
      | nil => cases hxL
      | cons y ys ihl =>
        rw [List.nodup_cons] at hL
        by_cases hxy : y = x
        · subst hxy
          simp [List.erase_cons_head, listSumSq]
        · have hxys : x ∈ ys := by
            rcases List.mem_cons.mp hxL with rfl | h
            · exact absurd rfl hxy
            · exact h
          have hbeq : (y == x) = false := beq_eq_false_iff_ne.mpr hxy
          simp only [List.erase_cons, hbeq, Bool.false_eq_true, ↓reduceIte, List.map_cons, listSumSq]
          have hrec := ihl hL.2 hxys
          omega
    rw [hsplit v hv hxv]
    have hnd_erase : (v.erase x).Nodup := List.Nodup.erase x hv
    have hiff' : ∀ y, y ∈ xs ↔ y ∈ v.erase x := by
      intro y
      constructor
      · intro hy
        have hyx : y ≠ x := fun h => hu.1 (h ▸ hy)
        exact (List.mem_erase_of_ne hyx).mpr ((hiff y).mp (List.mem_cons_of_mem x hy))
      · intro hy
        have hne : y ≠ x := fun h => not_mem_erase_of_nodup v x hv (h ▸ hy)
        have hyv : y ∈ v := List.mem_of_mem_erase hy
        rcases List.mem_cons.mp ((hiff y).mpr hyv) with rfl | h
        · exact absurd rfl hne
        · exact h
    simp only [List.map_cons, listSumSq]
    rw [ih (v.erase x) hu.2 hnd_erase hiff']

theorem addEnergy_eq_sum_pairSums_repCount {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) :
    addEnergy op A = listSum ((pairSums op A).map (repCount op A)) := by
  unfold addEnergy sumset repCount
  exact (sum_map_count_eq_sumSq (pairSums op A)).symm

theorem count_ge_one_of_mem {α : Type} [BEq α] [LawfulBEq α] (l : List α) (x : α) (hx : x ∈ l) :
    1 ≤ l.count x := by
  have hpos : 0 < l.count x := List.count_pos_iff.mpr hx
  omega

theorem listSum_map_ge_elem {α : Type} (l : List α) (f : α → Nat) (x : α) (hx : x ∈ l) :
    f x ≤ listSum (l.map f) := by
  induction l with
  | nil => cases hx
  | cons y ys ih =>
    simp only [List.map_cons, listSum]
    rcases List.mem_cons.mp hx with rfl | hx'
    · omega
    · have := ih hx'; omega

theorem repCount_offdiag_ge_two {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (hcomm : ∀ x y, op x y = op y x)
    (A : List α) (hnodup : A.Nodup) (a b : α) (ha : a ∈ A) (hb : b ∈ A) (hne : a ≠ b) :
    2 ≤ repCount op A (op a b) := by
  unfold repCount pairSums
  rw [count_flatMap]
  have row_a : 1 ≤ (A.map (fun y => op a y)).count (op a b) :=
    count_ge_one_of_mem _ _ (List.mem_map.mpr ⟨b, hb, rfl⟩)
  have row_b : 1 ≤ (A.map (fun y => op b y)).count (op a b) :=
    count_ge_one_of_mem _ _ (List.mem_map.mpr ⟨a, ha, hcomm b a⟩)
  have hsum2 : ∀ (L : List α) (f : α → Nat), L.Nodup → a ∈ L → b ∈ L → a ≠ b →
      f a + f b ≤ listSum (L.map f) := by
    intro L f hnd haL hbL hab
    induction L with
    | nil => cases haL
    | cons x xs ih =>
      rw [List.nodup_cons] at hnd
      simp only [List.map_cons, listSum]
      rcases List.mem_cons.mp haL with rfl | ha'
      · rcases List.mem_cons.mp hbL with rfl | hb'
        · exact absurd rfl hab
        · have h1 := listSum_map_ge_elem xs f b hb'
          omega
      · rcases List.mem_cons.mp hbL with rfl | hb'
        · have h1 := listSum_map_ge_elem xs f a ha'
          omega
        · have := ih hnd.2 ha' hb'
          omega
  have htot := hsum2 A (fun x => (A.map (fun y => op x y)).count (op a b)) hnodup ha hb hne
  omega

theorem row_sum_repCount_ge {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (hcomm : ∀ x y, op x y = op y x)
    (A : List α) (hnodup : A.Nodup) (a : α) (ha : a ∈ A) :
    2 * A.length - 1 ≤ listSum ((A.map (fun b => op a b)).map (repCount op A)) := by
  have hrec : ∀ (L : List α), L.Nodup → (∀ b ∈ L, b ∈ A) →
      (if a ∈ L then 2 * L.length - 1 else 2 * L.length) ≤
        listSum ((L.map (fun b => op a b)).map (repCount op A)) := by
    intro L hnd hsub
    induction L with
    | nil => simp [listSum]
    | cons b bs ih =>
      rw [List.nodup_cons] at hnd
      have hbA : b ∈ A := hsub b (List.mem_cons_self ..)
      have hsub' : ∀ x ∈ bs, x ∈ A := fun x hx => hsub x (List.mem_cons_of_mem b hx)
      have htail := ih hnd.2 hsub'
      simp only [List.map_cons, listSum, List.length_cons]
      by_cases hab : a = b
      · subst hab
        have hdiag : 1 ≤ repCount op A (op a a) :=
          count_ge_one_of_mem _ _ ((mem_pairSums_iff op A _).mpr ⟨a, ha, a, ha, rfl⟩)
        have hnot : a ∉ bs := hnd.1
        simp only [List.mem_cons, true_or, ↓reduceIte]
        simp only [hnot, ↓reduceIte] at htail
        omega
      · have hoff : 2 ≤ repCount op A (op a b) :=
          repCount_offdiag_ge_two op hcomm A hnodup a b ha hbA hab
        by_cases hmem : a ∈ bs
        · have hmem' : a ∈ b :: bs := List.mem_cons_of_mem b hmem
          simp only [hmem', ↓reduceIte]
          simp only [hmem, ↓reduceIte] at htail
          omega
        · have hmem' : a ∉ b :: bs := by
            simp [List.mem_cons, hab, hmem]
          simp only [hmem', ↓reduceIte]
          simp only [hmem, ↓reduceIte] at htail
          omega
  have h := hrec A hnodup (fun _ hb => hb)
  simpa [ha] using h

theorem listSum_flatMap {α : Type} (l : List α) (f : α → List Nat) :
    listSum (l.flatMap f) = listSum (l.map (fun x => listSum (f x))) := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih => simp [List.flatMap_cons, listSum_append, listSum, ih]

/-- Exact Sidon Lower Bound: E(A) >= 2*|A|^2 - |A| for every finite subset of an abelian group. -/
theorem energy_ge_sidon_lower_bound {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hnodup : A.Nodup)
    (hcomm : ∀ x y, op x y = op y x) :
    2 * (A.length * A.length) - A.length ≤ addEnergy op A := by
  rw [addEnergy_eq_sum_pairSums_repCount]
  unfold pairSums
  rw [List.map_flatMap, listSum_flatMap]
  have hrow : ∀ a ∈ A, 2 * A.length - 1 ≤
      listSum ((A.map (fun b => op a b)).map (repCount op A)) :=
    fun a ha => row_sum_repCount_ge op hcomm A hnodup a ha
  have hge := listSum_ge_length_mul_bound
    (A.map (fun a => listSum ((A.map (fun b => op a b)).map (repCount op A))))
    (2 * A.length - 1) (by
      intro v hv
      obtain ⟨a, ha, rfl⟩ := List.mem_map.mp hv
      exact hrow a ha)
  rw [List.length_map] at hge
  cases hlen : A.length with
  | zero => simp
  | succ k =>
    rw [hlen] at hge
    have hmul : (k + 1) * (2 * (k + 1) - 1) = 2 * ((k + 1) * (k + 1)) - (k + 1) := by
      rw [Nat.mul_sub_left_distrib, Nat.mul_one, Nat.mul_left_comm]
    omega

-- ============================================================================
-- Section 3: Exact Closed-Form Interval Doubling & Energy ({1..K})
-- ============================================================================

def interval (K : Nat) : List Nat := (List.range K).map (· + 1)

def intervalSumDomain (K : Nat) : List Nat := (List.range (2 * K - 1)).map (· + 2)

def intervalRep (K s : Nat) : Nat :=
  if 2 ≤ s ∧ s ≤ 2 * K then min (s - 1) (2 * K + 1 - s) else 0

def intervalEnergy (K : Nat) : Nat :=
  listSumSq ((intervalSumDomain K).map (intervalRep K))

theorem interval_length (K : Nat) : (interval K).length = K := by
  simp [interval]

theorem interval_mem_iff (K x : Nat) : x ∈ interval K ↔ 1 ≤ x ∧ x ≤ K := by
  unfold interval
  simp only [List.mem_map, List.mem_range]
  constructor
  · rintro ⟨i, hi, rfl⟩; omega
  · rintro ⟨h1, h2⟩; exact ⟨x - 1, by omega, by omega⟩

theorem interval_nodup (K : Nat) : (interval K).Nodup := by
  unfold interval
  exact nodup_map_inj (· + 1) (List.range K) (fun _ _ h => by omega) List.nodup_range

theorem interval_succ (K : Nat) : interval (K + 1) = interval K ++ [K + 1] := by
  unfold interval
  rw [List.range_succ, List.map_append]
  rfl

theorem intervalSumDomain_length (K : Nat) :
    (intervalSumDomain K).length = 2 * K - 1 := by
  simp [intervalSumDomain]

theorem intervalSumDomain_nodup (K : Nat) : (intervalSumDomain K).Nodup := by
  unfold intervalSumDomain
  exact nodup_map_inj (· + 2) (List.range (2 * K - 1)) (fun _ _ h => by omega) List.nodup_range

theorem intervalSumDomain_mem_iff (K s : Nat) :
    s ∈ intervalSumDomain K ↔ 2 ≤ s ∧ s ≤ 2 * K := by
  unfold intervalSumDomain
  simp only [List.mem_map, List.mem_range]
  constructor
  · rintro ⟨i, hi, rfl⟩; omega
  · rintro ⟨h1, h2⟩; exact ⟨s - 2, by omega, by omega⟩

theorem intervalRep_zero (s : Nat) : intervalRep 0 s = 0 := by
  unfold intervalRep
  split <;> omega

theorem intervalRep_peak (K : Nat) (hK : 1 ≤ K) :
    intervalRep K (K + 1) = K := by
  unfold intervalRep
  split <;> omega

theorem intervalRep_le_K (K s : Nat) : intervalRep K s ≤ K := by
  unfold intervalRep
  split <;> omega

theorem intervalRep_symm (K s : Nat) (h1 : 2 ≤ s) (h2 : s ≤ 2 * K) :
    intervalRep K (2 * K + 2 - s) = intervalRep K s := by
  unfold intervalRep
  split <;> split <;> omega

theorem count_interval_shift (K a s : Nat) :
    ((interval K).map (fun b => a + b)).count s =
      if a + 1 ≤ s ∧ s ≤ a + K then 1 else 0 := by
  induction K with
  | zero =>
    simp [interval]
    omega
  | succ k ih =>
    rw [interval_succ, List.map_append, List.count_append, ih]
    simp only [List.map_cons, List.map_nil, List.count_cons, List.count_nil]
    by_cases heq : a + (k + 1) = s
    · subst heq
      have h2 : a + 1 ≤ a + (k + 1) ∧ a + (k + 1) ≤ a + (k + 1) := by omega
      simp [h2]
    · have hbeq : (a + (k + 1) == s) = false := beq_eq_false_iff_ne.mpr heq
      simp only [hbeq, Bool.false_eq_true, ↓reduceIte, Nat.add_zero]
      by_cases hlt : a + 1 ≤ s ∧ s ≤ a + k
      · have hlt2 : a + 1 ≤ s ∧ s ≤ a + (k + 1) := by omega
        simp [hlt, hlt2]
      · have hlt2 : ¬(a + 1 ≤ s ∧ s ≤ a + (k + 1)) := by omega
        simp [hlt, hlt2]

theorem interval_repCount_succ_step (K s : Nat) :
    repCount (· + ·) (interval (K + 1)) s =
      repCount (· + ·) (interval K) s +
      (if K + 2 ≤ s ∧ s ≤ 2 * K + 1 then 1 else 0) +
      (if K + 2 ≤ s ∧ s ≤ 2 * K + 1 then 1 else 0) +
      (if s = 2 * K + 2 then 1 else 0) := by
  unfold repCount pairSums
  rw [count_flatMap, count_flatMap, interval_succ, List.map_append, listSum_append]
  have h1 : listSum ((interval K).map (fun a => ((interval K ++ [K + 1]).map (a + ·)).count s)) =
      listSum ((interval K).map (fun a => ((interval K).map (a + ·)).count s)) +
      listSum ((interval K).map (fun a => ([a + (K + 1)]).count s)) := by
    have heq : (interval K).map (fun a => ((interval K ++ [K + 1]).map (a + ·)).count s) =
        (interval K).map (fun a => ((interval K).map (a + ·)).count s + ([a + (K + 1)]).count s) := by
      apply List.map_congr_left
      intro a _
      rw [List.map_append, List.count_append]
      rfl
    rw [heq, listSum_map_add]
  have h2 : listSum ((interval K).map (fun a => ([a + (K + 1)]).count s)) =
      ((interval K).map (fun a => (K + 1) + a)).count s := by
    have hmap : (interval K).map (fun a => ([a + (K + 1)]).count s) =
        (interval K).map (fun a => ([(K + 1) + a]).count s) := by
      apply List.map_congr_left
      intro a _
      rw [Nat.add_comm]
    rw [hmap]
    clear hmap h1
    induction (interval K) with
    | nil => simp [listSum]
    | cons x xs ih =>
      simp only [List.map_cons, listSum]
      rw [ih, List.count_cons, List.count_cons, List.count_nil]
      omega
  have h3 : listSum (([K + 1]).map (fun a => ((interval K ++ [K + 1]).map (a + ·)).count s)) =
      ((interval K).map (fun b => (K + 1) + b)).count s +
      (if s = 2 * K + 2 then 1 else 0) := by
    simp only [List.map_cons, List.map_nil, listSum, Nat.add_zero, List.map_append,
               List.count_append, List.count_cons, List.count_nil, Nat.zero_add]
    by_cases hs : s = 2 * K + 2
    · subst hs
      have htr : ((K + 1 + (K + 1)) == (2 * K + 2)) = true := beq_iff_eq.mpr (by omega)
      simp [htr]
    · have hfl : ((K + 1 + (K + 1)) == s) = false := beq_eq_false_iff_ne.mpr (by omega)
      simp [hs, hfl]
  rw [h1, h2, h3, count_interval_shift]
  have hbounds : (K + 1 + 1 ≤ s ∧ s ≤ K + 1 + K) ↔ (K + 2 ≤ s ∧ s ≤ 2 * K + 1) := by omega
  simp only [hbounds]
  omega

/-- Exact pair multiplicity of the interval {1..K}: repCount({1..K}, s) = min(s-1, 2K+1-s). -/
theorem interval_repCount_eq (K s : Nat) :
    repCount (· + ·) (interval K) s = intervalRep K s := by
  induction K with
  | zero =>
    simp [repCount, pairSums, interval, intervalRep_zero]
  | succ k ih =>
    rw [interval_repCount_succ_step, ih]
    unfold intervalRep
    grind

/-- Exact interval sumset membership: s in {1..K}+{1..K} iff 2 <= s <= 2K. -/
theorem mem_sumset_interval_iff (K s : Nat) :
    s ∈ sumset (· + ·) (interval K) ↔ 2 ≤ s ∧ s ≤ 2 * K := by
  unfold sumset
  rw [mem_dedup_iff, mem_pairSums_iff]
  constructor
  · rintro ⟨a, ha, b, hb, rfl⟩
    rw [interval_mem_iff] at ha hb
    omega
  · rintro ⟨h1, h2⟩
    by_cases hle : s ≤ K + 1
    · refine ⟨1, (interval_mem_iff K 1).mpr (by omega), s - 1,
        (interval_mem_iff K (s - 1)).mpr (by omega), by omega⟩
    · refine ⟨K, (interval_mem_iff K K).mpr (by omega), s - K,
        (interval_mem_iff K (s - K)).mpr (by omega), by omega⟩

/-- Exact interval doubling cardinality: |{1..K} + {1..K}| = 2K - 1. -/
theorem interval_sumset_card (K : Nat) :
    (sumset (· + ·) (interval K)).length = 2 * K - 1 := by
  have heq := nodup_length_eq_of_iff (sumset (· + ·) (interval K)) (intervalSumDomain K)
    (nodup_dedup _) (intervalSumDomain_nodup K) (fun s => by
      rw [mem_sumset_interval_iff, intervalSumDomain_mem_iff])
  rw [heq, intervalSumDomain_length]

/-- Exact Plunnecke-Ruzsa doubling < 2 for {1..K} (K >= 1). -/
theorem interval_doubling_lt_two (K : Nat) (hK : 1 ≤ K) :
    (sumset (· + ·) (interval K)).length < 2 * (interval K).length := by
  rw [interval_sumset_card, interval_length]
  omega

/-- Classical inductive sum-of-squares formula: 6 * sum_{j=1}^K j^2 = K*(K+1)*(2K+1). -/
theorem sum_sq_interval_formula (K : Nat) :
    6 * listSumSq (interval K) = K * (K + 1) * (2 * K + 1) := by
  induction K with
  | zero => simp [interval, listSumSq]
  | succ k ih =>
    rw [interval_succ, listSumSq_append]
    simp only [listSumSq, Nat.add_zero]
    grind

theorem intervalSumDomain_split (K : Nat) :
    intervalSumDomain (K + 1) =
      (interval (K + 1)).map (· + 1) ++
      (interval K).reverse.map (fun j => 2 * (K + 1) + 1 - j) := by
  unfold intervalSumDomain interval
  have hlen : 2 * (K + 1) - 1 = (K + 1) + K := by omega
  rw [hlen, List.range_add, List.map_append]
  congr 1
  · rw [List.map_map]
    apply List.map_congr_left
    intro i _
    simp only [Function.comp]
  · apply List.ext_getElem
    · simp
    · intro i h1 h2
      simp only [List.length_map, List.length_range, List.length_reverse] at h1 h2
      simp only [List.getElem_map, List.getElem_range, List.getElem_reverse, List.length_map,
                 List.length_range]
      omega

theorem intervalEnergy_eq_two_sumSq_plus_peak (K : Nat) (hK : 1 ≤ K) :
    intervalEnergy K = listSumSq (interval K) + listSumSq (interval (K - 1)) := by
  cases K with
  | zero => omega
  | succ m =>
    unfold intervalEnergy
    rw [intervalSumDomain_split m, List.map_append, listSumSq_append]
    have hleft : ((interval (m + 1)).map (· + 1)).map (intervalRep (m + 1)) = interval (m + 1) := by
      rw [List.map_map]
      have hcongr : (interval (m + 1)).map (intervalRep (m + 1) ∘ (· + 1)) =
          (interval (m + 1)).map id := by
        apply List.map_congr_left
        intro j hj
        rw [interval_mem_iff] at hj
        simp only [Function.comp, id, intervalRep]
        split <;> omega
      rw [hcongr, List.map_id]
    have hright : ((interval m).reverse.map (fun j => 2 * (m + 1) + 1 - j)).map (intervalRep (m + 1)) =
        (interval m).reverse := by
      rw [List.map_map]
      have hcongr : (interval m).reverse.map (intervalRep (m + 1) ∘ (fun j => 2 * (m + 1) + 1 - j)) =
          (interval m).reverse.map id := by
        apply List.map_congr_left
        intro j hj
        rw [List.mem_reverse, interval_mem_iff] at hj
        simp only [Function.comp, id, intervalRep]
        split <;> omega
      rw [hcongr, List.map_id]
    rw [hleft, hright, listSumSq_reverse]
    simp

/-- Exact closed-form interval additive energy: 3 * E({1..K}) = 2 * K^3 + K. -/
theorem intervalEnergy_closed_form (K : Nat) :
    3 * intervalEnergy K = 2 * K ^ 3 + K := by
  cases K with
  | zero => simp [intervalEnergy, intervalSumDomain, listSumSq]
  | succ m =>
    rw [intervalEnergy_eq_two_sumSq_plus_peak (m + 1) (by omega)]
    have h1 := sum_sq_interval_formula (m + 1)
    have h2 := sum_sq_interval_formula m
    have hsub : m + 1 - 1 = m := by omega
    rw [hsub]
    have hpow : (m + 1) ^ 3 = (m + 1) * (m + 1) * (m + 1) := by
      simp [Nat.pow_succ]
    rw [hpow]
    grind

/-- Exact addEnergy of {1..K} matches closed-form (2K^3 + K)/3. -/
theorem interval_addEnergy_closed_form (K : Nat) :
    3 * addEnergy (· + ·) (interval K) = 2 * K ^ 3 + K := by
  have heq : addEnergy (· + ·) (interval K) = intervalEnergy K := by
    unfold addEnergy intervalEnergy
    have hmap : (sumset (· + ·) (interval K)).map (repCount (· + ·) (interval K)) =
        (sumset (· + ·) (interval K)).map (intervalRep K) := by
      apply List.map_congr_left
      intro s _
      exact interval_repCount_eq K s
    rw [hmap]
    exact listSumSq_nodup_perm_eq (sumset (· + ·) (interval K)) (intervalSumDomain K)
      (intervalRep K) (nodup_dedup _) (intervalSumDomain_nodup K) (fun s => by
        rw [mem_sumset_interval_iff, intervalSumDomain_mem_iff])
  rw [heq]
  exact intervalEnergy_closed_form K

theorem interval_energy_ge_two_thirds_cube (K : Nat) :
    2 * K ^ 3 ≤ 3 * addEnergy (· + ·) (interval K) := by
  rw [interval_addEnergy_closed_form]
  omega

-- ============================================================================
-- Section 4: Multiplicative Subgroup Closure (H < F_p^*) & Exact Saturation
-- ============================================================================

theorem subgroup_mem_sumset_iff {α : Type} [BEq α] [LawfulBEq α]
    (mul : α → α → α) (H : List α)
    (hclosed : ∀ a ∈ H, ∀ b ∈ H, mul a b ∈ H)
    (hsurj : ∀ a ∈ H, ∀ s ∈ H, ∃ b ∈ H, mul a b = s)
    (hne : ∃ e, e ∈ H) (s : α) :
    s ∈ sumset mul H ↔ s ∈ H := by
  unfold sumset
  rw [mem_dedup_iff, mem_pairSums_iff]
  constructor
  · rintro ⟨a, ha, b, hb, rfl⟩
    exact hclosed a ha b hb
  · intro hs
    obtain ⟨e, he⟩ := hne
    obtain ⟨b, hb, hmul⟩ := hsurj e he s hs
    exact ⟨e, he, b, hb, hmul⟩

/-- Exact subgroup doubling = 1: |H * H| = |H|. -/
theorem subgroup_prodset_card {α : Type} [BEq α] [LawfulBEq α]
    (mul : α → α → α) (H : List α) (hnodup : H.Nodup)
    (hclosed : ∀ a ∈ H, ∀ b ∈ H, mul a b ∈ H)
    (hsurj : ∀ a ∈ H, ∀ s ∈ H, ∃ b ∈ H, mul a b = s)
    (hne : ∃ e, e ∈ H) :
    (sumset mul H).length = H.length := by
  exact nodup_length_eq_of_iff (sumset mul H) H (nodup_dedup _) hnodup
    (subgroup_mem_sumset_iff mul H hclosed hsurj hne)

theorem subgroup_repCount_eq_card {α : Type} [BEq α] [LawfulBEq α]
    (mul : α → α → α) (H : List α) (hnodup : H.Nodup)
    (hcancel : ∀ a b1 b2, mul a b1 = mul a b2 → b1 = b2)
    (hsurj : ∀ a ∈ H, ∀ s ∈ H, ∃ b ∈ H, mul a b = s)
    (s : α) (hs : s ∈ H) :
    repCount mul H s = H.length := by
  unfold repCount pairSums
  rw [count_flatMap]
  have heq : ∀ a ∈ H, (H.map (fun b => mul a b)).count s = 1 := by
    intro a ha
    have hle := count_map_inj_le_one H (fun b => mul a b) s hnodup (fun b1 b2 h => hcancel a b1 b2 h)
    obtain ⟨b, hb, hmul⟩ := hsurj a ha s hs
    have hge := count_ge_one_of_mem (H.map (fun b => mul a b)) s (List.mem_map.mpr ⟨b, hb, hmul⟩)
    omega
  have hmap : H.map (fun a => (H.map (fun b => mul a b)).count s) = H.map (fun _ => 1) :=
    List.map_congr_left heq
  rw [hmap, listSum_map_const, Nat.mul_one]

/-- Exact multiplicative subgroup energy saturation: E_*(H) = |H|^3. -/
theorem subgroup_energy_exact {α : Type} [BEq α] [LawfulBEq α]
    (mul : α → α → α) (H : List α) (hnodup : H.Nodup)
    (hclosed : ∀ a ∈ H, ∀ b ∈ H, mul a b ∈ H)
    (hcancel : ∀ a b1 b2, mul a b1 = mul a b2 → b1 = b2)
    (hsurj : ∀ a ∈ H, ∀ s ∈ H, ∃ b ∈ H, mul a b = s)
    (hne : ∃ e, e ∈ H) :
    addEnergy mul H = H.length ^ 3 := by
  unfold addEnergy
  have hmap : (sumset mul H).map (repCount mul H) = (sumset mul H).map (fun _ => H.length) := by
    apply List.map_congr_left
    intro s hs
    have hsH : s ∈ H := (subgroup_mem_sumset_iff mul H hclosed hsurj hne s).mp hs
    exact subgroup_repCount_eq_card mul H hnodup hcancel hsurj s hsH
  rw [hmap]
  have hsumsq : ∀ (L : List α) (c : Nat), listSumSq (L.map (fun _ => c)) = L.length * (c * c) := by
    intro L c
    induction L with
    | nil => simp [listSumSq]
    | cons _ xs ih => simp [listSumSq, ih, Nat.succ_mul, Nat.add_comm]
  rw [hsumsq, subgroup_prodset_card mul H hnodup hclosed hsurj hne]
  simp [Nat.pow_succ, Nat.mul_comm]

theorem subgroup_energy_dominates_interval (K : Nat) (hK : 1 ≤ K) :
    2 * K ^ 3 + K ≤ 3 * K ^ 3 := by
  have h1 : K ≤ K ^ 3 := by
    calc K = K * 1 := (Nat.mul_one K).symm
      _ ≤ K * (K * K) := Nat.mul_le_mul_left K (Nat.mul_pos hK hK)
      _ = K ^ 3 := by simp [Nat.pow_succ, Nat.mul_comm]
  omega

theorem subgroup_energy_over_sidon_gap (K : Nat) (hK : 4 ≤ K) :
    2 * (2 * K ^ 2 - K) ≤ K ^ 3 := by
  have h1 : 4 * (K * K) ≤ K * (K * K) := Nat.mul_le_mul_right (K * K) hK
  have h2 : K ^ 2 = K * K := by simp [Nat.pow_succ, Nat.mul_comm]
  have h3 : K ^ 3 = K * (K * K) := by simp [Nat.pow_succ, Nat.mul_comm]
  omega

-- ============================================================================
-- Section 5: BSG Popular-Sum Threshold, Low-Multiplicity Ceiling & Null Laws
-- ============================================================================

/-- Low peak multiplicity (max r <= M) forces low additive energy E(A) <= M * |A|^2. -/
theorem energy_le_max_rep_mul_sq {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (M : Nat)
    (hmax : ∀ s ∈ sumset op A, repCount op A s ≤ M) :
    addEnergy op A ≤ M * (A.length * A.length) := by
  unfold addEnergy
  have h := listSumSq_le_bound_mul_sum ((sumset op A).map (repCount op A)) M (by
    intro v hv
    obtain ⟨s, hs, rfl⟩ := List.mem_map.mp hv
    exact hmax s hs)
  rw [sum_repCount_eq_sq] at h
  exact h

/-- Low peak multiplicity (max r <= M) forces linear-in-|A| sumset expansion |A|^2 <= M*|A+A|. -/
theorem low_peak_multiplicity_forces_expansion {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (M : Nat)
    (hmax : ∀ s ∈ sumset op A, repCount op A s ≤ M) :
    A.length * A.length ≤ M * (sumset op A).length :=
  small_energy_implies_large_doubling op A M (energy_le_max_rep_mul_sq op A M hmax)

theorem listSumSq_split_threshold (l : List Nat) (tau : Nat) :
    listSumSq l =
      listSumSq (l.filter (fun x => decide (x ≥ tau))) +
      listSumSq (l.filter (fun x => decide (x < tau))) := by
  induction l with
  | nil => simp [listSumSq]
  | cons x xs ih =>
    by_cases h : x ≥ tau
    · have hlt : ¬(x < tau) := by omega
      simp only [List.filter_cons, h, hlt, decide_true, decide_false, Bool.false_eq_true,
                 ↓reduceIte, listSumSq, ih]
      omega
    · have hlt : x < tau := by omega
      simp only [List.filter_cons, h, hlt, decide_true, decide_false, Bool.false_eq_true,
                 ↓reduceIte, listSumSq, ih]
      omega

theorem listSum_filter_le (l : List Nat) (p : Nat → Bool) :
    listSum (l.filter p) ≤ listSum l := by
  induction l with
  | nil => simp [listSum]
  | cons x xs ih =>
    cases hp : p x <;> simp [hp, listSum] <;> omega

/-- BSG Popular-Sum Energy Extraction (Reverse Markov):
    if E(A) >= 2*tau*|A|^2 and max r <= |A|, then popular sums {s : r(s) >= tau}
    carry >= tau * |A| pairs. -/
theorem bsg_popular_sum_pair_mass {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (tau : Nat)
    (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2)
    (he : 2 * tau * (A.length * A.length) ≤ addEnergy op A) :
    tau * (A.length * A.length) ≤
      A.length * listSum (((sumset op A).map (repCount op A)).filter (fun x => decide (x ≥ tau))) := by
  let L := (sumset op A).map (repCount op A)
  have hsplit : listSumSq L =
      listSumSq (L.filter (fun x => decide (x ≥ tau))) +
      listSumSq (L.filter (fun x => decide (x < tau))) := listSumSq_split_threshold L tau
  have hlow : listSumSq (L.filter (fun x => decide (x < tau))) ≤
      tau * listSum (L.filter (fun x => decide (x < tau))) := by
    apply listSumSq_le_bound_mul_sum
    intro x hx
    have hlt : x < tau := by
      have := (List.mem_filter.mp hx).2
      simpa using this
    omega
  have hlow_tot : listSumSq (L.filter (fun x => decide (x < tau))) ≤
      tau * (A.length * A.length) := by
    have hle := listSum_filter_le L (fun x => decide (x < tau))
    have hsum : listSum L = A.length * A.length := sum_repCount_eq_sq op A
    have hmul : tau * listSum (L.filter (fun x => decide (x < tau))) ≤ tau * listSum L :=
      Nat.mul_le_mul_left tau hle
    rw [hsum] at hmul
    exact Nat.le_trans hlow hmul
  have hhi : listSumSq (L.filter (fun x => decide (x ≥ tau))) ≤
      A.length * listSum (L.filter (fun x => decide (x ≥ tau))) := by
    apply listSumSq_le_bound_mul_sum
    intro x hx
    have hxL : x ∈ L := (List.mem_filter.mp hx).1
    obtain ⟨s, _, rfl⟩ := List.mem_map.mp hxL
    exact repCount_le_card op A s hnodup hcancel
  have hE : addEnergy op A = listSumSq L := rfl
  have h2 : 2 * tau * (A.length * A.length) =
      tau * (A.length * A.length) + tau * (A.length * A.length) := by grind
  have hge : tau * (A.length * A.length) ≤ listSumSq (L.filter (fun x => decide (x ≥ tau))) := by
    omega
  exact Nat.le_trans hge hhi

/-- BSG Popular-Sum Count Lower Bound: E(A) >= 2*tau*|A|^2 implies >= tau popular sums. -/
theorem bsg_popular_sum_count_lower_bound {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (tau : Nat) (hA : 0 < A.length)
    (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2)
    (he : 2 * tau * (A.length * A.length) ≤ addEnergy op A) :
    tau ≤ (((sumset op A).map (repCount op A)).filter (fun x => decide (x ≥ tau))).length := by
  let P := ((sumset op A).map (repCount op A)).filter (fun x => decide (x ≥ tau))
  have hmass : tau * (A.length * A.length) ≤ A.length * listSum P :=
    bsg_popular_sum_pair_mass op A tau hnodup hcancel he
  have hP : listSum P ≤ P.length * A.length := by
    apply listSum_le_length_mul_bound
    intro x hx
    have hxL : x ∈ (sumset op A).map (repCount op A) := (List.mem_filter.mp hx).1
    obtain ⟨s, _, rfl⟩ := List.mem_map.mp hxL
    exact repCount_le_card op A s hnodup hcancel
  have hmul : A.length * listSum P ≤ A.length * (P.length * A.length) :=
    Nat.mul_le_mul_left A.length hP
  have hcomm : A.length * (P.length * A.length) = P.length * (A.length * A.length) := by grind
  have hcomb : tau * (A.length * A.length) ≤ P.length * (A.length * A.length) := by omega
  exact Nat.le_of_mul_le_mul_right hcomb (Nat.mul_pos hA hA)

/-- Exact hypergeometric random-subset additive-energy boundary identity at K = N. -/
theorem exact_erand_boundary_identity (N : Nat) (hN : 2 ≤ N) :
    (2 * N * N - N) * (N - 2) + N * (N - 1) * (N - 1) * (N - 2) = N ^ 3 * (N - 2) := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le hN
  have hsub1 : 2 + m - 1 = m + 1 := by omega
  have hsub2 : 2 + m - 2 = m := by omega
  have hsub3 : 2 * (2 + m) * (2 + m) - (2 + m) = (2 + m) * (2 * m + 3) := by
    have : (2 + m) * (2 * m + 3) + (2 + m) = 2 * (2 + m) * (2 + m) := by grind
    omega
  have hpow : (2 + m) ^ 3 = (2 + m) * (2 + m) * (2 + m) := by simp [Nat.pow_succ]
  rw [hsub1, hsub2, hsub3, hpow]
  grind

/-- Exact symmetric involution spike identity for x-only factor bases B = -B (|B| = 2m). -/
theorem symmetric_involution_trivial_energy (m : Nat) (hm : 1 ≤ m) :
    (2 * m) * (2 * m) + 2 * m + 2 * (2 * m) * (2 * m - 2) = 3 * (2 * m) * (2 * m) - 3 * (2 * m) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hm
  grind

-- ============================================================================
-- Section 6: Exact Index-Calculus Sumset-Coverage & Omega(N^{2/3}) Barrier
-- ============================================================================

/-- Constant sumset coverage (c * |B+B| >= N) with abelian bound |B+B| <= |B|(|B|+1)/2
    forces |B|*(|B|+1) >= 2N / c (birthday/sqrt(N) factor-base floor). -/
theorem ic_coverage_requires_sqrt_fb {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (B : List α) (N c : Nat)
    (hcomm : ∀ x y, op x y = op y x)
    (hcov : N ≤ c * (sumset op B).length) :
    2 * N ≤ c * (B.length * (B.length + 1)) := by
  have htri := sumset_card_le_triangular op B hcomm
  have h1 : 2 * N ≤ 2 * (c * (sumset op B).length) := Nat.mul_le_mul_left 2 hcov
  have h2 : 2 * (c * (sumset op B).length) = c * (2 * (sumset op B).length) := by grind
  have h3 : c * (2 * (sumset op B).length) ≤ c * (B.length * (B.length + 1)) :=
    Nat.mul_le_mul_left c htri
  omega

theorem ic_coverage_strict_square_floor {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (B : List α) (N c : Nat)
    (hcomm : ∀ x y, op x y = op y x)
    (hcov : N ≤ c * (sumset op B).length) :
    2 * N ≤ c * ((B.length + 1) * (B.length + 1)) := by
  have h := ic_coverage_requires_sqrt_fb op B N c hcomm hcov
  have hle : B.length * (B.length + 1) ≤ (B.length + 1) * (B.length + 1) :=
    Nat.mul_le_mul_right (B.length + 1) (Nat.le_succ B.length)
  have hmul := Nat.mul_le_mul_left c hle
  omega

/-- Exact integer polynomial identity certifying the 3-term AM-GM inequality:
    4*(x + N)^3 = 27*x*N^2 + (2x - N)^2 * (x + 4N). -/
theorem am_gm_cubic_int_identity (x N : Int) :
    4 * (x + N) ^ 3 = 27 * x * N ^ 2 + (2 * x - N) ^ 2 * (x + 4 * N) := by
  grind

theorem int_sq_nonneg (a : Int) : (0 : Int) ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -a := by omega
    have hmul : 0 ≤ (-a) * (-a) := Int.mul_nonneg hneg hneg
    have heq : (-a) * (-a) = a * a := by grind
    omega

/-- Exact 3-term AM-GM cubic barrier in Nat: 4 * (x + N)^3 >= 27 * x * N^2. -/
theorem am_gm_cubic_nat (x N : Nat) :
    27 * x * N ^ 2 ≤ 4 * (x + N) ^ 3 := by
  have hid := am_gm_cubic_int_identity (x : Int) (N : Int)
  have hsq : (0 : Int) ≤ (2 * (x : Int) - (N : Int)) ^ 2 := by
    have h2 : (2 * (x : Int) - (N : Int)) ^ 2 =
        (2 * (x : Int) - (N : Int)) * (2 * (x : Int) - (N : Int)) := by grind
    rw [h2]
    exact int_sq_nonneg _
  have hpos : (0 : Int) ≤ (x : Int) + 4 * (N : Int) := by omega
  have hprod : (0 : Int) ≤ (2 * (x : Int) - (N : Int)) ^ 2 * ((x : Int) + 4 * (N : Int)) :=
    Int.mul_nonneg hsq hpos
  have hineq : ((27 * x * N ^ 2 : Nat) : Int) ≤ ((4 * (x + N) ^ 3 : Nat) : Int) := by
    push_cast
    omega
  exact Int.ofNat_le.mp hineq

/-- Exact index-calculus harvest + linear algebra cubic balance:
    4 * (B^3 + N)^3 >= 27 * B^3 * N^2 (equivalent to B^2 + N/B >= 3*(N/2)^{2/3}). -/
theorem ic_balance_cubic_barrier (B N : Nat) :
    27 * B ^ 3 * N ^ 2 ≤ 4 * (B ^ 3 + N) ^ 3 :=
  am_gm_cubic_nat (B ^ 3) N

/-- Unconditional m=2 Index-Calculus Omega(N^{2/3}) Total-Cost Barrier:
    For any factor-base size B >= 1 and total cost C >= B^2 + N/B (i.e. B*C >= B^3 + N),
    4 * C^3 >= 27 * N^2. -/
theorem ic_total_cost_lower_bound (B C N : Nat) (hB : 1 ≤ B)
    (hcost : B ^ 3 + N ≤ B * C) :
    27 * N ^ 2 ≤ 4 * C ^ 3 := by
  have hpow : (B ^ 3 + N) ^ 3 ≤ (B * C) ^ 3 := Nat.pow_le_pow_left hcost 3
  have hbc : (B * C) ^ 3 = B ^ 3 * C ^ 3 := Nat.mul_pow B C 3
  have hbal := ic_balance_cubic_barrier B N
  have h4 : 4 * (B ^ 3 + N) ^ 3 ≤ 4 * (B ^ 3 * C ^ 3) := by
    rw [← hbc]
    exact Nat.mul_le_mul_left 4 hpow
  have hcomb : B ^ 3 * (27 * N ^ 2) ≤ B ^ 3 * (4 * C ^ 3) := by grind
  have hB3 : 0 < B ^ 3 := Nat.pow_pos hB
  exact Nat.le_of_mul_le_mul_left hcomb hB3

/-- Exact sixth-power form of the m=2 IC barrier: 16 * C^6 >= 729 * N^4. -/
theorem ic_cost_sixth_power_bound (C N : Nat) (h : 27 * N ^ 2 ≤ 4 * C ^ 3) :
    729 * N ^ 4 ≤ 16 * C ^ 6 := by
  have hsq : (27 * N ^ 2) * (27 * N ^ 2) ≤ (4 * C ^ 3) * (4 * C ^ 3) :=
    Nat.mul_le_mul h h
  have hN4 : N ^ 2 * N ^ 2 = N ^ 4 := by rw [← Nat.pow_add]
  have hC6 : C ^ 3 * C ^ 3 = C ^ 6 := by rw [← Nat.pow_add]
  grind

/-- Pollard-rho sixth-power ceiling: R^2 <= 4*N implies R^6 <= 64*N^3. -/
theorem rho_sixth_power_upper (R N : Nat) (hR : R ^ 2 ≤ 4 * N) :
    R ^ 6 ≤ 64 * N ^ 3 := by
  have hcube : (R ^ 2) ^ 3 ≤ (4 * N) ^ 3 := Nat.pow_le_pow_left hR 3
  have hl : (R ^ 2) ^ 3 = R ^ 6 := by rw [← Nat.pow_mul]
  have hr : (4 * N) ^ 3 = 64 * N ^ 3 := by
    rw [Nat.mul_pow]
  omega

/-- Exact quantitative separation of m=2 IC over Pollard rho:
    1024 * C^6 >= 729 * N * R^6 (Omega(N^{1/6}) unconditional speedup for rho). -/
theorem ic_over_rho_sixth_power_gap (C R N : Nat)
    (hC : 27 * N ^ 2 ≤ 4 * C ^ 3) (hR : R ^ 2 ≤ 4 * N) :
    729 * N * R ^ 6 ≤ 1024 * C ^ 6 := by
  have hC6 := ic_cost_sixth_power_bound C N hC
  have hR6 := rho_sixth_power_upper R N hR
  have h1 : 729 * N * R ^ 6 ≤ 729 * N * (64 * N ^ 3) :=
    Nat.mul_le_mul_left (729 * N) hR6
  have hpow : N * N ^ 3 = N ^ 4 := by
    calc N * N ^ 3 = N ^ 1 * N ^ 3 := by rw [Nat.pow_one]
      _ = N ^ 4 := by rw [← Nat.pow_add]
  have h3 : 64 * (729 * N ^ 4) ≤ 64 * (16 * C ^ 6) :=
    Nat.mul_le_mul_left 64 hC6
  grind

/-- For EVERY prime group order N >= 2, m=2 coordinate IC strictly loses to Pollard rho (C > R). -/
theorem ic_strictly_worse_than_rho (B C R N : Nat) (hB : 1 ≤ B) (hN : 2 ≤ N)
    (hRpos : 1 ≤ R) (hcost : B ^ 3 + N ≤ B * C) (hR : R ^ 2 ≤ 4 * N) :
    R < C := by
  have hC := ic_total_cost_lower_bound B C N hB hcost
  have hgap := ic_over_rho_sixth_power_gap C R N hC hR
  have hR6pos : 0 < R ^ 6 := Nat.pow_pos hRpos
  have hstrict : 1024 * R ^ 6 < 729 * N * R ^ 6 := by
    have hlt : 1024 < 729 * N := by omega
    exact Nat.mul_lt_mul_of_pos_right hlt hR6pos
  have hC6gt : R ^ 6 < C ^ 6 := by
    have h1 : 1024 * R ^ 6 < 1024 * C ^ 6 := Nat.lt_of_lt_of_le hstrict hgap
    exact Nat.lt_of_mul_lt_mul_left h1
  apply Classical.byContradiction
  intro hle
  have hCR : C ≤ R := Nat.le_of_not_lt hle
  have hpow := Nat.pow_le_pow_left hCR 6
  omega

/-- Asymptotic Omega(N^{1/6}) dominance: for any factor k >= 1 and N >= 2*k^6, C >= k*R. -/
theorem ic_asymptotic_k_factor_worse_than_rho (B C R N k : Nat) (hB : 1 ≤ B)
    (hN : 2 * k ^ 6 ≤ N) (hcost : B ^ 3 + N ≤ B * C) (hR : R ^ 2 ≤ 4 * N) :
    k * R ≤ C := by
  have hC := ic_total_cost_lower_bound B C N hB hcost
  have hgap := ic_over_rho_sixth_power_gap C R N hC hR
  have h1 : 1024 * (k * R) ^ 6 ≤ 729 * N * R ^ 6 := by
    rw [Nat.mul_pow]
    have hcoef : 1024 * k ^ 6 ≤ 729 * N := by omega
    calc 1024 * (k ^ 6 * R ^ 6) = (1024 * k ^ 6) * R ^ 6 := (Nat.mul_assoc ..).symm
      _ ≤ (729 * N) * R ^ 6 := Nat.mul_le_mul_right (R ^ 6) hcoef
  have h2 : (k * R) ^ 6 ≤ C ^ 6 := by
    have hle : 1024 * (k * R) ^ 6 ≤ 1024 * C ^ 6 := Nat.le_trans h1 hgap
    exact Nat.le_of_mul_le_mul_left hle (by omega)
  apply Classical.byContradiction
  intro hlt
  have hgt : C < k * R := Nat.lt_of_not_ge hlt
  have hpow : C ^ 6 < (k * R) ^ 6 := Nat.pow_lt_pow_left hgt (by omega)
  omega

/-- Combined Sidon/Random-Energy Obstruction Theorem:
    Random-level additive energy E(B) <= c*|B|^2 simultaneously enforces linear doubling
    |B|^2 <= c*|B+B| AND the unconditional 4*C^3 >= 27*N^2 super-rho barrier. -/
theorem random_energy_index_calculus_obstruction {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (B : List α) (c C N : Nat)
    (hB : 1 ≤ B.length)
    (he : addEnergy op B ≤ c * (B.length * B.length))
    (hcost : B.length ^ 3 + N ≤ B.length * C) :
    B.length * B.length ≤ c * (sumset op B).length ∧ 27 * N ^ 2 ≤ 4 * C ^ 3 :=
  ⟨small_energy_implies_large_doubling op B c he,
   ic_total_cost_lower_bound B.length C N hB hcost⟩

-- ============================================================================
-- Section 7: Structural Corollaries & Tightness Benchmarks
-- ============================================================================

theorem doubling_ge_one_of_nonempty {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hne : A ≠ []) (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2) :
    1 * A.length ≤ (sumset op A).length := by
  rw [Nat.one_mul]
  exact sumset_card_ge_card op A hne hnodup hcancel

theorem energy_pos_of_nonempty {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hne : A ≠ []) (hnodup : A.Nodup)
    (hcomm : ∀ x y, op x y = op y x) :
    1 ≤ addEnergy op A := by
  have hsid := energy_ge_sidon_lower_bound op A hnodup hcomm
  have hpos : 1 ≤ A.length := length_pos_of_ne_nil_aux A hne
  have hsq : A.length ≤ A.length * A.length := Nat.le_mul_of_pos_right _ hpos
  omega

theorem energy_le_card_mul_sumset_sq {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (hnodup : A.Nodup)
    (hcancel : ∀ a b1 b2, op a b1 = op a b2 → b1 = b2) :
    addEnergy op A ≤ (sumset op A).length * (A.length * A.length) := by
  unfold addEnergy
  have hbound : ∀ v ∈ ((sumset op A).map (repCount op A)), v * v ≤ A.length * A.length := by
    intro v hv
    obtain ⟨s, _, rfl⟩ := List.mem_map.mp hv
    have h := repCount_le_card op A s hnodup hcancel
    exact Nat.mul_le_mul h h
  have hgen : ∀ (L : List Nat) (B : Nat), (∀ x ∈ L, x * x ≤ B) → listSumSq L ≤ L.length * B := by
    intro L B hL
    induction L with
    | nil => simp [listSumSq]
    | cons x xs ih =>
      have hx := hL x (List.mem_cons_self ..)
      have hxs := ih (fun y hy => hL y (List.mem_cons_of_mem x hy))
      simp only [listSumSq, List.length_cons, Nat.succ_mul]
      omega
  have h := hgen ((sumset op A).map (repCount op A)) (A.length * A.length) hbound
  simpa [List.length_map] using h

theorem sidon_sumset_ge_half_sq {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α)
    (hsid : addEnergy op A ≤ 2 * (A.length * A.length)) :
    A.length * A.length ≤ 2 * (sumset op A).length :=
  small_energy_implies_large_doubling op A 2 hsid

theorem cauchy_schwarz_singleton (x : Nat) :
    listSum [x] * listSum [x] = [x].length * listSumSq [x] := by
  simp [listSum, listSumSq]

theorem cauchy_schwarz_constant_tight (n c : Nat) :
    listSum (List.replicate n c) * listSum (List.replicate n c) =
      (List.replicate n c).length * listSumSq (List.replicate n c) := by
  rw [listSum_replicate, listSumSq_replicate, List.length_replicate]
  grind

theorem interval_energy_strictly_beats_sidon (K : Nat) (hK : 4 ≤ K) :
    3 * (2 * K ^ 2 - K) < 3 * addEnergy (· + ·) (interval K) := by
  rw [interval_addEnergy_closed_form]
  have hsq : K ^ 2 = K * K := by simp [Nat.pow_succ, Nat.mul_comm]
  have hcube : K ^ 3 = K * (K * K) := by simp [Nat.pow_succ, Nat.mul_comm]
  have h1 : 4 * (K * K) ≤ K * (K * K) := Nat.mul_le_mul_right (K * K) hK
  have h2 : K ≤ K * K := Nat.le_mul_of_pos_right K (by omega)
  omega

theorem interval_doubling_exact_gap (K : Nat) (hK : 1 ≤ K) :
    (sumset (· + ·) (interval K)).length + 1 = 2 * (interval K).length := by
  rw [interval_sumset_card, interval_length]
  omega

theorem interval_peak_multiplicity_exact (K : Nat) (hK : 1 ≤ K) :
    repCount (· + ·) (interval K) (K + 1) = (interval K).length := by
  rw [interval_repCount_eq, intervalRep_peak K hK, interval_length]

theorem interval_all_reps_le_card (K s : Nat) :
    repCount (· + ·) (interval K) s ≤ (interval K).length := by
  rw [interval_repCount_eq, interval_length]
  exact intervalRep_le_K K s

theorem subgroup_doubling_lt_interval (K : Nat) (hK : 2 ≤ K) :
    K < 2 * K - 1 := by omega

theorem pairSums_nil {α : Type} (op : α → α → α) :
    pairSums op [] = [] := rfl

theorem sumset_nil {α : Type} [BEq α] (op : α → α → α) :
    sumset op [] = [] := rfl

theorem addEnergy_nil {α : Type} [BEq α] (op : α → α → α) :
    addEnergy op [] = 0 := rfl

theorem sumset_singleton_card {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (a : α) :
    (sumset op [a]).length = 1 := by
  simp [sumset, pairSums, dedup]

theorem addEnergy_singleton {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (a : α) :
    addEnergy op [a] = 1 := by
  simp [addEnergy, sumset, pairSums, repCount, dedup, listSumSq]

theorem ic_balance_attained_at_cbrt (m : Nat) :
    4 * ((m ^ 3) + 2 * m ^ 3) ^ 3 = 27 * (m ^ 3) * (2 * m ^ 3) ^ 2 := by
  have h1 : m ^ 3 + 2 * m ^ 3 = 3 * m ^ 3 := by omega
  rw [h1, Nat.mul_pow, Nat.mul_pow]
  have h2 : (m ^ 3) ^ 3 = m ^ 3 * (m ^ 3) ^ 2 := by
    simp [Nat.pow_succ, Nat.mul_comm]
  rw [h2]
  grind

theorem bsg_high_energy_forces_large_peak {α : Type} [BEq α] [LawfulBEq α]
    (op : α → α → α) (A : List α) (M : Nat)
    (hgt : M * (A.length * A.length) < addEnergy op A) :
    ∃ s ∈ sumset op A, M < repCount op A s := by
  apply Classical.byContradiction
  intro hall
  have hle : ∀ s ∈ sumset op A, repCount op A s ≤ M := by
    intro s hs
    apply Classical.byContradiction
    intro hlt
    exact hall ⟨s, hs, Nat.lt_of_not_ge hlt⟩
  have hbound := energy_le_max_rep_mul_sq op A M hle
  omega

theorem bidirectional_decoupling_energy_gap (K : Nat) (hK : 6 ≤ K) :
    2 * (2 * K ^ 2 - K) < (2 * K ^ 3 + K) / 3 := by
  have hsq : K ^ 2 = K * K := by simp [Nat.pow_succ, Nat.mul_comm]
  have hcube : K ^ 3 = K * (K * K) := by simp [Nat.pow_succ, Nat.mul_comm]
  have h1 : 6 * (K * K) ≤ K * (K * K) := Nat.mul_le_mul_right (K * K) hK
  omega

theorem threefold_sumset_trivial_upper (K : Nat) :
    K * (K * (K + 1) / 2) ≤ K ^ 3 := by
  have h1 : K * (K + 1) / 2 ≤ K * K := by
    have h2 : K * (K + 1) ≤ 2 * (K * K) := by
      rw [Nat.mul_add, Nat.mul_one]
      have : K ≤ K * K := by
        cases K with
        | zero => simp
        | succ m => exact Nat.le_mul_of_pos_right (m + 1) (Nat.succ_pos m)
      omega
    omega
  have hcube : K ^ 3 = K * (K * K) := by simp [Nat.pow_succ, Nat.mul_comm]
  rw [hcube]
  exact Nat.mul_le_mul_left K h1

-- Axiom footprint audit checks (standard core axioms only)
#print axioms cauchy_schwarz_additive_energy
#print axioms additive_energy_le_cube
#print axioms energy_ge_sidon_lower_bound
#print axioms sumset_card_le_triangular
#print axioms interval_sumset_card
#print axioms interval_addEnergy_closed_form
#print axioms subgroup_energy_exact
#print axioms bsg_popular_sum_count_lower_bound
#print axioms ic_total_cost_lower_bound
#print axioms ic_strictly_worse_than_rho
#print axioms ic_asymptotic_k_factor_worse_than_rho
#print axioms random_energy_index_calculus_obstruction

end AdditiveCombBsgSumProduct
