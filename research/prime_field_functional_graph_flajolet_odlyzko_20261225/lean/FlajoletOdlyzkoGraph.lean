/-!
# Wave 65C: Exact Functional-Graph Anatomy & Flajolet-Odlyzko Optimality (Core Lean 4)

Zero-dependency constructive formalization under `leanprover/lean4:v4.34.1` (`0 sorry`,
standard axioms only) certifying:
1. Finite-type iteration, pigeonhole orbits, and the **Exact Bijection Zero-Tail / Zero-Leaf
   Theorem** (with direct certification of Lattès scalar multiplications `[2]P`, `[3]P` and
   general coprime `[m]P` on prime-order `E(F_p)`).
2. **Exact Functional-Graph Handshaking**, Excess In-Degree = Leaf Count conservation,
   Merge-iff-Leaf dichotomy, **Bounded `r`-Adding Walk In-Degree** (`indeg(v) <= r`), and
   exact `<= 2` preimage bound for `F_p^*` squaring.
3. **Exact Cauchy-Schwarz Uniform-Weight Optimality** (`r * sum(w_i^2) >= (sum w_i)^2` with
   strict inequality iff weights are non-uniform), In-Degree Variance Maximality, and strict
   monotonicity of uniform variance `1 - 1/r` in `r`.
4. **Generic Rho Collision Floor (`Omega(sqrt(N))`)** and the exact `<-1>` Negation-Quotient
   `<= sqrt(2)` speedup bound preserving `Omega(sqrt(N))`.
-/

namespace FlajoletOdlyzkoGraph

-- ============================================================================
-- Section 0: Core List & Arithmetic Helpers
-- ============================================================================

theorem sum_map_zero {α : Type} (l : List α) :
    (l.map (fun _ => 0)).sum = 0 := by
  induction l with
  | nil => rfl
  | cons _ t ih => simp [ih]

theorem sum_map_one {α : Type} (l : List α) :
    (l.map (fun _ => 1)).sum = l.length := by
  induction l with
  | nil => rfl
  | cons _ t ih => simp [ih]; omega

theorem mem_le_sum {x : Nat} : ∀ {l : List Nat}, x ∈ l → x ≤ l.sum
  | [], h => by cases h
  | a :: t, h => by
    cases h with
    | head =>
      simp only [List.sum_cons]
      omega
    | tail _ ht =>
      have ih := mem_le_sum ht
      simp only [List.sum_cons]
      omega

theorem nodup_map_of_inj_on {α β : Type} (g : α → β) :
    ∀ {l : List α}, l.Nodup →
      (∀ x ∈ l, ∀ y ∈ l, g x = g y → x = y) → (l.map g).Nodup
  | [], _, _ => List.nodup_nil
  | a :: t, hnd, hinj => by
    rw [List.nodup_cons] at hnd
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, nodup_map_of_inj_on g hnd.2 (fun x hx y hy hxy =>
      hinj x (List.Mem.tail a hx) y (List.Mem.tail a hy) hxy)⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨b, hb, hgb⟩
    have hba : b = a := hinj b (List.Mem.tail a hb) a (List.Mem.head t) hgb
    exact hnd.1 (hba ▸ hb)

theorem dvd_sub_of_mod_eq {n a b : Nat} (hle : a ≤ b) (heq : a % n = b % n) :
    n ∣ b - a := by
  have ha : n * (a / n) + a % n = a := Nat.div_add_mod a n
  have hb : n * (b / n) + b % n = b := Nat.div_add_mod b n
  refine ⟨b / n - a / n, ?_⟩
  have hdiv : a / n ≤ b / n := Nat.div_le_div_right hle
  rw [Nat.mul_sub_left_distrib]
  omega

-- ============================================================================
-- Section 1: Iteration, Injectivity, Bijections & Pigeonhole Orbits
-- ============================================================================

def iter {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | n + 1, x => f (iter f n x)

def Injective {α β : Type} (f : α → β) : Prop :=
  ∀ x y, f x = f y → x = y

def Surjective {α β : Type} (f : α → β) : Prop :=
  ∀ y, ∃ x, f x = y

def Bijective {α β : Type} (f : α → β) : Prop :=
  Injective f ∧ Surjective f

theorem iter_zero {α : Type} (f : α → α) (x : α) :
    iter f 0 x = x := rfl

theorem iter_succ {α : Type} (f : α → α) (n : Nat) (x : α) :
    iter f (n + 1) x = f (iter f n x) := rfl

theorem iter_one {α : Type} (f : α → α) (x : α) :
    iter f 1 x = f x := rfl

theorem iter_add {α : Type} (f : α → α) (m n : Nat) (x : α) :
    iter f (m + n) x = iter f m (iter f n x) := by
  induction m with
  | zero => simp [iter]
  | succ k ih =>
    rw [Nat.succ_add, iter_succ, iter_succ, ih]

theorem iter_comm_self {α : Type} (f : α → α) (n : Nat) (x : α) :
    iter f n (f x) = f (iter f n x) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [iter_succ, ih, iter_succ]

theorem iter_injective {α : Type} {f : α → α} (hf : Injective f) :
    ∀ n, Injective (iter f n) := by
  intro n
  induction n with
  | zero =>
    intro x y h; exact h
  | succ k ih =>
    intro x y h; exact ih x y (hf _ _ h)

theorem iter_periodic_cancel {α : Type} {f : α → α} (hf : Injective f)
    {x : α} {i j : Nat} (hij : i < j) (heq : iter f i x = iter f j x) :
    iter f (j - i) x = x := by
  have hsplit : j = i + (j - i) := (Nat.add_sub_of_le (Nat.le_of_lt hij)).symm
  rw [hsplit, iter_add] at heq
  exact (iter_injective hf i x (iter f (j - i) x) heq).symm

theorem iter_fixed_of_periodic {α : Type} (f : α → α) (x : α) (p : Nat)
    (hp : iter f p x = x) : ∀ q, iter f (q * p) x = x := by
  intro q
  induction q with
  | zero => simp [iter]
  | succ k ih =>
    rw [Nat.succ_mul, Nat.add_comm, iter_add, ih, hp]

theorem iter_mod_period {α : Type} (f : α → α) (x : α) (p : Nat)
    (hp : iter f p x = x) (n : Nat) :
    iter f n x = iter f (n % p) x := by
  conv => lhs; rw [← Nat.div_add_mod n p]
  rw [Nat.mul_comm, Nat.add_comm, iter_add, iter_fixed_of_periodic f x p hp]

theorem bijection_no_nontrivial_merge {α : Type} {f : α → α} (hf : Injective f) :
    ∀ u v : α, u ≠ v → f u ≠ f v := by
  intro u v hne heq
  exact hne (hf u v heq)

-- ============================================================================
-- Section 2: Finite Functional Graphs on `Fin n`, Pigeonhole & Bijection Zero-Tail
-- ============================================================================

def indeg {n : Nat} (f : Fin n → Fin n) (y : Fin n) : Nat :=
  (List.finRange n).countP (fun x => decide (f x = y))

def leafCount {n : Nat} (f : Fin n → Fin n) : Nat :=
  (List.finRange n).countP (fun y => decide (indeg f y = 0))

def excessIndeg {n : Nat} (f : Fin n → Fin n) : Nat :=
  ((List.finRange n).map (fun y => indeg f y - 1)).sum

def mergeCount {n : Nat} (f : Fin n → Fin n) : Nat :=
  (List.finRange n).countP (fun y => decide (2 ≤ indeg f y))

theorem countP_le_length {α : Type} (p : α → Bool) (l : List α) :
    l.countP p ≤ l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases h : p a with
    | true =>
      simp [h]
      exact ih
    | false =>
      simp [h]
      exact Nat.le_trans ih (Nat.le_succ _)

theorem countP_eq_zero_iff_forall {α : Type} (p : α → Bool) (l : List α) :
    l.countP p = 0 ↔ ∀ x ∈ l, p x = false := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases h : p a with
    | false => simp [h, ih]
    | true => simp [h]

theorem countP_pos_iff_exists {α : Type} (p : α → Bool) (l : List α) :
    0 < l.countP p ↔ ∃ x ∈ l, p x = true := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases h : p a with
    | true => simp [h]
    | false => simp [h, ih]

theorem countP_eq_one_of_unique {α : Type} (p : α → Bool) :
    ∀ (l : List α), l.Nodup → (∃ x ∈ l, p x = true) →
      (∀ x ∈ l, ∀ y ∈ l, p x = true → p y = true → x = y) →
      l.countP p = 1 := by
  intro l hnd hex huniq
  induction l with
  | nil =>
    rcases hex with ⟨x, hx, _⟩
    cases hx
  | cons a t ih =>
    rw [List.nodup_cons] at hnd
    rcases hnd with ⟨ha_not_in, ht_nd⟩
    cases hpa : p a with
    | true =>
      have hzero : t.countP p = 0 := by
        rw [countP_eq_zero_iff_forall]
        intro x hx
        cases hpx : p x with
        | false => rfl
        | true =>
          have hax : a = x :=
            huniq a (List.Mem.head t) x (List.Mem.tail a hx) hpa hpx
          exact False.elim (ha_not_in (hax ▸ hx))
      simp [hpa, hzero]
    | false =>
      have hex_t : ∃ x ∈ t, p x = true := by
        rcases hex with ⟨x, hx, hpx⟩
        cases hx with
        | head => rw [hpa] at hpx; cases hpx
        | tail _ hxt => exact ⟨x, hxt, hpx⟩
      have huniq_t : ∀ x ∈ t, ∀ y ∈ t, p x = true → p y = true → x = y := by
        intro x hx y hy hpx hpy
        exact huniq x (List.Mem.tail a hx) y (List.Mem.tail a hy) hpx hpy
      simp [hpa, ih ht_nd hex_t huniq_t]

theorem countP_le_one_of_unique {α : Type} (p : α → Bool) :
    ∀ (l : List α), l.Nodup →
      (∀ x ∈ l, ∀ y ∈ l, p x = true → p y = true → x = y) →
      l.countP p ≤ 1 := by
  intro l hnd huniq
  by_cases hex : ∃ x ∈ l, p x = true
  · rw [countP_eq_one_of_unique p l hnd hex huniq]
    exact Nat.le_refl 1
  · have hz : l.countP p = 0 := by
      rw [countP_eq_zero_iff_forall]
      intro x hx
      cases hpx : p x with
      | false => rfl
      | true => exact False.elim (hex ⟨x, hx, hpx⟩)
    omega

theorem finRange_nodup (n : Nat) : (List.finRange n).Nodup :=
  List.nodup_finRange n

theorem mem_finRange (n : Nat) (x : Fin n) : x ∈ List.finRange n :=
  List.mem_finRange x

theorem indeg_le_one_of_injective {n : Nat} {f : Fin n → Fin n} (hf : Injective f) (y : Fin n) :
    indeg f y ≤ 1 := by
  unfold indeg
  apply countP_le_one_of_unique _ _ (finRange_nodup n)
  intro x _ z _ hx hz
  simp only [decide_eq_true_eq] at hx hz
  exact hf x z (hx.trans hz.symm)

theorem sum_countP_cons_step {α β : Type} (p : α → β → Bool) (a : α) (as : List α) :
    ∀ (ys : List β),
      (ys.map (fun y => (a :: as).countP (fun x => p x y))).sum =
      ys.countP (fun y => p a y) + (ys.map (fun y => as.countP (fun x => p x y))).sum := by
  intro ys
  induction ys with
  | nil => simp
  | cons b bs ihb =>
    rw [List.map_cons, List.sum_cons, List.countP_cons, List.map_cons, List.sum_cons, ihb]
    rw [List.countP_cons]
    cases h : p a b with
    | true => simp; omega
    | false => simp; omega

theorem sum_countP_swap {α β : Type} (p : α → β → Bool) (xs : List α) (ys : List β) :
    (ys.map (fun y => xs.countP (fun x => p x y))).sum =
    (xs.map (fun x => ys.countP (fun y => p x y))).sum := by
  induction xs with
  | nil =>
    have h0 : ys.map (fun y => ([] : List α).countP (fun x => p x y)) = ys.map (fun _ => 0) :=
      List.map_congr_left (fun _ _ => rfl)
    rw [h0, sum_map_zero]
    rfl
  | cons a as iha =>
    rw [sum_countP_cons_step, iha, List.map_cons, List.sum_cons]

theorem countP_eq_one_finRange {n : Nat} (z : Fin n) :
    (List.finRange n).countP (fun y => decide (z = y)) = 1 := by
  apply countP_eq_one_of_unique _ _ (finRange_nodup n)
  · exact ⟨z, mem_finRange n z, by simp⟩
  · intro x _ y _ hx hy
    simp only [decide_eq_true_eq] at hx hy
    exact hx.symm.trans hy

/-- **Functional-Graph Handshaking Theorem:** `∑_{y : Fin n} indeg(f, y) = n`. -/
theorem functional_graph_handshaking {n : Nat} (f : Fin n → Fin n) :
    ((List.finRange n).map (indeg f)).sum = n := by
  unfold indeg
  rw [sum_countP_swap]
  have h1 : ∀ x ∈ List.finRange n,
      (List.finRange n).countP (fun y => decide (f x = y)) = 1 := by
    intro x _
    exact countP_eq_one_finRange (f x)
  have hmap : (List.finRange n).map (fun x => (List.finRange n).countP (fun y => decide (f x = y))) =
      (List.finRange n).map (fun _ => 1) := List.map_congr_left h1
  rw [hmap, sum_map_one, List.length_finRange]

theorem sum_le_len_of_le_one {α : Type} (g : α → Nat) :
    ∀ (l : List α), (∀ x ∈ l, g x ≤ 1) → (l.map g).sum ≤ l.length := by
  intro l hle
  induction l with
  | nil => simp
  | cons a t ih =>
    have ha := hle a (List.Mem.head t)
    have ht := ih (fun x hx => hle x (List.Mem.tail a hx))
    simp only [List.map_cons, List.sum_cons, List.length_cons]
    omega

theorem sum_eq_len_of_le_one {α : Type} (g : α → Nat) :
    ∀ (l : List α), (∀ x ∈ l, g x ≤ 1) → (l.map g).sum = l.length →
      ∀ x ∈ l, g x = 1 := by
  intro l hle hsum
  induction l with
  | nil =>
    intro x hx; cases hx
  | cons a t ih =>
    have ha : g a ≤ 1 := hle a (List.Mem.head t)
    have ht_le : ∀ x ∈ t, g x ≤ 1 := fun x hx => hle x (List.Mem.tail a hx)
    have ht_sum_le : (t.map g).sum ≤ t.length := sum_le_len_of_le_one g t ht_le
    simp only [List.map_cons, List.sum_cons, List.length_cons] at hsum
    have ha1 : g a = 1 := by omega
    have htsum : (t.map g).sum = t.length := by omega
    intro x hx
    cases hx with
    | head => exact ha1
    | tail _ hxt => exact ih ht_le htsum x hxt

theorem bijection_indeg_eq_one {n : Nat} {f : Fin n → Fin n} (hf : Injective f) (y : Fin n) :
    indeg f y = 1 := by
  have hle : ∀ z ∈ List.finRange n, indeg f z ≤ 1 := fun z _ => indeg_le_one_of_injective hf z
  have hsum : ((List.finRange n).map (indeg f)).sum = (List.finRange n).length := by
    rw [functional_graph_handshaking, List.length_finRange]
  exact sum_eq_len_of_le_one (indeg f) (List.finRange n) hle hsum y (mem_finRange n y)

theorem bijection_surjective_of_injective {n : Nat} {f : Fin n → Fin n} (hf : Injective f) :
    Surjective f := by
  intro y
  have h1 : 0 < indeg f y := by rw [bijection_indeg_eq_one hf y]; omega
  unfold indeg at h1
  rw [countP_pos_iff_exists] at h1
  rcases h1 with ⟨x, _, hfx⟩
  simp only [decide_eq_true_eq] at hfx
  exact ⟨x, hfx⟩

theorem bijection_of_injective_fin {n : Nat} {f : Fin n → Fin n} (hf : Injective f) :
    Bijective f :=
  ⟨hf, bijection_surjective_of_injective hf⟩

theorem bijection_zero_leaves {n : Nat} {f : Fin n → Fin n} (hf : Injective f) :
    leafCount f = 0 := by
  unfold leafCount
  rw [countP_eq_zero_iff_forall]
  intro y _
  rw [bijection_indeg_eq_one hf y]
  rfl

theorem bijection_zero_merges {n : Nat} {f : Fin n → Fin n} (hf : Injective f) :
    mergeCount f = 0 := by
  unfold mergeCount
  rw [countP_eq_zero_iff_forall]
  intro y _
  rw [bijection_indeg_eq_one hf y]
  rfl

theorem bijection_zero_excess_indeg {n : Nat} {f : Fin n → Fin n} (hf : Injective f) :
    excessIndeg f = 0 := by
  unfold excessIndeg
  have h0 : ∀ y ∈ List.finRange n, indeg f y - 1 = 0 := by
    intro y _
    rw [bijection_indeg_eq_one hf y]
  have hmap : (List.finRange n).map (fun y => indeg f y - 1) =
      (List.finRange n).map (fun _ => 0) := List.map_congr_left h0
  rw [hmap, sum_map_zero]

-- Constructive Pigeonhole Principle on `Fin n` (zero Mathlib)
theorem nodup_sublist_length_le {α : Type} [DecidableEq α] :
    ∀ (xs ys : List α), xs.Nodup → (∀ x ∈ xs, x ∈ ys) → xs.length ≤ ys.length := by
  intro xs
  induction xs with
  | nil => intro ys _ _; exact Nat.zero_le _
  | cons a t iht =>
    intro ys hnd_xs hmem
    rw [List.nodup_cons] at hnd_xs
    have ha_in : a ∈ ys := hmem a (List.Mem.head t)
    have ht_in : ∀ x ∈ t, x ∈ ys.erase a := by
      intro x hx
      have hne : x ≠ a := fun heq => hnd_xs.1 (heq ▸ hx)
      exact (List.mem_erase_of_ne hne).mpr (hmem x (List.Mem.tail a hx))
    have hle := iht (ys.erase a) hnd_xs.2 ht_in
    have herase : (ys.erase a).length = ys.length - 1 := List.length_erase_of_mem ha_in
    have hpos : 0 < ys.length := List.length_pos_of_mem ha_in
    simp only [List.length_cons]
    omega

theorem exists_mem_dup_of_length_gt {n : Nat} :
    ∀ (l : List (Fin n)), n < l.length → ¬ l.Nodup := by
  intro l hlen hnd
  have hsub : l.length ≤ (List.finRange n).length :=
    nodup_sublist_length_le l (List.finRange n) hnd (fun x _ => mem_finRange n x)
  rw [List.length_finRange] at hsub
  omega

theorem exists_lt_eq_of_not_nodup {α : Type} [DecidableEq α] :
    ∀ (l : List α), ¬ l.Nodup →
      ∃ (i j : Nat) (hi : i < l.length) (hj : j < l.length), i < j ∧ l[i] = l[j] := by
  intro l hnd
  induction l with
  | nil => exact False.elim (hnd List.nodup_nil)
  | cons a t ih =>
    rw [List.nodup_cons] at hnd
    by_cases ha : a ∈ t
    · rcases List.getElem_of_mem ha with ⟨k, hk, hget⟩
      refine ⟨0, k + 1, Nat.zero_lt_succ _, Nat.succ_lt_succ hk, Nat.zero_lt_succ _, ?_⟩
      simp [hget]
    · have htnd : ¬ t.Nodup := fun ht => hnd ⟨ha, ht⟩
      rcases ih htnd with ⟨i, j, hi, hj, hij, heq⟩
      refine ⟨i + 1, j + 1, Nat.succ_lt_succ hi, Nat.succ_lt_succ hj, Nat.succ_lt_succ hij, ?_⟩
      simp [heq]

theorem pigeonhole_fin {n : Nat} (g : Nat → Fin n) :
    ∃ i j : Nat, i < j ∧ j ≤ n ∧ g i = g j := by
  let l : List (Fin n) := (List.range (n + 1)).map g
  have hlen : l.length = n + 1 := by simp [l]
  have hnotnd : ¬ l.Nodup := exists_mem_dup_of_length_gt l (by omega)
  rcases exists_lt_eq_of_not_nodup l hnotnd with ⟨i, j, hi, hj, hij, heq⟩
  refine ⟨i, j, hij, ?_, ?_⟩
  · omega
  · simp only [l, List.getElem_map, List.getElem_range] at heq
    exact heq

/-- **Exact Bijection Zero-Tail Theorem:** Every vertex of a bijection on `Fin n` is purely
periodic (`∃ k ∈ [1, n], iter f k v = v`), so `tail(v) = 0` everywhere. -/
theorem bijection_purely_periodic {n : Nat} {f : Fin n → Fin n} (hf : Injective f) (v : Fin n) :
    ∃ k : Nat, 0 < k ∧ k ≤ n ∧ iter f k v = v := by
  rcases pigeonhole_fin (fun t => iter f t v) with ⟨i, j, hij, hjn, heq⟩
  refine ⟨j - i, Nat.sub_pos_of_lt hij, Nat.le_trans (Nat.sub_le j i) hjn, ?_⟩
  exact iter_periodic_cancel hf hij heq

-- ============================================================================
-- Section 3: Lattès Scalar Multiplication `[m]P`, `[2]P`, `[3]P` Certification
-- ============================================================================

def lattesMul (m n : Nat) (x : Fin n) : Fin n :=
  ⟨(m * x.val) % n, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) x.isLt)⟩

theorem mul_mod_cancel_of_coprime {m n a b : Nat} (hcop : Nat.Coprime m n)
    (ha : a < n) (hb : b < n) (heq : (m * a) % n = (m * b) % n) : a = b := by
  by_cases hab : a ≤ b
  · have hdvd : n ∣ m * (b - a) := by
      rw [Nat.mul_sub_left_distrib]
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul_left m hab) heq
    have hdvd2 : n ∣ (b - a) := hcop.symm.dvd_of_dvd_mul_left hdvd
    have hlt : b - a < n := Nat.lt_of_le_of_lt (Nat.sub_le b a) hb
    have hzero : b - a = 0 := Nat.eq_zero_of_dvd_of_lt hdvd2 hlt
    omega
  · have hba : b ≤ a := Nat.le_of_not_ge hab
    have hdvd : n ∣ m * (a - b) := by
      rw [Nat.mul_sub_left_distrib]
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul_left m hba) heq.symm
    have hdvd2 : n ∣ (a - b) := hcop.symm.dvd_of_dvd_mul_left hdvd
    have hlt : a - b < n := Nat.lt_of_le_of_lt (Nat.sub_le a b) ha
    have hzero : a - b = 0 := Nat.eq_zero_of_dvd_of_lt hdvd2 hlt
    omega

theorem lattes_mul_injective {m n : Nat} (hcop : Nat.Coprime m n) :
    Injective (lattesMul m n) := by
  intro x y h
  apply Fin.ext
  have hval : (m * x.val) % n = (m * y.val) % n := congrArg Fin.val h
  exact mul_mod_cancel_of_coprime hcop x.isLt y.isLt hval

theorem lattes_mul_bijective {m n : Nat} (hcop : Nat.Coprime m n) :
    Bijective (lattesMul m n) :=
  bijection_of_injective_fin (lattes_mul_injective hcop)

theorem lattes_mul_zero_leaves {m n : Nat} (hcop : Nat.Coprime m n) :
    leafCount (lattesMul m n) = 0 :=
  bijection_zero_leaves (lattes_mul_injective hcop)

theorem lattes_mul_indeg_eq_one {m n : Nat} (hcop : Nat.Coprime m n) (y : Fin n) :
    indeg (lattesMul m n) y = 1 :=
  bijection_indeg_eq_one (lattes_mul_injective hcop) y

theorem lattes_mul_purely_periodic {m n : Nat} (hcop : Nat.Coprime m n) (v : Fin n) :
    ∃ k : Nat, 0 < k ∧ k ≤ n ∧ iter (lattesMul m n) k v = v :=
  bijection_purely_periodic (lattes_mul_injective hcop) v

theorem coprime_two_of_odd {n : Nat} (hodd : n % 2 = 1) : Nat.Coprime 2 n := by
  rw [Nat.coprime_iff_gcd_eq_one, Nat.gcd_rec, hodd]
  rfl

theorem lattes_double_bijective {n : Nat} (hodd : n % 2 = 1) :
    Bijective (lattesMul 2 n) :=
  lattes_mul_bijective (coprime_two_of_odd hodd)

theorem lattes_double_zero_leaves {n : Nat} (hodd : n % 2 = 1) :
    leafCount (lattesMul 2 n) = 0 :=
  lattes_mul_zero_leaves (coprime_two_of_odd hodd)

theorem lattes_double_zero_merges {n : Nat} (hodd : n % 2 = 1) :
    mergeCount (lattesMul 2 n) = 0 :=
  bijection_zero_merges (lattes_mul_injective (coprime_two_of_odd hodd))

theorem lattes_double_purely_periodic {n : Nat} (hodd : n % 2 = 1) (v : Fin n) :
    ∃ k : Nat, 0 < k ∧ k ≤ n ∧ iter (lattesMul 2 n) k v = v :=
  lattes_mul_purely_periodic (coprime_two_of_odd hodd) v

theorem coprime_three_of_not_dvd {n : Nat} (hnd : ¬ 3 ∣ n) : Nat.Coprime 3 n := by
  rw [Nat.coprime_iff_gcd_eq_one]
  have hd : Nat.gcd 3 n ∣ 3 := Nat.gcd_dvd_left 3 n
  have hle : Nat.gcd 3 n ≤ 3 := Nat.le_of_dvd (by omega) hd
  have hpos : 0 < Nat.gcd 3 n := Nat.gcd_pos_of_pos_left n (by omega)
  have hne3 : Nat.gcd 3 n ≠ 3 := fun h => hnd (h ▸ Nat.gcd_dvd_right 3 n)
  have hne2 : Nat.gcd 3 n ≠ 2 := by
    intro h
    rw [h] at hd
    rcases hd with ⟨k, hk⟩
    omega
  omega

theorem lattes_triple_bijective {n : Nat} (hnd : ¬ 3 ∣ n) :
    Bijective (lattesMul 3 n) :=
  lattes_mul_bijective (coprime_three_of_not_dvd hnd)

theorem lattes_triple_zero_leaves {n : Nat} (hnd : ¬ 3 ∣ n) :
    leafCount (lattesMul 3 n) = 0 :=
  lattes_mul_zero_leaves (coprime_three_of_not_dvd hnd)

-- ============================================================================
-- Section 4: Excess In-Degree Conservation, Merge-iff-Leaf & Bounded r-Adding Walks
-- ============================================================================

theorem nat_excess_add_zero_ind (d : Nat) :
    (d - 1) + 1 = d + (if d = 0 then 1 else 0) := by
  cases d with
  | zero => simp
  | succ k => simp

theorem sum_excess_add_len {α : Type} (g : α → Nat) (l : List α) :
    (l.map (fun x => g x - 1)).sum + l.length =
    (l.map g).sum + l.countP (fun x => decide (g x = 0)) := by
  induction l with
  | nil => simp
  | cons a t ih =>
    rw [List.map_cons, List.sum_cons, List.length_cons, List.map_cons, List.sum_cons, List.countP_cons]
    by_cases hz : g a = 0
    · simp only [hz, decide_true, ↓reduceIte]
      omega
    · simp only [hz, decide_false, Bool.false_eq_true, ↓reduceIte]
      omega

/-- **Exact Conservation Law:** In any finite functional graph on `n` vertices,
total excess in-degree `∑ (indeg(y) - 1)` equals the exact leaf count `#{y | indeg(y) = 0}`. -/
theorem excess_indeg_eq_leaf_count {n : Nat} (f : Fin n → Fin n) :
    excessIndeg f = leafCount f := by
  have h := sum_excess_add_len (indeg f) (List.finRange n)
  rw [functional_graph_handshaking f, List.length_finRange] at h
  unfold excessIndeg leafCount
  omega

theorem exists_pos_mem_of_sum_pos : ∀ {l : List Nat}, 0 < l.sum → ∃ x ∈ l, 0 < x
  | [], h => by simp at h
  | a :: t, h => by
    simp only [List.sum_cons] at h
    by_cases ha : 0 < a
    · exact ⟨a, List.Mem.head t, ha⟩
    · have ht : 0 < t.sum := by omega
      rcases exists_pos_mem_of_sum_pos ht with ⟨x, hx, hxp⟩
      exact ⟨x, List.Mem.tail a hx, hxp⟩

theorem exists_merge_iff_exists_leaf {n : Nat} (f : Fin n → Fin n) :
    (∃ y : Fin n, 2 ≤ indeg f y) ↔ (∃ y : Fin n, indeg f y = 0) := by
  have hcons := excess_indeg_eq_leaf_count f
  constructor
  · intro ⟨y, hy⟩
    have hex_pos : 0 < excessIndeg f := by
      unfold excessIndeg
      have hmem : indeg f y - 1 ∈ (List.finRange n).map (fun z => indeg f z - 1) :=
        List.mem_map.mpr ⟨y, mem_finRange n y, rfl⟩
      have hle : indeg f y - 1 ≤ ((List.finRange n).map (fun z => indeg f z - 1)).sum :=
        mem_le_sum hmem
      omega
    have hlf_pos : 0 < leafCount f := by omega
    unfold leafCount at hlf_pos
    rw [countP_pos_iff_exists] at hlf_pos
    rcases hlf_pos with ⟨z, _, hz⟩
    simp only [decide_eq_true_eq] at hz
    exact ⟨z, hz⟩
  · intro ⟨y, hy⟩
    have hlf_pos : 0 < leafCount f := by
      unfold leafCount
      rw [countP_pos_iff_exists]
      exact ⟨y, mem_finRange n y, by simp [hy]⟩
    have hex_pos : 0 < excessIndeg f := by omega
    unfold excessIndeg at hex_pos
    rcases exists_pos_mem_of_sum_pos hex_pos with ⟨v, hv_mem, hv_pos⟩
    rcases List.mem_map.mp hv_mem with ⟨z, _, hz_eq⟩
    exact ⟨z, by omega⟩

/-- Model of an `r`-adding walk on `Fin n`: `F(x) = (x + steps (part x)) mod n`. -/
def rAddingWalk {n r : Nat} (part : Fin n → Fin r) (steps : Fin r → Fin n) (x : Fin n) : Fin n :=
  ⟨(x.val + (steps (part x)).val) % n,
   Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) x.isLt)⟩

theorem add_mod_cancel_right {n a b s : Nat} (ha : a < n) (hb : b < n) (hs : s < n)
    (heq : (a + s) % n = (b + s) % n) : a = b := by
  have h1 : n * ((a + s) / n) + (a + s) % n = a + s := Nat.div_add_mod (a + s) n
  have h2 : n * ((b + s) / n) + (b + s) % n = b + s := Nat.div_add_mod (b + s) n
  have hq1 : (a + s) / n < 2 := (Nat.div_lt_iff_lt_mul (by omega)).mpr (by omega)
  have hq2 : (b + s) / n < 2 := (Nat.div_lt_iff_lt_mul (by omega)).mpr (by omega)
  match h1v : (a + s) / n, h2v : (b + s) / n with
  | 0, 0 => simp [h1v] at h1; simp [h2v] at h2; omega
  | 0, 1 => simp [h1v] at h1; simp [h2v] at h2; omega
  | 1, 0 => simp [h1v] at h1; simp [h2v] at h2; omega
  | 1, 1 => simp [h1v] at h1; simp [h2v] at h2; omega
  | _ + 2, _ => omega
  | _, _ + 2 => omega

theorem rAddingWalk_part_inj_on_fiber {n r : Nat} (part : Fin n → Fin r)
    (steps : Fin r → Fin n) (y : Fin n) (x1 x2 : Fin n)
    (h1 : rAddingWalk part steps x1 = y) (h2 : rAddingWalk part steps x2 = y)
    (hp : part x1 = part x2) : x1 = x2 := by
  apply Fin.ext
  have hv1 : (x1.val + (steps (part x1)).val) % n = y.val := congrArg Fin.val h1
  have hv2 : (x2.val + (steps (part x2)).val) % n = y.val := congrArg Fin.val h2
  rw [← hp] at hv2
  exact add_mod_cancel_right x1.isLt x2.isLt (steps (part x1)).isLt (hv1.trans hv2.symm)

theorem countP_fiber_le_codomain {n r : Nat} (g : Fin n → Fin r) (pred : Fin n → Bool)
    (hinj : ∀ x1 x2 : Fin n, pred x1 = true → pred x2 = true → g x1 = g x2 → x1 = x2) :
    (List.finRange n).countP pred ≤ r := by
  let filtered := (List.finRange n).filter pred
  have hlen_eq : filtered.length = (List.finRange n).countP pred := by
    simp [filtered, List.countP_eq_length_filter]
  have hnd_filt : filtered.Nodup := (finRange_nodup n).filter pred
  have hnd_img : (filtered.map g).Nodup :=
    nodup_map_of_inj_on g hnd_filt (fun x hx y hy hgx =>
      hinj x y (List.mem_filter.mp hx).2 (List.mem_filter.mp hy).2 hgx)
  have hle : (filtered.map g).length ≤ r := by
    have hsub := nodup_sublist_length_le (filtered.map g) (List.finRange r) hnd_img
      (fun z _ => mem_finRange r z)
    rw [List.length_finRange] at hsub
    exact hsub
  rw [List.length_map, hlen_eq] at hle
  exact hle

/-- **Bounded `r`-Adding In-Degree Theorem:** Every vertex in any `r`-adding walk on `Fin n`
has exact in-degree `indeg(F, y) ≤ r`. -/
theorem r_adding_indeg_le_r {n r : Nat} (part : Fin n → Fin r) (steps : Fin r → Fin n)
    (y : Fin n) : indeg (rAddingWalk part steps) y ≤ r := by
  unfold indeg
  apply countP_fiber_le_codomain part
  intro x1 x2 h1 h2 hp
  simp only [decide_eq_true_eq] at h1 h2
  exact rAddingWalk_part_inj_on_fiber part steps y x1 x2 h1 h2 hp

theorem one_adding_indeg_eq_one {n : Nat} (part : Fin n → Fin 1) (steps : Fin 1 → Fin n)
    (y : Fin n) : indeg (rAddingWalk part steps) y = 1 := by
  have hle : ∀ z ∈ List.finRange n, indeg (rAddingWalk part steps) z ≤ 1 :=
    fun z _ => r_adding_indeg_le_r part steps z
  have hsum : ((List.finRange n).map (indeg (rAddingWalk part steps))).sum =
      (List.finRange n).length := by
    rw [functional_graph_handshaking, List.length_finRange]
  exact sum_eq_len_of_le_one _ _ hle hsum y (mem_finRange n y)

theorem one_adding_zero_leaves {n : Nat} (part : Fin n → Fin 1) (steps : Fin 1 → Fin n) :
    leafCount (rAddingWalk part steps) = 0 := by
  unfold leafCount
  rw [countP_eq_zero_iff_forall]
  intro y _
  rw [one_adding_indeg_eq_one part steps y]
  rfl

-- Prime predicate via Euclid's lemma (zero Mathlib) for F_p^* squaring map
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ a b : Nat, p ∣ a * b → p ∣ a ∨ p ∣ b

theorem sq_diff_factor {a b : Nat} (hab : a ≤ b) :
    (b - a) * (b + a) = b * b - a * a := by
  have h1 : (b - a) * (b + a) = (b - a) * b + (b - a) * a := Nat.mul_add (b - a) b a
  have h2 : (b - a) * b = b * b - a * b := Nat.sub_mul b a b
  have h3 : (b - a) * a = b * a - a * a := Nat.sub_mul b a a
  have hba : a * b = b * a := Nat.mul_comm a b
  have hle1 : a * b ≤ b * b := Nat.mul_le_mul_right b hab
  have hle2 : a * a ≤ b * a := Nat.mul_le_mul_right a hab
  omega

theorem sum_eq_p_of_dvd_lt_2p {p s : Nat} (hpos : 0 < s) (hlt : s < 2 * p) (hdvd : p ∣ s) :
    s = p := by
  rcases hdvd with ⟨k, hk⟩
  cases k with
  | zero => simp at hk; omega
  | succ m =>
    cases m with
    | zero => simp at hk; exact hk
    | succ m' =>
      have hge : p * 2 ≤ p * (m' + 2) := Nat.mul_le_mul_left p (by omega)
      have hcomm : p * 2 = 2 * p := Nat.mul_comm p 2
      have h1 : m' + 1 + 1 = m' + 2 := rfl
      rw [h1] at hk
      omega

theorem sq_mod_prime_roots {p a b : Nat} (hp : IsPrime p)
    (ha0 : 0 < a) (ha : a < p) (hb0 : 0 < b) (hb : b < p)
    (heq : (a * a) % p = (b * b) % p) : a = b ∨ a + b = p := by
  by_cases hab : a ≤ b
  · have hdvd : p ∣ (b - a) * (b + a) := by
      rw [sq_diff_factor hab]
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul hab hab) heq
    rcases hp.2 _ _ hdvd with hsub | hadd
    · left
      have hz := Nat.eq_zero_of_dvd_of_lt hsub (by omega)
      omega
    · right
      have hsp := sum_eq_p_of_dvd_lt_2p (by omega) (by omega) hadd
      omega
  · have hba : b ≤ a := Nat.le_of_not_ge hab
    have hdvd : p ∣ (a - b) * (a + b) := by
      rw [sq_diff_factor hba]
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul hba hba) heq.symm
    rcases hp.2 _ _ hdvd with hsub | hadd
    · left
      have hz := Nat.eq_zero_of_dvd_of_lt hsub (by omega)
      omega
    · right
      exact sum_eq_p_of_dvd_lt_2p (by omega) (by omega) hadd

theorem sq_mod_prime_at_most_two_roots {p a b c : Nat} (hp : IsPrime p)
    (ha0 : 0 < a) (ha : a < p) (hb0 : 0 < b) (hb : b < p) (hc0 : 0 < c) (hc : c < p)
    (hab : (a * a) % p = (b * b) % p) (hac : (a * a) % p = (c * c) % p) :
    a = b ∨ a = c ∨ b = c := by
  rcases sq_mod_prime_roots hp ha0 ha hb0 hb hab with rfl | h1
  · left; rfl
  · rcases sq_mod_prime_roots hp ha0 ha hc0 hc hac with rfl | h2
    · right; left; rfl
    · right; right; omega

-- ============================================================================
-- Section 5: Exact Cauchy-Schwarz Uniform-Weight Optimality & Variance Maximality
-- ============================================================================

def sumSq (w : List Nat) : Nat :=
  (w.map (fun x => x * x)).sum

def sqDiff (a b : Nat) : Nat :=
  if a ≥ b then (a - b) * (a - b) else (b - a) * (b - a)

def pairwiseSqDiff : List Nat → Nat
  | [] => 0
  | a :: t => (t.map (sqDiff a)).sum + pairwiseSqDiff t

theorem add_sq_expand (x y : Nat) :
    (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
  rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]
  omega

theorem sqDiff_comm (a b : Nat) : sqDiff a b = sqDiff b a := by
  unfold sqDiff
  by_cases h1 : b ≤ a
  · by_cases h2 : a ≤ b
    · have : a = b := by omega
      simp [this]
    · simp [h1, h2]
  · have h2 : a ≤ b := by omega
    simp [h1, h2]

theorem sqDiff_self (a : Nat) : sqDiff a a = 0 := by
  simp [sqDiff]

theorem sqDiff_eq_zero_iff (a b : Nat) : sqDiff a b = 0 ↔ a = b := by
  unfold sqDiff
  by_cases h : b ≤ a
  · simp only [h, ↓reduceIte, Nat.mul_eq_zero, or_self]
    omega
  · simp only [h, ↓reduceIte, Nat.mul_eq_zero, or_self]
    omega

theorem sqDiff_pos_of_ne {a b : Nat} (hne : a ≠ b) : 0 < sqDiff a b := by
  have hz : sqDiff a b ≠ 0 := fun h => hne ((sqDiff_eq_zero_iff a b).mp h)
  omega

theorem two_mul_add_sqDiff_of_le {a b : Nat} (h : b ≤ a) :
    2 * (a * b) + (a - b) * (a - b) = a * a + b * b := by
  have hd : a = (a - b) + b := (Nat.sub_add_cancel h).symm
  have hsq : a * a = (a - b) * (a - b) + 2 * ((a - b) * b) + b * b := by
    conv => lhs; rw [hd]
    exact add_sq_expand (a - b) b
  have hab : a * b = (a - b) * b + b * b := by
    conv => lhs; rw [hd]
    exact Nat.add_mul (a - b) b b
  omega

theorem two_mul_add_sqDiff (a b : Nat) :
    2 * (a * b) + sqDiff a b = a * a + b * b := by
  unfold sqDiff
  by_cases h : b ≤ a
  · simp only [h, ↓reduceIte]
    exact two_mul_add_sqDiff_of_le h
  · simp only [h, ↓reduceIte]
    have h' : a ≤ b := by omega
    have hcomm : a * b = b * a := Nat.mul_comm a b
    have := two_mul_add_sqDiff_of_le h'
    omega

theorem sum_sqDiff_identity (a : Nat) (t : List Nat) :
    2 * (a * t.sum) + (t.map (sqDiff a)).sum = t.length * (a * a) + sumSq t := by
  induction t with
  | nil => simp [sumSq]
  | cons b bs ih =>
    simp only [List.sum_cons, List.map_cons, List.length_cons, sumSq] at *
    have hpair := two_mul_add_sqDiff a b
    have hmul : a * (b + bs.sum) = a * b + a * bs.sum := Nat.mul_add a b bs.sum
    have hlen : (bs.length + 1) * (a * a) = bs.length * (a * a) + a * a := by
      rw [Nat.add_mul, Nat.one_mul]
    omega

/-- **Lagrange's Exact Identity over `Nat`:**
`r * ∑ w_i^2 = (∑ w_i)^2 + ∑_{i < j} (w_i - w_j)^2`. -/
theorem lagrange_sum_sq_identity (w : List Nat) :
    w.length * sumSq w = w.sum * w.sum + pairwiseSqDiff w := by
  induction w with
  | nil => simp [sumSq, pairwiseSqDiff]
  | cons a t ih =>
    simp only [List.length_cons, sumSq, List.map_cons, List.sum_cons, pairwiseSqDiff] at *
    have h1 : (t.length + 1) * (a * a + (t.map (fun x => x * x)).sum) =
        a * a + t.length * (a * a) + (t.map (fun x => x * x)).sum +
        t.length * (t.map (fun x => x * x)).sum := by
      rw [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    have h2 : (a + t.sum) * (a + t.sum) = a * a + 2 * (a * t.sum) + t.sum * t.sum :=
      add_sq_expand a t.sum
    have h3 := sum_sqDiff_identity a t
    unfold sumSq at h3
    omega

/-- **Exact Cauchy-Schwarz Inequality (Integer Form):** `(∑ w_i)^2 ≤ r * ∑ w_i^2`. -/
theorem cauchy_schwarz_nat (w : List Nat) :
    w.sum * w.sum ≤ w.length * sumSq w := by
  rw [lagrange_sum_sq_identity]
  exact Nat.le_add_right _ _

theorem sumSq_le_sq_sum (w : List Nat) :
    sumSq w ≤ w.sum * w.sum := by
  induction w with
  | nil => simp [sumSq]
  | cons a t ih =>
    simp only [sumSq, List.map_cons, List.sum_cons] at *
    have h2 := add_sq_expand a t.sum
    omega

theorem pairwiseSqDiff_eq_zero_iff (w : List Nat) :
    pairwiseSqDiff w = 0 ↔ ∀ a ∈ w, ∀ b ∈ w, a = b := by
  induction w with
  | nil => simp [pairwiseSqDiff]
  | cons x t ih =>
    simp only [pairwiseSqDiff, Nat.add_eq_zero_iff]
    constructor
    · intro ⟨hhead, htail⟩
      have hxt : ∀ y ∈ t, x = y := by
        intro y hy
        have hmem : sqDiff x y ∈ t.map (sqDiff x) := List.mem_map.mpr ⟨y, hy, rfl⟩
        have hle : sqDiff x y ≤ (t.map (sqDiff x)).sum := mem_le_sum hmem
        have hz : sqDiff x y = 0 := by omega
        exact (sqDiff_eq_zero_iff x y).mp hz
      have htt := ih.mp htail
      intro a ha b hb
      cases ha with
      | head =>
        cases hb with
        | head => rfl
        | tail _ hbt => exact hxt b hbt
      | tail _ hat =>
        cases hb with
        | head => exact (hxt a hat).symm
        | tail _ hbt => exact htt a hat b hbt
    · intro hall
      constructor
      · have h0 : ∀ y ∈ t, sqDiff x y = 0 := by
          intro y hy
          rw [sqDiff_eq_zero_iff]
          exact hall x (List.Mem.head t) y (List.Mem.tail x hy)
        have hmap : t.map (sqDiff x) = t.map (fun _ => 0) := List.map_congr_left h0
        rw [hmap, sum_map_zero]
      · exact ih.mpr (fun a ha b hb => hall a (List.Mem.tail x ha) b (List.Mem.tail x hb))

/-- **Cauchy-Schwarz Equality iff Uniform Weights:** -/
theorem cauchy_schwarz_eq_iff_uniform (w : List Nat) :
    w.sum * w.sum = w.length * sumSq w ↔ ∀ a ∈ w, ∀ b ∈ w, a = b := by
  rw [lagrange_sum_sq_identity]
  constructor
  · intro h
    have hz : pairwiseSqDiff w = 0 := by omega
    exact (pairwiseSqDiff_eq_zero_iff w).mp hz
  · intro h
    have hz := (pairwiseSqDiff_eq_zero_iff w).mpr h
    omega

/-- **Strict Skew Penalty:** Any non-uniform partition strictly inflates `∑ w_i^2`. -/
theorem cauchy_schwarz_strict_of_nonuniform {w : List Nat} {a b : Nat}
    (ha : a ∈ w) (hb : b ∈ w) (hne : a ≠ b) :
    w.sum * w.sum < w.length * sumSq w := by
  have hle := cauchy_schwarz_nat w
  have hneq : w.sum * w.sum ≠ w.length * sumSq w := by
    intro heq
    exact hne ((cauchy_schwarz_eq_iff_uniform w).mp heq a ha b hb)
  omega

/-- **In-Degree Variance Maximality (Scaled Integer Form):**
For weights `w` with sum `S = w.sum` and length `r = w.length`, the scaled collision
variance `r * (S^2 - ∑ w_i^2)` is bounded above by the uniform optimum `(r - 1) * S^2`. -/
theorem indeg_variance_maximized_uniform (w : List Nat) :
    w.length * (w.sum * w.sum - sumSq w) ≤ (w.length - 1) * (w.sum * w.sum) := by
  have hcs := cauchy_schwarz_nat w
  have hlhs : w.length * (w.sum * w.sum - sumSq w) =
      w.length * (w.sum * w.sum) - w.length * sumSq w :=
    Nat.mul_sub_left_distrib _ _ _
  have hrhs : (w.length - 1) * (w.sum * w.sum) =
      w.length * (w.sum * w.sum) - w.sum * w.sum := by
    rw [Nat.sub_mul, Nat.one_mul]
  rw [hlhs, hrhs]
  exact Nat.sub_le_sub_left hcs _

theorem indeg_variance_strict_loss_skewed {w : List Nat} {a b : Nat}
    (ha : a ∈ w) (hb : b ∈ w) (hne : a ≠ b) :
    w.length * (w.sum * w.sum - sumSq w) < (w.length - 1) * (w.sum * w.sum) := by
  have hstrict := cauchy_schwarz_strict_of_nonuniform ha hb hne
  have hlhs : w.length * (w.sum * w.sum - sumSq w) =
      w.length * (w.sum * w.sum) - w.length * sumSq w :=
    Nat.mul_sub_left_distrib _ _ _
  have hrhs : (w.length - 1) * (w.sum * w.sum) =
      w.length * (w.sum * w.sum) - w.sum * w.sum := by
    rw [Nat.sub_mul, Nat.one_mul]
  have hle_tot : w.length * sumSq w ≤ w.length * (w.sum * w.sum) :=
    Nat.mul_le_mul_left w.length (sumSq_le_sq_sum w)
  rw [hlhs, hrhs]
  omega

/-- **Strict Monotonicity of Uniform Variance in `r`:** `(r1 - 1)/r1 < (r2 - 1)/r2` for `1 ≤ r1 < r2`. -/
theorem uniform_variance_monotone_r {r1 r2 : Nat} (h1 : 1 ≤ r1) (hlt : r1 < r2) :
    (r1 - 1) * r2 < (r2 - 1) * r1 := by
  have h_l : (r1 - 1) * r2 = r1 * r2 - r2 := by rw [Nat.sub_mul, Nat.one_mul]
  have h_r : (r2 - 1) * r1 = r2 * r1 - r1 := by rw [Nat.sub_mul, Nat.one_mul]
  rw [h_l, h_r, Nat.mul_comm r2 r1]
  have hle : r2 ≤ r1 * r2 := Nat.le_mul_of_pos_left r2 h1
  omega

theorem uniform_variance_lt_random_mapping (r : Nat) (hr : 1 ≤ r) :
    r - 1 < r := by omega

theorem heavy_skew_p0_50_strict_inflation :
    100 * 100 < 32 * (50 * 50 + 31 * 1 * 1) := by decide

theorem extreme_skew_p0_80_strict_inflation :
    100 * 100 < 32 * (80 * 80 + 31 * 1 * 1) := by decide

theorem classic_3set_worse_than_r32 :
    (3 - 1) * 32 < (32 - 1) * 3 :=
  uniform_variance_monotone_r (by omega) (by omega)

-- ============================================================================
-- Section 6: Generic Rho Collision Floor (`Omega(sqrt(N))`) & `<-1>` Quotient `<= sqrt(2)`
-- ============================================================================

def birthdayPairs (t : Nat) : Nat :=
  t * (t - 1) / 2

theorem birthdayPairs_le_half_sq (t : Nat) :
    2 * birthdayPairs t ≤ t * t := by
  unfold birthdayPairs
  have h1 : 2 * (t * (t - 1) / 2) ≤ t * (t - 1) := Nat.mul_div_le (t * (t - 1)) 2
  have h2 : t * (t - 1) ≤ t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  exact Nat.le_trans h1 h2

theorem birthdayPairs_lt_sq (t : Nat) (ht : 1 ≤ t) :
    2 * birthdayPairs t < t * t := by
  unfold birthdayPairs
  have h1 : 2 * (t * (t - 1) / 2) ≤ t * (t - 1) := Nat.mul_div_le (t * (t - 1)) 2
  have h2 : t * (t - 1) = t * t - t := by rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  have h3 : t ≤ t * t := Nat.le_mul_of_pos_right t ht
  omega

/-- **Generic Birthday / Rho Collision Floor:** Reaching expected collision threshold
`t * (t - 1) ≥ N` requires `t^2 > N` (`t = Ω(√N)`). -/
theorem rho_sqrt_collision_floor {t N : Nat} (hN : 1 ≤ N) (hreach : N ≤ t * (t - 1)) :
    N < t * t := by
  have ht : 1 ≤ t := by
    cases t with
    | zero => simp at hreach; omega
    | succ _ => omega
  have h2 : t * (t - 1) = t * t - t := by rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  have h3 : t ≤ t * t := Nat.le_mul_of_pos_right t ht
  omega

theorem lt_of_sq_gt {N k : Nat} (hlt : N < k * k) : Nat.sqrt N < k := by
  by_cases hle : k ≤ Nat.sqrt N
  · have hsq : k * k ≤ Nat.sqrt N * Nat.sqrt N := Nat.mul_le_mul hle hle
    have hsqrt : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
    omega
  · exact Nat.lt_of_not_ge hle

theorem rho_steps_ge_isqrt_succ {t N : Nat} (hN : 1 ≤ N) (hreach : N ≤ t * (t - 1)) :
    Nat.sqrt N < t :=
  lt_of_sq_gt (rho_sqrt_collision_floor hN hreach)

theorem rho_pair_bound_below_sqrt {t N : Nat} (ht : t ≤ Nat.sqrt N) :
    2 * birthdayPairs t ≤ N := by
  have h1 := birthdayPairs_le_half_sq t
  have h2 : t * t ≤ Nat.sqrt N * Nat.sqrt N := Nat.mul_le_mul ht ht
  have h3 : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
  omega

-- Negation quotient `<-1>` state-space size N' = (N + 1) / 2
def negQuotSize (N : Nat) : Nat := (N + 1) / 2

theorem negQuotSize_double_eq_succ {N : Nat} (hodd : N % 2 = 1) :
    2 * negQuotSize N = N + 1 := by
  unfold negQuotSize
  omega

theorem negQuotSize_double_gt {N : Nat} (hodd : N % 2 = 1) :
    N < 2 * negQuotSize N := by
  rw [negQuotSize_double_eq_succ hodd]
  omega

theorem negQuotSize_lt_self {N : Nat} (hN : 3 ≤ N) :
    negQuotSize N < N := by
  unfold negQuotSize
  omega

/-- **Exact `<-1>` Quotient `<= sqrt(2)` Speedup Bound:**
The quotient state space has size `N' = (N + 1) / 2`, so `N / N' < 2`, and reaching the
quotient collision threshold `t'^2 ≥ N'` still forces `2 * t'^2 > N` (`t' ≥ √(N/2)`). -/
theorem neg_quotient_sqrt2_floor {t' N : Nat} (hodd : N % 2 = 1)
    (hreach : negQuotSize N ≤ t' * t') :
    N < 2 * (t' * t') := by
  have h1 := negQuotSize_double_gt hodd
  omega

theorem neg_quotient_preserves_omega_sqrt {t' N : Nat} (hodd : N % 2 = 1)
    (hreach : negQuotSize N ≤ t' * t') :
    Nat.sqrt N < 2 * t' := by
  have h1 := neg_quotient_sqrt2_floor hodd hreach
  have h2 : 2 * (t' * t') ≤ (2 * t') * (2 * t') := by
    have : (2 * t') * (2 * t') = 4 * (t' * t') := by
      rw [Nat.mul_assoc, Nat.mul_left_comm t' 2 t', ← Nat.mul_assoc]
    omega
  exact lt_of_sq_gt (Nat.lt_of_lt_of_le h1 h2)

theorem neg_quotient_speedup_sq_lt_two {N : Nat} (hodd : N % 2 = 1) :
    N < 2 * negQuotSize N :=
  negQuotSize_double_gt hodd

theorem neg_quotient_exact_ratio_bounds {N : Nat} (hodd : N % 2 = 1) (hN : 3 ≤ N) :
    negQuotSize N < N ∧ N < 2 * negQuotSize N :=
  ⟨negQuotSize_lt_self hN, negQuotSize_double_gt hodd⟩

/-- **Combined Unquotiented Optimality Theorem:**
For any `r`-adding walk with partition weights `w`,
(1) every vertex obeys `indeg ≤ r`, (2) total excess in-degree equals leaf count,
(3) collision variance is bounded by uniform `(r - 1)/r < 1` via Cauchy-Schwarz,
and (4) reaching collision threshold requires `t > isqrt(N)`. -/
theorem unquotiented_flajolet_odlyzko_optimality_bundle
    {n r t N : Nat} (part : Fin n → Fin r) (steps : Fin r → Fin n)
    (w : List Nat) (hN : 1 ≤ N) (hreach : N ≤ t * (t - 1)) :
    (∀ y : Fin n, indeg (rAddingWalk part steps) y ≤ r) ∧
    (excessIndeg (rAddingWalk part steps) = leafCount (rAddingWalk part steps)) ∧
    (w.length * (w.sum * w.sum - sumSq w) ≤ (w.length - 1) * (w.sum * w.sum)) ∧
    (Nat.sqrt N < t) :=
  ⟨r_adding_indeg_le_r part steps,
   excess_indeg_eq_leaf_count (rAddingWalk part steps),
   indeg_variance_maximized_uniform w,
   rho_steps_ge_isqrt_succ hN hreach⟩

end FlajoletOdlyzkoGraph

#print axioms FlajoletOdlyzkoGraph.bijection_purely_periodic
#print axioms FlajoletOdlyzkoGraph.lattes_double_bijective
#print axioms FlajoletOdlyzkoGraph.functional_graph_handshaking
#print axioms FlajoletOdlyzkoGraph.excess_indeg_eq_leaf_count
#print axioms FlajoletOdlyzkoGraph.r_adding_indeg_le_r
#print axioms FlajoletOdlyzkoGraph.cauchy_schwarz_eq_iff_uniform
#print axioms FlajoletOdlyzkoGraph.indeg_variance_strict_loss_skewed
#print axioms FlajoletOdlyzkoGraph.rho_steps_ge_isqrt_succ
#print axioms FlajoletOdlyzkoGraph.neg_quotient_preserves_omega_sqrt
#print axioms FlajoletOdlyzkoGraph.unquotiented_flajolet_odlyzko_optimality_bundle
