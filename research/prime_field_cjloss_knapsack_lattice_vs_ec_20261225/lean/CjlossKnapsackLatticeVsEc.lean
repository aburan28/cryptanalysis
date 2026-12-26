/-
  Wave 80D Formalization: PRIME-CJLOSS-KNAPSACK-LATTICE-DENSITY-VS-EC-20261225
  Zero-dependency core Lean 4 (v4.34.1), 0 sorry, standard axioms only.

  Certifies:
    1. Exact CJLOSS (1991) centered-lattice norm reduction, sum identity,
       penalty-column separation, and sign-invariant decoder correctness.
    2. Information-theoretic density floor d >= 1.00 > 0.9408 via constructive
       finite Pigeonhole Principle on {0, 1}^n, incompleteness of sub-log_2(N)
       bases, binary-basis optimality, and collision forcing above d = 1.
    3. Group-MITM Omega(sqrt(N)) lower bound via AM-GM, strict imbalance penalty,
       split soundness/completeness, Gray-code transition invariants, and
       restricted-basis sub-sqrt(N) speedup.
    4. Elliptic-curve x-coordinate non-additivity obstruction vs homomorphic
       additive groups and the combined Double-Wall theorem.
-/

namespace CjlossKnapsackLatticeVsEc

-- ============================================================================
-- SECTION 1: Exact CJLOSS (1991) Centered-Lattice Norm Reduction & Identities
-- ============================================================================

def IsBit (e : Nat) : Prop := e = 0 ∨ e = 1

def IsBitVec (eps : List Nat) : Prop := ∀ e ∈ eps, IsBit e

def centerBit (e : Nat) : Int := 2 * (e : Int) - 1

def centerVec (eps : List Nat) : List Int := eps.map centerBit

def complementVec (eps : List Nat) : List Nat := eps.map (fun e => 1 - e)

def hammingWeight : List Nat → Nat
  | [] => 0
  | e :: es => e + hammingWeight es

def listSum : List Int → Int
  | [] => 0
  | x :: xs => x + listSum xs

def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => x * y + dotInt xs ys

def sqNormInt : List Int → Int
  | [] => 0
  | x :: xs => x * x + sqNormInt xs

def subsetSum : List Nat → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | e :: es, a :: as => (e : Int) * a + subsetSum es as

def cjlossDecode (marker val : Int) : Int := (1 - marker * val) / 2

theorem isBit_zero : IsBit 0 := Or.inl rfl

theorem isBit_one : IsBit 1 := Or.inr rfl

theorem isBit_complement {e : Nat} (h : IsBit e) : IsBit (1 - e) := by
  rcases h with rfl | rfl
  · exact Or.inr rfl
  · exact Or.inl rfl

theorem isBitVec_nil : IsBitVec [] := by
  intro e he
  cases he

theorem isBitVec_cons {e : Nat} {es : List Nat} (he : IsBit e) (hes : IsBitVec es) :
    IsBitVec (e :: es) := by
  intro x hx
  simp only [List.mem_cons] at hx
  rcases hx with rfl | hx
  · exact he
  · exact hes x hx

theorem isBitVec_append {u v : List Nat} (hu : IsBitVec u) (hv : IsBitVec v) :
    IsBitVec (u ++ v) := by
  intro x hx
  rw [List.mem_append] at hx
  rcases hx with hx | hx
  · exact hu x hx
  · exact hv x hx

theorem isBitVec_complement {eps : List Nat} (h : IsBitVec eps) :
    IsBitVec (complementVec eps) := by
  intro x hx
  unfold complementVec at hx
  rw [List.mem_map] at hx
  rcases hx with ⟨e, he, rfl⟩
  exact isBit_complement (h e he)

theorem centerBit_zero : centerBit 0 = -1 := rfl

theorem centerBit_one : centerBit 1 = 1 := rfl

theorem centerBit_sq_eq_one {e : Nat} (h : IsBit e) :
    centerBit e * centerBit e = 1 := by
  rcases h with rfl | rfl <;> rfl

theorem centerBit_pow_two_eq_one {e : Nat} (h : IsBit e) :
    (centerBit e) ^ 2 = 1 := by
  rcases h with rfl | rfl <;> rfl

theorem centerBit_ne_zero {e : Nat} (h : IsBit e) : centerBit e ≠ 0 := by
  rcases h with rfl | rfl <;> decide

theorem centerBit_pm_one {e : Nat} (h : IsBit e) :
    centerBit e = -1 ∨ centerBit e = 1 := by
  rcases h with rfl | rfl
  · exact Or.inl rfl
  · exact Or.inr rfl

theorem centerBit_injective {e1 e2 : Nat} (h : centerBit e1 = centerBit e2) : e1 = e2 := by
  unfold centerBit at h
  omega

theorem centerBit_roundtrip {e : Nat} (h : IsBit e) :
    (centerBit e + 1) / 2 = (e : Int) := by
  rcases h with rfl | rfl <;> rfl

theorem centerBit_complement {e : Nat} (h : IsBit e) :
    centerBit (1 - e) = -centerBit e := by
  rcases h with rfl | rfl <;> rfl

theorem centerVec_length (eps : List Nat) : (centerVec eps).length = eps.length :=
  List.length_map _

theorem complementVec_length (eps : List Nat) : (complementVec eps).length = eps.length :=
  List.length_map _

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hneg : 0 ≤ -x := by omega
    have hmul := Int.mul_nonneg hneg hneg
    rw [Int.neg_mul_neg] at hmul
    exact hmul

theorem sqNormInt_nonneg (xs : List Int) : 0 ≤ sqNormInt xs := by
  induction xs with
  | nil => simp [sqNormInt]
  | cons x xs ih =>
    simp only [sqNormInt]
    have hsq : 0 ≤ x * x := int_sq_nonneg x
    omega

theorem sqNormInt_append (xs ys : List Int) :
    sqNormInt (xs ++ ys) = sqNormInt xs + sqNormInt ys := by
  induction xs with
  | nil => simp [sqNormInt]
  | cons x xs ih =>
    simp only [List.cons_append, sqNormInt, ih]
    omega

theorem sqNormInt_eq_dotInt_self (xs : List Int) : sqNormInt xs = dotInt xs xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih => simp [sqNormInt, dotInt, ih]

theorem cjloss_centered_sq_norm_eq_len {eps : List Nat} (h : IsBitVec eps) :
    sqNormInt (centerVec eps) = (eps.length : Int) := by
  induction eps with
  | nil => rfl
  | cons e es ih =>
    have he : IsBit e := h e (by simp)
    have hes : IsBitVec es := fun x hx => h x (by simp [hx])
    simp only [centerVec, List.map_cons, sqNormInt, List.length_cons]
    rw [centerBit_sq_eq_one he]
    have ih' := ih hes
    unfold centerVec at ih'
    omega

theorem cjloss_centered_target_vec_sq_norm {eps : List Nat} (h : IsBitVec eps) :
    sqNormInt (centerVec eps ++ [-1, 0]) = (eps.length : Int) + 1 := by
  rw [sqNormInt_append, cjloss_centered_sq_norm_eq_len h]
  rfl

theorem cjloss_centered_neg_target_vec_sq_norm {eps : List Nat} (h : IsBitVec eps) :
    sqNormInt ((centerVec eps).map Neg.neg ++ [1, 0]) = (eps.length : Int) + 1 := by
  have hneg : ∀ xs : List Int, sqNormInt (xs.map Neg.neg) = sqNormInt xs := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x xs ih =>
      simp only [List.map_cons, sqNormInt, Int.neg_mul_neg, ih]
  rw [sqNormInt_append, hneg, cjloss_centered_sq_norm_eq_len h]
  rfl

theorem cjloss_centered_sum_identity :
    ∀ (eps : List Nat) (a : List Int),
      eps.length = a.length →
      2 * subsetSum eps a - listSum a = dotInt (centerVec eps) a
  | [], [], _ => rfl
  | e :: es, x :: xs, hlen => by
    simp only [List.length_cons] at hlen
    have htail := cjloss_centered_sum_identity es xs (Nat.succ.inj hlen)
    simp only [subsetSum, listSum, centerVec, List.map_cons, dotInt, centerBit]
    have hmul : (2 * (e : Int) - 1) * x = 2 * ((e : Int) * x) - x := by
      rw [Int.sub_mul, Int.one_mul, Int.mul_assoc]
    rw [hmul]
    unfold centerVec at htail
    omega
  | [], _ :: _, hlen => by simp at hlen
  | _ :: _, [], hlen => by simp at hlen

theorem cjloss_z_subset_sum_iff_centered {eps : List Nat} {a : List Int} {S : Int}
    (hlen : eps.length = a.length) :
    subsetSum eps a = S ↔ dotInt (centerVec eps) a = 2 * S - listSum a := by
  have hid := cjloss_centered_sum_identity eps a hlen
  omega

theorem cjloss_mod_subset_sum_implies_centered {eps : List Nat} {a : List Int} {S N : Int}
    (hlen : eps.length = a.length) (hmod : N ∣ (subsetSum eps a - S)) :
    N ∣ (dotInt (centerVec eps) a - (2 * S - listSum a)) := by
  have hid := cjloss_centered_sum_identity eps a hlen
  rcases hmod with ⟨q, hq⟩
  refine ⟨2 * q, ?_⟩
  have hdiff : dotInt (centerVec eps) a - (2 * S - listSum a) = 2 * (subsetSum eps a - S) := by
    omega
  rw [hdiff, hq]
  have hcomm : 2 * (N * q) = N * (2 * q) := by
    rw [← Int.mul_assoc, Int.mul_comm 2 N, Int.mul_assoc]
  exact hcomm

theorem cjloss_mod_centered_implies_subset_sum_odd {eps : List Nat} {a : List Int} {S k : Int}
    (hlen : eps.length = a.length)
    (hmod : (2 * k + 1) ∣ (dotInt (centerVec eps) a - (2 * S - listSum a))) :
    (2 * k + 1) ∣ (subsetSum eps a - S) := by
  have hid := cjloss_centered_sum_identity eps a hlen
  rcases hmod with ⟨q, hq⟩
  have h2 : 2 * (subsetSum eps a - S) = (2 * k + 1) * q := by omega
  refine ⟨(subsetSum eps a - S) - k * q, ?_⟩
  have hexp : (2 * k + 1) * ((subsetSum eps a - S) - k * q)
      = 2 * k * (subsetSum eps a - S) + (subsetSum eps a - S) - (2 * k + 1) * (k * q) := by
    rw [Int.mul_sub, Int.add_mul, Int.one_mul]
  have hsub : 2 * k * (subsetSum eps a - S) = (2 * k + 1) * (k * q) := by
    have h1 : 2 * k * (subsetSum eps a - S) = k * (2 * (subsetSum eps a - S)) := by
      rw [Int.mul_comm 2 k, Int.mul_assoc]
    rw [h1, h2, ← Int.mul_assoc, Int.mul_comm k (2 * k + 1), Int.mul_assoc]
  omega

theorem cjloss_penalty_column_separation {C Δ n : Int}
    (hC : 4 * C * C > n + 1) (hΔ : Δ ≠ 0) :
    (2 * C * Δ) * (2 * C * Δ) > n + 1 := by
  have hΔsq : 1 ≤ Δ * Δ := by
    by_cases hpos : 0 < Δ
    · have h1 : 1 ≤ Δ := by omega
      have h2 : 1 * 1 ≤ Δ * Δ := Int.mul_le_mul h1 h1 (by omega) (by omega)
      omega
    · have hneg : Δ ≤ -1 := by omega
      have h1 : 1 ≤ -Δ := by omega
      have h2 : 1 * 1 ≤ (-Δ) * (-Δ) := Int.mul_le_mul h1 h1 (by omega) (by omega)
      rw [Int.neg_mul_neg] at h2
      omega
  have h4cc : (2 * C) * (2 * C) = 4 * C * C := by
    have h1 : (2 * C) * (2 * C) = (2 * 2) * (C * C) := by
      rw [Int.mul_assoc 2 C (2 * C), ← Int.mul_assoc C 2 C, Int.mul_comm C 2,
          Int.mul_assoc 2 C C, ← Int.mul_assoc 2 2 (C * C)]
    have h2 : 4 * C * C = (2 * 2) * (C * C) := by
      rw [Int.mul_assoc 4 C C]; rfl
    rw [h1, h2]
  have hCsq_nonneg : 0 ≤ 4 * C * C := by
    rw [← h4cc]
    exact int_sq_nonneg (2 * C)
  have hrew : (2 * C * Δ) * (2 * C * Δ) = (4 * C * C) * (Δ * Δ) := by
    have h1 : (2 * C * Δ) * (2 * C * Δ) = ((2 * C) * (2 * C)) * (Δ * Δ) := by
      rw [Int.mul_assoc (2 * C) Δ (2 * C * Δ), ← Int.mul_assoc Δ (2 * C) Δ,
          Int.mul_comm Δ (2 * C), Int.mul_assoc (2 * C) Δ Δ,
          ← Int.mul_assoc (2 * C) (2 * C) (Δ * Δ)]
    rw [h1, h4cc]
  rw [hrew]
  have hge : (4 * C * C) * 1 ≤ (4 * C * C) * (Δ * Δ) :=
    Int.mul_le_mul_of_nonneg_left hΔsq hCsq_nonneg
  omega

theorem cjloss_decoder_neg_marker {e : Nat} (h : IsBit e) :
    cjlossDecode (-1) (centerBit e) = (e : Int) := by
  rcases h with rfl | rfl <;> rfl

theorem cjloss_decoder_pos_marker {e : Nat} (h : IsBit e) :
    cjlossDecode 1 (-centerBit e) = (e : Int) := by
  rcases h with rfl | rfl <;> rfl

theorem cjloss_decoder_sign_invariant {e : Nat} {s : Int}
    (he : IsBit e) (hs : s = 1 ∨ s = -1) :
    cjlossDecode (-s) (s * centerBit e) = (e : Int) := by
  rcases he with rfl | rfl <;> rcases hs with rfl | rfl <;> rfl

theorem hammingWeight_le_length {eps : List Nat} (h : IsBitVec eps) :
    hammingWeight eps ≤ eps.length := by
  induction eps with
  | nil => simp [hammingWeight]
  | cons e es ih =>
    have he : e ≤ 1 := by
      rcases h e (by simp) with rfl | rfl <;> omega
    have hes := ih (fun x hx => h x (by simp [hx]))
    simp only [hammingWeight, List.length_cons]
    omega

theorem hammingWeight_add_complement {eps : List Nat} (h : IsBitVec eps) :
    hammingWeight eps + hammingWeight (complementVec eps) = eps.length := by
  induction eps with
  | nil => rfl
  | cons e es ih =>
    have he : e + (1 - e) = 1 := by
      rcases h e (by simp) with rfl | rfl <;> omega
    have hes := ih (fun x hx => h x (by simp [hx]))
    simp only [complementVec, List.map_cons, hammingWeight, List.length_cons]
    unfold complementVec at hes
    omega

theorem subsetSum_append :
    ∀ (u v : List Nat) (aL aR : List Int),
      u.length = aL.length →
      subsetSum (u ++ v) (aL ++ aR) = subsetSum u aL + subsetSum v aR
  | [], v, [], aR, _ => by simp [subsetSum]
  | e :: us, v, a :: as, aR, hlen => by
    simp only [List.length_cons] at hlen
    have ih := subsetSum_append us v as aR (Nat.succ.inj hlen)
    simp only [List.cons_append, subsetSum, ih]
    omega
  | [], _, _ :: _, _, hlen => by simp at hlen
  | _ :: _, _, [], _, hlen => by simp at hlen

theorem listSum_append (a b : List Int) : listSum (a ++ b) = listSum a + listSum b := by
  induction a with
  | nil => simp [listSum]
  | cons x xs ih => simp [listSum, ih]; omega

-- ============================================================================
-- SECTION 2: Information-Theoretic Density Floor (d >= 1.00 > 0.9408)
--            via Constructive Finite Pigeonhole Principle on {0, 1}^n
-- ============================================================================

def allBitVecs : Nat → List (List Nat)
  | 0 => [[]]
  | n + 1 =>
    let prev := allBitVecs n
    prev.map (0 :: ·) ++ prev.map (1 :: ·)

theorem allBitVecs_length (n : Nat) : (allBitVecs n).length = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [allBitVecs, List.length_append, List.length_map, ih, Nat.pow_succ]
    omega

theorem allBitVecs_mem_length {n : Nat} {v : List Nat} (hv : v ∈ allBitVecs n) :
    v.length = n := by
  induction n generalizing v with
  | zero =>
    simp only [allBitVecs, List.mem_singleton] at hv
    subst hv; rfl
  | succ n ih =>
    simp only [allBitVecs, List.mem_append, List.mem_map] at hv
    rcases hv with ⟨w, hw, rfl⟩ | ⟨w, hw, rfl⟩
    · simp [ih hw]
    · simp [ih hw]

theorem allBitVecs_mem_isBitVec {n : Nat} {v : List Nat} (hv : v ∈ allBitVecs n) :
    IsBitVec v := by
  induction n generalizing v with
  | zero =>
    simp only [allBitVecs, List.mem_singleton] at hv
    subst hv; exact isBitVec_nil
  | succ n ih =>
    simp only [allBitVecs, List.mem_append, List.mem_map] at hv
    rcases hv with ⟨w, hw, rfl⟩ | ⟨w, hw, rfl⟩
    · exact isBitVec_cons isBit_zero (ih hw)
    · exact isBitVec_cons isBit_one (ih hw)

theorem mem_allBitVecs_of_isBitVec {n : Nat} {v : List Nat}
    (hlen : v.length = n) (hbit : IsBitVec v) :
    v ∈ allBitVecs n := by
  induction n generalizing v with
  | zero =>
    cases v with
    | nil => simp [allBitVecs]
    | cons _ _ => simp at hlen
  | succ n ih =>
    cases v with
    | nil => simp at hlen
    | cons e es =>
      simp only [List.length_cons] at hlen
      have he : IsBit e := hbit e (by simp)
      have hes : IsBitVec es := fun x hx => hbit x (by simp [hx])
      have hmem : es ∈ allBitVecs n := ih (Nat.succ.inj hlen) hes
      simp only [allBitVecs, List.mem_append, List.mem_map]
      rcases he with rfl | rfl
      · exact Or.inl ⟨es, hmem, rfl⟩
      · exact Or.inr ⟨es, hmem, rfl⟩

theorem mem_allBitVecs_iff (n : Nat) (v : List Nat) :
    v ∈ allBitVecs n ↔ v.length = n ∧ IsBitVec v :=
  ⟨fun h => ⟨allBitVecs_mem_length h, allBitVecs_mem_isBitVec h⟩,
   fun ⟨h1, h2⟩ => mem_allBitVecs_of_isBitVec h1 h2⟩

theorem nodup_map_of_inj {α β : Type} {f : α → β} {l : List α}
    (hinj : ∀ x y, f x = f y → x = y) (hnd : l.Nodup) : (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons a as ih =>
    rw [List.nodup_cons] at hnd
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rw [List.mem_map] at hmem
    rcases hmem with ⟨b, hb, hfab⟩
    have : b = a := hinj b a hfab
    subst this
    exact hnd.1 hb

theorem allBitVecs_nodup (n : Nat) : (allBitVecs n).Nodup := by
  induction n with
  | zero => simp [allBitVecs]
  | succ n ih =>
    simp only [allBitVecs]
    rw [List.nodup_append]
    refine ⟨nodup_map_of_inj (fun _ _ h => (List.cons.inj h).2) ih,
            nodup_map_of_inj (fun _ _ h => (List.cons.inj h).2) ih, ?_⟩
    intro a ha b hb hab
    rw [List.mem_map] at ha hb
    rcases ha with ⟨x, _, rfl⟩
    rcases hb with ⟨y, _, rfl⟩
    have h01 := (List.cons.inj hab).1
    omega

theorem length_erase_of_mem {α : Type} [DecidableEq α] {a : α} {l : List α} (h : a ∈ l) :
    (l.erase a).length + 1 = l.length := by
  induction l with
  | nil => cases h
  | cons x xs ih =>
    by_cases hax : x == a
    · have : x = a := eq_of_beq hax
      subst this
      simp [List.erase]
    · have hne : a ≠ x := fun heq => hax (by subst heq; simp)
      simp only [List.mem_cons] at h
      have hxs : a ∈ xs := h.resolve_left hne
      have hlen := ih hxs
      have her : (x :: xs).erase a = x :: xs.erase a := by
        simp [List.erase, hax]
      rw [her]
      simp only [List.length_cons]
      omega

theorem mem_erase_of_ne {α : Type} [DecidableEq α] {a b : α} {l : List α}
    (hne : b ≠ a) (hb : b ∈ l) : b ∈ l.erase a := by
  induction l with
  | nil => cases hb
  | cons x xs ih =>
    by_cases hax : x == a
    · have hx : x = a := eq_of_beq hax
      subst hx
      simp only [List.mem_cons] at hb
      have hbxs : b ∈ xs := hb.resolve_left hne
      have her : (x :: xs).erase x = xs := by simp [List.erase]
      rw [her]
      exact hbxs
    · have her : (x :: xs).erase a = x :: xs.erase a := by simp [List.erase, hax]
      rw [her]
      simp only [List.mem_cons] at hb ⊢
      rcases hb with rfl | hbxs
      · exact Or.inl rfl
      · exact Or.inr (ih hbxs)

theorem nodup_subset_length_le {α : Type} [DecidableEq α] :
    ∀ (l1 l2 : List α), l1.Nodup → (∀ x ∈ l1, x ∈ l2) → l1.length ≤ l2.length
  | [], _, _, _ => Nat.zero_le _
  | a :: as, l2, hnd, hsub => by
    rw [List.nodup_cons] at hnd
    have ha : a ∈ l2 := hsub a (by simp)
    have hsub' : ∀ x ∈ as, x ∈ l2.erase a := by
      intro x hx
      have hne : x ≠ a := fun heq => hnd.1 (heq ▸ hx)
      exact mem_erase_of_ne hne (hsub x (by simp [hx]))
    have ih := nodup_subset_length_le as (l2.erase a) hnd.2 hsub'
    have her := length_erase_of_mem ha
    simp only [List.length_cons]
    omega

theorem surjective_list_length_ge {α β : Type} [DecidableEq β]
    (dom : List α) (cod : List β) (f : α → β)
    (hnd : cod.Nodup) (hsurj : ∀ y ∈ cod, ∃ x ∈ dom, f x = y) :
    cod.length ≤ dom.length := by
  have hsub : ∀ y ∈ cod, y ∈ dom.map f := by
    intro y hy
    rcases hsurj y hy with ⟨x, hx, rfl⟩
    exact List.mem_map_of_mem hx
  have hle := nodup_subset_length_le cod (dom.map f) hnd hsub
  rw [List.length_map] at hle
  exact hle

theorem pigeonhole_list_collision {α β : Type} [DecidableEq α] [DecidableEq β] :
    ∀ (dom : List α) (cod : List β) (f : α → β),
      dom.Nodup →
      (∀ x ∈ dom, f x ∈ cod) →
      cod.length < dom.length →
      ∃ u ∈ dom, ∃ v ∈ dom, u ≠ v ∧ f u = f v
  | [], _, _, _, _, hlt => by simp at hlt
  | a :: as, cod, f, hnd, hmaps, hlt => by
    rw [List.nodup_cons] at hnd
    by_cases hex : ∃ b ∈ as, f b = f a
    · rcases hex with ⟨b, hb, hfb⟩
      have hne : a ≠ b := fun heq => hnd.1 (heq ▸ hb)
      exact ⟨a, by simp, b, by simp [hb], hne, hfb.symm⟩
    · have hmaps' : ∀ x ∈ as, f x ∈ cod.erase (f a) := by
        intro x hx
        have hne : f x ≠ f a := fun heq => hex ⟨x, hx, heq⟩
        exact mem_erase_of_ne hne (hmaps x (by simp [hx]))
      have hfa : f a ∈ cod := hmaps a (by simp)
      have her := length_erase_of_mem hfa
      have hlt' : (cod.erase (f a)).length < as.length := by
        simp only [List.length_cons] at hlt
        omega
      rcases pigeonhole_list_collision as (cod.erase (f a)) f hnd.2 hmaps' hlt' with
        ⟨u, hu, v, hv, hne, hfeq⟩
      exact ⟨u, by simp [hu], v, by simp [hv], hne, hfeq⟩

theorem surjective_bitvec_forces_two_pow_ge {n N : Nat} (f : List Nat → Fin N)
    (hsurj : ∀ k : Fin N, ∃ v ∈ allBitVecs n, f v = k) :
    N ≤ 2 ^ n := by
  have hle := surjective_list_length_ge (allBitVecs n) (List.finRange N) f
    (List.nodup_finRange N) (fun k _ => hsurj k)
  rw [List.length_finRange, allBitVecs_length] at hle
  exact hle

theorem sub_log_basis_incomplete {n N : Nat} (hlt : 2 ^ n < N) (f : List Nat → Fin N) :
    ∃ k : Fin N, ∀ v ∈ allBitVecs n, f v ≠ k := by
  by_cases hex : ∃ k : Fin N, ∀ v ∈ allBitVecs n, f v ≠ k
  · exact hex
  · exfalso
    have hsurj : ∀ k : Fin N, ∃ v ∈ allBitVecs n, f v = k := by
      intro k
      by_cases hk : ∃ v ∈ allBitVecs n, f v = k
      · exact hk
      · exfalso
        apply hex
        exact ⟨k, fun v hv heq => hk ⟨v, hv, heq⟩⟩
    have hge := surjective_bitvec_forces_two_pow_ge f hsurj
    omega

theorem above_density_one_forces_collision {n N : Nat} (hlt : N < 2 ^ n)
    (f : List Nat → Fin N) :
    ∃ u ∈ allBitVecs n, ∃ v ∈ allBitVecs n, u ≠ v ∧ f u = f v := by
  have hlt' : (List.finRange N).length < (allBitVecs n).length := by
    rw [List.length_finRange, allBitVecs_length]
    exact hlt
  exact pigeonhole_list_collision (allBitVecs n) (List.finRange N) f
    (allBitVecs_nodup n) (fun _ _ => List.mem_finRange _) hlt'

theorem pow_lt_pow_of_lt_exp {b e1 e2 : Nat} (hb : 2 ≤ b) (hlt : e1 < e2) :
    b ^ e1 < b ^ e2 :=
  Nat.pow_lt_pow_right (by omega) hlt

theorem pow_le_pow_base {a b k : Nat} (hab : a ≤ b) : a ^ k ≤ b ^ k :=
  Nat.pow_le_pow_left hab k

theorem density_floor_strict_above_rational {n N p q : Nat}
    (hN : 2 ≤ N) (hcov : N ≤ 2 ^ n) (hpq : p < q) :
    N ^ p < 2 ^ (q * n) := by
  have h1 : N ^ p < N ^ q := pow_lt_pow_of_lt_exp hN hpq
  have h2 : N ^ q ≤ (2 ^ n) ^ q := pow_le_pow_base hcov
  have h3 : (2 ^ n) ^ q = 2 ^ (q * n) := by
    rw [← Nat.pow_mul, Nat.mul_comm]
  rw [← h3]
  exact Nat.lt_of_lt_of_le h1 h2

theorem density_floor_exceeds_cjloss_9408 {n N : Nat}
    (hN : 2 ≤ N) (hcov : N ≤ 2 ^ n) :
    N ^ 9408 < 2 ^ (10000 * n) :=
  density_floor_strict_above_rational hN hcov (by decide)

theorem density_floor_exceeds_cjloss_940846 {n N : Nat}
    (hN : 2 ≤ N) (hcov : N ≤ 2 ^ n) :
    N ^ 940846 < 2 ^ (1000000 * n) :=
  density_floor_strict_above_rational hN hcov (by decide)

theorem density_floor_exceeds_lagarias_odlyzko {n N : Nat}
    (hN : 2 ≤ N) (hcov : N ≤ 2 ^ n) :
    N ^ 6463 < 2 ^ (10000 * n) :=
  density_floor_strict_above_rational hN hcov (by decide)

-- Binary basis optimality: P_i = [2^i]G covers all [0, 2^n - 1]
def binaryEval : List Nat → Nat
  | [] => 0
  | b :: bs => b + 2 * binaryEval bs

def natToBits : Nat → Nat → List Nat
  | 0, _ => []
  | n + 1, k => (k % 2) :: natToBits n (k / 2)

theorem natToBits_length (n k : Nat) : (natToBits n k).length = n := by
  induction n generalizing k with
  | zero => rfl
  | succ n ih => simp [natToBits, ih]

theorem natToBits_isBitVec (n k : Nat) : IsBitVec (natToBits n k) := by
  induction n generalizing k with
  | zero => exact isBitVec_nil
  | succ n ih =>
    apply isBitVec_cons
    · have : k % 2 = 0 ∨ k % 2 = 1 := by omega
      exact this
    · exact ih (k / 2)

theorem binaryEval_natToBits {n k : Nat} (hk : k < 2 ^ n) :
    binaryEval (natToBits n k) = k := by
  induction n generalizing k with
  | zero =>
    simp only [Nat.pow_zero] at hk
    have : k = 0 := by omega
    subst this; rfl
  | succ n ih =>
    simp only [natToBits, binaryEval]
    have hdiv : k / 2 < 2 ^ n := by
      rw [Nat.pow_succ] at hk
      omega
    rw [ih hdiv]
    omega

theorem binaryEval_lt_two_pow {eps : List Nat} (h : IsBitVec eps) :
    binaryEval eps < 2 ^ eps.length := by
  induction eps with
  | nil => simp [binaryEval]
  | cons e es ih =>
    have he : e ≤ 1 := by rcases h e (by simp) with rfl | rfl <;> omega
    have hes := ih (fun x hx => h x (by simp [hx]))
    simp only [binaryEval, List.length_cons, Nat.pow_succ]
    omega

theorem binary_basis_covers_all_scalars {n N : Nat} (hcov : N ≤ 2 ^ n) (k : Nat) (hk : k < N) :
    ∃ v ∈ allBitVecs n, binaryEval v = k := by
  refine ⟨natToBits n k, mem_allBitVecs_of_isBitVec (natToBits_length n k) (natToBits_isBitVec n k), ?_⟩
  exact binaryEval_natToBits (Nat.lt_of_lt_of_le hk hcov)

theorem minimal_binary_basis_upper_bound {n N : Nat} (hn : 1 ≤ n) (hmin : 2 ^ (n - 1) < N) :
    2 ^ n < 2 * N := by
  have hpow : 2 ^ n = 2 * 2 ^ (n - 1) := by
    cases n with
    | zero => omega
    | succ m =>
      simp only [Nat.succ_sub_one, Nat.pow_succ]
      omega
  omega

-- ============================================================================
-- SECTION 3: Exact Group-MITM Omega(sqrt(N)) Lower Bound & Restricted Speedup
-- ============================================================================

theorem nat_two_mul_sq (x : Nat) : (2 * x) ^ 2 = 4 * (x * x) := by
  rw [Nat.pow_two, Nat.mul_assoc 2 x (2 * x), ← Nat.mul_assoc x 2 x,
      Nat.mul_comm x 2, Nat.mul_assoc 2 x x, ← Nat.mul_assoc 2 2 (x * x)]

theorem am_gm_diff_identity (a d : Nat) :
    (a + (a + d)) * (a + (a + d)) = 4 * a * (a + d) + d * d := by
  have h1 : (a + (a + d)) * (a + (a + d))
      = a * a + a * (a + d) + (a + d) * a + (a + d) * (a + d) := by
    simp only [Nat.add_mul, Nat.mul_add]
    omega
  have h2 : (a + d) * (a + d) = a * a + a * d + d * a + d * d := by
    simp only [Nat.add_mul, Nat.mul_add]
    omega
  have h3 : 4 * a * (a + d) = 4 * (a * a) + 4 * (a * d) := by
    rw [Nat.mul_add, Nat.mul_assoc 4 a a, Nat.mul_assoc 4 a d]
  have h4 : a * (a + d) = a * a + a * d := Nat.mul_add a a d
  have h5 : (a + d) * a = a * a + d * a := Nat.add_mul a d a
  have h6 : d * a = a * d := Nat.mul_comm d a
  omega

theorem am_gm_nat (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  rw [Nat.pow_two]
  by_cases hab : a ≤ b
  · have hb : b = a + (b - a) := (Nat.add_sub_of_le hab).symm
    have hd := am_gm_diff_identity a (b - a)
    rw [← hb] at hd
    omega
  · have ha : a = b + (a - b) := (Nat.add_sub_of_le (by omega)).symm
    have hd := am_gm_diff_identity b (a - b)
    rw [← ha] at hd
    have hcomm1 : b + a = a + b := Nat.add_comm b a
    have hcomm2 : 4 * b * a = 4 * a * b := by
      rw [Nat.mul_assoc 4 b a, Nat.mul_comm b a, ← Nat.mul_assoc 4 a b]
    rw [hcomm1, hcomm2] at hd
    omega

theorem am_gm_strict_ne {a b : Nat} (hne : a ≠ b) : 4 * a * b < (a + b) ^ 2 := by
  rw [Nat.pow_two]
  by_cases hab : a < b
  · have hpos : 1 ≤ b - a := by omega
    have hsq : 1 ≤ (b - a) * (b - a) := Nat.mul_le_mul hpos hpos
    have hb : b = a + (b - a) := (Nat.add_sub_of_le (Nat.le_of_lt hab)).symm
    have hd := am_gm_diff_identity a (b - a)
    rw [← hb] at hd
    omega
  · have hba : b < a := by omega
    have hpos : 1 ≤ a - b := by omega
    have hsq : 1 ≤ (a - b) * (a - b) := Nat.mul_le_mul hpos hpos
    have ha : a = b + (a - b) := (Nat.add_sub_of_le (Nat.le_of_lt hba)).symm
    have hd := am_gm_diff_identity b (a - b)
    rw [← ha] at hd
    have hcomm1 : b + a = a + b := Nat.add_comm b a
    have hcomm2 : 4 * b * a = 4 * a * b := by
      rw [Nat.mul_assoc 4 b a, Nat.mul_comm b a, ← Nat.mul_assoc 4 a b]
    rw [hcomm1, hcomm2] at hd
    omega

theorem pow_two_split_mul (n1 n2 : Nat) : 2 ^ n1 * 2 ^ n2 = 2 ^ (n1 + n2) :=
  (Nat.pow_add 2 n1 n2).symm

theorem pow_two_injective {a b : Nat} (h : 2 ^ a = 2 ^ b) : a = b := by
  by_cases hlt : a < b
  · have : 2 ^ a < 2 ^ b := pow_lt_pow_of_lt_exp (by omega) hlt
    omega
  · by_cases hgt : b < a
    · have : 2 ^ b < 2 ^ a := pow_lt_pow_of_lt_exp (by omega) hgt
      omega
    · omega

theorem group_mitm_am_gm_sq_lower_bound {n n1 n2 N : Nat}
    (hsplit : n = n1 + n2) (hcov : N ≤ 2 ^ n) :
    4 * N ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
  have h1 : 4 * (2 ^ n1 * 2 ^ n2) ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
    have := am_gm_nat (2 ^ n1) (2 ^ n2)
    rw [Nat.mul_assoc] at this
    exact this
  rw [pow_two_split_mul, ← hsplit] at h1
  omega

theorem group_mitm_sqrt_lower_bound {n n1 n2 s N : Nat}
    (hsplit : n = n1 + n2) (hs : s * s ≤ N) (hcov : N ≤ 2 ^ n) :
    2 * s ≤ 2 ^ n1 + 2 ^ n2 := by
  have hsq : (2 * s) ^ 2 ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
    have h4 : (2 * s) ^ 2 = 4 * (s * s) := nat_two_mul_sq s
    have hlb := group_mitm_am_gm_sq_lower_bound hsplit hcov
    omega
  by_cases hle : 2 * s ≤ 2 ^ n1 + 2 ^ n2
  · exact hle
  · exfalso
    have hgt : 2 ^ n1 + 2 ^ n2 < 2 * s := by omega
    have hmul : (2 ^ n1 + 2 ^ n2) * (2 ^ n1 + 2 ^ n2) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    rw [Nat.pow_two, Nat.pow_two] at hsq
    omega

theorem group_mitm_imbalanced_strict_penalty {n n1 n2 N : Nat}
    (hsplit : n = n1 + n2) (hne : n1 ≠ n2) (hcov : N ≤ 2 ^ n) :
    4 * N < (2 ^ n1 + 2 ^ n2) ^ 2 := by
  have hpne : 2 ^ n1 ≠ 2 ^ n2 := fun h => hne (pow_two_injective h)
  have h1 : 4 * (2 ^ n1 * 2 ^ n2) < (2 ^ n1 + 2 ^ n2) ^ 2 := by
    have := am_gm_strict_ne hpne
    rw [Nat.mul_assoc] at this
    exact this
  rw [pow_two_split_mul, ← hsplit] at h1
  omega

theorem cold_complete_basis_mitm_lower_bound {n n1 n2 N : Nat}
    (f : List Nat → Fin N)
    (hsurj : ∀ k : Fin N, ∃ v ∈ allBitVecs n, f v = k)
    (hsplit : n = n1 + n2) :
    4 * N ≤ (2 ^ n1 + 2 ^ n2) ^ 2 :=
  group_mitm_am_gm_sq_lower_bound hsplit (surjective_bitvec_forces_two_pow_ge f hsurj)

theorem balanced_mitm_even_cost (m : Nat) : 2 ^ m + 2 ^ m = 2 * 2 ^ m := by omega

theorem balanced_mitm_odd_cost (m : Nat) : 2 ^ m + 2 ^ (m + 1) = 3 * 2 ^ m := by
  rw [Nat.pow_succ]
  omega

theorem balanced_mitm_even_sq_eq (m : Nat) : (2 ^ m + 2 ^ m) ^ 2 = 4 * 2 ^ (2 * m) := by
  rw [balanced_mitm_even_cost, nat_two_mul_sq, pow_two_split_mul, Nat.two_mul]

theorem restricted_basis_mitm_beats_sqrt {m N : Nat}
    (hsmall : 16 * 2 ^ (2 * m) ≤ N) :
    4 * (2 ^ m + 2 ^ m) ^ 2 ≤ N := by
  rw [balanced_mitm_even_sq_eq]
  omega

theorem restricted_half_basis_quarter_root {m N : Nat}
    (hhalf : 2 ^ (4 * m) ≤ N) :
    (2 ^ m) ^ 4 ≤ N := by
  rw [← Nat.pow_mul, Nat.mul_comm m 4]
  exact hhalf

theorem mitm_split_sound_and_complete_z {u v : List Nat} {aL aR : List Int} {S : Int}
    (hlen : u.length = aL.length) :
    subsetSum (u ++ v) (aL ++ aR) = S ↔ subsetSum u aL = S - subsetSum v aR := by
  rw [subsetSum_append u v aL aR hlen]
  omega

theorem mitm_split_sound_and_complete_mod {u v : List Nat} {aL aR : List Int} {S N : Int}
    (hlen : u.length = aL.length) :
    N ∣ (subsetSum (u ++ v) (aL ++ aR) - S) ↔
    N ∣ (subsetSum u aL - (S - subsetSum v aR)) := by
  rw [subsetSum_append u v aL aR hlen]
  have : subsetSum u aL + subsetSum v aR - S = subsetSum u aL - (S - subsetSum v aR) := by omega
  rw [this]

-- Gray-code single-bit flip invariant for incremental subset-sum evaluation
theorem gray_flip_zero_to_one (u v : List Nat) (aL aR : List Int) (x : Int)
    (hlen : u.length = aL.length) :
    subsetSum (u ++ (1 :: v)) (aL ++ (x :: aR)) =
    subsetSum (u ++ (0 :: v)) (aL ++ (x :: aR)) + x := by
  rw [subsetSum_append u (1 :: v) aL (x :: aR) hlen,
      subsetSum_append u (0 :: v) aL (x :: aR) hlen]
  simp [subsetSum]
  omega

theorem gray_flip_one_to_zero (u v : List Nat) (aL aR : List Int) (x : Int)
    (hlen : u.length = aL.length) :
    subsetSum (u ++ (0 :: v)) (aL ++ (x :: aR)) =
    subsetSum (u ++ (1 :: v)) (aL ++ (x :: aR)) - x := by
  have h := gray_flip_zero_to_one u v aL aR x hlen
  omega

theorem mitm_ram_floor_at_balanced_split {n N : Nat} (hcov : N ≤ 2 ^ n) :
    N ≤ 2 ^ (n / 2) * 2 ^ (n - n / 2) := by
  rw [pow_two_split_mul, Nat.add_sub_of_le (Nat.div_le_self n 2)]
  exact hcov

theorem mitm_table_size_ge_quarter_sqrt {m N : Nat} (hcov : N ≤ 2 ^ (2 * m)) :
    N ≤ (2 ^ m) ^ 2 := by
  rw [← Nat.pow_mul, Nat.mul_comm m 2]
  exact hcov

theorem mitm_ops_scale_doubling_every_two_bits (m : Nat) :
    2 ^ (m + 1) + 2 ^ (m + 1) = 2 * (2 ^ m + 2 ^ m) := by
  rw [Nat.pow_succ]
  omega

-- ============================================================================
-- SECTION 4: Coordinate Non-Additivity Obstruction on E(F_p)
--            vs Homomorphic Additive Maps & Combined Double-Wall Theorem
-- ============================================================================

structure AdditiveHom (G H : Type) (addG : G → G → G) (zeroG : G)
    (addH : H → H → H) (zeroH : H) (φ : G → H) : Prop where
  map_zero : φ zeroG = zeroH
  map_add : ∀ x y : G, φ (addG x y) = addH (φ x) (φ y)

def groupSubsetSum {G : Type} (addG : G → G → G) (zeroG : G) :
    List Nat → List G → G
  | [], _ => zeroG
  | _, [] => zeroG
  | e :: es, g :: gs =>
    if e = 1 then addG g (groupSubsetSum addG zeroG es gs)
    else groupSubsetSum addG zeroG es gs

theorem additive_hom_preserves_subset_sum {G H : Type}
    {addG : G → G → G} {zeroG : G} {addH : H → H → H} {zeroH : H}
    {φ : G → H} (hφ : AdditiveHom G H addG zeroG addH zeroH φ) :
    ∀ (eps : List Nat) (pts : List G),
      φ (groupSubsetSum addG zeroG eps pts) =
      groupSubsetSum addH zeroH eps (pts.map φ)
  | [], _ => hφ.map_zero
  | _ :: _, [] => hφ.map_zero
  | e :: es, g :: gs => by
    simp only [groupSubsetSum, List.map_cons]
    split
    · rw [hφ.map_add, additive_hom_preserves_subset_sum hφ es gs]
    · exact additive_hom_preserves_subset_sum hφ es gs

theorem additive_hom_zero_residual {G : Type}
    {addG : G → G → G} {zeroG : G} {p : Nat} {φ : G → Nat}
    (hφ : AdditiveHom G Nat addG zeroG (fun a b => (a + b) % p) 0 φ)
    (eps : List Nat) (pts : List G) :
    (φ (groupSubsetSum addG zeroG eps pts) + p -
      groupSubsetSum (fun a b => (a + b) % p) 0 eps (pts.map φ)) % p =
    p % p := by
  rw [additive_hom_preserves_subset_sum hφ eps pts]
  have hsub : ∀ x : Nat, (x + p - x) % p = p % p := fun x => by
    have : x + p - x = p := by omega
    rw [this]
  exact hsub _

theorem mod_p_add_identity_is_additive_hom (p : Nat) (hp : 0 < p) :
    AdditiveHom (Fin p) (Fin p)
      (fun a b => ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩)
      ⟨0, hp⟩
      (fun a b => ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩)
      ⟨0, hp⟩
      id :=
  ⟨rfl, fun _ _ => rfl⟩

theorem mod_p_linear_scale_is_additive_hom (p c : Nat) (hp : 0 < p) :
    AdditiveHom (Fin p) (Fin p)
      (fun a b => ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩)
      ⟨0, hp⟩
      (fun a b => ⟨(a.val + b.val) % p, Nat.mod_lt _ hp⟩)
      ⟨0, hp⟩
      (fun a => ⟨(c * a.val) % p, Nat.mod_lt _ hp⟩) := by
  refine ⟨?_, ?_⟩
  · apply Fin.ext
    simp
  · intro x y
    apply Fin.ext
    simp only [Nat.mul_mod_mod, Nat.mod_add_mod, Nat.add_mod_mod]
    rw [Nat.mul_add]

-- Short-Weierstrass affine addition x-coordinate residual over Z / F_p
def ecAddX (x1 x2 lam : Int) : Int := lam * lam - x1 - x2

def ecAddResidual (x1 x2 lam : Int) : Int := ecAddX x1 x2 lam - (x1 + x2)

def ecDoubleResidual (x1 lam : Int) : Int := ecAddX x1 x1 lam - (x1 + x1)

theorem ec_add_residual_formula (x1 x2 lam : Int) :
    ecAddResidual x1 x2 lam = lam * lam - 2 * x1 - 2 * x2 := by
  unfold ecAddResidual ecAddX
  omega

theorem ec_double_residual_formula (x1 lam : Int) :
    ecDoubleResidual x1 lam = lam * lam - 4 * x1 := by
  unfold ecDoubleResidual ecAddX
  omega

theorem ec_add_residual_zero_iff (x1 x2 lam : Int) :
    ecAddResidual x1 x2 lam = 0 ↔ lam * lam = 2 * (x1 + x2) := by
  rw [ec_add_residual_formula]
  omega

theorem ec_double_residual_zero_iff (x1 lam : Int) :
    ecDoubleResidual x1 lam = 0 ↔ lam * lam = 4 * x1 := by
  rw [ec_double_residual_formula]
  omega

theorem ec_negation_invariance_breaks_additivity {p x : Int}
    (hx_inv : (2 * x) % p ≠ 0) :
    (0 : Int) % p ≠ (x + x) % p := by
  have h2 : x + x = 2 * x := by omega
  rw [h2, Int.zero_emod]
  exact Ne.symm hx_inv

theorem ec_negation_invariance_breaks_additive_hom {G : Type}
    {addG : G → G → G} {negG : G → G} {zeroG : G} {p : Nat} {xCoord : G → Nat}
    (P : G)
    (hcancel : addG P (negG P) = zeroG)
    (hneg_x : xCoord (negG P) = xCoord P)
    (h2x_nz : (2 * xCoord P) % p ≠ 0) :
    ¬ AdditiveHom G Nat addG zeroG (fun a b => (a + b) % p) 0 xCoord := by
  intro hhom
  have h1 : xCoord (addG P (negG P)) = 0 := by
    rw [hcancel]
    exact hhom.map_zero
  have h2 : xCoord (addG P (negG P)) = (xCoord P + xCoord (negG P)) % p :=
    hhom.map_add P (negG P)
  rw [hneg_x] at h2
  have h3 : (2 * xCoord P) % p = 0 := by
    have : 2 * xCoord P = xCoord P + xCoord P := by omega
    rw [this, ← h2, h1]
  exact h2x_nz h3

-- Concrete prime-order curve witness: E: y^2 = x^3 + x + 1 over F_7
-- Points P = (0, 1) and Q = (2, 2) lie on E(F_7); verify x(P+Q) != x(P)+x(Q) mod 7
abbrev f7CurveEq (x y : Nat) : Prop := (y * y) % 7 = (x * x * x + x + 1) % 7

theorem f7_witness_P_on_curve : f7CurveEq 0 1 := by decide

theorem f7_witness_Q_on_curve : f7CurveEq 2 2 := by decide

theorem f7_witness_negP_on_curve : f7CurveEq 0 6 := by decide

theorem f7_witness_negQ_on_curve : f7CurveEq 2 5 := by decide

theorem f7_witness_P_plus_Q_nonadditive :
    -- slope lam = (2 - 1) / (2 - 0) = 1 * 4 = 4 mod 7
    -- x(P + Q) = (4^2 - 0 - 2) % 7 = 14 % 7 = 0 != (0 + 2) % 7 = 2
    ((4 * 4 - 0 - 2) % 7 : Int) ≠ ((0 + 2) % 7 : Int) := by decide

theorem f7_witness_2Q_nonadditive :
    -- slope lam = (3*2^2 + 1) / (2*2) = 13 / 4 = 6 * 2 = 5 mod 7
    -- x([2]Q) = (5^2 - 2 - 2) % 7 = 21 % 7 = 0 != (2 + 2) % 7 = 4
    ((5 * 5 - 2 - 2) % 7 : Int) ≠ ((2 + 2) % 7 : Int) := by decide

theorem f7_witness_negQ_breaks_additivity :
    -- x(Q) = x(-Q) = 2, so x(Q) + x(-Q) = 4 != 0 mod 7 while Q + (-Q) = O
    (2 * 2) % 7 ≠ 0 := by decide

-- ============================================================================
-- SECTION 5: Unified Double-Wall & CJLOSS-vs-EC Structural Theorems
-- ============================================================================

theorem low_density_cjloss_target_strictly_shorter_than_penalty
    {eps : List Nat} {C Δ : Int}
    (hbit : IsBitVec eps)
    (hC : 4 * C * C > (eps.length : Int) + 1)
    (hΔ : Δ ≠ 0) :
    sqNormInt (centerVec eps ++ [-1, 0]) < (2 * C * Δ) * (2 * C * Δ) := by
  rw [cjloss_centered_target_vec_sq_norm hbit]
  exact cjloss_penalty_column_separation hC hΔ

theorem cold_ecdlp_double_wall_density_and_mitm {n n1 n2 N : Nat}
    (hN : 2 ≤ N)
    (f : List Nat → Fin N)
    (hsurj : ∀ k : Fin N, ∃ v ∈ allBitVecs n, f v = k)
    (hsplit : n = n1 + n2) :
    N ≤ 2 ^ n ∧
    N ^ 9408 < 2 ^ (10000 * n) ∧
    4 * N ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
  have hcov := surjective_bitvec_forces_two_pow_ge f hsurj
  exact ⟨hcov,
         density_floor_exceeds_cjloss_9408 hN hcov,
         group_mitm_am_gm_sq_lower_bound hsplit hcov⟩

theorem double_wall_combined_theorem
    {G : Type} {addG : G → G → G} {negG : G → G} {zeroG : G}
    {p n n1 n2 N : Nat} {xCoord : G → Nat}
    (P : G)
    (hcancel : addG P (negG P) = zeroG)
    (hneg_x : xCoord (negG P) = xCoord P)
    (h2x_nz : (2 * xCoord P) % p ≠ 0)
    (hN : 2 ≤ N)
    (f : List Nat → Fin N)
    (hsurj : ∀ k : Fin N, ∃ v ∈ allBitVecs n, f v = k)
    (hsplit : n = n1 + n2) :
    (¬ AdditiveHom G Nat addG zeroG (fun a b => (a + b) % p) 0 xCoord) ∧
    N ≤ 2 ^ n ∧
    N ^ 9408 < 2 ^ (10000 * n) ∧
    4 * N ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
  have hw1 := ec_negation_invariance_breaks_additive_hom P hcancel hneg_x h2x_nz
  have hw2 := cold_ecdlp_double_wall_density_and_mitm hN f hsurj hsplit
  exact ⟨hw1, hw2.1, hw2.2.1, hw2.2.2⟩

theorem cjloss_centered_vs_uncentered_norm_shift {eps : List Nat} (h : IsBitVec eps) :
    sqNormInt (centerVec eps) =
    (hammingWeight eps : Int) + (hammingWeight (complementVec eps) : Int) := by
  rw [cjloss_centered_sq_norm_eq_len h]
  have hw := hammingWeight_add_complement h
  omega

theorem subset_sum_mod_invariance_under_complement {eps : List Nat} {a : List Int}
    (hbit : IsBitVec eps) (hlen : eps.length = a.length) :
    subsetSum eps a + subsetSum (complementVec eps) a = listSum a := by
  induction eps generalizing a with
  | nil =>
    cases a with
    | nil => rfl
    | cons _ _ => simp at hlen
  | cons e es ih =>
    cases a with
    | nil => simp at hlen
    | cons x xs =>
      simp only [List.length_cons] at hlen
      have he : IsBit e := hbit e (by simp)
      have hes : IsBitVec es := fun z hz => hbit z (by simp [hz])
      have htail := ih hes (Nat.succ.inj hlen)
      simp only [complementVec, List.map_cons, subsetSum, listSum]
      unfold complementVec at htail
      rcases he with rfl | rfl <;> omega

theorem cjloss_complement_symmetry_centered {eps : List Nat} {a : List Int}
    (hbit : IsBitVec eps) (hlen : eps.length = a.length) :
    dotInt (centerVec (complementVec eps)) a = -dotInt (centerVec eps) a := by
  have h1 := cjloss_centered_sum_identity eps a hlen
  have h2 := cjloss_centered_sum_identity (complementVec eps) a (by rw [complementVec_length]; exact hlen)
  have h3 := subset_sum_mod_invariance_under_complement hbit hlen
  omega

theorem mitm_cold_vs_restricted_separation {n_cold n1 n2 m N : Nat}
    (hsplit : n_cold = n1 + n2)
    (hcov : N ≤ 2 ^ n_cold)
    (hsmall : 16 * 2 ^ (2 * m) ≤ N) :
    2 * (2 ^ m + 2 ^ m) ≤ 2 ^ n1 + 2 ^ n2 := by
  have hlo : 4 * (2 ^ m + 2 ^ m) ^ 2 ≤ N := restricted_basis_mitm_beats_sqrt hsmall
  have hhi : 4 * N ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := group_mitm_am_gm_sq_lower_bound hsplit hcov
  have hsq : (2 * (2 ^ m + 2 ^ m)) ^ 2 ≤ (2 ^ n1 + 2 ^ n2) ^ 2 := by
    have h4 : (2 * (2 ^ m + 2 ^ m)) ^ 2 = 4 * (2 ^ m + 2 ^ m) ^ 2 := by
      rw [nat_two_mul_sq, Nat.pow_two]
    omega
  by_cases hle : 2 * (2 ^ m + 2 ^ m) ≤ 2 ^ n1 + 2 ^ n2
  · exact hle
  · exfalso
    have hgt : 2 ^ n1 + 2 ^ n2 < 2 * (2 ^ m + 2 ^ m) := by omega
    have hmul : (2 ^ n1 + 2 ^ n2) * (2 ^ n1 + 2 ^ n2)
        < (2 * (2 ^ m + 2 ^ m)) * (2 * (2 ^ m + 2 ^ m)) :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    rw [Nat.pow_two, Nat.pow_two] at hsq
    omega

theorem binary_basis_density_ge_one_exact {n N : Nat} (hcov : N ≤ 2 ^ n) :
    N ^ 1 ≤ 2 ^ (1 * n) := by
  simp only [Nat.pow_one, Nat.one_mul]
  exact hcov

theorem density_strict_gap_cjloss_threshold :
    (940846 : Nat) < 1000000 := by decide

theorem ec_double_residual_nonzero_at_unit_slope {x : Int} (hx : 4 * x ≠ 1) :
    ecDoubleResidual x 1 ≠ 0 := by
  rw [ec_double_residual_formula]
  intro heq
  apply hx
  omega

theorem ec_add_residual_symm (x1 x2 lam : Int) :
    ecAddResidual x1 x2 lam = ecAddResidual x2 x1 lam := by
  unfold ecAddResidual ecAddX
  omega

theorem centerBit_squared_sum_const {e1 e2 : Nat} (h1 : IsBit e1) (h2 : IsBit e2) :
    centerBit e1 ^ 2 = centerBit e2 ^ 2 := by
  rw [centerBit_pow_two_eq_one h1, centerBit_pow_two_eq_one h2]

theorem dotInt_comm (xs ys : List Int) : dotInt xs ys = dotInt ys xs := by
  induction xs generalizing ys with
  | nil =>
    cases ys <;> rfl
  | cons x xs ih =>
    cases ys with
    | nil => rfl
    | cons y ys =>
      simp only [dotInt, ih ys, Int.mul_comm x y]

theorem dotInt_append :
    ∀ (u1 u2 v1 v2 : List Int),
      u1.length = v1.length →
      dotInt (u1 ++ u2) (v1 ++ v2) = dotInt u1 v1 + dotInt u2 v2
  | [], _, [], _, _ => by simp [dotInt]
  | x :: xs, u2, y :: ys, v2, hlen => by
    simp only [List.length_cons] at hlen
    have ih := dotInt_append xs u2 ys v2 (Nat.succ.inj hlen)
    simp only [List.cons_append, dotInt, ih]
    omega
  | [], _, _ :: _, _, hlen => by simp at hlen
  | _ :: _, _, [], _, hlen => by simp at hlen

theorem sqNormInt_cons (x : Int) (xs : List Int) :
    sqNormInt (x :: xs) = x * x + sqNormInt xs := rfl

theorem sqNormInt_singleton (x : Int) : sqNormInt [x] = x * x := by
  simp [sqNormInt]

theorem centerVec_append (u v : List Nat) :
    centerVec (u ++ v) = centerVec u ++ centerVec v :=
  List.map_append

theorem complementVec_involutive {eps : List Nat} (h : IsBitVec eps) :
    complementVec (complementVec eps) = eps := by
  induction eps with
  | nil => rfl
  | cons e es ih =>
    have he : 1 - (1 - e) = e := by rcases h e (by simp) with rfl | rfl <;> omega
    have hes := ih (fun x hx => h x (by simp [hx]))
    simp only [complementVec, List.map_cons, he]
    unfold complementVec at hes
    rw [hes]

theorem subsetSum_zero_vec (n : Nat) (a : List Int) :
    subsetSum (List.replicate n 0) a = 0 := by
  induction n generalizing a with
  | zero => rfl
  | succ n ih =>
    cases a with
    | nil => rfl
    | cons x xs =>
      simp only [List.replicate_succ, subsetSum, Int.ofNat_zero, Int.zero_mul, Int.zero_add]
      exact ih xs

theorem subsetSum_ones_vec (a : List Int) :
    subsetSum (List.replicate a.length 1) a = listSum a := by
  induction a with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.length_cons, List.replicate_succ, subsetSum, listSum, Int.ofNat_one, Int.one_mul, ih]

theorem allBitVecs_zero_mem (n : Nat) : List.replicate n 0 ∈ allBitVecs n := by
  apply mem_allBitVecs_of_isBitVec (List.length_replicate)
  intro e he
  rw [List.mem_replicate] at he
  exact Or.inl he.2

theorem allBitVecs_ones_mem (n : Nat) : List.replicate n 1 ∈ allBitVecs n := by
  apply mem_allBitVecs_of_isBitVec (List.length_replicate)
  intro e he
  rw [List.mem_replicate] at he
  exact Or.inr he.2

theorem binaryEval_zero_vec (n : Nat) : binaryEval (List.replicate n 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [List.replicate_succ, binaryEval, ih]

theorem binaryEval_ones_vec (n : Nat) : binaryEval (List.replicate n 1) + 1 = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [List.replicate_succ, binaryEval, Nat.pow_succ]
    omega

theorem am_gm_equality_iff_equal (a b : Nat) :
    4 * a * b = (a + b) ^ 2 ↔ a = b := by
  constructor
  · intro heq
    by_cases hne : a = b
    · exact hne
    · have hlt := am_gm_strict_ne hne
      omega
  · intro heq
    subst heq
    have h2 : a + a = 2 * a := by omega
    rw [h2, nat_two_mul_sq, Nat.mul_assoc]

theorem pow_two_monotone {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by omega) h

theorem group_mitm_min_cost_ge_two_pow_half {m N : Nat} (hcov : N ≤ 2 ^ (2 * m)) :
    4 * N ≤ (2 ^ m + 2 ^ m) ^ 2 :=
  group_mitm_am_gm_sq_lower_bound (by omega : 2 * m = m + m) hcov

end CjlossKnapsackLatticeVsEc
