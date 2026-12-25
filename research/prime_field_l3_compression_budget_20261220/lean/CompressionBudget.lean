/-
  CompressionBudget.lean — Core Lean 4 (v4.34.1, zero external dependencies).
  Formalizes the pigeonhole lower bounds behind Corollary 1.2 (Experiment L3):
  1. Any injective label h : Fin n → Fin L requires n ≤ L.
  2. Any ≤ k-to-1 label h : Fin n → Fin L requires n ≤ k * L.
  3. Any composition of an ≤ s-to-1 symmetry quotient with an injective label
     requires n ≤ s * L (e.g. s = 2 for negation-closed x-coordinate labels).
-/

namespace CompressionBudget

/-- Sum of a function `f : Fin L → Nat` over all elements of `Fin L`. -/
def sumOver : (L : Nat) → (Fin L → Nat) → Nat
  | 0, _ => 0
  | L + 1, f =>
      f ⟨L, Nat.lt_succ_self L⟩ +
        sumOver L (fun y => f ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)

/-- Exact fiber cardinality `|{x : Fin n | h x = y}|`. -/
def countFib : (n : Nat) → {L : Nat} → (Fin n → Fin L) → Fin L → Nat
  | 0, _, _, _ => 0
  | n + 1, _, h, y =>
      (if h ⟨n, Nat.lt_succ_self n⟩ = y then 1 else 0) +
        countFib n (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) y

/-- Additivity of `sumOver`. -/
theorem sumOver_add :
    ∀ (L : Nat) (f g : Fin L → Nat),
      sumOver L (fun y => f y + g y) = sumOver L f + sumOver L g
  | 0, _, _ => rfl
  | L + 1, f, g => by
      simp only [sumOver]
      rw [sumOver_add L (fun y => f ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)
                        (fun y => g ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)]
      omega

/-- Pointwise upper bound on `sumOver`. -/
theorem sumOver_le_mul :
    ∀ (L k : Nat) (f : Fin L → Nat),
      (∀ y : Fin L, f y ≤ k) → sumOver L f ≤ k * L
  | 0, _, _, _ => by simp [sumOver]
  | L + 1, k, f, hle => by
      simp only [sumOver]
      have h1 : f ⟨L, Nat.lt_succ_self L⟩ ≤ k := hle ⟨L, Nat.lt_succ_self L⟩
      have h2 : sumOver L (fun y => f ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩) ≤ k * L :=
        sumOver_le_mul L k (fun y => f ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)
          (fun y => hle ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)
      rw [Nat.mul_succ]
      omega

/-- Sum of an indicator function over `Fin L` is `0` if the target is outside `Fin L`. -/
theorem sumOver_zero_of_all_zero :
    ∀ (L : Nat) (f : Fin L → Nat),
      (∀ y : Fin L, f y = 0) → sumOver L f = 0
  | 0, _, _ => rfl
  | L + 1, f, hz => by
      simp only [sumOver]
      rw [hz ⟨L, Nat.lt_succ_self L⟩,
          sumOver_zero_of_all_zero L (fun y => f ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)
            (fun y => hz ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩)]

/-- Sum of the point indicator `fun y => if z = y then 1 else 0` over `Fin L` equals `1`. -/
theorem sumOver_indicator :
    ∀ (L : Nat) (z : Fin L),
      sumOver L (fun y => if z = y then 1 else 0) = 1
  | 0, z => Fin.elim0 z
  | L + 1, z => by
      simp only [sumOver]
      by_cases hz : z.val = L
      · have hzeq : z = ⟨L, Nat.lt_succ_self L⟩ := Fin.ext hz
        simp only [hzeq, ↓reduceIte]
        have hrest :
            sumOver L (fun y => if (⟨L, Nat.lt_succ_self L⟩ : Fin (L + 1)) = ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩ then 1 else 0) = 0 := by
          apply sumOver_zero_of_all_zero
          intro y
          have hne : (⟨L, Nat.lt_succ_self L⟩ : Fin (L + 1)) ≠ ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩ := by
            intro heq
            have hval : L = y.val := congrArg Fin.val heq
            omega
          simp [hne]
        rw [hrest]
      · have hlt : z.val < L := by omega
        have hne : z ≠ ⟨L, Nat.lt_succ_self L⟩ := by
          intro heq
          exact hz (congrArg Fin.val heq)
        simp only [hne, ↓reduceIte, Nat.zero_add]
        let z' : Fin L := ⟨z.val, hlt⟩
        have heq_fn :
            (fun y : Fin L => if z = ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩ then 1 else 0) =
              (fun y : Fin L => if z' = y then 1 else 0) := by
          funext y
          by_cases h : z.val = y.val
          · have h1 : z = ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩ := Fin.ext h
            have h2 : z' = y := Fin.ext h
            simp [h1, h2]
          · have h1 : z ≠ ⟨y.val, Nat.lt_succ_of_lt y.isLt⟩ :=
              fun heq => h (congrArg Fin.val heq)
            have h2 : z' ≠ y :=
              fun heq => h (congrArg Fin.val heq)
            simp [h1, h2]
        rw [heq_fn]
        exact sumOver_indicator L z'

/-- Conservation of fiber sizes: summing `countFib n h y` over all `y : Fin L` equals `n`. -/
theorem sum_countFib_eq :
    ∀ (n L : Nat) (h : Fin n → Fin L),
      sumOver L (fun y => countFib n h y) = n
  | 0, L, h => by
      apply sumOver_zero_of_all_zero
      intro y
      rfl
  | n + 1, L, h => by
      have hstep :
          sumOver L (fun y => countFib (n + 1) h y) =
            sumOver L (fun y => if h ⟨n, Nat.lt_succ_self n⟩ = y then 1 else 0) +
              sumOver L (fun y => countFib n (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) y) := by
        exact sumOver_add L
          (fun y => if h ⟨n, Nat.lt_succ_self n⟩ = y then 1 else 0)
          (fun y => countFib n (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) y)
      rw [hstep, sumOver_indicator L (h ⟨n, Nat.lt_succ_self n⟩),
          sum_countFib_eq n L (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)]
      omega

/-- If no element of `Fin n` maps to `y`, then `countFib n h y = 0`. -/
theorem countFib_eq_zero_of_forall_ne :
    ∀ (n L : Nat) (h : Fin n → Fin L) (y : Fin L),
      (∀ x : Fin n, h x ≠ y) → countFib n h y = 0
  | 0, _, _, _, _ => rfl
  | n + 1, L, h, y, hne => by
      simp only [countFib, hne ⟨n, Nat.lt_succ_self n⟩, ↓reduceIte, Nat.zero_add]
      exact countFib_eq_zero_of_forall_ne n L
        (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) y
        (fun i => hne ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)

/-- An injective map `h : Fin n → Fin L` has every fiber of size `≤ 1`. -/
theorem countFib_le_one_of_injective :
    ∀ (n L : Nat) (h : Fin n → Fin L),
      (∀ x₁ x₂ : Fin n, h x₁ = h x₂ → x₁ = x₂) →
      ∀ y : Fin L, countFib n h y ≤ 1
  | 0, _, _, _, _ => by simp [countFib]
  | n + 1, L, h, hinj, y => by
      simp only [countFib]
      by_cases hlast : h ⟨n, Nat.lt_succ_self n⟩ = y
      · simp only [hlast, ↓reduceIte]
        have hzero :
            countFib n (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) y = 0 := by
          apply countFib_eq_zero_of_forall_ne
          intro i heq
          have hsame : (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) =
              ⟨n, Nat.lt_succ_self n⟩ :=
            hinj _ _ (heq.trans hlast.symm)
          have hval : i.val = n := congrArg Fin.val hsame
          omega
        rw [hzero]
        exact Nat.le_refl 1
      · simp only [hlast, ↓reduceIte, Nat.zero_add]
        apply countFib_le_one_of_injective n L (fun i => h ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)
        intro i₁ i₂ heq
        have hsame := hinj ⟨i₁.val, Nat.lt_succ_of_lt i₁.isLt⟩
                           ⟨i₂.val, Nat.lt_succ_of_lt i₂.isLt⟩ heq
        have hval : i₁.val = i₂.val := congrArg (fun x : Fin (n + 1) => x.val) hsame
        exact Fin.ext hval

/-- **Theorem 1 (≤ k-to-1 pigeonhole lower bound):**
    Any map `h : Fin n → Fin L` with every fiber of size `≤ k` requires `n ≤ k * L`. -/
theorem pigeonhole_k_to_1 {n L k : Nat} (h : Fin n → Fin L)
    (hfib : ∀ y : Fin L, countFib n h y ≤ k) :
    n ≤ k * L := by
  rw [← sum_countFib_eq n L h]
  exact sumOver_le_mul L k (fun y => countFib n h y) hfib

/-- **Theorem 2 (Injective pigeonhole lower bound, Corollary 1.2):**
    Any injective label `h : Fin n → Fin L` requires `n ≤ L`. -/
theorem pigeonhole_injective {n L : Nat} (h : Fin n → Fin L)
    (hinj : ∀ x₁ x₂ : Fin n, h x₁ = h x₂ → x₁ = x₂) :
    n ≤ L := by
  have h1 : n ≤ 1 * L := pigeonhole_k_to_1 h (countFib_le_one_of_injective n L h hinj)
  omega

/-- **Theorem 3 (Symmetry-quotient compression bound):**
    Composing an `≤ s`-to-1 quotient `q : Fin n → Fin m` (e.g. `s = 2` for negation
    symmetry on x-coordinates) with an injective label `h : Fin m → Fin L` requires
    `n ≤ s * L`. -/
theorem pigeonhole_symmetry_quotient {n m L s : Nat}
    (q : Fin n → Fin m) (h : Fin m → Fin L)
    (hquot : ∀ z : Fin m, countFib n q z ≤ s)
    (hinj : ∀ z₁ z₂ : Fin m, h z₁ = h z₂ → z₁ = z₂) :
    n ≤ s * L := by
  have h1 : n ≤ s * m := pigeonhole_k_to_1 q hquot
  have h2 : m ≤ L := pigeonhole_injective h hinj
  exact Nat.le_trans h1 (Nat.mul_le_mul_left s h2)

#print axioms pigeonhole_k_to_1
#print axioms pigeonhole_injective
#print axioms pigeonhole_symmetry_quotient

end CompressionBudget
