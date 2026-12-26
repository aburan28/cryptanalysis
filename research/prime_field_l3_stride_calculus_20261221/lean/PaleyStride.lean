/-
  PaleyStride.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  1. Abstract and explicit n x n matrix cyclic displacement operators Z * C - C * Z
     over any commutative ring R, establishing that any operator C commuting with Z
     has zero cyclic displacement, and that every cyclic circulant matrix commutes
     with the cyclic shift matrix Z.
  2. The exact (7, 3, 1) Paley quadratic-residue difference set {1, 2, 4} mod 7,
     verifying that every nonzero difference 1..6 mod 7 occurs with multiplicity 1,
     and that its 7 x 7 cyclic incidence matrix has zero cyclic displacement.
-/

namespace PaleyStride

open Lean.Grind

/-! ## 1. Ring-level cyclic displacement identity -/

/-- Cyclic displacement of an operator `C` with respect to shift `Z`. -/
def cyclicDisplacement {R : Type u} [CommRing R] (Z C : R) : R :=
  Z * C - C * Z

/-- Note: the ring multiplication in `Mat n R` is noncommutative, so we also prove
    the ring-general identity over `Ring R` without assuming commutativity of `*`. -/
def ringDisplacement {R : Type u} [Ring R] (Z C : R) : R :=
  Z * C - C * Z

theorem commuting_has_zero_ringDisplacement {R : Type u} [Ring R] (Z C : R)
    (h : Z * C = C * Z) : ringDisplacement Z C = 0 := by
  unfold ringDisplacement
  rw [h, Ring.sub_eq_add_neg, AddCommGroup.add_neg_cancel]

/-! ## 2. Explicit `n x n` matrix operators, cyclic shift `Z`, and cyclic circulants -/

/-- Square `n x n` matrices over `R`. -/
abbrev Mat (n : Nat) (R : Type u) := Fin n → Fin n → R

/-- Finite sum `∑_{k < n} f(k)` in core Lean 4. -/
def finSum {R : Type u} [CommRing R] : (n : Nat) → (Fin n → R) → R
  | 0, _ => 0
  | n + 1, f =>
      finSum n (fun i => f ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) +
      f ⟨n, Nat.lt_succ_self n⟩

/-- Matrix multiplication `(A * B)_{i, j} = ∑_k A_{i, k} B_{k, j}`. -/
def matMul {n : Nat} {R : Type u} [CommRing R] (A B : Mat n R) : Mat n R :=
  fun i j => finSum n (fun k => A i k * B k j)

/-- Matrix subtraction `(A - B)_{i, j} = A_{i, j} - B_{i, j}`. -/
def matSub {n : Nat} {R : Type u} [CommRing R] (A B : Mat n R) : Mat n R :=
  fun i j => A i j - B i j

/-- Zero `n x n` matrix. -/
def matZero (n : Nat) {R : Type u} [CommRing R] : Mat n R :=
  fun _ _ => 0

/-- Cyclic displacement matrix `Z * M - M * Z`. -/
def matDisplacement {n : Nat} {R : Type u} [CommRing R] (Z M : Mat n R) : Mat n R :=
  matSub (matMul Z M) (matMul M Z)

/-- Any matrix `C` commuting with `Z` (`Z * C = C * Z`) has zero cyclic displacement. -/
theorem mat_commuting_has_zero_displacement {n : Nat} {R : Type u} [CommRing R]
    (Z C : Mat n R) (h : matMul Z C = matMul C Z) :
    matDisplacement Z C = matZero n := by
  unfold matDisplacement matSub matZero
  rw [h]
  funext i j
  grind

/-- Cyclic predecessor `(i - 1) mod (m + 1)` on `Fin (m + 1)`. -/
def prevFin {m : Nat} (i : Fin (m + 1)) : Fin (m + 1) :=
  ⟨(i.val + m) % (m + 1), Nat.mod_lt _ (Nat.succ_pos m)⟩

/-- Cyclic successor `(j + 1) mod (m + 1)` on `Fin (m + 1)`. -/
def nextFin {m : Nat} (j : Fin (m + 1)) : Fin (m + 1) :=
  ⟨(j.val + 1) % (m + 1), Nat.mod_lt _ (Nat.succ_pos m)⟩

/-- Cyclic index difference `(j - i) mod (m + 1)` on `Fin (m + 1)`. -/
def cyclicDiff {m : Nat} (i j : Fin (m + 1)) : Fin (m + 1) :=
  ⟨(j.val + (m + 1) - i.val) % (m + 1), Nat.mod_lt _ (Nat.succ_pos m)⟩

/-- Cyclic down-shift matrix `Z`: `Z_{i, k} = 1` iff `k = prevFin i`. -/
def cyclicShift (m : Nat) {R : Type u} [CommRing R] : Mat (m + 1) R :=
  fun i k => if k = prevFin i then 1 else 0

/-- Cyclic circulant matrix with first-row coefficients `c : Fin (m + 1) → R`. -/
def circulant {m : Nat} {R : Type u} [CommRing R] (c : Fin (m + 1) → R) : Mat (m + 1) R :=
  fun i j => c (cyclicDiff i j)

/-- Summing a function vanishing everywhere fails to add anything nonzero. -/
theorem finSum_zero {R : Type u} [CommRing R] :
    ∀ (n : Nat) (f : Fin n → R), (∀ k : Fin n, f k = 0) → finSum n f = 0
  | 0, _, _ => rfl
  | n + 1, f, hf => by
      simp only [finSum]
      have h1 : finSum n (fun i => f ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) = 0 :=
        finSum_zero n _ (fun i => hf ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)
      have h2 : f ⟨n, Nat.lt_succ_self n⟩ = 0 := hf ⟨n, Nat.lt_succ_self n⟩
      rw [h1, h2]
      grind

/-- Kronecker-delta extraction on `finSum` (left delta `(if k = k0 then 1 else 0) * g k`). -/
theorem finSum_delta_left {R : Type u} [CommRing R] :
    ∀ (n : Nat) (k0 : Fin n) (g : Fin n → R),
      finSum n (fun k => (if k = k0 then (1 : R) else 0) * g k) = g k0
  | 0, k0, _ => Fin.elim0 k0
  | n + 1, k0, g => by
      simp only [finSum]
      by_cases hlast : k0.val = n
      · have hk0 : k0 = ⟨n, Nat.lt_succ_self n⟩ := Fin.ext hlast
        subst hk0
        have hzero : finSum n (fun i =>
            (if (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = ⟨n, Nat.lt_succ_self n⟩
             then (1 : R) else 0) * g ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) = 0 := by
          apply finSum_zero
          intro i
          have hne : (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) ≠ ⟨n, Nat.lt_succ_self n⟩ := by
            intro heq
            have hv : i.val = n := congrArg Fin.val heq
            exact Nat.ne_of_lt i.isLt hv
          simp [hne]
          grind
        rw [hzero]
        simp
        grind
      · have hlt : k0.val < n := Nat.lt_of_le_of_ne (Nat.le_of_lt_succ k0.isLt) hlast
        let k0' : Fin n := ⟨k0.val, hlt⟩
        have hneq_last : (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) ≠ k0 := by
          intro heq
          exact hlast (congrArg Fin.val heq).symm
        have hrec :
            finSum n (fun i =>
              (if (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = k0
               then (1 : R) else 0) * g ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) =
            finSum n (fun i =>
              (if i = k0' then (1 : R) else 0) * g ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩) := by
          congr
          funext i
          by_cases hi : i = k0'
          · have h1 : (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = k0 := by
              apply Fin.ext
              have hv : i.val = k0'.val := by rw [hi]
              exact hv
            grind
          · have h2 : ¬ ((⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = k0) := by
              intro h
              apply hi
              apply Fin.ext
              exact congrArg (fun x : Fin (n + 1) => x.val) h
            grind
        rw [hrec, finSum_delta_left n k0' (fun i => g ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)]
        simp [hneq_last]
        have hk_eq : (⟨k0'.val, Nat.lt_succ_of_lt k0'.isLt⟩ : Fin (n + 1)) = k0 := Fin.ext rfl
        rw [hk_eq]
        grind

/-- `nextFin` and `prevFin` are mutual inverses: `prevFin (nextFin j) = j`. -/
theorem prevFin_nextFin {m : Nat} (j : Fin (m + 1)) : prevFin (nextFin j) = j := by
  apply Fin.ext
  simp only [prevFin, nextFin]
  by_cases hj : j.val < m
  · have h1 : (j.val + 1) % (m + 1) = j.val + 1 := Nat.mod_eq_of_lt (Nat.succ_lt_succ hj)
    rw [h1]
    have h2 : j.val + 1 + m = (m + 1) + j.val := by omega
    rw [h2, Nat.add_mod_left, Nat.mod_eq_of_lt j.isLt]
  · have hjeq : j.val = m := by omega
    rw [hjeq, Nat.mod_self, Nat.zero_add, Nat.mod_eq_of_lt (Nat.lt_succ_self m)]

/-- Right Kronecker-delta extraction `g k * (if k = prevFin k' then 1 else 0)` via `nextFin`. -/
theorem cyclicShift_col_iff {m : Nat} (k j : Fin (m + 1)) :
    (j = prevFin k) ↔ (k = nextFin j) := by
  constructor
  · intro h
    subst h
    apply Fin.ext
    simp only [prevFin, nextFin]
    by_cases hk : k.val = 0
    · rw [hk, Nat.zero_add, Nat.mod_eq_of_lt (Nat.lt_succ_self m), Nat.mod_self]
    · have hpos : 0 < k.val := Nat.pos_of_ne_zero hk
      have h1 : k.val + m = (m + 1) + (k.val - 1) := by omega
      have hlt : k.val - 1 < m + 1 := by omega
      rw [h1, Nat.add_mod_left, Nat.mod_eq_of_lt hlt]
      have h2 : k.val - 1 + 1 = k.val := by omega
      rw [h2, Nat.mod_eq_of_lt k.isLt]
  · intro h
    subst h
    exact (prevFin_nextFin j).symm

/-- Left-multiplying `M` by `cyclicShift m` shifts the row index by `prevFin`. -/
theorem matMul_cyclicShift_left {m : Nat} {R : Type u} [CommRing R]
    (M : Mat (m + 1) R) (i j : Fin (m + 1)) :
    matMul (cyclicShift m) M i j = M (prevFin i) j := by
  unfold matMul cyclicShift
  exact finSum_delta_left (m + 1) (prevFin i) (fun k => M k j)

/-- Right-multiplying `M` by `cyclicShift m` shifts the column index by `nextFin`. -/
theorem matMul_cyclicShift_right {m : Nat} {R : Type u} [CommRing R]
    (M : Mat (m + 1) R) (i j : Fin (m + 1)) :
    matMul M (cyclicShift m) i j = M i (nextFin j) := by
  unfold matMul cyclicShift
  have hswap :
      (fun k : Fin (m + 1) => M i k * (if j = prevFin k then (1 : R) else 0)) =
      (fun k : Fin (m + 1) => (if k = nextFin j then (1 : R) else 0) * M i k) := by
    funext k
    by_cases hk : k = nextFin j
    · have hj : j = prevFin k := (cyclicShift_col_iff k j).mpr hk
      grind
    · have hnj : ¬ (j = prevFin k) := fun hj => hk ((cyclicShift_col_iff k j).mp hj)
      grind
  rw [hswap]
  exact finSum_delta_left (m + 1) (nextFin j) (fun k => M i k)

/-- Key shift-invariance of cyclic index difference:
    `cyclicDiff (prevFin i) j = cyclicDiff i (nextFin j)`. -/
theorem cyclicDiff_prev_eq_next {m : Nat} (i j : Fin (m + 1)) :
    cyclicDiff (prevFin i) j = cyclicDiff i (nextFin j) := by
  apply Fin.ext
  simp only [cyclicDiff, prevFin, nextFin]
  have hi := i.isLt
  have hj := j.isLt
  by_cases hi0 : i.val = 0
  · have hp : (i.val + m) % (m + 1) = m := by
      rw [hi0, Nat.zero_add, Nat.mod_eq_of_lt (Nat.lt_succ_self m)]
    rw [hp, hi0]
    by_cases hjm : j.val = m
    · rw [hjm, Nat.mod_self]
      have h1 : m + (m + 1) - m = m + 1 := by omega
      have h2 : 0 + (m + 1) - 0 = m + 1 := by omega
      rw [h1, h2]
    · have hjlt : j.val + 1 < m + 1 := by omega
      rw [Nat.mod_eq_of_lt hjlt]
      have h1 : j.val + (m + 1) - m = j.val + 1 := by omega
      have h2 : j.val + 1 + (m + 1) - 0 = (m + 1) + (j.val + 1) := by omega
      rw [h1, h2, Nat.add_mod_left]
  · have hip : (i.val + m) % (m + 1) = i.val - 1 := by
      have h1 : i.val + m = (m + 1) + (i.val - 1) := by omega
      have hlt : i.val - 1 < m + 1 := by omega
      rw [h1, Nat.add_mod_left, Nat.mod_eq_of_lt hlt]
    rw [hip]
    by_cases hjm : j.val = m
    · rw [hjm, Nat.mod_self]
      have h1 : m + (m + 1) - (i.val - 1) = (m + 1) + (m + 1 - i.val) := by omega
      have h2 : 0 + (m + 1) - i.val = m + 1 - i.val := by omega
      rw [h1, h2, Nat.add_mod_left]
    · have hjlt : j.val + 1 < m + 1 := by omega
      rw [Nat.mod_eq_of_lt hjlt]
      have hsame : j.val + (m + 1) - (i.val - 1) = j.val + 1 + (m + 1) - i.val := by omega
      rw [hsame]

/-- Every cyclic circulant matrix commutes with the cyclic shift `Z`: `Z * C = C * Z`. -/
theorem circulant_commutes_with_cyclicShift {m : Nat} {R : Type u} [CommRing R]
    (c : Fin (m + 1) → R) :
    matMul (cyclicShift m) (circulant c) = matMul (circulant c) (cyclicShift m) := by
  funext i j
  rw [matMul_cyclicShift_left, matMul_cyclicShift_right]
  simp only [circulant, cyclicDiff_prev_eq_next]

/-- Main Operator Theorem: Every cyclic circulant `(m + 1) x (m + 1)` matrix `C`
    over any commutative ring `R` has identically zero cyclic displacement
    `Z * C - C * Z = 0`. -/
theorem circulant_zero_displacement {m : Nat} {R : Type u} [CommRing R]
    (c : Fin (m + 1) → R) :
    matDisplacement (cyclicShift m) (circulant c) = matZero (m + 1) :=
  mat_commuting_has_zero_displacement (cyclicShift m) (circulant c)
    (circulant_commutes_with_cyclicShift c)

/-! ## 3. Exact `(7, 3, 1)` Paley Quadratic-Residue Difference Set `{1, 2, 4} mod 7` -/

/-- The `(7, 3, 1)` Paley quadratic-residue set `{1^2, 2^2, 3^2} mod 7 = {1, 4, 2}` sorted. -/
def paley7 : List (Fin 7) := [⟨1, by omega⟩, ⟨2, by omega⟩, ⟨4, by omega⟩]

/-- Nonzero squares `{s^2 mod 7 : s ∈ {1, 2, 3}}`. -/
def qr7Raw : List (Fin 7) :=
  [1, 2, 3].map (fun s => ⟨(s * s) % 7, Nat.mod_lt _ (by omega)⟩)

/-- `{1^2, 2^2, 3^2} mod 7` equals `[1, 4, 2]`, the exact permutation of `paley7 = [1, 2, 4]`. -/
theorem qr7_values :
    qr7Raw = [⟨1, by omega⟩, ⟨4, by omega⟩, ⟨2, by omega⟩] := rfl

/-- Ordered-pair difference `(a - b) mod 7` on `Fin 7`. -/
def mod7Sub (a b : Fin 7) : Fin 7 :=
  ⟨(a.val + 7 - b.val) % 7, Nat.mod_lt _ (by omega)⟩

/-- All ordered pairs `(a, b)` drawn from a finite subset `S`. -/
def orderedPairs {α : Type} (S : List α) : List (α × α) :=
  S.flatMap (fun a => S.map (fun b => (a, b)))

/-- Number of ordered pairs `(a, b) ∈ S × S` realizing difference `d (mod 7)`. -/
def diffMultiplicity7 (S : List (Fin 7)) (d : Fin 7) : Nat :=
  ((orderedPairs S).filter (fun p => decide (mod7Sub p.1 p.2 = d))).length

/-- `paley7` has size `k = 3`. -/
theorem paley7_size : paley7.length = 3 := rfl

/-- Explicit check across all `6` nonzero differences `1..6 mod 7`: every multiplicity is `1`. -/
theorem paley7_multiplicity_table :
    ([⟨1, by omega⟩, ⟨2, by omega⟩, ⟨3, by omega⟩,
      ⟨4, by omega⟩, ⟨5, by omega⟩, ⟨6, by omega⟩] : List (Fin 7)).map
      (diffMultiplicity7 paley7) = [1, 1, 1, 1, 1, 1] := rfl

/-- Universal `(7, 3, 1)` Paley Difference-Set Theorem:
    Every nonzero residue `d ∈ Fin 7` (`d ≠ 0`) is represented as `(a - b) mod 7`
    with `a, b ∈ {1, 2, 4}` with exact multiplicity `λ = 1`. -/
theorem paley7_is_7_3_1_difference_set :
    ∀ d : Fin 7, d.val ≠ 0 → diffMultiplicity7 paley7 d = 1 := by
  decide

/-- First-row indicator of `{1, 2, 4} mod 7` over `Int`, and its `7 x 7` cyclic incidence matrix. -/
def paley7Row (j : Fin 7) : Int :=
  if decide (j ∈ paley7) then 1 else 0

def paley7Incidence : Mat 7 Int :=
  circulant paley7Row

/-- The `7 x 7` cyclic incidence matrix of the `(7, 3, 1)` Paley difference set
    has identically zero cyclic displacement `Z * C - C * Z = 0`. -/
theorem paley7Incidence_zero_displacement :
    matDisplacement (cyclicShift 6) paley7Incidence = matZero 7 :=
  circulant_zero_displacement paley7Row

#print axioms commuting_has_zero_ringDisplacement
#print axioms mat_commuting_has_zero_displacement
#print axioms circulant_commutes_with_cyclicShift
#print axioms circulant_zero_displacement
#print axioms paley7_is_7_3_1_difference_set
#print axioms paley7Incidence_zero_displacement

end PaleyStride
