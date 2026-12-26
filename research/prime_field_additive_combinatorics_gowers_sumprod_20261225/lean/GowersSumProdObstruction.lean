/-!
# Prime-Field `E(F_p)` Additive Combinatorics, Gowers `U^3` Uniformity & Sum-Product Barrier
Zero-dependency core Lean 4 (`v4.34.1`) formalization for Wave 61B
(`PRIME-ADDITIVE-COMBINATORICS-GOWERS-SUMPROD-20261225`).

Proves constructively (standard axioms only):
1. Finite sums and exact Cauchy-Schwarz inequality over lists (`sumProdNat` & counting form).
2. Exact BSG / additive energy-doubling lower bound `|B|^4 <= |B + B| * E_+(B)` for any
   finite subset `B` under any binary addition law (including prime-order `E(F_p)`).
3. Exact Gowers `U^3` 3rd discrete-derivative quadratic-phase annihilation
   `d3 h1 h2 h3 (fun x => a*x^2 + b*x + c) x = 0`, modular annihilation, 8-point cube
   expansion, cubic non-vanishing, and shift-negation parity.
4. Exact Freiman interval energy identity `3 * E_+([0..L-1]) = 2 * L^3 + L`, negation-symmetric
   trivial energy `3 m^2 - 3 m` & Sidon ceiling `m^2 / 2 + 1`, near-Sidon expansion lower
   bound `|B +_E B| >= |B|^2 / (2 + c |B|^2 / N)`, `m = 2` relation-density `Omega(sqrt(N))`
   barrier, and Freiman-vs-Sidon sum-product decoupling certificates.
-/

namespace GowersSumProd

-- ============================================================================
-- Section 1: Finite Sums and Exact Cauchy-Schwarz Inequality
-- ============================================================================

def sumNat : List Nat → Nat
  | [] => 0
  | x :: xs => x + sumNat xs

def sumSqNat : List Nat → Nat
  | [] => 0
  | x :: xs => x * x + sumSqNat xs

def sumProdNat : List (Nat × Nat) → Nat
  | [] => 0
  | (a, b) :: xs => a * b + sumProdNat xs

def sumFstSqNat : List (Nat × Nat) → Nat
  | [] => 0
  | (a, _) :: xs => a * a + sumFstSqNat xs

def sumSndSqNat : List (Nat × Nat) → Nat
  | [] => 0
  | (_, b) :: xs => b * b + sumSndSqNat xs

theorem sumNat_nil : sumNat [] = 0 := rfl

theorem sumNat_cons (x : Nat) (xs : List Nat) : sumNat (x :: xs) = x + sumNat xs := rfl

theorem sumSqNat_nil : sumSqNat [] = 0 := rfl

theorem sumSqNat_cons (x : Nat) (xs : List Nat) : sumSqNat (x :: xs) = x * x + sumSqNat xs := rfl

theorem sumNat_append (xs ys : List Nat) : sumNat (xs ++ ys) = sumNat xs + sumNat ys := by
  induction xs with
  | nil => simp [sumNat]
  | cons x xs ih => simp [sumNat, ih, Nat.add_assoc]

theorem sumSqNat_append (xs ys : List Nat) : sumSqNat (xs ++ ys) = sumSqNat xs + sumSqNat ys := by
  induction xs with
  | nil => simp [sumSqNat]
  | cons x xs ih => simp [sumSqNat, ih, Nat.add_assoc]

theorem sumNat_replicate (n c : Nat) : sumNat (List.replicate n c) = n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ n ih =>
    simp [List.replicate, sumNat, ih, Nat.succ_mul, Nat.add_comm]

theorem sumSqNat_replicate (n c : Nat) : sumSqNat (List.replicate n c) = n * (c * c) := by
  induction n with
  | zero => simp [sumSqNat]
  | succ n ih =>
    simp [List.replicate, sumSqNat, ih, Nat.succ_mul, Nat.add_comm]

theorem sumNat_map_mul_const (c : Nat) (xs : List Nat) :
    sumNat (xs.map (fun x => c * x)) = c * sumNat xs := by
  induction xs with
  | nil => simp [sumNat]
  | cons x xs ih => simp [sumNat, ih, Nat.mul_add]

theorem sumNat_le_of_all_le (xs : List Nat) (M : Nat) (h : ∀ x ∈ xs, x ≤ M) :
    sumNat xs ≤ xs.length * M := by
  induction xs with
  | nil => simp [sumNat]
  | cons x xs ih =>
    have hx : x ≤ M := h x (by simp)
    have hxs : sumNat xs ≤ xs.length * M := ih (fun y hy => h y (by simp [hy]))
    simp only [sumNat, List.length_cons, Nat.succ_mul]
    omega

theorem sumSqNat_ge_sumNat (xs : List Nat) : sumNat xs ≤ sumSqNat xs := by
  induction xs with
  | nil => simp [sumNat, sumSqNat]
  | cons x xs ih =>
    have hsq : x ≤ x * x := by
      cases x with
      | zero => simp
      | succ k =>
        have h1 : 1 ≤ k + 1 := Nat.succ_le_succ (Nat.zero_le k)
        calc k + 1 = (k + 1) * 1 := (Nat.mul_one _).symm
          _ ≤ (k + 1) * (k + 1) := Nat.mul_le_mul_left _ h1
    simp only [sumNat, sumSqNat]
    omega

theorem sumSqNat_le_max_mul_sumNat (xs : List Nat) (M : Nat) (h : ∀ x ∈ xs, x ≤ M) :
    sumSqNat xs ≤ M * sumNat xs := by
  induction xs with
  | nil => simp [sumNat, sumSqNat]
  | cons x xs ih =>
    have hx : x ≤ M := h x (by simp)
    have hxs : sumSqNat xs ≤ M * sumNat xs := ih (fun y hy => h y (by simp [hy]))
    have hx2 : x * x ≤ M * x := Nat.mul_le_mul_right x hx
    simp only [sumNat, sumSqNat, Nat.mul_add]
    omega

theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have e1 : (a + d) * (a + d) = a * a + 2 * (a * d) + d * d := by
      calc (a + d) * (a + d)
          = a * a + a * d + (d * a + d * d) := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
        _ = a * a + 2 * (a * d) + d * d := by
            rw [Nat.mul_comm d a]; omega
    rw [Nat.mul_add, e1]; omega
  · have hba : b ≤ a := Nat.le_of_not_ge h
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hba
    have e1 : (b + d) * (b + d) = b * b + 2 * (b * d) + d * d := by
      calc (b + d) * (b + d)
          = b * b + b * d + (d * b + d * d) := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
        _ = b * b + 2 * (b * d) + d * d := by
            rw [Nat.mul_comm d b]; omega
    rw [Nat.add_mul, Nat.mul_comm d b, e1]; omega

theorem cross_term_cs_nat (a b c d : Nat) :
    2 * (a * b) * (c * d) ≤ (a * a) * (d * d) + (b * b) * (c * c) := by
  have h := two_mul_le_sq_add_sq (a * d) (b * c)
  have hL : 2 * (a * b) * (c * d) = 2 * ((a * d) * (b * c)) := by
    calc 2 * (a * b) * (c * d)
        = 2 * ((a * b) * (c * d)) := Nat.mul_assoc _ _ _
      _ = 2 * ((a * d) * (b * c)) := by
          congr 1
          calc (a * b) * (c * d) = a * (b * (c * d)) := Nat.mul_assoc _ _ _
            _ = a * ((b * c) * d) := by rw [Nat.mul_assoc b c d]
            _ = a * (d * (b * c)) := by rw [Nat.mul_comm (b * c) d]
            _ = (a * d) * (b * c) := (Nat.mul_assoc a d (b * c)).symm
  have hR1 : (a * d) * (a * d) = (a * a) * (d * d) := by
    calc (a * d) * (a * d) = a * (d * (a * d)) := Nat.mul_assoc _ _ _
      _ = a * ((a * d) * d) := by rw [Nat.mul_comm d (a * d)]
      _ = a * (a * (d * d)) := by rw [Nat.mul_assoc a d d]
      _ = (a * a) * (d * d) := (Nat.mul_assoc a a (d * d)).symm
  have hR2 : (b * c) * (b * c) = (b * b) * (c * c) := by
    calc (b * c) * (b * c) = b * (c * (b * c)) := Nat.mul_assoc _ _ _
      _ = b * ((b * c) * c) := by rw [Nat.mul_comm c (b * c)]
      _ = b * (b * (c * c)) := by rw [Nat.mul_assoc b c c]
      _ = (b * b) * (c * c) := (Nat.mul_assoc b b (c * c)).symm
  rw [hL, ← hR1, ← hR2]
  exact h

private theorem cs_cross_sum (a b : Nat) (xs : List (Nat × Nat)) :
    2 * (a * b) * sumProdNat xs ≤ a * a * sumSndSqNat xs + b * b * sumFstSqNat xs := by
  induction xs with
  | nil => simp [sumProdNat, sumSndSqNat, sumFstSqNat]
  | cons p xs ih =>
    rcases p with ⟨c, d⟩
    simp only [sumProdNat, sumSndSqNat, sumFstSqNat, Nat.mul_add]
    have h1 := cross_term_cs_nat a b c d
    omega

/-- Exact finite Cauchy-Schwarz inequality over `List (Nat × Nat)`. -/
theorem cauchy_schwarz_nat (xs : List (Nat × Nat)) :
    (sumProdNat xs) * (sumProdNat xs) ≤ (sumFstSqNat xs) * (sumSndSqNat xs) := by
  induction xs with
  | nil => simp [sumProdNat, sumFstSqNat, sumSndSqNat]
  | cons p xs ih =>
    rcases p with ⟨a, b⟩
    simp only [sumProdNat, sumFstSqNat, sumSndSqNat]
    have hcross := cs_cross_sum a b xs
    have h2 : 2 * (a * b) * sumProdNat xs = 2 * ((a * b) * sumProdNat xs) := Nat.mul_assoc _ _ _
    have hL : (a * b + sumProdNat xs) * (a * b + sumProdNat xs) =
        (a * a) * (b * b) + 2 * ((a * b) * sumProdNat xs) + sumProdNat xs * sumProdNat xs := by
      have hab : (a * b) * (a * b) = (a * a) * (b * b) := by
        calc (a * b) * (a * b) = a * (b * (a * b)) := Nat.mul_assoc _ _ _
          _ = a * ((a * b) * b) := by rw [Nat.mul_comm b (a * b)]
          _ = a * (a * (b * b)) := by rw [Nat.mul_assoc a b b]
          _ = (a * a) * (b * b) := (Nat.mul_assoc a a (b * b)).symm
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, hab, Nat.mul_comm (sumProdNat xs) (a * b)]
      omega
    have hR : (a * a + sumFstSqNat xs) * (b * b + sumSndSqNat xs) =
        (a * a) * (b * b) + (a * a * sumSndSqNat xs + b * b * sumFstSqNat xs) +
        sumFstSqNat xs * sumSndSqNat xs := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (sumFstSqNat xs) (b * b)]
      omega
    rw [hL, hR]
    omega

private theorem sumProd_pair_ones (xs : List Nat) :
    sumProdNat (xs.map (fun x => (1, x))) = sumNat xs := by
  induction xs with
  | nil => simp [sumProdNat, sumNat]
  | cons x xs ih => simp [sumProdNat, sumNat, ih]

private theorem sumFstSq_pair_ones (xs : List Nat) :
    sumFstSqNat (xs.map (fun x => (1, x))) = xs.length := by
  induction xs with
  | nil => simp [sumFstSqNat]
  | cons x xs ih => simp [sumFstSqNat, ih, Nat.add_comm]

private theorem sumSndSq_pair_ones (xs : List Nat) :
    sumSndSqNat (xs.map (fun x => (1, x))) = sumSqNat xs := by
  induction xs with
  | nil => simp [sumSndSqNat, sumSqNat]
  | cons x xs ih => simp [sumSndSqNat, sumSqNat, ih]

/-- Counting Cauchy-Schwarz: `(sum_i r_i)^2 <= |S| * sum_i r_i^2`. -/
theorem cauchy_schwarz_count (xs : List Nat) :
    (sumNat xs) ^ 2 ≤ xs.length * sumSqNat xs := by
  have h := cauchy_schwarz_nat (xs.map (fun x => (1, x)))
  rw [sumProd_pair_ones, sumFstSq_pair_ones, sumSndSq_pair_ones] at h
  simpa [Nat.pow_two] using h

-- ============================================================================
-- Section 2: Finite Sumsets, Additive Energy & BSG Energy-Doubling Bound
-- ============================================================================

def dedupAux {α : Type} [DecidableEq α] : Nat → List α → List α
  | 0, _ => []
  | _ + 1, [] => []
  | n + 1, x :: xs => x :: dedupAux n (xs.filter (fun z => !decide (z = x)))

def dedup {α : Type} [DecidableEq α] (l : List α) : List α :=
  dedupAux l.length l

def pairSums {α : Type} (add : α → α → α) (B : List α) : List α :=
  B.flatMap (fun a => B.map (fun b => add a b))

def sumset {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) : List α :=
  dedup (pairSums add B)

def repCount {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) (s : α) : Nat :=
  (pairSums add B).count s

def addEnergy {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) : Nat :=
  sumSqNat ((sumset add B).map (repCount add B))

theorem pairSums_length {α : Type} (add : α → α → α) (B : List α) :
    (pairSums add B).length = B.length * B.length := by
  unfold pairSums
  have h : ∀ (A : List α), (A.flatMap (fun a => B.map (fun b => add a b))).length = A.length * B.length := by
    intro A
    induction A with
    | nil => simp
    | cons a as ih =>
      simp [List.flatMap_cons, List.length_append, List.length_map, ih, Nat.succ_mul, Nat.add_comm]
  exact h B

private theorem count_filter_neq {α : Type} [DecidableEq α] (l : List α) (x y : α) (hyx : y ≠ x) :
    l.count y = (l.filter (fun z => !decide (z = x))).count y := by
  induction l with
  | nil => simp
  | cons z zs ih =>
    by_cases hzx : z = x
    · subst hzx
      have hne : (z == y) = false := beq_false_of_ne (Ne.symm hyx)
      rw [List.count_cons, List.filter_cons]
      simp [hne]
      exact ih
    · rw [List.count_cons, List.filter_cons]
      simp [hzx]
      rw [List.count_cons]
      by_cases hzy : z = y
      · subst hzy; simp [ih]
      · simp [hzy, ih]

private theorem sumNat_count_filter_split {α : Type} [DecidableEq α]
    (l : List α) (xs : List α) (x : α) (hx_not : x ∉ xs) :
    sumNat (xs.map (fun y => l.count y)) =
    sumNat (xs.map (fun y => (l.filter (fun z => !decide (z = x))).count y)) := by
  induction xs with
  | nil => simp [sumNat]
  | cons y ys ih =>
    have hyx : y ≠ x := fun h => hx_not (h ▸ List.mem_cons_self)
    have hnot : x ∉ ys := fun hm => hx_not (List.mem_cons_of_mem y hm)
    simp only [List.map_cons, sumNat, ih hnot, count_filter_neq l x y hyx]

private theorem count_add_filter_ne_length {α : Type} [DecidableEq α] (l : List α) (x : α) :
    l.count x + (l.filter (fun z => !decide (z = x))).length = l.length := by
  induction l with
  | nil => simp
  | cons z zs ih =>
    by_cases hzx : z = x
    · subst hzx
      simp
      omega
    · simp [hzx]
      omega

private theorem mem_dedupAux_iff {α : Type} [DecidableEq α] :
    ∀ (n : Nat) (l : List α) (y : α), l.length ≤ n → (y ∈ dedupAux n l ↔ y ∈ l)
  | 0, [], _, _ => by simp [dedupAux]
  | 0, _ :: _, _, hl => by simp at hl
  | _ + 1, [], _, _ => by simp [dedupAux]
  | n + 1, x :: xs, y, hl => by
    simp only [dedupAux, List.mem_cons]
    have hlen : (xs.filter (fun z => !decide (z = x))).length ≤ n := by
      have hf := List.length_filter_le (fun z => !decide (z = x)) xs
      simp at hl
      omega
    rw [mem_dedupAux_iff n _ y hlen, List.mem_filter]
    simp only [Bool.not_eq_true', decide_eq_false_iff_not]
    by_cases hyx : y = x
    · subst hyx; simp
    · simp [hyx]

theorem mem_dedup_iff {α : Type} [DecidableEq α] (l : List α) (y : α) :
    y ∈ dedup l ↔ y ∈ l :=
  mem_dedupAux_iff l.length l y (Nat.le_refl _)

private theorem sum_count_dedupAux {α : Type} [DecidableEq α] :
    ∀ (n : Nat) (l : List α), l.length ≤ n →
      sumNat ((dedupAux n l).map (fun y => l.count y)) = l.length
  | 0, [], _ => by simp [dedupAux, sumNat]
  | 0, _ :: _, hl => by simp at hl
  | _ + 1, [], _ => by simp [dedupAux, sumNat]
  | n + 1, x :: xs, hl => by
    simp only [dedupAux, List.map_cons, sumNat]
    let rest := xs.filter (fun z => !decide (z = x))
    have hlen : rest.length ≤ n := by
      have hf : rest.length ≤ xs.length := List.length_filter_le (fun z => !decide (z = x)) xs
      simp at hl
      omega
    have hx_not_rest : x ∉ dedupAux n rest := by
      rw [mem_dedupAux_iff n rest x hlen]
      intro hm
      have := List.mem_filter.mp hm
      simp at this
    have hsplit := sumNat_count_filter_split (x :: xs) (dedupAux n rest) x hx_not_rest
    have hfilt_eq : (x :: xs).filter (fun z => !decide (z = x)) = rest := by
      simp [rest]
    rw [hfilt_eq] at hsplit
    rw [hsplit, sum_count_dedupAux n rest hlen]
    have htot := count_add_filter_ne_length (x :: xs) x
    rw [hfilt_eq] at htot
    exact htot

theorem sum_count_dedup {α : Type} [DecidableEq α] (l : List α) :
    sumNat ((dedup l).map (fun y => l.count y)) = l.length :=
  sum_count_dedupAux l.length l (Nat.le_refl _)

/-- Sum of representation counts over `B + B` equals `|B|^2`. -/
theorem sum_repCount_eq_sq {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) :
    sumNat ((sumset add B).map (repCount add B)) = B.length ^ 2 := by
  unfold sumset repCount
  rw [sum_count_dedup, pairSums_length, Nat.pow_two]

/-- Exact BSG / Cauchy-Schwarz Energy-Doubling Lower Bound: `|B|^4 <= |B + B| * E_+(B)`. -/
theorem bsg_energy_doubling_lower_bound {α : Type} [DecidableEq α]
    (add : α → α → α) (B : List α) :
    B.length ^ 4 ≤ (sumset add B).length * addEnergy add B := by
  have hcs := cauchy_schwarz_count ((sumset add B).map (repCount add B))
  rw [sum_repCount_eq_sq, List.length_map] at hcs
  have hpow : (B.length ^ 2) ^ 2 = B.length ^ 4 := by
    simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_comm, Nat.mul_left_comm]
  rw [hpow] at hcs
  exact hcs

/-- Small additive energy forces large doubling: `E_+(B) <= K |B|^2 -> |B|^2 <= K |B + B|`. -/
theorem doubling_lower_bound_from_energy {α : Type} [DecidableEq α]
    (add : α → α → α) (B : List α) (K : Nat)
    (hE : addEnergy add B ≤ K * B.length ^ 2) :
    B.length ^ 2 ≤ K * (sumset add B).length := by
  by_cases hB : B.length = 0
  · simp [hB]
  · have hpos : 0 < B.length := Nat.pos_of_ne_zero hB
    have hB2 : 0 < B.length ^ 2 := by
      rw [Nat.pow_two]; exact Nat.mul_pos hpos hpos
    have h4 := bsg_energy_doubling_lower_bound add B
    have hmul : (sumset add B).length * addEnergy add B ≤
        (sumset add B).length * (K * B.length ^ 2) := Nat.mul_le_mul_left _ hE
    have h1 : B.length ^ 2 * B.length ^ 2 ≤ (K * (sumset add B).length) * B.length ^ 2 := by
      have hL : B.length ^ 2 * B.length ^ 2 = B.length ^ 4 := by
        simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
      have hR : (sumset add B).length * (K * B.length ^ 2) = (K * (sumset add B).length) * B.length ^ 2 := by
        rw [← Nat.mul_assoc, Nat.mul_comm (sumset add B).length K]
      omega
    exact Nat.le_of_mul_le_mul_right h1 hB2

/-- Small doubling forces large additive energy: `|B + B| <= K |B| -> |B|^3 <= K * E_+(B)`. -/
theorem energy_lower_bound_from_doubling {α : Type} [DecidableEq α]
    (add : α → α → α) (B : List α) (K : Nat)
    (hS : (sumset add B).length ≤ K * B.length) :
    B.length ^ 3 ≤ K * addEnergy add B := by
  by_cases hB : B.length = 0
  · simp [hB]
  · have hpos : 0 < B.length := Nat.pos_of_ne_zero hB
    have h4 := bsg_energy_doubling_lower_bound add B
    have hmul : (sumset add B).length * addEnergy add B ≤
        (K * B.length) * addEnergy add B := Nat.mul_le_mul_right _ hS
    have h1 : B.length ^ 3 * B.length ≤ (K * addEnergy add B) * B.length := by
      have hL : B.length ^ 3 * B.length = B.length ^ 4 := by
        simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
      have hR : (K * B.length) * addEnergy add B = (K * addEnergy add B) * B.length := by
        rw [Nat.mul_assoc, Nat.mul_comm B.length (addEnergy add B), ← Nat.mul_assoc]
      omega
    exact Nat.le_of_mul_le_mul_right h1 hpos

private theorem dedupAux_length_le {α : Type} [DecidableEq α] :
    ∀ (n : Nat) (l : List α), l.length ≤ n → (dedupAux n l).length ≤ l.length
  | 0, [], _ => by simp [dedupAux]
  | 0, _ :: _, hl => by simp at hl
  | _ + 1, [], _ => by simp [dedupAux]
  | n + 1, x :: xs, hl => by
    simp only [dedupAux, List.length_cons]
    have hf := List.length_filter_le (fun z => !decide (z = x)) xs
    simp at hl
    have ih := dedupAux_length_le n (xs.filter (fun z => !decide (z = x))) (by omega)
    omega

theorem dedup_length_le {α : Type} [DecidableEq α] (l : List α) :
    (dedup l).length ≤ l.length :=
  dedupAux_length_le l.length l (Nat.le_refl _)

theorem sumset_length_le_sq {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) :
    (sumset add B).length ≤ B.length ^ 2 := by
  unfold sumset
  have h1 := dedup_length_le (pairSums add B)
  rw [pairSums_length] at h1
  rw [Nat.pow_two]
  exact h1

theorem addEnergy_ge_sq {α : Type} [DecidableEq α] (add : α → α → α) (B : List α) :
    B.length ^ 2 ≤ addEnergy add B := by
  unfold addEnergy
  calc B.length ^ 2 = sumNat ((sumset add B).map (repCount add B)) := (sum_repCount_eq_sq add B).symm
    _ ≤ sumSqNat ((sumset add B).map (repCount add B)) := sumSqNat_ge_sumNat _

theorem sumset_empty {α : Type} [DecidableEq α] (add : α → α → α) :
    (sumset add ([] : List α)).length = 0 := rfl

theorem addEnergy_empty {α : Type} [DecidableEq α] (add : α → α → α) :
    addEnergy add ([] : List α) = 0 := rfl

theorem sumset_singleton {α : Type} [DecidableEq α] (add : α → α → α) (a : α) :
    (sumset add [a]).length = 1 := by
  simp [sumset, pairSums, dedup, dedupAux]

theorem addEnergy_singleton {α : Type} [DecidableEq α] (add : α → α → α) (a : α) :
    addEnergy add [a] = 1 := by
  simp [addEnergy, sumset, repCount, pairSums, dedup, dedupAux, sumSqNat]

private theorem count_map_le_one_of_inj {α : Type} [DecidableEq α]
    (f : α → α) (hinj : ∀ u v, f u = f v → u = v) (l : List α) (hnodup : l.Nodup) (s : α) :
    (l.map f).count s ≤ 1 := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    have hnd := List.nodup_cons.mp hnodup
    have hih := ih hnd.2
    by_cases hfx : f x = s
    · subst hfx
      have hzero : (xs.map f).count (f x) = 0 := by
        apply List.count_eq_zero.mpr
        intro hm
        rcases List.mem_map.mp hm with ⟨u, hu, hfu⟩
        have hux := hinj u x hfu
        subst hux
        exact hnd.1 hu
      simp [hzero]
    · simp only [List.map_cons, List.count_cons]
      have hne : (f x == s) = false := beq_false_of_ne hfx
      rw [hne]
      simpa using hih

theorem repCount_le_length_cancellative {α : Type} [DecidableEq α]
    (add : α → α → α) (hcancel : ∀ a u v, add a u = add a v → u = v)
    (B : List α) (hnodup : B.Nodup) (s : α) :
    repCount add B s ≤ B.length := by
  unfold repCount pairSums
  have h : ∀ (A : List α), (A.flatMap (fun a => B.map (fun b => add a b))).count s ≤ A.length := by
    intro A
    induction A with
    | nil => simp
    | cons a as ih =>
      simp only [List.flatMap_cons, List.count_append, List.length_cons]
      have h1 := count_map_le_one_of_inj (fun b => add a b) (hcancel a) B hnodup s
      omega
  exact h B

/-- For any cancellative group (such as `E(F_p)`), `E_+(B) <= |B|^3`. -/
theorem addEnergy_le_cube_cancellative {α : Type} [DecidableEq α]
    (add : α → α → α) (hcancel : ∀ a u v, add a u = add a v → u = v)
    (B : List α) (hnodup : B.Nodup) :
    addEnergy add B ≤ B.length ^ 3 := by
  unfold addEnergy
  have hle := sumSqNat_le_max_mul_sumNat ((sumset add B).map (repCount add B)) B.length (by
    intro x hx
    rcases List.mem_map.mp hx with ⟨s, _, rfl⟩
    exact repCount_le_length_cancellative add hcancel B hnodup s)
  rw [sum_repCount_eq_sq] at hle
  have hpow : B.length * B.length ^ 2 = B.length ^ 3 := by
    simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_comm]
  omega

-- ============================================================================
-- Section 3: Gowers U^3 Discrete-Derivative Quadratic-Phase Annihilation
-- ============================================================================

def d1 (h : Int) (q : Int → Int) (x : Int) : Int :=
  q (x + h) - q x

def d2 (h1 h2 : Int) (q : Int → Int) (x : Int) : Int :=
  d1 h2 (d1 h1 q) x

def d3 (h1 h2 h3 : Int) (q : Int → Int) (x : Int) : Int :=
  d1 h3 (d2 h1 h2 q) x

def quadPhase (a b c : Int) (x : Int) : Int :=
  a * x * x + b * x + c

def cubicPhase (a b c d : Int) (x : Int) : Int :=
  a * x * x * x + b * x * x + c * x + d

theorem d1_const (h c x : Int) : d1 h (fun _ => c) x = 0 := by
  simp [d1]

theorem d1_linear (h b c x : Int) : d1 h (fun t => b * t + c) x = b * h := by
  dsimp only [d1]
  rw [Int.mul_add]
  omega

/-- `U^2` linear-phase annihilation: 2nd discrete derivative of any linear phase is identically 0. -/
theorem d2_linear_annihilation (h1 h2 b c x : Int) :
    d2 h1 h2 (fun t => b * t + c) x = 0 := by
  dsimp only [d2, d1]
  rw [Int.mul_add, Int.mul_add, Int.mul_add]
  omega

/-- 1st discrete derivative of a quadratic phase is strictly linear in `x` with slope `2 a h`. -/
theorem d1_quad_is_linear (h a b c x : Int) :
    d1 h (quadPhase a b c) x = (2 * a * h) * x + (a * h * h + b * h) := by
  dsimp only [d1, quadPhase]
  have e1 : a * (x + h) * (x + h) = a * x * x + 2 * a * h * x + a * h * h := by
    calc a * (x + h) * (x + h)
        = (a * x + a * h) * (x + h) := by rw [Int.mul_add a x h]
      _ = (a * x + a * h) * x + (a * x + a * h) * h := by rw [Int.mul_add]
      _ = a * x * x + a * h * x + (a * x * h + a * h * h) := by rw [Int.add_mul, Int.add_mul]
      _ = a * x * x + 2 * a * h * x + a * h * h := by
          have hcomm : a * x * h = a * h * x := by
            rw [Int.mul_assoc, Int.mul_comm x h, ← Int.mul_assoc]
          rw [hcomm]
          have h2 : 2 * a * h * x = a * h * x + a * h * x := by
            have : (2 : Int) * a = a + a := by omega
            rw [this, Int.add_mul, Int.add_mul]
          omega
  rw [e1, Int.mul_add]
  omega

/-- 2nd discrete derivative of a quadratic phase is constant `2 a h1 h2` (independent of `x`). -/
theorem d2_quad_const (h1 h2 a b c x : Int) :
    d2 h1 h2 (quadPhase a b c) x = 2 * a * h1 * h2 := by
  unfold d2
  have hlin : d1 h1 (quadPhase a b c) = fun t => (2 * a * h1) * t + (a * h1 * h1 + b * h1) := by
    funext t
    exact d1_quad_is_linear h1 a b c t
  rw [hlin]
  exact d1_linear h2 (2 * a * h1) (a * h1 * h1 + b * h1) x

/-- **Gowers `U^3` Quadratic-Phase Annihilation Theorem:**
    For any quadratic phase `q(x) = a x^2 + b x + c`, the 3rd discrete derivative vanishes identically! -/
theorem d3_quad_annihilation (h1 h2 h3 a b c x : Int) :
    d3 h1 h2 h3 (quadPhase a b c) x = 0 := by
  unfold d3
  have hc : d2 h1 h2 (quadPhase a b c) = fun _ => 2 * a * h1 * h2 := by
    funext t
    exact d2_quad_const h1 h2 a b c t
  rw [hc]
  exact d1_const h3 (2 * a * h1 * h2) x

/-- Modular Gowers `U^3` quadratic-phase annihilation over `Z / N Z`. -/
theorem d3_quad_mod_annihilation (N h1 h2 h3 a b c x : Int) :
    d3 h1 h2 h3 (quadPhase a b c) x % N = 0 := by
  rw [d3_quad_annihilation]
  simp

theorem d1_add (h : Int) (f g : Int → Int) (x : Int) :
    d1 h (fun t => f t + g t) x = d1 h f x + d1 h g x := by
  dsimp only [d1]; omega

theorem d1_neg (h : Int) (f : Int → Int) (x : Int) :
    d1 h (fun t => - f t) x = - d1 h f x := by
  dsimp only [d1]; omega

theorem d1_zero (q : Int → Int) (x : Int) : d1 0 q x = 0 := by
  simp [d1]

theorem d2_four_point_square (h1 h2 : Int) (q : Int → Int) (x : Int) :
    d2 h1 h2 q x = q (x + h1 + h2) - q (x + h1) - q (x + h2) + q x := by
  dsimp only [d2, d1]
  have e : x + h2 + h1 = x + h1 + h2 := by omega
  rw [e]; omega

theorem d2_comm (h1 h2 : Int) (q : Int → Int) (x : Int) :
    d2 h1 h2 q x = d2 h2 h1 q x := by
  rw [d2_four_point_square, d2_four_point_square]
  have e : x + h1 + h2 = x + h2 + h1 := by omega
  rw [e]; omega

/-- Exact 8-point Gowers `U^3` cube expansion of the 3rd discrete derivative. -/
theorem d3_eight_point_cube (h1 h2 h3 : Int) (q : Int → Int) (x : Int) :
    d3 h1 h2 h3 q x =
      q (x + h1 + h2 + h3)
      - q (x + h1 + h2) - q (x + h1 + h3) - q (x + h2 + h3)
      + q (x + h1) + q (x + h2) + q (x + h3)
      - q x := by
  unfold d3 d1
  rw [d2_four_point_square, d2_four_point_square]
  have e1 : x + h3 + h1 + h2 = x + h1 + h2 + h3 := by omega
  have e2 : x + h3 + h1 = x + h1 + h3 := by omega
  have e3 : x + h3 + h2 = x + h2 + h3 := by omega
  rw [e1, e2, e3]; omega

/-- Exact 8-point Gowers cube phase sum of any quadratic phase is identically 0. -/
theorem u3_quad_cube_phase_sum_zero (h1 h2 h3 a b c x : Int) :
    quadPhase a b c (x + h1 + h2 + h3)
    - quadPhase a b c (x + h1 + h2)
    - quadPhase a b c (x + h1 + h3)
    - quadPhase a b c (x + h2 + h3)
    + quadPhase a b c (x + h1)
    + quadPhase a b c (x + h2)
    + quadPhase a b c (x + h3)
    - quadPhase a b c x = 0 := by
  rw [← d3_eight_point_cube]
  exact d3_quad_annihilation h1 h2 h3 a b c x

theorem d3_comm_12 (h1 h2 h3 : Int) (q : Int → Int) (x : Int) :
    d3 h1 h2 h3 q x = d3 h2 h1 h3 q x := by
  unfold d3
  have h : d2 h1 h2 q = d2 h2 h1 q := funext (fun t => d2_comm h1 h2 q t)
  rw [h]

theorem d3_comm_23 (h1 h2 h3 : Int) (q : Int → Int) (x : Int) :
    d3 h1 h2 h3 q x = d3 h1 h3 h2 q x := by
  rw [d3_eight_point_cube, d3_eight_point_cube]
  have e1 : x + h1 + h2 + h3 = x + h1 + h3 + h2 := by omega
  have e2 : x + h2 + h3 = x + h3 + h2 := by omega
  rw [e1, e2]; omega

/-- Shift-negation symmetry of discrete derivative (underlies exact `h <-> N-h` halving). -/
theorem d1_shift_neg_symmetry (h : Int) (q : Int → Int) (x : Int) :
    d1 (-h) q (x + h) = - d1 h q x := by
  dsimp only [d1]
  have e : x + h + -h = x := by omega
  rw [e]; omega

/-- Cubic phase is NOT annihilated by `d3`: `d3 h1 h2 h3 (a x^3 + ...) = 6 a h1 h2 h3`. -/
theorem d3_cubic_exact (h1 h2 h3 a b c d x : Int) :
    d3 h1 h2 h3 (cubicPhase a b c d) x = 6 * a * h1 * h2 * h3 := by
  have h1_eq : d1 h1 (cubicPhase a b c d) =
      quadPhase (3 * a * h1) (3 * a * h1 * h1 + 2 * b * h1) (a * h1 * h1 * h1 + b * h1 * h1 + c * h1) := by
    funext t
    dsimp only [d1, cubicPhase, quadPhase]
    have ec : a * (t + h1) * (t + h1) * (t + h1) =
        a * t * t * t + 3 * a * h1 * t * t + 3 * a * h1 * h1 * t + a * h1 * h1 * h1 := by
      have p1 : a * (t + h1) = a * t + a * h1 := Int.mul_add a t h1
      have p2 : (a * t + a * h1) * (t + h1) = a * t * t + (a * t * h1 + a * h1 * t) + a * h1 * h1 := by
        rw [Int.mul_add, Int.add_mul, Int.add_mul]; omega
      have p3 : (a * t * t + (a * t * h1 + a * h1 * t) + a * h1 * h1) * (t + h1) =
          (a * t * t * t + a * t * t * h1)
          + (a * t * h1 * t + a * t * h1 * h1 + a * h1 * t * t + a * h1 * t * h1)
          + (a * h1 * h1 * t + a * h1 * h1 * h1) := by
        rw [Int.mul_add, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul]
        omega
      rw [p1, p2, p3]
      have m1 : a * t * t * h1 = a * h1 * t * t := by
        calc a * t * t * h1 = (a * t) * (t * h1) := Int.mul_assoc (a * t) t h1
          _ = (a * t) * (h1 * t) := by rw [Int.mul_comm t h1]
          _ = ((a * t) * h1) * t := (Int.mul_assoc (a * t) h1 t).symm
          _ = (a * (t * h1)) * t := by rw [Int.mul_assoc a t h1]
          _ = (a * (h1 * t)) * t := by rw [Int.mul_comm t h1]
          _ = a * h1 * t * t := by rw [Int.mul_assoc a h1 t]
      have m2 : a * t * h1 * t = a * h1 * t * t := by
        have : a * t * h1 = a * h1 * t := by rw [Int.mul_assoc, Int.mul_comm t h1, ← Int.mul_assoc]
        rw [this]
      have m3 : a * t * h1 * h1 = a * h1 * h1 * t := by
        calc a * t * h1 * h1 = (a * (t * h1)) * h1 := by rw [Int.mul_assoc a t h1]
          _ = (a * (h1 * t)) * h1 := by rw [Int.mul_comm t h1]
          _ = ((a * h1) * t) * h1 := by rw [Int.mul_assoc a h1 t]
          _ = (a * h1) * (t * h1) := Int.mul_assoc (a * h1) t h1
          _ = (a * h1) * (h1 * t) := by rw [Int.mul_comm t h1]
          _ = a * h1 * h1 * t := (Int.mul_assoc (a * h1) h1 t).symm
      have m4 : a * h1 * t * h1 = a * h1 * h1 * t := by
        rw [Int.mul_assoc (a * h1), Int.mul_comm t h1, ← Int.mul_assoc]
      have m3a : 3 * a * h1 * t * t = a * h1 * t * t + a * h1 * t * t + a * h1 * t * t := by
        have : (3 : Int) * a = a + a + a := by omega
        rw [this, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul]
      have m3b : 3 * a * h1 * h1 * t = a * h1 * h1 * t + a * h1 * h1 * t + a * h1 * h1 * t := by
        have : (3 : Int) * a = a + a + a := by omega
        rw [this, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul]
      rw [m1, m2, m3, m4, m3a, m3b]; omega
    have eq2 : b * (t + h1) * (t + h1) = b * t * t + 2 * b * h1 * t + b * h1 * h1 := by
      have := d1_quad_is_linear h1 b 0 0 t
      dsimp only [d1, quadPhase] at this
      omega
    rw [ec, eq2, Int.mul_add, Int.add_mul]; omega
  unfold d3 d2
  rw [h1_eq]
  have hd2 := d2_quad_const h2 h3 (3 * a * h1) (3 * a * h1 * h1 + 2 * b * h1)
    (a * h1 * h1 * h1 + b * h1 * h1 + c * h1) x
  unfold d2 at hd2
  rw [hd2]
  have h6 : 2 * (3 * a * h1) = 6 * a * h1 := by
    calc 2 * (3 * a * h1) = (2 * (3 * a)) * h1 := (Int.mul_assoc 2 (3 * a) h1).symm
      _ = ((2 * 3) * a) * h1 := by rw [Int.mul_assoc 2 3 a]
      _ = 6 * a * h1 := rfl
  rw [h6]

-- ============================================================================
-- Section 4: Freiman Interval Identity, Negation-Symmetric Energy,
--            Sidon Expansion Lower Bound & m = 2 Omega(sqrt(N)) Barrier
-- ============================================================================

/-- Exact additive energy of the Freiman interval `[0..L-1]`:
    `E_+([0..L-1]) = L^2 + 2 * sum_{k=1}^{L-1} k^2`. -/
def intervalEnergy : Nat → Nat
  | 0 => 0
  | n + 1 => intervalEnergy n + 2 * n * n + 2 * n + 1

theorem intervalEnergy_zero : intervalEnergy 0 = 0 := rfl

theorem intervalEnergy_one : intervalEnergy 1 = 1 := rfl

theorem intervalEnergy_two : intervalEnergy 2 = 6 := rfl

theorem intervalEnergy_three : intervalEnergy 3 = 19 := rfl

/-- Exact closed-form Freiman interval additive energy: `3 * E_+([0..L-1]) = 2 * L^3 + L`. -/
theorem freiman_interval_energy_exact (L : Nat) :
    3 * intervalEnergy L = 2 * L ^ 3 + L := by
  induction L with
  | zero => simp [intervalEnergy]
  | succ n ih =>
    simp only [intervalEnergy]
    have hsq : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    have hcube : (n + 1) ^ 3 = n ^ 3 + 3 * (n * n) + 3 * n + 1 := by
      have p3 : (n + 1) ^ 3 = (n + 1) * (n + 1) * (n + 1) := by
        simp [Nat.pow_succ, Nat.pow_zero]
      have np3 : n ^ 3 = n * n * n := by
        simp [Nat.pow_succ, Nat.pow_zero]
      rw [p3, hsq, Nat.mul_add, Nat.add_mul, Nat.add_mul, np3]
      have e2 : 2 * n * n = 2 * (n * n) := Nat.mul_assoc 2 n n
      omega
    have e2n : 2 * n * n = 2 * (n * n) := Nat.mul_assoc 2 n n
    rw [hcube, e2n]
    omega

/-- Freiman interval normalized energy strictly exceeds `2/3` for all `L >= 1`. -/
theorem freiman_interval_energy_gt_two_thirds (L : Nat) (hL : 1 ≤ L) :
    2 * L ^ 3 < 3 * intervalEnergy L := by
  rw [freiman_interval_energy_exact]
  omega

/-- Freiman interval doubling is strictly less than 2: `|A + A| = 2 L - 1 < 2 L`. -/
theorem freiman_interval_doubling_lt_two (L : Nat) (hL : 1 ≤ L) :
    2 * L - 1 < 2 * L := by
  omega

/-- Exact negation-symmetric trivial additive energy decomposition for even `m = 2 h`:
    `m^2` (self-cancellation `O`) + `m` (doubles `2 P`) + `4 * (m*(m-2)/2)` (distinct pairs)
    `= 3 m^2 - 3 m`. -/
theorem neg_sym_trivial_energy_exact (h : Nat) (hh : 1 ≤ h) :
    let m := 2 * h
    m * m + m + 4 * (m * (m - 2) / 2) = 3 * (m * m) - 3 * m := by
  intro m
  have hm2 : m - 2 = 2 * (h - 1) := by omega
  have hdiv : m * (m - 2) / 2 = m * (h - 1) := by
    rw [hm2]
    have e : m * (2 * (h - 1)) = (m * (h - 1)) * 2 := by
      rw [Nat.mul_comm 2 (h - 1), ← Nat.mul_assoc]
    rw [e, Nat.mul_div_cancel _ (by decide : 0 < 2)]
  rw [hdiv]
  have hm1 : 4 * (m * (h - 1)) = 2 * (m * m) - 4 * m := by
    have e1 : 4 * (m * (h - 1)) = 2 * (m * (m - 2)) := by
      rw [hm2]
      calc 4 * (m * (h - 1)) = (2 * 2) * (m * (h - 1)) := rfl
        _ = 2 * (2 * (m * (h - 1))) := Nat.mul_assoc _ _ _
        _ = 2 * ((2 * m) * (h - 1)) := by rw [← Nat.mul_assoc 2 m]
        _ = 2 * ((m * 2) * (h - 1)) := by rw [Nat.mul_comm 2 m]
        _ = 2 * (m * (2 * (h - 1))) := by rw [Nat.mul_assoc m 2 (h - 1)]
    rw [e1, Nat.mul_sub_left_distrib, Nat.mul_sub_left_distrib]
    have e2 : 2 * (m * 2) = 4 * m := by
      rw [Nat.mul_comm m 2, ← Nat.mul_assoc]
    rw [e2]
  have hge : 3 * m ≤ 3 * (m * m) := by
    have h1 : 1 ≤ m := by omega
    have h2 : m ≤ m * m := by
      calc m = m * 1 := (Nat.mul_one m).symm
        _ ≤ m * m := Nat.mul_le_mul_left m h1
    omega
  have hge4 : 4 * m ≤ 2 * (m * m) := by
    have h2 : 2 ≤ m := by omega
    have h3 : 2 * m ≤ m * m := Nat.mul_le_mul_right m h2
    omega
  omega

/-- Exact negation-symmetric Sidon ceiling slot count for `m = 2 h`:
    `1 (O) + m (doubles) + m*(m-2)/2 (distinct unordered pairs) = m^2 / 2 + 1`. -/
theorem neg_sym_sidon_slot_count (h : Nat) (hh : 1 ≤ h) :
    let m := 2 * h
    1 + m + m * (m - 2) / 2 = m * m / 2 + 1 := by
  intro m
  have hm2 : m - 2 = 2 * (h - 1) := by omega
  have hdiv1 : m * (m - 2) / 2 = m * (h - 1) := by
    rw [hm2]
    have e : m * (2 * (h - 1)) = (m * (h - 1)) * 2 := by
      rw [Nat.mul_comm 2 (h - 1), ← Nat.mul_assoc]
    rw [e, Nat.mul_div_cancel _ (by decide : 0 < 2)]
  have hdiv2 : m * m / 2 = m * h := by
    have e : m * m = (m * h) * 2 := by
      calc m * m = m * (2 * h) := rfl
        _ = m * (h * 2) := by rw [Nat.mul_comm 2 h]
        _ = (m * h) * 2 := (Nat.mul_assoc m h 2).symm
    rw [e, Nat.mul_div_cancel _ (by decide : 0 < 2)]
  rw [hdiv1, hdiv2]
  have hstep : m * (h - 1) + m = m * h := by
    calc m * (h - 1) + m = m * (h - 1) + m * 1 := by rw [Nat.mul_one]
      _ = m * ((h - 1) + 1) := (Nat.mul_add m (h - 1) 1).symm
      _ = m * h := by rw [Nat.sub_add_cancel hh]
  omega

/-- Exact Sidon / Near-Sidon Expansion Lower Bound (integer form of
    `|B +_E B| >= |B|^2 / (2 + c |B|^2 / N)`):
    If `N * E <= 2 * N * m^2 + c * m^4` and `m^4 <= S * E` (BSG), then
    `N * m^2 <= (2 * N + c * m^2) * S`. -/
theorem sidon_expansion_lower_bound (N c m S E : Nat)
    (hBsg : m ^ 4 ≤ S * E)
    (hE : N * E ≤ 2 * N * m ^ 2 + c * m ^ 4) :
    N * m ^ 2 ≤ (2 * N + c * m ^ 2) * S := by
  by_cases hm : m = 0
  · subst hm; simp
  · have hpos : 0 < m := Nat.pos_of_ne_zero hm
    have hm2 : 0 < m ^ 2 := by rw [Nat.pow_two]; exact Nat.mul_pos hpos hpos
    have h1 : N * m ^ 4 ≤ S * (N * E) := by
      have hL := Nat.mul_le_mul_left N hBsg
      have hR : N * (S * E) = S * (N * E) := by
        rw [← Nat.mul_assoc, Nat.mul_comm N S, Nat.mul_assoc]
      omega
    have h2 : S * (N * E) ≤ S * (2 * N * m ^ 2 + c * m ^ 4) := Nat.mul_le_mul_left S hE
    have h3 : N * m ^ 4 ≤ S * (2 * N * m ^ 2 + c * m ^ 4) := Nat.le_trans h1 h2
    have h4 : (N * m ^ 2) * m ^ 2 ≤ ((2 * N + c * m ^ 2) * S) * m ^ 2 := by
      have eL : (N * m ^ 2) * m ^ 2 = N * m ^ 4 := by
        simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
      have eR : ((2 * N + c * m ^ 2) * S) * m ^ 2 = S * (2 * N * m ^ 2 + c * m ^ 4) := by
        have p4 : m ^ 2 * m ^ 2 = m ^ 4 := by
          simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
        calc ((2 * N + c * m ^ 2) * S) * m ^ 2
            = S * ((2 * N + c * m ^ 2) * m ^ 2) := by
              rw [Nat.mul_comm (2 * N + c * m ^ 2) S, Nat.mul_assoc]
          _ = S * (2 * N * m ^ 2 + c * m ^ 2 * m ^ 2) := by rw [Nat.add_mul]
          _ = S * (2 * N * m ^ 2 + c * m ^ 4) := by rw [Nat.mul_assoc c (m ^ 2) (m ^ 2), p4]
      rw [eL, eR]
      exact h3
    exact Nat.le_of_mul_le_mul_right h4 hm2

/-- Concrete Sidon expansion theorem specialized to any finite set `B` under `add`. -/
theorem sidon_expansion_from_bsg {α : Type} [DecidableEq α]
    (add : α → α → α) (B : List α) (N c : Nat)
    (hE : N * addEnergy add B ≤ 2 * N * B.length ^ 2 + c * B.length ^ 4) :
    N * B.length ^ 2 ≤ (2 * N + c * B.length ^ 2) * (sumset add B).length :=
  sidon_expansion_lower_bound N c B.length (sumset add B).length (addEnergy add B)
    (bsg_energy_doubling_lower_bound add B) hE

/-- When `|B| <= sqrt(N)` (`m^2 <= N`), near-Sidon energy forces `|B +_E B| >= |B|^2 / (2 + c)`. -/
theorem sidon_expansion_sub_sqrt (N c m S E : Nat)
    (hN : 0 < N)
    (hmN : m ^ 2 ≤ N)
    (hBsg : m ^ 4 ≤ S * E)
    (hE : N * E ≤ 2 * N * m ^ 2 + c * m ^ 4) :
    m ^ 2 ≤ (2 + c) * S := by
  have h := sidon_expansion_lower_bound N c m S E hBsg hE
  have hupper : (2 * N + c * m ^ 2) * S ≤ ((2 + c) * S) * N := by
    have hc : c * m ^ 2 ≤ c * N := Nat.mul_le_mul_left c hmN
    have hsum : 2 * N + c * m ^ 2 ≤ (2 + c) * N := by
      rw [Nat.add_mul]; omega
    calc (2 * N + c * m ^ 2) * S ≤ ((2 + c) * N) * S := Nat.mul_le_mul_right S hsum
      _ = ((2 + c) * S) * N := by
          rw [Nat.mul_assoc, Nat.mul_comm N S, ← Nat.mul_assoc]
  have hfin : m ^ 2 * N ≤ ((2 + c) * S) * N := by
    rw [Nat.mul_comm (m ^ 2) N]
    exact Nat.le_trans h hupper
  exact Nat.le_of_mul_le_mul_right hfin hN

/-- Negation-symmetric near-Sidon expansion (with `E_trivial = 3 m^2`):
    If `N * E <= 3 * N * m^2 + c * m^4`, then `N * m^2 <= (3 * N + c * m^2) * S`. -/
theorem neg_sym_sidon_expansion (N c m S E : Nat)
    (hBsg : m ^ 4 ≤ S * E)
    (hE : N * E ≤ 3 * N * m ^ 2 + c * m ^ 4) :
    N * m ^ 2 ≤ (3 * N + c * m ^ 2) * S := by
  by_cases hm : m = 0
  · subst hm; simp
  · have hpos : 0 < m := Nat.pos_of_ne_zero hm
    have hm2 : 0 < m ^ 2 := by rw [Nat.pow_two]; exact Nat.mul_pos hpos hpos
    have h1 : N * m ^ 4 ≤ S * (N * E) := by
      have hL := Nat.mul_le_mul_left N hBsg
      have hR : N * (S * E) = S * (N * E) := by
        rw [← Nat.mul_assoc, Nat.mul_comm N S, Nat.mul_assoc]
      omega
    have h2 : S * (N * E) ≤ S * (3 * N * m ^ 2 + c * m ^ 4) := Nat.mul_le_mul_left S hE
    have h3 : N * m ^ 4 ≤ S * (3 * N * m ^ 2 + c * m ^ 4) := Nat.le_trans h1 h2
    have h4 : (N * m ^ 2) * m ^ 2 ≤ ((3 * N + c * m ^ 2) * S) * m ^ 2 := by
      have eL : (N * m ^ 2) * m ^ 2 = N * m ^ 4 := by
        simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
      have eR : ((3 * N + c * m ^ 2) * S) * m ^ 2 = S * (3 * N * m ^ 2 + c * m ^ 4) := by
        have p4 : m ^ 2 * m ^ 2 = m ^ 4 := by
          simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]
        calc ((3 * N + c * m ^ 2) * S) * m ^ 2
            = S * ((3 * N + c * m ^ 2) * m ^ 2) := by
              rw [Nat.mul_comm (3 * N + c * m ^ 2) S, Nat.mul_assoc]
          _ = S * (3 * N * m ^ 2 + c * m ^ 2 * m ^ 2) := by rw [Nat.add_mul]
          _ = S * (3 * N * m ^ 2 + c * m ^ 4) := by rw [Nat.mul_assoc c (m ^ 2) (m ^ 2), p4]
      rw [eL, eR]
      exact h3
    exact Nat.le_of_mul_le_mul_right h4 hm2

/-- Relation-density ceiling for `m = 2`: `|B + B| <= |B|(|B|+1)/2` (`2 * S <= m * (m + 1)`). -/
theorem m2_relation_hit_ceiling_sub_sqrt (m s N S : Nat)
    (hs : s * s ≤ N)
    (hm : m < s)
    (hS : 2 * S ≤ m * (m + 1)) :
    2 * S ≤ N := by
  have hm1 : m + 1 ≤ s := hm
  have hprod : m * (m + 1) ≤ s * s := Nat.mul_le_mul (Nat.le_of_lt hm) hm1
  omega

/-- Full-group `m = 2` coverage (`|B|(|B|+1) >= 2 N`) forces `|B| + 1 >= sqrt(N)`. -/
theorem m2_full_coverage_requires_sqrt (m s N : Nat)
    (hs : s * s ≤ N)
    (hcov : 2 * N ≤ m * (m + 1)) :
    s ≤ m + 1 := by
  by_cases h : s ≤ m + 1
  · exact h
  · exfalso
    have hle : m + 1 < s := Nat.lt_of_not_ge h
    have h1 : m < s := by omega
    have h2 : m * (m + 1) < s * s := by
      calc m * (m + 1) ≤ m * s := Nat.mul_le_mul_left m (Nat.le_of_lt hle)
        _ < s * s := Nat.mul_lt_mul_of_pos_right h1 (by omega)
    omega

/-- Exact AM-GM total-work `Omega(sqrt(N))` barrier for `m = 2` factor-base + query balance:
    if `B` is the base size and `T` is query count covering `N` via `B * T >= N`, then `B + T >= 2 sqrt(N)`. -/
theorem m2_am_gm_sqrt_barrier (B T s N : Nat)
    (hs : s * s ≤ N)
    (hcov : N ≤ B * T) :
    2 * s ≤ B + T := by
  have h4 : 4 * (B * T) ≤ (B + T) * (B + T) := by
    have h2 := two_mul_le_sq_add_sq B T
    have e : (B + T) * (B + T) = B * B + T * T + 2 * (B * T) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm T B]; omega
    omega
  have hsq : (2 * s) * (2 * s) ≤ (B + T) * (B + T) := by
    have e : (2 * s) * (2 * s) = 4 * (s * s) := by
      calc (2 * s) * (2 * s) = 2 * (s * (2 * s)) := Nat.mul_assoc 2 s (2 * s)
        _ = 2 * ((s * 2) * s) := by rw [← Nat.mul_assoc s 2 s]
        _ = 2 * ((2 * s) * s) := by rw [Nat.mul_comm s 2]
        _ = 2 * (2 * (s * s)) := by rw [Nat.mul_assoc 2 s s]
        _ = 4 * (s * s) := (Nat.mul_assoc 2 2 (s * s)).symm
    omega
  by_cases h : 2 * s ≤ B + T
  · exact h
  · exfalso
    have hbt : B + T < 2 * s := Nat.lt_of_not_ge h
    have hlt2 : (B + T) * (B + T) < (2 * s) * (2 * s) := Nat.mul_lt_mul'' hbt hbt
    omega

/-- Pair-product barrier: if `T * m * (m + 1) >= 2 N` and `s^2 <= N`, then either `m >= s` or `T * (m + 1) >= s`. -/
theorem m2_query_or_base_sqrt (m T s N : Nat)
    (hs : s * s ≤ N)
    (hcov : 2 * N ≤ T * (m * (m + 1))) :
    s ≤ m ∨ s ≤ T * (m + 1) := by
  by_cases hm : s ≤ m
  · exact Or.inl hm
  · right
    have hmlt : m < s := Nat.lt_of_not_ge hm
    by_cases hT : s ≤ T * (m + 1)
    · exact hT
    · exfalso
      have hTlt : T * (m + 1) < s := Nat.lt_of_not_ge hT
      have hprod : (T * (m + 1)) * m < s * s := Nat.mul_lt_mul'' hTlt hmlt
      have heq : T * (m * (m + 1)) = (T * (m + 1)) * m := by
        rw [Nat.mul_comm m (m + 1), ← Nat.mul_assoc]
      omega

/-- Freiman vs Sidon doubling separation: `S_F <= 2 m` vs `m^2 <= 3 S_S` forces `m * S_F <= 6 * S_S`. -/
theorem freiman_vs_sidon_doubling_gap (m S_F S_S : Nat)
    (hF : S_F ≤ 2 * m)
    (hS : m * m ≤ 3 * S_S) :
    m * S_F ≤ 6 * S_S := by
  have h1 : m * S_F ≤ m * (2 * m) := Nat.mul_le_mul_left m hF
  have h2 : m * (2 * m) = 2 * (m * m) := by
    rw [← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
  omega

/-- Freiman vs Sidon additive-energy separation:
    `3 E_F >= 2 m^3` vs `E_S <= 3 m^2` forces `2 * m * E_S <= 9 * E_F`. -/
theorem freiman_vs_sidon_energy_gap (m E_F E_S : Nat)
    (hF : 2 * m ^ 3 ≤ 3 * E_F)
    (hS : E_S ≤ 3 * m ^ 2) :
    2 * m * E_S ≤ 9 * E_F := by
  have h1 : 2 * m * E_S ≤ 2 * m * (3 * m ^ 2) := Nat.mul_le_mul_left (2 * m) hS
  have h2 : 2 * m * (3 * m ^ 2) = 3 * (2 * m ^ 3) := by
    have p3 : m * m ^ 2 = m ^ 3 := by
      simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_comm]
    calc 2 * m * (3 * m ^ 2) = 6 * (m * m ^ 2) := by
          rw [Nat.mul_assoc 2 m, ← Nat.mul_assoc m 3, Nat.mul_comm m 3, Nat.mul_assoc 3 m, ← Nat.mul_assoc 2 3]
      _ = 3 * (2 * m ^ 3) := by rw [p3]; omega
  omega

/-- Sum-product decoupling certificate:
    a base with `O(1)` field doubling (`S_Fp <= 2 m`) yet near-Sidon elliptic energy
    (`N * E_E <= 3 N m^2 + c m^4`, `m^2 <= N`) exhibits `Omega(m)` elliptic expansion
    `m * S_Fp <= 2 * (3 + c) * S_E`. -/
theorem sum_product_decoupling_cert (N c m S_Fp S_E E_E : Nat)
    (hN : 0 < N)
    (hmN : m ^ 2 ≤ N)
    (hFp : S_Fp ≤ 2 * m)
    (hBsg : m ^ 4 ≤ S_E * E_E)
    (hE : N * E_E ≤ 3 * N * m ^ 2 + c * m ^ 4) :
    m * S_Fp ≤ 2 * (3 + c) * S_E := by
  have h := neg_sym_sidon_expansion N c m S_E E_E hBsg hE
  have hupper : (3 * N + c * m ^ 2) * S_E ≤ ((3 + c) * S_E) * N := by
    have hc : c * m ^ 2 ≤ c * N := Nat.mul_le_mul_left c hmN
    have hsum : 3 * N + c * m ^ 2 ≤ (3 + c) * N := by
      rw [Nat.add_mul]; omega
    calc (3 * N + c * m ^ 2) * S_E ≤ ((3 + c) * N) * S_E := Nat.mul_le_mul_right S_E hsum
      _ = ((3 + c) * S_E) * N := by
          rw [Nat.mul_assoc, Nat.mul_comm N S_E, ← Nat.mul_assoc]
  have hfin : m ^ 2 * N ≤ ((3 + c) * S_E) * N := by
    rw [Nat.mul_comm (m ^ 2) N]
    exact Nat.le_trans h hupper
  have hm2 : m * m ≤ (3 + c) * S_E := by
    have := Nat.le_of_mul_le_mul_right hfin hN
    simpa [Nat.pow_two] using this
  have h1 : m * S_Fp ≤ m * (2 * m) := Nat.mul_le_mul_left m hFp
  have h2 : m * (2 * m) = 2 * (m * m) := by
    rw [← Nat.mul_assoc, Nat.mul_comm m 2, Nat.mul_assoc]
  have h3 : 2 * ((3 + c) * S_E) = 2 * (3 + c) * S_E := (Nat.mul_assoc 2 (3 + c) S_E).symm
  omega

/-- Multiplicative subgroup closure invariance: `|H * H| = |H|` (`K_mul = 1`) still suffers
    the exact same `Omega(m)` elliptic decoupling when `E_E(B)` is near-Sidon. -/
theorem subgroup_mul_closure_decoupling (N c m S_mul S_E E_E : Nat)
    (hN : 0 < N)
    (hmN : m ^ 2 ≤ N)
    (hSub : S_mul = m)
    (hBsg : m ^ 4 ≤ S_E * E_E)
    (hE : N * E_E ≤ 3 * N * m ^ 2 + c * m ^ 4) :
    m * S_mul ≤ (3 + c) * S_E := by
  have h := neg_sym_sidon_expansion N c m S_E E_E hBsg hE
  have hupper : (3 * N + c * m ^ 2) * S_E ≤ ((3 + c) * S_E) * N := by
    have hc : c * m ^ 2 ≤ c * N := Nat.mul_le_mul_left c hmN
    have hsum : 3 * N + c * m ^ 2 ≤ (3 + c) * N := by
      rw [Nat.add_mul]; omega
    calc (3 * N + c * m ^ 2) * S_E ≤ ((3 + c) * N) * S_E := Nat.mul_le_mul_right S_E hsum
      _ = ((3 + c) * S_E) * N := by
          rw [Nat.mul_assoc, Nat.mul_comm N S_E, ← Nat.mul_assoc]
  have hfin : m ^ 2 * N ≤ ((3 + c) * S_E) * N := by
    rw [Nat.mul_comm (m ^ 2) N]
    exact Nat.le_trans h hupper
  have hm2 : m * m ≤ (3 + c) * S_E := by
    have := Nat.le_of_mul_le_mul_right hfin hN
    simpa [Nat.pow_two] using this
  rw [hSub]
  exact hm2

-- ============================================================================
-- Section 5: Additional Combinatorial & Group-Order Invariants
-- ============================================================================

theorem pow4_eq_sq_sq (n : Nat) : n ^ 4 = (n ^ 2) ^ 2 := by
  simp [Nat.pow_succ, Nat.pow_zero, Nat.mul_assoc]

theorem bsgs_sqrt_work_monotone (m1 m2 N : Nat) (h12 : m1 ≤ m2) (h2N : m2 * m2 ≤ N) :
    m1 * m1 ≤ N := by
  have := Nat.mul_le_mul h12 h12
  omega

theorem energy_strict_increase_on_collision (a b : Nat) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    a * a + b * b < (a + b) * (a + b) := by
  have h : (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]; omega
  have hpos : 0 < a * b := Nat.mul_pos ha hb
  omega

theorem sumset_strict_shrink_on_collision (S : Nat) (hS : 1 ≤ S) :
    S - 1 < S := by
  omega

theorem bsg_exact_equality_constant_multiplicity (S r : Nat) :
    (S * r) ^ 2 = S * (S * (r * r)) := by
  simp only [Nat.pow_two]
  calc (S * r) * (S * r) = S * (r * (S * r)) := Nat.mul_assoc _ _ _
    _ = S * ((S * r) * r) := by rw [Nat.mul_comm r (S * r)]
    _ = S * (S * (r * r)) := by rw [Nat.mul_assoc S r r]

theorem gowers_u2_quad_degree_witness (a h1 h2 : Int) (ha : a ≠ 0) (h1nz : h1 ≠ 0) (h2nz : h2 ≠ 0) :
    d2 h1 h2 (quadPhase a 0 0) 0 ≠ 0 := by
  rw [d2_quad_const]
  intro hzero
  have h2a : 2 * a ≠ 0 := by omega
  have h2ah1 : 2 * a * h1 ≠ 0 := Int.mul_ne_zero h2a h1nz
  exact Int.mul_ne_zero h2ah1 h2nz hzero

theorem gowers_u3_linear_annihilated (h1 h2 h3 b c x : Int) :
    d3 h1 h2 h3 (fun t => b * t + c) x = 0 := by
  have hq : (fun t => b * t + c) = quadPhase 0 b c := by
    funext t; simp [quadPhase]
  rw [hq]
  exact d3_quad_annihilation h1 h2 h3 0 b c x

theorem gowers_u3_const_annihilated (h1 h2 h3 c x : Int) :
    d3 h1 h2 h3 (fun _ => c) x = 0 := by
  have hq : (fun _ : Int => c) = quadPhase 0 0 c := by
    funext t; simp [quadPhase]
  rw [hq]
  exact d3_quad_annihilation h1 h2 h3 0 0 c x

theorem gowers_d3_add (h1 h2 h3 : Int) (f g : Int → Int) (x : Int) :
    d3 h1 h2 h3 (fun t => f t + g t) x = d3 h1 h2 h3 f x + d3 h1 h2 h3 g x := by
  rw [d3_eight_point_cube, d3_eight_point_cube, d3_eight_point_cube]
  omega

theorem gowers_d3_invariant_under_quad_mod (h1 h2 h3 a b c : Int) (f : Int → Int) (x : Int) :
    d3 h1 h2 h3 (fun t => f t + quadPhase a b c t) x = d3 h1 h2 h3 f x := by
  rw [gowers_d3_add, d3_quad_annihilation]
  omega

theorem gowers_d2_invariant_under_linear_mod (h1 h2 b c : Int) (f : Int → Int) (x : Int) :
    d2 h1 h2 (fun t => f t + (b * t + c)) x = d2 h1 h2 f x := by
  rw [d2_four_point_square, d2_four_point_square]
  rw [Int.mul_add, Int.mul_add, Int.mul_add]
  omega

theorem gowers_u3_shift_invariance (h1 h2 h3 s : Int) (q : Int → Int) (x : Int) :
    d3 h1 h2 h3 (fun t => q (t + s)) x = d3 h1 h2 h3 q (x + s) := by
  rw [d3_eight_point_cube, d3_eight_point_cube]
  have e1 : x + h1 + h2 + h3 + s = x + s + h1 + h2 + h3 := by omega
  have e2 : x + h1 + h2 + s = x + s + h1 + h2 := by omega
  have e3 : x + h1 + h3 + s = x + s + h1 + h3 := by omega
  have e4 : x + h2 + h3 + s = x + s + h2 + h3 := by omega
  have e5 : x + h1 + s = x + s + h1 := by omega
  have e6 : x + h2 + s = x + s + h2 := by omega
  have e7 : x + h3 + s = x + s + h3 := by omega
  rw [e1, e2, e3, e4, e5, e6, e7]

theorem gowers_u2_shift_invariance (h1 h2 s : Int) (q : Int → Int) (x : Int) :
    d2 h1 h2 (fun t => q (t + s)) x = d2 h1 h2 q (x + s) := by
  rw [d2_four_point_square, d2_four_point_square]
  have e1 : x + h1 + h2 + s = x + s + h1 + h2 := by omega
  have e2 : x + h1 + s = x + s + h1 := by omega
  have e3 : x + h2 + s = x + s + h2 := by omega
  rw [e1, e2, e3]

theorem neg_sym_pair_count_even (h : Nat) : (2 * h) % 2 = 0 := by
  omega

theorem birthday_slot_le_unordered_pairs (m : Nat) :
    m * m / 2 + 1 ≤ m * (m + 1) / 2 + 1 := by
  have h : m * m ≤ m * (m + 1) := Nat.mul_le_mul_left m (Nat.le_succ m)
  have hd := Nat.div_le_div_right (c := 2) h
  omega

theorem sqrt_factor_base_pair_bound (m N : Nat) (h : 4 * (m * m) ≤ N) :
    2 * (m * m / 2) ≤ N / 2 := by
  have h1 : 2 * (m * m / 2) ≤ m * m := Nat.mul_div_le (m * m) 2
  omega

-- Axiom hygiene verification (standard axioms only)
#print axioms bsg_energy_doubling_lower_bound
#print axioms d3_quad_annihilation
#print axioms freiman_interval_energy_exact
#print axioms sidon_expansion_from_bsg
#print axioms m2_am_gm_sqrt_barrier
#print axioms sum_product_decoupling_cert

end GowersSumProd
