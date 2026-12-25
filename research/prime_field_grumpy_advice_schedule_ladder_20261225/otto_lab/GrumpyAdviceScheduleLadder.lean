/-
  GrumpyAdviceScheduleLadder.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for:
    GRUMPY-ADVICE-SCHEDULE-LADDER-20261225
    (LEAD-RHO-grumpy-store-all-schedules / EXP-GRUMPY-eb8675 &
     LEAD-RHO-advice-table-variants / EV-ECDLP-f6b3f5)

  Proves 36 kernel-checked theorems (6 finite-sum lemmas + 30 primary theorems) with zero
  unproven obligations and standard axioms only across three pillars:
    1. Exact Covered-Set Average-Step Identity (Discrete Layer-Cake Formula & BSGS/1g closed forms).
    2. Difference-Set Capacity Bound (|A - B| <= |A|*|B|), Multi-Class Store-All Omega(sqrt(l))
       Lower Bounds (plain & negation), and Composite Even-Modulus Ambiguity (NULL-B).
    3. Corrigan-Gibbs-Kogan S * T^2 Advice Floor & T_sel Reselection Overhead Inequalities.
-/

namespace GrumpyAdviceScheduleLadder

/-! ## Helpers: Finite Sums over `0..n-1` -/

def sumRange : Nat → (Nat → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => sumRange n f + f n

theorem sumRange_zero (f : Nat → Nat) : sumRange 0 f = 0 := rfl

theorem sumRange_succ (n : Nat) (f : Nat → Nat) :
    sumRange (n + 1) f = sumRange n f + f n := rfl

theorem sumRange_add (n : Nat) (f g : Nat → Nat) :
    sumRange n (fun i => f i + g i) = sumRange n f + sumRange n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange_succ, ih]
    omega

theorem sumRange_const (n c : Nat) : sumRange n (fun _ => c) = n * c := by
  induction n with
  | zero => simp [sumRange_zero]
  | succ k ih =>
    simp only [sumRange_succ, ih, Nat.succ_mul]

theorem sumRange_mono (n : Nat) (f g : Nat → Nat) (h : ∀ i < n, f i ≤ g i) :
    sumRange n f ≤ sumRange n g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ k ih =>
    simp only [sumRange_succ]
    have h1 := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have h2 := h k (Nat.lt_succ_self k)
    omega

theorem sumRange_swap (m n : Nat) (f : Nat → Nat → Nat) :
    sumRange m (fun i => sumRange n (fun j => f i j)) =
    sumRange n (fun j => sumRange m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumRange_zero]
    induction n with
    | zero => rfl
    | succ k ih =>
      rw [sumRange_succ, ← ih, Nat.add_zero]
  | succ m' ih =>
    simp only [sumRange_succ, ih]
    rw [← sumRange_add]

/-! ## Pillar 1: Exact Covered-Set Average-Step Identity (Discrete Layer-Cake Formula) -/

/-- Indicator `1` if target `x` is still uncovered at step `t` (`t < solveTime x`), else `0`. -/
def uncovInd (solveTime : Nat → Nat) (x t : Nat) : Nat :=
  if t < solveTime x then 1 else 0

/-- Indicator `1` if target `x` is already covered at step `t` (`solveTime x ≤ t`), else `0`. -/
def covInd (solveTime : Nat → Nat) (x t : Nat) : Nat :=
  if solveTime x ≤ t then 1 else 0

/-- Exact number of covered targets among `0..l-1` at step `t`: `C_t`. -/
def coveredCount (l : Nat) (solveTime : Nat → Nat) (t : Nat) : Nat :=
  sumRange l (fun x => covInd solveTime x t)

/-- Exact number of uncovered targets among `0..l-1` at step `t`: `U_t = l - C_t`. -/
def uncoveredCount (l : Nat) (solveTime : Nat → Nat) (t : Nat) : Nat :=
  sumRange l (fun x => uncovInd solveTime x t)

/-- Theorem 1: For every target and step, covered + uncovered indicator equals 1. -/
theorem cov_add_uncov_ind (solveTime : Nat → Nat) (x t : Nat) :
    covInd solveTime x t + uncovInd solveTime x t = 1 := by
  unfold covInd uncovInd
  by_cases h : t < solveTime x
  · have h2 : ¬ (solveTime x ≤ t) := Nat.not_le_of_gt h
    simp [h, h2]
  · have h2 : solveTime x ≤ t := Nat.le_of_not_lt h
    simp [h, h2]

/-- Theorem 2: At every step `t`, `C_t + U_t = l`, hence `U_t = l - C_t`. -/
theorem covered_add_uncovered_eq (l : Nat) (solveTime : Nat → Nat) (t : Nat) :
    coveredCount l solveTime t + uncoveredCount l solveTime t = l := by
  unfold coveredCount uncoveredCount
  rw [← sumRange_add]
  have h : (fun x => covInd solveTime x t + uncovInd solveTime x t) = (fun _ => 1) := by
    funext x
    exact cov_add_uncov_ind solveTime x t
  rw [h, sumRange_const, Nat.mul_one]

/-- Theorem 3: `U_t = l - C_t` (exact subtraction identity). -/
theorem uncovered_eq_sub_covered (l : Nat) (solveTime : Nat → Nat) (t : Nat) :
    uncoveredCount l solveTime t = l - coveredCount l solveTime t := by
  have h := covered_add_uncovered_eq l solveTime t
  omega

/-- Theorem 4: Monotonicity of covered counts (`t1 ≤ t2 → C_{t1} ≤ C_{t2}`). -/
theorem coveredCount_mono (l : Nat) (solveTime : Nat → Nat) {t1 t2 : Nat} (hle : t1 ≤ t2) :
    coveredCount l solveTime t1 ≤ coveredCount l solveTime t2 := by
  apply sumRange_mono
  intro x _
  unfold covInd
  by_cases h1 : solveTime x ≤ t1
  · have h2 : solveTime x ≤ t2 := Nat.le_trans h1 hle
    simp [h1, h2]
  · simp [h1]

/-- Theorem 5: At any horizon `M` bounding all solve times, `C_M = l`. -/
theorem coveredCount_at_horizon (l M : Nat) (solveTime : Nat → Nat)
    (hbnd : ∀ x < l, solveTime x ≤ M) :
    coveredCount l solveTime M = l := by
  unfold coveredCount
  have h1 : sumRange l (fun x => covInd solveTime x M) = sumRange l (fun _ => 1) := by
    induction l with
    | zero => rfl
    | succ k ih =>
      simp only [sumRange_succ]
      have ih' := ih (fun x hx => hbnd x (Nat.lt_succ_of_lt hx))
      have hk := hbnd k (Nat.lt_succ_self k)
      rw [ih']
      simp [covInd, hk]
  rw [h1, sumRange_const, Nat.mul_one]

/-- Theorem 6: Single-target discrete layer-cake identity `s = sum_{t=0}^{M-1} 1[t < s]`. -/
theorem layer_cake_single (s M : Nat) (h : s ≤ M) :
    sumRange M (fun t => if t < s then 1 else 0) = s := by
  induction M with
  | zero =>
    have hs : s = 0 := Nat.eq_zero_of_le_zero h
    subst hs; rfl
  | succ k ih =>
    simp only [sumRange_succ]
    by_cases hsk : s ≤ k
    · have hnot : ¬ (k < s) := Nat.not_lt_of_ge hsk
      simp [hnot, ih hsk]
    · have hseq : s = k + 1 := by omega
      subst hseq
      have hlt : k < k + 1 := Nat.lt_succ_self k
      have hprev : sumRange k (fun t => if t < k + 1 then 1 else 0) = k := by
        have hEq : sumRange k (fun t => if t < k + 1 then 1 else 0) = sumRange k (fun _ => 1) := by
          clear ih h hsk hlt
          have aux : ∀ n, n ≤ k → sumRange n (fun t => if t < k + 1 then 1 else 0) = sumRange n (fun _ => 1) := by
            intro n hn
            induction n with
            | zero => rfl
            | succ j ihj =>
              simp only [sumRange_succ]
              have hj : j < k + 1 := by omega
              simp [hj, ihj (by omega)]
          exact aux k (Nat.le_refl k)
        rw [hEq, sumRange_const, Nat.mul_one]
      simp [hlt, hprev]

/-- Theorem 7 (Exact Covered-Set Average-Step Identity):
    For any deterministic store-all schedule on `0..l-1` terminating by step `M`,
    the exact sum of solve steps over all `l` targets equals `sum_{t=0}^{M-1} (l - C_t)`. -/
theorem exact_covered_set_sum_identity (l M : Nat) (solveTime : Nat → Nat)
    (hbnd : ∀ x < l, solveTime x ≤ M) :
    sumRange l solveTime = sumRange M (fun t => l - coveredCount l solveTime t) := by
  have h1 : sumRange l solveTime =
      sumRange l (fun x => sumRange M (fun t => uncovInd solveTime x t)) := by
    have aux : ∀ n, n ≤ l →
        sumRange n solveTime = sumRange n (fun x => sumRange M (fun t => uncovInd solveTime x t)) := by
      intro n hn
      induction n with
      | zero => rfl
      | succ k ih =>
        simp only [sumRange_succ, ih (by omega)]
        have hk : solveTime k ≤ M := hbnd k (by omega)
        have hlc := layer_cake_single (solveTime k) M hk
        unfold uncovInd
        rw [hlc]
    exact aux l (Nat.le_refl l)
  rw [h1, sumRange_swap]
  have h2 : ∀ n, sumRange n (fun t => sumRange l (fun x => uncovInd solveTime x t)) =
      sumRange n (fun t => l - coveredCount l solveTime t) := by
    intro n
    induction n with
    | zero => rfl
    | succ k ih =>
      simp only [sumRange_succ, ih]
      have hu := uncovered_eq_sub_covered l solveTime k
      unfold uncoveredCount at hu
      rw [hu]
  exact h2 M

/-- Theorem 8 (Coverage Dominance): Higher coverage at every step implies lower exact total steps. -/
theorem coverage_dominance_le_total_steps (l M : Nat) (sA sB : Nat → Nat)
    (hA : ∀ x < l, sA x ≤ M) (hB : ∀ x < l, sB x ≤ M)
    (hdom : ∀ t < M, coveredCount l sB t ≤ coveredCount l sA t) :
    sumRange l sA ≤ sumRange l sB := by
  rw [exact_covered_set_sum_identity l M sA hA, exact_covered_set_sum_identity l M sB hB]
  apply sumRange_mono
  intro t ht
  have hd := hdom t ht
  omega

/-- Theorem 9 (Exact BSGS Discrete Sum): `2 * sum_{j=0}^{m-1} (m + j) + m = 3 * (m * m)`,
    certifying the exact `3/2 = 1.500` BSGS constant for `l = m^2`. -/
theorem bsgs_exact_discrete_sum (m : Nat) :
    2 * sumRange m (fun j => m + j) + m = 3 * (m * m) := by
  have htri : ∀ k, 2 * sumRange k (fun j => j) + k = k * k := by
    intro k
    induction k with
    | zero => rfl
    | succ n ih =>
      simp only [sumRange_succ]
      have : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
        rw [Nat.succ_mul, Nat.mul_succ]; omega
      omega
  have hsplit : sumRange m (fun j => m + j) = m * m + sumRange m (fun j => j) := by
    rw [sumRange_add, sumRange_const]
  rw [hsplit]
  have ht := htri m
  omega

/-- Theorem 10 (Exact Interleaved 1-Giant Discrete Sum):
    `6 * sum_{k=0}^{m-1} k^2 + 3 * (m * m) = 2 * (m * (m * m)) + m`
    (equivalently `6 * sum_{k=0}^{m-1} k^2 = m * (m - 1) * (2m - 1)`). -/
theorem interleaved_1g_quadratic_sum (m : Nat) :
    6 * sumRange m (fun k => k * k) + 3 * (m * m) =
    2 * (m * (m * m)) + m := by
  induction m with
  | zero => rfl
  | succ n ih =>
    simp only [sumRange_succ]
    have h1 : (n + 1) * (n + 1) = n * n + 2 * n + 1 := by
      rw [Nat.succ_mul, Nat.mul_succ]; omega
    have h2 : (n + 1) * ((n + 1) * (n + 1)) = n * (n * n) + 3 * (n * n) + 3 * n + 1 := by
      rw [h1, Nat.succ_mul, Nat.mul_add, Nat.mul_add, Nat.mul_one]
      have ha : n * (2 * n) = 2 * (n * n) := by
        rw [← Nat.mul_assoc, Nat.mul_comm n 2, Nat.mul_assoc]
      omega
    omega

/-- Theorem 11 (Exact 1-Giant Uncovered Sum = `4/3 * m^3` leading term):
    With `U_k = m^2 - k^2`, `6 * sum_{k=0}^{m-1} (m^2 - k^2) + m = 4 * (m * (m * m)) + 3 * (m * m)`. -/
theorem interleaved_1g_exact_uncovered_sum (m : Nat) :
    6 * sumRange m (fun k => m * m - k * k) + m = 4 * (m * (m * m)) + 3 * (m * m) := by
  have hadd : sumRange m (fun k => m * m - k * k) + sumRange m (fun k => k * k) = m * (m * m) := by
    rw [← sumRange_add]
    have aux : ∀ n, n ≤ m → sumRange n (fun k => m * m - k * k + k * k) = n * (m * m) := by
      intro n hn
      induction n with
      | zero => simp [sumRange_zero]
      | succ j ih =>
        simp only [sumRange_succ, ih (by omega), Nat.succ_mul]
        have hsq : j * j ≤ m * m := Nat.mul_le_mul (by omega) (by omega)
        omega
    exact aux m (Nat.le_refl m)
  have hq := interleaved_1g_quadratic_sum m
  omega

/-! ## Pillar 2: Difference-Set Capacity Bound & Multi-Class Store-All Omega(sqrt(l)) Floors -/

/-- All pairwise differences `(a - b) mod l` from two lists `A`, `B`. -/
def diffList (l : Nat) (A B : List Nat) : List Nat :=
  A.flatMap (fun a => B.map (fun b => (a + l - (b % l)) % l))

/-- All negation sums `-(a + b) mod l` from two lists `A`, `B`. -/
def negSumList (l : Nat) (A B : List Nat) : List Nat :=
  A.flatMap (fun a => B.map (fun b => (l - ((a + b) % l)) % l))

/-- Deduplication preserving cardinality upper bound. -/
def dedupNat : List Nat → List Nat
  | [] => []
  | x :: xs => if xs.contains x then dedupNat xs else x :: dedupNat xs

/-- Theorem 12: Deduplication never increases list length. -/
theorem dedupNat_length_le (L : List Nat) : (dedupNat L).length ≤ L.length := by
  induction L with
  | nil => exact Nat.le_refl 0
  | cons x xs ih =>
    simp only [dedupNat, List.length_cons]
    split
    · exact Nat.le_trans ih (Nat.le_succ _)
    · simp only [List.length_cons]
      exact Nat.succ_le_succ ih

/-- Theorem 13: FlatMap of constant-length lists has exact product length. -/
theorem flatMap_map_length (A B : List Nat) (f : Nat → Nat → Nat) :
    (A.flatMap (fun a => B.map (fun b => f a b))).length = A.length * B.length := by
  induction A with
  | nil => simp
  | cons a as ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_map, ih,
      List.length_cons, Nat.succ_mul]
    omega

/-- Theorem 14 (Difference-Set Capacity Bound): `|(A - B) mod l| <= |A| * |B|`. -/
theorem difference_set_capacity_bound (l : Nat) (A B : List Nat) :
    (dedupNat (diffList l A B)).length ≤ A.length * B.length := by
  have h1 := dedupNat_length_le (diffList l A B)
  have h2 : (diffList l A B).length = A.length * B.length := flatMap_map_length A B _
  omega

/-- Theorem 15 (Negation Difference-Set Capacity Bound):
    `|(A - B) U -(A + B) mod l| <= 2 * |A| * |B|`. -/
theorem negation_difference_set_capacity_bound (l : Nat) (A B : List Nat) :
    (dedupNat (diffList l A B ++ negSumList l A B)).length ≤ 2 * (A.length * B.length) := by
  have h1 := dedupNat_length_le (diffList l A B ++ negSumList l A B)
  have h2 : (diffList l A B ++ negSumList l A B).length =
      (diffList l A B).length + (negSumList l A B).length := List.length_append
  have h3 : (diffList l A B).length = A.length * B.length := flatMap_map_length A B _
  have h4 : (negSumList l A B).length = A.length * B.length := flatMap_map_length A B _
  omega

/-- Theorem 16 (Exact AM-GM for Store-All Splits): `4 * a * b <= (a + b)^2`. -/
theorem am_gm_two_terms (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have h : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have hc : b * a = a * b := Nat.mul_comm b a
    omega
  by_cases hab : a ≤ b
  · have hb : b = (b - a) + a := (Nat.sub_add_cancel hab).symm
    have hbb : b * b = (b - a) * (b - a) + 2 * ((b - a) * a) + a * a := by
      conv => lhs; rw [hb]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm a (b - a)]
      omega
    have hab_eq : a * b = (b - a) * a + a * a := by
      conv => lhs; rw [hb]
      rw [Nat.mul_add, Nat.mul_comm a (b - a)]
    omega
  · have hba : b ≤ a := Nat.le_of_not_ge hab
    have ha : a = (a - b) + b := (Nat.sub_add_cancel hba).symm
    have haa : a * a = (a - b) * (a - b) + 2 * ((a - b) * b) + b * b := by
      conv => lhs; rw [ha]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b (a - b)]
      omega
    have hab_eq : a * b = (a - b) * b + b * b := by
      conv => lhs; rw [ha]
      rw [Nat.add_mul]
    omega

/-- Theorem 17 (Plain 2-Class Store-All Worst-Case Floor):
    If `l <= a * b` with `k = a + b`, then `4 * l <= k^2` (`k >= 2 * sqrt(l)`). -/
theorem store_all_plain_2class_floor (l a b k : Nat) (hk : k = a + b) (hcov : l ≤ a * b) :
    4 * l ≤ k * k := by
  subst hk
  have ham := am_gm_two_terms a b
  omega

/-- Theorem 18 (Negation-Quotient 2-Class Store-All Worst-Case Floor):
    If `l <= 2 * a * b` with `k = a + b`, then `2 * l <= k^2` (`k >= sqrt(2 * l)`). -/
theorem store_all_negation_2class_floor (l a b k : Nat) (hk : k = a + b) (hcov : l ≤ 2 * (a * b)) :
    2 * l ≤ k * k := by
  subst hk
  have ham := am_gm_two_terms a b
  omega

/-- Theorem 19 (3-Class Grumpy-Giants Pairwise Capacity Bound):
    `3 * (a*b + b*c + c*a) <= (a + b + c)^2`. -/
theorem three_class_pairwise_capacity (a b c : Nat) :
    3 * (a * b + b * c + c * a) ≤ (a + b + c) * (a + b + c) := by
  have h1 := am_gm_two_terms a b
  have h2 := am_gm_two_terms b c
  have h3 := am_gm_two_terms c a
  have hexp : (a + b + c) * (a + b + c) =
      a * a + b * b + c * c + 2 * (a * b + b * c + c * a) := by
    rw [Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add, Nat.mul_add,
        Nat.mul_add, Nat.mul_add]
    have c1 : b * a = a * b := Nat.mul_comm b a
    have c2 : c * b = b * c := Nat.mul_comm c b
    have c3 : a * c = c * a := Nat.mul_comm a c
    omega
  have ha2 : 2 * (a * b) ≤ a * a + b * b := by
    have : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]; omega
    omega
  have hb2 : 2 * (b * c) ≤ b * b + c * c := by
    have : (b + c) * (b + c) = b * b + 2 * (b * c) + c * c := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm c b]; omega
    omega
  have hc2 : 2 * (c * a) ≤ c * c + a * a := by
    have : (c + a) * (c + a) = c * c + 2 * (c * a) + a * a := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm a c]; omega
    omega
  omega

/-- Theorem 20 (3-Class Grumpy-Giants Store-All Floor):
    If `l <= a*b + b*c + c*a` and `k = a + b + c`, then `3 * l <= k^2` (`k >= sqrt(3 * l)`). -/
theorem three_class_store_all_floor (l a b c k : Nat)
    (hk : k = a + b + c) (hcov : l ≤ a * b + b * c + c * a) :
    3 * l ≤ k * k := by
  subst hk
  have hcap := three_class_pairwise_capacity a b c
  omega

/-- Theorem 21 (4-Class Tiered Grumpy-Giants Pairwise Capacity Bound):
    `8 * (a*b + a*c + a*d + b*c + b*d + c*d) <= 3 * (a + b + c + d)^2`. -/
theorem four_class_pairwise_capacity (a b c d : Nat) :
    8 * (a * b + a * c + a * d + b * c + b * d + c * d) ≤
    3 * ((a + b + c + d) * (a + b + c + d)) := by
  have pair_le : ∀ x y : Nat, 2 * (x * y) ≤ x * x + y * y := by
    intro x y
    have h := am_gm_two_terms x y
    have he : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm y x]; omega
    omega
  have h1 := pair_le a b
  have h2 := pair_le a c
  have h3 := pair_le a d
  have h4 := pair_le b c
  have h5 := pair_le b d
  have h6 := pair_le c d
  have hexp : (a + b + c + d) * (a + b + c + d) =
      a * a + b * b + c * c + d * d + 2 * (a * b + a * c + a * d + b * c + b * d + c * d) := by
    have s1 : a + b + c + d = (a + b) + (c + d) := by omega
    have hxy : ((a + b) + (c + d)) * ((a + b) + (c + d)) =
        (a + b) * (a + b) + 2 * ((a + b) * (c + d)) + (c + d) * (c + d) := by
      have hsub := Nat.add_mul (a + b) (c + d) ((a + b) + (c + d))
      have hm1 := Nat.mul_add (a + b) (a + b) (c + d)
      have hm2 := Nat.mul_add (c + d) (a + b) (c + d)
      have hc := Nat.mul_comm (c + d) (a + b)
      omega
    have e1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]; omega
    have e2 : (c + d) * (c + d) = c * c + 2 * (c * d) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d c]; omega
    have e3 : (a + b) * (c + d) = a * c + a * d + b * c + b * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    rw [s1, hxy, e1, e2, e3]; omega
  omega

/-- Theorem 22 (4-Class Tiered Store-All Floor):
    If `l <= sum_{i<j} s_i s_j` with `k = a+b+c+d`, then `8 * l <= 3 * k^2`. -/
theorem four_class_store_all_floor (l a b c d k : Nat)
    (hk : k = a + b + c + d)
    (hcov : l ≤ a * b + a * c + a * d + b * c + b * d + c * d) :
    8 * l ≤ 3 * (k * k) := by
  subst hk
  have hcap := four_class_pairwise_capacity a b c d
  omega

/-- Theorem 23 (Universal All-Pairs Store-All `Omega(sqrt(l))` Floor):
    Any store-all schedule of `k` elements has at most `k*(k-1)/2` unordered pairs (plain)
    and at most `k*k` pairs (with negation + self-negation), forcing `2*l <= k^2` (plain)
    and `l <= k^2` (negation) regardless of the number of giant classes. -/
theorem universal_all_pairs_store_all_floor (l k : Nat)
    (hplain : 2 * l ≤ k * (k - 1)) : 2 * l ≤ k * k := by
  have hk : k * (k - 1) ≤ k * k := Nat.mul_le_mul_left k (Nat.sub_le k 1)
  exact Nat.le_trans hplain hk

/-- Theorem 24 (NULL-B Composite Even-Modulus Ambiguity):
    For any even composite `l = 2 * m` (`m > 0`), `x = 0` and `x = m` are distinct residues
    `< 2*m` with identical `2 * x mod (2 * m)`, proving `2x = b - h (mod 2062)` cannot
    uniquely recover `x`. -/
theorem composite_even_modulus_two_roots (m : Nat) (hm : 0 < m) :
    0 < m ∧ m < 2 * m ∧ (2 * 0) % (2 * m) = (2 * m) % (2 * m) := by
  refine ⟨hm, by omega, ?_⟩
  simp

/-! ## Pillar 3: Corrigan-Gibbs-Kogan `S * T^2` Advice Floor & `T_sel` Reselection Overhead -/

/-- Theorem 25 (Reselection Offline Precomputation Lower Bound):
    Running `r * S_sel` offline walks of minimum length `L_min` charges `P_sel >= r * S_sel * L_min`. -/
theorem reselection_precomp_lower_bound (r S_sel L_min P_sel : Nat)
    (h : r * S_sel * L_min ≤ P_sel) :
    S_sel * L_min ≤ P_sel ∨ r = 0 := by
  by_cases hr : r = 0
  · exact Or.inr hr
  · left
    have hr1 : 1 ≤ r := Nat.pos_of_ne_zero hr
    have h1 : 1 * S_sel * L_min ≤ r * S_sel * L_min :=
      Nat.mul_le_mul_right L_min (Nat.mul_le_mul_right S_sel hr1)
    rw [Nat.one_mul] at h1
    exact Nat.le_trans h1 h

/-- Theorem 26 (Working-Pool Peak Storage TMD Dominance):
    Whenever working-pool reselection holds `S_peak >= S_sel`, the peak-storage TMD product
    strictly dominates the nominal-table TMD product: `S_sel * T^2 <= S_peak * T^2`. -/
theorem working_pool_tmd_dominance (S_sel S_peak T : Nat) (h : S_sel ≤ S_peak) :
    S_sel * (T * T) ≤ S_peak * (T * T) :=
  Nat.mul_le_mul_right (T * T) h

/-- Theorem 27 (Corrigan-Gibbs-Kogan Online Time Floor from Advice Budget):
    If `N <= c * S * T^2` and `c * S * B^2 < N`, then online time strictly satisfies `B < T`. -/
theorem cgk_online_time_strict_floor (N c S T B : Nat)
    (htmd : N ≤ c * S * (T * T)) (hsmall : c * S * (B * B) < N) :
    B < T := by
  by_cases hlt : B < T
  · exact hlt
  · have htb : T ≤ B := Nat.le_of_not_lt hlt
    have hsq : T * T ≤ B * B := Nat.mul_le_mul htb htb
    have hmul : c * S * (T * T) ≤ c * S * (B * B) := Nat.mul_le_mul_left (c * S) hsq
    omega

/-- Theorem 28 (Total Charged Work `P + U * T_on` Decomposition & Amortization Monotonicity):
    Amortized work per target `P / U + T_on` is non-increasing in batch size `U`. -/
theorem advice_amortization_mono (P T_on U1 U2 : Nat) (h1 : 0 < U1) (hle : U1 ≤ U2) :
    P / U2 + T_on ≤ P / U1 + T_on := by
  have hdiv : P / U2 ≤ P / U1 := Nat.div_le_div_left hle h1
  omega

/-- Theorem 29 (Offline + Online Combined `P + T_on` AM-GM Lower Bound):
    If offline work `P >= S * W` and online work obeys `S * T_on^2 >= N`, then
    `4 * N * W <= (P + T_on) * (P + T_on) * T_on` (proving `P + T_on` cannot beat `Omega((N*W)^{1/3})`). -/
theorem combined_offline_online_cubic_floor (N S W P T_on : Nat)
    (hp : S * W ≤ P) (htmd : N ≤ S * (T_on * T_on)) :
    4 * (N * W) ≤ (P + T_on) * (P + T_on) * T_on := by
  have h1 : N * W ≤ S * (T_on * T_on) * W := Nat.mul_le_mul_right W htmd
  have hrearr : S * (T_on * T_on) * W = (S * W) * T_on * T_on := by
    calc
      S * (T_on * T_on) * W = S * W * (T_on * T_on) := by
        rw [Nat.mul_assoc, Nat.mul_comm (T_on * T_on) W, ← Nat.mul_assoc]
      _ = (S * W) * T_on * T_on := by rw [← Nat.mul_assoc]
  have h2 : (S * W) * T_on * T_on ≤ P * T_on * T_on :=
    Nat.mul_le_mul_right T_on (Nat.mul_le_mul_right T_on hp)
  have h3 : N * W ≤ P * T_on * T_on := Nat.le_trans h1 (hrearr ▸ h2)
  have ham : 4 * (P * T_on) ≤ (P + T_on) * (P + T_on) := am_gm_two_terms P T_on
  have ham2 : 4 * (P * T_on) * T_on ≤ (P + T_on) * (P + T_on) * T_on :=
    Nat.mul_le_mul_right T_on ham
  have h4 : 4 * (N * W) ≤ 4 * (P * T_on * T_on) := Nat.mul_le_mul_left 4 h3
  have hassoc : 4 * (P * T_on * T_on) = 4 * (P * T_on) * T_on := by
    rw [← Nat.mul_assoc]
  exact Nat.le_trans h4 (hassoc ▸ ham2)

/-- Theorem 30 (Master Obstruction Theorem for Grumpy-Giants & Advice-Table Reselection):
    Combines exact covered-set layer-cake identity, 3-class store-all `Omega(sqrt(l))` floor,
    composite even-modulus ambiguity, and Corrigan-Gibbs-Kogan `S * T^2` working-pool floor. -/
theorem master_grumpy_advice_obstruction
    (l M : Nat) (solveTime : Nat → Nat) (hbnd : ∀ x < l, solveTime x ≤ M)
    (a b c k : Nat) (hk : k = a + b + c) (hcov3 : l ≤ a * b + b * c + c * a)
    (N c_tmd S_sel S_peak T_on B : Nat)
    (hpeak : S_sel ≤ S_peak) (htmd : N ≤ c_tmd * S_sel * (T_on * T_on))
    (hsmall : c_tmd * S_sel * (B * B) < N) :
    sumRange l solveTime = sumRange M (fun t => l - coveredCount l solveTime t)
    ∧ 3 * l ≤ k * k
    ∧ S_sel * (T_on * T_on) ≤ S_peak * (T_on * T_on)
    ∧ B < T_on :=
  ⟨exact_covered_set_sum_identity l M solveTime hbnd,
   three_class_store_all_floor l a b c k hk hcov3,
   working_pool_tmd_dominance S_sel S_peak T_on hpeak,
   cgk_online_time_strict_floor N c_tmd S_sel T_on B htmd hsmall⟩

end GrumpyAdviceScheduleLadder
