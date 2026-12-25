/-
  TuplePruning.lean — Core Lean 4 (zero external dependencies)
  Formalizes the two structural identities behind ZS3-TUPLE-PRUNING:
  1. Tail truncation error bound over Int (exact scaled fixed-point arithmetic):
     for any partition of an index list `All` into `Kept` and `Dropped` under a
     selection predicate `keep`,
       |sum_{i in All} a_i - sum_{i in Kept} a_i| <= sum_{i in Dropped} |a_i|
     (and its 2D complex `(re, im)` fixed-point Manhattan extension).
  2. Exact product factorization of separable multi-dimensional sums over any
     commutative ring `Lean.Grind.CommRing R`:
       (sum_{u in U} u) * (sum_{v in V} v) = sum_{(u, v) in U x V} (u * v),
     iterated `2g`-level tensor factorization, and the `2g = g + g`
     meet-in-the-middle split used to count all `P_0^{2g}` frequency tuples
     deterministically.
-/

namespace TuplePruning

open Lean.Grind

/-! ## 1. Tail Truncation Error Bound over `Int` -/

/-- Exact integer sum of a list. -/
def intSum : List Int → Int
  | [] => 0
  | a :: as => a + intSum as

/-- Sum of `Int.natAbs` magnitudes of a list. -/
def natAbsSum : List Int → Nat
  | [] => 0
  | a :: as => a.natAbs + natAbsSum as

/-- Nonnegative `Int`-valued absolute value `|z|`. -/
def intAbs (z : Int) : Int :=
  Int.ofNat z.natAbs

/-- Sum of `Int`-valued absolute values `sum |a_i|`. -/
def intAbsSum : List Int → Int
  | [] => 0
  | a :: as => intAbs a + intAbsSum as

/-- Elements retained by a boolean pruning predicate `keep`. -/
def kept {α : Type u} (keep : α → Bool) (xs : List α) : List α :=
  xs.filter keep

/-- Elements dropped by a boolean pruning predicate `keep`. -/
def dropped {α : Type u} (keep : α → Bool) (xs : List α) : List α :=
  xs.filter (fun x => !keep x)

/-- Exact partition identity: the full sum equals the kept sum plus the dropped sum. -/
theorem intSum_kept_add_dropped {α : Type u} (keep : α → Bool) (val : α → Int) (xs : List α) :
    intSum (xs.map val) = intSum ((kept keep xs).map val) + intSum ((dropped keep xs).map val) := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    unfold kept dropped at *
    cases hk : keep x <;> simp [List.filter, hk, intSum] <;> omega

/-- Exact residual identity: `sum_{All} a_i - sum_{Kept} a_i = sum_{Dropped} a_i`. -/
theorem intSum_sub_kept_eq_dropped {α : Type u} (keep : α → Bool) (val : α → Int) (xs : List α) :
    intSum (xs.map val) - intSum ((kept keep xs).map val) = intSum ((dropped keep xs).map val) := by
  have h := intSum_kept_add_dropped keep val xs
  omega

/-- Triangle inequality for finite `Int` sums (`Nat`-valued `natAbs`). -/
theorem natAbs_intSum_le (ys : List Int) :
    (intSum ys).natAbs ≤ natAbsSum ys := by
  induction ys with
  | nil => simp [intSum, natAbsSum]
  | cons y ys ih =>
    simp only [intSum, natAbsSum]
    omega

/-- `intAbsSum` coincides with `(natAbsSum ys : Int)`. -/
theorem intAbsSum_eq_ofNat_natAbsSum (ys : List Int) :
    intAbsSum ys = (natAbsSum ys : Int) := by
  induction ys with
  | nil => rfl
  | cons y ys ih =>
    simp only [intAbsSum, natAbsSum, intAbs, Int.ofNat_eq_natCast, ih]
    omega

/-- Tail truncation error bound (`Nat` form):
    `|sum_{i in All} a_i - sum_{i in Kept} a_i| <= sum_{i in Dropped} |a_i|`. -/
theorem tail_truncation_natAbs_bound {α : Type u}
    (keep : α → Bool) (val : α → Int) (xs : List α) :
    (intSum (xs.map val) - intSum ((kept keep xs).map val)).natAbs ≤
      natAbsSum ((dropped keep xs).map val) := by
  rw [intSum_sub_kept_eq_dropped]
  exact natAbs_intSum_le ((dropped keep xs).map val)

/-- Tail truncation error bound (`Int` form):
    `intAbs (sum_{i in All} a_i - sum_{i in Kept} a_i) <= sum_{i in Dropped} intAbs a_i`. -/
theorem tail_truncation_intAbs_bound {α : Type u}
    (keep : α → Bool) (val : α → Int) (xs : List α) :
    intAbs (intSum (xs.map val) - intSum ((kept keep xs).map val)) ≤
      intAbsSum ((dropped keep xs).map val) := by
  unfold intAbs
  rw [intAbsSum_eq_ofNat_natAbsSum]
  simp only [Int.ofNat_eq_natCast]
  have h := tail_truncation_natAbs_bound keep val xs
  omega

/-- Fixed-point complex `(re, im) : Int × Int` Manhattan (`l_1`) truncation bound:
    `|Re(S_All - S_Kept)| + |Im(S_All - S_Kept)| <= sum_{i in Dropped} (|Re a_i| + |Im a_i|)`. -/
theorem complex_fixed_point_tail_bound {α : Type u}
    (keep : α → Bool) (reVal imVal : α → Int) (xs : List α) :
    (intSum (xs.map reVal) - intSum ((kept keep xs).map reVal)).natAbs +
      (intSum (xs.map imVal) - intSum ((kept keep xs).map imVal)).natAbs ≤
      natAbsSum ((dropped keep xs).map reVal) + natAbsSum ((dropped keep xs).map imVal) := by
  have hre := tail_truncation_natAbs_bound keep reVal xs
  have him := tail_truncation_natAbs_bound keep imVal xs
  omega

/-! ## 2. Exact Product Factorization of Separable Multi-Dimensional Sums -/

/-- Sum of elements in a list over any `Lean.Grind.CommRing R`. -/
def ringSum {R : Type u} [CommRing R] : List R → R
  | [] => 0
  | a :: as => a + ringSum as

/-- Product of elements in a list over any `Lean.Grind.CommRing R`. -/
def ringProd {R : Type u} [CommRing R] : List R → R
  | [] => 1
  | a :: as => a * ringProd as

/-- Cartesian product list `U x V`. -/
def cartesianProd {α : Type u} {β : Type v} : List α → List β → List (α × β)
  | [], _ => []
  | u :: us, vs => (vs.map (fun v => (u, v))) ++ cartesianProd us vs

/-- Flattened pairwise product list `[u * v for u in us for v in vs]`. -/
def tensorProd {R : Type u} [CommRing R] : List R → List R → List R
  | [], _ => []
  | u :: us, vs => (vs.map (fun v => u * v)) ++ tensorProd us vs

/-- Iterated multi-level tensor product of `M = 2g` 1D spectra. -/
def multiTensor {R : Type u} [CommRing R] : List (List R) → List R
  | [] => [1]
  | u :: rest => tensorProd u (multiTensor rest)

/-- `ringSum` distributes over list concatenation. -/
theorem ringSum_append {R : Type u} [CommRing R] (xs ys : List R) :
    ringSum (xs ++ ys) = ringSum xs + ringSum ys := by
  induction xs with
  | nil => simp [ringSum]; grind
  | cons x xs ih =>
    simp only [List.cons_append, ringSum, ih]
    grind

/-- Left scalar multiplication distributes into `ringSum`. -/
theorem mul_ringSum {R : Type u} [CommRing R] (c : R) (vs : List R) :
    c * ringSum vs = ringSum (vs.map (fun v => c * v)) := by
  induction vs with
  | nil => simp [ringSum]; grind
  | cons v vs ih =>
    simp only [List.map, ringSum, ← ih]
    grind

/-- Mapping `p.1 * p.2` over `cartesianProd us vs` coincides with `tensorProd us vs`. -/
theorem map_mul_cartesianProd_eq_tensorProd {R : Type u} [CommRing R] (us vs : List R) :
    (cartesianProd us vs).map (fun p => p.1 * p.2) = tensorProd us vs := by
  induction us with
  | nil => rfl
  | cons u us ih =>
    simp [cartesianProd, tensorProd, List.map_append, List.map_map, ih]

/-- Exact 2D separable product factorization:
    `(sum_{i} u_i) * (sum_{j} v_j) = sum_{i, j} u_i * v_j` over `tensorProd`. -/
theorem ringSum_tensorProd {R : Type u} [CommRing R] (us vs : List R) :
    (ringSum us) * (ringSum vs) = ringSum (tensorProd us vs) := by
  induction us with
  | nil => simp [ringSum, tensorProd]; grind
  | cons u us ih =>
    simp only [ringSum, tensorProd, ringSum_append, ← ih, ← mul_ringSum]
    grind

/-- Exact 2D separable product factorization indexed by `cartesianProd`:
    `(sum_{i} u_i) * (sum_{j} v_j) = sum_{(u, v) in U x V} (u * v)`. -/
theorem separable_product_factorization {R : Type u} [CommRing R] (us vs : List R) :
    (ringSum us) * (ringSum vs) =
      ringSum ((cartesianProd us vs).map (fun p => p.1 * p.2)) := by
  rw [map_mul_cartesianProd_eq_tensorProd]
  exact ringSum_tensorProd us vs

/-- Iterated `2g`-dimensional separable tensor factorization:
    `prod_{k=1}^{2g} (sum_{f_k} c_k(f_k)) = sum_{(f_1, ..., f_{2g})} prod_{k=1}^{2g} c_k(f_k)`. -/
theorem multiLevel_tensor_factorization {R : Type u} [CommRing R] (levels : List (List R)) :
    ringProd (levels.map ringSum) = ringSum (multiTensor levels) := by
  induction levels with
  | nil =>
    simp [ringProd, multiTensor, ringSum]
    grind
  | cons u rest ih =>
    simp only [List.map, ringProd, multiTensor, ← ringSum_tensorProd, ih]

/-- `ringProd` distributes over list concatenation. -/
theorem ringProd_append {R : Type u} [CommRing R] (xs ys : List R) :
    ringProd (xs ++ ys) = ringProd xs * ringProd ys := by
  induction xs with
  | nil => simp [ringProd]; grind
  | cons x xs ih =>
    simp only [List.cons_append, ringProd, ih]
    grind

/-- Meet-in-the-middle `2g = g + g` decomposition of separable sums:
    splitting `levels = leftLevels ++ rightLevels` factors the `2g`-dimensional
    tensor sum into the 2D `tensorProd` of the two `g`-dimensional half-tensors. -/
theorem meet_in_the_middle_tensor_sum {R : Type u} [CommRing R]
    (leftLevels rightLevels : List (List R)) :
    ringSum (multiTensor (leftLevels ++ rightLevels)) =
      ringSum (tensorProd (multiTensor leftLevels) (multiTensor rightLevels)) := by
  rw [← ringSum_tensorProd, ← multiLevel_tensor_factorization, ← multiLevel_tensor_factorization,
      ← multiLevel_tensor_factorization, List.map_append, ringProd_append]

end TuplePruning
