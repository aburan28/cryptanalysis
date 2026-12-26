/-
  SidonCeiling.lean — Core Lean 4 (zero external dependencies)
  Formalizes the Sidon B_m yield ceiling and Cauchy-Schwarz second-moment
  support inequality for non-negative integer decomposition multiplicity counts N_q:
    (i)  sum_q (if N_q > 0 then 1 else 0) <= sum_q N_q,
         with equality iff forall q, N_q <= 1 (the exact Sidon B_m condition).
    (ii) (sum_q N_q)^2 <= (count_{N_q > 0}) * (sum_q N_q^2)
         (Cauchy-Schwarz / Paley-Zygmund second-moment support bound).
  Proved directly over non-negative integer lists (`List Int` with `forall q in ns, 0 <= q`)
  and specialized to natural-number multiplicity lists (`List Nat`).
-/

namespace SidonCeiling

/-! ## Part 1: Non-negative integer multiplicity distributions (`List Int`) -/

/-- Support size `#{q : N_q > 0} = sum_q (if N_q > 0 then 1 else 0)`. -/
def intSupportCount : List Int → Int
  | [] => 0
  | q :: rest => (if q > 0 then 1 else 0) + intSupportCount rest

/-- First moment (total decomposition count) `sum_q N_q`. -/
def intSumCounts : List Int → Int
  | [] => 0
  | q :: rest => q + intSumCounts rest

/-- Unnormalized second moment (collision energy) `sum_q N_q^2`. -/
def intSumSqCounts : List Int → Int
  | [] => 0
  | q :: rest => q * q + intSumSqCounts rest

theorem intSupportCount_nonneg (ns : List Int) : 0 ≤ intSupportCount ns := by
  induction ns with
  | nil => simp [intSupportCount]
  | cons q rest ih =>
    simp only [intSupportCount]
    split <;> omega

theorem intSumCounts_nonneg (ns : List Int) (h : ∀ q ∈ ns, 0 ≤ q) :
    0 ≤ intSumCounts ns := by
  induction ns with
  | nil => simp [intSumCounts]
  | cons q rest ih =>
    have hq : 0 ≤ q := h q (List.mem_cons_self ..)
    have hrest : ∀ x ∈ rest, 0 ≤ x := fun x hx => h x (List.mem_cons_of_mem q hx)
    have hih := ih hrest
    simp only [intSumCounts]
    omega

theorem mul_self_nonneg_int (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have heq : (-x) * (-x) = x * x := by grind
    rw [← heq]
    exact Int.mul_nonneg hnx hnx

theorem intSumSqCounts_nonneg (ns : List Int) : 0 ≤ intSumSqCounts ns := by
  induction ns with
  | nil => simp [intSumSqCounts]
  | cons q rest ih =>
    simp only [intSumSqCounts]
    have hsq : 0 ≤ q * q := mul_self_nonneg_int q
    omega

/-- Pointwise indicator inequality for `0 <= q`: `(if q > 0 then 1 else 0) <= q`. -/
theorem int_indicator_le_self (q : Int) (hq : 0 ≤ q) :
    (if q > 0 then (1 : Int) else 0) ≤ q := by
  split <;> omega

/-- (i-a) Sidon yield ceiling for non-negative integer counts `N_q`:
    `sum_q (if N_q > 0 then 1 else 0) <= sum_q N_q`. -/
theorem intSupportCount_le_intSumCounts (ns : List Int) (h : ∀ q ∈ ns, 0 ≤ q) :
    intSupportCount ns ≤ intSumCounts ns := by
  induction ns with
  | nil => simp [intSupportCount, intSumCounts]
  | cons q rest ih =>
    have hq : 0 ≤ q := h q (List.mem_cons_self ..)
    have hrest : ∀ x ∈ rest, 0 ≤ x := fun x hx => h x (List.mem_cons_of_mem q hx)
    have h0 := int_indicator_le_self q hq
    have hih := ih hrest
    simp only [intSupportCount, intSumCounts]
    omega

/-- Support count never exceeds ambient domain size `ns.length`. -/
theorem intSupportCount_le_length (ns : List Int) :
    intSupportCount ns ≤ (ns.length : Int) := by
  induction ns with
  | nil => simp [intSupportCount]
  | cons q rest ih =>
    simp only [intSupportCount, List.length_cons]
    split <;> omega

/-- (i-b) Exact Sidon `B_m` saturation condition for non-negative integer counts `N_q`:
    `sum_q (if N_q > 0 then 1 else 0) = sum_q N_q` iff `forall q, N_q <= 1`. -/
theorem intSupportCount_eq_intSumCounts_iff_sidon (ns : List Int) (h : ∀ q ∈ ns, 0 ≤ q) :
    intSupportCount ns = intSumCounts ns ↔ ∀ q ∈ ns, q ≤ 1 := by
  induction ns with
  | nil =>
    simp [intSupportCount, intSumCounts]
  | cons q rest ih =>
    have hq : 0 ≤ q := h q (List.mem_cons_self ..)
    have hrest : ∀ x ∈ rest, 0 ≤ x := fun x hx => h x (List.mem_cons_of_mem q hx)
    have h0 := int_indicator_le_self q hq
    have hrest_le := intSupportCount_le_intSumCounts rest hrest
    have hih := ih hrest
    simp only [intSupportCount, intSumCounts, List.mem_cons]
    constructor
    · intro heq
      have hq_ind : (if q > 0 then (1 : Int) else 0) = q := by omega
      have hrest_eq : intSupportCount rest = intSumCounts rest := by omega
      have hq1 : q ≤ 1 := by
        revert hq_ind
        split <;> omega
      intro m hm
      cases hm with
      | inl hmq =>
        subst hmq
        exact hq1
      | inr hmrest =>
        exact hih.mp hrest_eq m hmrest
    · intro hall
      have hq1 : q ≤ 1 := hall q (Or.inl rfl)
      have hrest1 : ∀ m ∈ rest, m ≤ 1 := fun m hm => hall m (Or.inr hm)
      have hrest_eq : intSupportCount rest = intSumCounts rest := hih.mpr hrest1
      have hq_ind : (if q > 0 then (1 : Int) else 0) = q := by
        split <;> omega
      omega

/-- Key polynomial identity behind the inductive Cauchy-Schwarz step:
    `K * ((1 + K) * (q^2 + Q) - (q + S)^2) = (K + 1) * (K * Q - S^2) + (K * q - S)^2`. -/
theorem cauchy_schwarz_step_identity (K q Q S : Int) :
    K * ((1 + K) * (q * q + Q) - (q + S) * (q + S)) =
      (K + 1) * (K * Q - S * S) + (K * q - S) * (K * q - S) := by
  grind

/-- (ii) Cauchy-Schwarz second-moment support bound for non-negative integer counts `N_q`:
    `(sum_q N_q)^2 <= (count_{N_q > 0}) * (sum_q N_q^2)`. -/
theorem intSumCounts_sq_le_intSupportCount_mul_intSumSqCounts
    (ns : List Int) (h : ∀ q ∈ ns, 0 ≤ q) :
    intSumCounts ns * intSumCounts ns ≤ intSupportCount ns * intSumSqCounts ns := by
  induction ns with
  | nil =>
    simp [intSupportCount, intSumCounts, intSumSqCounts]
  | cons q rest ih =>
    have hq : 0 ≤ q := h q (List.mem_cons_self ..)
    have hrest : ∀ x ∈ rest, 0 ≤ x := fun x hx => h x (List.mem_cons_of_mem q hx)
    have hih := ih hrest
    let S := intSumCounts rest
    let K := intSupportCount rest
    let Q := intSumSqCounts rest
    have hK_nn : 0 ≤ K := intSupportCount_nonneg rest
    have hS_nn : 0 ≤ S := intSumCounts_nonneg rest hrest
    have hQ_nn : 0 ≤ Q := intSumSqCounts_nonneg rest
    by_cases hq_pos : q > 0
    · simp only [intSupportCount, intSumCounts, intSumSqCounts, hq_pos, ↓reduceIte]
      change (q + S) * (q + S) ≤ (1 + K) * (q * q + Q)
      by_cases hK_zero : K = 0
      · have hih0 : S * S ≤ 0 := by
          have : S * S ≤ K * Q := hih
          rw [hK_zero, Int.zero_mul] at this
          exact this
        have hS_sq_nn : 0 ≤ S * S := mul_self_nonneg_int S
        have hS_sq0 : S * S = 0 := by omega
        have hS0 : S = 0 := by
          rcases Int.mul_eq_zero.mp hS_sq0 with h0 | h0 <;> exact h0
        rw [hK_zero, hS0]
        have h1 : (q + 0) * (q + 0) = q * q := by grind
        have h2 : (1 + (0 : Int)) * (q * q + Q) = q * q + Q := by grind
        omega
      · have hK_pos : 0 < K := by omega
        have hdiff_nn : 0 ≤ K * Q - S * S := by
          have : S * S ≤ K * Q := hih
          omega
        have hterm1 : 0 ≤ (K + 1) * (K * Q - S * S) :=
          Int.mul_nonneg (by omega) hdiff_nn
        have hterm2 : 0 ≤ (K * q - S) * (K * q - S) :=
          mul_self_nonneg_int (K * q - S)
        have hprod_nn : 0 ≤ K * ((1 + K) * (q * q + Q) - (q + S) * (q + S)) := by
          rw [cauchy_schwarz_step_identity]
          omega
        have hinner_nn : 0 ≤ (1 + K) * (q * q + Q) - (q + S) * (q + S) := by
          by_cases hnn : 0 ≤ (1 + K) * (q * q + Q) - (q + S) * (q + S)
          · exact hnn
          · have hlt : (1 + K) * (q * q + Q) - (q + S) * (q + S) < 0 := by omega
            have hmul_neg : K * ((1 + K) * (q * q + Q) - (q + S) * (q + S)) < 0 :=
              Int.mul_neg_of_pos_of_neg hK_pos hlt
            omega
        omega
    · have hq0 : q = 0 := by omega
      subst hq0
      simp only [intSupportCount, intSumCounts, intSumSqCounts, hq_pos, ↓reduceIte,
        Int.zero_add, Int.zero_mul]
      exact hih

/-! ## Part 2: Natural-number multiplicity distributions (`List Nat`) -/

/-- Support size `sum_q (if N_q > 0 then 1 else 0)` over `List Nat`. -/
def supportCount : List Nat → Nat
  | [] => 0
  | n :: rest => (if n > 0 then 1 else 0) + supportCount rest

/-- Total decomposition count `sum_q N_q` over `List Nat`. -/
def sumCounts : List Nat → Nat
  | [] => 0
  | n :: rest => n + sumCounts rest

/-- Second moment `sum_q N_q^2` over `List Nat`. -/
def sumSqCounts : List Nat → Nat
  | [] => 0
  | n :: rest => n * n + sumSqCounts rest

abbrev natCast (n : Nat) : Int := (n : Int)

theorem map_ofNat_nonneg (ns : List Nat) : ∀ q ∈ ns.map natCast, (0 : Int) ≤ q := by
  intro q hq
  rcases List.mem_map.mp hq with ⟨n, _, rfl⟩
  simp only [natCast]
  omega

theorem intSupportCount_map_ofNat (ns : List Nat) :
    intSupportCount (ns.map natCast) = (supportCount ns : Int) := by
  induction ns with
  | nil => rfl
  | cons n rest ih =>
    simp only [List.map_cons, natCast, intSupportCount, supportCount, ih]
    split <;> split <;> omega

theorem intSumCounts_map_ofNat (ns : List Nat) :
    intSumCounts (ns.map natCast) = (sumCounts ns : Int) := by
  induction ns with
  | nil => rfl
  | cons n rest ih =>
    simp only [List.map_cons, natCast, intSumCounts, sumCounts, ih]
    omega

theorem intSumSqCounts_map_ofNat (ns : List Nat) :
    intSumSqCounts (ns.map natCast) = (sumSqCounts ns : Int) := by
  induction ns with
  | nil => rfl
  | cons n rest ih =>
    simp only [List.map_cons, natCast, intSumSqCounts, sumSqCounts, ih]
    have hmul : (n : Int) * (n : Int) = ((n * n : Nat) : Int) := by grind
    omega

/-- (i-a, Nat) `sum_q (if N_q > 0 then 1 else 0) <= sum_q N_q`. -/
theorem supportCount_le_sumCounts (ns : List Nat) :
    supportCount ns ≤ sumCounts ns := by
  have h := intSupportCount_le_intSumCounts (ns.map natCast) (map_ofNat_nonneg ns)
  rw [intSupportCount_map_ofNat, intSumCounts_map_ofNat] at h
  omega

/-- (i-b, Nat) `sum_q (if N_q > 0 then 1 else 0) = sum_q N_q` iff `forall q, N_q <= 1`. -/
theorem supportCount_eq_sumCounts_iff_sidon (ns : List Nat) :
    supportCount ns = sumCounts ns ↔ ∀ n ∈ ns, n ≤ 1 := by
  have h := intSupportCount_eq_intSumCounts_iff_sidon (ns.map natCast) (map_ofNat_nonneg ns)
  rw [intSupportCount_map_ofNat, intSumCounts_map_ofNat] at h
  constructor
  · intro heq n hn
    have heq_int : (supportCount ns : Int) = (sumCounts ns : Int) := by omega
    have hmem : natCast n ∈ ns.map natCast := List.mem_map_of_mem hn
    have h1 : (n : Int) ≤ 1 := h.mp heq_int (natCast n) hmem
    omega
  · intro hall
    have hall_int : ∀ q ∈ ns.map natCast, q ≤ 1 := by
      intro q hq
      rcases List.mem_map.mp hq with ⟨n, hn, rfl⟩
      have hn1 : n ≤ 1 := hall n hn
      simp only [natCast]
      omega
    have heq_int : (supportCount ns : Int) = (sumCounts ns : Int) := h.mpr hall_int
    omega

/-- (ii, Nat) `(sum_q N_q)^2 <= (count_{N_q > 0}) * (sum_q N_q^2)`. -/
theorem sumCounts_sq_le_supportCount_mul_sumSqCounts (ns : List Nat) :
    sumCounts ns * sumCounts ns ≤ supportCount ns * sumSqCounts ns := by
  have h := intSumCounts_sq_le_intSupportCount_mul_intSumSqCounts
    (ns.map natCast) (map_ofNat_nonneg ns)
  rw [intSupportCount_map_ofNat, intSumCounts_map_ofNat, intSumSqCounts_map_ofNat] at h
  have h1 : (sumCounts ns : Int) * (sumCounts ns : Int) =
      ((sumCounts ns * sumCounts ns : Nat) : Int) := by grind
  have h2 : (supportCount ns : Int) * (sumSqCounts ns : Int) =
      ((supportCount ns * sumSqCounts ns : Nat) : Int) := by grind
  rw [h1, h2] at h
  omega

#print axioms intSupportCount_le_intSumCounts
#print axioms intSupportCount_eq_intSumCounts_iff_sidon
#print axioms intSumCounts_sq_le_intSupportCount_mul_intSumSqCounts
#print axioms supportCount_le_sumCounts
#print axioms supportCount_eq_sumCounts_iff_sidon
#print axioms sumCounts_sq_le_supportCount_mul_sumSqCounts

end SidonCeiling
