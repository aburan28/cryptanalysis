import Mathlib

open scoped BigOperators


namespace TraceTensorGate

variable {ι κ σ K : Type*} [Field K]

/-- If each row has a private column where every other row vanishes, the rows
are linearly independent.  This is the rank form used by the Dickson trace
horizontal rows: their supports are disjoint three-column orbits. -/
theorem linearIndependent_of_private_column [Fintype κ] [DecidableEq κ]
    (v : κ → ι → K) (p : κ → ι)
    (hprivate : ∀ i, v i (p i) ≠ 0)
    (hother : ∀ i j, i ≠ j → v j (p i) = 0) :
    LinearIndependent K v := by
  rw [Fintype.linearIndependent_iffₛ]
  intro f g hfg i
  have h := congr_fun hfg (p i)
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul] at h
  have hl : ∑ x, f x * v x (p i) = f i * v i (p i) := by
    rw [Finset.sum_eq_single i]
    · intro j _ hji
      rw [hother i j (Ne.symm hji), mul_zero]
    · intro hnot
      exact (hnot (Finset.mem_univ i)).elim
  have hr : ∑ x, g x * v x (p i) = g i * v i (p i) := by
    rw [Finset.sum_eq_single i]
    · intro j _ hji
      rw [hother i j (Ne.symm hji), mul_zero]
    · intro hnot
      exact (hnot (Finset.mem_univ i)).elim
  rw [hl, hr] at h
  exact mul_right_cancel₀ (hprivate i) h

/-- Block separation lemma.  Suppose every spanning row `v i` is supported in
one block `b i`, distinct rows live in distinct blocks, and each row occupies
at least two distinct columns of its block.  Then a nonzero vector `w` that
meets every block in at most one nonzero column is outside the span.

This is exactly the Dickson support argument: a seven-term row taking at most
one column from each trace orbit cannot be a linear combination of the free
horizontal orbit rows, each of which occupies two or three columns of its own
orbit. -/
theorem not_mem_span_of_block_separated [Fintype κ] [DecidableEq κ]
    (b : ι → σ) (br : κ → σ) (v : κ → ι → K) (w : ι → K)
    (hb : Function.Injective br)
    (hsupp : ∀ i j, v i j ≠ 0 → b j = br i)
    (h2 : ∀ i, ∃ j j', j ≠ j' ∧ v i j ≠ 0 ∧ v i j' ≠ 0)
    (hw : ∀ j j', j ≠ j' → w j ≠ 0 → w j' ≠ 0 → b j ≠ b j')
    (hw0 : w ≠ 0) :
    w ∉ Submodule.span K (Set.range v) := by
  intro hmem
  obtain ⟨c, hc⟩ := (Submodule.mem_span_range_iff_exists_fun K).mp hmem
  have hcoeff : ∀ j, (∑ i, c i * v i j) = w j := by
    intro j
    have := congr_fun hc j
    simpa [Finset.sum_apply, Pi.smul_apply, smul_eq_mul] using this
  obtain ⟨j0, hj0⟩ : ∃ j, w j ≠ 0 := by
    by_contra h
    push Not at h
    exact hw0 (funext h)
  rcases em (∃ i, br i = b j0) with ⟨i0, hi0⟩ | hnone
  · -- some spanning row shares the block of `j0`
    have hsingle : ∀ i, i ≠ i0 → v i j0 = 0 := by
      intro i hi
      by_contra hvi
      have hbji : b j0 = br i := hsupp i j0 hvi
      have : br i = br i0 := (hbji.symm).trans hi0.symm
      exact hi (hb this)
    have hsum0 : (∑ i, c i * v i j0) = c i0 * v i0 j0 := by
      rw [Finset.sum_eq_single i0]
      · intro i _ hi
        rw [hsingle i hi, mul_zero]
      · intro hnot
        exact (hnot (Finset.mem_univ i0)).elim
    have hwj0 : w j0 = c i0 * v i0 j0 := by
      rw [← hcoeff j0, hsum0]
    have hci0 : c i0 ≠ 0 := by
      intro hc0
      rw [hc0, zero_mul] at hwj0
      exact hj0 hwj0
    have hvi0 : v i0 j0 ≠ 0 := by
      intro hv
      rw [hv, mul_zero] at hwj0
      exact hj0 hwj0
    obtain ⟨a, a', haa, hva, hva'⟩ := h2 i0
    obtain ⟨j1, hj1ne, hvj1⟩ : ∃ j1, j1 ≠ j0 ∧ v i0 j1 ≠ 0 := by
      by_cases haj : a = j0
      · refine ⟨a', ?_, hva'⟩
        intro h
        exact haa (haj.trans h.symm)
      · exact ⟨a, haj, hva⟩
    have hsingle1 : ∀ i, i ≠ i0 → v i j1 = 0 := by
      intro i hi
      by_contra hvi
      have hbji : b j1 = br i := hsupp i j1 hvi
      have hbj1 : b j1 = br i0 := hsupp i0 j1 hvj1
      have : br i = br i0 := (hbji.symm).trans hbj1
      exact hi (hb this)
    have hsum1 : (∑ i, c i * v i j1) = c i0 * v i0 j1 := by
      rw [Finset.sum_eq_single i0]
      · intro i _ hi
        rw [hsingle1 i hi, mul_zero]
      · intro hnot
        exact (hnot (Finset.mem_univ i0)).elim
    have hwj1 : w j1 ≠ 0 := by
      rw [← hcoeff j1, hsum1]
      exact mul_ne_zero hci0 hvj1
    have hbj0j1 : b j0 = b j1 := by
      rw [hsupp i0 j1 hvj1, hi0]
    exact (hw j0 j1 (Ne.symm hj1ne) hj0 hwj1) hbj0j1
  · -- no spanning row shares the block of `j0`
    have hzero : ∀ i, v i j0 = 0 := by
      intro i
      by_contra hvi
      exact hnone ⟨i, (hsupp i j0 hvi).symm⟩
    have hsum0 : (∑ i, c i * v i j0) = 0 := by
      apply Finset.sum_eq_zero
      intro i _
      rw [hzero i, mul_zero]
    have : w j0 = 0 := by rw [← hcoeff j0, hsum0]
    exact hj0 this

/-- The exact M61 `mu_8190` trace base: 2,092 liftable columns, 698 free
horizontal rows, and 1,393 remaining rank dimensions to the `B - 1` target. -/
example : (698 : ℕ) < 2092 := by norm_num
example : 2092 - 1 - 698 = 1393 := by norm_num

/-- Necessary beta gate for an explicit-factor-base tensor contraction:
`beta = alpha / (2 - alpha)` and `alpha < 1/2` force `beta < 1/3`. -/
theorem tensor_beta_gate {α β : ℝ} (hα0 : 0 < α) (hα : α < 1 / 2)
    (hβ : β = α / (2 - α)) : β < 1 / 3 := by
  rw [hβ]
  have hden : (0 : ℝ) < 2 - α := by linarith
  rw [div_lt_iff₀ hden]
  nlinarith

/-- Six-term row budget: with a factor base `B = p^(1/5)` and a quadratic
witness locator, the total work is `B^2 = p^(2/5)`.  This is an arithmetic
statement about the target, not a proof that the locator exists. -/
theorem six_term_budget {p B : ℝ} (hp : 0 < p) (hB : B = p ^ ((1 : ℝ) / 5)) :
    B ^ 2 = p ^ ((2 : ℝ) / 5) := by
  rw [hB, ← Real.rpow_natCast, ← Real.rpow_mul hp.le]
  norm_num

/-- Seven-term row budget: `B = p^(1/6)` with a quadratic locator gives
`p^(1/3)`; the known 3+4 meet-in-the-middle locator instead costs `B^4`. -/
theorem seven_term_budget {p B : ℝ} (hp : 0 < p) (hB : B = p ^ ((1 : ℝ) / 6)) :
    B ^ 2 = p ^ ((1 : ℝ) / 3) ∧ B ^ 4 = p ^ ((2 : ℝ) / 3) := by
  constructor
  · rw [hB, ← Real.rpow_natCast, ← Real.rpow_mul hp.le]
    norm_num
  · rw [hB, ← Real.rpow_natCast, ← Real.rpow_mul hp.le]
    norm_num

/-- Relation-term exponent for an `m`-term relation at `B = p^(1/(m-1))`
with a `B^c` oracle: `1 + (c - (m-1))/(m-1) = c/(m-1)`. -/
theorem relation_term_exponent {m : ℕ} (hm : 1 < m) {c : ℝ} :
    (1 : ℝ) + (c - ((m : ℝ) - 1)) / ((m : ℝ) - 1) = c / ((m : ℝ) - 1) := by
  have hm1 : (1 : ℝ) < (m : ℝ) := by exact_mod_cast hm
  have h : ((m : ℝ) - 1) ≠ 0 := by linarith
  field_simp
  ring

/-- Six-term IC cost gate.  If a decomposition oracle costs `B^c` and the
six-term relation supply uses `B = p^(1/5)`, the relation term is `p^(c/5)`
and the `B^2` linear-algebra term is `p^(2/5)`.  A `p^(2/5)` total bound
therefore requires `c <= 2`.  The Dec-2026 sparse PKM measurements give
`c ~= 4.73` for `m = 6` (`(6,2) -> (6,3)`), so the measured relation-term
exponent is about `0.95`, not `0.4`. -/
theorem m6_six_term_cost_gate {c : ℝ} : c / 5 ≤ (2 : ℝ) / 5 ↔ c ≤ 2 := by
  constructor <;> intro h <;> linarith

/-- Numeric check of the measured `m=6` gap: `c ~= 4.73` gives total
exponent `~= 0.946`, above the `2/5` target. -/
example : (4.73 : ℝ) / 5 > 2 / 5 := by norm_num

end TraceTensorGate
