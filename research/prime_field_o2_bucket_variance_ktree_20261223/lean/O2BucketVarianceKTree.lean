/-
  O2BucketVarianceKTree.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  PRIME-O2-BUCKET-VARIANCE-KTREE-20261223 (unblocking and closing
  LEAD-EXO-four-list-ktree-join, H-ECDLP-2ade73, and IDEA-20260904-f7d47d):

  (a) Exact O2 Relative Bucket Variance & Orthogonal Pythagorean Second-Moment Identities:
      - `∑_c q_c * (π_c - δ)^2 = ∑_c q_c * π_c^2 - δ^2` whenever `∑_c q_c = 1` and
        `∑_c q_c * π_c = δ`.
      - `δ^2 * W = ∑_c q_c * (π_c - δ)^2` for `W = ∑_c q_c * (π_c / δ - 1)^2` (`δ ≠ 0`).
      - Pythagorean uniform-excess decomposition:
        `V_unif = ∑_c q_c * (M * π_c - 1)^2 = (M * δ - 1)^2 + (M * δ)^2 * W`.
      - Explicit observation collision on `δ` (`IDEA-20260904-f7d47d`): distinct bucket profiles
        sharing identical `(∑ q_c = 1, δ)` with strictly separated second moments (`0 < e^2`).

  (b) Cauchy-Schwarz / Pointwise Selected-Bucket Excess Bounds:
      - For any bucket `(q_c, π_c)` in a nonnegatively weighted alphabet,
        `q_c * (π_c - δ)^2 ≤ ∑_b q_b * (π_b - δ)^2`.
      - For `0 < q_min ≤ q_c` and `δ ≠ 0`, `(π_c - δ)^2 * q_min ≤ δ^2 * W`.
      - Selected-bucket gain upper bound: whenever `S ≥ 0` satisfies `W ≤ q_min * S^2`
        (i.e. `S ≥ √(W / q_min)`), `M * π_c ≤ M * δ * (1 + S)` (`G ≤ G_CS`), recovering
        Lemma 5 (`M * π_c = M * δ`) identically at the baseline slice `W = 0`.

  (c) Exact Character / Homomorphism & Quasigroup Obstructions on Prime-Order `E(F_p)`:
      - Every additive homomorphism `φ : Z/NZ → Z/MZ` satisfies `φ(0) = 0`,
        `φ((k * x) % N) = (k * φ(x)) % M`, and `M ∣ N * φ(x)`.
      - When `Nat.Coprime N M`, `Hom(Z/NZ, Z/MZ) = {0}` (`∀ x, φ x = 0`).
      - When `N` is prime and `1 < M < N`, `Nat.Coprime N M` holds and no nontrivial exact
        additive sum-compatible filter exists on a prime-order cyclic group of order `N`.
      - Theorem C core: any surjective exact combiner `h(x + y) = f(h(x), h(y))` from an
        associative group/semigroup `(G, +)` onto `(Q, f)` forces `f` to be associative.

  (d) Wagner 4-List `j = 2` Exponent Arithmetic & Universal Retry Work Barrier:
      - `(2^2 + 16) / (16 * (2 + 1)) = 5 / 12 < 1 / 2`.
      - Second-moment closure equivalence at `M = p^{1/3}`: `(a + 1) / 3 < 1 / 2 ↔ a < 1 / 2`,
        and Weil-normalized operating-point equivalence `a_eff = 3 * gamma_MW + 1/2 < 1/2 ↔ gamma_MW < 0`
        (giving `a_eff = -1/2 < 1/2` for combinatorial `W ~ M / p`).
      - Unfiltered retry barrier `M * L ≥ S` when `L ≥ S / M`, plus the universal 4-list
        Wagner `k`-tree expected-work barrier `Work^2 ≥ 4 * M * N / G^2 ≥ 4 * N / G^2` across
        all list sizes `L > 0` and bucket counts `M ≥ 1`.
-/

namespace O2BucketVarianceKTree

open Lean.Grind

/-! ## Section 0: Core Rational Division & Positivity Helpers (Zero External Dependencies) -/

theorem rat_div_eq_iff_eq_mul {num den rhs : Rat} (hden : den ≠ 0) :
    num / den = rhs ↔ num = rhs * den := by
  constructor
  · intro h
    rw [← h]
    exact (Rat.div_mul_cancel hden).symm
  · intro h
    have hcancel : (num / den) * den = rhs * den := by
      rw [Rat.div_mul_cancel hden]
      exact h
    by_cases hpos : 0 < den
    · by_cases heq : num / den = rhs
      · exact heq
      · by_cases hlt : num / den < rhs
        · have hm := (Rat.mul_lt_mul_right hpos).mpr hlt
          grind
        · have hgt : rhs < num / den := by grind
          have hm := (Rat.mul_lt_mul_right hpos).mpr hgt
          grind
    · have hneg : 0 < -den := by grind
      by_cases heq : num / den = rhs
      · exact heq
      · by_cases hlt : num / den < rhs
        · have hd : 0 < rhs - num / den := by grind
          have hp : 0 < (rhs - num / den) * (-den) := Rat.mul_pos hd hneg
          grind
        · have hd : 0 < num / den - rhs := by grind
          have hp : 0 < (num / den - rhs) * (-den) := Rat.mul_pos hd hneg
          grind

theorem rat_div_self {d : Rat} (hd : d ≠ 0) : d / d = 1 := by
  rw [rat_div_eq_iff_eq_mul hd]
  grind

theorem rat_div_pos {num den : Rat} (hnum : 0 < num) (hden : 0 < den) :
    0 < num / den := by
  have hne : den ≠ 0 := by grind
  by_cases hpos : 0 < num / den
  · exact hpos
  · have hle : num / den ≤ 0 := by grind
    have hm := Rat.mul_le_mul_of_nonneg_right hle (by grind : 0 ≤ den)
    rw [Rat.div_mul_cancel hne] at hm
    grind

theorem rat_le_of_mul_le_mul_right {a b c : Rat} (hc : 0 < c) (h : a * c ≤ b * c) :
    a ≤ b := by
  by_cases hle : a ≤ b
  · exact hle
  · have hgt : b < a := by grind
    have hm := (Rat.mul_lt_mul_right hc).mpr hgt
    grind

/-! ## Section 1: Finite Weighted Bucket Sums & Exact O2 Variance Identities -/

def sumWeights : List (Rat × Rat) → Rat
  | [] => 0
  | (q, _) :: rest => q + sumWeights rest

def sumFirstMoment : List (Rat × Rat) → Rat
  | [] => 0
  | (q, pi) :: rest => q * pi + sumFirstMoment rest

def sumSecondMoment : List (Rat × Rat) → Rat
  | [] => 0
  | (q, pi) :: rest => q * (pi * pi) + sumSecondMoment rest

def sumCenteredVar (delta : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (q, pi) :: rest => q * ((pi - delta) * (pi - delta)) + sumCenteredVar delta rest

def sumRelativeVar (delta : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (q, pi) :: rest => q * ((pi / delta - 1) * (pi / delta - 1)) + sumRelativeVar delta rest

def sumUniformGainVar (M : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (q, pi) :: rest => q * ((M * pi - 1) * (M * pi - 1)) + sumUniformGainVar M rest

/-- Theorem 1: General unnormalized expansion of `∑_c q_c * (π_c - δ)^2` for any list. -/
theorem sumCenteredVar_expand (delta : Rat) (bs : List (Rat × Rat)) :
    sumCenteredVar delta bs =
      sumSecondMoment bs - 2 * delta * sumFirstMoment bs + (delta * delta) * sumWeights bs := by
  induction bs with
  | nil =>
    simp only [sumCenteredVar, sumSecondMoment, sumFirstMoment, sumWeights]
    grind
  | cons hd tl ih =>
    rcases hd with ⟨q, pi⟩
    simp only [sumCenteredVar, sumSecondMoment, sumFirstMoment, sumWeights, ih]
    grind

/-- Theorem 2 (Exact Variance Identity (a)): When `∑_c q_c = 1` and `∑_c q_c * π_c = δ`,
    `∑_c q_c * (π_c - δ)^2 = ∑_c q_c * π_c^2 - δ^2`. -/
theorem exact_centered_variance_identity (delta : Rat) (bs : List (Rat × Rat))
    (hq : sumWeights bs = 1) (hmu : sumFirstMoment bs = delta) :
    sumCenteredVar delta bs = sumSecondMoment bs - delta * delta := by
  rw [sumCenteredVar_expand, hq, hmu]
  grind

/-- Theorem 3: Pointwise identity `δ^2 * (π / δ - 1)^2 = (π - δ)^2` when `δ ≠ 0`. -/
theorem delta_sq_mul_rel_dev_sq {pi delta : Rat} (hd : delta ≠ 0) :
    (delta * delta) * ((pi / delta - 1) * (pi / delta - 1)) = (pi - delta) * (pi - delta) := by
  have h1 : delta * (pi / delta - 1) = pi - delta := by
    have hmul : delta * (pi / delta) = pi := by
      rw [Rat.mul_comm]
      exact Rat.div_mul_cancel hd
    grind
  calc
    (delta * delta) * ((pi / delta - 1) * (pi / delta - 1))
        = (delta * (pi / delta - 1)) * (delta * (pi / delta - 1)) := by grind
    _ = (pi - delta) * (pi - delta) := by rw [h1]

/-- Theorem 4: List-wide scaling `δ^2 * W = ∑_c q_c * (π_c - δ)^2` for `δ ≠ 0`. -/
theorem delta_sq_mul_relative_var (delta : Rat) (bs : List (Rat × Rat)) (hd : delta ≠ 0) :
    (delta * delta) * sumRelativeVar delta bs = sumCenteredVar delta bs := by
  induction bs with
  | nil =>
    simp only [sumRelativeVar, sumCenteredVar]
    grind
  | cons hd_el tl ih =>
    rcases hd_el with ⟨q, pi⟩
    simp only [sumRelativeVar, sumCenteredVar]
    have hpt := delta_sq_mul_rel_dev_sq (pi := pi) hd
    grind

/-- Theorem 5: Combined relative-variance second-moment identity
    `δ^2 * W = ∑_c q_c * π_c^2 - δ^2` when `∑ q_c = 1`, `∑ q_c * π_c = δ`, and `δ ≠ 0`. -/
theorem relative_var_second_moment_identity (delta : Rat) (bs : List (Rat × Rat))
    (hq : sumWeights bs = 1) (hmu : sumFirstMoment bs = delta) (hd : delta ≠ 0) :
    (delta * delta) * sumRelativeVar delta bs = sumSecondMoment bs - delta * delta := by
  rw [delta_sq_mul_relative_var delta bs hd, exact_centered_variance_identity delta bs hq hmu]

/-- Theorem 6: General expansion of uniform-baseline gain second moment `∑_c q_c * (M * π_c - 1)^2`. -/
theorem sumUniformGainVar_expand (M : Rat) (bs : List (Rat × Rat)) :
    sumUniformGainVar M bs =
      (M * M) * sumSecondMoment bs - 2 * M * sumFirstMoment bs + sumWeights bs := by
  induction bs with
  | nil =>
    simp only [sumUniformGainVar, sumSecondMoment, sumFirstMoment, sumWeights]
    grind
  | cons hd tl ih =>
    rcases hd with ⟨q, pi⟩
    simp only [sumUniformGainVar, sumSecondMoment, sumFirstMoment, sumWeights, ih]
    grind

/-- Theorem 7 (Orthogonal Pythagorean Second-Moment Decomposition):
    When `∑_c q_c = 1`, `∑_c q_c * π_c = δ`, and `δ ≠ 0`,
    `V_unif = ∑_c q_c * (M * π_c - 1)^2 = (M * δ - 1)^2 + (M * δ)^2 * W`. -/
theorem pythagorean_uniform_gain_decomposition (M delta : Rat) (bs : List (Rat × Rat))
    (hq : sumWeights bs = 1) (hmu : sumFirstMoment bs = delta) (hd : delta ≠ 0) :
    sumUniformGainVar M bs =
      (M * delta - 1) * (M * delta - 1) + ((M * delta) * (M * delta)) * sumRelativeVar delta bs := by
  have hrel := relative_var_second_moment_identity delta bs hq hmu hd
  rw [sumUniformGainVar_expand, hq, hmu]
  have hscale : ((M * delta) * (M * delta)) * sumRelativeVar delta bs =
      (M * M) * ((delta * delta) * sumRelativeVar delta bs) := by grind
  rw [hscale, hrel]
  grind

/-- Theorem 8 (Lemma 5 Equal-Bucket Slice): If every bucket has `π_c = δ`, then `W = 0` (`δ ≠ 0`). -/
theorem lemma5_equal_buckets_zero_W (delta : Rat) (bs : List (Rat × Rat)) (hd : delta ≠ 0)
    (heq : ∀ p ∈ bs, p.2 = delta) :
    sumRelativeVar delta bs = 0 := by
  induction bs with
  | nil => rfl
  | cons hd_el tl ih =>
    rcases hd_el with ⟨q, pi⟩
    have hpi : pi = delta := heq (q, pi) (List.mem_cons_self ..)
    have htl : sumRelativeVar delta tl = 0 :=
      ih (fun p hp => heq p (List.mem_cons_of_mem _ hp))
    simp only [sumRelativeVar, hpi, htl]
    have hdiv : delta / delta = 1 := rat_div_self hd
    rw [hdiv]
    grind

/-- Theorem 9 (Observation Collision on `δ`, `IDEA-20260904-f7d47d`):
    Two symmetric 2-bucket distributions with `q = (1/2, 1/2)` share the exact same average `δ`
    and total weight `1`, while their centered variances are `0` and `e^2 > 0` for any `e ≠ 0`. -/
theorem observation_collision_on_delta (delta e : Rat) (he : e ≠ 0) :
    let flat := [((1 : Rat) / 2, delta), ((1 : Rat) / 2, delta)]
    let split := [((1 : Rat) / 2, delta + e), ((1 : Rat) / 2, delta - e)]
    sumWeights flat = 1 ∧ sumWeights split = 1 ∧
      sumFirstMoment flat = delta ∧ sumFirstMoment split = delta ∧
      sumCenteredVar delta flat = 0 ∧ sumCenteredVar delta split = e * e ∧ 0 < e * e := by
  dsimp only
  simp only [sumWeights, sumFirstMoment, sumCenteredVar]
  have hsq : 0 < e * e := by
    by_cases hpos : 0 < e
    · exact Rat.mul_pos hpos hpos
    · have hneg : 0 < -e := by grind
      have heq : (-e) * (-e) = e * e := by grind
      rw [← heq]
      exact Rat.mul_pos hneg hneg
  refine ⟨by grind, by grind, by grind, by grind, by grind, by grind, hsq⟩

/-! ## Section 2: Cauchy-Schwarz / Pointwise Selected-Bucket Excess Bounds -/

theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Rat.mul_nonneg h h
  · have hneg : 0 ≤ -x := by grind
    have heq : (-x) * (-x) = x * x := by grind
    rw [← heq]
    exact Rat.mul_nonneg hneg hneg

/-- Theorem 10: Nonnegativity of `∑_b q_b * (π_b - δ)^2` whenever all weights `q_b ≥ 0`. -/
theorem sumCenteredVar_nonneg (delta : Rat) (bs : List (Rat × Rat))
    (hnonneg : ∀ p ∈ bs, 0 ≤ p.1) :
    0 ≤ sumCenteredVar delta bs := by
  induction bs with
  | nil =>
    simp only [sumCenteredVar]
    grind
  | cons hd tl ih =>
    rcases hd with ⟨q, pi⟩
    simp only [sumCenteredVar]
    have hq : 0 ≤ q := hnonneg (q, pi) (List.mem_cons_self ..)
    have hsq : 0 ≤ (pi - delta) * (pi - delta) := rat_sq_nonneg (pi - delta)
    have hterm : 0 ≤ q * ((pi - delta) * (pi - delta)) := Rat.mul_nonneg hq hsq
    have htl : 0 ≤ sumCenteredVar delta tl :=
      ih (fun p hp => hnonneg p (List.mem_cons_of_mem _ hp))
    grind

/-- Theorem 11 (Pointwise Bucket Bound (b.1)): For any bucket `(q_c, π_c) ∈ bs` with `∀ b ∈ bs, 0 ≤ q_b`,
    `q_c * (π_c - δ)^2 ≤ ∑_b q_b * (π_b - δ)^2`. -/
theorem pointwise_bucket_le_centered_var (delta : Rat) (bs : List (Rat × Rat))
    (hnonneg : ∀ p ∈ bs, 0 ≤ p.1) {qc pic : Rat} (hmem : (qc, pic) ∈ bs) :
    qc * ((pic - delta) * (pic - delta)) ≤ sumCenteredVar delta bs := by
  induction bs with
  | nil => cases hmem
  | cons hd tl ih =>
    rcases hd with ⟨q, pi⟩
    simp only [sumCenteredVar]
    rcases List.mem_cons.mp hmem with hhead | htail
    · cases hhead
      have htl : 0 ≤ sumCenteredVar delta tl :=
        sumCenteredVar_nonneg delta tl (fun p hp => hnonneg p (List.mem_cons_of_mem _ hp))
      grind
    · have hq : 0 ≤ q := hnonneg (q, pi) (List.mem_cons_self ..)
      have hterm : 0 ≤ q * ((pi - delta) * (pi - delta)) :=
        Rat.mul_nonneg hq (rat_sq_nonneg (pi - delta))
      have hrec := ih (fun p hp => hnonneg p (List.mem_cons_of_mem _ hp)) htail
      grind

/-- Theorem 12 (Pointwise Minimum-Weight Variance Bound (b.2)):
    For any bucket `(q_c, π_c) ∈ bs` with `q_min ≤ q_c`, `∀ b ∈ bs, 0 ≤ q_b`, and `δ ≠ 0`,
    `(π_c - δ)^2 * q_min ≤ δ^2 * W`. -/
theorem pointwise_excess_qmin_le_delta_sq_W (delta qmin : Rat) (bs : List (Rat × Rat))
    (hnonneg : ∀ p ∈ bs, 0 ≤ p.1) (hd : delta ≠ 0)
    {qc pic : Rat} (hmem : (qc, pic) ∈ bs) (hqmin : qmin ≤ qc) :
    ((pic - delta) * (pic - delta)) * qmin ≤ (delta * delta) * sumRelativeVar delta bs := by
  rw [delta_sq_mul_relative_var delta bs hd]
  have h1 := pointwise_bucket_le_centered_var delta bs hnonneg hmem
  have hsq : 0 ≤ (pic - delta) * (pic - delta) := rat_sq_nonneg (pic - delta)
  have h2 : (qc - qmin) * ((pic - delta) * (pic - delta)) ≥ 0 :=
    Rat.mul_nonneg (by grind) hsq
  grind

theorem rat_le_of_sq_le_sq {a b : Rat} (hb : 0 ≤ b) (hsq : a * a ≤ b * b) : a ≤ b := by
  by_cases hle : a ≤ b
  · exact hle
  · have hgt : b < a := by grind
    have hdiff : 0 < (a - b) * (a + b) := Rat.mul_pos (by grind) (by grind)
    have hexp : (a - b) * (a + b) = a * a - b * b := by grind
    grind

/-- Theorem 13 (Cauchy-Schwarz Selected-Bucket Gain Bound `G ≤ G_CS`):
    Let `M > 0, δ > 0, q_min > 0`, and let `S ≥ 0` satisfy `sumRelativeVar δ bs ≤ q_min * (S * S)`
    (i.e. `S ≥ √(W / q_min)`). Then every bucket `(q_c, π_c) ∈ bs` with `q_min ≤ q_c` satisfies
    `M * π_c ≤ M * δ * (1 + S)`. -/
theorem selected_bucket_gain_le_cs_bound (M delta qmin S : Rat) (bs : List (Rat × Rat))
    (hM : 0 < M) (hdelta : 0 < delta) (hqmin_pos : 0 < qmin) (hS : 0 ≤ S)
    (hnonneg : ∀ p ∈ bs, 0 ≤ p.1)
    (hCS : sumRelativeVar delta bs ≤ qmin * (S * S))
    {qc pic : Rat} (hmem : (qc, pic) ∈ bs) (hqmin : qmin ≤ qc) :
    M * pic ≤ M * delta * (1 + S) := by
  have hd_ne : delta ≠ 0 := by grind
  have hpt := pointwise_excess_qmin_le_delta_sq_W delta qmin bs hnonneg hd_ne hmem hqmin
  have hdsq_pos : 0 ≤ delta * delta := rat_sq_nonneg delta
  have hmul_cs : (delta * delta) * sumRelativeVar delta bs ≤
      (delta * delta) * (qmin * (S * S)) :=
    Rat.mul_le_mul_of_nonneg_left hCS hdsq_pos
  have hcomb : ((pic - delta) * (pic - delta)) * qmin ≤ ((delta * S) * (delta * S)) * qmin := by
    grind
  have hcancel : (pic - delta) * (pic - delta) ≤ (delta * S) * (delta * S) :=
    rat_le_of_mul_le_mul_right hqmin_pos hcomb
  have hlin : pic - delta ≤ delta * S :=
    rat_le_of_sq_le_sq (Rat.mul_nonneg (by grind) hS) hcancel
  have hpic : pic ≤ delta * (1 + S) := by grind
  have hMpic : M * pic ≤ M * (delta * (1 + S)) :=
    Rat.mul_le_mul_of_nonneg_left hpic (by grind : 0 ≤ M)
  grind

/-- Theorem 14 (Baseline Embedding `W = 0 => M * π_c = M * δ`):
    When `W = 0` and `0 < q_min ≤ q_c`, every bucket in `bs` satisfies `M * π_c = M * δ`. -/
theorem baseline_W_zero_recovers_lemma5 (M delta qmin : Rat) (bs : List (Rat × Rat))
    (hqmin_pos : 0 < qmin) (hnonneg : ∀ p ∈ bs, 0 ≤ p.1) (hd : delta ≠ 0)
    (hW0 : sumRelativeVar delta bs = 0)
    {qc pic : Rat} (hmem : (qc, pic) ∈ bs) (hqmin : qmin ≤ qc) :
    M * pic = M * delta := by
  have hpt := pointwise_excess_qmin_le_delta_sq_W delta qmin bs hnonneg hd hmem hqmin
  rw [hW0] at hpt
  have hge : 0 ≤ ((pic - delta) * (pic - delta)) * qmin :=
    Rat.mul_nonneg (rat_sq_nonneg (pic - delta)) (by grind)
  have heq0 : ((pic - delta) * (pic - delta)) * qmin = 0 := by grind
  have hdiff0 : pic - delta = 0 := by
    by_cases hzero : pic - delta = 0
    · exact hzero
    · have hpos : 0 < (pic - delta) * (pic - delta) := by
        by_cases hp : 0 < pic - delta
        · exact Rat.mul_pos hp hp
        · have hn : 0 < -(pic - delta) := by grind
          have hsqeq : (-(pic - delta)) * (-(pic - delta)) = (pic - delta) * (pic - delta) := by grind
          rw [← hsqeq]
          exact Rat.mul_pos hn hn
      have hmpos : 0 < ((pic - delta) * (pic - delta)) * qmin := Rat.mul_pos hpos hqmin_pos
      grind
  have hpi : pic = delta := by grind
  rw [hpi]

/-! ## Section 3: Exact Character / Homomorphism & Quasigroup Obstruction on Prime-Order `E(F_p)` -/

structure ZModAddHom (N M : Nat) where
  toFun : Nat → Nat
  per_N : ∀ x, toFun (x % N) = toFun x
  lt_M  : ∀ x, toFun x < M
  map_add_mod : ∀ x y, toFun ((x + y) % N) = (toFun x + toFun y) % M

/-- Theorem 15: Every `φ : ZModAddHom N M` (`M > 0`) maps `0 ↦ 0`. -/
theorem zmod_hom_map_zero {N M : Nat} (φ : ZModAddHom N M) : φ.toFun 0 = 0 := by
  have h0 : φ.toFun ((0 + 0) % N) = (φ.toFun 0 + φ.toFun 0) % M := φ.map_add_mod 0 0
  have hmod0 : (0 + 0) % N = 0 := Nat.zero_mod N
  rw [hmod0] at h0
  have hlt : φ.toFun 0 < M := φ.lt_M 0
  by_cases hsum : φ.toFun 0 + φ.toFun 0 < M
  · have hm : (φ.toFun 0 + φ.toFun 0) % M = φ.toFun 0 + φ.toFun 0 := Nat.mod_eq_of_lt hsum
    omega
  · have hlt2 : φ.toFun 0 + φ.toFun 0 - M < M := by omega
    have heq_sub : φ.toFun 0 + φ.toFun 0 = M + (φ.toFun 0 + φ.toFun 0 - M) := by omega
    have hm1 : (M + (φ.toFun 0 + φ.toFun 0 - M)) % M = φ.toFun 0 + φ.toFun 0 - M := by
      rw [Nat.add_mod_left, Nat.mod_eq_of_lt hlt2]
    have hm2 : (φ.toFun 0 + φ.toFun 0) % M = (M + (φ.toFun 0 + φ.toFun 0 - M)) % M :=
      congrArg (· % M) heq_sub
    have hm : (φ.toFun 0 + φ.toFun 0) % M = φ.toFun 0 + φ.toFun 0 - M :=
      Eq.trans hm2 hm1
    omega

/-- Theorem 16: Scalar multiplication compatibility `φ((k * x) % N) = (k * φ(x)) % M`. -/
theorem zmod_hom_map_nsmul {N M : Nat} (φ : ZModAddHom N M) (k x : Nat) :
    φ.toFun ((k * x) % N) = (k * φ.toFun x) % M := by
  induction k with
  | zero =>
    simp [Nat.zero_mod, zmod_hom_map_zero]
  | succ n ih =>
    have hstep : (n + 1) * x = x + n * x := by
      rw [Nat.succ_mul, Nat.add_comm]
    have hmod_add : (x + n * x) % N = (x + (n * x) % N) % N := by
      rw [Nat.add_mod x (n * x) N, Nat.add_mod x ((n * x) % N) N, Nat.mod_mod]
    have hmul_rhs : (n + 1) * φ.toFun x = φ.toFun x + n * φ.toFun x := by
      rw [Nat.succ_mul, Nat.add_comm]
    have hmod_rhs : (φ.toFun x + (n * φ.toFun x) % M) % M = (φ.toFun x + n * φ.toFun x) % M := by
      rw [Nat.add_mod (φ.toFun x) ((n * φ.toFun x) % M) M,
          Nat.add_mod (φ.toFun x) (n * φ.toFun x) M, Nat.mod_mod]
    rw [hstep, hmod_add, φ.map_add_mod, ih, hmod_rhs, ← hmul_rhs]

/-- Theorem 17: Group order annihilation `M ∣ N * φ(x)` for every `x`. -/
theorem zmod_hom_order_dvd {N M : Nat} (φ : ZModAddHom N M) (x : Nat) :
    M ∣ N * φ.toFun x := by
  have h := zmod_hom_map_nsmul φ N x
  have hN0 : (N * x) % N = 0 := Nat.mul_mod_right N x
  rw [hN0, zmod_hom_map_zero] at h
  exact Nat.dvd_of_mod_eq_zero h.symm

/-- Theorem 18 (Exact Coprime Homomorphism Obstruction (c)):
    When `Nat.Coprime N M`, `Hom(Z/NZ, Z/MZ) = {0}` (`∀ x, φ(x) = 0`). -/
theorem zmod_hom_trivial_of_coprime {N M : Nat} (hcop : Nat.Coprime N M)
    (φ : ZModAddHom N M) (x : Nat) :
    φ.toFun x = 0 := by
  have hdvd : M ∣ N * φ.toFun x := zmod_hom_order_dvd φ x
  have hcop_symm : Nat.Coprime M N := hcop.symm
  have hdvd_val : M ∣ φ.toFun x := hcop_symm.dvd_of_dvd_mul_left hdvd
  have hlt : φ.toFun x < M := φ.lt_M x
  by_cases hz : φ.toFun x = 0
  · exact hz
  · have hpos : 0 < φ.toFun x := Nat.pos_of_ne_zero hz
    have hge : M ≤ φ.toFun x := Nat.le_of_dvd hpos hdvd_val
    omega

theorem coprime_of_prime_gt {p M : Nat}
    (_hp_gt1 : 1 < p) (hprime : ∀ d, d ∣ p → d = 1 ∨ d = p)
    (_hM_gt1 : 1 < M) (hM_lt : M < p) :
    Nat.Coprime p M := by
  unfold Nat.Coprime
  have hdvd_p : Nat.gcd p M ∣ p := Nat.gcd_dvd_left p M
  have hdvd_M : Nat.gcd p M ∣ M := Nat.gcd_dvd_right p M
  rcases hprime (Nat.gcd p M) hdvd_p with h1 | hp_eq
  · exact h1
  · rw [hp_eq] at hdvd_M
    have hM_pos : 0 < M := by omega
    have hle : p ≤ M := Nat.le_of_dvd hM_pos hdvd_M
    omega

/-- Theorem 19 (Prime-Order `E(F_p)` Exact Filter Obstruction):
    On any cyclic group of prime order `N` with `1 < M < N`, every exact additive
    sum-compatible filter `φ : ZModAddHom N M` is identically `0`. -/
theorem prime_order_no_nontrivial_exact_hom {N M : Nat}
    (hN_gt1 : 1 < N) (hN_prime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hM_gt1 : 1 < M) (hM_lt : M < N)
    (φ : ZModAddHom N M) (x : Nat) :
    φ.toFun x = 0 :=
  zmod_hom_trivial_of_coprime (coprime_of_prime_gt hN_gt1 hN_prime hM_gt1 hM_lt) φ x

/-- Theorem 20 (Theorem C Core — Surjective Exact Sum-Compatibility Forces Associativity of `f`):
    If `opG : G → G → G` is associative and `h : G → Q` is surjective onto `Q` satisfying
    `h (opG x y) = f (h x) (h y)` for all `x, y : G`, then the combiner `f : Q → Q → Q`
    is associative across all `a, b, c : Q`. -/
theorem theorem_c_exact_combiner_associative {G Q : Type}
    (opG : G → G → G) (hassoc : ∀ x y z : G, opG (opG x y) z = opG x (opG y z))
    (h : G → Q) (f : Q → Q → Q)
    (hsurj : ∀ q : Q, ∃ x : G, h x = q)
    (hcompat : ∀ x y : G, h (opG x y) = f (h x) (h y))
    (a b c : Q) :
    f (f a b) c = f a (f b c) := by
  rcases hsurj a with ⟨x, rfl⟩
  rcases hsurj b with ⟨y, rfl⟩
  rcases hsurj c with ⟨z, rfl⟩
  rw [← hcompat x y, ← hcompat (opG x y) z, hassoc x y z, hcompat x (opG y z), hcompat y z]

/-! ## Section 4: Wagner 4-List `j = 2` Exponent Arithmetic & Universal Retry Work Barrier -/

theorem rat_div_lt_iff {num den rhs : Rat} (hden : 0 < den) :
    num / den < rhs ↔ num < rhs * den := by
  have hne : den ≠ 0 := by grind
  constructor
  · intro h
    have hmul := (Rat.mul_lt_mul_right hden).mpr h
    rw [Rat.div_mul_cancel hne] at hmul
    exact hmul
  · intro h
    have hcancel : (num / den) * den = num := Rat.div_mul_cancel hne
    rw [← hcancel] at h
    exact (Rat.mul_lt_mul_right hden).mp h

/-- Theorem 21 (Wagner `j = 2, m = 16` Relation Exponent Arithmetic (d.1)):
    `(2^2 + 16) / (16 * (2 + 1)) = 5 / 12` and `5 / 12 < 1 / 2`. -/
theorem wagner_j2_m16_exponent_lt_half :
    ((4 + 16 : Rat) / (16 * (2 + 1)) = (5 : Rat) / 12) ∧ ((5 : Rat) / 12 < (1 : Rat) / 2) := by
  grind

/-- Theorem 22 (`M = p^{1/3}` Second-Moment Closure Condition (d.2)):
    `M * W = p^{(a + 1)/3 - 1/2} = o(1)` holds iff `(a + 1) / 3 < 1 / 2`, which holds iff `a < 1 / 2`. -/
theorem wagner_j2_cbrt_second_moment_iff (a : Rat) :
    (a + 1) / 3 < (1 : Rat) / 2 ↔ a < (1 : Rat) / 2 := by
  rw [rat_div_lt_iff (by grind : (0 : Rat) < 3)]
  grind

/-- Theorem 23 (Weil-Normalized Operating-Point Exponent `a_eff` Equivalence):
    For `a_eff = 3 * gamma_MW + 1 / 2`, `a_eff < 1 / 2 ↔ gamma_MW < 0`, and under the Weil
    ansatz `gamma_MW = (a + 1) / 3 - 1 / 2`, `a_eff = a` identically; for combinatorial
    `W ~ M / p` (`alpha_M = 1, beta_p = -1`), `gamma_MW = -1 / 3 < 0` and `a_eff = -1 / 2 < 1 / 2`. -/
theorem weil_normalized_a_eff_equivalence (gamma_MW a : Rat) :
    (3 * gamma_MW + (1 : Rat) / 2 < (1 : Rat) / 2 ↔ gamma_MW < 0) ∧
    (3 * ((a + 1) / 3 - (1 : Rat) / 2) + (1 : Rat) / 2 = a) ∧
    (3 * (((1 + 1 : Rat) / 3) - 1) + (1 : Rat) / 2 = -(1 : Rat) / 2) ∧
    (-(1 : Rat) / 2 < (1 : Rat) / 2) := by
  grind

/-- Theorem 24 (Inversion-Orbit `{P, -P}` Floor Doubling):
    For `M > 1` and `N > 0`, the even (`x`-only) combinatorial floor `2 * (M - 1) / N` is
    strictly twice the unrestricted `(x, y)` floor `(M - 1) / N`. -/
theorem inversion_orbit_floor_doubling (M N : Rat) (hM : 1 < M) (hN : 0 < N) :
    (2 * (M - 1)) / N = 2 * ((M - 1) / N) ∧ (M - 1) / N < (2 * (M - 1)) / N := by
  have hne : N ≠ 0 := by grind
  have hpos : 0 < (M - 1) / N := rat_div_pos (by grind) hN
  have heq : (2 * (M - 1)) / N = 2 * ((M - 1) / N) := by
    rw [rat_div_eq_iff_eq_mul hne]
    have hmul : 2 * ((M - 1) / N) * N = 2 * (((M - 1) / N) * N) := by grind
    rw [hmul, Rat.div_mul_cancel hne]
  refine ⟨heq, ?_⟩
  rw [heq]
  grind

/-- Theorem 25 (Direct Unfiltered `M`-Retry Barrier `M * L ≥ sqrtN` (d.3)):
    Whenever single-bucket list size `L` satisfies `L ≥ sqrtN / M` (`M > 0`),
    total work across `M` unfiltered bucket retries satisfies `M * L ≥ sqrtN`. -/
theorem unfiltered_retry_mul_L_barrier (M L sqrtN : Rat) (hM : 0 < M)
    (hL : sqrtN / M ≤ L) :
    sqrtN ≤ M * L := by
  have hne : M ≠ 0 := by grind
  have hmul := Rat.mul_le_mul_of_nonneg_left hL (by grind : 0 ≤ M)
  have hcancel : M * (sqrtN / M) = sqrtN := by
    rw [Rat.mul_comm]
    exact Rat.div_mul_cancel hne
  rw [hcancel] at hmul
  exact hmul

/-- Theorem 26 (Universal 4-List Wagner `k`-Tree Expected-Work Barrier):
    For ALL list sizes `L > 0`, bucket counts `M ≥ 1`, group order `N > 0`, and selected-bucket
    gain `G > 0`, let single-trial level-1 merge work be `T = (2 * L^2) / M` and per-trial
    collision expectation be `lam = (G^2 * L^4) / (M^3 * N)`.
    Define expected total merge work `W_tot = T / lam` in the multi-trial regime (`lam ≤ 1`)
    and `W_tot = T` in the single-trial regime (`lam > 1`).
    Then unconditionally:
      `W_tot^2 ≥ (4 * M * N) / G^2 ≥ (4 * N) / G^2`! -/
theorem universal_4tree_expected_work_sq_barrier (L M N G : Rat)
    (hL : 0 < L) (hM : 1 ≤ M) (hN : 0 < N) (hG : 0 < G) :
    let T := (2 * (L * L)) / M
    let lam := ((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)
    let W_tot := if lam ≤ 1 then T / lam else T
    (4 * N) / (G * G) ≤ (4 * M * N) / (G * G) ∧
      (4 * M * N) / (G * G) ≤ W_tot * W_tot := by
  dsimp only
  have hM_pos : 0 < M := by grind
  have hM_ne : M ≠ 0 := by grind
  have hG2_pos : 0 < G * G := Rat.mul_pos hG hG
  have hG2_ne : G * G ≠ 0 := by grind
  have hL2_pos : 0 < L * L := Rat.mul_pos hL hL
  have hL4_pos : 0 < (L * L) * (L * L) := Rat.mul_pos hL2_pos hL2_pos
  have hM3N_pos : 0 < (M * M * M) * N :=
    Rat.mul_pos (Rat.mul_pos (Rat.mul_pos hM_pos hM_pos) hM_pos) hN
  have hM3N_ne : (M * M * M) * N ≠ 0 := by grind
  have hT_pos : 0 < (2 * (L * L)) / M :=
    rat_div_pos (Rat.mul_pos (by grind : (0 : Rat) < 2) hL2_pos) hM_pos
  have hlam_pos : 0 < ((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N) :=
    rat_div_pos (Rat.mul_pos hG2_pos hL4_pos) hM3N_pos
  have hlam_ne : ((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N) ≠ 0 := by grind
  have hfirst_mul : ((4 * N) / (G * G)) * (G * G) ≤ ((4 * M * N) / (G * G)) * (G * G) := by
    rw [Rat.div_mul_cancel hG2_ne, Rat.div_mul_cancel hG2_ne]
    have hdiff : 0 ≤ 4 * (M - 1) * N :=
      Rat.mul_nonneg (by grind) (by grind)
    grind
  have hfirst : (4 * N) / (G * G) ≤ (4 * M * N) / (G * G) :=
    rat_le_of_mul_le_mul_right hG2_pos hfirst_mul
  refine ⟨hfirst, ?_⟩
  split
  · next hle1 =>
    have hT_mul : ((2 * (L * L)) / M) * (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) ≤
        (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) *
          (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) := by
      rw [Rat.div_mul_cancel hlam_ne]
      have hdiff : 0 ≤ ((2 * (L * L)) / M) * (1 - (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) :=
        Rat.mul_nonneg (by grind) (by grind)
      grind
    have hT_le : (2 * (L * L)) / M ≤
        ((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) :=
      rat_le_of_mul_le_mul_right hlam_pos hT_mul
    have hTdiv_pos : 0 < ((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) :=
      rat_div_pos hT_pos hlam_pos
    have hprod_le :
        (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) * ((2 * (L * L)) / M) ≤
        (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) *
          (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) :=
      Rat.mul_le_mul_of_nonneg_left hT_le (by grind)
    have h1 : (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) *
        (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) = (2 * (L * L)) / M :=
      Rat.div_mul_cancel hlam_ne
    have h2 : ((2 * (L * L)) / M) * M = 2 * (L * L) := Rat.div_mul_cancel hM_ne
    have h3 : (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * ((M * M * M) * N) =
        (G * G) * ((L * L) * (L * L)) :=
      Rat.div_mul_cancel hM3N_ne
    have h4 : ((4 * M * N) / (G * G)) * (G * G) = 4 * M * N :=
      Rat.div_mul_cancel hG2_ne
    have hclear :
        ((((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) * ((2 * (L * L)) / M)) *
          ((((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * (G * G) * M * ((M * M * M) * N)) =
        ((4 * M * N) / (G * G)) *
          ((((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * (G * G) * M * ((M * M * M) * N)) := by
      have ha :
          ((((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) * ((2 * (L * L)) / M)) *
            ((((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * (G * G) * M * ((M * M * M) * N)) =
          (((((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) *
              (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) * M) *
            (((2 * (L * L)) / M) * M) * (G * G) * (M * M * N) := by grind
      rw [h1, h2] at ha
      have hb :
          ((4 * M * N) / (G * G)) *
            ((((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * (G * G) * M * ((M * M * M) * N)) =
          (((4 * M * N) / (G * G)) * (G * G)) *
            ((((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * ((M * M * M) * N)) * M := by grind
      rw [h4, h3] at hb
      rw [ha, hb]
      grind
    have hfac_pos : 0 < (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N)) * (G * G) * M * ((M * M * M) * N) :=
      Rat.mul_pos (Rat.mul_pos (Rat.mul_pos hlam_pos hG2_pos) hM_pos) hM3N_pos
    have hexact_le1 : (4 * M * N) / (G * G) ≤
        (((2 * (L * L)) / M) / (((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N))) * ((2 * (L * L)) / M) :=
      rat_le_of_mul_le_mul_right hfac_pos (by grind)
    exact Rat.le_trans hexact_le1 hprod_le
  · next hgt1 =>
    have h1_lt_lam : 1 < ((G * G) * ((L * L) * (L * L))) / ((M * M * M) * N) := by grind
    have hM3N_lt : (M * M * M) * N < (G * G) * ((L * L) * (L * L)) := by
      have hm := (Rat.mul_lt_mul_right hM3N_pos).mpr h1_lt_lam
      rw [Rat.div_mul_cancel hM3N_ne] at hm
      grind
    have hfac_pos : 0 < (M * M) * (G * G) :=
      Rat.mul_pos (Rat.mul_pos hM_pos hM_pos) hG2_pos
    have hlhs : (((2 * (L * L)) / M) * ((2 * (L * L)) / M)) * ((M * M) * (G * G)) =
        4 * (G * G) * ((L * L) * (L * L)) := by
      have hTM : ((2 * (L * L)) / M) * M = 2 * (L * L) := Rat.div_mul_cancel hM_ne
      have ha : (((2 * (L * L)) / M) * ((2 * (L * L)) / M)) * ((M * M) * (G * G)) =
          (((2 * (L * L)) / M) * M) * (((2 * (L * L)) / M) * M) * (G * G) := by grind
      rw [hTM] at ha
      rw [ha]
      grind
    have hrhs : ((4 * M * N) / (G * G)) * ((M * M) * (G * G)) = 4 * ((M * M * M) * N) := by
      have hG_c : ((4 * M * N) / (G * G)) * (G * G) = 4 * M * N := Rat.div_mul_cancel hG2_ne
      have hb : ((4 * M * N) / (G * G)) * ((M * M) * (G * G)) =
          (((4 * M * N) / (G * G)) * (G * G)) * (M * M) := by grind
      rw [hG_c] at hb
      rw [hb]
      grind
    have hmul_le : ((4 * M * N) / (G * G)) * ((M * M) * (G * G)) ≤
        (((2 * (L * L)) / M) * ((2 * (L * L)) / M)) * ((M * M) * (G * G)) := by
      rw [hlhs, hrhs]
      grind
    exact rat_le_of_mul_le_mul_right hfac_pos hmul_le

end O2BucketVarianceKTree

#print axioms O2BucketVarianceKTree.exact_centered_variance_identity
#print axioms O2BucketVarianceKTree.pythagorean_uniform_gain_decomposition
#print axioms O2BucketVarianceKTree.selected_bucket_gain_le_cs_bound
#print axioms O2BucketVarianceKTree.prime_order_no_nontrivial_exact_hom
#print axioms O2BucketVarianceKTree.theorem_c_exact_combiner_associative
#print axioms O2BucketVarianceKTree.wagner_j2_cbrt_second_moment_iff
#print axioms O2BucketVarianceKTree.universal_4tree_expected_work_sq_barrier
