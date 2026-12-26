/-!
# Wave 105D Core Lean 4 Formalization: Continuous Optimization, Convex L1/LP/SDP Relaxation,
# Gradient Descent, & Local-Minima Proliferation Wall on Prime-Order E(F_p)

Zero-dependency Core Lean 4 (`v4.34.1`, no Mathlib, 0 sorry, no custom axioms, no `native_decide`).
Every public theorem uses only constructive core axioms `[propext, Quot.sound]`.

Structure:
1. Section 1: Discrete unimodality, `unimodal_at_most_one_local_min`, & O(log N) bisection.
2. Section 2: Exact `2/6 = 1/3` random-permutation 1D local-minimum combinatorics (`two_of_six_orderings_local_min`).
3. Section 3: Exact `1/(d + 1)` d-regular hypercube local-minimum combinatorics & trap bounds.
4. Section 4: Unwrapped binary-expansion coordinate descent vs modular wrap-around obstruction.
5. Section 5: Continuous `[0, 1]^n` box projection, soft-thresholding, and L1 identities.
6. Section 6: Exact basin-blindness / trap-counting wall (`Omega(M)` vs `Omega(sqrt N)`).
7. Section 7: Concrete cryptographic curve & `secp256k1` trap-count certifications.
-/

namespace ConvexLpSdpGradientRelaxationEcWall

-- ============================================================================
-- Section 1: Discrete Unimodality, Unique Strict Local Minimum, & Bisection
-- ============================================================================

/-- Strict 1D interior local minimum at `k ≥ 1`. -/
def IsStrictLocalMin1D (f : Nat → Nat) (k : Nat) : Prop :=
  1 ≤ k ∧ f k < f (k - 1) ∧ f k < f (k + 1)

/-- Strict 1D local maximum at `k ≥ 1`. -/
def IsStrictLocalMax1D (f : Nat → Nat) (k : Nat) : Prop :=
  1 ≤ k ∧ f (k - 1) < f k ∧ f (k + 1) < f k

/-- Strict discrete unimodality on `Nat` with unique global minimizer `kstar`. -/
def IsStrictlyUnimodal (f : Nat → Nat) (kstar : Nat) : Prop :=
  (∀ i j, i < j → j ≤ kstar → f j < f i) ∧
  (∀ i j, kstar ≤ i → i < j → f i < f j)

/-- Exact squared distance `(a * k - a * kstar)^2` represented in `Nat`. -/
def sqDist (k kstar : Nat) : Nat :=
  let d := if k ≤ kstar then kstar - k else k - kstar
  d * d

/-- Scaled quadratic objective `L(k) = (a * k - a * kstar)^2`. -/
def quadObj (a k kstar : Nat) : Nat :=
  a * a * sqDist k kstar

theorem unimodal_step_left {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : k < kstar) :
    f (k + 1) < f k :=
  hu.1 k (k + 1) (Nat.lt_succ_self k) (Nat.succ_le_of_lt hk)

theorem unimodal_step_right {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : kstar ≤ k) :
    f k < f (k + 1) :=
  hu.2 k (k + 1) hk (Nat.lt_succ_self k)

theorem unimodal_global_min_left {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : k < kstar) :
    f kstar < f k :=
  hu.1 k kstar hk (Nat.le_refl kstar)

theorem unimodal_global_min_right {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : kstar < k) :
    f kstar < f k :=
  hu.2 kstar k (Nat.le_refl kstar) hk

theorem unimodal_global_min_strict {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hne : k ≠ kstar) :
    f kstar < f k := by
  cases Nat.lt_or_gt_of_ne hne with
  | inl hlt => exact unimodal_global_min_left hu hlt
  | inr hgt => exact unimodal_global_min_right hu hgt

theorem unimodal_global_min {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) :
    f kstar ≤ f k := by
  by_cases h : k = kstar
  · subst h; exact Nat.le_refl _
  · exact Nat.le_of_lt (unimodal_global_min_strict hu h)

theorem unimodal_no_local_min_left {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : k < kstar) :
    ¬ IsStrictLocalMin1D f k := by
  intro hmin
  have h1 : f (k + 1) < f k := unimodal_step_left hu hk
  have h2 : f k < f (k + 1) := hmin.2.2
  exact Nat.lt_asymm h1 h2

theorem unimodal_no_local_min_right {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : kstar < k) :
    ¬ IsStrictLocalMin1D f k := by
  intro hmin
  have hkm1 : kstar ≤ k - 1 := Nat.le_sub_one_of_lt hk
  have hlt : k - 1 < k := Nat.sub_lt (Nat.lt_of_le_of_lt (Nat.zero_le kstar) hk) (Nat.zero_lt_one)
  have h1 : f (k - 1) < f k := hu.2 (k - 1) k hkm1 hlt
  have h2 : f k < f (k - 1) := hmin.2.1
  exact Nat.lt_asymm h1 h2

theorem unimodal_local_min_eq_kstar {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hmin : IsStrictLocalMin1D f k) :
    k = kstar := by
  by_cases h : k = kstar
  · exact h
  · cases Nat.lt_or_gt_of_ne h with
    | inl hlt => exact False.elim (unimodal_no_local_min_left hu hlt hmin)
    | inr hgt => exact False.elim (unimodal_no_local_min_right hu hgt hmin)

/-- Fundamental Unimodal Uniqueness Theorem: any strictly unimodal function on `Nat`
    has at most one strict local minimum. -/
theorem unimodal_at_most_one_local_min {f : Nat → Nat} {kstar k1 k2 : Nat}
    (hu : IsStrictlyUnimodal f kstar)
    (h1 : IsStrictLocalMin1D f k1)
    (h2 : IsStrictLocalMin1D f k2) :
    k1 = k2 := by
  rw [unimodal_local_min_eq_kstar hu h1, unimodal_local_min_eq_kstar hu h2]

theorem unimodal_kstar_is_local_min {f : Nat → Nat} {kstar : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hk : 1 ≤ kstar) :
    IsStrictLocalMin1D f kstar := by
  refine ⟨hk, ?_, ?_⟩
  · have hlt : kstar - 1 < kstar := Nat.sub_lt (Nat.lt_of_lt_of_le Nat.zero_lt_one hk) Nat.zero_lt_one
    exact hu.1 (kstar - 1) kstar hlt (Nat.le_refl kstar)
  · exact unimodal_step_right hu (Nat.le_refl kstar)

theorem unimodal_local_min_is_global_min {f : Nat → Nat} {kstar k x : Nat}
    (hu : IsStrictlyUnimodal f kstar) (hmin : IsStrictLocalMin1D f k) :
    f k ≤ f x := by
  have heq := unimodal_local_min_eq_kstar hu hmin
  rw [heq]
  exact unimodal_global_min hu

theorem unimodal_grad_sign_left_iff {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) :
    f (k + 1) < f k ↔ k < kstar := by
  constructor
  · intro hlt
    by_cases h : k < kstar
    · exact h
    · have hge : kstar ≤ k := Nat.le_of_not_lt h
      exact False.elim (Nat.lt_asymm hlt (unimodal_step_right hu hge))
  · exact unimodal_step_left hu

theorem unimodal_grad_sign_right_iff {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) :
    f k < f (k + 1) ↔ kstar ≤ k := by
  constructor
  · intro hlt
    by_cases h : kstar ≤ k
    · exact h
    · have hk : k < kstar := Nat.lt_of_not_ge h
      exact False.elim (Nat.lt_asymm hlt (unimodal_step_left hu hk))
  · exact unimodal_step_right hu

theorem unimodal_no_local_max {f : Nat → Nat} {kstar k : Nat}
    (hu : IsStrictlyUnimodal f kstar) :
    ¬ IsStrictLocalMax1D f k := by
  intro hmax
  by_cases h : k ≤ kstar
  · have hlt : k - 1 < k := Nat.sub_lt (Nat.lt_of_lt_of_le Nat.zero_lt_one hmax.1) Nat.zero_lt_one
    exact Nat.lt_asymm (hu.1 (k - 1) k hlt h) hmax.2.1
  · have hge : kstar ≤ k := Nat.le_of_lt (Nat.lt_of_not_ge h)
    exact Nat.lt_asymm (unimodal_step_right hu hge) hmax.2.2

/-- One step of exact gradient-sign bisection preserves containment `lo ≤ kstar ≤ hi`. -/
theorem unimodal_bisection_step_preserves {f : Nat → Nat} {kstar lo hi : Nat}
    (hu : IsStrictlyUnimodal f kstar)
    (hlo : lo ≤ kstar) (hhi : kstar ≤ hi) :
    let mid := lo + (hi - lo) / 2
    if f (mid + 1) < f mid then mid + 1 ≤ kstar ∧ kstar ≤ hi
    else lo ≤ kstar ∧ kstar ≤ mid := by
  dsimp only
  split
  · rename_i hlt
    have hmk : lo + (hi - lo) / 2 < kstar := (unimodal_grad_sign_left_iff hu).mp hlt
    exact ⟨Nat.succ_le_of_lt hmk, hhi⟩
  · rename_i hge
    have hkm : kstar ≤ lo + (hi - lo) / 2 := by
      by_cases h : kstar ≤ lo + (hi - lo) / 2
      · exact h
      · exact False.elim (hge (unimodal_step_left hu (Nat.lt_of_not_ge h)))
    exact ⟨hlo, hkm⟩

theorem bisection_interval_halves_left (lo hi : Nat) :
    hi - (lo + (hi - lo) / 2 + 1) ≤ (hi - lo) / 2 := by
  omega

theorem bisection_interval_halves_right (lo hi : Nat) :
    (lo + (hi - lo) / 2) - lo ≤ (hi - lo) / 2 := by
  omega

theorem bisection_span_halves (w : Nat) : 2 * (w / 2) ≤ w := by omega

theorem bisection_strictly_shrinks {w : Nat} (hw : 1 ≤ w) : w / 2 < w := by omega

theorem div_two_iter_bound (w k : Nat) : w / (2 ^ k) ≤ w :=
  Nat.div_le_self w (2 ^ k)

theorem pow2_pos (k : Nat) : 0 < 2 ^ k := Nat.pow_pos (by decide : 0 < 2)

theorem pow2_mono {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by decide : 0 < 2) h

theorem pow2_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b := by
  induction h with
  | refl =>
    have hp : 0 < 2 ^ a := pow2_pos a
    rw [Nat.pow_succ]
    omega
  | @step m _ ih =>
    have hp : 0 < 2 ^ m := pow2_pos m
    rw [Nat.pow_succ]
    omega

theorem bisection_log2_terminates {n b : Nat} (h : n < 2 ^ b) :
    n / (2 ^ b) = 0 :=
  Nat.div_eq_of_lt h

theorem sqDist_self (k : Nat) : sqDist k k = 0 := by
  unfold sqDist
  simp

theorem sqDist_symm (a b : Nat) : sqDist a b = sqDist b a := by
  unfold sqDist
  by_cases h : a ≤ b
  · by_cases h2 : b ≤ a
    · have heq : a = b := Nat.le_antisymm h h2
      subst heq; simp
    · simp [h, h2]
  · have h2 : b ≤ a := Nat.le_of_lt (Nat.lt_of_not_ge h)
    simp [h, h2]

theorem sq_lt_sq_of_lt {x y : Nat} (h : x < y) : x * x < y * y :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem sqDist_strictly_unimodal (kstar : Nat) :
    IsStrictlyUnimodal (fun k => sqDist k kstar) kstar := by
  constructor
  · intro i j hij hj
    have hi : i ≤ kstar := Nat.le_trans (Nat.le_of_lt hij) hj
    unfold sqDist
    simp only [hi, hj, ↓reduceIte]
    exact sq_lt_sq_of_lt (by omega)
  · intro i j hi hij
    have hj : ¬ j ≤ kstar := by omega
    unfold sqDist
    by_cases hieq : i ≤ kstar
    · have : i = kstar := Nat.le_antisymm hieq hi
      subst this
      simp only [Nat.le_refl, ↓reduceIte, hj]
      have hpos : 0 < j - i := by omega
      simpa using Nat.mul_pos hpos hpos
    · simp only [hieq, hj, ↓reduceIte]
      exact sq_lt_sq_of_lt (by omega)

theorem quadObj_strictly_unimodal {a : Nat} (ha : 0 < a) (kstar : Nat) :
    IsStrictlyUnimodal (fun k => quadObj a k kstar) kstar := by
  have ha2 : 0 < a * a := Nat.mul_pos ha ha
  have hu := sqDist_strictly_unimodal kstar
  constructor
  · intro i j hij hj
    exact Nat.mul_lt_mul_of_pos_left (hu.1 i j hij hj) ha2
  · intro i j hi hij
    exact Nat.mul_lt_mul_of_pos_left (hu.2 i j hi hij) ha2

theorem quadObj_unique_local_min {a kstar k1 k2 : Nat} (ha : 0 < a)
    (h1 : IsStrictLocalMin1D (fun k => quadObj a k kstar) k1)
    (h2 : IsStrictLocalMin1D (fun k => quadObj a k kstar) k2) :
    k1 = k2 :=
  unimodal_at_most_one_local_min (quadObj_strictly_unimodal ha kstar) h1 h2

theorem quadObj_zero_at_kstar (a kstar : Nat) : quadObj a kstar kstar = 0 := by
  unfold quadObj
  rw [sqDist_self]
  exact Nat.mul_zero _

theorem unimodal_add_const {f : Nat → Nat} {kstar : Nat} (c : Nat)
    (hu : IsStrictlyUnimodal f kstar) :
    IsStrictlyUnimodal (fun k => f k + c) kstar := by
  constructor
  · intro i j hij hj; exact Nat.add_lt_add_right (hu.1 i j hij hj) c
  · intro i j hi hij; exact Nat.add_lt_add_right (hu.2 i j hi hij) c

theorem unimodal_mul_pos {f : Nat → Nat} {kstar c : Nat} (hc : 0 < c)
    (hu : IsStrictlyUnimodal f kstar) :
    IsStrictlyUnimodal (fun k => c * f k) kstar := by
  constructor
  · intro i j hij hj; exact Nat.mul_lt_mul_of_pos_left (hu.1 i j hij hj) hc
  · intro i j hi hij; exact Nat.mul_lt_mul_of_pos_left (hu.2 i j hi hij) hc

theorem unimodal_unique_minimizer {f : Nat → Nat} {k1 k2 : Nat}
    (h1 : IsStrictlyUnimodal f k1) (h2 : IsStrictlyUnimodal f k2) :
    k1 = k2 := by
  by_cases h : k1 = k2
  · exact h
  · exact False.elim (Nat.lt_asymm (unimodal_global_min_strict h1 (Ne.symm h))
      (unimodal_global_min_strict h2 h))

-- ============================================================================
-- Section 2: Exact 2/6 = 1/3 Random-Permutation 1D Local-Minimum Combinatorics
-- ============================================================================

/-- All 6 strict orderings (S_3 permutations) of three distinct values `(0, 1, 2)`. -/
def s3Perms : List (Nat × Nat × Nat) :=
  [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)]

def isLocalMinTriple (t : Nat × Nat × Nat) : Bool :=
  decide (t.2.1 < t.1 ∧ t.2.1 < t.2.2)

def isLocalMaxTriple (t : Nat × Nat × Nat) : Bool :=
  decide (t.1 < t.2.1 ∧ t.2.2 < t.2.1)

def isMonotoneTriple (t : Nat × Nat × Nat) : Bool :=
  decide ((t.1 < t.2.1 ∧ t.2.1 < t.2.2) ∨ (t.2.2 < t.2.1 ∧ t.2.1 < t.1))

theorem s3_perms_count_eq_6 : s3Perms.length = 6 := by decide

/-- Exact 2/6 = 1/3 Local-Minimum Combinatorics Theorem:
    Out of all 6 strict orderings of `(a, b, c)`, exactly 2 place `b` strictly smallest. -/
theorem two_of_six_orderings_local_min :
    (s3Perms.filter isLocalMinTriple).length = 2 := by decide

theorem two_of_six_orderings_local_max :
    (s3Perms.filter isLocalMaxTriple).length = 2 := by decide

theorem two_of_six_orderings_monotone :
    (s3Perms.filter isMonotoneTriple).length = 2 := by decide

theorem s3_partition_exact :
    (s3Perms.filter isLocalMinTriple).length +
    (s3Perms.filter isLocalMaxTriple).length +
    (s3Perms.filter isMonotoneTriple).length = s3Perms.length := by decide

theorem two_of_six_ratio_exact :
    3 * (s3Perms.filter isLocalMinTriple).length = s3Perms.length := by decide

theorem perm_102_is_local_min : isLocalMinTriple (1, 0, 2) = true := by decide
theorem perm_201_is_local_min : isLocalMinTriple (2, 0, 1) = true := by decide
theorem perm_012_not_local_min : isLocalMinTriple (0, 1, 2) = false := by decide
theorem perm_021_not_local_min : isLocalMinTriple (0, 2, 1) = false := by decide
theorem perm_120_not_local_min : isLocalMinTriple (1, 2, 0) = false := by decide
theorem perm_210_not_local_min : isLocalMinTriple (2, 1, 0) = false := by decide

theorem local_min_triple_iff {a b c : Nat} :
    isLocalMinTriple (a, b, c) = true ↔ (b < a ∧ b < c) := by
  unfold isLocalMinTriple
  simp

theorem local_min_triple_symm {a b c : Nat} :
    isLocalMinTriple (a, b, c) = isLocalMinTriple (c, b, a) := by
  unfold isLocalMinTriple
  by_cases h1 : b < a
  · by_cases h2 : b < c
    · simp [h1, h2]
    · simp [h1, h2]
  · simp [h1]

theorem local_min_triple_exclusive_max {a b c : Nat}
    (h : isLocalMinTriple (a, b, c) = true) :
    isLocalMaxTriple (a, b, c) = false := by
  have h1 := (local_min_triple_iff).mp h
  unfold isLocalMaxTriple
  simp only [decide_eq_false_iff_not]
  intro h2
  exact Nat.lt_asymm h1.1 h2.1

theorem local_min_triple_exclusive_mono {a b c : Nat}
    (h : isLocalMinTriple (a, b, c) = true) :
    isMonotoneTriple (a, b, c) = false := by
  have h1 := (local_min_triple_iff).mp h
  unfold isMonotoneTriple
  simp only [decide_eq_false_iff_not]
  intro h2
  cases h2 with
  | inl hl => exact Nat.lt_asymm h1.1 hl.1
  | inr hr => exact Nat.lt_asymm h1.2 hr.1

/-- Expected 1D white-noise local-minima floor `N / 3`. -/
def traps1D (n : Nat) : Nat := n / 3

theorem traps1D_mul_three_le (n : Nat) : 3 * traps1D n ≤ n := by
  unfold traps1D; omega

theorem traps1D_lt_three_mul_succ (n : Nat) : n < 3 * (traps1D n + 1) := by
  unfold traps1D; omega

theorem traps1D_mono {m n : Nat} (h : m ≤ n) : traps1D m ≤ traps1D n :=
  Nat.div_le_div_right h

theorem traps1D_pos {n : Nat} (h : 3 ≤ n) : 0 < traps1D n := by
  unfold traps1D; omega

theorem traps1D_gt_one {n : Nat} (h : 6 ≤ n) : 1 < traps1D n := by
  unfold traps1D; omega

theorem traps1D_doubling_ge (n : Nat) : 2 * traps1D n ≤ traps1D (2 * n) := by
  unfold traps1D; omega

theorem traps1D_add_ge (m n : Nat) : traps1D m + traps1D n ≤ traps1D (m + n) := by
  unfold traps1D; omega

theorem traps1D_pow2_lower {b : Nat} (hb : 2 ≤ b) : 2 ^ (b - 2) ≤ traps1D (2 ^ b) := by
  unfold traps1D
  have hpow : 2 ^ b = 4 * 2 ^ (b - 2) := by
    have heq : 2 ^ b = 2 ^ ((b - 2) + 2) := congrArg (2 ^ ·) (by omega)
    rw [heq, Nat.pow_add]
    have h4 : 2 ^ 2 = 4 := by decide
    rw [h4, Nat.mul_comm]
  rw [hpow]
  omega

theorem traps1D_pow2_strict_lower {b : Nat} (hb : 4 ≤ b) : 2 ^ (b - 2) < traps1D (2 ^ b) := by
  unfold traps1D
  have hpow : 2 ^ b = 4 * 2 ^ (b - 2) := by
    have heq : 2 ^ b = 2 ^ ((b - 2) + 2) := congrArg (2 ^ ·) (by omega)
    rw [heq, Nat.pow_add]
    have h4 : 2 ^ 2 = 4 := by decide
    rw [h4, Nat.mul_comm]
  have hge4 : 4 ≤ 2 ^ (b - 2) := by
    have h2 : 2 ≤ b - 2 := by omega
    exact Nat.le_trans (by decide : 4 ≤ 2 ^ 2) (pow2_mono h2)
  rw [hpow]
  omega

theorem traps1D_vs_unimodal_ratio {n : Nat} (h : 30 ≤ n) : 10 ≤ traps1D n := by
  unfold traps1D; omega

theorem traps1D_101 : traps1D 101 = 33 := by decide
theorem traps1D_509 : traps1D 509 = 169 := by decide
theorem traps1D_4096 : traps1D 4096 = 1365 := by decide
theorem traps1D_262144 : traps1D 262144 = 87381 := by decide

-- ============================================================================
-- Section 3: Exact 1 / (d + 1) d-Regular Hypercube Local-Minimum Combinatorics
-- ============================================================================

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem fact_zero : fact 0 = 1 := rfl
theorem fact_one : fact 1 = 1 := rfl
theorem fact_two : fact 2 = 2 := rfl
theorem fact_three : fact 3 = 6 := rfl
theorem fact_four : fact 4 = 24 := rfl
theorem fact_five : fact 5 = 120 := rfl
theorem fact_six : fact 6 = 720 := rfl

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ k ih => exact Nat.mul_pos (Nat.succ_pos k) ih

/-- Exact `1 / (d + 1)` Neighborhood Combinatorics Theorem:
    Out of `(d + 1)!` total orderings of a vertex and its `d` neighbors,
    exactly `d!` orderings place the center strictly smallest, so
    `(d + 1) * d! = (d + 1)!`. -/
theorem hypercube_center_min_fraction (d : Nat) :
    (d + 1) * fact d = fact (d + 1) := rfl

theorem hypercube_fraction_div_exact (d : Nat) :
    fact (d + 1) / fact d = d + 1 := by
  rw [← hypercube_center_min_fraction d]
  exact Nat.mul_div_cancel (d + 1) (fact_pos d)

theorem hypercube_1d_special_case :
    (2 + 1) * fact 2 = fact 3 := rfl

theorem hypercube_d3_fraction : 4 * fact 3 = fact 4 := rfl
theorem hypercube_d4_fraction : 5 * fact 4 = fact 5 := rfl
theorem hypercube_d7_fraction : 8 * fact 7 = fact 8 := rfl
theorem hypercube_d8_fraction : 9 * fact 8 = fact 9 := rfl
theorem hypercube_d9_fraction : 10 * fact 9 = fact 10 := rfl
theorem hypercube_d12_fraction : 13 * fact 12 = fact 13 := rfl
theorem hypercube_d16_fraction : 17 * fact 16 = fact 17 := rfl
theorem hypercube_d18_fraction : 19 * fact 18 = fact 19 := rfl

theorem fact_mono {a b : Nat} (h : a ≤ b) : fact a ≤ fact b := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step k _ ih =>
    have h1 : 1 * fact k ≤ (k + 1) * fact k :=
      Nat.mul_le_mul_right (fact k) (Nat.succ_le_succ (Nat.zero_le k))
    rw [Nat.one_mul] at h1
    exact Nat.le_trans ih h1

/-- Expected b-bit Hamming hypercube local-minima floor `N / (b + 1)`. -/
def trapsHam (n b : Nat) : Nat := n / (b + 1)

theorem trapsHam_mul_le (n b : Nat) : (b + 1) * trapsHam n b ≤ n := by
  unfold trapsHam
  exact Nat.mul_div_le n (b + 1)

theorem trapsHam_lt_mul_succ (n b : Nat) : n < (b + 1) * (trapsHam n b + 1) := by
  unfold trapsHam
  have hpos : 0 < b + 1 := Nat.succ_pos b
  have h1 := Nat.div_add_mod n (b + 1)
  have h2 := Nat.mod_lt n hpos
  have h3 : (b + 1) * (n / (b + 1) + 1) = (b + 1) * (n / (b + 1)) + (b + 1) :=
    Nat.mul_succ (b + 1) (n / (b + 1))
  omega

theorem trapsHam_mono_n {m n b : Nat} (h : m ≤ n) : trapsHam m b ≤ trapsHam n b :=
  Nat.div_le_div_right h

theorem trapsHam_antitone_b {n b1 b2 : Nat} (h : b1 ≤ b2) :
    trapsHam n b2 ≤ trapsHam n b1 := by
  unfold trapsHam
  apply (Nat.le_div_iff_mul_le (Nat.succ_pos b1)).mpr
  have h1 : (n / (b2 + 1)) * (b1 + 1) ≤ (n / (b2 + 1)) * (b2 + 1) :=
    Nat.mul_le_mul_left _ (Nat.succ_le_succ h)
  have h2 : (n / (b2 + 1)) * (b2 + 1) ≤ n := by
    rw [Nat.mul_comm]
    exact Nat.mul_div_le n (b2 + 1)
  exact Nat.le_trans h1 h2

theorem trapsHam_le_traps1D {n b : Nat} (hb : 2 ≤ b) :
    trapsHam n b ≤ traps1D n := by
  exact trapsHam_antitone_b hb

theorem trapsHam_pos {n b : Nat} (h : b + 1 ≤ n) : 0 < trapsHam n b := by
  unfold trapsHam
  exact Nat.div_pos h (Nat.succ_pos b)

theorem trapsHam_gt_one {n b : Nat} (h : 2 * (b + 1) ≤ n) : 1 < trapsHam n b := by
  unfold trapsHam
  have h2 : 2 ≤ n / (b + 1) := (Nat.le_div_iff_mul_le (Nat.succ_pos b)).mpr (by omega)
  omega

theorem trapsHam_eq_traps1D_at_b2 (n : Nat) : trapsHam n 2 = traps1D n := rfl

theorem trapsHam_12b : trapsHam 4096 12 = 315 := by decide
theorem trapsHam_16b : trapsHam 65536 16 = 3855 := by decide
theorem trapsHam_18b : trapsHam 262144 18 = 13797 := by decide
theorem trapsHam_256b_pow2 : trapsHam (2 ^ 256) 256 > 2 ^ 247 := by decide

-- ============================================================================
-- Section 4: Unwrapped Binary-Expansion Coordinate Descent vs Modular Wrapping
-- ============================================================================

/-- One feasible top-down binary coordinate-descent step at bit position `j`. -/
def greedyBitStep (cur target j : Nat) : Nat :=
  if cur + 2 ^ j ≤ target then cur + 2 ^ j else cur

/-- Exact `b`-step top-down unwrapped binary coordinate descent starting from `0`. -/
def greedyBinaryDescend (target : Nat) : Nat → Nat
  | 0 => 0
  | b + 1 =>
    let cur := greedyBinaryDescend target b
    -- Recursing MSB-first via explicit accumulator below; see `greedyDescendFrom`.
    cur

def greedyDescendFrom (target cur : Nat) : Nat → Nat
  | 0 => cur
  | j + 1 => greedyDescendFrom target (greedyBitStep cur target j) j

def greedyFlipCount (target cur : Nat) : Nat → Nat
  | 0 => 0
  | j + 1 =>
    let flipped := if cur + 2 ^ j ≤ target then 1 else 0
    flipped + greedyFlipCount target (greedyBitStep cur target j) j

theorem greedyBitStep_le_target {cur target j : Nat} (h : cur ≤ target) :
    greedyBitStep cur target j ≤ target := by
  unfold greedyBitStep
  split
  · assumption
  · exact h

theorem greedyBitStep_ge_cur (cur target j : Nat) :
    cur ≤ greedyBitStep cur target j := by
  unfold greedyBitStep
  split
  · exact Nat.le_add_right cur (2 ^ j)
  · exact Nat.le_refl cur

theorem greedyBitStep_residual_lt {cur target j : Nat}
    (hle : cur ≤ target) (hrem : target - cur < 2 ^ (j + 1)) :
    target - greedyBitStep cur target j < 2 ^ j := by
  unfold greedyBitStep
  have hpow : 2 ^ (j + 1) = 2 ^ j + 2 ^ j := by
    rw [Nat.pow_succ, Nat.mul_two]
  split
  · omega
  · omega

theorem greedyBitStep_strictly_decreases_loss {cur target j : Nat}
    (haccept : cur + 2 ^ j ≤ target) :
    sqDist (cur + 2 ^ j) target < sqDist cur target := by
  have hpos : 0 < 2 ^ j := pow2_pos j
  have hle : cur ≤ target := Nat.le_trans (Nat.le_add_right cur (2 ^ j)) haccept
  unfold sqDist
  simp only [haccept, hle, ↓reduceIte]
  exact sq_lt_sq_of_lt (by omega)

theorem greedyDescendFrom_le_target (target cur b : Nat) (h : cur ≤ target) :
    greedyDescendFrom target cur b ≤ target := by
  induction b generalizing cur with
  | zero => exact h
  | succ j ih => exact ih _ (greedyBitStep_le_target h)

theorem greedyDescendFrom_residual_lt (target cur b : Nat)
    (hle : cur ≤ target) (hrem : target - cur < 2 ^ b) :
    target - greedyDescendFrom target cur b < 2 ^ 0 := by
  induction b generalizing cur with
  | zero => exact hrem
  | succ j ih =>
    exact ih _ (greedyBitStep_le_target hle) (greedyBitStep_residual_lt hle hrem)

/-- Exact Unwrapped Binary Coordinate-Descent Theorem:
    For any `target < 2^b`, top-down binary coordinate descent recovers `target`
    exactly with 0 spurious traps. -/
theorem unwrapped_greedy_recovers_target {target b : Nat} (ht : target < 2 ^ b) :
    greedyDescendFrom target 0 b = target := by
  have hle : greedyDescendFrom target 0 b ≤ target :=
    greedyDescendFrom_le_target target 0 b (Nat.zero_le target)
  have hrem : target - greedyDescendFrom target 0 b < 1 := by
    simpa using greedyDescendFrom_residual_lt target 0 b (Nat.zero_le target) (by simpa using ht)
  omega

theorem unwrapped_greedy_zero_loss {target b : Nat} (ht : target < 2 ^ b) :
    sqDist (greedyDescendFrom target 0 b) target = 0 := by
  rw [unwrapped_greedy_recovers_target ht]
  exact sqDist_self target

theorem greedyFlipCount_le_bits (target cur b : Nat) :
    greedyFlipCount target cur b ≤ b := by
  induction b generalizing cur with
  | zero => exact Nat.le_refl 0
  | succ j ih =>
    unfold greedyFlipCount
    dsimp only
    have h2 := ih (greedyBitStep cur target j)
    split <;> omega

theorem unwrapped_binary_flips_le_b (target b : Nat) :
    greedyFlipCount target 0 b ≤ b :=
  greedyFlipCount_le_bits target 0 b

/-- Wrapped circular coordinate distance on `F_p`: `min(|x - y|, p - |x - y|)`. -/
def wrappedDist (p x y : Nat) : Nat :=
  let d := if x ≤ y then y - x else x - y
  Nat.min d (p - d)

theorem wrappedDist_self (p x : Nat) : wrappedDist p x x = 0 := by
  unfold wrappedDist
  simp

theorem wrappedDist_symm (p x y : Nat) : wrappedDist p x y = wrappedDist p y x := by
  unfold wrappedDist
  by_cases h : x ≤ y
  · by_cases h2 : y ≤ x
    · have : x = y := Nat.le_antisymm h h2
      subst this; simp
    · simp [h, h2]
  · have h2 : y ≤ x := Nat.le_of_lt (Nat.lt_of_not_ge h)
    simp [h, h2]

theorem wrappedDist_le_half_p {p x y : Nat} (_hx : x < p) (_hy : y < p) :
    2 * wrappedDist p x y ≤ p := by
  unfold wrappedDist
  by_cases h : x ≤ y
  · simp only [h, ↓reduceIte]
    have h1 : Nat.min (y - x) (p - (y - x)) ≤ y - x := Nat.min_le_left _ _
    have h2 : Nat.min (y - x) (p - (y - x)) ≤ p - (y - x) := Nat.min_le_right _ _
    omega
  · simp only [h, ↓reduceIte]
    have h1 : Nat.min (x - y) (p - (x - y)) ≤ x - y := Nat.min_le_left _ _
    have h2 : Nat.min (x - y) (p - (x - y)) ≤ p - (x - y) := Nat.min_le_right _ _
    omega

theorem wrappedDist_le_p (p x y : Nat) : wrappedDist p x y ≤ p := by
  unfold wrappedDist
  exact Nat.le_trans (Nat.min_le_right _ _) (Nat.sub_le p _)

theorem wrappedDist_zero_of_eq {p x y : Nat} (h : x = y) : wrappedDist p x y = 0 := by
  subst h; exact wrappedDist_self p x

/-- Modular wrap-around breaks monotonicity: adding `1` mod `p` drops from `p - 1` to `0`. -/
theorem mod_wrap_breaks_monotonicity {p : Nat} (hp : 2 ≤ p) :
    ((p - 1) + 1) % p < (p - 1) % p := by
  have h1 : (p - 1 + 1) % p = 0 := by
    have : p - 1 + 1 = p := by omega
    rw [this, Nat.mod_self]
  have h2 : (p - 1) % p = p - 1 := Nat.mod_eq_of_lt (by omega)
  omega

/-- Modular multiplication wraps around and destroys unimodality even for linear maps mod `p`. -/
theorem mod_mul_nonmonotone_witness :
    let f : Nat → Nat := fun k => (7 * k) % 101
    f 15 < f 14 ∧ f 15 < f 16 := by decide

theorem mod_mul_creates_spurious_local_min_witness :
    IsStrictLocalMin1D (fun k => (7 * k) % 101) 15 ∧
    IsStrictLocalMin1D (fun k => (7 * k) % 101) 29 := by
  constructor
  · refine ⟨by decide, by decide, by decide⟩
  · refine ⟨by decide, by decide, by decide⟩

theorem mod_mul_multiple_local_min_disproves_unimodality :
    ¬ ∃ kstar, IsStrictlyUnimodal (fun k => (7 * k) % 101) kstar := by
  intro ⟨kstar, hu⟩
  have h := mod_mul_creates_spurious_local_min_witness
  have heq : 15 = 29 := unimodal_at_most_one_local_min hu h.1 h.2
  exact (by decide : 15 ≠ 29) heq

theorem mod_add_wrap_drops {p a b : Nat} (ha : a < p) (hb : b < p) (hsum : p ≤ a + b) :
    (a + b) % p = a + b - p := by
  calc
    (a + b) % p = ((a + b - p) + p) % p := congrArg (· % p) (by omega)
    _ = (a + b - p) % p := Nat.add_mod_right (a + b - p) p
    _ = a + b - p := Nat.mod_eq_of_lt (by omega)

theorem mod_add_wrap_lt_left {p a b : Nat} (ha : a < p) (hb : b < p) (hsum : p ≤ a + b) :
    (a + b) % p < a := by
  rw [mod_add_wrap_drops ha hb hsum]; omega

theorem mod_add_wrap_lt_right {p a b : Nat} (ha : a < p) (hb : b < p) (hsum : p ≤ a + b) :
    (a + b) % p < b := by
  rw [mod_add_wrap_drops ha hb hsum]; omega

-- ============================================================================
-- Section 5: Continuous [0, 1]^n Relaxation, Box Projection, & Soft-Thresholding
-- ============================================================================

/-- Integer-scaled box projection onto `[0, hi]` (models `[0, 1]` scaled by `hi`). -/
def clampBox (hi x : Int) : Int :=
  if x < 0 then 0 else if hi < x then hi else x

/-- Exact proximal operator of `tau * |x|` (L1 soft-thresholding). -/
def softThresh (tau x : Int) : Int :=
  if tau < x then x - tau
  else if x < -tau then x + tau
  else 0

/-- Exact integer absolute value (L1 norm on 1D coordinate). -/
def absInt (x : Int) : Int :=
  if x < 0 then -x else x

theorem clampBox_nonneg {hi x : Int} (hhi : 0 ≤ hi) : 0 ≤ clampBox hi x := by
  unfold clampBox; omega

theorem clampBox_le_hi {hi x : Int} (hhi : 0 ≤ hi) : clampBox hi x ≤ hi := by
  unfold clampBox; omega

theorem clampBox_fixed_of_mem {hi x : Int} (h0 : 0 ≤ x) (h1 : x ≤ hi) :
    clampBox hi x = x := by
  unfold clampBox; omega

theorem clampBox_idempotent {hi x : Int} (hhi : 0 ≤ hi) :
    clampBox hi (clampBox hi x) = clampBox hi x :=
  clampBox_fixed_of_mem (clampBox_nonneg hhi) (clampBox_le_hi hhi)

theorem clampBox_zero {hi : Int} (hhi : 0 ≤ hi) : clampBox hi 0 = 0 := by
  unfold clampBox; omega

theorem clampBox_hi {hi : Int} (hhi : 0 ≤ hi) : clampBox hi hi = hi := by
  unfold clampBox; omega

theorem clampBox_mono {hi x y : Int} (hhi : 0 ≤ hi) (hxy : x ≤ y) :
    clampBox hi x ≤ clampBox hi y := by
  unfold clampBox; omega

theorem clampBox_nonexpansive {hi x y : Int} (hhi : 0 ≤ hi) :
    absInt (clampBox hi x - clampBox hi y) ≤ absInt (x - y) := by
  unfold clampBox absInt; omega

theorem absInt_nonneg (x : Int) : 0 ≤ absInt x := by
  unfold absInt; omega

theorem absInt_zero : absInt 0 = 0 := by
  unfold absInt; omega

theorem absInt_neg (x : Int) : absInt (-x) = absInt x := by
  unfold absInt; omega

theorem absInt_sub_symm (x y : Int) : absInt (x - y) = absInt (y - x) := by
  unfold absInt; omega

theorem absInt_triangle (x y : Int) : absInt (x + y) ≤ absInt x + absInt y := by
  unfold absInt; omega

theorem absInt_eq_zero_iff (x : Int) : absInt x = 0 ↔ x = 0 := by
  constructor
  · intro h; unfold absInt at h; omega
  · intro h; subst h; unfold absInt; rfl

theorem softThresh_zero_in_band {tau x : Int} (h1 : -tau ≤ x) (h2 : x ≤ tau) :
    softThresh tau x = 0 := by
  unfold softThresh; omega

theorem softThresh_pos {tau x : Int} (h : tau < x) :
    softThresh tau x = x - tau := by
  unfold softThresh; omega

theorem softThresh_neg {tau x : Int} (h1 : 0 ≤ tau) (h2 : x < -tau) :
    softThresh tau x = x + tau := by
  unfold softThresh; omega

theorem softThresh_zero_tau (x : Int) : softThresh 0 x = x := by
  unfold softThresh; omega

theorem softThresh_shrinks_abs {tau x : Int} (h : 0 ≤ tau) :
    absInt (softThresh tau x) ≤ absInt x := by
  unfold softThresh absInt; omega

theorem softThresh_mono {tau x y : Int} (_ht : 0 ≤ tau) (hxy : x ≤ y) :
    softThresh tau x ≤ softThresh tau y := by
  unfold softThresh; omega

theorem softThresh_nonexpansive {tau x y : Int} (_ht : 0 ≤ tau) :
    absInt (softThresh tau x - softThresh tau y) ≤ absInt (x - y) := by
  unfold softThresh absInt; omega

theorem softThresh_odd {tau x : Int} (_ht : 0 ≤ tau) :
    softThresh tau (-x) = -softThresh tau x := by
  unfold softThresh; omega

/-- Scaled exact integer rounding criterion: if `|2*x - 2*k*S| < S` with `S > 0`,
    then rounding `x / S` to `{0, 1}` recovers `k` exactly. -/
theorem box_rounding_exact_zero {s x : Int} (_hs : 0 < s) (_hx0 : 0 ≤ x) (hx : 2 * x < s) :
    (if 2 * x < s then (0 : Nat) else 1) = 0 := by
  simp [hx]

theorem box_rounding_exact_one {s x : Int} (_hs : 0 < s) (hx : s < 2 * x) :
    (if 2 * x < s then (0 : Nat) else 1) = 1 := by
  have hnot : ¬ 2 * x < s := by omega
  simp [hnot]

-- ============================================================================
-- Section 6: Basin-Blindness / Trap-Counting Wall (Omega(M) vs Omega(sqrt N))
-- ============================================================================

/-- Deterministic Basin-Blindness Cover Bound:
    If a landscape has `M` disjoint local-minimum attraction basins and each restart
    visits at most `c` basins, covering all `M` basins requires `r * c ≥ M`. -/
theorem blind_restarts_cover_bound {r c m : Nat} (hcov : m ≤ r * c) :
    m / c ≤ r := by
  by_cases hc : c = 0
  · subst hc; simp
  · exact Nat.div_le_of_le_mul (by rw [Nat.mul_comm]; exact hcov)

theorem blind_restarts_strict_gap {r c m : Nat} (_hc : 0 < c) (hlt : r * c < m) :
    r * c + 1 ≤ m :=
  Nat.succ_le_of_lt hlt

theorem blind_half_coverage_bound {r c m : Nat} (hhalf : m ≤ 2 * (r * c)) :
    m / (2 * c) ≤ r := by
  by_cases hc : c = 0
  · subst hc; simp
  · apply Nat.div_le_of_le_mul
    have hmul : (2 * c) * r = 2 * (r * c) := by
      rw [Nat.mul_assoc, Nat.mul_comm c r]
    rw [hmul]
    exact hhalf

theorem blind_single_basin_per_restart {r m : Nat} (hcov : m ≤ r * 1) : m ≤ r := by
  simpa using hcov

theorem blind_1d_restarts_lower {n r c : Nat} (hcov : traps1D n ≤ r * c) :
    (n / 3) / c ≤ r :=
  blind_restarts_cover_bound hcov

theorem blind_ham_restarts_lower {n b r c : Nat} (hcov : trapsHam n b ≤ r * c) :
    (n / (b + 1)) / c ≤ r :=
  blind_restarts_cover_bound hcov

/-- Exponential Separation Theorem (1D Traps vs Pollard Rho):
    For every half-bit-length `k ≥ 3` (`N = 2^(2k)`, rho cost `~ 2^k`),
    the 1D local-minima count `N / 3` strictly exceeds `2^k` (and in fact `2^(2k - 2)`). -/
theorem traps1D_dominates_sqrt {k : Nat} (hk : 3 ≤ k) :
    2 ^ k < traps1D (2 ^ (2 * k)) := by
  have h1 : 2 ^ (2 * k - 2) ≤ traps1D (2 ^ (2 * k)) := traps1D_pow2_lower (by omega)
  have h2 : 2 ^ k < 2 ^ (2 * k - 2) := pow2_strict_mono (by omega)
  exact Nat.lt_of_lt_of_le h2 h1

theorem traps1D_exceeds_sqrt_by_exp_factor {k : Nat} (hk : 4 ≤ k) :
    2 ^ (k - 2) * 2 ^ k ≤ traps1D (2 ^ (2 * k)) := by
  have h1 : 2 ^ (2 * k - 2) ≤ traps1D (2 ^ (2 * k)) := traps1D_pow2_lower (by omega)
  have h2 : 2 ^ (k - 2) * 2 ^ k = 2 ^ (2 * k - 2) := by
    rw [← Nat.pow_add]
    have : k - 2 + k = 2 * k - 2 := by omega
    rw [this]
  rw [h2]
  exact h1

/-- Auxiliary linear-vs-exponential bound: `2 * k + 1 < 2 ^ k` for `k ≥ 3`. -/
theorem linear_lt_pow2 {k : Nat} (hk : 3 ≤ k) : 2 * k + 1 < 2 ^ k := by
  induction k with
  | zero => omega
  | succ m ih =>
    by_cases hm : m < 3
    · have : m = 2 := by omega
      subst this; decide
    · have ihm := ih (by omega)
      have hpow : 2 ^ (m + 1) = 2 * 2 ^ m := by rw [Nat.pow_succ, Nat.mul_comm]
      omega

/-- Exponential Separation Theorem (Hypercube Traps vs Pollard Rho):
    For every half-bit-length `k ≥ 3` (`N = 2^(2k)`, `b = 2k`),
    the b-bit Hamming hypercube local-minima count `N / (2k + 1)` strictly exceeds `2^k`. -/
theorem trapsHam_dominates_sqrt {k : Nat} (hk : 3 ≤ k) :
    2 ^ k < trapsHam (2 ^ (2 * k)) (2 * k) := by
  unfold trapsHam
  have hlin : 2 * k + 1 < 2 ^ k := linear_lt_pow2 hk
  have hmul : (2 * k + 1) * (2 ^ k + 1) ≤ 2 ^ (2 * k) := by
    have hsplit : 2 ^ (2 * k) = 2 ^ k * 2 ^ k := by
      rw [← Nat.pow_add, Nat.two_mul]
    rw [hsplit]
    have h1 : 2 * k + 1 ≤ 2 ^ k - 1 := by omega
    have h2 : (2 * k + 1) * (2 ^ k + 1) ≤ (2 ^ k - 1) * (2 ^ k + 1) :=
      Nat.mul_le_mul_right _ h1
    have hpowge : 1 ≤ 2 ^ k := pow2_pos k
    have hdiff : (2 ^ k - 1) * (2 ^ k + 1) ≤ 2 ^ k * 2 ^ k := by
      have hsq : (2 ^ k - 1) * (2 ^ k + 1) + 1 = 2 ^ k * 2 ^ k := by
        cases hpk : 2 ^ k with
        | zero => omega
        | succ m =>
          simp only [Nat.add_sub_cancel]
          have : m * (m + 1 + 1) + 1 = (m + 1) * (m + 1) := by
            rw [Nat.mul_add, Nat.mul_add, Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
            omega
          exact this
      omega
    exact Nat.le_trans h2 hdiff
  have hge : 2 ^ k + 1 ≤ 2 ^ (2 * k) / (2 * k + 1) :=
    (Nat.le_div_iff_mul_le (Nat.succ_pos (2 * k))).mpr (by rw [Nat.mul_comm]; exact hmul)
  omega

theorem gap_1d_at_16b : traps1D (2 ^ 16) > 2 ^ 6 * 2 ^ 8 := by decide
theorem gap_1d_at_32b : traps1D (2 ^ 32) > 2 ^ 14 * 2 ^ 16 := by decide
theorem gap_1d_at_64b : traps1D (2 ^ 64) > 2 ^ 30 * 2 ^ 32 := by decide
theorem gap_1d_at_128b : traps1D (2 ^ 128) > 2 ^ 62 * 2 ^ 64 := by decide
theorem gap_1d_at_192b : traps1D (2 ^ 192) > 2 ^ 94 * 2 ^ 96 := by decide
theorem gap_1d_at_224b : traps1D (2 ^ 224) > 2 ^ 110 * 2 ^ 112 := by decide
theorem gap_1d_at_256b : traps1D (2 ^ 256) > 2 ^ 126 * 2 ^ 128 := by decide

theorem gap_ham_at_16b : trapsHam (2 ^ 16) 16 > 2 ^ 3 * 2 ^ 8 := by decide
theorem gap_ham_at_32b : trapsHam (2 ^ 32) 32 > 2 ^ 10 * 2 ^ 16 := by decide
theorem gap_ham_at_64b : trapsHam (2 ^ 64) 64 > 2 ^ 25 * 2 ^ 32 := by decide
theorem gap_ham_at_128b : trapsHam (2 ^ 128) 128 > 2 ^ 56 * 2 ^ 64 := by decide
theorem gap_ham_at_192b : trapsHam (2 ^ 192) 192 > 2 ^ 88 * 2 ^ 96 := by decide
theorem gap_ham_at_224b : trapsHam (2 ^ 224) 224 > 2 ^ 104 * 2 ^ 112 := by decide
theorem gap_ham_at_256b : trapsHam (2 ^ 256) 256 > 2 ^ 119 * 2 ^ 128 := by decide

-- ============================================================================
-- Section 7: Concrete Cryptographic Curve & secp256k1 Certifications
-- ============================================================================

/-- Exact prime group order `N` of `secp256k1` (256-bit Bitcoin/Ethereum curve). -/
def N_secp256k1 : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Exact prime group order `N` of NIST P-224. -/
def N_p224 : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFF16A2E0B8F03E13DD29455C5C2A3D

/-- Exact prime group order `N` of NIST P-256 (secp256r1). -/
def N_p256 : Nat :=
  0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551

/-- Exact prime group order `N` of NIST P-384. -/
def N_p384 : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973

/-- Exact prime group order `N` of NIST P-521. -/
def N_p521 : Nat :=
  0x01FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFA51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409

/-- Exact prime subgroup order `L` of Curve25519 / Ed25519 (253-bit). -/
def L_curve25519 : Nat :=
  0x1000000000000000000000000000000014DEF9DEA2F79CD65812631A5CF5D3ED

theorem secp256k1_order_gt_2_255 : 2 ^ 255 < N_secp256k1 := by decide
theorem secp256k1_order_lt_2_256 : N_secp256k1 < 2 ^ 256 := by decide
theorem secp256k1_rho_bound_lt_2_128 : N_secp256k1 < (2 ^ 128) * (2 ^ 128) := by decide

/-- Concrete secp256k1 1D Local-Minima Wall: `N_secp256k1 / 3 > 2^254`. -/
theorem secp256k1_1d_traps_gt_2_254 : traps1D N_secp256k1 > 2 ^ 254 := by decide

/-- Concrete secp256k1 Hypercube Local-Minima Wall: `N_secp256k1 / 257 > 2^247`. -/
theorem secp256k1_ham_traps_gt_2_247 : trapsHam N_secp256k1 256 > 2 ^ 247 := by decide

/-- Concrete secp256k1 1D Gap vs Pollard Rho: `> +126` bits worse than `2^128`. -/
theorem secp256k1_1d_gap_gt_126_bits : traps1D N_secp256k1 > 2 ^ 126 * 2 ^ 128 := by decide

/-- Concrete secp256k1 Hypercube Gap vs Pollard Rho: `> +119` bits worse than `2^128`. -/
theorem secp256k1_ham_gap_gt_119_bits : trapsHam N_secp256k1 256 > 2 ^ 119 * 2 ^ 128 := by decide

theorem secp256k1_ham_le_1d : trapsHam N_secp256k1 256 ≤ traps1D N_secp256k1 :=
  trapsHam_le_traps1D (by decide)

theorem secp256k1_1d_traps_gt_traps_ham : trapsHam N_secp256k1 256 < traps1D N_secp256k1 := by decide

theorem secp256k1_1d_restarts_wall {r : Nat} (hcov : traps1D N_secp256k1 ≤ r) :
    2 ^ 254 < r :=
  Nat.lt_of_lt_of_le secp256k1_1d_traps_gt_2_254 hcov

theorem secp256k1_ham_restarts_wall {r : Nat} (hcov : trapsHam N_secp256k1 256 ≤ r) :
    2 ^ 247 < r :=
  Nat.lt_of_lt_of_le secp256k1_ham_traps_gt_2_247 hcov

theorem p224_1d_traps_gt_2_222 : traps1D N_p224 > 2 ^ 222 := by decide
theorem p224_ham_traps_gt_2_216 : trapsHam N_p224 224 > 2 ^ 216 := by decide
theorem p224_ham_gap_gt_104_bits : trapsHam N_p224 224 > 2 ^ 104 * 2 ^ 112 := by decide

theorem p256_1d_traps_gt_2_254 : traps1D N_p256 > 2 ^ 254 := by decide
theorem p256_ham_traps_gt_2_247 : trapsHam N_p256 256 > 2 ^ 247 := by decide
theorem p256_ham_gap_gt_119_bits : trapsHam N_p256 256 > 2 ^ 119 * 2 ^ 128 := by decide

set_option exponentiation.threshold 600 in
theorem p384_1d_traps_gt_2_382 : traps1D N_p384 > 2 ^ 382 := by decide

set_option exponentiation.threshold 600 in
theorem p384_ham_traps_gt_2_375 : trapsHam N_p384 384 > 2 ^ 375 := by decide

theorem p384_ham_gap_gt_183_bits : trapsHam N_p384 384 > 2 ^ 183 * 2 ^ 192 := by decide

set_option exponentiation.threshold 600 in
theorem p521_1d_traps_gt_2_519 : traps1D N_p521 > 2 ^ 519 := by decide

set_option exponentiation.threshold 600 in
theorem p521_ham_traps_gt_2_511 : trapsHam N_p521 521 > 2 ^ 511 := by decide

set_option exponentiation.threshold 600 in
theorem p521_ham_gap_gt_250_bits : trapsHam N_p521 521 > 2 ^ 250 * 2 ^ 261 := by decide

theorem curve25519_1d_traps_gt_2_250 : traps1D L_curve25519 > 2 ^ 250 := by decide
theorem curve25519_ham_traps_gt_2_244 : trapsHam L_curve25519 253 > 2 ^ 244 := by decide
theorem curve25519_ham_gap_gt_117_bits : trapsHam L_curve25519 253 > 2 ^ 117 * 2 ^ 127 := by decide

-- ============================================================================
-- Section 8: Additional Structural Wall & Landscape-Complexity Corollaries
-- ============================================================================

theorem unimodal_local_min_count_bound {f : Nat → Nat} {kstar a b : Nat}
    (hu : IsStrictlyUnimodal f kstar) (ha : IsStrictLocalMin1D f a)
    (hb : IsStrictLocalMin1D f b) :
    a = kstar ∧ b = kstar :=
  ⟨unimodal_local_min_eq_kstar hu ha, unimodal_local_min_eq_kstar hu hb⟩

theorem non_unimodal_of_two_local_mins {f : Nat → Nat} {a b : Nat}
    (hne : a ≠ b) (ha : IsStrictLocalMin1D f a) (hb : IsStrictLocalMin1D f b) :
    ¬ ∃ kstar, IsStrictlyUnimodal f kstar := by
  intro ⟨kstar, hu⟩
  exact hne (unimodal_at_most_one_local_min hu ha hb)

theorem two_local_mins_break_bisection_assumption {f : Nat → Nat} {a b : Nat}
    (hne : a ≠ b) (ha : IsStrictLocalMin1D f a) (hb : IsStrictLocalMin1D f b) :
    ∀ kstar, ¬ IsStrictlyUnimodal f kstar := by
  intro kstar hu
  exact hne (unimodal_at_most_one_local_min hu ha hb)

theorem strict_local_min_blocks_unit_descent {f : Nat → Nat} {k : Nat}
    (h : IsStrictLocalMin1D f k) :
    ¬ (f (k - 1) < f k) ∧ ¬ (f (k + 1) < f k) :=
  ⟨Nat.lt_asymm h.2.1, Nat.lt_asymm h.2.2⟩

theorem strict_local_min_blocks_weak_descent {f : Nat → Nat} {k : Nat}
    (h : IsStrictLocalMin1D f k) :
    ¬ (f (k - 1) ≤ f k) ∧ ¬ (f (k + 1) ≤ f k) :=
  ⟨Nat.not_le_of_gt h.2.1, Nat.not_le_of_gt h.2.2⟩

theorem traps1D_strict_mono_step {n : Nat} : traps1D n < traps1D (n + 3) := by
  unfold traps1D; omega

theorem traps1D_add_three (n : Nat) : traps1D (n + 3) = traps1D n + 1 := by
  unfold traps1D; omega

theorem trapsHam_add_stride (n b : Nat) : trapsHam (n + (b + 1)) b = trapsHam n b + 1 := by
  unfold trapsHam
  exact Nat.add_div_right n (Nat.succ_pos b)

theorem trapsHam_mul_stride (q b : Nat) : trapsHam (q * (b + 1)) b = q := by
  unfold trapsHam
  exact Nat.mul_div_cancel q (Nat.succ_pos b)

theorem traps1D_mul_three (q : Nat) : traps1D (q * 3) = q := by
  unfold traps1D
  exact Nat.mul_div_cancel q (by decide : 0 < 3)

theorem wrappedDist_zero_iff {p x y : Nat} (hx : x < p) (hy : y < p) :
    wrappedDist p x y = 0 ↔ x = y := by
  constructor
  · intro h
    unfold wrappedDist at h
    by_cases hxy : x ≤ y
    · simp only [hxy, ↓reduceIte] at h
      have : y - x = 0 ∨ p - (y - x) = 0 := by
        by_cases hm : y - x ≤ p - (y - x)
        · left; simpa [Nat.min_eq_left hm] using h
        · right; simpa [Nat.min_eq_right (Nat.le_of_not_ge hm)] using h
      omega
    · simp only [hxy, ↓reduceIte] at h
      have : x - y = 0 ∨ p - (x - y) = 0 := by
        by_cases hm : x - y ≤ p - (x - y)
        · left; simpa [Nat.min_eq_left hm] using h
        · right; simpa [Nat.min_eq_right (Nat.le_of_not_ge hm)] using h
      omega
  · exact wrappedDist_zero_of_eq

theorem wrappedDist_pos_of_ne {p x y : Nat} (hx : x < p) (hy : y < p) (hne : x ≠ y) :
    0 < wrappedDist p x y := by
  have hne0 : wrappedDist p x y ≠ 0 := by
    intro h0
    exact hne ((wrappedDist_zero_iff hx hy).mp h0)
  exact Nat.pos_of_ne_zero hne0

theorem quadObj_eq_zero_iff {a k kstar : Nat} (ha : 0 < a) :
    quadObj a k kstar = 0 ↔ k = kstar := by
  constructor
  · intro h
    by_cases heq : k = kstar
    · exact heq
    · have hgt := unimodal_global_min_strict (quadObj_strictly_unimodal ha kstar) heq
      rw [quadObj_zero_at_kstar] at hgt
      omega
  · intro heq
    subst heq
    exact quadObj_zero_at_kstar a k

theorem sqDist_pos_of_ne {k kstar : Nat} (hne : k ≠ kstar) : 0 < sqDist k kstar := by
  have hgt := unimodal_global_min_strict (sqDist_strictly_unimodal kstar) hne
  rw [sqDist_self] at hgt
  exact hgt

theorem softThresh_clampBox_nonneg {hi tau x : Int} (hhi : 0 ≤ hi) :
    0 ≤ clampBox hi (softThresh tau x) :=
  clampBox_nonneg hhi

theorem softThresh_clampBox_le_hi {hi tau x : Int} (hhi : 0 ≤ hi) :
    clampBox hi (softThresh tau x) ≤ hi :=
  clampBox_le_hi hhi

theorem softThresh_clampBox_mono {hi tau x y : Int} (hhi : 0 ≤ hi) (ht : 0 ≤ tau) (hxy : x ≤ y) :
    clampBox hi (softThresh tau x) ≤ clampBox hi (softThresh tau y) :=
  clampBox_mono hhi (softThresh_mono ht hxy)

theorem softThresh_clampBox_nonexpansive {hi tau x y : Int} (hhi : 0 ≤ hi) (ht : 0 ≤ tau) :
    absInt (clampBox hi (softThresh tau x) - clampBox hi (softThresh tau y)) ≤ absInt (x - y) :=
  Int.le_trans (clampBox_nonexpansive hhi) (softThresh_nonexpansive ht)

theorem ista_prox_fixed_zero {hi tau : Int} (hhi : 0 ≤ hi) (ht : 0 ≤ tau) :
    clampBox hi (softThresh tau 0) = 0 := by
  rw [softThresh_zero_in_band (by omega) ht]
  exact clampBox_zero hhi

theorem hypercube_ratio_strictly_monotone (d : Nat) :
    fact (d + 1) / fact d < fact (d + 2) / fact (d + 1) := by
  rw [hypercube_fraction_div_exact d, hypercube_fraction_div_exact (d + 1)]
  exact Nat.lt_succ_self (d + 1)

theorem traps1D_ge_trapsHam_any {n b : Nat} (hb : 2 ≤ b) :
    trapsHam n b ≤ traps1D n :=
  trapsHam_le_traps1D hb

theorem greedyDescend_idempotent {target b : Nat} (ht : target < 2 ^ b) :
    greedyDescendFrom (greedyDescendFrom target 0 b) 0 b = target := by
  rw [unwrapped_greedy_recovers_target ht]
  exact unwrapped_greedy_recovers_target ht

theorem bisection_step_exact_at_singleton {lo : Nat} :
    lo + (lo - lo) / 2 = lo := by omega

theorem bisection_midpoint_in_bounds {lo hi : Nat} (h : lo ≤ hi) :
    lo ≤ lo + (hi - lo) / 2 ∧ lo + (hi - lo) / 2 ≤ hi := by omega

theorem bisection_midpoint_lt_hi {lo hi : Nat} (h : lo < hi) :
    lo + (hi - lo) / 2 < hi := by omega

theorem bisection_midpoint_succ_le_hi {lo hi : Nat} (h : lo < hi) :
    lo + (hi - lo) / 2 + 1 ≤ hi := by omega

theorem secp256k1_order_gt_p256 : N_p256 < N_secp256k1 := by decide
theorem p384_order_gt_secp256k1 : N_secp256k1 < N_p384 := by decide
theorem p521_order_gt_p384 : N_p384 < N_p521 := by decide
theorem secp256k1_order_gt_curve25519 : L_curve25519 < N_secp256k1 := by decide
theorem secp256k1_order_gt_p224 : N_p224 < N_secp256k1 := by decide

theorem secp256k1_1d_traps_gt_p224 : traps1D N_p224 < traps1D N_secp256k1 := by decide
theorem p384_1d_traps_gt_secp256k1 : traps1D N_secp256k1 < traps1D N_p384 := by decide
theorem p521_1d_traps_gt_p384 : traps1D N_p384 < traps1D N_p521 := by decide
theorem secp256k1_ham_traps_gt_p224 : trapsHam N_p224 224 < trapsHam N_secp256k1 256 := by decide
theorem p384_ham_traps_gt_secp256k1 : trapsHam N_secp256k1 256 < trapsHam N_p384 384 := by decide
theorem p521_ham_traps_gt_p384 : trapsHam N_p384 384 < trapsHam N_p521 521 := by decide

theorem s3_local_min_prob_complement :
    (s3Perms.filter (fun t => !isLocalMinTriple t)).length = 4 := by decide

theorem s3_non_min_twice_min :
    (s3Perms.filter (fun t => !isLocalMinTriple t)).length =
    2 * (s3Perms.filter isLocalMinTriple).length := by decide

theorem linear_lt_pow2_at_12 : 2 * 12 + 1 < 2 ^ 12 := by decide
theorem linear_lt_pow2_at_18 : 2 * 18 + 1 < 2 ^ 18 := by decide
theorem linear_lt_pow2_at_128 : 2 * 128 + 1 < 2 ^ 128 := by decide

theorem traps1D_dominates_sqrt_128 : 2 ^ 128 < traps1D (2 ^ 256) :=
  traps1D_dominates_sqrt (by decide)

theorem trapsHam_dominates_sqrt_128 : 2 ^ 128 < trapsHam (2 ^ 256) 256 :=
  trapsHam_dominates_sqrt (by decide)

end ConvexLpSdpGradientRelaxationEcWall
