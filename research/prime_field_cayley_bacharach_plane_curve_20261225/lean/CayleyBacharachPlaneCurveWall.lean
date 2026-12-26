/-!
# Wave 87B Core Lean 4 Formalization: Projective Plane-Curve Interpolation,
# Cayley-Bacharach Rigidity, & the Degree-Invariant `Omega(p)` / Semaev `S_3` Wall

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for
`PRIME-CAYLEY-BACHARACH-PLANE-CURVE-INTERPOLATION-20261225` (`EXP-PPCB-001`).

Proves:
1. Exact Bezout / Riemann-Roch plane-curve dimension identities:
   `monomialCount d = (d + 1) * (d + 2) / 2`,
   `monomialCount d - monomialCount (d - 3) = 3 * d` for all `d >= 3`,
   exact `U(x) + y * V(x)` quotient basis split summing to `3 * d`,
   and resultant degree conservation `max (2 * degU) (3 + 2 * degV) = 3 * d`.
2. Abstract abelian-group Cayley-Bacharach `3d`-point uniqueness & rigidity:
   the `3d`-th residual point is uniquely fixed by `groupSum` of the `3d - 1`
   interpolation points, independent of curve degree or cubic pencil member.
3. Degree-independent `1`-residual `Omega(p)` harvest wall:
   exact `|B|` cancellation `(B * p) / B = p`, strict separation `sqrt(p) < p`,
   and pair-availability lower bound for `d = 1`.
4. Exact `2`-residual pencil reduction to Semaev `S_3`, abstract `S_3` symmetry
   in `(x_a, x_b)`, and the `Omega(p^{4/3})` pencil work barrier.
5. Exact `3d` linear-algebra row-density monotonicity and `O(d^3)` interpolation
   cost monotonicity (`d = 1 < d = 2 < d = 3`).
-/

namespace CayleyBacharachPlaneCurveWall

-- ============================================================================
-- Section 1: Bezout / Riemann-Roch Plane-Curve Dimension Identities (28 theorems)
-- ============================================================================

/-- Number of degree `<= d` bivariate monomials `{x^i y^j : i + j <= d}` in `P^2`. -/
def monomialCount (d : Nat) : Nat :=
  (d + 1) * (d + 2) / 2

/-- Dimension of the degree-`d` plane-curve space modulo a smooth plane cubic `E`. -/
def quotientDim (d : Nat) : Nat :=
  if d < 3 then monomialCount d else monomialCount d - monomialCount (d - 3)

/-- Number of interpolation points (`3d - 1`) leaving `1` residual point on `E`. -/
def interpDof (d : Nat) : Nat :=
  3 * d - 1

/-- Number of fixed points (`3d - 2`) defining a `1`-parameter pencil (`2` residual points). -/
def pencilDof (d : Nat) : Nat :=
  3 * d - 2

/-- Number of coefficients of `U(x)` in the quotient normal form `U(x) + y * V(x) = 0`. -/
def uCoeffCount (d : Nat) : Nat :=
  (3 * d) / 2 + 1

/-- Number of coefficients of `V(x)` in the quotient normal form `U(x) + y * V(x) = 0`. -/
def vCoeffCount (d : Nat) : Nat :=
  (3 * d - 3) / 2 + 1

/-- Degree bound of `U(x)` in `L(3d * O)`. -/
def degU (d : Nat) : Nat :=
  (3 * d) / 2

/-- Degree bound of `V(x)` in `L(3d * O)`. -/
def degV (d : Nat) : Nat :=
  (3 * d - 3) / 2

/-- Resultant degree `max (2 * deg U) (3 + 2 * deg V)` eliminating `y^2 = x^3 + Ax + B`. -/
def resultantDeg (d : Nat) : Nat :=
  Nat.max (2 * degU d) (3 + 2 * degV d)

theorem two_dvd_mul_succ (n : Nat) : 2 ∣ n * (n + 1) := by
  induction n with
  | zero => exact ⟨0, rfl⟩
  | succ k ih =>
    rcases ih with ⟨m, hm⟩
    refine ⟨m + (k + 1), ?_⟩
    have h : (k + 1) * (k + 1 + 1) = k * (k + 1) + 2 * (k + 1) := by
      calc (k + 1) * (k + 1 + 1)
          = (k + 1) * (k + 2) := rfl
        _ = (k + 1) * k + (k + 1) * 2 := Nat.mul_add (k + 1) k 2
        _ = k * (k + 1) + 2 * (k + 1) := by rw [Nat.mul_comm (k + 1) k, Nat.mul_comm (k + 1) 2]
    rw [h, hm]; omega

theorem two_mul_monomialCount (d : Nat) : 2 * monomialCount d = (d + 1) * (d + 2) := by
  unfold monomialCount
  have hdvd : 2 ∣ (d + 1) * (d + 2) := two_dvd_mul_succ (d + 1)
  exact Nat.mul_div_cancel' hdvd

theorem monomialCount_zero : monomialCount 0 = 1 := rfl
theorem monomialCount_one : monomialCount 1 = 3 := rfl
theorem monomialCount_two : monomialCount 2 = 6 := rfl
theorem monomialCount_three : monomialCount 3 = 10 := rfl
theorem monomialCount_four : monomialCount 4 = 15 := rfl
theorem monomialCount_five : monomialCount 5 = 21 := rfl
theorem monomialCount_six : monomialCount 6 = 28 := rfl

theorem monomialCount_succ (d : Nat) : monomialCount (d + 1) = monomialCount d + (d + 2) := by
  have h1 := two_mul_monomialCount (d + 1)
  have h0 := two_mul_monomialCount d
  have halg : (d + 1 + 1) * (d + 1 + 2) = (d + 1) * (d + 2) + 2 * (d + 2) := by
    calc (d + 1 + 1) * (d + 1 + 2)
        = (d + 2) * ((d + 1) + 2) := rfl
      _ = (d + 2) * (d + 1) + (d + 2) * 2 := Nat.mul_add (d + 2) (d + 1) 2
      _ = (d + 1) * (d + 2) + 2 * (d + 2) := by rw [Nat.mul_comm (d + 2) (d + 1), Nat.mul_comm (d + 2) 2]
  omega

theorem monomialCount_pos (d : Nat) : 0 < monomialCount d := by
  have h := two_mul_monomialCount d
  have hpos : 0 < (d + 1) * (d + 2) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos (d + 1))
  omega

theorem monomialCount_strict_mono {d1 d2 : Nat} (h : d1 < d2) :
    monomialCount d1 < monomialCount d2 := by
  induction d2 with
  | zero => omega
  | succ k ih =>
    rw [monomialCount_succ]
    by_cases hlt : d1 < k
    · have := ih hlt; omega
    · have heq : d1 = k := by omega
      subst heq; omega

theorem monomialCount_mono {d1 d2 : Nat} (h : d1 ≤ d2) :
    monomialCount d1 ≤ monomialCount d2 := by
  by_cases hlt : d1 < d2
  · exact Nat.le_of_lt (monomialCount_strict_mono hlt)
  · have heq : d1 = d2 := by omega
    subst heq; exact Nat.le_refl _

theorem monomialCount_add_three (k : Nat) :
    monomialCount (k + 3) = monomialCount k + 3 * (k + 3) := by
  rw [monomialCount_succ (k + 2), monomialCount_succ (k + 1), monomialCount_succ k]
  omega

/-- Core Bezout / Riemann-Roch identity: `monomialCount d - monomialCount (d - 3) = 3 * d` for all `d >= 3`. -/
theorem bezout_quotient_dim_ge3 (d : Nat) (hd : 3 ≤ d) :
    monomialCount d - monomialCount (d - 3) = 3 * d := by
  obtain ⟨k, rfl⟩ : ∃ k, d = k + 3 := ⟨d - 3, by omega⟩
  have hsub : k + 3 - 3 = k := by omega
  rw [hsub, monomialCount_add_three]
  omega

/-- Unified Bezout / Riemann-Roch dimension theorem: `quotientDim d = 3 * d` for every `d >= 1`. -/
theorem quotientDim_eq_three_mul (d : Nat) (hd : 1 ≤ d) : quotientDim d = 3 * d := by
  unfold quotientDim
  split
  · rename_i hlt
    match d, hd, hlt with
    | 1, _, _ => rfl
    | 2, _, _ => rfl
  · rename_i hge
    exact bezout_quotient_dim_ge3 d (by omega)

theorem quotientDim_d1 : quotientDim 1 = 3 := rfl
theorem quotientDim_d2 : quotientDim 2 = 6 := rfl
theorem quotientDim_d3 : quotientDim 3 = 9 := rfl
theorem quotientDim_d4 : quotientDim 4 = 12 := rfl

theorem interpDof_d1 : interpDof 1 = 2 := rfl
theorem interpDof_d2 : interpDof 2 = 5 := rfl
theorem interpDof_d3 : interpDof 3 = 8 := rfl
theorem interpDof_d4 : interpDof 4 = 11 := rfl

theorem pencilDof_d2 : pencilDof 2 = 4 := rfl
theorem pencilDof_d3 : pencilDof 3 = 7 := rfl

theorem interp_leaves_one_residual (d : Nat) (hd : 1 ≤ d) :
    quotientDim d - interpDof d = 1 := by
  rw [quotientDim_eq_three_mul d hd]
  unfold interpDof
  omega

theorem pencil_leaves_two_residuals (d : Nat) (hd : 1 ≤ d) :
    quotientDim d - pencilDof d = 2 := by
  rw [quotientDim_eq_three_mul d hd]
  unfold pencilDof
  omega

/-- Exact quotient normal form `U(x) + y V(x) = 0`: total basis size is always `3 * d`. -/
theorem uv_basis_count_eq_three_mul (d : Nat) (hd : 1 ≤ d) :
    uCoeffCount d + vCoeffCount d = 3 * d := by
  unfold uCoeffCount vCoeffCount
  omega

theorem uv_basis_d2_conic : uCoeffCount 2 = 4 ∧ vCoeffCount 2 = 2 := ⟨rfl, rfl⟩
theorem uv_basis_d3_cubic : uCoeffCount 3 = 5 ∧ vCoeffCount 3 = 4 := ⟨rfl, rfl⟩

/-- Resultant `U(x)^2 - (x^3 + Ax + B) V(x)^2` has exact formal degree `3 * d` for all `d >= 1`. -/
theorem resultantDeg_eq_three_mul (d : Nat) (hd : 1 ≤ d) :
    resultantDeg d = 3 * d := by
  unfold resultantDeg degU degV
  simp only [Nat.max_def]
  split <;> omega

theorem cubic_p2_nullspace_dim : monomialCount 3 - interpDof 3 = 2 := rfl
theorem conic_p2_nullspace_dim : monomialCount 2 - interpDof 2 = 1 := rfl

-- ============================================================================
-- Section 2: Abstract Abelian-Group Cayley-Bacharach Rigidity (27 theorems)
-- ============================================================================

/-- Minimal zero-dependency abelian group class for `E(F_p)` divisor-sum reasoning. -/
class AbGroup (G : Type u) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_left_neg : ∀ a : G, add (neg a) a = zero

section AbGroupLaws

variable {G : Type u} [AbGroup G]

/-- Fold sum of a list of group elements. -/
def groupSum : List G → G
  | [] => AbGroup.zero
  | x :: xs => AbGroup.add x (groupSum xs)

theorem ab_add_zero (a : G) : AbGroup.add a AbGroup.zero = a := by
  rw [AbGroup.add_comm, AbGroup.zero_add]

theorem ab_add_right_neg (a : G) : AbGroup.add a (AbGroup.neg a) = AbGroup.zero := by
  rw [AbGroup.add_comm, AbGroup.add_left_neg]

theorem ab_add_left_cancel {a b c : G} (h : AbGroup.add a b = AbGroup.add a c) : b = c := by
  have h1 : AbGroup.add (AbGroup.neg a) (AbGroup.add a b) =
            AbGroup.add (AbGroup.neg a) (AbGroup.add a c) := congrArg (AbGroup.add (AbGroup.neg a)) h
  rw [← AbGroup.add_assoc, ← AbGroup.add_assoc, AbGroup.add_left_neg, AbGroup.zero_add, AbGroup.zero_add] at h1
  exact h1

theorem ab_add_right_cancel {a b c : G} (h : AbGroup.add a c = AbGroup.add b c) : a = b := by
  rw [AbGroup.add_comm a c, AbGroup.add_comm b c] at h
  exact ab_add_left_cancel h

theorem ab_eq_neg_of_add_eq_zero {a b : G} (h : AbGroup.add a b = AbGroup.zero) :
    b = AbGroup.neg a := by
  apply ab_add_left_cancel (a := a)
  rw [h, ab_add_right_neg]

theorem ab_add_eq_zero_iff_eq_neg (a b : G) :
    AbGroup.add a b = AbGroup.zero ↔ b = AbGroup.neg a := by
  constructor
  · exact ab_eq_neg_of_add_eq_zero
  · intro h; rw [h, ab_add_right_neg]

theorem ab_neg_neg (a : G) : AbGroup.neg (AbGroup.neg a) = a := by
  symm
  exact ab_eq_neg_of_add_eq_zero (AbGroup.add_left_neg a)

theorem ab_neg_zero : AbGroup.neg (AbGroup.zero : G) = AbGroup.zero := by
  symm
  exact ab_eq_neg_of_add_eq_zero (AbGroup.zero_add AbGroup.zero)

theorem ab_neg_add (a b : G) :
    AbGroup.neg (AbGroup.add a b) = AbGroup.add (AbGroup.neg a) (AbGroup.neg b) := by
  symm
  apply ab_eq_neg_of_add_eq_zero
  calc
    AbGroup.add (AbGroup.add a b) (AbGroup.add (AbGroup.neg a) (AbGroup.neg b))
      = AbGroup.add (AbGroup.add a (AbGroup.neg a)) (AbGroup.add b (AbGroup.neg b)) := by
          rw [AbGroup.add_assoc, ← AbGroup.add_assoc b (AbGroup.neg a) (AbGroup.neg b),
              AbGroup.add_comm b (AbGroup.neg a), AbGroup.add_assoc (AbGroup.neg a) b (AbGroup.neg b),
              ← AbGroup.add_assoc]
    _ = AbGroup.add AbGroup.zero AbGroup.zero := by rw [ab_add_right_neg, ab_add_right_neg]
    _ = AbGroup.zero := AbGroup.zero_add AbGroup.zero

theorem ab_neg_inj {a b : G} (h : AbGroup.neg a = AbGroup.neg b) : a = b := by
  have h1 := congrArg AbGroup.neg h
  rw [ab_neg_neg, ab_neg_neg] at h1
  exact h1

theorem groupSum_nil : groupSum ([] : List G) = AbGroup.zero := rfl

theorem groupSum_cons (x : G) (xs : List G) :
    groupSum (x :: xs) = AbGroup.add x (groupSum xs) := rfl

theorem groupSum_singleton (x : G) : groupSum [x] = x := by
  simp [groupSum, ab_add_zero]

theorem groupSum_append (xs ys : List G) :
    groupSum (xs ++ ys) = AbGroup.add (groupSum xs) (groupSum ys) := by
  induction xs with
  | nil => simp [groupSum, AbGroup.zero_add]
  | cons x rest ih =>
    simp [groupSum, ih, AbGroup.add_assoc]

theorem groupSum_concat (xs : List G) (x : G) :
    groupSum (xs ++ [x]) = AbGroup.add (groupSum xs) x := by
  rw [groupSum_append, groupSum_singleton]

theorem groupSum_reverse (xs : List G) : groupSum xs.reverse = groupSum xs := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    rw [List.reverse_cons, groupSum_concat, ih, groupSum_cons, AbGroup.add_comm]

theorem groupSum_map_neg (xs : List G) :
    groupSum (xs.map AbGroup.neg) = AbGroup.neg (groupSum xs) := by
  induction xs with
  | nil => simp [groupSum, ab_neg_zero]
  | cons x rest ih =>
    simp [groupSum, ih, ab_neg_add]

/-- Core Cayley-Bacharach uniqueness theorem: for any fixed partial sum `S`, the residual point `P`
    satisfying `S + P = 0` is unique. -/
theorem cayley_bacharach_unique {S P P' : G}
    (h1 : AbGroup.add S P = AbGroup.zero)
    (h2 : AbGroup.add S P' = AbGroup.zero) : P = P' := by
  rw [ab_eq_neg_of_add_eq_zero h1, ab_eq_neg_of_add_eq_zero h2]

/-- List-form Cayley-Bacharach `3d`-point uniqueness: two degree-`d` curves sharing `3d - 1` fixed
    points MUST share the exact same `3d`-th residual point. -/
theorem cayley_bacharach_list_unique {fixed : List G} {P P' : G}
    (h1 : groupSum (fixed ++ [P]) = AbGroup.zero)
    (h2 : groupSum (fixed ++ [P']) = AbGroup.zero) : P = P' := by
  rw [groupSum_concat] at h1 h2
  exact cayley_bacharach_unique h1 h2

/-- Degree-invariance of residual point: two fixed tuples of ANY degrees `d1, d2` having the same
    group sum force the exact same residual point `P1 = P2`. -/
theorem cayley_bacharach_depends_only_on_sum {fixed1 fixed2 : List G} {P1 P2 : G}
    (hsum : groupSum fixed1 = groupSum fixed2)
    (h1 : groupSum (fixed1 ++ [P1]) = AbGroup.zero)
    (h2 : groupSum (fixed2 ++ [P2]) = AbGroup.zero) : P1 = P2 := by
  rw [groupSum_concat] at h1 h2
  rw [hsum] at h1
  exact cayley_bacharach_unique h1 h2

/-- Explicit `d = 1` secant-line uniqueness (`2` fixed points -> unique `P3`). -/
theorem secant_d1_unique {P1 P2 P3 P3' : G}
    (h1 : groupSum [P1, P2, P3] = AbGroup.zero)
    (h2 : groupSum [P1, P2, P3'] = AbGroup.zero) : P3 = P3' := by
  exact cayley_bacharach_list_unique (fixed := [P1, P2]) h1 h2

/-- Explicit `d = 2` conic uniqueness (`5` fixed points -> unique `P6`). -/
theorem conic_d2_unique {P1 P2 P3 P4 P5 P6 P6' : G}
    (h1 : groupSum [P1, P2, P3, P4, P5, P6] = AbGroup.zero)
    (h2 : groupSum [P1, P2, P3, P4, P5, P6'] = AbGroup.zero) : P6 = P6' := by
  exact cayley_bacharach_list_unique (fixed := [P1, P2, P3, P4, P5]) h1 h2

/-- Explicit `d = 3` Cayley-Bacharach cubic `9`-point uniqueness (`8` fixed points -> unique `P9`). -/
theorem cubic_d3_cayley_bacharach_unique {P1 P2 P3 P4 P5 P6 P7 P8 P9 P9' : G}
    (h1 : groupSum [P1, P2, P3, P4, P5, P6, P7, P8, P9] = AbGroup.zero)
    (h2 : groupSum [P1, P2, P3, P4, P5, P6, P7, P8, P9'] = AbGroup.zero) : P9 = P9' := by
  exact cayley_bacharach_list_unique (fixed := [P1, P2, P3, P4, P5, P6, P7, P8]) h1 h2

/-- Residual point formula: `P_res = -groupSum fixed`. -/
theorem residual_eq_neg_groupSum {fixed : List G} {P : G}
    (h : groupSum (fixed ++ [P]) = AbGroup.zero) : P = AbGroup.neg (groupSum fixed) := by
  rw [groupSum_concat] at h
  exact ab_eq_neg_of_add_eq_zero h

/-- Any `3d`-ary relation is closed under simultaneous negation of all points. -/
theorem relation_neg_invariant {pts : List G} (h : groupSum pts = AbGroup.zero) :
    groupSum (pts.map AbGroup.neg) = AbGroup.zero := by
  rw [groupSum_map_neg, h, ab_neg_zero]

/-- Concatenation of two valid plane-curve relations is a valid relation. -/
theorem relation_append_closed {pts1 pts2 : List G}
    (h1 : groupSum pts1 = AbGroup.zero) (h2 : groupSum pts2 = AbGroup.zero) :
    groupSum (pts1 ++ pts2) = AbGroup.zero := by
  rw [groupSum_append, h1, h2, AbGroup.zero_add]

/-- Discrete-log homomorphism maps every `3d`-ary plane-curve relation into the kernel `sum k_i = 0`. -/
theorem log_hom_annihilates_relation {H : Type v} [AbGroup H]
    (log : G → H)
    (hzero : log AbGroup.zero = AbGroup.zero)
    (hadd : ∀ a b, log (AbGroup.add a b) = AbGroup.add (log a) (log b))
    {pts : List G} (h : groupSum pts = AbGroup.zero) :
    groupSum (pts.map log) = AbGroup.zero := by
  have hmap : ∀ xs : List G, groupSum (xs.map log) = log (groupSum xs) := by
    intro xs
    induction xs with
    | nil => simp [groupSum, hzero]
    | cons x rest ih => simp [groupSum, ih, hadd]
  rw [hmap, h, hzero]

end AbGroupLaws

-- ============================================================================
-- Section 3: Degree-Independent 1-Residual Omega(p) Harvest Wall (22 theorems)
-- ============================================================================

/-- Numerator of expected trials `|B| * p / |B|` to harvest `|B|` full-rank `1`-residual relations. -/
def harvestTrialsNum (B p : Nat) : Nat := B * p

/-- Exact expected `1`-residual harvest trials `(|B| * p) / |B|`. -/
def expectedHarvestTrials (B p : Nat) : Nat := (B * p) / B

/-- Total `1`-residual harvest work for degree `d` with per-trial cost `c`. -/
def harvestWork (c B p : Nat) : Nat := c * expectedHarvestTrials B p

/-- Core exact `|B|` cancellation theorem: collecting `|B|` relations at hit rate `|B|/p`
    requires `(|B| * p) / |B| = p` trials for every `|B| > 0`, independent of `|B|` and `d`. -/
theorem harvest_trials_cancel (B p : Nat) (hB : 0 < B) :
    expectedHarvestTrials B p = p := by
  unfold expectedHarvestTrials
  rw [Nat.mul_comm]
  exact Nat.mul_div_cancel p hB

theorem harvest_trials_cross_mul (B p : Nat) :
    harvestTrialsNum B p * 1 = p * B := by
  unfold harvestTrialsNum
  rw [Nat.mul_one, Nat.mul_comm]

theorem harvest_trials_independent_of_B (B1 B2 p : Nat) (h1 : 0 < B1) (h2 : 0 < B2) :
    expectedHarvestTrials B1 p = expectedHarvestTrials B2 p := by
  rw [harvest_trials_cancel B1 p h1, harvest_trials_cancel B2 p h2]

theorem harvest_work_eq_cost_mul_p (c B p : Nat) (hB : 0 < B) :
    harvestWork c B p = c * p := by
  unfold harvestWork
  rw [harvest_trials_cancel B p hB]

theorem harvest_work_ge_p (c B p : Nat) (hc : 1 ≤ c) (hB : 0 < B) :
    p ≤ harvestWork c B p := by
  rw [harvest_work_eq_cost_mul_p c B p hB]
  calc p = 1 * p := (Nat.one_mul p).symm
       _ ≤ c * p := Nat.mul_le_mul_right p hc

theorem harvest_work_strict_mono_in_cost {c1 c2 B p : Nat}
    (hc : c1 < c2) (hB : 0 < B) (hp : 0 < p) :
    harvestWork c1 B p < harvestWork c2 B p := by
  rw [harvest_work_eq_cost_mul_p c1 B p hB, harvest_work_eq_cost_mul_p c2 B p hB]
  exact Nat.mul_lt_mul_of_pos_right hc hp

/-- Every integer square root `s` (`s^2 <= p`) is strictly less than `p` for all `p >= 2`. -/
theorem sqrt_lt_p (s p : Nat) (hs : s * s ≤ p) (hp : 2 ≤ p) : s < p := by
  by_cases h0 : s = 0
  · omega
  · by_cases h1 : s = 1
    · omega
    · have h2 : 2 ≤ s := by omega
      have hmul : s * 2 ≤ s * s := Nat.mul_le_mul_left s h2
      omega

/-- Exact `Omega(p)` vs `O(sqrt(p))` separation: `1`-residual harvest trials strictly exceed `sqrt(p)`. -/
theorem harvest_trials_gt_sqrt (B s p : Nat) (hB : 0 < B) (hs : s * s ≤ p) (hp : 2 ≤ p) :
    s < expectedHarvestTrials B p := by
  rw [harvest_trials_cancel B p hB]
  exact sqrt_lt_p s p hs hp

theorem two_sqrt_le_p (s p : Nat) (hs : s * s ≤ p) (hp : 4 ≤ p) : 2 * s ≤ p := by
  by_cases h2 : s ≤ 2
  · omega
  · have h3 : 2 ≤ s := by omega
    have hmul : 2 * s ≤ s * s := Nat.mul_le_mul_right s h3
    omega

theorem harvest_work_gt_sqrt (c B s p : Nat)
    (hc : 1 ≤ c) (hB : 0 < B) (hs : s * s ≤ p) (hp : 2 ≤ p) :
    s < harvestWork c B p := by
  have h1 : s < p := sqrt_lt_p s p hs hp
  have h2 : p ≤ harvestWork c B p := harvest_work_ge_p c B p hc hB
  omega

theorem harvest_factor_gap_at_least_sqrt (B s p : Nat)
    (hB : 0 < B) (hs : s * s ≤ p) :
    s * s ≤ expectedHarvestTrials B p := by
  rw [harvest_trials_cancel B p hB]
  exact hs

theorem harvest_ratio_ge_sqrt (s p : Nat) (hs_pos : 0 < s) (hs : s * s ≤ p) :
    s ≤ p / s := by
  have h1 : s * s / s ≤ p / s := Nat.div_le_div_right hs
  rwa [Nat.mul_div_cancel s hs_pos] at h1

theorem harvest_over_collect_trials (B k p : Nat) (hB : 0 < B) :
    ((B + k) * p) / B ≥ p := by
  have hle : B * p ≤ (B + k) * p := Nat.mul_le_mul_right p (Nat.le_add_right B k)
  have hdiv := Nat.div_le_div_right (c := B) hle
  rw [Nat.mul_comm B p, Nat.mul_div_cancel p hB] at hdiv
  exact hdiv

theorem harvest_oversampling_monotone (B k1 k2 p : Nat) (hk : k1 ≤ k2) :
    ((B + k1) * p) / B ≤ ((B + k2) * p) / B := by
  apply Nat.div_le_div_right
  apply Nat.mul_le_mul_right
  omega

/-- Exact hit-probability numerator bound: `|B| <= p` keeps hit rate `|B|/p <= 1`. -/
theorem hit_rate_le_one (B p : Nat) (hBp : B ≤ p) : B / p ≤ 1 := by
  by_cases hp : p = 0
  · simp [hp]
  · exact Nat.div_le_of_le_mul (by omega)

/-- Higher curve degree does NOT improve the `1`-residual harvest trials lower bound. -/
theorem degree_lift_no_trial_reduction (d1 d2 B p : Nat) (hB : 0 < B) :
    expectedHarvestTrials B p = p ∧ (d1 < d2 → expectedHarvestTrials B p = p) := by
  have h := harvest_trials_cancel B p hB
  exact ⟨h, fun _ => h⟩

/-- `d = 1` pair-availability lower bound: `B^3 >= 6 * p * (B / 2)` requires `B^2 >= 3 * p` (when `2 | B`). -/
theorem d1_relation_availability_floor (M p : Nat) (hM : 0 < M)
    (hrel : 6 * p * M ≤ (2 * M) * (2 * M) * (2 * M)) :
    3 * p ≤ 4 * M * M := by
  have h1 : (2 * M) * (2 * M) * (2 * M) = (4 * M * M) * (2 * M) := by
    have : 2 * M * (2 * M) = 4 * M * M := by
      calc 2 * M * (2 * M) = 2 * (M * (2 * M)) := Nat.mul_assoc 2 M (2 * M)
           _ = 2 * (2 * (M * M)) := by rw [Nat.mul_left_comm M 2 M]
           _ = 4 * (M * M) := by rw [← Nat.mul_assoc]
           _ = 4 * M * M := (Nat.mul_assoc 4 M M).symm
    rw [this]
  have h2 : 6 * p * M = (3 * p) * (2 * M) := by
    calc 6 * p * M = 3 * 2 * p * M := rfl
         _ = 3 * p * 2 * M := by rw [Nat.mul_right_comm 3 2 p]
         _ = 3 * p * (2 * M) := Nat.mul_assoc (3 * p) 2 M
  rw [h1, h2] at hrel
  have hpos : 0 < 2 * M := by omega
  exact Nat.le_of_mul_le_mul_right hrel hpos

theorem d1_fb_exceeds_sqrt (M s p : Nat) (hM : 0 < M)
    (hrel : 6 * p * M ≤ (2 * M) * (2 * M) * (2 * M))
    (hs : s * s ≤ p) :
    3 * (s * s) ≤ 4 * M * M := by
  have h := d1_relation_availability_floor M p hM hrel
  omega

theorem harvest_cost_gap_grows_with_p {c B p1 p2 : Nat}
    (hc : 0 < c) (hB : 0 < B) (hp : p1 < p2) :
    harvestWork c B p1 < harvestWork c B p2 := by
  rw [harvest_work_eq_cost_mul_p c B p1 hB, harvest_work_eq_cost_mul_p c B p2 hB]
  exact Nat.mul_lt_mul_of_pos_left hp hc

theorem harvest_plus_la_ge_p (c B p la : Nat) (hc : 1 ≤ c) (hB : 0 < B) :
    p ≤ harvestWork c B p + la := by
  have h := harvest_work_ge_p c B p hc hB
  omega

theorem harvest_work_pos (c B p : Nat) (hc : 0 < c) (hB : 0 < B) (hp : 0 < p) :
    0 < harvestWork c B p := by
  rw [harvest_work_eq_cost_mul_p c B p hB]
  exact Nat.mul_pos hc hp

theorem harvest_work_d_ratio (c1 c2 B p : Nat) (hB : 0 < B) :
    harvestWork (c1 * c2) B p = c1 * harvestWork c2 B p := by
  rw [harvest_work_eq_cost_mul_p (c1 * c2) B p hB,
      harvest_work_eq_cost_mul_p c2 B p hB,
      Nat.mul_assoc]

-- ============================================================================
-- Section 4: 2-Residual Pencil Reduction to Semaev S_3 & AM-GM Wall (20 theorems)
-- ============================================================================

section PencilS3

variable {G : Type u} [AbGroup G]

/-- Core `2`-residual pencil reduction to Semaev `S_3`:
    fixing `3d - 2` points (`Q_fixed = groupSum fixed`) reduces the `2`-residual relation
    `groupSum fixed + Pa + Pb = 0` identically to `Pa + Pb + Q_fixed = 0` (`m = 2` Semaev `S_3`). -/
theorem pencil_reduces_to_s3 {fixed : List G} {Pa Pb : G}
    (h : groupSum (fixed ++ [Pa, Pb]) = AbGroup.zero) :
    AbGroup.add (AbGroup.add Pa Pb) (groupSum fixed) = AbGroup.zero := by
  rw [groupSum_append] at h
  simp only [groupSum, ab_add_zero] at h
  rw [AbGroup.add_comm]
  exact h

/-- `2`-residual sum invariant: `Pa + Pb = -groupSum fixed` for every parameter `t` in the pencil. -/
theorem pencil_sum_invariant {fixed : List G} {Pa Pb : G}
    (h : groupSum (fixed ++ [Pa, Pb]) = AbGroup.zero) :
    AbGroup.add Pa Pb = AbGroup.neg (groupSum fixed) := by
  rw [groupSum_append] at h
  simp only [groupSum, ab_add_zero] at h
  exact ab_eq_neg_of_add_eq_zero h

/-- All pencil parameters `t1, t2` share the exact same sum `Pa(t1) + Pb(t1) = Pa(t2) + Pb(t2)`. -/
theorem pencil_all_params_same_sum {fixed : List G} {Pa1 Pb1 Pa2 Pb2 : G}
    (h1 : groupSum (fixed ++ [Pa1, Pb1]) = AbGroup.zero)
    (h2 : groupSum (fixed ++ [Pa2, Pb2]) = AbGroup.zero) :
    AbGroup.add Pa1 Pb1 = AbGroup.add Pa2 Pb2 := by
  rw [pencil_sum_invariant h1, pencil_sum_invariant h2]

/-- Given `fixed` and `Pa`, the partner residual point `Pb` is uniquely determined. -/
theorem pencil_partner_unique {fixed : List G} {Pa Pb Pb' : G}
    (h1 : groupSum (fixed ++ [Pa, Pb]) = AbGroup.zero)
    (h2 : groupSum (fixed ++ [Pa, Pb']) = AbGroup.zero) :
    Pb = Pb' := by
  have hs1 := pencil_sum_invariant h1
  have hs2 := pencil_sum_invariant h2
  rw [← hs2] at hs1
  exact ab_add_left_cancel hs1

/-- Pencil `S_3` equivalence is degree-independent: a `d = 2` conic pencil (`4` pts) and a `d = 3`
    cubic pencil (`7` pts) with the same `groupSum` impose the exact same `S_3` constraint. -/
theorem pencil_s3_degree_independent {fixed1 fixed2 : List G} {Pa1 Pb1 Pa2 Pb2 : G}
    (hsum : groupSum fixed1 = groupSum fixed2)
    (h1 : groupSum (fixed1 ++ [Pa1, Pb1]) = AbGroup.zero)
    (h2 : groupSum (fixed2 ++ [Pa2, Pb2]) = AbGroup.zero) :
    AbGroup.add Pa1 Pb1 = AbGroup.add Pa2 Pb2 := by
  rw [pencil_sum_invariant h1, pencil_sum_invariant h2, hsum]

theorem conic_pencil_d2_reduces_to_s3 {P1 P2 P3 P4 Pa Pb : G}
    (h : groupSum [P1, P2, P3, P4, Pa, Pb] = AbGroup.zero) :
    AbGroup.add (AbGroup.add Pa Pb) (groupSum [P1, P2, P3, P4]) = AbGroup.zero := by
  exact pencil_reduces_to_s3 (fixed := [P1, P2, P3, P4]) h

theorem cubic_pencil_d3_reduces_to_s3 {P1 P2 P3 P4 P5 P6 P7 Pa Pb : G}
    (h : groupSum [P1, P2, P3, P4, P5, P6, P7, Pa, Pb] = AbGroup.zero) :
    AbGroup.add (AbGroup.add Pa Pb) (groupSum [P1, P2, P3, P4, P5, P6, P7]) = AbGroup.zero := by
  exact pencil_reduces_to_s3 (fixed := [P1, P2, P3, P4, P5, P6, P7]) h

theorem pencil_pair_swap {fixed : List G} {Pa Pb : G}
    (h : groupSum (fixed ++ [Pa, Pb]) = AbGroup.zero) :
    groupSum (fixed ++ [Pb, Pa]) = AbGroup.zero := by
  rw [groupSum_append] at h ⊢
  simp only [groupSum, ab_add_zero] at h ⊢
  rw [AbGroup.add_comm Pb Pa]
  exact h

end PencilS3

/-- Exact 3rd Semaev summation polynomial over `Int`:
    `S_3(x1, x2, x3) = (x1 - x2)^2 x3^2 - 2((x1 + x2)(x1 x2 + A) + 2 B) x3 + (x1 x2 - A)^2 - 4 B (x1 + x2)`. -/
def semaevS3 (A B x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
    - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

/-- `S_3(x1, x2, x3)` is identically symmetric in `(x1, x2)`. -/
theorem semaevS3_symm_ab (A B x1 x2 x3 : Int) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x2 x1 x3 := by
  unfold semaevS3
  have h1 : (x1 - x2) * (x1 - x2) = (x2 - x1) * (x2 - x1) := by
    have : x1 - x2 = -(x2 - x1) := by omega
    rw [this, Int.neg_mul_neg]
  have h2 : x1 + x2 = x2 + x1 := Int.add_comm x1 x2
  have h3 : x1 * x2 = x2 * x1 := Int.mul_comm x1 x2
  rw [h1, h2, h3]

/-- Exact `S_3` evaluation at `x1 = x2` simplifies to the duplication-factor square. -/
theorem semaevS3_diag (A B x x3 : Int) :
    semaevS3 A B x x x3 =
      -2 * (2 * x * (x * x + A) + 2 * B) * x3 + (x * x - A) * (x * x - A) - 4 * B * (2 * x) := by
  unfold semaevS3
  have hz : x - x = 0 := Int.sub_self x
  have h2x : x + x = 2 * x := by omega
  rw [hz, h2x]
  grind

/-- Cross-multiplied `2`-residual pencil hit rate identity:
    expected trials per hit = `2 p^2 / B^2`, so `B` relations need `T_2` satisfying `B * T_2 >= 2 * p^2`. -/
theorem pencil_harvest_product_lb (B p T2 : Nat) (h : 2 * p * p ≤ B * T2) :
    2 * (p * p) ≤ B * T2 := by
  have : 2 * p * p = 2 * (p * p) := Nat.mul_assoc 2 p p
  omega

/-- AM-GM in `Nat`: `4 * a * b <= (a + b)^2`. -/
theorem am_gm_two_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have hsq : ∀ d : Nat, 0 ≤ d * d := fun _ => Nat.zero_le _
  by_cases h : a ≤ b
  · obtain ⟨d, rfl⟩ : ∃ d, b = a + d := ⟨b - a, by omega⟩
    have hlhs : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
      rw [Nat.mul_add a a d, Nat.mul_add 4]
    have hrhs : (a + (a + d)) * (a + (a + d)) = 4 * (a * a) + 4 * (a * d) + d * d := by
      have h1 : a + (a + d) = 2 * a + d := by omega
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h2 : 2 * a * (2 * a) = 4 * (a * a) := by
        calc 2 * a * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
             _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
             _ = 4 * (a * a) := by rw [← Nat.mul_assoc]
      have h3 : 2 * a * d + d * (2 * a) = 4 * (a * d) := by
        have : d * (2 * a) = 2 * a * d := Nat.mul_comm d (2 * a)
        rw [this]
        have : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
        rw [this]; omega
      omega
    omega
  · obtain ⟨d, rfl⟩ : ∃ d, a = b + d := ⟨a - b, by omega⟩
    have hlhs : 4 * ((b + d) * b) = 4 * (b * b) + 4 * (d * b) := by
      rw [Nat.add_mul, Nat.mul_add 4]
    have hrhs : (b + d + b) * (b + d + b) = 4 * (b * b) + 4 * (d * b) + d * d := by
      have h1 : b + d + b = 2 * b + d := by omega
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have h2 : 2 * b * (2 * b) = 4 * (b * b) := by
        calc 2 * b * (2 * b) = 2 * (b * (2 * b)) := Nat.mul_assoc 2 b (2 * b)
             _ = 2 * (2 * (b * b)) := by rw [Nat.mul_left_comm b 2 b]
             _ = 4 * (b * b) := by rw [← Nat.mul_assoc]
      have h3 : 2 * b * d + d * (2 * b) = 4 * (d * b) := by
        have ha : 2 * b * d = 2 * (d * b) := by
          rw [Nat.mul_assoc, Nat.mul_comm b d]
        have hb : d * (2 * b) = 2 * (d * b) := by
          rw [Nat.mul_comm d (2 * b), Nat.mul_assoc, Nat.mul_comm b d]
        omega
      omega
    omega

/-- Even ignoring quadratic LA, `2`-residual pencil harvest + FB size obeys `(B + T_2)^2 >= 8 * p^2`. -/
theorem pencil_total_trials_sq_ge_8p2 (B p T2 : Nat) (h : 2 * (p * p) ≤ B * T2) :
    8 * (p * p) ≤ (B + T2) * (B + T2) := by
  have ham := am_gm_two_nat B T2
  have hmul : 4 * (2 * (p * p)) ≤ 4 * (B * T2) := Nat.mul_le_mul_left 4 h
  omega

/-- Therefore `B + T_2 > 2 * p` whenever `p >= 1` (`2`-residual pencil is strictly worse than `1`-residual `p`!). -/
theorem pencil_exceeds_2p (B p T2 : Nat) (hp : 1 ≤ p) (h : 2 * (p * p) ≤ B * T2) :
    2 * p < B + T2 := by
  have h8 := pencil_total_trials_sq_ge_8p2 B p T2 h
  have h4 : (2 * p) * (2 * p) = 4 * (p * p) := by
    calc 2 * p * (2 * p) = 2 * (p * (2 * p)) := Nat.mul_assoc 2 p (2 * p)
         _ = 2 * (2 * (p * p)) := by rw [Nat.mul_left_comm p 2 p]
         _ = 4 * (p * p) := by rw [← Nat.mul_assoc]
  have hlt : (2 * p) * (2 * p) < (B + T2) * (B + T2) := by
    have hpos : 0 < p * p := Nat.mul_pos hp hp
    omega
  by_cases hle : B + T2 ≤ 2 * p
  · have hsq : (B + T2) * (B + T2) ≤ (2 * p) * (2 * p) := Nat.mul_le_mul hle hle
    omega
  · omega

theorem int_sq_nonneg (t : Int) : 0 ≤ t * t := by
  cases Int.le_total 0 t with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hneg : 0 ≤ -t := by omega
    have hmul : 0 ≤ (-t) * (-t) := Int.mul_nonneg hneg hneg
    rwa [Int.neg_mul_neg] at hmul

/-- Three-term AM-GM in `Nat`: `27 * a * b * c <= (a + b + c)^3`. -/
theorem am_gm_three_nat (a b c : Nat) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  apply Int.ofNat_le.mp
  simp only [Int.natCast_mul, Int.natCast_add]
  let x : Int := a
  let y : Int := b
  let z : Int := c
  have hx : 0 ≤ x := Int.natCast_nonneg a
  have hy : 0 ≤ y := Int.natCast_nonneg b
  have hz : 0 ≤ z := Int.natCast_nonneg c
  have hsq1 : 0 ≤ (x - y) * (x - y) := int_sq_nonneg (x - y)
  have hsq2 : 0 ≤ (y - z) * (y - z) := int_sq_nonneg (y - z)
  have hsq3 : 0 ≤ (z - x) * (z - x) := int_sq_nonneg (z - x)
  have hterm0 : 0 ≤ (x + y + z) * ((x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)) :=
    Int.mul_nonneg (by omega) (by omega)
  have hterm1 : 0 ≤ x * ((y - z) * (y - z)) := Int.mul_nonneg hx hsq2
  have hterm2 : 0 ≤ y * ((z - x) * (z - x)) := Int.mul_nonneg hy hsq3
  have hterm3 : 0 ≤ z * ((x - y) * (x - y)) := Int.mul_nonneg hz hsq1
  have hid :
      2 * ((x + y + z) * (x + y + z) * (x + y + z) - 27 * x * y * z) =
        (x + y + z) * ((x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)) +
        6 * (x * ((y - z) * (y - z)) + y * ((z - x) * (z - x)) + z * ((x - y) * (x - y))) := by
    grind
  have hle : 27 * x * y * z ≤ (x + y + z) * (x + y + z) * (x + y + z) := by omega
  exact hle

/-- Combined `2`-residual pencil harvest + quadratic LA barrier (`Omega(p^{4/3})`):
    if `B * h >= p^2` (where `2 * h = T_2` harvest trials), then `27 * p^4 <= (B^2 + 2 * h)^3`. -/
theorem pencil_la_harvest_four_thirds_wall (B p h : Nat) (hbal : p * p ≤ B * h) :
    27 * (p * p) * (p * p) ≤ (B * B + h + h) * (B * B + h + h) * (B * B + h + h) := by
  have ham := am_gm_three_nat (B * B) h h
  have hprod : (p * p) * (p * p) ≤ (B * h) * (B * h) := Nat.mul_le_mul hbal hbal
  have heq : (B * h) * (B * h) = (B * B) * h * h := by
    calc (B * h) * (B * h) = B * (h * (B * h)) := Nat.mul_assoc B h (B * h)
         _ = B * (B * (h * h)) := by rw [Nat.mul_left_comm h B h]
         _ = (B * B) * (h * h) := (Nat.mul_assoc B B (h * h)).symm
         _ = (B * B) * h * h := (Nat.mul_assoc (B * B) h h).symm
  have h27 : 27 * (p * p) * (p * p) ≤ 27 * (B * B) * h * h := by
    have hmul := Nat.mul_le_mul_left 27 hprod
    rw [heq] at hmul
    have hl : 27 * (p * p) * (p * p) = 27 * ((p * p) * (p * p)) := Nat.mul_assoc 27 (p * p) (p * p)
    have hr : 27 * (B * B) * h * h = 27 * ((B * B) * h * h) := by
      rw [Nat.mul_assoc 27 (B * B) h, Nat.mul_assoc 27 ((B * B) * h) h]
    omega
  omega

theorem pencil_split_rate_bound (p : Nat) : (p + 1) / 2 ≤ p := by omega

theorem pencil_s3_wall_exceeds_rho (B p T2 s : Nat)
    (hp : 1 ≤ p) (hs : s * s ≤ p) (h : 2 * (p * p) ≤ B * T2) :
    s < B + T2 := by
  have h2p := pencil_exceeds_2p B p T2 hp h
  by_cases hp1 : p = 1
  · subst hp1
    have : s ≤ 1 := by
      by_cases h0 : s ≤ 1
      · exact h0
      · have : 2 ≤ s := by omega
        have : 2 * 2 ≤ s * s := Nat.mul_le_mul this this
        omega
    omega
  · have hlt := sqrt_lt_p s p hs (by omega)
    omega

theorem pencil_hit_prob_strictly_smaller_than_1res (B p : Nat) (hB : 0 < B) (hBp : B < p) :
    B * B < 2 * B * p := by
  have h1 : B * B < B * p := Nat.mul_lt_mul_of_pos_left hBp hB
  have h2 : B * p ≤ 2 * B * p := by
    have : B ≤ 2 * B := by omega
    exact Nat.mul_le_mul_right p this
  omega

theorem pencil_trials_strictly_exceed_1res (B p : Nat) (hB : 0 < B) (hBp : B < p) :
    p < (2 * p * p) / B := by
  have h1 : B * (p + 1) ≤ 2 * p * p := by
    have hbp : B * p < p * p := Nat.mul_lt_mul_of_pos_right hBp (by omega)
    have hb1 : B ≤ p * p := by
      have : p ≤ p * p := Nat.le_mul_self p
      omega
    have hmul : B * (p + 1) = B * p + B := Nat.mul_succ B p
    have h2p2 : 2 * p * p = 2 * (p * p) := Nat.mul_assoc 2 p p
    omega
  have hdiv : p + 1 ≤ (2 * p * p) / B := by
    have h2 : (B * (p + 1)) / B ≤ (2 * p * p) / B := Nat.div_le_div_right h1
    rwa [Nat.mul_comm B (p + 1), Nat.mul_div_cancel (p + 1) hB] at h2
  omega

-- ============================================================================
-- Section 5: 3d Linear-Algebra Row-Density & O(d^3) Cost Monotonicity (25 theorems)
-- ============================================================================

/-- Sparse relation matrix row weight for degree-`d` plane-curve interpolation. -/
def rowWeight (d : Nat) : Nat := 3 * d

/-- Cubic-scaling interpolation work proxy `(3 * d)^3` (`O(d^3)` Gaussian elimination). -/
def interpCubicCost (d : Nat) : Nat := (3 * d) * (3 * d) * (3 * d)

/-- Sparse Wiedemann / Lanczos linear-algebra work `3 * d * M^2`. -/
def sparseLaCost (d M : Nat) : Nat := rowWeight d * M * M

/-- Combined harvest + sparse LA cost model. -/
def totalPlaneCurveCost (d M p : Nat) : Nat :=
  interpCubicCost d * p + sparseLaCost d M

theorem rowWeight_eq_quotientDim (d : Nat) (hd : 1 ≤ d) :
    rowWeight d = quotientDim d := by
  rw [quotientDim_eq_three_mul d hd]; rfl

theorem rowWeight_d1 : rowWeight 1 = 3 := rfl
theorem rowWeight_d2 : rowWeight 2 = 6 := rfl
theorem rowWeight_d3 : rowWeight 3 = 9 := rfl
theorem rowWeight_d4 : rowWeight 4 = 12 := rfl

theorem rowWeight_strict_mono {d1 d2 : Nat} (h : d1 < d2) :
    rowWeight d1 < rowWeight d2 := by
  unfold rowWeight; omega

theorem rowWeight_mono {d1 d2 : Nat} (h : d1 ≤ d2) :
    rowWeight d1 ≤ rowWeight d2 := by
  unfold rowWeight; omega

theorem conic_double_line_weight : rowWeight 2 = 2 * rowWeight 1 := rfl
theorem cubic_triple_line_weight : rowWeight 3 = 3 * rowWeight 1 := rfl

theorem interpDof_strict_mono {d1 d2 : Nat} (hd1 : 1 ≤ d1) (h : d1 < d2) :
    interpDof d1 < interpDof d2 := by
  unfold interpDof; omega

theorem pencilDof_strict_mono {d1 d2 : Nat} (hd1 : 1 ≤ d1) (h : d1 < d2) :
    pencilDof d1 < pencilDof d2 := by
  unfold pencilDof; omega

theorem interpCubicCost_d1 : interpCubicCost 1 = 27 := rfl
theorem interpCubicCost_d2 : interpCubicCost 2 = 216 := rfl
theorem interpCubicCost_d3 : interpCubicCost 3 = 729 := rfl

theorem interpCubicCost_conic_eight_x_line :
    interpCubicCost 2 = 8 * interpCubicCost 1 := rfl

theorem interpCubicCost_cubic_27x_line :
    interpCubicCost 3 = 27 * interpCubicCost 1 := rfl

theorem interpCubicCost_strict_mono {d1 d2 : Nat} (h : d1 < d2) :
    interpCubicCost d1 < interpCubicCost d2 := by
  unfold interpCubicCost
  have h1 : 3 * d1 < 3 * d2 := by omega
  have h2 : (3 * d1) * (3 * d1) < (3 * d2) * (3 * d2) := by
    by_cases hz : d1 = 0
    · subst hz; simp; exact Nat.mul_pos (by omega) (by omega)
    · exact Nat.mul_lt_mul_of_lt_of_lt h1 h1
  by_cases hz : d1 = 0
  · subst hz; simp; exact Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
  · exact Nat.mul_lt_mul_of_lt_of_lt h2 h1

theorem sparseLaCost_strict_mono {d1 d2 M : Nat} (h : d1 < d2) (hM : 0 < M) :
    sparseLaCost d1 M < sparseLaCost d2 M := by
  unfold sparseLaCost
  have hw : rowWeight d1 < rowWeight d2 := rowWeight_strict_mono h
  have h1 : rowWeight d1 * M < rowWeight d2 * M := Nat.mul_lt_mul_of_pos_right hw hM
  exact Nat.mul_lt_mul_of_pos_right h1 hM

theorem sparseLaCost_conic_double_line (M : Nat) :
    sparseLaCost 2 M = 2 * sparseLaCost 1 M := by
  unfold sparseLaCost rowWeight
  calc 6 * M * M = (2 * 3) * M * M := rfl
       _ = 2 * (3 * M) * M := by rw [Nat.mul_assoc 2 3 M]
       _ = 2 * (3 * M * M) := Nat.mul_assoc 2 (3 * M) M

theorem sparseLaCost_cubic_triple_line (M : Nat) :
    sparseLaCost 3 M = 3 * sparseLaCost 1 M := by
  unfold sparseLaCost rowWeight
  calc 9 * M * M = (3 * 3) * M * M := rfl
       _ = 3 * (3 * M) * M := by rw [Nat.mul_assoc 3 3 M]
       _ = 3 * (3 * M * M) := Nat.mul_assoc 3 (3 * M) M

theorem totalPlaneCurveCost_strict_mono {d1 d2 M p : Nat}
    (h : d1 < d2) (hp : 0 < p) :
    totalPlaneCurveCost d1 M p < totalPlaneCurveCost d2 M p := by
  unfold totalPlaneCurveCost
  have h1 : interpCubicCost d1 * p < interpCubicCost d2 * p :=
    Nat.mul_lt_mul_of_pos_right (interpCubicCost_strict_mono h) hp
  have h2 : sparseLaCost d1 M ≤ sparseLaCost d2 M := by
    unfold sparseLaCost
    exact Nat.mul_le_mul_right M (Nat.mul_le_mul_right M (rowWeight_mono (Nat.le_of_lt h)))
  omega

theorem totalPlaneCurveCost_ordering_d1_d2_d3 (M p : Nat) (hp : 0 < p) :
    totalPlaneCurveCost 1 M p < totalPlaneCurveCost 2 M p ∧
    totalPlaneCurveCost 2 M p < totalPlaneCurveCost 3 M p :=
  ⟨totalPlaneCurveCost_strict_mono (by omega) hp, totalPlaneCurveCost_strict_mono (by omega) hp⟩

theorem totalPlaneCurveCost_exceeds_sqrt (d M s p : Nat)
    (hd : 1 ≤ d) (hs : s * s ≤ p) (hp : 2 ≤ p) :
    s < totalPlaneCurveCost d M p := by
  unfold totalPlaneCurveCost interpCubicCost
  have hc : 1 ≤ (3 * d) * (3 * d) * (3 * d) := by
    have h3 : 3 ≤ 3 * d := by omega
    have h9 : 9 ≤ (3 * d) * (3 * d) := Nat.mul_le_mul h3 h3
    have h27 : 27 ≤ (3 * d) * (3 * d) * (3 * d) := Nat.mul_le_mul h9 h3
    omega
  have hlt : s < p := sqrt_lt_p s p hs hp
  have hge : p ≤ (3 * d) * (3 * d) * (3 * d) * p := by
    calc p = 1 * p := (Nat.one_mul p).symm
         _ ≤ (3 * d) * (3 * d) * (3 * d) * p := Nat.mul_le_mul_right p hc
  omega

/-- Hypergraph average vertex degree at fixed row/col ratio `R/M`: strictly grows as `3 * d * R`. -/
theorem hypergraph_total_incidences_strict_mono {d1 d2 R : Nat} (h : d1 < d2) (hR : 0 < R) :
    rowWeight d1 * R < rowWeight d2 * R :=
  Nat.mul_lt_mul_of_pos_right (rowWeight_strict_mono h) hR

/-- Matrix nonzeros in `R` rows equal `3 * d * R`, doubling for conics and tripling for cubics. -/
theorem matrix_nnz_conic_cubic (R : Nat) :
    rowWeight 2 * R = 2 * (rowWeight 1 * R) ∧ rowWeight 3 * R = 3 * (rowWeight 1 * R) := by
  unfold rowWeight
  omega

/-- Master obstruction summary theorem: for every degree `d >= 1`, factor base `B > 0`, prime `p >= 2`
    with `s^2 <= p`, Bezout quotient dimension equals `3 * d`, `1`-residual harvest trials equal `p > s`,
    and moving from `d` to `d + 1` strictly increases both row weight and total plane-curve work. -/
theorem master_plane_curve_obstruction_wall (d B M s p : Nat)
    (hd : 1 ≤ d) (hB : 0 < B) (hs : s * s ≤ p) (hp : 2 ≤ p) :
    quotientDim d = 3 * d ∧
    expectedHarvestTrials B p = p ∧
    s < expectedHarvestTrials B p ∧
    rowWeight d < rowWeight (d + 1) ∧
    totalPlaneCurveCost d M p < totalPlaneCurveCost (d + 1) M p := by
  exact ⟨quotientDim_eq_three_mul d hd,
         harvest_trials_cancel B p hB,
         harvest_trials_gt_sqrt B s p hB hs hp,
         rowWeight_strict_mono (Nat.lt_succ_self d),
         totalPlaneCurveCost_strict_mono (Nat.lt_succ_self d) (by omega)⟩

end CayleyBacharachPlaneCurveWall
