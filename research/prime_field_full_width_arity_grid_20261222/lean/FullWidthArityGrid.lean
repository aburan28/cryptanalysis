/-
  FullWidthArityGrid.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization:
  Balanced-arity exponent identity, MITM split exactness,
  Semaev-vs-rho crossing bound, and constant-factor dominance preservation.
-/

namespace FullWidthArityGrid

/-- MITM split `(ceil(m/2), floor(m/2))` sums exactly to `m`. -/
theorem mitm_split_sum_exact (m : Nat) :
    (m + 1) / 2 + (m - (m + 1) / 2) = m := by
  omega

/-- Balanced factor-base exponent identity:
    if `(m + 1) * b = n`, then the relation-search exponent `m * b` plus one
    factor-base exponent `b` equals `n` (so `m * b = n - b`). -/
theorem balanced_arity_exponent_identity (m b n : Nat)
    (hbal : (m + 1) * b = n) :
    m * b + b = n := by
  have hdist : (m + 1) * b = m * b + b := by
    rw [Nat.add_mul, Nat.one_mul]
  rw [← hdist]
  exact hbal

/-- For any balanced arity `m >= 1` with `(m + 1) * b = n`, twice the
    relation-search exponent `m * b` is at least `n` (the `1/2` rho barrier). -/
theorem balanced_rel_search_ge_half_n (m b n : Nat)
    (hm : m ≥ 1)
    (hbal : (m + 1) * b = n) :
    2 * (m * b) ≥ n := by
  have hsum : m * b + b = n := balanced_arity_exponent_identity m b n hbal
  have hb_le : b ≤ m * b := by
    calc b = 1 * b := (Nat.one_mul b).symm
      _ ≤ m * b := Nat.mul_le_mul_right b hm
  omega

/-- Semaev-vs-rho crossing bound (exponent-level, integer scaled):
    if total IC cost exponent satisfies `2 * totalExp >= n` and rho exponent
    satisfies `2 * rhoExp <= n`, then `rhoExp <= totalExp`. -/
theorem semaev_vs_rho_crossing_bound (n totalExp rhoExp : Nat)
    (hic : 2 * totalExp ≥ n)
    (hrho : 2 * rhoExp ≤ n) :
    rhoExp ≤ totalExp := by
  omega

/-- Wider factor base never reduces quadratic linear-algebra cost. -/
theorem width_monotonicity_la (b1 b2 : Nat) (h : b1 ≤ b2) :
    b1 * b1 ≤ b2 * b2 :=
  Nat.mul_le_mul h h

/-- Constant-factor speedups (such as `2`-core + `1LP`) of factor at most `K`
    cannot overcome a gap strictly exceeding `K`. -/
theorem constant_speedup_preserves_rho_dominance
    (K icBase icOpt rho : Nat)
    (hspeed : icBase ≤ K * icOpt)
    (hgap : K * rho < icBase) :
    rho < icOpt := by
  have hlt : K * rho < K * icOpt := Nat.lt_of_lt_of_le hgap hspeed
  exact Nat.lt_of_mul_lt_mul_left hlt

/-- Selecting optimal arity `m*(p)` achieves cost at most either candidate. -/
theorem optimal_arity_witness (c1 c2 : Nat) :
    min c1 c2 ≤ c1 ∧ min c1 c2 ≤ c2 := by
  constructor
  · exact Nat.min_le_left c1 c2
  · exact Nat.min_le_right c1 c2

end FullWidthArityGrid
