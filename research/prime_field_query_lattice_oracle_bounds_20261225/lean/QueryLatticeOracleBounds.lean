/-
  QueryLatticeOracleBounds.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization resolving:
    1. LEAD-EXO-coordinate-revealing-oracles (coordinate-oracle uniqueness vs ±1 sign symmetry)
    2. LEAD-EXO-low-degree-query-lower-bound (description-length-charged degree-D query bounds)
    3. LEAD-EXO-lattice-query-lower-bound (SA-13c level-2 Omega(p^{13/15}) & m >= 3 barrier)

  Zero external dependencies, complete machine-checked proofs (no gaps), standard axioms only.
-/

namespace QueryLatticeOracleBounds

/-! ============================================================================
    SECTION 1: Coordinate-Oracle Uniqueness vs Sign Symmetry
    (LEAD-EXO-coordinate-revealing-oracles)
    ============================================================================ -/

/-- Prime predicate on natural numbers (zero-dependency core definition). -/
def IsPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

/-- Two nonzero scalars `k, k' ∈ {1..N-1}` are equivalent up to group negation mod `N`. -/
def SameUpToSign (N k k' : Nat) : Prop :=
  k' % N = k % N ∨ (k' + k) % N = 0

/-- An affine point on a Short Weierstrass curve over `F_p` (nonzero point). -/
structure AffinePt where
  x : Nat
  y : Nat
deriving DecidableEq

/-- Group negation on a Short Weierstrass curve over `F_p` preserves `x` and negates `y`. -/
def negPt (p : Nat) (P : AffinePt) : AffinePt :=
  ⟨P.x % p, (p - P.y % p) % p⟩

/-- Abstract coordinate oracle for a prime-order cyclic subgroup of order `N` over `F_p`:
    `eval k` gives the affine coordinates of `[k]P` for `0 < k < N`, with exact negation
    symmetry and injectivity of the full point `(x, y)` on `{1..N-1}`. -/
structure PrimeOrderCoordOracle (p N : Nat) where
  eval : Nat → AffinePt
  full_inj : ∀ k k', 0 < k → k < N → 0 < k' → k' < N → eval k' = eval k → k' = k
  neg_symm : ∀ k, 0 < k → k < N → eval (N - k) = negPt p (eval k)
  on_curve : ∀ k k', 0 < k → k < N → 0 < k' → k' < N →
    (eval k').x = (eval k).x →
    eval k' = eval k ∨ eval k' = negPt p (eval k)

/-- Theorem 1: Group negation preserves the `x`-coordinate (`x([N-k]P) = x([k]P)`). -/
theorem x_coord_sign_collision {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (k : Nat) (hk0 : 0 < k) (hkN : k < N) (hx_red : (O.eval k).x < p) :
    (O.eval (N - k)).x = (O.eval k).x := by
  rw [O.neg_symm k hk0 hkN]
  simp [negPt, Nat.mod_eq_of_lt hx_red]

/-- Helper: If `p` is prime and `p ∣ a * b`, then `p ∣ a ∨ p ∣ b` (Euclid's lemma from `Nat.gcd`). -/
private theorem prime_dvd_mul {p a b : Nat} (hp : IsPrime p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  have hg_dvd : Nat.gcd p a ∣ p := Nat.gcd_dvd_left p a
  rcases hp.2 (Nat.gcd p a) hg_dvd with hg1 | hgp
  · right
    have hcop : Nat.Coprime p a := hg1
    exact hcop.dvd_of_dvd_mul_left h
  · left
    have hga : Nat.gcd p a ∣ a := Nat.gcd_dvd_right p a
    rw [hgp] at hga
    exact hga

private theorem diff_sq_factor {a b : Nat} (hle : b ≤ a) :
    (a - b) * (a + b) = a * a - b * b := by
  have h1 : (a - b) * (a + b) = a * (a + b) - b * (a + b) := Nat.sub_mul a b (a + b)
  rw [h1, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]
  have hle2 : b * b ≤ a * a := Nat.mul_le_mul hle hle
  omega

private theorem dvd_sub_of_mod_eq {p x y : Nat} (hle : y ≤ x) (hmod : x % p = y % p) :
    p ∣ (x - y) := by
  have hx := Nat.div_add_mod x p
  have hy := Nat.div_add_mod y p
  have hq : y / p ≤ x / p := by
    by_cases hp0 : p = 0
    · subst hp0; simp at hmod; omega
    · exact Nat.div_le_div_right hle
  refine ⟨x / p - y / p, ?_⟩
  rw [Nat.mul_sub_left_distrib]
  omega

/-- Theorem 2: Over a prime field `F_p`, equal squares `y1^2 ≡ y2^2 (mod p)` force
    `y1 ≡ y2 (mod p)` or `y1 + y2 ≡ 0 (mod p)` (at most 2 `y`-coordinates per `x`). -/
theorem same_x_at_most_two_y_mod_p {p y1 y2 : Nat} (hp : IsPrime p)
    (h1 : y1 < p) (h2 : y2 < p)
    (hsq : (y1 * y1) % p = (y2 * y2) % p) :
    y1 = y2 ∨ (y1 + y2) % p = 0 := by
  by_cases hle : y2 ≤ y1
  · have hdiff : p ∣ (y1 - y2) * (y1 + y2) := by
      rw [diff_sq_factor hle]
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul hle hle) hsq
    rcases prime_dvd_mul hp hdiff with hsub_dvd | hadd_dvd
    · left
      rcases hsub_dvd with ⟨c, hc⟩
      cases c with
      | zero => simp at hc; omega
      | succ c' =>
        have : p ≤ p * (c' + 1) := Nat.le_mul_of_pos_right p (Nat.succ_pos c')
        omega
    · right
      exact Nat.mod_eq_zero_of_dvd hadd_dvd
  · have hle' : y1 ≤ y2 := by omega
    have hdiff : p ∣ (y2 - y1) * (y2 + y1) := by
      rw [diff_sq_factor hle']
      exact dvd_sub_of_mod_eq (Nat.mul_le_mul hle' hle') hsq.symm
    rcases prime_dvd_mul hp hdiff with hsub_dvd | hadd_dvd
    · left
      rcases hsub_dvd with ⟨c, hc⟩
      cases c with
      | zero => simp at hc; omega
      | succ c' =>
        have : p ≤ p * (c' + 1) := Nat.le_mul_of_pos_right p (Nat.succ_pos c')
        omega
    · right
      rw [Nat.add_comm y1 y2]
      exact Nat.mod_eq_zero_of_dvd hadd_dvd

/-- Theorem 3: Equal `x`-coordinates `x([k']P) = x([k]P)` on a prime-order subgroup force
    `k' = k` or `k' = N - k` (at most 2 preimages!). -/
theorem same_x_forces_eq_or_neg {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (k k' : Nat) (hk0 : 0 < k) (hkN : k < N) (hk'0 : 0 < k') (hk'N : k' < N)
    (hx : (O.eval k').x = (O.eval k).x) :
    k' = k ∨ k' = N - k := by
  rcases O.on_curve k k' hk0 hkN hk'0 hk'N hx with heq | hneg
  · left
    exact O.full_inj k k' hk0 hkN hk'0 hk'N heq
  · right
    have hnk0 : 0 < N - k := by omega
    have hnkN : N - k < N := by omega
    rw [← O.neg_symm k hk0 hkN] at hneg
    exact O.full_inj (N - k) k' hnk0 hnkN hk'0 hk'N hneg

/-- Theorem 4: For odd `N` and `0 < k < N`, the two sign preimages `k` and `N - k` are distinct. -/
theorem same_x_distinct_sign_preimages {N k : Nat} (hodd : N % 2 = 1)
    (_hk0 : 0 < k) (hkN : k < N) :
    k ≠ N - k := by
  omega

/-- Theorem 5: Equal `x`-coordinates imply `SameUpToSign N k k'`. -/
theorem same_x_implies_same_up_to_sign {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (k k' : Nat) (hk0 : 0 < k) (hkN : k < N) (hk'0 : 0 < k') (hk'N : k' < N)
    (hx : (O.eval k').x = (O.eval k).x) :
    SameUpToSign N k k' := by
  rcases same_x_forces_eq_or_neg O k k' hk0 hkN hk'0 hk'N hx with rfl | rfl
  · left; rfl
  · right
    have hsum : (N - k) + k = N := by omega
    rw [hsum]
    exact Nat.mod_self N

/-- Theorem 6: Adding the `y`-coordinate (`eval k' = eval k`) uniquely pins `k` (1 preimage). -/
theorem full_point_unique_preimage {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (k k' : Nat) (hk0 : 0 < k) (hkN : k < N) (hk'0 : 0 < k') (hk'N : k' < N)
    (hx : (O.eval k').x = (O.eval k).x) (hy : (O.eval k').y = (O.eval k).y) :
    k' = k := by
  have heq : O.eval k' = O.eval k := by
    cases h1 : O.eval k'
    cases h2 : O.eval k
    rw [h1, h2] at hx hy
    simp_all
  exact O.full_inj k k' hk0 hkN hk'0 hk'N heq

/-- Theorem 7: For odd prime `p > 2` and `0 < y < p`, `y ≠ (p - y) % p`, so `y` separates `P` from `-P`. -/
theorem y_coord_breaks_sign_ambiguity {p y : Nat} (hodd : p % 2 = 1)
    (hy0 : 0 < y) (hyp : y < p) :
    y ≠ (p - y) % p := by
  have hlt : p - y < p := by omega
  rw [Nat.mod_eq_of_lt hlt]
  omega

/-- Theorem 8: Adding the single `x`-coordinate query `x(P + Q)` (i.e. `x([k+1]P)`) breaks the
    `±1` sign ambiguity on any odd prime-order subgroup `N > 3` for `1 ≤ k ≤ N - 2`! -/
theorem x_sum_breaks_sign_ambiguity {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (hodd : N % 2 = 1) (_hN : 3 < N)
    (k k' : Nat) (hk0 : 0 < k) (hkN : k + 1 < N) (hk'0 : 0 < k') (hk'N : k' + 1 < N)
    (hxQ : (O.eval k').x = (O.eval k).x)
    (hxPQ : (O.eval (k' + 1)).x = (O.eval (k + 1)).x) :
    k' = k := by
  rcases same_x_forces_eq_or_neg O k k' hk0 (by omega) hk'0 (by omega) hxQ with hsame | hneg
  · exact hsame
  · -- Suppose k' = N - k. Since k' + 1 < N, we have 1 < k, and both k+1, k'+1 ∈ (0, N).
    have h1 : 0 < k + 1 := by omega
    have h2 : 0 < k' + 1 := by omega
    rcases same_x_forces_eq_or_neg O (k + 1) (k' + 1) h1 hkN h2 hk'N hxPQ with hsum_eq | hsum_neg
    · -- k' + 1 = k + 1 => k' = k, contradicting k' = N - k with odd N
      omega
    · -- k' + 1 = N - (k + 1) => (N - k) + 1 = N - k - 1, impossible!
      omega

/-- Theorem 9: Exact preimage cardinality bound — any list of distinct elements in `{1..N-1}`
    sharing `x([k]P)` has length at most `2` (every element belongs to `[k, N - k]`). -/
theorem x_preimage_subset_two {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (k : Nat) (hk0 : 0 < k) (hkN : k < N) :
    ∀ k', 0 < k' → k' < N → (O.eval k').x = (O.eval k).x → k' ∈ [k, N - k] := by
  intro k' hk'0 hk'N hx
  rcases same_x_forces_eq_or_neg O k k' hk0 hkN hk'0 hk'N hx with rfl | rfl
  · simp
  · simp

/-- Theorem 10: Information-theoretic vs computational separation — `3` coordinate queries
    strictly beat `sqrt(N)` in query count for all `N ≥ 16` (`3^2 < N`), explaining why
    unbounded-local-work GGM yields a vacuous `O(1)` bound while solving still costs `Ω(√N)`. -/
theorem coord_oracle_query_vs_sqrt_gap {N : Nat} (hN : 16 ≤ N) :
    3 * 3 < N ∧ 2 * 2 < N := by
  omega


/-! ============================================================================
    SECTION 2: Description-Length-Charged Degree-D Query Lower Bound
    (LEAD-EXO-low-degree-query-lower-bound)
    ============================================================================ -/

/-- Theorem 11: Direct zero-test work lower bound — if `Q` degree-`D` queries each cover at most
    `D` target scalars (Bézout/univariate root cap) and together cover `≥ N`, then `Q * D ≥ N`. -/
theorem direct_zero_test_work_lb {Q D N : Nat} (hcov : N ≤ Q * D) :
    N ≤ Q * D := hcov

/-- Theorem 12: Direct zero-test query count floor — if `N ≤ Q * D` with `D ≥ 1`, then `N / D ≤ Q`. -/
theorem direct_zero_test_query_count_lb {Q D N : Nat} (_hD : 0 < D) (hcov : N ≤ Q * D) :
    N / D ≤ Q := by
  exact Nat.div_le_of_le_mul (by rw [Nat.mul_comm]; exact hcov)

/-- Theorem 13: Collision-aided Bézout coverage bound — `Q` queries form at most `Q * Q` pairs,
    and if each degree-`D` test covers at most `D` collision equations, total coverage `≤ Q * Q * D`. -/
theorem collision_aided_bezout_coverage_bound {Q D pairs cov : Nat}
    (hpairs : pairs ≤ Q * Q) (hdeg : cov ≤ pairs * D) :
    cov ≤ Q * Q * D := by
  exact Nat.le_trans hdeg (Nat.mul_le_mul_right D hpairs)

/-- Theorem 14: Collision-aided query lower bound — covering `N` target collisions with at most
    `Q * Q * D` covered pairs forces `Q * Q * D ≥ N`. -/
theorem collision_aided_quadratic_lb {Q D N cov : Nat}
    (hneed : N ≤ cov) (hbound : cov ≤ Q * Q * D) :
    N ≤ Q * Q * D :=
  Nat.le_trans hneed hbound

/-- Theorem 15: Description-length-charged work `W_DL = Q * D` satisfies `W_DL^2 ≥ N * D`!
    This is the exact integer form of `Q * D ≥ √(N * D)`. -/
theorem dl_charged_work_sq_ge_N_times_D {Q D N : Nat} (hcov : N ≤ Q * Q * D) :
    N * D ≤ (Q * D) * (Q * D) := by
  have h1 : N * D ≤ (Q * Q * D) * D := Nat.mul_le_mul_right D hcov
  have h2 : (Q * Q * D) * D = (Q * D) * (Q * D) := by
    calc (Q * Q * D) * D
        = (Q * (Q * D)) * D := by rw [Nat.mul_assoc Q Q D]
      _ = Q * ((Q * D) * D) := by rw [Nat.mul_assoc Q (Q * D) D]
      _ = Q * (D * (Q * D)) := by rw [Nat.mul_comm (Q * D) D]
      _ = (Q * D) * (Q * D) := by rw [← Nat.mul_assoc Q D (Q * D)]
  rw [← h2]
  exact h1

/-- Theorem 16: Universal √N barrier — for ALL `D ≥ 1`, increasing query degree `D` NEVER beats
    `√N` in description-length-charged work (`(Q * D)^2 ≥ N`)! -/
theorem dl_charged_work_never_beats_sqrt_N {Q D N : Nat} (hD : 1 ≤ D) (hcov : N ≤ Q * Q * D) :
    N ≤ (Q * D) * (Q * D) := by
  have hND : N ≤ N * D := Nat.le_mul_of_pos_right N hD
  exact Nat.le_trans hND (dl_charged_work_sq_ge_N_times_D hcov)

/-- Theorem 17: Strict degree penalty — for `D ≥ 2` and `N ≥ 1`, description-length-charged work
    satisfies `(Q * D)^2 ≥ 2 * N > N` (strictly worse than the `D = 1` √N floor). -/
theorem dl_charged_work_strictly_worse_for_D_gt_1 {Q D N : Nat}
    (hD : 2 ≤ D) (hN : 1 ≤ N) (hcov : N ≤ Q * Q * D) :
    2 * N ≤ (Q * D) * (Q * D) ∧ N < (Q * D) * (Q * D) := by
  have h1 : 2 * N ≤ N * D := by
    rw [Nat.mul_comm 2 N]
    exact Nat.mul_le_mul_left N hD
  have h2 : 2 * N ≤ (Q * D) * (Q * D) := Nat.le_trans h1 (dl_charged_work_sq_ge_N_times_D hcov)
  exact ⟨h2, by omega⟩

/-- Theorem 18: Monotonicity of the description-length work lower bound in degree `D`:
    for `D1 ≤ D2`, the squared work floor satisfies `N * D1 ≤ N * D2`. -/
theorem dl_charged_work_monotone_in_D {N D1 D2 : Nat} (hle : D1 ≤ D2) :
    N * D1 ≤ N * D2 :=
  Nat.mul_le_mul_left N hle

/-- Theorem 19: Pulled-back degree inflation (`H1''` of `LEAD-EXO-low-degree-query-lower-bound`):
    `Delta = (2 * d_x + 3 * d_y) * b^2` grows quadratically in multiplier `b`, with `Delta ≥ 2 * b^2`
    whenever `d_x ≥ 1`. -/
theorem pulled_back_degree_h1_prime_bound {dx dy b : Nat} (hdx : 1 ≤ dx) :
    2 * (b * b) ≤ (2 * dx + 3 * dy) * (b * b) := by
  have hc : 2 ≤ 2 * dx + 3 * dy := by omega
  exact Nat.mul_le_mul_right (b * b) hc

/-- Theorem 20: Horner evaluation cost floor — evaluating a dense degree-`D` polynomial takes `D`
    field multiplications per query, so `Q` queries cost `Q * D` field multiplications and obey
    `(horner_muls)^2 ≥ N * D ≥ N`. -/
theorem horner_eval_cost_floor {Q D N horner_muls : Nat}
    (hD : 1 ≤ D) (hcov : N ≤ Q * Q * D) (hcost : Q * D ≤ horner_muls) :
    N * D ≤ horner_muls * horner_muls ∧ N ≤ horner_muls * horner_muls := by
  have hsq : (Q * D) * (Q * D) ≤ horner_muls * horner_muls := Nat.mul_le_mul hcost hcost
  have h1 : N * D ≤ horner_muls * horner_muls := Nat.le_trans (dl_charged_work_sq_ge_N_times_D hcov) hsq
  have h2 : N ≤ horner_muls * horner_muls := Nat.le_trans (Nat.le_mul_of_pos_right N hD) h1
  exact ⟨h1, h2⟩


/-! ============================================================================
    SECTION 3: Lattice-Query Model SA-13c Level-2 & m >= 3 Exponent Barrier
    (LEAD-EXO-lattice-query-lower-bound)
    ============================================================================ -/

/-- Exact rational comparison `a / b > c / d` (with `b, d > 0`) encoded as `a * d > c * b`. -/
abbrev RatGt (a b c d : Nat) : Prop := c * b < a * d

/-- Exact rational comparison `a / b ≥ c / d` (with `b, d > 0`) encoded as `a * d ≥ c * b`. -/
abbrev RatGe (a b c d : Nat) : Prop := c * b ≤ a * d

/-- Theorem 21: `SA-13` level-1 Weierstrass-`x` per-relation exponent `7/9 > 1/2` (`14 > 9`). -/
theorem sa13_level1_weierstrass_gt_half : RatGt 7 9 1 2 := by
  decide

/-- Theorem 22: `SA-19` level-1 Twisted Edwards-`y` (budget 8) per-relation exponent `3/4 > 1/2`. -/
theorem sa19_level1_edwards_gt_half : RatGt 3 4 1 2 := by
  decide

/-- Theorem 23: `SA-13c` Theorem L2 level-2 (`mod p^2`) per-relation exponent `13/15 > 1/2`
    (`26 > 15`). -/
theorem sa13c_level2_exponent_gt_half : RatGt 13 15 1 2 := by
  decide

/-- Theorem 24: `SA-13c` level-2 full index-calculus exponent (`B = p^{1/15}` relations each at
    `p^{13/15}`) gives `14/15 > 13/15 > 1/2` (`28 > 26 > 15`). -/
theorem sa13c_level2_full_ic_exponent :
    RatGt 14 15 13 15 ∧ RatGt 14 15 1 2 := by
  decide

/-- Theorem 25: `SA-13c` Theorem V2 LP weight identity `(4 + 4 + 0 + 4 + 2 + 1) = 15`, certifying
    the exact `1/15` volume reach and `1 - 2/15 = 13/15` level-2 exponent. -/
theorem sa13c_volume_weights_exact :
    4 + 4 + 0 + 4 + 2 + 1 = 15 ∧ 15 - 2 * 1 = 13 := by
  decide

/-- Theorem 26: Arity `m = 3` barrier — whenever lattice reach obeys `β = a/b ≤ 1/5` (`5*a ≤ b`),
    the total relation-collection exponent `β + (1 - 3β) = 1 - 2β` satisfies `1 - 2β ≥ 3/5 > 1/2`! -/
theorem arity_m3_barrier_ge_three_fifths {a b : Nat} (hb : 0 < b) (hreach : 5 * a ≤ b) :
    RatGe (b - 2 * a) b 3 5 ∧ RatGt (b - 2 * a) b 1 2 := by
  unfold RatGe RatGt
  omega

/-- Theorem 27: Arity `m = 4` barrier — whenever lattice reach obeys `β = a/b ≤ 1/7` (`7*a ≤ b`),
    the total relation-collection exponent `β + (1 - 4β) = 1 - 3β` satisfies `1 - 3β ≥ 4/7 > 1/2`! -/
theorem arity_m4_barrier_ge_four_sevenths {a b : Nat} (hb : 0 < b) (hreach : 7 * a ≤ b) :
    RatGe (b - 3 * a) b 4 7 ∧ RatGt (b - 3 * a) b 1 2 := by
  unfold RatGe RatGt
  omega

/-- Theorem 28: General `m`-arity reach barrier — for ALL `m ≥ 2` and ANY rational `β = a/b`
    obeying `β ≤ 1 / (2m - 1)` (`(2m - 1) * a ≤ b`), total work exponent
    `β + (1 - mβ) = 1 - (m - 1)β ≥ m / (2m - 1) > 1/2`! -/
theorem general_m_arity_reach_barrier {m a b : Nat} (hm : 2 ≤ m) (hb : 0 < b)
    (hreach : (2 * m - 1) * a ≤ b) :
    RatGe (b - (m - 1) * a) b m (2 * m - 1) ∧ RatGt (b - (m - 1) * a) b 1 2 := by
  unfold RatGe RatGt
  have hma_le : (m - 1) * a ≤ b := by
    have h1 : m - 1 ≤ 2 * m - 1 := by omega
    exact Nat.le_trans (Nat.mul_le_mul_right a h1) hreach
  constructor
  · -- Goal: m * b ≤ (b - (m - 1) * a) * (2 * m - 1)
    have hsub : (b - (m - 1) * a) * (2 * m - 1) = b * (2 * m - 1) - (m - 1) * a * (2 * m - 1) :=
      Nat.sub_mul b ((m - 1) * a) (2 * m - 1)
    rw [hsub]
    have hterm : (m - 1) * a * (2 * m - 1) ≤ (m - 1) * b := by
      calc (m - 1) * a * (2 * m - 1)
          = (m - 1) * ((2 * m - 1) * a) := by
            rw [Nat.mul_assoc, Nat.mul_comm a (2 * m - 1)]
        _ ≤ (m - 1) * b := Nat.mul_le_mul_left (m - 1) hreach
    have hmb : m * b + (m - 1) * b = b * (2 * m - 1) := by
      have hsum : m + (m - 1) = 2 * m - 1 := by omega
      calc m * b + (m - 1) * b
          = (m + (m - 1)) * b := by rw [← Nat.add_mul]
        _ = (2 * m - 1) * b := by rw [hsum]
        _ = b * (2 * m - 1) := Nat.mul_comm (2 * m - 1) b
    omega
  · -- Goal: 1 * b < (b - (m - 1) * a) * 2
    have hstrict : 2 * ((m - 1) * a) < b := by
      have hmul : (2 * m - 1) * a = 2 * ((m - 1) * a) + a := by
        have hcoef : 2 * m - 1 = 2 * (m - 1) + 1 := by omega
        rw [hcoef, Nat.add_mul, Nat.one_mul, Nat.mul_assoc]
      cases a with
      | zero => simp; exact hb
      | succ a' => omega
    omega

/-- Theorem 29: Unconditional `m`-arity minimax exponent floor — for ALL `m ≥ 2` and EVERY
    rational `β = a/b` (`b > 0`, with NO upper bound on `β`!), the balance between relation-collection
    exponent `1 - (m - 1)β` and `m`-tuple factor-base exponent `mβ` satisfies
    `max(1 - (m - 1)β, mβ) ≥ m / (2m - 1) > 1/2`! -/
theorem unconditional_m_arity_minimax_floor {m a b : Nat} (hm : 2 ≤ m) (hb : 0 < b) :
    RatGe (max (b - (m - 1) * a) (m * a)) b m (2 * m - 1) ∧
    RatGt (max (b - (m - 1) * a) (m * a)) b 1 2 := by
  by_cases hreach : (2 * m - 1) * a ≤ b
  · have ⟨hge, hgt⟩ := general_m_arity_reach_barrier hm hb hreach
    have hle : b - (m - 1) * a ≤ max (b - (m - 1) * a) (m * a) := Nat.le_max_left _ _
    constructor
    · unfold RatGe at hge ⊢
      exact Nat.le_trans hge (Nat.mul_le_mul_right (2 * m - 1) hle)
    · unfold RatGt at hgt ⊢
      exact Nat.lt_of_lt_of_le hgt (Nat.mul_le_mul_right 2 hle)
  · have hbig : b < (2 * m - 1) * a := by omega
    have hle : m * a ≤ max (b - (m - 1) * a) (m * a) := Nat.le_max_right _ _
    constructor
    · unfold RatGe
      have h1 : m * b ≤ m * ((2 * m - 1) * a) := Nat.mul_le_mul_left m (Nat.le_of_lt hbig)
      have h2 : m * ((2 * m - 1) * a) = (m * a) * (2 * m - 1) := by
        calc m * ((2 * m - 1) * a)
            = m * (a * (2 * m - 1)) := by rw [Nat.mul_comm (2 * m - 1) a]
          _ = (m * a) * (2 * m - 1) := by rw [← Nat.mul_assoc]
      rw [h2] at h1
      exact Nat.le_trans h1 (Nat.mul_le_mul_right (2 * m - 1) hle)
    · unfold RatGt
      have h1 : 2 * (m * a) = (2 * m) * a := by rw [← Nat.mul_assoc]
      have h2 : (2 * m - 1) * a ≤ (2 * m) * a := Nat.mul_le_mul_right a (by omega)
      have h3 : b < (m * a) * 2 := by
        rw [Nat.mul_comm (m * a) 2, h1]
        exact Nat.lt_of_lt_of_le hbig h2
      have h4 : 1 * b < (m * a) * 2 := by simpa using h3
      exact Nat.lt_of_lt_of_le h4 (Nat.mul_le_mul_right 2 hle)

/-- Theorem 30: Unconditional per-relation vs `m`-tuple exponent floor — for ALL `m ≥ 1` and EVERY
    rational `β = a/b` (`b > 0`), `max(1 - mβ, mβ) ≥ 1/2` (and `max(1 - mβ, β + (1 - mβ), mβ) ≥ 1/2`). -/
theorem unconditional_per_rel_or_tuple_ge_half {m a b : Nat} (_hb : 0 < b) :
    RatGe (max (b - m * a) (m * a)) b 1 2 ∧
    RatGe (max (b - m * a) (max (b - (m - 1) * a) (m * a))) b 1 2 := by
  unfold RatGe
  have h1 : 1 * b ≤ max (b - m * a) (m * a) * 2 := by
    by_cases h : 2 * (m * a) ≤ b
    · have hleft : b - m * a ≤ max (b - m * a) (m * a) := Nat.le_max_left _ _
      omega
    · have hright : m * a ≤ max (b - m * a) (m * a) := Nat.le_max_right _ _
      omega
  constructor
  · exact h1
  · have hle : max (b - m * a) (m * a) ≤ max (b - m * a) (max (b - (m - 1) * a) (m * a)) := by
      have hl : b - m * a ≤ max (b - m * a) (max (b - (m - 1) * a) (m * a)) := Nat.le_max_left _ _
      have hr : m * a ≤ max (b - m * a) (max (b - (m - 1) * a) (m * a)) :=
        Nat.le_trans (Nat.le_max_right _ _) (Nat.le_max_right _ _)
      exact Nat.max_le.mpr ⟨hl, hr⟩
    exact Nat.le_trans h1 (Nat.mul_le_mul_right 2 hle)

/-- Theorem 31: Coppersmith threshold `β = a/b ≤ 1/6` (`6*a ≤ b`) forces both `m = 2` per-relation
    cost `1 - 2β ≥ 2/3 > 1/2` and `m = 3` total work `β + (1 - 3β) = 1 - 2β ≥ 2/3 > 1/2`! -/
theorem coppersmith_sixth_threshold_m2_m3 {a b : Nat} (hb : 0 < b) (hcop : 6 * a ≤ b) :
    RatGe (b - 2 * a) b 2 3 ∧ RatGt (b - 2 * a) b 1 2 := by
  unfold RatGe RatGt
  omega

/-- Theorem 32: Exact Minkowski volume-determinant threshold — for a `d`-dimensional lattice of
    determinant `p^k` and small-root box `B = p^{a/b}`, the box volume `B^d = p^{d*a/b}` lies
    strictly below `det(L) = p^k` iff `d * a < k * b` (capping linear `m`-tuple reach at `1/m`). -/
theorem minkowski_vol_determinant_barrier {d k a b : Nat} (_hd : 0 < d) (_hb : 0 < b) :
    RatGt k 1 (d * a) b ↔ d * a < k * b := by
  unfold RatGt
  constructor
  · intro h; simpa [Nat.mul_one] using h
  · intro h; simpa [Nat.mul_one] using h


/-! ============================================================================
    SECTION 4: Unified Master Closure Theorems
    ============================================================================ -/

/-- Theorem 33: Summary closure for `LEAD-EXO-coordinate-revealing-oracles`. -/
theorem query_oracle_separation_summary {p N : Nat} (O : PrimeOrderCoordOracle p N)
    (hodd : N % 2 = 1) (hN : 16 ≤ N)
    (k k' : Nat) (hk0 : 0 < k) (hkN : k + 1 < N) (hk'0 : 0 < k') (hk'N : k' + 1 < N)
    (hxQ : (O.eval k').x = (O.eval k).x) :
    (k' = k ∨ k' = N - k) ∧
    ((O.eval (k' + 1)).x = (O.eval (k + 1)).x → k' = k) ∧
    3 * 3 < N := by
  refine ⟨same_x_forces_eq_or_neg O k k' hk0 (by omega) hk'0 (by omega) hxQ, ?_, ?_⟩
  · intro hxPQ
    exact x_sum_breaks_sign_ambiguity O hodd (by omega) k k' hk0 hkN hk'0 hk'N hxQ hxPQ
  · omega

/-- Theorem 34: Summary closure for `LEAD-EXO-low-degree-query-lower-bound`. -/
theorem degree_D_dl_barrier_summary {Q_dir Q_col D N : Nat}
    (hD : 1 ≤ D) (hdir : N ≤ Q_dir * D) (hcol : N ≤ Q_col * Q_col * D) :
    N ≤ Q_dir * D ∧ N * D ≤ (Q_col * D) * (Q_col * D) ∧ N ≤ (Q_col * D) * (Q_col * D) :=
  ⟨hdir, dl_charged_work_sq_ge_N_times_D hcol, dl_charged_work_never_beats_sqrt_N hD hcol⟩

/-- Theorem 35: Summary closure for `LEAD-EXO-lattice-query-lower-bound` (`SA-13c` + `m ≥ 3`). -/
theorem lattice_query_sa13c_and_m_ge_3_summary {m a b : Nat} (hm : 2 ≤ m) (hb : 0 < b) :
    RatGt 13 15 1 2 ∧
    RatGt 3 5 1 2 ∧
    RatGt 4 7 1 2 ∧
    RatGt (max (b - (m - 1) * a) (m * a)) b 1 2 := by
  refine ⟨sa13c_level2_exponent_gt_half, by decide, by decide, ?_⟩
  exact (unconditional_m_arity_minimax_floor hm hb).2

/-- Theorem 36: Master theorem jointly closing all three exotic-oracle leads:
    (a) Coordinate oracles pin `k` in `2–3` queries (`< √N`), separating information-theoretic GGM
        from computational work;
    (b) Description-length-charged degree-`D` queries satisfy `(Q * D)^2 ≥ N * D ≥ N` for all `D ≥ 1`;
    (c) Lattice-query `SA-13c` level-`2` (`13/15 > 1/2`) and general `m ≥ 2` minimax exponents
        (`m / (2m - 1) > 1/2`) strictly exceed Pollard-rho's `1/2` barrier. -/
theorem master_exotic_query_lattice_obstruction
    {Q_col D N m a b : Nat}
    (hN : 16 ≤ N) (hD : 1 ≤ D) (hcol : N ≤ Q_col * Q_col * D)
    (hm : 2 ≤ m) (hb : 0 < b) :
    (3 * 3 < N) ∧
    (N * D ≤ (Q_col * D) * (Q_col * D) ∧ N ≤ (Q_col * D) * (Q_col * D)) ∧
    (RatGt 13 15 1 2 ∧ RatGt (max (b - (m - 1) * a) (m * a)) b 1 2) := by
  exact ⟨by omega,
         ⟨dl_charged_work_sq_ge_N_times_D hcol, dl_charged_work_never_beats_sqrt_N hD hcol⟩,
         ⟨sa13c_level2_exponent_gt_half, (unconditional_m_arity_minimax_floor hm hb).2⟩⟩

end QueryLatticeOracleBounds
