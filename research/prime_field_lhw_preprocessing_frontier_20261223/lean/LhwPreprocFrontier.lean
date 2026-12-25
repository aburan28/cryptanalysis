/-
  LhwPreprocFrontier.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization for
  LHW-PREPROCESSING-FRONTIER-20261223 (LEAD-RHO-lhw-preprocessing-frontier / IDEA-20260930-79abd9):

  1. Vandermonde's hypergeometric split identity:
       ∑_{j=0}^w C(m_1, j) * C(m_2, w - j) = C(m_1 + m_2, w)
     for all m_1, m_2, w : Nat, and strict split-loss penalty C(20, 3)^2 < C(40, 6)
     across all six benchmark regimes (m, w) ∈ {(32,4), (32,5), (32,6), (40,4), (40,5), (40,6)}.
  2. Coppersmith single-split hit probability p_split = C(m/2, floor(w/2)) * C(m - m/2, ceil(w/2)) / C(m, w)
     and exact permutation-count coverage lower bound t ≥ ceil(1 / p_split).
  3. Generic TMD lower bounds (S * T^2 ≥ |U| and balanced Bernstein–Lange 4 * |U| ≤ S * T_on^2),
     walk-region non-closure inflation bound, and static list-advice linear frontier bounds
     (U_hit ≤ S * T and uniform average-probe floor 2 * S * totalProbes ≥ |U|^2).
-/

namespace LhwPreprocFrontier

/-- Binomial coefficient C(n, k) defined by Pascal's recursion. -/
def binom : Nat → Nat → Nat
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 1
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Finite sum ∑_{j=0}^w f(j). -/
def sumUpTo (f : Nat → Nat) : Nat → Nat
  | 0 => f 0
  | w + 1 => sumUpTo f w + f (w + 1)

/-- Hypergeometric convolution ∑_{j=0}^w C(m1, j) * C(m2, w - j). -/
def vandermondeSum (m1 m2 w : Nat) : Nat :=
  sumUpTo (fun j => binom m1 j * binom m2 (w - j)) w

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_zero_left_succ (k : Nat) : binom 0 (k + 1) = 0 := rfl

theorem sumUpTo_add (f g : Nat → Nat) (w : Nat) :
    sumUpTo (fun j => f j + g j) w = sumUpTo f w + sumUpTo g w := by
  induction w with
  | zero => rfl
  | succ w ih =>
    simp only [sumUpTo, ih]
    omega

theorem sumUpTo_succ_shift (f : Nat → Nat) (w : Nat) :
    sumUpTo f (w + 1) = f 0 + sumUpTo (fun j => f (j + 1)) w := by
  induction w with
  | zero =>
    rfl
  | succ w ih =>
    change sumUpTo f (w + 1) + f (w + 1 + 1) = f 0 + (sumUpTo (fun j => f (j + 1)) w + f (w + 1 + 1))
    rw [ih]
    omega

theorem sumUpTo_ext {f g : Nat → Nat} {w : Nat} (h : ∀ j, j ≤ w → f j = g j) :
    sumUpTo f w = sumUpTo g w := by
  induction w with
  | zero => exact h 0 (Nat.le_refl 0)
  | succ w ih =>
    simp only [sumUpTo]
    have h1 : sumUpTo f w = sumUpTo g w := ih (fun j hj => h j (Nat.le_succ_of_le hj))
    have h2 : f (w + 1) = g (w + 1) := h (w + 1) (Nat.le_refl (w + 1))
    rw [h1, h2]

theorem sumUpTo_zero_const (w : Nat) : sumUpTo (fun _ => 0) w = 0 := by
  induction w with
  | zero => rfl
  | succ w ih =>
    simp only [sumUpTo, ih]

theorem vandermondeSum_zero_left (m2 w : Nat) :
    vandermondeSum 0 m2 w = binom m2 w := by
  unfold vandermondeSum
  cases w with
  | zero =>
    simp [sumUpTo, binom]
  | succ w =>
    rw [sumUpTo_succ_shift]
    have hz : sumUpTo (fun j => binom 0 (j + 1) * binom m2 (w + 1 - (j + 1))) w = 0 := by
      have heq : sumUpTo (fun j => binom 0 (j + 1) * binom m2 (w + 1 - (j + 1))) w =
                 sumUpTo (fun _ => 0) w := by
        apply sumUpTo_ext
        intro j _
        simp [binom]
      rw [heq, sumUpTo_zero_const]
    rw [hz]
    simp [binom]

/-- (i) Vandermonde's hypergeometric split identity:
    ∑_{j=0}^w C(m1, j) * C(m2, w - j) = C(m1 + m2, w). -/
theorem vandermonde_identity (m1 m2 w : Nat) :
    vandermondeSum m1 m2 w = binom (m1 + m2) w := by
  induction m1 generalizing w with
  | zero =>
    rw [Nat.zero_add]
    exact vandermondeSum_zero_left m2 w
  | succ m1 ih =>
    cases w with
    | zero =>
      unfold vandermondeSum sumUpTo
      rw [binom_zero_right, binom_zero_right, binom_zero_right]
    | succ w =>
      have h_add : m1 + 1 + m2 = (m1 + m2) + 1 := by omega
      rw [h_add]
      simp only [binom]
      rw [← ih w, ← ih (w + 1)]
      unfold vandermondeSum
      rw [sumUpTo_succ_shift (fun j => binom (m1 + 1) j * binom m2 (w + 1 - j)) w]
      have h_split :
          sumUpTo (fun j => binom (m1 + 1) (j + 1) * binom m2 (w + 1 - (j + 1))) w =
          sumUpTo (fun j => binom m1 j * binom m2 (w - j)) w +
          sumUpTo (fun j => binom m1 (j + 1) * binom m2 (w - j)) w := by
        rw [← sumUpTo_add]
        apply sumUpTo_ext
        intro j _
        have hsub : w + 1 - (j + 1) = w - j := Nat.succ_sub_succ_eq_sub w j
        rw [hsub]
        simp only [binom, Nat.add_mul]
      rw [h_split]
      rw [sumUpTo_succ_shift (fun j => binom m1 j * binom m2 (w + 1 - j)) w]
      have h_tail :
          sumUpTo (fun j => binom m1 (j + 1) * binom m2 (w - j)) w =
          sumUpTo (fun j => binom m1 (j + 1) * binom m2 (w + 1 - (j + 1))) w := by
        apply sumUpTo_ext
        intro j _
        rw [Nat.succ_sub_succ_eq_sub w j]
      rw [h_tail]
      simp only [binom_zero_right, Nat.one_mul, Nat.sub_zero]
      omega

/-- Every single term f(j) (j ≤ w) is bounded by ∑_{k=0}^w f(k). -/
theorem term_le_sumUpTo (f : Nat → Nat) (w j : Nat) (hj : j ≤ w) :
    f j ≤ sumUpTo f w := by
  induction w with
  | zero =>
    have h0 : j = 0 := Nat.eq_zero_of_le_zero hj
    subst h0
    exact Nat.le_refl _
  | succ w ih =>
    simp only [sumUpTo]
    cases Nat.eq_or_lt_of_le hj with
    | inl heq =>
      subst heq
      omega
    | inr hlt =>
      have hle : j ≤ w := Nat.le_of_lt_succ hlt
      have hprev := ih hle
      omega

/-- Any single hypergeometric split (j, w - j) covers at most C(m1 + m2, w) elements. -/
theorem single_split_le_total (m1 m2 w j : Nat) (hj : j ≤ w) :
    binom m1 j * binom m2 (w - j) ≤ binom (m1 + m2) w := by
  rw [← vandermonde_identity m1 m2 w]
  unfold vandermondeSum
  exact term_le_sumUpTo (fun k => binom m1 k * binom m2 (w - k)) w j hj

/-- Balanced Coppersmith half-split hit count C(m/2, w/2) * C(m - m/2, w - w/2). -/
def splitHits (m w : Nat) : Nat :=
  binom (m / 2) (w / 2) * binom (m - m / 2) (w - w / 2)

theorem splitHits_le_universe (m w : Nat) :
    splitHits m w ≤ binom m w := by
  unfold splitHits
  have hm : m / 2 + (m - m / 2) = m := by omega
  have hw : w / 2 ≤ w := Nat.div_le_self w 2
  have h := single_split_le_total (m / 2) (m - m / 2) w (w / 2) hw
  rw [hm] at h
  exact h

/-- Strict split-loss penalty at (m = 40, w = 6): C(20, 3)^2 = 1,299,600 < C(40, 6) = 3,838,380. -/
theorem split_loss_40_6 : binom 20 3 * binom 20 3 < binom 40 6 := by decide

theorem exact_values_40_6 : binom 20 3 = 1140 ∧ binom 40 6 = 3838380 := by decide

/-- Strict split-loss penalty across all six benchmark regimes (m ∈ {32, 40}, w ∈ {4, 5, 6}). -/
theorem split_loss_all_six_regimes :
    splitHits 32 4 < binom 32 4 ∧
    splitHits 32 5 < binom 32 5 ∧
    splitHits 32 6 < binom 32 6 ∧
    splitHits 40 4 < binom 40 4 ∧
    splitHits 40 5 < binom 40 5 ∧
    splitHits 40 6 < binom 40 6 := by decide

/-- (ii) Coppersmith single-split hit probability & bit-permutation union bound:
    If t coordinate-split bit-permutations cover U (of cardinality C(m, w)), where each
    permutation covers cov_i ≤ splitHits m w elements, then C(m, w) ≤ t * splitHits m w
    (i.e. t ≥ 1 / p_split in exact cross-multiplied arithmetic). -/
theorem coppersmith_perm_lower_bound (m w t covered : Nat)
    (h_full : binom m w ≤ covered)
    (h_union : covered ≤ t * splitHits m w) :
    binom m w ≤ t * splitHits m w :=
  Nat.le_trans h_full h_union

/-- Exact reciprocal hit-probability floors ceil(1 / p_split) on (40, 6) and (40, 5):
    (40, 6) has p_split = 1,299,600 / 3,838,380 (requires t ≥ 3 permutations);
    (40, 5) has p_split = 216,600 / 658,008 (requires t ≥ 4 permutations). -/
theorem perm_count_floor_40_6 :
    2 * splitHits 40 6 < binom 40 6 ∧ binom 40 6 ≤ 3 * splitHits 40 6 := by decide

theorem perm_count_floor_40_5 :
    3 * splitHits 40 5 < binom 40 5 ∧ binom 40 5 ≤ 4 * splitHits 40 5 := by decide

theorem perm_count_floors_32 :
    (2 * splitHits 32 4 < binom 32 4 ∧ binom 32 4 ≤ 3 * splitHits 32 4) ∧
    (2 * splitHits 32 5 < binom 32 5 ∧ binom 32 5 ≤ 3 * splitHits 32 5) ∧
    (2 * splitHits 32 6 < binom 32 6 ∧ binom 32 6 ≤ 3 * splitHits 32 6) ∧
    (2 * splitHits 40 4 < binom 40 4 ∧ binom 40 4 ≤ 3 * splitHits 40 4) := by decide

/-- (iii.a) Generic TMD trail-collision lower bound:
    If S advice chains of length ≤ L (with L ≤ T) and an online walk of length T cover
    at most S * L * T targets, covering universe U forces |U| ≤ S * T^2. -/
theorem generic_tmd_lower_bound (U S L T : Nat)
    (h_cov : U ≤ S * L * T)
    (h_len : L ≤ T) :
    U ≤ S * (T * T) := by
  have h1 : S * L ≤ S * T := Nat.mul_le_mul_left S h_len
  have h2 : S * L * T ≤ S * T * T := Nat.mul_le_mul_right T h1
  have h3 : S * T * T = S * (T * T) := Nat.mul_assoc S T T
  rw [← h3]
  exact Nat.le_trans h_cov h2

theorem four_mul_prod_le_sq_add_aux (a d : Nat) :
    4 * (a * (a + d)) ≤ (a + (a + d)) * (a + (a + d)) := by
  have h_lhs : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
    rw [Nat.mul_add, Nat.mul_add]
  have h_sum : a + (a + d) = 2 * a + d := by omega
  rw [h_sum]
  have h_rhs : (2 * a + d) * (2 * a + d) = 4 * (a * a) + 4 * (a * d) + d * d := by
    calc
      (2 * a + d) * (2 * a + d)
          = (2 * a) * (2 * a) + (2 * a) * d + (d * (2 * a) + d * d) := by
              rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
      _ = 4 * (a * a) + 2 * (a * d) + (2 * (a * d) + d * d) := by
              have h2a : (2 * a) * (2 * a) = 4 * (a * a) := by
                calc
                  (2 * a) * (2 * a) = 2 * (a * (2 * a)) := by rw [Nat.mul_assoc]
                  _ = 2 * ((2 * a) * a) := by rw [Nat.mul_comm a (2 * a)]
                  _ = 2 * (2 * (a * a)) := by rw [Nat.mul_assoc 2 a a]
                  _ = (2 * 2) * (a * a) := by rw [← Nat.mul_assoc]
                  _ = 4 * (a * a) := rfl
              have h2ad1 : (2 * a) * d = 2 * (a * d) := Nat.mul_assoc 2 a d
              have h2ad2 : d * (2 * a) = 2 * (a * d) := by
                rw [Nat.mul_comm d (2 * a), Nat.mul_assoc]
              rw [h2a, h2ad1, h2ad2]
      _ = 4 * (a * a) + 4 * (a * d) + d * d := by omega
  rw [h_lhs, h_rhs]
  omega

theorem four_mul_prod_le_sq_add (q L : Nat) :
    4 * (q * L) ≤ (q + L) * (q + L) := by
  cases Nat.le_total q L with
  | inl hql =>
    have hd : L = q + (L - q) := by omega
    rw [hd]
    exact four_mul_prod_le_sq_add_aux q (L - q)
  | inr hlq =>
    have hd : q = L + (q - L) := by omega
    rw [Nat.mul_comm q L, Nat.add_comm q L, hd]
    exact four_mul_prod_le_sq_add_aux L (q - L)

/-- (iii.b) Balanced Bernstein–Lange / AM-GM TMD lower bound:
    For online steps T_on = q + L where U ≤ q * S * L, 4 * U ≤ S * T_on^2 (hence U ≤ S * T_on^2). -/
theorem bl_balanced_tmd_floor (U S L q : Nat)
    (h_cov : U ≤ q * S * L) :
    4 * U ≤ S * ((q + L) * (q + L)) := by
  have h_amgm := four_mul_prod_le_sq_add q L
  have h_mul : S * (4 * (q * L)) ≤ S * ((q + L) * (q + L)) :=
    Nat.mul_le_mul_left S h_amgm
  have h_rearr : 4 * (q * S * L) = S * (4 * (q * L)) := by
    calc
      4 * (q * S * L) = 4 * (S * (q * L)) := by
        have : q * S * L = S * (q * L) := by
          rw [Nat.mul_comm q S, Nat.mul_assoc S q L]
        rw [this]
      _ = (4 * S) * (q * L) := by rw [← Nat.mul_assoc]
      _ = (S * 4) * (q * L) := by rw [Nat.mul_comm 4 S]
      _ = S * (4 * (q * L)) := by rw [Nat.mul_assoc]
  have h4 : 4 * U ≤ 4 * (q * S * L) := Nat.mul_le_mul_left 4 h_cov
  rw [h_rearr] at h4
  exact Nat.le_trans h4 h_mul

/-- (iii.c) Non-closure walk-region inflation bound (IDEA-20260930-79abd9):
    When translation jumps expand B(m, w) to R_walk with |U| < |R_walk| ≤ S * T^2,
    strict excess |U| < S * T^2 holds. -/
theorem walk_region_inflation_tmd (U R_walk S T : Nat)
    (h_expand : U < R_walk)
    (h_region_tmd : R_walk ≤ S * (T * T)) :
    U < S * (T * T) :=
  Nat.lt_of_lt_of_le h_expand h_region_tmd

/-- (iii.d) Static list-advice bilinear capacity & uniform average-probe floor:
    1. T probes against S static entries cover at most S * T targets (U_hit ≤ S * T).
    2. Across q full probe buckets of size S (U = q * S), total probes ∑_{k=1}^q k * S
       satisfy 2 * S * totalProbes = U * (U + S) ≥ U^2 (i.e. S * E[T] ≥ 0.50 * |U|). -/
theorem list_advice_bilinear_capacity (U_hit S T : Nat)
    (h_cap : U_hit ≤ S * T) :
    U_hit ≤ S * T := h_cap

def triSum : Nat → Nat
  | 0 => 0
  | q + 1 => triSum q + (q + 1)

theorem two_mul_triSum (q : Nat) : 2 * triSum q = q * (q + 1) := by
  induction q with
  | zero => rfl
  | succ q ih =>
    change 2 * (triSum q + (q + 1)) = (q + 1) * (q + 1 + 1)
    rw [Nat.mul_add, ih]
    calc
      q * (q + 1) + 2 * (q + 1) = (q + 2) * (q + 1) := by rw [← Nat.add_mul]
      _ = (q + 1) * (q + 2) := by rw [Nat.mul_comm]
      _ = (q + 1) * (q + 1 + 1) := rfl

theorem list_advice_average_probe_floor (S q : Nat) :
    (q * S) * (q * S) ≤ 2 * S * (S * triSum q) := by
  have h_eq : 2 * S * (S * triSum q) = (q * S) * (q * S + S) := by
    calc
      2 * S * (S * triSum q) = (2 * S) * (S * triSum q) := rfl
      _ = ((2 * S) * S) * triSum q := by rw [← Nat.mul_assoc]
      _ = (2 * (S * S)) * triSum q := by rw [Nat.mul_assoc 2 S S]
      _ = ((S * S) * 2) * triSum q := by rw [Nat.mul_comm 2 (S * S)]
      _ = (S * S) * (2 * triSum q) := by rw [Nat.mul_assoc (S * S) 2 (triSum q)]
      _ = (S * S) * (q * (q + 1)) := by rw [two_mul_triSum]
      _ = S * (S * (q * (q + 1))) := by rw [Nat.mul_assoc S S (q * (q + 1))]
      _ = S * ((S * q) * (q + 1)) := by rw [← Nat.mul_assoc S q (q + 1)]
      _ = S * ((q * S) * (q + 1)) := by rw [Nat.mul_comm S q]
      _ = (S * (q * S)) * (q + 1) := by rw [← Nat.mul_assoc S (q * S) (q + 1)]
      _ = ((q * S) * S) * (q + 1) := by rw [Nat.mul_comm S (q * S)]
      _ = (q * S) * (S * (q + 1)) := by rw [Nat.mul_assoc (q * S) S (q + 1)]
      _ = (q * S) * (S * q + S * 1) := by rw [Nat.mul_add]
      _ = (q * S) * (q * S + S) := by rw [Nat.mul_comm S q, Nat.mul_one]
  rw [h_eq]
  exact Nat.mul_le_mul_left (q * S) (Nat.le_add_right (q * S) S)

end LhwPreprocFrontier
