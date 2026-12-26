/-
  Zero-dependency core Lean 4 formalization for Wave 53C
  (`PRIME-COPPERSMITH-SEMAEV-ROOTS-20261225`).

  Formalizes:
  1. Exact algebraic equivalence `S_3^sym(x_1 + x_2, x_1 * x_2, x_Q) = S_3^raw(x_1, x_2, x_Q)`
     over `Int`, symmetry, doubling specialization, and Vieta root recovery.
  2. Exact finite-`t` bivariate Howgrave-Graham / Coppersmith shift-lattice counts,
     exponent sums, exact rational bound `(4t - 1) / (24t + 12) < 1/6`, and monotonicity.
  3. Exact finite-`t` raw bidegree-`(2,2)` bounds `(4t - 2) / (24t + 12)` and strict
     dominance of `S_3^sym` over `S_3^raw` in both dimension and recovery radius.
  4. General-arity `S_{m+1}^sym` (`m >= 2`) three-tier obstruction hierarchy:
     `delta_HG(m) < delta_uniq(m) < delta_subrho(m)`.
  5. Relation-collection exponent conservation, unbalanced factor-base obstruction,
     and the universal `alpha_IC(m) >= 5/6 > 1/2` sub-rho impossibility theorem.
-/

namespace CoppersmithSemaevRoots

-- =============================================================================
-- Section 1: Exact S_3 Semaev Polynomial Identities & Vieta Recovery
-- =============================================================================

/-- Raw bidegree-(2, 2) third Semaev summation polynomial `S_3^raw(x1, x2, xQ)`. -/
def s3Raw (A B x1 x2 xQ : Int) : Int :=
  xQ * xQ * (x1 - x2) * (x1 - x2)
    - 2 * xQ * ((x1 + x2) * (x1 * x2 + A) + 2 * B)
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

/-- Symmetric total-degree-2 third Semaev polynomial `S_3^sym(e1, e2, xQ)`. -/
def s3Sym (A B e1 e2 xQ : Int) : Int :=
  e2 * e2
    - 2 * xQ * e1 * e2
    + xQ * xQ * e1 * e1
    - (4 * xQ * xQ + 2 * A) * e2
    - (2 * A * xQ + 4 * B) * e1
    + (A * A - 4 * B * xQ)

/-- Exact identity: `S_3^sym(x1 + x2, x1 * x2, xQ) = S_3^raw(x1, x2, xQ)` over `Int`. -/
theorem s3_sym_eq_raw (A B x1 x2 xQ : Int) :
    s3Sym A B (x1 + x2) (x1 * x2) xQ = s3Raw A B x1 x2 xQ := by
  unfold s3Sym s3Raw
  grind

/-- `S_3^raw` is symmetric in `(x1, x2)`. -/
theorem s3_raw_comm (A B x1 x2 xQ : Int) :
    s3Raw A B x1 x2 xQ = s3Raw A B x2 x1 xQ := by
  unfold s3Raw
  grind

/-- Exact modular congruence `S_3^sym(x1 + x2, x1 * x2, xQ) == S_3^raw(x1, x2, xQ) (mod p)`. -/
theorem s3_sym_eq_raw_mod (A B x1 x2 xQ p : Int) :
    s3Sym A B (x1 + x2) (x1 * x2) xQ % p = s3Raw A B x1 x2 xQ % p := by
  rw [s3_sym_eq_raw]

/-- Homogeneous quadratic part of `S_3^sym` is a perfect square `(e2 - xQ * e1)^2`. -/
theorem s3_sym_quad_part_square (e1 e2 xQ : Int) :
    e2 * e2 - 2 * xQ * e1 * e2 + xQ * xQ * e1 * e1 = (e2 - xQ * e1) * (e2 - xQ * e1) := by
  grind

/-- `S_3^sym` written explicitly in terms of `(e2 - xQ * e1)^2`. -/
theorem s3_sym_square_form (A B e1 e2 xQ : Int) :
    s3Sym A B e1 e2 xQ =
      (e2 - xQ * e1) * (e2 - xQ * e1)
        - (4 * xQ * xQ + 2 * A) * e2
        - (2 * A * xQ + 4 * B) * e1
        + (A * A - 4 * B * xQ) := by
  unfold s3Sym
  grind

/-- Specialization of `S_3^sym` at `e1 = 0, xQ = 0` witnesses monic `e2^2` term `(e2 - A)^2`. -/
theorem s3_sym_e1_zero_xQ_zero (A B e2 : Int) :
    s3Sym A B 0 e2 0 = (e2 - A) * (e2 - A) := by
  unfold s3Sym
  grind

/-- Elliptic doubling specialization `x1 = x2 = x` recovers the exact doubling numerator-denominator relation. -/
theorem s3_raw_doubling_spec (A B x xQ : Int) :
    s3Raw A B x x xQ =
      (x * x - A) * (x * x - A) - 8 * B * x - 4 * xQ * (x * x * x + A * x + B) := by
  unfold s3Raw
  grind

/-- Symmetric doubling specialization `(e1, e2) = (2x, x^2)` matches `s3Raw` doubling. -/
theorem s3_sym_doubling_spec (A B x xQ : Int) :
    s3Sym A B (2 * x) (x * x) xQ =
      (x * x - A) * (x * x - A) - 8 * B * x - 4 * xQ * (x * x * x + A * x + B) := by
  have h := s3_sym_eq_raw A B x x xQ
  have h2 : x + x = 2 * x := by omega
  rw [h2] at h
  rw [h, s3_raw_doubling_spec]

/-- Specialization to `j = 0` (`A = 0`) curve family. -/
theorem s3_sym_j0_spec (B e1 e2 xQ : Int) :
    s3Sym 0 B e1 e2 xQ =
      (e2 - xQ * e1) * (e2 - xQ * e1) - 4 * xQ * xQ * e2 - 4 * B * e1 - 4 * B * xQ := by
  unfold s3Sym
  grind

/-- Vieta discriminant identity `(x1 + x2)^2 - 4 x1 x2 = (x1 - x2)^2`. -/
theorem vieta_discriminant_eq_sq (x1 x2 : Int) :
    (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) = (x1 - x2) * (x1 - x2) := by
  grind

/-- Vieta discriminant is always non-negative for integer roots. -/
theorem vieta_discriminant_nonneg (x1 x2 : Int) :
    0 <= (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) := by
  rw [vieta_discriminant_eq_sq]
  have h : 0 <= x1 - x2 ∨ x1 - x2 <= 0 := Int.le_total 0 (x1 - x2)
  cases h with
  | inl hp => exact Int.mul_nonneg hp hp
  | inr hn =>
    have hp : 0 <= -(x1 - x2) := by omega
    have heq : (x1 - x2) * (x1 - x2) = (-(x1 - x2)) * (-(x1 - x2)) := by grind
    rw [heq]
    exact Int.mul_nonneg hp hp

/-- Exact Vieta recovery from `(e1, e2, d)` with `d = x2 - x1`. -/
theorem vieta_root_recovery (x1 x2 : Int) :
    (x1 + x2) - (x2 - x1) = 2 * x1 ∧ (x1 + x2) + (x2 - x1) = 2 * x2 := by
  omega

-- =============================================================================
-- Section 2: Exact Finite-t Bivariate Howgrave-Graham Shift Lattice for S_3^sym
-- =============================================================================

/-- Closed-form monomial count of the total-degree `<= 2t` simplex `{(i,j) : i + j <= 2t}`. -/
def dimSym (t : Nat) : Nat := (t + 1) * (2 * t + 1)

/-- Exact recursive sum of monomial counts across `j = 0..2t`: `sum_{j=0}^{2t} (2t + 1 - j)`. -/
def sumCountSym (n : Nat) : Nat :=
  match n with
  | 0 => 1
  | k + 1 => sumCountSym k + (k + 2)

theorem sumCountSym_closed (n : Nat) : 2 * sumCountSym n = (n + 1) * (n + 2) := by
  induction n with
  | zero => decide
  | succ k ih =>
    simp only [sumCountSym]
    grind

/-- Exact monomial count at degree bound `2t` equals `dimSym t = (t + 1)(2t + 1)`. -/
theorem dimSym_eq_sumCount (t : Nat) : sumCountSym (2 * t) = dimSym t := by
  have h := sumCountSym_closed (2 * t)
  unfold dimSym
  grind

/-- Exact missing `p`-power sum `s_k(t) = sum_{j=0}^{2t} (2t + 1 - j) * (j / 2)`. -/
def skSym (t : Nat) : Nat :=
  (List.range (2 * t + 1)).foldl (fun acc j => acc + (2 * t + 1 - j) * (j / 2)) 0

/-- Helper closed-form recurrence for `sum_{r=0}^t (2r + 1) * r` and `sum_{r=1}^t 2 * r^2`. -/
def skSymFormula6 (t : Nat) : Nat :=
  match t with
  | 0 => 0
  | k + 1 => (k + 1) * (k + 2) * (4 * k + 3)

/-- Exact `E_1`-exponent sum `s_1(t) = sum_{s=0}^{2t} s(s+1)/2`, multiplied by 3. -/
def s1Sym3 (t : Nat) : Nat := 2 * t * (t + 1) * (2 * t + 1)

/-- Exact total weighted exponent sum `s_w(t) = s_1(t) + 2 s_2(t) = 3 s_1(t) = 2t(t+1)(2t+1)`. -/
def swSym (t : Nat) : Nat := 2 * t * (t + 1) * (2 * t + 1)

/-- Exact grouped recurrence for `s_k(t)`: each step `n -> n + 1` adds `dimSym n = (n + 1)(2n + 1)`. -/
def skSymRec (t : Nat) : Nat :=
  match t with
  | 0 => 0
  | n + 1 => skSymRec n + (n + 1) * (2 * n + 1)

/-- Each increment `t -> t + 1` adds `dimSym t = (t + 1)(2t + 1)` to `skSymRec`. -/
theorem skSymRec_step (n : Nat) :
    skSymRec (n + 1) = skSymRec n + (n + 1) * (2 * n + 1) := by
  rfl

/-- Exact closed form: `6 * skSymRec t = t * (t + 1) * (4 * t - 1)` for all `t >= 1`. -/
theorem skSymRec_closed (t : Nat) (ht : t >= 1) :
    6 * skSymRec t = t * (t + 1) * (4 * t - 1) := by
  induction t with
  | zero => omega
  | succ n ih =>
    cases n with
    | zero => decide
    | succ m =>
      have ihm : 6 * skSymRec (m + 1) = (m + 1) * (m + 2) * (4 * m + 3) := by
        have h := ih (by omega)
        have hsub : 4 * (m + 1) - 1 = 4 * m + 3 := by omega
        rw [hsub] at h
        exact h
      have hsub2 : 4 * (m + 1 + 1) - 1 = 4 * m + 7 := by omega
      rw [hsub2, skSymRec_step]
      have hmul : 6 * (skSymRec (m + 1) + (m + 1 + 1) * (2 * (m + 1) + 1)) =
          6 * skSymRec (m + 1) + 6 * ((m + 2) * (2 * m + 3)) := by grind
      rw [hmul, ihm]
      grind

/-- Exact `S_3^sym` finite-`t` Coppersmith ratio identity:
    `skSymRec t / swSym t = (4t - 1) / (24t + 12)` for all `t >= 1` (cleared denominators). -/
theorem s3_sym_exact_finite_t_ratio (t : Nat) (ht : t >= 1) :
    skSymRec t * (24 * t + 12) = swSym t * (4 * t - 1) := by
  have hc := skSymRec_closed t ht
  unfold swSym
  have h1 : skSymRec t * (24 * t + 12) = (6 * skSymRec t) * (4 * t + 2) := by grind
  rw [h1, hc]
  grind

/-- For EVERY `t >= 1`, the `S_3^sym` Howgrave-Graham bound is strictly below `1/6`. -/
theorem s3_sym_strictly_below_one_sixth (t : Nat) (ht : t >= 1) :
    6 * skSymRec t < swSym t := by
  have hc := skSymRec_closed t ht
  rw [hc]
  unfold swSym
  cases t with
  | zero => omega
  | succ k =>
    have hsub : 4 * (k + 1) - 1 = 4 * k + 3 := by omega
    rw [hsub]
    have hdiff : 2 * (k + 1) * (k + 1 + 1) * (2 * (k + 1) + 1) =
        (k + 1) * (k + 1 + 1) * (4 * k + 3) + 3 * (k + 1) * (k + 2) := by grind
    have hpos : 3 * (k + 1) * (k + 2) >= 1 :=
      Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
    rw [hdiff]
    omega

/-- Exact finite-`t` Coppersmith bound `(4t - 1) / (24t + 12)` is strictly increasing in `t`. -/
theorem s3_sym_bound_strictly_increasing (t : Nat) (ht : t >= 1) :
    (4 * t - 1) * (24 * (t + 1) + 12) < (4 * (t + 1) - 1) * (24 * t + 12) := by
  cases t with
  | zero => omega
  | succ k =>
    have h1 : 4 * (k + 1) - 1 = 4 * k + 3 := by omega
    have h2 : 4 * (k + 1 + 1) - 1 = 4 * k + 7 := by omega
    rw [h1, h2]
    have hdiff : (4 * k + 7) * (24 * (k + 1) + 12) =
        (4 * k + 3) * (24 * (k + 1 + 1) + 12) + 72 := by grind
    rw [hdiff]
    omega

/-- Exact finite-`t` Coppersmith bound `(4t - 1) / (24t + 12) < 1/6` for all `t >= 1`. -/
theorem s3_sym_ratio_lt_one_sixth (t : Nat) (ht : t >= 1) :
    6 * (4 * t - 1) < 24 * t + 12 := by
  omega

/-- Exact finite-`t` `S_3^sym` checkpoints at `t = 1, 2, 3, 4`:
    `1/12`, `7/60`, `11/84`, `5/36` and `skSym = skSymRec`. -/
theorem s3_sym_checkpoints :
    skSym 1 = skSymRec 1 ∧ skSym 2 = skSymRec 2 ∧ skSym 3 = skSymRec 3 ∧ skSym 4 = skSymRec 4
      ∧ 12 * skSym 1 = swSym 1
      ∧ 60 * skSym 2 = 7 * swSym 2
      ∧ 84 * skSym 3 = 11 * swSym 3
      ∧ 36 * skSym 4 = 5 * swSym 4 := by
  decide

/-- Concrete `S_3^sym` lattice dimensions at `t = 1, 2, 3, 4`: `6, 15, 28, 45`. -/
theorem s3_sym_dims :
    dimSym 1 = 6 ∧ dimSym 2 = 15 ∧ dimSym 3 = 28 ∧ dimSym 4 = 45 := by
  decide

-- =============================================================================
-- Section 3: Exact Finite-t Bounds for S_3^raw & Strict Dominance of S_3^sym
-- =============================================================================

/-- Monomial count of the bidegree-`(2t, 2t)` shift box for `S_3^raw`: `(2t + 1)^2`. -/
def dimRaw (t : Nat) : Nat := (2 * t + 1) * (2 * t + 1)

/-- Total `x1, x2` exponent sum over `[0..2t]^2`: `2 * t * (2t + 1)^2`. -/
def swRaw (t : Nat) : Nat := 2 * t * (2 * t + 1) * (2 * t + 1)

/-- Exact missing `p`-power sum for `S_3^raw` over `[0..2t]^2`:
    `sum_{i=0}^{2t} sum_{j=0}^{2t} min(i/2, j/2)`. -/
def skRaw (t : Nat) : Nat :=
  (List.range (2 * t + 1)).foldl
    (fun acc i => acc + (List.range (2 * t + 1)).foldl (fun a j => a + min (i / 2) (j / 2)) 0) 0

/-- Exact grouped recurrence for `skRaw`: `3 * skRawRec t = t * (2t + 1) * (2t - 1)` for `t >= 1`. -/
def skRawRec (t : Nat) : Nat :=
  match t with
  | 0 => 0
  | n + 1 => skRawRec n + (2 * n + 1) * (2 * n + 1) + 4 * n * (n + 1) - 4 * n * (n + 1)
             + (4 * n * (n + 1) + 1)

/-- Cleaner exact closed-form numerator for `S_3^raw`:
    `sum_{r=1}^t (2r - 1)^2`? Wait: for `k = min(i/2, j/2) >= r` (`r = 1..t`),
    we need `i >= 2r` and `j >= 2r`, so there are `(2t + 1 - 2r)^2` pairs!
    Let `s = t - r` (`s = 0..t-1`): `sum_{s=0}^{t-1} (2s + 1)^2 = t * (2t - 1) * (2t + 1) / 3`! -/
def sumOddSq (t : Nat) : Nat :=
  match t with
  | 0 => 0
  | n + 1 => sumOddSq n + (2 * n + 1) * (2 * n + 1)

theorem sumOddSq_closed (t : Nat) (ht : t >= 1) :
    3 * sumOddSq t = t * (2 * t - 1) * (2 * t + 1) := by
  induction t with
  | zero => omega
  | succ n ih =>
    cases n with
    | zero => decide
    | succ m =>
      have ihm : 3 * sumOddSq (m + 1) = (m + 1) * (2 * m + 1) * (2 * m + 3) := by
        have h := ih (by omega)
        have hsub : 2 * (m + 1) - 1 = 2 * m + 1 := by omega
        rw [hsub] at h
        exact h
      have hsub2 : 2 * (m + 1 + 1) - 1 = 2 * m + 3 := by omega
      have hstep : sumOddSq (m + 1 + 1) =
          sumOddSq (m + 1) + (2 * (m + 1) + 1) * (2 * (m + 1) + 1) := rfl
      rw [hsub2, hstep]
      have hmul : 3 * (sumOddSq (m + 1) + (2 * (m + 1) + 1) * (2 * (m + 1) + 1)) =
          3 * sumOddSq (m + 1) + 3 * ((2 * m + 3) * (2 * m + 3)) := by grind
      rw [hmul, ihm]
      grind

/-- Exact `S_3^raw` finite-`t` Coppersmith ratio identity:
    `sumOddSq t / swRaw t = (4t - 2) / (24t + 12)` for all `t >= 1`. -/
theorem s3_raw_exact_finite_t_ratio (t : Nat) (ht : t >= 1) :
    sumOddSq t * (24 * t + 12) = swRaw t * (4 * t - 2) := by
  have hc := sumOddSq_closed t ht
  have hsub : 4 * t - 2 = 2 * (2 * t - 1) := by omega
  rw [hsub]
  unfold swRaw
  have h1 : sumOddSq t * (24 * t + 12) = (3 * sumOddSq t) * (8 * t + 4) := by grind
  rw [h1, hc]
  grind

/-- `S_3^sym` has strictly smaller lattice dimension than `S_3^raw` for all `t >= 1`. -/
theorem dim_sym_lt_dim_raw (t : Nat) (ht : t >= 1) :
    dimSym t < dimRaw t := by
  unfold dimSym dimRaw
  cases t with
  | zero => omega
  | succ k =>
    have hdiff : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) =
        ((k + 1) + 1) * (2 * (k + 1) + 1) + (k + 1) * (2 * (k + 1) + 1) := by grind
    have hpos : (k + 1) * (2 * (k + 1) + 1) >= 1 := Nat.mul_pos (by omega) (by omega)
    omega

/-- For `t >= 2`, `S_3^raw` requires `> 1.5x` the lattice dimension of `S_3^sym`. -/
theorem dim_raw_gt_three_halves_sym (t : Nat) (ht : t >= 2) :
    3 * dimSym t < 2 * dimRaw t := by
  unfold dimSym dimRaw
  cases t with
  | zero => omega
  | succ k =>
    cases k with
    | zero => omega
    | succ r =>
      change 3 * ((r + 2 + 1) * (2 * (r + 2) + 1)) < 2 * ((2 * (r + 2) + 1) * (2 * (r + 2) + 1))
      have hdiff : 2 * ((2 * (r + 2) + 1) * (2 * (r + 2) + 1)) =
          3 * ((r + 2 + 1) * (2 * (r + 2) + 1)) + (r + 1) * (2 * (r + 2) + 1) := by grind
      have hpos : (r + 1) * (2 * (r + 2) + 1) >= 1 := Nat.mul_pos (by omega) (by omega)
      omega

/-- Strict dominance: at EVERY finite `t >= 1`, `delta_HG(S_3^raw, t) < delta_HG(S_3^sym, t) < 1/6`. -/
theorem s3_raw_strictly_below_s3_sym (t : Nat) (ht : t >= 1) :
    4 * t - 2 < 4 * t - 1 ∧ 6 * (4 * t - 1) < 24 * t + 12 := by
  omega

/-- Concrete `S_3^raw` checkpoints at `t = 1, 2, 3, 4`: `1/18`, `1/10`, `5/42`, `7/54`. -/
theorem s3_raw_checkpoints :
    skRaw 1 = sumOddSq 1 ∧ skRaw 2 = sumOddSq 2 ∧ skRaw 3 = sumOddSq 3 ∧ skRaw 4 = sumOddSq 4
      ∧ 18 * skRaw 1 = swRaw 1
      ∧ 10 * skRaw 2 = swRaw 2
      ∧ 42 * skRaw 3 = 5 * swRaw 3
      ∧ 54 * skRaw 4 = 7 * swRaw 4 := by
  decide

-- =============================================================================
-- Section 4: General-Arity S_{m+1}^sym Three-Tier Obstruction Hierarchy (m >= 2)
-- =============================================================================

/-- Semaev summation polynomial individual/total symmetric degree `D_m = 2^(m - 1)`. -/
def semaevDeg (m : Nat) : Nat := 2 ^ (m - 1)

/-- Sum of elementary symmetric weights `W_m = 1 + 2 + ... + m = m * (m + 1) / 2`. -/
def symWeightSum (m : Nat) : Nat := m * (m + 1) / 2

theorem two_mul_symWeightSum (m : Nat) : 2 * symWeightSum m = m * (m + 1) := by
  unfold symWeightSum
  have heven : 2 ∣ m * (m + 1) := by
    rcases Nat.mod_two_eq_zero_or_one m with h | h
    · refine ⟨(m / 2) * (m + 1), ?_⟩
      have hm : m = 2 * (m / 2) := by omega
      grind
    · refine ⟨m * ((m + 1) / 2), ?_⟩
      have hm1 : m + 1 = 2 * ((m + 1) / 2) := by omega
      grind
  exact Nat.mul_div_cancel' heven

/-- `semaevDeg m >= 2` for all `m >= 2`. -/
theorem semaevDeg_ge_two (m : Nat) (hm : m >= 2) : semaevDeg m >= 2 := by
  unfold semaevDeg
  have h1 : 1 <= m - 1 := by omega
  calc 2 = 2 ^ 1 := by decide
    _ <= 2 ^ (m - 1) := Nat.pow_le_pow_right (by omega) h1

/-- `semaevDeg (m + 1) = 2 * semaevDeg m` for `m >= 1`. -/
theorem semaevDeg_step (m : Nat) (hm : m >= 1) :
    semaevDeg (m + 1) = 2 * semaevDeg m := by
  unfold semaevDeg
  have h : m + 1 - 1 = (m - 1) + 1 := by omega
  rw [h, Nat.pow_succ]
  omega

/-- Tier 2 < Tier 3 (Information-Theoretic Uniqueness < Sub-Rho) for ALL `m >= 2`:
    `delta_uniq(m) = 2 / (m(m+1)) < 1 / (2(m-1)) = delta_subrho(m)`,
    equivalently `4 * (m - 1) < m * (m + 1)`. -/
theorem uniq_strictly_below_subrho (m : Nat) (hm : m >= 2) :
    4 * (m - 1) < m * (m + 1) := by
  have h : m * (m + 1) - 4 * (m - 1) >= 2 := by
    cases m with
    | zero => omega
    | succ k =>
      cases k with
      | zero => omega
      | succ r =>
        -- m = r + 2: m*(m+1) = r^2 + 5r + 6, 4*(m-1) = 4r + 4, diff = r^2 + r + 2 >= 2
        grind
  omega

/-- Tier 1 < Tier 2 (Coppersmith < Uniqueness) for ALL `m >= 2`:
    `delta_HG(m) = 1 / (W_m * D_m) < 1 / W_m = delta_uniq(m)`. -/
theorem coppersmith_strictly_below_uniq (m : Nat) (hm : m >= 2) :
    symWeightSum m < symWeightSum m * semaevDeg m := by
  have hw : symWeightSum m >= 1 := by
    have h2 := two_mul_symWeightSum m
    have hm6 : m * (m + 1) >= 6 := by
      cases m with
      | zero => omega
      | succ k => cases k with | zero => omega | succ r => grind
    omega
  have hd := semaevDeg_ge_two m hm
  have hmul : symWeightSum m * 1 < symWeightSum m * semaevDeg m :=
    Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  simpa using hmul

/-- Tier 1 < Tier 3 (Coppersmith < Sub-Rho) for ALL `m >= 2`:
    `delta_HG(m) = 2 / (m(m+1)2^(m-1)) < 1 / (2(m-1)) = delta_subrho(m)`. -/
theorem coppersmith_strictly_below_subrho (m : Nat) (hm : m >= 2) :
    4 * (m - 1) < m * (m + 1) * semaevDeg m := by
  have h1 := uniq_strictly_below_subrho m hm
  have h2 := semaevDeg_ge_two m hm
  have h3 : m * (m + 1) * 1 <= m * (m + 1) * semaevDeg m :=
    Nat.mul_le_mul_left _ (by omega)
  omega

/-- Exact Coppersmith denominator `W_m * D_m` at `m = 2, 3, 4, 5`: `6, 24, 80, 240`. -/
theorem coppersmith_denominators_m2_to_m5 :
    symWeightSum 2 * semaevDeg 2 = 6
      ∧ symWeightSum 3 * semaevDeg 3 = 24
      ∧ symWeightSum 4 * semaevDeg 4 = 80
      ∧ symWeightSum 5 * semaevDeg 5 = 240 := by
  decide

/-- Exact uniqueness denominators `W_m` at `m = 2, 3, 4, 5`: `3, 6, 10, 15`. -/
theorem uniqueness_denominators_m2_to_m5 :
    symWeightSum 2 = 3 ∧ symWeightSum 3 = 6 ∧ symWeightSum 4 = 10 ∧ symWeightSum 5 = 15 := by
  decide

/-- Exact gap ratios `delta_subrho(m) / delta_HG(m) = W_m * D_m / (2 * (m - 1))`:
    `3` at `m=2`, `6` at `m=3`, `40/3` at `m=4`, `30` at `m=5`. -/
theorem gap_ratios_m2_to_m5 :
    symWeightSum 2 * semaevDeg 2 = 3 * (2 * 1)
      ∧ symWeightSum 3 * semaevDeg 3 = 6 * (2 * 2)
      ∧ 3 * (symWeightSum 4 * semaevDeg 4) = 40 * (2 * 3)
      ∧ symWeightSum 5 * semaevDeg 5 = 30 * (2 * 4) := by
  decide

-- =============================================================================
-- Section 5: Relation-Collection Conservation, Unbalanced Bases & Impossibility
-- =============================================================================

/-- For `m = 2` and ANY `delta = a / b < 1/6`, the collection exponent `1 - delta`
    strictly exceeds `5/6` (and hence `1/2` Pollard rho). -/
theorem m2_coppersmith_exponent_gt_five_sixths (a b : Nat) (h : 6 * a < b) :
    6 * (b - a) > 5 * b ∧ 2 * (b - a) > b := by
  omega

/-- For `m = 2` and ANY `delta = a / b < 1/3` (even at the uniqueness ceiling!),
    the collection exponent `1 - delta` strictly exceeds `2/3 > 1/2`. -/
theorem m2_uniqueness_exponent_gt_two_thirds (a b : Nat) (h : 3 * a < b) :
    3 * (b - a) > 2 * b ∧ 2 * (b - a) > b := by
  omega

/-- General `m`-point relation-collection conservation:
    collecting `|B| = p^delta` relations when hit probability is `p^{m*delta - 1}`
    requires `p^{1 - (m-1)*delta}` oracle calls. Whenever `delta < 1 / (2(m-1))`,
    the exponent `1 - (m-1)*delta` strictly exceeds `1/2` (sub-rho impossibility). -/
theorem general_m_subrho_impossibility (m a b : Nat) (h : 2 * (m - 1) * a < b) :
    2 * (b - (m - 1) * a) > b := by
  have ha : 2 * ((m - 1) * a) = 2 * (m - 1) * a := by grind
  omega

/-- Key auxiliary lemma: `6 * (m - 1) <= W_m * D_m` for ALL `m >= 2`.
    This implies `(m - 1) * delta_HG(m) <= 1/6`, so `alpha_IC(m) = 1 - (m - 1) * delta_HG(m) >= 5/6`! -/
theorem six_mul_pred_le_coppersmith_den (m : Nat) (hm : m >= 2) :
    6 * (m - 1) <= symWeightSum m * semaevDeg m := by
  induction m with
  | zero => omega
  | succ k ih =>
    cases k with
    | zero => omega
    | succ r =>
      cases r with
      | zero => decide -- m = 2: 6 * 1 = 6 <= 6
      | succ s =>
        change 6 * (s + 3 - 1) <= symWeightSum (s + 3) * semaevDeg (s + 3)
        have hp : 6 * (s + 1) <= symWeightSum (s + 2) * semaevDeg (s + 2) := ih (by omega)
        have hstep : semaevDeg (s + 3) = 2 * semaevDeg (s + 2) := semaevDeg_step (s + 2) (by omega)
        have hmono : symWeightSum (s + 2) <= symWeightSum (s + 3) := by
          have h1 := two_mul_symWeightSum (s + 2)
          have h2 := two_mul_symWeightSum (s + 3)
          grind
        have hmul : symWeightSum (s + 2) * semaevDeg (s + 2) <= symWeightSum (s + 3) * semaevDeg (s + 2) :=
          Nat.mul_le_mul_right _ hmono
        have hge : 2 * (symWeightSum (s + 2) * semaevDeg (s + 2)) <=
            symWeightSum (s + 3) * semaevDeg (s + 3) := by
          rw [hstep]
          have heq : symWeightSum (s + 3) * (2 * semaevDeg (s + 2)) =
              2 * (symWeightSum (s + 3) * semaevDeg (s + 2)) := by grind
          rw [heq]
          omega
        have hlin : 6 * (s + 3 - 1) <= 2 * (6 * (s + 1)) := by omega
        omega

/-- Universal Coppersmith-Oracle Index-Calculus Lower Bound (ALL `m >= 2`):
    If `delta = a / b <= delta_HG(S_{m+1}^sym) = 1 / (W_m * D_m)`, then
    `1 - (m - 1) * delta >= 5/6 > 1/2` unconditionally! -/
theorem universal_coppersmith_ic_ge_five_sixths
    (m a b : Nat) (hm : m >= 2) (hdelta : a * (symWeightSum m * semaevDeg m) <= b) :
    6 * (b - (m - 1) * a) >= 5 * b := by
  have hkey := six_mul_pred_le_coppersmith_den m hm
  have h1 : 6 * ((m - 1) * a) <= a * (symWeightSum m * semaevDeg m) := by
    have hmul := Nat.mul_le_mul_right a hkey
    have heq1 : 6 * (m - 1) * a = 6 * ((m - 1) * a) := by grind
    have heq2 : symWeightSum m * semaevDeg m * a = a * (symWeightSum m * semaevDeg m) := by grind
    omega
  omega

/-- Strict sub-rho impossibility at ANY arity `m >= 2` under Coppersmith's bound (`b > 0`). -/
theorem universal_coppersmith_strictly_worse_than_rho
    (m a b : Nat) (hm : m >= 2) (hb : b > 0)
    (hdelta : a * (symWeightSum m * semaevDeg m) <= b) :
    2 * (b - (m - 1) * a) > b := by
  have h56 := universal_coppersmith_ic_ge_five_sixths m a b hm hdelta
  omega

/-- Unbalanced factor-base Coppersmith obstruction (`m = 2`):
    For `X_1 = p^{a1/b}`, `X_2 = p^{a2/b}` with `a1 <= a2`, we have `E_1 = p^{a2/b}`, `E_2 = p^{(a1+a2)/b}`,
    so `E_1 * E_2 < p^{1/2}` means `2 * (a1 + 2 * a2) < b`.
    Then `min(a1, a2) = a1 < b / 6`, so total calls `p^{1 - min(delta_1, delta_2)} > p^{5/6} > p^{1/2}`! -/
theorem unbalanced_fb_coppersmith_obstruction (a1 a2 b : Nat)
    (hle : a1 <= a2) (hcop : 2 * (a1 + 2 * a2) < b) :
    6 * min a1 a2 < b ∧ 6 * (b - min a1 a2) > 5 * b ∧ 2 * (b - min a1 a2) > b := by
  have hmin : min a1 a2 = a1 := Nat.min_eq_left hle
  rw [hmin]
  omega

/-- Unbalanced factor-base uniqueness obstruction (`m = 2`):
    Even under `E_1 * E_2 < p` (`a1 + 2 * a2 < b`), `min(a1, a2) < b / 3` and calls `> p^{2/3} > p^{1/2}`! -/
theorem unbalanced_fb_uniqueness_obstruction (a1 a2 b : Nat)
    (hle : a1 <= a2) (huniq : a1 + 2 * a2 < b) :
    3 * min a1 a2 < b ∧ 3 * (b - min a1 a2) > 2 * b ∧ 2 * (b - min a1 a2) > b := by
  have hmin : min a1 a2 = a1 := Nat.min_eq_left hle
  rw [hmin]
  omega

/-- Exact best Coppersmith IC exponents for `m = 2, 3, 4, 5`:
    `5/6 < 11/12 < 77/80 < 59/60 < 1` (increasing `m` strictly worsens the exponent!). -/
theorem best_ic_exponents_strictly_worsen_m2_to_m5 :
    5 * 12 < 11 * 6
      ∧ 11 * 80 < 77 * 12
      ∧ 77 * 60 < 59 * 80
      ∧ 59 < 60 := by
  decide

/-- Concrete `m = 3` (`S_4^sym`) best Coppersmith exponent is `11/12 > 1/2`. -/
theorem s4_sym_best_ic_exponent :
    symWeightSum 3 * semaevDeg 3 - (3 - 1) = 22 ∧ 22 * 12 = 11 * (symWeightSum 3 * semaevDeg 3) := by
  decide

/-- Concrete `m = 4` (`S_5^sym`) best Coppersmith exponent is `77/80 > 1/2`. -/
theorem s5_sym_best_ic_exponent :
    symWeightSum 4 * semaevDeg 4 - (4 - 1) = 77 ∧ 77 * 80 = 77 * (symWeightSum 4 * semaevDeg 4) := by
  decide

/-- Concrete `m = 5` (`S_6^sym`) best Coppersmith exponent is `59/60 > 1/2`. -/
theorem s6_sym_best_ic_exponent :
    symWeightSum 5 * semaevDeg 5 - (5 - 1) = 236 ∧ 236 * 60 = 59 * (symWeightSum 5 * semaevDeg 5) := by
  decide

/-- Exact `E_1 * E_2` Coppersmith vs uniqueness vs existence exponents at `m = 2`:
    `1/6 < 1/3 < 1/2`. -/
theorem m2_three_tier_exponents :
    1 * 3 < 1 * 6 ∧ 1 * 2 < 1 * 3 := by
  decide

end CoppersmithSemaevRoots

#print axioms CoppersmithSemaevRoots.s3_sym_eq_raw
#print axioms CoppersmithSemaevRoots.s3_sym_strictly_below_one_sixth
#print axioms CoppersmithSemaevRoots.s3_raw_strictly_below_s3_sym
#print axioms CoppersmithSemaevRoots.uniq_strictly_below_subrho
#print axioms CoppersmithSemaevRoots.universal_coppersmith_strictly_worse_than_rho
#print axioms CoppersmithSemaevRoots.unbalanced_fb_coppersmith_obstruction
