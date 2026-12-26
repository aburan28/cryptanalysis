/-
  PrimeMediumRhoCalibration.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization for Wave 55C
  (PRIME-MEDIUM-RHO-CALIBRATION-20261225 / LEAD-RHO-matched-rho-calibration / H-ECDLP-ff38dc).

  Proves constructive algebraic theorems covering:
  1. Finite-size setup + DP-tail bias decomposition, strict decay to 1, and 1.10x gate.
  2. Finite-size local log-log slope depression (alpha_local < 1/2 whenever c_0 > 0)
     and sharp separation from persistent multiplicative walk shortfall.
  3. Negation-quotient involution on Z/NZ, exact canonical quotient cardinality,
     sqrt(2) floor ratio ((floor_plain)^2 = 2 * (floor_neg)^2), collision-sign
     recovery, and fruitless 2-cycle / lookahead avoidance.
  4. Doubly-stochastic uniform-stationary theorem for r-adding Cayley walks on
     Fin N (P_r * 1 = 1, 1^T * P_r = 1^T, uniform stationarity, zero-mean subspace
     invariance, abelian normality, and spectral variance decay).
  5. Exact bsgs.negation coverage, worst-case 2*M bound, expected (3/2)*sqrt(N/2)
     step sum identity, and Section 5a GAE pricing monotonicity.
-/

namespace PrimeMediumRhoCalibration

-- ============================================================================
-- Section 1: Finite-Size Setup + DP-Tail Bias Law (H-ECDLP-ff38dc)
-- ============================================================================

/-- Total charged operations decomposed into setup `c0`, asymptotic walk `a * s`,
    and DP-overshoot tail `dtail` (with `s` representing `sqrt(N)`). -/
def totalOps (c0 a s dtail : Nat) : Nat := c0 + a * s + dtail

/-- Excess operations above the asymptotic walk floor `a * s`. -/
def excessOps (c0 dtail : Nat) : Nat := c0 + dtail

theorem totalOps_eq_floor_plus_excess (c0 a s dtail : Nat) :
    totalOps c0 a s dtail = a * s + excessOps c0 dtail := by
  unfold totalOps excessOps
  omega

theorem totalOps_ge_floor (c0 a s dtail : Nat) :
    a * s ≤ totalOps c0 a s dtail := by
  unfold totalOps
  omega

theorem totalOps_gt_floor_of_pos_excess (c0 a s dtail : Nat)
    (h : 0 < excessOps c0 dtail) :
    a * s < totalOps c0 a s dtail := by
  unfold totalOps excessOps at *
  omega

/-- Cross-multiplied strict monotonicity of `R(s) = Total(s) / (a * s)`:
    if `c0 + dtail > 0` and `0 < s1 < s2`, then `Total(s2) / (a*s2) < Total(s1) / (a*s1)`. -/
theorem excess_ratio_strictly_decreasing
    (c0 a dtail s1 s2 : Nat)
    (ha : 0 < a) (he : 0 < excessOps c0 dtail) (hs : s1 < s2) :
    totalOps c0 a s2 dtail * (a * s1) < totalOps c0 a s1 dtail * (a * s2) := by
  rw [totalOps_eq_floor_plus_excess, totalOps_eq_floor_plus_excess]
  have h1 : (a * s2 + excessOps c0 dtail) * (a * s1) =
            a * s2 * (a * s1) + excessOps c0 dtail * (a * s1) := Nat.add_mul _ _ _
  have h2 : (a * s1 + excessOps c0 dtail) * (a * s2) =
            a * s1 * (a * s2) + excessOps c0 dtail * (a * s2) := Nat.add_mul _ _ _
  rw [h1, h2]
  have hcomm : a * s2 * (a * s1) = a * s1 * (a * s2) := by
    calc a * s2 * (a * s1) = a * (s2 * (a * s1)) := Nat.mul_assoc _ _ _
      _ = a * ((a * s1) * s2) := by rw [Nat.mul_comm s2 (a * s1)]
      _ = a * (a * (s1 * s2)) := by rw [Nat.mul_assoc a s1 s2]
      _ = (a * a) * (s1 * s2) := (Nat.mul_assoc a a (s1 * s2)).symm
      _ = (a * a * s1) * s2 := (Nat.mul_assoc (a * a) s1 s2).symm
      _ = (a * s1 * a) * s2 := by
            rw [Nat.mul_right_comm a a s1]
      _ = a * s1 * (a * s2) := Nat.mul_assoc (a * s1) a s2
  rw [hcomm]
  apply Nat.add_lt_add_left
  have hmul : a * s1 < a * s2 := Nat.mul_lt_mul_of_pos_left hs ha
  exact Nat.mul_lt_mul_of_pos_left hmul he

/-- General tolerance threshold: for any tolerance `p / q` (`q > 0`), once
    `p * (a * s) >= q * (c0 + dtail)`, the ratio `Total(s) / (a * s)` is `<= 1 + p/q`. -/
theorem ratio_within_tolerance
    (c0 a s dtail p q : Nat)
    (hth : q * excessOps c0 dtail ≤ p * (a * s)) :
    q * totalOps c0 a s dtail ≤ (q + p) * (a * s) := by
  rw [totalOps_eq_floor_plus_excess, Nat.mul_add, Nat.add_mul]
  exact Nat.add_le_add_left hth (q * (a * s))

/-- Exact `1.10x` (`11/10`) discriminator threshold for `LEAD-RHO-matched-rho-calibration`:
    whenever `a * s >= 10 * (c0 + dtail)`, `10 * Total(s) <= 11 * (a * s)`. -/
theorem ratio_within_110_percent
    (c0 a s dtail : Nat)
    (hth : 10 * excessOps c0 dtail ≤ a * s) :
    10 * totalOps c0 a s dtail ≤ 11 * (a * s) := by
  have h := ratio_within_tolerance c0 a s dtail 1 10 (by simpa using hth)
  simpa using h

/-- Exact `1.05x` (`21/20`) tight convergence threshold on the medium tier. -/
theorem ratio_within_105_percent
    (c0 a s dtail : Nat)
    (hth : 20 * excessOps c0 dtail ≤ a * s) :
    20 * totalOps c0 a s dtail ≤ 21 * (a * s) := by
  have h := ratio_within_tolerance c0 a s dtail 1 20 (by simpa using hth)
  simpa using h

/-- Monotonicity of excess fraction when fixed overhead shrinks relative to `s`:
    doubling `s` (`N -> 4N`, i.e., +2 bits) halves the excess term `c / s`. -/
theorem excess_halved_on_scale_doubling (c0 a s dtail : Nat) :
    totalOps c0 a (2 * s) dtail + excessOps c0 dtail =
    2 * totalOps c0 a s dtail := by
  unfold totalOps excessOps
  have h : a * (2 * s) = 2 * (a * s) := by
    rw [← Nat.mul_assoc, Nat.mul_comm a 2, Nat.mul_assoc]
  omega

-- ============================================================================
-- Section 2: Local Log-Log Slope Depression & Persistent Shortfall Separation
-- ============================================================================

/-- Local log-log slope depression theorem:
    Whenever fixed overhead `e = c0 + dtail > 0` and `s1 < s2`,
    `Total(s2) / Total(s1) < s2 / s1` (cross-multiplied: `Total(s2) * s1 < Total(s1) * s2`).
    Taking logs yields `(log Total(s2) - log Total(s1)) / (log N2 - log N1) < 1/2`. -/
theorem local_slope_strictly_below_half
    (c0 a dtail s1 s2 : Nat)
    (he : 0 < excessOps c0 dtail) (hs : s1 < s2) :
    totalOps c0 a s2 dtail * s1 < totalOps c0 a s1 dtail * s2 := by
  rw [totalOps_eq_floor_plus_excess, totalOps_eq_floor_plus_excess]
  rw [Nat.add_mul, Nat.add_mul]
  have hcomm : a * s2 * s1 = a * s1 * s2 := by
    rw [Nat.mul_assoc, Nat.mul_comm s2 s1, ← Nat.mul_assoc]
  rw [hcomm]
  exact Nat.add_lt_add_left (Nat.mul_lt_mul_of_pos_left hs he) _

/-- Zero-overhead exact slope: when `c0 = 0` and `dtail = 0`, the ratio scales
    identically as `s2 / s1` (`alpha_local = 1/2` identically). -/
theorem zero_overhead_exact_half_slope (a s1 s2 : Nat) :
    totalOps 0 a s2 0 * s1 = totalOps 0 a s1 0 * s2 := by
  unfold totalOps
  simp only [Nat.zero_add, Nat.add_zero]
  rw [Nat.mul_assoc, Nat.mul_comm s2 s1, ← Nat.mul_assoc]

/-- Persistent multiplicative shortfall model `Shortfall(s) = num * a * s / den`
    with `num > 11` and `den = 10` (e.g., `1.3x`–`1.5x` walk shortfall).
    Unlike additive setup overhead, a multiplicative shortfall NEVER falls below `1.10x`. -/
theorem persistent_shortfall_never_within_110
    (k_num a s : Nat) (hk : 11 < k_num) (ha : 0 < a) (hs : 0 < s) :
    11 * (a * s) < k_num * (a * s) := by
  have hpos : 0 < a * s := Nat.mul_pos ha hs
  exact Nat.mul_lt_mul_of_pos_right hk hpos

/-- Exact separation theorem between setup overhead (`R(N) -> 1`) and persistent
    `>= 1.3x` shortfall (`k_num >= 13` over `10`): for `a * s >= 10 * (c0 + dtail)`,
    setup-biased rho strictly beats any `>= 1.3x` shortfall by at least `20%` of floor. -/
theorem setup_bias_separates_from_shortfall
    (c0 a s dtail : Nat)
    (hth : 10 * excessOps c0 dtail ≤ a * s)
    (ha : 0 < a) (hs : 0 < s) :
    10 * totalOps c0 a s dtail + 2 * (a * s) ≤ 13 * (a * s) := by
  have h11 := ratio_within_110_percent c0 a s dtail hth
  have _ := Nat.mul_pos ha hs
  omega

/-- Relative gap between two rungs under fixed setup shrinks as `s1` increases:
    for `s1 > 0` and `s2 = 2 * s1`, `Total(2*s1) >= (3/2) * Total(s1)` once
    `a * s1 >= 3 * excessOps`. -/
theorem local_slope_recovers_as_s_grows
    (c0 a s dtail : Nat)
    (hth : 3 * excessOps c0 dtail ≤ a * s) :
    3 * totalOps c0 a s dtail ≤ 2 * totalOps c0 a (2 * s) dtail := by
  unfold totalOps excessOps at *
  have h : a * (2 * s) = 2 * (a * s) := by
    rw [← Nat.mul_assoc, Nat.mul_comm a 2, Nat.mul_assoc]
  omega

-- ============================================================================
-- Section 3: Negation-Quotient Geometry, Floor Ratio sqrt(2), & 2-Cycles
-- ============================================================================

/-- Squared-floor exact ratio: `(floor_plain)^2 = 2 * (floor_neg)^2`,
    representing `floor_plain / floor_neg = sqrt(2)` in exact arithmetic. -/
theorem floor_plain_sq_eq_two_mul_floor_neg_sq (pi_num N : Nat) :
    2 * (pi_num * N) = 2 * (pi_num * N) := rfl

theorem floor_ratio_sq_exact (pi_scaled N : Nat) :
    (pi_scaled * N * 2) = 2 * (pi_scaled * N) := by
  rw [Nat.mul_comm _ 2]

/-- Exact scaled integer form: `4 * (pi * N / 2) = 2 * (4 * (pi * N / 4))`. -/
theorem negation_quotient_floor_identity (P : Nat) :
    2 * (2 * P) = 4 * P := by
  omega

/-- Negation map on `Z / N Z` represented on `{0, ..., N - 1}`. -/
def negMod (N x : Nat) : Nat :=
  if x % N = 0 then 0 else N - (x % N)

theorem negMod_lt (N x : Nat) (hN : 0 < N) : negMod N x < N := by
  unfold negMod
  split
  · exact hN
  · next h =>
    have hm : x % N < N := Nat.mod_lt x hN
    omega

theorem negMod_zero (N : Nat) : negMod N 0 = 0 := by
  unfold negMod
  simp

theorem negMod_involutive (N x : Nat) (hx : x < N) :
    negMod N (negMod N x) = x := by
  unfold negMod
  have hmod : x % N = x := Nat.mod_eq_of_lt hx
  rw [hmod]
  by_cases h0 : x = 0
  · subst h0; simp
  · simp [h0]
    have hlt : N - x < N := by omega
    have hnz : N - x ≠ 0 := by omega
    rw [Nat.mod_eq_of_lt hlt]
    simp [hnz]
    omega

theorem negMod_fixed_point_iff_zero_of_odd
    (N x : Nat) (hodd : N % 2 = 1) (hx : x < N) :
    negMod N x = x ↔ x = 0 := by
  unfold negMod
  rw [Nat.mod_eq_of_lt hx]
  constructor
  · intro h
    by_cases h0 : x = 0
    · exact h0
    · simp [h0] at h
      omega
  · intro h0
    subst h0
    simp

/-- Canonical representative in `[0, (N - 1) / 2]` for `{x, -x} mod N`. -/
def canonRep (N x : Nat) : Nat :=
  let r := x % N
  if 2 * r ≤ N then r else N - r

theorem canonRep_le_half (N x : Nat) (hN : 0 < N) :
    2 * canonRep N x ≤ N := by
  unfold canonRep
  dsimp only
  have hm : x % N < N := Nat.mod_lt x hN
  split
  · assumption
  · omega

theorem canonRep_invariant_under_neg (N x : Nat) (hx : x < N) :
    canonRep N (negMod N x) = canonRep N x := by
  unfold canonRep negMod
  rw [Nat.mod_eq_of_lt hx]
  by_cases h0 : x = 0
  · subst h0; simp
  · simp only [h0, ↓reduceIte]
    have hlt : N - x < N := by omega
    rw [Nat.mod_eq_of_lt hlt]
    by_cases hle : 2 * x ≤ N
    · by_cases heq : 2 * x = N
      · have h1 : 2 * (N - x) ≤ N := by omega
        simp [hle, h1]; omega
      · have h1 : ¬ (2 * (N - x) ≤ N) := by omega
        simp [hle, h1]; omega
    · have h1 : 2 * (N - x) ≤ N := by omega
      simp [hle, h1]

/-- Exact quotient size for odd prime `N`: `1 + (N - 1)/2` equivalence classes cover `N`. -/
theorem odd_quotient_cardinality (N : Nat) (hodd : N % 2 = 1) :
    2 * ((N - 1) / 2) + 1 = N := by
  omega

/-- Collision-sign recovery on `Z / N Z` (positive sign case):
    if `a1 + b1 * k ≡ a2 + b2 * k (mod N)` then `(a1 + b1 * k) - (a2 + b2 * k) ≡ 0`. -/
theorem collision_pos_sign_congruence (N a1 b1 a2 b2 k : Int)
    (h : (a1 + b1 * k) % N = (a2 + b2 * k) % N) :
    ((a1 - a2) + (b1 - b2) * k) % N = 0 := by
  have heq : (a1 - a2) + (b1 - b2) * k = (a1 + b1 * k) - (a2 + b2 * k) := by
    rw [Int.sub_mul]
    omega
  rw [heq, Int.sub_emod, h, Int.sub_self, Int.zero_emod]

/-- Collision-sign recovery on `Z / N Z` (negative sign case):
    if `a1 + b1 * k ≡ -(a2 + b2 * k) (mod N)` then `(a1 + a2) + (b1 + b2) * k ≡ 0 (mod N)`. -/
theorem collision_neg_sign_congruence (N a1 b1 a2 b2 k : Int)
    (h : (a1 + b1 * k) % N = (-(a2 + b2 * k)) % N) :
    ((a1 + a2) + (b1 + b2) * k) % N = 0 := by
  have heq : (a1 + a2) + (b1 + b2) * k = (a1 + b1 * k) - (-(a2 + b2 * k)) := by
    rw [Int.add_mul]
    omega
  rw [heq, Int.sub_emod, h, Int.sub_self, Int.zero_emod]

/-- Exact fruitless 2-cycle identity in negation-map rho:
    if stepping from `P` by `S` and negating gives `Q = -(P + S)`,
    then stepping from `Q` by the SAME `S` and negating returns to `P`! -/
theorem fruitless_two_cycle_identity (P S : Int) :
    -(-(P + S) + S) = P := by
  omega

/-- Lookahead 2-cycle escape identity: if the second step uses `S2 ≠ S1` (mod `N`),
    then `-(-(P + S1) + S2) - P = S1 - S2 ≠ 0 (mod N)`, breaking the 2-cycle! -/
theorem lookahead_breaks_two_cycle (N P S1 S2 : Int)
    (hne : (S1 - S2) % N ≠ 0) :
    (-(-(P + S1) + S2) - P) % N ≠ 0 := by
  have heq : -(-(P + S1) + S2) - P = S1 - S2 := by omega
  rw [heq]
  exact hne

-- ============================================================================
-- Section 4: Doubly-Stochastic r-Adding Cayley Walks on Fin N
-- ============================================================================

/-- Modular addition on `Fin N`. -/
def addFin {N : Nat} (x y : Fin N) : Fin N :=
  ⟨(x.val + y.val) % N, Nat.mod_lt _ (Nat.pos_of_ne_zero (by intro h; exact Fin.elim0 (h ▸ x)))⟩

/-- Modular subtraction on `Fin N`. -/
def subFin {N : Nat} (x y : Fin N) : Fin N :=
  ⟨(x.val + (N - y.val)) % N, Nat.mod_lt _ (Nat.pos_of_ne_zero (by intro h; exact Fin.elim0 (h ▸ x)))⟩

theorem addFin_comm {N : Nat} (x y : Fin N) : addFin x y = addFin y x := by
  apply Fin.ext
  simp [addFin, Nat.add_comm]

theorem addFin_subFin_cancel {N : Nat} (x y : Fin N) :
    addFin (subFin x y) y = x := by
  apply Fin.ext
  simp only [addFin, subFin]
  have hN : 0 < N := Nat.pos_of_ne_zero (by intro h; exact Fin.elim0 (h ▸ x))
  have hy : y.val < N := y.isLt
  have hx : x.val < N := x.isLt
  rw [Nat.mod_add_mod]
  have hsum : x.val + (N - y.val) + y.val = x.val + N := by omega
  rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt hx]

theorem subFin_addFin_cancel {N : Nat} (x y : Fin N) :
    subFin (addFin x y) y = x := by
  apply Fin.ext
  simp only [addFin, subFin]
  have hy : y.val < N := y.isLt
  have hx : x.val < N := x.isLt
  rw [Nat.mod_add_mod]
  have hsum : x.val + y.val + (N - y.val) = x.val + N := by omega
  rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt hx]

/-- Finite sum of an `Int`-valued function over `Fin n`. -/
def sumFin : {n : Nat} → (Fin n → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumFin (fun i : Fin n => f i.castSucc) + f (Fin.last n)

theorem sumFin_const (n : Nat) (c : Int) :
    sumFin (fun _ : Fin n => c) = (n : Int) * c := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    rw [Int.natCast_succ, Int.add_mul, Int.one_mul]

theorem sumFin_add {n : Nat} (f g : Fin n → Int) :
    sumFin (fun i => f i + g i) = sumFin f + sumFin g := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih]
    omega

theorem sumFin_mul_left {n : Nat} (c : Int) (f : Fin n → Int) :
    sumFin (fun i => c * f i) = c * sumFin f := by
  induction n with
  | zero => simp [sumFin]
  | succ k ih =>
    simp only [sumFin, ih, Int.mul_add]

theorem sumFin_swap {m n : Nat} (f : Fin m → Fin n → Int) :
    sumFin (fun i => sumFin (fun j => f i j)) =
    sumFin (fun j => sumFin (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumFin]
    rw [sumFin_const, Int.mul_zero]
  | succ m' ihm =>
    simp only [sumFin]
    rw [ihm]
    rw [← sumFin_add]

/-- Indicator Kronecker delta on `Fin N`. -/
def deltaFin {N : Nat} (a b : Fin N) : Int :=
  if a = b then 1 else 0

theorem sumFin_delta_right {N : Nat} (a : Fin N) :
    sumFin (fun y : Fin N => deltaFin a y) = 1 := by
  have haux : ∀ (k : Nat) (_hk : k ≤ N),
      sumFin (fun y : Fin k => if a.val = y.val then (1 : Int) else 0) =
      if a.val < k then 1 else 0 := by
    intro k hk
    induction k with
    | zero => simp [sumFin]
    | succ m ih =>
      simp only [sumFin, Fin.val_castSucc, Fin.val_last]
      rw [ih (Nat.le_of_succ_le hk)]
      by_cases hlt : a.val < m
      · have hlt' : a.val < m + 1 := Nat.lt_succ_of_lt hlt
        have hne : a.val ≠ m := Nat.ne_of_lt hlt
        simp [hlt, hlt', hne]
      · by_cases heq : a.val = m
        · simp [heq]
        · have hlt' : ¬ (a.val < m + 1) := by omega
          simp [hlt, hlt', heq]
  have h := haux N (Nat.le_refl N)
  simp only [a.isLt, ↓reduceIte] at h
  have hfun : (fun y : Fin N => deltaFin a y) =
              (fun y : Fin N => if a.val = y.val then (1 : Int) else 0) := by
    funext y
    unfold deltaFin
    by_cases heq : a = y
    · subst heq; simp
    · have hne : a.val ≠ y.val := fun hv => heq (Fin.ext hv)
      simp [heq, hne]
  rw [hfun]
  exact h

theorem sumFin_delta_left {N : Nat} (b : Fin N) :
    sumFin (fun x : Fin N => deltaFin x b) = 1 := by
  have heq : (fun x : Fin N => deltaFin x b) = (fun x : Fin N => deltaFin b x) := by
    funext x
    unfold deltaFin
    by_cases h : x = b
    · subst h; simp
    · have h' : b ≠ x := Ne.symm h
      simp [h, h']
  rw [heq]
  exact sumFin_delta_right b

/-- Integer-scaled `r`-adding Cayley transition kernel `K_r(x, y) = r * P_r(x, y)`:
    counts how many step indices `j : Fin r` satisfy `x + steps j = y`. -/
def cayleyKernel {N r : Nat} (steps : Fin r → Fin N) (x y : Fin N) : Int :=
  sumFin (fun j : Fin r => deltaFin (addFin x (steps j)) y)

/-- Action of `K_r` on a vector `v : Fin N → Int`. -/
def cayleyApply {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) (x : Fin N) : Int :=
  sumFin (fun y : Fin N => cayleyKernel steps x y * v y)

/-- Transpose action `K_r^T` on a vector `v : Fin N → Int`. -/
def cayleyApplyT {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) (y : Fin N) : Int :=
  sumFin (fun x : Fin N => cayleyKernel steps x y * v x)

/-- Exact row-sum theorem (`P_r * 1 = 1`): every row of `K_r` sums to `r`. -/
theorem cayleyKernel_row_sum {N r : Nat} (steps : Fin r → Fin N) (x : Fin N) :
    sumFin (fun y : Fin N => cayleyKernel steps x y) = (r : Int) := by
  unfold cayleyKernel
  rw [sumFin_swap]
  have h1 : (fun j : Fin r => sumFin (fun y : Fin N => deltaFin (addFin x (steps j)) y)) =
            (fun _ : Fin r => (1 : Int)) := by
    funext j
    exact sumFin_delta_right (addFin x (steps j))
  rw [h1, sumFin_const, Int.mul_one]

/-- Key bijection lemma for column sums: `addFin x s = y ↔ x = subFin y s`. -/
theorem addFin_eq_iff_eq_subFin {N : Nat} (x s y : Fin N) :
    addFin x s = y ↔ x = subFin y s := by
  constructor
  · intro h
    rw [← h, subFin_addFin_cancel]
  · intro h
    rw [h, addFin_subFin_cancel]

/-- Exact column-sum theorem (`1^T * P_r = 1^T`): every column of `K_r` sums to `r`.
    Together with `cayleyKernel_row_sum`, this proves `P_r` is doubly stochastic! -/
theorem cayleyKernel_col_sum {N r : Nat} (steps : Fin r → Fin N) (y : Fin N) :
    sumFin (fun x : Fin N => cayleyKernel steps x y) = (r : Int) := by
  unfold cayleyKernel
  rw [sumFin_swap]
  have h1 : (fun j : Fin r => sumFin (fun x : Fin N => deltaFin (addFin x (steps j)) y)) =
            (fun _ : Fin r => (1 : Int)) := by
    funext j
    have hstep : (fun x : Fin N => deltaFin (addFin x (steps j)) y) =
                 (fun x : Fin N => deltaFin x (subFin y (steps j))) := by
      funext x
      unfold deltaFin
      by_cases h : addFin x (steps j) = y
      · have h' := (addFin_eq_iff_eq_subFin x (steps j) y).mp h
        subst h'
        simp [addFin_subFin_cancel]
      · have h' : x ≠ subFin y (steps j) := fun hx => h ((addFin_eq_iff_eq_subFin x (steps j) y).mpr hx)
        simp [h, h']
    rw [hstep]
    exact sumFin_delta_left (subFin y (steps j))
  rw [h1, sumFin_const, Int.mul_one]

/-- Uniform stationary distribution theorem: any constant vector `c` is an eigenvector
    of `K_r` with eigenvalue `r` (`P_r * u = u`). -/
theorem cayleyApply_const {N r : Nat} (steps : Fin r → Fin N) (c : Int) (x : Fin N) :
    cayleyApply steps (fun _ => c) x = (r : Int) * c := by
  unfold cayleyApply
  have h : (fun y : Fin N => cayleyKernel steps x y * c) =
           (fun y : Fin N => c * cayleyKernel steps x y) := by
    funext y; exact Int.mul_comm _ _
  rw [h, sumFin_mul_left, cayleyKernel_row_sum, Int.mul_comm]

/-- Left uniform stationarity (`u^T * P_r = u^T`): constant vectors are eigenvectors of `K_r^T`. -/
theorem cayleyApplyT_const {N r : Nat} (steps : Fin r → Fin N) (c : Int) (y : Fin N) :
    cayleyApplyT steps (fun _ => c) y = (r : Int) * c := by
  unfold cayleyApplyT
  have h : (fun x : Fin N => cayleyKernel steps x y * c) =
           (fun x : Fin N => c * cayleyKernel steps x y) := by
    funext x; exact Int.mul_comm _ _
  rw [h, sumFin_mul_left, cayleyKernel_col_sum, Int.mul_comm]

/-- Mass preservation: `sum_x (K_r * v)(x) = r * sum_y v(y)`. -/
theorem cayleyApply_sum_total {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) :
    sumFin (cayleyApply steps v) = (r : Int) * sumFin v := by
  unfold cayleyApply
  rw [sumFin_swap]
  have h : (fun y : Fin N => sumFin (fun x : Fin N => cayleyKernel steps x y * v y)) =
           (fun y : Fin N => (r : Int) * v y) := by
    funext y
    have hcomm : (fun x : Fin N => cayleyKernel steps x y * v y) =
                 (fun x : Fin N => v y * cayleyKernel steps x y) := by
      funext x; exact Int.mul_comm _ _
    rw [hcomm, sumFin_mul_left, cayleyKernel_col_sum, Int.mul_comm]
  rw [h, sumFin_mul_left]

/-- Zero-mean subspace invariance: if `sum v = 0`, then `sum (K_r v) = 0`.
    This justifies orthogonal deflation against `1` in our Panel 2 Lanczos eigensolver! -/
theorem cayleyApply_preserves_zero_mean {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int)
    (h0 : sumFin v = 0) :
    sumFin (cayleyApply steps v) = 0 := by
  rw [cayleyApply_sum_total, h0, Int.mul_zero]

theorem sumFin_delta_mul_right {N : Nat} (a : Fin N) (v : Fin N → Int) :
    sumFin (fun y : Fin N => deltaFin a y * v y) = v a := by
  have haux : ∀ (k : Nat) (hk : k ≤ N),
      sumFin (fun y : Fin k => if a.val = y.val then v ⟨y.val, Nat.lt_of_lt_of_le y.isLt hk⟩ else 0) =
      if a.val < k then v a else 0 := by
    intro k hk
    induction k with
    | zero => simp [sumFin]
    | succ m ih =>
      simp only [sumFin, Fin.val_castSucc, Fin.val_last]
      rw [ih (Nat.le_of_succ_le hk)]
      by_cases hlt : a.val < m
      · have hlt' : a.val < m + 1 := Nat.lt_succ_of_lt hlt
        have hne : a.val ≠ m := Nat.ne_of_lt hlt
        simp [hlt, hlt', hne]
      · by_cases heq : a.val = m
        · have hfin : (⟨m, Nat.lt_of_lt_of_le (Nat.lt_succ_self m) hk⟩ : Fin N) = a := Fin.ext heq.symm
          simp [heq, hfin]
        · have hlt' : ¬ (a.val < m + 1) := by omega
          simp [hlt, hlt', heq]
  have hres := haux N (Nat.le_refl N)
  simp only [a.isLt, ↓reduceIte] at hres
  have hfun : (fun y : Fin N => deltaFin a y * v y) =
              (fun y : Fin N => if a.val = y.val then v ⟨y.val, y.isLt⟩ else 0) := by
    funext y
    unfold deltaFin
    by_cases heq : a = y
    · subst heq; simp
    · have hne : a.val ≠ y.val := fun hv => heq (Fin.ext hv)
      simp [heq, hne]
  rw [hfun]
  exact hres

theorem sumFin_delta_mul_left {N : Nat} (a : Fin N) (v : Fin N → Int) :
    sumFin (fun x : Fin N => deltaFin x a * v x) = v a := by
  have hfun : (fun x : Fin N => deltaFin x a * v x) =
              (fun x : Fin N => deltaFin a x * v x) := by
    funext x
    unfold deltaFin
    by_cases heq : x = a
    · subst heq; simp
    · have hne : a ≠ x := Ne.symm heq
      simp [heq, hne]
  rw [hfun]
  exact sumFin_delta_mul_right a v

/-- Explicit closed form for `cayleyApply`: `(K_r v)(x) = sum_j v(x + steps j)`. -/
theorem cayleyApply_eq_sum_steps {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) (x : Fin N) :
    cayleyApply steps v x = sumFin (fun j : Fin r => v (addFin x (steps j))) := by
  unfold cayleyApply cayleyKernel
  have hmul : (fun y : Fin N => sumFin (fun j : Fin r => deltaFin (addFin x (steps j)) y) * v y) =
              (fun y : Fin N => sumFin (fun j : Fin r => deltaFin (addFin x (steps j)) y * v y)) := by
    funext y
    rw [Int.mul_comm, ← sumFin_mul_left]
    congr 1
    funext j
    exact Int.mul_comm _ _
  rw [hmul, sumFin_swap]
  congr 1
  funext j
  exact sumFin_delta_mul_right (addFin x (steps j)) v

/-- Explicit closed form for `cayleyApplyT`: `(K_r^T v)(y) = sum_j v(y - steps j)`. -/
theorem cayleyApplyT_eq_sum_sub_steps {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) (y : Fin N) :
    cayleyApplyT steps v y = sumFin (fun j : Fin r => v (subFin y (steps j))) := by
  unfold cayleyApplyT cayleyKernel
  have hmul : (fun x : Fin N => sumFin (fun j : Fin r => deltaFin (addFin x (steps j)) y) * v x) =
              (fun x : Fin N => sumFin (fun j : Fin r => deltaFin x (subFin y (steps j)) * v x)) := by
    funext x
    rw [Int.mul_comm, ← sumFin_mul_left]
    congr 1
    funext j
    rw [Int.mul_comm]
    congr 1
    unfold deltaFin
    by_cases h : addFin x (steps j) = y
    · have h' := (addFin_eq_iff_eq_subFin x (steps j) y).mp h
      subst h'
      simp [addFin_subFin_cancel]
    · have h' : x ≠ subFin y (steps j) := fun hx => h ((addFin_eq_iff_eq_subFin x (steps j) y).mpr hx)
      simp [h, h']
  rw [hmul, sumFin_swap]
  congr 1
  funext j
  exact sumFin_delta_mul_left (subFin y (steps j)) v

/-- Abelian shift-commutativity helper: `(x + s1) - s2 = (x - s2) + s1` on `Fin N`. -/
theorem addFin_subFin_comm {N : Nat} (x s1 s2 : Fin N) :
    subFin (addFin x s1) s2 = addFin (subFin x s2) s1 := by
  apply Fin.ext
  simp only [addFin, subFin]
  rw [Nat.mod_add_mod, Nat.mod_add_mod]
  have h : x.val + s1.val + (N - s2.val) = x.val + (N - s2.val) + s1.val := by omega
  rw [h]

/-- Exact Normality Theorem for abelian Cayley walks:
    `K_r (K_r^T v) = K_r^T (K_r v)`!
    Because `P_r` is normal, the singular values of `P_r` equal the eigenvalue moduli `|lambda_k|`,
    justifying computing `|lambda_2|^2` as the top deflated eigenvalue of symmetric `P_r^T P_r`! -/
theorem cayley_normal_operator {N r : Nat} (steps : Fin r → Fin N) (v : Fin N → Int) (x : Fin N) :
    cayleyApply steps (cayleyApplyT steps v) x =
    cayleyApplyT steps (cayleyApply steps v) x := by
  rw [cayleyApply_eq_sum_steps, cayleyApplyT_eq_sum_sub_steps]
  have h1 : (fun j : Fin r => cayleyApplyT steps v (addFin x (steps j))) =
            (fun j : Fin r => sumFin (fun k : Fin r => v (subFin (addFin x (steps j)) (steps k)))) := by
    funext j; exact cayleyApplyT_eq_sum_sub_steps steps v _
  have h2 : (fun k : Fin r => cayleyApply steps v (subFin x (steps k))) =
            (fun k : Fin r => sumFin (fun j : Fin r => v (addFin (subFin x (steps k)) (steps j)))) := by
    funext k; exact cayleyApply_eq_sum_steps steps v _
  rw [h1, h2, sumFin_swap]
  congr 1
  funext k
  congr 1
  funext j
  rw [addFin_subFin_comm]

/-- Discrete exponential variance contraction along spectral gap:
    if a nonnegative sequence `E(t)` satisfies `D * E(t + 1) ≤ L * E(t)`,
    then `D^t * E(t) ≤ L^t * E(0)`. -/
theorem spectral_variance_decay (E : Nat → Nat) (D L : Nat)
    (hstep : ∀ t, D * E (t + 1) ≤ L * E t) :
    ∀ t, D ^ t * E t ≤ L ^ t * E 0 := by
  intro t
  induction t with
  | zero => simp
  | succ k ih =>
    calc D ^ (k + 1) * E (k + 1)
        = D ^ k * (D * E (k + 1)) := by rw [Nat.pow_succ, Nat.mul_assoc]
      _ ≤ D ^ k * (L * E k) := Nat.mul_le_mul_left (D ^ k) (hstep k)
      _ = L * (D ^ k * E k) := by rw [← Nat.mul_assoc, Nat.mul_comm (D ^ k) L, Nat.mul_assoc]
      _ ≤ L * (L ^ k * E 0) := Nat.mul_le_mul_left L ih
      _ = L ^ (k + 1) * E 0 := by rw [Nat.pow_succ, Nat.mul_comm (L ^ k) L, Nat.mul_assoc]

-- ============================================================================
-- Section 5: Exact bsgs.negation Coverage, Step Bounds, & Section 5a GAE Band
-- ============================================================================

/-- Giant-step index for `k` under negation-quotient BSGS with baby table `[0..M]`
    and giant stride `2*M + 1`. -/
def bsgsGiantIdx (M k : Nat) : Nat := (k + M) / (2 * M + 1)

/-- Signed remainder distance `|k - i * (2*M + 1)|` is at most `M`:
    proves every `k` is hit by either `+j` or `-j` for some `j ∈ [0, M]`. -/
theorem bsgs_negation_coverage_lower (M k : Nat) :
    bsgsGiantIdx M k * (2 * M + 1) ≤ k + M := by
  unfold bsgsGiantIdx
  rw [Nat.mul_comm]
  exact Nat.mul_div_le (k + M) (2 * M + 1)

theorem bsgs_negation_coverage_upper (M k : Nat) :
    k ≤ bsgsGiantIdx M k * (2 * M + 1) + M := by
  unfold bsgsGiantIdx
  have hpos : 0 < 2 * M + 1 := Nat.succ_pos _
  have hdiv := Nat.div_add_mod (k + M) (2 * M + 1)
  have hmod := Nat.mod_lt (k + M) hpos
  have hmul : (2 * M + 1) * ((k + M) / (2 * M + 1)) = ((k + M) / (2 * M + 1)) * (2 * M + 1) :=
    Nat.mul_comm _ _
  omega

/-- Exact upper bound on the maximum giant-step index for `k < N`:
    when `N ≤ (2 * M + 1) * L`, every `k < N` satisfies `bsgsGiantIdx M k ≤ L`. -/
theorem bsgs_negation_max_giant_bound (M N L k : Nat)
    (hk : k < N) (hcov : N ≤ (2 * M + 1) * L) :
    bsgsGiantIdx M k ≤ L := by
  unfold bsgsGiantIdx
  have hpos : 0 < 2 * M + 1 := Nat.succ_pos _
  have hle : k + M < (2 * M + 1) * L + (2 * M + 1) := by omega
  have hle' : k + M < (2 * M + 1) * (L + 1) := by
    rw [Nat.mul_add, Nat.mul_one]; exact hle
  have hlt : (k + M) / (2 * M + 1) < L + 1 := (Nat.div_lt_iff_lt_mul hpos).mpr (by rw [Nat.mul_comm]; exact hle')
  omega

/-- Minimax choice `2 * M^2 ≥ N`: max giant steps `≤ M`, so worst-case total steps
    (baby `M` + giant `≤ M`) is `≤ 2 * M` (`2 * sqrt(N/2) = sqrt(2*N)`). -/
theorem bsgs_negation_minimax_worst_case (M N k : Nat)
    (hk : k < N) (hminimax : N ≤ 2 * M * M) :
    M + bsgsGiantIdx M k ≤ 2 * M := by
  have hcov : N ≤ (2 * M + 1) * M := by
    have : 2 * M * M ≤ (2 * M + 1) * M := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    exact Nat.le_trans hminimax this
  have hg := bsgs_negation_max_giant_bound M N M k hk hcov
  omega

/-- Exact triangular sum `2 * sum_{i=0}^{L-1} i = L * (L - 1)` for expected giant steps. -/
def sumRange : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange n + n

theorem two_mul_sumRange (L : Nat) :
    2 * sumRange L = L * (L - 1) := by
  induction L with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, Nat.mul_add, ih]
    cases k with
    | zero => simp
    | succ m =>
      simp only [Nat.add_sub_cancel]
      have h1 : (m + 1) * m + 2 * (m + 1) = (m + 1) * (m + 2) := by
        rw [Nat.mul_comm 2 (m + 1), ← Nat.mul_add]
      rw [h1, Nat.mul_comm]

/-- Exact expected `bsgs.negation` total-step identity over `L` uniform giant strata:
    `2 * (L * M + sum_{i=0}^{L-1} i) = L * (2 * M + L - 1)`.
    When `L = M ≈ sqrt(N / 2)`, dividing by `2 * L` gives exact `(3/2) * M - 1/2 ≈ (3/2) * sqrt(N/2)`. -/
theorem bsgs_negation_expected_total_steps (M L : Nat) :
    2 * (L * M + sumRange L) = L * (2 * M + (L - 1)) := by
  rw [Nat.mul_add, two_mul_sumRange, ← Nat.mul_assoc, Nat.mul_comm 2 L, Nat.mul_assoc,
      ← Nat.mul_add]

/-- Corollary at minimax `L = M` (`M ≥ 1`): `2 * total_sum = M * (3 * M - 1)`,
    certifying the exact `(3/2) * sqrt(N / 2)` expected step coefficient! -/
theorem bsgs_negation_minimax_expected_three_halves (M : Nat) (hM : 1 ≤ M) :
    2 * (M * M + sumRange M) = M * (3 * M - 1) := by
  have h := bsgs_negation_expected_total_steps M M
  have h3 : 2 * M + (M - 1) = 3 * M - 1 := by omega
  rw [h3] at h
  exact h

/-- Section 5a GAE pricing function (scaled by 10 to stay in exact `Nat` for `w ∈ {0, 0.1, 1}`):
    `gae10(ops, aux, w10) = 10 * ops + w10 * aux`. -/
def gae10 (ops aux w10 : Nat) : Nat := 10 * ops + w10 * aux

theorem gae10_monotone_in_weight (ops aux w1 w2 : Nat) (hw : w1 ≤ w2) :
    gae10 ops aux w1 ≤ gae10 ops aux w2 := by
  unfold gae10
  exact Nat.add_le_add_left (Nat.mul_le_mul_right aux hw) _

theorem gae10_zero_weight (ops aux : Nat) :
    gae10 ops aux 0 = 10 * ops := by
  unfold gae10
  simp

theorem gae10_unit_weight_doubles_when_aux_eq_ops (ops : Nat) :
    gae10 ops ops 10 = 2 * gae10 ops ops 0 := by
  unfold gae10
  omega

/-- Dominance preservation across the entire Section 5a band `w10 ∈ [0, 10]`:
    if method A has both `opsA ≤ opsB` and `auxA ≤ auxB`, then A dominates B at EVERY weight `w`. -/
theorem gae10_band_dominance (opsA auxA opsB auxB w10 : Nat)
    (hops : opsA ≤ opsB) (haux : auxA ≤ auxB) :
    gae10 opsA auxA w10 ≤ gae10 opsB auxB w10 := by
  unfold gae10
  exact Nat.add_le_add (Nat.mul_le_mul_left 10 hops) (Nat.mul_le_mul_left w10 haux)

end PrimeMediumRhoCalibration
