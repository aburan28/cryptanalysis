/-!
# Tropical Initial-Ideal Weight Calculus & Kummer Staircase Invariants (`L2-STAIRCASE-SLOPE-20261221`)

Core Lean 4 (`leanprover/lean4:v4.34.1`), zero external dependencies, `0 sorry`,
standard axioms only, no `native_decide`.

Formalizes:
1. Componentwise monomial exponent addition `expAdd` (with `m1 + m2` notation on `List Nat`)
   and weighted monomial degree `wdeg : List Nat → List Nat → Nat`.
2. Exact additivity of weighted monomial degree under monomial multiplication:
   `wdeg w (m1 + m2) = wdeg w m1 + wdeg w m2` (`wdeg_add`) for all `w m1 m2 : List Nat`.
3. Homogeneous ray scaling `scale c w`:
   - `wdeg (scale c w) m = c * wdeg w m` (`wdeg_scale`),
   - strict weight-ordering invariance for `c > 0`:
     `wdeg w m1 < wdeg w m2 ↔ wdeg (scale c w) m1 < wdeg (scale c w) m2` (`wdeg_scale_lt_iff`),
   - weak ordering and tropical-wall tie invariance for `c > 0`:
     `wdeg w m1 ≤ wdeg w m2 ↔ wdeg (scale c w) m1 ≤ wdeg (scale c w) m2` (`wdeg_scale_le_iff`),
     `wdeg w m1 = wdeg w m2 ↔ wdeg (scale c w) m1 = wdeg (scale c w) m2` (`wdeg_scale_eq_iff`).
4. Pole-weight binary staircase evaluation on the height-`t` Kummer squaring tower:
   `poleWeights (t + 1) = 1 :: scale 2 (poleWeights t)` maps any binary exponent list to
   its exact binary value `binVal`, lies on every Kummer squaring-chain tropical wall
   `2 * 2^k = 2^(k + 1)`, and satisfies `(2 ^ t) ^ m = 2 ^ (m * t)`.
-/

namespace TropicalInitial

/-- Componentwise addition of monomial exponent vectors `List Nat`,
    padding any shorter tail with zero exponents. -/
def expAdd : List Nat → List Nat → List Nat
  | [], m2 => m2
  | m1, [] => m1
  | a :: as, b :: bs => (a + b) :: expAdd as bs

/-- Scoped `+` instance on `List Nat` representing monomial multiplication `x^m1 * x^m2 = x^(m1 + m2)`. -/
scoped instance instHAddExpVec : HAdd (List Nat) (List Nat) (List Nat) := ⟨expAdd⟩

/-- Weighted monomial degree `wdeg w m = ∑_i w_i * m_i`. -/
def wdeg : List Nat → List Nat → Nat
  | [], _ => 0
  | _, [] => 0
  | wi :: ws, mi :: ms => wi * mi + wdeg ws ms

/-- Positive ray scaling of a tropical weight vector `w` by scalar `c : Nat`. -/
def scale (c : Nat) (w : List Nat) : List Nat :=
  w.map (fun wi => c * wi)

@[simp] theorem wdeg_nil_left (m : List Nat) : wdeg [] m = 0 := rfl

@[simp] theorem wdeg_nil_right (w : List Nat) :
    wdeg w [] = 0 := by
  cases w <;> rfl

@[simp] theorem expAdd_nil_left (m : List Nat) : expAdd [] m = m := rfl

@[simp] theorem expAdd_nil_right (m : List Nat) :
    expAdd m [] = m := by
  cases m <;> rfl

/-- Exact additivity of weighted monomial degree on `expAdd`. -/
theorem wdeg_expAdd (w m1 m2 : List Nat) :
    wdeg w (expAdd m1 m2) = wdeg w m1 + wdeg w m2 := by
  induction w generalizing m1 m2 with
  | nil =>
    simp [wdeg]
  | cons wi ws ih =>
    cases m1 with
    | nil =>
      simp [expAdd, wdeg]
    | cons a as =>
      cases m2 with
      | nil =>
        simp [expAdd, wdeg]
      | cons b bs =>
        simp only [expAdd, wdeg]
        rw [Nat.left_distrib, ih as bs]
        omega

/-- Exact additivity of weighted monomial degree written with `m1 + m2` on `List Nat`. -/
theorem wdeg_add (w m1 m2 : List Nat) :
    wdeg w (m1 + m2) = wdeg w m1 + wdeg w m2 :=
  wdeg_expAdd w m1 m2

/-- `expAdd` is commutative. -/
theorem expAdd_comm (m1 m2 : List Nat) :
    expAdd m1 m2 = expAdd m2 m1 := by
  induction m1 generalizing m2 with
  | nil =>
    simp
  | cons a as ih =>
    cases m2 with
    | nil =>
      simp
    | cons b bs =>
      simp only [expAdd, ih bs, Nat.add_comm]

/-- `expAdd` is associative. -/
theorem expAdd_assoc (m1 m2 m3 : List Nat) :
    expAdd (expAdd m1 m2) m3 = expAdd m1 (expAdd m2 m3) := by
  induction m1 generalizing m2 m3 with
  | nil =>
    simp
  | cons a as ih =>
    cases m2 with
    | nil =>
      simp
    | cons b bs =>
      cases m3 with
      | nil =>
        simp
      | cons c cs =>
        simp only [expAdd, ih bs cs, Nat.add_assoc]

/-- Scaling the weight vector `w` by `c` scales `wdeg` by `c`. -/
theorem wdeg_scale (c : Nat) (w m : List Nat) :
    wdeg (scale c w) m = c * wdeg w m := by
  induction w generalizing m with
  | nil =>
    simp [scale, wdeg]
  | cons wi ws ih =>
    cases m with
    | nil =>
      simp [scale, wdeg]
    | cons mi ms =>
      change (c * wi) * mi + wdeg (scale c ws) ms = c * (wi * mi + wdeg ws ms)
      rw [Nat.mul_assoc, ih ms, ← Nat.left_distrib]

/-- For `c > 0`, scaling a weight vector `w` by `c` preserves strict weighted monomial order. -/
theorem wdeg_scale_lt_iff (c : Nat) (hc : 0 < c) (w m1 m2 : List Nat) :
    wdeg w m1 < wdeg w m2 ↔ wdeg (scale c w) m1 < wdeg (scale c w) m2 := by
  rw [wdeg_scale, wdeg_scale]
  exact (Nat.mul_lt_mul_left hc).symm

/-- For `c > 0`, scaling `w` by `c` preserves weak weighted monomial order. -/
theorem wdeg_scale_le_iff (c : Nat) (hc : 0 < c) (w m1 m2 : List Nat) :
    wdeg w m1 ≤ wdeg w m2 ↔ wdeg (scale c w) m1 ≤ wdeg (scale c w) m2 := by
  rw [wdeg_scale, wdeg_scale]
  constructor
  · intro h
    exact Nat.mul_le_mul_left c h
  · intro h
    exact Nat.le_of_mul_le_mul_left h hc

/-- For `c > 0`, scaling `w` by `c` preserves tropical Groebner-fan walls (`wdeg` ties). -/
theorem wdeg_scale_eq_iff (c : Nat) (hc : 0 < c) (w m1 m2 : List Nat) :
    wdeg w m1 = wdeg w m2 ↔ wdeg (scale c w) m1 = wdeg (scale c w) m2 := by
  constructor
  · intro h
    rw [wdeg_scale, wdeg_scale, h]
  · intro h
    rw [wdeg_scale, wdeg_scale] at h
    exact Nat.eq_of_mul_eq_mul_left hc h

/-- Pole-order doubling weights `[1, 2, 4, ..., 2^(t-1)]` on a height-`t` Kummer squaring chain. -/
def poleWeights : Nat → List Nat
  | 0 => []
  | t + 1 => 1 :: scale 2 (poleWeights t)

/-- Little-endian binary value `b_0 + 2 b_1 + 4 b_2 + ...` truncated to `t` levels. -/
def binVal : Nat → List Nat → Nat
  | 0, _ => 0
  | _, [] => 0
  | t + 1, b :: bs => b + 2 * binVal t bs

/-- Under `poleWeights t`, weighted degree on a `t`-level exponent vector equals `binVal t`. -/
theorem wdeg_poleWeights (t : Nat) (b : List Nat) :
    wdeg (poleWeights t) b = binVal t b := by
  induction t generalizing b with
  | zero =>
    rfl
  | succ t ih =>
    cases b with
    | nil =>
      simp [poleWeights, binVal]
    | cons b0 bs =>
      simp only [poleWeights, binVal, wdeg, Nat.one_mul]
      rw [wdeg_scale, ih bs]

/-- Every Kummer squaring binomial `z_{k+1} - z_k^2` sits on a tropical weight-tie wall
    under pole weights: `2 * 2^k = 2^(k + 1)`. -/
theorem kummer_pole_wall_tie (k : Nat) :
    2 * (2 ^ k) = 2 ^ (k + 1) := by
  rw [Nat.pow_succ, Nat.mul_comm]

/-- Product dimension of `m` independent height-`t` Kummer staircases is `2^(m * t)`. -/
theorem kummer_staircase_dim (m t : Nat) :
    (2 ^ t) ^ m = 2 ^ (m * t) := by
  rw [← Nat.pow_mul, Nat.mul_comm]

end TropicalInitial

#print axioms TropicalInitial.wdeg_add
#print axioms TropicalInitial.wdeg_scale
#print axioms TropicalInitial.wdeg_scale_lt_iff
#print axioms TropicalInitial.wdeg_scale_eq_iff
#print axioms TropicalInitial.wdeg_poleWeights
#print axioms TropicalInitial.kummer_staircase_dim
