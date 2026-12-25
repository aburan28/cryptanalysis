/-
  CombinedConstantFactor.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization:
  Multiplicative composition of finite constant-factor speedups scales cost
  by a single constant and preserves asymptotic `Nat` dominance.
-/

namespace CombinedConstantFactor

/-- Composing three positive constant-factor speedups multiplies their factors. -/
theorem compose_three_speedups
    (c1 c2 c3 : Nat)
    (base opt1 opt2 opt3 : Nat)
    (h1 : base ≥ c1 * opt1)
    (h2 : opt1 ≥ c2 * opt2)
    (h3 : opt2 ≥ c3 * opt3) :
    base ≥ (c1 * c2 * c3) * opt3 := by
  have h12 : c1 * opt1 ≥ c1 * (c2 * opt2) := Nat.mul_le_mul_left c1 h2
  have h23 : c1 * (c2 * opt2) ≥ c1 * (c2 * (c3 * opt3)) :=
    Nat.mul_le_mul_left c1 (Nat.mul_le_mul_left c2 h3)
  have hchain : base ≥ c1 * (c2 * (c3 * opt3)) :=
    Nat.le_trans h23 (Nat.le_trans h12 h1)
  have hassoc : (c1 * c2 * c3) * opt3 = c1 * (c2 * (c3 * opt3)) := by
    rw [Nat.mul_assoc, Nat.mul_assoc]
  rw [hassoc]
  exact hchain

/-- If baseline IC cost strictly dominates `K * rho` for all `n >= n0`,
    any IC optimization with speedup factor at most `K` remains strictly
    dominated by `rho` for all `n >= n0`. -/
theorem constant_speedup_preserves_dominance
    (K n0 : Nat)
    (icBase icOpt rho : Nat → Nat)
    (hspeed : ∀ n, icBase n ≤ K * icOpt n)
    (hdom : ∀ n, n ≥ n0 → K * rho n < icBase n) :
    ∀ n, n ≥ n0 → rho n < icOpt n := by
  intro n hn
  have h1 : K * rho n < K * icOpt n := Nat.lt_of_lt_of_le (hdom n hn) (hspeed n)
  exact Nat.lt_of_mul_lt_mul_left h1

/-- Linear-vs-sublinear crossing helper: if `ic(n) = n` and `rho(n) = s` with `K * s < n`,
    then even after dividing `ic(n)` by constant `K`, `rho(n) < icOpt(n)`. -/
theorem threshold_obstruction
    (K n s icOpt : Nat)
    (hspeed : n ≤ K * icOpt)
    (hcross : K * s < n) :
    s < icOpt := by
  have hlt : K * s < K * icOpt := Nat.lt_of_lt_of_le hcross hspeed
  exact Nat.lt_of_mul_lt_mul_left hlt

/-- Composition of two competing constant-factor ratios preserves ordering
    when the underlying gap factor exceeds the ratio of speedups. -/
theorem competing_speedups_ratio
    (kIc kRho icBase icOpt rhoBase rhoOpt : Nat)
    (hIc : icBase ≤ kIc * icOpt)
    (hRho : kRho * rhoOpt ≤ rhoBase)
    (hGap : kIc * rhoBase < kRho * icBase) :
    rhoOpt < icOpt := by
  have h1 : kIc * (kRho * rhoOpt) ≤ kIc * rhoBase :=
    Nat.mul_le_mul_left kIc hRho
  have h2 : kRho * icBase ≤ kRho * (kIc * icOpt) :=
    Nat.mul_le_mul_left kRho hIc
  have hchain : kIc * (kRho * rhoOpt) < kRho * (kIc * icOpt) :=
    Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le hGap h2)
  have hcomm : kRho * (kIc * icOpt) = kIc * (kRho * icOpt) := by
    rw [← Nat.mul_assoc, ← Nat.mul_assoc, Nat.mul_comm kRho kIc]
  rw [hcomm] at hchain
  have h3 : kRho * rhoOpt < kRho * icOpt := Nat.lt_of_mul_lt_mul_left hchain
  exact Nat.lt_of_mul_lt_mul_left h3

end CombinedConstantFactor
