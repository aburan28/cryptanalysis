/-
  SatPricingBound.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization of honest repricing bounds
  for SAT/CDCL Point-Decomposition (PDP) oracles vs direct S_m enumeration.

  Models exact scaled pricing:
    repricedCost cCalls cSolverOps w = cCalls + w * cSolverOps
  over Nat (and rational-scaled numerator/denominator form num / den with den > 0).
-/

namespace SatPricingBound

/-- Total charged oracle cost with per-op solver weight `w` (in GAE). -/
def repricedCost (cCalls cSolverOps w : Nat) : Nat :=
  cCalls + w * cSolverOps

/-- Scaled rational repriced cost multiplied by denominator `den > 0`:
    `den * (cCalls + (num / den) * cSolverOps) = den * cCalls + num * cSolverOps`. -/
def scaledRepricedCost (cCalls cSolverOps num den : Nat) : Nat :=
  den * cCalls + num * cSolverOps

/-- Theorem 1 (Dominance over direct enumeration):
    If `w * cSolverOps >= cEnum - cCalls`, then the repriced solver cost
    `cCalls + w * cSolverOps` is at least `cEnum`. -/
theorem repriced_cost_ge_enum
    (cCalls cSolverOps w cEnum : Nat)
    (h : cEnum - cCalls ≤ w * cSolverOps) :
    cEnum ≤ repricedCost cCalls cSolverOps w := by
  unfold repricedCost
  omega

/-- Theorem 2 (Ceiling-division threshold form):
    For `w > 0`, if `cSolverOps ≥ (cEnum - cCalls + w - 1) / w`, then
    `repricedCost cCalls cSolverOps w ≥ cEnum`. -/
theorem repriced_cost_ge_enum_of_div
    (cCalls cSolverOps w cEnum : Nat)
    (hw : 0 < w)
    (h : (cEnum - cCalls + w - 1) / w ≤ cSolverOps) :
    cEnum ≤ repricedCost cCalls cSolverOps w := by
  unfold repricedCost
  have hmul : w * ((cEnum - cCalls + w - 1) / w) ≤ w * cSolverOps :=
    Nat.mul_le_mul_left w h
  have hceil : cEnum - cCalls ≤ w * ((cEnum - cCalls + w - 1) / w) := by
    have hmod := Nat.div_add_mod (cEnum - cCalls + w - 1) w
    have hlt := Nat.mod_lt (cEnum - cCalls + w - 1) hw
    omega
  omega

/-- Theorem 3 (Strict monotonicity in pricing weight `w`):
    Whenever `cSolverOps > 0` and `w1 < w2`, the repriced cost strictly increases. -/
theorem repriced_cost_strict_mono_w
    (cCalls cSolverOps w1 w2 : Nat)
    (hops : 0 < cSolverOps)
    (hw : w1 < w2) :
    repricedCost cCalls cSolverOps w1 < repricedCost cCalls cSolverOps w2 := by
  unfold repricedCost
  have hmul : w1 * cSolverOps < w2 * cSolverOps :=
    Nat.mul_lt_mul_of_pos_right hw hops
  omega

/-- Theorem 4 (Unpriced illusion gap):
    Setting `w = 0` strictly undercharges relative to any positive weight `w > 0`
    whenever the solver performs at least one conflict/propagation op. -/
theorem unpriced_illusion_gap
    (cCalls cSolverOps w : Nat)
    (hops : 0 < cSolverOps)
    (hw : 0 < w) :
    repricedCost cCalls cSolverOps 0 < repricedCost cCalls cSolverOps w :=
  repriced_cost_strict_mono_w cCalls cSolverOps 0 w hops hw

/-- Theorem 5 (Host-calibrated rational rate dominance):
    For host-calibrated rate `w = num / den` with `den > 0` (e.g., `ns_per_conflict / ns_per_ec_add`),
    if `num * cSolverOps ≥ den * (cEnum - cCalls)`, then the scaled repriced cost
    dominates `den * cEnum`. -/
theorem domination_at_calibrated_rate
    (cCalls cSolverOps num den cEnum : Nat)
    (h : den * (cEnum - cCalls) ≤ num * cSolverOps) :
    den * cEnum ≤ scaledRepricedCost cCalls cSolverOps num den := by
  unfold scaledRepricedCost
  by_cases hle : cEnum ≤ cCalls
  · have hmul : den * cEnum ≤ den * cCalls := Nat.mul_le_mul_left den hle
    omega
  · have hsplit : cEnum = cCalls + (cEnum - cCalls) := by omega
    rw [hsplit, Nat.mul_add]
    omega

/-- Theorem 6 (Monotonicity of scaled rational cost in numerator `num`):
    For fixed `den` and `cSolverOps > 0`, increasing `num` strictly increases
    the scaled repriced cost. -/
theorem scaled_cost_strict_mono_num
    (cCalls cSolverOps num1 num2 den : Nat)
    (hops : 0 < cSolverOps)
    (hnum : num1 < num2) :
    scaledRepricedCost cCalls cSolverOps num1 den <
      scaledRepricedCost cCalls cSolverOps num2 den := by
  unfold scaledRepricedCost
  have hmul : num1 * cSolverOps < num2 * cSolverOps :=
    Nat.mul_lt_mul_of_pos_right hnum hops
  omega

#print axioms repriced_cost_ge_enum
#print axioms repriced_cost_ge_enum_of_div
#print axioms repriced_cost_strict_mono_w
#print axioms unpriced_illusion_gap
#print axioms domination_at_calibrated_rate
#print axioms scaled_cost_strict_mono_num

end SatPricingBound
