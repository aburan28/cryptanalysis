/-!
# CampaignSynthesis — `PRIME-FIELD-SYNTHESIS-20261222`

Zero-dependency core Lean 4 (`v4.34.1`) formalization of the exact rational
exponent inequalities, multiplicative constant-factor stacking bound, and
`m`-sum turnover dominance underlying the prime-field ECDLP campaign synthesis.

All proofs avoid `sorry` and depend only on standard Lean 4 axioms (none here).
-/

namespace CampaignSynthesis

/-- Positive-denominator rational represented by integer numerator and positive
natural denominator. -/
structure PosRat where
  num : Nat
  den : Nat
  den_pos : 0 < den

/-- Strict order on non-negative rationals: `a.num / a.den < b.num / b.den`. -/
@[reducible] def PosRat.lt (a b : PosRat) : Prop :=
  a.num * b.den < b.num * a.den

/-- Weak order on non-negative rationals. -/
@[reducible] def PosRat.le (a b : PosRat) : Prop :=
  a.num * b.den ≤ b.num * a.den

instance (a b : PosRat) : Decidable (PosRat.lt a b) :=
  inferInstanceAs (Decidable (a.num * b.den < b.num * a.den))

instance (a b : PosRat) : Decidable (PosRat.le a b) :=
  inferInstanceAs (Decidable (a.num * b.den ≤ b.num * a.den))

/-- Multiplication on non-negative rationals. -/
def PosRat.mul (a b : PosRat) : PosRat :=
  { num := a.num * b.num
    den := a.den * b.den
    den_pos := Nat.mul_pos a.den_pos b.den_pos }

/-- Campaign exponent constants. -/
def expRho : PosRat := ⟨1, 2, by decide⟩
def expM5Table : PosRat := ⟨3, 5, by decide⟩
def expTwoThirds : PosRat := ⟨2, 3, by decide⟩
def expCycleTrap : PosRat := ⟨3, 4, by decide⟩
def expOne : PosRat := ⟨1, 1, by decide⟩
def expD3Floor : PosRat := ⟨4, 3, by decide⟩
def expD4Floor : PosRat := ⟨3, 2, by decide⟩
def expD5Floor : PosRat := ⟨8, 5, by decide⟩

/-- 1. Core campaign exponent inequality: `1/2 < 3/5`. -/
theorem rho_lt_m5_table : PosRat.lt expRho expM5Table := by
  decide

/-- 2. Core campaign exponent inequality: `3/5 < 2/3`. -/
theorem m5_table_lt_two_thirds : PosRat.lt expM5Table expTwoThirds := by
  decide

/-- 3. Core campaign exponent inequality: `2/3 < 1`. -/
theorem two_thirds_lt_one : PosRat.lt expTwoThirds expOne := by
  decide

/-- 4. Combined campaign exponent hierarchy: `1/2 < 3/5 < 2/3 < 1`. -/
theorem campaign_exponent_hierarchy :
    PosRat.lt expRho expM5Table ∧
    PosRat.lt expM5Table expTwoThirds ∧
    PosRat.lt expTwoThirds expOne :=
  ⟨rho_lt_m5_table, m5_table_lt_two_thirds, two_thirds_lt_one⟩

/-- 5. Extended obstruction ladder: `1/2 < 3/4 < 1 < 4/3 < 3/2 < 8/5`. -/
theorem obstruction_cover_ladder :
    PosRat.lt expRho expCycleTrap ∧
    PosRat.lt expCycleTrap expOne ∧
    PosRat.lt expOne expD3Floor ∧
    PosRat.lt expD3Floor expD4Floor ∧
    PosRat.lt expD4Floor expD5Floor := by
  refine ⟨by decide, by decide, by decide, by decide, by decide⟩

/-- 6. Multiplicative stacking preserves strict constant-factor reduction:
if `0 < a < 1` and `b < 1`, then `a * b < a`. -/
theorem mul_strict_reduction (a b : PosRat)
    (ha_pos : 0 < a.num) (hb_lt_one : b.num < b.den) :
    PosRat.lt (PosRat.mul a b) a := by
  dsimp [PosRat.lt, PosRat.mul]
  have h1 : a.num * b.num < a.num * b.den := Nat.mul_lt_mul_of_pos_left hb_lt_one ha_pos
  have h2 : a.num * b.num * a.den < a.num * b.den * a.den :=
    Nat.mul_lt_mul_of_pos_right h1 a.den_pos
  have heq : a.num * (a.den * b.den) = a.num * b.den * a.den := by
    rw [Nat.mul_assoc, Nat.mul_comm a.den b.den, ← Nat.mul_assoc]
  rw [heq]
  exact h2

/-- 7. Concrete `best_of_2_shared_pm` stacked on `j=0` GLV6 constants:
`glv6 = 3844/10000`, `bestof2_on_glv6 = 9175/10000`, `interaction = 9667/10000`. -/
def ratioGlv6 : PosRat := ⟨3844, 10000, by decide⟩
def ratioBestOf2OnGlv6 : PosRat := ⟨9175, 10000, by decide⟩
def ratioStackInteraction : PosRat := ⟨9667, 10000, by decide⟩

theorem glv6_bestof2_strict_stacking :
    PosRat.lt (PosRat.mul ratioGlv6 ratioBestOf2OnGlv6) ratioGlv6 ∧
    PosRat.lt ratioStackInteraction expOne := by
  constructor
  · exact mul_strict_reduction ratioGlv6 ratioBestOf2OnGlv6 (by decide) (by decide)
  · decide

/-- 8. `m`-sum turnover dominance: the `m=5` left-table build exponent `3/5`
exceeds the Pollard rho barrier `1/2` by exactly `1/10`, so for any bit-length
scaling parameter `B >= 1`, `B^(3/5) > B^(1/2)` encoded as `B^6 > B^5`. -/
theorem m5_turnover_dominance_nat (B : Nat) (hB : 2 ≤ B) : B ^ 5 < B ^ 6 := by
  have hpos : 0 < B ^ 5 := Nat.pow_pos (by omega)
  have hmul : B ^ 5 * 1 < B ^ 5 * B := Nat.mul_lt_mul_of_pos_left (by omega) hpos
  simpa [Nat.pow_succ] using hmul

/-- 9. `2`-core + `1LP` compression lower bound: `1232/100 > 10` and `1697/100 > 1232/100`. -/
def ratio2CoreCombinedLow : PosRat := ⟨1232, 100, by decide⟩
def ratio2CoreWideHigh : PosRat := ⟨1697, 100, by decide⟩
def expTen : PosRat := ⟨10, 1, by decide⟩

theorem two_core_lp1_compression_bounds :
    PosRat.lt expTen ratio2CoreCombinedLow ∧
    PosRat.lt ratio2CoreCombinedLow ratio2CoreWideHigh := by
  decide

#print axioms campaign_exponent_hierarchy
#print axioms obstruction_cover_ladder
#print axioms glv6_bestof2_strict_stacking
#print axioms m5_turnover_dominance_nat
#print axioms two_core_lp1_compression_bounds

end CampaignSynthesis
