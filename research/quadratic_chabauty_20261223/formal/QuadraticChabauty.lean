import Mathlib

namespace QuadraticChabauty37a1

abbrev F11 := ZMod 11

local instance : Fact (Nat.Prime 11) := ⟨by norm_num⟩

inductive Point11 where
  | infinity
  | affine (x y : F11)
  deriving DecidableEq

def shortEquation (p : ℚ × ℚ) : Prop :=
  p.2 ^ 2 = p.1 ^ 3 - 16 * p.1 + 16

def originalEquation (p : ℚ × ℚ) : Prop :=
  p.2 ^ 2 + p.2 = p.1 ^ 3 - p.1

def shortToOriginal (p : ℚ × ℚ) : ℚ × ℚ :=
  (p.1 / 4, p.2 / 8 - 1 / 2)

def originalToShort (p : ℚ × ℚ) : ℚ × ℚ :=
  (4 * p.1, 8 * p.2 + 4)

theorem shortToOriginal_preserves (p : ℚ × ℚ) :
    shortEquation p → originalEquation (shortToOriginal p) := by
  intro h
  simp only [shortEquation] at h
  simp only [shortToOriginal, originalEquation]
  linear_combination (1 / 64 : ℚ) * h

theorem originalToShort_preserves (p : ℚ × ℚ) :
    originalEquation p → shortEquation (originalToShort p) := by
  intro h
  simp only [originalEquation] at h
  simp only [originalToShort, shortEquation]
  linear_combination 64 * h

theorem short_generator_on_curve : shortEquation (0, 4) := by
  norm_num [shortEquation]

theorem original_generator_on_curve : originalEquation (0, 0) := by
  norm_num [originalEquation]

theorem generator_transformation : shortToOriginal (0, 4) = (0, 0) := by
  norm_num [shortToOriginal]

theorem inverse_transformations (p : ℚ × ℚ) :
    originalToShort (shortToOriginal p) = p ∧
      shortToOriginal (originalToShort p) = p := by
  constructor <;> simp [originalToShort, shortToOriginal] <;> ring_nf

def sourceAffinePoints : Finset (F11 × F11) :=
  Finset.univ.filter fun p => p.2 ^ 2 = p.1 ^ 3 + 6 * p.1 + 5

def sourcePointCount : Nat :=
  sourceAffinePoints.card + 1

theorem source_point_count : sourcePointCount = 17 := by
  decide

theorem source_order_prime : Nat.Prime 17 := by
  norm_num

def inv11 (a : F11) : F11 :=
  a ^ 9

def addPoint11 (p q : Point11) : Point11 :=
  match p, q with
  | .infinity, r | r, .infinity => r
  | .affine x1 y1, .affine x2 y2 =>
    if x1 = x2 ∧ y1 + y2 = 0 then
      .infinity
    else if x1 = x2 ∧ y1 = y2 then
      if y1 = 0 then
        .infinity
      else
        let slope := (3 * x1 ^ 2 + 6) * inv11 (2 * y1)
        let x3 := slope ^ 2 - 2 * x1
        .affine x3 (slope * (x1 - x3) - y1)
    else
      let slope := (y2 - y1) * inv11 (x2 - x1)
      let x3 := slope ^ 2 - x1 - x2
      .affine x3 (slope * (x1 - x3) - y1)

def generator11 : Point11 :=
  .affine 0 4

def repeatGenerator11 : Nat → Point11
  | 0 => .infinity
  | n + 1 => addPoint11 (repeatGenerator11 n) generator11

theorem generator11_on_curve : ((0, 4) : F11 × F11) ∈ sourceAffinePoints := by
  decide

theorem generator11_order_seventeen : repeatGenerator11 17 = .infinity := by
  decide

def generator11NoEarlierIdentity : Bool :=
  (List.range 17).all fun n => n == 0 || repeatGenerator11 n != .infinity

theorem generator11_no_earlier_identity : generator11NoEarlierIdentity = true := by
  decide

theorem generator11_known_log : repeatGenerator11 1 = generator11 := by
  decide

theorem trace11 : 11 + 1 - 17 = -5 := by
  norm_num

theorem ordinary11 : (-5 : F11) ≠ 0 := by
  decide

#print axioms shortToOriginal_preserves
#print axioms originalToShort_preserves
#print axioms short_generator_on_curve
#print axioms original_generator_on_curve
#print axioms generator_transformation
#print axioms inverse_transformations
#print axioms source_point_count
#print axioms source_order_prime
#print axioms generator11_on_curve
#print axioms generator11_order_seventeen
#print axioms generator11_no_earlier_identity
#print axioms generator11_known_log
#print axioms trace11
#print axioms ordinary11

end QuadraticChabauty37a1
