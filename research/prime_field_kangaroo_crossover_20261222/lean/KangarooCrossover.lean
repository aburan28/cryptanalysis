/-
  KangarooCrossover.lean — Core Lean 4 (zero external dependencies)
  Formalizes the exact rational Kangaroo-vs-Rho constant crossover inequality:
    2 * sqrt(W_int) < sqrt((pi / 2) * n)
    <==> 4 * W_int < (pi / 2) * n
    <==> 8 * W_int < pi * n
    <==> W_int / n < pi / 8 ≈ 0.392699.
  Uses exact Nat cross-multiplied arithmetic with the rational enclosure
  31415 / 10000 < pi < 31416 / 10000. Zero `sorry`, standard axioms only.
-/

namespace KangarooCrossover

/-- Exact rational approximation bounds for `pi`: `piLow < pi < piHigh`. -/
def piLowNum : Nat := 31415
def piHighNum : Nat := 31416
def piDen : Nat := 10000

/-- Crossover condition with a rational `pi` numerator/denominator `piNum / piDen`:
    `4 * W < (piNum / (2 * piDen)) * n` in cross-multiplied `Nat` form. -/
def belowCrossover (piNum piDen W n : Nat) : Prop :=
  4 * W * (2 * piDen) < piNum * n

/-- Equivalent cleared form: `8 * piDen * W < piNum * n`. -/
def belowCrossoverCleared (piNum piDen W n : Nat) : Prop :=
  8 * piDen * W < piNum * n

/-- Theorem 1: exact algebraic equivalence `4 * W < (pi/2) * n  <->  8 * W < pi * n`. -/
theorem crossover_equiv (piNum piDen W n : Nat) :
    belowCrossover piNum piDen W n ↔ belowCrossoverCleared piNum piDen W n := by
  unfold belowCrossover belowCrossoverCleared
  have h : 4 * W * (2 * piDen) = 8 * piDen * W := by
    rw [Nat.mul_comm 2 piDen, ← Nat.mul_assoc, Nat.mul_right_comm 4 W piDen,
        Nat.mul_assoc, Nat.mul_comm W 2, ← Nat.mul_assoc]
    have h42 : 4 * piDen * 2 = 8 * piDen := by omega
    rw [h42]
  rw [h]

/-- Theorem 2: strict monotonicity in `W` (smaller interval preserves `< crossover`). -/
theorem belowCrossover_mono_left {piNum piDen W1 W2 n : Nat}
    (hW : W1 ≤ W2) (h : belowCrossoverCleared piNum piDen W2 n) :
    belowCrossoverCleared piNum piDen W1 n := by
  unfold belowCrossoverCleared at *
  have hmul : 8 * piDen * W1 ≤ 8 * piDen * W2 := Nat.mul_le_mul_left (8 * piDen) hW
  exact Nat.lt_of_le_of_lt hmul h

/-- Theorem 3: failure monotonicity in `W` (larger interval stays at or above crossover). -/
theorem aboveCrossover_mono_right {piNum piDen W1 W2 n : Nat}
    (hW : W1 ≤ W2) (h : ¬ belowCrossoverCleared piNum piDen W1 n) :
    ¬ belowCrossoverCleared piNum piDen W2 n := by
  intro h2
  exact h (belowCrossover_mono_left hW h2)

/-- Theorem 4: rational `pi` lower-bound sufficiency:
    `80000 * W < 31415 * n` implies `belowCrossover piLowNum piDen W n`. -/
theorem pi_lower_sufficient {W n : Nat} (h : 80000 * W < 31415 * n) :
    belowCrossover piLowNum piDen W n := by
  rw [crossover_equiv]
  unfold belowCrossoverCleared piLowNum piDen
  exact h

/-- Theorem 5: rational `pi` upper-bound failure:
    `31416 * n ≤ 80000 * W` implies `¬ belowCrossover piHighNum piDen W n`. -/
theorem pi_upper_failure {W n : Nat} (h : 31416 * n ≤ 80000 * W) :
    ¬ belowCrossover piHighNum piDen W n := by
  rw [crossover_equiv]
  unfold belowCrossoverCleared piHighNum piDen
  omega

/-- Theorem 6: exact decimal band enclosure `0.3926 < 31415/80000 < 31416/80000 ≤ 0.3927`. -/
theorem crossover_fraction_band :
    3926 * 80000 < 31415 * 10000 ∧
    31415 < 31416 ∧
    31416 * 10000 ≤ 3927 * 80000 := by
  decide

/-- Theorem 7: `W = 0` is strictly below the crossover for any `n > 0`. -/
theorem zero_interval_below {n : Nat} (hn : 0 < n) :
    belowCrossover piLowNum piDen 0 n := by
  apply pi_lower_sufficient
  omega

/-- Theorem 8: full interval `W = n` (`alpha = 1.00`) is strictly above the crossover
    for every `n > 0`. -/
theorem full_interval_above {n : Nat} (_hn : 0 < n) :
    ¬ belowCrossover piHighNum piDen n n := by
  apply pi_upper_failure
  have h : 31416 * n ≤ 80000 * n := Nat.mul_le_mul_right n (by decide)
  exact h

/-- Theorem 9: monotonicity in `n` (larger group order preserves `belowCrossover`). -/
theorem belowCrossover_mono_n {piNum piDen W n1 n2 : Nat}
    (hn : n1 ≤ n2) (h : belowCrossoverCleared piNum piDen W n1) :
    belowCrossoverCleared piNum piDen W n2 := by
  unfold belowCrossoverCleared at *
  have hmul : piNum * n1 ≤ piNum * n2 := Nat.mul_le_mul_left piNum hn
  exact Nat.lt_of_lt_of_le h hmul

/-- Theorem 10: concrete `20, 22, 24`-bit checks:
    `alpha = 0.70` (`W ≈ n^0.70`) is strictly below `31415/80000 * n`,
    while `alpha = 1.00` (`W = n - 1`) is strictly above `31416/80000 * n`. -/
theorem concrete_bit_size_bounds :
    belowCrossover piLowNum piDen 16384 (2 ^ 20) ∧
    belowCrossover piLowNum piDen 42670 (2 ^ 22) ∧
    belowCrossover piLowNum piDen 112640 (2 ^ 24) ∧
    ¬ belowCrossover piHighNum piDen (2 ^ 20 - 1) (2 ^ 20) ∧
    ¬ belowCrossover piHighNum piDen (2 ^ 22 - 1) (2 ^ 22) ∧
    ¬ belowCrossover piHighNum piDen (2 ^ 24 - 1) (2 ^ 24) := by
  unfold belowCrossover piLowNum piHighNum piDen
  decide

end KangarooCrossover
