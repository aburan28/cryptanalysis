import Std

/- The first two layers of a width-N beam visit N choose 2 unique pairs
   for every source. For N sources, four times this count is at least N^3.
   The executable enumerator and independent replay establish the premise
   that all distinct pairs are visited before any success check. -/
theorem widthN_pair_expansion_cubic (n : Nat) (hn : 2 ≤ n) :
    n ^ 3 ≤ 2 * n * n * (n - 1) := by
  have h : n ≤ 2 * (n - 1) := by omega
  have hm := Nat.mul_le_mul_left (n * n) h
  simpa [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using hm

/- At most one first-layer residual can be infinity. For each non-infinity
   residual at most one next base point is its inverse. Removing even 2N
   exceptional updates still leaves a cubic N-source field-operation count. -/
theorem widthN_nonexceptional_cubic (n : Nat) (hn : 10 ≤ n) :
    n ^ 3 ≤ 2 * n * n * (n - 5) := by
  have h : n ≤ 2 * (n - 5) := by omega
  have hm := Nat.mul_le_mul_left (n * n) h
  simpa [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm] using hm
