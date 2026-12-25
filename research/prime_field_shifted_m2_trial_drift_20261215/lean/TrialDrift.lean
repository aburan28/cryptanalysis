/-!
# TrialDrift: trial counts are a property of the relation sets and the walk, not of the oracle

Core Lean 4 only (`Init.Data.Nat.Basic` for natural-number lemmas; no Mathlib, no lake dependencies); commutative-ring reasoning is done with the
built-in `grind` ring solver over `Lean.Grind.CommRing` (the house pattern of PR #2794's `QrsNorm`).

Follow-up to PR isogeny-labs/cryptanalysis#2795.

Part A. Two decomposition oracles that return the same relation rows for every target produce
the same accumulated rows under the same walk, hence the same rank sequence and the same stopping
trial. A difference in trials-to-solve between two runs of exact oracles therefore cannot be a
property of the oracle: it is a property of the walk schedule, the auxiliary relations collected,
the stop rule, the fixture and the sample.

Part B. The two-row identity behind the measured "coefficient spread" effect of the walk schedule:
two relations with the same base support and different target coefficients give
`(b₂ - b₁) * x_d = a₁ - a₂`, hence `x_d` directly when the difference is a unit; equal target
coefficients carry no information about `x_d`. Small step multipliers make the coefficient
difference along a signed combination of rows vanish more often (see REPORT.md).
-/

namespace TrialDrift

/-! ### Part A: walk counts depend on the relation sets only -/

/-- A decomposition oracle: the relation rows of one walk target. -/
abbrev Oracle (Pt Row : Type) := Pt → List Row

/-- Run a walk: process targets in order, accumulating rows; stop at the first target after which
the accumulated rows have rank at least `n`; return the number of targets processed. -/
def run (rank : List Row → Nat) (n : Nat) (f : Oracle Pt Row) : List Row → List Pt → Option Nat
  | _, [] => none
  | acc, R :: Rs =>
      if n ≤ rank (f R ++ acc) then some 1
      else (run rank n f (f R ++ acc) Rs).map (fun k => k + 1)

/-- Part A: the walk count depends on the relation sets only. -/
theorem run_congr {f g : Oracle Pt Row} (h : ∀ R, f R = g R) (rank : List Row → Nat) (n : Nat) :
    ∀ (acc : List Row) (walk : List Pt), run rank n f acc walk = run rank n g acc walk
  | _, [] => rfl
  | acc, R :: Rs => by
      show (if n ≤ rank (f R ++ acc) then some 1
            else (run rank n f (f R ++ acc) Rs).map (fun k => k + 1))
         = (if n ≤ rank (g R ++ acc) then some 1
            else (run rank n g (g R ++ acc) Rs).map (fun k => k + 1))
      rw [h R, run_congr h rank n]

/-- The rank sequence along a walk: the rank of the accumulated rows after each target. -/
def ranksAlong (rank : List Row → Nat) (f : Oracle Pt Row) : List Row → List Pt → List Nat
  | _, [] => []
  | acc, R :: Rs => rank (f R ++ acc) :: ranksAlong rank f (f R ++ acc) Rs

/-- The rank sequence is a function of the accumulated relation sets. -/
theorem ranksAlong_congr {f g : Oracle Pt Row} (h : ∀ R, f R = g R) (rank : List Row → Nat) :
    ∀ (acc : List Row) (walk : List Pt), ranksAlong rank f acc walk = ranksAlong rank g acc walk
  | _, [] => rfl
  | acc, R :: Rs => by
      rw [ranksAlong, ranksAlong, h R, ranksAlong_congr h rank]

/-! ### Part B: the two-row identity -/

variable {α : Type} [Lean.Grind.CommRing α]

/-- Two relations with identical base support `s·x_i + s'·x_j` and target coefficients `b₁`, `b₂`. -/
theorem two_rows_sub {xd xi xj s s' b₁ b₂ a₁ a₂ : α}
    (h₁ : s * xi + s' * xj - b₁ * xd = a₁) (h₂ : s * xi + s' * xj - b₂ * xd = a₂) :
    (b₂ - b₁) * xd = a₁ - a₂ := by
  have h3 : (s * xi + s' * xj - b₁ * xd) - (s * xi + s' * xj - b₂ * xd) = a₁ - a₂ := by rw [h₁, h₂]
  grind

/-- With a unit of difference `c`, the target logarithm is determined. -/
theorem two_rows_determine_target_log {xd xi xj s s' b₁ b₂ a₁ a₂ c : α}
    (h₁ : s * xi + s' * xj - b₁ * xd = a₁) (h₂ : s * xi + s' * xj - b₂ * xd = a₂)
    (hinv : (b₂ - b₁) * c = 1) : xd = (a₁ - a₂) * c := by
  have hsub := two_rows_sub h₁ h₂
  have h : (b₂ - b₁) * xd * c = xd := by grind
  have h' : (b₂ - b₁) * xd * c = (a₁ - a₂) * c := by rw [hsub]
  rw [← h, h']

/-- Equal target coefficients carry no information about `x_d`. -/
theorem two_rows_equal_coefficients_undetermined {xd xi xj s s' b a₁ a₂ : α}
    (h₁ : s * xi + s' * xj - b * xd = a₁) (h₂ : s * xi + s' * xj - b * xd = a₂) : a₁ = a₂ :=
  h₁.symm.trans h₂

end TrialDrift
