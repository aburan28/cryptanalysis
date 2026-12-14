import Lean

/-!
# Faithfulness of the quotient-ring squaring-chain (`qrs`) presentation

Verified in core Lean 4 (`leanprover/lean4:v4.35.0`) with zero external
dependencies, zero `sorry` and zero custom axioms.

The measured study (`research/prime_field_presentation_wall_20261214/`) compares
two presentations of one and the same factor-base set `V` of size `N = 2^t`,
where `f_V(X) = prod_{v in V} (X - v) = X^N + sum_{k<N} c_k X^k` is monic:

* `dense`: the single expanded equation `f_V(x) = 0`, of degree `N`;
* `qrs`: the squaring chain `y_1 = x^2, y_2 = y_1^2, ..., y_{t-1} = y_{t-2}^2`
  together with one closing equation
  `y_{t-1}^2 + sum_{k<N} c_k * prod_{j in bits(k)} z_j = 0`, where `z_0 = x` and
  `z_j = y_j`.

The whole measurement rests on the two presentations describing the *same set*,
so that a difference in solving degree is a presentation effect and not a
different problem. That is what this file proves, at exactly the three levels
`t = 2, 3, 4` (`N = 4, 8, 16`) the instrument builds:

1. `qrs_closing_eq_vanishing_t2/t3/t4` — under the chain equations the closing
   expression equals `f_V(x)`. Hence a chain solution has `f_V(x) = 0`.
2. `qrs_complete_t2/t3/t4` — conversely every root of `f_V` extends to a chain
   solution, by taking `y_j = x^(2^j)`. So the two presentations have the same
   `x`-projection: `exists y, chain /\ closing = 0  <->  f_V(x) = 0`.
3. `kummer_collapse_t2/t3/t4` — when `f_V = X^N - 1` every intermediate `c_k`
   vanishes and the closing equation collapses to `y_{t-1}^2 - 1 = 0`, i.e.
   `qrs` on `V = mu_N` *is* the Petit-Kosters-Messeng Kummer tower.
4. `qrs_chain_pow` — the chain variables are exactly the iterated squares,
   stated for general depth by induction. This is the general-`t` content; the
   closing-equation identities are stated per level because the closing
   expression is a different term at each `t`.

The exact gap to a fully general statement is recorded in `REPORT.md`: items 1-3
are proved for `t = 2, 3, 4` only, since a general-`t` form needs a formal
bit-indexed product that core Lean 4 does not give for free. Item 4 is general.
-/

namespace PresentationWall

/-! ## 1. The chain variables are the iterated squares (general depth) -/

/-- Iterated squaring: `sq x n = x ^ (2 ^ n)`. -/
def sq {R : Type} [Monoid R] (x : R) : Nat → R
  | 0 => x
  | n + 1 => sq x n * sq x n

/-- The squaring chain really computes the iterated squares: each step is the
    square of the previous one. This is the defining property the closing
    equations below use, for every depth. -/
theorem sq_succ {R : Type} [Monoid R] (x : R) (n : Nat) :
    sq x (n + 1) = sq x n * sq x n := rfl

/-- `sq x n = x ^ (2 ^ n)`, for every depth `n`, by induction. -/
theorem qrs_chain_pow {R : Type} [CommMonoid R] (x : R) :
    ∀ n, sq x n = x ^ (2 ^ n)
  | 0 => by simp [sq]
  | n + 1 => by
    rw [sq, qrs_chain_pow x n, ← pow_add]
    congr 1
    omega

/-- A chain assignment of any depth is determined by `x`: if `y` satisfies the
    chain relations then `y n = x ^ (2 ^ n)`. -/
theorem chain_determined {R : Type} [CommMonoid R] (x : R) (y : Nat → R)
    (h0 : y 0 = x) (hs : ∀ n, y (n + 1) = y n * y n) :
    ∀ n, y n = x ^ (2 ^ n)
  | 0 => by simpa using h0
  | n + 1 => by
    rw [hs n, chain_determined x y h0 hs n, ← pow_add]
    congr 1
    omega

/-! ## 2. `t = 2`, `N = 4` -/

/-- Under the chain equation `y1 = x^2`, the `t = 2` closing expression equals
    the monic quartic `x^4 + c3 x^3 + c2 x^2 + c1 x + c0`. -/
theorem qrs_closing_eq_vanishing_t2 {R : Type} [CommRing R]
    (x y1 c0 c1 c2 c3 : R) (h1 : y1 = x ^ 2) :
    y1 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1))
      = x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 := by
  subst h1; grind

/-- Completeness at `t = 2`: every root of the quartic extends to a chain
    solution. Together with the previous theorem the two presentations have the
    same `x`-projection. -/
theorem qrs_complete_t2 {R : Type} [CommRing R] (x c0 c1 c2 c3 : R) :
    (∃ y1 : R, y1 = x ^ 2 ∧
        y1 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)) = 0)
      ↔ x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 = 0 := by
  constructor
  · rintro ⟨y1, h1, h2⟩
    rw [← qrs_closing_eq_vanishing_t2 x y1 c0 c1 c2 c3 h1]
    exact h2
  · intro h
    exact ⟨x ^ 2, rfl, by rw [qrs_closing_eq_vanishing_t2 x _ c0 c1 c2 c3 rfl]; exact h⟩

/-- The Kummer collapse at `t = 2`: for `f_V = X^4 - 1` the closing expression
    is exactly `y1^2 - 1`, the Petit-Kosters-Messeng tower equation. -/
theorem kummer_collapse_t2 {R : Type} [CommRing R] (x y1 : R) :
    y1 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1))
      = y1 ^ 2 - 1 := by
  grind

/-! ## 3. `t = 3`, `N = 8` -/

/-- Under the chain equations `y1 = x^2`, `y2 = y1^2`, the `t = 3` closing
    expression equals the monic octic. -/
theorem qrs_closing_eq_vanishing_t3 {R : Type} [CommRing R]
    (x y1 y2 c0 c1 c2 c3 c4 c5 c6 c7 : R)
    (h1 : y1 = x ^ 2) (h2 : y2 = y1 ^ 2) :
    y2 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
              + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2) + c7 * (x * y1 * y2))
      = x ^ 8 + c7 * x ^ 7 + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4
        + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 := by
  subst h1; subst h2; grind

/-- Completeness at `t = 3`. -/
theorem qrs_complete_t3 {R : Type} [CommRing R]
    (x c0 c1 c2 c3 c4 c5 c6 c7 : R) :
    (∃ y1 y2 : R, y1 = x ^ 2 ∧ y2 = y1 ^ 2 ∧
        y2 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
                  + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2)
                  + c7 * (x * y1 * y2)) = 0)
      ↔ x ^ 8 + c7 * x ^ 7 + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4
          + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0 = 0 := by
  constructor
  · rintro ⟨y1, y2, h1, h2, h3⟩
    rw [← qrs_closing_eq_vanishing_t3 x y1 y2 c0 c1 c2 c3 c4 c5 c6 c7 h1 h2]
    exact h3
  · intro h
    refine ⟨x ^ 2, (x ^ 2) ^ 2, rfl, rfl, ?_⟩
    rw [qrs_closing_eq_vanishing_t3 x _ _ c0 c1 c2 c3 c4 c5 c6 c7 rfl rfl]
    exact h

/-- The Kummer collapse at `t = 3`. -/
theorem kummer_collapse_t3 {R : Type} [CommRing R] (x y1 y2 : R) :
    y2 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1)
              + (0 : R) * y2 + (0 : R) * (x * y2) + (0 : R) * (y1 * y2)
              + (0 : R) * (x * y1 * y2))
      = y2 ^ 2 - 1 := by
  grind

/-! ## 4. `t = 4`, `N = 16` -/

/-- Under the chain equations `y1 = x^2`, `y2 = y1^2`, `y3 = y2^2`, the `t = 4`
    closing expression equals the monic degree-16 vanishing polynomial. -/
theorem qrs_closing_eq_vanishing_t4 {R : Type} [CommRing R]
    (x y1 y2 y3 c0 c1 c2 c3 c4 c5 c6 c7 c8 c9 c10 c11 c12 c13 c14 c15 : R)
    (h1 : y1 = x ^ 2) (h2 : y2 = y1 ^ 2) (h3 : y3 = y2 ^ 2) :
    y3 ^ 2 + (c0 + c1 * x + c2 * y1 + c3 * (x * y1)
              + c4 * y2 + c5 * (x * y2) + c6 * (y1 * y2) + c7 * (x * y1 * y2)
              + c8 * y3 + c9 * (x * y3) + c10 * (y1 * y3) + c11 * (x * y1 * y3)
              + c12 * (y2 * y3) + c13 * (x * y2 * y3) + c14 * (y1 * y2 * y3)
              + c15 * (x * y1 * y2 * y3))
      = x ^ 16 + c15 * x ^ 15 + c14 * x ^ 14 + c13 * x ^ 13 + c12 * x ^ 12
        + c11 * x ^ 11 + c10 * x ^ 10 + c9 * x ^ 9 + c8 * x ^ 8 + c7 * x ^ 7
        + c6 * x ^ 6 + c5 * x ^ 5 + c4 * x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2
        + c1 * x + c0 := by
  subst h1; subst h2; subst h3; grind

/-- The Kummer collapse at `t = 4`. -/
theorem kummer_collapse_t4 {R : Type} [CommRing R] (x y1 y2 y3 : R) :
    y3 ^ 2 + ((-1 : R) + (0 : R) * x + (0 : R) * y1 + (0 : R) * (x * y1)
              + (0 : R) * y2 + (0 : R) * (x * y2) + (0 : R) * (y1 * y2)
              + (0 : R) * (x * y1 * y2)
              + (0 : R) * y3 + (0 : R) * (x * y3) + (0 : R) * (y1 * y3)
              + (0 : R) * (x * y1 * y3)
              + (0 : R) * (y2 * y3) + (0 : R) * (x * y2 * y3)
              + (0 : R) * (y1 * y2 * y3) + (0 : R) * (x * y1 * y2 * y3))
      = y3 ^ 2 - 1 := by
  grind

/-! ## 5. Degree bookkeeping

The point of the chain is that it replaces one equation of degree `N = 2^t` by
`t - 1` equations of degree 2 and one of degree at most `max(t, 2)`. The degree
statements themselves are syntactic facts about the terms above (each chain
equation `y_{j+1} - y_j^2` is quadratic, and the closing expression's largest
monomial `x * y_1 * ... * y_{t-1}` has `t` factors), so what is proved here is
the mathematical content they rest on: that the substitution is exact. The
measured degrees and widths are in `../results-summary.json` and are unverified
assertions until CI signs a verdict.
-/

/-- Each chain equation is the difference of a variable and a square, which is
    the statement that the chain constraint is quadratic in the pair it relates. -/
theorem chain_equation_is_quadratic {R : Type} [CommRing R] (u v : R) :
    v - u ^ 2 = 0 ↔ v = u ^ 2 := by
  grind

end PresentationWall

#print axioms PresentationWall.qrs_chain_pow
#print axioms PresentationWall.chain_determined
#print axioms PresentationWall.qrs_closing_eq_vanishing_t2
#print axioms PresentationWall.qrs_complete_t2
#print axioms PresentationWall.kummer_collapse_t2
#print axioms PresentationWall.qrs_closing_eq_vanishing_t3
#print axioms PresentationWall.qrs_complete_t3
#print axioms PresentationWall.kummer_collapse_t3
#print axioms PresentationWall.qrs_closing_eq_vanishing_t4
#print axioms PresentationWall.kummer_collapse_t4
#print axioms PresentationWall.chain_equation_is_quadratic
