/-!
# GraeffeMembership: the Graeffe step, the Dickson shift, and the repeated-root discriminator

Core Lean 4 only (no Mathlib, no lake dependencies); commutative-ring reasoning is done with the
built-in `grind` ring solver over `Lean.Grind.CommRing`, following the convention of the adjacent
lead `research/prime_field_qrs_tower_split_20261213/lean/QrsNorm.lean`.

Everything below is a polynomial identity in a variable `x` of an arbitrary commutative ring, so
it is an identity of the formal polynomials, not a statement about one evaluation point.
(Mathlib's `Polynomial` type is not used; that is the gap recorded in `REPORT.md`.)

Notation, as in `PROTOCOL.md` section 2:

* the Graeffe step `G` of a monic `C` of degree `m` satisfies `G(x^2) = (-1)^m C(x) C(-x)`, so the
  roots of `G` are the squares of the roots of `C`;
* the Dickson step is `H(x) = G(x + 2)`, whose roots are `r^2 - 2`;
* the quotient-ring test of the adjacent lead accepts iff `x^(2^t) mod C` is the constant `c_top`.

The two tests are **not** the same predicate, and the exact place they come apart is formalized
below as `graeffe_accepts_repeated_root` together with `qring_rejects_repeated_root`.
-/

namespace GraeffeMembership

variable {α : Type} [Lean.Grind.CommRing α]

/-! ## Degree 2 -/

/-- Graeffe coefficients for `C = x^2 + c1 x + c0`: `G(y) = y^2 + G2₁ y + G2₀`. -/
def G2₁ (c1 c0 : α) : α := 2 * c0 - c1 ^ 2

def G2₀ (_c1 c0 : α) : α := c0 ^ 2

/-- The defining Graeffe identity at `m = 2`: `G(x^2) = (-1)^2 C(x) C(-x)`. -/
theorem graeffe2_identity (c1 c0 x : α) :
    (x ^ 2 + c1 * x + c0) * (x ^ 2 - c1 * x + c0)
      = (x ^ 2) ^ 2 + G2₁ c1 c0 * x ^ 2 + G2₀ c1 c0 := by
  unfold G2₁ G2₀
  grind

/-- The Graeffe step squares the roots, at `m = 2`: applying `G2` to the coefficients of
`(x - r₁)(x - r₂)` yields the coefficients of `(y - r₁^2)(y - r₂^2)`. -/
theorem graeffe2_squares_roots (r₁ r₂ : α) :
    G2₁ (-(r₁ + r₂)) (r₁ * r₂) = -(r₁ ^ 2 + r₂ ^ 2)
      ∧ G2₀ (-(r₁ + r₂)) (r₁ * r₂) = r₁ ^ 2 * r₂ ^ 2 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- Each Graeffe coefficient is **degree 2** in the coefficients of `C`, in the weighted sense that
scaling the roots by `l` (i.e. `c1 ↦ l c1`, `c0 ↦ l^2 c0`) doubles each coefficient's weight.
This is the per-level degree doubling measured in `results-summary.json`. -/
theorem graeffe2_weight_doubles (l c1 c0 : α) :
    G2₁ (l * c1) (l ^ 2 * c0) = l ^ 2 * G2₁ c1 c0
      ∧ G2₀ (l * c1) (l ^ 2 * c0) = l ^ 4 * G2₀ c1 c0 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-! ## Degree 3 and degree 4 -/

def G3₂ (c2 c1 _c0 : α) : α := c2 ^ 2 - 2 * c1

def G3₁ (c2 c1 c0 : α) : α := c1 ^ 2 - 2 * c2 * c0

def G3₀ (_c2 _c1 c0 : α) : α := -(c0 ^ 2)

/-- The defining Graeffe identity at `m = 3`: `G(x^2) = (-1)^3 C(x) C(-x)`. -/
theorem graeffe3_identity (c2 c1 c0 x : α) :
    -((x ^ 3 + c2 * x ^ 2 + c1 * x + c0) * (-(x ^ 3) + c2 * x ^ 2 - c1 * x + c0))
      = (x ^ 2) ^ 3 + G3₂ c2 c1 c0 * (x ^ 2) ^ 2 + G3₁ c2 c1 c0 * x ^ 2 + G3₀ c2 c1 c0 := by
  unfold G3₂ G3₁ G3₀
  grind

/-- The Graeffe step squares the roots, at `m = 3`. -/
theorem graeffe3_squares_roots (r₁ r₂ r₃ : α) :
    G3₂ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃))
        = -(r₁ ^ 2 + r₂ ^ 2 + r₃ ^ 2)
      ∧ G3₁ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃))
        = r₁ ^ 2 * r₂ ^ 2 + r₁ ^ 2 * r₃ ^ 2 + r₂ ^ 2 * r₃ ^ 2
      ∧ G3₀ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃))
        = -(r₁ ^ 2 * r₂ ^ 2 * r₃ ^ 2) := by
  unfold G3₂ G3₁ G3₀
  refine ⟨?_, ?_, ?_⟩ <;> grind

def G4₃ (c3 c2 _c1 _c0 : α) : α := c3 ^ 2 - 2 * c2

def G4₂ (c3 c2 c1 c0 : α) : α := c2 ^ 2 - 2 * c3 * c1 + 2 * c0

def G4₁ (_c3 c2 c1 c0 : α) : α := c1 ^ 2 - 2 * c2 * c0

def G4₀ (_c3 _c2 _c1 c0 : α) : α := c0 ^ 2

/-- The defining Graeffe identity at `m = 4`. -/
theorem graeffe4_identity (c3 c2 c1 c0 x : α) :
    (x ^ 4 + c3 * x ^ 3 + c2 * x ^ 2 + c1 * x + c0)
        * (x ^ 4 - c3 * x ^ 3 + c2 * x ^ 2 - c1 * x + c0)
      = (x ^ 2) ^ 4 + G4₃ c3 c2 c1 c0 * (x ^ 2) ^ 3 + G4₂ c3 c2 c1 c0 * (x ^ 2) ^ 2
        + G4₁ c3 c2 c1 c0 * x ^ 2 + G4₀ c3 c2 c1 c0 := by
  unfold G4₃ G4₂ G4₁ G4₀
  grind

/-! ## The Dickson step: a Taylor shift by `+2` after the squaring step -/

/-- `H(x) = G(x + 2)` turns the squared roots `r^2` into the Dickson images `r^2 - 2`: at `m = 2`,
applying `G2` and then the shift to `(x - r₁)(x - r₂)` yields `(x - (r₁^2 - 2))(x - (r₂^2 - 2))`. -/
theorem dickson2_shift_identity (r₁ r₂ x : α) :
    ((x + 2) ^ 2 + G2₁ (-(r₁ + r₂)) (r₁ * r₂) * (x + 2) + G2₀ (-(r₁ + r₂)) (r₁ * r₂))
      = (x - (r₁ ^ 2 - 2)) * (x - (r₂ ^ 2 - 2)) := by
  unfold G2₁ G2₀
  grind

/-- The same at `m = 3`, with the `m` odd sign already folded into `G3`. -/
theorem dickson3_shift_identity (r₁ r₂ r₃ x : α) :
    ((x + 2) ^ 3
        + G3₂ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃)) * (x + 2) ^ 2
        + G3₁ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃)) * (x + 2)
        + G3₀ (-(r₁ + r₂ + r₃)) (r₁ * r₂ + r₁ * r₃ + r₂ * r₃) (-(r₁ * r₂ * r₃)))
      = (x - (r₁ ^ 2 - 2)) * (x - (r₂ ^ 2 - 2)) * (x - (r₃ ^ 2 - 2)) := by
  unfold G3₂ G3₁ G3₀
  grind

/-! ## Membership at one level, and its converse -/

/-- **Soundness at `m = 2`, one level.** If both roots square to `c`, the Graeffe step returns
exactly `(y - c)^2`, so the test accepts. -/
theorem graeffe2_accepts_of_roots (r₁ r₂ c : α) (h₁ : r₁ ^ 2 = c) (h₂ : r₂ ^ 2 = c) :
    G2₁ (-(r₁ + r₂)) (r₁ * r₂) = -(2 * c) ∧ G2₀ (-(r₁ + r₂)) (r₁ * r₂) = c ^ 2 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- **Completeness at `m = 2`, one level.** Conversely, if the Graeffe step returns `(y - c)^2`
then both roots square to `c`. The two hypotheses are exactly what a field supplies: no nonzero
square-zero element, and `2` is not a zero divisor. -/
theorem graeffe2_roots_of_accepts (r₁ r₂ c : α)
    (hsq : ∀ z : α, z * z = 0 → z = 0) (h2 : ∀ z : α, 2 * z = 0 → z = 0)
    (hone : G2₁ (-(r₁ + r₂)) (r₁ * r₂) = -(2 * c))
    (hzero : G2₀ (-(r₁ + r₂)) (r₁ * r₂) = c ^ 2) :
    r₁ ^ 2 = c ∧ r₂ ^ 2 = c := by
  unfold G2₁ G2₀ at hone hzero
  -- the two coefficient equations say  r₁² + r₂² = 2c  and  r₁²r₂² = c²
  have hsum : r₁ ^ 2 + r₂ ^ 2 = 2 * c := by grind
  have hprod : r₁ ^ 2 * r₂ ^ 2 = c ^ 2 := by grind
  -- hence (r₁² - r₂²)² = (r₁² + r₂²)² - 4 r₁²r₂² = 4c² - 4c² = 0
  have hdiffsq : (r₁ ^ 2 - r₂ ^ 2) * (r₁ ^ 2 - r₂ ^ 2) = 0 := by grind
  have hdiff : r₁ ^ 2 - r₂ ^ 2 = 0 := hsq _ hdiffsq
  -- so r₁² = r₂², and 2 r₁² = 2 c gives r₁² = c
  have htwo : 2 * (r₁ ^ 2 - c) = 0 := by grind
  have : r₁ ^ 2 - c = 0 := h2 _ htwo
  grind

/-! ## The repeated-root discriminator

The quotient-ring test is **strictly stronger** than the Graeffe test: it accepts only squarefree
inputs, because `M_t - c_top` is squarefree. The two statements below pin down that gap at
`m = 2`, `t = 1`, which is the registered prediction P2 of `PROTOCOL.md`.
-/

/-- The Graeffe test **accepts** `C = (x - r)^2` whenever `r^2 = c`: its step returns `(y - c)^2`,
with the repeated root intact. (`C = x^2 - 2r x + r^2`, so `c1 = -(2r)` and `c0 = r^2`.) -/
theorem graeffe_accepts_repeated_root (r c : α) (h : r ^ 2 = c) :
    G2₁ (-(2 * r)) (r ^ 2) = -(2 * c) ∧ G2₀ (-(2 * r)) (r ^ 2) = c ^ 2 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- The division identity behind the quotient-ring test's level-1 residue: dividing `x^2` by
`(x - r)^2` leaves the remainder `2r·x - r^2`, whose `x`-coefficient is `2r`. -/
theorem qring_repeated_residue (r x : α) :
    x ^ 2 = (x - r) ^ 2 * 1 + (2 * r * x - r ^ 2) := by
  grind

/-- The quotient-ring test **rejects** `C = (x - r)^2` whenever `2r ≠ 0`: for the residue
`2r·x - r^2` to be the constant `c_top`, its `x`-coefficient `2r` would have to vanish.
Together with `graeffe_accepts_repeated_root` this is exactly the registered gap: on a repeated
root inside `V`, Graeffe accepts and the quotient-ring tower rejects. -/
theorem qring_rejects_repeated_root (r c : α) (h : 2 * r ≠ 0) :
    ¬(2 * r = 0 ∧ -(r ^ 2) = c) := by
  grind

/-- Packaging the gap: under `2r ≠ 0` and `r^2 = c`, the Graeffe step accepts while the
quotient-ring residue is not constant. -/
theorem graeffe_and_qring_disagree_on_repeated_root (r c : α) (hr : 2 * r ≠ 0) (h : r ^ 2 = c) :
    (G2₁ (-(2 * r)) (r ^ 2) = -(2 * c) ∧ G2₀ (-(2 * r)) (r ^ 2) = c ^ 2)
      ∧ ¬(2 * r = 0 ∧ -(r ^ 2) = c) :=
  ⟨graeffe_accepts_repeated_root r c h, qring_rejects_repeated_root r c hr⟩

end GraeffeMembership

/-! ## Axiom audit

Every theorem reported in `REPORT.md` is printed here. The build must show only Lean's standard
foundations (`propext`, `Classical.choice`, `Quot.sound`) and no `sorryAx` and no research axiom.
-/

#print axioms GraeffeMembership.graeffe2_identity
#print axioms GraeffeMembership.graeffe2_squares_roots
#print axioms GraeffeMembership.graeffe2_weight_doubles
#print axioms GraeffeMembership.graeffe3_identity
#print axioms GraeffeMembership.graeffe3_squares_roots
#print axioms GraeffeMembership.graeffe4_identity
#print axioms GraeffeMembership.dickson2_shift_identity
#print axioms GraeffeMembership.dickson3_shift_identity
#print axioms GraeffeMembership.graeffe2_accepts_of_roots
#print axioms GraeffeMembership.graeffe2_roots_of_accepts
#print axioms GraeffeMembership.graeffe_accepts_repeated_root
#print axioms GraeffeMembership.qring_repeated_residue
#print axioms GraeffeMembership.qring_rejects_repeated_root
#print axioms GraeffeMembership.graeffe_and_qring_disagree_on_repeated_root
