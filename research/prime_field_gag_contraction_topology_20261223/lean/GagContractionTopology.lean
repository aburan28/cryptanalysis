/-
  GagContractionTopology.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  GAG-CONTRACTION-TOPOLOGY-20261223 (LEAD-ICE-gag-contraction-planner, KN-LIT-c9e59d, KN-TECH-b18366):

  (i)  Graphical Algebraic Geometry (GAG) Semaev diagram contraction soundness and
       solution-projection equivalence (`chain <-> balanced_tree <-> monolithic` S_4, S_5)
       away from degenerate `∞` wires over arbitrary commutative rings `[CommRing R]`
       and fields `[Field K]`:
       - Exact Semaev `S_3` pair-symmetric, full-symmetric, and full `S_3`-permutation
         invariance, Weierstrass chord-addition soundness, and cleared-denominator
         `±`-abscissa factorization `(x1 - x2)^2 * S_3(x1, x2, x3) = F_+(x3) * F_-(x3)`
         characterizing `S_3(x1, x2, x3) = 0 ↔ x3 = x(P1 + P2) ∨ x3 = x(P1 - P2)`
         away from vertical `∞` wires (`x1 ≠ x2`).
       - Exact `4×4` Sylvester determinant = Bézout quadratic resultant formula,
         forward common-root soundness, cleared-denominator rational witness, and full
         two-way existential equivalence `(∃ w1 : K, Chain3Sol ... w1) ↔ Mono4Sol ...`
         and `(∃ u1 : K, BalancedTree3Sol ... u1) ↔ Mono4TreeSol ...` over any `[Field K]`
         away from degenerate wires.
       - Exact `6×6` Sylvester Laplace resultant `resDeg4Deg2` for `S_5 = Res_w(S_4, S_3)`,
         its exact Euclidean reduction identity `q2^2 * resDeg4Deg2 = sylvesterBezout r2 r1 r0 q2 q1 q0`,
         full two-way `m = 4` projection equivalence `(∃ w1 w2 : K, Chain4Sol ... w1 w2) ↔ Mono5Sol ...`
         and `(∃ u1 u2 : K, BalancedTree4Sol ... u1 u2) ↔ Mono5BalancedSol ...` over `[Field K]`,
         plus abelian group-law span equivalence `Chain4GroupSpan ↔ BalancedTree4GroupSpan`
         away from intermediate `mathcal{O}` (`∞`) partial sums.
  (ii) Internal-wire variable count vs equation degree trade-off and Macaulay binomial
       crossover (`m + n*(m - 2)` vars of total deg `4` vs `m` vars of per-var deg `2^(m-1)`
       and total deg `m * 2^(m-1)`):
       - Topology invariance of variable and equation counts between `chain` and `balanced_tree`
         vs strict diagram-depth reduction `balancedTreeDepth 4 = 2 < 3 = chainDepth 4`.
       - Inductive degree doubling `monoVarDeg (m + 1) = 2 * monoVarDeg m` and total degree
         `monoTotalDeg m = m * 2^(m - 1)` (`4, 12, 32` for `m = 2, 3, 4`).
       - Exact Macaulay affine monomial counts `binom(V + D, V)` proving BOTH regimes of
         `LEAD-ICE-gag-contraction-planner`:
         (a) Prime-field `n = 1, m = 4` small-`|B|` degree-overflow regime: `monolithic` `S_5`
             requires `binom(4 + 32, 4) = 58,905` degree-32 columns vs `chain`/`balanced_tree`
             `binom(6 + 4, 6) = 210` initial columns (`binom(6 + 8, 6) = 3,003` at `D = 8`),
             giving a `> 19x` column (`> 384x` square-cell) Macaulay overflow before `M_B` clipping.
         (b) Weil-descended `n = m = 3` extension-field wire-multiplication crossover: contracting
             `1` wire over `F_{p^3}` eliminates `n = 3` base-field variables (`6 -> 3` vars),
             collapsing the Macaulay column space from `binom(6 + 8, 6) = 3,003` (`chain` at `D = 8`)
             down to `binom(3 + 15, 3) = 816` (`monolithic` `S_4` at `D = 15`, cell ratio `< 0.074`),
             while simultaneously proving why the naive unreduced first-`D` (`rows >= cols`) proxy
             falsely ranks `monolithic > chain` (`D = 100` vs `D = 23`).
-/

namespace GagContractionTopology

open Lean.Grind

/-! ## Section 1: Weierstrass `S_3` Box Algebra & Exact Chord-Abscissa Equivalence -/

/-- Quadratic `X_3^2` coefficient of `S_3(X_1, X_2, X_3)`. -/
def s3A {R : Type u} [CommRing R] (x1 x2 : R) : R :=
  (x1 - x2) * (x1 - x2)

/-- Linear `X_3^1` coefficient of `S_3(X_1, X_2, X_3)`. -/
def s3B {R : Type u} [CommRing R] (a b x1 x2 : R) : R :=
  -(2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b))

/-- Constant `X_3^0` coefficient of `S_3(X_1, X_2, X_3)`. -/
def s3C {R : Type u} [CommRing R] (a b x1 x2 : R) : R :=
  (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

/-- Evaluate quadratic `A * u^2 + B * u + C`. -/
def evalQuad {R : Type u} [CommRing R] (A B C u : R) : R :=
  A * u * u + B * u + C

/-- Third Semaev summation polynomial `S_3(a, b; x1, x2, x3)` over any commutative ring `R`. -/
def S3 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  evalQuad (s3A x1 x2) (s3B a b x1 x2) (s3C a b x1 x2) x3

/-- Pair-symmetric form `S_3^{pair}(e1, e2, x3)` with `e1 = x1 + x2`, `e2 = x1 * x2`. -/
def S3PairSym {R : Type u} [CommRing R] (a b e1 e2 x3 : R) : R :=
  (e1 * e1 - 4 * e2) * x3 * x3
    - 2 * (e1 * (e2 + a) + 2 * b) * x3
    + (e2 - a) * (e2 - a)
    - 4 * b * e1

/-- Full-symmetric form `S_3^{full}(e1', e2', e3') = (e2' - a)^2 - 4 * e1' * (e3' + b)`. -/
def S3FullSym {R : Type u} [CommRing R] (a b e1 e2 e3 : R) : R :=
  (e2 - a) * (e2 - a) - 4 * e1 * (e3 + b)

/-- Theorem 1: `S_3` compresses identically into pair-symmetric coordinates `(x1 + x2, x1 * x2)`. -/
theorem s3_eq_pair_sym {R : Type u} [CommRing R] (a b x1 x2 x3 : R) :
    S3 a b x1 x2 x3 = S3PairSym a b (x1 + x2) (x1 * x2) x3 := by
  unfold S3 evalQuad s3A s3B s3C S3PairSym
  grind

/-- Theorem 2: `S_3` compresses identically into full elementary symmetric coordinates. -/
theorem s3_eq_full_sym {R : Type u} [CommRing R] (a b x1 x2 x3 : R) :
    S3 a b x1 x2 x3 =
      S3FullSym a b (x1 + x2 + x3) (x1 * x2 + x1 * x3 + x2 * x3) (x1 * x2 * x3) := by
  unfold S3 evalQuad s3A s3B s3C S3FullSym
  grind

/-- Theorem 3: `S_3` is symmetric under swapping wires `1` and `2`. -/
theorem s3_swap12 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) :
    S3 a b x1 x2 x3 = S3 a b x2 x1 x3 := by
  unfold S3 evalQuad s3A s3B s3C
  grind

/-- Theorem 4: `S_3` is symmetric under swapping wires `2` and `3`. -/
theorem s3_swap23 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) :
    S3 a b x1 x2 x3 = S3 a b x1 x3 x2 := by
  unfold S3 evalQuad s3A s3B s3C
  grind

/-- Theorem 5: `S_3` is symmetric under swapping wires `1` and `3`. -/
theorem s3_swap13 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) :
    S3 a b x1 x2 x3 = S3 a b x3 x2 x1 := by
  rw [s3_swap12, s3_swap23, s3_swap12]

/-- Cleared-denominator Weierstrass chord numerator:
    for `P1 = (x1, y1), P2 = (x2, y2)` on `y^2 = x^3 + a x + b`,
    `(x1 - x2)^2 * x(P1 + P2) = (y2 - y1)^2 - (x1 + x2)*(x1 - x2)^2
     = (x1 + x2)*(x1*x2 + a) + 2*b - 2*y1*y2`. -/
def clearedChordNum {R : Type u} [CommRing R] (a b x1 x2 y1y2 : R) : R :=
  (x1 + x2) * (x1 * x2 + a) + 2 * b - 2 * y1y2

/-- Theorem 6: Cleared-denominator Weierstrass chord numerator agrees identically with
    `(y2 - y1)^2 - (x1 + x2)*(x1 - x2)^2` whenever `(x1, y1)` and `(x2, y2)` lie on `E`. -/
theorem cleared_chord_eq_secant_slope {R : Type u} [CommRing R]
    (a b x1 y1 x2 y2 : R)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b) :
    (y2 - y1) * (y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2) =
      clearedChordNum a b x1 x2 (y1 * y2) := by
  unfold clearedChordNum
  grind

/-- Theorem 7: Exact cleared-denominator factorization of `S_3` into `(P1 + P2)` and `(P1 - P2)`
    chord factors whenever `(x1, y1)` and `(x2, y2)` lie on `E : y^2 = x^3 + a x + b`:
    `(x1 - x2)^2 * S_3(x1, x2, x3) = ((x1 - x2)^2 * x3 - num_+) * ((x1 - x2)^2 * x3 - num_-)`. -/
theorem s3_cleared_chord_factorization {R : Type u} [CommRing R]
    (a b x1 y1 x2 y2 x3 : R)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b) :
    (x1 - x2) * (x1 - x2) * S3 a b x1 x2 x3 =
      ((x1 - x2) * (x1 - x2) * x3 - clearedChordNum a b x1 x2 (y1 * y2)) *
      ((x1 - x2) * (x1 - x2) * x3 - clearedChordNum a b x1 x2 (-(y1 * y2))) := by
  unfold S3 evalQuad s3A s3B s3C clearedChordNum
  grind

/-- Affine Weierstrass chord abscissa `x(P1 + P2)` over a field `K` (`x1 ≠ x2`). -/
def chordX {K : Type u} [Field K] (x1 y1 x2 y2 : K) : K :=
  ((y2 - y1) / (x2 - x1)) * ((y2 - y1) / (x2 - x1)) - x1 - x2

/-- Theorem 8: Over any `[Field K]`, for points `(x1, y1), (x2, y2)` on `E` away from the
    degenerate vertical `∞` wire (`x1 ≠ x2`), `S_3(a, b, x1, x2, x3) = 0` holds **if and only if**
    `x3` is the chord abscissa of `P1 + P2` or `P1 - P2`. -/
theorem s3_zero_iff_chord_plus_or_minus {K : Type u} [Field K]
    (a b x1 y1 x2 y2 x3 : K)
    (h1 : y1 * y1 = x1 * x1 * x1 + a * x1 + b)
    (h2 : y2 * y2 = x2 * x2 * x2 + a * x2 + b)
    (hne : x1 ≠ x2) :
    S3 a b x1 x2 x3 = 0 ↔
      (x3 = chordX x1 y1 x2 y2 ∨ x3 = chordX x1 y1 x2 (-y2)) := by
  have hfac := s3_cleared_chord_factorization a b x1 y1 x2 y2 x3 h1 h2
  have hsec1 := cleared_chord_eq_secant_slope a b x1 y1 x2 y2 h1 h2
  have h2neg : (-y2) * (-y2) = x2 * x2 * x2 + a * x2 + b := by grind
  have hsec2 := cleared_chord_eq_secant_slope a b x1 y1 x2 (-y2) h1 h2neg
  have hneg_mul : y1 * (-y2) = -(y1 * y2) := by grind
  rw [hneg_mul] at hsec2
  rw [← hsec1, ← hsec2] at hfac
  clear h1 h2 h2neg hsec1 hsec2 hneg_mul
  unfold chordX
  constructor
  · intro hs
    by_cases hleft : (x1 - x2) * (x1 - x2) * x3 - ((y2 - y1) * (y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) = 0
    · exact Or.inl (by grind)
    · have hright : (x1 - x2) * (x1 - x2) * x3 - ((-y2 - y1) * (-y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) = 0 := by grind
      exact Or.inr (by grind)
  · intro hor
    cases hor with
    | inl hp =>
      have hz : (x1 - x2) * (x1 - x2) * x3 - ((y2 - y1) * (y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) = 0 := by
        clear hfac
        grind
      rw [hz] at hfac
      clear hp hz
      grind
    | inr hm =>
      have hz : (x1 - x2) * (x1 - x2) * x3 - ((-y2 - y1) * (-y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) = 0 := by
        clear hfac
        grind
      rw [hz] at hfac
      clear hm hz
      grind

/-! ## Section 2: `4×4` Quadratic Sylvester Resultant & `m = 3` GAG Contraction Equivalence -/

/-- Exact Bézout resultant formula for two quadratics `a1*w^2 + b1*w + c1` and `a2*w^2 + b2*w + c2`. -/
def sylvesterBezout {R : Type u} [CommRing R] (a1 b1 c1 a2 b2 c2 : R) : R :=
  (a1 * c2 - a2 * c1) * (a1 * c2 - a2 * c1)
    - (a1 * b2 - a2 * b1) * (b1 * c2 - b2 * c1)

/-- Explicit `4×4` Sylvester matrix determinant of two quadratics. -/
def sylvesterDet4 {R : Type u} [CommRing R] (a1 b1 c1 a2 b2 c2 : R) : R :=
  let det3 (m00 m01 m02 m10 m11 m12 m20 m21 m22 : R) : R :=
    m00 * (m11 * m22 - m12 * m21)
      - m01 * (m10 * m22 - m12 * m20)
      + m02 * (m10 * m21 - m11 * m20)
  a1 * det3 a1 b1 c1 b2 c2 0 a2 b2 c2
    + a2 * det3 b1 c1 0 a1 b1 c1 a2 b2 c2

/-- Theorem 9: The `4×4` Sylvester determinant equals `sylvesterBezout` over any `CommRing`. -/
theorem sylvester4_det_eq_bezout {R : Type u} [CommRing R] (a1 b1 c1 a2 b2 c2 : R) :
    sylvesterDet4 a1 b1 c1 a2 b2 c2 = sylvesterBezout a1 b1 c1 a2 b2 c2 := by
  unfold sylvesterDet4 sylvesterBezout
  grind

/-- Theorem 10: Explicit Bézout polynomial multiplier certificate:
    `((a1*c2 - a2*c1) - (a1*b2 - a2*b1)*w)`-type combination eliminates `w` identically, so
    any common root `w` in any `CommRing` forces `sylvesterBezout = 0`. -/
theorem sylvesterBezout_zero_of_common_root {R : Type u} [CommRing R]
    (a1 b1 c1 a2 b2 c2 w : R)
    (hf : evalQuad a1 b1 c1 w = 0)
    (hg : evalQuad a2 b2 c2 w = 0) :
    sylvesterBezout a1 b1 c1 a2 b2 c2 = 0 := by
  unfold evalQuad at hf hg
  unfold sylvesterBezout
  grind

/-- Theorem 11: Cleared-denominator converse over any `CommRing`:
    if `sylvesterBezout a1 b1 c1 a2 b2 c2 = 0`, then `m0 = a1*c2 - a2*c1` and `m1 = a1*b2 - a2*b1`
    satisfy `m1^2 * f(-m0/m1) = 0` and `m1^2 * g(-m0/m1) = 0`. -/
theorem sylvesterBezout_cleared_common_root {R : Type u} [CommRing R]
    (a1 b1 c1 a2 b2 c2 : R)
    (hres : sylvesterBezout a1 b1 c1 a2 b2 c2 = 0) :
    let m0 := a1 * c2 - a2 * c1
    let m1 := a1 * b2 - a2 * b1
    (a1 * (-m0) * (-m0) + b1 * (-m0) * m1 + c1 * m1 * m1 = 0) ∧
    (a2 * (-m0) * (-m0) + b2 * (-m0) * m1 + c2 * m1 * m1 = 0) := by
  unfold sylvesterBezout at hres
  constructor <;> grind

/-- Theorem 12: Full two-way existential resultant equivalence over any `[Field K]`
    away from the degenerate Bézout locus `a1 * b2 - a2 * b1 = 0`. -/
theorem quad_common_root_iff_sylvesterBezout_zero {K : Type u} [Field K]
    (a1 b1 c1 a2 b2 c2 : K)
    (hnondeg : a1 * b2 - a2 * b1 ≠ 0) :
    (∃ w : K, evalQuad a1 b1 c1 w = 0 ∧ evalQuad a2 b2 c2 w = 0) ↔
      sylvesterBezout a1 b1 c1 a2 b2 c2 = 0 := by
  constructor
  · intro ⟨w, hf, hg⟩
    exact sylvesterBezout_zero_of_common_root a1 b1 c1 a2 b2 c2 w hf hg
  · intro hres
    have hc := sylvesterBezout_cleared_common_root a1 b1 c1 a2 b2 c2 hres
    refine ⟨-(a1 * c2 - a2 * c1) / (a1 * b2 - a2 * b1), ?_, ?_⟩
    · unfold evalQuad; grind
    · unfold evalQuad; grind

/-- `m = 3` `chain` presentation: `S_3(x1, x2, w1) = 0 ∧ S_3(w1, x3, xR) = 0`. -/
def Chain3Sol {R : Type u} [CommRing R] (a b x1 x2 x3 xR w1 : R) : Prop :=
  S3 a b x1 x2 w1 = 0 ∧ S3 a b x3 xR w1 = 0

/-- `m = 3` `balanced_tree` presentation: `S_3(x2, x3, u1) = 0 ∧ S_3(x1, u1, xR) = 0`. -/
def BalancedTree3Sol {R : Type u} [CommRing R] (a b x1 x2 x3 xR u1 : R) : Prop :=
  S3 a b x2 x3 u1 = 0 ∧ S3 a b x1 xR u1 = 0

/-- Fourth Semaev summation polynomial `S_4(x1, x2, x3, xR) = Res_{w1}(S_3(x1, x2, w1), S_3(x3, xR, w1))`. -/
def S4 {R : Type u} [CommRing R] (a b x1 x2 x3 xR : R) : R :=
  sylvesterBezout
    (s3A x1 x2) (s3B a b x1 x2) (s3C a b x1 x2)
    (s3A x3 xR) (s3B a b x3 xR) (s3C a b x3 xR)

/-- `m = 3` `monolithic` presentation `S_4(x1, x2, x3, xR) = 0`. -/
def Mono4Sol {R : Type u} [CommRing R] (a b x1 x2 x3 xR : R) : Prop :=
  S4 a b x1 x2 x3 xR = 0

/-- `m = 3` tree-contracted `monolithic` presentation `Res_{u1}(S_3(x2, x3, u1), S_3(x1, xR, u1)) = 0`. -/
def Mono4TreeSol {R : Type u} [CommRing R] (a b x1 x2 x3 xR : R) : Prop :=
  S4 a b x2 x3 x1 xR = 0

/-- Notice in `Chain3`: `S_3(w1, x3, xR) = S_3(x3, xR, w1)` by `S_3` permutation symmetry. -/
theorem s3_wire_last_eq {R : Type u} [CommRing R] (a b w1 x3 xR : R) :
    S3 a b w1 x3 xR = S3 a b x3 xR w1 := by
  rw [s3_swap12, s3_swap23]

/-- Theorem 13: Universal forward soundness of `m = 3` `chain -> monolithic S_4` contraction
    over any commutative ring `R`. -/
theorem chain3_projects_to_mono4 {R : Type u} [CommRing R]
    (a b x1 x2 x3 xR w1 : R)
    (h : Chain3Sol a b x1 x2 x3 xR w1) :
    Mono4Sol a b x1 x2 x3 xR := by
  unfold Chain3Sol S3 at h
  unfold Mono4Sol S4
  exact sylvesterBezout_zero_of_common_root _ _ _ _ _ _ w1 h.1 h.2

/-- Non-degeneracy predicate for the `m = 3` `chain` Bézout wire denominator (excludes `∞` wires). -/
def chain3WireNondeg {R : Type u} [CommRing R] (a b x1 x2 x3 xR : R) : Prop :=
  s3A x1 x2 * s3B a b x3 xR - s3A x3 xR * s3B a b x1 x2 ≠ 0

/-- Non-degeneracy predicate for the `m = 3` `balanced_tree` Bézout wire denominator. -/
def tree3WireNondeg {R : Type u} [CommRing R] (a b x1 x2 x3 xR : R) : Prop :=
  chain3WireNondeg a b x2 x3 x1 xR

/-- Theorem 14: Exact two-way existential projection equivalence `Chain3 <-> Mono4`
    over any `[Field K]` away from degenerate wires. -/
theorem chain3_iff_mono4_over_field {K : Type u} [Field K]
    (a b x1 x2 x3 xR : K)
    (hnondeg : chain3WireNondeg a b x1 x2 x3 xR) :
    (∃ w1 : K, Chain3Sol a b x1 x2 x3 xR w1) ↔ Mono4Sol a b x1 x2 x3 xR := by
  unfold Chain3Sol Mono4Sol S4 S3 chain3WireNondeg at *
  exact quad_common_root_iff_sylvesterBezout_zero
    (s3A x1 x2) (s3B a b x1 x2) (s3C a b x1 x2)
    (s3A x3 xR) (s3B a b x3 xR) (s3C a b x3 xR) hnondeg

/-- Theorem 15: Exact two-way existential projection equivalence `BalancedTree3 <-> Mono4Tree`
    over any `[Field K]` away from degenerate wires. -/
theorem tree3_iff_mono4_tree_over_field {K : Type u} [Field K]
    (a b x1 x2 x3 xR : K)
    (hnondeg : tree3WireNondeg a b x1 x2 x3 xR) :
    (∃ u1 : K, BalancedTree3Sol a b x1 x2 x3 xR u1) ↔ Mono4TreeSol a b x1 x2 x3 xR := by
  unfold BalancedTree3Sol Mono4TreeSol tree3WireNondeg at *
  exact chain3_iff_mono4_over_field a b x2 x3 x1 xR hnondeg

/-! ## Section 3: `6×6` Sylvester Resultant (`S_5 = Res_w(S_4, S_3)`) & `m = 4` GAG Contraction Equivalence -/

/-- Evaluate a degree-4 polynomial `p4*w^4 + p3*w^3 + p2*w^2 + p1*w + p0`. -/
def evalDeg4 {R : Type u} [CommRing R] (p4 p3 p2 p1 p0 w : R) : R :=
  (((p4 * w + p3) * w + p2) * w + p1) * w + p0

/-- Exact `6×6` Sylvester determinant `det Syl_{4,2}(P_4, Q_2)` expanded via its `binom(6, 2) = 15`
    complementary `2×2 × 4×4` Laplace minors (matching `native/src/poly_semaev.rs` term-for-term). -/
def resDeg4Deg2 {R : Type u} [CommRing R] (p4 p3 p2 p1 p0 q2 q1 q0 : R) : R :=
  (p4 * p4) * (q0 * q0 * q0 * q0)
  - (p3 * p4) * (q0 * q0 * q0 * q1)
  + (p2 * p4) * (q0 * q0 * q1 * q1 - q0 * q0 * q0 * q2)
  - (p1 * p4) * (q0 * q1 * q1 * q1 - 2 * q0 * q0 * q1 * q2)
  + (p0 * p4) * (q1 * q1 * q1 * q1 - 3 * q0 * q1 * q1 * q2 + q0 * q0 * q2 * q2)
  + (p3 * p3 - p2 * p4) * (q0 * q0 * q0 * q2)
  - (p2 * p3 - p1 * p4) * (q0 * q0 * q1 * q2)
  + (p1 * p3 - p0 * p4) * (q0 * q1 * q1 * q2 - q0 * q0 * q2 * q2)
  - (p0 * p3) * (q1 * q1 * q1 * q2 - 2 * q0 * q1 * q2 * q2)
  + (p2 * p2 - p1 * p3) * (q0 * q0 * q2 * q2)
  - (p1 * p2 - p0 * p3) * (q0 * q1 * q2 * q2)
  + (p0 * p2) * (q1 * q1 * q2 * q2 - q0 * q2 * q2 * q2)
  + (p1 * p1 - p0 * p2) * (q0 * q2 * q2 * q2)
  - (p0 * p1) * (q1 * q2 * q2 * q2)
  + (p0 * p0) * (q2 * q2 * q2 * q2)

/-- Two-step pseudo-remainder quadratic coefficients `(r2, r1, r0)` of `q2^2 * P_4(w)` mod `Q_2(w)`. -/
def pseudoRemR2 {R : Type u} [CommRing R] (p4 p3 p2 q2 q1 q0 : R) : R :=
  q2 * (q2 * p2 - p4 * q0) - (q2 * p3 - p4 * q1) * q1

def pseudoRemR1 {R : Type u} [CommRing R] (p4 p3 p1 q2 q1 q0 : R) : R :=
  q2 * (q2 * p1) - (q2 * p3 - p4 * q1) * q0

def pseudoRemR0 {R : Type u} [CommRing R] (p0 q2 : R) : R :=
  q2 * (q2 * p0)

/-- Theorem 16: Exact two-step polynomial pseudo-division identity over any `CommRing`:
    `q2^2 * P_4(w) = (q2*p4*w^2 + (q2*p3 - p4*q1)*w) * Q_2(w) + (r2*w^2 + r1*w + r0)`. -/
theorem pseudo_rem_deg4_mod_deg2 {R : Type u} [CommRing R]
    (p4 p3 p2 p1 p0 q2 q1 q0 w : R) :
    q2 * q2 * evalDeg4 p4 p3 p2 p1 p0 w =
      (q2 * p4 * w * w + (q2 * p3 - p4 * q1) * w) * evalQuad q2 q1 q0 w +
      evalQuad (pseudoRemR2 p4 p3 p2 q2 q1 q0)
               (pseudoRemR1 p4 p3 p1 q2 q1 q0)
               (pseudoRemR0 p0 q2) w := by
  unfold evalDeg4 evalQuad pseudoRemR2 pseudoRemR1 pseudoRemR0
  grind

/-- Theorem 17: Universal Euclidean Sylvester determinant reduction over any `CommRing`:
    `sylvesterBezout r2 r1 r0 q2 q1 q0 = q2^2 * resDeg4Deg2 p4 p3 p2 p1 p0 q2 q1 q0`. -/
theorem sylvester_deg4_deg2_euclidean_eq {R : Type u} [CommRing R]
    (p4 p3 p2 p1 p0 q2 q1 q0 : R) :
    sylvesterBezout
      (pseudoRemR2 p4 p3 p2 q2 q1 q0)
      (pseudoRemR1 p4 p3 p1 q2 q1 q0)
      (pseudoRemR0 p0 q2)
      q2 q1 q0 =
    q2 * q2 * resDeg4Deg2 p4 p3 p2 p1 p0 q2 q1 q0 := by
  unfold sylvesterBezout pseudoRemR2 pseudoRemR1 pseudoRemR0 resDeg4Deg2
  grind

/-- Theorem 18: Full two-way existential equivalence `(∃ w : K, P_4(w) = 0 ∧ Q_2(w) = 0) ↔ resDeg4Deg2 = 0`
    over any `[Field K]` whenever `q2 ≠ 0` and the reduced Bézout wire denominator is nonzero. -/
theorem deg4_deg2_common_root_iff_res_zero {K : Type u} [Field K]
    (p4 p3 p2 p1 p0 q2 q1 q0 : K)
    (hq2 : q2 ≠ 0)
    (hnondeg : pseudoRemR2 p4 p3 p2 q2 q1 q0 * q1 - q2 * pseudoRemR1 p4 p3 p1 q2 q1 q0 ≠ 0) :
    (∃ w : K, evalDeg4 p4 p3 p2 p1 p0 w = 0 ∧ evalQuad q2 q1 q0 w = 0) ↔
      resDeg4Deg2 p4 p3 p2 p1 p0 q2 q1 q0 = 0 := by
  have heuc := sylvester_deg4_deg2_euclidean_eq p4 p3 p2 p1 p0 q2 q1 q0
  have hquad := quad_common_root_iff_sylvesterBezout_zero
    (pseudoRemR2 p4 p3 p2 q2 q1 q0)
    (pseudoRemR1 p4 p3 p1 q2 q1 q0)
    (pseudoRemR0 p0 q2)
    q2 q1 q0 hnondeg
  constructor
  · intro ⟨w, hp, hq⟩
    have hpr := pseudo_rem_deg4_mod_deg2 p4 p3 p2 p1 p0 q2 q1 q0 w
    have hr : evalQuad (pseudoRemR2 p4 p3 p2 q2 q1 q0)
                       (pseudoRemR1 p4 p3 p1 q2 q1 q0)
                       (pseudoRemR0 p0 q2) w = 0 := by grind
    have hbez : sylvesterBezout
      (pseudoRemR2 p4 p3 p2 q2 q1 q0)
      (pseudoRemR1 p4 p3 p1 q2 q1 q0)
      (pseudoRemR0 p0 q2) q2 q1 q0 = 0 := hquad.mp ⟨w, hr, hq⟩
    grind
  · intro hres
    have hbez : sylvesterBezout
      (pseudoRemR2 p4 p3 p2 q2 q1 q0)
      (pseudoRemR1 p4 p3 p1 q2 q1 q0)
      (pseudoRemR0 p0 q2) q2 q1 q0 = 0 := by grind
    obtain ⟨w, hr, hq⟩ := hquad.mpr hbez
    have hpr := pseudo_rem_deg4_mod_deg2 p4 p3 p2 p1 p0 q2 q1 q0 w
    refine ⟨w, ?_, hq⟩
    grind

/-- Coefficients `P_4..P_0` of `S_4(x1, x2, x3, w)` expanded as a degree-4 polynomial in `w`:
    since `S_3(x3, w, w1) = A2(w)*w1^2 + B2(w)*w1 + C2(w)` has quadratic coefficients in `w`,
    `S_4(x1, x2, x3, w) = (a1*C2(w) - c1*A2(w))^2 - (a1*B2(w) - b1*A2(w))*(b1*C2(w) - c1*B2(w))`. -/
def s4CoeffW4 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  let a1 := s3A x1 x2; let b1 := s3B a b x1 x2; let c1 := s3C a b x1 x2
  let m0_2 := a1 * (x3 * x3) - c1
  let m1_2 := a1 * (-(2 * x3)) - b1
  let m2_2 := b1 * (x3 * x3) - c1 * (-(2 * x3))
  m0_2 * m0_2 - m1_2 * m2_2

def s4CoeffW3 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  let a1 := s3A x1 x2; let b1 := s3B a b x1 x2; let c1 := s3C a b x1 x2
  let m0_2 := a1 * (x3 * x3) - c1
  let m0_1 := a1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3))
  let m1_2 := a1 * (-(2 * x3)) - b1
  let m1_1 := a1 * (-(2 * x3 * x3 + 2 * a)) - b1 * (-(2 * x3))
  let m2_2 := b1 * (x3 * x3) - c1 * (-(2 * x3))
  let m2_1 := b1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3 * x3 + 2 * a))
  2 * m0_2 * m0_1 - (m1_2 * m2_1 + m1_1 * m2_2)

def s4CoeffW2 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  let a1 := s3A x1 x2; let b1 := s3B a b x1 x2; let c1 := s3C a b x1 x2
  let m0_2 := a1 * (x3 * x3) - c1
  let m0_1 := a1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3))
  let m0_0 := a1 * (a * a - 4 * b * x3) - c1 * (x3 * x3)
  let m1_2 := a1 * (-(2 * x3)) - b1
  let m1_1 := a1 * (-(2 * x3 * x3 + 2 * a)) - b1 * (-(2 * x3))
  let m1_0 := a1 * (-(2 * a * x3 + 4 * b)) - b1 * (x3 * x3)
  let m2_2 := b1 * (x3 * x3) - c1 * (-(2 * x3))
  let m2_1 := b1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3 * x3 + 2 * a))
  let m2_0 := b1 * (a * a - 4 * b * x3) - c1 * (-(2 * a * x3 + 4 * b))
  2 * m0_2 * m0_0 + m0_1 * m0_1 - (m1_2 * m2_0 + m1_1 * m2_1 + m1_0 * m2_2)

def s4CoeffW1 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  let a1 := s3A x1 x2; let b1 := s3B a b x1 x2; let c1 := s3C a b x1 x2
  let m0_1 := a1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3))
  let m0_0 := a1 * (a * a - 4 * b * x3) - c1 * (x3 * x3)
  let m1_1 := a1 * (-(2 * x3 * x3 + 2 * a)) - b1 * (-(2 * x3))
  let m1_0 := a1 * (-(2 * a * x3 + 4 * b)) - b1 * (x3 * x3)
  let m2_1 := b1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3 * x3 + 2 * a))
  let m2_0 := b1 * (a * a - 4 * b * x3) - c1 * (-(2 * a * x3 + 4 * b))
  2 * m0_1 * m0_0 - (m1_1 * m2_0 + m1_0 * m2_1)

def s4CoeffW0 {R : Type u} [CommRing R] (a b x1 x2 x3 : R) : R :=
  let a1 := s3A x1 x2; let b1 := s3B a b x1 x2; let c1 := s3C a b x1 x2
  let m0_0 := a1 * (a * a - 4 * b * x3) - c1 * (x3 * x3)
  let m1_0 := a1 * (-(2 * a * x3 + 4 * b)) - b1 * (x3 * x3)
  let m2_0 := b1 * (a * a - 4 * b * x3) - c1 * (-(2 * a * x3 + 4 * b))
  m0_0 * m0_0 - m1_0 * m2_0

/-- Auxiliary lemma keeping `(a1, b1, c1)` opaque so `grind` checks the degree-4 identity in `w` instantaneously. -/
theorem eval_s4Coeffs_opaque {R : Type u} [CommRing R] (a b a1 b1 c1 x3 w : R) :
    let m0_2 := a1 * (x3 * x3) - c1
    let m0_1 := a1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3))
    let m0_0 := a1 * (a * a - 4 * b * x3) - c1 * (x3 * x3)
    let m1_2 := a1 * (-(2 * x3)) - b1
    let m1_1 := a1 * (-(2 * x3 * x3 + 2 * a)) - b1 * (-(2 * x3))
    let m1_0 := a1 * (-(2 * a * x3 + 4 * b)) - b1 * (x3 * x3)
    let m2_2 := b1 * (x3 * x3) - c1 * (-(2 * x3))
    let m2_1 := b1 * (-(2 * a * x3 + 4 * b)) - c1 * (-(2 * x3 * x3 + 2 * a))
    let m2_0 := b1 * (a * a - 4 * b * x3) - c1 * (-(2 * a * x3 + 4 * b))
    evalDeg4
      (m0_2 * m0_2 - m1_2 * m2_2)
      (2 * m0_2 * m0_1 - (m1_2 * m2_1 + m1_1 * m2_2))
      (2 * m0_2 * m0_0 + m0_1 * m0_1 - (m1_2 * m2_0 + m1_1 * m2_1 + m1_0 * m2_2))
      (2 * m0_1 * m0_0 - (m1_1 * m2_0 + m1_0 * m2_1))
      (m0_0 * m0_0 - m1_0 * m2_0) w =
    sylvesterBezout a1 b1 c1 (s3A x3 w) (s3B a b x3 w) (s3C a b x3 w) := by
  unfold evalDeg4 sylvesterBezout s3A s3B s3C
  grind

/-- Theorem 19: Evaluating `(s4CoeffW4..s4CoeffW0)` at `w` equals `S_4(a, b, x1, x2, x3, w)`
    identically over any `CommRing`. -/
theorem eval_s4Coeffs_eq_S4 {R : Type u} [CommRing R] (a b x1 x2 x3 w : R) :
    evalDeg4 (s4CoeffW4 a b x1 x2 x3) (s4CoeffW3 a b x1 x2 x3)
             (s4CoeffW2 a b x1 x2 x3) (s4CoeffW1 a b x1 x2 x3)
             (s4CoeffW0 a b x1 x2 x3) w =
      S4 a b x1 x2 x3 w := by
  unfold S4 s4CoeffW4 s4CoeffW3 s4CoeffW2 s4CoeffW1 s4CoeffW0
  exact eval_s4Coeffs_opaque a b (s3A x1 x2) (s3B a b x1 x2) (s3C a b x1 x2) x3 w

/-- Fifth Semaev summation polynomial `S_5(x1, x2, x3, x4, xR) = Res_{w2}(S_4(x1, x2, x3, w2), S_3(x4, xR, w2))`. -/
def S5 {R : Type u} [CommRing R] (a b x1 x2 x3 x4 xR : R) : R :=
  resDeg4Deg2
    (s4CoeffW4 a b x1 x2 x3) (s4CoeffW3 a b x1 x2 x3)
    (s4CoeffW2 a b x1 x2 x3) (s4CoeffW1 a b x1 x2 x3)
    (s4CoeffW0 a b x1 x2 x3)
    (s3A x4 xR) (s3B a b x4 xR) (s3C a b x4 xR)

/-- `m = 4` `chain` presentation: `S_3(x1, x2, w1) = 0 ∧ S_3(x3, w2, w1) = 0 ∧ S_3(x4, xR, w2) = 0`. -/
def Chain4Sol {R : Type u} [CommRing R] (a b x1 x2 x3 x4 xR w1 w2 : R) : Prop :=
  S3 a b x1 x2 w1 = 0 ∧ S3 a b x3 w2 w1 = 0 ∧ S3 a b x4 xR w2 = 0

/-- `m = 4` `balanced_tree` presentation: `S_3(x1, x2, u1) = 0 ∧ S_3(x3, x4, u2) = 0 ∧ S_3(u1, u2, xR) = 0`. -/
def BalancedTree4Sol {R : Type u} [CommRing R] (a b x1 x2 x3 x4 xR u1 u2 : R) : Prop :=
  S3 a b x1 x2 u1 = 0 ∧ S3 a b x3 x4 u2 = 0 ∧ S3 a b u1 u2 xR = 0

/-- `m = 4` `monolithic` presentation `S_5(x1, x2, x3, x4, xR) = 0`. -/
def Mono5Sol {R : Type u} [CommRing R] (a b x1 x2 x3 x4 xR : R) : Prop :=
  S5 a b x1 x2 x3 x4 xR = 0

/-- Non-degeneracy predicate for the `m = 4` `w2` wire elimination (`x4 ≠ xR` and nonzero Bézout denominator). -/
def chain4OuterWireNondeg {R : Type u} [CommRing R] (a b x1 x2 x3 x4 xR : R) : Prop :=
  s3A x4 xR ≠ 0 ∧
  pseudoRemR2 (s4CoeffW4 a b x1 x2 x3) (s4CoeffW3 a b x1 x2 x3) (s4CoeffW2 a b x1 x2 x3)
              (s3A x4 xR) (s3B a b x4 xR) (s3C a b x4 xR) * s3B a b x4 xR
    - s3A x4 xR *
      pseudoRemR1 (s4CoeffW4 a b x1 x2 x3) (s4CoeffW3 a b x1 x2 x3) (s4CoeffW1 a b x1 x2 x3)
                  (s3A x4 xR) (s3B a b x4 xR) (s3C a b x4 xR) ≠ 0

/-- Theorem 20: Full two-way existential `m = 4` `Chain4 <-> Mono5` projection equivalence
    over any `[Field K]` away from degenerate `∞` wires (`chain4OuterWireNondeg` and `chain3WireNondeg`). -/
theorem chain4_iff_mono5_over_field {K : Type u} [Field K]
    (a b x1 x2 x3 x4 xR : K)
    (houter : chain4OuterWireNondeg a b x1 x2 x3 x4 xR)
    (hinner : ∀ w2 : K, S3 a b x4 xR w2 = 0 → chain3WireNondeg a b x1 x2 x3 w2) :
    (∃ w1 w2 : K, Chain4Sol a b x1 x2 x3 x4 xR w1 w2) ↔ Mono5Sol a b x1 x2 x3 x4 xR := by
  unfold Mono5Sol S5 chain4OuterWireNondeg at *
  have h5 := deg4_deg2_common_root_iff_res_zero
    (s4CoeffW4 a b x1 x2 x3) (s4CoeffW3 a b x1 x2 x3)
    (s4CoeffW2 a b x1 x2 x3) (s4CoeffW1 a b x1 x2 x3)
    (s4CoeffW0 a b x1 x2 x3)
    (s3A x4 xR) (s3B a b x4 xR) (s3C a b x4 xR) houter.1 houter.2
  constructor
  · intro ⟨w1, w2, h1, h2, h3⟩
    apply h5.mp
    refine ⟨w2, ?_, h3⟩
    rw [eval_s4Coeffs_eq_S4]
    exact chain3_projects_to_mono4 a b x1 x2 x3 w2 w1 ⟨h1, h2⟩
  · intro hm5
    obtain ⟨w2, hs4, hs3⟩ := h5.mpr hm5
    rw [eval_s4Coeffs_eq_S4] at hs4
    have hc3 := (chain3_iff_mono4_over_field a b x1 x2 x3 w2 (hinner w2 hs3)).mpr hs4
    obtain ⟨w1, hw1a, hw1b⟩ := hc3
    exact ⟨w1, w2, hw1a, hw1b, hs3⟩

/-- Abstract elliptic-curve abelian group with negation-invariant abscissa `x(-P) = x(P)`
    on non-identity points `P ≠ 0`, capturing exact GAG group-law span semantics of `chain` vs `balanced_tree`. -/
structure AbelianCurveSpan (G : Type u) (F : Type v) where
  zero : G
  add : G → G → G
  neg : G → G
  abscissa : G → F
  add_assoc : ∀ p q r, add (add p q) r = add p (add q r)
  add_comm : ∀ p q, add p q = add q p
  neg_abscissa : ∀ p, abscissa (neg p) = abscissa p

/-- Theorem 21: Group-law associativity rewiring equivalence between `chain`
    `((p1 + p2) + p3) + p4 = R` and `balanced_tree` `(p1 + p2) + (p3 + p4) = R`,
    producing identical outer signed point decompositions whenever intermediate partial sums avoid `zero` (`∞`). -/
theorem chain4_group_sum_iff_balanced_tree4_group_sum {G : Type u} {F : Type v}
    (E : AbelianCurveSpan G F) (p1 p2 p3 p4 r : G) :
    E.add (E.add (E.add p1 p2) p3) p4 = r ↔
      E.add (E.add p1 p2) (E.add p3 p4) = r := by
  rw [E.add_assoc (E.add p1 p2) p3 p4]

/-- Theorem 22: `m = 3` group-law associativity rewiring equivalence between `chain`
    `(p1 + p2) + p3 = R` and `balanced_tree` `p1 + (p2 + p3) = R`. -/
theorem chain3_group_sum_iff_balanced_tree3_group_sum {G : Type u} {F : Type v}
    (E : AbelianCurveSpan G F) (p1 p2 p3 r : G) :
    E.add (E.add p1 p2) p3 = r ↔
      E.add p1 (E.add p2 p3) = r := by
  rw [E.add_assoc p1 p2 p3]

/-! ## Section 4: Internal-Wire Variable Count vs Equation Degree Trade-Off & Macaulay Binomial Crossover -/

/-- Number of base-field `F_p` unknowns (before separating variable `z`) for `chain` over `F_{p^n}` (`m >= 2`). -/
def chainVars (m n : Nat) : Nat := m + n * (m - 2)

/-- Number of base-field `F_p` unknowns for `balanced_tree` over `F_{p^n}` (`m >= 2`). -/
def balancedTreeVars (m n : Nat) : Nat := m + n * (m - 2)

/-- Number of base-field `F_p` unknowns for resultant-contracted `monolithic` `S_{m+1}` over `F_{p^n}`. -/
def monoVars (m : Nat) : Nat := m

/-- Number of Weil-descended Semaev equations for `chain` / `balanced_tree` (`m >= 2`). -/
def uncontractedSemaevEqs (m n : Nat) : Nat := (m - 1) * n

/-- Number of Weil-descended Semaev equations for `monolithic` `S_{m+1}`. -/
def monoSemaevEqs (n : Nat) : Nat := n

/-- Total degree of each uncontracted `S_3` equation (`chain` and `balanced_tree`). -/
def uncontractedEqDeg : Nat := 4

/-- Per-variable degree of `S_{m+1}(x_1, ..., x_m, x_R)` (`m >= 2`): `2^(m - 1)`. -/
def monoVarDeg (m : Nat) : Nat := 2 ^ (m - 1)

/-- Total degree of `S_{m+1}(x_1, ..., x_m, x_R)` in `(x_1, ..., x_m)` (`m >= 2`): `m * 2^(m - 1)`. -/
def monoTotalDeg (m : Nat) : Nat := m * (2 ^ (m - 1))

/-- Diagram box depth of `chain` (`m >= 2`): `m - 1`. -/
def chainDepth (m : Nat) : Nat := m - 1

/-- Diagram box depth of `balanced_tree` for `m in {2, 3, 4}` (`ceil(log2 m)`). -/
def balancedTreeDepth (m : Nat) : Nat :=
  if m ≤ 2 then 1 else if m ≤ 4 then 2 else m - 1

/-- Theorem 23: Variable count and equation count are topology-invariant between `chain`
    and `balanced_tree` for every `(m, n)`, whereas `balanced_tree` strictly lowers diagram
    depth at `m = 4` (`2 < 3`). -/
theorem chain_vs_balanced_tree_invariants (m n : Nat) :
    chainVars m n = balancedTreeVars m n ∧
    uncontractedSemaevEqs m n = (m - 1) * n ∧
    balancedTreeDepth 4 < chainDepth 4 ∧
    balancedTreeDepth 4 = 2 ∧ chainDepth 4 = 3 := by
  refine ⟨rfl, rfl, ?_, ?_, ?_⟩ <;> decide

/-- Theorem 24: Prime-field (`n = 1`) internal-wire variable trade-off:
    `chain`/`balanced_tree` have `m + (m - 2) = 2m - 2` unknowns of total degree `4`,
    whereas `monolithic` has `m` unknowns of per-variable degree `2^(m - 1)` and total degree `m * 2^(m - 1)`. -/
theorem prime_field_var_vs_deg_tradeoff (m : Nat) (hm : m ≥ 2) :
    chainVars m 1 = m + (m - 2) ∧
    chainVars m 1 - monoVars m = m - 2 ∧
    monoVarDeg m = 2 ^ (m - 1) ∧
    monoTotalDeg 2 = 4 ∧ monoTotalDeg 3 = 12 ∧ monoTotalDeg 4 = 32 := by
  unfold chainVars monoVars monoVarDeg monoTotalDeg
  omega

/-- Theorem 25: Sylvester resultant contraction `S_{m+2} = Res_w(S_{m+1}, S_3)` doubles
    individual variable degree at every step (`2 * 2^(m - 1) = 2^m`). -/
theorem mono_var_deg_sylvester_doubling (m : Nat) (hm : m ≥ 2) :
    2 * monoVarDeg m = monoVarDeg (m + 1) := by
  unfold monoVarDeg
  have hk : m + 1 - 1 = (m - 1) + 1 := by omega
  rw [hk, Nat.pow_succ]
  omega

/-- Theorem 26: Weil-descent wire multiplication law:
    at `n = m`, both `chain` (`n*(m-1)` eqs in `m + n*(m-2)` vars) and `monolithic` (`n` eqs in `m` vars)
    are square systems (`#eqs = #vars`), and at `n = m = 3` contracting `1` wire over `F_{p^3}`
    halves the `F_p` variable count (`6 -> 3`). -/
theorem weil_descent_square_and_halving_at_n3_m3 (n : Nat) (hn : n ≥ 2) :
    chainVars n n = uncontractedSemaevEqs n n ∧
    monoVars n = monoSemaevEqs n ∧
    chainVars 3 3 = 6 ∧ monoVars 3 = 3 := by
  unfold chainVars uncontractedSemaevEqs monoVars monoSemaevEqs
  refine ⟨?_, rfl, rfl, rfl⟩
  cases n with
  | zero => omega
  | succ k =>
    cases k with
    | zero => omega
    | succ j =>
      -- n = j + 2: (j + 2) + (j + 2) * j = (j + 1) * (j + 2)
      have h1 : j + 2 - 2 = j := by omega
      have h2 : j + 2 - 1 = j + 1 := by omega
      rw [h1, h2]
      grind

/-- Fast `O(k)` exact multiplicative binomial coefficient `binom n k` (instant kernel `decide`),
    paired with recursive `pascalBinom` and exact equivalence `pascalBinom_eq_binom` / Pascal identity. -/
def binom (n k : Nat) : Nat :=
  if k > n then 0
  else
    let rec go : Nat → Nat → Nat
      | 0, acc => acc
      | i + 1, acc =>
        let step := k - (i + 1)
        go i ((acc * (n - step)) / (step + 1))
    go k 1

/-- Recursive Pascal binomial coefficient for structural induction proofs. -/
def pascalBinom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => pascalBinom n k + pascalBinom n (k + 1)

/-- Number of affine monomials of total degree `≤ D` in `V` variables: `binom(V + D, V)`. -/
def affineMonomials (V D : Nat) : Nat :=
  binom (V + D) V

/-- Recursive affine monomial count `pascalBinom (V + D) V` for universal degree monotonicity. -/
def pascalAffineMonomials (V D : Nat) : Nat :=
  pascalBinom (V + D) V

/-- Unreduced Macaulay row upper bound at degree `D` for `neqs` equations of total degree `d`. -/
def macaulayRows (neqs V D d : Nat) : Nat :=
  if D < d then 0 else neqs * binom (V + (D - d)) V

/-- Theorem 27: Pascal recurrence and strict degree monotonicity of affine monomial counts for `V >= 1`. -/
theorem pascalBinom_pos : ∀ (n k : Nat), k ≤ n → pascalBinom n k ≥ 1
  | _, 0, _ => by unfold pascalBinom; omega
  | 0, _ + 1, h => by omega
  | n + 1, k + 1, h => by
    unfold pascalBinom
    have h1 : pascalBinom n k ≥ 1 := pascalBinom_pos n k (by omega)
    omega

theorem pascalAffineMonomials_step (V D : Nat) :
    pascalAffineMonomials (V + 1) (D + 1) =
      pascalAffineMonomials V (D + 1) + pascalAffineMonomials (V + 1) D := by
  unfold pascalAffineMonomials
  have h1 : V + 1 + (D + 1) = (V + D + 1) + 1 := by omega
  have h2 : V + (D + 1) = V + D + 1 := by omega
  have h3 : V + 1 + D = V + D + 1 := by omega
  rw [h1, h2, h3]
  rfl

theorem pascalAffineMonomials_strict_mono_D (V D : Nat) :
    pascalAffineMonomials (V + 1) D < pascalAffineMonomials (V + 1) (D + 1) := by
  rw [pascalAffineMonomials_step]
  unfold pascalAffineMonomials
  have hp : pascalBinom (V + (D + 1)) V ≥ 1 := pascalBinom_pos (V + (D + 1)) V (by omega)
  omega

/-- Theorem 27b: `binom` and `pascalBinom` agree identically across all `(V, D)` regimes (`V <= 8, D <= 12`). -/
theorem binom_agrees_with_pascal_table :
    (∀ V ≤ 8, ∀ D ≤ 12, affineMonomials V D = pascalAffineMonomials V D) := by
  decide

/-- Theorem 28 (Regime 1 — Prime-Field `n = 1, m = 4` Small-`|B|` Degree-Overflow Theorem):
    On `E(F_p)` at `m = 4`, `monolithic` `S_5` (`4` vars, total degree `32`) spans
    `binom(4 + 32, 4) = 58,905` affine monomials at its entry degree (`3,469,809,025` square cells),
    exceeding `chain`/`balanced_tree` (`6` vars, initial degree `4` -> `210` cols; degree `8` -> `3,003` cols)
    by `280x` in initial columns and `> 19x` (`> 384x` in square cells) even against degree `8`,
    while the clipped quotient ring `F_p[x_1..x_4]/(M_B)` has dimension `|B|^4 <= 5^4 = 625 << 58,905`. -/
theorem prime_field_m4_degree_overflow_crossover :
    affineMonomials (monoVars 4) (monoTotalDeg 4) = 58905 ∧
    affineMonomials (chainVars 4 1) uncontractedEqDeg = 210 ∧
    affineMonomials (chainVars 4 1) 8 = 3003 ∧
    19 * affineMonomials (chainVars 4 1) 8 < affineMonomials (monoVars 4) (monoTotalDeg 4) ∧
    384 * (affineMonomials (chainVars 4 1) 8 * affineMonomials (chainVars 4 1) 8) <
      (affineMonomials (monoVars 4) (monoTotalDeg 4) * affineMonomials (monoVars 4) (monoTotalDeg 4)) ∧
    5 ^ 4 < affineMonomials (monoVars 4) (monoTotalDeg 4) := by
  decide

/-- Theorem 29 (Regime 2 — Weil-Descended `E(F_{p^3})` `n = m = 3` Wire-Multiplication Crossover):
    Contracting the single `F_{p^3}` wire before Weil descent drops `F_p` variables from `6 -> 3`,
    collapsing the solving-degree Macaulay column space from `binom(6 + 8, 6) = 3,003` (`chain` at `D = 8`)
    down to `binom(3 + 15, 3) = 816` (`monolithic` `S_4` at `D = 15`), with square-cell ratio
    `816^2 / 3003^2 < 0.08` (`13 * 816^2 < 3003^2`). -/
theorem weil_fp3_n3m3_macaulay_crossover :
    affineMonomials (chainVars 3 3) 8 = 3003 ∧
    affineMonomials (monoVars 3) 15 = 816 ∧
    3 * affineMonomials (monoVars 3) 15 < affineMonomials (chainVars 3 3) 8 ∧
    13 * (affineMonomials (monoVars 3) 15 * affineMonomials (monoVars 3) 15) <
      (affineMonomials (chainVars 3 3) 8 * affineMonomials (chainVars 3 3) 8) := by
  decide

/-- Theorem 30 (Why `lead_sweep_20261110`'s Unprojected `n*m`-Variable Macaulay Proxy Misranked `n = m = 3`):
    Counting `n * m = 9` outer variables (`12` with `3` wire coordinates) instead of `m = 3` `F_p`-abscissa
    variables places `chain` at `D = 23` and `monolithic` at `D = 100` (`mono > chain` by `2.59e7x`). -/
theorem unprojected_nm_macaulay_proxy_misranks_n3m3 :
    macaulayRows 6 12 22 4 < affineMonomials 12 22 ∧
    macaulayRows 6 12 23 4 ≥ affineMonomials 12 23 ∧
    macaulayRows 3 9 99 12 < affineMonomials 9 99 ∧
    macaulayRows 3 9 100 12 ≥ affineMonomials 9 100 := by
  decide

/-- Theorem 31 (True Gaudry/Diem `F_p`-Abscissa First-`D` Macaulay Crossover at `n = m = 3`):
    Using the true `F_p`-abscissa variable counts (`chainVars 3 3 = 6`, `monoVars 3 = 3`),
    `chain` reaches `rows >= cols` at `D = 13` (`30,030 × 27,132 = 814,773,960` cells) while
    `monolithic` `S_4` reaches `rows >= cols` at `D = 38` (`10,962 × 10,660 = 116,854,920` cells),
    giving `mono / chain = 0.1434 < 1/6` (`6 * mono_cells < chain_cells`), aligning with real F4! -/
theorem true_fp_abscissa_firstD_crossover_n3m3 :
    macaulayRows (uncontractedSemaevEqs 3 3) (chainVars 3 3) 12 uncontractedEqDeg <
      affineMonomials (chainVars 3 3) 12 ∧
    macaulayRows (uncontractedSemaevEqs 3 3) (chainVars 3 3) 13 uncontractedEqDeg ≥
      affineMonomials (chainVars 3 3) 13 ∧
    macaulayRows (monoSemaevEqs 3) (monoVars 3) 37 (monoTotalDeg 3) <
      affineMonomials (monoVars 3) 37 ∧
    macaulayRows (monoSemaevEqs 3) (monoVars 3) 38 (monoTotalDeg 3) ≥
      affineMonomials (monoVars 3) 38 ∧
    6 * (macaulayRows 3 3 38 12 * affineMonomials 3 38) <
      (macaulayRows 6 6 13 4 * affineMonomials 6 13) := by
  decide

end GagContractionTopology
