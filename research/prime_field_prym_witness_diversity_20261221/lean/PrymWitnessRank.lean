/-
  PrymWitnessRank.lean — Core Lean 4.34.1 (zero external dependencies, 0 sorry)
  Formalizes for study `PRYM-WITNESS-RELATION-DIVERSITY-20261221`:
  (1) Bielliptic / (2,2)-glued genus-2 curve cover projections `phi_1 : C -> E_1`,
      `phi_2 : C -> E_2` (via reciprocal chart `(1/X, Y/X^3)`), Klein-four deck
      involutions `iota_1(X, Y) = (-X, Y)` and `iota_2_deck(X, Y) = (-X, -Y)`
      acting as `+1` on their target elliptic quotient and `-1` on the complementary
      elliptic quotient, palindromic reciprocal symmetry `(1/X, Y/X^3)`, and exact
      denominator-cleared balanced Mumford degree-(2+2 -> 2) polynomial division.
  (2) Involution-pair rank-deficiency & individual-atom non-identifiability theorem:
      for any `m x (2k)` relation matrix `A` over a commutative ring `R` whose rows
      lie in the anti-invariant Prym subspace `A[r, 2i] + A[r, 2i+1] = 0` (or dually
      the invariant subspace `A[r, 2i] - A[r, 2i+1] = 0`) for all `i < k`:
      - `A` annihilates `k` linearly independent `2`-sparse kernel vectors
        `e_{2i} + e_{2i+1}` (resp. `e_{2i} - e_{2i+1}`),
      - `A z` factors through the `k`-dimensional folded quotient `R^k` (`rank(A) <= k`),
      - adding arbitrary pair perturbations `delta_i (e_{2i} + e_{2i+1})` leaves
        `A z` unchanged across arbitrarily many million witness rows `m`, making
        individual unfolded atom logarithms `z_{2i}` information-theoretically
        unidentifiable.
-/

namespace PrymWitnessRank

universe u
open Lean.Grind

/-! ### Part 1: Bielliptic & `(2,2)`-Glued Genus-2 Algebraic Projections & Involutions -/

/-- Affine point `(X, Y)` on the bielliptic / `(2,2)`-glued genus-2 curve
    `C : Y^2 = a6 X^6 + a4 X^4 + a2 X^2 + a0`. -/
def OnBiellipticG2 {R : Type u} [CommRing R] (a6 a4 a2 a0 X Y : R) : Prop :=
  Y * Y = a6 * (X * X * X * X * X * X) + a4 * (X * X * X * X) + a2 * (X * X) + a0

/-- Affine point `(u, v)` on the first elliptic quotient
    `E_1 : v^2 = a6 u^3 + a4 u^2 + a2 u + a0`. -/
def OnEllipticE1 {R : Type u} [CommRing R] (a6 a4 a2 a0 u v : R) : Prop :=
  v * v = a6 * (u * u * u) + a4 * (u * u) + a2 * u + a0

/-- Affine point `(z, w)` on the Prym elliptic quotient
    `E_2 : w^2 = a0 z^3 + a2 z^2 + a4 z + a6`. -/
def OnEllipticE2 {R : Type u} [CommRing R] (a6 a4 a2 a0 z w : R) : Prop :=
  w * w = a0 * (z * z * z) + a2 * (z * z) + a4 * z + a6

/-- First degree-2 elliptic projection `phi_1(X, Y) = (X^2, Y)`. -/
def phi1 {R : Type u} [CommRing R] (X Y : R) : R × R :=
  (X * X, Y)

/-- Second degree-2 Prym elliptic projection `phi_2(X, Y) = (1/X^2, Y/X^3)`
    expressed away from `X = 0` via an explicit inverse `X_inv` (`X * X_inv = 1`). -/
def phi2 {R : Type u} [CommRing R] (X_inv Y : R) : R × R :=
  (X_inv * X_inv, Y * (X_inv * X_inv * X_inv))

/-- Reciprocal birational chart `(X, Y) |-> (1/X, Y/X^3)` onto the reciprocal sextic. -/
def reciprocalChart {R : Type u} [CommRing R] (X_inv Y : R) : R × R :=
  (X_inv, Y * (X_inv * X_inv * X_inv))

/-- First bielliptic deck involution `iota_1(X, Y) = (-X, Y)`. -/
def iota1 {R : Type u} [CommRing R] (X Y : R) : R × R :=
  (-X, Y)

/-- Complementary bielliptic deck involution `iota_2_deck(X, Y) = (-X, -Y)`. -/
def iota2Deck {R : Type u} [CommRing R] (X Y : R) : R × R :=
  (-X, -Y)

/-- Elliptic curve Weierstrass negation `(u, v) |-> (u, -v)`. -/
def ecNeg {R : Type u} [CommRing R] (P : R × R) : R × R :=
  (P.1, -P.2)

/-- `phi_1(X, Y) = (X^2, Y)` maps `C` onto `E_1`. -/
theorem phi1_maps_to_E1 {R : Type u} [CommRing R]
    (a6 a4 a2 a0 X Y : R) (hC : OnBiellipticG2 a6 a4 a2 a0 X Y) :
    OnEllipticE1 a6 a4 a2 a0 (phi1 X Y).1 (phi1 X Y).2 := by
  unfold OnBiellipticG2 at hC
  unfold OnEllipticE1 phi1
  dsimp
  grind

/-- The reciprocal chart `(1/X, Y/X^3)` maps `C(a6, a4, a2, a0)` onto the reciprocal
    genus-2 curve `C(a0, a2, a4, a6)`. -/
theorem reciprocal_chart_maps_to_C_rec {R : Type u} [CommRing R]
    (a6 a4 a2 a0 X X_inv Y : R)
    (hC : OnBiellipticG2 a6 a4 a2 a0 X Y)
    (hInv : X * X_inv = 1) :
    OnBiellipticG2 a0 a2 a4 a6 (reciprocalChart X_inv Y).1 (reciprocalChart X_inv Y).2 := by
  unfold OnBiellipticG2 at hC ⊢
  unfold reciprocalChart
  dsimp
  grind

/-- `phi_2(X, Y) = (1/X^2, Y/X^3)` maps `C \ {X = 0}` onto the Prym elliptic curve `E_2`. -/
theorem phi2_maps_to_E2 {R : Type u} [CommRing R]
    (a6 a4 a2 a0 X X_inv Y : R)
    (hC : OnBiellipticG2 a6 a4 a2 a0 X Y)
    (hInv : X * X_inv = 1) :
    OnEllipticE2 a6 a4 a2 a0 (phi2 X_inv Y).1 (phi2 X_inv Y).2 := by
  unfold OnBiellipticG2 at hC
  unfold OnEllipticE2 phi2
  dsimp
  grind

/-- `iota_1(X, Y) = (-X, Y)` is an involution preserving `C`, acting as `+1` on `E_1`
    and `-1` (elliptic negation) on `E_2`. -/
theorem iota1_projection_action {R : Type u} [CommRing R]
    (a6 a4 a2 a0 X X_inv Y : R)
    (hC : OnBiellipticG2 a6 a4 a2 a0 X Y) :
    OnBiellipticG2 a6 a4 a2 a0 (iota1 X Y).1 (iota1 X Y).2 ∧
    iota1 (iota1 X Y).1 (iota1 X Y).2 = (X, Y) ∧
    phi1 (iota1 X Y).1 (iota1 X Y).2 = phi1 X Y ∧
    phi2 (-X_inv) (iota1 X Y).2 = ecNeg (phi2 X_inv Y) := by
  unfold OnBiellipticG2 at hC ⊢
  unfold iota1 phi1 phi2 ecNeg
  refine ⟨?_, ?_, ?_, ?_⟩
  · dsimp; grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind

/-- `iota_2_deck(X, Y) = (-X, -Y)` is an involution preserving `C`, acting as `+1` on `E_2`
    and `-1` (elliptic negation) on `E_1`. -/
theorem iota2_deck_projection_action {R : Type u} [CommRing R]
    (a6 a4 a2 a0 X X_inv Y : R)
    (hC : OnBiellipticG2 a6 a4 a2 a0 X Y) :
    OnBiellipticG2 a6 a4 a2 a0 (iota2Deck X Y).1 (iota2Deck X Y).2 ∧
    iota2Deck (iota2Deck X Y).1 (iota2Deck X Y).2 = (X, Y) ∧
    phi2 (-X_inv) (iota2Deck X Y).2 = phi2 X_inv Y ∧
    phi1 (iota2Deck X Y).1 (iota2Deck X Y).2 = ecNeg (phi1 X Y) := by
  unfold OnBiellipticG2 at hC ⊢
  unfold iota2Deck phi1 phi2 ecNeg
  refine ⟨?_, ?_, ?_, ?_⟩
  · dsimp; grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind

/-- On palindromic bielliptic covers (`a6 = a0`, `a4 = a2`), the reciprocal map
    `iota_2(X, Y) = (1/X, Y/X^3)` is an involution preserving `C` and swapping `phi_1 <-> phi_2`. -/
theorem palindromic_reciprocal_involution {R : Type u} [CommRing R]
    (a6 a4 X X_inv Y : R)
    (hC : OnBiellipticG2 a6 a4 a4 a6 X Y)
    (hInv : X * X_inv = 1) :
    OnBiellipticG2 a6 a4 a4 a6 (reciprocalChart X_inv Y).1 (reciprocalChart X_inv Y).2 ∧
    reciprocalChart X (reciprocalChart X_inv Y).2 = (X, Y) ∧
    phi1 (reciprocalChart X_inv Y).1 (reciprocalChart X_inv Y).2 = phi2 X_inv Y ∧
    phi2 X (reciprocalChart X_inv Y).2 = phi1 X Y := by
  unfold OnBiellipticG2 at hC ⊢
  unfold reciprocalChart phi1 phi2
  refine ⟨?_, ?_, ?_, ?_⟩
  · dsimp; grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind
  · ext <;> dsimp <;> grind

/-- Exact denominator-cleared projective balanced Mumford reduction identity for
    `phi_1^*(S_1) + phi_2^*(R_j)` over any `CommRing R`: whenever `(s1, y1)` lies on `E_1`
    (`y1^2 = a6 s1^3 + a4 s1^2 + a2 s1 + a0`) and `(1/s2, k3/s2)` lies on `E_2`
    (`k3^2 * s2 = a6 s2^3 + a4 s2^2 + a2 s2 + a0`, where `k3 = w * s2`),
    the 0-inversion cubic numerator `V_num(X) = k3 X^3 - y1 X^2 - k3 s1 X + y1 s2` satisfies
    `(s2 - s1)^2 F_6(X) - V_num(X)^2 = (X^2 - s1)(X^2 - s2)(u2 X^2 + u1 X + u0)`. -/
theorem projective_balanced_mumford_division {R : Type u} [CommRing R]
    (a6 a4 a2 a0 s1 y1 s2 k3 X : R)
    (hE1 : y1 * y1 = a6 * (s1 * s1 * s1) + a4 * (s1 * s1) + a2 * s1 + a0)
    (hE2 : k3 * k3 * s2 = a6 * (s2 * s2 * s2) + a4 * (s2 * s2) + a2 * s2 + a0) :
    let ds := s2 - s1
    let Vnum := k3 * (X * X * X) - y1 * (X * X) - k3 * s1 * X + y1 * s2
    let u2 := a6 * (ds * ds) - k3 * k3
    let u1 := 2 * k3 * y1
    let u0 := a4 * (ds * ds) - y1 * y1 + 2 * (k3 * k3) * s1 + (s1 + s2) * u2
    (ds * ds) * (a6 * (X * X * X * X * X * X) + a4 * (X * X * X * X) + a2 * (X * X) + a0) - Vnum * Vnum =
      (X * X - s1) * (X * X - s2) * (u2 * (X * X) + u1 * X + u0) := by
  dsimp only
  grind


/-! ### Part 2: Involution-Pair Rank Deficiency & Atom-Log Non-Identifiability -/

/-- Sum over `Fin n`: `sum_{j < n} f(j)`. -/
def finSum {R : Type u} [CommRing R] : (n : Nat) → (Fin n → R) → R
  | 0, _ => 0
  | n + 1, f => finSum n (fun j => f ⟨j.val, Nat.lt_succ_of_lt j.isLt⟩) + f ⟨n, Nat.lt_succ_self n⟩

/-- Sum of an identically zero function over `Fin n` is `0`. -/
theorem finSum_zero {R : Type u} [CommRing R] (n : Nat) :
    finSum n (fun (_ : Fin n) => (0 : R)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [finSum, ih]
    grind

/-- Pointwise equality implies equal `finSum`. -/
theorem finSum_congr {R : Type u} [CommRing R] {n : Nat} {f g : Fin n → R}
    (h : ∀ j : Fin n, f j = g j) : finSum n f = finSum n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [finSum]
    rw [ih (fun j => h ⟨j.val, Nat.lt_succ_of_lt j.isLt⟩), h ⟨n, Nat.lt_succ_self n⟩]

/-- Linearity of `finSum` over pointwise addition. -/
theorem finSum_add {R : Type u} [CommRing R] (n : Nat) (f g : Fin n → R) :
    finSum n (fun j => f j + g j) = finSum n f + finSum n g := by
  induction n with
  | zero => simp [finSum]; grind
  | succ n ih =>
    simp only [finSum, ih]
    grind

/-- Pairwise grouping identity: a sum over `2 * k` indices equals the sum over `k`
    adjacent involution pairs `(2 * i, 2 * i + 1)`. -/
theorem finSum_pairs {R : Type u} [CommRing R] (k : Nat) (f : Fin (2 * k) → R) :
    finSum (2 * k) f =
      finSum k (fun i =>
        f ⟨2 * i.val, by omega⟩ + f ⟨2 * i.val + 1, by omega⟩) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have h2 : 2 * (k + 1) = (2 * k + 1) + 1 := by omega
    -- Unfold `finSum (2 * (k + 1))` twice without heterogeneous cast headaches:
    have step2 :
        ∀ (m : Nat) (hm : m = 2 * k) (g : Fin (m + 2) → R),
          finSum (m + 2) g =
            finSum m (fun j => g ⟨j.val, by omega⟩) +
              (g ⟨m, by omega⟩ + g ⟨m + 1, by omega⟩) := by
      intro m _ g
      simp only [finSum]
      grind
    have hEq : 2 * (k + 1) = 2 * k + 2 := by omega
    rcases hEq with _
    -- Rewrite via explicit recursion on `k`:
    change finSum (2 * k + 2) f = _
    rw [step2 (2 * k) rfl f]
    rw [ih (fun j => f ⟨j.val, by omega⟩)]
    simp only [finSum]

/-- Standard dot product of length-`n` vectors over `R`. -/
def dotVec {R : Type u} [CommRing R] (n : Nat) (u v : Fin n → R) : R :=
  finSum n (fun j => u j * v j)

/-- Matrix-vector product `(A z)_r = sum_{j < n} A_{r, j} z_j`. -/
def mulMatVec {R : Type u} [CommRing R] {m n : Nat}
    (A : Fin m → Fin n → R) (z : Fin n → R) : Fin m → R :=
  fun r => dotVec n (A r) z

/-- Anti-invariant Prym relation matrix: every row `r` satisfies
    `A[r, 2i] + A[r, 2i + 1] = 0` for every involution orbit `i < k`. -/
def IsAntiInvariantPrymMatrix {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) : Prop :=
  ∀ (r : Fin m) (i : Fin k),
    A r ⟨2 * i.val, by omega⟩ + A r ⟨2 * i.val + 1, by omega⟩ = 0

/-- Invariant orbit relation matrix: every row `r` satisfies
    `A[r, 2i] - A[r, 2i + 1] = 0` for every involution orbit `i < k`. -/
def IsInvariantPairMatrix {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) : Prop :=
  ∀ (r : Fin m) (i : Fin k),
    A r ⟨2 * i.val, by omega⟩ - A r ⟨2 * i.val + 1, by omega⟩ = 0

/-- The `i`-th `2`-sparse parity kernel vector `e_{2i} + e_{2i+1}` in `R^{2k}`. -/
def pairSumBasis {R : Type u} [CommRing R] (k : Nat) (i : Fin k) : Fin (2 * k) → R :=
  fun j =>
    if j.val = 2 * i.val ∨ j.val = 2 * i.val + 1 then 1 else 0

/-- The `i`-th `2`-sparse difference kernel vector `e_{2i} - e_{2i+1}` in `R^{2k}`. -/
def pairDiffBasis {R : Type u} [CommRing R] (k : Nat) (i : Fin k) : Fin (2 * k) → R :=
  fun j =>
    if j.val = 2 * i.val then 1
    else if j.val = 2 * i.val + 1 then -1
    else 0

/-- Folded `k`-dimensional quotient projection `foldAnti(z)_i = z_{2i} - z_{2i+1}`
    (or half-difference; without dividing by 2, `A[r, 2i] * (z_{2i} - z_{2i+1})`). -/
def foldPairDiff {R : Type u} [CommRing R] {k : Nat} (z : Fin (2 * k) → R) : Fin k → R :=
  fun i => z ⟨2 * i.val, by omega⟩ - z ⟨2 * i.val + 1, by omega⟩

/-- Folded `k`-column matrix `A_folded[r, i] = A[r, 2i]`. -/
def foldedMatrix {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) : Fin m → Fin k → R :=
  fun r i => A r ⟨2 * i.val, by omega⟩

/-- **Exact Factorization Through `R^k` (`rank(A) <= k = |B| / 2`):**
    Every anti-invariant `m x (2k)` Prym matrix `A` satisfies `A z = A_folded (foldPairDiff z)`,
    proving that `A : R^{2k} -> R^m` factors through the `k`-dimensional space `R^k`
    regardless of the number of witness rows `m`. -/
theorem anti_invariant_factors_through_half_dim {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) (hA : IsAntiInvariantPrymMatrix A)
    (z : Fin (2 * k) → R) (r : Fin m) :
    mulMatVec A z r = mulMatVec (foldedMatrix A) (foldPairDiff z) r := by
  unfold mulMatVec dotVec
  rw [finSum_pairs k (fun j => A r j * z j)]
  apply finSum_congr
  intro i
  have hri := hA r i
  unfold foldedMatrix foldPairDiff
  grind

/-- **Kernel Annihilation Theorem (Anti-Invariant Prym Case):**
    Every anti-invariant Prym matrix `A` annihilates all `k` `2`-sparse vectors
    `e_{2i} + e_{2i+1}` (`i = 0..k-1`) across every row `r < m`. -/
theorem anti_invariant_annihilates_pairSumBasis {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) (hA : IsAntiInvariantPrymMatrix A)
    (i : Fin k) (r : Fin m) :
    mulMatVec A (pairSumBasis k i) r = 0 := by
  rw [anti_invariant_factors_through_half_dim A hA (pairSumBasis k i) r]
  unfold mulMatVec dotVec
  have hZero : ∀ t : Fin k, foldedMatrix A r t * foldPairDiff (pairSumBasis k i) t = 0 := by
    intro t
    unfold foldPairDiff pairSumBasis
    dsimp
    by_cases ht : t.val = i.val
    · have h1 : 2 * t.val = 2 * i.val := by omega
      simp [h1]
      grind
    · have h1 : ¬(2 * t.val = 2 * i.val ∨ 2 * t.val = 2 * i.val + 1) := by omega
      simp [h1]
      grind
  rw [finSum_congr hZero, finSum_zero]

/-- **Kernel Annihilation Theorem (Dual Invariant Pair Case):**
    Every invariant pair matrix `A` (`A[r, 2i] - A[r, 2i+1] = 0`) annihilates all `k`
    `2`-sparse difference vectors `e_{2i} - e_{2i+1}` (`i = 0..k-1`). -/
theorem invariant_annihilates_pairDiffBasis {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) (hA : IsInvariantPairMatrix A)
    (i : Fin k) (r : Fin m) :
    mulMatVec A (pairDiffBasis k i) r = 0 := by
  unfold mulMatVec dotVec
  rw [finSum_pairs k (fun j => A r j * pairDiffBasis k i j)]
  have hZero :
      ∀ t : Fin k,
        A r ⟨2 * t.val, by omega⟩ * pairDiffBasis k i ⟨2 * t.val, by omega⟩ +
          A r ⟨2 * t.val + 1, by omega⟩ * pairDiffBasis k i ⟨2 * t.val + 1, by omega⟩ = 0 := by
    intro t
    have hrt := hA r t
    unfold pairDiffBasis
    dsimp
    by_cases ht : t.val = i.val
    · have h1 : 2 * t.val = 2 * i.val := by omega
      simp [h1]
      grind
    · have h1 : ¬(2 * t.val = 2 * i.val) := by omega
      have h2 : ¬(2 * t.val = 2 * i.val + 1) := by omega
      have h3 : ¬(2 * t.val + 1 = 2 * i.val) := by omega
      simp [h1, h2, h3]
      grind
  rw [finSum_congr hZero, finSum_zero]

/-- Linear combination `sum_{t < k} c_t B_t` in `R^{2k}` evaluated at coordinate `j`. -/
def linCombVec {R : Type u} [CommRing R] (k : Nat)
    (c : Fin k → R) (B : Fin k → Fin (2 * k) → R) : Fin (2 * k) → R :=
  fun j => finSum k (fun t => c t * B t j)

/-- Helper lemma: summing `g` over `Fin k` where `g t = 0` for all `t != i` yields `g i`. -/
theorem finSum_eq_single {R : Type u} [CommRing R] :
    ∀ (k : Nat) (i : Fin k) (g : Fin k → R),
      (∀ t : Fin k, t.val ≠ i.val → g t = 0) →
      finSum k g = g i
  | 0, i, _, _ => Fin.elim0 i
  | k + 1, i, g, hZero => by
    simp only [finSum]
    by_cases hi : i.val = k
    · have hSub : finSum k (fun j => g ⟨j.val, Nat.lt_succ_of_lt j.isLt⟩) = 0 := by
        rw [finSum_congr (g := fun _ => (0 : R))]
        · exact finSum_zero k
        · intro j
          have hjLt : j.val < k := j.isLt
          exact hZero ⟨j.val, Nat.lt_succ_of_lt hjLt⟩ (by dsimp; omega)
      rw [hSub]
      have hIdx : (⟨k, Nat.lt_succ_self k⟩ : Fin (k + 1)) = i := by
        ext; exact hi.symm
      rw [hIdx]
      grind
    · have hiFull : i.val < k + 1 := i.isLt
      have hiLt : i.val < k := by omega
      have hLast : g ⟨k, Nat.lt_succ_self k⟩ = 0 :=
        hZero ⟨k, Nat.lt_succ_self k⟩ (by dsimp; omega)
      rw [hLast]
      have hRec :=
        finSum_eq_single k ⟨i.val, hiLt⟩
          (fun j => g ⟨j.val, Nat.lt_succ_of_lt j.isLt⟩)
          (fun t ht => hZero ⟨t.val, Nat.lt_succ_of_lt t.isLt⟩ ht)
      rw [hRec]
      have hIdx : (⟨i.val, Nat.lt_succ_of_lt hiLt⟩ : Fin (k + 1)) = i := by
        ext; rfl
      change g ⟨i.val, Nat.lt_succ_of_lt hiLt⟩ + 0 = g i
      rw [hIdx]
      grind

/-- **Linear Independence of the `k` Anti-Invariant Kernel Basis Vectors `{e_{2i} + e_{2i+1}}`:**
    If `sum_{t < k} c_t (e_{2t} + e_{2t+1}) = 0` in `R^{2k}`, then `c_i = 0` for every `i < k`. -/
theorem pairSumBasis_linear_independent {R : Type u} [CommRing R] (k : Nat)
    (c : Fin k → R)
    (hLin : ∀ j : Fin (2 * k), linCombVec k c (pairSumBasis k) j = 0) :
    ∀ i : Fin k, c i = 0 := by
  intro i
  have hAt := hLin ⟨2 * i.val, by omega⟩
  unfold linCombVec at hAt
  rw [finSum_eq_single k i (fun t => c t * pairSumBasis k t ⟨2 * i.val, by omega⟩)] at hAt
  · unfold pairSumBasis at hAt
    dsimp at hAt
    simp at hAt
    grind
  · intro t ht
    unfold pairSumBasis
    dsimp
    have hNe : ¬(2 * i.val = 2 * t.val ∨ 2 * i.val = 2 * t.val + 1) := by omega
    simp [hNe]
    grind

/-- **Linear Independence of the `k` Invariant Kernel Basis Vectors `{e_{2i} - e_{2i+1}}`:**
    If `sum_{t < k} c_t (e_{2t} - e_{2t+1}) = 0` in `R^{2k}`, then `c_i = 0` for every `i < k`. -/
theorem pairDiffBasis_linear_independent {R : Type u} [CommRing R] (k : Nat)
    (c : Fin k → R)
    (hLin : ∀ j : Fin (2 * k), linCombVec k c (pairDiffBasis k) j = 0) :
    ∀ i : Fin k, c i = 0 := by
  intro i
  have hAt := hLin ⟨2 * i.val, by omega⟩
  unfold linCombVec at hAt
  rw [finSum_eq_single k i (fun t => c t * pairDiffBasis k t ⟨2 * i.val, by omega⟩)] at hAt
  · unfold pairDiffBasis at hAt
    dsimp at hAt
    simp at hAt
    grind
  · intro t ht
    unfold pairDiffBasis
    dsimp
    have hNe1 : ¬(2 * i.val = 2 * t.val) := by omega
    have hNe2 : ¬(2 * i.val = 2 * t.val + 1) := by omega
    simp [hNe1, hNe2]
    grind

/-- Perturb a `2k`-atom logarithm vector `z` along the `k`-dimensional anti-invariant
    kernel subspace by `z'_{2i} = z_{2i} + delta_i`, `z'_{2i+1} = z_{2i+1} + delta_i`. -/
def perturbPairSum {R : Type u} [CommRing R] {k : Nat}
    (z : Fin (2 * k) → R) (delta : Fin k → R) : Fin (2 * k) → R :=
  fun j => z j + linCombVec k delta (pairSumBasis k) j

/-- **Information-Theoretic Non-Identifiability of Individual Unfolded Atom Logarithms:**
    For ANY anti-invariant `m x (2k)` Prym witness matrix `A` (for ANY number of million
    witness rows `m`), ANY atom-logarithm assignment `z`, ANY orbit `i < k`, and ANY
    arbitrary target scalar `target : R`, there exists a perturbed assignment `z'` that
    satisfies **every single linear equation identically** (`A z' = A z`) while taking
    the arbitrary value `z'_{2i} = target`! -/
theorem anti_invariant_atom_log_non_identifiable {R : Type u} [CommRing R] {m k : Nat}
    (A : Fin m → Fin (2 * k) → R) (hA : IsAntiInvariantPrymMatrix A)
    (z : Fin (2 * k) → R) (i : Fin k) (target : R) :
    ∃ z' : Fin (2 * k) → R,
      (∀ r : Fin m, mulMatVec A z' r = mulMatVec A z r) ∧
      z' ⟨2 * i.val, by omega⟩ = target := by
  let delta : Fin k → R := fun t =>
    if t.val = i.val then target - z ⟨2 * i.val, by omega⟩ else 0
  refine ⟨perturbPairSum z delta, ?_, ?_⟩
  · intro r
    rw [anti_invariant_factors_through_half_dim A hA (perturbPairSum z delta) r]
    rw [anti_invariant_factors_through_half_dim A hA z r]
    have hFoldEq : foldPairDiff (perturbPairSum z delta) = foldPairDiff z := by
      funext t
      unfold foldPairDiff perturbPairSum linCombVec
      have hEven :
          finSum k (fun s => delta s * pairSumBasis k s ⟨2 * t.val, by omega⟩) = delta t := by
        rw [finSum_eq_single k t]
        · unfold pairSumBasis; simp; grind
        · intro s hs
          unfold pairSumBasis
          have hNe1 : 2 * t.val ≠ 2 * s.val := by omega
          have hNe2 : 2 * t.val ≠ 2 * s.val + 1 := by omega
          simp [hNe1, hNe2]; grind
      have hOdd :
          finSum k (fun s => delta s * pairSumBasis k s ⟨2 * t.val + 1, by omega⟩) = delta t := by
        rw [finSum_eq_single k t]
        · unfold pairSumBasis; simp; grind
        · intro s hs
          unfold pairSumBasis
          have hNe1 : 2 * t.val + 1 ≠ 2 * s.val := by omega
          have hNe2 : t.val ≠ s.val := by omega
          simp [hNe1, hNe2]; grind
      rw [hEven, hOdd]
      grind
    rw [hFoldEq]
  · unfold perturbPairSum linCombVec
    have hEven :
        finSum k (fun s => delta s * pairSumBasis k s ⟨2 * i.val, by omega⟩) = delta i := by
      rw [finSum_eq_single k i]
      · unfold pairSumBasis; simp; grind
      · intro s hs
        unfold pairSumBasis
        have hNe1 : 2 * i.val ≠ 2 * s.val := by omega
        have hNe2 : 2 * i.val ≠ 2 * s.val + 1 := by omega
        simp [hNe1, hNe2]; grind
    rw [hEven]
    simp [delta]
    grind

end PrymWitnessRank
