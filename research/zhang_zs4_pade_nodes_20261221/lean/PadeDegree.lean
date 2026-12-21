/-
  PadeDegree.lean — Core Lean 4 (zero external dependencies)
  Formalizes polynomial degree bounds and exact uniqueness of (m, k) rational
  Padé and Cauchy–Padé approximants for ZS4-PADE-NODE-DEGREE:
  1. Polynomial evaluation ring homomorphism and explicit degree-bound closure
     under addition, negation, subtraction, and multiplication (`m + k`).
  2. Power-series `(m, k)` Padé uniqueness: if two `(m, k)` rational pairs
     `(P1, Q1)` and `(P2, Q2)` agree with a formal series `S` modulo `t^(m+k+1)`
     (or their cross-product vanishes modulo `t^(m+k+1)`), every coefficient of
     `P1 * Q2 - P2 * Q1` is zero and their evaluations agree everywhere.
  3. Multipoint `(m, k)` Cauchy–Padé uniqueness over any commutative domain:
     via explicit Bézout linear division `P(t) - P(r) = (t - r) Q(t)`, any
     degree-`<= n` polynomial vanishing at `n + 1` pairwise-distinct nodes
     vanishes identically; hence two `(m, k)` rational approximants matching at
     `m + k + 1` distinct points have identically zero cross-product and yield
     identical reconstructed value at `t = 0`.
-/

namespace PadeDegree

open Lean.Grind

/-- Polynomials over `R` represented as ascending coefficient lists `[c0, c1, ..., cd]`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation of a polynomial at `t0 : R`. -/
def polyEval {R : Type u} [CommRing R] : Poly R → R → R
  | [], _ => 0
  | c :: cs, t0 => c + t0 * polyEval cs t0

/-- Coefficient extraction at degree `i`. -/
def polyCoeff {R : Type u} [CommRing R] : Poly R → Nat → R
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, i + 1 => polyCoeff cs i

/-- Pointwise polynomial addition. -/
def polyAdd {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

/-- Polynomial negation. -/
def polyNeg {R : Type u} [CommRing R] : Poly R → Poly R
  | [] => []
  | a :: as => (-a) :: polyNeg as

/-- Polynomial subtraction. -/
def polySub {R : Type u} [CommRing R] (p q : Poly R) : Poly R :=
  polyAdd p (polyNeg q)

/-- Scalar multiplication. -/
def polyScale {R : Type u} [CommRing R] (s : R) : Poly R → Poly R
  | [] => []
  | a :: as => (s * a) :: polyScale s as

/-- Polynomial multiplication. -/
def polyMul {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

/-- Degree bound `deg(p) <= d`, encoded structurally as `p.length <= d + 1`. -/
def DegBound {R : Type u} (p : Poly R) (d : Nat) : Prop :=
  p.length ≤ d + 1

/-- Formal power-series vanishing modulo `t^N`: the first `N` coefficients vanish. -/
def VanishesModT {R : Type u} [CommRing R] (p : Poly R) (N : Nat) : Prop :=
  ∀ i, i < N → polyCoeff p i = 0

/-- Commutative integral-domain cancellation property (`a * b = 0 -> a = 0 \/ b = 0`). -/
def IsDomainCancel (R : Type u) [CommRing R] : Prop :=
  ∀ a b : R, a * b = 0 → a = 0 ∨ b = 0

/-! ### 1. Evaluation homomorphism -/

theorem polyEval_add {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polyAdd p q) t0 = polyEval p t0 + polyEval q t0 := by
  induction p generalizing q with
  | nil =>
    cases q <;> simp [polyAdd, polyEval] <;> grind
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, polyEval]; grind
    | cons b bs =>
      simp only [polyAdd, polyEval, ih bs]
      grind

theorem polyEval_neg {R : Type u} [CommRing R] (p : Poly R) (t0 : R) :
    polyEval (polyNeg p) t0 = -polyEval p t0 := by
  induction p with
  | nil => simp [polyNeg, polyEval]; grind
  | cons a as ih =>
    simp only [polyNeg, polyEval, ih]
    grind

theorem polyEval_sub {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polySub p q) t0 = polyEval p t0 - polyEval q t0 := by
  rw [polySub, polyEval_add, polyEval_neg]
  grind

theorem polyEval_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (t0 : R) :
    polyEval (polyScale s p) t0 = s * polyEval p t0 := by
  induction p with
  | nil => simp [polyScale, polyEval]; grind
  | cons a as ih =>
    simp only [polyScale, polyEval, ih]
    grind

theorem polyEval_mul {R : Type u} [CommRing R] (p q : Poly R) (t0 : R) :
    polyEval (polyMul p q) t0 = polyEval p t0 * polyEval q t0 := by
  induction p with
  | nil => simp [polyMul, polyEval]; grind
  | cons a as ih =>
    simp only [polyMul, polyEval, polyEval_add, polyEval_scale, ih]
    grind

/-! ### 2. Coefficient algebra and explicit degree bounds -/

theorem polyCoeff_add {R : Type u} [CommRing R] (p q : Poly R) (i : Nat) :
    polyCoeff (polyAdd p q) i = polyCoeff p i + polyCoeff q i := by
  induction p generalizing q i with
  | nil =>
    cases q <;> cases i <;> simp [polyAdd, polyCoeff] <;> grind
  | cons a as ih =>
    cases q with
    | nil =>
      cases i <;> simp [polyAdd, polyCoeff] <;> grind
    | cons b bs =>
      cases i with
      | zero => simp [polyAdd, polyCoeff]
      | succ j => simp [polyAdd, polyCoeff, ih bs j]

theorem polyCoeff_neg {R : Type u} [CommRing R] (p : Poly R) (i : Nat) :
    polyCoeff (polyNeg p) i = -polyCoeff p i := by
  induction p generalizing i with
  | nil => cases i <;> simp [polyNeg, polyCoeff] <;> grind
  | cons a as ih =>
    cases i with
    | zero => simp [polyNeg, polyCoeff]
    | succ j => simp [polyNeg, polyCoeff, ih j]

theorem polyCoeff_sub {R : Type u} [CommRing R] (p q : Poly R) (i : Nat) :
    polyCoeff (polySub p q) i = polyCoeff p i - polyCoeff q i := by
  rw [polySub, polyCoeff_add, polyCoeff_neg]
  grind

theorem polyCoeff_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (i : Nat) :
    polyCoeff (polyScale s p) i = s * polyCoeff p i := by
  induction p generalizing i with
  | nil => cases i <;> simp [polyScale, polyCoeff] <;> grind
  | cons a as ih =>
    cases i with
    | zero => simp [polyScale, polyCoeff]
    | succ j => simp [polyScale, polyCoeff, ih j]

theorem polyCoeff_shift {R : Type u} [CommRing R] (p : Poly R) (i : Nat) :
    polyCoeff ((0 : R) :: p) i = match i with | 0 => 0 | j + 1 => polyCoeff p j := by
  cases i <;> rfl

theorem polyCoeff_mul_nil_right {R : Type u} [CommRing R] (p : Poly R) (i : Nat) :
    polyCoeff (polyMul p []) i = 0 := by
  induction p generalizing i with
  | nil => rfl
  | cons a as ih =>
    simp only [polyMul, polyScale, polyAdd]
    cases i with
    | zero => rfl
    | succ j => exact ih j

theorem polyCoeff_mul_cons_right {R : Type u} [CommRing R]
    (p : Poly R) (b : R) (bs : Poly R) (i : Nat) :
    polyCoeff (polyMul p (b :: bs)) i =
      b * polyCoeff p i + polyCoeff ((0 : R) :: polyMul p bs) i := by
  induction p generalizing i with
  | nil =>
    cases i <;> simp [polyMul, polyCoeff] <;> grind
  | cons a as ih =>
    cases i with
    | zero =>
      simp [polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff]
      grind
    | succ j =>
      simp only [polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff]
      have ihj := ih j
      cases j <;> simp [polyCoeff] at ihj ⊢ <;> grind

theorem polyCoeff_mul_comm {R : Type u} [CommRing R] (p q : Poly R) (i : Nat) :
    polyCoeff (polyMul p q) i = polyCoeff (polyMul q p) i := by
  induction q generalizing i with
  | nil =>
    rw [polyCoeff_mul_nil_right]
    rfl
  | cons b bs ih =>
    rw [polyCoeff_mul_cons_right]
    simp only [polyMul, polyCoeff_add, polyCoeff_scale]
    cases i with
    | zero =>
      simp [polyCoeff]
    | succ j =>
      simp only [polyCoeff, ih j]

theorem polyCoeff_mul_add_left {R : Type u} [CommRing R] (A B C : Poly R) (i : Nat) :
    polyCoeff (polyMul (polyAdd A B) C) i =
      polyCoeff (polyMul A C) i + polyCoeff (polyMul B C) i := by
  induction A generalizing B i with
  | nil =>
    cases i <;> simp [polyAdd, polyMul, polyCoeff] <;> grind
  | cons a as ih =>
    cases B with
    | nil =>
      cases i <;> simp [polyAdd, polyMul, polyCoeff] <;> grind
    | cons b bs =>
      cases i with
      | zero =>
        simp [polyAdd, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff]
        grind
      | succ j =>
        simp only [polyAdd, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff, ih bs j]
        grind

theorem polyCoeff_mul_neg_left {R : Type u} [CommRing R] (A C : Poly R) (i : Nat) :
    polyCoeff (polyMul (polyNeg A) C) i = -polyCoeff (polyMul A C) i := by
  induction A generalizing i with
  | nil =>
    cases i <;> simp [polyNeg, polyMul, polyCoeff] <;> grind
  | cons a as ih =>
    cases i with
    | zero =>
      simp [polyNeg, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff]
      grind
    | succ j =>
      simp only [polyNeg, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff, ih j]
      grind

theorem polyCoeff_mul_sub_left {R : Type u} [CommRing R] (A B C : Poly R) (i : Nat) :
    polyCoeff (polyMul (polySub A B) C) i =
      polyCoeff (polyMul A C) i - polyCoeff (polyMul B C) i := by
  rw [polySub, polyCoeff_mul_add_left, polyCoeff_mul_neg_left]
  grind

theorem polyCoeff_mul_scale_left {R : Type u} [CommRing R] (s : R) (A C : Poly R) (i : Nat) :
    polyCoeff (polyMul (polyScale s A) C) i = s * polyCoeff (polyMul A C) i := by
  induction A generalizing i with
  | nil =>
    cases i <;> simp [polyScale, polyMul, polyCoeff] <;> grind
  | cons a as ih =>
    cases i with
    | zero =>
      simp [polyScale, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff]
      grind
    | succ j =>
      simp only [polyScale, polyMul, polyCoeff_add, polyCoeff_scale, polyCoeff, ih j]
      grind

theorem polyCoeff_mul_assoc {R : Type u} [CommRing R] (A B C : Poly R) (i : Nat) :
    polyCoeff (polyMul (polyMul A B) C) i = polyCoeff (polyMul A (polyMul B C)) i := by
  induction A generalizing i with
  | nil => rfl
  | cons a as ih =>
    simp only [polyMul, polyCoeff_mul_add_left, polyCoeff_mul_scale_left, polyCoeff_add,
      polyCoeff_scale]
    cases i with
    | zero =>
      simp only [polyCoeff]
      grind
    | succ j =>
      simp only [polyCoeff, ih j]
      grind

theorem polyCoeff_mul_congr_right {R : Type u} [CommRing R]
    (A B1 B2 : Poly R) (hB : ∀ j, polyCoeff B1 j = polyCoeff B2 j) (i : Nat) :
    polyCoeff (polyMul A B1) i = polyCoeff (polyMul A B2) i := by
  induction A generalizing i with
  | nil => rfl
  | cons a as ih =>
    simp only [polyMul, polyCoeff_add, polyCoeff_scale, hB i]
    cases i with
    | zero =>
      simp only [polyCoeff]
    | succ j =>
      simp only [polyCoeff, ih j]

theorem polyAdd_length_le {R : Type u} [CommRing R] (p q : Poly R) (n : Nat)
    (hp : p.length ≤ n) (hq : q.length ≤ n) :
    (polyAdd p q).length ≤ n := by
  induction p generalizing q n with
  | nil => simpa [polyAdd] using hq
  | cons a as ih =>
    cases q with
    | nil => simpa [polyAdd] using hp
    | cons b bs =>
      cases n with
      | zero => simp at hp
      | succ n' =>
        simp only [List.length_cons, Nat.add_le_add_iff_right] at hp hq
        simp only [polyAdd, List.length_cons, Nat.add_le_add_iff_right]
        exact ih bs n' hp hq

theorem polyNeg_length {R : Type u} [CommRing R] (p : Poly R) :
    (polyNeg p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ as ih => simp [polyNeg, ih]

theorem polyScale_length {R : Type u} [CommRing R] (s : R) (p : Poly R) :
    (polyScale s p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ as ih => simp [polyScale, ih]

theorem degBound_add {R : Type u} [CommRing R] {p q : Poly R} {d : Nat}
    (hp : DegBound p d) (hq : DegBound q d) :
    DegBound (polyAdd p q) d :=
  polyAdd_length_le p q (d + 1) hp hq

theorem degBound_neg {R : Type u} [CommRing R] {p : Poly R} {d : Nat}
    (hp : DegBound p d) :
    DegBound (polyNeg p) d := by
  unfold DegBound at *
  rw [polyNeg_length]
  exact hp

theorem degBound_sub {R : Type u} [CommRing R] {p q : Poly R} {d : Nat}
    (hp : DegBound p d) (hq : DegBound q d) :
    DegBound (polySub p q) d :=
  degBound_add hp (degBound_neg hq)

theorem degBound_mul {R : Type u} [CommRing R] {p q : Poly R} {m k : Nat}
    (hp : DegBound p m) (hq : DegBound q k) :
    DegBound (polyMul p q) (m + k) := by
  unfold DegBound at *
  have hq_len : q.length ≤ k + 1 := hq
  induction p generalizing m with
  | nil =>
    simp [polyMul]
  | cons a as ih =>
    cases m with
    | zero =>
      cases as with
      | nil =>
        simp only [polyMul]
        apply polyAdd_length_le
        · rw [polyScale_length]; omega
        · simp
      | cons _ _ =>
        simp only [List.length_cons] at hp
        omega
    | succ m' =>
      have has : as.length ≤ m' + 1 := by simp at hp; omega
      have ih_step : (polyMul as q).length ≤ m' + k + 1 := ih has
      simp only [polyMul]
      apply polyAdd_length_le
      · rw [polyScale_length]; omega
      · simp only [List.length_cons]
        omega

/-- Cross-product degree bound: for `(m, k)` pairs `(P1, Q1)` and `(P2, Q2)`,
    `deg(P1 * Q2 - P2 * Q1) <= m + k`. -/
theorem crossProduct_degBound {R : Type u} [CommRing R]
    {P1 Q1 P2 Q2 : Poly R} {m k : Nat}
    (hP1 : DegBound P1 m) (hQ1 : DegBound Q1 k)
    (hP2 : DegBound P2 m) (hQ2 : DegBound Q2 k) :
    DegBound (polySub (polyMul P1 Q2) (polyMul P2 Q1)) (m + k) :=
  degBound_sub (degBound_mul hP1 hQ2) (degBound_mul hP2 hQ1)

/-! ### 3. Power-series `(m, k)` Padé uniqueness (`mod t^(m+k+1)`) -/

theorem polyCoeff_eq_zero_of_length_le {R : Type u} [CommRing R] (p : Poly R) (i : Nat)
    (h : p.length ≤ i) : polyCoeff p i = 0 := by
  induction p generalizing i with
  | nil => rfl
  | cons a as ih =>
    cases i with
    | zero => simp at h
    | succ j =>
      simp only [polyCoeff]
      apply ih j
      simp at h
      omega

theorem polyEval_eq_zero_of_all_coeffs_zero {R : Type u} [CommRing R] (p : Poly R)
    (h : ∀ i, polyCoeff p i = 0) (t0 : R) :
    polyEval p t0 = 0 := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    have ha : a = 0 := h 0
    have has : ∀ j, polyCoeff as j = 0 := fun j => h (j + 1)
    simp only [polyEval, ha, ih has]
    grind

/-- Exact polynomial degree-bound series uniqueness lemma:
    a polynomial of degree `<= n` vanishing modulo `t^(n+1)` has all coefficients zero. -/
theorem poly_zero_of_degBound_vanishesModT {R : Type u} [CommRing R]
    {D : Poly R} {n : Nat}
    (hdeg : DegBound D n) (hvan : VanishesModT D (n + 1)) :
    ∀ i, polyCoeff D i = 0 := by
  intro i
  by_cases hi : i < n + 1
  · exact hvan i hi
  · apply polyCoeff_eq_zero_of_length_le
    unfold DegBound at hdeg
    omega

theorem vanishesModT_mul_left {R : Type u} [CommRing R]
    (A B : Poly R) (N : Nat) (hA : VanishesModT A N) :
    VanishesModT (polyMul A B) N := by
  induction A generalizing N with
  | nil =>
    intro i _
    simp [polyMul, polyCoeff]
  | cons a as ih =>
    cases N with
    | zero =>
      intro i hi
      omega
    | succ N' =>
      have ha0 : a = 0 := hA 0 (Nat.zero_lt_succ N')
      have has : VanishesModT as N' := fun j hj => hA (j + 1) (Nat.succ_lt_succ hj)
      have ih_step := ih N' has
      intro i hi
      simp only [polyMul, polyCoeff_add, polyCoeff_scale, ha0]
      cases i with
      | zero =>
        simp [polyCoeff]
        grind
      | succ j =>
        have hj : j < N' := by omega
        have hmul : polyCoeff (polyMul as B) j = 0 := ih_step j hj
        simp only [polyCoeff, hmul]
        grind

theorem vanishesModT_sub {R : Type u} [CommRing R]
    {A B : Poly R} {N : Nat} (hA : VanishesModT A N) (hB : VanishesModT B N) :
    VanishesModT (polySub A B) N := by
  intro i hi
  rw [polyCoeff_sub, hA i hi, hB i hi]
  grind

/-- Power-series `(m, k)` Padé uniqueness theorem (cross-product vanishing mod `t^(m+k+1)`):
    if `(P1, Q1)` and `(P2, Q2)` have degree bounds `(m, k)` and
    `P1 * Q2 - P2 * Q1` vanishes modulo `t^(m + k + 1)`, then every coefficient of
    `P1 * Q2 - P2 * Q1` is zero and `P1(t) * Q2(t) = P2(t) * Q1(t)` for every `t`. -/
theorem pade_series_cross_product_unique {R : Type u} [CommRing R]
    {P1 Q1 P2 Q2 : Poly R} {m k : Nat}
    (hP1 : DegBound P1 m) (hQ1 : DegBound Q1 k)
    (hP2 : DegBound P2 m) (hQ2 : DegBound Q2 k)
    (hmod : VanishesModT (polySub (polyMul P1 Q2) (polyMul P2 Q1)) (m + k + 1)) :
    (∀ i, polyCoeff (polySub (polyMul P1 Q2) (polyMul P2 Q1)) i = 0) ∧
    (∀ t0 : R, polyEval P1 t0 * polyEval Q2 t0 = polyEval P2 t0 * polyEval Q1 t0) := by
  have hdeg := crossProduct_degBound hP1 hQ1 hP2 hQ2
  have hcoeff := poly_zero_of_degBound_vanishesModT hdeg hmod
  refine ⟨hcoeff, ?_⟩
  intro t0
  have hev := polyEval_eq_zero_of_all_coeffs_zero _ hcoeff t0
  rw [polyEval_sub, polyEval_mul, polyEval_mul] at hev
  grind

/-- Power-series `(m, k)` Padé uniqueness from matching a target series `S`:
    if `P1 - S * Q1 ≡ 0 (mod t^(m+k+1))` and `P2 - S * Q2 ≡ 0 (mod t^(m+k+1))`,
    their cross-product vanishes identically. -/
theorem pade_series_match_unique {R : Type u} [CommRing R]
    {P1 Q1 P2 Q2 S : Poly R} {m k : Nat}
    (hP1 : DegBound P1 m) (hQ1 : DegBound Q1 k)
    (hP2 : DegBound P2 m) (hQ2 : DegBound Q2 k)
    (h1 : VanishesModT (polySub P1 (polyMul S Q1)) (m + k + 1))
    (h2 : VanishesModT (polySub P2 (polyMul S Q2)) (m + k + 1)) :
    (∀ i, polyCoeff (polySub (polyMul P1 Q2) (polyMul P2 Q1)) i = 0) ∧
    (∀ t0 : R, polyEval P1 t0 * polyEval Q2 t0 = polyEval P2 t0 * polyEval Q1 t0) := by
  have hcross : VanishesModT (polySub (polyMul P1 Q2) (polyMul P2 Q1)) (m + k + 1) := by
    have hA := vanishesModT_mul_left (polySub P1 (polyMul S Q1)) Q2 (m + k + 1) h1
    have hB := vanishesModT_mul_left (polySub P2 (polyMul S Q2)) Q1 (m + k + 1) h2
    have hdiff := vanishesModT_sub hA hB
    intro i hi
    have hd := hdiff i hi
    have hcomm_s : polyCoeff (polyMul S (polyMul Q1 Q2)) i =
        polyCoeff (polyMul S (polyMul Q2 Q1)) i :=
      polyCoeff_mul_congr_right S (polyMul Q1 Q2) (polyMul Q2 Q1)
        (fun j => polyCoeff_mul_comm Q1 Q2 j) i
    rw [polyCoeff_sub, polyCoeff_mul_sub_left, polyCoeff_mul_sub_left,
      polyCoeff_mul_assoc, polyCoeff_mul_assoc, hcomm_s] at hd
    rw [polyCoeff_sub]
    grind
  exact pade_series_cross_product_unique hP1 hQ1 hP2 hQ2 hcross

/-! ### 4. Multipoint `(m, k)` Cauchy–Padé uniqueness (`m + k + 1` distinct points) -/

/-- Synthetic Bézout division quotient `Q(t)` satisfying `P(t) - P(r) = (t - r) * Q(t)`. -/
def hornerQuot {R : Type u} [CommRing R] (r : R) : Poly R → Poly R
  | [] => []
  | [_] => []
  | _ :: b :: cs => polyEval (b :: cs) r :: hornerQuot r (b :: cs)

theorem hornerQuot_length_succ {R : Type u} [CommRing R] (r : R) (a : R) (as : Poly R) :
    (hornerQuot r (a :: as)).length + 1 = (a :: as).length := by
  induction as generalizing a with
  | nil => rfl
  | cons b bs ih =>
    have h := ih b
    simp only [hornerQuot, List.length_cons] at h ⊢
    omega

theorem polyEval_sub_eq_linear_mul_hornerQuot {R : Type u} [CommRing R]
    (p : Poly R) (r t0 : R) :
    polyEval p t0 - polyEval p r = (t0 - r) * polyEval (hornerQuot r p) t0 := by
  induction p with
  | nil =>
    simp [hornerQuot, polyEval]
    grind
  | cons a as ih =>
    cases as with
    | nil =>
      simp [hornerQuot, polyEval]
      grind
    | cons b bs =>
      have h1 : polyEval (a :: b :: bs) t0 = a + t0 * polyEval (b :: bs) t0 := rfl
      have h2 : polyEval (a :: b :: bs) r = a + r * polyEval (b :: bs) r := rfl
      have h3 : polyEval (hornerQuot r (a :: b :: bs)) t0 =
          polyEval (b :: bs) r + t0 * polyEval (hornerQuot r (b :: bs)) t0 := rfl
      rw [h1, h2, h3]
      grind

/-- Exact polynomial root-count uniqueness lemma over any commutative integral domain:
    if `p.length <= pts.length`, `pts` are pairwise distinct, and `p` vanishes at every
    point in `pts`, then `p` evaluates to `0` everywhere. -/
theorem polyEval_zero_of_distinct_roots {R : Type u} [CommRing R]
    (hdom : IsDomainCancel R) (pts : List R) (p : Poly R)
    (hlen : p.length ≤ pts.length)
    (hdist : pts.Pairwise (· ≠ ·))
    (hroots : ∀ x ∈ pts, polyEval p x = 0) :
    ∀ t0 : R, polyEval p t0 = 0 := by
  induction pts generalizing p with
  | nil =>
    cases p with
    | nil => intro _; rfl
    | cons _ _ => simp at hlen
  | cons r rs ih =>
    cases p with
    | nil => intro _; rfl
    | cons a as =>
      have ⟨hr_ne, hrs_pw⟩ := List.pairwise_cons.mp hdist
      have hr0 : polyEval (a :: as) r = 0 := hroots r (List.mem_cons_self ..)
      let q := hornerQuot r (a :: as)
      have hq_len : q.length ≤ rs.length := by
        have h1 := hornerQuot_length_succ r a as
        dsimp only [q]
        simp only [List.length_cons] at hlen h1
        omega
      have hq_roots : ∀ x ∈ rs, polyEval q x = 0 := by
        intro x hx
        have hx0 : polyEval (a :: as) x = 0 := hroots x (List.mem_cons_of_mem r hx)
        have hfac := polyEval_sub_eq_linear_mul_hornerQuot (a :: as) r x
        rw [hx0, hr0] at hfac
        have hprod : (x - r) * polyEval q x = 0 := by grind
        cases hdom (x - r) (polyEval q x) hprod with
        | inl hxr =>
          have hne : r ≠ x := hr_ne x hx
          exfalso
          apply hne
          grind
        | inr hqx => exact hqx
      have hq_zero := ih q hq_len hrs_pw hq_roots
      intro t0
      have hfac := polyEval_sub_eq_linear_mul_hornerQuot (a :: as) r t0
      rw [hr0, hq_zero t0] at hfac
      grind

/-- Multipoint `(m, k)` Cauchy–Padé uniqueness theorem:
    if `(P1, Q1)` and `(P2, Q2)` have degree bounds `(m, k)` over a commutative domain `R`,
    and agree (`P1(x) * Q2(x) = P2(x) * Q1(x)`) at `m + k + 1` pairwise-distinct nodes `pts`,
    then their cross-product evaluates to `0` everywhere (`P1(t) * Q2(t) = P2(t) * Q1(t)`). -/
theorem cauchy_pade_multipoint_unique {R : Type u} [CommRing R]
    (hdom : IsDomainCancel R)
    {P1 Q1 P2 Q2 : Poly R} {m k : Nat} {pts : List R}
    (hP1 : DegBound P1 m) (hQ1 : DegBound Q1 k)
    (hP2 : DegBound P2 m) (hQ2 : DegBound Q2 k)
    (hpts_len : m + k + 1 ≤ pts.length)
    (hdist : pts.Pairwise (· ≠ ·))
    (hmatch : ∀ x ∈ pts, polyEval P1 x * polyEval Q2 x = polyEval P2 x * polyEval Q1 x) :
    ∀ t0 : R, polyEval P1 t0 * polyEval Q2 t0 = polyEval P2 t0 * polyEval Q1 t0 := by
  let D := polySub (polyMul P1 Q2) (polyMul P2 Q1)
  have hdeg : DegBound D (m + k) := crossProduct_degBound hP1 hQ1 hP2 hQ2
  have hlen : D.length ≤ pts.length := Nat.le_trans hdeg hpts_len
  have hroots : ∀ x ∈ pts, polyEval D x = 0 := by
    intro x hx
    dsimp [D]
    rw [polyEval_sub, polyEval_mul, polyEval_mul, hmatch x hx]
    grind
  intro t0
  have hzero := polyEval_zero_of_distinct_roots hdom pts D hlen hdist hroots t0
  dsimp [D] at hzero
  rw [polyEval_sub, polyEval_mul, polyEval_mul] at hzero
  grind

/-- Specialization to target recovery at `t = 0` when both denominators are non-pole units
    at `t = 0`: `P1(0) * Q1(0)^{-1} = P2(0) * Q2(0)^{-1}`. -/
theorem cauchy_pade_target_zero_unique {R : Type u} [CommRing R]
    (hdom : IsDomainCancel R)
    {P1 Q1 P2 Q2 : Poly R} {m k : Nat} {pts : List R}
    {q1_inv q2_inv : R}
    (hP1 : DegBound P1 m) (hQ1 : DegBound Q1 k)
    (hP2 : DegBound P2 m) (hQ2 : DegBound Q2 k)
    (hpts_len : m + k + 1 ≤ pts.length)
    (hdist : pts.Pairwise (· ≠ ·))
    (hmatch : ∀ x ∈ pts, polyEval P1 x * polyEval Q2 x = polyEval P2 x * polyEval Q1 x)
    (hq1 : polyEval Q1 0 * q1_inv = 1)
    (hq2 : polyEval Q2 0 * q2_inv = 1) :
    polyEval P1 0 * q1_inv = polyEval P2 0 * q2_inv := by
  have h0 := cauchy_pade_multipoint_unique hdom hP1 hQ1 hP2 hQ2 hpts_len hdist hmatch 0
  calc
    polyEval P1 0 * q1_inv
        = polyEval P1 0 * q1_inv * (polyEval Q2 0 * q2_inv) := by rw [hq2]; grind
    _ = (polyEval P1 0 * polyEval Q2 0) * (q1_inv * q2_inv) := by grind
    _ = (polyEval P2 0 * polyEval Q1 0) * (q1_inv * q2_inv) := by rw [h0]
    _ = polyEval P2 0 * q2_inv * (polyEval Q1 0 * q1_inv) := by grind
    _ = polyEval P2 0 * q2_inv := by rw [hq1]; grind

end PadeDegree

#print axioms PadeDegree.crossProduct_degBound
#print axioms PadeDegree.poly_zero_of_degBound_vanishesModT
#print axioms PadeDegree.pade_series_cross_product_unique
#print axioms PadeDegree.pade_series_match_unique
#print axioms PadeDegree.cauchy_pade_multipoint_unique
#print axioms PadeDegree.cauchy_pade_target_zero_unique
