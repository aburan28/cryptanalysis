/-
  HomotopyAgScore.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  (a) Singular-limit t = 0 Semaev S_3 identity, fixed-base t-homotopy obstruction,
      additive cusp-group correspondence (u_1 + u_2 + u_3 = 0 when x_i * u_i^2 = 1),
      and the rank-2 t = s^2 cusp-passing polynomial section on E_{s^2}.
  (b) Guruswami-Sudan weighted-degree root-count bound (every distinct linear factor
      Y - f dividing Q contributes >= 1 to deg_Y Q <= l via synthetic Horner division),
      the passing-message list-inspection lower bound (|M_{pass}| <= |Roots| <= l),
      and the N >= 5 uniform m = 3 elliptic Johnson/dimension obstruction.
-/

namespace HomotopyAgScore

open Lean.Grind

/-! ### Part A: Semaev `S_3`, Singular Limit `t = 0`, and Cusp Correspondence -/

/-- Semaev's third summation polynomial `S_3(x_1, x_2, x_3; A, B)` on `y^2 = x^3 + A x + B`. -/
def semaevS3 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) : R :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
    - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

/-- `S_3` is symmetric in its first two arguments. -/
theorem semaevS3_symm12 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x2 x1 x3 := by
  unfold semaevS3
  grind

/-- `S_3` is symmetric in its last two arguments. -/
theorem semaevS3_symm23 {R : Type u} [CommRing R] (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x1 x3 x2 := by
  unfold semaevS3
  grind

/-- Singular-limit `t = 0` (`A = 0, B = 0`) Semaev `S_3` identity:
    `S_3(x_1, x_2, x_3; 0, 0) = (x_1 x_2 + x_1 x_3 + x_2 x_3)^2 - 4 x_1 x_2 x_3 (x_1 + x_2 + x_3)`. -/
theorem semaevS3_singular_zero {R : Type u} [CommRing R] (x1 x2 x3 : R) :
    semaevS3 (0 : R) (0 : R) x1 x2 x3 =
      (x1 * x2 + x1 * x3 + x2 * x3) * (x1 * x2 + x1 * x3 + x2 * x3)
        - 4 * (x1 * x2 * x3) * (x1 + x2 + x3) := by
  unfold semaevS3
  grind

/-- Exact `t`-homotopy polynomial expansion of `S_3(x_1, x_2, x_3; t A, t B)`. -/
theorem semaevS3_t_expansion {R : Type u} [CommRing R] (A B t x1 x2 x3 : R) :
    semaevS3 (t * A) (t * B) x1 x2 x3 =
      semaevS3 0 0 x1 x2 x3
        - t * (2 * A * (x1 * x2 + x1 * x3 + x2 * x3) + 4 * B * (x1 + x2 + x3))
        + t * t * (A * A) := by
  unfold semaevS3
  grind

/-- Fixed-base `t`-homotopy obstruction: any `t`-independent triple `(x_1, x_2, x_3)`
    satisfying `S_3` at `t = 0`, `t = 1`, and `t = -1` forces `2 * A^2 = 0`
    (hence `A = 0` in every domain of characteristic `!= 2`). -/
theorem fixed_triple_t_obstruction {R : Type u} [CommRing R] (A B x1 x2 x3 : R)
    (h0 : semaevS3 0 0 x1 x2 x3 = 0)
    (h1 : semaevS3 A B x1 x2 x3 = 0)
    (hm1 : semaevS3 (-A) (-B) x1 x2 x3 = 0) :
    2 * (A * A) = 0 := by
  unfold semaevS3 at h0 h1 hm1
  grind

/-- Cleared cuspidal additive-group factorization: when `x_i = u_i^{-2}` on `E_0 : y^2 = x^3`
    (encoded without division as `x_i * u_i^2 = 1`), clearing `(u_1 u_2 u_3)^4` yields
    `(u_1 + u_2 + u_3)(u_1 + u_2 - u_3)(u_1 - u_2 + u_3)(u_1 - u_2 - u_3)`. -/
theorem semaevS3_cusp_cleared_factorization {R : Type u} [CommRing R]
    (x1 x2 x3 u1 u2 u3 : R)
    (h1 : x1 * (u1 * u1) = 1)
    (h2 : x2 * (u2 * u2) = 1)
    (h3 : x3 * (u3 * u3) = 1) :
    let w := u1 * u2 * u3
    (w * w * w * w) * semaevS3 0 0 x1 x2 x3 =
      (u1 + u2 + u3) * (u1 + u2 - u3) * (u1 - u2 + u3) * (u1 - u2 - u3) := by
  unfold semaevS3
  grind

/-- Exact additive cusp-group correspondence: if `x_i * u_i^2 = 1`, `u_1 u_2 u_3` has
    inverse `invW`, and `u_1 + u_2 + u_3 = 0`, then `S_3(x_1, x_2, x_3; 0, 0) = 0`. -/
theorem cusp_additive_sum_implies_semaevS3_zero {R : Type u} [CommRing R]
    (x1 x2 x3 u1 u2 u3 invW : R)
    (h1 : x1 * (u1 * u1) = 1)
    (h2 : x2 * (u2 * u2) = 1)
    (h3 : x3 * (u3 * u3) = 1)
    (_hinv : (u1 * u2 * u3) * invW = 1)
    (hsum : u1 + u2 + u3 = 0) :
    semaevS3 0 0 x1 x2 x3 = 0 := by
  have hfac := semaevS3_cusp_cleared_factorization x1 x2 x3 u1 u2 u3 h1 h2 h3
  dsimp only at hfac
  grind

/-- Converse cusp correspondence: if `x_i * u_i^2 = 1` and `S_3(x_1, x_2, x_3; 0, 0) = 0`,
    then the fourfold signed additive product vanishes. -/
theorem semaevS3_zero_implies_signed_cusp_product_zero {R : Type u} [CommRing R]
    (x1 x2 x3 u1 u2 u3 : R)
    (h1 : x1 * (u1 * u1) = 1)
    (h2 : x2 * (u2 * u2) = 1)
    (h3 : x3 * (u3 * u3) = 1)
    (hs : semaevS3 0 0 x1 x2 x3 = 0) :
    (u1 + u2 + u3) * (u1 + u2 - u3) * (u1 - u2 + u3) * (u1 - u2 - u3) = 0 := by
  have hfac := semaevS3_cusp_cleared_factorization x1 x2 x3 u1 u2 u3 h1 h2 h3
  dsimp only at hfac
  rw [hs] at hfac
  grind

/-- Explicit rank-2 cusp-passing polynomial section on `E_{s^2} : y^2 = x^3 + s^2 (A x + B)`:
    whenever `x_1^2 = -4 A` and `beta^2 = B` with `2 * inv2 = 1` and `beta * invBeta = 1`,
    `(x(s), y(s))` lies on `E_{s^2}` for every `s` and passes through `(0, 0)` at `s = 0`. -/
theorem cusp_s2_polynomial_section_valid {R : Type u} [CommRing R]
    (A B x1 beta inv2 invBeta s : R)
    (hx1 : x1 * x1 = -4 * A)
    (hbeta : beta * beta = B)
    (h2 : 2 * inv2 = 1)
    (hinvB : beta * invBeta = 1) :
    let mu := A * invBeta
    let xs := x1 * s + (mu * mu) * (s * s)
    let ys := beta * s - (3 * inv2 * A * x1 * invBeta) * (s * s) - (mu * mu * mu) * (s * s * s)
    ys * ys = xs * xs * xs + (s * s) * (A * xs + B) := by
  dsimp only
  grind

/-! ### Part B: Guruswami–Sudan Weighted-Degree Root-Count and List Bounds -/

/-- Univariate polynomials over `R` in ascending degree `[c_0, c_1, ..., c_d]`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation of `p(Y)` at `y : R`. -/
def polyEval {R : Type u} [CommRing R] : Poly R → R → R
  | [], _ => 0
  | c :: cs, y => c + y * polyEval cs y

/-- A polynomial has at least one nonzero syntactic coefficient. -/
def PolyNonZero {R : Type u} [Zero R] (p : Poly R) : Prop :=
  ∃ c ∈ p, c ≠ 0

/-- Integral-domain cancellation predicate on a commutative ring `R`. -/
def IsDomain (R : Type u) [CommRing R] : Prop :=
  ∀ a b : R, a * b = 0 → a = 0 ∨ b = 0

/-- Synthetic Horner division of `p(Y)` by `(Y - r)`, returning `(quot, rem)`. -/
def synDiv {R : Type u} [CommRing R] : Poly R → R → Poly R × R
  | [], _ => ([], 0)
  | [c], _ => ([], c)
  | c :: d :: cs, r =>
    let qr := synDiv (d :: cs) r
    (qr.2 :: qr.1, c + r * qr.2)

/-- The remainder of `synDiv p r` is `polyEval p r`. -/
theorem synDiv_snd {R : Type u} [CommRing R] (p : Poly R) (r : R) :
    (synDiv p r).2 = polyEval p r := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp [synDiv, polyEval]
      grind
    | cons d ds =>
      simp only [synDiv, polyEval] at ih ⊢
      rw [ih]

/-- Fundamental linear-factor identity: `p(y) = (y - r) * quot(y) + rem`. -/
theorem synDiv_spec {R : Type u} [CommRing R] (p : Poly R) (r y : R) :
    polyEval p y = (y - r) * polyEval (synDiv p r).1 y + (synDiv p r).2 := by
  induction p with
  | nil =>
    simp [synDiv, polyEval]
    grind
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp [synDiv, polyEval]
      grind
    | cons d ds =>
      simp only [synDiv, polyEval] at ih ⊢
      rw [ih]
      grind

/-- Each linear factor `(Y - r)` reduces the coefficient-list length by `1`
    on every non-empty polynomial (`deg_Y quot <= deg_Y p - 1`). -/
theorem synDiv_length {R : Type u} [CommRing R] (c : R) (cs : Poly R) (r : R) :
    (synDiv (c :: cs) r).1.length = cs.length := by
  induction cs generalizing c with
  | nil => rfl
  | cons d ds ih =>
    simp only [synDiv, List.length_cons]
    rw [ih d]

/-- If `polyEval p r = 0` and `p` has a nonzero coefficient, then the quotient
    `(synDiv p r).1` also has a nonzero coefficient (cannot collapse to all zeros). -/
theorem synDiv_nonzero_of_root {R : Type u} [CommRing R] (p : Poly R) (r : R)
    (hnz : PolyNonZero p) (hroot : polyEval p r = 0) :
    PolyNonZero (synDiv p r).1 := by
  induction p with
  | nil =>
    rcases hnz with ⟨_, hmem, _⟩
    cases hmem
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp only [polyEval] at hroot
      have hc0 : c = 0 := by grind
      rcases hnz with ⟨x, hmem, hx⟩
      simp only [List.mem_singleton] at hmem
      exact False.elim (hx (hmem ▸ hc0))
    | cons d ds =>
      by_cases hrem : polyEval (d :: ds) r = 0
      · have hsub : PolyNonZero (d :: ds) := by
          rcases hnz with ⟨x, hmem, hx⟩
          rcases List.mem_cons.mp hmem with rfl | hrest
          · have hstep : polyEval (x :: d :: ds) r = x + r * polyEval (d :: ds) r := rfl
            rw [hstep, hrem] at hroot
            have hc0 : x = 0 := by grind
            exact False.elim (hx hc0)
          · exact ⟨x, hrest, hx⟩
        have hq := ih hsub hrem
        rcases hq with ⟨w, hwmem, hwnz⟩
        exact ⟨w, List.mem_cons_of_mem _ hwmem, hwnz⟩
      · refine ⟨(synDiv (d :: ds) r).2, ?_, ?_⟩
        · simp [synDiv]
        · rw [synDiv_snd]
          exact hrem

/-- Over an integral domain, any other root `s != r` of `p` is a root of `(synDiv p r).1`. -/
theorem synDiv_other_root {R : Type u} [CommRing R] (hdom : IsDomain R)
    (p : Poly R) (r s : R) (hne : s ≠ r)
    (hr : polyEval p r = 0) (hs : polyEval p s = 0) :
    polyEval (synDiv p r).1 s = 0 := by
  have hspec := synDiv_spec p r s
  rw [synDiv_snd, hr, hs] at hspec
  have hprod : (s - r) * polyEval (synDiv p r).1 s = 0 := by grind
  rcases hdom (s - r) (polyEval (synDiv p r).1 s) hprod with hsr | hq
  · have heq : s = r := by grind
    exact False.elim (hne heq)
  · exact hq

/-- Pairwise distinctness of a list of elements. -/
inductive Distinct {α : Type u} : List α → Prop
  | nil : Distinct []
  | cons {x : α} {xs : List α} : (∀ y ∈ xs, y ≠ x) → Distinct xs → Distinct (x :: xs)

/-- Core Guruswami-Sudan `Y`-degree root-count bound: if `Q(Y)` is a nonzero polynomial
    of `Y`-degree `<= l` (`Q.length <= l + 1`) over an integral domain `R`, and `roots`
    is any list of pairwise distinct roots of `Q`, then `roots.length <= l`
    (every distinct root factor `Y - f` contributes `>= 1` to `deg_Y Q`). -/
theorem gs_degY_root_count_bound {R : Type u} [CommRing R] (hdom : IsDomain R)
    (roots : List R) (hd : Distinct roots) :
    ∀ (l : Nat) (Q : Poly R),
      Q.length ≤ l + 1 →
      PolyNonZero Q →
      (∀ r ∈ roots, polyEval Q r = 0) →
      roots.length ≤ l := by
  induction hd with
  | nil =>
    intro l _ _ _ _
    exact Nat.zero_le l
  | @cons r rs hne _ ih =>
    intro l Q hlen hnz hall
    have hr : polyEval Q r = 0 := hall r (List.mem_cons_self ..)
    cases Q with
    | nil =>
      rcases hnz with ⟨_, hmem, _⟩
      cases hmem
    | cons c cs =>
      cases l with
      | zero =>
        cases cs with
        | nil =>
          have hqnz := synDiv_nonzero_of_root [c] r hnz hr
          rcases hqnz with ⟨_, hmem, _⟩
          cases hmem
        | cons d ds =>
          simp only [List.length_cons] at hlen
          omega
      | succ l' =>
        have hlen_q : (synDiv (c :: cs) r).1.length ≤ l' + 1 := by
          rw [synDiv_length]
          simp only [List.length_cons] at hlen
          omega
        have hnz_q : PolyNonZero (synDiv (c :: cs) r).1 :=
          synDiv_nonzero_of_root (c :: cs) r hnz hr
        have hall_q : ∀ s ∈ rs, polyEval (synDiv (c :: cs) r).1 s = 0 := by
          intro s hs
          exact synDiv_other_root hdom (c :: cs) r s (hne s hs) hr
            (hall s (List.mem_cons_of_mem r hs))
        have hrec := ih l' (synDiv (c :: cs) r).1 hlen_q hnz_q hall_q
        simp only [List.length_cons]
        omega

/-- Abstract Guruswami-Sudan strict score condition: if any nonzero evaluation
    `H_f = Q(P, f(P))` in `L(D_w O)` has zero multiplicity `<= D_w`, whereas the
    interpolant multiplicity forces `zeroMult(f) >= score(f)` and `score(f) > D_w`,
    then `Q(P, f(P))` vanishes identically (`isRoot f`). -/
theorem gs_strict_score_forces_root {M : Type u}
    (isRoot : M → Prop) (score zeroMult : M → Nat) (Dw : Nat)
    (h_pole_bound : ∀ f : M, ¬ isRoot f → zeroMult f ≤ Dw)
    (h_interp_mult : ∀ f : M, score f ≤ zeroMult f)
    (f : M) (h_pass : Dw < score f) :
    isRoot f := by
  by_cases hr : isRoot f
  · exact hr
  · have h1 := h_pole_bound f hr
    have h2 := h_interp_mult f
    omega

/-- Passing-word list-inspection bound: if every passing candidate message in `M_pass`
    (combining `M_rel` relation words and `M_spurious` non-relation passing words, with
    distinct specializations `evalAtP0` at an evaluation point `P_0`) satisfies
    `Dw < score f`, and `Q_{P_0}(Y)` is nonzero of degree `<= l` vanishing on all roots,
    then root extraction must cover at least `|M_rel| + |M_spurious|` roots and `l >= |M_pass|`. -/
theorem gs_passing_list_lower_bound {R : Type u} [CommRing R] (hdom : IsDomain R)
    (M_rel M_spurious : List R)
    (hdist : Distinct (M_rel ++ M_spurious))
    (score : R → Nat) (Dw l : Nat) (Q_P0 : Poly R)
    (hlen : Q_P0.length ≤ l + 1)
    (hnz : PolyNonZero Q_P0)
    (h_score_vanish : ∀ v : R, Dw < score v → polyEval Q_P0 v = 0)
    (h_rel_pass : ∀ v ∈ M_rel, Dw < score v)
    (h_spur_pass : ∀ v ∈ M_spurious, Dw < score v) :
    M_rel.length + M_spurious.length ≤ l := by
  have hall : ∀ v ∈ M_rel ++ M_spurious, polyEval Q_P0 v = 0 := by
    intro v hv
    rcases List.mem_append.mp hv with h1 | h2
    · exact h_score_vanish v (h_rel_pass v h1)
    · exact h_score_vanish v (h_spur_pass v h2)
  have hb := gs_degY_root_count_bound hdom (M_rel ++ M_spurious) hdist l Q_P0 hlen hnz hall
  rw [List.length_append] at hb
  exact hb

/-- Elliptic Riemann-Roch uniform `m = 3` Johnson/dimension obstruction:
    for any `N >= 5` signed factor-base points, positive uniform multiplicity `mu >= 1`,
    target-pin multiplicity `mR >= 0`, and weighted degree `Dw >= 0` satisfying the
    Riemann-Roch dimension lower bound `Dw^2 >= 3 * mR^2 + 3 * N * mu^2`,
    the strict Guruswami-Sudan condition `Dw < mR + 3 * mu` NEVER holds (`mR + 3 * mu <= Dw`). -/
theorem gs_uniform_m3_johnson_obstruction
    (N mu mR Dw : Int)
    (hN : 5 ≤ N)
    (hmu : 1 ≤ mu)
    (_hmR : 0 ≤ mR)
    (hDw : 0 ≤ Dw)
    (hdim : 3 * (mR * mR) + 3 * N * (mu * mu) ≤ Dw * Dw) :
    mR + 3 * mu ≤ Dw := by
  have hmu2_ge : 15 * (mu * mu) ≤ 3 * N * (mu * mu) := by
    have h15 : (15 : Int) ≤ 3 * N := by omega
    have hsq : 0 ≤ mu * mu := by
      have : 0 ≤ mu := by omega
      exact Int.mul_nonneg this this
    exact Int.mul_le_mul_of_nonneg_right h15 hsq
  have hsos : 0 < (2 * mR - 3 * mu) * (2 * mR - 3 * mu) + 3 * (mu * mu) := by
    have h1 : 0 ≤ (2 * mR - 3 * mu) * (2 * mR - 3 * mu) := by
      by_cases h : 0 ≤ 2 * mR - 3 * mu
      · exact Int.mul_nonneg h h
      · have hn : 0 ≤ -(2 * mR - 3 * mu) := by omega
        have heq : (-(2 * mR - 3 * mu)) * (-(2 * mR - 3 * mu)) =
            (2 * mR - 3 * mu) * (2 * mR - 3 * mu) := by grind
        rw [← heq]
        exact Int.mul_nonneg hn hn
    have h2 : 1 ≤ mu * mu := by
      have h0 : 0 ≤ mu - 1 := by omega
      have hsq0 : 0 ≤ (mu - 1) * (mu - 1) := Int.mul_nonneg h0 h0
      grind
    omega
  have hgap : (mR + 3 * mu) * (mR + 3 * mu) < Dw * Dw := by
    grind
  by_cases hle : mR + 3 * mu ≤ Dw
  · exact hle
  · have hgt : Dw < mR + 3 * mu := by omega
    have hsq_le : Dw * Dw ≤ (mR + 3 * mu) * (mR + 3 * mu) := by
      have hsum_nonneg : 0 ≤ mR + 3 * mu := by omega
      have h1 : Dw * Dw ≤ Dw * (mR + 3 * mu) :=
        Int.mul_le_mul_of_nonneg_left (Int.le_of_lt hgt) hDw
      have h2 : Dw * (mR + 3 * mu) ≤ (mR + 3 * mu) * (mR + 3 * mu) :=
        Int.mul_le_mul_of_nonneg_right (Int.le_of_lt hgt) hsum_nonneg
      omega
    omega

#print axioms semaevS3_symm12
#print axioms semaevS3_symm23
#print axioms semaevS3_singular_zero
#print axioms semaevS3_t_expansion
#print axioms fixed_triple_t_obstruction
#print axioms semaevS3_cusp_cleared_factorization
#print axioms cusp_additive_sum_implies_semaevS3_zero
#print axioms semaevS3_zero_implies_signed_cusp_product_zero
#print axioms cusp_s2_polynomial_section_valid
#print axioms synDiv_snd
#print axioms synDiv_spec
#print axioms synDiv_length
#print axioms synDiv_nonzero_of_root
#print axioms synDiv_other_root
#print axioms gs_degY_root_count_bound
#print axioms gs_strict_score_forces_root
#print axioms gs_passing_list_lower_bound
#print axioms gs_uniform_m3_johnson_obstruction

end HomotopyAgScore
