/-
  Formal proofs for `SPLIT-GRAPH-SECANT-E2E-20261222`
  (closing open atlas lead `LEAD-ICP-split-graph-secant-presentation`):

  1. Exact secant-slope group-law equivalence on `E : y^2 = x^3 + a*x + b`:
     - Distinct chord points `(x_1, y_1), (x_2, y_2)` on `E` satisfying
       `y_2 - y_1 = λ * (x_2 - x_1)` satisfy `x_1 + x_2 + x_3 = λ^2` iff `x_3 = λ^2 - x_1 - x_2`,
       and the reflected chord point `(x_3, y_3)` with `y_3 = λ * (x_1 - x_3) - y_1`
       lies on `E` (`y_3^2 = x_3^3 + a*x_3 + b`), with exact monic cubic factorization
       `(T^3 + a*T + b) - (λ*(T - x_1) + y_1)^2 = (T - x_1)*(T - x_2)*(T - x_3)`.
     - Target-pinned 2-summand secant presentation (`SECANT_GRAPH.md` eq. (3)):
       exact polynomial factorization of `(T^3 + a*T + b) - (λ*(T - r) - s)^2` modulo
       `g_1 = λ^2 - x_1 - x_2 - r` and `g_2 = x_1*x_2 - r^2 - r*λ^2 - a - 2*λ*s`,
       proving both soundness and completeness onto `E` and onto the secant line through `-R = (r, -s)`.
  2. Homogeneous generator / top-ideal degree reduction `d + 1` vs `2*d + 1`:
     - For a completely split degree-`d` ordinate graph (`|V| = 2*d`), the secant top ideal
       `<λ^2, x_1*x_2, x_1^d, x_2^d>` vanishes at exact least degree `d + 1`
       (`λ * x_1^(d-1)` survives at degree `d`), whereas the matched dense `x`-only Semaev
       top ideal `<x_1^(2*d), x_2^(2*d), x_1^2 * x_2^2>` vanishes at exact least degree `2*d + 1`
       (`x_1^(2*d - 1) * x_2` survives at degree `2*d`), and handled F4 pair LCM degree
       is `d + 1` vs `2*d + 2 = 2 * (d + 1)`.
  3. Variable-count trade-off (`+2` auxiliary variables per secant gate expanding Macaulay
     binomial `C(n_vars + D, D)`):
     - Each secant gate adds `+2` auxiliary wire variables `(λ_k, y_k)`, strictly expanding
       `C(n_vars + D, D) < C(n_vars + 2 + D, D)` for all `D ≥ 1`.
     - Even 3-variable secant `C(3 + d + 1, d + 1)` overtakes 2-variable dense Semaev
       `C(2 + 2*d + 1, 2*d + 1)` for all `d ≥ 4` (and `4 * C(3 + d + 1, d + 1)` across 4 sign
       branches exceeds `C(2 + 2*d + 1, 2*d + 1)` for all `d ≥ 1`), while adding `+2` auxiliary
       variables (`n_vars ≥ 4`) forces `C(4 + d + 1, d + 1) > C(2 + 2*d + 1, 2*d + 1)` and
       `C(5 + d + 1, d + 1) > C(2 + 2*d + 1, 2*d + 1)` for ALL `d ≥ 1`.

  Zero external dependencies (core Lean 4 v4.34.1 only), zero placeholders, standard foundations only.
-/

namespace SplitGraphSecantE2e

/-- Short-Weierstrass curve predicate `y^2 = x^3 + a*x + b` over `Int`. -/
def OnCurve (a b x y : Int) : Prop :=
  y * y = x * x * x + a * x + b

/-! ### 1. Exact Secant-Slope Group-Law Equivalence on `y^2 = x^3 + a*x + b` -/

/-- Fundamental chord-difference factorization on `y^2 = x^3 + a*x + b`:
    if `(x_1, y_1)` and `(x_2, y_2)` lie on `E` and `y_2 - y_1 = λ * (x_2 - x_1)`, then
    `(x_2 - x_1) * (λ * (y_2 + y_1) - (x_2^2 + x_1*x_2 + x_1^2 + a)) = 0`. -/
theorem secant_difference_factorization (a b x1 y1 x2 y2 lam : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2)
    (hslope : y2 - y1 = lam * (x2 - x1)) :
    (x2 - x1) * (lam * (y2 + y1) - (x2 * x2 + x1 * x2 + x1 * x1 + a)) = 0 := by
  dsimp [OnCurve] at h1 h2
  grind

/-- On an integral domain (`Int`), distinct `x_1 ≠ x_2` on `E` with `y_2 - y_1 = λ*(x_2 - x_1)`
    satisfy the cancelled chord identity `λ * (y_2 + y_1) = x_2^2 + x_1*x_2 + x_1^2 + a`. -/
theorem secant_cancelled_chord_eq (a b x1 y1 x2 y2 lam : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2)
    (hneq : x1 ≠ x2) (hslope : y2 - y1 = lam * (x2 - x1)) :
    lam * (y2 + y1) = x2 * x2 + x1 * x2 + x1 * x1 + a := by
  have hfac := secant_difference_factorization a b x1 y1 x2 y2 lam h1 h2 hslope
  have hsub_ne : x2 - x1 ≠ 0 := by omega
  cases Int.mul_eq_zero.mp hfac with
  | inl hzero => exact False.elim (hsub_ne hzero)
  | inr hbody => omega

/-- Exact monic cubic intersection factorization for ALL `T : Int`:
    if `(x_1, y_1), (x_2, y_2)` lie on `E` with `x_1 ≠ x_2` and `y_2 - y_1 = λ * (x_2 - x_1)`, then
    `(T^3 + a*T + b) - (λ*(T - x_1) + y_1)^2 = (T - x_1)*(T - x_2)*(T - (λ^2 - x_1 - x_2))`. -/
theorem secant_cubic_vieta_factorization (a b x1 y1 x2 y2 lam T : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2)
    (hneq : x1 ≠ x2) (hslope : y2 - y1 = lam * (x2 - x1)) :
    (T * T * T + a * T + b) - (lam * (T - x1) + y1) * (lam * (T - x1) + y1) =
      (T - x1) * (T - x2) * (T - (lam * lam - x1 - x2)) := by
  have hchord := secant_cancelled_chord_eq a b x1 y1 x2 y2 lam h1 h2 hneq hslope
  dsimp [OnCurve] at h1
  grind

/-- Exact Secant-Slope Group-Law Closure Theorem:
    If `(x_1, y_1)` and `(x_2, y_2)` lie on `E : y^2 = x^3 + a*x + b` with `x_1 ≠ x_2`,
    `y_2 - y_1 = λ * (x_2 - x_1)`, `x_1 + x_2 + x_3 = λ^2`, and `y_3 = λ * (x_1 - x_3) - y_1`,
    then `(x_3, y_3)` lies on `E` (`y_3^2 = x_3^3 + a*x_3 + b`) AND `-y_3 = λ*(x_3 - x_1) + y_1`
    lies on the secant line through `(x_1, y_1)` and `(x_2, y_2)`. -/
theorem secant_group_law_on_curve (a b x1 y1 x2 y2 x3 y3 lam : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2) (hneq : x1 ≠ x2)
    (hslope : y2 - y1 = lam * (x2 - x1))
    (hx3 : x1 + x2 + x3 = lam * lam)
    (hy3 : y3 = lam * (x1 - x3) - y1) :
    OnCurve a b x3 y3 ∧ (-y3 = lam * (x3 - x1) + y1) := by
  have hcub := secant_cubic_vieta_factorization a b x1 y1 x2 y2 lam x3 h1 h2 hneq hslope
  dsimp [OnCurve]
  grind

/-- Bidirectional Secant-Slope & Vieta Equivalence:
    For distinct `x_1 ≠ x_2` and `x_3 ≠ x_1, x_3 ≠ x_2` with `(x_1, y_1), (x_2, y_2)` on `E`
    and `y_2 - y_1 = λ*(x_2 - x_1)`, a point `(x_3, -y_3)` on the secant line `Y = λ*(X - x_1) + y_1`
    lies on `E` if and only if `x_1 + x_2 + x_3 = λ^2`. -/
theorem secant_third_intersection_iff_vieta (a b x1 y1 x2 y2 x3 y3 lam : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2)
    (hneq12 : x1 ≠ x2) (hneq13 : x3 ≠ x1) (hneq23 : x3 ≠ x2)
    (hslope : y2 - y1 = lam * (x2 - x1))
    (hy3 : y3 = lam * (x1 - x3) - y1) :
    OnCurve a b x3 y3 ↔ x1 + x2 + x3 = lam * lam := by
  have hcub := secant_cubic_vieta_factorization a b x1 y1 x2 y2 lam x3 h1 h2 hneq12 hslope
  dsimp [OnCurve]
  constructor
  · intro h3
    have hprod_zero : (x3 - x1) * (x3 - x2) * (x3 - (lam * lam - x1 - x2)) = 0 := by grind
    have h13 : x3 - x1 ≠ 0 := by omega
    have h23 : x3 - x2 ≠ 0 := by omega
    cases Int.mul_eq_zero.mp hprod_zero with
    | inl hleft =>
        cases Int.mul_eq_zero.mp hleft with
        | inl ha => exact False.elim (h13 ha)
        | inr hb => exact False.elim (h23 hb)
    | inr hright => omega
  · intro hv
    grind

/-- `SECANT_GRAPH.md` eq. (3) Universal Polynomial Identity for target-pinned 2-summand
    decomposition `P_1 + P_2 = R = (r, s)` with generators
    `g_1 = λ^2 - x_1 - x_2 - r` and `g_2 = x_1*x_2 - r^2 - r*λ^2 - a - 2*λ*s`:
    `(T^3 + a*T + b) - (λ*(T - r) - s)^2 =
       (T - r) * ((T - x_1)*(T - x_2) - T * g_1 - g_2) - (s^2 - r^3 - a*r - b)`. -/
theorem secant_target_pinned_cubic_identity (a b r s x1 x2 lam T : Int) :
    let g1 := lam * lam - x1 - x2 - r
    let g2 := x1 * x2 - r * r - r * (lam * lam) - a - 2 * (lam * s)
    (T * T * T + a * T + b) - (lam * (T - r) - s) * (lam * (T - r) - s) =
      (T - r) * ((T - x1) * (T - x2) - T * g1 - g2) - (s * s - r * r * r - a * r - b) := by
  dsimp
  grind

/-- Soundness of the Split-Graph Secant Presentation (`SECANT_GRAPH.md` eq. (2)-(3)):
    Whenever `(r, s)` lies on `E` and `(λ, x_1, x_2)` satisfies `g_1 = 0`, `g_2 = 0`,
    `q_1 : y_1 = λ*(x_1 - r) - s`, and `q_2 : y_2 = λ*(x_2 - r) - s`, both `(x_1, y_1)` and
    `(x_2, y_2)` lie on `E`, satisfy `y_2 - y_1 = λ*(x_2 - x_1)` and `x_1 + x_2 + r = λ^2`,
    and `s = λ*(x_1 - r) - y_1`! -/
theorem secant_system_soundness (a b r s x1 y1 x2 y2 lam : Int)
    (hR : OnCurve a b r s)
    (hg1 : lam * lam - x1 - x2 - r = 0)
    (hg2 : x1 * x2 - r * r - r * (lam * lam) - a - 2 * (lam * s) = 0)
    (hq1 : y1 = lam * (x1 - r) - s)
    (hq2 : y2 = lam * (x2 - r) - s) :
    OnCurve a b x1 y1 ∧ OnCurve a b x2 y2 ∧
    (y2 - y1 = lam * (x2 - x1)) ∧ (x1 + x2 + r = lam * lam) := by
  dsimp [OnCurve] at hR ⊢
  have hres : s * s - r * r * r - a * r - b = 0 := by omega
  have hid1 := secant_target_pinned_cubic_identity a b r s x1 x2 lam x1
  dsimp at hid1
  rw [hg1, hg2, hres, ← hq1] at hid1
  have hz1 : (x1 - x1) * (x1 - x2) - x1 * 0 - 0 = 0 := by simp [Int.sub_self]
  rw [hz1, Int.mul_zero] at hid1
  have hid2 := secant_target_pinned_cubic_identity a b r s x1 x2 lam x2
  dsimp at hid2
  rw [hg1, hg2, hres, ← hq2] at hid2
  have hz2 : (x2 - x1) * (x2 - x2) - x2 * 0 - 0 = 0 := by simp [Int.sub_self]
  rw [hz2, Int.mul_zero] at hid2
  refine ⟨by omega, by omega, ?_, by omega⟩
  grind

/-- Completeness of the Split-Graph Secant Presentation (`SECANT_GRAPH.md` eq. (2)):
    Conversely, any distinct points `(x_1, y_1), (x_2, y_2)` on `E` summing via secant slope `λ`
    to finite target `(r, s)` (`y_2 - y_1 = λ*(x_2 - x_1)`, `x_1 + x_2 + r = λ^2`,
    `s = λ*(x_1 - r) - y_1`) satisfy all four secant presentation equations `g_1 = 0, g_2 = 0, q_1, q_2`! -/
theorem secant_system_completeness (a b r s x1 y1 x2 y2 lam : Int)
    (h1 : OnCurve a b x1 y1) (h2 : OnCurve a b x2 y2) (hneq : x1 ≠ x2)
    (hslope : y2 - y1 = lam * (x2 - x1))
    (hx3 : x1 + x2 + r = lam * lam)
    (hy3 : s = lam * (x1 - r) - y1) :
    (lam * lam - x1 - x2 - r = 0) ∧
    (x1 * x2 - r * r - r * (lam * lam) - a - 2 * (lam * s) = 0) ∧
    (y1 = lam * (x1 - r) - s) ∧
    (y2 = lam * (x2 - r) - s) := by
  have hchord := secant_cancelled_chord_eq a b x1 y1 x2 y2 lam h1 h2 hneq hslope
  clear h1 h2 hneq
  refine ⟨by omega, ?_, by omega, ?_⟩
  · grind
  · grind

/-! ### 2. Homogeneous Generator / Top-Ideal Degree `d + 1` vs `2*d + 1` Reduction -/

/-- Top monomial ideal `<λ^2, x_1*x_2, x_1^d, x_2^d>` of the 3-variable split-graph secant
    presentation for `d ≥ 3` (`em` = exponent of `λ`, `ex` = exponent of `x_1`, `ez` = exponent of `x_2`). -/
def InSecantTopIdeal (d em ex ez : Nat) : Prop :=
  2 ≤ em ∨ (1 ≤ ex ∧ 1 ≤ ez) ∨ d ≤ ex ∨ d ≤ ez

/-- Top monomial ideal `<x_1^(2*d), x_2^(2*d), x_1^2 * x_2^2>` of the matched 2-variable dense
    `x`-only Semaev presentation `<F_V(x_1), F_V(x_2), S_3(x_1, x_2, r)>` with `|V| = 2*d`. -/
def InDenseSemaevTopIdeal (d ex ez : Nat) : Prop :=
  2 * d ≤ ex ∨ 2 * d ≤ ez ∨ (2 ≤ ex ∧ 2 ≤ ez)

/-- Upper bound: every 3-variable monomial of total degree `≥ d + 1` lies in `<λ^2, x_1*x_2, x_1^d, x_2^d>`. -/
theorem secant_top_vanishes_at_d_add_one (d em ex ez : Nat)
    (hdeg : d + 1 ≤ em + ex + ez) :
    InSecantTopIdeal d em ex ez := by
  dsimp [InSecantTopIdeal]
  omega

/-- Lower bound (sharpness): for `d ≥ 1`, the degree-`d` monomial `λ * x_1^(d - 1)` (`(1, d - 1, 0)`)
    does NOT lie in `<λ^2, x_1*x_2, x_1^d, x_2^d>`. -/
theorem secant_top_survives_at_d (d : Nat) (hd : 1 ≤ d) :
    1 + (d - 1) + 0 = d ∧ ¬ InSecantTopIdeal d 1 (d - 1) 0 := by
  dsimp [InSecantTopIdeal]
  omega

/-- Upper bound: every 2-variable monomial of total degree `≥ 2*d + 1` lies in
    `<x_1^(2*d), x_2^(2*d), x_1^2 * x_2^2>`. -/
theorem dense_semaev_top_vanishes_at_two_d_add_one (d ex ez : Nat)
    (hdeg : 2 * d + 1 ≤ ex + ez) :
    InDenseSemaevTopIdeal d ex ez := by
  dsimp [InDenseSemaevTopIdeal]
  omega

/-- Lower bound (sharpness): for `d ≥ 1`, the degree-`2*d` monomial `x_1^(2*d - 1) * x_2`
    does NOT lie in `<x_1^(2*d), x_2^(2*d), x_1^2 * x_2^2>`. -/
theorem dense_semaev_top_survives_at_two_d (d : Nat) (hd : 1 ≤ d) :
    (2 * d - 1) + 1 = 2 * d ∧ ¬ InDenseSemaevTopIdeal d (2 * d - 1) 1 := by
  dsimp [InDenseSemaevTopIdeal]
  omega

/-- Exact homogeneous first-vanishing degree reduction:
    `δ_secant(d) = d + 1 < 2*d + 1 = δ_dense(d)` with exact degree savings `d`,
    and F4 initial non-coprime S-pair LCM degree `lcm(x_1*x_2, x_1^d) = d + 1` vs
    `lcm(x_1^2 * x_2^2, x_1^(2*d)) = 2*d + 2 = 2 * (d + 1)`. -/
theorem homogeneous_and_f4_degree_reduction (d : Nat) (hd : 2 ≤ d) :
    d + 1 < 2 * d + 1 ∧
    (2 * d + 1) - (d + 1) = d ∧
    max d 1 + max 1 0 = d + 1 ∧
    max (2 * d) 2 + max 2 0 = 2 * (d + 1) := by
  omega

/-! ### 3. Variable-Count Trade-Off (`+2` Auxiliary Variables per Secant Gate in `C(n_vars + D, D)`) -/

/-- Exact binomial coefficient `C(n, k)` defined by Pascal recursion. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Number of monomials in `nVars` variables of total degree `≤ D`: `C(nVars + D, D)`. -/
def macaulayMonomialCount (nVars D : Nat) : Nat :=
  binom (nVars + D) D

/-- Variable count of an addition binary tree with `baseVars` variables plus `gates` internal
    secant gates, each introducing `+2` auxiliary wire variables `(λ_k, y_k)`. -/
def secantTreeVars (baseVars gates : Nat) : Nat :=
  baseVars + 2 * gates

/-- For an `m`-leaf addition binary tree (`m ≥ 2`), factored `x`-only Semaev uses `2*m - 2`
    variables (`m` leaves + `m - 2` internal `x_k`), whereas the split-graph secant tree adds
    `+1` root slope and `+2` auxiliary variables `(λ_k, y_k)` at each of the `m - 2` internal gates,
    totalling `(2*m - 2) + 1 + 2*(m - 2) = 4*m - 5` variables. -/
theorem binary_tree_secant_var_count (m : Nat) (hm : 2 ≤ m) :
    secantTreeVars (2 * m - 2 + 1) (m - 2) = 4 * m - 5 ∧
    secantTreeVars (2 * m - 2 + 1) (m - 2) - (2 * m - 2) = 2 * (m - 2) + 1 := by
  dsimp [secantTreeVars]
  omega

theorem binom_zero_of_lt : ∀ n k : Nat, n < k → binom n k = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | n + 1, 0, h => by omega
  | n + 1, k + 1, h => by
      rw [binom, binom_zero_of_lt n k (by omega), binom_zero_of_lt n (k + 1) (by omega)]

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ n' ih =>
      rw [binom, ih, binom_zero_of_lt n' (n' + 1) (by omega)]

theorem binom_pos (n k : Nat) (hle : k ≤ n) : 0 < binom n k := by
  induction n generalizing k with
  | zero =>
      have hk : k = 0 := by omega
      subst hk
      decide
  | succ n' ih =>
      cases k with
      | zero =>
          simp [binom]
      | succ k' =>
          by_cases hk' : k' = n'
          · subst hk'
            rw [binom_self (k' + 1)]
            decide
          · have h1 : 0 < binom n' k' := ih k' (by omega)
            rw [binom]
            omega

/-- Adding `+1` variable strictly increases the Macaulay monomial envelope for `D ≥ 1`. -/
theorem macaulay_strict_mono_one_var (nVars D : Nat) (hD : 1 ≤ D) :
    macaulayMonomialCount nVars D < macaulayMonomialCount (nVars + 1) D := by
  dsimp [macaulayMonomialCount]
  cases D with
  | zero => omega
  | succ d' =>
      have heq : nVars + 1 + (d' + 1) = (nVars + (d' + 1)) + 1 := by omega
      rw [heq, binom]
      have hpos : 0 < binom (nVars + (d' + 1)) d' := binom_pos _ _ (by omega)
      omega

/-- Adding one secant gate (`+2` auxiliary variables `(λ_k, y_k)`) strictly expands the
    Macaulay binomial `C(n_vars + D, D) < C(n_vars + 2 + D, D)` for every `D ≥ 1`. -/
theorem macaulay_expands_per_secant_gate (nVars D : Nat) (hD : 1 ≤ D) :
    macaulayMonomialCount nVars D < macaulayMonomialCount (nVars + 2) D := by
  have h1 := macaulay_strict_mono_one_var nVars D hD
  have h2 := macaulay_strict_mono_one_var (nVars + 1) D hD
  have hrew : nVars + 1 + 1 = nVars + 2 := by omega
  rw [hrew] at h2
  exact Nat.lt_trans h1 h2

/-- Across `gates ≥ 1` internal secant gates (`+2 * gates` auxiliary variables), the Macaulay
    binomial strictly exceeds the base `nVars` envelope. -/
theorem macaulay_expands_multi_gate (baseVars gates D : Nat) (hg : 1 ≤ gates) (hD : 1 ≤ D) :
    macaulayMonomialCount baseVars D < macaulayMonomialCount (secantTreeVars baseVars gates) D := by
  dsimp [secantTreeVars]
  induction gates with
  | zero => omega
  | succ g ih =>
      cases g with
      | zero =>
          simpa using macaulay_expands_per_secant_gate baseVars D hD
      | succ g' =>
          have hprev : macaulayMonomialCount baseVars D <
              macaulayMonomialCount (baseVars + 2 * (g' + 1)) D := ih (by omega)
          have hnext := macaulay_expands_per_secant_gate (baseVars + 2 * (g' + 1)) D hD
          have heq : baseVars + 2 * (g' + 1) + 2 = baseVars + 2 * (g' + 2) := by omega
          rw [heq] at hnext
          exact Nat.lt_trans hprev hnext

/-- Closed forms `2 * C(D + 2, D) = (D + 2) * (D + 1)` and
    `6 * C(D + 3, D) = (D + 3) * (D + 2) * (D + 1)` for exact Macaulay binomial comparison. -/
theorem two_mul_macaulay_two_vars (D : Nat) :
    2 * macaulayMonomialCount 2 D = (D + 2) * (D + 1) := by
  dsimp [macaulayMonomialCount]
  induction D with
  | zero => decide
  | succ d ih =>
      have hrew : 2 + (d + 1) = (2 + d) + 1 := by omega
      have hb1 : ∀ k, binom (k + 1) k = k + 1 := by
        intro k
        induction k with
        | zero => decide
        | succ k' ihk =>
            rw [binom, ihk, binom_self (k' + 1)]
      have hbase : binom (2 + d) (d + 1) = d + 2 := by
        have h2d : 2 + d = (d + 1) + 1 := by omega
        rw [h2d, hb1 (d + 1)]
      rw [hrew, binom, Nat.mul_add, hbase, ih]
      grind

theorem six_mul_macaulay_three_vars (D : Nat) :
    6 * macaulayMonomialCount 3 D = (D + 3) * (D + 2) * (D + 1) := by
  dsimp [macaulayMonomialCount]
  induction D with
  | zero => decide
  | succ d ih =>
      have hrew : 3 + (d + 1) = (3 + d) + 1 := by omega
      have h2 : binom (3 + d) (d + 1) = macaulayMonomialCount 2 (d + 1) := by
        dsimp [macaulayMonomialCount]
        have ha : 3 + d = 2 + (d + 1) := by omega
        rw [ha]
      have h2val : 6 * binom (3 + d) (d + 1) = 3 * ((d + 3) * (d + 2)) := by
        rw [h2]
        have h6 : 6 * macaulayMonomialCount 2 (d + 1) = 3 * (2 * macaulayMonomialCount 2 (d + 1)) := by
          omega
        have hbase2 := two_mul_macaulay_two_vars (d + 1)
        rw [h6, hbase2]
      rw [hrew, binom, Nat.mul_add, h2val, ih]
      grind

/-- Single-branch cubic-vs-quadratic crossover: even for 3-variable secant (`+1` slope variable)
    at halved degree `d + 1` vs 2-variable dense Semaev at degree `2*d + 1`,
    `C(3 + (d + 1), d + 1) > C(2 + (2*d + 1), 2*d + 1)` for all `d ≥ 4`. -/
theorem secant_macaulay_overtakes_dense_semaev (d : Nat) (hd : 4 ≤ d) :
    macaulayMonomialCount 2 (2 * d + 1) < macaulayMonomialCount 3 (d + 1) := by
  have h_dense := two_mul_macaulay_two_vars (2 * d + 1)
  have h_sec := six_mul_macaulay_three_vars (d + 1)
  let k := d - 4
  have hd_eq : d = k + 4 := by dsimp [k]; omega
  have h_gap :
      (d + 1 + 3) * (d + 1 + 2) * (d + 1 + 1) =
        3 * ((2 * d + 1 + 2) * (2 * d + 1 + 1)) + (k * k * k + 9 * (k * k) + 20 * k + 6) := by
    rw [hd_eq]
    grind
  omega

/-- Four-branch & `+2`-Auxiliary-Variable Universal Dominance Theorem:
    For EVERY `d ≥ 1`:
    1. Across the 4 mandatory sign branches, `4 * C(3 + d + 1, d + 1) > C(2 + 2*d + 1, 2*d + 1)`.
    2. Adding `+2` auxiliary variables (`n_vars = 2 + 2 = 4` or `3 + 2 = 5`) forces even a SINGLE
       branch's Macaulay binomial at degree `d + 1` to strictly exceed dense Semaev at `2*d + 1`! -/
theorem secant_four_branch_and_plus2_aux_dominate_dense (d : Nat) (hd : 1 ≤ d) :
    macaulayMonomialCount 2 (2 * d + 1) < 4 * macaulayMonomialCount 3 (d + 1) ∧
    macaulayMonomialCount 2 (2 * d + 1) < macaulayMonomialCount (secantTreeVars 2 1) (d + 1) ∧
    macaulayMonomialCount 2 (2 * d + 1) < macaulayMonomialCount (secantTreeVars 3 1) (d + 1) := by
  by_cases hd4 : 4 ≤ d
  · have h_single := secant_macaulay_overtakes_dense_semaev d hd4
    have h_m4 := macaulay_strict_mono_one_var 3 (d + 1) (by omega)
    have h_m5 := macaulay_expands_per_secant_gate 3 (d + 1) (by omega)
    have heq4 : secantTreeVars 2 1 = 4 := rfl
    have heq5 : secantTreeVars 3 1 = 5 := rfl
    rw [heq4, heq5]
    refine ⟨by omega, Nat.lt_trans h_single h_m4, Nat.lt_trans h_single h_m5⟩
  · have hd_cases : d = 1 ∨ d = 2 ∨ d = 3 := by omega
    rcases hd_cases with rfl | rfl | rfl <;> decide

/-- Concrete check of all `d ∈ {3, 4, 5, 8}` degrees and Macaulay binomials in the frozen panel:
    - `d = 3`: `D_sec = 4` vs `D_dense = 7`, `C(7,4)=35`, `C(9,4)=126`, `C(11,4)=330` vs `C(9,7)=36`
    - `d = 4`: `D_sec = 5` vs `D_dense = 9`, `C(8,5)=56`, `C(10,5)=252`, `C(12,5)=792` vs `C(11,9)=55`
    - `d = 5`: `D_sec = 6` vs `D_dense = 11`, `C(9,6)=84`, `C(11,6)=462`, `C(13,6)=1716` vs `C(13,11)=78`
    - `d = 8`: `D_sec = 9` vs `D_dense = 17`, `C(12,9)=220`, `C(14,9)=2002`, `C(16,9)=11440` vs `C(19,17)=171` -/
theorem concrete_frozen_panel_macaulay_table :
    (macaulayMonomialCount 3 4 = 35 ∧ macaulayMonomialCount 5 4 = 126 ∧
     macaulayMonomialCount 7 4 = 330 ∧ macaulayMonomialCount 2 7 = 36) ∧
    (macaulayMonomialCount 3 5 = 56 ∧ macaulayMonomialCount 5 5 = 252 ∧
     macaulayMonomialCount 7 5 = 792 ∧ macaulayMonomialCount 2 9 = 55) ∧
    (macaulayMonomialCount 3 6 = 84 ∧ macaulayMonomialCount 5 6 = 462 ∧
     macaulayMonomialCount 7 6 = 1716 ∧ macaulayMonomialCount 2 11 = 78) ∧
    (macaulayMonomialCount 3 9 = 220 ∧ macaulayMonomialCount 5 9 = 2002 ∧
     macaulayMonomialCount 7 9 = 11440 ∧ macaulayMonomialCount 2 17 = 171) := by
  decide

#print axioms secant_group_law_on_curve
#print axioms secant_third_intersection_iff_vieta
#print axioms secant_target_pinned_cubic_identity
#print axioms secant_system_soundness
#print axioms secant_system_completeness
#print axioms secant_top_vanishes_at_d_add_one
#print axioms secant_top_survives_at_d
#print axioms dense_semaev_top_vanishes_at_two_d_add_one
#print axioms dense_semaev_top_survives_at_two_d
#print axioms homogeneous_and_f4_degree_reduction
#print axioms binary_tree_secant_var_count
#print axioms macaulay_expands_per_secant_gate
#print axioms macaulay_expands_multi_gate
#print axioms secant_macaulay_overtakes_dense_semaev
#print axioms secant_four_branch_and_plus2_aux_dominate_dense
#print axioms concrete_frozen_panel_macaulay_table

end SplitGraphSecantE2e
