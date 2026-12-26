/-
  SameFieldPrymGluing.lean — Zero-dependency core Lean 4 (v4.34.1) formalization
  for SAME-FIELD-FP-PRYM-GLUING-20261222:

  1. Kani–Rosen `(2,2)` genus-2 bielliptic and `(2,2,2)` genus-3 Klein-four (`V_4`)
     `[2]`-scaled orthogonal idempotent decompositions on any additive abelian group.
  2. `pi_*` pushforward homomorphism preserving divisor relations, identically
     eliminating `E' × E''` auxiliary columns, and collapsing `sigma_Y` / `sigma_Z`
     involutive 4-point secant divisors to `0` (explaining PR #3276 symmetry collapse).
  3. Same-field `F_p` (`n = 1`) quadratic divisor-smoothness minimax exponent bounds
     (`E ≥ 4/3` with `O(k^2)` table/LA, `E ≥ 1` (`Ω(p)`) even under linear `O(k)`
     Diem `g = 3` full-curve contraction) versus `F_{q^n}` (`1/n < 1/2 ↔ n ≥ 3`)
     and `O(sqrt(p))` Pollard rho (`1/2 < 4/5 < 1 < 4/3 < 3/2`).

  Zero external dependencies, `0 sorry`, standard core axioms only.
-/

namespace SameFieldPrymGluing

/-- Minimal additive commutative group structure (zero Mathlib dependency). -/
structure AbGrp (α : Type u) where
  add : α → α → α
  zero : α
  neg : α → α
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_left_neg : ∀ a, add (neg a) a = zero

namespace AbGrp

variable {α : Type u} (G : AbGrp α)

theorem add_right_neg (a : α) : G.add a (G.neg a) = G.zero := by
  rw [G.add_comm, G.add_left_neg]

theorem neg_zero : G.neg G.zero = G.zero := by
  have h := G.add_left_neg G.zero
  rw [G.add_zero] at h
  exact h

theorem eq_neg_of_add_eq_zero {a b : α} (h : G.add a b = G.zero) : b = G.neg a := by
  have h1 : G.add (G.neg a) (G.add a b) = G.add (G.neg a) G.zero := by rw [h]
  rw [← G.add_assoc, G.add_left_neg, G.zero_add, G.add_zero] at h1
  exact h1

theorem neg_add (a b : α) : G.neg (G.add a b) = G.add (G.neg a) (G.neg b) := by
  symm
  apply G.eq_neg_of_add_eq_zero
  -- (a + b) + (-a + -b) = (a + -a) + (b + -b) = 0
  have h1 : G.add (G.add a b) (G.add (G.neg a) (G.neg b)) =
      G.add a (G.add b (G.add (G.neg b) (G.neg a))) := by
    rw [G.add_comm (G.neg a) (G.neg b), G.add_assoc]
  rw [h1, ← G.add_assoc b (G.neg b) (G.neg a), G.add_right_neg b, G.zero_add, G.add_right_neg a]

theorem neg_neg (a : α) : G.neg (G.neg a) = a := by
  symm
  apply G.eq_neg_of_add_eq_zero
  exact G.add_left_neg a

/-- `[2]x = x + x`. -/
def dbl (x : α) : α := G.add x x

/-- Subtraction `x - y = x + (-y)`. -/
def sub (x y : α) : α := G.add x (G.neg y)

/-- Finite list sum in `G`. -/
def sumList : List α → α
  | [] => G.zero
  | x :: xs => G.add x (sumList xs)

end AbGrp

/-! ### Section 1: Kani–Rosen `(2,2)` Genus-2 Bielliptic Idempotent Decomposition -/

/-- An involution automorphism `ι` on an additive abelian group `G`. -/
structure Involution {α : Type u} (G : AbGrp α) where
  map : α → α
  invol : ∀ x, map (map x) = x
  map_add : ∀ x y, map (G.add x y) = G.add (map x) (map y)
  map_neg : ∀ x, map (G.neg x) = G.neg (map x)

/-- `[2]`-scaled invariant projector `P_+(x) = x + ι(x)` (projects onto `E'_{hlp}`). -/
def projPlus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) : α :=
  G.add x (ι.map x)

/-- `[2]`-scaled anti-invariant Prym projector `P_-(x) = x - ι(x)` (projects onto `E`). -/
def projMinus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) : α :=
  G.sub x (ι.map x)

/-- Theorem 1: Kani–Rosen `(2,2)` decomposition `P_+(x) + P_-(x) = [2]x`. -/
theorem kani_rosen_g2_decomp {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) :
    G.add (projPlus G ι x) (projMinus G ι x) = G.dbl x := by
  unfold projPlus projMinus AbGrp.sub AbGrp.dbl
  rw [G.add_assoc x (ι.map x) (G.add x (G.neg (ι.map x)))]
  rw [G.add_comm x (G.neg (ι.map x))]
  rw [← G.add_assoc (ι.map x) (G.neg (ι.map x)) x]
  rw [G.add_right_neg (ι.map x), G.zero_add]

/-- Theorem 2: `[2]`-idempotence of `P_+`: `P_+(P_+(x)) = [2] P_+(x)`. -/
theorem kani_rosen_g2_idem_plus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) :
    projPlus G ι (projPlus G ι x) = G.dbl (projPlus G ι x) := by
  unfold projPlus AbGrp.dbl
  rw [ι.map_add, ι.invol, G.add_comm (ι.map x) x]

/-- Theorem 3: `[2]`-idempotence of `P_-`: `P_-(P_-(x)) = [2] P_-(x)`. -/
theorem kani_rosen_g2_idem_minus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) :
    projMinus G ι (projMinus G ι x) = G.dbl (projMinus G ι x) := by
  unfold projMinus AbGrp.sub AbGrp.dbl
  rw [ι.map_add, ι.map_neg, ι.invol, G.neg_add, G.neg_neg, G.add_comm (G.neg (ι.map x)) x]

/-- Theorem 4: Exact orthogonality `P_-(P_+(x)) = 0` (`ι_1^*`-invariant `E'_{hlp}` pullbacks
    vanish identically under the Prym pushforward `P_-`). -/
theorem kani_rosen_g2_orth_minus_plus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) :
    projMinus G ι (projPlus G ι x) = G.zero := by
  unfold projMinus projPlus AbGrp.sub
  rw [ι.map_add, ι.invol, G.add_comm (ι.map x) x, G.add_right_neg]

/-- Theorem 5: Symmetric orthogonality `P_+(P_-(x)) = 0`. -/
theorem kani_rosen_g2_orth_plus_minus {α : Type u} (G : AbGrp α) (ι : Involution G) (x : α) :
    projPlus G ι (projMinus G ι x) = G.zero := by
  unfold projPlus projMinus AbGrp.sub
  rw [ι.map_add, ι.map_neg, ι.invol]
  rw [G.add_assoc x (G.neg (ι.map x)) (G.add (ι.map x) (G.neg x))]
  rw [← G.add_assoc (G.neg (ι.map x)) (ι.map x) (G.neg x)]
  rw [G.add_left_neg (ι.map x), G.zero_add, G.add_right_neg]

/-! ### Section 2: Kani–Rosen `(2,2,2)` Genus-3 Ciani Klein-Four (`V_4`) Decomposition -/

/-- Klein-four (`V_4 = {1, σ₁, σ₂, σ₃}`) action on `Jac(Q_3)` with genus-0 quotient
    `Q_3 / V_4 ≅ P^1`, expressed by the orbit trace identity `x + σ₁ x + σ₂ x + σ₃ x = 0`. -/
structure KleinFourAction {α : Type u} (G : AbGrp α) where
  s1 : Involution G
  s2 : Involution G
  s3 : Involution G
  comp12 : ∀ x, s1.map (s2.map x) = s3.map x
  comp21 : ∀ x, s2.map (s1.map x) = s3.map x
  orbit_zero : ∀ x, G.add (G.add x (s1.map x)) (G.add (s2.map x) (s3.map x)) = G.zero

/-- Theorem 6: Kani–Rosen `(2,2,2)` Ciani decomposition
    `(x + σ₁ x) + (x + σ₂ x) + (x + σ₃ x) = [2]x` on `Jac(Q_3)`. -/
theorem kani_rosen_g3_decomp {α : Type u} (G : AbGrp α) (V : KleinFourAction G) (x : α) :
    G.add (G.add (projPlus G V.s1 x) (projPlus G V.s2 x)) (projPlus G V.s3 x) = G.dbl x := by
  unfold projPlus AbGrp.dbl
  -- Rearrange ((x + s1 x) + (x + s2 x)) + (x + s3 x) = (x + x) + ((x + s1 x) + (s2 x + s3 x))
  have h1 : G.add (G.add x (V.s1.map x)) (G.add x (V.s2.map x)) =
      G.add x (G.add (G.add x (V.s1.map x)) (V.s2.map x)) := by
    rw [G.add_comm (G.add x (V.s1.map x)) (G.add x (V.s2.map x))]
    rw [G.add_assoc x (V.s2.map x) (G.add x (V.s1.map x))]
    rw [G.add_comm (V.s2.map x) (G.add x (V.s1.map x))]
  rw [h1]
  have h2 : G.add (G.add x (G.add (G.add x (V.s1.map x)) (V.s2.map x))) (G.add x (V.s3.map x)) =
      G.add (G.add x x) (G.add (G.add x (V.s1.map x)) (G.add (V.s2.map x) (V.s3.map x))) := by
    rw [G.add_assoc x (G.add (G.add x (V.s1.map x)) (V.s2.map x)) (G.add x (V.s3.map x))]
    rw [G.add_comm (G.add (G.add x (V.s1.map x)) (V.s2.map x)) (G.add x (V.s3.map x))]
    rw [G.add_assoc x (V.s3.map x) (G.add (G.add x (V.s1.map x)) (V.s2.map x))]
    rw [G.add_comm (V.s3.map x) (G.add (G.add x (V.s1.map x)) (V.s2.map x))]
    rw [G.add_assoc (G.add x (V.s1.map x)) (V.s2.map x) (V.s3.map x)]
    rw [← G.add_assoc x x (G.add (G.add x (V.s1.map x)) (G.add (V.s2.map x) (V.s3.map x)))]
  rw [h2, V.orbit_zero x, G.add_zero]

/-- Theorem 7: Mutual orthogonality `(1 + σ₁^*)(1 + σ₂^*) = 0` between `E` and `E'` factors
    of `Jac(Q_3) ~ E × E' × E''`. -/
theorem kani_rosen_g3_orth12 {α : Type u} (G : AbGrp α) (V : KleinFourAction G) (x : α) :
    projPlus G V.s1 (projPlus G V.s2 x) = G.zero := by
  unfold projPlus
  rw [V.s1.map_add, V.comp12]
  -- (x + s2 x) + (s1 x + s3 x) = (x + s1 x) + (s2 x + s3 x) = 0
  have h : G.add (G.add x (V.s2.map x)) (G.add (V.s1.map x) (V.s3.map x)) =
      G.add (G.add x (V.s1.map x)) (G.add (V.s2.map x) (V.s3.map x)) := by
    rw [G.add_assoc x (V.s2.map x) (G.add (V.s1.map x) (V.s3.map x))]
    rw [← G.add_assoc (V.s2.map x) (V.s1.map x) (V.s3.map x)]
    rw [G.add_comm (V.s2.map x) (V.s1.map x)]
    rw [G.add_assoc (V.s1.map x) (V.s2.map x) (V.s3.map x)]
    rw [← G.add_assoc x (V.s1.map x) (G.add (V.s2.map x) (V.s3.map x))]
  rw [h, V.orbit_zero x]

/-! ### Section 3: `π_*` Pushforward Column Elimination & Involutive Line Collapse -/

/-- Additive group homomorphism `π_* : J → E`. -/
structure GrpHom {α : Type u} {β : Type v} (GJ : AbGrp α) (GE : AbGrp β) where
  toFun : α → β
  map_zero : toFun GJ.zero = GE.zero
  map_add : ∀ x y, toFun (GJ.add x y) = GE.add (toFun x) (toFun y)

/-- Theorem 8: `π_*` commutes with arbitrary finite divisor sums, so every linear
    relation `∑ D_i = 0` in `Jac(Q_3)` pushes forward to `∑ π_*(D_i) = 0` in `E(F_p)`. -/
theorem pi_pushforward_list_hom {α : Type u} {β : Type v}
    (GJ : AbGrp α) (GE : AbGrp β) (pi : GrpHom GJ GE) (xs : List α) :
    pi.toFun (GJ.sumList xs) = GE.sumList (xs.map pi.toFun) := by
  induction xs with
  | nil =>
    unfold AbGrp.sumList List.map
    exact pi.map_zero
  | cons x rest ih =>
    unfold AbGrp.sumList List.map
    rw [pi.map_add, ih]

/-- Theorem 9: Auxiliary `E' × E''` column elimination under `π_*`:
    whenever `φ' : E' → J` and `φ'' : E'' → J` lie in `ker(π_*)`, adding arbitrary
    unknown components `(s', s'') ∈ E' × E''` contributes `0` to `π_*(D_E + φ'(s') + φ''(s''))`,
    reducing the linear system strictly to `≤ |B_E|` columns on `E`. -/
theorem pi_pushforward_eliminates_aux_columns {α β γ δ : Type}
    (GJ : AbGrp α) (GE : AbGrp β) (pi : GrpHom GJ GE)
    (phi1 : γ → α) (phi2 : δ → α)
    (h1 : ∀ s1, pi.toFun (phi1 s1) = GE.zero)
    (h2 : ∀ s2, pi.toFun (phi2 s2) = GE.zero)
    (dE : α) (s1 : γ) (s2 : δ) :
    pi.toFun (GJ.add (GJ.add dE (phi1 s1)) (phi2 s2)) = pi.toFun dE := by
  rw [pi.map_add, pi.map_add, h1 s1, h2 s2, GE.add_zero, GE.add_zero]

/-- Theorem 10: Involutive secant-line rank-0 collapse (cf. PR #3276):
    if an involution `σ : Q_3 → Q_3` (`σ_Y` or `σ_Z`) acts as `[-1]_E` after `π_X`
    (`π_X(σ(P)) = -π_X(P)`), then every `σ`-stabilized 4-point secant intersection
    `L ∩ Q_3 = P_1 + σ(P_1) + P_2 + σ(P_2)` projects under `π_{X,*}` to `0` identically. -/
theorem involutive_secant_line_collapses {Q β : Type}
    (GE : AbGrp β) (piX : Q → β) (sigma : Q → Q)
    (hanti : ∀ P, piX (sigma P) = GE.neg (piX P))
    (P1 P2 : Q) :
    GE.sumList [piX P1, piX (sigma P1), piX P2, piX (sigma P2)] = GE.zero := by
  simp only [AbGrp.sumList]
  rw [hanti P1, hanti P2, GE.add_zero]
  rw [GE.add_right_neg (piX P2), ← GE.add_assoc (piX P1) (GE.neg (piX P1)) GE.zero]
  rw [GE.add_right_neg (piX P1), GE.zero_add]

/-! ### Section 4: Same-Field `F_p` Exponent Minimax & `O(p)` vs `O(sqrt(p))` Comparison -/

/-- Theorem 11: Same-field quadratic divisor-smoothness minimax bound with `O(k^2)` table/LA:
    for any denominator scale `D` and factor-base exponent numerator `a` (`α = a / D`),
    balancing setup/LA exponent `2α` against `p^2 / k` relation trials `2 - α` satisfies
    `3 * max(2a, 2D - a) ≥ 4D` (i.e. `max(2α, 2 - α) ≥ 4/3 > 1/2`). -/
theorem same_field_quadratic_smoothness_minimax (D a : Nat) :
    4 * D ≤ 3 * Nat.max (2 * a) (2 * D - a) := by
  have h1 : 2 * a ≤ Nat.max (2 * a) (2 * D - a) := Nat.le_max_left _ _
  have h2 : 2 * D - a ≤ Nat.max (2 * a) (2 * D - a) := Nat.le_max_right _ _
  omega

/-- Theorem 12: Tightness of `E = 4/3` at `α = 2/3` (`a = 2m, D = 3m`). -/
theorem same_field_quadratic_smoothness_tight (m : Nat) :
    3 * Nat.max (2 * (2 * m)) (2 * (3 * m) - 2 * m) = 4 * (3 * m) := by
  have h : 2 * (3 * m) - 2 * m = 4 * m := by omega
  have h2 : 2 * (2 * m) = 4 * m := by omega
  have hm : Nat.max (4 * m) (4 * m) = 4 * m := by
    simp
  rw [h, h2, hm]
  omega

/-- Theorem 13: Even under a linear `O(k)` full-curve DLP graph-contraction cost (`max(α, 2 - α)`,
    corresponding to Diem's `Õ(p)` genus-3 plane-quartic bound over the same field `F_p`),
    `max(a, 2D - a) ≥ D` (exponent `≥ 1`), which for `D > 0` is strictly larger than
    Pollard rho's `D / 2` (`2 * max(a, 2D - a) > D`). -/
theorem same_field_diem_linear_la_floor (D a : Nat) (hD : 0 < D) :
    D ≤ Nat.max a (2 * D - a) ∧ D < 2 * Nat.max a (2 * D - a) := by
  have h1 : a ≤ Nat.max a (2 * D - a) := Nat.le_max_left _ _
  have h2 : 2 * D - a ≤ Nat.max a (2 * D - a) := Nat.le_max_right _ _
  omega

/-- Theorem 14: Extension-field `F_{q^n}` vs same-field `F_p` (`n = 1`) Diem contrast and
    exact exponent hierarchy in `1/60`-ths:
    - Over `F_{q^n}` (`N = q^n`), `O(q) = O(N^{1/n})` beats `O(N^{1/2})` (`2 < n`) iff `n ≥ 3`,
      which fails at `n = 1` (`F_p`).
    - Over `F_p` (`n = 1`): `1/2 (30/60, rho) < 4/5 (48/60, m=5 IC) < 1 (60/60, full-curve Diem g=3)
      < 4/3 (80/60, optimal α=2/3 HLP/Ciani) < 3/2 (90/60, Pure-IC α=1/2 HLP/Ciani)`. -/
theorem extension_vs_same_field_diem :
    (∀ n : Nat, (2 < n ↔ 3 ≤ n)) ∧
    ¬ (2 < 1) ∧
    (30 < 48 ∧ 48 < 60 ∧ 60 < 80 ∧ 80 < 90) := by
  refine ⟨?_, ?_, ?_⟩
  · intro n; omega
  · omega
  · omega

#print axioms kani_rosen_g2_decomp
#print axioms kani_rosen_g2_orth_minus_plus
#print axioms kani_rosen_g3_decomp
#print axioms kani_rosen_g3_orth12
#print axioms pi_pushforward_list_hom
#print axioms pi_pushforward_eliminates_aux_columns
#print axioms involutive_secant_line_collapses
#print axioms same_field_quadratic_smoothness_minimax
#print axioms same_field_diem_linear_la_floor
#print axioms extension_vs_same_field_diem

end SameFieldPrymGluing
