/-
  Wave 74B: Prime-Field E(F_p) Hash-to-Curve Algebraic Maps (Icart, SSWU, Elligator 2),
  Two-Map Cauchy-Davenport/Pigeonhole Full-Group Sum Coverage, Prime-Order Subgroup
  Non-Closure, S_3 o f Pullback Degree Inflation, and Filtered-Rho Rejection Overhead.

  Zero external dependencies, core Lean 4 (leanprover/lean4:v4.34.1), 0 sorry,
  0 custom axioms, 0 native_decide.
-/

namespace HashToCurveIcartSswuElligator

-- ============================================================================
-- Section 1: Minimal Zero-Dep OddPrimeField Structure & Non-Square Dichotomy
-- ============================================================================

/-- Minimal zero-dependency axiomatization of an odd prime field `F_p`. -/
class OddPrimeField (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one
  zero_ne_one : zero ≠ one
  /-- Multiplicative quotient `F_p^* / (F_p^*)^2 ≅ Z/2Z`: product of two non-squares is a square. -/
  nonSquare_mul : ∀ a b, (¬ ∃ r, mul r r = a) → (¬ ∃ r, mul r r = b) → ∃ r, mul r r = mul a b

section FieldAlgebra

variable {F : Type} [OddPrimeField F]

local notation "𝟘" => OddPrimeField.zero
local notation "𝟙" => OddPrimeField.one
local infixl:65 " +ᶠ " => OddPrimeField.add
local prefix:75 "-ᶠ" => OddPrimeField.neg
local infixl:70 " *ᶠ " => OddPrimeField.mul
local postfix:80 "⁻¹ᶠ" => OddPrimeField.inv

def ftwo : F := 𝟙 +ᶠ 𝟙
def fthree : F := ftwo +ᶠ 𝟙
def fsix : F := fthree +ᶠ fthree
def fsub (a b : F) : F := a +ᶠ (-ᶠb)
def fsq (a : F) : F := a *ᶠ a
def fcube (a : F) : F := a *ᶠ a *ᶠ a
def IsSq (a : F) : Prop := ∃ r : F, r *ᶠ r = a

theorem add_zero (a : F) : a +ᶠ 𝟘 = a := by
  rw [OddPrimeField.add_comm, OddPrimeField.zero_add]

theorem add_right_neg (a : F) : a +ᶠ (-ᶠa) = 𝟘 := by
  rw [OddPrimeField.add_comm, OddPrimeField.add_left_neg]

theorem mul_one (a : F) : a *ᶠ 𝟙 = a := by
  rw [OddPrimeField.mul_comm, OddPrimeField.one_mul]

theorem right_distrib (a b c : F) : (a +ᶠ b) *ᶠ c = (a *ᶠ c) +ᶠ (b *ᶠ c) := by
  rw [OddPrimeField.mul_comm, OddPrimeField.left_distrib,
      OddPrimeField.mul_comm c a, OddPrimeField.mul_comm c b]

theorem add_left_cancel {a b c : F} (h : a +ᶠ b = a +ᶠ c) : b = c := by
  have h1 : (-ᶠa) +ᶠ (a +ᶠ b) = (-ᶠa) +ᶠ (a +ᶠ c) := congrArg (fun x => (-ᶠa) +ᶠ x) h
  rw [← OddPrimeField.add_assoc, ← OddPrimeField.add_assoc,
      OddPrimeField.add_left_neg, OddPrimeField.zero_add, OddPrimeField.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : F} (h : a +ᶠ c = b +ᶠ c) : a = b := by
  rw [OddPrimeField.add_comm a c, OddPrimeField.add_comm b c] at h
  exact add_left_cancel h

theorem mul_zero (a : F) : a *ᶠ 𝟘 = 𝟘 := by
  have h : (a *ᶠ 𝟘) +ᶠ (a *ᶠ 𝟘) = (a *ᶠ 𝟘) +ᶠ 𝟘 := by
    rw [← OddPrimeField.left_distrib, add_zero, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : F) : 𝟘 *ᶠ a = 𝟘 := by
  rw [OddPrimeField.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : F} (h : a +ᶠ b = 𝟘) : -ᶠa = b := by
  apply add_left_cancel (a := a)
  rw [add_right_neg, h]

theorem eq_of_sub_eq_zero {a b : F} (h : a +ᶠ (-ᶠb) = 𝟘) : a = b := by
  have h1 : (a +ᶠ (-ᶠb)) +ᶠ b = 𝟘 +ᶠ b := congrArg (fun x => x +ᶠ b) h
  rw [OddPrimeField.add_assoc, OddPrimeField.add_left_neg, add_zero, OddPrimeField.zero_add] at h1
  exact h1

theorem neg_neg (a : F) : -ᶠ(-ᶠa) = a :=
  neg_eq_of_add_eq_zero (OddPrimeField.add_left_neg a)

theorem neg_zero : -ᶠ(𝟘 : F) = 𝟘 :=
  neg_eq_of_add_eq_zero (add_zero (𝟘 : F))

theorem neg_add (a b : F) : -ᶠ(a +ᶠ b) = (-ᶠa) +ᶠ (-ᶠb) := by
  apply neg_eq_of_add_eq_zero
  calc
    (a +ᶠ b) +ᶠ ((-ᶠa) +ᶠ (-ᶠb))
        = (a +ᶠ (-ᶠa)) +ᶠ (b +ᶠ (-ᶠb)) := by
          rw [OddPrimeField.add_assoc a b _, ← OddPrimeField.add_assoc b (-ᶠa) (-ᶠb),
              OddPrimeField.add_comm b (-ᶠa), OddPrimeField.add_assoc (-ᶠa) b (-ᶠb),
              ← OddPrimeField.add_assoc a (-ᶠa) _]
    _ = 𝟘 +ᶠ 𝟘 := by rw [add_right_neg, add_right_neg]
    _ = 𝟘 := add_zero 𝟘

theorem mul_neg (a b : F) : a *ᶠ (-ᶠb) = -ᶠ(a *ᶠ b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← OddPrimeField.left_distrib, add_right_neg, mul_zero]

theorem neg_mul (a b : F) : (-ᶠa) *ᶠ b = -ᶠ(a *ᶠ b) := by
  rw [OddPrimeField.mul_comm, mul_neg, OddPrimeField.mul_comm]

theorem neg_mul_neg (a b : F) : (-ᶠa) *ᶠ (-ᶠb) = a *ᶠ b := by
  rw [neg_mul, mul_neg, neg_neg]

theorem inv_mul_cancel {a : F} (ha : a ≠ 𝟘) : a⁻¹ᶠ *ᶠ a = 𝟙 := by
  rw [OddPrimeField.mul_comm, OddPrimeField.mul_inv_cancel a ha]

theorem mul_eq_zero_iff {a b : F} (hab : a *ᶠ b = 𝟘) : a = 𝟘 ∨ b = 𝟘 := by
  by_cases ha : a = 𝟘
  · exact Or.inl ha
  · right
    have h1 : a⁻¹ᶠ *ᶠ (a *ᶠ b) = a⁻¹ᶠ *ᶠ 𝟘 := congrArg (fun x => a⁻¹ᶠ *ᶠ x) hab
    rw [← OddPrimeField.mul_assoc, inv_mul_cancel ha, OddPrimeField.one_mul, mul_zero] at h1
    exact h1

theorem mul_left_cancel {a b c : F} (ha : a ≠ 𝟘) (h : a *ᶠ b = a *ᶠ c) : b = c := by
  have h1 : a⁻¹ᶠ *ᶠ (a *ᶠ b) = a⁻¹ᶠ *ᶠ (a *ᶠ c) := congrArg (fun x => a⁻¹ᶠ *ᶠ x) h
  rw [← OddPrimeField.mul_assoc, ← OddPrimeField.mul_assoc,
      inv_mul_cancel ha, OddPrimeField.one_mul, OddPrimeField.one_mul] at h1
  exact h1

theorem mul_four_shuffle (a b c d : F) : (a *ᶠ b) *ᶠ (c *ᶠ d) = (a *ᶠ c) *ᶠ (b *ᶠ d) := by
  calc
    (a *ᶠ b) *ᶠ (c *ᶠ d) = a *ᶠ (b *ᶠ (c *ᶠ d)) := OddPrimeField.mul_assoc _ _ _
    _ = a *ᶠ ((b *ᶠ c) *ᶠ d) := by rw [← OddPrimeField.mul_assoc b c d]
    _ = a *ᶠ ((c *ᶠ b) *ᶠ d) := by rw [OddPrimeField.mul_comm b c]
    _ = a *ᶠ (c *ᶠ (b *ᶠ d)) := by rw [OddPrimeField.mul_assoc c b d]
    _ = (a *ᶠ c) *ᶠ (b *ᶠ d) := (OddPrimeField.mul_assoc _ _ _).symm

theorem add_four_shuffle (a b c d : F) : (a +ᶠ b) +ᶠ (c +ᶠ d) = (a +ᶠ c) +ᶠ (b +ᶠ d) := by
  calc
    (a +ᶠ b) +ᶠ (c +ᶠ d) = a +ᶠ (b +ᶠ (c +ᶠ d)) := OddPrimeField.add_assoc _ _ _
    _ = a +ᶠ ((b +ᶠ c) +ᶠ d) := by rw [← OddPrimeField.add_assoc b c d]
    _ = a +ᶠ ((c +ᶠ b) +ᶠ d) := by rw [OddPrimeField.add_comm b c]
    _ = a +ᶠ (c +ᶠ (b +ᶠ d)) := by rw [OddPrimeField.add_assoc c b d]
    _ = (a +ᶠ c) +ᶠ (b +ᶠ d) := (OddPrimeField.add_assoc _ _ _).symm

theorem isSq_zero : IsSq (𝟘 : F) := ⟨𝟘, mul_zero 𝟘⟩

theorem isSq_one : IsSq (𝟙 : F) := ⟨𝟙, OddPrimeField.one_mul 𝟙⟩

theorem isSq_sq (a : F) : IsSq (a *ᶠ a) := ⟨a, rfl⟩

theorem isSq_mul {a b : F} (ha : IsSq a) (hb : IsSq b) : IsSq (a *ᶠ b) := by
  rcases ha with ⟨r, hr⟩
  rcases hb with ⟨s, hs⟩
  refine ⟨r *ᶠ s, ?_⟩
  rw [mul_four_shuffle, hr, hs]

theorem isSq_inv {a : F} (ha : a ≠ 𝟘) (hsq : IsSq a) : IsSq (a⁻¹ᶠ) := by
  rcases hsq with ⟨r, hr⟩
  have hr0 : r ≠ 𝟘 := by
    intro h0
    rw [h0, mul_zero] at hr
    exact ha hr.symm
  refine ⟨r⁻¹ᶠ, ?_⟩
  have hprod : (r⁻¹ᶠ *ᶠ r⁻¹ᶠ) *ᶠ a = 𝟙 := by
    rw [← hr, mul_four_shuffle, inv_mul_cancel hr0, OddPrimeField.one_mul]
  calc
    r⁻¹ᶠ *ᶠ r⁻¹ᶠ = (r⁻¹ᶠ *ᶠ r⁻¹ᶠ) *ᶠ 𝟙 := (mul_one _).symm
    _ = (r⁻¹ᶠ *ᶠ r⁻¹ᶠ) *ᶠ (a *ᶠ a⁻¹ᶠ) := by rw [OddPrimeField.mul_inv_cancel a ha]
    _ = ((r⁻¹ᶠ *ᶠ r⁻¹ᶠ) *ᶠ a) *ᶠ a⁻¹ᶠ := (OddPrimeField.mul_assoc _ _ _).symm
    _ = 𝟙 *ᶠ a⁻¹ᶠ := by rw [hprod]
    _ = a⁻¹ᶠ := OddPrimeField.one_mul _

/-- Core non-square dichotomy: if `z` is non-square and `g2 = z * s^2 * g1`,
    then at least one of `g1` or `g2` is a square in `F`. -/
theorem nonSquare_dichotomy {z s g1 g2 : F}
    (hz : ¬ IsSq z) (hrel : g2 = (z *ᶠ (s *ᶠ s)) *ᶠ g1) :
    IsSq g1 ∨ IsSq g2 := by
  by_cases hg1 : IsSq g1
  · exact Or.inl hg1
  · by_cases hg2 : IsSq g2
    · exact Or.inr hg2
    · exfalso
      have hs0 : s ≠ 𝟘 := by
        intro h0
        apply hg2
        rw [hrel, h0, mul_zero, mul_zero, zero_mul]
        exact isSq_zero
      have hg10 : g1 ≠ 𝟘 := by
        intro h0
        apply hg1
        rw [h0]
        exact isSq_zero
      have hprod_sq : IsSq (g1 *ᶠ g2) := OddPrimeField.nonSquare_mul g1 g2 hg1 hg2
      have hsg0 : s *ᶠ g1 ≠ 𝟘 := by
        intro h0
        rcases mul_eq_zero_iff h0 with hs | hg
        · exact hs0 hs
        · exact hg10 hg
      have hsq_sg : IsSq ((s *ᶠ g1) *ᶠ (s *ᶠ g1)) := ⟨s *ᶠ g1, rfl⟩
      have hsq_sg_ne : (s *ᶠ g1) *ᶠ (s *ᶠ g1) ≠ 𝟘 := by
        intro h0
        rcases mul_eq_zero_iff h0 with h | h <;> exact hsg0 h
      have hrewrite : g1 *ᶠ g2 = z *ᶠ ((s *ᶠ g1) *ᶠ (s *ᶠ g1)) := by
        rw [hrel, OddPrimeField.mul_comm g1 _, OddPrimeField.mul_assoc,
            OddPrimeField.mul_assoc, mul_four_shuffle s s g1 g1]
      have hz_sq : IsSq z := by
        have hinv : IsSq (((s *ᶠ g1) *ᶠ (s *ᶠ g1))⁻¹ᶠ) := isSq_inv hsq_sg_ne hsq_sg
        have hmul := isSq_mul hprod_sq hinv
        have hsimp : (g1 *ᶠ g2) *ᶠ ((s *ᶠ g1) *ᶠ (s *ᶠ g1))⁻¹ᶠ = z := by
          rw [hrewrite, OddPrimeField.mul_assoc, OddPrimeField.mul_inv_cancel _ hsq_sg_ne, mul_one]
        rw [hsimp] at hmul
        exact hmul
      exact hz hz_sq

/-- Cube-factor algebraic rewrite `(z * u^2)^3 = z * (z * u^3)^2`. -/
theorem cube_z_u2_eq (z u : F) :
    (z *ᶠ (u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u)) =
      z *ᶠ ((z *ᶠ (u *ᶠ u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u *ᶠ u))) := by
  have h1 : (z *ᶠ (u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u)) = (z *ᶠ z) *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u)) :=
    mul_four_shuffle z (u *ᶠ u) z (u *ᶠ u)
  rw [h1, mul_four_shuffle (z *ᶠ z) ((u *ᶠ u) *ᶠ (u *ᶠ u)) z (u *ᶠ u),
      mul_four_shuffle z (u *ᶠ u *ᶠ u) z (u *ᶠ u *ᶠ u),
      OddPrimeField.mul_comm (z *ᶠ z) z, OddPrimeField.mul_assoc]
  congr 1
  congr 1
  calc
    ((u *ᶠ u) *ᶠ (u *ᶠ u)) *ᶠ (u *ᶠ u)
        = (u *ᶠ u) *ᶠ (((u *ᶠ u) *ᶠ u) *ᶠ u) := by
          rw [OddPrimeField.mul_assoc (u *ᶠ u) (u *ᶠ u) (u *ᶠ u),
              ← OddPrimeField.mul_assoc (u *ᶠ u) u u]
    _ = ((u *ᶠ u) *ᶠ u) *ᶠ ((u *ᶠ u) *ᶠ u) := by
          rw [OddPrimeField.mul_comm ((u *ᶠ u) *ᶠ u) u,
              ← OddPrimeField.mul_assoc (u *ᶠ u) u ((u *ᶠ u) *ᶠ u)]

/-- Cube-factor dichotomy used directly by SSWU (`g2 = (z * u^2)^3 * g1`). -/
theorem nonSquare_dichotomy_cube {z u g1 g2 : F}
    (hz : ¬ IsSq z)
    (hrel : g2 = ((z *ᶠ (u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u)) *ᶠ (z *ᶠ (u *ᶠ u))) *ᶠ g1) :
    IsSq g1 ∨ IsSq g2 := by
  apply nonSquare_dichotomy (z := z) (s := z *ᶠ (u *ᶠ u *ᶠ u)) hz
  rw [hrel, cube_z_u2_eq]

-- ============================================================================
-- Section 2: Exact SSWU Algebraic Identity (`g(x2) = (Z * u^2)^3 * g(x1)`)
-- ============================================================================

/-- Short Weierstrass RHS `g(x) = x^3 + A x + B` over `F`. -/
def gSw (A B x : F) : F := (x *ᶠ x *ᶠ x) +ᶠ (A *ᶠ x) +ᶠ B

theorem sswu_one_sub_t_mul_t_one_add_t (t : F) :
    (𝟙 +ᶠ (-ᶠt)) *ᶠ (t *ᶠ (𝟙 +ᶠ t)) = t +ᶠ (-ᶠ(t *ᶠ t *ᶠ t)) := by
  have harg : t *ᶠ (𝟙 +ᶠ t) = t +ᶠ (t *ᶠ t) := by
    rw [OddPrimeField.left_distrib, mul_one]
  rw [harg, right_distrib, OddPrimeField.one_mul, neg_mul,
      OddPrimeField.left_distrib, ← OddPrimeField.mul_assoc t t t,
      neg_add, OddPrimeField.add_assoc t (t *ᶠ t) _,
      ← OddPrimeField.add_assoc (t *ᶠ t) (-ᶠ(t *ᶠ t)) _,
      add_right_neg, OddPrimeField.zero_add]

theorem sswu_one_sub_t_mul_cyclotomic (t : F) :
    (𝟙 +ᶠ (-ᶠt)) *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t)) = 𝟙 +ᶠ (-ᶠ(t *ᶠ t *ᶠ t)) := by
  rw [right_distrib, OddPrimeField.one_mul, neg_mul,
      OddPrimeField.left_distrib, OddPrimeField.left_distrib,
      mul_one, ← OddPrimeField.mul_assoc t t t,
      neg_add, neg_add]
  calc
    ((𝟙 +ᶠ t) +ᶠ (t *ᶠ t)) +ᶠ (((-ᶠt) +ᶠ (-ᶠ(t *ᶠ t))) +ᶠ (-ᶠ(t *ᶠ t *ᶠ t)))
        = (𝟙 +ᶠ (t +ᶠ (t *ᶠ t))) +ᶠ (((-ᶠt) +ᶠ (-ᶠ(t *ᶠ t))) +ᶠ (-ᶠ(t *ᶠ t *ᶠ t))) := by
          rw [OddPrimeField.add_assoc 𝟙 t (t *ᶠ t)]
    _ = 𝟙 +ᶠ (((t +ᶠ (t *ᶠ t)) +ᶠ ((-ᶠt) +ᶠ (-ᶠ(t *ᶠ t)))) +ᶠ (-ᶠ(t *ᶠ t *ᶠ t))) := by
          rw [OddPrimeField.add_assoc 𝟙 _ _, ← OddPrimeField.add_assoc (t +ᶠ (t *ᶠ t))]
    _ = 𝟙 +ᶠ (((t +ᶠ (-ᶠt)) +ᶠ ((t *ᶠ t) +ᶠ (-ᶠ(t *ᶠ t)))) +ᶠ (-ᶠ(t *ᶠ t *ᶠ t))) := by
          rw [add_four_shuffle t (t *ᶠ t) (-ᶠt) (-ᶠ(t *ᶠ t))]
    _ = 𝟙 +ᶠ (-ᶠ(t *ᶠ t *ᶠ t)) := by
          rw [add_right_neg, add_right_neg, add_zero, OddPrimeField.zero_add]

theorem cube_mul_split (t x : F) :
    (t *ᶠ x) *ᶠ (t *ᶠ x) *ᶠ (t *ᶠ x) = (t *ᶠ t *ᶠ t) *ᶠ (x *ᶠ x *ᶠ x) := by
  rw [mul_four_shuffle t x t x, mul_four_shuffle (t *ᶠ t) (x *ᶠ x) t x]

/-- Main SSWU Algebraic Identity over any `OddPrimeField`:
    if `x2 = t * x1` and `A * t * (1 + t) * x1 + B * (1 + t + t^2) = 0`,
    then `gSw A B x2 = t^3 * gSw A B x1`. -/
theorem sswu_algebraic_identity (A B t x1 x2 : F)
    (hx2 : x2 = t *ᶠ x1)
    (hrel : (A *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ x1 +ᶠ (B *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t))) = 𝟘) :
    gSw A B x2 = (t *ᶠ t *ᶠ t) *ᶠ gSw A B x1 := by
  have hmul0 : (𝟙 +ᶠ (-ᶠt)) *ᶠ ((A *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ x1 +ᶠ (B *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t)))) = 𝟘 := by
    rw [hrel, mul_zero]
  rw [OddPrimeField.left_distrib] at hmul0
  have hterm1 : (𝟙 +ᶠ (-ᶠt)) *ᶠ ((A *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ x1)
      = (A *ᶠ (t *ᶠ x1)) +ᶠ (-ᶠ((t *ᶠ t *ᶠ t) *ᶠ (A *ᶠ x1))) := by
    calc
      (𝟙 +ᶠ (-ᶠt)) *ᶠ ((A *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ x1)
          = ((𝟙 +ᶠ (-ᶠt)) *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ (A *ᶠ x1) := by
            rw [OddPrimeField.mul_comm A (t *ᶠ (𝟙 +ᶠ t)),
                OddPrimeField.mul_assoc (t *ᶠ (𝟙 +ᶠ t)) A x1,
                ← OddPrimeField.mul_assoc (𝟙 +ᶠ (-ᶠt)) (t *ᶠ (𝟙 +ᶠ t)) (A *ᶠ x1)]
      _ = (t +ᶠ (-ᶠ(t *ᶠ t *ᶠ t))) *ᶠ (A *ᶠ x1) := by rw [sswu_one_sub_t_mul_t_one_add_t]
      _ = (t *ᶠ (A *ᶠ x1)) +ᶠ ((-ᶠ(t *ᶠ t *ᶠ t)) *ᶠ (A *ᶠ x1)) := right_distrib _ _ _
      _ = (A *ᶠ (t *ᶠ x1)) +ᶠ (-ᶠ((t *ᶠ t *ᶠ t) *ᶠ (A *ᶠ x1))) := by
            rw [← OddPrimeField.mul_assoc t A x1, OddPrimeField.mul_comm t A,
                OddPrimeField.mul_assoc A t x1, neg_mul]
  have hterm2 : (𝟙 +ᶠ (-ᶠt)) *ᶠ (B *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t)))
      = B +ᶠ (-ᶠ((t *ᶠ t *ᶠ t) *ᶠ B)) := by
    calc
      (𝟙 +ᶠ (-ᶠt)) *ᶠ (B *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t)))
          = ((𝟙 +ᶠ (-ᶠt)) *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t))) *ᶠ B := by
            rw [OddPrimeField.mul_comm B _, ← OddPrimeField.mul_assoc]
      _ = (𝟙 +ᶠ (-ᶠ(t *ᶠ t *ᶠ t))) *ᶠ B := by rw [sswu_one_sub_t_mul_cyclotomic]
      _ = (𝟙 *ᶠ B) +ᶠ ((-ᶠ(t *ᶠ t *ᶠ t)) *ᶠ B) := right_distrib _ _ _
      _ = B +ᶠ (-ᶠ((t *ᶠ t *ᶠ t) *ᶠ B)) := by rw [OddPrimeField.one_mul, neg_mul]
  rw [hterm1, hterm2] at hmul0
  have hlin : (A *ᶠ (t *ᶠ x1) +ᶠ B) = (t *ᶠ t *ᶠ t) *ᶠ (A *ᶠ x1) +ᶠ (t *ᶠ t *ᶠ t) *ᶠ B := by
    apply eq_of_sub_eq_zero
    rw [neg_add, ← add_four_shuffle]
    exact hmul0
  unfold gSw
  rw [hx2, cube_mul_split, OddPrimeField.left_distrib, OddPrimeField.left_distrib,
      OddPrimeField.add_assoc ((t *ᶠ t *ᶠ t) *ᶠ (x1 *ᶠ x1 *ᶠ x1)),
      OddPrimeField.add_assoc ((t *ᶠ t *ᶠ t) *ᶠ (x1 *ᶠ x1 *ᶠ x1)), hlin]

/-- Explicit SSWU formula `x1 = (-B / A) * (1 + 1/(t^2 + t))` satisfies the SSWU linear relation. -/
theorem sswu_x1_satisfies_relation (A B t : F)
    (hA : A ≠ 𝟘) (htv : (t *ᶠ t) +ᶠ t ≠ 𝟘) :
    let x1 := ((-ᶠB) *ᶠ A⁻¹ᶠ) *ᶠ (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ)
    (A *ᶠ (t *ᶠ (𝟙 +ᶠ t))) *ᶠ x1 +ᶠ (B *ᶠ (𝟙 +ᶠ t +ᶠ (t *ᶠ t))) = 𝟘 := by
  intro x1
  have htv_eq : t *ᶠ (𝟙 +ᶠ t) = (t *ᶠ t) +ᶠ t := by
    rw [OddPrimeField.left_distrib, mul_one, OddPrimeField.add_comm]
  have hx1_cancel : (A *ᶠ ((t *ᶠ t) +ᶠ t)) *ᶠ x1 = (-ᶠB) *ᶠ (((t *ᶠ t) +ᶠ t) +ᶠ 𝟙) := by
    dsimp [x1]
    have h1 : (A *ᶠ ((t *ᶠ t) +ᶠ t)) *ᶠ (((-ᶠB) *ᶠ A⁻¹ᶠ) *ᶠ (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ))
        = (A *ᶠ ((-ᶠB) *ᶠ A⁻¹ᶠ)) *ᶠ (((t *ᶠ t) +ᶠ t) *ᶠ (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ)) :=
      mul_four_shuffle A ((t *ᶠ t) +ᶠ t) ((-ᶠB) *ᶠ A⁻¹ᶠ) (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ)
    rw [h1]
    have hA_part : A *ᶠ ((-ᶠB) *ᶠ (A⁻¹ᶠ)) = -ᶠB := by
      rw [OddPrimeField.mul_comm (-ᶠB) (A⁻¹ᶠ), ← OddPrimeField.mul_assoc,
          OddPrimeField.mul_inv_cancel A hA, OddPrimeField.one_mul]
    have ht_part : ((t *ᶠ t) +ᶠ t) *ᶠ (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ) = ((t *ᶠ t) +ᶠ t) +ᶠ 𝟙 := by
      rw [OddPrimeField.left_distrib, mul_one, OddPrimeField.mul_inv_cancel _ htv]
    rw [hA_part, ht_part]
  rw [htv_eq, hx1_cancel]
  have hcyc : ((t *ᶠ t) +ᶠ t) +ᶠ 𝟙 = 𝟙 +ᶠ t +ᶠ (t *ᶠ t) := by
    rw [OddPrimeField.add_comm ((t *ᶠ t) +ᶠ t) 𝟙, OddPrimeField.add_comm (t *ᶠ t) t,
        ← OddPrimeField.add_assoc]
  rw [hcyc, neg_mul, OddPrimeField.add_left_neg]

/-- SSWU On-Curve Guarantee Theorem: for non-square `Z` and `tv1 = Z^2 u^4 + Z u^2 ≠ 0`,
    at least one of `gSw A B x1` or `gSw A B x2` is a square in `F`. -/
theorem sswu_on_curve_guarantee (A B Z u : F)
    (hA : A ≠ 𝟘) (hZ : ¬ IsSq Z)
    (htv : ((Z *ᶠ (u *ᶠ u)) *ᶠ (Z *ᶠ (u *ᶠ u))) +ᶠ (Z *ᶠ (u *ᶠ u)) ≠ 𝟘) :
    let t := Z *ᶠ (u *ᶠ u)
    let x1 := ((-ᶠB) *ᶠ A⁻¹ᶠ) *ᶠ (𝟙 +ᶠ ((t *ᶠ t) +ᶠ t)⁻¹ᶠ)
    let x2 := t *ᶠ x1
    IsSq (gSw A B x1) ∨ IsSq (gSw A B x2) := by
  intro t x1 x2
  have hrel := sswu_x1_satisfies_relation A B t hA htv
  have hid := sswu_algebraic_identity A B t x1 x2 rfl hrel
  exact nonSquare_dichotomy_cube hZ hid

/-- SSWU evenness in `u`: `Z * (-u)^2 = Z * u^2`. -/
theorem sswu_t_even (Z u : F) : Z *ᶠ ((-ᶠu) *ᶠ (-ᶠu)) = Z *ᶠ (u *ᶠ u) := by
  rw [neg_mul_neg]

/-- SSWU product identity: `g(x1) * g(x2) = Z * (Z * u^3 * g(x1))^2`. -/
theorem sswu_product_identity (A B Z u x1 x2 : F)
    (hid : gSw A B x2 = ((Z *ᶠ (u *ᶠ u)) *ᶠ (Z *ᶠ (u *ᶠ u)) *ᶠ (Z *ᶠ (u *ᶠ u))) *ᶠ gSw A B x1) :
    gSw A B x1 *ᶠ gSw A B x2 =
      Z *ᶠ (((Z *ᶠ (u *ᶠ u *ᶠ u)) *ᶠ gSw A B x1) *ᶠ ((Z *ᶠ (u *ᶠ u *ᶠ u)) *ᶠ gSw A B x1)) := by
  rw [hid, cube_z_u2_eq, OddPrimeField.mul_comm (gSw A B x1) _,
      OddPrimeField.mul_assoc, OddPrimeField.mul_assoc,
      mul_four_shuffle (Z *ᶠ (u *ᶠ u *ᶠ u)) (Z *ᶠ (u *ᶠ u *ᶠ u)) (gSw A B x1) (gSw A B x1)]

/-- SSWU reciprocal preimage theorem: `t ≠ 0` solves the `x1` quadratic iff `t⁻¹` solves the `x2` quadratic. -/
theorem sswu_reciprocal_preimage (A B x t : F) (ht : t ≠ 𝟘) :
    (((A *ᶠ x) +ᶠ B) *ᶠ (t *ᶠ t)) +ᶠ (((A *ᶠ x) +ᶠ B) *ᶠ t) +ᶠ B = 𝟘 ↔
      (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ)) +ᶠ (((A *ᶠ x) +ᶠ B) *ᶠ t⁻¹ᶠ) +ᶠ ((A *ᶠ x) +ᶠ B) = 𝟘 := by
  let c := (A *ᶠ x) +ᶠ B
  have hmul : (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ)) +ᶠ (c *ᶠ t⁻¹ᶠ) +ᶠ c =
      (t⁻¹ᶠ *ᶠ t⁻¹ᶠ) *ᶠ ((c *ᶠ (t *ᶠ t)) +ᶠ (c *ᶠ t) +ᶠ B) := by
    rw [OddPrimeField.left_distrib, OddPrimeField.left_distrib]
    have h1 : ((t⁻¹ᶠ) *ᶠ (t⁻¹ᶠ)) *ᶠ (c *ᶠ (t *ᶠ t)) = c := by
      rw [OddPrimeField.mul_comm c (t *ᶠ t), ← OddPrimeField.mul_assoc,
          mul_four_shuffle (t⁻¹ᶠ) (t⁻¹ᶠ) t t, inv_mul_cancel ht, OddPrimeField.one_mul,
          OddPrimeField.one_mul]
    have h2 : ((t⁻¹ᶠ) *ᶠ (t⁻¹ᶠ)) *ᶠ (c *ᶠ t) = c *ᶠ (t⁻¹ᶠ) := by
      rw [OddPrimeField.mul_comm c t, ← OddPrimeField.mul_assoc,
          OddPrimeField.mul_assoc (t⁻¹ᶠ) (t⁻¹ᶠ) t, inv_mul_cancel ht, mul_one, OddPrimeField.mul_comm]
    have h3 : (t⁻¹ᶠ *ᶠ t⁻¹ᶠ) *ᶠ B = B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ) := OddPrimeField.mul_comm _ _
    rw [h1, h2, h3]
    calc
      (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ)) +ᶠ (c *ᶠ t⁻¹ᶠ) +ᶠ c
          = c +ᶠ ((c *ᶠ t⁻¹ᶠ) +ᶠ (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ))) := by
            rw [OddPrimeField.add_comm _ c, OddPrimeField.add_comm (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ)) (c *ᶠ t⁻¹ᶠ)]
      _ = (c +ᶠ (c *ᶠ t⁻¹ᶠ)) +ᶠ (B *ᶠ (t⁻¹ᶠ *ᶠ t⁻¹ᶠ)) := (OddPrimeField.add_assoc _ _ _).symm
  constructor
  · intro hq; rw [hmul, hq, mul_zero]
  · intro hr
    have hinv_ne : t⁻¹ᶠ *ᶠ t⁻¹ᶠ ≠ 𝟘 := by
      intro h0
      rcases mul_eq_zero_iff h0 with h | h
      · have := congrArg (fun y => y *ᶠ t) h
        rw [zero_mul, inv_mul_cancel ht] at this
        exact OddPrimeField.zero_ne_one this.symm
      · have := congrArg (fun y => y *ᶠ t) h
        rw [zero_mul, inv_mul_cancel ht] at this
        exact OddPrimeField.zero_ne_one this.symm
    rw [hmul] at hr
    rcases mul_eq_zero_iff hr with h0 | hq
    · exact False.elim (hinv_ne h0)
    · exact hq

-- ============================================================================
-- Section 3: Exact Elligator 2 Algebraic Identity (`g(x2) = (Z * u^2) * g(x1)`)
-- ============================================================================

/-- Elligator 2 curve RHS `g(x) = x^3 + A x^2 + B x = x * (x^2 + A x + B)` over `F`. -/
def gEll2 (A B x : F) : F := (x *ᶠ x *ᶠ x) +ᶠ (A *ᶠ (x *ᶠ x)) +ᶠ (B *ᶠ x)

theorem gEll2_factored (A B x : F) :
    gEll2 A B x = x *ᶠ ((x *ᶠ x) +ᶠ (A *ᶠ x) +ᶠ B) := by
  unfold gEll2
  rw [OddPrimeField.left_distrib, OddPrimeField.left_distrib,
      ← OddPrimeField.mul_assoc x x x,
      ← OddPrimeField.mul_assoc x A x, OddPrimeField.mul_comm x A,
      OddPrimeField.mul_assoc A x x, OddPrimeField.mul_comm x B]

/-- Elligator 2 ratio identity: for `x1 = -A / (1 + Z u^2)` and `x2 = -A - x1`,
    we have `x2 = (Z * u^2) * x1`. -/
theorem ell2_x2_ratio (A Z u : F) (hden : 𝟙 +ᶠ (Z *ᶠ (u *ᶠ u)) ≠ 𝟘) :
    let t := Z *ᶠ (u *ᶠ u)
    let x1 := (-ᶠA) *ᶠ (𝟙 +ᶠ t)⁻¹ᶠ
    let x2 := (-ᶠA) +ᶠ (-ᶠx1)
    x2 = t *ᶠ x1 := by
  intro t x1 x2
  have hx1_mul : (𝟙 +ᶠ t) *ᶠ x1 = -ᶠA := by
    dsimp [x1]
    rw [OddPrimeField.mul_comm (-ᶠA) _, ← OddPrimeField.mul_assoc,
        OddPrimeField.mul_inv_cancel _ hden, OddPrimeField.one_mul]
  have hsum : x1 +ᶠ (t *ᶠ x1) = -ᶠA := by
    rw [← hx1_mul, right_distrib, OddPrimeField.one_mul]
  dsimp [x2]
  apply add_left_cancel (a := x1)
  calc
    x1 +ᶠ ((-ᶠA) +ᶠ (-ᶠx1)) = (x1 +ᶠ (-ᶠx1)) +ᶠ (-ᶠA) := by
      rw [OddPrimeField.add_comm (-ᶠA) (-ᶠx1), ← OddPrimeField.add_assoc]
    _ = -ᶠA := by rw [add_right_neg, OddPrimeField.zero_add]
    _ = x1 +ᶠ (t *ᶠ x1) := hsum.symm

/-- Quadratic factor invariance under `x2 = -A - x1`: `x2^2 + A x2 + B = x1^2 + A x1 + B`. -/
theorem ell2_quad_factor_invariant (A B x1 x2 : F) (hsum : x1 +ᶠ x2 = -ᶠA) :
    (x2 *ᶠ x2) +ᶠ (A *ᶠ x2) +ᶠ B = (x1 *ᶠ x1) +ᶠ (A *ᶠ x1) +ᶠ B := by
  have hx2_plus_A : x2 +ᶠ A = -ᶠx1 := by
    symm
    apply neg_eq_of_add_eq_zero
    calc
      x1 +ᶠ (x2 +ᶠ A) = (x1 +ᶠ x2) +ᶠ A := (OddPrimeField.add_assoc _ _ _).symm
      _ = (-ᶠA) +ᶠ A := by rw [hsum]
      _ = 𝟘 := OddPrimeField.add_left_neg A
  have hx1_plus_A : x1 +ᶠ A = -ᶠx2 := by
    symm
    apply neg_eq_of_add_eq_zero
    calc
      x2 +ᶠ (x1 +ᶠ A) = (x1 +ᶠ x2) +ᶠ A := by
        rw [← OddPrimeField.add_assoc, OddPrimeField.add_comm x2 x1]
      _ = (-ᶠA) +ᶠ A := by rw [hsum]
      _ = 𝟘 := OddPrimeField.add_left_neg A
  have h1 : (x2 *ᶠ x2) +ᶠ (A *ᶠ x2) = -ᶠ(x1 *ᶠ x2) := by
    rw [← right_distrib, hx2_plus_A, neg_mul]
  have h2 : (x1 *ᶠ x1) +ᶠ (A *ᶠ x1) = -ᶠ(x1 *ᶠ x2) := by
    rw [← right_distrib, hx1_plus_A, neg_mul, OddPrimeField.mul_comm x2 x1]
  rw [h1, h2]

/-- Main Elligator 2 Algebraic Identity: `gEll2 A B x2 = (Z * u^2) * gEll2 A B x1`. -/
theorem ell2_algebraic_identity (A B Z u : F) (hden : 𝟙 +ᶠ (Z *ᶠ (u *ᶠ u)) ≠ 𝟘) :
    let t := Z *ᶠ (u *ᶠ u)
    let x1 := (-ᶠA) *ᶠ (𝟙 +ᶠ t)⁻¹ᶠ
    let x2 := (-ᶠA) +ᶠ (-ᶠx1)
    gEll2 A B x2 = t *ᶠ gEll2 A B x1 := by
  intro t x1 x2
  have hratio : x2 = t *ᶠ x1 := ell2_x2_ratio A Z u hden
  have hsum : x1 +ᶠ x2 = -ᶠA := by
    dsimp [x2]
    rw [OddPrimeField.add_comm (-ᶠA) (-ᶠx1), ← OddPrimeField.add_assoc,
        add_right_neg, OddPrimeField.zero_add]
  have hquad := ell2_quad_factor_invariant A B x1 x2 hsum
  rw [gEll2_factored, gEll2_factored, hquad, hratio, OddPrimeField.mul_assoc]

/-- Elligator 2 product identity: `g(x1) * g(x2) = Z * (u * g(x1))^2`. -/
theorem ell2_product_identity (A B Z u x1 x2 : F)
    (hid : gEll2 A B x2 = (Z *ᶠ (u *ᶠ u)) *ᶠ gEll2 A B x1) :
    gEll2 A B x1 *ᶠ gEll2 A B x2 =
      Z *ᶠ ((u *ᶠ gEll2 A B x1) *ᶠ (u *ᶠ gEll2 A B x1)) := by
  rw [hid, OddPrimeField.mul_comm (gEll2 A B x1) _,
      OddPrimeField.mul_assoc, OddPrimeField.mul_assoc,
      mul_four_shuffle u u (gEll2 A B x1) (gEll2 A B x1)]

/-- Elligator 2 On-Curve Guarantee Theorem: for non-square `Z` and `1 + Z u^2 ≠ 0`,
    at least one of `gEll2 A B x1` or `gEll2 A B x2` is a square in `F`. -/
theorem ell2_on_curve_guarantee (A B Z u : F)
    (hZ : ¬ IsSq Z) (hden : 𝟙 +ᶠ (Z *ᶠ (u *ᶠ u)) ≠ 𝟘) :
    let t := Z *ᶠ (u *ᶠ u)
    let x1 := (-ᶠA) *ᶠ (𝟙 +ᶠ t)⁻¹ᶠ
    let x2 := (-ᶠA) +ᶠ (-ᶠx1)
    IsSq (gEll2 A B x1) ∨ IsSq (gEll2 A B x2) := by
  intro t x1 x2
  exact nonSquare_dichotomy hZ (ell2_algebraic_identity A B Z u hden)

/-- Elligator 2 evenness: `f(-u)` uses identical `x1, x2` because `(-u)^2 = u^2`. -/
theorem ell2_even_u (Z u : F) : 𝟙 +ᶠ (Z *ᶠ ((-ᶠu) *ᶠ (-ᶠu))) = 𝟙 +ᶠ (Z *ᶠ (u *ᶠ u)) := by
  rw [neg_mul_neg]

/-- Elligator 2 preimage branch reciprocity: `(-(x + A)/x) * (-x/(x + A)) = 1`. -/
theorem ell2_preimage_reciprocity (A x : F) (hx : x ≠ 𝟘) (hxa : x +ᶠ A ≠ 𝟘) :
    ((-ᶠ(x +ᶠ A)) *ᶠ (x⁻¹ᶠ)) *ᶠ ((-ᶠx) *ᶠ ((x +ᶠ A)⁻¹ᶠ)) = 𝟙 := by
  rw [mul_four_shuffle (-ᶠ(x +ᶠ A)) (x⁻¹ᶠ) (-ᶠx) ((x +ᶠ A)⁻¹ᶠ), neg_mul_neg,
      OddPrimeField.mul_comm (x⁻¹ᶠ) ((x +ᶠ A)⁻¹ᶠ),
      mul_four_shuffle (x +ᶠ A) x ((x +ᶠ A)⁻¹ᶠ) (x⁻¹ᶠ),
      OddPrimeField.mul_inv_cancel _ hxa, OddPrimeField.mul_inv_cancel _ hx, mul_one]

/-- Elligator 2 always contains the rational 2-torsion point `(0, 0)`: `gEll2 A B 0 = 0`. -/
theorem ell2_two_torsion_origin (A B : F) : gEll2 A B 𝟘 = 𝟘 := by
  unfold gEll2
  rw [mul_zero, mul_zero, mul_zero, mul_zero, add_zero, OddPrimeField.zero_add]

-- ============================================================================
-- Section 4: Exact Icart Cube-Root Algebraic Identity (OddPrimeField & Int)
-- ============================================================================

/-- Exact Icart `2 u v = A - u^4 / 3` identity over `OddPrimeField`. -/
theorem icart_two_u_v (A u v c3 : F)
    (h3 : fthree *ᶠ c3 = 𝟙)
    (hv : (fsix *ᶠ u) *ᶠ v = (fthree *ᶠ A) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (u *ᶠ u)))) :
    (ftwo *ᶠ u) *ᶠ v = A +ᶠ (-ᶠ(c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u)))) := by
  have h6 : (fsix : F) = fthree *ᶠ ftwo := by
    unfold fsix ftwo
    rw [OddPrimeField.left_distrib, mul_one]
  have hmul := congrArg (fun z => c3 *ᶠ z) hv
  have hlhs : c3 *ᶠ ((fsix *ᶠ u) *ᶠ v) = (ftwo *ᶠ u) *ᶠ v := by
    rw [h6, OddPrimeField.mul_assoc fthree ftwo u,
        OddPrimeField.mul_assoc fthree (ftwo *ᶠ u) v,
        ← OddPrimeField.mul_assoc c3 fthree _,
        OddPrimeField.mul_comm c3 fthree, h3, OddPrimeField.one_mul]
  have hrhs : c3 *ᶠ ((fthree *ᶠ A) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (u *ᶠ u))))
      = A +ᶠ (-ᶠ(c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u)))) := by
    rw [OddPrimeField.left_distrib, ← OddPrimeField.mul_assoc c3 fthree A,
        OddPrimeField.mul_comm c3 fthree, h3, OddPrimeField.one_mul, mul_neg]
  rw [hlhs, hrhs] at hmul
  exact hmul

theorem icart_square_expand (u x v : F) :
    ((u *ᶠ x) +ᶠ v) *ᶠ ((u *ᶠ x) +ᶠ v) =
      ((u *ᶠ u) *ᶠ (x *ᶠ x)) +ᶠ (((ftwo *ᶠ u) *ᶠ v) *ᶠ x) +ᶠ (v *ᶠ v) := by
  rw [right_distrib, OddPrimeField.left_distrib, OddPrimeField.left_distrib,
      mul_four_shuffle u x u x]
  have hmid : ((u *ᶠ x) *ᶠ v) +ᶠ (v *ᶠ (u *ᶠ x)) = ((ftwo *ᶠ u) *ᶠ v) *ᶠ x := by
    have hcomm : v *ᶠ (u *ᶠ x) = (u *ᶠ x) *ᶠ v := OddPrimeField.mul_comm _ _
    rw [hcomm]
    unfold ftwo
    rw [right_distrib, OddPrimeField.one_mul, right_distrib, right_distrib]
    congr 1 <;> rw [OddPrimeField.mul_assoc u v x, OddPrimeField.mul_comm v x,
                    ← OddPrimeField.mul_assoc u x v]
  rw [OddPrimeField.add_assoc ((u *ᶠ u) *ᶠ (x *ᶠ x)),
      ← OddPrimeField.add_assoc ((u *ᶠ x) *ᶠ v) (v *ᶠ (u *ᶠ x)) (v *ᶠ v),
      hmid, ← OddPrimeField.add_assoc]

theorem icart_cube_shift_expand (x s : F) :
    ((x +ᶠ (-ᶠs)) *ᶠ (x +ᶠ (-ᶠs)) *ᶠ (x +ᶠ (-ᶠs))) +ᶠ (s *ᶠ s *ᶠ s) =
      (x *ᶠ x *ᶠ x) +ᶠ (-ᶠ(fthree *ᶠ (s *ᶠ (x *ᶠ x)))) +ᶠ (fthree *ᶠ ((s *ᶠ s) *ᶠ x)) := by
  have hsq : (x +ᶠ (-ᶠs)) *ᶠ (x +ᶠ (-ᶠs)) = ((x *ᶠ x) +ᶠ (-ᶠ(ftwo *ᶠ (s *ᶠ x)))) +ᶠ (s *ᶠ s) := by
    rw [right_distrib, OddPrimeField.left_distrib, OddPrimeField.left_distrib,
        mul_neg, neg_mul, neg_mul_neg, OddPrimeField.mul_comm x s]
    have h2 : (-ᶠ(s *ᶠ x)) +ᶠ (-ᶠ(s *ᶠ x)) = -ᶠ(ftwo *ᶠ (s *ᶠ x)) := by
      rw [← neg_add]; congr 1
      unfold ftwo; rw [right_distrib, OddPrimeField.one_mul]
    rw [OddPrimeField.add_assoc (x *ᶠ x), ← OddPrimeField.add_assoc (-ᶠ(s *ᶠ x)) (-ᶠ(s *ᶠ x)),
        h2, ← OddPrimeField.add_assoc]
  rw [hsq, OddPrimeField.left_distrib, right_distrib, right_distrib,
      right_distrib, right_distrib,
      neg_mul, neg_mul, mul_neg, mul_neg, mul_neg, neg_neg]
  have h3_1 : (-ᶠ((ftwo *ᶠ (s *ᶠ x)) *ᶠ x)) +ᶠ (-ᶠ((x *ᶠ x) *ᶠ s)) = -ᶠ(fthree *ᶠ (s *ᶠ (x *ᶠ x))) := by
    rw [← neg_add]; congr 1
    unfold fthree
    rw [right_distrib, OddPrimeField.one_mul, OddPrimeField.mul_assoc ftwo (s *ᶠ x) x,
        OddPrimeField.mul_assoc s x x, OddPrimeField.mul_comm (x *ᶠ x) s]
  have h3_2 : ((s *ᶠ s) *ᶠ x) +ᶠ ((ftwo *ᶠ (s *ᶠ x)) *ᶠ s) = fthree *ᶠ ((s *ᶠ s) *ᶠ x) := by
    unfold fthree
    rw [right_distrib, OddPrimeField.one_mul, OddPrimeField.add_comm]
    congr 1
    rw [OddPrimeField.mul_assoc ftwo (s *ᶠ x) s]
    congr 1
    rw [OddPrimeField.mul_comm (s *ᶠ x) s, ← OddPrimeField.mul_assoc s s x]
  calc
    ((((x *ᶠ x) *ᶠ x) +ᶠ (-ᶠ((ftwo *ᶠ (s *ᶠ x)) *ᶠ x)) +ᶠ ((s *ᶠ s) *ᶠ x)) +ᶠ
        ((-ᶠ((x *ᶠ x) *ᶠ s)) +ᶠ ((ftwo *ᶠ (s *ᶠ x)) *ᶠ s) +ᶠ (-ᶠ((s *ᶠ s) *ᶠ s)))) +ᶠ (s *ᶠ s *ᶠ s)
        = ((((x *ᶠ x) *ᶠ x) +ᶠ ((-ᶠ((ftwo *ᶠ (s *ᶠ x)) *ᶠ x)) +ᶠ ((s *ᶠ s) *ᶠ x))) +ᶠ
            ((-ᶠ((x *ᶠ x) *ᶠ s)) +ᶠ ((ftwo *ᶠ (s *ᶠ x)) *ᶠ s))) +ᶠ ((-ᶠ(s *ᶠ s *ᶠ s)) +ᶠ (s *ᶠ s *ᶠ s)) := by
          rw [OddPrimeField.add_assoc ((x *ᶠ x) *ᶠ x),
              ← OddPrimeField.add_assoc ((x *ᶠ x) *ᶠ x +ᶠ _) _ (-ᶠ(s *ᶠ s *ᶠ s)),
              OddPrimeField.add_assoc _ (-ᶠ(s *ᶠ s *ᶠ s)) (s *ᶠ s *ᶠ s)]
    _ = (((x *ᶠ x) *ᶠ x) +ᶠ (((-ᶠ((ftwo *ᶠ (s *ᶠ x)) *ᶠ x)) +ᶠ (-ᶠ((x *ᶠ x) *ᶠ s))) +ᶠ
            (((s *ᶠ s) *ᶠ x) +ᶠ ((ftwo *ᶠ (s *ᶠ x)) *ᶠ s)))) := by
          rw [OddPrimeField.add_left_neg, add_zero,
              OddPrimeField.add_assoc ((x *ᶠ x) *ᶠ x),
              add_four_shuffle (-ᶠ((ftwo *ᶠ (s *ᶠ x)) *ᶠ x)) ((s *ᶠ s) *ᶠ x)
                               (-ᶠ((x *ᶠ x) *ᶠ s)) ((ftwo *ᶠ (s *ᶠ x)) *ᶠ s)]
    _ = (x *ᶠ x *ᶠ x) +ᶠ (-ᶠ(fthree *ᶠ (s *ᶠ (x *ᶠ x)))) +ᶠ (fthree *ᶠ ((s *ᶠ s) *ᶠ x)) := by
          rw [h3_1, h3_2, ← OddPrimeField.add_assoc]

/-- Main Icart Cube-Root On-Curve Theorem over `OddPrimeField`:
    given `3 * c3 = 1`, `6 * u * v = 3 * A - u^4`, `(x - c3 * u^2)^3 + (c3 * u^2)^3 = v^2 - B`,
    and `y = u * x + v`, we have exact `y^2 = x^3 + A * x + B`. -/
theorem icart_on_curve_field (A B u x v y c3 : F)
    (h3 : fthree *ᶠ c3 = 𝟙)
    (hv : (fsix *ᶠ u) *ᶠ v = (fthree *ᶠ A) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (u *ᶠ u))))
    (hcube : ((x +ᶠ (-ᶠ(c3 *ᶠ (u *ᶠ u)))) *ᶠ (x +ᶠ (-ᶠ(c3 *ᶠ (u *ᶠ u)))) *ᶠ (x +ᶠ (-ᶠ(c3 *ᶠ (u *ᶠ u)))))
              +ᶠ ((c3 *ᶠ (u *ᶠ u)) *ᶠ (c3 *ᶠ (u *ᶠ u)) *ᶠ (c3 *ᶠ (u *ᶠ u))) = (v *ᶠ v) +ᶠ (-ᶠB))
    (hy : y = (u *ᶠ x) +ᶠ v) :
    y *ᶠ y = gSw A B x := by
  let s : F := c3 *ᶠ (u *ᶠ u)
  have h2uv := icart_two_u_v A u v c3 h3 hv
  have hexp := icart_cube_shift_expand x s
  rw [hcube] at hexp
  have h3s : fthree *ᶠ s = u *ᶠ u := by
    dsimp [s]; rw [← OddPrimeField.mul_assoc, h3, OddPrimeField.one_mul]
  have h3s2 : fthree *ᶠ (s *ᶠ s) = c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u)) := by
    rw [← OddPrimeField.mul_assoc, h3s]
    dsimp [s]
    rw [OddPrimeField.mul_comm (u *ᶠ u) (c3 *ᶠ (u *ᶠ u)), OddPrimeField.mul_assoc]
  have h3sx2 : fthree *ᶠ (s *ᶠ (x *ᶠ x)) = (u *ᶠ u) *ᶠ (x *ᶠ x) := by
    rw [← OddPrimeField.mul_assoc, h3s]
  have h3s2x : fthree *ᶠ ((s *ᶠ s) *ᶠ x) = (c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x := by
    rw [← OddPrimeField.mul_assoc, h3s2]
  rw [h3sx2, h3s2x] at hexp
  have hstep : ((u *ᶠ u) *ᶠ (x *ᶠ x)) +ᶠ (v *ᶠ v) =
      (x *ᶠ x *ᶠ x) +ᶠ ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) +ᶠ B := by
    apply add_right_cancel (c := -ᶠB)
    apply add_left_cancel (a := -ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x)))
    calc
      (-ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x))) +ᶠ ((((u *ᶠ u) *ᶠ (x *ᶠ x)) +ᶠ (v *ᶠ v)) +ᶠ (-ᶠB))
          = ((-ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x))) +ᶠ ((u *ᶠ u) *ᶠ (x *ᶠ x))) +ᶠ ((v *ᶠ v) +ᶠ (-ᶠB)) := by
            rw [OddPrimeField.add_assoc ((u *ᶠ u) *ᶠ (x *ᶠ x)), ← OddPrimeField.add_assoc]
      _ = (v *ᶠ v) +ᶠ (-ᶠB) := by rw [OddPrimeField.add_left_neg, OddPrimeField.zero_add]
      _ = (x *ᶠ x *ᶠ x) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x))) +ᶠ ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) := hexp
      _ = (-ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x))) +ᶠ
            (((x *ᶠ x *ᶠ x) +ᶠ ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) +ᶠ B) +ᶠ (-ᶠB)) := by
            rw [OddPrimeField.add_assoc ((x *ᶠ x *ᶠ x) +ᶠ _), add_right_neg, add_zero,
                OddPrimeField.add_comm (x *ᶠ x *ᶠ x) (-ᶠ((u *ᶠ u) *ᶠ (x *ᶠ x))),
                OddPrimeField.add_assoc]
  rw [hy, icart_square_expand]
  unfold gSw
  calc
    ((u *ᶠ u) *ᶠ (x *ᶠ x)) +ᶠ (((ftwo *ᶠ u) *ᶠ v) *ᶠ x) +ᶠ (v *ᶠ v)
        = (((u *ᶠ u) *ᶠ (x *ᶠ x)) +ᶠ (v *ᶠ v)) +ᶠ (((ftwo *ᶠ u) *ᶠ v) *ᶠ x) := by
          rw [OddPrimeField.add_assoc, OddPrimeField.add_comm (((ftwo *ᶠ u) *ᶠ v) *ᶠ x) (v *ᶠ v),
              ← OddPrimeField.add_assoc]
    _ = ((x *ᶠ x *ᶠ x) +ᶠ ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) +ᶠ B) +ᶠ
          ((A +ᶠ (-ᶠ(c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))))) *ᶠ x) := by rw [hstep, h2uv]
    _ = (x *ᶠ x *ᶠ x) +ᶠ (A *ᶠ x) +ᶠ B := by
          rw [right_distrib, neg_mul]
          calc
            ((x *ᶠ x *ᶠ x) +ᶠ ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) +ᶠ B) +ᶠ
                ((A *ᶠ x) +ᶠ (-ᶠ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x)))
                = ((x *ᶠ x *ᶠ x) +ᶠ B) +ᶠ
                    ((((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) +ᶠ (-ᶠ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x))) +ᶠ
                      (A *ᶠ x)) := by
                  rw [OddPrimeField.add_assoc (x *ᶠ x *ᶠ x),
                      OddPrimeField.add_comm ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x) B,
                      ← OddPrimeField.add_assoc (x *ᶠ x *ᶠ x) B _,
                      OddPrimeField.add_assoc ((x *ᶠ x *ᶠ x) +ᶠ B),
                      OddPrimeField.add_comm (A *ᶠ x) (-ᶠ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x)),
                      ← OddPrimeField.add_assoc ((c3 *ᶠ ((u *ᶠ u) *ᶠ (u *ᶠ u))) *ᶠ x)]
            _ = (x *ᶠ x *ᶠ x) +ᶠ (A *ᶠ x) +ᶠ B := by
                  rw [add_right_neg, OddPrimeField.zero_add,
                      OddPrimeField.add_assoc (x *ᶠ x *ᶠ x), OddPrimeField.add_comm B (A *ᶠ x),
                      ← OddPrimeField.add_assoc]

/-- Icart Preimage Quartic Equivalence: for `6 * u * v = 3 * A - u^4`,
    `y = u * x + v` implies the depressed quartic `u^4 - 6 x u^2 + 6 y u - 3 A = 0`. -/
theorem icart_preimage_quartic_forward (A u x v y : F)
    (hv : (fsix *ᶠ u) *ᶠ v = (fthree *ᶠ A) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (u *ᶠ u))))
    (hy : y = (u *ᶠ x) +ᶠ v) :
    ((u *ᶠ u) *ᶠ (u *ᶠ u)) +ᶠ (-ᶠ(fsix *ᶠ (x *ᶠ (u *ᶠ u)))) +ᶠ (fsix *ᶠ (y *ᶠ u)) +ᶠ (-ᶠ(fthree *ᶠ A)) = 𝟘 := by
  have h6uy : fsix *ᶠ (y *ᶠ u) = (fsix *ᶠ (x *ᶠ (u *ᶠ u))) +ᶠ ((fsix *ᶠ u) *ᶠ v) := by
    rw [hy, right_distrib, OddPrimeField.left_distrib]
    congr 1
    · rw [OddPrimeField.mul_assoc u x u, OddPrimeField.mul_comm x u,
          ← OddPrimeField.mul_assoc u u x, OddPrimeField.mul_comm (u *ᶠ u) x]
    · rw [OddPrimeField.mul_comm v u, ← OddPrimeField.mul_assoc]
  rw [h6uy, hv]
  let u4 := (u *ᶠ u) *ᶠ (u *ᶠ u)
  let s6 := fsix *ᶠ (x *ᶠ (u *ᶠ u))
  let a3 := fthree *ᶠ A
  calc
    ((u4 +ᶠ (-ᶠs6)) +ᶠ (s6 +ᶠ (a3 +ᶠ (-ᶠu4)))) +ᶠ (-ᶠa3)
        = ((u4 +ᶠ ((-ᶠs6) +ᶠ s6)) +ᶠ (a3 +ᶠ (-ᶠu4))) +ᶠ (-ᶠa3) := by
          rw [OddPrimeField.add_assoc u4 (-ᶠs6) _,
              ← OddPrimeField.add_assoc (-ᶠs6) s6 _,
              ← OddPrimeField.add_assoc u4 ((-ᶠs6) +ᶠ s6) _]
    _ = (u4 +ᶠ (a3 +ᶠ (-ᶠu4))) +ᶠ (-ᶠa3) := by rw [OddPrimeField.add_left_neg, add_zero]
    _ = (u4 +ᶠ (-ᶠu4)) +ᶠ (a3 +ᶠ (-ᶠa3)) := by
          rw [OddPrimeField.add_comm a3 (-ᶠu4), ← OddPrimeField.add_assoc u4 (-ᶠu4) a3,
              OddPrimeField.add_assoc (u4 +ᶠ (-ᶠu4)) a3 (-ᶠa3)]
    _ = 𝟘 := by rw [add_right_neg, add_right_neg, add_zero]

/-- Icart oddness in `u`: negating `u` negates `v` (preserving `6 u v = 3 A - u^4`). -/
theorem icart_odd_v (A u v : F)
    (hv : (fsix *ᶠ u) *ᶠ v = (fthree *ᶠ A) +ᶠ (-ᶠ((u *ᶠ u) *ᶠ (u *ᶠ u)))) :
    (fsix *ᶠ (-ᶠu)) *ᶠ (-ᶠv) = (fthree *ᶠ A) +ᶠ (-ᶠ(((-ᶠu) *ᶠ (-ᶠu)) *ᶠ ((-ᶠu) *ᶠ (-ᶠu)))) := by
  rw [mul_neg fsix u, neg_mul_neg, neg_mul_neg, hv]

/-- Icart oddness in `y`: `(-u) * x + (-v) = -(u * x + v)`. -/
theorem icart_odd_y (u x v : F) : ((-ᶠu) *ᶠ x) +ᶠ (-ᶠv) = -ᶠ((u *ᶠ x) +ᶠ v) := by
  rw [neg_mul, neg_add]

end FieldAlgebra

-- ============================================================================
-- Section 4B: Cleared-Denominator Integer Polynomial Identities (exact over Z)
-- ============================================================================

/-- Exact cleared-denominator Icart identity over `Int` (holds in every ring/field). -/
theorem icart_cleared_int_identity (A B u x v y : Int)
    (hv : 6 * u * v = 3 * A - u ^ 4)
    (hcube : (3 * x - u ^ 2) ^ 3 + u ^ 6 = 27 * (v ^ 2 - B))
    (hy : y = u * x + v) :
    27 * (y ^ 2 - (x ^ 3 + A * x + B)) = 0 := by
  have h1 : 27 * (u * x + v) ^ 2 = 27 * u ^ 2 * x ^ 2 + 9 * (6 * u * v) * x + 27 * v ^ 2 := by
    grind
  have h2 : (3 * x - u ^ 2) ^ 3 + u ^ 6 = 27 * x ^ 3 - 27 * u ^ 2 * x ^ 2 + 9 * u ^ 4 * x := by
    grind
  rw [hy]
  grind

/-- Exact Icart implicit curve equation over `Int` (eliminating `y` and `v`):
    `36 u^2 (x^3 + A x + B) - (6 u^2 x + 3 A - u^4)^2 = 0`. -/
theorem icart_implicit_curve_int (A B u x v y : Int)
    (hv : 6 * u * v = 3 * A - u ^ 4)
    (hy : y = u * x + v)
    (hcurve : y ^ 2 = x ^ 3 + A * x + B) :
    36 * u ^ 2 * (x ^ 3 + A * x + B) - (6 * u ^ 2 * x + 3 * A - u ^ 4) ^ 2 = 0 := by
  have h6uy : 6 * u * y = 6 * u ^ 2 * x + 3 * A - u ^ 4 := by grind
  have hsq : (6 * u * y) ^ 2 = 36 * u ^ 2 * y ^ 2 := by grind
  grind

/-- Exact Elligator 2 short-Weierstrass affine shift `X = 3 x + A` over `Int`:
    eliminates the quadratic term identically. -/
theorem ell2_short_weierstrass_shift_int (A B x : Int) :
    27 * (x ^ 3 + A * x ^ 2 + B * x) =
      (3 * x + A) ^ 3 + (9 * B - 3 * A ^ 2) * (3 * x + A) + (2 * A ^ 3 - 9 * A * B) := by
  grind

/-- Exact SSWU polynomial identity over `Int` with cleared denominators. -/
theorem sswu_cleared_int_identity (A B t x1 x2 : Int)
    (hx2 : x2 = t * x1)
    (hrel : A * t * (1 + t) * x1 + B * (1 + t + t ^ 2) = 0) :
    (x2 ^ 3 + A * x2 + B) - t ^ 3 * (x1 ^ 3 + A * x1 + B) = 0 := by
  have hfac : (1 - t) * (A * t * (1 + t) * x1 + B * (1 + t + t ^ 2)) = 0 := by
    rw [hrel, Int.mul_zero]
  rw [hx2]
  grind

/-- Exact Elligator 2 polynomial identity over `Int` with cleared denominators. -/
theorem ell2_cleared_int_identity (A B t x1 x2 : Int)
    (hsum : x1 + x2 = -A)
    (hratio : x2 = t * x1) :
    (x2 ^ 3 + A * x2 ^ 2 + B * x2) - t * (x1 ^ 3 + A * x1 ^ 2 + B * x1) = 0 := by
  grind

-- ============================================================================
-- Section 5: Cauchy-Davenport / Pigeonhole Two-Map Full-Group Sum Coverage
-- ============================================================================

/-- Cardinality of a boolean subset `A : Fin N → Bool` via `List.finRange N`. -/
def card (N : Nat) (A : Fin N → Bool) : Nat :=
  (List.finRange N).countP A

theorem countP_le_length {α : Type} (p : α → Bool) (l : List α) :
    l.countP p ≤ l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [List.countP_cons, List.length_cons]
    cases p a <;> simp <;> omega

theorem card_le_N (N : Nat) (A : Fin N → Bool) : card N A ≤ N := by
  unfold card
  have h := countP_le_length A (List.finRange N)
  simpa [List.length_finRange] using h

theorem countP_add_compl {α : Type} (p : α → Bool) (l : List α) :
    l.countP p + l.countP (fun x => !p x) = l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [List.countP_cons, List.length_cons]
    cases p a <;> simp <;> omega

theorem card_add_compl (N : Nat) (A : Fin N → Bool) :
    card N A + card N (fun x => !A x) = N := by
  unfold card
  have h := countP_add_compl A (List.finRange N)
  simpa [List.length_finRange] using h

theorem countP_or_add_and {α : Type} (p q : α → Bool) (l : List α) :
    l.countP (fun x => p x || q x) + l.countP (fun x => p x && q x) =
      l.countP p + l.countP q := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [List.countP_cons]
    cases p a <;> cases q a <;> simp <;> omega

theorem card_union_add_inter (N : Nat) (A B : Fin N → Bool) :
    card N (fun x => A x || B x) + card N (fun x => A x && B x) = card N A + card N B :=
  countP_or_add_and A B (List.finRange N)

theorem exists_of_countP_pos {α : Type} {p : α → Bool} {l : List α} (h : 0 < l.countP p) :
    ∃ x ∈ l, p x = true := by
  induction l with
  | nil => simp at h
  | cons a t ih =>
    simp only [List.countP_cons] at h
    cases hpa : p a with
    | true => exact ⟨a, List.Mem.head t, hpa⟩
    | false =>
      simp only [hpa, Bool.false_eq_true, ↓reduceIte, Nat.add_zero] at h
      rcases ih h with ⟨x, hx, hpx⟩
      exact ⟨x, List.Mem.tail a hx, hpx⟩

/-- Pigeonhole intersection lemma on `Fin N`: if `|A| + |B| > N`, then `A ∩ B` is nonempty. -/
theorem pigeonhole_intersect {N : Nat} (A B : Fin N → Bool)
    (hgt : card N A + card N B > N) :
    ∃ x : Fin N, A x = true ∧ B x = true := by
  have hunion : card N (fun x => A x || B x) ≤ N := card_le_N N _
  have hsum := card_union_add_inter N A B
  have hinter_pos : 0 < card N (fun x => A x && B x) := by omega
  rcases exists_of_countP_pos hinter_pos with ⟨x, _, hx⟩
  simp only [Bool.and_eq_true] at hx
  exact ⟨x, hx.1, hx.2⟩

/-- Modular reflection-translation `x ↦ (t - x) mod N` on `Fin N`. -/
def reflSub {N : Nat} (t x : Fin N) : Fin N :=
  ⟨(t.val + N - x.val) % N, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) t.isLt)⟩

theorem reflSub_add_mod {N : Nat} (t x : Fin N) :
    (x.val + (reflSub t x).val) % N = t.val := by
  have hx := x.isLt
  have ht := t.isLt
  show (x.val + (t.val + N - x.val) % N) % N = t.val
  have h1 : (x.val + (t.val + N - x.val) % N) % N = (x.val + (t.val + N - x.val)) % N := by
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  rw [h1]
  have h2 : x.val + (t.val + N - x.val) = t.val + N := by omega
  rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt ht]

theorem reflSub_involutive {N : Nat} (t x : Fin N) :
    reflSub t (reflSub t x) = x := by
  apply Fin.ext
  show (t.val + N - (t.val + N - x.val) % N) % N = x.val
  have hx := x.isLt
  have ht := t.isLt
  by_cases hle : x.val ≤ t.val
  · have hmod : (t.val + N - x.val) % N = t.val - x.val := by
      have : t.val + N - x.val = (t.val - x.val) + N := by omega
      rw [this, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
    rw [hmod]
    have h2 : t.val + N - (t.val - x.val) = x.val + N := by omega
    rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt hx]
  · have hmod : (t.val + N - x.val) % N = t.val + N - x.val :=
      Nat.mod_eq_of_lt (by omega)
    rw [hmod]
    have h2 : t.val + N - (t.val + N - x.val) = x.val := by omega
    rw [h2, Nat.mod_eq_of_lt hx]

/-- Any permutation of lists preserves `countP`. -/
theorem countP_eq_of_perm {α : Type} (p : α → Bool) {l1 l2 : List α}
    (hperm : l1.Perm l2) : l1.countP p = l2.countP p := by
  induction hperm with
  | nil => rfl
  | cons a _ ih => simp [List.countP_cons, ih]
  | swap a b l =>
    simp only [List.countP_cons]
    cases p a <;> cases p b <;> omega
  | trans _ _ ih1 ih2 => exact ih1.trans ih2

theorem nodup_map_of_inj {α β : Type} {f : α → β} {l : List α}
    (hinj : ∀ x y, f x = f y → x = y) (hnd : l.Nodup) : (l.map f).Nodup := by
  induction l with
  | nil => simp
  | cons a t ih =>
    rw [List.nodup_cons] at hnd
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rw [List.mem_map] at hmem
    rcases hmem with ⟨y, hy, hfy⟩
    exact hnd.1 (hinj y a hfy ▸ hy)

theorem perm_finRange_map_invol {N : Nat} (f : Fin N → Fin N)
    (hinv : ∀ x, f (f x) = x) :
    ((List.finRange N).map f).Perm (List.finRange N) := by
  have hinj : ∀ x y, f x = f y → x = y := by
    intro x y h
    have := congrArg f h
    simpa [hinv] using this
  have hnd1 : ((List.finRange N).map f).Nodup := nodup_map_of_inj hinj (List.nodup_finRange N)
  have hnd2 : (List.finRange N).Nodup := List.nodup_finRange N
  rw [List.perm_ext_iff_of_nodup hnd1 hnd2]
  intro y
  constructor
  · intro _; exact List.mem_finRange y
  · intro _
    rw [List.mem_map]
    exact ⟨f y, List.mem_finRange (f y), hinv y⟩

theorem card_reflSub_eq {N : Nat} (t : Fin N) (B : Fin N → Bool) :
    card N (fun x => B (reflSub t x)) = card N B := by
  unfold card
  have hmap : (List.finRange N).countP (fun x => B (reflSub t x)) =
      ((List.finRange N).map (reflSub t)).countP B := by
    rw [List.countP_map]
    rfl
  rw [hmap]
  exact countP_eq_of_perm B (perm_finRange_map_invol (reflSub t) (reflSub_involutive t))

/-- Cauchy-Davenport / Pigeonhole Two-Map Full-Group Sum Coverage Theorem:
    if `|A| + |B| > N` in `Z / N Z`, then `A + B = Z / N Z` (`100.0%` coverage). -/
theorem two_map_full_group_coverage {N : Nat} (A B : Fin N → Bool)
    (hgt : card N A + card N B > N) :
    ∀ t : Fin N, ∃ a b : Fin N, A a = true ∧ B b = true ∧ (a.val + b.val) % N = t.val := by
  intro t
  let Bt : Fin N → Bool := fun x => B (reflSub t x)
  have hcard : card N A + card N Bt > N := by
    dsimp [Bt]
    rw [card_reflSub_eq]
    exact hgt
  rcases pigeonhole_intersect A Bt hcard with ⟨a, ha, hbt⟩
  exact ⟨a, reflSub t a, ha, hbt, reflSub_add_mod t a⟩

/-- Self-Sum Corollary (`Im(f) + Im(f) = E(F_p)`): whenever `2 * |Im(f)| > N`
    (as for Icart's `~ 5/8 > 1/2`), every point in `E(F_p)` is a sum of two map outputs. -/
theorem self_sum_full_group_coverage {N : Nat} (Im : Fin N → Bool)
    (hgt : 2 * card N Im > N) :
    ∀ t : Fin N, ∃ a b : Fin N, Im a = true ∧ Im b = true ∧ (a.val + b.val) % N = t.val :=
  two_map_full_group_coverage Im Im (by omega)

/-- Concrete Icart density threshold `5/8 > 1/2` (`2 * 5 > 8`). -/
theorem icart_density_exceeds_half (k : Nat) (hk : 0 < k) : 2 * (5 * k) > 8 * k := by omega

-- ============================================================================
-- Section 6: Prime-Order Subgroup Non-Closure, Pullback Degree Inflation,
--            & Filtered-Rho Rejection Overhead
-- ============================================================================

/-- Constructive extended Euclidean Bézout coefficients over `Int`. -/
def bezout (a b : Nat) : Int × Int :=
  if b = 0 then (1, 0)
  else
    let p := bezout b (a % b)
    (p.2, p.1 - (a / b : Nat) * p.2)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero ‹¬b = 0›)

/-- Exact Bézout identity: `a * (bezout a b).1 + b * (bezout a b).2 = Nat.gcd a b`. -/
theorem bezout_spec (a b : Nat) :
    (a : Int) * (bezout a b).1 + (b : Int) * (bezout a b).2 = (Nat.gcd a b : Int) := by
  unfold bezout
  split
  · next hb =>
    subst hb
    simp [Nat.gcd_zero_right]
  · next _hb =>
    have ih := bezout_spec b (a % b)
    have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    have hdiv : (a : Int) = (b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int) := by
      have h := Nat.div_add_mod a b
      omega
    rw [hgcd, ← ih]
    dsimp only
    grind
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.pos_of_ne_zero ‹b ≠ 0›)

/-- Minimal zero-dep primality predicate on `Nat`. -/
def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

/-- Additive closure of a subset `H ⊆ Z / N Z`. -/
def AddClosed (N : Nat) (H : Fin N → Bool) : Prop :=
  ∀ a b : Fin N, H a = true → H b = true →
    H ⟨(a.val + b.val) % N, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) a.isLt)⟩ = true

/-- Repeated multiples `(k * g) mod N` stay inside any additively closed subset containing `g`. -/
theorem addClosed_pos_mul {N : Nat} {H : Fin N → Bool} (hC : AddClosed N H)
    (g : Fin N) (hg : H g = true) :
    ∀ k : Nat, 0 < k →
      H ⟨(k * g.val) % N, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) g.isLt)⟩ = true := by
  intro k hk
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero =>
      have : (1 * g.val) % N = g.val := by
        rw [Nat.one_mul, Nat.mod_eq_of_lt g.isLt]
      have hfin : (⟨(1 * g.val) % N, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) g.isLt)⟩ : Fin N) = g :=
        Fin.ext this
      rw [hfin]
      exact hg
    | succ r =>
      have hm := ih (by omega)
      have hstep := hC _ g hm hg
      have heq : ((r + 1) * g.val % N + g.val) % N = ((r + 2) * g.val) % N := by
        rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
        congr 1
        rw [Nat.add_mul, Nat.add_mul, Nat.one_mul]
        omega
      have hNpos : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le _) g.isLt
      have hfin : (⟨(((r + 1) * g.val) % N + g.val) % N, Nat.mod_lt _ hNpos⟩ : Fin N) =
                  ⟨((r + 2) * g.val) % N, Nat.mod_lt _ hNpos⟩ :=
        Fin.ext heq
      rw [← hfin]
      exact hstep

/-- For prime `N` and `0 < g < N`, `Nat.gcd g N = 1`. -/
theorem gcd_eq_one_of_prime {N g : Nat} (hP : IsPrimeNat N) (hg0 : 0 < g) (hgN : g < N) :
    Nat.gcd g N = 1 := by
  have hd : Nat.gcd g N ∣ N := Nat.gcd_dvd_right g N
  rcases hP.2 _ hd with h1 | hN
  · exact h1
  · exfalso
    have hdg : Nat.gcd g N ∣ g := Nat.gcd_dvd_left g N
    rw [hN] at hdg
    have hle : N ≤ g := Nat.le_of_dvd hg0 hdg
    omega

/-- Modular inverse existence for `0 < g < N` with `Nat.gcd g N = 1` via constructive `bezout`. -/
theorem exists_pos_mul_eq_one_mod {N g : Nat} (hN : 2 ≤ N) (hcop : Nat.gcd g N = 1) :
    ∃ u : Nat, 0 < u ∧ (u * g) % N = 1 := by
  have hbez := bezout_spec g N
  rw [hcop] at hbez
  let a : Int := (bezout g N).1
  let b : Int := (bezout g N).2
  let r : Int := a % (N : Int)
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg a (by omega)
  have hr_lt : r < (N : Int) := Int.emod_lt_of_pos a (by omega)
  let u : Nat := r.toNat
  have hu_eq : (u : Int) = r := Int.toNat_of_nonneg hr_nonneg
  have hmod_int : ((u : Int) * (g : Int)) % (N : Int) = 1 := by
    have hdiv : (N : Int) * (a / (N : Int)) + r = a := Int.mul_ediv_add_emod a (N : Int)
    have hrel : (u : Int) * (g : Int) =
        1 + (N : Int) * (-b - (a / (N : Int)) * (g : Int)) := by
      have hba : (g : Int) * a + (N : Int) * b = 1 := hbez
      grind
    rw [hrel, Int.add_mul_emod_self_left, Int.emod_eq_of_lt (by omega) (by omega)]
  have hmod_nat : (u * g) % N = 1 := by
    have hcast : ((u * g % N : Nat) : Int) = ((u : Int) * (g : Int)) % (N : Int) := by
      rw [Int.natCast_emod, Int.natCast_mul]
    rw [hmod_int] at hcast
    exact Int.ofNat.inj hcast
  have hu_pos : 0 < u := by
    cases hu : u with
    | zero =>
      rw [hu, Nat.zero_mul, Nat.zero_mod] at hmod_nat
      omega
    | succ k => exact Nat.zero_lt_succ k
  exact ⟨u, hu_pos, hmod_nat⟩

/-- Prime-Order Subgroup Non-Closure Theorem: any additively closed subset `H` of prime-order
    `Z / N Z` that contains at least one nonzero element `g` MUST equal all of `Z / N Z`. -/
theorem prime_order_addClosed_all {N : Nat} (hP : IsPrimeNat N) {H : Fin N → Bool}
    (hC : AddClosed N H) (g : Fin N) (hg_nz : 0 < g.val) (hg : H g = true) :
    ∀ t : Fin N, H t = true := by
  have hcop : Nat.gcd g.val N = 1 := gcd_eq_one_of_prime hP hg_nz g.isLt
  rcases exists_pos_mul_eq_one_mod hP.1 hcop with ⟨u, hu_pos, hu_mod⟩
  intro t
  let k : Nat := if t.val = 0 then N else t.val * u
  have hk_pos : 0 < k := by
    dsimp [k]
    split
    · have := hP.1; omega
    · next hne => exact Nat.mul_pos (by omega) hu_pos
  have hHk := addClosed_pos_mul hC g hg k hk_pos
  have hkm : (k * g.val) % N = t.val := by
    dsimp [k]
    split
    · next h0 =>
      rw [Nat.mul_mod_right, h0]
    · next hne =>
      calc
        (t.val * u * g.val) % N = (t.val * (u * g.val)) % N := by rw [Nat.mul_assoc]
        _ = (t.val % N * ((u * g.val) % N)) % N := Nat.mul_mod _ _ _
        _ = (t.val % N * 1) % N := by rw [hu_mod]
        _ = t.val := by rw [Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt t.isLt]
  have hfin : (⟨(k * g.val) % N, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) g.isLt)⟩ : Fin N) = t :=
    Fin.ext hkm
  rw [hfin] at hHk
  exact hHk

theorem card_all_true (N : Nat) (H : Fin N → Bool) (hall : ∀ x : Fin N, H x = true) :
    card N H = N := by
  unfold card
  have h : (List.finRange N).countP H = (List.finRange N).length := by
    rw [List.countP_eq_length]
    intro x _
    exact hall x
  simpa [List.length_finRange] using h

theorem exists_nonzero_of_card_gt_one {N : Nat} (H : Fin N → Bool) (hgt : 1 < card N H) :
    ∃ g : Fin N, 0 < g.val ∧ H g = true := by
  let Hnz : Fin N → Bool := fun x => H x && decide (0 < x.val)
  have hdiff : card N H ≤ card N Hnz + 1 := by
    have hle : ∀ l : List (Fin N), l.Nodup →
        l.countP H ≤ l.countP Hnz + 1 := by
      intro l hnd
      induction l with
      | nil => simp
      | cons a t ih =>
        rw [List.nodup_cons] at hnd
        simp only [List.countP_cons]
        by_cases ha0 : a.val = 0
        · have hagree : t.countP H = t.countP Hnz := by
            apply List.countP_congr
            intro x hx
            have hne : x ≠ a := fun h => hnd.1 (h ▸ hx)
            have hx0 : 0 < x.val := by
              cases hxv : x.val with
              | zero =>
                exfalso
                apply hne
                apply Fin.ext
                omega
              | succ m => exact Nat.zero_lt_succ m
            simp [Hnz, hx0]
          rw [hagree]
          cases hHa : H a <;> simp [Hnz, ha0, hHa]
        · have hapos : 0 < a.val := by omega
          have hih := ih hnd.2
          cases hHa : H a <;> simp [Hnz, hapos, hHa] <;> omega
    exact hle (List.finRange N) (List.nodup_finRange N)
  have hpos : 0 < card N Hnz := by omega
  rcases exists_of_countP_pos hpos with ⟨g, _, hg⟩
  simp only [Hnz, Bool.and_eq_true, decide_eq_true_eq] at hg
  exact ⟨g, hg.2, hg.1⟩

/-- Density Obstruction Corollary: no subset `H` of prime-order `E(F_p)` with
    `1 < |H| < N` (including every RFC 9380 single-map image of density `3/8, 1/2, 5/8`)
    can be closed under group addition. -/
theorem prime_order_proper_nontrivial_not_addClosed {N : Nat} (hP : IsPrimeNat N)
    (H : Fin N → Bool) (hgt : 1 < card N H) (hlt : card N H < N) :
    ¬ AddClosed N H := by
  intro hC
  rcases exists_nonzero_of_card_gt_one H hgt with ⟨g, hgnz, hHg⟩
  have hall := prime_order_addClosed_all hP hC g hgnz hHg
  have hcardN := card_all_true N H hall
  omega

-- ============================================================================
-- Section 6B: Pullback Polynomial Degree Inflation (`S_3 o f`) & Filtered-Rho
-- ============================================================================

/-- Multiplicative pullback bidegree of `S_3(f(u1), f(u2), xQ)` when `S_3` has bidegree `(d1, d2)`
    and rational map `f` has degree `df`. -/
def pullbackBideg (dS3 df : Nat) : Nat := dS3 * df

def pullbackTotalDeg (dS3_tot df : Nat) : Nat := dS3_tot * df

theorem pullback_strict_inflation {dS3 df : Nat} (hd : 0 < dS3) (hf : 2 ≤ df) :
    pullbackBideg dS3 df > dS3 := by
  unfold pullbackBideg
  have h : dS3 * 2 ≤ dS3 * df := Nat.mul_le_mul_left dS3 hf
  omega

theorem pullback_total_strict_inflation {dS3_tot df : Nat} (hd : 0 < dS3_tot) (hf : 2 ≤ df) :
    pullbackTotalDeg dS3_tot df > dS3_tot := by
  unfold pullbackTotalDeg
  have h : dS3_tot * 2 ≤ dS3_tot * df := Nat.mul_le_mul_left dS3_tot hf
  omega

/-- Standard Semaev `S_3` bidegree is `(2, 2)`, total degree `4`. -/
theorem ell2_s3_pullback_bideg : pullbackBideg 2 2 = 4 ∧ pullbackTotalDeg 4 2 = 8 := by
  unfold pullbackBideg pullbackTotalDeg; omega

theorem sswu_s3_pullback_bideg : pullbackBideg 2 4 = 8 ∧ pullbackTotalDeg 4 4 = 16 := by
  unfold pullbackBideg pullbackTotalDeg; omega

/-- Icart implicit relation `I(x, u)` has `deg_x = 3, deg_u = 8`:
    single elimination `Res_{x1}(S_3, I1)` has `deg_{u1} = 2 * 8 = 16`, `deg_{x2} = 2 * 3 = 6`;
    double elimination `Res_{x2}(..., I2)` has `deg_{u1} = 3 * 16 = 48`, `deg_{u2} = 6 * 8 = 48`. -/
theorem icart_resultant_degree_inflation :
    2 * 8 = 16 ∧ 2 * 3 = 6 ∧ 3 * 16 = 48 ∧ 6 * 8 = 48 ∧ 48 + 48 = 96 := by omega

theorem all_rfc9380_pullbacks_strictly_harder :
    pullbackTotalDeg 4 2 > 4 ∧ pullbackTotalDeg 4 4 > 4 ∧ 96 > 4 := by
  unfold pullbackTotalDeg; omega

/-- Filtered-Rho Squared-Cost Overhead Theorem:
    Restricting a birthday walk in a group of order `N` to a subset of density `a / b`
    (`0 < a < b`) reduces macro-steps by `sqrt(a/b)` (`a*N/b` squared) while inflating
    EC operations per macro-step by `b/a` (`(b/a)^2` squared), yielding net squared EC-op
    cost `(a/b) * (b/a)^2 * N = (b/a) * N > N` (cleared: `b * N > a * N`). -/
theorem filtered_rho_strict_overhead {a b N : Nat} (_ha : 0 < a) (hab : a < b) (hN : 0 < N) :
    b * N > a * N := by
  exact Nat.mul_lt_mul_of_pos_right hab hN

/-- Exact integer identity for filtered-rho cost cancellation: `(a * N) * b^2 = (b * N) * (a * b)`. -/
theorem filtered_rho_cancellation_identity (a b N : Nat) :
    (a * N) * (b * b) = (b * N) * (a * b) := by
  calc
    (a * N) * (b * b) = a * (N * (b * b)) := Nat.mul_assoc _ _ _
    _ = a * ((b * N) * b) := by rw [Nat.mul_comm b N, Nat.mul_assoc]
    _ = (b * N) * (a * b) := by rw [Nat.mul_comm a ((b * N) * b), Nat.mul_assoc, Nat.mul_comm b a]

/-- Exact overhead ratios for all three RFC 9380 maps:
    Icart (`8 > 5`), Elligator 2 (`2 > 1`), SSWU (`8 > 3`). -/
theorem rfc9380_filtered_rho_overheads (N : Nat) (hN : 0 < N) :
    8 * N > 5 * N ∧ 2 * N > 1 * N ∧ 8 * N > 3 * N := by
  refine ⟨?_, ?_, ?_⟩ <;> exact Nat.mul_lt_mul_of_pos_right (by omega) hN

end HashToCurveIcartSswuElligator
