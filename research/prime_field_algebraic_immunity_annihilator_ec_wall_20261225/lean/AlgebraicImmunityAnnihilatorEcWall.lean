/-!
# Courtois–Meier Algebraic Immunity & Low-Degree `GF(2)` Annihilator Wall on Prime-Order `E(F_p)`

Pure Core Lean 4 (`v4.34.1`) constructive formalization (zero Mathlib, zero external dependencies,
zero `sorry`, zero custom axioms, zero `native_decide`; standard axioms `[propext, Quot.sound]` only).

Covers:
1. Exact `GF(2)` (`Bool`) ring laws (`xor` = addition, `and` = multiplication, `not` = `+ 1`).
2. Exact Boolean annihilator semantics (`IsAnnihilator f g`), double-negation symmetry,
   ideal closure, pullback invariance, complement exclusion, and `E(F_p)` negation-parity lifting.
3. Constructive high-degree low-`AI` witnesses (`AI = 1` for arbitrary-degree monomial products
   and affine-shifted products; `AI = 2` for planted quadratic annihilator constructions).
4. Exact `GF(2)` linear evaluation, constructive pigeonhole principle on `Fin`, `Fin k → Bool`
   bijection with `Fin (2^k)`, rank-nullity kernel existence, and Courtois–Meier counting existence.
5. Exact binomial coefficients, Pascal identity, absorption, central-binomial recursion,
   middle-term domination, full binomial sum `2^n`, and Courtois–Meier half-degree bounds.
6. Linear central-binomial lower bound `4^k ≤ (2k + 1) * C(2k, k)` and Wallis quadratic
   lower bound `4^(2k) ≤ (4k + 1) * C(2k, k)^2`.
7. Asymptotic exponential separation vs Pollard `rho` (`2^(n/2)`).
8. Concrete cryptographic certifications (`16b`, `18b`, `128b`, `192b`, `224b`, `secp256k1 / 256b`,
   `384b`, `512b`), proving `C(256, 128) > 2^251` and sparse Courtois–Meier linear algebra
   `C(256, 128)^2 > 2^502` (`+374` bits worse than `2^128` Pollard `rho`).
-/

namespace AlgebraicImmunityAnnihilatorEcWall

-- ============================================================================
-- Section 1: Exact GF(2) (Bool) Ring & Boolean Algebra Laws (25 theorems)
-- ============================================================================

theorem gf2_add_comm (a b : Bool) : (a ^^ b) = (b ^^ a) := by
  cases a <;> cases b <;> rfl

theorem gf2_add_assoc (a b c : Bool) : ((a ^^ b) ^^ c) = (a ^^ (b ^^ c)) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem gf2_add_false_left (a : Bool) : (false ^^ a) = a := by
  cases a <;> rfl

theorem gf2_add_false_right (a : Bool) : (a ^^ false) = a := by
  cases a <;> rfl

theorem gf2_add_self (a : Bool) : (a ^^ a) = false := by
  cases a <;> rfl

theorem gf2_not_eq_add_true (a : Bool) : (!a) = (true ^^ a) := by
  cases a <;> rfl

theorem gf2_not_eq_add_true_right (a : Bool) : (!a) = (a ^^ true) := by
  cases a <;> rfl

theorem gf2_not_not (a : Bool) : (!(!a)) = a := by
  cases a <;> rfl

theorem gf2_add_not_left (a b : Bool) : ((!a) ^^ b) = !(a ^^ b) := by
  cases a <;> cases b <;> rfl

theorem gf2_add_not_right (a b : Bool) : (a ^^ (!b)) = !(a ^^ b) := by
  cases a <;> cases b <;> rfl

theorem gf2_add_not_both (a b : Bool) : ((!a) ^^ (!b)) = (a ^^ b) := by
  cases a <;> cases b <;> rfl

theorem gf2_mul_comm (a b : Bool) : (a && b) = (b && a) := by
  cases a <;> cases b <;> rfl

theorem gf2_mul_assoc (a b c : Bool) : ((a && b) && c) = (a && (b && c)) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem gf2_mul_false_left (a : Bool) : (false && a) = false := by
  cases a <;> rfl

theorem gf2_mul_false_right (a : Bool) : (a && false) = false := by
  cases a <;> rfl

theorem gf2_mul_true_left (a : Bool) : (true && a) = a := by
  cases a <;> rfl

theorem gf2_mul_true_right (a : Bool) : (a && true) = a := by
  cases a <;> rfl

theorem gf2_mul_self (a : Bool) : (a && a) = a := by
  cases a <;> rfl

theorem gf2_mul_not_self (a : Bool) : (a && (!a)) = false := by
  cases a <;> rfl

theorem gf2_not_mul_self (a : Bool) : ((!a) && a) = false := by
  cases a <;> rfl

theorem gf2_mul_add_distrib_left (a b c : Bool) : (a && (b ^^ c)) = ((a && b) ^^ (a && c)) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem gf2_mul_add_distrib_right (a b c : Bool) : ((a ^^ b) && c) = ((a && c) ^^ (b && c)) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem gf2_add_eq_false_iff (a b : Bool) : (a ^^ b) = false ↔ a = b := by
  cases a <;> cases b <;> simp

theorem gf2_add_eq_true_iff (a b : Bool) : (a ^^ b) = true ↔ a ≠ b := by
  cases a <;> cases b <;> simp

theorem gf2_add_cancel_left (a b c : Bool) : (a ^^ b) = (a ^^ c) ↔ b = c := by
  cases a <;> cases b <;> cases c <;> simp

-- ============================================================================
-- Section 2: Boolean Annihilator Semantics, Symmetry & Ideal Laws (30 theorems)
-- ============================================================================

def IsAnnihilator {α : Type} (f g : α → Bool) : Prop :=
  ∀ x : α, (f x && g x) = false

def IsNonZero {α : Type} (g : α → Bool) : Prop :=
  ∃ x : α, g x = true

def complF {α : Type} (f : α → Bool) : α → Bool :=
  fun x => !f x

def zeroF {α : Type} : α → Bool :=
  fun _ => false

def oneF {α : Type} : α → Bool :=
  fun _ => true

def xorF {α : Type} (f g : α → Bool) : α → Bool :=
  fun x => f x ^^ g x

def mulF {α : Type} (f g : α → Bool) : α → Bool :=
  fun x => f x && g x

def HasAnnihilator {α : Type} (f g : α → Bool) : Prop :=
  IsNonZero g ∧ (IsAnnihilator f g ∨ IsAnnihilator (complF f) g)

theorem isAnnihilator_comm {α : Type} (f g : α → Bool) :
    IsAnnihilator f g ↔ IsAnnihilator g f := by
  constructor <;> intro h x <;> rw [gf2_mul_comm] <;> exact h x

theorem isAnnihilator_iff_imp {α : Type} (f g : α → Bool) :
    IsAnnihilator f g ↔ ∀ x, f x = true → g x = false := by
  constructor
  · intro h x hf
    have hx := h x
    rw [hf, gf2_mul_true_left] at hx
    exact hx
  · intro h x
    cases hf : f x
    · rfl
    · rw [gf2_mul_true_left]
      exact h x hf

theorem isAnnihilator_iff_contrapositive {α : Type} (f g : α → Bool) :
    IsAnnihilator f g ↔ ∀ x, g x = true → f x = false := by
  rw [isAnnihilator_comm, isAnnihilator_iff_imp]

theorem isAnnihilator_zero_right {α : Type} (f : α → Bool) :
    IsAnnihilator f zeroF := by
  intro x
  exact gf2_mul_false_right (f x)

theorem isAnnihilator_zero_left {α : Type} (g : α → Bool) :
    IsAnnihilator zeroF g := by
  intro x
  exact gf2_mul_false_left (g x)

theorem isAnnihilator_compl_self {α : Type} (f : α → Bool) :
    IsAnnihilator f (complF f) := by
  intro x
  exact gf2_mul_not_self (f x)

theorem isAnnihilator_self_compl {α : Type} (f : α → Bool) :
    IsAnnihilator (complF f) f := by
  intro x
  exact gf2_not_mul_self (f x)

theorem complF_complF {α : Type} (f : α → Bool) :
    complF (complF f) = f := by
  funext x
  exact gf2_not_not (f x)

theorem isAnnihilator_compl_compl_iff {α : Type} (f g : α → Bool) :
    IsAnnihilator f g ↔ IsAnnihilator (complF (complF f)) g := by
  rw [complF_complF]

theorem isAnnihilator_compl_eq_xor_one {α : Type} (f g : α → Bool) :
    IsAnnihilator (complF f) g ↔ IsAnnihilator (xorF oneF f) g := by
  have h : complF f = xorF oneF f := by
    funext x
    exact gf2_not_eq_add_true (f x)
  rw [h]

theorem isAnnihilator_xor_closed {α : Type} (f g₁ g₂ : α → Bool)
    (h₁ : IsAnnihilator f g₁) (h₂ : IsAnnihilator f g₂) :
    IsAnnihilator f (xorF g₁ g₂) := by
  intro x
  change (f x && (g₁ x ^^ g₂ x)) = false
  rw [gf2_mul_add_distrib_left, h₁ x, h₂ x]
  rfl

theorem isAnnihilator_mul_closed_right {α : Type} (f g h : α → Bool)
    (hg : IsAnnihilator f g) : IsAnnihilator f (mulF g h) := by
  intro x
  change (f x && (g x && h x)) = false
  rw [← gf2_mul_assoc, hg x, gf2_mul_false_left]

theorem isAnnihilator_mul_closed_left {α : Type} (f g h : α → Bool)
    (hg : IsAnnihilator f g) : IsAnnihilator f (mulF h g) := by
  intro x
  change (f x && (h x && g x)) = false
  rw [gf2_mul_comm (h x) (g x), ← gf2_mul_assoc, hg x, gf2_mul_false_left]

theorem isAnnihilator_of_mul_left {α : Type} (f₁ f₂ g : α → Bool)
    (h : IsAnnihilator f₁ g) : IsAnnihilator (mulF f₁ f₂) g := by
  intro x
  change ((f₁ x && f₂ x) && g x) = false
  rw [gf2_mul_assoc, gf2_mul_comm (f₂ x) (g x), ← gf2_mul_assoc, h x, gf2_mul_false_left]

theorem isAnnihilator_of_mul_right {α : Type} (f₁ f₂ g : α → Bool)
    (h : IsAnnihilator f₂ g) : IsAnnihilator (mulF f₁ f₂) g := by
  intro x
  change ((f₁ x && f₂ x) && g x) = false
  rw [gf2_mul_assoc, h x, gf2_mul_false_right]

theorem isAnnihilator_both_imp_zero {α : Type} (f g : α → Bool)
    (h₁ : IsAnnihilator f g) (h₂ : IsAnnihilator (complF f) g) :
    ∀ x, g x = false := by
  intro x
  cases hf : f x
  · have hx := h₂ x
    simp [complF, hf] at hx
    exact hx
  · have hx := h₁ x
    simp [hf] at hx
    exact hx

theorem not_isAnnihilator_both_of_nonZero {α : Type} (f g : α → Bool)
    (hnz : IsNonZero g) (h₁ : IsAnnihilator f g) :
    ¬ IsAnnihilator (complF f) g := by
  intro h₂
  rcases hnz with ⟨x, hx⟩
  have hzero := isAnnihilator_both_imp_zero f g h₁ h₂ x
  rw [hx] at hzero
  cases hzero

theorem isAnnihilator_oneF_iff_zero {α : Type} (g : α → Bool) :
    IsAnnihilator oneF g ↔ ∀ x, g x = false := by
  constructor
  · intro h x
    have hx := h x
    simpa [oneF] using hx
  · intro h x
    simpa [oneF] using h x

theorem isAnnihilator_nonZero_imp_not_oneF {α : Type} (f g : α → Bool)
    (hnz : IsNonZero g) (h : IsAnnihilator f g) : f ≠ oneF := by
  intro heq
  subst heq
  rcases hnz with ⟨x, hx⟩
  have hz := (isAnnihilator_oneF_iff_zero g).mp h x
  rw [hx] at hz
  cases hz

theorem isAnnihilator_compl_nonZero_imp_not_zeroF {α : Type} (f g : α → Bool)
    (hnz : IsNonZero g) (h : IsAnnihilator (complF f) g) : f ≠ zeroF := by
  intro heq
  subst heq
  rcases hnz with ⟨x, hx⟩
  have hz := h x
  simp [complF, zeroF, hx] at hz

theorem isAnnihilator_pullback {α β : Type} (φ : β → α) (f g : α → Bool)
    (h : IsAnnihilator f g) : IsAnnihilator (fun b => f (φ b)) (fun b => g (φ b)) := by
  intro b
  exact h (φ b)

theorem isAnnihilator_equiv_iff {α β : Type} (φ : β → α) (ψ : α → β)
    (hφψ : ∀ a, φ (ψ a) = a) (f g : α → Bool) :
    IsAnnihilator f g ↔ IsAnnihilator (fun b => f (φ b)) (fun b => g (φ b)) := by
  constructor
  · exact isAnnihilator_pullback φ f g
  · intro h a
    have hb := h (ψ a)
    dsimp only at hb
    rwa [hφψ a] at hb

theorem isNonZero_pullback_surj {α β : Type} (φ : β → α) (ψ : α → β)
    (hφψ : ∀ a, φ (ψ a) = a) (g : α → Bool) (hnz : IsNonZero g) :
    IsNonZero (fun b => g (φ b)) := by
  rcases hnz with ⟨a, ha⟩
  refine ⟨ψ a, ?_⟩
  dsimp only
  rwa [hφψ a]

theorem hasAnnihilator_compl_iff {α : Type} (f g : α → Bool) :
    HasAnnihilator f g ↔ HasAnnihilator (complF f) g := by
  unfold HasAnnihilator
  rw [complF_complF]
  constructor
  · rintro ⟨hnz, h | h⟩
    · exact ⟨hnz, Or.inr h⟩
    · exact ⟨hnz, Or.inl h⟩
  · rintro ⟨hnz, h | h⟩
    · exact ⟨hnz, Or.inr h⟩
    · exact ⟨hnz, Or.inl h⟩

theorem hasAnnihilator_self_of_nonZero {α : Type} (f : α → Bool) (hnz : IsNonZero f) :
    HasAnnihilator f f :=
  ⟨hnz, Or.inr (isAnnihilator_self_compl f)⟩

theorem hasAnnihilator_compl_of_nonZero {α : Type} (f : α → Bool) (hnz : IsNonZero (complF f)) :
    HasAnnihilator f (complF f) :=
  ⟨hnz, Or.inl (isAnnihilator_compl_self f)⟩

theorem isAnnihilator_eq_zero_on_support {α : Type} (f g : α → Bool)
    (h : IsAnnihilator f g) (x : α) (hf : f x = true) : g x = false :=
  (isAnnihilator_iff_imp f g).mp h x hf

theorem isAnnihilator_mul_eq_self_compl {α : Type} (f g : α → Bool)
    (h : IsAnnihilator f g) : ∀ x, (complF f x && g x) = g x := by
  intro x
  cases hf : f x
  · simp [complF, hf]
  · have hg := isAnnihilator_eq_zero_on_support f g h x hf
    simp [complF, hf, hg]

theorem isAnnihilator_iff_mul_compl_eq {α : Type} (f g : α → Bool) :
    IsAnnihilator f g ↔ ∀ x, (complF f x && g x) = g x := by
  constructor
  · exact isAnnihilator_mul_eq_self_compl f g
  · intro h x
    have hx := h x
    cases hf : f x
    · rfl
    · simp only [complF, hf, Bool.not_true, Bool.false_and] at hx
      rw [← hx]
      rfl

theorem isAnnihilator_xor_self_eq_compl_annih {α : Type} (f g : α → Bool) :
    IsAnnihilator f (xorF g (mulF f g)) := by
  intro x
  change (f x && (g x ^^ (f x && g x))) = false
  cases f x <;> cases g x <;> rfl

-- ============================================================================
-- Section 3: High-Degree Low-AI Witnesses & E(F_p) Parity Lifting (22 theorems)
-- ============================================================================

/-- Monomial product `x_0 && x_1 && ... && x_{k-1}` of exact ANF degree `k`. -/
def monoProd : Nat → (Nat → Bool) → Bool
  | 0, _ => true
  | k + 1, x => monoProd k x && x k

/-- Affine-shifted monomial product `(x_0 ^^ c_0) && ... && (x_{k-1} ^^ c_{k-1})`. -/
def shiftedMonoProd : Nat → (Nat → Bool) → (Nat → Bool) → Bool
  | 0, _, _ => true
  | k + 1, c, x => shiftedMonoProd k c x && (x k ^^ c k)

/-- Planted `AI <= 2` construction `f(x) = (!g2 x) && h x`. -/
def plantedAI2 {α : Type} (g₂ h : α → Bool) : α → Bool :=
  fun x => (!g₂ x) && h x

/-- E(F_p) inverse bit parity lift `f_inv(x, b) = b ^^ h(x)` arising from `Q = (x, y)` vs `-Q = (x, p - y)`. -/
def parityLift {α : Type} (h : α → Bool) : α × Bool → Bool :=
  fun p => p.2 ^^ h p.1

/-- Linear decomposition of a bivariate annihilator `g(x, b) = g₀(x) ^^ (b && g₁(x))`. -/
def parityDecomp {α : Type} (g₀ g₁ : α → Bool) : α × Bool → Bool :=
  fun p => g₀ p.1 ^^ (p.2 && g₁ p.1)

theorem monoProd_zero (x : Nat → Bool) : monoProd 0 x = true := rfl

theorem monoProd_succ (k : Nat) (x : Nat → Bool) :
    monoProd (k + 1) x = (monoProd k x && x k) := rfl

theorem monoProd_eq_true_iff (k : Nat) (x : Nat → Bool) :
    monoProd k x = true ↔ ∀ i, i < k → x i = true := by
  induction k with
  | zero =>
    simp [monoProd]
  | succ k ih =>
    simp only [monoProd, Bool.and_eq_true, ih]
    constructor
    · rintro ⟨h1, h2⟩ i hi
      by_cases hlt : i < k
      · exact h1 i hlt
      · have heq : i = k := by omega
        subst heq
        exact h2
    · intro h
      exact ⟨fun i hi => h i (by omega), h k (by omega)⟩

theorem monoProd_eq_false_of_var_false (k i : Nat) (hi : i < k) (x : Nat → Bool)
    (hxi : x i = false) : monoProd k x = false := by
  cases hm : monoProd k x
  · rfl
  · have ht := (monoProd_eq_true_iff k x).mp hm i hi
    rw [hxi] at ht
    cases ht

theorem isAnnihilator_monoProd_var (k i : Nat) (hi : i < k) :
    IsAnnihilator (monoProd k) (fun x => !(x i)) := by
  intro x
  cases hxi : x i
  · rw [monoProd_eq_false_of_var_false k i hi x hxi]
    rfl
  · dsimp only
    rw [hxi]
    exact gf2_mul_false_right _

theorem nonZero_not_var (i : Nat) : IsNonZero (fun x : Nat → Bool => !(x i)) :=
  ⟨fun _ => false, rfl⟩

theorem hasAnnihilator_monoProd_deg1 (k i : Nat) (hi : i < k) :
    HasAnnihilator (monoProd k) (fun x => !(x i)) :=
  ⟨nonZero_not_var i, Or.inl (isAnnihilator_monoProd_var k i hi)⟩

theorem shiftedMonoProd_eq_true_iff (k : Nat) (c x : Nat → Bool) :
    shiftedMonoProd k c x = true ↔ ∀ i, i < k → (x i ^^ c i) = true := by
  induction k with
  | zero => simp [shiftedMonoProd]
  | succ k ih =>
    simp only [shiftedMonoProd, Bool.and_eq_true, ih]
    constructor
    · rintro ⟨h1, h2⟩ i hi
      by_cases hlt : i < k
      · exact h1 i hlt
      · have heq : i = k := by omega
        subst heq
        exact h2
    · intro h
      exact ⟨fun i hi => h i (by omega), h k (by omega)⟩

theorem shiftedMonoProd_eq_false_of_eq (k i : Nat) (hi : i < k) (c x : Nat → Bool)
    (hxi : (x i ^^ c i) = false) : shiftedMonoProd k c x = false := by
  cases hm : shiftedMonoProd k c x
  · rfl
  · have ht := (shiftedMonoProd_eq_true_iff k c x).mp hm i hi
    rw [hxi] at ht
    cases ht

theorem isAnnihilator_shiftedMonoProd_var (k i : Nat) (hi : i < k) (c : Nat → Bool) :
    IsAnnihilator (shiftedMonoProd k c) (fun x => !(x i ^^ c i)) := by
  intro x
  cases hxc : (x i ^^ c i)
  · rw [shiftedMonoProd_eq_false_of_eq k i hi c x hxc]
    rfl
  · dsimp only
    rw [hxc]
    exact gf2_mul_false_right _

theorem nonZero_not_xor_var (i : Nat) (c : Nat → Bool) :
    IsNonZero (fun x : Nat → Bool => !(x i ^^ c i)) :=
  ⟨c, by simp⟩

theorem hasAnnihilator_shiftedMonoProd_deg1 (k i : Nat) (hi : i < k) (c : Nat → Bool) :
    HasAnnihilator (shiftedMonoProd k c) (fun x => !(x i ^^ c i)) :=
  ⟨nonZero_not_xor_var i c, Or.inl (isAnnihilator_shiftedMonoProd_var k i hi c)⟩

theorem isAnnihilator_plantedAI2 {α : Type} (g₂ h : α → Bool) :
    IsAnnihilator (plantedAI2 g₂ h) g₂ := by
  intro x
  change (((!g₂ x) && h x) && g₂ x) = false
  cases g₂ x <;> cases h x <;> rfl

theorem hasAnnihilator_plantedAI2 {α : Type} (g₂ h : α → Bool) (hnz : IsNonZero g₂) :
    HasAnnihilator (plantedAI2 g₂ h) g₂ :=
  ⟨hnz, Or.inl (isAnnihilator_plantedAI2 g₂ h)⟩

theorem isAnnihilator_plantedAI2_of_annih_h {α : Type} (g₂ h g : α → Bool)
    (hg : IsAnnihilator h g) : IsAnnihilator (plantedAI2 g₂ h) g := by
  intro x
  change (((!g₂ x) && h x) && g x) = false
  rw [gf2_mul_assoc, hg x, gf2_mul_false_right]

theorem parityLift_flip {α : Type} (h : α → Bool) (x : α) (b : Bool) :
    parityLift h (x, !b) = !(parityLift h (x, b)) := by
  unfold parityLift
  exact gf2_add_not_left b (h x)

theorem complF_parityLift {α : Type} (h : α → Bool) (x : α) (b : Bool) :
    complF (parityLift h) (x, b) = parityLift h (x, !b) := by
  rw [parityLift_flip]
  rfl

theorem parityDecomp_false {α : Type} (g₀ g₁ : α → Bool) (x : α) :
    parityDecomp g₀ g₁ (x, false) = g₀ x := by
  simp [parityDecomp]

theorem parityDecomp_true {α : Type} (g₀ g₁ : α → Bool) (x : α) :
    parityDecomp g₀ g₁ (x, true) = (g₀ x ^^ g₁ x) := by
  simp [parityDecomp]

/-- Exact characterization of annihilators of the `E(F_p)` negation-parity lifted predicate
    `f_inv(x, b) = b ^^ h(x)`: `g(x, b) = g₀(x) ^^ b*g₁(x)` annihilates `f_inv` iff
    `g₀` annihilates `h` AND `g₀ ^^ g₁` annihilates `1 + h`. -/
theorem isAnnihilator_parityLift_iff {α : Type} (h g₀ g₁ : α → Bool) :
    IsAnnihilator (parityLift h) (parityDecomp g₀ g₁) ↔
      (IsAnnihilator h g₀ ∧ IsAnnihilator (complF h) (xorF g₀ g₁)) := by
  constructor
  · intro hann
    constructor
    · intro x
      have h0 := hann (x, false)
      simpa [parityLift, parityDecomp] using h0
    · intro x
      have h1 := hann (x, true)
      dsimp only [parityLift, parityDecomp] at h1
      dsimp only [complF, xorF]
      rw [gf2_not_eq_add_true]
      simpa using h1
  · rintro ⟨h0, h1⟩ ⟨x, b⟩
    cases b
    · simpa [parityLift, parityDecomp] using h0 x
    · have hx := h1 x
      dsimp only [complF, xorF] at hx
      dsimp only [parityLift, parityDecomp]
      rw [gf2_not_eq_add_true] at hx
      simpa using hx

theorem parityLift_nonZero_decomp_imp_base {α : Type} (g₀ g₁ : α → Bool)
    (hnz : IsNonZero (parityDecomp g₀ g₁)) :
    IsNonZero g₀ ∨ IsNonZero (xorF g₀ g₁) := by
  rcases hnz with ⟨⟨x, b⟩, hb⟩
  cases b
  · left
    exact ⟨x, by simpa [parityDecomp] using hb⟩
  · right
    exact ⟨x, by simpa [parityDecomp, xorF] using hb⟩

theorem parityLift_annih_imp_base_hasAnnihilator {α : Type} (h g₀ g₁ : α → Bool)
    (hnz : IsNonZero (parityDecomp g₀ g₁))
    (hann : IsAnnihilator (parityLift h) (parityDecomp g₀ g₁)) :
    HasAnnihilator h g₀ ∨ HasAnnihilator h (xorF g₀ g₁) := by
  rcases (isAnnihilator_parityLift_iff h g₀ g₁).mp hann with ⟨h0, h1⟩
  rcases parityLift_nonZero_decomp_imp_base g₀ g₁ hnz with hnz0 | hnz1
  · exact Or.inl ⟨hnz0, Or.inl h0⟩
  · exact Or.inr ⟨hnz1, Or.inr h1⟩

-- ============================================================================
-- Section 4: GF(2) Linear Evaluation, Constructive Pigeonhole & Kernel Existence (24 theorems)
-- ============================================================================

def vecXor {k : Nat} (u v : Fin k → Bool) : Fin k → Bool :=
  fun i => u i ^^ v i

def vecZero (k : Nat) : Fin k → Bool :=
  fun _ => false

def vecDot : ∀ {k : Nat}, (Fin k → Bool) → (Fin k → Bool) → Bool
  | 0, _, _ => false
  | _ + 1, u, v => (u 0 && v 0) ^^ vecDot (fun i => u i.succ) (fun i => v i.succ)

theorem vecXor_self {k : Nat} (u : Fin k → Bool) : vecXor u u = vecZero k := by
  funext i
  exact gf2_add_self (u i)

theorem vecXor_comm {k : Nat} (u v : Fin k → Bool) : vecXor u v = vecXor v u := by
  funext i
  exact gf2_add_comm (u i) (v i)

theorem vecXor_nonZero_of_ne {k : Nat} (u v : Fin k → Bool) (hne : u ≠ v) :
    ∃ i : Fin k, vecXor u v i = true := by
  have hne_pt : ∃ i : Fin k, u i ≠ v i := by
    by_cases h : ∀ i : Fin k, u i = v i
    · exact absurd (funext h) hne
    · have hex : ∀ n (P : Fin n → Prop) [DecidablePred P],
          (¬ ∀ i, P i) → ∃ i, ¬ P i := by
        intro n
        induction n with
        | zero => intro P _ h; exact absurd (fun i => Fin.elim0 i) h
        | succ n ih =>
          intro P _ h
          by_cases h0 : P 0
          · have hrest : ¬ ∀ j : Fin n, P j.succ := by
              intro hr
              apply h
              intro i
              refine Fin.cases h0 (fun j => hr j) i
            rcases ih (fun j => P j.succ) hrest with ⟨j, hj⟩
            exact ⟨j.succ, hj⟩
          · exact ⟨0, h0⟩
      exact hex k (fun i => u i = v i) h
  rcases hne_pt with ⟨i, hi⟩
  exact ⟨i, (gf2_add_eq_true_iff (u i) (v i)).mpr hi⟩

theorem vecDot_zero_left {k : Nat} (v : Fin k → Bool) :
    vecDot (vecZero k) v = false := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change ((false && v 0) ^^ vecDot (vecZero k) (fun i => v i.succ)) = false
    rw [ih]
    rfl

theorem vecDot_zero_right {k : Nat} (u : Fin k → Bool) :
    vecDot u (vecZero k) = false := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change ((u 0 && false) ^^ vecDot (fun i => u i.succ) (vecZero k)) = false
    rw [gf2_mul_false_right, ih]
    rfl

theorem vecDot_xor_left {k : Nat} (u₁ u₂ v : Fin k → Bool) :
    vecDot (vecXor u₁ u₂) v = (vecDot u₁ v ^^ vecDot u₂ v) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change (((u₁ 0 ^^ u₂ 0) && v 0) ^^ vecDot (vecXor (fun i => u₁ i.succ) (fun i => u₂ i.succ)) (fun i => v i.succ)) =
      (((u₁ 0 && v 0) ^^ vecDot (fun i => u₁ i.succ) (fun i => v i.succ)) ^^
       ((u₂ 0 && v 0) ^^ vecDot (fun i => u₂ i.succ) (fun i => v i.succ)))
    rw [ih, gf2_mul_add_distrib_right]
    cases (u₁ 0 && v 0) <;> cases (u₂ 0 && v 0) <;>
      cases (vecDot (fun i => u₁ i.succ) (fun i => v i.succ)) <;>
      cases (vecDot (fun i => u₂ i.succ) (fun i => v i.succ)) <;> rfl

theorem vecDot_xor_right {k : Nat} (u v₁ v₂ : Fin k → Bool) :
    vecDot u (vecXor v₁ v₂) = (vecDot u v₁ ^^ vecDot u v₂) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change ((u 0 && (v₁ 0 ^^ v₂ 0)) ^^ vecDot (fun i => u i.succ) (vecXor (fun i => v₁ i.succ) (fun i => v₂ i.succ))) =
      (((u 0 && v₁ 0) ^^ vecDot (fun i => u i.succ) (fun i => v₁ i.succ)) ^^
       ((u 0 && v₂ 0) ^^ vecDot (fun i => u i.succ) (fun i => v₂ i.succ)))
    rw [ih, gf2_mul_add_distrib_left]
    cases (u 0 && v₁ 0) <;> cases (u 0 && v₂ 0) <;>
      cases (vecDot (fun i => u i.succ) (fun i => v₁ i.succ)) <;>
      cases (vecDot (fun i => u i.succ) (fun i => v₂ i.succ)) <;> rfl

/-- Constructive search for a preimage in `Fin n` matching `target : Fin b`. -/
def findPreimage {a b : Nat} (φ : Fin a → Fin b) (target : Fin b) :
    ∀ n : Nat, n ≤ a → Option (Fin a)
  | 0, _ => none
  | n + 1, hn =>
    let idx : Fin a := ⟨n, hn⟩
    if φ idx = target then some idx else findPreimage φ target n (Nat.le_of_succ_le hn)

theorem findPreimage_some {a b : Nat} (φ : Fin a → Fin b) (target : Fin b)
    (n : Nat) (hn : n ≤ a) (x : Fin a)
    (h : findPreimage φ target n hn = some x) : φ x = target ∧ x.val < n := by
  induction n with
  | zero => cases h
  | succ n ih =>
    unfold findPreimage at h
    by_cases heq : φ ⟨n, hn⟩ = target
    · simp [heq] at h
      subst h
      exact ⟨heq, Nat.lt_succ_self n⟩
    · simp [heq] at h
      rcases ih (Nat.le_of_succ_le hn) h with ⟨h1, h2⟩
      exact ⟨h1, Nat.lt_succ_of_lt h2⟩

theorem findPreimage_none {a b : Nat} (φ : Fin a → Fin b) (target : Fin b)
    (n : Nat) (hn : n ≤ a) (h : findPreimage φ target n hn = none) :
    ∀ (i : Fin a), i.val < n → φ i ≠ target := by
  induction n with
  | zero => intro i hi; omega
  | succ n ih =>
    unfold findPreimage at h
    by_cases heq : φ ⟨n, hn⟩ = target
    · simp [heq] at h
    · simp [heq] at h
      intro i hi
      by_cases hlt : i.val < n
      · exact ih (Nat.le_of_succ_le hn) h i hlt
      · have hval : i = ⟨n, hn⟩ := Fin.ext (show i.val = n by omega)
        subst hval
        exact heq

/-- Constructive pigeonhole principle on `Fin a → Fin b` for `b < a` (zero Mathlib). -/
theorem pigeonhole_fin :
    ∀ {a b : Nat} (φ : Fin a → Fin b), b < a → ∃ i j : Fin a, i ≠ j ∧ φ i = φ j := by
  intro a b
  induction b generalizing a with
  | zero =>
    intro φ hlt
    exact Fin.elim0 (φ ⟨0, hlt⟩)
  | succ b ih =>
    intro φ hlt
    cases a with
    | zero => omega
    | succ a' =>
      let last : Fin (b + 1) := ⟨b, Nat.lt_succ_self b⟩
      cases h1 : findPreimage φ last (a' + 1) (Nat.le_refl _) with
      | none =>
        have hlt_b : ∀ i : Fin (a' + 1), (φ i).val < b := by
          intro i
          have hne := findPreimage_none φ last (a' + 1) (Nat.le_refl _) h1 i i.isLt
          have hval_ne : (φ i).val ≠ b := fun hv => hne (Fin.ext hv)
          have hle := (φ i).isLt
          omega
        let φ' : Fin (a' + 1) → Fin b := fun i => ⟨(φ i).val, hlt_b i⟩
        rcases ih φ' (by omega) with ⟨i, j, hne, heq⟩
        have hveq : (φ i).val = (φ j).val := congrArg (fun x : Fin b => x.val) heq
        exact ⟨i, j, hne, Fin.ext hveq⟩
      | some i₁ =>
        rcases findPreimage_some φ last (a' + 1) (Nat.le_refl _) i₁ h1 with ⟨hφ1, _⟩
        let skip : Fin a' → Fin (a' + 1) := fun k =>
          if k.val < i₁.val then ⟨k.val, by omega⟩ else ⟨k.val + 1, by omega⟩
        have hskip_ne : ∀ k : Fin a', skip k ≠ i₁ := by
          intro k hk
          have hv := congrArg Fin.val hk
          dsimp only [skip] at hv
          by_cases hlt_k : k.val < i₁.val
          · simp only [hlt_k, ↓reduceIte] at hv
            omega
          · simp only [hlt_k, ↓reduceIte] at hv
            omega
        have hskip_inj : ∀ k₁ k₂ : Fin a', skip k₁ = skip k₂ → k₁ = k₂ := by
          intro k₁ k₂ heq
          have hv := congrArg Fin.val heq
          dsimp only [skip] at hv
          by_cases h1k : k₁.val < i₁.val <;> by_cases h2k : k₂.val < i₁.val
          · simp only [h1k, h2k, ↓reduceIte] at hv
            exact Fin.ext hv
          · simp only [h1k, h2k, ↓reduceIte] at hv
            omega
          · simp only [h1k, h2k, ↓reduceIte] at hv
            omega
          · simp only [h1k, h2k, ↓reduceIte] at hv
            exact Fin.ext (by omega)
        let ψ : Fin a' → Fin (b + 1) := fun k => φ (skip k)
        cases h2 : findPreimage ψ last a' (Nat.le_refl _) with
        | some k₂ =>
          rcases findPreimage_some ψ last a' (Nat.le_refl _) k₂ h2 with ⟨hψ2, _⟩
          refine ⟨skip k₂, i₁, hskip_ne k₂, ?_⟩
          change ψ k₂ = φ i₁
          rw [hψ2, hφ1]
        | none =>
          have hlt_b : ∀ k : Fin a', (ψ k).val < b := by
            intro k
            have hne := findPreimage_none ψ last a' (Nat.le_refl _) h2 k k.isLt
            have hval_ne : (ψ k).val ≠ b := fun hv => hne (Fin.ext hv)
            have hle := (ψ k).isLt
            omega
          let ψ' : Fin a' → Fin b := fun k => ⟨(ψ k).val, hlt_b k⟩
          rcases ih ψ' (by omega) with ⟨k₁, k₂, hne, heq⟩
          have hveq : (ψ k₁).val = (ψ k₂).val := congrArg (fun x : Fin b => x.val) heq
          refine ⟨skip k₁, skip k₂, fun hs => hne (hskip_inj k₁ k₂ hs), ?_⟩
          exact Fin.ext hveq

/-- Encode a bitvector `Fin k → Bool` as a natural number `< 2^k`. -/
def bitsToNat : ∀ {k : Nat}, (Fin k → Bool) → Nat
  | 0, _ => 0
  | _ + 1, u => (if u 0 then 1 else 0) + 2 * bitsToNat (fun i => u i.succ)

/-- Decode a natural number into a bitvector `Fin k → Bool`. -/
def natToBits : ∀ (k : Nat), Nat → (Fin k → Bool)
  | 0, _, i => Fin.elim0 i
  | _ + 1, n, ⟨0, _⟩ => if n % 2 = 1 then true else false
  | k + 1, n, ⟨j + 1, hj⟩ => natToBits k (n / 2) ⟨j, Nat.lt_of_succ_lt_succ hj⟩

theorem bitsToNat_lt : ∀ {k : Nat} (u : Fin k → Bool), bitsToNat u < 2 ^ k
  | 0, _ => by simp [bitsToNat]
  | k + 1, u => by
    have ih := bitsToNat_lt (fun i : Fin k => u i.succ)
    unfold bitsToNat
    have hp : 2 ^ (k + 1) = 2 * 2 ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    cases u 0 <;> simp <;> omega

theorem natToBits_bitsToNat : ∀ {k : Nat} (u : Fin k → Bool),
    natToBits k (bitsToNat u) = u
  | 0, u => by funext i; exact Fin.elim0 i
  | k + 1, u => by
    funext ⟨idx, hidx⟩
    cases idx with
    | zero =>
      change (if ((if u 0 then 1 else 0) + 2 * bitsToNat (fun t => u t.succ)) % 2 = 1 then true else false) = u 0
      cases hu : u 0
      · have hmod : (0 + 2 * bitsToNat (fun t => u t.succ)) % 2 = 0 := by omega
        simp only [Bool.false_eq_true, ↓reduceIte, hmod]
        rfl
      · have hmod : (1 + 2 * bitsToNat (fun t => u t.succ)) % 2 = 1 := by omega
        simp only [↓reduceIte, hmod]
    | succ j =>
      change natToBits k (((if u 0 then 1 else 0) + 2 * bitsToNat (fun t => u t.succ)) / 2) ⟨j, Nat.lt_of_succ_lt_succ hidx⟩ =
        u ⟨j + 1, hidx⟩
      have hdiv : ((if u 0 then 1 else 0) + 2 * bitsToNat (fun t => u t.succ)) / 2 =
          bitsToNat (fun t => u t.succ) := by
        cases u 0
        · simp only [Bool.false_eq_true, ↓reduceIte]; omega
        · simp only [↓reduceIte]; omega
      rw [hdiv]
      exact congrFun (natToBits_bitsToNat (fun t => u t.succ)) ⟨j, Nat.lt_of_succ_lt_succ hidx⟩

theorem bitsToNat_natToBits : ∀ (k n : Nat), n < 2 ^ k →
    bitsToNat (natToBits k n) = n
  | 0, n, hn => by
    change 0 = n
    have h1 : 2 ^ 0 = 1 := rfl
    omega
  | k + 1, n, hn => by
    unfold bitsToNat
    have hlt : n / 2 < 2 ^ k := by
      have hp : 2 ^ (k + 1) = 2 * 2 ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
      omega
    have htail : (fun i : Fin k => natToBits (k + 1) n i.succ) = natToBits k (n / 2) := by
      funext ⟨j, hj⟩
      rfl
    rw [htail, bitsToNat_natToBits k (n / 2) hlt]
    change (if (if n % 2 = 1 then true else false) then 1 else 0) + 2 * (n / 2) = n
    by_cases hmod : n % 2 = 1
    · simp only [hmod, ↓reduceIte]
      omega
    · simp only [hmod, ↓reduceIte, Bool.false_eq_true]
      omega

theorem bitsToNat_injective {k : Nat} (u v : Fin k → Bool)
    (h : bitsToNat u = bitsToNat v) : u = v := by
  have := congrArg (natToBits k) h
  rwa [natToBits_bitsToNat, natToBits_bitsToNat] at this

theorem pow2_lt_pow2_of_lt {m c : Nat} (h : m < c) : 2 ^ m < 2 ^ c := by
  induction c with
  | zero => omega
  | succ c' ih =>
    have hpos : 0 < 2 ^ c' := by
      clear ih h
      induction c' with
      | zero => decide
      | succ d ihd =>
        rw [Nat.pow_succ]
        omega
    rw [Nat.pow_succ]
    by_cases heq : m = c'
    · subst heq; omega
    · have := ih (by omega)
      omega

/-- Exact `GF(2)` Rank-Nullity Kernel Existence Theorem:
    Any `GF(2)`-linear map `L : (Fin c → Bool) → (Fin m → Bool)` with `m < c` has a nonzero kernel vector! -/
theorem gf2_linear_map_has_nonzero_kernel {c m : Nat}
    (L : (Fin c → Bool) → (Fin m → Bool))
    (hlin : ∀ u v, L (vecXor u v) = vecXor (L u) (L v))
    (hlt : m < c) :
    ∃ w : Fin c → Bool, (∃ j : Fin c, w j = true) ∧ (∀ i : Fin m, L w i = false) := by
  let φ : Fin (2 ^ c) → Fin (2 ^ m) := fun idx =>
    ⟨bitsToNat (L (natToBits c idx.val)), bitsToNat_lt _⟩
  rcases pigeonhole_fin φ (pow2_lt_pow2_of_lt hlt) with ⟨idx₁, idx₂, hne, heq⟩
  let u := natToBits c idx₁.val
  let v := natToBits c idx₂.val
  have huv_ne : u ≠ v := by
    intro heqv
    apply hne
    apply Fin.ext
    have h1 := bitsToNat_natToBits c idx₁.val idx₁.isLt
    have h2 := bitsToNat_natToBits c idx₂.val idx₂.isLt
    rw [← h1, ← h2]
    exact congrArg bitsToNat heqv
  have hL_eq : L u = L v := by
    apply bitsToNat_injective
    exact congrArg Fin.val heq
  refine ⟨vecXor u v, vecXor_nonZero_of_ne u v huv_ne, ?_⟩
  intro i
  rw [hlin u v, hL_eq]
  exact gf2_add_self (L v i)

/-- Evaluation of a `GF(2)` linear combination of `c` basis functions on `m` support points. -/
def basisEval {α : Type} {c m : Nat} (basis : Fin c → α → Bool) (pts : Fin m → α)
    (w : Fin c → Bool) : Fin m → Bool :=
  fun i => vecDot w (fun j => basis j (pts i))

theorem basisEval_linear {α : Type} {c m : Nat} (basis : Fin c → α → Bool) (pts : Fin m → α)
    (u v : Fin c → Bool) :
    basisEval basis pts (vecXor u v) = vecXor (basisEval basis pts u) (basisEval basis pts v) := by
  funext i
  exact vecDot_xor_left u v (fun j => basis j (pts i))

/-- Courtois–Meier Support-Size Annihilator Existence Theorem:
    Whenever `m < c` (`|supp(f)| < C_{<=d}(n)`), there exists a NONZERO coefficient vector `w`
    whose linear combination of the `c` degree-`<=d` monomials vanishes on ALL `m` support points! -/
theorem courtois_meier_annihilator_exists_of_support_lt {α : Type} {c m : Nat}
    (basis : Fin c → α → Bool) (pts : Fin m → α) (hlt : m < c) :
    ∃ w : Fin c → Bool, (∃ j : Fin c, w j = true) ∧ (∀ i : Fin m, basisEval basis pts w i = false) :=
  gf2_linear_map_has_nonzero_kernel (basisEval basis pts) (basisEval_linear basis pts) hlt

theorem partition_min_le_half (m₁ m₀ N : Nat) (hsum : m₁ + m₀ = N) :
    m₁ ≤ N / 2 ∨ m₀ ≤ N / 2 := by
  omega

theorem courtois_meier_either_side_lt (m₁ m₀ n C : Nat)
    (hsum : m₁ + m₀ = 2 ^ n) (hbound : 2 ^ n < 2 * C) :
    m₁ < C ∨ m₀ < C := by
  omega

theorem courtois_meier_either_side_exists {α : Type} {c m₁ m₀ n : Nat}
    (basis : Fin c → α → Bool) (pts₁ : Fin m₁ → α) (pts₀ : Fin m₀ → α)
    (hsum : m₁ + m₀ = 2 ^ n) (hbound : 2 ^ n < 2 * c) :
    (∃ w : Fin c → Bool, (∃ j, w j = true) ∧ (∀ i, basisEval basis pts₁ w i = false)) ∨
    (∃ w : Fin c → Bool, (∃ j, w j = true) ∧ (∀ i, basisEval basis pts₀ w i = false)) := by
  rcases courtois_meier_either_side_lt m₁ m₀ n c hsum hbound with h1 | h0
  · exact Or.inl (courtois_meier_annihilator_exists_of_support_lt basis pts₁ h1)
  · exact Or.inr (courtois_meier_annihilator_exists_of_support_lt basis pts₀ h0)

-- ============================================================================
-- Section 5: Binomial Coefficients, Pascal Identity & Middle-Term Domination (26 theorems)
-- ============================================================================

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

def binomSum (n : Nat) : Nat → Nat
  | 0 => binom n 0
  | d + 1 => binomSum n d + binom n (d + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_zero_left (k : Nat) : binom 0 (k + 1) = 0 := rfl

theorem binom_succ_succ (n k : Nat) : binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl

theorem binom_eq_zero_of_lt : ∀ {n k : Nat}, n < k → binom n k = 0
  | 0, k + 1, _ => rfl
  | 0, 0, h => by omega
  | n + 1, 0, h => by omega
  | n + 1, k + 1, h => by
    rw [binom_succ_succ, binom_eq_zero_of_lt (by omega), binom_eq_zero_of_lt (by omega)]

theorem binom_self : ∀ n : Nat, binom n n = 1
  | 0 => rfl
  | n + 1 => by
    rw [binom_succ_succ, binom_self n, binom_eq_zero_of_lt (Nat.lt_succ_self n)]

theorem binom_one_right : ∀ n : Nat, binom n 1 = n
  | 0 => rfl
  | n + 1 => by
    rw [binom_succ_succ, binom_zero_right, binom_one_right n]
    omega

theorem binom_pos_of_le : ∀ {n k : Nat}, k ≤ n → 0 < binom n k
  | n, 0, _ => by rw [binom_zero_right]; omega
  | 0, k + 1, h => by omega
  | n + 1, k + 1, h => by
    rw [binom_succ_succ]
    have h1 := binom_pos_of_le (n := n) (k := k) (by omega)
    omega

theorem binom_symm : ∀ (n k : Nat), k ≤ n → binom n (n - k) = binom n k
  | 0, 0, _ => rfl
  | 0, k + 1, h => by omega
  | n + 1, 0, _ => by simp [binom_self, binom_zero_right]
  | n + 1, k + 1, h => by
    by_cases hkn : k = n
    · subst hkn
      simp [binom_self, binom_zero_right]
    · have hklt : k < n := by omega
      have hsub : n + 1 - (k + 1) = (n - (k + 1)) + 1 := by omega
      have hsub2 : n - k = (n - (k + 1)) + 1 := by omega
      rw [hsub, binom_succ_succ, binom_succ_succ]
      have ih1 := binom_symm n (k + 1) (by omega)
      have ih2 := binom_symm n k (by omega)
      rw [← hsub2]
      rw [ih1, ih2, Nat.add_comm]

theorem binom_absorb : ∀ (n k : Nat), (k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k
  | 0, 0 => by decide
  | 0, k + 1 => by simp [binom]
  | n + 1, 0 => by simp [binom_one_right, binom_zero_right]
  | n + 1, k + 1 => by
    rw [binom_succ_succ (n + 1) (k + 1), Nat.mul_add]
    have h1 := binom_absorb n k
    have h2 := binom_absorb n (k + 1)
    have hexpand : (k + 1 + 1) * binom (n + 1) (k + 1) =
        (k + 1) * binom (n + 1) (k + 1) + binom (n + 1) (k + 1) := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hexpand, h1, h2, binom_succ_succ n k]
    have hmul : (n + 1) * (binom n k + binom n (k + 1)) =
        (n + 1) * binom n k + (n + 1) * binom n (k + 1) := Nat.mul_add _ _ _
    have hmul2 : (n + 1 + 1) * (binom n k + binom n (k + 1)) =
        (n + 1) * (binom n k + binom n (k + 1)) + (binom n k + binom n (k + 1)) := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hmul2, hmul]
    omega

theorem binom_step_ratio (n k : Nat) (hk : k < n) :
    (k + 1) * binom n (k + 1) = (n - k) * binom n k := by
  cases n with
  | zero => omega
  | succ n' =>
    have h1 := binom_absorb n' k
    have h2 := binom_absorb n' (n' - k)
    have hsym1 : binom (n' + 1) (n' + 1 - k) = binom (n' + 1) k := binom_symm (n' + 1) k (by omega)
    have hsym2 : binom n' (n' - k) = binom n' k := binom_symm n' k (by omega)
    have hsub : n' + 1 - k = (n' - k) + 1 := by omega
    rw [hsub] at hsym1
    rw [hsym1, hsym2] at h2
    -- h1 : (k + 1) * binom (n'+1) (k+1) = (n'+1) * binom n' k
    -- h2 : (n' - k + 1) * binom (n'+1) k = (n'+1) * binom n' k
    have hnk : n' + 1 - k = (n' - k) + 1 := by omega
    rw [hnk, h1, ← h2]

theorem central_binom_step (k : Nat) :
    (k + 1) * binom (2 * (k + 1)) (k + 1) = 2 * (2 * k + 1) * binom (2 * k) k := by
  have h1 : 2 * (k + 1) = (2 * k + 1) + 1 := by omega
  rw [h1, binom_absorb (2 * k + 1) k]
  have hsym_odd : binom (2 * k + 1) (k + 1) = binom (2 * k + 1) k := by
    have := binom_symm (2 * k + 1) (k + 1) (by omega)
    have hsub : 2 * k + 1 - (k + 1) = k := by omega
    rw [hsub] at this
    exact this.symm
  have habs_odd : (k + 1) * binom (2 * k + 1) (k + 1) = (2 * k + 1) * binom (2 * k) k :=
    binom_absorb (2 * k) k
  have htwo : 2 * k + 1 + 1 = 2 * (k + 1) := by omega
  rw [htwo, ← hsym_odd, Nat.mul_assoc, habs_odd, ← Nat.mul_assoc]

theorem binom_mono_up_to_half (m k : Nat) (hk : k < m) :
    binom (2 * m) k ≤ binom (2 * m) (k + 1) := by
  have hratio := binom_step_ratio (2 * m) k (by omega)
  have hle : k + 1 ≤ 2 * m - k := by omega
  have hmul : (k + 1) * binom (2 * m) k ≤ (2 * m - k) * binom (2 * m) k :=
    Nat.mul_le_mul_right _ hle
  rw [← hratio] at hmul
  exact Nat.le_of_mul_le_mul_left hmul (by omega)

theorem binom_le_central_of_le (m k : Nat) (hk : k ≤ m) :
    binom (2 * m) k ≤ binom (2 * m) m := by
  induction k with
  | zero =>
    cases m with
    | zero => exact Nat.le_refl _
    | succ m' =>
      have hpos : 1 ≤ binom (2 * (m' + 1)) (m' + 1) := binom_pos_of_le (by omega)
      simpa [binom_zero_right] using hpos
  | succ k ih =>
    -- Prove by reverse induction on `m - k` instead; cleaner via `d = m - k`!
    have haux : ∀ d : Nat, d ≤ m → binom (2 * m) (m - d) ≤ binom (2 * m) m := by
      intro d
      induction d with
      | zero => intro _; simp
      | succ d' ihd =>
        intro hd
        have hstep := binom_mono_up_to_half m (m - (d' + 1)) (by omega)
        have hsub : m - (d' + 1) + 1 = m - d' := by omega
        rw [hsub] at hstep
        exact Nat.le_trans hstep (ihd (by omega))
    have hkeq : k + 1 = m - (m - (k + 1)) := by omega
    rw [hkeq]
    exact haux (m - (k + 1)) (by omega)

/-- Exact middle-term domination: for EVERY `k`, `C(2m, k) ≤ C(2m, m)`. -/
theorem binom_le_central (m k : Nat) : binom (2 * m) k ≤ binom (2 * m) m := by
  by_cases h1 : k ≤ m
  · exact binom_le_central_of_le m k h1
  · by_cases h2 : k ≤ 2 * m
    · rw [← binom_symm (2 * m) k h2]
      exact binom_le_central_of_le m (2 * m - k) (by omega)
    · rw [binom_eq_zero_of_lt (by omega)]
      exact Nat.zero_le _

theorem binomSum_zero (n : Nat) : binomSum n 0 = 1 :=
  binom_zero_right n

theorem binomSum_succ (n d : Nat) : binomSum n (d + 1) = binomSum n d + binom n (d + 1) := rfl

theorem binomSum_mono (n d : Nat) : binomSum n d ≤ binomSum n (d + 1) := by
  rw [binomSum_succ]
  exact Nat.le_add_right _ _

theorem binomSum_mono_le (n d₁ d₂ : Nat) (h : d₁ ≤ d₂) : binomSum n d₁ ≤ binomSum n d₂ := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih => exact Nat.le_trans ih (binomSum_mono n _)

theorem binom_le_binomSum (n d : Nat) : binom n d ≤ binomSum n d := by
  cases d with
  | zero => exact Nat.le_refl _
  | succ d' =>
    rw [binomSum_succ]
    exact Nat.le_add_left _ _

theorem binomSum_eq_of_ge (n d : Nat) (h : n ≤ d) : binomSum n d = binomSum n n := by
  induction d with
  | zero =>
    have hn : n = 0 := by omega
    subst hn; rfl
  | succ d' ih =>
    by_cases heq : n = d' + 1
    · subst heq; rfl
    · rw [binomSum_succ, ih (by omega), binom_eq_zero_of_lt (by omega), Nat.add_zero]

theorem binomSum_pascal_step (n : Nat) :
    ∀ d : Nat, binomSum (n + 1) (d + 1) = binomSum n d + binomSum n (d + 1)
  | 0 => by
    change binom (n + 1) 0 + binom (n + 1) 1 = binom n 0 + (binom n 0 + binom n 1)
    rw [binom_zero_right, binom_zero_right, binom_one_right, binom_one_right]
    omega
  | d + 1 => by
    have h1 := binomSum_succ (n + 1) (d + 1)
    have h2 := binomSum_pascal_step n d
    have h3 := binom_succ_succ n (d + 1)
    have h4 := binomSum_succ n d
    have h5 := binomSum_succ n (d + 1)
    omega

/-- Exact full binomial sum identity: `∑_{j=0}^n C(n, j) = 2^n`. -/
theorem binomSum_full : ∀ n : Nat, binomSum n n = 2 ^ n
  | 0 => rfl
  | n + 1 => by
    rw [binomSum_pascal_step n n, binomSum_eq_of_ge n (n + 1) (by omega), binomSum_full n]
    rw [Nat.pow_succ, Nat.mul_two]

theorem binomSum_le_mul_max (n : Nat) (M : Nat) (hmax : ∀ j, j ≤ n → binom n j ≤ M) :
    ∀ d : Nat, d ≤ n → binomSum n d ≤ (d + 1) * M
  | 0, _ => by
    rw [binomSum_zero, Nat.one_mul]
    have h0 := hmax 0 (Nat.zero_le n)
    rwa [binom_zero_right] at h0
  | d + 1, hd => by
    rw [binomSum_succ]
    have ih := binomSum_le_mul_max n M hmax d (by omega)
    have hcur := hmax (d + 1) hd
    have hexp : (d + 1 + 1) * M = (d + 1) * M + M := by rw [Nat.add_mul, Nat.one_mul]
    rw [hexp]
    exact Nat.add_le_add ih hcur

/-- Exact partial-sum tail symmetry: `∑_{j=0}^d C(n, j) + ∑_{j=0}^{n-d-1} C(n, j) = 2^n` for `d < n`. -/
theorem binomSum_tail_symm (n : Nat) :
    ∀ d : Nat, d < n → binomSum n d + binomSum n (n - 1 - d) = 2 ^ n := by
  intro d
  induction d with
  | zero =>
    intro h0
    have hsub : n - 1 - 0 = n - 1 := by omega
    rw [hsub, binomSum_zero]
    have hfull := binomSum_full n
    cases n with
    | zero => omega
    | succ n' =>
      rw [binomSum_succ, binom_self] at hfull
      simp only [Nat.add_sub_cancel]
      omega
  | succ d ih =>
    intro hd
    have hprev := ih (by omega)
    have hsub : n - 1 - d = (n - 1 - (d + 1)) + 1 := by omega
    rw [hsub, binomSum_succ] at hprev
    rw [binomSum_succ]
    have hsym : binom n (n - 1 - (d + 1) + 1) = binom n (d + 1) := by
      have heq : n - 1 - (d + 1) + 1 = n - (d + 1) := by omega
      rw [heq]
      exact binom_symm n (d + 1) (by omega)
    rw [hsym] at hprev
    omega

/-- Exact Courtois–Meier even-dimension counting theorem: `2^(2k) < 2 * binomSum (2k) k`. -/
theorem courtois_meier_count_even (k : Nat) :
    2 ^ (2 * k) < 2 * binomSum (2 * k) k := by
  cases k with
  | zero => decide
  | succ k' =>
    have htail := binomSum_tail_symm (2 * (k' + 1)) k' (by omega)
    have hsub : 2 * (k' + 1) - 1 - k' = k' + 1 := by omega
    rw [hsub] at htail
    rw [binomSum_succ (2 * (k' + 1)) k'] at htail
    have hpos : 0 < binom (2 * (k' + 1)) (k' + 1) := binom_pos_of_le (by omega)
    -- htail : binomSum (2k) (k-1) + (binomSum (2k) (k-1) + binom (2k) k) = 2^(2k)
    -- And binomSum (2k) k = binomSum (2k) (k-1) + binom (2k) k
    have h2 : 2 * binomSum (2 * (k' + 1)) (k' + 1) =
        2 ^ (2 * (k' + 1)) + binom (2 * (k' + 1)) (k' + 1) := by
      rw [binomSum_succ (2 * (k' + 1)) k']
      omega
    omega

/-- Exact Courtois–Meier odd-dimension counting theorem: `2^(2k+1) < 2 * binomSum (2k+1) (k+1)`. -/
theorem courtois_meier_count_odd (k : Nat) :
    2 ^ (2 * k + 1) < 2 * binomSum (2 * k + 1) (k + 1) := by
  have htail := binomSum_tail_symm (2 * k + 1) k (by omega)
  have hsub : 2 * k + 1 - 1 - k = k := by omega
  rw [hsub] at htail
  have hpos : 0 < binom (2 * k + 1) (k + 1) := binom_pos_of_le (by omega)
  rw [binomSum_succ]
  omega

/-- Combined Courtois–Meier upper bound: `AI(f) ≤ ceil(n/2)` always holds by counting! -/
theorem courtois_meier_count_general (n : Nat) :
    2 ^ n < 2 * binomSum n ((n + 1) / 2) := by
  have hpar : n = 2 * (n / 2) ∨ n = 2 * (n / 2) + 1 := by omega
  rcases hpar with hev | hodd
  · have hdiv : (n + 1) / 2 = n / 2 := by omega
    rw [hdiv]
    have hmain := courtois_meier_count_even (n / 2)
    rwa [← hev] at hmain
  · have hdiv : (n + 1) / 2 = n / 2 + 1 := by omega
    rw [hdiv]
    have hmain := courtois_meier_count_odd (n / 2)
    rwa [← hodd] at hmain

-- ============================================================================
-- Section 6: Central-Binomial Linear & Wallis Quadratic Lower Bounds (20 theorems)
-- ============================================================================

theorem four_pow_eq_two_pow_two_mul (k : Nat) : 4 ^ k = 2 ^ (2 * k) := by
  have h : 4 = 2 ^ 2 := rfl
  rw [h, ← Nat.pow_mul]

/-- Exact linear central-binomial lower bound: `4^k ≤ (2k + 1) * C(2k, k)`. -/
theorem central_binom_linear_lower_bound (k : Nat) :
    4 ^ k ≤ (2 * k + 1) * binom (2 * k) k := by
  rw [four_pow_eq_two_pow_two_mul, ← binomSum_full (2 * k)]
  exact binomSum_le_mul_max (2 * k) (binom (2 * k) k) (fun j _ => binom_le_central k j) (2 * k) (Nat.le_refl _)

theorem central_binom_two_pow_lower_bound (k : Nat) :
    2 ^ (2 * k) ≤ (2 * k + 1) * binom (2 * k) k := by
  rw [← four_pow_eq_two_pow_two_mul]
  exact central_binom_linear_lower_bound k

theorem central_binom_linear_sq_bound (k : Nat) :
    4 ^ (2 * k) ≤ (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2 := by
  have h := central_binom_linear_lower_bound k
  have hsq : 4 ^ k * 4 ^ k ≤ ((2 * k + 1) * binom (2 * k) k) * ((2 * k + 1) * binom (2 * k) k) :=
    Nat.mul_le_mul h h
  have hl : 4 ^ (2 * k) = 4 ^ k * 4 ^ k := by rw [Nat.two_mul, Nat.pow_add]
  have hr : ((2 * k + 1) * binom (2 * k) k) * ((2 * k + 1) * binom (2 * k) k) =
      (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2 := by
    simp only [Nat.pow_two]
    ac_rfl
  rw [hl, ← hr]
  exact hsq

theorem central_binom_linear_cube_bound (k : Nat) :
    4 ^ (3 * k) ≤ (2 * k + 1) ^ 3 * (binom (2 * k) k) ^ 3 := by
  have h1 := central_binom_linear_lower_bound k
  have h2 := central_binom_linear_sq_bound k
  have h3 := Nat.mul_le_mul h2 h1
  have hl : 4 ^ (3 * k) = 4 ^ (2 * k) * 4 ^ k := by
    have : 3 * k = 2 * k + k := by omega
    rw [this, Nat.pow_add]
  have hr : (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2 * ((2 * k + 1) * binom (2 * k) k) =
      (2 * k + 1) ^ 3 * (binom (2 * k) k) ^ 3 := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
    ac_rfl
  rw [hl, ← hr]
  exact h3

/-- Exact Wallis algebraic identity differing by `+ 1`:
    `(4k + 5) * (2k + 1)^2 = 4 * (4k + 1) * (k + 1)^2 + 1`. -/
theorem wallis_step_identity (k : Nat) :
    (4 * k + 5) * (2 * k + 1) ^ 2 = 4 * (4 * k + 1) * (k + 1) ^ 2 + 1 := by
  simp only [Nat.pow_two, Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
  have h1 : 4 * k * (2 * k) = 8 * (k * k) := by
    calc 4 * k * (2 * k) = (4 * 2) * (k * k) := by ac_rfl
      _ = 8 * (k * k) := rfl
  have h2 : 8 * (k * k) * (2 * k) = 16 * (k * k * k) := by
    calc 8 * (k * k) * (2 * k) = (8 * 2) * (k * k * k) := by ac_rfl
      _ = 16 * (k * k * k) := rfl
  have h3 : 4 * (4 * k) * k = 16 * (k * k) := by
    calc 4 * (4 * k) * k = (4 * 4) * (k * k) := by ac_rfl
      _ = 16 * (k * k) := rfl
  have h4 : 16 * (k * k) * k = 16 * (k * k * k) := by ac_rfl
  have h5 : 4 * k * (2 * k * (2 * k)) = 16 * (k * k * k) := by
    calc 4 * k * (2 * k * (2 * k)) = (4 * 2 * 2) * (k * k * k) := by ac_rfl
      _ = 16 * (k * k * k) := rfl
  have h6 : 4 * k * (2 * k) = 8 * (k * k) := h1
  have h7 : 5 * (2 * k * (2 * k)) = 20 * (k * k) := by
    calc 5 * (2 * k * (2 * k)) = (5 * 2 * 2) * (k * k) := by ac_rfl
      _ = 20 * (k * k) := rfl
  have h8 : 4 * (4 * k) * (k * k) = 16 * (k * k * k) := by
    calc 4 * (4 * k) * (k * k) = (4 * 4) * (k * k * k) := by ac_rfl
      _ = 16 * (k * k * k) := rfl
  have h9 : 4 * (k * k) = 4 * (k * k) := rfl
  have h10 : 5 * (2 * k) = 10 * k := by rw [← Nat.mul_assoc]
  have h11 : 4 * (4 * k) = 16 * k := by rw [← Nat.mul_assoc]
  have h12 : 16 * k * k = 16 * (k * k) := by rw [Nat.mul_assoc]
  have h13 : 16 * k * (k * k) = 16 * (k * k * k) := by rw [Nat.mul_assoc, Nat.mul_assoc]
  have h14 : 4 * k * (2 * k * 1) = 8 * (k * k) := by simpa using h1
  rw [h5, h6, h7, h10, h11, h13, h12]
  omega

theorem wallis_step_inequality (k : Nat) :
    4 * (4 * k + 1) * (k + 1) ^ 2 ≤ (4 * k + 5) * (2 * k + 1) ^ 2 := by
  rw [wallis_step_identity k]
  omega

theorem central_binom_step_sq (k : Nat) :
    (k + 1) ^ 2 * (binom (2 * (k + 1)) (k + 1)) ^ 2 =
      4 * (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2 := by
  have h := central_binom_step k
  have hsq : ((k + 1) * binom (2 * (k + 1)) (k + 1)) ^ 2 =
      (2 * (2 * k + 1) * binom (2 * k) k) ^ 2 := congrArg (· ^ 2) h
  simp only [Nat.pow_two] at hsq ⊢
  have hl : (k + 1) * binom (2 * (k + 1)) (k + 1) * ((k + 1) * binom (2 * (k + 1)) (k + 1)) =
      (k + 1) * (k + 1) * (binom (2 * (k + 1)) (k + 1) * binom (2 * (k + 1)) (k + 1)) := by ac_rfl
  have hr : 2 * (2 * k + 1) * binom (2 * k) k * (2 * (2 * k + 1) * binom (2 * k) k) =
      4 * ((2 * k + 1) * (2 * k + 1)) * (binom (2 * k) k * binom (2 * k) k) := by
    have : 2 * 2 = 4 := rfl
    calc 2 * (2 * k + 1) * binom (2 * k) k * (2 * (2 * k + 1) * binom (2 * k) k)
        = (2 * 2) * ((2 * k + 1) * (2 * k + 1)) * (binom (2 * k) k * binom (2 * k) k) := by ac_rfl
      _ = 4 * ((2 * k + 1) * (2 * k + 1)) * (binom (2 * k) k * binom (2 * k) k) := by rw [this]
  rw [← hl, ← hr]
  exact hsq

/-- Exact Wallis Quadratic Lower Bound on Central Binomial Coefficients:
    `∀ k, 4^(2k) ≤ (4k + 1) * C(2k, k)^2` (tight to within `pi/4`!). -/
theorem wallis_central_binom_sq_bound :
    ∀ k : Nat, 4 ^ (2 * k) ≤ (4 * k + 1) * (binom (2 * k) k) ^ 2
  | 0 => by decide
  | k + 1 => by
    have ih := wallis_central_binom_sq_bound k
    have hstep := central_binom_step_sq k
    have hwallis := wallis_step_inequality k
    have hpos : 0 < (k + 1) ^ 2 := by simp [Nat.pow_two]
    have h1 : 16 * 4 ^ (2 * k) = 4 ^ (2 * (k + 1)) := by
      have : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [this, Nat.pow_add, Nat.mul_comm]
    have hchain : (k + 1) ^ 2 * (16 * 4 ^ (2 * k)) ≤
        (k + 1) ^ 2 * ((4 * (k + 1) + 1) * (binom (2 * (k + 1)) (k + 1)) ^ 2) := by
      have hmul1 : (k + 1) ^ 2 * (16 * 4 ^ (2 * k)) ≤
          (k + 1) ^ 2 * (16 * ((4 * k + 1) * (binom (2 * k) k) ^ 2)) :=
        Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ ih)
      have hrearr1 : (k + 1) ^ 2 * (16 * ((4 * k + 1) * (binom (2 * k) k) ^ 2)) =
          4 * (4 * (4 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := by
        have : 16 = 4 * 4 := rfl
        rw [this]
        ac_rfl
      have hmul2 : 4 * (4 * (4 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 ≤
          4 * ((4 * k + 5) * (2 * k + 1) ^ 2) * (binom (2 * k) k) ^ 2 :=
        Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hwallis)
      have hrearr2 : 4 * ((4 * k + 5) * (2 * k + 1) ^ 2) * (binom (2 * k) k) ^ 2 =
          (4 * (k + 1) + 1) * (4 * (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2) := by
        have : 4 * (k + 1) + 1 = 4 * k + 5 := by omega
        rw [this]
        ac_rfl
      have hrearr3 : (4 * (k + 1) + 1) * ((k + 1) ^ 2 * (binom (2 * (k + 1)) (k + 1)) ^ 2) =
          (k + 1) ^ 2 * ((4 * (k + 1) + 1) * (binom (2 * (k + 1)) (k + 1)) ^ 2) := by ac_rfl
      calc (k + 1) ^ 2 * (16 * 4 ^ (2 * k))
          ≤ (k + 1) ^ 2 * (16 * ((4 * k + 1) * (binom (2 * k) k) ^ 2)) := hmul1
        _ = 4 * (4 * (4 * k + 1) * (k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := hrearr1
        _ ≤ 4 * ((4 * k + 5) * (2 * k + 1) ^ 2) * (binom (2 * k) k) ^ 2 := hmul2
        _ = (4 * (k + 1) + 1) * (4 * (2 * k + 1) ^ 2 * (binom (2 * k) k) ^ 2) := hrearr2
        _ = (4 * (k + 1) + 1) * ((k + 1) ^ 2 * (binom (2 * (k + 1)) (k + 1)) ^ 2) := by rw [← hstep]
        _ = (k + 1) ^ 2 * ((4 * (k + 1) + 1) * (binom (2 * (k + 1)) (k + 1)) ^ 2) := hrearr3
    rw [h1] at hchain
    exact Nat.le_of_mul_le_mul_left hchain hpos

theorem wallis_two_pow_4k_bound (k : Nat) :
    2 ^ (4 * k) ≤ (4 * k + 1) * (binom (2 * k) k) ^ 2 := by
  have h : 2 ^ (4 * k) = 4 ^ (2 * k) := by
    have : 4 * k = 2 * (2 * k) := by omega
    rw [this, ← four_pow_eq_two_pow_two_mul]
  rw [h]
  exact wallis_central_binom_sq_bound k

theorem nat_lt_of_mul_lt_mul_left {a b c : Nat} (h : a * b < a * c) : b < c := by
  by_cases hlt : b < c
  · exact hlt
  · have hle : c ≤ b := Nat.le_of_not_lt hlt
    have hmul : a * c ≤ a * b := Nat.mul_le_mul_left a hle
    omega

theorem nat_pow_two_pos : ∀ n : Nat, 0 < 2 ^ n
  | 0 => by decide
  | n + 1 => by
    have ih := nat_pow_two_pos n
    rw [Nat.pow_succ]
    omega

theorem wallis_pow2_strict_sq (k s : Nat) (hsmall : 4 * k + 1 < 2 ^ s) (hs : s ≤ 4 * k) :
    2 ^ (4 * k - s) < (binom (2 * k) k) ^ 2 := by
  have hw := wallis_two_pow_4k_bound k
  have h1 : (4 * k + 1) * 2 ^ (4 * k - s) < 2 ^ s * 2 ^ (4 * k - s) :=
    Nat.mul_lt_mul_of_pos_right hsmall (nat_pow_two_pos (4 * k - s))
  have h2 : 2 ^ s * 2 ^ (4 * k - s) = 2 ^ (4 * k) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  rw [h2] at h1
  have h3 : (4 * k + 1) * 2 ^ (4 * k - s) < (4 * k + 1) * (binom (2 * k) k) ^ 2 :=
    Nat.lt_of_lt_of_le h1 hw
  exact nat_lt_of_mul_lt_mul_left h3

theorem wallis_pow2_strict_root (k r : Nat) (hsq : 2 ^ (2 * r) < (binom (2 * k) k) ^ 2) :
    2 ^ r < binom (2 * k) k := by
  by_cases h : 2 ^ r < binom (2 * k) k
  · exact h
  · have hle : binom (2 * k) k ≤ 2 ^ r := Nat.le_of_not_lt h
    have hmul : (binom (2 * k) k) ^ 2 ≤ (2 ^ r) ^ 2 := by
      simp only [Nat.pow_two]
      exact Nat.mul_le_mul hle hle
    have hp : (2 ^ r) ^ 2 = 2 ^ (2 * r) := by
      rw [← Nat.pow_mul, Nat.mul_comm]
    rw [hp] at hmul
    omega

theorem central_binom_ge_two_mul_prev (k : Nat) :
    2 * binom (2 * k) k ≤ binom (2 * (k + 1)) (k + 1) := by
  have h := central_binom_step k
  have hle : (k + 1) * (2 * binom (2 * k) k) ≤ 2 * (2 * k + 1) * binom (2 * k) k := by
    have h1 : (k + 1) * (2 * binom (2 * k) k) = (2 * k + 2) * binom (2 * k) k := by
      rw [← Nat.mul_assoc]; congr 1; omega
    have h2 : 2 * (2 * k + 1) * binom (2 * k) k = (4 * k + 2) * binom (2 * k) k := by
      congr 1; omega
    rw [h1, h2]
    exact Nat.mul_le_mul_right _ (by omega)
  rw [← h] at hle
  exact Nat.le_of_mul_le_mul_left hle (by omega)

theorem central_binom_strict_mono (k : Nat) :
    binom (2 * k) k < binom (2 * (k + 1)) (k + 1) := by
  have hpos : 0 < binom (2 * k) k := binom_pos_of_le (by omega)
  have h2 := central_binom_ge_two_mul_prev k
  omega

theorem central_binom_ge_two_pow (k : Nat) :
    2 ^ k ≤ binom (2 * k) k := by
  induction k with
  | zero => decide
  | succ k ih =>
    have h := central_binom_ge_two_mul_prev k
    have hpow : 2 ^ (k + 1) = 2 * 2 ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    rw [hpow]
    exact Nat.le_trans (Nat.mul_le_mul_left 2 ih) h

theorem central_binom_sq_ge_four_pow (k : Nat) :
    4 ^ k ≤ (binom (2 * k) k) ^ 2 := by
  have h := central_binom_ge_two_pow k
  rw [four_pow_eq_two_pow_two_mul]
  have hsq : 2 ^ k * 2 ^ k ≤ binom (2 * k) k * binom (2 * k) k := Nat.mul_le_mul h h
  have hp : 2 ^ (2 * k) = 2 ^ k * 2 ^ k := by rw [Nat.two_mul, Nat.pow_add]
  simpa [Nat.pow_two, hp] using hsq

theorem central_binom_cube_ge_eight_pow (k : Nat) :
    8 ^ k ≤ (binom (2 * k) k) ^ 3 := by
  have h1 := central_binom_ge_two_pow k
  have h2 := central_binom_sq_ge_four_pow k
  have h3 := Nat.mul_le_mul h2 h1
  have hp : 8 ^ k = 4 ^ k * 2 ^ k := by rw [← Nat.mul_pow]
  rw [hp]
  simpa [Nat.pow_succ] using h3

theorem binomSum_central_ge_central (k : Nat) :
    binom (2 * k) k ≤ binomSum (2 * k) k :=
  binom_le_binomSum (2 * k) k

theorem binomSum_central_sq_ge_central_sq (k : Nat) :
    (binom (2 * k) k) ^ 2 ≤ (binomSum (2 * k) k) ^ 2 := by
  have h := binomSum_central_ge_central k
  simp only [Nat.pow_two]
  exact Nat.mul_le_mul h h

theorem binomSum_central_cube_ge_central_cube (k : Nat) :
    (binom (2 * k) k) ^ 3 ≤ (binomSum (2 * k) k) ^ 3 := by
  have h1 := binomSum_central_ge_central k
  have h2 := binomSum_central_sq_ge_central_sq k
  simpa [Nat.pow_succ] using Nat.mul_le_mul h2 h1

-- ============================================================================
-- Section 7: Asymptotic Separation vs Pollard rho (18 theorems)
-- ============================================================================

def pollardRhoWork (n : Nat) : Nat := 2 ^ (n / 2)
def cmMonomials (n : Nat) : Nat := binom n (n / 2)
def cmFullMonomials (n : Nat) : Nat := binomSum n (n / 2)
def cmSparseWork (n : Nat) : Nat := (cmMonomials n) ^ 2
def cmDenseWork (n : Nat) : Nat := (cmMonomials n) ^ 3
def cmFullSparseWork (n : Nat) : Nat := (cmFullMonomials n) ^ 2
def cmFullDenseWork (n : Nat) : Nat := (cmFullMonomials n) ^ 3

theorem pollardRhoWork_even (k : Nat) : pollardRhoWork (2 * k) = 2 ^ k := by
  unfold pollardRhoWork
  have : 2 * k / 2 = k := by omega
  rw [this]

theorem cmMonomials_even (k : Nat) : cmMonomials (2 * k) = binom (2 * k) k := by
  unfold cmMonomials
  have : 2 * k / 2 = k := by omega
  rw [this]

theorem cmFullMonomials_even (k : Nat) : cmFullMonomials (2 * k) = binomSum (2 * k) k := by
  unfold cmFullMonomials
  have : 2 * k / 2 = k := by omega
  rw [this]

theorem cmMonomials_le_cmFullMonomials (n : Nat) : cmMonomials n ≤ cmFullMonomials n :=
  binom_le_binomSum n (n / 2)

theorem cmSparseWork_le_cmFullSparseWork (n : Nat) : cmSparseWork n ≤ cmFullSparseWork n := by
  have h := cmMonomials_le_cmFullMonomials n
  unfold cmSparseWork cmFullSparseWork
  simp only [Nat.pow_two]
  exact Nat.mul_le_mul h h

theorem cmDenseWork_le_cmFullDenseWork (n : Nat) : cmDenseWork n ≤ cmFullDenseWork n := by
  have h1 := cmMonomials_le_cmFullMonomials n
  have h2 := cmSparseWork_le_cmFullSparseWork n
  unfold cmSparseWork cmFullSparseWork at h2
  unfold cmDenseWork cmFullDenseWork
  rw [Nat.pow_succ, Nat.pow_succ]
  exact Nat.mul_le_mul h2 h1

theorem cmMonomials_le_cmSparseWork (n : Nat) : cmMonomials n ≤ cmSparseWork n := by
  unfold cmSparseWork
  have hpos : 1 ≤ cmMonomials n := binom_pos_of_le (by omega)
  simp only [Nat.pow_two]
  exact Nat.le_mul_of_pos_right _ hpos

theorem cmSparseWork_le_cmDenseWork (n : Nat) : cmSparseWork n ≤ cmDenseWork n := by
  unfold cmSparseWork cmDenseWork
  have hpos : 1 ≤ cmMonomials n := binom_pos_of_le (by omega)
  rw [Nat.pow_succ]
  exact Nat.le_mul_of_pos_right _ hpos

theorem pollardRhoWork_le_cmMonomials (k : Nat) :
    pollardRhoWork (2 * k) ≤ cmMonomials (2 * k) := by
  rw [pollardRhoWork_even, cmMonomials_even]
  exact central_binom_ge_two_pow k

theorem pollardRhoWork_lt_cmMonomials (k : Nat) (hk : 2 ≤ k) :
    pollardRhoWork (2 * k) < cmMonomials (2 * k) := by
  rw [pollardRhoWork_even, cmMonomials_even]
  induction k with
  | zero => omega
  | succ k' ih =>
    by_cases h2 : k' = 1
    · subst h2; decide
    · have ih' := ih (by omega)
      have hstep := central_binom_ge_two_mul_prev k'
      have hp : 2 ^ (k' + 1) = 2 * 2 ^ k' := by rw [Nat.pow_succ, Nat.mul_comm]
      rw [hp]
      omega

theorem pollardRhoWork_lt_cmSparseWork (k : Nat) (hk : 2 ≤ k) :
    pollardRhoWork (2 * k) < cmSparseWork (2 * k) :=
  Nat.lt_of_lt_of_le (pollardRhoWork_lt_cmMonomials k hk) (cmMonomials_le_cmSparseWork (2 * k))

theorem pollardRhoWork_lt_cmDenseWork (k : Nat) (hk : 2 ≤ k) :
    pollardRhoWork (2 * k) < cmDenseWork (2 * k) :=
  Nat.lt_of_lt_of_le (pollardRhoWork_lt_cmSparseWork k hk) (cmSparseWork_le_cmDenseWork (2 * k))

theorem pollardRhoWork_sq_le_cmSparseWork (k : Nat) :
    (pollardRhoWork (2 * k)) ^ 2 ≤ cmSparseWork (2 * k) := by
  rw [pollardRhoWork_even]
  unfold cmSparseWork
  rw [cmMonomials_even]
  have h := central_binom_ge_two_pow k
  simp only [Nat.pow_two]
  exact Nat.mul_le_mul h h

theorem wallis_exponential_gap_vs_rho (k : Nat) :
    2 ^ (3 * k) * pollardRhoWork (2 * k) ≤ (4 * k + 1) * cmSparseWork (2 * k) := by
  rw [pollardRhoWork_even]
  unfold cmSparseWork
  rw [cmMonomials_even, ← Nat.pow_add]
  have h4 : 3 * k + k = 4 * k := by omega
  rw [h4]
  exact wallis_two_pow_4k_bound k

theorem linear_exponential_gap_vs_rho (k : Nat) :
    2 ^ (3 * k) * pollardRhoWork (2 * k) ≤ (2 * k + 1) ^ 2 * cmSparseWork (2 * k) := by
  rw [pollardRhoWork_even]
  unfold cmSparseWork
  rw [cmMonomials_even, ← Nat.pow_add]
  have h4 : 3 * k + k = 4 * k := by omega
  rw [h4]
  have hp : 2 ^ (4 * k) = 4 ^ (2 * k) := by
    have : 4 * k = 2 * (2 * k) := by omega
    rw [this, ← four_pow_eq_two_pow_two_mul]
  rw [hp]
  exact central_binom_linear_sq_bound k

theorem dense_exponential_gap_vs_rho (k : Nat) :
    2 ^ (5 * k) * pollardRhoWork (2 * k) ≤ (2 * k + 1) ^ 3 * cmDenseWork (2 * k) := by
  rw [pollardRhoWork_even]
  unfold cmDenseWork
  rw [cmMonomials_even, ← Nat.pow_add]
  have h6 : 5 * k + k = 6 * k := by omega
  rw [h6]
  have hp : 2 ^ (6 * k) = 4 ^ (3 * k) := by
    have : 6 * k = 2 * (3 * k) := by omega
    rw [this, ← four_pow_eq_two_pow_two_mul]
  rw [hp]
  exact central_binom_linear_cube_bound k

theorem wallis_gap_implies_sparse_bit_advantage (k s : Nat)
    (hsmall : 4 * k + 1 < 2 ^ s) (hs : s ≤ 3 * k) :
    2 ^ (3 * k - s) * pollardRhoWork (2 * k) < cmSparseWork (2 * k) := by
  have hsq := wallis_pow2_strict_sq k s hsmall (by omega)
  unfold cmSparseWork
  rw [pollardRhoWork_even, cmMonomials_even, ← Nat.pow_add]
  have heq : 3 * k - s + k = 4 * k - s := by omega
  rw [heq]
  exact hsq

theorem wallis_gap_implies_dense_bit_advantage (k r : Nat)
    (hroot : 2 ^ r < binom (2 * k) k) (hsq : 2 ^ (2 * r) < (binom (2 * k) k) ^ 2) :
    2 ^ (3 * r) < cmDenseWork (2 * k) := by
  unfold cmDenseWork
  rw [cmMonomials_even]
  have hmul := Nat.mul_lt_mul_of_lt_of_lt hsq hroot
  have hp : 2 ^ (3 * r) = 2 ^ (2 * r) * 2 ^ r := by
    have : 3 * r = 2 * r + r := by omega
    rw [this, Nat.pow_add]
  rw [hp, Nat.pow_succ]
  exact hmul

theorem cmSparseWork_gt_pow2 (k s : Nat)
    (hsmall : 4 * k + 1 < 2 ^ s) (hs : s ≤ 4 * k) :
    2 ^ (4 * k - s) < cmSparseWork (2 * k) := by
  unfold cmSparseWork
  rw [cmMonomials_even k]
  exact wallis_pow2_strict_sq k s hsmall hs

-- ============================================================================
-- Section 8: Concrete Cryptographic & secp256k1 Certifications (22 theorems)
-- ============================================================================

theorem toy_n8_central_binom : binom 8 4 = 70 := by decide

theorem toy_n10_central_binom : binom 10 5 = 252 := by
  have h := central_binom_step 4
  rw [show (2 * (4 + 1) : Nat) = 10 from rfl, show (4 + 1 : Nat) = 5 from rfl,
      show (2 * 4 : Nat) = 8 from rfl, toy_n8_central_binom] at h
  omega

theorem toy_n16_sparse_beats_rho : 2 ^ 18 * pollardRhoWork 16 < cmSparseWork 16 :=
  wallis_gap_implies_sparse_bit_advantage 8 6 (by decide) (by omega)

theorem toy_n18_sparse_beats_rho : 2 ^ 21 * pollardRhoWork 18 < cmSparseWork 18 :=
  wallis_gap_implies_sparse_bit_advantage 9 6 (by decide) (by omega)

-- Concrete `secp256k1` (`n = 256, k = 128`) certifications:

theorem secp256k1_linear_central_bound :
    2 ^ 256 ≤ 257 * binom 256 128 := by
  have h := central_binom_two_pow_lower_bound 128
  rw [show (256 : Nat) = 2 * 128 from rfl, show (257 : Nat) = 2 * 128 + 1 from rfl]
  exact h

theorem secp256k1_wallis_square_bound :
    2 ^ 512 ≤ 513 * (binom 256 128) ^ 2 := by
  have h := wallis_two_pow_4k_bound 128
  rw [show (512 : Nat) = 4 * 128 from rfl, show (513 : Nat) = 4 * 128 + 1 from rfl,
      show (256 : Nat) = 2 * 128 from rfl]
  exact h

theorem secp256k1_sparse_work_gt_2_pow_502 :
    2 ^ 502 < cmSparseWork 256 := by
  have h := cmSparseWork_gt_pow2 128 10 (by decide) (by omega)
  rw [show (502 : Nat) = 4 * 128 - 10 from rfl, show (256 : Nat) = 2 * 128 from rfl]
  exact h

theorem secp256k1_full_sparse_work_gt_2_pow_502 :
    2 ^ 502 < cmFullSparseWork 256 :=
  Nat.lt_of_lt_of_le secp256k1_sparse_work_gt_2_pow_502 (cmSparseWork_le_cmFullSparseWork 256)

theorem secp256k1_monomial_gt_2_pow_251 :
    2 ^ 251 < binom 256 128 := by
  have hsq := wallis_pow2_strict_sq 128 10 (by decide) (by omega)
  have hsq' : 2 ^ (2 * 251) < (binom (2 * 128) 128) ^ 2 := by
    rw [show (2 * 251 : Nat) = 4 * 128 - 10 from rfl]
    exact hsq
  have h := wallis_pow2_strict_root 128 251 hsq'
  rw [show (256 : Nat) = 2 * 128 from rfl]
  exact h

theorem secp256k1_binomSum_gt_2_pow_251 :
    2 ^ 251 < binomSum 256 128 :=
  Nat.lt_of_lt_of_le secp256k1_monomial_gt_2_pow_251 (binomSum_central_ge_central 128)

theorem secp256k1_dense_work_gt_2_pow_753 :
    2 ^ 753 < cmDenseWork 256 := by
  have hroot : 2 ^ 251 < binom (2 * 128) 128 := by
    rw [show (2 * 128 : Nat) = 256 from rfl]
    exact secp256k1_monomial_gt_2_pow_251
  have hsq : 2 ^ (2 * 251) < (binom (2 * 128) 128) ^ 2 := by
    rw [show (2 * 251 : Nat) = 4 * 128 - 10 from rfl]
    exact wallis_pow2_strict_sq 128 10 (by decide) (by omega)
  have h := wallis_gap_implies_dense_bit_advantage 128 251 hroot hsq
  rw [show (753 : Nat) = 3 * 251 from rfl, show (256 : Nat) = 2 * 128 from rfl]
  exact h

theorem secp256k1_full_dense_work_gt_2_pow_753 :
    2 ^ 753 < cmFullDenseWork 256 :=
  Nat.lt_of_lt_of_le secp256k1_dense_work_gt_2_pow_753 (cmDenseWork_le_cmFullDenseWork 256)

theorem secp256k1_sparse_exceeds_rho_by_374_bits :
    2 ^ 374 * pollardRhoWork 256 < cmSparseWork 256 := by
  have h := wallis_gap_implies_sparse_bit_advantage 128 10 (by decide) (by omega)
  rw [show (374 : Nat) = 3 * 128 - 10 from rfl, show (256 : Nat) = 2 * 128 from rfl]
  exact h

theorem pow2_mul_lt_of_sum_lt {a b c M : Nat} (hsum : a + b = c) (hlt : 2 ^ c < M) :
    2 ^ a * 2 ^ b < M := by
  rw [← Nat.pow_add, hsum]
  exact hlt

theorem secp256k1_dense_exceeds_rho_by_625_bits :
    2 ^ 625 * pollardRhoWork 256 < cmDenseWork 256 := by
  have hr : pollardRhoWork 256 = 2 ^ 128 := by
    rw [show (256 : Nat) = 2 * 128 from rfl]
    exact pollardRhoWork_even 128
  rw [hr]
  exact pow2_mul_lt_of_sum_lt (show 625 + 128 = 753 from rfl) secp256k1_dense_work_gt_2_pow_753

-- Additional standardized prime-field curve bit-length certifications (`128b`, `192b`, `224b`, `384b`, `512b`):

theorem curve128_sparse_work_gt_2_pow_247 :
    2 ^ 247 < cmSparseWork 128 := by
  have h := cmSparseWork_gt_pow2 64 9 (by decide) (by omega)
  rw [show (247 : Nat) = 4 * 64 - 9 from rfl, show (128 : Nat) = 2 * 64 from rfl]
  exact h

theorem curve128_sparse_exceeds_rho_by_183_bits :
    2 ^ 183 * pollardRhoWork 128 < cmSparseWork 128 := by
  have h := wallis_gap_implies_sparse_bit_advantage 64 9 (by decide) (by omega)
  rw [show (183 : Nat) = 3 * 64 - 9 from rfl, show (128 : Nat) = 2 * 64 from rfl]
  exact h

theorem curve192_sparse_work_gt_2_pow_375 :
    2 ^ 375 < cmSparseWork 192 := by
  have h := cmSparseWork_gt_pow2 96 9 (by decide) (by omega)
  rw [show (375 : Nat) = 4 * 96 - 9 from rfl, show (192 : Nat) = 2 * 96 from rfl]
  exact h

theorem curve192_sparse_exceeds_rho_by_279_bits :
    2 ^ 279 * pollardRhoWork 192 < cmSparseWork 192 := by
  have h := wallis_gap_implies_sparse_bit_advantage 96 9 (by decide) (by omega)
  rw [show (279 : Nat) = 3 * 96 - 9 from rfl, show (192 : Nat) = 2 * 96 from rfl]
  exact h

theorem curve224_sparse_work_gt_2_pow_439 :
    2 ^ 439 < cmSparseWork 224 := by
  have h := cmSparseWork_gt_pow2 112 9 (by decide) (by omega)
  rw [show (439 : Nat) = 4 * 112 - 9 from rfl, show (224 : Nat) = 2 * 112 from rfl]
  exact h

theorem curve224_sparse_exceeds_rho_by_327_bits :
    2 ^ 327 * pollardRhoWork 224 < cmSparseWork 224 := by
  have h := wallis_gap_implies_sparse_bit_advantage 112 9 (by decide) (by omega)
  rw [show (327 : Nat) = 3 * 112 - 9 from rfl, show (224 : Nat) = 2 * 112 from rfl]
  exact h

theorem curve384_sparse_work_gt_2_pow_758 :
    2 ^ 758 < cmSparseWork 384 := by
  have h := cmSparseWork_gt_pow2 192 10 (by decide) (by omega)
  rw [show (758 : Nat) = 4 * 192 - 10 from rfl, show (384 : Nat) = 2 * 192 from rfl]
  exact h

theorem curve512_sparse_work_gt_2_pow_1013 :
    2 ^ 1013 < cmSparseWork 512 := by
  have h := cmSparseWork_gt_pow2 256 11 (by decide) (by omega)
  rw [show (1013 : Nat) = 4 * 256 - 11 from rfl, show (512 : Nat) = 2 * 256 from rfl]
  exact h

end AlgebraicImmunityAnnihilatorEcWall
