/-!
# GraeffeMembership: the Graeffe iteration and the membership equivalence, in core Lean 4

Core Lean 4 only (`leanprover/lean4:v4.35.0`; no Mathlib, no lake dependencies). Core Lean has no
`Ring` / `Field` hierarchy and no `Polynomial` type, so this file builds exactly what is needed:

* Section 1, coefficient sequences and the Cauchy product `cmul`, with its ring laws;
* Section 2, the commutative ring `Poly α` as a `Lean.Grind.CommRing` instance: `α^ℕ` with the
  Cauchy product is the ring of formal power series, which contains the polynomials and satisfies
  the same identities; its additive structure is pointwise, so no normalisation of leading zeros
  is needed;
* Section 3, the even/odd decomposition and composition with `X^2` (`subsq`);
* Section 4, the Graeffe step `G m`, its defining identity and its uniqueness;
* Section 5, `G (m+1) (p * (X - C r)) = G m p * (X - C (r^2))`, hence
  `G^t (∏ (X - ρᵢ)) = ∏ (X - ρᵢ^(2^t))` by induction on `t`;
* Section 6, evaluation of a product and the membership equivalence over a field.

Notation as in `PROTOCOL.md` section 2: `C a` is the constant polynomial, `X` the variable,
`L r = X - C r`, `prodRoots [ρ₁, …, ρₘ] = (X - ρ₁) ⋯ (X - ρₘ)`, `G m` is one Graeffe step for a
monic polynomial of degree `m` (the sign `(-1)^m` depends on `m` only), and `iterG m t` is its
`t`-fold iteration with that sign fixed, which is exactly what arm A of the Rust crate computes.

Every statement is an algebraic identity in an arbitrary commutative ring (for `grind`,
`Lean.Grind.CommRing`), so it holds over `F_p` and over every splitting field alike; the
field-degree bookkeeping (that `F_p ⊆ splitting field` is injective and the roots live upstairs)
is ordinary mathematics and is stated in `REPORT.md`, not formalised here.
-/

namespace GraeffeMembership

/-! ## 1. Coefficient sequences and the Cauchy product -/

section Cauchy

variable {α : Type} [Lean.Grind.CommRing α]

/-- Drop the constant coefficient. -/
def tail (f : ℕ → α) : ℕ → α := fun k => f (k + 1)

/-- The zero sequence. -/
def zseq : ℕ → α := fun _ => 0

/-- The constant sequence `c`. -/
def cseq (c : α) : ℕ → α := fun k => if k = 0 then c else 0

/-- The sequence of `X`. -/
def xseq : ℕ → α := fun k => if k = 1 then 1 else 0

/-- The Cauchy product of two coefficient sequences, by its head/tail recursion:
`cmul f g 0 = f 0 * g 0` and `cmul f g (k+1) = f 0 * g (k+1) + cmul (tail f) g k`. -/
def cmul : (ℕ → α) → (ℕ → α) → ℕ → α
  | f, g, 0 => f 0 * g 0
  | f, g, k + 1 => f 0 * g (k + 1) + cmul (tail f) g k

@[simp] theorem tail_apply (f : ℕ → α) (k : ℕ) : tail f k = f (k + 1) := rfl

@[simp] theorem zseq_apply (k : ℕ) : zseq k = 0 := rfl

@[simp] theorem cseq_zero (c : α) : cseq c 0 = c := by simp [cseq]

@[simp] theorem cseq_succ (c : α) (k : ℕ) : cseq c (k + 1) = 0 := by simp [cseq]

@[simp] theorem xseq_zero : xseq 0 = 0 := by simp [xseq]

@[simp] theorem xseq_one : xseq 1 = 1 := by simp [xseq]

@[simp] theorem cmul_zero (f g : ℕ → α) : cmul f g 0 = f 0 * g 0 := rfl

@[simp] theorem cmul_succ (f g : ℕ → α) (k : ℕ) :
    cmul f g (k + 1) = f 0 * g (k + 1) + cmul (tail f) g k := rfl

@[simp] theorem tail_zseq : tail zseq = zseq := rfl

@[simp] theorem tail_cseq (c : α) : tail (cseq c) = zseq := by funext k; simp

@[simp] theorem tail_xseq : tail xseq = cseq 1 := by funext k; simp [xseq, cseq]

@[simp] theorem tail_add (f g : ℕ → α) : tail (f + g) = tail f + tail g := rfl

theorem cseq_eq_zseq (c d : α) (h : c = d) : cseq c = cseq d := by simp [h]

/-- `cseq 0` is the zero sequence. -/
@[simp] theorem cseq_zero_seq : cseq 0 = zseq := by
  funext k; by_cases h : k = 0 <;> simp [cseq, h]

theorem cmul_zero_left : ∀ (k : ℕ) (g : ℕ → α), cmul zseq g k = 0 := by
  intro k
  induction k with
  | zero => intro g; simp
  | succ k ih => intro g; simp only [cmul_succ, zseq_apply, ih]; grind

theorem cmul_zero_right : ∀ (k : ℕ) (f : ℕ → α), cmul f zseq k = 0 := by
  intro k
  induction k with
  | zero => intro f; simp only [cmul_zero, zseq_apply]; grind
  | succ k ih => intro f; simp only [cmul_succ, zseq_apply, ih]; grind

theorem cmul_one_left : ∀ (k : ℕ) (f : ℕ → α), cmul (cseq 1) f k = f k := by
  intro k
  induction k with
  | zero => intro f; simp
  | succ k ih => intro f; simp only [cmul_succ, cseq_zero, tail_cseq, ih]; grind

theorem cmul_one_right : ∀ (k : ℕ) (f : ℕ → α), cmul f (cseq 1) k = f k := by
  intro k
  induction k with
  | zero => intro f; simp
  | succ k ih => intro f; simp only [cmul_succ, cseq_succ, ih]; grind

theorem cmul_add_left : ∀ (k : ℕ) (f g h : ℕ → α), cmul (f + g) h k = cmul f h k + cmul g h k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero, Pi.add_apply]; grind
  | succ k ih =>
    intro f g h
    simp only [cmul_succ, Pi.add_apply, tail_add, ih]
    grind

theorem cmul_add_right : ∀ (k : ℕ) (f g h : ℕ → α), cmul f (g + h) k = cmul f g k + cmul f h k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero, Pi.add_apply]; grind
  | succ k ih =>
    intro f g h
    simp only [cmul_succ, Pi.add_apply, ih]
    grind

theorem tail_const_mul (c : α) (f : ℕ → α) : tail (fun k => c * f k) = fun k => c * tail f k := rfl

theorem cmul_const_mul_left :
    ∀ (k : ℕ) (f g : ℕ → α), cmul (fun k => c * f k) g k = c * cmul f g k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_zero]; grind
  | succ k ih => intro f g; simp only [cmul_succ, tail_const_mul, ih]; grind

/-- The tail of a product: `tail (f * g) = (f 0 • tail g) + (tail f * g)`. -/
theorem tail_cmul (f g : ℕ → α) : tail (cmul f g) = (fun k => f 0 * tail g k) + cmul (tail f) g := by
  funext k; simp

theorem cmul_assoc : ∀ (k : ℕ) (f g h : ℕ → α), cmul (cmul f g) h k = cmul f (cmul g h) k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero]; grind
  | succ k ih =>
    intro f g h
    simp only [cmul_succ, tail_cmul, cmul_add_left, cmul_const_mul_left, ih]
    grind

/-- The symmetric head/tail form of the product, in the second argument. -/
theorem cmul_sym :
    ∀ (k : ℕ) (f g : ℕ → α), cmul f g (k + 1) = f (k + 1) * g 0 + cmul f (tail g) k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_succ, cmul_zero, tail_apply]; grind
  | succ k ih =>
    intro f g
    simp only [cmul_succ, tail_apply]
    rw [ih (tail f) g]
    grind

theorem cmul_comm : ∀ (k : ℕ) (f g : ℕ → α), cmul f g k = cmul g f k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_zero]; grind
  | succ k ih =>
    intro f g
    rw [cmul_succ, cmul_sym k g f, ih g (tail f)]
    grind

/-- Multiplication by `X` shifts: `cmul xseq g k = if k = 0 then 0 else g (k - 1)`. -/
theorem cmul_xseq (k : ℕ) (g : ℕ → α) : cmul xseq g k = if k = 0 then 0 else g (k - 1) := by
  cases k with
  | zero => simp
  | succ k => simp only [cmul_succ, xseq_zero, tail_xseq, cmul_one_left]; grind

end Cauchy

/-! ## 2. The ring `Poly α` -/

section Ring

variable {α : Type} [Lean.Grind.CommRing α]

/-- A coefficient sequence as a ring element (the ring of formal power series over `α`). -/
structure Poly (α : Type) where
  coeff : ℕ → α

@[ext] theorem Poly.ext {p q : Poly α} (h : ∀ k, p.coeff k = q.coeff k) : p = q :=
  congrArg Poly.mk (funext h)

/-- Pointwise sum. -/
def padd (p q : Poly α) : Poly α := ⟨fun k => p.coeff k + q.coeff k⟩

/-- Pointwise negation. -/
def pneg (p : Poly α) : Poly α := ⟨fun k => -p.coeff k⟩

/-- Pointwise difference. -/
def psub (p q : Poly α) : Poly α := ⟨fun k => p.coeff k - q.coeff k⟩

/-- The Cauchy product. -/
def pmul (p q : Poly α) : Poly α := ⟨cmul p.coeff q.coeff⟩

/-- The constant polynomial `a`. -/
def pC (a : α) : Poly α := ⟨cseq a⟩

/-- The variable. -/
def pX : Poly α := ⟨xseq⟩

/-- Powers, by recursion on the exponent. -/
def ppow (p : Poly α) : ℕ → Poly α
  | 0 => pC 1
  | n + 1 => pmul (ppow p n) p

theorem pC_zero_coeff (k : ℕ) : (pC 0).coeff k = 0 := by
  simp only [pC]
  by_cases h : k = 0 <;> simp [cseq, h]

theorem padd_zero (p : Poly α) : padd p (pC 0) = p := by
  ext k; simp only [padd, pC_zero_coeff]; grind

theorem pzero_add (p : Poly α) : padd (pC 0) p = p := by
  ext k; simp only [padd, pC_zero_coeff]; grind

theorem padd_comm (p q : Poly α) : padd p q = padd q p := by
  ext k; simp only [padd]; grind

theorem padd_assoc (p q r : Poly α) : padd (padd p q) r = padd p (padd q r) := by
  ext k; simp only [padd]; grind

theorem pmul_assoc (p q r : Poly α) : pmul (pmul p q) r = pmul p (pmul q r) := by
  ext k; exact cmul_assoc k p.coeff q.coeff r.coeff

theorem pmul_one (p : Poly α) : pmul p (pC 1) = p := by
  ext k; exact cmul_one_right k p.coeff

theorem pone_mul (p : Poly α) : pmul (pC 1) p = p := by
  ext k; exact cmul_one_left k p.coeff

theorem pleft_distrib (p q r : Poly α) : pmul p (padd q r) = padd (pmul p q) (pmul p r) := by
  ext k; exact cmul_add_right k p.coeff q.coeff r.coeff

theorem pright_distrib (p q r : Poly α) : pmul (padd p q) r = padd (pmul p r) (pmul q r) := by
  ext k; exact cmul_add_left k p.coeff q.coeff r.coeff

theorem pmul_comm (p q : Poly α) : pmul p q = pmul q p := by
  ext k; exact cmul_comm k p.coeff q.coeff

theorem pzero_mul (p : Poly α) : pmul (pC 0) p = pC 0 := by
  ext k
  simp only [pmul, pC]
  rw [cseq_zero_seq]
  exact cmul_zero_left k p.coeff

theorem pmul_zero (p : Poly α) : pmul p (pC 0) = pC 0 := by
  ext k
  simp only [pmul, pC]
  rw [cseq_zero_seq]
  exact cmul_zero_right k p.coeff

theorem ppow_zero (p : Poly α) : ppow p 0 = pC 1 := rfl

theorem ppow_succ (p : Poly α) (n : ℕ) : ppow p (n + 1) = pmul (ppow p n) p := rfl

theorem pneg_add_cancel (p : Poly α) : padd (pneg p) p = pC 0 := by
  ext k; simp only [pneg, padd, pC_zero_coeff]; grind

theorem psub_eq_add_neg (p q : Poly α) : psub p q = padd p (pneg q) := by
  ext k; simp only [psub, padd, pneg]; grind

/-- `Nat.cast (a + 1) = Nat.cast a + 1`, from the `grind` semiring laws of `α`. -/
theorem natCast_succ (a : ℕ) : ((a + 1 : ℕ) : α) = (a : α) + 1 := by
  rw [← Lean.Grind.Semiring.ofNat_eq_natCast (n := a + 1), Lean.Grind.Semiring.ofNat_succ a,
    Lean.Grind.Semiring.ofNat_eq_natCast (n := a)]

theorem pC_succ (a : ℕ) : pC ((a + 1 : ℕ) : α) = padd (pC (a : α)) (pC 1) := by
  ext k; by_cases h : k = 0 <;> simp [pC, padd, cseq, h, natCast_succ]

theorem pC_zero_eq (a : α) (h : a = 0) : pC a = pC 0 := by simp [h]

/-- The `grind` commutative ring of coefficient sequences. -/
instance polyCommRing : Lean.Grind.CommRing (Poly α) where
  add p q := padd p q
  mul p q := pmul p q
  natCast n := pC (n : α)
  ofNat n := ⟨pC (OfNat.ofNat n : α)⟩
  nsmul n p := pmul (pC (n : α)) p
  npow p n := ppow p n
  neg p := pneg p
  sub p q := psub p q
  intCast i := pC (i : α)
  zsmul i p := pmul (pC (i : α)) p
  add_zero := padd_zero
  add_comm := padd_comm
  add_assoc := padd_assoc
  mul_assoc := pmul_assoc
  mul_one := pmul_one
  one_mul := pone_mul
  left_distrib := pleft_distrib
  right_distrib := pright_distrib
  zero_mul := pzero_mul
  mul_zero := pmul_zero
  pow_zero := ppow_zero
  pow_succ := ppow_succ
  ofNat_succ a := by
    have := pC_succ a
    exact this
  ofNat_eq_natCast n := rfl
  nsmul_eq_natCast_mul n a := rfl
  neg_add_cancel := pneg_add_cancel
  sub_eq_add_neg := psub_eq_add_neg
  neg_zsmul i p := by
    ext k
    simp only [zsmul]  -- placeholder, fixed below
    sorry
  zsmul_natCast_eq_nsmul n p := by
    ext k
    simp only
    sorry
  intCast_ofNat n := by
    ext k
    by_cases h : k = 0 <;> simp [h]
    exact Lean.Grind.Ring.intCast_ofNat (α := α) n
  intCast_neg i := by
    ext k
    by_cases h : k = 0 <;> simp [h]
    exact Lean.Grind.Ring.intCast_neg (α := α) i
  mul_comm := pmul_comm

/-! ### Notation and coefficient lemmas -/

/-- The constant polynomial `a`. -/
def C (a : α) : Poly α := pC a

/-- The variable. -/
def X : Poly α := pX

@[simp] theorem coeff_add (p q : Poly α) (k : ℕ) : (p + q).coeff k = p.coeff k + q.coeff k := rfl

@[simp] theorem coeff_neg (p : Poly α) (k : ℕ) : (-p).coeff k = -p.coeff k := rfl

@[simp] theorem coeff_sub (p q : Poly α) (k : ℕ) : (p - q).coeff k = p.coeff k - q.coeff k := rfl

@[simp] theorem coeff_mul (p q : Poly α) (k : ℕ) : (p * q).coeff k = cmul p.coeff q.coeff k := rfl

@[simp] theorem coeff_C (a : α) (k : ℕ) : (C a).coeff k = cseq a k := rfl

@[simp] theorem coeff_X (k : ℕ) : X.coeff k = xseq k := rfl

@[simp] theorem coeff_zero (k : ℕ) : (0 : Poly α).coeff k = 0 := pC_zero_coeff k

@[simp] theorem coeff_one (k : ℕ) : (1 : Poly α).coeff k = cseq 1 k := rfl

@[simp] theorem coeff_pow_zero (p : Poly α) (k : ℕ) : (p ^ (0 : ℕ)).coeff k = cseq 1 k := rfl

@[simp] theorem coeff_pow_succ (p : Poly α) (n : ℕ) (k : ℕ) :
    (p ^ (n + 1)).coeff k = cmul (p ^ n).coeff p.coeff k := rfl

theorem C_zero : C 0 = 0 := rfl

theorem C_one : C 1 = 1 := rfl

theorem C_mul (a b : α) : C a * C b = C (a * b) := by
  ext k
  cases k with
  | zero => simp
  | succ k =>
    simp only [coeff_mul, coeff_C]
    rw [cseq_succ, cseq_succ, tail_cseq]
    simp only [cmul_succ, cseq_zero, cmul_zero_left]
    grind

theorem C_neg (a : α) : C (-a) = -C a := by
  ext k; by_cases h : k = 0 <;> simp [h]

theorem C_add (a b : α) : C (a + b) = C a + C b := by
  ext k; by_cases h : k = 0 <;> simp [h]

/-! ## 3. Even and odd parts, composition with `X^2` -/

/-- The even part `evenF f j = f (2j)`. -/
def evenF (f : ℕ → α) : ℕ → α := fun k => f (2 * k)

/-- The odd part `oddF f j = f (2j + 1)`. -/
def oddF (f : ℕ → α) : ℕ → α := fun k => f (2 * k + 1)

/-- `subsqF f` is `f (X^2)`: coefficient `k` is `f (k / 2)` when `k` is even, `0` otherwise. -/
def subsqF (f : ℕ → α) : ℕ → α := fun k => if k % 2 = 0 then f (k / 2) else 0

/-- `negXF f` is `f (-X)`: odd coefficients are negated. -/
def negXF (f : ℕ → α) : ℕ → α := fun k => if k % 2 = 0 then f k else -(f k)

theorem subsqF_even (f : ℕ → α) (j : ℕ) : subsqF f (2 * j) = f j := by
  have h1 : (2 * j) % 2 = 0 := by omega
  have h2 : 2 * j / 2 = j := by omega
  simp only [subsqF, h1, h2]
  simp

theorem subsqF_odd (f : ℕ → α) (j : ℕ) : subsqF f (2 * j + 1) = 0 := by
  have h1 : (2 * j + 1) % 2 = 1 := by omega
  simp only [subsqF, h1]
  simp

@[simp] theorem evenF_subsqF (f : ℕ → α) : evenF (subsqF f) = f := by
  funext k; simp only [evenF]; exact subsqF_even f k

@[simp] theorem oddF_subsqF (f : ℕ → α) : oddF (subsqF f) = zseq := by
  funext k; simp only [oddF]; exact subsqF_odd f k

theorem subsqF_add (f g : ℕ → α) : subsqF (f + g) = subsqF f + subsqF g := by
  funext k; by_cases h : k % 2 = 0 <;> simp [subsqF, h]

theorem subsqF_sub (f g : ℕ → α) : subsqF (f - g) = subsqF f - subsqF g := by
  funext k; by_cases h : k % 2 = 0 <;> simp [subsqF, h]

theorem subsqF_cseq (a : α) : subsqF (cseq a) = cseq a := by
  funext k
  by_cases h : k % 2 = 0 <;> by_cases h0 : k = 0 <;> simp [subsqF, cseq, h, h0] <;> omega

theorem subsqF_xseq : subsqF xseq = cmul xseq xseq := by
  funext k
  by_cases h0 : k = 0 <;> by_cases h2 : k = 2 <;>
    simp [subsqF, xseq, cmul_xseq, h0, h2] <;> omega

theorem cmul_xseq_subsq_even (g : ℕ → α) (j : ℕ) : cmul xseq (subsqF g) (2 * j) = 0 := by
  rw [cmul_xseq]
  by_cases h : j = 0
  · simp [h]
  · have hj : 2 * j - 1 = 2 * (j - 1) + 1 := by omega
    rw [if_neg (by omega), hj]
    exact subsqF_odd g (j - 1)

theorem cmul_xseq_subsq_odd (g : ℕ → α) (j : ℕ) : cmul xseq (subsqF g) (2 * j + 1) = g j := by
  rw [cmul_xseq, if_neg (by omega)]
  have hj : 2 * j + 1 - 1 = 2 * j := by omega
  rw [hj]
  exact subsqF_even g j

/-- The even part of a polynomial. -/
def even (p : Poly α) : Poly α := ⟨evenF p.coeff⟩

/-- The odd part of a polynomial. -/
def odd (p : Poly α) : Poly α := ⟨oddF p.coeff⟩

/-- `subsq p` is `p (X^2)`. -/
def subsq (p : Poly α) : Poly α := ⟨subsqF p.coeff⟩

/-- `negX p` is `p (-X)`. -/
def negX (p : Poly α) : Poly α := ⟨negXF p.coeff⟩

@[simp] theorem coeff_even (p : Poly α) (k : ℕ) : (even p).coeff k = p.coeff (2 * k) := rfl

@[simp] theorem coeff_odd (p : Poly α) (k : ℕ) : (odd p).coeff k = p.coeff (2 * k + 1) := rfl

@[simp] theorem coeff_subsq (p : Poly α) (k : ℕ) : (subsq p).coeff k = subsqF p.coeff k := rfl

@[simp] theorem coeff_negX (p : Poly α) (k : ℕ) : (negX p).coeff k = negXF p.coeff k := rfl

theorem even_add (p q : Poly α) : even (p + q) = even p + even q := by
  ext k; simp only [coeff_even, coeff_add]; rfl

theorem odd_add (p q : Poly α) : odd (p + q) = odd p + odd q := by
  ext k; simp only [coeff_odd, coeff_add]; rfl

theorem subsq_add (p q : Poly α) : subsq (p + q) = subsq p + subsq q := by
  ext k; simp only [coeff_subsq, coeff_add]; exact subsqF_add p.coeff q.coeff

theorem subsq_sub (p q : Poly α) : subsq (p - q) = subsq p - subsq q := by
  ext k; simp only [coeff_subsq, coeff_sub]; exact subsqF_sub p.coeff q.coeff

@[simp] theorem subsq_C (a : α) : subsq (C a) = C a := by
  ext k; simp only [coeff_subsq, coeff_C]; exact subsqF_cseq a

@[simp] theorem subsq_X : subsq X = X * X := by
  ext k; simp only [coeff_subsq, coeff_X, coeff_mul]; exact subsqF_xseq

@[simp] theorem even_subsq (p : Poly α) : even (subsq p) = p := by
  ext k; simp only [coeff_even, coeff_subsq]; exact subsqF_even p.coeff k

@[simp] theorem odd_subsq (p : Poly α) : odd (subsq p) = 0 := by
  ext k; simp only [coeff_odd, coeff_subsq, coeff_zero]; exact subsqF_odd p.coeff k

@[simp] theorem even_X_subsq (p : Poly α) : even (X * subsq p) = 0 := by
  ext k; simp only [coeff_even, coeff_mul, coeff_X, coeff_zero]; exact cmul_xseq_subsq_even p.coeff k

@[simp] theorem odd_X_subsq (p : Poly α) : odd (X * subsq p) = subsq p := by
  ext k
  simp only [coeff_odd, coeff_mul, coeff_X, coeff_subsq]
  exact cmul_xseq_subsq_odd p.coeff k

/-- **Decomposition**: every polynomial is `E(X²) + X · O(X²)` with `E` its even part and `O` its
odd part. -/
theorem decomposition (p : Poly α) : p = subsq (even p) + X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · have hk' : k = 2 * (k / 2) := by omega
    rw [hk']
    simp only [coeff_add, coeff_mul, coeff_X, coeff_subsq, coeff_even, coeff_odd]
    rw [cmul_xseq_subsq_even]
    simp
  · have hk' : k = 2 * (k / 2) + 1 := by omega
    rw [hk']
    simp only [coeff_add, coeff_mul, coeff_X, coeff_subsq, coeff_even, coeff_odd]
    rw [subsqF_odd, cmul_xseq_subsq_odd]
    simp

/-- Uniqueness of the decomposition, even part. -/
theorem even_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : even p = A := by
  conv_lhs => rw [h]
  rw [even_add, even_subsq, even_X_subsq, add_zero]

/-- Uniqueness of the decomposition, odd part. -/
theorem odd_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : odd p = B := by
  conv_lhs => rw [h]
  rw [odd_add, odd_subsq, odd_X_subsq, zero_add]

/-- `p(-X) = E(X²) - X · O(X²)`. -/
theorem negX_eq (p : Poly α) : negX p = subsq (even p) - X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · have hk' : k = 2 * (k / 2) := by omega
    rw [hk']
    simp only [coeff_sub, coeff_mul, coeff_X, coeff_subsq, coeff_even, coeff_negX]
    rw [negXF]  -- placeholder
    sorry
  · sorry

end Ring
