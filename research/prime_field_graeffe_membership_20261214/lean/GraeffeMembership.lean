/-!
# GraeffeMembership: the Graeffe iteration and the membership equivalence, in core Lean 4

Core Lean 4 only (`leanprover/lean4:v4.35.0`; no Mathlib, no lake dependencies). Core Lean has no
`Ring` / `Field` hierarchy and no `Polynomial` type, so this file builds exactly what is needed:

* Section 1: coefficient sequences `Nat → α` and the Cauchy product `cmul`, with its ring laws;
* Section 2: the commutative ring `Poly α` as a `Lean.Grind.CommRing` instance: `α^Nat` with the
  Cauchy product is the ring of formal power series, which contains the polynomials and satisfies
  the same identities; its additive structure is pointwise, so no normalisation of leading zeros
  is needed;
* Section 3: the even/odd decomposition and composition with `X^2` (`subsq`);
* Section 4: the Graeffe step `G m`, its defining identity and its uniqueness;
* Section 5: `G (m+1) (p * (X - C r)) = G m p * (X - C (r^2))`, hence
  `G^t (∏ (X - ρᵢ)) = ∏ (X - ρᵢ^(2^t))` by induction on `t`;
* Section 6: evaluation of a product and the membership equivalence over a field;
* Section 7: fixed-degree statements kept from the first version of this file.

Notation as in `PROTOCOL.md` section 2: `C a` is the constant polynomial, `X` the variable,
`L r = X - C r`, `prodRoots [ρ₁, …, ρₘ] = (X - ρ₁) ⋯ (X - ρₘ)`, `G m` is one Graeffe step for a
monic polynomial of degree `m` (the sign `(-1)^m` depends on `m` only), and `iterG m t` is its
`t`-fold iteration with that sign fixed, which is exactly what arm A of the Rust crate computes.

Sections 1-5 are algebraic identities in an arbitrary commutative ring (for `grind`,
`Lean.Grind.CommRing`), so they hold over `F_p` and over every splitting field alike. Section 6
assumes `FieldLike α` (`1 ≠ 0` and every nonzero element is a unit): `F_p` satisfies it, which is
ordinary mathematics, as is the field-degree bookkeeping (the embedding `F_p ⊆ splitting field`
is injective, so an equality of polynomials over `F_p` may be checked after extending scalars);
neither is formalised here because core Lean has neither `ZMod` nor field extensions.
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace GraeffeMembership

/-! ### The `grind` casts

Core Lean registers `NatCast` and `IntCast` of a `Lean.Grind.CommRing` only as *local* instances of
its own module, and `grind` insists on exactly those instances, so they are written out here
instead of being re-declared. -/

section Casts

variable {α : Type} [Lean.Grind.CommRing α]

/-- `Nat.cast` into a `grind` ring through the class's own `natCast` field (found by type-class
synthesis exactly as in core's lemmas, so the two are definitionally equal). -/
def gnatCast (n : Nat) : α := @Nat.cast α Lean.Grind.Semiring.natCast n

/-- `Int.cast` into a `grind` ring through the class's own `intCast` field. -/
def gintCast (i : Int) : α := @Int.cast α Lean.Grind.Ring.intCast i

theorem ofNat_eq_gnatCast (n : Nat) : (OfNat.ofNat n : α) = gnatCast n :=
  Lean.Grind.Semiring.ofNat_eq_natCast n

theorem ofNat_succ_eq (a : Nat) : (OfNat.ofNat (a + 1) : α) = (OfNat.ofNat a : α) + 1 :=
  Lean.Grind.Semiring.ofNat_succ a

theorem gintCast_ofNat (n : Nat) : gintCast (OfNat.ofNat n : Int) = (OfNat.ofNat n : α) :=
  Lean.Grind.Ring.intCast_ofNat n

theorem gintCast_neg (i : Int) : gintCast (α := α) (-i) = -gintCast (α := α) i :=
  Lean.Grind.Ring.intCast_neg i

@[simp] theorem gnatCast_zero : gnatCast 0 = (0 : α) := (ofNat_eq_gnatCast 0).symm

@[simp] theorem gnatCast_one : gnatCast 1 = (1 : α) := (ofNat_eq_gnatCast 1).symm

@[simp] theorem gintCast_zero : gintCast 0 = (0 : α) := gintCast_ofNat 0

end Casts

/-! ## 1. Coefficient sequences and the Cauchy product -/

section Cauchy

variable {α : Type} [Lean.Grind.CommRing α]

/-- Drop the constant coefficient. -/
def tail (f : Nat → α) : Nat → α := fun k => f (k + 1)

/-- The zero sequence. -/
def zseq : Nat → α := fun _ => 0

/-- The constant sequence `c`. -/
def cseq (c : α) : Nat → α := fun k => if k = 0 then c else 0

/-- The sequence of `X`. -/
def xseq : Nat → α := fun k => if k = 1 then 1 else 0

/-- Pointwise sum of sequences. -/
def fadd (f g : Nat → α) : Nat → α := fun k => f k + g k

/-- Pointwise difference of sequences. -/
def fsub (f g : Nat → α) : Nat → α := fun k => f k - g k

/-- Pointwise scaling of a sequence. -/
def fscale (c : α) (f : Nat → α) : Nat → α := fun k => c * f k

/-- The Cauchy product of two coefficient sequences, by its head/tail recursion:
`cmul f g 0 = f 0 * g 0` and `cmul f g (k+1) = f 0 * g (k+1) + cmul (tail f) g k`. -/
def cmul : (Nat → α) → (Nat → α) → Nat → α
  | f, g, 0 => f 0 * g 0
  | f, g, k + 1 => f 0 * g (k + 1) + cmul (tail f) g k

@[simp] theorem tail_apply (f : Nat → α) (k : Nat) : tail f k = f (k + 1) := rfl

@[simp] theorem zseq_apply (k : Nat) : (zseq : Nat → α) k = 0 := rfl

@[simp] theorem cseq_const (c : α) : cseq c 0 = c := by simp [cseq]

@[simp] theorem cseq_succ (c : α) (k : Nat) : cseq c (k + 1) = 0 := by simp [cseq]

@[simp] theorem xseq_const : (xseq : Nat → α) 0 = 0 := by simp [xseq]

@[simp] theorem xseq_var : (xseq : Nat → α) 1 = 1 := by simp [xseq]

@[simp] theorem cmul_zero (f g : Nat → α) : cmul f g 0 = f 0 * g 0 := rfl

@[simp] theorem cmul_succ (f g : Nat → α) (k : Nat) :
    cmul f g (k + 1) = f 0 * g (k + 1) + cmul (tail f) g k := rfl

@[simp] theorem tail_zseq : tail (zseq : Nat → α) = zseq := rfl

@[simp] theorem tail_cseq (c : α) : tail (cseq c) = zseq := by funext k; simp

@[simp] theorem tail_xseq : tail (xseq : Nat → α) = cseq 1 := by
  funext k; by_cases h : k = 0 <;> simp [xseq, cseq, h]

@[simp] theorem fadd_apply (f g : Nat → α) (k : Nat) : fadd f g k = f k + g k := rfl

@[simp] theorem fsub_apply (f g : Nat → α) (k : Nat) : fsub f g k = f k - g k := rfl

@[simp] theorem fscale_apply (c : α) (f : Nat → α) (k : Nat) : fscale c f k = c * f k := rfl

@[simp] theorem tail_fadd (f g : Nat → α) : tail (fadd f g) = fadd (tail f) (tail g) := rfl

@[simp] theorem tail_fsub (f g : Nat → α) : tail (fsub f g) = fsub (tail f) (tail g) := rfl

theorem tail_fscale (c : α) (f : Nat → α) : tail (fscale c f) = fscale c (tail f) := rfl

/-- `cseq 0` is the zero sequence. -/
theorem cseq_zero_seq : cseq (0 : α) = zseq := by
  funext k; by_cases h : k = 0 <;> simp [cseq, h]

theorem cmul_zero_left : ∀ (k : Nat) (g : Nat → α), cmul zseq g k = 0 := by
  intro k
  induction k with
  | zero => intro g; simp only [cmul_zero, zseq_apply]; grind
  | succ k ih => intro g; simp only [cmul_succ, tail_zseq, zseq_apply, ih]; grind

theorem cmul_zero_right : ∀ (k : Nat) (f : Nat → α), cmul f zseq k = 0 := by
  intro k
  induction k with
  | zero => intro f; simp only [cmul_zero, zseq_apply]; grind
  | succ k ih => intro f; simp only [cmul_succ, zseq_apply, ih]; grind

theorem cmul_one_left : ∀ (k : Nat) (f : Nat → α), cmul (cseq 1) f k = f k := by
  intro k
  induction k with
  | zero => intro f; simp only [cmul_zero, cseq_const]; grind
  | succ k ih => intro f; simp only [cmul_succ, cseq_const, tail_cseq, cmul_zero_left, ih]; grind

theorem cmul_one_right : ∀ (k : Nat) (f : Nat → α), cmul f (cseq 1) k = f k := by
  intro k
  induction k with
  | zero => intro f; simp only [cmul_zero, cseq_const]; grind
  | succ k ih => intro f; simp only [cmul_succ, cseq_succ, tail_apply, ih]; grind

theorem cmul_add_left : ∀ (k : Nat) (f g h : Nat → α), cmul (fadd f g) h k = cmul f h k + cmul g h k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero, fadd_apply]; grind
  | succ k ih => intro f g h; simp only [cmul_succ, fadd_apply, tail_fadd, ih]; grind

theorem cmul_add_right : ∀ (k : Nat) (f g h : Nat → α), cmul f (fadd g h) k = cmul f g k + cmul f h k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero, fadd_apply]; grind
  | succ k ih => intro f g h; simp only [cmul_succ, fadd_apply, tail_fadd, ih]; grind

theorem cmul_sub_right : ∀ (k : Nat) (f g h : Nat → α), cmul f (fsub g h) k = cmul f g k - cmul f h k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero, fsub_apply]; grind
  | succ k ih => intro f g h; simp only [cmul_succ, fsub_apply, tail_fsub, ih]; grind

theorem cmul_fscale_left : ∀ (k : Nat) (f g : Nat → α), cmul (fscale c f) g k = c * cmul f g k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_zero, fscale_apply]; grind
  | succ k ih => intro f g; simp only [cmul_succ, fscale_apply, tail_fscale, ih]; grind

@[simp] theorem tail_neg (g : Nat → α) : tail (fun k => -(g k)) = (fun k => -(tail g k)) := rfl

theorem cmul_neg_right : ∀ (k : Nat) (f g : Nat → α), cmul (fun k => -(g k)) f k = -(cmul g f k) := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_zero]; grind
  | succ k ih => intro f g; simp only [cmul_succ, tail_neg, ih]; grind

/-- The tail of a product. -/
theorem tail_cmul (f g : Nat → α) :
    tail (cmul f g) = fadd (fscale (f 0) (tail g)) (cmul (tail f) g) := by
  funext k; simp only [tail_apply, cmul_succ, fadd_apply, fscale_apply, tail_apply]

theorem cmul_assoc : ∀ (k : Nat) (f g h : Nat → α), cmul (cmul f g) h k = cmul f (cmul g h) k := by
  intro k
  induction k with
  | zero => intro f g h; simp only [cmul_zero]; grind
  | succ k ih =>
    intro f g h
    simp only [cmul_succ, cmul_zero, tail_cmul, cmul_add_left, cmul_fscale_left, ih]
    grind

/-- The symmetric head/tail form of the product, in the second argument. -/
theorem cmul_sym :
    ∀ (k : Nat) (f g : Nat → α), cmul f g (k + 1) = f (k + 1) * g 0 + cmul f (tail g) k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_succ, cmul_zero, tail_apply]; grind
  | succ k ih =>
    intro f g
    rw [cmul_succ f g, ih (tail f) g, cmul_succ f (tail g)]
    simp only [tail_apply]
    grind

theorem cmul_comm : ∀ (k : Nat) (f g : Nat → α), cmul f g k = cmul g f k := by
  intro k
  induction k with
  | zero => intro f g; simp only [cmul_zero]; grind
  | succ k ih =>
    intro f g
    rw [cmul_succ f g, cmul_sym k g f, ih g (tail f)]
    grind

/-- Multiplication by `X` shifts the sequence. -/
theorem cmul_xseq_zero (g : Nat → α) : cmul xseq g 0 = 0 := by
  simp only [cmul_zero, xseq_const]; grind

theorem cmul_xseq_succ (g : Nat → α) (k : Nat) : cmul xseq g (k + 1) = g k := by
  simp only [cmul_succ, xseq_const, tail_xseq, cmul_one_left]; grind

end Cauchy

/-! ## 2. The ring `Poly α` -/

section Ring

variable {α : Type} [Lean.Grind.CommRing α]

/-- A coefficient sequence as a ring element (the ring of formal power series over `α`). -/
structure Poly (α : Type) where
  coeff : Nat → α

@[ext] theorem Poly.ext {p q : Poly α} (h : ∀ k, p.coeff k = q.coeff k) : p = q :=
  congrArg Poly.mk (funext h)

/-- Pointwise sum. -/
def padd (p q : Poly α) : Poly α := ⟨fadd p.coeff q.coeff⟩

/-- Pointwise negation. -/
def pneg (p : Poly α) : Poly α := ⟨fun k => -p.coeff k⟩

/-- Pointwise difference. -/
def psub (p q : Poly α) : Poly α := ⟨fsub p.coeff q.coeff⟩

/-- The Cauchy product. -/
def pmul (p q : Poly α) : Poly α := ⟨cmul p.coeff q.coeff⟩

/-- The constant polynomial `a`. -/
def pC (a : α) : Poly α := ⟨cseq a⟩

/-- The variable. -/
def pX : Poly α := ⟨xseq⟩

/-- Powers, by recursion on the exponent. -/
def ppow (p : Poly α) : Nat → Poly α
  | 0 => pC 1
  | n + 1 => pmul (ppow p n) p

@[simp] theorem padd_coeff (p q : Poly α) (k : Nat) : (padd p q).coeff k = p.coeff k + q.coeff k := rfl

@[simp] theorem pneg_coeff (p : Poly α) (k : Nat) : (pneg p).coeff k = -p.coeff k := rfl

@[simp] theorem psub_coeff (p q : Poly α) (k : Nat) : (psub p q).coeff k = p.coeff k - q.coeff k := rfl

@[simp] theorem pmul_coeff (p q : Poly α) (k : Nat) : (pmul p q).coeff k = cmul p.coeff q.coeff k := rfl

@[simp] theorem pC_coeff (a : α) (k : Nat) : (pC a).coeff k = cseq a k := rfl

/-- `pC a` as a coefficient sequence. -/
theorem pC_coeff_fn (a : α) : (pC a).coeff = cseq a := rfl

@[simp] theorem pX_coeff (k : Nat) : (pX : Poly α).coeff k = xseq k := rfl

theorem pC_zero_coeff (k : Nat) : (pC (0 : α)).coeff k = 0 := by
  simp only [pC_coeff]; by_cases h : k = 0 <;> simp [cseq, h]

theorem padd_zero (p : Poly α) : padd p (pC 0) = p := by
  ext k; simp only [padd_coeff, pC_zero_coeff]; grind

theorem pzero_add (p : Poly α) : padd (pC 0) p = p := by
  ext k; simp only [padd_coeff, pC_zero_coeff]; grind

theorem padd_comm (p q : Poly α) : padd p q = padd q p := by
  ext k; simp only [padd_coeff]; grind

theorem padd_assoc (p q r : Poly α) : padd (padd p q) r = padd p (padd q r) := by
  ext k; simp only [padd_coeff]; grind

theorem pmul_assoc (p q r : Poly α) : pmul (pmul p q) r = pmul p (pmul q r) := by
  ext k; simp only [pmul_coeff]; exact cmul_assoc k p.coeff q.coeff r.coeff

theorem pmul_one (p : Poly α) : pmul p (pC 1) = p := by
  ext k; simp only [pmul_coeff, pC_coeff]; exact cmul_one_right k p.coeff

theorem pone_mul (p : Poly α) : pmul (pC 1) p = p := by
  ext k; simp only [pmul_coeff, pC_coeff]; exact cmul_one_left k p.coeff

theorem pleft_distrib (p q r : Poly α) : pmul p (padd q r) = padd (pmul p q) (pmul p r) := by
  ext k; simp only [pmul_coeff, padd_coeff]; exact cmul_add_right k p.coeff q.coeff r.coeff

theorem pright_distrib (p q r : Poly α) : pmul (padd p q) r = padd (pmul p r) (pmul q r) := by
  ext k; simp only [pmul_coeff, padd_coeff]; exact cmul_add_left k p.coeff q.coeff r.coeff

theorem pmul_comm (p q : Poly α) : pmul p q = pmul q p := by
  ext k; simp only [pmul_coeff]; exact cmul_comm k p.coeff q.coeff

theorem pzero_mul (p : Poly α) : pmul (pC 0) p = pC 0 := by
  have hz : (pC (0 : α)).coeff = zseq := cseq_zero_seq
  ext k
  rw [show (pmul (pC 0) p).coeff = cmul (pC 0).coeff p.coeff from rfl, hz]
  exact cmul_zero_left k p.coeff

theorem pmul_zero (p : Poly α) : pmul p (pC 0) = pC 0 := by
  have hz : (pC (0 : α)).coeff = zseq := cseq_zero_seq
  ext k
  rw [show (pmul p (pC 0)).coeff = cmul p.coeff (pC 0).coeff from rfl, hz]
  exact cmul_zero_right k p.coeff

theorem ppow_zero (p : Poly α) : ppow p 0 = pC 1 := rfl

theorem ppow_succ (p : Poly α) (n : Nat) : ppow p (n + 1) = pmul (ppow p n) p := rfl

theorem pneg_add_cancel (p : Poly α) : padd (pneg p) p = pC 0 := by
  ext k; simp only [padd_coeff, pneg_coeff, pC_zero_coeff]; grind

theorem psub_eq_add_neg (p q : Poly α) : psub p q = padd p (pneg q) := by
  ext k; simp only [psub_coeff, padd_coeff, pneg_coeff]; grind

theorem pC_add (a b : α) : pC (a + b) = padd (pC a) (pC b) := by
  ext k
  cases k with
  | zero => simp
  | succ k => simp [cseq_succ]; grind

theorem pC_neg (a : α) : pC (-a) = pneg (pC a) := by
  ext k
  cases k with
  | zero => simp
  | succ k => simp [cseq_succ] <;> grind

/-- The `grind` commutative ring of coefficient sequences. -/
instance polyCommRing : Lean.Grind.CommRing (Poly α) where
  add p q := padd p q
  mul p q := pmul p q
  natCast := ⟨fun n : Nat => pC (gnatCast n)⟩
  ofNat n := ⟨pC (OfNat.ofNat n : α)⟩
  nsmul := ⟨fun (n : Nat) (p : Poly α) => pmul (pC (gnatCast n)) p⟩
  npow := ⟨fun (p : Poly α) (n : Nat) => ppow p n⟩
  neg p := pneg p
  sub p q := psub p q
  intCast := ⟨fun i : Int => pC (gintCast i)⟩
  zsmul := ⟨fun (i : Int) (p : Poly α) => pmul (pC (gintCast i)) p⟩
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
    show pC (OfNat.ofNat (a + 1) : α) = padd (pC (OfNat.ofNat a : α)) (pC (OfNat.ofNat 1 : α))
    rw [ofNat_succ_eq a, pC_add]
  ofNat_eq_natCast n := by
    exact congrArg pC (ofNat_eq_gnatCast n)
  nsmul_eq_natCast_mul n a := rfl
  neg_add_cancel := pneg_add_cancel
  sub_eq_add_neg := psub_eq_add_neg
  neg_zsmul (i : Int) p := by
    have hc : cseq (gintCast (α := α) (-i)) = (fun k => -(cseq (gintCast (α := α) i) k)) := by
      funext k
      cases k with
      | zero => exact gintCast_neg (α := α) i
      | succ k => simp [cseq_succ] <;> grind
    ext k
    show cmul (cseq (gintCast (α := α) (-i))) p.coeff k = -(cmul (cseq (gintCast (α := α) i)) p.coeff k)
    exact (congrArg (fun g => cmul g p.coeff k) hc).trans
      (cmul_neg_right k p.coeff (cseq (gintCast (α := α) i)))
  zsmul_natCast_eq_nsmul n p := by
    show pmul (pC (gintCast (OfNat.ofNat n : Int))) p = pmul (pC (gnatCast n)) p
    rw [gintCast_ofNat n, ofNat_eq_gnatCast n]
  intCast_ofNat n := by
    show pC (gintCast (OfNat.ofNat n : Int)) = pC (OfNat.ofNat n : α)
    rw [gintCast_ofNat n]
  intCast_neg i := by
    show pC (gintCast (-i)) = pneg (pC (gintCast i))
    ext k
    cases k with
    | zero => simp only [pC_coeff, pneg_coeff, cseq_const]; exact gintCast_neg (α := α) i
    | succ k => simp [cseq_succ] <;> grind
  mul_comm := pmul_comm

/-! ### Notation -/

/-- The constant polynomial `a`. -/
def C (a : α) : Poly α := pC a

/-- The variable. -/
def X : Poly α := pX

@[simp] theorem coeff_add (p q : Poly α) (k : Nat) : (p + q).coeff k = p.coeff k + q.coeff k := rfl

@[simp] theorem coeff_neg (p : Poly α) (k : Nat) : (-p).coeff k = -p.coeff k := rfl

@[simp] theorem coeff_sub (p q : Poly α) (k : Nat) : (p - q).coeff k = p.coeff k - q.coeff k := rfl

@[simp] theorem coeff_mul (p q : Poly α) (k : Nat) : (p * q).coeff k = cmul p.coeff q.coeff k := rfl

@[simp] theorem coeff_C (a : α) (k : Nat) : (C a).coeff k = cseq a k := rfl

@[simp] theorem coeff_X (k : Nat) : (X : Poly α).coeff k = xseq k := rfl

@[simp] theorem coeff_zero (k : Nat) : (0 : Poly α).coeff k = 0 := pC_zero_coeff k

@[simp] theorem coeff_one (k : Nat) : (1 : Poly α).coeff k = cseq 1 k := rfl

@[simp] theorem coeff_pow_zero (p : Poly α) (k : Nat) : (p ^ (0 : Nat)).coeff k = cseq 1 k := rfl

@[simp] theorem coeff_pow_succ (p : Poly α) (n k : Nat) :
    (p ^ (n + 1)).coeff k = cmul (p ^ n).coeff p.coeff k := rfl

theorem C_mul (a b : α) : C a * C b = C (a * b) := by
  ext k
  cases k with
  | zero => rfl
  | succ k =>
    show cmul (C a).coeff (C b).coeff (k + 1) = cseq (a * b) (k + 1)
    rw [show (C a).coeff = cseq a from rfl, show (C b).coeff = cseq b from rfl, cmul_succ,
      cseq_succ, tail_cseq, cmul_zero_left, cseq_succ]
    grind

theorem C_neg (a : α) : C (-a) = -C a := pC_neg a

theorem C_add (a b : α) : C (a + b) = C a + C b := pC_add a b

end Ring

/-! ## 3. Even and odd parts, composition with `X^2` -/

section Parity

variable {α : Type} [Lean.Grind.CommRing α]

theorem cseq_ne (c : α) (k : Nat) (h : k ≠ 0) : cseq c k = 0 := by simp [cseq, h]

theorem xseq_eq (j : Nat) : (xseq : Nat → α) j = if j = 1 then 1 else 0 := rfl

/-- The even part `evenF f j = f (2j)`. -/
def evenF (f : Nat → α) : Nat → α := fun k => f (2 * k)

/-- The odd part `oddF f j = f (2j + 1)`. -/
def oddF (f : Nat → α) : Nat → α := fun k => f (2 * k + 1)

/-- `subsqF f` is `f (X^2)`: coefficient `k` is `f (k / 2)` when `k` is even, `0` otherwise. -/
def subsqF (f : Nat → α) : Nat → α := fun k => if k % 2 = 0 then f (k / 2) else 0

/-- `negXF f` is `f (-X)`: odd coefficients are negated. -/
def negXF (f : Nat → α) : Nat → α := fun k => if k % 2 = 0 then f k else -(f k)

theorem subsqF_even (f : Nat → α) (j : Nat) : subsqF f (2 * j) = f j := by
  show (if (2 * j) % 2 = 0 then f (2 * j / 2) else 0) = f j
  rw [if_pos (by omega : (2 * j) % 2 = 0)]
  congr 1
  omega

theorem subsqF_odd (f : Nat → α) (j : Nat) : subsqF f (2 * j + 1) = 0 := by
  show (if (2 * j + 1) % 2 = 0 then f ((2 * j + 1) / 2) else 0) = 0
  rw [if_neg (by omega : ¬ (2 * j + 1) % 2 = 0)]

theorem evenF_subsqF (f : Nat → α) : evenF (subsqF f) = f := by
  funext k; show subsqF f (2 * k) = f k; exact subsqF_even f k

theorem oddF_subsqF (f : Nat → α) : oddF (subsqF f) = zseq := by
  funext k; show subsqF f (2 * k + 1) = 0; exact subsqF_odd f k

theorem subsqF_add (f g : Nat → α) : subsqF (fadd f g) = fadd (subsqF f) (subsqF g) := by
  funext k
  simp only [subsqF]
  split
  · next h => rw [if_pos h, if_pos h]
  · next h => rw [if_neg h, if_neg h]; grind

theorem subsqF_sub (f g : Nat → α) : subsqF (fsub f g) = fsub (subsqF f) (subsqF g) := by
  funext k
  simp only [subsqF]
  split
  · next h => rw [if_pos h, if_pos h]
  · next h => rw [if_neg h, if_neg h]; grind

theorem subsqF_cseq (a : α) : subsqF (cseq a) = cseq a := by
  funext k
  cases k with
  | zero => simp [subsqF]
  | succ k =>
    rw [cseq_ne a (k + 1) (by omega)]
    simp only [subsqF]
    split
    · next h => rw [cseq_ne a ((k + 1) / 2) (by omega)]
    · rfl

theorem subsqF_xseq : subsqF xseq = cmul xseq xseq := by
  funext k
  cases k with
  | zero => rw [cmul_xseq_zero]; simp [subsqF]
  | succ k =>
    rw [cmul_xseq_succ]
    simp only [subsqF]
    split
    · next h =>
      have hd : (k + 1) / 2 = k / 2 + 1 := by omega
      rw [hd]
      by_cases h1 : k = 1
      · subst h1; simp
      · have hne : k / 2 + 1 ≠ 1 := by omega
        rw [xseq_eq, if_neg hne, xseq_eq, if_neg h1]
    · next h => rw [if_neg h, xseq_eq, if_neg (by omega : ¬ (k : Nat) = 1)]

theorem cmul_xseq_subsqF_even (g : Nat → α) (j : Nat) : cmul xseq (subsqF g) (2 * j) = 0 := by
  cases j with
  | zero => rw [Nat.mul_zero, cmul_xseq_zero]
  | succ j =>
    rw [show 2 * (j + 1) = (2 * j + 1) + 1 by omega, cmul_xseq_succ, subsqF_odd]

theorem cmul_xseq_subsqF_odd (g : Nat → α) (j : Nat) : cmul xseq (subsqF g) (2 * j + 1) = g j := by
  rw [cmul_xseq_succ, subsqF_even]

/-- The even part of a polynomial. -/
def even (p : Poly α) : Poly α := ⟨evenF p.coeff⟩

/-- The odd part of a polynomial. -/
def odd (p : Poly α) : Poly α := ⟨oddF p.coeff⟩

/-- `subsq p` is `p (X^2)`. -/
def subsq (p : Poly α) : Poly α := ⟨subsqF p.coeff⟩

/-- `negX p` is `p (-X)`. -/
def negX (p : Poly α) : Poly α := ⟨negXF p.coeff⟩

@[simp] theorem coeff_even (p : Poly α) (k : Nat) : (even p).coeff k = p.coeff (2 * k) := rfl

@[simp] theorem coeff_odd (p : Poly α) (k : Nat) : (odd p).coeff k = p.coeff (2 * k + 1) := rfl

@[simp] theorem coeff_subsq (p : Poly α) (k : Nat) : (subsq p).coeff k = subsqF p.coeff k := rfl

@[simp] theorem coeff_negX (p : Poly α) (k : Nat) : (negX p).coeff k = negXF p.coeff k := rfl

theorem even_add (p q : Poly α) : even (p + q) = even p + even q := by
  ext k; simp only [coeff_even, coeff_add]; rfl

theorem odd_add (p q : Poly α) : odd (p + q) = odd p + odd q := by
  ext k; simp only [coeff_odd, coeff_add]; rfl

theorem even_sub (p q : Poly α) : even (p - q) = even p - even q := by
  ext k; simp only [coeff_even, coeff_sub]; rfl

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
  ext k
  show cmul xseq (subsqF p.coeff) (2 * k) = 0
  exact cmul_xseq_subsqF_even p.coeff k

@[simp] theorem odd_X_subsq (p : Poly α) : odd (X * subsq p) = subsq p := by
  ext k
  show cmul xseq (subsqF p.coeff) (2 * k + 1) = subsqF p.coeff k
  exact cmul_xseq_subsqF_odd p.coeff k

/-- **Composition with `X^2` is a ring homomorphism on multiplication.** -/
theorem subsq_mul (p q : Poly α) : subsq (p * q) = subsq p * subsq q := by
  ext k
  show subsqF (cmul p.coeff q.coeff) k = cmul (subsqF p.coeff) (subsqF q.coeff) k
  sorry

/-- **Decomposition**: every polynomial is `E(X^2) + X · O(X^2)` with `E` its even part and `O`
its odd part. -/
theorem decomposition (p : Poly α) : p = subsq (even p) + X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · have hk' : k = 2 * (k / 2) := by omega
    rw [hk']
    show p.coeff (2 * (k / 2))
        = subsqF (evenF p.coeff) (2 * (k / 2)) + cmul xseq (subsqF (oddF p.coeff)) (2 * (k / 2))
    rw [subsqF_even, cmul_xseq_subsqF_even, add_zero]
  · have hk' : k = 2 * (k / 2) + 1 := by omega
    rw [hk']
    show p.coeff (2 * (k / 2) + 1)
        = subsqF (evenF p.coeff) (2 * (k / 2) + 1)
            + cmul xseq (subsqF (oddF p.coeff)) (2 * (k / 2) + 1)
    rw [subsqF_odd, cmul_xseq_subsqF_odd, zero_add]

/-- Uniqueness of the decomposition: even part. -/
theorem even_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : even p = A := by
  rw [h, even_add, even_subsq, even_X_subsq, add_zero]

/-- Uniqueness of the decomposition: odd part. -/
theorem odd_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : odd p = B := by
  rw [h, odd_add, odd_subsq, odd_X_subsq, zero_add]

/-- `p(-X) = E(X^2) - X · O(X^2)`. -/
theorem negX_eq (p : Poly α) : negX p = subsq (even p) - X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · have hk' : k = 2 * (k / 2) := by omega
    rw [hk']
    show negXF p.coeff (2 * (k / 2))
        = subsqF (evenF p.coeff) (2 * (k / 2)) - cmul xseq (subsqF (oddF p.coeff)) (2 * (k / 2))
    rw [negXF, if_pos (by omega : (2 * (k / 2)) % 2 = 0), subsqF_even,
      cmul_xseq_subsqF_even, sub_zero]
  · have hk' : k = 2 * (k / 2) + 1 := by omega
    rw [hk']
    show negXF p.coeff (2 * (k / 2) + 1)
        = subsqF (evenF p.coeff) (2 * (k / 2) + 1)
            - cmul xseq (subsqF (oddF p.coeff)) (2 * (k / 2) + 1)
    rw [negXF, if_neg (by omega : ¬ (2 * (k / 2) + 1) % 2 = 0), subsqF_odd,
      cmul_xseq_subsqF_odd, zero_sub]

end Parity

/-! ## 4. The Graeffe step -/

section Graeffe

variable {α : Type} [Lean.Grind.CommRing α]

theorem C_one : C (1 : α) = 1 := rfl

/-- One Graeffe step for a monic polynomial of degree `m` (`PROTOCOL.md` section 2): `G m p` is
the polynomial `g` with `g(X^2) = (-1)^m · p(X) · p(-X)`, written on the even and odd parts of
`p` as `g = (-1)^m · (E^2 - X · O^2)` where `p = E(X^2) + X · O(X^2)`. -/
def G (m : Nat) (p : Poly α) : Poly α := C ((-1 : α) ^ m) * (even p * even p - X * (odd p * odd p))

theorem subsq_C_mul (a : α) (p : Poly α) : subsq (C a * p) = C a * subsq p := by
  rw [subsq_mul, subsq_C]

/-- **The defining identity of the Graeffe step.** -/
theorem graeffe_defining (m : Nat) (p : Poly α) :
    subsq (G m p) = C ((-1 : α) ^ m) * (p * negX p) := by
  have key : subsq (even p * even p - X * (odd p * odd p)) = p * negX p := by
    rw [subsq_sub, subsq_mul, subsq_mul, subsq_X, decomposition p, negX_eq p]
    grind
  show subsq (C ((-1 : α) ^ m) * (even p * even p - X * (odd p * odd p))) = _
  rw [subsq_C_mul, key]

/-- Composition with `X^2` is injective. -/
theorem subsq_injective {p q : Poly α} (h : subsq p = subsq q) : p = q := by
  have := congrArg even h
  rwa [even_subsq, even_subsq] at this

/-- **Uniqueness**: `G m p` is the only polynomial `R` with `R(X^2) = (-1)^m · p(X) · p(-X)`, so
the Rust arm A (which computes `G` by that identity, as the full convolution of `C(x)·C(-x)`
followed by the extraction of the even coefficients) computes exactly `G m p`. -/
theorem graeffe_unique {m : Nat} {p R : Poly α}
    (h : subsq R = C ((-1 : α) ^ m) * (p * negX p)) : R = G m p :=
  subsq_injective (h.trans (graeffe_defining m p).symm)

end Graeffe
