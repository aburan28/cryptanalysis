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

/-- A finite sum `∑_{i ≤ n} h i`. -/
def sumTo (h : Nat → α) : Nat → α
  | 0 => h 0
  | n + 1 => sumTo h n + h (n + 1)

@[simp] theorem sumTo_succ (h : Nat → α) (n : Nat) : sumTo h (n + 1) = sumTo h n + h (n + 1) := rfl

theorem sumTo_congr : ∀ (n : Nat) (u v : Nat → α), (∀ i, i ≤ n → u i = v i) → sumTo u n = sumTo v n := by
  intro n
  induction n with
  | zero => intro u v h; show u 0 = v 0; exact h 0 (Nat.zero_le 0)
  | succ n ih =>
    intro u v h
    rw [sumTo_succ, sumTo_succ, ih u v (fun i hi => h i (Nat.le_succ_of_le hi)),
      h (n + 1) (Nat.le_refl _)]

theorem sumTo_shift : ∀ (k : Nat) (u : Nat → α),
    sumTo u (k + 1) = u 0 + sumTo (fun i => u (i + 1)) k := by
  intro k
  induction k with
  | zero => intro u; rfl
  | succ k ih => intro u; rw [sumTo_succ, ih]; simp only [sumTo_succ]; grind

theorem sumTo_zero : ∀ (n : Nat) (h : Nat → α), (∀ i, i ≤ n → h i = 0) → sumTo h n = 0 := by
  intro n
  induction n with
  | zero => intro h hh; exact hh 0 (Nat.zero_le 0)
  | succ n ih =>
    intro h hh
    rw [sumTo_succ, ih h (fun i hi => hh i (Nat.le_succ_of_le hi)), hh (n + 1) (Nat.le_refl _)]
    grind

theorem sumTo_even : ∀ (j : Nat) (h : Nat → α), (∀ i, i % 2 = 1 → h i = 0) →
    sumTo h (2 * j) = sumTo (fun i => h (2 * i)) j := by
  intro j
  induction j with
  | zero => intro h _; rfl
  | succ j ih =>
    intro h hod
    rw [show 2 * (j + 1) = 2 * j + 1 + 1 by omega]
    simp only [sumTo_succ]
    rw [hod (2 * j + 1) (by omega), ih h hod, show 2 * j + 2 = 2 * (j + 1) by omega]
    grind

/-- The closed form of the Cauchy product. -/
theorem cmul_closed : ∀ (k : Nat) (f g : Nat → α), cmul f g k = sumTo (fun i => f i * g (k - i)) k := by
  intro k
  induction k with
  | zero => intro f g; rfl
  | succ k ih =>
    intro f g
    rw [cmul_succ, ih (tail f) g, sumTo_shift]
    rw [sumTo_congr k _ _ (fun i _ => by
      show tail f i * g (k - i) = f (i + 1) * g (k + 1 - (i + 1))
      rw [tail_apply, show k + 1 - (i + 1) = k - i from by omega]), Nat.sub_zero]

/-- The even part `evenF f j = f (2j)`. -/
def evenF (f : Nat → α) : Nat → α := fun k => f (2 * k)

/-- The odd part `oddF f j = f (2j + 1)`. -/
def oddF (f : Nat → α) : Nat → α := fun k => f (2 * k + 1)

/-- `subsqF f` is `f (X^2)`: coefficient `k` is `f (k / 2)` when `k` is even, `0` otherwise. -/
def subsqF (f : Nat → α) : Nat → α := fun k => if k % 2 = 0 then f (k / 2) else 0

/-- `negXF f` is `f (-X)`: odd coefficients are negated. -/
def negXF (f : Nat → α) : Nat → α := fun k => if k % 2 = 0 then f k else -(f k)

theorem subsqF_even' (f : Nat → α) (k : Nat) (h : k % 2 = 0) : subsqF f k = f (k / 2) := by
  show (if k % 2 = 0 then f (k / 2) else 0) = f (k / 2)
  rw [if_pos h]

theorem subsqF_odd' (f : Nat → α) (k : Nat) (h : ¬ k % 2 = 0) : subsqF f k = 0 := by
  show (if k % 2 = 0 then f (k / 2) else 0) = 0
  rw [if_neg h]

theorem subsqF_even (f : Nat → α) (j : Nat) : subsqF f (2 * j) = f j := by
  rw [subsqF_even' f (2 * j) (by omega)]; congr 1; omega

theorem subsqF_odd (f : Nat → α) (j : Nat) : subsqF f (2 * j + 1) = 0 :=
  subsqF_odd' f (2 * j + 1) (by omega)

theorem subsqF_zero (f : Nat → α) : subsqF f 0 = f 0 := subsqF_even' f 0 (by omega)

theorem evenF_subsqF (f : Nat → α) : evenF (subsqF f) = f := by
  funext k; show subsqF f (2 * k) = f k; exact subsqF_even f k

theorem oddF_subsqF (f : Nat → α) : oddF (subsqF f) = zseq := by
  funext k; show subsqF f (2 * k + 1) = 0; exact subsqF_odd f k

theorem subsqF_add (f g : Nat → α) : subsqF (fadd f g) = fadd (subsqF f) (subsqF g) := by
  funext k
  show (if k % 2 = 0 then f (k / 2) + g (k / 2) else 0)
      = (if k % 2 = 0 then f (k / 2) else 0) + (if k % 2 = 0 then g (k / 2) else 0)
  by_cases h : k % 2 = 0
  · simp only [if_pos h]
  · simp only [if_neg h]; grind

theorem subsqF_sub (f g : Nat → α) : subsqF (fsub f g) = fsub (subsqF f) (subsqF g) := by
  funext k
  show (if k % 2 = 0 then f (k / 2) - g (k / 2) else 0)
      = (if k % 2 = 0 then f (k / 2) else 0) - (if k % 2 = 0 then g (k / 2) else 0)
  by_cases h : k % 2 = 0
  · simp only [if_pos h]
  · simp only [if_neg h]; grind

theorem subsqF_cseq (a : α) : subsqF (cseq a) = cseq a := by
  funext k
  cases k with
  | zero => rw [subsqF_zero (cseq a), cseq_const a]
  | succ k =>
    rw [cseq_ne a (k + 1) (by omega)]
    by_cases hk : (k + 1) % 2 = 0
    · rw [subsqF_even' (cseq a) (k + 1) hk, cseq_ne a ((k + 1) / 2) (by omega)]
    · rw [subsqF_odd' (cseq a) (k + 1) hk]

theorem subsqF_xseq : subsqF (xseq : Nat → α) = cmul xseq xseq := by
  funext k
  cases k with
  | zero => rw [subsqF_zero xseq, xseq_const (α := α), cmul_xseq_zero xseq]
  | succ k =>
    rw [cmul_xseq_succ xseq k]
    by_cases hk : (k + 1) % 2 = 0
    · rw [subsqF_even' xseq (k + 1) hk, xseq_eq, xseq_eq]
      have hd : (k + 1) / 2 = k / 2 + 1 := by omega
      rw [hd]
      by_cases h1 : k = 1
      · subst h1; simp
      · have hne : k / 2 + 1 ≠ 1 := by omega
        rw [if_neg hne, if_neg h1]
    · rw [subsqF_odd' xseq (k + 1) hk, xseq_eq, if_neg (by omega : ¬ (k : Nat) = 1)]

theorem cmul_xseq_subsqF_even (g : Nat → α) (j : Nat) : cmul xseq (subsqF g) (2 * j) = 0 := by
  cases j with
  | zero => rw [Nat.mul_zero, cmul_xseq_zero (subsqF g)]
  | succ j =>
    rw [show 2 * (j + 1) = (2 * j + 1) + 1 by omega, cmul_xseq_succ (subsqF g) (2 * j + 1),
      subsqF_odd g j]

theorem cmul_xseq_subsqF_odd (g : Nat → α) (j : Nat) : cmul xseq (subsqF g) (2 * j + 1) = g j := by
  rw [cmul_xseq_succ (subsqF g) (2 * j), subsqF_even g j]

/-- **Composition with `X^2` is a ring homomorphism on multiplication** (coefficient level). -/
theorem subsqF_cmul (f g : Nat → α) : subsqF (cmul f g) = cmul (subsqF f) (subsqF g) := by
  funext k
  by_cases hk : k % 2 = 0
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j := ⟨k / 2, by omega⟩
    have hcong : ∀ i, i ≤ j → subsqF f (2 * i) * subsqF g (2 * j - 2 * i) = f i * g (j - i) := by
      intro i _
      rw [subsqF_even' f (2 * i) (by omega), subsqF_even' g (2 * j - 2 * i) (by omega)]
      congr 2 <;> omega
    show (if (2 * j) % 2 = 0 then cmul f g (2 * j / 2) else 0)
        = cmul (subsqF f) (subsqF g) (2 * j)
    have hj : 2 * j / 2 = j := by omega
    rw [if_pos (by omega : (2 * j) % 2 = 0), hj, cmul_closed, cmul_closed,
      sumTo_even j (fun i => subsqF f i * subsqF g (2 * j - i)) (fun i hi => by
        rw [subsqF_odd' f i (by omega)]; grind),
      sumTo_congr j _ _ hcong]
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j + 1 := ⟨k / 2, by omega⟩
    show (if (2 * j + 1) % 2 = 0 then cmul f g ((2 * j + 1) / 2) else 0)
        = cmul (subsqF f) (subsqF g) (2 * j + 1)
    rw [if_neg (by omega : ¬ (2 * j + 1) % 2 = 0), cmul_closed]
    refine Eq.symm (sumTo_zero _ _ ?_)
    intro i hi
    by_cases hi2 : i % 2 = 0
    · rw [subsqF_odd' g (2 * j + 1 - i) (by omega)]; grind
    · rw [subsqF_odd' f i hi2]; grind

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
  ext k; simp only [coeff_even, coeff_add]

theorem odd_add (p q : Poly α) : odd (p + q) = odd p + odd q := by
  ext k; simp only [coeff_odd, coeff_add]

theorem even_sub (p q : Poly α) : even (p - q) = even p - even q := by
  ext k; simp only [coeff_even, coeff_sub]

theorem subsq_add (p q : Poly α) : subsq (p + q) = subsq p + subsq q := by
  ext k
  show subsqF (p + q).coeff k = subsqF p.coeff k + subsqF q.coeff k
  exact congrFun (subsqF_add p.coeff q.coeff) k

theorem subsq_sub (p q : Poly α) : subsq (p - q) = subsq p - subsq q := by
  ext k
  show subsqF (p - q).coeff k = subsqF p.coeff k - subsqF q.coeff k
  exact congrFun (subsqF_sub p.coeff q.coeff) k

@[simp] theorem subsq_C (a : α) : subsq (C a) = C a := by
  ext k
  show subsqF (cseq a) k = cseq a k
  exact congrFun (subsqF_cseq a) k

@[simp] theorem subsq_X : subsq (X : Poly α) = X * X := by
  ext k
  show subsqF xseq k = cmul xseq xseq k
  exact congrFun subsqF_xseq k

@[simp] theorem even_subsq (p : Poly α) : even (subsq p) = p := by
  ext k
  show subsqF p.coeff (2 * k) = p.coeff k
  exact subsqF_even p.coeff k

@[simp] theorem odd_subsq (p : Poly α) : odd (subsq p) = 0 := by
  ext k
  simp only [coeff_odd, coeff_subsq, coeff_zero (α := α)]
  exact subsqF_odd p.coeff k

@[simp] theorem even_X_subsq (p : Poly α) : even (X * subsq p) = 0 := by
  ext k
  show cmul xseq (subsqF p.coeff) (2 * k) = Poly.coeff (pC (0 : α)) k
  rw [pC_zero_coeff]
  exact cmul_xseq_subsqF_even p.coeff k

@[simp] theorem odd_X_subsq (p : Poly α) : odd (X * subsq p) = p := by
  ext k
  show cmul xseq (subsqF p.coeff) (2 * k + 1) = p.coeff k
  exact cmul_xseq_subsqF_odd p.coeff k

/-- **Composition with `X^2` is a ring homomorphism on multiplication.** -/
theorem subsq_mul (p q : Poly α) : subsq (p * q) = subsq p * subsq q := by
  ext k
  show subsqF (cmul p.coeff q.coeff) k = cmul (subsqF p.coeff) (subsqF q.coeff) k
  exact congrFun (subsqF_cmul p.coeff q.coeff) k

/-- **Decomposition**: every polynomial is `E(X^2) + X · O(X^2)` with `E` its even part and `O`
its odd part. -/
theorem decomposition (p : Poly α) : p = subsq (even p) + X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j := ⟨k / 2, by omega⟩
    show p.coeff (2 * j) = subsqF (evenF p.coeff) (2 * j) + cmul xseq (subsqF (oddF p.coeff)) (2 * j)
    rw [subsqF_even, cmul_xseq_subsqF_even]
    simp only [evenF]
    grind
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j + 1 := ⟨k / 2, by omega⟩
    show p.coeff (2 * j + 1)
        = subsqF (evenF p.coeff) (2 * j + 1) + cmul xseq (subsqF (oddF p.coeff)) (2 * j + 1)
    rw [subsqF_odd, cmul_xseq_subsqF_odd]
    simp only [oddF]
    grind

/-- Uniqueness of the decomposition: even part. -/
theorem even_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : even p = A := by
  rw [h, even_add, even_subsq, even_X_subsq]; grind

/-- Uniqueness of the decomposition: odd part. -/
theorem odd_eq_of_decomposition {p A B : Poly α} (h : p = subsq A + X * subsq B) : odd p = B := by
  rw [h, odd_add, odd_subsq, odd_X_subsq]; grind

/-- `p(-X) = E(X^2) - X · O(X^2)`. -/
theorem negX_eq (p : Poly α) : negX p = subsq (even p) - X * subsq (odd p) := by
  ext k
  by_cases hk : k % 2 = 0
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j := ⟨k / 2, by omega⟩
    show negXF p.coeff (2 * j)
        = subsqF (evenF p.coeff) (2 * j) - cmul xseq (subsqF (oddF p.coeff)) (2 * j)
    rw [negXF, if_pos (by omega : (2 * j) % 2 = 0), subsqF_even, cmul_xseq_subsqF_even]
    simp only [evenF]
    grind
  · obtain ⟨j, rfl⟩ : ∃ j, k = 2 * j + 1 := ⟨k / 2, by omega⟩
    show negXF p.coeff (2 * j + 1)
        = subsqF (evenF p.coeff) (2 * j + 1) - cmul xseq (subsqF (oddF p.coeff)) (2 * j + 1)
    rw [negXF, if_neg (by omega : ¬ (2 * j + 1) % 2 = 0), subsqF_odd, cmul_xseq_subsqF_odd]
    simp only [oddF]
    grind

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
  rw [subsq_mul, subsq_C (α := α)]

/-- **The defining identity of the Graeffe step.** -/
theorem graeffe_defining (m : Nat) (p : Poly α) :
    subsq (G m p) = C ((-1 : α) ^ m) * (p * negX p) := by
  have hdec : p = subsq (even p) + X * subsq (odd p) := decomposition p
  have hneg : negX p = subsq (even p) - X * subsq (odd p) := negX_eq p
  have key : subsq (even p * even p - X * (odd p * odd p)) = p * negX p := by
    have h2 : ∀ E O : Poly α, subsq E * subsq E - X * X * (subsq O * subsq O)
        = (subsq E + X * subsq O) * (subsq E - X * subsq O) := by intro E O; grind
    simp only [subsq_sub, subsq_mul, subsq_X (α := α)]
    rw [h2, ← hdec, hneg]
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

/-! ## 5. The step lemma and the iteration -/

section Step

variable {α : Type} [Lean.Grind.CommRing α]

theorem pow_one' (a : α) : a ^ 1 = a := by
  have h1 : (1 : Nat) = 0 + 1 := rfl
  rw [h1, Lean.Grind.Semiring.pow_succ, Lean.Grind.Semiring.pow_zero]; grind

theorem pow_add' {α : Type} [Lean.Grind.CommRing α] (m : Nat) :
    ∀ (n : Nat) (a : α), a ^ (m + n) = a ^ m * a ^ n := by
  intro n
  induction n with
  | zero => intro a; rw [Nat.add_zero, Lean.Grind.Semiring.pow_zero]; grind
  | succ n ih =>
    intro a
    rw [Nat.add_succ, Lean.Grind.Semiring.pow_succ, ih, Lean.Grind.Semiring.pow_succ]; grind

theorem pow_two_sq (a : α) : a ^ 2 = a * a := by
  have h2 : (2 : Nat) = 1 + 1 := rfl
  rw [h2, pow_add', pow_one']

theorem pow_two_pow_succ (t : Nat) (r : α) : r ^ (2 ^ (t + 1)) = r ^ (2 ^ t) * r ^ (2 ^ t) := by
  have h2 : 2 ^ (t + 1) = 2 ^ t + 2 ^ t := by
    have hs : 2 ^ (t + 1) = 2 ^ t * 2 := by
      have ht : t + 1 = Nat.succ t := rfl
      rw [ht, Nat.pow_succ]
    rw [hs, Nat.mul_two]
  rw [h2, pow_add']

/-- The linear factor `X - C r`. -/
def L (r : α) : Poly α := X - C r

/-- The monic polynomial with the given roots (with multiplicity, in list order). -/
def prodRoots : List α → Poly α
  | [] => 1
  | r :: rs => L r * prodRoots rs

theorem even_one : even (1 : Poly α) = 1 := by
  ext k
  simp only [coeff_even, coeff_one]
  cases k with
  | zero => rw [Nat.mul_zero]
  | succ k =>
    rw [cseq_ne (OfNat.ofNat 1 : α) (2 * (k + 1)) (by omega), cseq_ne _ (k + 1) (by omega)]

theorem odd_one : odd (1 : Poly α) = 0 := by
  ext k
  simp only [coeff_odd, coeff_one, coeff_zero]
  exact cseq_ne (OfNat.ofNat 1 : α) (2 * k + 1) (by omega)

/-- **The step lemma**: one more linear factor, for every `p`, `r` and sign index `m`. -/
theorem graeffe_step (m : Nat) (p : Poly α) (r : α) :
    G (m + 1) (p * L r) = G m p * L (r ^ 2) := by
  have hC : C (-r) = -C r := C_neg r
  have hC2 : C (r ^ 2) = C r * C r := by rw [pow_two_sq]; exact (C_mul r r).symm
  have step1 : p * (X - C r) = (subsq (even p) + X * subsq (odd p)) * (X - C r) :=
    congrArg (fun q : Poly α => q * (X - C r)) (decomposition p)
  have hq : p * (X - C r) = subsq (C (-r) * even p + X * odd p) + X * subsq (even p - C r * odd p) := by
    rw [step1]
    simp only [subsq_add, subsq_sub, subsq_C, subsq_mul, subsq_X (α := α)]
    rw [C_neg]
    grind
  have he : even (p * (X - C r)) = C (-r) * even p + X * odd p := even_eq_of_decomposition hq
  have ho : odd (p * (X - C r)) = even p - C r * odd p := odd_eq_of_decomposition hq
  show C ((-1 : α) ^ (m + 1)) * (even (p * (X - C r)) * even (p * (X - C r))
        - X * (odd (p * (X - C r)) * odd (p * (X - C r))))
      = (C ((-1 : α) ^ m) * (even p * even p - X * (odd p * odd p))) * (X - C (r ^ 2))
  rw [he, ho, hC2, hC]
  have hs : C ((-1 : α) ^ (m + 1)) = -(C ((-1 : α) ^ m)) := by
    rw [Lean.Grind.Semiring.pow_succ, ← C_mul, C_neg, C_one]
    grind
  rw [hs]
  grind

/-- **One Graeffe step squares every root.** -/
theorem graeffe_one_step (rs : List α) :
    G rs.length (prodRoots rs) = prodRoots (rs.map (fun r => r ^ 2)) := by
  induction rs with
  | nil =>
    show C ((-1 : α) ^ 0) * (even 1 * even 1 - X * (odd 1 * odd 1)) = 1
    rw [Lean.Grind.Semiring.pow_zero, even_one, odd_one, C_one]
    grind
  | cons r rs ih =>
    show G (rs.length + 1) (L r * prodRoots rs) = L (r ^ 2) * prodRoots (rs.map (fun r => r ^ 2))
    rw [← ih, Lean.Grind.CommSemiring.mul_comm (L r) (prodRoots rs),
      graeffe_step rs.length (prodRoots rs) r]
    exact Lean.Grind.CommSemiring.mul_comm _ _

/-- The `t`-fold iteration of the Graeffe step with the sign index `m` fixed: what arm A of the
Rust crate computes (`t` steps on a monic polynomial of degree `m`). -/
def iterG (m : Nat) : Nat → Poly α → Poly α
  | 0, p => p
  | t + 1, p => G m (iterG m t p)

/-- **The Graeffe iteration identity.** After `t` steps with the sign of degree `m = |ρs|`, the
monic polynomial `∏ (X - ρᵢ)` has become `∏ (X - ρᵢ^(2^t))`, in every commutative ring, with the
roots listed with multiplicity. -/
theorem graeffe_iterate_prodRoots (t : Nat) (rs : List α) :
    iterG rs.length t (prodRoots rs) = prodRoots (rs.map (fun r => r ^ (2 ^ t))) := by
  induction t with
  | zero =>
    have h : (fun r => r ^ (2 ^ (0 : Nat))) = (fun r : α => r) := by
      funext r; rw [Nat.pow_zero]; exact pow_one' r
    show prodRoots rs = _
    rw [h]
    induction rs with
    | nil => rfl
    | cons r rs ih => simp [ih]
  | succ t ih =>
    have h1 : iterG rs.length (t + 1) (prodRoots rs)
        = G rs.length (iterG rs.length t (prodRoots rs)) := rfl
    rw [h1, ih]
    have hl : (rs.map (fun r => r ^ (2 ^ t))).length = rs.length := by simp
    rw [← hl, graeffe_one_step, List.map_map]
    apply congrArg prodRoots
    apply List.map_congr_left
    intro r _
    show (r ^ 2 ^ t) ^ 2 = r ^ 2 ^ (t + 1)
    rw [pow_two_sq, pow_two_pow_succ t r]

end Step

/-! ## 6. Evaluation and the membership equivalence over a field -/

section Eval

variable {α : Type} [Lean.Grind.CommRing α]

/-- `horner n f s = ∑_{k < n} f k * s^k`. -/
def horner : Nat → (Nat → α) → α → α
  | 0, _, _ => 0
  | n + 1, f, s => f 0 + s * horner n (tail f) s

/-- `f` vanishes from index `d` on. -/
def vanishes (f : Nat → α) (d : Nat) : Prop := ∀ k, d ≤ k → f k = 0

@[simp] theorem horner_zero (f : Nat → α) (s : α) : horner 0 f s = 0 := rfl

@[simp] theorem horner_succ (n : Nat) (f : Nat → α) (s : α) :
    horner (n + 1) f s = f 0 + s * horner n (tail f) s := rfl

theorem horner_zseq : ∀ (n : Nat) (s : α), horner n zseq s = 0 := by
  intro n
  induction n with
  | zero => intro s; rfl
  | succ n ih => intro s; simp only [horner_succ, zseq_apply, tail_zseq, ih]; grind

theorem horner_fadd : ∀ (n : Nat) (f g : Nat → α) (s : α),
    horner n (fadd f g) s = horner n f s + horner n g s := by
  intro n
  induction n with
  | zero => intro f g s; simp <;> grind
  | succ n ih => intro f g s; simp only [horner_succ, fadd_apply, tail_fadd, ih]; grind

theorem horner_fscale (c : α) : ∀ (n : Nat) (f : Nat → α) (s : α),
    horner n (fscale c f) s = c * horner n f s := by
  intro n
  induction n with
  | zero => intro f s; simp <;> grind
  | succ n ih => intro f s; simp only [horner_succ, fscale_apply, tail_fscale, ih]; grind

theorem vanishes_cmul : ∀ (d : Nat) (f g : Nat → α) (e : Nat), vanishes f d → vanishes g e →
    ∀ k, d + e ≤ k + 1 → cmul f g k = 0 := by
  intro d
  induction d with
  | zero =>
    intro f g e hf he k hk
    have hz : f = zseq := funext fun j => hf j (Nat.zero_le j)
    rw [hz, cmul_zero_left]
  | succ d ih =>
    intro f g e hf he k hk
    cases k with
    | zero =>
      have he0 : e = 0 := by omega
      subst he0
      have h0 : g 0 = 0 := he 0 (Nat.zero_le 0)
      show f 0 * g 0 = 0
      rw [h0]; grind
    | succ k =>
      show f 0 * g (k + 1) + cmul (tail f) g k = 0
      rw [he (k + 1) (by omega), ih (tail f) g e (fun j hj => hf (j + 1) (by omega)) he k (by omega)]
      grind

/-- One more Horner block when the sequence already vanishes. -/
theorem horner_ext : ∀ (n : Nat) (f : Nat → α) (s : α),
    vanishes f n → horner (n + 1) f s = horner n f s := by
  intro n
  induction n with
  | zero =>
    intro f s h
    have hz : f = zseq := funext fun j => h j (Nat.zero_le j)
    rw [hz]
    exact horner_zseq 1 s
  | succ n ih =>
    intro f s h
    rw [horner_succ (n + 1) f s, horner_succ n f s, ih (tail f) s (fun j hj => h (j + 1) (by omega))]

theorem horner_bound : ∀ (n d : Nat) (f : Nat → α) (s : α), vanishes f d → d ≤ n →
    horner n f s = horner d f s := by
  intro n
  induction n with
  | zero =>
    intro d f s _ h
    have hd : d = 0 := by omega
    subst hd
    rfl
  | succ n ih =>
    intro d f s hv hd
    by_cases h : d = n + 1
    · subst h; rfl
    · by_cases hd0 : d = 0
      · subst hd0
        have hz : f = zseq := funext fun j => hv j (Nat.zero_le j)
        rw [hz, horner_zseq, horner_zseq]
      · obtain ⟨d', rfl⟩ : ∃ d', d = d' + 1 := ⟨d - 1, by omega⟩
        rw [horner_succ n f s, horner_succ d' f s,
          ih d' (tail f) s (fun j hj => hv (j + 1) (by omega)) (by omega)]

theorem horner_succ' (n : Nat) (g : Nat → α) (s : α) (h : vanishes g n) :
    horner n g s = g 0 + s * horner n (tail g) s :=
  (horner_ext n g s h).symm.trans (horner_succ n g s)

/-- **Horner evaluation is multiplicative** on sequences that vanish soon enough for the bound. -/
theorem horner_cmul : ∀ (d : Nat) (f g : Nat → α) (e n : Nat) (s : α), vanishes f d → vanishes g e →
    d + e ≤ n + 1 → horner n (cmul f g) s = horner n f s * horner n g s := by
  intro d
  induction d with
  | zero =>
    intro f g e n s hf he _
    have hz : f = zseq := funext fun j => hf j (Nat.zero_le j)
    have hzz : cmul zseq g = zseq := funext fun k => cmul_zero_left k g
    rw [hz, hzz, horner_zseq]; grind
  | succ d ih =>
    intro f g e n s hf he hn
    cases n with
    | zero => simp <;> grind
    | succ n =>
      rw [horner_succ n (cmul f g) s, tail_cmul f g,
        horner_fadd n (fscale (f 0) (tail g)) (cmul (tail f) g) s, horner_fscale (f 0) n (tail g) s]
      by_cases hd : d = 0
      · have hz : tail f = zseq := by
          funext j
          exact hf (j + 1) (by omega)
        have hzz : cmul zseq g = zseq := funext fun k => cmul_zero_left k g
        rw [horner_succ n f s, horner_succ n g s, hz, hzz, horner_zseq, cmul_zero f g]
        grind
      · have hen : vanishes g n := fun j hj => he j (by omega)
        rw [ih (tail f) g e n s (fun j hj => hf (j + 1) (by omega)) he (by omega),
          horner_succ n f s, horner_succ n g s, horner_succ' n g s hen, cmul_zero f g]
        grind

/-- Evaluation of the first `n` coefficients at `s` (exact once the polynomial vanishes from
`n` on). -/
def evalP (n : Nat) (p : Poly α) (s : α) : α := horner n p.coeff s

/-- `p` vanishes from coefficient `d` on (has degree below `d`). -/
def Vanishes (p : Poly α) (d : Nat) : Prop := vanishes p.coeff d

theorem evalP_mul {p q : Poly α} {d e n : Nat} (hp : Vanishes p d) (hq : Vanishes q e)
    (h : d + e ≤ n + 1) (s : α) : evalP n (p * q) s = evalP n p s * evalP n q s :=
  horner_cmul d p.coeff q.coeff e n s hp hq h

theorem evalP_bound {p : Poly α} {d n : Nat} (hp : Vanishes p d) (h : d ≤ n) (s : α) :
    evalP n p s = evalP d p s := horner_bound n d p.coeff s hp h

theorem vanishes_X_sub_C (r : α) : Vanishes (X - C r) 2 := by
  intro k hk
  show xseq k - cseq r k = 0
  rw [xseq_eq, if_neg (by omega : ¬ (k : Nat) = 1), cseq_ne r k (by omega)]
  grind

theorem vanishes_one : Vanishes (1 : Poly α) 1 := by
  intro k hk
  show cseq (OfNat.ofNat 1 : α) k = 0
  exact cseq_ne _ k (by omega)

/-- The sharp degree bound for a product: below `d + e - 1`. -/
theorem vanishes_mul {p q : Poly α} {d e : Nat} (hd : 0 < d) (hp : Vanishes p d)
    (hq : Vanishes q e) : Vanishes (p * q) (d + e - 1) := by
  intro k hk
  show cmul p.coeff q.coeff k = 0
  exact vanishes_cmul d p.coeff q.coeff e hp hq k (by omega)

theorem vanishes_pow_lin (m : Nat) (r : α) : Vanishes ((X - C r) ^ (m + 1)) (m + 2) := by
  induction m with
  | zero =>
    intro k hk
    show cmul (cseq (OfNat.ofNat 1 : α)) (X - C r).coeff k = 0
    rw [cmul_one_left]
    exact vanishes_X_sub_C r k (by omega)
  | succ m ih =>
    have h : (X - C r) ^ (m + 1 + 1) = (X - C r) ^ (m + 1) * (X - C r) :=
      Lean.Grind.Semiring.pow_succ _ _
    rw [h]
    have hm := vanishes_mul (by omega : 0 < m + 2) ih (vanishes_X_sub_C r)
    intro k hk
    exact hm k (by omega)

theorem vanishes_prodRoots (rs : List α) : Vanishes (prodRoots rs) (rs.length + 1) := by
  induction rs with
  | nil => exact vanishes_one
  | cons r rs ih =>
    have hm := vanishes_mul (by omega : 0 < 2) (vanishes_X_sub_C r) ih
    intro k hk
    have hl : (r :: rs).length = rs.length + 1 := rfl
    exact hm k (by omega)

theorem evalP_ext {p : Poly α} {n : Nat} (hp : Vanishes p n) (s : α) :
    evalP (n + 1) p s = evalP n p s := horner_ext n p.coeff s hp

theorem evalP_lin (n : Nat) (r s : α) : evalP (n + 2) (X - C r) s = s - r := by
  show horner (n + 2) (fsub xseq (cseq r)) s = s - r
  rw [show horner (n + 2) (fsub xseq (cseq r)) s
      = fsub xseq (cseq r) 0 + s * horner (n + 1) (tail (fsub xseq (cseq r))) s from
    horner_succ (n + 1) (fsub xseq (cseq r)) s, horner_succ n (tail (fsub xseq (cseq r))) s]
  simp only [fsub_apply, xseq_const (α := α), cseq_const r, cseq_const (OfNat.ofNat 1 : α), zseq_apply,
    tail_fsub, tail_xseq (α := α), tail_cseq, tail_zseq (α := α)]
  have hzz : fsub (zseq : Nat → α) zseq = zseq := by
    funext k; simp only [fsub_apply, zseq_apply]; grind
  rw [hzz, horner_zseq]
  grind

theorem evalP_two_one (s : α) : evalP 2 (1 : Poly α) s = 1 := by
  show horner 2 (cseq (OfNat.ofNat 1 : α)) s = 1
  rw [show (2 : Nat) = 1 + 1 from rfl, horner_succ, horner_succ]
  simp only [cseq_const, cseq_succ, tail_cseq, zseq_apply, horner_zero]
  grind

theorem prodRoots_replicate (m : Nat) (c : α) : prodRoots (List.replicate m c) = (X - C c) ^ m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [List.replicate_succ]
    show L c * prodRoots (List.replicate m c) = (X - C c) ^ (m + 1)
    rw [ih, Lean.Grind.Semiring.pow_succ]
    exact Lean.Grind.CommSemiring.mul_comm _ _

/-- What core Lean can say about a field: a commutative ring (for `grind`) in which `1 ≠ 0` and
every nonzero element is a unit. `F_p` satisfies this; that fact is ordinary mathematics and is not
formalised here (core Lean has no `ZMod`). -/
class FieldLike (α : Type) [Lean.Grind.CommRing α] : Prop where
  one_ne_zero : (1 : α) ≠ 0
  exists_inv : ∀ a : α, a ≠ 0 → ∃ b : α, a * b = 1

theorem mul_eq_zero' [FieldLike α] {a b : α} (h : a * b = 0) : a = 0 ∨ b = 0 := by
  by_cases ha : a = 0
  · exact Or.inl ha
  · obtain ⟨u, hu⟩ := FieldLike.exists_inv a ha
    refine Or.inr ?_
    calc b = 1 * b := (Lean.Grind.Semiring.one_mul b).symm
      _ = (u * a) * b := by rw [Lean.Grind.CommSemiring.mul_comm u a, hu]
      _ = u * (a * b) := by grind
      _ = u * 0 := by rw [h]
      _ = 0 := Lean.Grind.Semiring.mul_zero u

theorem pow_eq_zero' [FieldLike α] : ∀ (n : Nat) (a : α), a ^ n = 0 → a = 0 := by
  intro n
  induction n with
  | zero => intro a h; rw [Lean.Grind.Semiring.pow_zero] at h; exact absurd h FieldLike.one_ne_zero
  | succ n ih =>
    intro a h
    rw [Lean.Grind.Semiring.pow_succ] at h
    rcases mul_eq_zero' h with h0 | h0
    · exact ih a h0
    · exact h0

/-- A product of linear factors evaluates to `0` at each of its roots. -/
theorem evalP_prodRoots_eq_zero_of_mem [FieldLike α] : ∀ (rs : List α) (s : α), s ∈ rs →
    evalP (rs.length + 1) (prodRoots rs) s = 0 := by
  intro rs
  induction rs with
  | nil => intro s h; cases h
  | cons r rs ih =>
    intro s h
    have hmul : evalP (rs.length + 1 + 1) (X - C r) s * evalP (rs.length + 1 + 1) (prodRoots rs) s
        = 0 := by
      rcases List.mem_cons.mp h with hsr | hs
      · rw [show evalP (rs.length + 1 + 1) (X - C r) s = s - r from evalP_lin rs.length r s,
          show s - r = (0 : α) from by rw [hsr]; grind, Lean.Grind.Semiring.zero_mul]
      · rw [evalP_bound (vanishes_prodRoots rs) (by omega), ih s hs,
          Lean.Grind.Semiring.mul_zero]
    rw [List.length_cons]
    have hp : prodRoots (r :: rs) = (X - C r) * prodRoots rs := by simp only [prodRoots, L]
    rw [hp]
    exact (evalP_mul (vanishes_X_sub_C r) (vanishes_prodRoots rs) (n := rs.length + 1 + 1) (by omega) s).trans hmul

theorem evalP_pow_lin (m : Nat) (c s : α) :
    evalP (m + 2) ((X - C c) ^ (m + 1)) s = (s - c) ^ (m + 1) := by
  induction m with
  | zero =>
    have h1 : (X - C c) ^ (0 + 1) = (1 : Poly α) * (X - C c) := by
      rw [Lean.Grind.Semiring.pow_succ, Lean.Grind.Semiring.pow_zero]
    rw [h1, evalP_mul (vanishes_one (α := α)) (vanishes_X_sub_C c) (n := 2) (by omega), evalP_lin 0 c s,
      evalP_two_one, Lean.Grind.Semiring.pow_succ, Lean.Grind.Semiring.pow_zero] <;> grind
  | succ m ih =>
    have h : (X - C c) ^ (m + 1 + 1) = (X - C c) ^ (m + 1) * (X - C c) :=
      Lean.Grind.Semiring.pow_succ _ _
    rw [h]
    show evalP (m + 1 + 2) ((X - C c) ^ (m + 1) * (X - C c)) s = (s - c) ^ (m + 1 + 1)
    rw [evalP_mul (vanishes_pow_lin m c) (vanishes_X_sub_C c) (n := m + 1 + 2) (by omega),
      evalP_lin (m + 1) c s, show m + 1 + 2 = (m + 2) + 1 from by omega,
      evalP_ext (vanishes_pow_lin m c) s, ih, Lean.Grind.Semiring.pow_succ (s - c) (m + 1)]

theorem prodRoots_map_const (g : α → α) (c : α) : ∀ (rs : List α), (∀ r ∈ rs, g r = c) →
    prodRoots (rs.map g) = ((X - C c) : Poly α) ^ rs.length := by
  intro rs
  induction rs with
  | nil => intro _; rfl
  | cons r rs ih =>
    intro h
    show L (g r) * prodRoots (rs.map g) = (X - C c) ^ (rs.length + 1)
    rw [h r (List.mem_cons_self), ih (fun r' hr' => h r' (List.mem_cons_of_mem _ hr')),
      Lean.Grind.Semiring.pow_succ]
    exact Lean.Grind.CommSemiring.mul_comm _ _

/-- **The membership equivalence over a field.** For the monic polynomial `C = ∏ (X - ρᵢ)` (roots
listed with multiplicity; for squarefree `C` they are its roots), `t` Graeffe steps with the sign
of degree `m = |ρs|` return `(X - c)^m` if and only if every `ρᵢ` maps to `c` under `x ↦ x^(2^t)`.
No squarefreeness is needed: the Graeffe test accepts repeated roots inside `V`, which is the
registered gap P2 of `PROTOCOL.md`. -/
theorem graeffe_membership_iff [FieldLike α] (t : Nat) (rs : List α) (c : α) :
    iterG rs.length t (prodRoots rs) = (X - C c) ^ rs.length ↔ ∀ r ∈ rs, r ^ (2 ^ t) = c := by
  rw [graeffe_iterate_prodRoots]
  constructor
  · intro h r hr
    have hmem : r ^ (2 ^ t) ∈ rs.map (fun r => r ^ (2 ^ t)) := List.mem_map.mpr ⟨r, hr, rfl⟩
    have hl : (rs.map (fun r => r ^ (2 ^ t))).length = rs.length := by simp
    have hE : prodRoots (List.replicate rs.length c)
        = prodRoots (rs.map (fun r => r ^ (2 ^ t))) := by
      rw [prodRoots_replicate, ← h]
    have h0 : evalP (rs.length + 1) (prodRoots (List.replicate rs.length c)) (r ^ (2 ^ t)) = 0 := by
      rw [hE, ← hl]
      exact evalP_prodRoots_eq_zero_of_mem _ _ hmem
    rw [prodRoots_replicate] at h0
    have hpos : rs ≠ [] := by intro hc; subst hc; cases hr
    have hlen : 1 ≤ rs.length := by
      cases rs with
      | nil => cases hr
      | cons _ _ => simp
    obtain ⟨m, hm⟩ : ∃ m, rs.length = m + 1 := ⟨rs.length - 1, by omega⟩
    rw [hm, show m + 1 + 1 = m + 2 from rfl, evalP_pow_lin] at h0
    have hz := pow_eq_zero' (m + 1) (r ^ (2 ^ t) - c) h0
    grind
  · intro h
    exact prodRoots_map_const _ c rs h

end Eval

/-! ## 7. Fixed-degree statements kept from the first version of this file -/

section Fixed

variable {α : Type} [Lean.Grind.CommRing α]

/-- Graeffe coefficients for `C = x^2 + c1 x + c0`: `G(y) = y^2 + G2₁ y + G2₀`. -/
def G2₁ (c1 c0 : α) : α := 2 * c0 - c1 ^ 2

def G2₀ (_c1 c0 : α) : α := c0 ^ 2

/-- The defining Graeffe identity at `m = 2`: `G(x^2) = (-1)^2 C(x) C(-x)`. -/
theorem graeffe2_identity (c1 c0 x : α) :
    (x ^ 2 + c1 * x + c0) * (x ^ 2 - c1 * x + c0)
      = (x ^ 2) ^ 2 + G2₁ c1 c0 * x ^ 2 + G2₀ c1 c0 := by
  unfold G2₁ G2₀
  grind

/-- The Graeffe step squares the roots, at `m = 2`. -/
theorem graeffe2_squares_roots (r₁ r₂ : α) :
    G2₁ (-(r₁ + r₂)) (r₁ * r₂) = -(r₁ ^ 2 + r₂ ^ 2)
      ∧ G2₀ (-(r₁ + r₂)) (r₁ * r₂) = r₁ ^ 2 * r₂ ^ 2 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- Each Graeffe coefficient is **degree 2** in the coefficients of `C`: scaling the roots by `l`
doubles each coefficient's weight. This is the per-level degree doubling measured in
`results-summary.json`. -/
theorem graeffe2_weight_doubles (l c1 c0 : α) :
    G2₁ (l * c1) (l ^ 2 * c0) = l ^ 2 * G2₁ c1 c0
      ∧ G2₀ (l * c1) (l ^ 2 * c0) = l ^ 4 * G2₀ c1 c0 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- The Dickson step `H(x) = G(x + 2)` turns squared roots `r^2` into Dickson images `r^2 - 2`,
at `m = 2`. -/
theorem dickson2_shift_identity (r₁ r₂ x : α) :
    ((x + 2) ^ 2 + G2₁ (-(r₁ + r₂)) (r₁ * r₂) * (x + 2) + G2₀ (-(r₁ + r₂)) (r₁ * r₂))
      = (x - (r₁ ^ 2 - 2)) * (x - (r₂ ^ 2 - 2)) := by
  unfold G2₁ G2₀
  grind

/-- The Graeffe test **accepts** `C = (x - r)^2` whenever `r^2 = c`: its step returns `(y - c)^2`,
with the repeated root intact. -/
theorem graeffe_accepts_repeated_root (r c : α) (h : r ^ 2 = c) :
    G2₁ (-(2 * r)) (r ^ 2) = -(2 * c) ∧ G2₀ (-(2 * r)) (r ^ 2) = c ^ 2 := by
  unfold G2₁ G2₀
  constructor <;> grind

/-- The division identity behind the quotient-ring test's level-1 residue: dividing `x^2` by
`(x - r)^2` leaves the remainder `2r·x - r^2`, whose `x`-coefficient is `2r`. -/
theorem qring_repeated_residue (r x : α) :
    x ^ 2 = (x - r) ^ 2 * 1 + (2 * r * x - r ^ 2) := by
  grind

/-- The quotient-ring test **rejects** `C = (x - r)^2` whenever `2r ≠ 0`. -/
theorem qring_rejects_repeated_root (r c : α) (h : 2 * r ≠ 0) :
    ¬(2 * r = 0 ∧ -(r ^ 2) = c) := by
  grind

end Fixed

end GraeffeMembership

/-! ## Axiom audit

Every theorem reported in `REPORT.md` is printed here; the build must show only Lean's standard
foundations (`propext`, `Classical.choice`, `Quot.sound`) and no `sorryAx`. -/

#print axioms GraeffeMembership.graeffe_iterate_prodRoots
#print axioms GraeffeMembership.graeffe_membership_iff
#print axioms GraeffeMembership.graeffe_defining
#print axioms GraeffeMembership.graeffe_unique
#print axioms GraeffeMembership.graeffe_step
#print axioms GraeffeMembership.graeffe_one_step
#print axioms GraeffeMembership.decomposition
#print axioms GraeffeMembership.subsq_mul
#print axioms GraeffeMembership.horner_cmul
#print axioms GraeffeMembership.pow_eq_zero'
#print axioms GraeffeMembership.mul_eq_zero'
#print axioms GraeffeMembership.evalP_prodRoots_eq_zero_of_mem
#print axioms GraeffeMembership.graeffe2_identity
#print axioms GraeffeMembership.graeffe2_squares_roots
#print axioms GraeffeMembership.graeffe2_weight_doubles
#print axioms GraeffeMembership.dickson2_shift_identity
#print axioms GraeffeMembership.graeffe_accepts_repeated_root
#print axioms GraeffeMembership.qring_repeated_residue
#print axioms GraeffeMembership.qring_rejects_repeated_root
