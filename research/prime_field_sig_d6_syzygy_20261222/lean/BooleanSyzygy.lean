/-!
  BooleanSyzygy.lean — Zero-dependency core Lean 4 proof (leanprover/lean4:v4.34.1)

  Proves the exact Boolean-ring trivial-syzygy identities used by
  SIG-D6-SYZYGY-CASCADE-20261222 to repair GF(2) Macaulay trivial-syzygy subtraction:

  1. Koszul commutativity syzygy identity:  a * b + b * a = 0
  2. Field-equation / idempotent identity:  f * (f + 1) = 0
  3. Characteristic-2 Frobenius linearity:  (a + b) * (a + b) = a * a + b * b
  4. Multiplied Koszul syzygy identity:     m * (b * a + a * b) = 0
  5. Multiplied idempotent identity:        m * ((f + 1) * f) = 0

  Axioms: standard Lean core only (`0 sorry`, no Mathlib dependency).
-/

/-- Abstract presentation of a Boolean ring (characteristic-2 commutative ring
    with every element idempotent), modeling the quotient
    `GF(2)[x_0, ..., x_{n-1}] / ⟨x_i^2 + x_i⟩`. -/
structure BooleanRing (R : Type) where
  zero : R
  one : R
  add : R → R → R
  mul : R → R → R
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_self : ∀ a, add a a = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  mul_zero : ∀ a, mul a zero = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  idempotent : ∀ a, mul a a = a

namespace BooleanRing

variable {R : Type} (B : BooleanRing R)

theorem add_zero (a : R) : B.add a B.zero = a := by
  rw [B.add_comm, B.zero_add]

theorem right_distrib (a b c : R) :
    B.mul (B.add a b) c = B.add (B.mul a c) (B.mul b c) := by
  rw [B.mul_comm, B.left_distrib, B.mul_comm c a, B.mul_comm c b]

/-- Koszul commutativity syzygy identity in a Boolean ring:
    `a * b + b * a = 0`. -/
theorem koszul_syzygy (a b : R) :
    B.add (B.mul a b) (B.mul b a) = B.zero := by
  rw [B.mul_comm b a, B.add_self]

/-- Field-equation / Boolean idempotent syzygy identity:
    `f * (f + 1) = 0`. -/
theorem idempotent_syzygy (f : R) :
    B.mul f (B.add f B.one) = B.zero := by
  rw [B.left_distrib, B.idempotent, B.mul_one, B.add_self]

/-- Equivalent form `(f + 1) * f = 0` matching the Macaulay row vector `(f_j + 1) e_j`. -/
theorem idempotent_syzygy_left (f : R) :
    B.mul (B.add f B.one) f = B.zero := by
  rw [B.mul_comm, B.idempotent_syzygy]

/-- Characteristic-2 Frobenius linearity: `(a + b)^2 = a^2 + b^2`. -/
theorem frobenius_add (a b : R) :
    B.mul (B.add a b) (B.add a b) = B.add (B.mul a a) (B.mul b b) := by
  rw [B.left_distrib, B.right_distrib, B.right_distrib]
  have h1 : B.add (B.add (B.mul a a) (B.mul b a)) (B.add (B.mul a b) (B.mul b b)) =
      B.add (B.mul a a) (B.add (B.add (B.mul b a) (B.mul a b)) (B.mul b b)) := by
    rw [B.add_assoc, ← B.add_assoc (B.mul b a) (B.mul a b) (B.mul b b)]
  rw [h1, B.koszul_syzygy b a, B.zero_add]

/-- Degree-shifted Koszul syzygy identity: `m * (f_j * f_i + f_i * f_j) = 0`. -/
theorem shifted_koszul_syzygy (m fi fj : R) :
    B.mul m (B.add (B.mul fj fi) (B.mul fi fj)) = B.zero := by
  rw [B.koszul_syzygy fj fi, B.mul_zero]

/-- Degree-shifted idempotent syzygy identity: `m * ((f + 1) * f) = 0`. -/
theorem shifted_idempotent_syzygy (m f : R) :
    B.mul m (B.mul (B.add f B.one) f) = B.zero := by
  rw [B.idempotent_syzygy_left f, B.mul_zero]

end BooleanRing

/-- Concrete witness: `Bool` (the 1-variable quotient `GF(2)`) is a `BooleanRing`. -/
def gf2BooleanRing : BooleanRing Bool where
  zero := false
  one := true
  add := Bool.xor
  mul := Bool.and
  add_comm := by decide
  add_assoc := by decide
  zero_add := by decide
  add_self := by decide
  mul_comm := by decide
  mul_assoc := by decide
  mul_one := by decide
  mul_zero := by decide
  left_distrib := by decide
  idempotent := by decide

/-- Concrete sanity check on `Bool`: `f * (f + 1) = 0` and `a * b + b * a = 0`. -/
theorem gf2_concrete_identities (a b f : Bool) :
    gf2BooleanRing.add (gf2BooleanRing.mul a b) (gf2BooleanRing.mul b a) = false ∧
    gf2BooleanRing.mul f (gf2BooleanRing.add f true) = false :=
  ⟨gf2BooleanRing.koszul_syzygy a b, gf2BooleanRing.idempotent_syzygy f⟩

#print axioms BooleanRing.koszul_syzygy
#print axioms BooleanRing.idempotent_syzygy
#print axioms BooleanRing.frobenius_add
#print axioms BooleanRing.shifted_koszul_syzygy
#print axioms BooleanRing.shifted_idempotent_syzygy
