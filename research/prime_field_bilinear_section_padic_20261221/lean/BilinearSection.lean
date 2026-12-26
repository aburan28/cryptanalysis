/-!
# Bilinear Riemann-Roch `L(4O)` Section Equivalence & Canonical Torsion-Height Vanishing

Zero-dependency core Lean 4 (`v4.34.1`) formalization for experiment
`BILINEAR-SECTION-AND-PADIC-COHOMOLOGY-20261221`:

1. **Part A (`m = 3`, `L(4O)` basis `{1, x, y, x^2}`):**
   - Exact Cramer/cofactor syzygy proving that existence of a monic `L(4O)` section
     `(c_0, c_1, c_2, 1)` vanishing at `(x_1, y_1), (x_2, y_2), (x_3, y_3), (x_R, -y_R)`
     implies `det M_section = 0` over `Int` and modulo any integer/prime modulus `p`.
   - Exact Mumford norm factorization over any integral domain (`DomainRing`):
     when the four points lie on `y^2 = x^3 + a x + b` and `x_1, x_2, x_3, x_R` are
     pairwise distinct, `(c_0 + c_1 X + X^2)^2 - c_2^2 (X^3 + a X + b)` equals
     `(X - x_1)(X - x_2)(X - x_3)(X - x_R)` for every `X`.
   - Zero-extra-variable cyclotomic distinctness telescoping identity
     `(x - y) * phiB B x y = x^B - y^B`.

2. **Part B (Canonical `p`-adic Torsion-Height Vanishing):**
   - Multiplicative Bezout lifting from `a * N + b * p = 1` (`gcd(N, p) = 1`) to
     invertibility of `N^2` modulo `p^n`.
   - Any quadratic map `Lambda : G -> R` (`Lambda(k • P) = k^2 • Lambda(P)`) into a
     `(Z / p^n Z)`-module vanishes identically on every `N`-torsion element (`N • P = 0`)
     whenever `gcd(N, p) = 1`, and for any non-canonical lift `tildeQ + Delta` with
     associated bilinear pairing `B`, `Lambda(tildeQ + Delta) % (p^n) = Lambda(Delta) % (p^n)`.
-/

namespace BilinearSection

/-! ## Minimal Integral Domain Structure (Core Lean 4, Zero Dependencies) -/

structure DomainRing (α : Type) where
  zero : α
  one : α
  add : α → α → α
  sub : α → α → α
  neg : α → α
  mul : α → α → α
  add_assoc : ∀ a b c : α, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : α, add a b = add b a
  zero_add : ∀ a : α, add zero a = a
  add_zero : ∀ a : α, add a zero = a
  add_left_neg : ∀ a : α, add (neg a) a = zero
  sub_eq_add_neg : ∀ a b : α, sub a b = add a (neg b)
  mul_assoc : ∀ a b c : α, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : α, mul a b = mul b a
  one_mul : ∀ a : α, mul one a = a
  mul_one : ∀ a : α, mul a one = a
  left_distrib : ∀ a b c : α, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : α, mul (add a b) c = add (mul a c) (mul b c)
  mul_eq_zero : ∀ a b : α, mul a b = zero → a = zero ∨ b = zero

def intDomainRing : DomainRing Int where
  zero := 0
  one := 1
  add := (· + ·)
  sub := (· - ·)
  neg := (- ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_zero := Int.add_zero
  add_left_neg := Int.add_left_neg
  sub_eq_add_neg := fun _ _ => Int.sub_eq_add_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  mul_one := Int.mul_one
  left_distrib := Int.mul_add
  right_distrib := Int.add_mul
  mul_eq_zero := fun _ _ h => Int.mul_eq_zero.mp h

/-! ### Elementary Ring Identities on `DomainRing α` -/

theorem dr_add_right_cancel {α : Type} (D : DomainRing α) {a b c : α}
    (h : D.add a c = D.add b c) : a = b := by
  have h1 : D.add (D.add a c) (D.neg c) = D.add (D.add b c) (D.neg c) :=
    congrArg (fun t => D.add t (D.neg c)) h
  rw [D.add_assoc, D.add_assoc, D.add_comm c (D.neg c), D.add_left_neg, D.add_zero, D.add_zero] at h1
  exact h1

theorem dr_mul_zero {α : Type} (D : DomainRing α) (a : α) : D.mul a D.zero = D.zero := by
  have h : D.add (D.mul a D.zero) (D.mul a D.zero) = D.add D.zero (D.mul a D.zero) := by
    rw [← D.left_distrib, D.zero_add, D.zero_add]
  exact dr_add_right_cancel D h

theorem dr_zero_mul {α : Type} (D : DomainRing α) (a : α) : D.mul D.zero a = D.zero := by
  rw [D.mul_comm]
  exact dr_mul_zero D a

theorem dr_neg_zero {α : Type} (D : DomainRing α) : D.neg D.zero = D.zero := by
  have h := D.add_left_neg D.zero
  rw [D.add_zero] at h
  exact h

theorem dr_neg_add {α : Type} (D : DomainRing α) (u v : α) :
    D.neg (D.add u v) = D.add (D.neg u) (D.neg v) := by
  have h : D.add (D.neg (D.add u v)) (D.add u v) =
      D.add (D.add (D.neg u) (D.neg v)) (D.add u v) := by
    rw [D.add_left_neg, D.add_assoc (D.neg u), ← D.add_assoc (D.neg v) u v,
        D.add_comm (D.neg v) u, D.add_assoc u (D.neg v) v, D.add_left_neg,
        D.add_zero, D.add_left_neg]
  exact dr_add_right_cancel D h

theorem dr_mul_neg {α : Type} (D : DomainRing α) (a b : α) :
    D.mul a (D.neg b) = D.neg (D.mul a b) := by
  have h : D.add (D.mul a (D.neg b)) (D.mul a b) = D.add (D.neg (D.mul a b)) (D.mul a b) := by
    rw [← D.left_distrib, D.add_left_neg, dr_mul_zero, D.add_left_neg]
  exact dr_add_right_cancel D h

theorem dr_neg_mul {α : Type} (D : DomainRing α) (a b : α) :
    D.mul (D.neg a) b = D.neg (D.mul a b) := by
  rw [D.mul_comm, dr_mul_neg, D.mul_comm]

theorem dr_neg_neg {α : Type} (D : DomainRing α) (a : α) :
    D.neg (D.neg a) = a := by
  have h : D.add (D.neg (D.neg a)) (D.neg a) = D.add a (D.neg a) := by
    rw [D.add_left_neg, D.add_comm a, D.add_left_neg]
  exact dr_add_right_cancel D h

theorem dr_neg_mul_neg {α : Type} (D : DomainRing α) (a b : α) :
    D.mul (D.neg a) (D.neg b) = D.mul a b := by
  rw [dr_neg_mul, dr_mul_neg, dr_neg_neg]

theorem dr_sub_self {α : Type} (D : DomainRing α) (a : α) : D.sub a a = D.zero := by
  rw [D.sub_eq_add_neg, D.add_comm, D.add_left_neg]

theorem dr_sub_zero {α : Type} (D : DomainRing α) (a : α) : D.sub a D.zero = a := by
  rw [D.sub_eq_add_neg, dr_neg_zero, D.add_zero]

theorem dr_sub_eq_zero_iff {α : Type} (D : DomainRing α) (a b : α) :
    D.sub a b = D.zero ↔ a = b := by
  constructor
  · intro h
    have h1 : D.add (D.sub a b) b = D.add D.zero b := congrArg (fun t => D.add t b) h
    rw [D.sub_eq_add_neg, D.add_assoc, D.add_left_neg, D.add_zero, D.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact dr_sub_self D b

theorem dr_sub_ne_zero_of_ne {α : Type} (D : DomainRing α) {a b : α} (h : a ≠ b) :
    D.sub a b ≠ D.zero := by
  intro hs
  exact h ((dr_sub_eq_zero_iff D a b).mp hs)

theorem dr_eq_neg_of_add_eq_zero {α : Type} (D : DomainRing α) {u v : α}
    (h : D.add u v = D.zero) : u = D.neg v := by
  have h1 : D.add u v = D.add (D.neg v) v := by rw [h, D.add_left_neg]
  exact dr_add_right_cancel D h1

theorem dr_mul_left_cancel_zero {α : Type} (D : DomainRing α) {a b : α}
    (ha : a ≠ D.zero) (h : D.mul a b = D.zero) : b = D.zero := by
  cases D.mul_eq_zero a b h with
  | inl h0 => exact False.elim (ha h0)
  | inr h0 => exact h0

theorem dr_mul_sub {α : Type} (D : DomainRing α) (a b c : α) :
    D.mul a (D.sub b c) = D.sub (D.mul a b) (D.mul a c) := by
  rw [D.sub_eq_add_neg, D.left_distrib, dr_mul_neg, ← D.sub_eq_add_neg]

theorem dr_sub_mul {α : Type} (D : DomainRing α) (a b c : α) :
    D.mul (D.sub a b) c = D.sub (D.mul a c) (D.mul b c) := by
  rw [D.sub_eq_add_neg, D.right_distrib, dr_neg_mul, ← D.sub_eq_add_neg]

/-! ### Difference-of-Powers Factorization `X^n - r^n = (X - r) * Q` in `DomainRing α` -/

def drPow {α : Type} (D : DomainRing α) (x : α) : Nat → α
  | 0 => D.one
  | n + 1 => D.mul x (drPow D x n)

def drPhi {α : Type} (D : DomainRing α) : Nat → α → α → α
  | 0, _, _ => D.zero
  | n + 1, x, y => D.add (drPow D y n) (D.mul x (drPhi D n x y))

/-- Exact cyclotomic quotient telescoping `(x - y) * phi_B(x, y) = x^B - y^B`. -/
theorem cyclotomic_quotient_telescope {α : Type} (D : DomainRing α) (B : Nat) (x y : α) :
    D.mul (D.sub x y) (drPhi D B x y) = D.sub (drPow D x B) (drPow D y B) := by
  induction B with
  | zero =>
    simp [drPhi, drPow, dr_mul_zero, dr_sub_self]
  | succ n ih =>
    simp only [drPhi, drPow]
    rw [D.left_distrib]
    have hmul : D.mul (D.sub x y) (D.mul x (drPhi D n x y)) =
        D.mul x (D.mul (D.sub x y) (drPhi D n x y)) := by
      rw [← D.mul_assoc, D.mul_comm (D.sub x y) x, D.mul_assoc]
    rw [hmul, ih, dr_sub_mul, dr_mul_sub]
    rw [D.sub_eq_add_neg (D.mul x (drPow D y n)),
        D.sub_eq_add_neg (D.mul x (drPow D x n)),
        D.sub_eq_add_neg (D.mul x (drPow D x n))]
    have hswap :
        D.add (D.add (D.mul x (drPow D y n)) (D.neg (D.mul y (drPow D y n))))
              (D.add (D.mul x (drPow D x n)) (D.neg (D.mul x (drPow D y n)))) =
        D.add (D.add (D.neg (D.mul x (drPow D y n))) (D.mul x (drPow D y n)))
              (D.add (D.mul x (drPow D x n)) (D.neg (D.mul y (drPow D y n)))) := by
      haveI : Std.Associative D.add := ⟨D.add_assoc⟩
      haveI : Std.Commutative D.add := ⟨D.add_comm⟩
      ac_rfl
    rw [hswap, D.add_left_neg, D.zero_add]

/-! ## Part A.2: `L(4O)` Monic Section Vanishing Implies `det M_section = 0` -/

/-- `3 x 3` determinant with rows `(1, xa, ya)`, `(1, xb, yb)`, `(1, xc, yc)`. -/
def det3_1xy (xa ya xb yb xc yc : Int) : Int :=
  (xb * yc - yb * xc) - (xa * yc - ya * xc) + (xa * yb - ya * xb)

/-- `4 x 4` evaluation determinant of the `L(4O)` basis `{1, x, y, x^2}` at
`(x1, y1), (x2, y2), (x3, y3), (xR, -yR)`. -/
def det4_section (x1 y1 x2 y2 x3 y3 xR yR : Int) : Int :=
  - (x1 * x1) * det3_1xy x2 y2 x3 y3 xR (-yR)
  + (x2 * x2) * det3_1xy x1 y1 x3 y3 xR (-yR)
  - (x3 * x3) * det3_1xy x1 y1 x2 y2 xR (-yR)
  + (xR * xR) * det3_1xy x1 y1 x2 y2 x3 y3

/-- Exact cofactor linear-combination syzygy expressing `det M_section` in terms of the four
`L(4O)` section evaluations `r_i = c_0 + c_1 x_i + c_2 y_i + x_i^2` (`i = 1, 2, 3`) and
`r_R = c_0 + c_1 x_R - c_2 y_R + x_R^2`. -/
theorem det4_section_syzygy (c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR : Int) :
    det4_section x1 y1 x2 y2 x3 y3 xR yR =
      (- det3_1xy x2 y2 x3 y3 xR (-yR)) * (c0 + c1 * x1 + c2 * y1 + x1 * x1)
      + (det3_1xy x1 y1 x3 y3 xR (-yR)) * (c0 + c1 * x2 + c2 * y2 + x2 * x2)
      + (- det3_1xy x1 y1 x2 y2 xR (-yR)) * (c0 + c1 * x3 + c2 * y3 + x3 * x3)
      + (det3_1xy x1 y1 x2 y2 x3 y3) * (c0 + c1 * xR - c2 * yR + xR * xR) := by
  unfold det4_section det3_1xy
  grind

/-- Existence of a monic `L(4O)` section `(c_0, c_1, c_2, 1)` vanishing at
`(x_1, y_1), (x_2, y_2), (x_3, y_3), (x_R, -y_R)` implies `det M_section = 0`. -/
theorem monic_section_implies_det_eq_zero
    (c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR : Int)
    (h1 : c0 + c1 * x1 + c2 * y1 + x1 * x1 = 0)
    (h2 : c0 + c1 * x2 + c2 * y2 + x2 * x2 = 0)
    (h3 : c0 + c1 * x3 + c2 * y3 + x3 * x3 = 0)
    (hR : c0 + c1 * xR - c2 * yR + xR * xR = 0) :
    det4_section x1 y1 x2 y2 x3 y3 xR yR = 0 := by
  rw [det4_section_syzygy c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR, h1, h2, h3, hR]
  simp

/-- Modular version over `Z / p Z`: vanishing of a monic `L(4O)` section modulo `p`
implies `det M_section % p = 0`. -/
theorem monic_section_implies_det_mod_eq_zero
    (p c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR : Int)
    (h1 : (c0 + c1 * x1 + c2 * y1 + x1 * x1) % p = 0)
    (h2 : (c0 + c1 * x2 + c2 * y2 + x2 * x2) % p = 0)
    (h3 : (c0 + c1 * x3 + c2 * y3 + x3 * x3) % p = 0)
    (hR : (c0 + c1 * xR - c2 * yR + xR * xR) % p = 0) :
    det4_section x1 y1 x2 y2 x3 y3 xR yR % p = 0 := by
  rcases Int.dvd_of_emod_eq_zero h1 with ⟨q1, hq1⟩
  rcases Int.dvd_of_emod_eq_zero h2 with ⟨q2, hq2⟩
  rcases Int.dvd_of_emod_eq_zero h3 with ⟨q3, hq3⟩
  rcases Int.dvd_of_emod_eq_zero hR with ⟨qR, hqR⟩
  have hdvd : p ∣ det4_section x1 y1 x2 y2 x3 y3 xR yR := by
    refine ⟨(- det3_1xy x2 y2 x3 y3 xR (-yR)) * q1
          + (det3_1xy x1 y1 x3 y3 xR (-yR)) * q2
          + (- det3_1xy x1 y1 x2 y2 xR (-yR)) * q3
          + (det3_1xy x1 y1 x2 y2 x3 y3) * qR, ?_⟩
    rw [det4_section_syzygy c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR, hq1, hq2, hq3, hqR]
    grind
  exact Int.emod_eq_zero_of_dvd hdvd

/-! ## Part A.3: Exact Mumford Norm Factorization for `m = 3` (`L(4O)`) -/

/-- `A(X) = c_0 + c_1 X + X^2` in `DomainRing α`. -/
def sectionA {α : Type} (D : DomainRing α) (c0 c1 X : α) : α :=
  D.add (D.add c0 (D.mul c1 X)) (D.mul X X)

/-- Short Weierstrass cubic `f(X) = X^3 + a X + b` in `DomainRing α`. -/
def curveCubic {α : Type} (D : DomainRing α) (a b X : α) : α :=
  D.add (D.add (D.mul X (D.mul X X)) (D.mul a X)) b

/-- Mumford norm polynomial `N(X) = (c_0 + c_1 X + X^2)^2 - c_2^2 f(X)`. -/
def mumfordNorm3 {α : Type} (D : DomainRing α) (a b c0 c1 c2 X : α) : α :=
  D.sub (D.mul (sectionA D c0 c1 X) (sectionA D c0 c1 X))
        (D.mul (D.mul c2 c2) (curveCubic D a b X))

/-- Monic quartic `P(X) = X^4 + p3 X^3 + p2 X^2 + p1 X + p0`. -/
def monicQuartic {α : Type} (D : DomainRing α) (p3 p2 p1 p0 X : α) : α :=
  D.add (D.add (D.add (D.add (drPow D X 4) (D.mul p3 (drPow D X 3)))
                      (D.mul p2 (drPow D X 2)))
               (D.mul p1 (drPow D X 1)))
        p0

/-- Factored degree-4 divisor polynomial `(X - x1)(X - x2)(X - x3)(X - xR)`. -/
def divisorProd4 {α : Type} (D : DomainRing α) (x1 x2 x3 xR X : α) : α :=
  D.mul (D.mul (D.mul (D.sub X x1) (D.sub X x2)) (D.sub X x3)) (D.sub X xR)

/-- Point incidence `c_0 + c_1 x + x^2 + c_2 y = 0` and curve membership `y^2 = f(x)`
imply `mumfordNorm3(x) = 0`. -/
theorem mumfordNorm3_root_of_section_zero {α : Type} (D : DomainRing α)
    (a b c0 c1 c2 x y : α)
    (hsec : D.add (sectionA D c0 c1 x) (D.mul c2 y) = D.zero)
    (hcurve : D.mul y y = curveCubic D a b x) :
    mumfordNorm3 D a b c0 c1 c2 x = D.zero := by
  unfold mumfordNorm3
  have ha : sectionA D c0 c1 x = D.neg (D.mul c2 y) := dr_eq_neg_of_add_eq_zero D hsec
  rw [ha, dr_neg_mul_neg, ← hcurve]
  have hcomm : D.mul (D.mul c2 y) (D.mul c2 y) = D.mul (D.mul c2 c2) (D.mul y y) := by
    rw [D.mul_assoc c2 y (D.mul c2 y), ← D.mul_assoc y c2 y, D.mul_comm y c2,
        D.mul_assoc c2 y y, ← D.mul_assoc c2 c2 (D.mul y y)]
  rw [hcomm]
  exact dr_sub_self D _

/-- Target incidence `c_0 + c_1 x_R + x_R^2 - c_2 y_R = 0` at `-R = (x_R, -y_R)` and
`y_R^2 = f(x_R)` imply `mumfordNorm3(x_R) = 0`. -/
theorem mumfordNorm3_root_at_neg_target {α : Type} (D : DomainRing α)
    (a b c0 c1 c2 xR yR : α)
    (hsecR : D.sub (sectionA D c0 c1 xR) (D.mul c2 yR) = D.zero)
    (hcurveR : D.mul yR yR = curveCubic D a b xR) :
    mumfordNorm3 D a b c0 c1 c2 xR = D.zero := by
  unfold mumfordNorm3
  have ha : sectionA D c0 c1 xR = D.mul c2 yR := (dr_sub_eq_zero_iff D _ _).mp hsecR
  rw [ha, ← hcurveR]
  have hcomm : D.mul (D.mul c2 yR) (D.mul c2 yR) = D.mul (D.mul c2 c2) (D.mul yR yR) := by
    rw [D.mul_assoc c2 yR (D.mul c2 yR), ← D.mul_assoc yR c2 yR, D.mul_comm yR c2,
        D.mul_assoc c2 yR yR, ← D.mul_assoc c2 c2 (D.mul yR yR)]
  rw [hcomm]
  exact dr_sub_self D _

/-- Explicit monic quartic form of `mumfordNorm3`:
`(c_0 + c_1 X + X^2)^2 - c_2^2 (X^3 + a X + b) = X^4 + p_3 X^3 + p_2 X^2 + p_1 X + p_0`. -/
theorem mumfordNorm3_eq_monicQuartic {α : Type} (D : DomainRing α)
    (a b c0 c1 c2 X : α) :
    mumfordNorm3 D a b c0 c1 c2 X =
      monicQuartic D
        (D.sub (D.add c1 c1) (D.mul c2 c2))
        (D.add (D.add c0 c0) (D.mul c1 c1))
        (D.sub (D.add (D.mul c0 c1) (D.mul c1 c0)) (D.mul (D.mul c2 c2) a))
        (D.sub (D.mul c0 c0) (D.mul (D.mul c2 c2) b))
        X := by
  simp only [mumfordNorm3, sectionA, curveCubic, monicQuartic, drPow,
             D.mul_one, D.sub_eq_add_neg, D.left_distrib, D.right_distrib,
             dr_neg_add, dr_neg_mul]
  haveI : Std.Associative D.add := ⟨D.add_assoc⟩
  haveI : Std.Commutative D.add := ⟨D.add_comm⟩
  haveI : Std.Associative D.mul := ⟨D.mul_assoc⟩
  haveI : Std.Commutative D.mul := ⟨D.mul_comm⟩
  ac_rfl

/-- Factor theorem step polynomials on `DomainRing α`. -/
def monicCubic {α : Type} (D : DomainRing α) (q2 q1 q0 X : α) : α :=
  D.add (D.add (D.add (drPow D X 3) (D.mul q2 (drPow D X 2))) (D.mul q1 (drPow D X 1))) q0

def monicQuad {α : Type} (D : DomainRing α) (s1 s0 X : α) : α :=
  D.add (D.add (drPow D X 2) (D.mul s1 (drPow D X 1))) s0

theorem dr_sub_add_sub_comm {α : Type} (D : DomainRing α) (a1 b1 a2 b2 : α) :
    D.sub (D.add a1 a2) (D.add b1 b2) = D.add (D.sub a1 b1) (D.sub a2 b2) := by
  simp only [D.sub_eq_add_neg, dr_neg_add]
  haveI : Std.Associative D.add := ⟨D.add_assoc⟩
  haveI : Std.Commutative D.add := ⟨D.add_comm⟩
  ac_rfl

/-- Exact division of a monic degree-4 polynomial by `(X - x1)` at a root `P(x1) = 0`. -/
theorem monicQuartic_factor1 {α : Type} (D : DomainRing α)
    (p3 p2 p1 p0 x1 : α) (h1 : monicQuartic D p3 p2 p1 p0 x1 = D.zero) :
    ∃ q2 q1 q0 : α, ∀ X : α,
      monicQuartic D p3 p2 p1 p0 X = D.mul (D.sub X x1) (monicCubic D q2 q1 q0 X) := by
  refine ⟨D.add x1 p3,
          D.add (D.add (drPow D x1 2) (D.mul p3 x1)) p2,
          D.add (D.add (D.add (drPow D x1 3) (D.mul p3 (drPow D x1 2))) (D.mul p2 x1)) p1,
          ?_⟩
  intro X
  have hsub : monicQuartic D p3 p2 p1 p0 X =
      D.sub (monicQuartic D p3 p2 p1 p0 X) (monicQuartic D p3 p2 p1 p0 x1) := by
    rw [h1, dr_sub_zero]
  rw [hsub]
  unfold monicQuartic
  rw [dr_sub_add_sub_comm, dr_sub_self, D.add_zero,
      dr_sub_add_sub_comm, dr_sub_add_sub_comm, dr_sub_add_sub_comm]
  rw [← dr_mul_sub D p3, ← dr_mul_sub D p2, ← dr_mul_sub D p1]
  rw [← cyclotomic_quotient_telescope D 4 X x1,
      ← cyclotomic_quotient_telescope D 3 X x1,
      ← cyclotomic_quotient_telescope D 2 X x1,
      ← cyclotomic_quotient_telescope D 1 X x1]
  have mc3 : D.mul p3 (D.mul (D.sub X x1) (drPhi D 3 X x1)) =
      D.mul (D.sub X x1) (D.mul p3 (drPhi D 3 X x1)) := by
    rw [← D.mul_assoc, D.mul_comm p3 (D.sub X x1), D.mul_assoc]
  have mc2 : D.mul p2 (D.mul (D.sub X x1) (drPhi D 2 X x1)) =
      D.mul (D.sub X x1) (D.mul p2 (drPhi D 2 X x1)) := by
    rw [← D.mul_assoc, D.mul_comm p2 (D.sub X x1), D.mul_assoc]
  have mc1 : D.mul p1 (D.mul (D.sub X x1) (drPhi D 1 X x1)) =
      D.mul (D.sub X x1) (D.mul p1 (drPhi D 1 X x1)) := by
    rw [← D.mul_assoc, D.mul_comm p1 (D.sub X x1), D.mul_assoc]
  rw [mc3, mc2, mc1, ← D.left_distrib, ← D.left_distrib, ← D.left_distrib]
  apply congrArg (D.mul (D.sub X x1))
  simp only [monicCubic, drPhi, drPow, D.mul_one, dr_mul_zero, D.add_zero,
             D.left_distrib, D.right_distrib]
  haveI : Std.Associative D.add := ⟨D.add_assoc⟩
  haveI : Std.Commutative D.add := ⟨D.add_comm⟩
  haveI : Std.Associative D.mul := ⟨D.mul_assoc⟩
  haveI : Std.Commutative D.mul := ⟨D.mul_comm⟩
  ac_rfl

/-- Exact division of a monic cubic by `(X - x2)` at a root `Q_3(x2) = 0`. -/
theorem monicCubic_factor1 {α : Type} (D : DomainRing α)
    (q2 q1 q0 x2 : α) (h2 : monicCubic D q2 q1 q0 x2 = D.zero) :
    ∃ s1 s0 : α, ∀ X : α,
      monicCubic D q2 q1 q0 X = D.mul (D.sub X x2) (monicQuad D s1 s0 X) := by
  refine ⟨D.add x2 q2, D.add (D.add (drPow D x2 2) (D.mul q2 x2)) q1, ?_⟩
  intro X
  have hsub : monicCubic D q2 q1 q0 X =
      D.sub (monicCubic D q2 q1 q0 X) (monicCubic D q2 q1 q0 x2) := by
    rw [h2, dr_sub_zero]
  rw [hsub]
  unfold monicCubic
  rw [dr_sub_add_sub_comm, dr_sub_self, D.add_zero, dr_sub_add_sub_comm, dr_sub_add_sub_comm]
  rw [← dr_mul_sub D q2, ← dr_mul_sub D q1]
  rw [← cyclotomic_quotient_telescope D 3 X x2,
      ← cyclotomic_quotient_telescope D 2 X x2,
      ← cyclotomic_quotient_telescope D 1 X x2]
  have mc2 : D.mul q2 (D.mul (D.sub X x2) (drPhi D 2 X x2)) =
      D.mul (D.sub X x2) (D.mul q2 (drPhi D 2 X x2)) := by
    rw [← D.mul_assoc, D.mul_comm q2 (D.sub X x2), D.mul_assoc]
  have mc1 : D.mul q1 (D.mul (D.sub X x2) (drPhi D 1 X x2)) =
      D.mul (D.sub X x2) (D.mul q1 (drPhi D 1 X x2)) := by
    rw [← D.mul_assoc, D.mul_comm q1 (D.sub X x2), D.mul_assoc]
  rw [mc2, mc1, ← D.left_distrib, ← D.left_distrib]
  apply congrArg (D.mul (D.sub X x2))
  simp only [monicQuad, drPhi, drPow, D.mul_one, dr_mul_zero, D.add_zero,
             D.left_distrib, D.right_distrib]
  haveI : Std.Associative D.add := ⟨D.add_assoc⟩
  haveI : Std.Commutative D.add := ⟨D.add_comm⟩
  haveI : Std.Associative D.mul := ⟨D.mul_assoc⟩
  haveI : Std.Commutative D.mul := ⟨D.mul_comm⟩
  ac_rfl

/-- Exact division of a monic quadratic by `(X - x3)` at a root `Q_2(x3) = 0`. -/
theorem monicQuad_factor1 {α : Type} (D : DomainRing α)
    (s1 s0 x3 : α) (h3 : monicQuad D s1 s0 x3 = D.zero) :
    ∃ r0 : α, ∀ X : α,
      monicQuad D s1 s0 X = D.mul (D.sub X x3) (D.add X r0) := by
  refine ⟨D.add x3 s1, ?_⟩
  intro X
  have hsub : monicQuad D s1 s0 X = D.sub (monicQuad D s1 s0 X) (monicQuad D s1 s0 x3) := by
    rw [h3, dr_sub_zero]
  rw [hsub]
  unfold monicQuad
  rw [dr_sub_add_sub_comm, dr_sub_self, D.add_zero, dr_sub_add_sub_comm]
  rw [← dr_mul_sub D s1]
  rw [← cyclotomic_quotient_telescope D 2 X x3,
      ← cyclotomic_quotient_telescope D 1 X x3]
  have mc1 : D.mul s1 (D.mul (D.sub X x3) (drPhi D 1 X x3)) =
      D.mul (D.sub X x3) (D.mul s1 (drPhi D 1 X x3)) := by
    rw [← D.mul_assoc, D.mul_comm s1 (D.sub X x3), D.mul_assoc]
  rw [mc1, ← D.left_distrib]
  apply congrArg (D.mul (D.sub X x3))
  simp only [drPhi, drPow, D.mul_one, dr_mul_zero, D.add_zero]
  haveI : Std.Associative D.add := ⟨D.add_assoc⟩
  haveI : Std.Commutative D.add := ⟨D.add_comm⟩
  ac_rfl

/-- Four distinct roots uniquely factor any monic quartic over an integral domain `DomainRing α`. -/
theorem monicQuartic_eq_divisorProd4 {α : Type} (D : DomainRing α)
    (p3 p2 p1 p0 x1 x2 x3 xR : α)
    (h12 : x2 ≠ x1) (h13 : x3 ≠ x1) (h1R : xR ≠ x1)
    (h23 : x3 ≠ x2) (h2R : xR ≠ x2) (h3R : xR ≠ x3)
    (hr1 : monicQuartic D p3 p2 p1 p0 x1 = D.zero)
    (hr2 : monicQuartic D p3 p2 p1 p0 x2 = D.zero)
    (hr3 : monicQuartic D p3 p2 p1 p0 x3 = D.zero)
    (hrR : monicQuartic D p3 p2 p1 p0 xR = D.zero) :
    ∀ X : α, monicQuartic D p3 p2 p1 p0 X = divisorProd4 D x1 x2 x3 xR X := by
  rcases monicQuartic_factor1 D p3 p2 p1 p0 x1 hr1 with ⟨q2, q1, q0, hfac1⟩
  have hq2_zero : monicCubic D q2 q1 q0 x2 = D.zero := by
    have hev := hr2
    rw [hfac1 x2] at hev
    exact dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h12) hev
  rcases monicCubic_factor1 D q2 q1 q0 x2 hq2_zero with ⟨s1, s0, hfac2⟩
  have hs3_zero : monicQuad D s1 s0 x3 = D.zero := by
    have hev := hr3
    rw [hfac1 x3, hfac2 x3] at hev
    have hstep := dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h13) hev
    exact dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h23) hstep
  rcases monicQuad_factor1 D s1 s0 x3 hs3_zero with ⟨r0, hfac3⟩
  have hr0_eq : D.add xR r0 = D.zero := by
    have hev := hrR
    rw [hfac1 xR, hfac2 xR, hfac3 xR] at hev
    have sA := dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h1R) hev
    have sB := dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h2R) sA
    exact dr_mul_left_cancel_zero D (dr_sub_ne_zero_of_ne D h3R) sB
  have hr0_val : r0 = D.neg xR := by
    rw [D.add_comm] at hr0_eq
    exact dr_eq_neg_of_add_eq_zero D hr0_eq
  intro X
  rw [hfac1 X, hfac2 X, hfac3 X, hr0_val, ← D.sub_eq_add_neg]
  unfold divisorProd4
  rw [← D.mul_assoc (D.sub X x1) (D.sub X x2) (D.mul (D.sub X x3) (D.sub X xR)),
      ← D.mul_assoc (D.mul (D.sub X x1) (D.sub X x2)) (D.sub X x3) (D.sub X xR)]

/-- **Main Theorem A (`m = 3` Bilinear Section to Mumford Norm Identity):**
Over any integral domain `D : DomainRing α`, if a monic `L(4O)` section `(c_0, c_1, c_2, 1)`
vanishes at `(x_1, y_1), (x_2, y_2), (x_3, y_3)` and `-R = (x_R, -y_R)` on the Weierstrass curve
`y^2 = x^3 + a x + b` with pairwise distinct abscissae `x_1, x_2, x_3, x_R`, then for every `X : α`:
`(c_0 + c_1 X + X^2)^2 - c_2^2 (X^3 + a X + b) = (X - x_1)(X - x_2)(X - x_3)(X - x_R)`. -/
theorem bilinear_section_implies_mumford_norm {α : Type} (D : DomainRing α)
    (a b c0 c1 c2 x1 y1 x2 y2 x3 y3 xR yR : α)
    (h12 : x2 ≠ x1) (h13 : x3 ≠ x1) (h1R : xR ≠ x1)
    (h23 : x3 ≠ x2) (h2R : xR ≠ x2) (h3R : xR ≠ x3)
    (hsec1 : D.add (sectionA D c0 c1 x1) (D.mul c2 y1) = D.zero)
    (hsec2 : D.add (sectionA D c0 c1 x2) (D.mul c2 y2) = D.zero)
    (hsec3 : D.add (sectionA D c0 c1 x3) (D.mul c2 y3) = D.zero)
    (hsecR : D.sub (sectionA D c0 c1 xR) (D.mul c2 yR) = D.zero)
    (hcur1 : D.mul y1 y1 = curveCubic D a b x1)
    (hcur2 : D.mul y2 y2 = curveCubic D a b x2)
    (hcur3 : D.mul y3 y3 = curveCubic D a b x3)
    (hcurR : D.mul yR yR = curveCubic D a b xR) :
    ∀ X : α, mumfordNorm3 D a b c0 c1 c2 X = divisorProd4 D x1 x2 x3 xR X := by
  let p3 := D.sub (D.add c1 c1) (D.mul c2 c2)
  let p2 := D.add (D.add c0 c0) (D.mul c1 c1)
  let p1 := D.sub (D.add (D.mul c0 c1) (D.mul c1 c0)) (D.mul (D.mul c2 c2) a)
  let p0 := D.sub (D.mul c0 c0) (D.mul (D.mul c2 c2) b)
  have r1 : monicQuartic D p3 p2 p1 p0 x1 = D.zero := by
    rw [← mumfordNorm3_eq_monicQuartic D a b c0 c1 c2 x1]
    exact mumfordNorm3_root_of_section_zero D a b c0 c1 c2 x1 y1 hsec1 hcur1
  have r2 : monicQuartic D p3 p2 p1 p0 x2 = D.zero := by
    rw [← mumfordNorm3_eq_monicQuartic D a b c0 c1 c2 x2]
    exact mumfordNorm3_root_of_section_zero D a b c0 c1 c2 x2 y2 hsec2 hcur2
  have r3 : monicQuartic D p3 p2 p1 p0 x3 = D.zero := by
    rw [← mumfordNorm3_eq_monicQuartic D a b c0 c1 c2 x3]
    exact mumfordNorm3_root_of_section_zero D a b c0 c1 c2 x3 y3 hsec3 hcur3
  have rR : monicQuartic D p3 p2 p1 p0 xR = D.zero := by
    rw [← mumfordNorm3_eq_monicQuartic D a b c0 c1 c2 xR]
    exact mumfordNorm3_root_at_neg_target D a b c0 c1 c2 xR yR hsecR hcurR
  intro X
  rw [mumfordNorm3_eq_monicQuartic D a b c0 c1 c2 X]
  exact monicQuartic_eq_divisorProd4 D p3 p2 p1 p0 x1 x2 x3 xR h12 h13 h1R h23 h2R h3R r1 r2 r3 rR X

/-! ## Part B: Canonical Torsion-Height Vanishing & Formal-Group Shift Invariance -/

/-- Multiplicative Bezout lemma: coprimality to `A` and to `B` implies coprimality to `A * B`. -/
theorem bezout_mul_right {M A B : Int}
    (hA : ∃ u1 v1 : Int, u1 * M + v1 * A = 1)
    (hB : ∃ u2 v2 : Int, u2 * M + v2 * B = 1) :
    ∃ u v : Int, u * M + v * (A * B) = 1 := by
  rcases hA with ⟨u1, v1, eA⟩
  rcases hB with ⟨u2, v2, eB⟩
  refine ⟨u1 * u2 * M + u1 * v2 * B + v1 * u2 * A, v1 * v2, ?_⟩
  have hprod : (u1 * M + v1 * A) * (u2 * M + v2 * B) = 1 := by rw [eA, eB]; rfl
  have hexp : (u1 * u2 * M + u1 * v2 * B + v1 * u2 * A) * M + (v1 * v2) * (A * B) =
      (u1 * M + v1 * A) * (u2 * M + v2 * B) := by grind
  rw [hexp, hprod]

/-- Left-symmetric Multiplicative Bezout lemma: coprimality of `N1` and `N2` to `K` implies
coprimality of `N1 * N2` to `K`. -/
theorem bezout_mul_left {N1 N2 K : Int}
    (h1 : ∃ u1 v1 : Int, u1 * N1 + v1 * K = 1)
    (h2 : ∃ u2 v2 : Int, u2 * N2 + v2 * K = 1) :
    ∃ u v : Int, u * (N1 * N2) + v * K = 1 := by
  rcases h1 with ⟨u1, v1, e1⟩
  rcases h2 with ⟨u2, v2, e2⟩
  refine ⟨u1 * u2, u1 * N1 * v2 + v1 * u2 * N2 + v1 * v2 * K, ?_⟩
  have hprod : (u1 * N1 + v1 * K) * (u2 * N2 + v2 * K) = 1 := by rw [e1, e2]; rfl
  have hexp : (u1 * u2) * (N1 * N2) + (u1 * N1 * v2 + v1 * u2 * N2 + v1 * v2 * K) * K =
      (u1 * N1 + v1 * K) * (u2 * N2 + v2 * K) := by grind
  rw [hexp, hprod]

/-- Lifting Bezout coprimality `a * N + b * p = 1` (`gcd(N, p) = 1`) to powers:
`N` and `N^2` are invertible modulo `p^n` for every `n : Nat`. -/
theorem bezout_pow_right {N p : Int} (hcop : ∃ a b : Int, a * N + b * p = 1) :
    ∀ n : Nat, ∃ u v : Int, u * N + v * (p ^ n) = 1 := by
  intro n
  induction n with
  | zero =>
    refine ⟨0, 1, ?_⟩
    simp
  | succ k ih =>
    have hp : p ^ (k + 1) = (p ^ k) * p := Int.pow_succ p k
    rw [hp]
    exact bezout_mul_right ih hcop

theorem bezout_sq_pow {N p : Int} (hcop : ∃ a b : Int, a * N + b * p = 1) (n : Nat) :
    ∃ u v : Int, u * (N * N) + v * (p ^ n) = 1 := by
  have hn := bezout_pow_right hcop n
  exact bezout_mul_left hn hn

/-- Modular cancellation: if `u * M + v * K = 1` and `(M * x) % K = 0`, then `x % K = 0`. -/
theorem mod_eq_zero_of_coprime_mul_mod_eq_zero {M K x u v : Int}
    (hbez : u * M + v * K = 1) (hmx : (M * x) % K = 0) :
    x % K = 0 := by
  rcases Int.dvd_of_emod_eq_zero hmx with ⟨q, hq⟩
  have hdvd : K ∣ x := by
    refine ⟨u * q + v * x, ?_⟩
    calc
      x = 1 * x := (Int.one_mul x).symm
      _ = (u * M + v * K) * x := by rw [hbez]
      _ = u * (M * x) + K * (v * x) := by grind
      _ = u * (K * q) + K * (v * x) := by rw [hq]
      _ = K * (u * q + v * x) := by grind
  exact Int.emod_eq_zero_of_dvd hdvd

/-- A quadratic map `Lambda : G -> Int` valued modulo `K = p^n` on a `Z`-acted pointed set `(G, zeroG, zsmul)`. -/
structure QuadraticMapMod (G : Type) (K : Int) where
  zeroG : G
  zsmul : Int → G → G
  Lambda : G → Int
  map_zero : Lambda zeroG % K = 0
  map_zsmul : ∀ (k : Int) (P : G), Lambda (zsmul k P) % K = (k * k * Lambda P) % K

/-- **Main Theorem B.1 (Canonical Torsion-Height Vanishing Theorem):**
Any quadratic map `Lambda : G -> Z / p^n Z` (`Lambda(k • P) == k^2 Lambda(P) mod p^n`)
vanishes identically (`Lambda(P) % (p^n) = 0`) on every `N`-torsion element (`N • P = 0_G`)
whenever `gcd(N, p) = 1` (`∃ a b : Int, a * N + b * p = 1`). -/
theorem canonical_torsion_height_vanishes {G : Type} {N p : Int} (n : Nat)
    (Q : QuadraticMapMod G (p ^ n))
    (hcop : ∃ a b : Int, a * N + b * p = 1)
    (P : G) (htors : Q.zsmul N P = Q.zeroG) :
    Q.Lambda P % (p ^ n) = 0 := by
  rcases bezout_sq_pow hcop n with ⟨u, v, hbez⟩
  have hscale : Q.Lambda (Q.zsmul N P) % (p ^ n) = ((N * N) * Q.Lambda P) % (p ^ n) :=
    Q.map_zsmul N P
  rw [htors, Q.map_zero] at hscale
  exact mod_eq_zero_of_coprime_mul_mod_eq_zero hbez hscale.symm

/-- **Main Theorem B.2 (Non-Canonical Lift Formal-Group Shift Invariance):**
If `Lambda(X + Y) == Lambda(X) + B(X, Y) + Lambda(Y) (mod p^n)` with `B` linear in its first
argument (`B(N • X, Y) == N * B(X, Y) mod p^n` and `B(0_G, Y) == 0 mod p^n`), then for every
canonical `N`-torsion lift `tildeQ` (`N • tildeQ = 0_G`, `gcd(N, p) = 1`) and arbitrary shift
`Delta`, `Lambda(tildeQ + Delta) % (p^n) = Lambda(Delta) % (p^n)`. -/
theorem noncanonical_lift_shift_only {G : Type} {N p : Int} (n : Nat)
    (Q : QuadraticMapMod G (p ^ n))
    (addG : G → G → G)
    (B : G → G → Int)
    (hB_zero : ∀ Y : G, B Q.zeroG Y % (p ^ n) = 0)
    (hB_zsmul : ∀ (k : Int) (X Y : G), B (Q.zsmul k X) Y % (p ^ n) = (k * B X Y) % (p ^ n))
    (hquad_add : ∀ X Y : G,
      (Q.Lambda (addG X Y) - (Q.Lambda X + B X Y + Q.Lambda Y)) % (p ^ n) = 0)
    (hcop : ∃ a b : Int, a * N + b * p = 1)
    (tildeQ Delta : G) (htors : Q.zsmul N tildeQ = Q.zeroG) :
    Q.Lambda (addG tildeQ Delta) % (p ^ n) = Q.Lambda Delta % (p ^ n) := by
  have hQ0 : Q.Lambda tildeQ % (p ^ n) = 0 :=
    canonical_torsion_height_vanishes n Q hcop tildeQ htors
  rcases bezout_pow_right hcop n with ⟨u, v, hbezN⟩
  have hNB : (N * B tildeQ Delta) % (p ^ n) = 0 := by
    have h1 := hB_zsmul N tildeQ Delta
    rw [htors, hB_zero Delta] at h1
    exact h1.symm
  have hB0 : B tildeQ Delta % (p ^ n) = 0 :=
    mod_eq_zero_of_coprime_mul_mod_eq_zero hbezN hNB
  rcases Int.dvd_of_emod_eq_zero hQ0 with ⟨q1, hq1⟩
  rcases Int.dvd_of_emod_eq_zero hB0 with ⟨q2, hq2⟩
  rcases Int.dvd_of_emod_eq_zero (hquad_add tildeQ Delta) with ⟨q3, hq3⟩
  have hdiff : (p ^ n) ∣ (Q.Lambda (addG tildeQ Delta) - Q.Lambda Delta) := by
    refine ⟨q1 + q2 + q3, ?_⟩
    grind
  have hmod0 : (Q.Lambda (addG tildeQ Delta) - Q.Lambda Delta) % (p ^ n) = 0 :=
    Int.emod_eq_zero_of_dvd hdiff
  rcases Int.dvd_of_emod_eq_zero hmod0 with ⟨q, hq⟩
  have heq : Q.Lambda (addG tildeQ Delta) = Q.Lambda Delta + q * (p ^ n) := by grind
  rw [heq, Int.add_mul_emod_self_right]

end BilinearSection

#print axioms BilinearSection.dr_add_right_cancel
#print axioms BilinearSection.dr_mul_zero
#print axioms BilinearSection.dr_zero_mul
#print axioms BilinearSection.dr_neg_zero
#print axioms BilinearSection.dr_neg_add
#print axioms BilinearSection.dr_mul_neg
#print axioms BilinearSection.dr_neg_mul
#print axioms BilinearSection.dr_neg_neg
#print axioms BilinearSection.dr_neg_mul_neg
#print axioms BilinearSection.dr_sub_self
#print axioms BilinearSection.dr_sub_zero
#print axioms BilinearSection.dr_sub_eq_zero_iff
#print axioms BilinearSection.dr_sub_ne_zero_of_ne
#print axioms BilinearSection.dr_eq_neg_of_add_eq_zero
#print axioms BilinearSection.dr_mul_left_cancel_zero
#print axioms BilinearSection.dr_mul_sub
#print axioms BilinearSection.dr_sub_mul
#print axioms BilinearSection.cyclotomic_quotient_telescope
#print axioms BilinearSection.det4_section_syzygy
#print axioms BilinearSection.monic_section_implies_det_eq_zero
#print axioms BilinearSection.monic_section_implies_det_mod_eq_zero
#print axioms BilinearSection.mumfordNorm3_root_of_section_zero
#print axioms BilinearSection.mumfordNorm3_root_at_neg_target
#print axioms BilinearSection.mumfordNorm3_eq_monicQuartic
#print axioms BilinearSection.dr_sub_add_sub_comm
#print axioms BilinearSection.monicQuartic_factor1
#print axioms BilinearSection.monicCubic_factor1
#print axioms BilinearSection.monicQuad_factor1
#print axioms BilinearSection.monicQuartic_eq_divisorProd4
#print axioms BilinearSection.bilinear_section_implies_mumford_norm
#print axioms BilinearSection.bezout_mul_right
#print axioms BilinearSection.bezout_mul_left
#print axioms BilinearSection.bezout_pow_right
#print axioms BilinearSection.bezout_sq_pow
#print axioms BilinearSection.mod_eq_zero_of_coprime_mul_mod_eq_zero
#print axioms BilinearSection.canonical_torsion_height_vanishes
#print axioms BilinearSection.noncanonical_lift_shift_only
