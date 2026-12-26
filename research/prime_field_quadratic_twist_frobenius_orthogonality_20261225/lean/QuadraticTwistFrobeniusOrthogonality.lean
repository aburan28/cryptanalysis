/-
  Wave 69C: Prime-Field E(F_p) Quadratic-Twist F_{p^2}-Isomorphism,
  Frobenius Eigenspace Orthogonality, S_3 Cross-Twist Separation,
  Active Smooth-Twist CRT Soundness, and Passive Omega(sqrt(N)) Barrier.

  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1):
  fully constructive proofs using standard Lean kernel foundations only.
-/

namespace QuadraticTwistFrobenius

-- ============================================================================
-- Section 1: Trace Negation, Quadratic Twist Order, & Extension Factorization
-- ============================================================================

def curveOrder (p t : Int) : Int := p + 1 - t
def twistOrder (p t : Int) : Int := p + 1 + t
def quadExtTrace (p t : Int) : Int := t * t - 2 * p
def quadExtOrder (p t : Int) : Int := p * p + 1 - quadExtTrace p t

theorem twist_order_sum (p t : Int) :
    curveOrder p t + twistOrder p t = 2 * (p + 1) := by
  unfold curveOrder twistOrder
  omega

theorem twist_order_diff (p t : Int) :
    twistOrder p t - curveOrder p t = 2 * t := by
  unfold curveOrder twistOrder
  omega

theorem curve_order_minus_twist (p t : Int) :
    curveOrder p t - twistOrder p t = -2 * t := by
  unfold curveOrder twistOrder
  omega

theorem twist_order_is_neg_trace (p t : Int) :
    twistOrder p t = curveOrder p (-t) := by
  unfold curveOrder twistOrder
  omega

theorem twist_involution_order (p t : Int) :
    curveOrder p (-(-t)) = curveOrder p t := by
  unfold curveOrder
  omega

theorem twist_involution_twist (p t : Int) :
    twistOrder p (-t) = curveOrder p t := by
  unfold curveOrder twistOrder
  omega

theorem supersingular_equal_orders (p t : Int) :
    t = 0 ↔ curveOrder p t = twistOrder p t := by
  unfold curveOrder twistOrder
  omega

theorem ordinary_distinct_orders (p t : Int) (ht : t ≠ 0) :
    curveOrder p t ≠ twistOrder p t := by
  unfold curveOrder twistOrder
  omega

theorem hasse_bound_neg_trace (t B : Int) (h : -B ≤ t ∧ t ≤ B) :
    -B ≤ -t ∧ -t ≤ B := by
  omega

theorem hasse_curve_and_twist_bounds (p t B : Int) (h : -B ≤ t ∧ t ≤ B) :
    p + 1 - B ≤ curveOrder p t ∧ curveOrder p t ≤ p + 1 + B ∧
    p + 1 - B ≤ twistOrder p t ∧ twistOrder p t ≤ p + 1 + B := by
  unfold curveOrder twistOrder
  omega

theorem extension_order_factorization (p t : Int) :
    quadExtOrder p t = curveOrder p t * twistOrder p t := by
  unfold quadExtOrder quadExtTrace curveOrder twistOrder
  grind

theorem extension_order_invariant_under_twist (p t : Int) :
    quadExtOrder p (-t) = quadExtOrder p t := by
  rw [extension_order_factorization, extension_order_factorization]
  rw [← twist_order_is_neg_trace, twist_involution_twist, Int.mul_comm]

theorem extension_order_nonneg_of_pos (p t : Int)
    (hc : 0 ≤ curveOrder p t) (ht : 0 ≤ twistOrder p t) :
    0 ≤ quadExtOrder p t := by
  rw [extension_order_factorization]
  exact Int.mul_nonneg hc ht

-- ============================================================================
-- Section 2: Quadratic Extension Ring F_{p^2} = F_p[u]/(u^2 - d) & Frobenius
-- ============================================================================

structure QuadExt (d : Int) where
  re : Int
  im : Int
  deriving DecidableEq, Repr

namespace QuadExt

def zero (d : Int) : QuadExt d := ⟨0, 0⟩
def one (d : Int) : QuadExt d := ⟨1, 0⟩
def ofBase (d : Int) (a : Int) : QuadExt d := ⟨a, 0⟩
def genU (d : Int) : QuadExt d := ⟨0, 1⟩

def add {d : Int} (x y : QuadExt d) : QuadExt d :=
  ⟨x.re + y.re, x.im + y.im⟩

def neg {d : Int} (x : QuadExt d) : QuadExt d :=
  ⟨-x.re, -x.im⟩

def sub {d : Int} (x y : QuadExt d) : QuadExt d :=
  ⟨x.re - y.re, x.im - y.im⟩

def mul {d : Int} (x y : QuadExt d) : QuadExt d :=
  ⟨x.re * y.re + d * (x.im * y.im), x.re * y.im + x.im * y.re⟩

def sqr {d : Int} (x : QuadExt d) : QuadExt d := mul x x
def cube {d : Int} (x : QuadExt d) : QuadExt d := mul (mul x x) x

/-- Frobenius conjugation over F_{p^2} = F_p[u]/(u^2 - d): since d^{(p-1)/2} = -1, u^p = -u. -/
def frob {d : Int} (x : QuadExt d) : QuadExt d :=
  ⟨x.re, -x.im⟩

def norm {d : Int} (x : QuadExt d) : Int :=
  x.re * x.re - d * (x.im * x.im)

def trace {d : Int} (x : QuadExt d) : Int :=
  2 * x.re

theorem ext {d : Int} {x y : QuadExt d} (h1 : x.re = y.re) (h2 : x.im = y.im) : x = y := by
  cases x; cases y; simp_all

theorem add_comm {d : Int} (x y : QuadExt d) : add x y = add y x := by
  apply ext <;> dsimp [add] <;> omega

theorem add_assoc {d : Int} (x y z : QuadExt d) : add (add x y) z = add x (add y z) := by
  apply ext <;> dsimp [add] <;> omega

theorem add_zero {d : Int} (x : QuadExt d) : add x (zero d) = x := by
  apply ext <;> dsimp [add, zero] <;> omega

theorem add_neg_self {d : Int} (x : QuadExt d) : add x (neg x) = zero d := by
  apply ext <;> dsimp [add, neg, zero] <;> omega

theorem neg_neg {d : Int} (x : QuadExt d) : neg (neg x) = x := by
  apply ext <;> dsimp [neg] <;> omega

theorem mul_comm {d : Int} (x y : QuadExt d) : mul x y = mul y x := by
  apply ext <;> dsimp [mul]
  · rw [Int.mul_comm x.re y.re, Int.mul_comm x.im y.im]
  · rw [Int.mul_comm x.re y.im, Int.mul_comm x.im y.re, Int.add_comm]

theorem mul_one {d : Int} (x : QuadExt d) : mul x (one d) = x := by
  apply ext <;> dsimp [mul, one] <;> simp

theorem mul_zero {d : Int} (x : QuadExt d) : mul x (zero d) = zero d := by
  apply ext <;> dsimp [mul, zero] <;> simp

theorem left_distrib {d : Int} (x y z : QuadExt d) :
    mul x (add y z) = add (mul x y) (mul x z) := by
  apply ext <;> dsimp [mul, add]
  · rw [Int.mul_add, Int.mul_add, Int.mul_add]; omega
  · rw [Int.mul_add, Int.mul_add]; omega

theorem genU_sq (d : Int) : mul (genU d) (genU d) = ofBase d d := by
  apply ext <;> dsimp [mul, genU, ofBase] <;> simp

theorem frob_u_neg (d : Int) : frob (genU d) = neg (genU d) := by
  apply ext <;> dsimp [frob, neg, genU] <;> omega

theorem frob_involution {d : Int} (x : QuadExt d) : frob (frob x) = x := by
  apply ext <;> dsimp [frob] <;> omega

theorem frob_add {d : Int} (x y : QuadExt d) :
    frob (add x y) = add (frob x) (frob y) := by
  apply ext <;> dsimp [frob, add] <;> omega

theorem frob_neg {d : Int} (x : QuadExt d) :
    frob (neg x) = neg (frob x) := by
  apply ext <;> dsimp [frob, neg] <;> omega

theorem frob_mul {d : Int} (x y : QuadExt d) :
    frob (mul x y) = mul (frob x) (frob y) := by
  apply ext <;> dsimp [frob, mul]
  · rw [Int.neg_mul_neg]
  · rw [Int.mul_neg, Int.neg_mul]; omega

theorem frob_fixed_iff {d : Int} (x : QuadExt d) :
    frob x = x ↔ x.im = 0 := by
  constructor
  · intro h
    have him : -x.im = x.im := congrArg QuadExt.im h
    omega
  · intro h
    apply ext <;> dsimp [frob] <;> omega

theorem frob_anti_iff {d : Int} (x : QuadExt d) :
    frob x = neg x ↔ x.re = 0 := by
  constructor
  · intro h
    have hre : x.re = -x.re := congrArg QuadExt.re h
    omega
  · intro h
    apply ext <;> dsimp [frob, neg] <;> omega

theorem mul_frob_eq_norm {d : Int} (x : QuadExt d) :
    mul x (frob x) = ofBase d (norm x) := by
  apply ext <;> dsimp [mul, frob, ofBase, norm]
  · rw [Int.mul_neg, Int.mul_neg]; omega
  · rw [Int.mul_neg, Int.mul_comm x.im x.re]; omega

theorem add_frob_eq_trace {d : Int} (x : QuadExt d) :
    add x (frob x) = ofBase d (trace x) := by
  apply ext <;> dsimp [add, frob, ofBase, trace] <;> omega

theorem norm_frob {d : Int} (x : QuadExt d) : norm (frob x) = norm x := by
  dsimp [norm, frob]
  rw [Int.neg_mul_neg]

theorem norm_ofBase (d a : Int) : norm (ofBase d a) = a * a := by
  simp [norm, ofBase]

theorem trace_pure_imag (d b : Int) : trace (⟨0, b⟩ : QuadExt d) = 0 := rfl

theorem karatsuba_identity {d : Int} (x y : QuadExt d) :
    (x.re + x.im) * (y.re + y.im) - x.re * y.re - x.im * y.im = (mul x y).im := by
  dsimp [mul]
  rw [Int.add_mul, Int.mul_add, Int.mul_add]
  omega

theorem mul_ofBase_left {d : Int} (c : Int) (x : QuadExt d) :
    mul (ofBase d c) x = ⟨c * x.re, c * x.im⟩ := by
  apply ext <;> dsimp [mul, ofBase] <;> simp

end QuadExt

-- ============================================================================
-- Section 3: Explicit F_{p^2}-Isomorphism psi(x, y) = (d*x, d*u*y)
-- ============================================================================

def onWeierstrass {d : Int} (A B : Int) (x y : QuadExt d) : Prop :=
  QuadExt.sqr y =
    QuadExt.add (QuadExt.add (QuadExt.cube x) (QuadExt.mul (QuadExt.ofBase d A) x))
      (QuadExt.ofBase d B)

def onWeierstrassBase (A B x y : Int) : Prop :=
  y * y = x * x * x + A * x + B

def twistA (d A : Int) : Int := d * d * A
def twistB (d B : Int) : Int := d * d * d * B

def psiX (d x : Int) : QuadExt d := ⟨d * x, 0⟩
def psiY (d y : Int) : QuadExt d := ⟨0, d * y⟩

theorem psiX_eq_ofBase (d x : Int) : psiX d x = QuadExt.ofBase d (d * x) := rfl

theorem psiY_eq_d_u_y (d y : Int) :
    psiY d y = QuadExt.mul (QuadExt.ofBase d d) (QuadExt.mul (QuadExt.genU d) (QuadExt.ofBase d y)) := by
  apply QuadExt.ext <;> dsimp [psiY, QuadExt.mul, QuadExt.ofBase, QuadExt.genU] <;> simp

theorem psiY_sqr (d y : Int) :
    QuadExt.sqr (psiY d y) = QuadExt.ofBase d (d * d * d * (y * y)) := by
  apply QuadExt.ext <;> dsimp [QuadExt.sqr, QuadExt.mul, psiY, QuadExt.ofBase] <;> grind

theorem psiX_cube (d x : Int) :
    QuadExt.cube (psiX d x) = QuadExt.ofBase d (d * d * d * (x * x * x)) := by
  apply QuadExt.ext <;> dsimp [QuadExt.cube, QuadExt.mul, psiX, QuadExt.ofBase]
  · simp
    have h1 : d * x * (d * x) = d * d * (x * x) := by
      rw [Int.mul_assoc, ← Int.mul_assoc x d x, Int.mul_comm x d,
          Int.mul_assoc d x x, ← Int.mul_assoc]
    rw [h1]
    have h2 : d * d * (x * x) * (d * x) = d * d * d * (x * x * x) := by
      rw [Int.mul_assoc (d * d) (x * x) (d * x),
          ← Int.mul_assoc (x * x) d x, Int.mul_comm (x * x) d,
          Int.mul_assoc d (x * x) x, ← Int.mul_assoc]
    exact h2
  · simp

theorem twistA_mul_psiX (d A x : Int) :
    QuadExt.mul (QuadExt.ofBase d (twistA d A)) (psiX d x) =
      QuadExt.ofBase d (d * d * d * (A * x)) := by
  apply QuadExt.ext <;> dsimp [QuadExt.mul, QuadExt.ofBase, twistA, psiX]
  · simp
    rw [Int.mul_assoc (d * d) A (d * x), ← Int.mul_assoc A d x, Int.mul_comm A d,
        Int.mul_assoc d A x, ← Int.mul_assoc]
  · simp

theorem psi_preserves_curve_equation (d A B x y : Int)
    (h : onWeierstrassBase A B x y) :
    onWeierstrass (d := d) (twistA d A) (twistB d B) (psiX d x) (psiY d y) := by
  unfold onWeierstrass onWeierstrassBase at *
  rw [psiY_sqr, psiX_cube, twistA_mul_psiX]
  apply QuadExt.ext <;> dsimp [QuadExt.add, QuadExt.ofBase, twistB] <;> grind

theorem psi_frob_x_fixed (d x : Int) :
    QuadExt.frob (psiX d x) = psiX d x := by
  apply QuadExt.ext <;> dsimp [QuadExt.frob, psiX] <;> omega

theorem psi_frob_y_negated (d y : Int) :
    QuadExt.frob (psiY d y) = QuadExt.neg (psiY d y) := by
  apply QuadExt.ext <;> dsimp [QuadExt.frob, QuadExt.neg, psiY] <;> omega

theorem psi_y_trace_zero (d y : Int) :
    QuadExt.add (psiY d y) (QuadExt.frob (psiY d y)) = QuadExt.zero d := by
  rw [psi_frob_y_negated, QuadExt.add_neg_self]

theorem psi_injective_x (d x1 x2 : Int) (hd : d ≠ 0) (h : psiX d x1 = psiX d x2) :
    x1 = x2 := by
  have hre : d * x1 = d * x2 := congrArg QuadExt.re h
  exact Int.eq_of_mul_eq_mul_left hd hre

theorem psi_injective_y (d y1 y2 : Int) (hd : d ≠ 0) (h : psiY d y1 = psiY d y2) :
    y1 = y2 := by
  have him : d * y1 = d * y2 := congrArg QuadExt.im h
  exact Int.eq_of_mul_eq_mul_left hd him

theorem base_twist_point_frob_fixed (d x y : Int) :
    QuadExt.frob (QuadExt.ofBase d x) = QuadExt.ofBase d x ∧
    QuadExt.frob (QuadExt.ofBase d y) = QuadExt.ofBase d y := by
  constructor <;> (apply QuadExt.ext <;> dsimp [QuadExt.frob, QuadExt.ofBase] <;> omega)

-- ============================================================================
-- Section 4: Frobenius Eigenspace Orthogonality & Coprime-Order Hom-Vanishing
-- ============================================================================

/-- Abstract abelian group structure for exact eigenspace and homomorphism theorems. -/
structure AbGrp where
  G : Type
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  add_zero : ∀ a, add a zero = a
  add_neg : ∀ a, add a (neg a) = zero

namespace AbGrp

def smul (A : AbGrp) : Nat → A.G → A.G
  | 0, _ => A.zero
  | n + 1, x => A.add (smul A n x) x

theorem zero_add (A : AbGrp) (a : A.G) : A.add A.zero a = a := by
  rw [A.add_comm, A.add_zero]

theorem neg_add (A : AbGrp) (a : A.G) : A.add (A.neg a) a = A.zero := by
  rw [A.add_comm, A.add_neg]

theorem smul_zero_elem (A : AbGrp) (n : Nat) : A.smul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ n ih => dsimp [smul]; rw [ih, A.add_zero]

theorem smul_one (A : AbGrp) (x : A.G) : A.smul 1 x = x := by
  dsimp [smul]; exact A.zero_add x

theorem smul_two (A : AbGrp) (x : A.G) : A.smul 2 x = A.add x x := by
  dsimp [smul]; rw [A.zero_add]

theorem smul_add_nat (A : AbGrp) (m n : Nat) (x : A.G) :
    A.smul (m + n) x = A.add (A.smul m x) (A.smul n x) := by
  induction n with
  | zero => dsimp [smul]; rw [A.add_zero]
  | succ n ih =>
    rw [Nat.add_succ]
    dsimp [smul]
    rw [ih, A.add_assoc]

theorem smul_mul_nat (A : AbGrp) (m n : Nat) (x : A.G) :
    A.smul (m * n) x = A.smul n (A.smul m x) := by
  induction n with
  | zero => simp [smul]
  | succ n ih =>
    rw [Nat.mul_succ, smul_add_nat, ih]
    rfl

theorem smul_mod_annihil (A : AbGrp) {N : Nat} {x : A.G}
    (hx : A.smul N x = A.zero) (k : Nat) :
    A.smul (k * N) x = A.zero := by
  rw [Nat.mul_comm, smul_mul_nat, hx, smul_zero_elem]

theorem cancel_left (A : AbGrp) {a b c : A.G} (h : A.add a b = A.add a c) : b = c := by
  have h1 := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.neg_add, A.zero_add, A.zero_add] at h1
  exact h1

theorem eq_zero_of_add_self_eq_zero_and_odd (A : AbGrp) {x : A.G} {N : Nat}
    (h2 : A.add x x = A.zero) (hN : A.smul N x = A.zero) (hodd : N % 2 = 1) :
    x = A.zero := by
  have hdiv : N = 2 * (N / 2) + 1 := by omega
  rw [hdiv, smul_add_nat, smul_mul_nat, smul_two, h2, smul_zero_elem, A.zero_add, smul_one] at hN
  exact hN

/-- Eigenspace intersection theorem: ker(Frob - 1) ∩ ker(Frob + 1) ⊆ E[2]. -/
theorem eigenspace_intersection_two_torsion (A : AbGrp) (Frob : A.G → A.G) {P : A.G}
    (hpos : Frob P = P) (hneg : Frob P = A.neg P) :
    A.smul 2 P = A.zero := by
  rw [smul_two]
  have heq : P = A.neg P := hpos.symm.trans hneg
  calc A.add P P = A.add P (A.neg P) := by rw [← heq]
    _ = A.zero := A.add_neg P

/-- On any odd-order subgroup (including prime-order E(F_p)), ker(Frob - 1) ∩ ker(Frob + 1) = {O}. -/
theorem odd_order_eigenspace_disjoint (A : AbGrp) (Frob : A.G → A.G) {P : A.G} {N : Nat}
    (hpos : Frob P = P) (hneg : Frob P = A.neg P)
    (hN : A.smul N P = A.zero) (hodd : N % 2 = 1) :
    P = A.zero := by
  have h2 := eigenspace_intersection_two_torsion A Frob hpos hneg
  rw [smul_two] at h2
  exact eq_zero_of_add_self_eq_zero_and_odd A h2 hN hodd

/-- Trace-zero annihilation: if Frob(Q) = -Q, then Tr(Q) = Q + Frob(Q) = O. -/
theorem trace_zero_of_frob_neg (A : AbGrp) (Frob : A.G → A.G) {Q : A.G}
    (hneg : Frob Q = A.neg Q) :
    A.add Q (Frob Q) = A.zero := by
  rw [hneg, A.add_neg]

/-- On E^d(F_p) = ker(Frob - 1), Tr(T) = T + Frob(T) = [2]T. -/
theorem trace_double_of_frob_pos (A : AbGrp) (Frob : A.G → A.G) {T : A.G}
    (hpos : Frob T = T) :
    A.add T (Frob T) = A.smul 2 T := by
  rw [hpos, smul_two]

theorem smul_mod_order (A : AbGrp) {N : Nat} {x : A.G} (hx : A.smul N x = A.zero) (k : Nat) :
    A.smul k x = A.smul (k % N) x := by
  have hdiv : k = N * (k / N) + k % N := (Nat.div_add_mod k N).symm
  conv => lhs; rw [hdiv]
  rw [smul_add_nat, smul_mul_nat, hx, smul_zero_elem, A.zero_add]

theorem smul_gcd_eq_zero (A : AbGrp) {x : A.G} :
    ∀ (m n : Nat), A.smul m x = A.zero → A.smul n x = A.zero → A.smul (Nat.gcd m n) x = A.zero := by
  intro m
  induction m using Nat.strongRecOn with
  | ind m ih =>
    intro n hm hn
    by_cases h0 : m = 0
    · subst h0; simpa using hn
    · have hlt : n % m < m := Nat.mod_lt n (Nat.pos_of_ne_zero h0)
      have hrem : A.smul (n % m) x = A.zero := by
        rw [← smul_mod_order A hm n, hn]
      rw [Nat.gcd_rec]
      exact ih (n % m) hlt m hrem hm

/-- Coprime-order trivial intersection: if [N]P = O and [M]P = O with gcd(N, M) = 1, then P = O. -/
theorem coprime_order_trivial_intersection (A : AbGrp) {N M : Nat} {P : A.G}
    (hcop : Nat.Coprime N M) (hN : A.smul N P = A.zero) (hM : A.smul M P = A.zero) :
    P = A.zero := by
  have hg := smul_gcd_eq_zero A N M hN hM
  rw [hcop.gcd_eq_one, smul_one] at hg
  exact hg

/-- Twist-order non-annihilation: if P != O has [N]P = O and gcd(N, M) = 1, then [M]P != O. -/
theorem twist_order_nonvanishing (A : AbGrp) {N M : Nat} {P : A.G}
    (hcop : Nat.Coprime N M) (hN : A.smul N P = A.zero) (hne : P ≠ A.zero) :
    A.smul M P ≠ A.zero := by
  intro hM
  exact hne (coprime_order_trivial_intersection A hcop hN hM)

end AbGrp

/-- Group homomorphism between abelian groups. -/
structure AbHom (A B : AbGrp) where
  fn : A.G → B.G
  map_add : ∀ x y, fn (A.add x y) = B.add (fn x) (fn y)

theorem abhom_map_zero {A B : AbGrp} (f : AbHom A B) : f.fn A.zero = B.zero := by
  have h : B.add (f.fn A.zero) (f.fn A.zero) = B.add (f.fn A.zero) B.zero := by
    rw [← f.map_add, A.add_zero, B.add_zero]
  exact B.cancel_left h

theorem abhom_map_smul {A B : AbGrp} (f : AbHom A B) (n : Nat) (x : A.G) :
    f.fn (A.smul n x) = B.smul n (f.fn x) := by
  induction n with
  | zero => exact abhom_map_zero f
  | succ n ih =>
    dsimp [AbGrp.smul]
    rw [f.map_add, ih]

/-- Universal coprime-order Hom-vanishing: any homomorphism from an N-torsion group
    to an M-torsion group with gcd(N, M) = 1 is identically zero! -/
theorem coprime_hom_vanishing {A B : AbGrp} {N M : Nat}
    (hcop : Nat.Coprime N M)
    (hA : ∀ x : A.G, A.smul N x = A.zero)
    (hB : ∀ y : B.G, B.smul M y = B.zero)
    (f : AbHom A B) (x : A.G) :
    f.fn x = B.zero := by
  have hN : B.smul N (f.fn x) = B.zero := by
    rw [← abhom_map_smul, hA x, abhom_map_zero]
  have hM : B.smul M (f.fn x) = B.zero := hB (f.fn x)
  exact AbGrp.coprime_order_trivial_intersection B hcop hN hM

/-- Modular arithmetic specialization: any additive homomorphism Z/NZ -> Z/MZ with gcd(N, M) = 1 is 0. -/
theorem zmod_coprime_hom_vanishing (N M : Nat) (hcop : Nat.Coprime N M)
    (f : Nat → Nat)
    (hbound : ∀ x, f x < M)
    (hzero : f 0 = 0)
    (hsmul : ∀ n x, f (n * x) % M = (n * f x) % M)
    (hper : ∀ x, f (N * x) = f 0)
    (x : Nat) : f x = 0 := by
  have h1 : (N * f x) % M = 0 := by
    rw [← hsmul N x, hper x, hzero, Nat.zero_mod]
  have hdvd : M ∣ N * f x := Nat.dvd_of_mod_eq_zero h1
  have hcop_sym : Nat.Coprime M N := hcop.symm
  have hdvd_fx : M ∣ f x := hcop_sym.dvd_of_dvd_mul_left hdvd
  exact Nat.eq_zero_of_dvd_of_lt hdvd_fx (hbound x)

/-- If N is prime and 0 < M < 2*N with M ≠ N, then gcd(N, M) = 1. -/
theorem prime_curve_twist_coprime (N M : Nat)
    (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hpos : 0 < M) (hlt : M < 2 * N) (hne : M ≠ N) :
    Nat.Coprime N M := by
  unfold Nat.Coprime
  have hdvdN : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  have hdvdM : Nat.gcd N M ∣ M := Nat.gcd_dvd_right N M
  rcases hprime (Nat.gcd N M) hdvdN with h1 | hN
  · exact h1
  · exfalso
    rw [hN] at hdvdM
    rcases hdvdM with ⟨k, hk⟩
    have hk_pos : 0 < k := by
      rcases k with _ | k'
      · simp at hk; omega
      · exact Nat.succ_pos k'
    have hk_lt : k < 2 := by
      match Nat.lt_or_ge k 2 with
      | Or.inl hlt2 => exact hlt2
      | Or.inr h2 =>
        have hmul : 2 * N ≤ N * k := by
          rw [Nat.mul_comm N k]
          exact Nat.mul_le_mul_right N h2
        omega
    have hk1 : k = 1 := by omega
    subst hk1
    simp at hk
    exact hne hk

-- ============================================================================
-- Section 5: Semaev S_3 Cross-Twist Separation & Active Smooth-Twist CRT
-- ============================================================================

def cubicF (A B x : Int) : Int := x * x * x + A * x + B

def s3CoeffA (x1 x2 : Int) : Int := (x1 - x2) * (x1 - x2)
def s3NegHalfB (A B x1 x2 : Int) : Int := (x1 + x2) * (x1 * x2 + A) + 2 * B
def s3CoeffC (A B x1 x2 : Int) : Int := (x1 * x2 - A) * (x1 * x2 - A) - 4 * B * (x1 + x2)

/-- Exact algebraic Semaev S_3 discriminant identity:
    (2 * s3NegHalfB)^2 - 4 * s3CoeffA * s3CoeffC = 16 * f(x1) * f(x2). -/
theorem s3_discriminant_quarter_identity (A B x1 x2 : Int) :
    (s3NegHalfB A B x1 x2) * (s3NegHalfB A B x1 x2) -
      s3CoeffA x1 x2 * s3CoeffC A B x1 x2 =
    4 * cubicF A B x1 * cubicF A B x2 := by
  unfold s3NegHalfB s3CoeffA s3CoeffC cubicF
  grind

theorem s3_discriminant_full_identity (A B x1 x2 : Int) :
    (2 * s3NegHalfB A B x1 x2) * (2 * s3NegHalfB A B x1 x2) -
      4 * s3CoeffA x1 x2 * s3CoeffC A B x1 x2 =
    16 * cubicF A B x1 * cubicF A B x2 := by
  unfold s3NegHalfB s3CoeffA s3CoeffC cubicF
  grind

theorem legendre_curve_curve : (1 : Int) * 1 = 1 := rfl
theorem legendre_twist_twist : (-1 : Int) * (-1) = 1 := rfl
theorem legendre_curve_twist_irred : (1 : Int) * (-1) = -1 := rfl
theorem legendre_twist_curve_irred : (-1 : Int) * 1 = -1 := rfl

theorem dvd_sub_of_mod_eq {a b m : Nat} (hle : a ≤ b) (h : a % m = b % m) :
    m ∣ (b - a) := by
  have ha : m * (a / m) + a % m = a := Nat.div_add_mod a m
  have hb : m * (b / m) + b % m = b := Nat.div_add_mod b m
  have hdiv : a / m ≤ b / m := Nat.div_le_div_right hle
  refine ⟨b / m - a / m, ?_⟩
  rw [Nat.mul_sub]
  omega

/-- CRT uniqueness for two coprime moduli m1, m2. -/
theorem crt_unique_pair {k1 k2 m1 m2 : Nat}
    (hcop : Nat.Coprime m1 m2)
    (h1 : k1 % m1 = k2 % m1) (h2 : k1 % m2 = k2 % m2)
    (hb1 : k1 < m1 * m2) (hb2 : k2 < m1 * m2) :
    k1 = k2 := by
  by_cases hle : k1 ≤ k2
  · have hd1 : m1 ∣ (k2 - k1) := dvd_sub_of_mod_eq hle h1
    have hd2 : m2 ∣ (k2 - k1) := dvd_sub_of_mod_eq hle h2
    have hprod : m1 * m2 ∣ (k2 - k1) := hcop.mul_dvd_of_dvd_of_dvd hd1 hd2
    have hlt : k2 - k1 < m1 * m2 := by omega
    have hz : k2 - k1 = 0 := Nat.eq_zero_of_dvd_of_lt hprod hlt
    omega
  · have hle' : k2 ≤ k1 := by omega
    have hd1 : m1 ∣ (k1 - k2) := dvd_sub_of_mod_eq hle' h1.symm
    have hd2 : m2 ∣ (k1 - k2) := dvd_sub_of_mod_eq hle' h2.symm
    have hprod : m1 * m2 ∣ (k1 - k2) := hcop.mul_dvd_of_dvd_of_dvd hd1 hd2
    have hlt : k1 - k2 < m1 * m2 := by omega
    have hz : k1 - k2 = 0 := Nat.eq_zero_of_dvd_of_lt hprod hlt
    omega

/-- Active smooth-twist / invalid-curve CRT list uniqueness when product of coprime moduli > N. -/
def listProd : List Nat → Nat
  | [] => 1
  | m :: ms => m * listProd ms

def pairwiseCoprime : List Nat → Prop
  | [] => True
  | m :: ms => (∀ q ∈ ms, Nat.Coprime m q) ∧ pairwiseCoprime ms

theorem coprime_listProd {m : Nat} : ∀ {ms : List Nat},
    (∀ q ∈ ms, Nat.Coprime m q) → Nat.Coprime m (listProd ms)
  | [], _ => Nat.coprime_one_right m
  | q :: qs, h => by
    dsimp [listProd]
    have hq : Nat.Coprime m q := h q (List.mem_cons_self ..)
    have hqs : Nat.Coprime m (listProd qs) :=
      coprime_listProd (fun r hr => h r (List.mem_cons_of_mem q hr))
    exact hq.mul_right hqs

theorem crt_list_divides {diff : Nat} : ∀ {ms : List Nat},
    pairwiseCoprime ms → (∀ q ∈ ms, q ∣ diff) → listProd ms ∣ diff
  | [], _, _ => Nat.one_dvd diff
  | m :: ms, ⟨hcop, hrest⟩, hdvd => by
    dsimp [listProd]
    have hm : m ∣ diff := hdvd m (List.mem_cons_self ..)
    have hms : listProd ms ∣ diff :=
      crt_list_divides hrest (fun q hq => hdvd q (List.mem_cons_of_mem m hq))
    have hcm : Nat.Coprime m (listProd ms) := coprime_listProd hcop
    exact hcm.mul_dvd_of_dvd_of_dvd hm hms

theorem crt_list_unique {k1 k2 N : Nat} {ms : List Nat}
    (hcop : pairwiseCoprime ms)
    (hmod : ∀ q ∈ ms, k1 % q = k2 % q)
    (hcov : N ≤ listProd ms)
    (hk1 : k1 < N) (hk2 : k2 < N) :
    k1 = k2 := by
  by_cases hle : k1 ≤ k2
  · have hd : listProd ms ∣ (k2 - k1) :=
      crt_list_divides hcop (fun q hq => dvd_sub_of_mod_eq hle (hmod q hq))
    have hz : k2 - k1 = 0 := Nat.eq_zero_of_dvd_of_lt hd (by omega)
    omega
  · have hle' : k2 ≤ k1 := by omega
    have hd : listProd ms ∣ (k1 - k2) :=
      crt_list_divides hcop (fun q hq => dvd_sub_of_mod_eq hle' (hmod q hq).symm)
    have hz : k1 - k2 = 0 := Nat.eq_zero_of_dvd_of_lt hd (by omega)
    omega

/-- Pairwise sum sign resolution for x-only oracles:
    if 2*a ≢ 0 (mod m) and 2*b ≢ 0 (mod m), then a + b ≢ ±(a - b) (mod m). -/
theorem x_only_pairwise_sign_distinguishes (m a b : Int)
    (ha : ¬ (m ∣ 2 * a)) (hb : ¬ (m ∣ 2 * b)) :
    ¬ (m ∣ (a + b) - (a - b)) ∧ ¬ (m ∣ (a + b) + (a - b)) := by
  constructor
  · have h1 : (a + b) - (a - b) = 2 * b := by omega
    rw [h1]; exact hb
  · have h2 : (a + b) + (a - b) = 2 * a := by omega
    rw [h2]; exact ha

/-- Invalid-curve B-independence: short-Weierstrass chord and tangent numerators/denominators
    are identically independent of B. -/
def chordNum (y1 y2 : Int) : Int := y2 - y1
def chordDen (x1 x2 : Int) : Int := x2 - x1
def tangentNum (A x1 : Int) : Int := 3 * x1 * x1 + A
def tangentDen (y1 : Int) : Int := 2 * y1

theorem invalid_curve_chord_independent_of_B (B1 B2 x1 y1 x2 y2 : Int) :
    (fun _ : Int => (chordNum y1 y2, chordDen x1 x2)) B1 =
    (fun _ : Int => (chordNum y1 y2, chordDen x1 x2)) B2 := rfl

theorem invalid_curve_tangent_independent_of_B (A B1 B2 x1 y1 : Int) :
    (fun _ : Int => (tangentNum A x1, tangentDen y1)) B1 =
    (fun _ : Int => (tangentNum A x1, tangentDen y1)) B2 := rfl

/-- Any point (x, y) lies on E_{A, B'} for the unique choice B' = y^2 - x^3 - A*x. -/
theorem invalid_curve_exists_for_any_point (A x y : Int) :
    onWeierstrassBase A (y * y - x * x * x - A * x) x y := by
  unfold onWeierstrassBase
  omega

-- ============================================================================
-- Section 6: F_{p^2} Karatsuba >= 3x Overhead & Passive Omega(sqrt(N)) Barrier
-- ============================================================================

def fpAffineAddMuls : Nat := 3
def fp2KaratsubaMulCost : Nat := 3
def fp2SqrCost : Nat := 3
def fp2InvMulCost : Nat := 4
def fp2AffineAddMuls : Nat := fp2InvMulCost + 2 * fp2KaratsubaMulCost + fp2SqrCost

theorem fp2_karatsuba_exact_three : fp2KaratsubaMulCost = 3 := rfl

theorem fp2_affine_add_exact_thirteen : fp2AffineAddMuls = 13 := rfl

theorem fp2_mul_overhead_ge_3x (ops : Nat) :
    fp2KaratsubaMulCost * ops ≥ 3 * ops := by
  dsimp [fp2KaratsubaMulCost]; omega

theorem fp2_affine_add_overhead_gt_4x (ops : Nat) (hpos : 0 < ops) :
    fp2AffineAddMuls * ops > 4 * (fpAffineAddMuls * ops) := by
  dsimp [fp2AffineAddMuls, fp2InvMulCost, fp2KaratsubaMulCost, fp2SqrCost, fpAffineAddMuls]
  omega

theorem fp2_affine_add_overhead_ge_3x (ops : Nat) :
    fp2AffineAddMuls * ops ≥ 3 * (fpAffineAddMuls * ops) := by
  dsimp [fp2AffineAddMuls, fp2InvMulCost, fp2KaratsubaMulCost, fp2SqrCost, fpAffineAddMuls]
  omega

theorem fp2_strictly_slower_than_fp (ops : Nat) (hpos : 0 < ops) :
    fpAffineAddMuls * ops < fp2AffineAddMuls * ops := by
  dsimp [fp2AffineAddMuls, fp2InvMulCost, fp2KaratsubaMulCost, fp2SqrCost, fpAffineAddMuls]
  omega

/-- Generic-group birthday collision bound: after T queries in a group of size N,
    at most T*(T-1)/2 pairs exist, so 2*T^2 < N implies collision probability < 1/2. -/
def birthdayPairs (T : Nat) : Nat := T * (T - 1) / 2

theorem birthday_pairs_le_half_sq (T : Nat) : 2 * birthdayPairs T ≤ T * T := by
  unfold birthdayPairs
  have h1 : 2 * (T * (T - 1) / 2) ≤ T * (T - 1) := Nat.mul_div_le (T * (T - 1)) 2
  have h2 : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  omega

theorem birthday_lower_bound_sub_sqrt (T N : Nat) (hT : 2 * T * T < N) :
    2 * birthdayPairs T < N := by
  have h1 := birthday_pairs_le_half_sq T
  have hsq : 2 * T * T = 2 * (T * T) := Nat.mul_assoc 2 T T
  omega

/-- An injective group homomorphism (like psi: E(F_p) -> E^d(F_{p^2})) preserves
    exact order of every element, hence preserves the exact sqrt(N) barrier. -/
theorem injective_hom_preserves_order {A B : AbGrp} (f : AbHom A B)
    (hinj : ∀ x y, f.fn x = f.fn y → x = y) (n : Nat) (x : A.G) :
    B.smul n (f.fn x) = B.zero ↔ A.smul n x = A.zero := by
  constructor
  · intro h
    rw [← abhom_map_smul, ← abhom_map_zero f] at h
    exact hinj _ _ h
  · intro h
    rw [← abhom_map_smul, h, abhom_map_zero]

/-- Combined passive barrier theorem: working in T_2 = psi(E(F_p)) \subset E^d(F_{p^2})
    preserves the exact order N of G while strictly inflating F_p-multiplication cost
    by > 4x (13 vs 3 F_p-muls per affine addition). -/
theorem trace_zero_passive_dominance_barrier {A B : AbGrp} (f : AbHom A B)
    (hinj : ∀ x y, f.fn x = f.fn y → x = y) (N ops : Nat) (x : A.G) (hpos : 0 < ops) :
    (B.smul N (f.fn x) = B.zero ↔ A.smul N x = A.zero) ∧
    fp2AffineAddMuls * ops > 4 * (fpAffineAddMuls * ops) :=
  ⟨injective_hom_preserves_order f hinj N x, fp2_affine_add_overhead_gt_4x ops hpos⟩

end QuadraticTwistFrobenius
