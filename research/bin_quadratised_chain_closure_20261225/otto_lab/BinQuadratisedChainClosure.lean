/-
  BinQuadratisedChainClosure.lean

  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  BIN-QUADRATISED-CHAIN-CLOSURE-20261225 (resolving LEAD-ICE-quadratised-chain-representation).

  Proves over arbitrary characteristic-2 commutative rings (including F_2 and F_{2^n}):
  1. Characteristic-2 cancellation and Freshman's Dream ((a + b)^2 = a^2 + b^2).
  2. Exact binary ordinary-curve line-norm & Semaev S_3 elimination equivalence:
       (exists mu, mu = e_2 /\ mu^2 + e_3 + b = 0) <-> S_3(b, x_a, x_b, x_U) = 0,
     and exactness of the degree-2 substitution used in arm3_geometric_mu_e2.
  3. Exact elimination equivalence of arm2_generic_quad_w AND the explicit invertible
     triangular involution phi(w, x_a, x_b, x_U) = w + (x_a + x_b) * x_U mapping the
     polynomials of arm2 identically onto arm3 (phi . phi = id), proving arm2 and arm3
     are isomorphic presentations of the exact same Boolean ideal and outer variety.
  4. Exact Artin-Schreier trace telescoping identity Tr_n(lam^2 + lam) = lam^{2^n} + lam = 0,
     implying Tr_n(x_a + x_b + x_U + a) = 0, twist-consistency, and internal-wire
     cancellation along arbitrary point-decomposition chains.
-/

namespace BinQuadratisedChainClosure

/-- Minimal characteristic-2 commutative ring (e.g., F_2, F_{2^n}, or F_2[x_1,...,x_N]). -/
class Char2CommRing (R : Type) where
  zero : R
  one : R
  add : R -> R -> R
  mul : R -> R -> R
  add_comm : forall a b : R, add a b = add b a
  add_assoc : forall a b c : R, add (add a b) c = add a (add b c)
  zero_add : forall a : R, add zero a = a
  add_self : forall a : R, add a a = zero
  mul_comm : forall a b : R, mul a b = mul b a
  mul_assoc : forall a b c : R, mul (mul a b) c = mul a (mul b c)
  one_mul : forall a : R, mul one a = a
  left_distrib : forall a b c : R, mul a (add b c) = add (mul a b) (mul a c)

section Char2Algebra

variable {R : Type} [Char2CommRing R]

local notation "r0" => (Char2CommRing.zero : R)
local notation "r1" => (Char2CommRing.one : R)
local infixl:65 " ⊞ " => Char2CommRing.add
local infixl:70 " ⊠ " => Char2CommRing.mul

def sq (a : R) : R := a ⊠ a

theorem add_zero (a : R) : a ⊞ r0 = a := by
  rw [Char2CommRing.add_comm, Char2CommRing.zero_add]

theorem mul_one (a : R) : a ⊠ r1 = a := by
  rw [Char2CommRing.mul_comm, Char2CommRing.one_mul]

theorem right_distrib (a b c : R) : (a ⊞ b) ⊠ c = (a ⊠ c) ⊞ (b ⊠ c) := by
  rw [Char2CommRing.mul_comm, Char2CommRing.left_distrib,
      Char2CommRing.mul_comm c a, Char2CommRing.mul_comm c b]

theorem mul_zero (a : R) : a ⊠ r0 = r0 := by
  have h1 : a ⊠ (r0 ⊞ r0) = (a ⊠ r0) ⊞ (a ⊠ r0) := Char2CommRing.left_distrib a r0 r0
  rw [Char2CommRing.zero_add, Char2CommRing.add_self] at h1
  exact h1

theorem zero_mul (a : R) : r0 ⊠ a = r0 := by
  rw [Char2CommRing.mul_comm, mul_zero]

theorem add_add_cancel_left (a b : R) : a ⊞ (a ⊞ b) = b := by
  rw [← Char2CommRing.add_assoc, Char2CommRing.add_self, Char2CommRing.zero_add]

theorem add_add_cancel_right (a b : R) : (a ⊞ b) ⊞ b = a := by
  rw [Char2CommRing.add_assoc, Char2CommRing.add_self, add_zero]

theorem add_eq_zero_iff_eq (a b : R) : a ⊞ b = r0 <-> a = b := by
  constructor
  · intro h
    have h2 : (a ⊞ b) ⊞ b = r0 ⊞ b := congrArg (fun x => x ⊞ b) h
    rw [add_add_cancel_right, Char2CommRing.zero_add] at h2
    exact h2
  · intro h
    rw [h, Char2CommRing.add_self]

theorem eq_add_iff_add_eq (a b c : R) : a = b ⊞ c <-> a ⊞ c = b := by
  constructor
  · intro h
    rw [h, add_add_cancel_right]
  · intro h
    rw [← h, add_add_cancel_right]

theorem add_right_cancel_char2 (a b c : R) : a ⊞ c = b ⊞ c -> a = b := by
  intro h
  have h2 := congrArg (fun x => x ⊞ c) h
  rw [add_add_cancel_right, add_add_cancel_right] at h2
  exact h2

theorem add_four_swap (a b c d : R) :
    (a ⊞ b) ⊞ (c ⊞ d) = (a ⊞ c) ⊞ (b ⊞ d) := by
  rw [Char2CommRing.add_assoc a b (c ⊞ d),
      ← Char2CommRing.add_assoc b c d,
      Char2CommRing.add_comm b c,
      Char2CommRing.add_assoc c b d,
      ← Char2CommRing.add_assoc a c (b ⊞ d)]

theorem sq_zero : sq (r0 : R) = r0 := by
  unfold sq
  exact mul_zero r0

theorem sq_one : sq (r1 : R) = r1 := by
  unfold sq
  exact Char2CommRing.one_mul r1

/-- Freshman's Dream in characteristic 2: (a + b)^2 = a^2 + b^2. -/
theorem sq_add (a b : R) : sq (a ⊞ b) = sq a ⊞ sq b := by
  unfold sq
  rw [Char2CommRing.left_distrib, right_distrib, right_distrib]
  rw [Char2CommRing.add_assoc (a ⊠ a) (b ⊠ a)]
  rw [← Char2CommRing.add_assoc (b ⊠ a) (a ⊠ b) (b ⊠ b)]
  rw [Char2CommRing.mul_comm b a, Char2CommRing.add_self, Char2CommRing.zero_add]

theorem sq_mul (a b : R) : sq (a ⊠ b) = sq a ⊠ sq b := by
  unfold sq
  rw [Char2CommRing.mul_assoc a b (a ⊠ b)]
  rw [← Char2CommRing.mul_assoc b a b]
  rw [Char2CommRing.mul_comm b a]
  rw [Char2CommRing.mul_assoc a b b]
  rw [← Char2CommRing.mul_assoc a a (b ⊠ b)]

theorem sq_add3 (a b c : R) : sq (a ⊞ b ⊞ c) = sq a ⊞ sq b ⊞ sq c := by
  rw [sq_add, sq_add]

/-! ## Part II: Elementary Symmetric Polynomials, Line-Norm Form, and Semaev S_3 -/

def e1 (xa xb xu : R) : R := xa ⊞ xb ⊞ xu

def e2 (xa xb xu : R) : R := (xa ⊠ xb) ⊞ (xa ⊠ xu) ⊞ (xb ⊠ xu)

def e3 (xa xb xu : R) : R := xa ⊠ xb ⊠ xu

/-- Classical binary Semaev summation polynomial S_3(x_a, x_b, x_U) = e_2^2 + e_3 + b. -/
def S3 (b xa xb xu : R) : R := sq (e2 xa xb xu) ⊞ e3 xa xb xu ⊞ b

/-- arm2_generic_quad_w equations: w + x_a x_b = 0 and w^2 + (x_a x_U)^2 + (x_b x_U)^2 + w x_U + b = 0. -/
def arm2Eq1 (w xa xb : R) : R := w ⊞ (xa ⊠ xb)

def arm2Eq2 (b w xa xb xu : R) : R :=
  sq w ⊞ sq (xa ⊠ xu) ⊞ sq (xb ⊠ xu) ⊞ (w ⊠ xu) ⊞ b

/-- arm3_geometric_mu_e2 equations:
    mu + x_a x_b + (x_a + x_b) x_U = 0 and mu^2 + mu x_U + (x_a + x_b) x_U^2 + b = 0. -/
def arm3Eq1 (mu xa xb xu : R) : R :=
  mu ⊞ ((xa ⊠ xb) ⊞ ((xa ⊞ xb) ⊠ xu))

def arm3Eq2 (b mu xa xb xu : R) : R :=
  sq mu ⊞ (mu ⊠ xu) ⊞ ((xa ⊞ xb) ⊠ sq xu) ⊞ b

/-- Explicit triangular involution relating arm2 (w) and arm3 (mu):
    phi(w, x_a, x_b, x_U) = w + (x_a + x_b) * x_U. -/
def phiShift (xa xb xu : R) : R := (xa ⊞ xb) ⊠ xu

def phiMap (v xa xb xu : R) : R := v ⊞ phiShift xa xb xu

theorem e2_alt (xa xb xu : R) : e2 xa xb xu = (xa ⊠ xb) ⊞ ((xa ⊞ xb) ⊠ xu) := by
  unfold e2
  rw [right_distrib, Char2CommRing.add_assoc]

theorem s3_expanded (b xa xb xu : R) :
    S3 b xa xb xu = sq (xa ⊠ xb) ⊞ sq (xa ⊠ xu) ⊞ sq (xb ⊠ xu) ⊞ (xa ⊠ xb ⊠ xu) ⊞ b := by
  unfold S3 e2 e3
  rw [sq_add3]

theorem s3_symm_ab (b xa xb xu : R) : S3 b xa xb xu = S3 b xb xa xu := by
  unfold S3 e2 e3
  have he2 : (xa ⊠ xb) ⊞ (xa ⊠ xu) ⊞ (xb ⊠ xu) = (xb ⊠ xa) ⊞ (xb ⊠ xu) ⊞ (xa ⊠ xu) := by
    rw [Char2CommRing.mul_comm xa xb,
        Char2CommRing.add_assoc (xb ⊠ xa),
        Char2CommRing.add_comm (xa ⊠ xu) (xb ⊠ xu),
        ← Char2CommRing.add_assoc]
  have he3 : xa ⊠ xb ⊠ xu = xb ⊠ xa ⊠ xu := by
    rw [Char2CommRing.mul_comm xa xb]
  rw [he2, he3]

theorem s3_symm_bu (b xa xb xu : R) : S3 b xa xb xu = S3 b xa xu xb := by
  unfold S3 e2 e3
  have he2 : (xa ⊠ xb) ⊞ (xa ⊠ xu) ⊞ (xb ⊠ xu) = (xa ⊠ xu) ⊞ (xa ⊠ xb) ⊞ (xu ⊠ xb) := by
    rw [Char2CommRing.add_comm (xa ⊠ xb) (xa ⊠ xu), Char2CommRing.mul_comm xb xu]
  have he3 : xa ⊠ xb ⊠ xu = xa ⊠ xu ⊠ xb := by
    rw [Char2CommRing.mul_assoc xa xb xu, Char2CommRing.mul_comm xb xu,
        ← Char2CommRing.mul_assoc xa xu xb]
  rw [he2, he3]

theorem line_vieta_implies_s3 (b xa xb xu mu : R)
    (h2 : e2 xa xb xu = mu) (h3 : e3 xa xb xu = sq mu ⊞ b) :
    S3 b xa xb xu = r0 := by
  unfold S3
  rw [h2, h3]
  rw [← Char2CommRing.add_assoc (sq mu) (sq mu) b]
  rw [Char2CommRing.add_self, Char2CommRing.zero_add, Char2CommRing.add_self]

theorem elim_mu_iff_s3 (b xa xb xu : R) :
    (exists mu : R, mu = e2 xa xb xu /\ sq mu ⊞ e3 xa xb xu ⊞ b = r0) <->
    S3 b xa xb xu = r0 := by
  constructor
  · rintro ⟨mu, hmu, heq⟩
    unfold S3
    rw [← hmu]
    exact heq
  · intro hs3
    exact ⟨e2 xa xb xu, rfl, hs3⟩

/-- Key degree-2 substitution identity for arm3_geometric_mu_e2:
    when mu = e_2, mu * x_U + (x_a + x_b) * x_U^2 = x_a * x_b * x_U = e_3. -/
theorem mu_sub_product_eq_e3 (xa xb xu mu : R) (hmu : mu = e2 xa xb xu) :
    (mu ⊠ xu) ⊞ ((xa ⊞ xb) ⊠ sq xu) = e3 xa xb xu := by
  rw [hmu, e2_alt]
  rw [right_distrib]
  unfold sq e3
  rw [Char2CommRing.mul_assoc (xa ⊞ xb) xu xu]
  rw [add_add_cancel_right]

theorem arm3_eq1_zero_iff (mu xa xb xu : R) :
    arm3Eq1 mu xa xb xu = r0 <-> mu = e2 xa xb xu := by
  unfold arm3Eq1
  rw [← e2_alt, add_eq_zero_iff_eq]

theorem arm3_mu_unique (mu1 mu2 xa xb xu : R)
    (h1 : arm3Eq1 mu1 xa xb xu = r0) (h2 : arm3Eq1 mu2 xa xb xu = r0) :
    mu1 = mu2 := by
  rw [(arm3_eq1_zero_iff mu1 xa xb xu).mp h1, (arm3_eq1_zero_iff mu2 xa xb xu).mp h2]

theorem arm3_elim_iff_s3 (b xa xb xu : R) :
    (exists mu : R, arm3Eq1 mu xa xb xu = r0 /\ arm3Eq2 b mu xa xb xu = r0) <->
    S3 b xa xb xu = r0 := by
  constructor
  · rintro ⟨mu, h1, h2⟩
    have hmu : mu = e2 xa xb xu := (arm3_eq1_zero_iff mu xa xb xu).mp h1
    unfold arm3Eq2 at h2
    rw [Char2CommRing.add_assoc (sq mu) (mu ⊠ xu) ((xa ⊞ xb) ⊠ sq xu)] at h2
    rw [mu_sub_product_eq_e3 xa xb xu mu hmu] at h2
    unfold S3
    rw [← hmu]
    exact h2
  · intro hs3
    refine ⟨e2 xa xb xu, (arm3_eq1_zero_iff (e2 xa xb xu) xa xb xu).mpr rfl, ?_⟩
    unfold arm3Eq2
    rw [Char2CommRing.add_assoc (sq (e2 xa xb xu))]
    rw [mu_sub_product_eq_e3 xa xb xu (e2 xa xb xu) rfl]
    exact hs3

/-! ## Part III: Generic Quadratisation (arm2) & Exact Triangular Involution Isomorphism -/

theorem arm2_eq1_zero_iff (w xa xb : R) :
    arm2Eq1 w xa xb = r0 <-> w = xa ⊠ xb := by
  unfold arm2Eq1
  exact add_eq_zero_iff_eq w (xa ⊠ xb)

theorem arm2_w_unique (w1 w2 xa xb : R)
    (h1 : arm2Eq1 w1 xa xb = r0) (h2 : arm2Eq1 w2 xa xb = r0) :
    w1 = w2 := by
  rw [(arm2_eq1_zero_iff w1 xa xb).mp h1, (arm2_eq1_zero_iff w2 xa xb).mp h2]

theorem arm2_elim_iff_s3 (b xa xb xu : R) :
    (exists w : R, arm2Eq1 w xa xb = r0 /\ arm2Eq2 b w xa xb xu = r0) <->
    S3 b xa xb xu = r0 := by
  constructor
  · rintro ⟨w, h1, h2⟩
    have hw : w = xa ⊠ xb := (arm2_eq1_zero_iff w xa xb).mp h1
    rw [s3_expanded, ← hw]
    exact h2
  · intro hs3
    refine ⟨xa ⊠ xb, (arm2_eq1_zero_iff (xa ⊠ xb) xa xb).mpr rfl, ?_⟩
    unfold arm2Eq2
    rw [← s3_expanded]
    exact hs3

/-- Exact involution property: phi(phi(v)) = v identically in characteristic 2. -/
theorem triangular_map_involution (v xa xb xu : R) :
    phiMap (phiMap v xa xb xu) xa xb xu = v := by
  unfold phiMap
  exact add_add_cancel_right v (phiShift xa xb xu)

theorem triangular_map_bijective (w mu xa xb xu : R) :
    mu = phiMap w xa xb xu <-> w = phiMap mu xa xb xu := by
  constructor
  · intro h
    rw [h, triangular_map_involution]
  · intro h
    rw [h, triangular_map_involution]

/-- Exact polynomial identity: substituting mu = phi(w) turns arm3Eq1 identically into arm2Eq1. -/
theorem triangular_map_eq1_exact (w xa xb xu : R) :
    arm3Eq1 (phiMap w xa xb xu) xa xb xu = arm2Eq1 w xa xb := by
  unfold arm3Eq1 arm2Eq1 phiMap phiShift
  rw [Char2CommRing.add_comm (xa ⊠ xb) ((xa ⊞ xb) ⊠ xu)]
  rw [← Char2CommRing.add_assoc (w ⊞ ((xa ⊞ xb) ⊠ xu)) ((xa ⊞ xb) ⊠ xu) (xa ⊠ xb)]
  rw [add_add_cancel_right]

/-- Exact polynomial identity: substituting mu = phi(w) turns arm3Eq2 identically into arm2Eq2. -/
theorem triangular_map_eq2_exact (b w xa xb xu : R) :
    arm3Eq2 b (phiMap w xa xb xu) xa xb xu = arm2Eq2 b w xa xb xu := by
  unfold arm3Eq2 arm2Eq2 phiMap phiShift
  have hsq : sq (w ⊞ ((xa ⊞ xb) ⊠ xu)) = sq w ⊞ sq (xa ⊠ xu) ⊞ sq (xb ⊠ xu) := by
    rw [sq_add, right_distrib, sq_add, Char2CommRing.add_assoc]
  have hmul : ((w ⊞ ((xa ⊞ xb) ⊠ xu)) ⊠ xu) ⊞ ((xa ⊞ xb) ⊠ sq xu) = w ⊠ xu := by
    rw [right_distrib]
    unfold sq
    rw [Char2CommRing.mul_assoc (xa ⊞ xb) xu xu]
    rw [add_add_cancel_right]
  rw [hsq]
  rw [Char2CommRing.add_assoc (sq w ⊞ sq (xa ⊠ xu) ⊞ sq (xb ⊠ xu))
        ((w ⊞ ((xa ⊞ xb) ⊠ xu)) ⊠ xu) ((xa ⊞ xb) ⊠ sq xu)]
  rw [hmul]

/-- Inverse direction polynomial identity: substituting w = phi(mu) turns arm2Eq1 into arm3Eq1. -/
theorem arm3_to_arm2_eq1_exact (mu xa xb xu : R) :
    arm2Eq1 (phiMap mu xa xb xu) xa xb = arm3Eq1 mu xa xb xu := by
  have h := triangular_map_eq1_exact (phiMap mu xa xb xu) xa xb xu
  rw [triangular_map_involution] at h
  exact h.symm

/-- Inverse direction polynomial identity: substituting w = phi(mu) turns arm2Eq2 into arm3Eq2. -/
theorem arm3_to_arm2_eq2_exact (b mu xa xb xu : R) :
    arm2Eq2 b (phiMap mu xa xb xu) xa xb xu = arm3Eq2 b mu xa xb xu := by
  have h := triangular_map_eq2_exact b (phiMap mu xa xb xu) xa xb xu
  rw [triangular_map_involution] at h
  exact h.symm

/-- Exact solution-level isomorphism between arm2_generic_quad_w and arm3_geometric_mu_e2. -/
theorem arm2_iff_arm3_via_phi (b w xa xb xu : R) :
    (arm2Eq1 w xa xb = r0 /\ arm2Eq2 b w xa xb xu = r0) <->
    (arm3Eq1 (phiMap w xa xb xu) xa xb xu = r0 /\
     arm3Eq2 b (phiMap w xa xb xu) xa xb xu = r0) := by
  rw [triangular_map_eq1_exact, triangular_map_eq2_exact]

theorem arm2_arm3_same_outer_variety (b xa xb xu : R) :
    (exists w : R, arm2Eq1 w xa xb = r0 /\ arm2Eq2 b w xa xb xu = r0) <->
    (exists mu : R, arm3Eq1 mu xa xb xu = r0 /\ arm3Eq2 b mu xa xb xu = r0) := by
  rw [arm2_elim_iff_s3, arm3_elim_iff_s3]

/-! ## Part IV: Artin-Schreier Trace Identity, Twist Consistency & Chain Cancellation -/

/-- Iterated Frobenius squaring: pow2 k x = x^(2^k). -/
def pow2 : Nat -> R -> R
  | 0, x => x
  | k + 1, x => sq (pow2 k x)

/-- Absolute trace operator Tr_n(x) = sum_{i=0}^{n-1} x^(2^i). -/
def trace : Nat -> R -> R
  | 0, _ => r0
  | k + 1, x => trace k x ⊞ pow2 k x

theorem pow2_zero_arg (k : Nat) : pow2 k (r0 : R) = r0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp [pow2, ih, sq_zero]

theorem pow2_add (k : Nat) (x y : R) : pow2 k (x ⊞ y) = pow2 k x ⊞ pow2 k y := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp [pow2, ih, sq_add]

theorem pow2_sq (k : Nat) (x : R) : pow2 k (sq x) = pow2 (k + 1) x := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp [pow2, ih]

theorem trace_zero (n : Nat) : trace n (r0 : R) = r0 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [trace, ih, pow2_zero_arg, Char2CommRing.zero_add]

/-- F_2-linearity of the trace map: Tr_n(x + y) = Tr_n(x) + Tr_n(y). -/
theorem trace_add (n : Nat) (x y : R) : trace n (x ⊞ y) = trace n x ⊞ trace n y := by
  induction n with
  | zero =>
    simp [trace, Char2CommRing.zero_add]
  | succ k ih =>
    simp only [trace]
    rw [ih, pow2_add, add_four_swap]

/-- Exact Artin-Schreier telescoping identity for every n >= 0:
    Tr_n(lam^2 + lam) = lam^(2^n) + lam. -/
theorem trace_artin_schreier_telescope (n : Nat) (lam : R) :
    trace n (sq lam ⊞ lam) = pow2 n lam ⊞ lam := by
  induction n with
  | zero =>
    simp [trace, pow2, Char2CommRing.add_self]
  | succ k ih =>
    simp only [trace]
    rw [ih, pow2_add, pow2_sq]
    rw [Char2CommRing.add_comm (pow2 k lam) lam]
    rw [Char2CommRing.add_assoc lam (pow2 k lam)]
    rw [Char2CommRing.add_comm (pow2 (k + 1) lam) (pow2 k lam)]
    rw [← Char2CommRing.add_assoc (pow2 k lam) (pow2 k lam) (pow2 (k + 1) lam)]
    rw [Char2CommRing.add_self, Char2CommRing.zero_add, Char2CommRing.add_comm]

/-- Over F_{2^n} (where Frobenius fixes every element: lam^(2^n) = lam),
    Tr_n(lam^2 + lam) = 0 identically. -/
theorem trace_artin_schreier_zero (n : Nat) (lam : R) (hfrob : pow2 n lam = lam) :
    trace n (sq lam ⊞ lam) = r0 := by
  rw [trace_artin_schreier_telescope, hfrob, Char2CommRing.add_self]

/-- On any E_{a,b}(F_{2^n})-rational collinear triple (e_1 = lam^2 + lam + a),
    the linear trace constraint Tr_n(x_a + x_b + x_U + a) = 0 is algebraically implied. -/
theorem collinear_trace_eq_zero (n : Nat) (a xa xb xu lam : R)
    (hline : e1 xa xb xu = sq lam ⊞ lam ⊞ a) (hfrob : pow2 n lam = lam) :
    trace n (xa ⊞ xb ⊞ xu ⊞ a) = r0 := by
  have h1 : xa ⊞ xb ⊞ xu ⊞ a = sq lam ⊞ lam := by
    unfold e1 at hline
    rw [hline, add_add_cancel_right]
  rw [h1]
  exact trace_artin_schreier_zero n lam hfrob

/-- Twist-consistency trace sum: Tr_n(x_a) + Tr_n(x_b) + Tr_n(x_U) + Tr_n(a) = 0. -/
theorem twist_consistency_trace_sum (n : Nat) (a xa xb xu lam : R)
    (hline : e1 xa xb xu = sq lam ⊞ lam ⊞ a) (hfrob : pow2 n lam = lam) :
    trace n xa ⊞ trace n xb ⊞ trace n xu ⊞ trace n a = r0 := by
  have h := collinear_trace_eq_zero n a xa xb xu lam hline hfrob
  rw [trace_add, trace_add, trace_add] at h
  exact h

/-- Internal-wire cancellation along an m = 3 chain (two merges sharing wire w1):
    summing the two implied trace equations eliminates w1 and a identically. -/
theorem chain_m3_trace_telescope (n : Nat) (a x1 x2 x3 w1 xr lam1 lam2 : R)
    (hm1 : e1 x1 x2 w1 = sq lam1 ⊞ lam1 ⊞ a) (hf1 : pow2 n lam1 = lam1)
    (hm2 : e1 w1 x3 xr = sq lam2 ⊞ lam2 ⊞ a) (hf2 : pow2 n lam2 = lam2) :
    trace n (x1 ⊞ x2 ⊞ x3 ⊞ xr) = r0 := by
  have ht1 := collinear_trace_eq_zero n a x1 x2 w1 lam1 hm1 hf1
  have ht2 := collinear_trace_eq_zero n a w1 x3 xr lam2 hm2 hf2
  have hsum : trace n ((x1 ⊞ x2 ⊞ w1 ⊞ a) ⊞ (w1 ⊞ x3 ⊞ xr ⊞ a)) = r0 := by
    rw [trace_add, ht1, ht2, Char2CommRing.zero_add]
  have hcancel : (x1 ⊞ x2 ⊞ w1 ⊞ a) ⊞ (w1 ⊞ x3 ⊞ xr ⊞ a) = x1 ⊞ x2 ⊞ x3 ⊞ xr := by
    rw [Char2CommRing.add_assoc (x1 ⊞ x2 ⊞ w1) a (w1 ⊞ x3 ⊞ xr ⊞ a)]
    rw [Char2CommRing.add_comm a (w1 ⊞ x3 ⊞ xr ⊞ a)]
    rw [Char2CommRing.add_assoc (w1 ⊞ x3 ⊞ xr) a a, Char2CommRing.add_self, add_zero]
    rw [Char2CommRing.add_assoc (x1 ⊞ x2) w1 (w1 ⊞ x3 ⊞ xr)]
    rw [Char2CommRing.add_assoc w1 x3 xr]
    rw [← Char2CommRing.add_assoc w1 w1 (x3 ⊞ xr)]
    rw [Char2CommRing.add_self, Char2CommRing.zero_add]
    rw [← Char2CommRing.add_assoc (x1 ⊞ x2) x3 xr]
  rw [hcancel] at hsum
  exact hsum

/-- Internal-wire cancellation along an m = 4 chain (three merges sharing wires w1, w2):
    summing the three implied trace equations eliminates w1, w2 and leaves Tr_n(x1+x2+x3+x4+xr+a)=0. -/
theorem chain_m4_trace_telescope (n : Nat) (a x1 x2 x3 x4 w1 w2 xr lam1 lam2 lam3 : R)
    (hm1 : e1 x1 x2 w1 = sq lam1 ⊞ lam1 ⊞ a) (hf1 : pow2 n lam1 = lam1)
    (hm2 : e1 w1 x3 w2 = sq lam2 ⊞ lam2 ⊞ a) (hf2 : pow2 n lam2 = lam2)
    (hm3 : e1 w2 x4 xr = sq lam3 ⊞ lam3 ⊞ a) (hf3 : pow2 n lam3 = lam3) :
    trace n (x1 ⊞ x2 ⊞ x3 ⊞ x4 ⊞ xr ⊞ a) = r0 := by
  have ht12 := chain_m3_trace_telescope n a x1 x2 x3 w1 w2 lam1 lam2 hm1 hf1 hm2 hf2
  have ht3 := collinear_trace_eq_zero n a w2 x4 xr lam3 hm3 hf3
  have hsum : trace n ((x1 ⊞ x2 ⊞ x3 ⊞ w2) ⊞ (w2 ⊞ x4 ⊞ xr ⊞ a)) = r0 := by
    rw [trace_add, ht12, ht3, Char2CommRing.zero_add]
  have hcancel : (x1 ⊞ x2 ⊞ x3 ⊞ w2) ⊞ (w2 ⊞ x4 ⊞ xr ⊞ a) = x1 ⊞ x2 ⊞ x3 ⊞ x4 ⊞ xr ⊞ a := by
    rw [Char2CommRing.add_assoc (x1 ⊞ x2 ⊞ x3) w2 (w2 ⊞ x4 ⊞ xr ⊞ a)]
    rw [Char2CommRing.add_assoc (w2 ⊞ x4) xr a, Char2CommRing.add_assoc w2 x4 (xr ⊞ a)]
    rw [← Char2CommRing.add_assoc w2 w2 (x4 ⊞ (xr ⊞ a))]
    rw [Char2CommRing.add_self, Char2CommRing.zero_add]
    rw [← Char2CommRing.add_assoc (x1 ⊞ x2 ⊞ x3) x4 (xr ⊞ a)]
    rw [← Char2CommRing.add_assoc (x1 ⊞ x2 ⊞ x3 ⊞ x4) xr a]
  rw [hcancel] at hsum
  exact hsum

end Char2Algebra

/-! ## Part V: Concrete Non-Vacuity Witness (F_2 = Bool) -/

instance instChar2CommRingBool : Char2CommRing Bool where
  zero := false
  one := true
  add := xor
  mul := and
  add_comm := by decide
  add_assoc := by decide
  zero_add := by decide
  add_self := by decide
  mul_comm := by decide
  mul_assoc := by decide
  one_mul := by decide
  left_distrib := by decide

theorem bool_f2_arm2_arm3_involution (b w xa xb xu : Bool) :
    (arm2Eq1 w xa xb = false /\ arm2Eq2 b w xa xb xu = false) <->
    (arm3Eq1 (phiMap w xa xb xu) xa xb xu = false /\
     arm3Eq2 b (phiMap w xa xb xu) xa xb xu = false) :=
  arm2_iff_arm3_via_phi b w xa xb xu

theorem bool_f2_artin_schreier_zero (lam : Bool) :
    trace 1 (Char2CommRing.add (sq lam) lam) = false := by
  cases lam <;> decide

end BinQuadratisedChainClosure
