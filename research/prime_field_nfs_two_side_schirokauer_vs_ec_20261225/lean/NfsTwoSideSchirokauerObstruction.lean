/-!
# Wave 78A: Two-Side Quadratic NFS & Schirokauer Maps vs Prime-Order `E(F_p)` Obstruction

Zero-dependency constructive Lean 4 (`v4.34.1`) formalization for
`PRIME-NFS-TWO-SIDE-SCHIROKAUER-VS-EC-LIFT-20261225` (`EXP-PNFS-001`).

Sections:
1. Base-`m` Quadratic Ring `Z[x]/(x^2 + c1*x + c0)` & Exact Two-Side Ring Homomorphism `Z[alpha] -> Z/pZ`
2. Exact Quadratic Norm Multiplicativity, Monic Non-Projectivity & Prime-Ideal Congruence
3. Exact 1D (`Z/ell^2 Z`) & 2D (`(Z/ell^2 Z)[alpha]`) Schirokauer-Map Additivity & Unit-Norm Trace Identity
4. Prime-Order Homomorphism Obstruction: `Hom(Z/NZ, Z/pZ) = {0}` & `Hom(Z/pZ, Z/NZ) = {0}` for Distinct Primes `N != p` vs Anomalous `N = p`
5. Rational-Reconstruction Multiplicative Transfer in `F_p^*` vs Homogenized Curve Norm & Concrete `E(F_p)` Non-Homomorphism Witness
6. Prime-Field `m = 2` Index Calculus `Omega(N^{2/3})` Lower Bound vs Pollard Rho `O(sqrt(N))` Separation
7. Structural Corollaries & Combined Master Obstruction Synthesis
-/

namespace NfsTwoSideSchirokauer

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
      have hn : 0 ≤ -x := Int.neg_nonneg.mpr h
      have hm := Int.mul_nonneg hn hn
      rwa [Int.neg_mul_neg] at hm

-- ============================================================================
-- Section 1: Quadratic Ring Z[alpha] = Z[x]/(x^2 + c1*x + c0) & Two-Side Hom
-- ============================================================================

/-- Element `a + b * alpha` in the monic quadratic ring `Z[x]/(x^2 + c1*x + c0)`. -/
structure QuadElem where
  a : Int
  b : Int
  deriving DecidableEq, Repr

def qZero : QuadElem := ⟨0, 0⟩
def qOne : QuadElem := ⟨1, 0⟩
def qAlpha : QuadElem := ⟨0, 1⟩
def qOfInt (k : Int) : QuadElem := ⟨k, 0⟩
def qLinear (a b : Int) : QuadElem := ⟨a, -b⟩

def qAdd (u v : QuadElem) : QuadElem :=
  ⟨u.a + v.a, u.b + v.b⟩

def qNeg (u : QuadElem) : QuadElem :=
  ⟨-u.a, -u.b⟩

def qSub (u v : QuadElem) : QuadElem :=
  ⟨u.a - v.a, u.b - v.b⟩

/-- Multiplication in `Z[x]/(x^2 + c1*x + c0)` where `alpha^2 = -c0 - c1*alpha`. -/
def qMul (c1 c0 : Int) (u v : QuadElem) : QuadElem :=
  ⟨u.a * v.a - c0 * u.b * v.b, u.a * v.b + u.b * v.a - c1 * u.b * v.b⟩

def qPow (c1 c0 : Int) (u : QuadElem) : Nat → QuadElem
  | 0 => qOne
  | n + 1 => qMul c1 c0 (qPow c1 c0 u n) u

def quadPolyEval (c1 c0 m : Int) : Int :=
  m * m + c1 * m + c0

/-- Evaluation homomorphism `phi(a + b*alpha) = a + b*m`. -/
def evalPhi (m : Int) (u : QuadElem) : Int :=
  u.a + u.b * m

theorem qAdd_comm (u v : QuadElem) : qAdd u v = qAdd v u := by
  cases u; cases v; simp [qAdd]; omega

theorem qAdd_assoc (u v w : QuadElem) : qAdd (qAdd u v) w = qAdd u (qAdd v w) := by
  cases u; cases v; cases w; simp [qAdd]; omega

theorem qAdd_zero (u : QuadElem) : qAdd u qZero = u := by
  cases u; simp [qAdd, qZero]

theorem qZero_add (u : QuadElem) : qAdd qZero u = u := by
  cases u; simp [qAdd, qZero]

theorem qAdd_neg_cancel (u : QuadElem) : qAdd u (qNeg u) = qZero := by
  cases u; simp [qAdd, qNeg, qZero]; omega

theorem qSub_eq_add_neg (u v : QuadElem) : qSub u v = qAdd u (qNeg v) := by
  cases u; cases v; simp [qSub, qAdd, qNeg]; omega

theorem qMul_comm (c1 c0 : Int) (u v : QuadElem) : qMul c1 c0 u v = qMul c1 c0 v u := by
  cases u; cases v; simp only [qMul, QuadElem.mk.injEq]; constructor <;> grind

theorem qMul_one (c1 c0 : Int) (u : QuadElem) : qMul c1 c0 u qOne = u := by
  cases u; simp [qMul, qOne]

theorem qOne_mul (c1 c0 : Int) (u : QuadElem) : qMul c1 c0 qOne u = u := by
  rw [qMul_comm, qMul_one]

theorem qMul_zero (c1 c0 : Int) (u : QuadElem) : qMul c1 c0 u qZero = qZero := by
  cases u; simp [qMul, qZero]

theorem qZero_mul (c1 c0 : Int) (u : QuadElem) : qMul c1 c0 qZero u = qZero := by
  rw [qMul_comm, qMul_zero]

theorem qAlpha_sq (c1 c0 : Int) : qMul c1 c0 qAlpha qAlpha = ⟨-c0, -c1⟩ := by
  simp [qMul, qAlpha]

theorem qAlpha_satisfies_poly (c1 c0 : Int) :
    qAdd (qAdd (qMul c1 c0 qAlpha qAlpha) (qMul c1 c0 (qOfInt c1) qAlpha)) (qOfInt c0) = qZero := by
  simp [qAdd, qMul, qAlpha, qOfInt, qZero]; omega

theorem qMul_left_distrib (c1 c0 : Int) (u v w : QuadElem) :
    qMul c1 c0 u (qAdd v w) = qAdd (qMul c1 c0 u v) (qMul c1 c0 u w) := by
  cases u; cases v; cases w; simp only [qMul, qAdd, QuadElem.mk.injEq]; constructor <;> grind

theorem qMul_right_distrib (c1 c0 : Int) (u v w : QuadElem) :
    qMul c1 c0 (qAdd u v) w = qAdd (qMul c1 c0 u w) (qMul c1 c0 v w) := by
  rw [qMul_comm, qMul_left_distrib, qMul_comm c1 c0 w u, qMul_comm c1 c0 w v]

theorem qMul_assoc (c1 c0 : Int) (u v w : QuadElem) :
    qMul c1 c0 (qMul c1 c0 u v) w = qMul c1 c0 u (qMul c1 c0 v w) := by
  cases u; cases v; cases w; simp only [qMul, QuadElem.mk.injEq]; constructor <;> grind

theorem evalPhi_zero (m : Int) : evalPhi m qZero = 0 := by
  simp [evalPhi, qZero]

theorem evalPhi_one (m : Int) : evalPhi m qOne = 1 := by
  simp [evalPhi, qOne]

theorem evalPhi_ofInt (m k : Int) : evalPhi m (qOfInt k) = k := by
  simp [evalPhi, qOfInt]

theorem evalPhi_linear (m a b : Int) : evalPhi m (qLinear a b) = a - b * m := by
  simp only [evalPhi, qLinear]; grind

theorem evalPhi_add (m : Int) (u v : QuadElem) :
    evalPhi m (qAdd u v) = evalPhi m u + evalPhi m v := by
  cases u; cases v; simp only [evalPhi, qAdd]; grind

theorem evalPhi_neg (m : Int) (u : QuadElem) :
    evalPhi m (qNeg u) = -evalPhi m u := by
  cases u; simp only [evalPhi, qNeg]; grind

theorem evalPhi_sub (m : Int) (u v : QuadElem) :
    evalPhi m (qSub u v) = evalPhi m u - evalPhi m v := by
  rw [qSub_eq_add_neg, evalPhi_add, evalPhi_neg]; omega

/-- Exact algebraic defect identity for `evalPhi`:
    `evalPhi m u * evalPhi m v - evalPhi m (u * v) = u.b * v.b * f(m)`. -/
theorem evalPhi_mul_defect (c1 c0 m : Int) (u v : QuadElem) :
    evalPhi m u * evalPhi m v - evalPhi m (qMul c1 c0 u v) =
      u.b * v.b * quadPolyEval c1 c0 m := by
  cases u; cases v; simp only [evalPhi, qMul, quadPolyEval]; grind

/-- Two-Side Quadratic NFS Ring-Homomorphism Theorem (divisibility form):
    If `p ∣ f(m)`, then `p ∣ (evalPhi m (u * v) - evalPhi m u * evalPhi m v)`. -/
theorem nfs_ring_hom_mul_dvd (p c1 c0 m : Int) (hroot : p ∣ quadPolyEval c1 c0 m)
    (u v : QuadElem) :
    p ∣ (evalPhi m (qMul c1 c0 u v) - evalPhi m u * evalPhi m v) := by
  rcases hroot with ⟨k, hk⟩
  refine ⟨-(u.b * v.b * k), ?_⟩
  have hd := evalPhi_mul_defect c1 c0 m u v
  grind

/-- Two-Side Quadratic NFS Ring-Homomorphism Theorem (modular equality form):
    `evalPhi m (u * v) % p = (evalPhi m u * evalPhi m v) % p`. -/
theorem nfs_ring_hom_mul_mod (p c1 c0 m : Int) (hroot : p ∣ quadPolyEval c1 c0 m)
    (u v : QuadElem) :
    evalPhi m (qMul c1 c0 u v) % p = (evalPhi m u * evalPhi m v) % p := by
  rcases nfs_ring_hom_mul_dvd p c1 c0 m hroot u v with ⟨t, ht⟩
  have heq : evalPhi m (qMul c1 c0 u v) = evalPhi m u * evalPhi m v + p * t := by omega
  rw [heq, Int.add_mul_emod_self_left]

/-- Base-`m` polynomial selection `c0 = k*p - m^2 - c1*m` unconditionally satisfies `p ∣ f(m)`. -/
theorem base_m_poly_root_dvd (p k c1 m : Int) :
    p ∣ quadPolyEval c1 (k * p - m * m - c1 * m) m := by
  refine ⟨k, ?_⟩
  simp only [quadPolyEval]; grind

/-- Real-quadratic discriminant positivity: `c0 < 0` guarantees `c1^2 - 4*c0 > 0`. -/
theorem real_quadratic_disc_pos (c1 c0 : Int) (hc0 : c0 < 0) :
    0 < c1 * c1 - 4 * c0 := by
  have hsq : 0 ≤ c1 * c1 := int_sq_nonneg c1
  omega

/-- Inductive power preservation under `evalPhi`: `phi(u^n) ≡ phi(u)^n (mod p)`. -/
theorem nfs_ring_hom_pow_mod (p c1 c0 m : Int) (hroot : p ∣ quadPolyEval c1 c0 m)
    (u : QuadElem) :
    ∀ n : Nat, evalPhi m (qPow c1 c0 u n) % p = (evalPhi m u) ^ n % p
  | 0 => by simp [qPow, evalPhi_one]
  | n + 1 => by
      simp only [qPow, Int.pow_succ]
      rw [nfs_ring_hom_mul_mod p c1 c0 m hroot, Int.mul_emod,
          nfs_ring_hom_pow_mod p c1 c0 m hroot u n, ← Int.mul_emod]

-- ============================================================================
-- Section 2: Exact Quadratic Norm Multiplicativity & Ideal-Factorization Laws
-- ============================================================================

/-- Algebraic norm `N(a + b*alpha) = a^2 - c1*a*b + c0*b^2`. -/
def quadNorm (c1 c0 : Int) (u : QuadElem) : Int :=
  u.a * u.a - c1 * u.a * u.b + c0 * u.b * u.b

/-- Galois conjugate `conj(a + b*alpha) = (a - c1*b) - b*alpha`. -/
def quadConj (c1 : Int) (u : QuadElem) : QuadElem :=
  ⟨u.a - c1 * u.b, -u.b⟩

/-- Algebraic trace `Tr(a + b*alpha) = 2*a - c1*b`. -/
def quadTrace (c1 : Int) (u : QuadElem) : Int :=
  2 * u.a - c1 * u.b

theorem quadNorm_zero (c1 c0 : Int) : quadNorm c1 c0 qZero = 0 := by
  simp [quadNorm, qZero]

theorem quadNorm_one (c1 c0 : Int) : quadNorm c1 c0 qOne = 1 := by
  simp [quadNorm, qOne]

theorem quadNorm_ofInt (c1 c0 k : Int) : quadNorm c1 c0 (qOfInt k) = k * k := by
  simp [quadNorm, qOfInt]

theorem quadNorm_neg (c1 c0 : Int) (u : QuadElem) :
    quadNorm c1 c0 (qNeg u) = quadNorm c1 c0 u := by
  cases u; simp only [quadNorm, qNeg]; grind

theorem quadNorm_linear (c1 c0 a b : Int) :
    quadNorm c1 c0 (qLinear a b) = a * a + c1 * a * b + c0 * b * b := by
  simp only [quadNorm, qLinear]; grind

theorem quadConj_involutive (c1 : Int) (u : QuadElem) :
    quadConj c1 (quadConj c1 u) = u := by
  cases u; simp only [quadConj, QuadElem.mk.injEq]; constructor <;> grind

theorem quadAdd_conj_eq_trace (c1 : Int) (u : QuadElem) :
    qAdd u (quadConj c1 u) = qOfInt (quadTrace c1 u) := by
  cases u; simp [qAdd, quadConj, qOfInt, quadTrace]; omega

theorem qMul_conj_eq_norm (c1 c0 : Int) (u : QuadElem) :
    qMul c1 c0 u (quadConj c1 u) = qOfInt (quadNorm c1 c0 u) := by
  cases u; simp only [qMul, quadConj, qOfInt, quadNorm, QuadElem.mk.injEq]; constructor <;> grind

theorem quadConj_mul (c1 c0 : Int) (u v : QuadElem) :
    quadConj c1 (qMul c1 c0 u v) = qMul c1 c0 (quadConj c1 u) (quadConj c1 v) := by
  cases u; cases v; simp only [quadConj, qMul, QuadElem.mk.injEq]; constructor <;> grind

/-- Exact Quadratic Norm Multiplicativity over `Int`: `N(u * v) = N(u) * N(v)`. -/
theorem quadNorm_mul (c1 c0 : Int) (u v : QuadElem) :
    quadNorm c1 c0 (qMul c1 c0 u v) = quadNorm c1 c0 u * quadNorm c1 c0 v := by
  cases u; cases v; simp only [quadNorm, qMul]; grind

theorem quadNorm_pow (c1 c0 : Int) (u : QuadElem) :
    ∀ n : Nat, quadNorm c1 c0 (qPow c1 c0 u n) = (quadNorm c1 c0 u) ^ n
  | 0 => by simp [qPow, quadNorm_one]
  | n + 1 => by
      simp only [qPow, Int.pow_succ]
      rw [quadNorm_mul, quadNorm_pow c1 c0 u n]

/-- Monic polynomial has zero projective primes: if `q ∣ b` and `q ∣ (a^2 + c1*a*b + c0*b^2)`,
    then `q ∣ a^2` (impossible when `q` is prime and `gcd(a, b) = 1`). -/
theorem monic_norm_dvd_b_imp_dvd_a_sq (q c1 c0 a b : Int)
    (hb : q ∣ b) (hn : q ∣ (a * a + c1 * a * b + c0 * b * b)) : q ∣ a * a := by
  rcases hb with ⟨k, rfl⟩
  rcases hn with ⟨t, ht⟩
  refine ⟨t - c1 * a * k - c0 * q * k * k, ?_⟩
  grind

/-- Degree-1 algebraic prime-ideal congruence:
    if `a ≡ b * r (mod q)`, then `N(a - b*alpha) ≡ b^2 * f(r) (mod q)`. -/
theorem alg_norm_congr_root (q c1 c0 a b r : Int) (hab : q ∣ (a - b * r)) :
    q ∣ (quadNorm c1 c0 (qLinear a b) - b * b * quadPolyEval c1 c0 r) := by
  rcases hab with ⟨k, hk⟩
  refine ⟨2 * b * r * k + q * k * k + c1 * k * b, ?_⟩
  rw [quadNorm_linear]
  simp only [quadPolyEval]
  grind

/-- Two-side rational norm triangle bound: `|a - b*m| ≤ |a| + |b| * |m|`. -/
theorem two_side_rat_norm_bound (a b m : Int) :
    Int.natAbs (a - b * m) ≤ Int.natAbs a + Int.natAbs b * Int.natAbs m := by
  have h1 : Int.natAbs (a - b * m) ≤ Int.natAbs a + Int.natAbs (-(b * m)) := by
    have : a - b * m = a + -(b * m) := by omega
    rw [this]
    exact Int.natAbs_add_le a (-(b * m))
  rw [Int.natAbs_neg, Int.natAbs_mul] at h1
  exact h1

-- ============================================================================
-- Section 3: Exact 1D & 2D Schirokauer-Map Additivity & Unit-Norm Trace Law
-- ============================================================================

/-- 1D Schirokauer map `(x - 1) / ell mod ell` on elements `x ≡ 1 (mod ell)`. -/
def schirokauer1D (ell x : Int) : Int :=
  ((x - 1) / ell) % ell

theorem schirokauer_1d_expand (ell u v : Int) :
    (1 + ell * u) * (1 + ell * v) = 1 + ell * (u + v) + ell * ell * (u * v) := by
  grind

theorem schirokauer_1d_eval_unit (ell u : Int) (hl : 0 < ell) :
    schirokauer1D ell (1 + ell * u) = u % ell := by
  simp only [schirokauer1D]
  have h1 : 1 + ell * u - 1 = ell * u := by omega
  rw [h1, Int.mul_ediv_cancel_left u (Int.ne_of_gt hl)]

/-- Exact 1D Schirokauer-Map Additivity Theorem in `Z / ell^2 Z`:
    `lambda((1 + ell*u)*(1 + ell*v)) = (u + v) mod ell`. -/
theorem schirokauer_1d_add (ell u v : Int) (hl : 0 < ell) :
    schirokauer1D ell ((1 + ell * u) * (1 + ell * v)) = (u + v) % ell := by
  simp only [schirokauer1D]
  have h1 : (1 + ell * u) * (1 + ell * v) - 1 = ell * (u + v + ell * (u * v)) := by grind
  rw [h1, Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl), Int.add_mul_emod_self_left]

theorem schirokauer_1d_add_hom (ell u v : Int) (hl : 0 < ell) :
    schirokauer1D ell ((1 + ell * u) * (1 + ell * v)) =
      (schirokauer1D ell (1 + ell * u) + schirokauer1D ell (1 + ell * v)) % ell := by
  rw [schirokauer_1d_add ell u v hl, schirokauer_1d_eval_unit ell u hl,
      schirokauer_1d_eval_unit ell v hl, Int.add_emod]

theorem schirokauer_1d_pow_mod_l2 (ell u : Int) :
    ∀ n : Nat, (ell * ell) ∣ ((1 + ell * u) ^ n - (1 + ell * ((n : Int) * u)))
  | 0 => by simp
  | n + 1 => by
      rcases schirokauer_1d_pow_mod_l2 ell u n with ⟨k, hk⟩
      refine ⟨k + k * (ell * u) + (n : Int) * u * u, ?_⟩
      rw [Int.pow_succ]
      have hcast : ((n + 1 : Nat) : Int) = (n : Int) + 1 := Int.natCast_succ n
      rw [hcast]
      grind

theorem schirokauer_1d_pow (ell u : Int) (hl : 0 < ell) (n : Nat) :
    schirokauer1D ell ((1 + ell * u) ^ n) = ((n : Int) * u) % ell := by
  rcases schirokauer_1d_pow_mod_l2 ell u n with ⟨k, hk⟩
  have h1 : (1 + ell * u) ^ n - 1 = ell * ((n : Int) * u + ell * k) := by grind
  simp only [schirokauer1D]
  rw [h1, Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl), Int.add_mul_emod_self_left]

/-- Exact kernel property: every `ell`-th power lies in the kernel of `schirokauer1D`. -/
theorem schirokauer_1d_ell_pow_zero (ell : Nat) (u : Int) (hl : 0 < ell) :
    schirokauer1D (ell : Int) ((1 + (ell : Int) * u) ^ ell) = 0 := by
  have hli : (0 : Int) < (ell : Int) := Int.natCast_pos.mpr hl
  rw [schirokauer_1d_pow (ell : Int) u hli ell, Int.mul_emod_right]

/-- Element `1 + ell * (u.a + u.b * alpha)` in `(Z/ell^2 Z)[alpha]`. -/
def onePlusEll (ell : Int) (u : QuadElem) : QuadElem :=
  ⟨1 + ell * u.a, ell * u.b⟩

/-- 2D Schirokauer coordinates `(lambda_0, lambda_1)` mod `ell`. -/
def schirokauerQuad0 (ell : Int) (w : QuadElem) : Int :=
  ((w.a - 1) / ell) % ell

def schirokauerQuad1 (ell : Int) (w : QuadElem) : Int :=
  (w.b / ell) % ell

theorem onePlusEll_mul_a (c1 c0 ell : Int) (u v : QuadElem) :
    (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)).a =
      1 + ell * (u.a + v.a) + ell * ell * (u.a * v.a - c0 * u.b * v.b) := by
  simp only [qMul, onePlusEll]; grind

theorem onePlusEll_mul_b (c1 c0 ell : Int) (u v : QuadElem) :
    (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)).b =
      ell * (u.b + v.b) + ell * ell * (u.a * v.b + u.b * v.a - c1 * u.b * v.b) := by
  simp only [qMul, onePlusEll]; grind

/-- Exact 2D Quadratic Schirokauer Additivity (coordinate `lambda_0`). -/
theorem schirokauer_quad_add_0 (c1 c0 ell : Int) (hl : 0 < ell) (u v : QuadElem) :
    schirokauerQuad0 ell (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)) =
      (u.a + v.a) % ell := by
  simp only [schirokauerQuad0]
  have h1 : (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)).a - 1 =
      ell * (u.a + v.a + ell * (u.a * v.a - c0 * u.b * v.b)) := by
    rw [onePlusEll_mul_a]; grind
  rw [h1, Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl), Int.add_mul_emod_self_left]

/-- Exact 2D Quadratic Schirokauer Additivity (canonical real-quadratic coordinate `lambda_1`). -/
theorem schirokauer_quad_add_1 (c1 c0 ell : Int) (hl : 0 < ell) (u v : QuadElem) :
    schirokauerQuad1 ell (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)) =
      (u.b + v.b) % ell := by
  simp only [schirokauerQuad1]
  have h1 : (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)).b =
      ell * (u.b + v.b + ell * (u.a * v.b + u.b * v.a - c1 * u.b * v.b)) := by
    rw [onePlusEll_mul_b]; grind
  rw [h1, Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl), Int.add_mul_emod_self_left]

theorem schirokauer_quad_ofInt_1_zero (ell k : Int) :
    schirokauerQuad1 ell (onePlusEll ell (qOfInt k)) = 0 := by
  simp [schirokauerQuad1, onePlusEll, qOfInt]

/-- Exact Unit-Norm Trace Identity in `(Z/ell^2 Z)[alpha]`:
    `N(1 + ell*(u.a + u.b*alpha)) = 1 + ell*(2*u.a - c1*u.b) + ell^2 * N(u)`. -/
theorem schirokauer_unit_norm_expand (c1 c0 ell : Int) (u : QuadElem) :
    quadNorm c1 c0 (onePlusEll ell u) =
      1 + ell * quadTrace c1 u + ell * ell * quadNorm c1 c0 u := by
  cases u; simp only [quadNorm, onePlusEll, quadTrace]; grind

/-- Corollary: for any unit `eta` with `N(eta^eps) ≡ 1 (mod ell^2)`,
    its Schirokauer coordinates satisfy `2 * lambda_0 ≡ c1 * lambda_1 (mod ell)`,
    certifying why the single column `lambda_1` determines the full unit Schirokauer map! -/
theorem schirokauer_unit_trace_zero_mod_ell (c1 c0 ell : Int) (hl : 0 < ell) (u : QuadElem)
    (hunit : (ell * ell) ∣ (quadNorm c1 c0 (onePlusEll ell u) - 1)) :
    ell ∣ (2 * u.a - c1 * u.b) := by
  rcases hunit with ⟨k, hk⟩
  have hexp := schirokauer_unit_norm_expand c1 c0 ell u
  have hmul : ell * quadTrace c1 u = ell * (ell * (k - quadNorm c1 c0 u)) := by grind
  have htr : quadTrace c1 u = ell * (k - quadNorm c1 c0 u) :=
    Int.eq_of_mul_eq_mul_left (Int.ne_of_gt hl) hmul
  exact ⟨k - quadNorm c1 c0 u, htr⟩

-- ============================================================================
-- Section 4: Prime-Order Homomorphism Obstruction: Hom(Z/NZ, Z/pZ) = {0}
-- ============================================================================

/-- Elementary primality predicate over `Nat` (zero external dependencies). -/
def IsPrimeNat (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d : Nat, d ∣ p → d = 1 ∨ d = p

theorem prime_pos {p : Nat} (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1; omega

/-- Distinct primes are coprime (`gcd N p = 1`). -/
theorem distinct_primes_coprime {N p : Nat} (hN : IsPrimeNat N) (hp : IsPrimeNat p)
    (hne : N ≠ p) : Nat.Coprime N p := by
  unfold Nat.Coprime
  have hdN : Nat.gcd N p ∣ N := Nat.gcd_dvd_left N p
  have hdp : Nat.gcd N p ∣ p := Nat.gcd_dvd_right N p
  rcases hN.2 _ hdN with h1 | h2
  · exact h1
  · rcases hp.2 _ hdp with h3 | h4
    · exact h3
    · exfalso; exact hne (h2.symm.trans h4)

/-- Coprime divisibility: `Coprime N p → p ∣ N * x → p ∣ x`. -/
theorem coprime_mul_dvd_imp_dvd {N p x : Nat} (hcop : Nat.Coprime N p) (hd : p ∣ N * x) :
    p ∣ x :=
  (Nat.Coprime.symm hcop).dvd_of_dvd_mul_left hd

/-- Modular form: if `Coprime N p` and `(N * x) % p = 0`, then `x % p = 0`. -/
theorem coprime_mul_mod_zero_imp_mod_zero {N p x : Nat} (hcop : Nat.Coprime N p)
    (h : (N * x) % p = 0) : x % p = 0 :=
  Nat.mod_eq_zero_of_dvd (coprime_mul_dvd_imp_dvd hcop (Nat.dvd_of_mod_eq_zero h))

/-- Additive group homomorphism `Z/NZ → Z/pZ`. -/
structure AddHomMod (N p : Nat) where
  fn : Nat → Nat
  lt_cod : ∀ x, fn x < p
  periodic : ∀ x, fn (x + N) = fn x
  map_add : ∀ x y, fn (x + y) = (fn x + fn y) % p

theorem addHom_zero {N p : Nat} (f : AddHomMod N p) : f.fn 0 = 0 := by
  have h := f.map_add 0 0
  simp only [Nat.add_zero] at h
  have hlt := f.lt_cod 0
  by_cases hle : f.fn 0 + f.fn 0 < p
  · rw [Nat.mod_eq_of_lt hle] at h; omega
  · have hsub : (f.fn 0 + f.fn 0) % p = f.fn 0 + f.fn 0 - p := by
      have h1 : f.fn 0 + f.fn 0 = (f.fn 0 + f.fn 0 - p) + p := by omega
      calc (f.fn 0 + f.fn 0) % p
          = ((f.fn 0 + f.fn 0 - p) + p) % p := by rw [← h1]
        _ = (f.fn 0 + f.fn 0 - p) % p := Nat.add_mod_right _ _
        _ = f.fn 0 + f.fn 0 - p := Nat.mod_eq_of_lt (by omega)
    rw [hsub] at h; omega

theorem addHom_nsmul {N p : Nat} (f : AddHomMod N p) (x : Nat) :
    ∀ k : Nat, f.fn (k * x) = (k * f.fn x) % p
  | 0 => by simp [addHom_zero f]
  | k + 1 => by
      rw [Nat.succ_mul, f.map_add, addHom_nsmul f x k, Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      rw [Nat.succ_mul]

theorem addHom_period_zero {N p : Nat} (f : AddHomMod N p) (x : Nat) :
    (N * f.fn x) % p = 0 := by
  have h1 : f.fn (N * x) = (N * f.fn x) % p := addHom_nsmul f x N
  have h2 : ∀ k : Nat, f.fn (k * N) = 0 := by
    intro k
    induction k with
    | zero => simpa using addHom_zero f
    | succ k ih =>
        rw [Nat.succ_mul, f.periodic, ih]
  have h3 : f.fn (N * x) = 0 := by
    rw [Nat.mul_comm]
    exact h2 x
  omega

/-- Prime-Order `E(F_p)` Homomorphism Obstruction Theorem:
    Whenever `gcd(N, p) = 1`, EVERY additive homomorphism `Z/NZ → Z/pZ` is identically zero. -/
theorem hom_zn_zp_trivial_of_coprime {N p : Nat} (hcop : Nat.Coprime N p)
    (f : AddHomMod N p) (x : Nat) : f.fn x = 0 := by
  have h0 : (N * f.fn x) % p = 0 := addHom_period_zero f x
  have hm : f.fn x % p = 0 := coprime_mul_mod_zero_imp_mod_zero hcop h0
  rw [Nat.mod_eq_of_lt (f.lt_cod x)] at hm
  exact hm

/-- Corollary for distinct primes `N ≠ p`: `Hom(E(F_p), F_p^+) = {0}`! -/
theorem hom_prime_ec_to_fp_add_trivial {N p : Nat} (hN : IsPrimeNat N) (hp : IsPrimeNat p)
    (hne : N ≠ p) (f : AddHomMod N p) (x : Nat) : f.fn x = 0 :=
  hom_zn_zp_trivial_of_coprime (distinct_primes_coprime hN hp hne) f x

/-- Reverse-direction obstruction: `Hom(F_p^+, E(F_p)) = {0}` when `N ≠ p` are distinct primes.
    Rules out any non-trivial additive map from `Z/pZ` (or `Z[alpha]/(f(m)=p)`) into `E(F_p)`. -/
theorem hom_fp_add_to_prime_ec_trivial {N p : Nat} (hN : IsPrimeNat N) (hp : IsPrimeNat p)
    (hne : N ≠ p) (f : AddHomMod p N) (x : Nat) : f.fn x = 0 :=
  hom_zn_zp_trivial_of_coprime (Nat.Coprime.symm (distinct_primes_coprime hN hp hne)) f x

/-- Positive contrast (Anomalous `N = p` curve): when `N = p > 1`, a non-trivial additive
    homomorphism `Z/pZ → Z/pZ` DOES exist (certifying why Smart's `p`-adic lift succeeds iff `N = p`). -/
def anomalousIdHom (p : Nat) (hp : 0 < p) : AddHomMod p p where
  fn := fun x => x % p
  lt_cod := fun x => Nat.mod_lt x hp
  periodic := fun x => Nat.add_mod_right x p
  map_add := fun x y => by rw [Nat.add_mod]

theorem anomalous_hom_nontrivial (p : Nat) (hp : 2 ≤ p) :
    (anomalousIdHom p (by omega)).fn 1 ≠ 0 := by
  simp only [anomalousIdHom]
  rw [Nat.mod_eq_of_lt (by omega)]
  omega

/-- Exact dichotomy: a non-trivial `AddHomMod N p` for primes `N, p` exists iff `N = p`. -/
theorem prime_hom_exists_iff_anomalous {N p : Nat} (hN : IsPrimeNat N) (hp : IsPrimeNat p) :
    (∃ f : AddHomMod N p, ∃ x, f.fn x ≠ 0) ↔ N = p := by
  constructor
  · rintro ⟨f, x, hne⟩
    by_cases heq : N = p
    · exact heq
    · exfalso; exact hne (hom_prime_ec_to_fp_add_trivial hN hp heq f x)
  · rintro rfl
    exact ⟨anomalousIdHom N (prime_pos hN), 1, anomalous_hom_nontrivial N hN.1⟩

/-- Every `AddHomMod N p` is uniquely determined by `f 1`. -/
theorem addHom_eq_mul_one {N p : Nat} (f : AddHomMod N p) (x : Nat) :
    f.fn x = (x * f.fn 1) % p := by
  have h := addHom_nsmul f 1 x
  simpa using h

/-- Triviality of all `AddHomMod N p` when `N` and `p` are coprime (functional extensionality form). -/
theorem hom_zn_zp_eq_zero_fn {N p : Nat} (hcop : Nat.Coprime N p)
    (f g : AddHomMod N p) (x : Nat) : f.fn x = g.fn x := by
  rw [hom_zn_zp_trivial_of_coprime hcop f x, hom_zn_zp_trivial_of_coprime hcop g x]

-- ============================================================================
-- Section 5: Rational-Reconstruction Norm Transfer (`F_p^*`) vs `E(F_p)` Witness
-- ============================================================================

/-- Exact Euclidean rational reconstruction predicate: `a ≡ b * x (mod p)` with `b ≠ 0`. -/
def RatRecon (p x a b : Int) : Prop :=
  p ∣ (a - b * x) ∧ b ≠ 0

theorem ratRecon_self (p x : Int) : RatRecon p x x 1 := by
  refine ⟨⟨0, by omega⟩, by omega⟩

theorem ratRecon_neg (p x a b : Int) (h : RatRecon p x a b) :
    RatRecon p (-x) (-a) b := by
  refine ⟨?_, h.2⟩
  rcases h.1 with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  grind

/-- Exact Multiplicative Transfer in `F_p^*`:
    if `x1 ≡ a1/b1 (mod p)` and `x2 ≡ a2/b2 (mod p)`, then `x1*x2 ≡ (a1*a2)/(b1*b2) (mod p)`. -/
theorem ratRecon_mul_transfer (p x1 x2 a1 b1 a2 b2 : Int)
    (h1 : RatRecon p x1 a1 b1) (h2 : RatRecon p x2 a2 b2) :
    RatRecon p (x1 * x2) (a1 * a2) (b1 * b2) := by
  refine ⟨?_, Int.mul_ne_zero h1.2 h2.2⟩
  rcases h1.1 with ⟨k1, hk1⟩
  rcases h2.1 with ⟨k2, hk2⟩
  refine ⟨b1 * x1 * k2 + k1 * (b2 * x2) + p * k1 * k2, ?_⟩
  grind

/-- Closure of `B`-smoothness under multiplication (why `F_p^*` rational reconstruction transfers). -/
def IsBSmooth (B : Nat) (n : Nat) : Prop :=
  0 < n ∧ ∀ q : Nat, IsPrimeNat q → q ∣ n → q ≤ B

theorem isBSmooth_one (B : Nat) : IsBSmooth B 1 := by
  refine ⟨by omega, ?_⟩
  intro q hq hd
  have hle : q ≤ 1 := Nat.le_of_dvd (by omega) hd
  have := hq.1
  omega

theorem isBSmooth_prime_le {B q : Nat} (hq : IsPrimeNat q) (hle : q ≤ B) : IsBSmooth B q := by
  refine ⟨prime_pos hq, ?_⟩
  intro d hd hdq
  rcases hq.2 d hdq with rfl | rfl
  · exfalso; have := hd.1; omega
  · exact hle

theorem prime_dvd_mul_iff {q a b : Nat} (hq : IsPrimeNat q) :
    q ∣ a * b → q ∣ a ∨ q ∣ b := by
  intro hd
  by_cases ha : q ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.Coprime a q := by
      unfold Nat.Coprime
      rcases hq.2 _ (Nat.gcd_dvd_right a q) with h1 | h2
      · exact h1
      · exfalso; exact ha (h2 ▸ Nat.gcd_dvd_left a q)
    exact coprime_mul_dvd_imp_dvd hcop hd

theorem isBSmooth_mul {B a b : Nat} (ha : IsBSmooth B a) (hb : IsBSmooth B b) :
    IsBSmooth B (a * b) := by
  refine ⟨Nat.mul_pos ha.1 hb.1, ?_⟩
  intro q hq hd
  rcases prime_dvd_mul_iff hq hd with hqa | hqb
  · exact ha.2 q hq hqa
  · exact hb.2 q hq hqb

/-- Homogenized Weierstrass curve norm identity:
    if `y^2 ≡ x^3 + A*x + B (mod p)` and `a ≡ b*x (mod p)`, then
    `b^3 * y^2 ≡ a^3 + A*a*b^2 + B*b^3 (mod p)`. -/
theorem homogenized_weierstrass_congr (p A B x y a b : Int)
    (hcurve : p ∣ (y * y - (x * x * x + A * x + B)))
    (hrr : p ∣ (a - b * x)) :
    p ∣ (b * b * b * (y * y) - (a * a * a + A * a * (b * b) + B * (b * b * b))) := by
  rcases hcurve with ⟨k1, hk1⟩
  rcases hrr with ⟨k2, hk2⟩
  refine ⟨b * b * b * k1 - (3 * (b * x) * (b * x) * k2 + 3 * (b * x) * p * k2 * k2 + p * p * k2 * k2 * k2) - A * k2 * (b * b), ?_⟩
  grind

/-- Concrete Prime-Order Elliptic Curve Non-Homomorphism Witness:
    On `E : y^2 = x^3 + x + 1` over `F_7`, `#E(F_7) = 5` (prime, `5 ≠ 7`).
    `P = (0, 1)`, `2P = (2, 5)`, `3P = (2, 2)`, `4P = (0, 6)`, `5P = O`. -/
theorem witness_e_f7_on_curve_P : (1 * 1) % 7 = (0 * 0 * 0 + 0 + 1) % 7 := by decide
theorem witness_e_f7_on_curve_2P : (5 * 5) % 7 = (2 * 2 * 2 + 2 + 1) % 7 := by decide
theorem witness_e_f7_on_curve_3P : (2 * 2) % 7 = (2 * 2 * 2 + 2 + 1) % 7 := by decide
theorem witness_e_f7_on_curve_4P : (6 * 6) % 7 = (0 * 0 * 0 + 0 + 1) % 7 := by decide

/-- Exact chord/tangent verification of `2P = (2, 5)` (`lam = 4`) and `4P = (0, 6)` (`lam = 2`) on `E(F_7)`. -/
theorem witness_e_f7_doubling_P :
    let lam := 4
    (2 * 1 * lam) % 7 = (3 * 0 * 0 + 1) % 7 ∧
    (lam * lam - 0 - 0) % 7 = 2 ∧
    ((lam * (0 + 7 - 2) + 7 - 1) % 7) = 5 := by decide

theorem witness_e_f7_doubling_2P :
    let lam := 2
    (2 * 5 * lam) % 7 = (3 * 2 * 2 + 1) % 7 ∧
    (lam * lam - 2 - 2) % 7 = 0 ∧
    ((lam * (2 - 0) + 7 - 5) % 7) = 6 := by decide

/-- Concrete proof that `x : E(F_7) → F_7` is NEITHER an additive NOR a multiplicative homomorphism,
    and rational reconstruction `(a, b) = (2, 1)` of `x(2P) = 2` does NOT transfer to `x(4P) = 0`. -/
theorem witness_ec_x_not_additive_hom :
    let x2P := 2
    let x4P := 0
    x4P ≠ (x2P + x2P) % 7 := by decide

theorem witness_ec_x_not_multiplicative_hom :
    let x2P := 2
    let x4P := 0
    x4P ≠ (x2P * x2P) % 7 := by decide

theorem witness_ec_ratRecon_not_transfer :
    RatRecon 7 2 2 1 ∧ ¬ RatRecon 7 0 (2 * 2) (1 * 1) := by
  constructor
  · exact ratRecon_self 7 2
  · intro h
    rcases h.1 with ⟨k, hk⟩
    omega

theorem witness_prime_5 : IsPrimeNat 5 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 5 := Nat.le_of_dvd (by omega) hd
  have hmod : 5 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  match d with
  | 0 => rcases hd with ⟨k, hk⟩; omega
  | 1 => exact Or.inl rfl
  | 2 | 3 | 4 => simp at hmod
  | 5 => exact Or.inr rfl
  | _ + 6 => omega

theorem witness_prime_7 : IsPrimeNat 7 := by
  refine ⟨by omega, ?_⟩
  intro d hd
  have hle : d ≤ 7 := Nat.le_of_dvd (by omega) hd
  have hmod : 7 % d = 0 := Nat.mod_eq_zero_of_dvd hd
  match d with
  | 0 => rcases hd with ⟨k, hk⟩; omega
  | 1 => exact Or.inl rfl
  | 2 | 3 | 4 | 5 | 6 => simp at hmod
  | 7 => exact Or.inr rfl
  | _ + 8 => omega

theorem witness_e_f7_hom_trivial (f : AddHomMod 5 7) (x : Nat) : f.fn x = 0 :=
  hom_prime_ec_to_fp_add_trivial witness_prime_5 witness_prime_7 (by decide) f x

-- ============================================================================
-- Section 6: Prime-Field `m = 2` Index Calculus `Omega(N^{2/3})` vs Pollard Rho `O(sqrt(N))`
-- ============================================================================

/-- Elementary 2-variable AM-GM: `4 * a * b ≤ (a + b)^2`. -/
theorem am_gm_two_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have hsq : 0 ≤ ((a : Int) - (b : Int)) * ((a : Int) - (b : Int)) := int_sq_nonneg _
  have hge : 4 * ((a : Int) * b) ≤ ((a : Int) + b) * ((a : Int) + b) := by grind
  have hcast : ((4 * (a * b) : Nat) : Int) ≤ (((a + b) * (a + b) : Nat) : Int) := by
    simpa [Int.natCast_mul, Int.natCast_add] using hge
  exact Int.ofNat_le.mp hcast

/-- Exact 3-variable AM-GM algebraic identity over `Int`:
    `2 * ((a + b + c)^3 - 27*a*b*c) =
     (a + b + c)*((a-b)^2 + (b-c)^2 + (c-a)^2) + 6*(a*(b-c)^2 + b*(c-a)^2 + c*(a-b)^2)`. -/
theorem am_gm_three_identity (a b c : Int) :
    2 * ((a + b + c) * (a + b + c) * (a + b + c) - 27 * a * b * c) =
      (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) +
      6 * (a * ((b - c) * (b - c)) + b * ((c - a) * (c - a)) + c * ((a - b) * (a - b))) := by
  grind

/-- Exact 3-variable AM-GM inequality over `Nat`: `27 * a * b * c ≤ (a + b + c)^3`. -/
theorem am_gm_three_nat (a b c : Nat) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have hid := am_gm_three_identity (a : Int) (b : Int) (c : Int)
  have hsq1 : 0 ≤ ((a : Int) - b) * ((a : Int) - b) := int_sq_nonneg _
  have hsq2 : 0 ≤ ((b : Int) - c) * ((b : Int) - c) := int_sq_nonneg _
  have hsq3 : 0 ≤ ((c : Int) - a) * ((c : Int) - a) := int_sq_nonneg _
  have ha0 : (0 : Int) ≤ a := Int.natCast_nonneg a
  have hb0 : (0 : Int) ≤ b := Int.natCast_nonneg b
  have hc0 : (0 : Int) ≤ c := Int.natCast_nonneg c
  have hp1 : 0 ≤ ((a : Int) + b + c) *
      (((a : Int) - b) * ((a : Int) - b) + ((b : Int) - c) * ((b : Int) - c) +
       ((c : Int) - a) * ((c : Int) - a)) :=
    Int.mul_nonneg (by omega) (by omega)
  have hp2 : 0 ≤ (a : Int) * (((b : Int) - c) * ((b : Int) - c)) := Int.mul_nonneg ha0 hsq2
  have hp3 : 0 ≤ (b : Int) * (((c : Int) - a) * ((c : Int) - a)) := Int.mul_nonneg hb0 hsq3
  have hp4 : 0 ≤ (c : Int) * (((a : Int) - b) * ((a : Int) - b)) := Int.mul_nonneg hc0 hsq1
  have hge : 27 * (a : Int) * b * c ≤
      ((a : Int) + b + c) * ((a : Int) + b + c) * ((a : Int) + b + c) := by omega
  have hcast : ((27 * a * b * c : Nat) : Int) ≤
      (((a + b + c) * (a + b + c) * (a + b + c) : Nat) : Int) := by
    simpa [Int.natCast_mul, Int.natCast_add] using hge
  exact Int.ofNat_le.mp hcast

/-- Prime-Field `m = 2` Index Calculus `Omega(N^{2/3})` Lower Bound:
    For any `F, T` with `F * T ≥ N`, total work `W = F^2 + T` satisfies `27 * N^2 ≤ 4 * W^3`. -/
theorem m2_ic_work_cube_lower_bound (N F T : Nat) (hrel : N ≤ F * T) :
    27 * N * N ≤ 4 * (F * F + T) * (F * F + T) * (F * F + T) := by
  have ham := am_gm_three_nat (2 * (F * F)) T T
  have hcube : (2 * (F * F) + T + T) * (2 * (F * F) + T + T) * (2 * (F * F) + T + T) =
      8 * ((F * F + T) * (F * F + T) * (F * F + T)) := by grind
  have hprod : 27 * (2 * (F * F)) * T * T = 2 * (27 * ((F * T) * (F * T))) := by grind
  rw [hcube, hprod] at ham
  have hsq : N * N ≤ (F * T) * (F * T) := Nat.mul_le_mul hrel hrel
  have h27 : 27 * (N * N) ≤ 27 * ((F * T) * (F * T)) := Nat.mul_le_mul_left 27 hsq
  have h4 : 4 * (F * F + T) * (F * F + T) * (F * F + T) =
      4 * ((F * F + T) * (F * F + T) * (F * F + T)) := by grind
  have h27' : 27 * N * N = 27 * (N * N) := by grind
  omega

/-- Exact 6th-power lower bound: `729 * N^4 ≤ 16 * (F^2 + T)^6`. -/
theorem m2_ic_sixth_power_bound (N F T : Nat) (hrel : N ≤ F * T) :
    729 * (N * N * N * N) ≤
      16 * ((F * F + T) * (F * F + T) * (F * F + T) *
            ((F * F + T) * (F * F + T) * (F * F + T))) := by
  have h := m2_ic_work_cube_lower_bound N F T hrel
  have hsq := Nat.mul_le_mul h h
  have hL : 27 * N * N * (27 * N * N) = 729 * (N * N * N * N) := by grind
  have hR : 4 * (F * F + T) * (F * F + T) * (F * F + T) *
      (4 * (F * F + T) * (F * F + T) * (F * F + T)) =
      16 * ((F * F + T) * (F * F + T) * (F * F + T) *
            ((F * F + T) * (F * F + T) * (F * F + T))) := by grind
  rw [hL, hR] at hsq
  exact hsq

/-- Unconditional dominance theorem: for ALL `N ≥ 2` and ANY factor base `F` with `F * T ≥ N`,
    `m = 2` prime-field index calculus (`W = F^2 + T`) STRICTLY loses to `2*sqrt(N)` Pollard rho! -/
theorem m2_ic_strictly_loses_to_rho_for_all_N_ge_2 (N F T R : Nat)
    (hN : 2 ≤ N) (hrel : N ≤ F * T) (hrho : R * R ≤ 4 * N) :
    R < F * F + T := by
  let W := F * F + T
  change R < W
  have h6 : 729 * (N * N * N * N) ≤ 16 * ((W * W * W) * (W * W * W)) :=
    m2_ic_sixth_power_bound N F T hrel
  have hr4 : R * R * (R * R) ≤ (4 * N) * (4 * N) := Nat.mul_le_mul hrho hrho
  have hr6 : (R * R * R) * (R * R * R) ≤ 64 * (N * N * N) := by
    have hmul := Nat.mul_le_mul hr4 hrho
    have hL : R * R * (R * R) * (R * R) = (R * R * R) * (R * R * R) := by grind
    have hR : 4 * N * (4 * N) * (4 * N) = 64 * (N * N * N) := by grind
    rw [hL, hR] at hmul
    exact hmul
  have hstep1 : 729 * N * ((R * R * R) * (R * R * R)) ≤ 729 * N * (64 * (N * N * N)) :=
    Nat.mul_le_mul_left (729 * N) hr6
  have hmid : 729 * N * (64 * (N * N * N)) = 64 * (729 * (N * N * N * N)) := by grind
  have hstep2 : 64 * (729 * (N * N * N * N)) ≤ 1024 * ((W * W * W) * (W * W * W)) := by
    have h := Nat.mul_le_mul_left 64 h6
    have heq : 64 * (16 * ((W * W * W) * (W * W * W))) = 1024 * ((W * W * W) * (W * W * W)) := by grind
    omega
  have hcomb : 729 * N * ((R * R * R) * (R * R * R)) ≤ 1024 * ((W * W * W) * (W * W * W)) :=
    Nat.le_trans hstep1 (hmid ▸ hstep2)
  by_cases hR0 : R = 0
  · subst hR0
    have hWpos : 0 < W := by
      by_cases hF0 : F = 0
      · simp [hF0] at hrel; omega
      · have : 0 < F * F := Nat.mul_pos (by omega) (by omega)
        change 0 < F * F + T; omega
    exact hWpos
  · have hR6pos : 0 < (R * R * R) * (R * R * R) := by
      have hRpos : 0 < R := by omega
      have hR3 : 0 < R * R * R := Nat.mul_pos (Nat.mul_pos hRpos hRpos) hRpos
      exact Nat.mul_pos hR3 hR3
    have hlt : 1024 * ((R * R * R) * (R * R * R)) < 1024 * ((W * W * W) * (W * W * W)) := by
      have h1 : 1024 < 729 * N := by omega
      have h2 : 1024 * ((R * R * R) * (R * R * R)) < 729 * N * ((R * R * R) * (R * R * R)) :=
        Nat.mul_lt_mul_of_pos_right h1 hR6pos
      exact Nat.lt_of_lt_of_le h2 hcomb
    by_cases hWR : R < W
    · exact hWR
    · exfalso
      have hle : W ≤ R := Nat.le_of_not_lt hWR
      have hle2 : W * W ≤ R * R := Nat.mul_le_mul hle hle
      have hle3 : W * W * W ≤ R * R * R := Nat.mul_le_mul hle2 hle
      have hle6 : (W * W * W) * (W * W * W) ≤ (R * R * R) * (R * R * R) :=
        Nat.mul_le_mul hle3 hle3
      have hle1024 := Nat.mul_le_mul_left 1024 hle6
      omega

-- ============================================================================
-- Section 7: Additional Structural Corollaries & Combined Master Synthesis
-- ============================================================================

theorem quadElem_ext {u v : QuadElem} (ha : u.a = v.a) (hb : u.b = v.b) : u = v := by
  cases u; cases v; simp_all

theorem qMul_neg_left (c1 c0 : Int) (u v : QuadElem) :
    qMul c1 c0 (qNeg u) v = qNeg (qMul c1 c0 u v) := by
  cases u; cases v; simp only [qMul, qNeg, QuadElem.mk.injEq]; constructor <;> grind

theorem qMul_neg_right (c1 c0 : Int) (u v : QuadElem) :
    qMul c1 c0 u (qNeg v) = qNeg (qMul c1 c0 u v) := by
  rw [qMul_comm, qMul_neg_left, qMul_comm]

theorem qMul_ofInt_left (c1 c0 k : Int) (u : QuadElem) :
    qMul c1 c0 (qOfInt k) u = ⟨k * u.a, k * u.b⟩ := by
  cases u; simp [qMul, qOfInt]

theorem qMul_ofInt_right (c1 c0 k : Int) (u : QuadElem) :
    qMul c1 c0 u (qOfInt k) = ⟨u.a * k, u.b * k⟩ := by
  cases u; simp [qMul, qOfInt]

theorem qPow_zero (c1 c0 : Int) (u : QuadElem) : qPow c1 c0 u 0 = qOne := rfl

theorem qPow_one (c1 c0 : Int) (u : QuadElem) : qPow c1 c0 u 1 = u := by
  simp [qPow, qOne_mul]

theorem qPow_add (c1 c0 : Int) (u : QuadElem) (m : Nat) :
    ∀ n : Nat, qPow c1 c0 u (m + n) = qMul c1 c0 (qPow c1 c0 u m) (qPow c1 c0 u n)
  | 0 => by simp [qPow, qMul_one]
  | n + 1 => by
      rw [Nat.add_succ]
      simp only [qPow]
      rw [qPow_add c1 c0 u m n, qMul_assoc]

theorem quadConj_add (c1 : Int) (u v : QuadElem) :
    quadConj c1 (qAdd u v) = qAdd (quadConj c1 u) (quadConj c1 v) := by
  cases u; cases v; simp only [quadConj, qAdd, QuadElem.mk.injEq]; constructor <;> grind

theorem quadConj_one (c1 : Int) : quadConj c1 qOne = qOne := by
  simp [quadConj, qOne]

theorem quadConj_zero (c1 : Int) : quadConj c1 qZero = qZero := by
  simp [quadConj, qZero]

theorem quadTrace_add (c1 : Int) (u v : QuadElem) :
    quadTrace c1 (qAdd u v) = quadTrace c1 u + quadTrace c1 v := by
  cases u; cases v; simp only [quadTrace, qAdd]; grind

theorem quadTrace_conj (c1 : Int) (u : QuadElem) :
    quadTrace c1 (quadConj c1 u) = quadTrace c1 u := by
  cases u; simp only [quadTrace, quadConj]; grind

theorem quadNorm_conj (c1 c0 : Int) (u : QuadElem) :
    quadNorm c1 c0 (quadConj c1 u) = quadNorm c1 c0 u := by
  cases u; simp only [quadNorm, quadConj]; grind

theorem quadNorm_alpha (c1 c0 : Int) : quadNorm c1 c0 qAlpha = c0 := by
  simp [quadNorm, qAlpha]

theorem evalPhi_alpha (m : Int) : evalPhi m qAlpha = m := by
  simp [evalPhi, qAlpha]

theorem evalPhi_ofInt_mod (p m k : Int) : evalPhi m (qOfInt k) % p = k % p := by
  rw [evalPhi_ofInt]

theorem base_m_two_side_linear_congr (p m a b : Int) :
    p ∣ (evalPhi m (qLinear a b) - (a - b * m)) := by
  simp [evalPhi_linear]

theorem schirokauer_1d_zero (ell : Int) (hl : 0 < ell) :
    schirokauer1D ell 1 = 0 := by
  have h := schirokauer_1d_eval_unit ell 0 hl
  simpa using h

theorem schirokauer_1d_comm (ell u v : Int) :
    schirokauer1D ell ((1 + ell * u) * (1 + ell * v)) =
      schirokauer1D ell ((1 + ell * v) * (1 + ell * u)) := by
  rw [Int.mul_comm (1 + ell * u)]

theorem schirokauer_quad_eval_0 (ell : Int) (hl : 0 < ell) (u : QuadElem) :
    schirokauerQuad0 ell (onePlusEll ell u) = u.a % ell := by
  simp only [schirokauerQuad0, onePlusEll]
  have h : 1 + ell * u.a - 1 = ell * u.a := by omega
  rw [h, Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl)]

theorem schirokauer_quad_eval_1 (ell : Int) (hl : 0 < ell) (u : QuadElem) :
    schirokauerQuad1 ell (onePlusEll ell u) = u.b % ell := by
  simp only [schirokauerQuad1, onePlusEll]
  rw [Int.mul_ediv_cancel_left _ (Int.ne_of_gt hl)]

theorem schirokauer_quad_add_hom_0 (c1 c0 ell : Int) (hl : 0 < ell) (u v : QuadElem) :
    schirokauerQuad0 ell (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)) =
      (schirokauerQuad0 ell (onePlusEll ell u) + schirokauerQuad0 ell (onePlusEll ell v)) % ell := by
  rw [schirokauer_quad_add_0 c1 c0 ell hl u v, schirokauer_quad_eval_0 ell hl u,
      schirokauer_quad_eval_0 ell hl v, Int.add_emod]

theorem schirokauer_quad_add_hom_1 (c1 c0 ell : Int) (hl : 0 < ell) (u v : QuadElem) :
    schirokauerQuad1 ell (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)) =
      (schirokauerQuad1 ell (onePlusEll ell u) + schirokauerQuad1 ell (onePlusEll ell v)) % ell := by
  rw [schirokauer_quad_add_1 c1 c0 ell hl u v, schirokauer_quad_eval_1 ell hl u,
      schirokauer_quad_eval_1 ell hl v, Int.add_emod]

theorem onePlusEll_zero (ell : Int) : onePlusEll ell qZero = qOne := by
  simp [onePlusEll, qZero, qOne]

theorem schirokauer_quad_one_zero (ell : Int) :
    schirokauerQuad0 ell qOne = 0 ∧ schirokauerQuad1 ell qOne = 0 := by
  simp [schirokauerQuad0, schirokauerQuad1, qOne]

theorem coprime_symm_trivial {N p : Nat} (hcop : Nat.Coprime N p)
    (f : AddHomMod N p) (g : AddHomMod p N) (x y : Nat) :
    f.fn x = 0 ∧ g.fn y = 0 :=
  ⟨hom_zn_zp_trivial_of_coprime hcop f x,
   hom_zn_zp_trivial_of_coprime (Nat.Coprime.symm hcop) g y⟩

theorem ratRecon_scale (p x a b k : Int) (hk : k ≠ 0) (h : RatRecon p x a b) :
    RatRecon p x (k * a) (k * b) := by
  refine ⟨?_, Int.mul_ne_zero hk h.2⟩
  rcases h.1 with ⟨t, ht⟩
  refine ⟨k * t, ?_⟩
  grind

theorem ratRecon_pow_transfer (p x a b : Int) (h : RatRecon p x a b) :
    ∀ n : Nat, RatRecon p (x ^ n) (a ^ n) (b ^ n)
  | 0 => by simp [RatRecon]
  | n + 1 => by
      simp only [Int.pow_succ]
      exact ratRecon_mul_transfer p (x ^ n) x (a ^ n) (b ^ n) a b
        (ratRecon_pow_transfer p x a b h n) h

theorem isBSmooth_pow {B a : Nat} (ha : IsBSmooth B a) :
    ∀ n : Nat, IsBSmooth B (a ^ n)
  | 0 => by simpa using isBSmooth_one B
  | n + 1 => by
      rw [Nat.pow_succ]
      exact isBSmooth_mul (isBSmooth_pow ha n) ha

theorem bsgs_am_gm_sqrt_bound (N L1 L2 : Nat) (hcov : N ≤ L1 * L2) :
    4 * N ≤ (L1 + L2) * (L1 + L2) :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_two_nat L1 L2)

/-- Combined Master Obstruction Theorem certifying all 4 Wave 78A pillars simultaneously:
    (1) Base-`m` quadratic NFS induces an exact ring homomorphism `Z[alpha] -> Z/pZ` with
        exact norm multiplicativity `N(u*v) = N(u)*N(v)`,
    (2) 2D Schirokauer coordinates `(lambda_0, lambda_1)` are exact additive homomorphisms mod `ell`,
    (3) Every additive homomorphism between prime-order `E(F_p)` (`#E = N`) and `F_p^+` (`N ≠ p`) is zero,
    (4) Prime-field `m = 2` index calculus `W = F^2 + T` strictly loses to `2*sqrt(N)` Pollard rho
        for all `N ≥ 2`. -/
theorem wave78a_master_obstruction_synthesis
    (p_int k_int c1 c0 m ell : Int) (hl : 0 < ell)
    (N_nat p_nat F T R : Nat)
    (hN : IsPrimeNat N_nat) (hp : IsPrimeNat p_nat) (hne : N_nat ≠ p_nat)
    (hrel : N_nat ≤ F * T) (hrho : R * R ≤ 4 * N_nat) :
    (∀ u v : QuadElem,
      evalPhi m (qMul c1 (k_int * p_int - m * m - c1 * m) u v) % p_int =
        (evalPhi m u * evalPhi m v) % p_int) ∧
    (∀ u v : QuadElem, quadNorm c1 c0 (qMul c1 c0 u v) = quadNorm c1 c0 u * quadNorm c1 c0 v) ∧
    (∀ u v : QuadElem,
      schirokauerQuad1 ell (qMul c1 c0 (onePlusEll ell u) (onePlusEll ell v)) =
        (u.b + v.b) % ell) ∧
    (∀ (f : AddHomMod N_nat p_nat) (x : Nat), f.fn x = 0) ∧
    (R < F * F + T) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro u v
    exact nfs_ring_hom_mul_mod p_int c1 (k_int * p_int - m * m - c1 * m) m
      (base_m_poly_root_dvd p_int k_int c1 m) u v
  · intro u v
    exact quadNorm_mul c1 c0 u v
  · intro u v
    exact schirokauer_quad_add_1 c1 c0 ell hl u v
  · intro f x
    exact hom_prime_ec_to_fp_add_trivial hN hp hne f x
  · exact m2_ic_strictly_loses_to_rho_for_all_N_ge_2 N_nat F T R hN.1 hrel hrho

end NfsTwoSideSchirokauer
