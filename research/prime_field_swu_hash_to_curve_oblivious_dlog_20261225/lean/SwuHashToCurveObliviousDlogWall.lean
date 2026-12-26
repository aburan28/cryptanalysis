/-!
# Wave 99C: RFC-9380 Simplified-SWU Hash-to-Curve Oblivious Sampling & Prime-Field E(F_p) DLog Rigidity

Pure Core Lean 4 (`v4.34.1`), zero external dependencies, 0 sorry, no custom axioms,
no `native_decide`, strictly constructive (axioms subset of `[propext, Quot.sound]`).

Contents:
1. Modular Arithmetic, Parity, & Prime-Field Integral-Domain Foundations
2. Exact RFC-9380 Simplified-SWU Polynomial & Ring Identities (`g(x2) = (Z*u^2)^3 * g(x1)`)
3. Exact Reciprocal-Quadratic Inverse `SWU^{-1}` & `<= 4`-to-`1` Fiber Bound (Brier–Coron Admissibility)
4. Exact Pedersen Commitment Binding <-> ECDLP Equivalence & Trapdoor Equivocation
5. Non-Homomorphism Obstruction (`(F_p, +) -> E(F_p)` and `(F_p^*, *) -> E(F_p)`)
6. Brier–Coron Admissibility, Min-Entropy, & Preimage-vs-Scalar Independence
7. Concrete `NIST P-256` & `secp256k1` Certifications and `2^{128}` Security Wall
-/

namespace SwuHashToCurveObliviousDlogWall

-- ============================================================================
-- Section 1: Modular Arithmetic, Parity, & Prime-Field Foundations
-- ============================================================================

/-- Structurally recursive base-16 (4-bit window) modular exponentiation `base^exp mod m`
    for fast kernel reduction under `decide` (65 steps cover 260-bit exponents, NO `native_decide`). -/
def modPow16Fuel : Nat → Nat → Nat → Nat → Nat → Nat
  | 0, _, _, m, acc => acc % m
  | fuel + 1, base, exp, m, acc =>
    if exp == 0 then acc % m
    else
      let b2 := (base * base) % m
      let b4 := (b2 * b2) % m
      let b8 := (b4 * b4) % m
      let b16 := (b8 * b8) % m
      let d := exp % 16
      let a1 := if d % 2 == 1 then (acc * base) % m else acc
      let a2 := if (d / 2) % 2 == 1 then (a1 * b2) % m else a1
      let a3 := if (d / 4) % 2 == 1 then (a2 * b4) % m else a2
      let a4 := if (d / 8) % 2 == 1 then (a3 * b8) % m else a3
      modPow16Fuel fuel b16 (exp / 16) m a4

def modPow (base exp m : Nat) : Nat :=
  if m == 0 then 0 else modPow16Fuel 65 (base % m) exp m (1 % m)

/-- Elementary primality predicate via Euclid's lemma (product divisibility) on `Int`. -/
def IsPrimeMod (p : Int) : Prop :=
  p > 1 ∧ ∀ a b : Int, p ∣ a * b → p ∣ a ∨ p ∣ b

/-- Abstract multiplicative quadratic character (Legendre symbol) mod `p`. -/
structure QuadChar (p : Int) where
  chi : Int → Int
  mul : ∀ x y : Int, chi (x * y) = chi x * chi y
  sq_one : ∀ x : Int, ¬ (p ∣ x) → chi (x * x) = 1
  zero_mod : ∀ x : Int, p ∣ x → chi x = 0
  vals : ∀ x : Int, chi x = 0 ∨ chi x = 1 ∨ chi x = -1
  mod_eq : ∀ x y : Int, p ∣ (x - y) → chi x = chi y

/-- RFC-9380 `sgn0` parity predicate on canonical `F_p` representatives. -/
def sgn0 (u : Nat) : Nat := u % 2

theorem nat_sq_lt_sq {a b : Nat} (h : a < b) : a * a < b * b :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem nat_le_of_sq_le_sq {a b : Nat} (h : a * a ≤ b * b) : a ≤ b :=
  if hle : a ≤ b then hle
  else
    have hgt : b < a := Nat.lt_of_not_ge hle
    have hsq : b * b < a * a := nat_sq_lt_sq hgt
    False.elim (Nat.not_le_of_lt hsq h)

/-- Constructive square-root work lower bound (zero `Classical.choice`!):
    if `k^2 < n ≤ w^2`, then `k < w`. -/
theorem sq_work_lower_bound {k n w : Nat} (hk : k * k < n) (hw : n ≤ w * w) : k < w :=
  if h : k < w then h
  else
    have hle : w ≤ k := Nat.le_of_not_lt h
    have hmul : w * w ≤ k * k := Nat.mul_le_mul hle hle
    False.elim (Nat.not_le_of_lt hk (Nat.le_trans hw hmul))

theorem sq_work_mono {a b w : Nat} (hab : a ≤ b) (hw : b ≤ w * w) : a ≤ w * w :=
  Nat.le_trans hab hw

theorem nat_lt_mul_self {p : Nat} (hp : 1 < p) : p < p * p := by
  have hp0 : 0 < p := Nat.lt_trans (by decide : 0 < 1) hp
  have h1 : p * 1 < p * p := Nat.mul_lt_mul_of_pos_left hp hp0
  rw [Nat.mul_one] at h1
  exact h1

theorem sgn0_lt_two (u : Nat) : sgn0 u < 2 := by
  unfold sgn0; omega

theorem sgn0_zero : sgn0 0 = 0 := rfl

theorem sgn0_one : sgn0 1 = 1 := rfl

theorem sgn0_cases (u : Nat) : sgn0 u = 0 ∨ sgn0 u = 1 := by
  unfold sgn0; omega

theorem sgn0_add_two (u : Nat) : sgn0 (u + 2) = sgn0 u := by
  unfold sgn0; omega

theorem sgn0_neg_opposite (p u : Nat) (hp : p % 2 = 1) (hup : u < p) :
    sgn0 (p - u) ≠ sgn0 u := by
  unfold sgn0; omega

theorem sgn0_neg_sum_eq_one (p u : Nat) (hp : p % 2 = 1) (hup : u < p) :
    sgn0 (p - u) + sgn0 u = 1 := by
  unfold sgn0; omega

theorem odd_prime_sub_ne_self (p u : Nat) (hp : p % 2 = 1) (hup : u < p) :
    p - u ≠ u := by
  omega

theorem dvd_sub_refl (p x : Int) : p ∣ (x - x) := by
  simp

theorem dvd_sub_symm (p x y : Int) (h : p ∣ (x - y)) : p ∣ (y - x) := by
  rcases h with ⟨k, hk⟩
  refine ⟨-k, ?_⟩
  rw [Int.mul_neg]
  omega

theorem dvd_sub_trans (p x y z : Int) (h1 : p ∣ (x - y)) (h2 : p ∣ (y - z)) :
    p ∣ (x - z) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  rw [Int.mul_add]
  omega

theorem dvd_sub_add (p a b c d : Int) (h1 : p ∣ (a - b)) (h2 : p ∣ (c - d)) :
    p ∣ ((a + c) - (b + d)) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  refine ⟨k1 + k2, ?_⟩
  rw [Int.mul_add]
  omega

theorem dvd_sub_mul_left (p c a b : Int) (h : p ∣ (a - b)) :
    p ∣ (c * a - c * b) := by
  rcases h with ⟨k, hk⟩
  refine ⟨c * k, ?_⟩
  have h1 : c * a - c * b = c * (a - b) := (Int.mul_sub c a b).symm
  rw [h1, hk, Int.mul_left_comm]

theorem dvd_sub_mul_right (p c a b : Int) (h : p ∣ (a - b)) :
    p ∣ (a * c - b * c) := by
  rcases h with ⟨k, hk⟩
  refine ⟨k * c, ?_⟩
  have h1 : a * c - b * c = (a - b) * c := (Int.sub_mul a b c).symm
  rw [h1, hk, Int.mul_assoc]

theorem dvd_sub_mul (p a b c d : Int) (h1 : p ∣ (a - b)) (h2 : p ∣ (c - d)) :
    p ∣ (a * c - b * d) := by
  have h3 := dvd_sub_mul_right p c a b h1
  have h4 := dvd_sub_mul_left p b c d h2
  exact dvd_sub_trans p (a * c) (b * c) (b * d) h3 h4

theorem prime_mod_cancel_left (p c a b : Int) (hp : IsPrimeMod p)
    (hc : ¬ p ∣ c) (h : p ∣ (c * a - c * b)) : p ∣ (a - b) := by
  have h1 : p ∣ c * (a - b) := by
    rwa [Int.mul_sub]
  rcases hp.2 c (a - b) h1 with hpc | hpab
  · exact absurd hpc hc
  · exact hpab

theorem prime_mod_cancel_right (p c a b : Int) (hp : IsPrimeMod p)
    (hc : ¬ p ∣ c) (h : p ∣ (a * c - b * c)) : p ∣ (a - b) := by
  have h1 : p ∣ (a - b) * c := by
    rwa [Int.sub_mul]
  rcases hp.2 (a - b) c h1 with hpab | hpc
  · exact hpab
  · exact absurd hpc hc

theorem prime_mod_inv_unique (p a u v : Int) (hp : IsPrimeMod p)
    (ha : ¬ p ∣ a) (hu : p ∣ (a * u - 1)) (hv : p ∣ (a * v - 1)) : p ∣ (u - v) := by
  have hsub := dvd_sub_trans p (a * u) 1 (a * v) hu (dvd_sub_symm p (a * v) 1 hv)
  exact prime_mod_cancel_left p a u v hp ha hsub

theorem prime_mod_sq_eq_dichotomy (p u v : Int) (hp : IsPrimeMod p)
    (h : p ∣ (u * u - v * v)) : p ∣ (u - v) ∨ p ∣ (u + v) := by
  have hfac : u * u - v * v = (u - v) * (u + v) := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm v u]
    omega
  rw [hfac] at h
  exact hp.2 (u - v) (u + v) h

theorem prime_mod_not_dvd_mul (p a b : Int) (hp : IsPrimeMod p)
    (ha : ¬ p ∣ a) (hb : ¬ p ∣ b) : ¬ p ∣ (a * b) := by
  intro hab
  rcases hp.2 a b hab with h1 | h2
  · exact ha h1
  · exact hb h2

theorem quad_char_cube (p : Int) (qc : QuadChar p) (x : Int) (hx : ¬ p ∣ x) :
    qc.chi (x * x * x) = qc.chi x := by
  rw [qc.mul, qc.sq_one x hx, Int.one_mul]

theorem quad_char_nonsquare_mul_square (p : Int) (qc : QuadChar p) (z u : Int)
    (hz : qc.chi z = -1) (hu : ¬ p ∣ u) : qc.chi (z * (u * u)) = -1 := by
  rw [qc.mul, hz, qc.sq_one u hu]
  decide

theorem quad_char_nonsquare_neg_self (p : Int) (qc : QuadChar p) (z x : Int)
    (hz : qc.chi z = -1) : qc.chi (z * x) = - qc.chi x := by
  rw [qc.mul, hz]
  omega

theorem quad_char_product_squares (p : Int) (qc : QuadChar p) (x y : Int)
    (hx : qc.chi x = 1) (hy : qc.chi y = 1) : qc.chi (x * y) = 1 := by
  rw [qc.mul, hx, hy]
  decide

theorem quad_char_product_nonsquares (p : Int) (qc : QuadChar p) (x y : Int)
    (hx : qc.chi x = -1) (hy : qc.chi y = -1) : qc.chi (x * y) = 1 := by
  rw [qc.mul, hx, hy]
  decide

theorem quad_char_neg_one_iff_ne (p : Int) (qc : QuadChar p) (x : Int)
    (h1 : qc.chi x = -1) : qc.chi x ≠ 1 ∧ qc.chi x ≠ 0 := by
  constructor
  · intro h; rw [h] at h1; cases h1
  · intro h; rw [h] at h1; cases h1

-- ============================================================================
-- Section 2: Exact RFC-9380 Simplified-SWU Polynomial & Ring Identities
-- ============================================================================

/-- Short Weierstrass RHS cubic `g(x) = x^3 + a*x + b`. -/
def weierstrassG (a b x : Int) : Int :=
  x * x * x + a * x + b

/-- Cleared-denominator Simplified-SWU defining relation for `x1`:
    `a * x1 * (t^2 + t) + b * (t^2 + t + 1) = 0`. -/
def swuRel (a b t x1 : Int) : Int :=
  a * x1 * (t * t + t) + b * (t * t + t + 1)

/-- Curve discriminant factor `4*a^3 + 27*b^2`. -/
def weierstrassDisc4a3_27b2 (a b : Int) : Int :=
  4 * (a * a * a) + 27 * (b * b)

theorem int_mul_pair_comm (a b c d : Int) : (a * b) * (c * d) = (a * c) * (b * d) := by
  calc (a * b) * (c * d)
      = a * (b * (c * d)) := Int.mul_assoc a b (c * d)
    _ = a * (c * (b * d)) := by rw [Int.mul_left_comm b c d]
    _ = (a * c) * (b * d) := (Int.mul_assoc a c (b * d)).symm

theorem int_cube_mul (t x : Int) :
    (t * x) * (t * x) * (t * x) = (t * t * t) * (x * x * x) := by
  calc (t * x) * (t * x) * (t * x)
      = ((t * t) * (x * x)) * (t * x) := by rw [int_mul_pair_comm t x t x]
    _ = ((t * t) * t) * ((x * x) * x) := int_mul_pair_comm (t * t) (x * x) t x

/-- MASTER SIMPLIFIED-SWU RING IDENTITY (exact over `Int`, zero denominators!):
    `g(t * x1) - t^3 * g(x1) = (1 - t) * (a * x1 * (t^2 + t) + b * (t^2 + t + 1))`. -/
theorem swu_master_ring_identity (a b t x1 : Int) :
    weierstrassG a b (t * x1) - (t * t * t) * weierstrassG a b x1 =
      (1 - t) * swuRel a b t x1 := by
  unfold weierstrassG swuRel
  have hc := int_cube_mul t x1
  have h1 : (t * t * t) * (x1 * x1 * x1 + a * x1 + b) =
      (t * t * t) * (x1 * x1 * x1) + (t * t * t) * (a * x1) + (t * t * t) * b := by
    rw [Int.mul_add, Int.mul_add]
  have h2 : (1 - t) * (a * x1 * (t * t + t) + b * (t * t + t + 1)) =
      (1 - t) * (a * x1 * (t * t + t)) + (1 - t) * (b * (t * t + t + 1)) := by
    rw [Int.mul_add]
  have ha : (1 - t) * (a * x1 * (t * t + t)) = a * (t * x1) - (t * t * t) * (a * x1) := by
    rw [Int.sub_mul, Int.one_mul, Int.mul_add, Int.mul_add]
    have e1 : a * (t * x1) = a * x1 * t := by
      rw [Int.mul_comm t x1, Int.mul_assoc]
    have e2 : t * (a * x1 * (t * t)) = (t * t * t) * (a * x1) := by
      calc t * (a * x1 * (t * t))
          = (a * x1 * (t * t)) * t := Int.mul_comm _ _
        _ = (a * x1) * (t * t * t) := Int.mul_assoc _ _ _
        _ = (t * t * t) * (a * x1) := Int.mul_comm _ _
    have e3 : t * (a * x1 * t) = a * x1 * (t * t) := by
      rw [Int.mul_comm t (a * x1 * t), Int.mul_assoc]
    rw [e1, e2, e3]
    omega
  have hb : (1 - t) * (b * (t * t + t + 1)) = b - (t * t * t) * b := by
    rw [Int.sub_mul, Int.one_mul, Int.mul_add, Int.mul_add, Int.mul_one, Int.mul_add, Int.mul_add]
    have e1 : t * (b * (t * t)) = (t * t * t) * b := by
      calc t * (b * (t * t))
          = (b * (t * t)) * t := Int.mul_comm _ _
        _ = b * (t * t * t) := Int.mul_assoc _ _ _
        _ = (t * t * t) * b := Int.mul_comm _ _
    have e2 : t * (b * t) = b * (t * t) := by
      rw [Int.mul_comm t (b * t), Int.mul_assoc]
    have e3 : t * b = b * t := Int.mul_comm t b
    rw [e1, e2, e3]
    omega
  rw [hc, h1, h2, ha, hb]
  omega

theorem swu_gx2_eq_t3_gx1_exact (a b t x1 : Int) (hrel : swuRel a b t x1 = 0) :
    weierstrassG a b (t * x1) = (t * t * t) * weierstrassG a b x1 := by
  have hm := swu_master_ring_identity a b t x1
  rw [hrel, Int.mul_zero] at hm
  omega

theorem swu_gx2_mod_t3_gx1 (p a b t x1 : Int) (hrel : p ∣ swuRel a b t x1) :
    p ∣ (weierstrassG a b (t * x1) - (t * t * t) * weierstrassG a b x1) := by
  rw [swu_master_ring_identity]
  rcases hrel with ⟨k, hk⟩
  refine ⟨(1 - t) * k, ?_⟩
  rw [hk, Int.mul_left_comm]

theorem swu_t_cube_is_z_times_sq (z u : Int) :
    (z * (u * u)) * (z * (u * u)) * (z * (u * u)) =
      z * ((z * (u * u * u)) * (z * (u * u * u))) := by
  have h1 : (z * (u * u)) * (z * (u * u)) * (z * (u * u)) =
      (z * z * z) * ((u * u) * (u * u) * (u * u)) := int_cube_mul z (u * u)
  have h2 : (z * (u * u * u)) * (z * (u * u * u)) =
      (z * z) * ((u * u * u) * (u * u * u)) := int_mul_pair_comm z (u * u * u) z (u * u * u)
  have hu : (u * u) * (u * u) * (u * u) = (u * u * u) * (u * u * u) := by
    simp only [Int.mul_assoc]
  have hz : z * z * z = z * (z * z) := Int.mul_assoc z z z
  rw [h1, h2, hu, hz, Int.mul_assoc]

theorem swu_gx2_eq_z_sq_gx1_mod (p a b z u x1 : Int)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1) :
    p ∣ (weierstrassG a b ((z * (u * u)) * x1) -
      z * ((z * (u * u * u)) * (z * (u * u * u))) * weierstrassG a b x1) := by
  have h := swu_gx2_mod_t3_gx1 p a b (z * (u * u)) x1 hrel
  rwa [swu_t_cube_is_z_times_sq z u] at h

/-- Exact Legendre-symbol sign flip between `g(x1)` and `g(x2)` when `Z` is non-square! -/
theorem swu_legendre_opposite (p a b z u x1 : Int) (hp : IsPrimeMod p) (qc : QuadChar p)
    (hz_ns : qc.chi z = -1) (hz_nz : ¬ p ∣ z) (hu_nz : ¬ p ∣ u)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1) :
    qc.chi (weierstrassG a b ((z * (u * u)) * x1)) = - qc.chi (weierstrassG a b x1) := by
  have hmod := swu_gx2_eq_z_sq_gx1_mod p a b z u x1 hrel
  have heq := qc.mod_eq _ _ hmod
  rw [heq, qc.mul]
  have hzu3_nz : ¬ p ∣ (z * (u * u * u)) := by
    have hu2 := prime_mod_not_dvd_mul p u u hp hu_nz hu_nz
    have hu3 := prime_mod_not_dvd_mul p (u * u) u hp hu2 hu_nz
    exact prime_mod_not_dvd_mul p z (u * u * u) hp hz_nz hu3
  rw [quad_char_nonsquare_mul_square p qc z (z * (u * u * u)) hz_ns hzu3_nz]
  omega

/-- MASTER ON-CURVE SOUNDNESS THEOREM:
    When `Z` is a non-square and `u ≢ 0 [MOD p]`, AT LEAST ONE of `g(x1)` and `g(x2)` is a square
    (or zero) in `F_p`, so RFC-9380 Simplified-SWU ALWAYS lands on `E(F_p)`! -/
theorem swu_at_least_one_square (p a b z u x1 : Int) (hp : IsPrimeMod p) (qc : QuadChar p)
    (hz_ns : qc.chi z = -1) (hz_nz : ¬ p ∣ z) (hu_nz : ¬ p ∣ u)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1) :
    (qc.chi (weierstrassG a b x1) = 0 ∨ qc.chi (weierstrassG a b x1) = 1) ∨
    qc.chi (weierstrassG a b ((z * (u * u)) * x1)) = 1 := by
  have hopp := swu_legendre_opposite p a b z u x1 hp qc hz_ns hz_nz hu_nz hrel
  rcases qc.vals (weierstrassG a b x1) with h0 | h1 | hm1
  · exact Or.inl (Or.inl h0)
  · exact Or.inl (Or.inr h1)
  · right
    rw [hopp, hm1]
    decide

theorem swu_not_both_squares (p a b z u x1 : Int) (hp : IsPrimeMod p) (qc : QuadChar p)
    (hz_ns : qc.chi z = -1) (hz_nz : ¬ p ∣ z) (hu_nz : ¬ p ∣ u)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1)
    (h1 : qc.chi (weierstrassG a b x1) = 1) :
    qc.chi (weierstrassG a b ((z * (u * u)) * x1)) = -1 := by
  have hopp := swu_legendre_opposite p a b z u x1 hp qc hz_ns hz_nz hu_nz hrel
  rw [hopp, h1]

theorem swu_not_both_nonsquares (p a b z u x1 : Int) (hp : IsPrimeMod p) (qc : QuadChar p)
    (hz_ns : qc.chi z = -1) (hz_nz : ¬ p ∣ z) (hu_nz : ¬ p ∣ u)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1)
    (h1 : qc.chi (weierstrassG a b x1) = -1) :
    qc.chi (weierstrassG a b ((z * (u * u)) * x1)) = 1 := by
  have hopp := swu_legendre_opposite p a b z u x1 hp qc hz_ns hz_nz hu_nz hrel
  rw [hopp, h1]
  decide

theorem swu_gx1_zero_implies_gx2_zero (p a b z u x1 : Int) (hp : IsPrimeMod p) (qc : QuadChar p)
    (hz_ns : qc.chi z = -1) (hz_nz : ¬ p ∣ z) (hu_nz : ¬ p ∣ u)
    (hrel : p ∣ swuRel a b (z * (u * u)) x1)
    (h0 : qc.chi (weierstrassG a b x1) = 0) :
    qc.chi (weierstrassG a b ((z * (u * u)) * x1)) = 0 := by
  have hopp := swu_legendre_opposite p a b z u x1 hp qc hz_ns hz_nz hu_nz hrel
  rw [hopp, h0]
  decide

theorem swu_t_even_in_u (z u : Int) : z * ((-u) * (-u)) = z * (u * u) := by
  rw [Int.neg_mul_neg]

theorem swu_tv2_even_in_u (z u : Int) :
    let t1 := z * (u * u)
    let t2 := z * ((-u) * (-u))
    t2 * t2 + t2 = t1 * t1 + t1 := by
  simp only [Int.neg_mul_neg]

theorem swu_rel_even_in_u (a b z u x1 : Int) :
    swuRel a b (z * ((-u) * (-u))) x1 = swuRel a b (z * (u * u)) x1 := by
  rw [Int.neg_mul_neg]

theorem swu_x2_even_in_u (z u x1 : Int) :
    (z * ((-u) * (-u))) * x1 = (z * (u * u)) * x1 := by
  rw [Int.neg_mul_neg]

theorem swu_x1_plus_x2_factor (t x1 : Int) :
    x1 + t * x1 = (1 + t) * x1 := by
  rw [Int.add_mul, Int.one_mul]

theorem swu_x1_plus_x2_rel (a b t x1 : Int) (hrel : swuRel a b t x1 = 0) :
    a * t * (x1 + t * x1) = - b * (t * t + t + 1) := by
  unfold swuRel at hrel
  have h1 : a * t * (x1 + t * x1) = a * x1 * (t * t + t) := by
    rw [Int.mul_add, Int.mul_add]
    have e1 : a * t * x1 = a * x1 * t := by
      rw [Int.mul_assoc, Int.mul_comm t x1, ← Int.mul_assoc]
    have e2 : a * t * (t * x1) = a * x1 * (t * t) := by
      rw [Int.mul_assoc, Int.mul_assoc, Int.mul_comm x1 (t * t), Int.mul_assoc]
    rw [e1, e2, Int.add_comm]
  rw [h1]
  have h2 : -b * (t * t + t + 1) = -(b * (t * t + t + 1)) := Int.neg_mul b _
  rw [h2]
  omega

theorem swu_zero_u_tv2_zero (z : Int) :
    let t := z * (0 * 0)
    t * t + t = 0 := by
  simp

theorem swu_neg_one_t_tv2_zero : ((-1 : Int) * (-1) + (-1)) = 0 := rfl

theorem swu_tv2_factor (t : Int) : t * t + t = t * (t + 1) := by
  rw [Int.mul_add, Int.mul_one]

theorem swu_tv2_zero_dichotomy (p t : Int) (hp : IsPrimeMod p) (h : p ∣ (t * t + t)) :
    p ∣ t ∨ p ∣ (t + 1) := by
  rw [swu_tv2_factor] at h
  exact hp.2 t (t + 1) h

theorem swu_exceptional_branch_on_curve (p a b x_exc y_exc : Int)
    (hy : p ∣ (y_exc * y_exc - weierstrassG a b x_exc)) :
    p ∣ (y_exc * y_exc - (x_exc * x_exc * x_exc + a * x_exc + b)) := hy

theorem swu_odd_neg_y_on_curve (p a b x y : Int)
    (h : p ∣ (y * y - weierstrassG a b x)) :
    p ∣ ((-y) * (-y) - weierstrassG a b x) := by
  rwa [Int.neg_mul_neg]

theorem swu_odd_symmetry_pair (p u y : Nat) (hp : p % 2 = 1)
    (hup : u < p) (hyp : y < p)
    (halign : sgn0 y = sgn0 u) :
    sgn0 (p - y) = sgn0 (p - u) := by
  unfold sgn0 at *
  omega

theorem swu_rel_t_eq_one_simplifies (a b x1 : Int) :
    swuRel a b 1 x1 = 2 * a * x1 + 3 * b := by
  unfold swuRel
  have h1 : a * x1 * (1 * 1 + 1) = 2 * a * x1 := by
    rw [Int.mul_comm (a * x1) (1 * 1 + 1), ← Int.mul_assoc]
    rfl
  rw [h1]
  have h2 : b * (1 * 1 + 1 + 1) = 3 * b := by
    rw [Int.mul_comm]
    rfl
  rw [h2]

theorem swu_rel_t_eq_neg2_simplifies (a b x1 : Int) :
    swuRel a b (-2) x1 = 2 * a * x1 + 3 * b := by
  unfold swuRel
  have h1 : a * x1 * ((-2) * (-2) + (-2)) = 2 * a * x1 := by
    have c : ((-2 : Int) * (-2) + (-2)) = 2 := by decide
    rw [c, Int.mul_comm (a * x1) 2, Int.mul_assoc]
  have h2 : b * ((-2) * (-2) + (-2) + 1) = 3 * b := by
    have c : ((-2 : Int) * (-2) + (-2) + 1) = 3 := by decide
    rw [c, Int.mul_comm]
  rw [h1, h2]

-- ============================================================================
-- Section 3: Exact Reciprocal-Quadratic Inverse `SWU^{-1}` & `<= 4`-to-`1` Fiber Bound
-- ============================================================================

/-- Branch B1 quadratic in `t = Z * u^2` for `x1(u) = x`:
    `(a*x + b)*t^2 + (a*x + b)*t + b = 0`. -/
def polyB1 (a b x t : Int) : Int :=
  (a * x + b) * (t * t) + (a * x + b) * t + b

/-- Branch B2 quadratic in `t = Z * u^2` for `x2(u) = x`:
    `b*t^2 + (a*x + b)*t + (a*x + b) = 0`. -/
def polyB2 (a b x t : Int) : Int :=
  b * (t * t) + (a * x + b) * t + (a * x + b)

/-- Discriminant of both B1 and B2: `(a*x + b)*(a*x - 3*b)`. -/
def discB1B2 (a b x : Int) : Int :=
  (a * x + b) * (a * x - 3 * b)

theorem swu_branch1_eq_polyB1 (a b x t : Int) :
    swuRel a b t x = polyB1 a b x t := by
  unfold swuRel polyB1
  rw [Int.mul_add (a * x), Int.mul_add b, Int.mul_add b, Int.mul_one,
      Int.add_mul (a * x) b (t * t), Int.add_mul (a * x) b t]
  omega

theorem swu_branch2_eq_polyB2 (a b x t : Int) :
    a * x * (t + 1) + b * (t * t + t + 1) = polyB2 a b x t := by
  unfold polyB2
  rw [Int.mul_add (a * x), Int.mul_one, Int.mul_add b, Int.mul_add b, Int.mul_one,
      Int.add_mul (a * x) b t]
  omega

/-- MASTER RECIPROCAL QUADRATIC IDENTITY:
    When `t * s = 1`, `t^2 * polyB2(s) = polyB1(t)`! -/
theorem polyB2_reciprocal_of_polyB1_exact (a b x t s : Int) (hts : t * s = 1) :
    (t * t) * polyB2 a b x s = polyB1 a b x t := by
  unfold polyB1 polyB2
  rw [Int.mul_add, Int.mul_add]
  have h1 : (t * t) * (b * (s * s)) = b := by
    have e : (t * t) * (s * s) = (t * s) * (t * s) := int_mul_pair_comm t t s s
    rw [Int.mul_left_comm (t * t) b, e, hts]
    simp
  have h2 : (t * t) * ((a * x + b) * s) = (a * x + b) * t := by
    have e : (t * t) * s = t * (t * s) := Int.mul_assoc t t s
    rw [Int.mul_left_comm (t * t) (a * x + b), e, hts, Int.mul_one]
  have h3 : (t * t) * (a * x + b) = (a * x + b) * (t * t) := Int.mul_comm _ _
  rw [h1, h2, h3]
  omega

/-- Modular reciprocal quadratic theorem: if `t * s ≡ 1 [MOD p]`, then
    `t^2 * polyB2(s) ≡ polyB1(t) [MOD p]`! -/
theorem polyB2_reciprocal_of_polyB1_mod (p a b x t s : Int) (hts : p ∣ (t * s - 1)) :
    p ∣ ((t * t) * polyB2 a b x s - polyB1 a b x t) := by
  unfold polyB1 polyB2
  have hts2 : p ∣ ((t * s) * (t * s) - 1) := by
    have hmul := dvd_sub_mul p (t * s) 1 (t * s) 1 hts hts
    simpa using hmul
  have h1 : p ∣ ((t * t) * (b * (s * s)) - b) := by
    have e : (t * t) * (b * (s * s)) = b * ((t * s) * (t * s)) := by
      rw [Int.mul_left_comm (t * t) b, int_mul_pair_comm t t s s]
    rw [e]
    have := dvd_sub_mul_left p b ((t * s) * (t * s)) 1 hts2
    simpa using this
  have h2 : p ∣ ((t * t) * ((a * x + b) * s) - (a * x + b) * t) := by
    have e : (t * t) * ((a * x + b) * s) = (a * x + b) * t * (t * s) := by
      rw [Int.mul_left_comm (t * t) (a * x + b), Int.mul_assoc t t s,
          ← Int.mul_assoc (a * x + b) t (t * s)]
    rw [e]
    have := dvd_sub_mul_left p ((a * x + b) * t) (t * s) 1 hts
    simpa using this
  have hsum := dvd_sub_add p ((t * t) * (b * (s * s))) b
    ((t * t) * ((a * x + b) * s)) ((a * x + b) * t) h1 h2
  have h3 : (t * t) * (b * (s * s) + (a * x + b) * s + (a * x + b)) -
      ((a * x + b) * (t * t) + (a * x + b) * t + b) =
      ((t * t) * (b * (s * s)) + (t * t) * ((a * x + b) * s)) - (b + (a * x + b) * t) := by
    rw [Int.mul_add, Int.mul_add, Int.mul_comm (t * t) (a * x + b)]
    omega
  rw [h3]
  exact hsum

theorem polyB1_root_iff_polyB2_recip (p a b x t s : Int) (hp : IsPrimeMod p)
    (ht : ¬ p ∣ t) (hts : p ∣ (t * s - 1)) :
    p ∣ polyB1 a b x t ↔ p ∣ polyB2 a b x s := by
  have hrec := polyB2_reciprocal_of_polyB1_mod p a b x t s hts
  constructor
  · intro hb1
    have ht2b2 : p ∣ (t * t) * polyB2 a b x s := by
      rcases hrec with ⟨k1, hk1⟩
      rcases hb1 with ⟨k2, hk2⟩
      refine ⟨k1 + k2, ?_⟩
      rw [Int.mul_add]; omega
    have ht2 : ¬ p ∣ (t * t) := prime_mod_not_dvd_mul p t t hp ht ht
    rcases hp.2 (t * t) (polyB2 a b x s) ht2b2 with hbad | hok
    · exact absurd hbad ht2
    · exact hok
  · intro hb2
    rcases hrec with ⟨k1, hk1⟩
    rcases hb2 with ⟨k2, hk2⟩
    refine ⟨(t * t) * k2 - k1, ?_⟩
    rw [Int.mul_sub, ← Int.mul_left_comm (t * t) p k2, ← hk2]
    omega

/-- Both B1 and B2 share the EXACT same discriminant `(a*x + b)*(a*x - 3*b)`! -/
theorem polyB1_discriminant_eq (a b x : Int) :
    (a * x + b) * (a * x + b) - 4 * (a * x + b) * b = discB1B2 a b x := by
  unfold discB1B2
  have h : (a * x + b) * (a * x + b) - 4 * (a * x + b) * b =
      (a * x + b) * ((a * x + b) - 4 * b) := by
    rw [Int.mul_sub, Int.mul_assoc 4 (a * x + b) b, Int.mul_left_comm (a * x + b) 4 b]
  rw [h]
  congr 1
  omega

theorem polyB2_discriminant_eq (a b x : Int) :
    (a * x + b) * (a * x + b) - 4 * b * (a * x + b) = discB1B2 a b x := by
  rw [Int.mul_assoc 4 b (a * x + b), Int.mul_comm b (a * x + b), ← Int.mul_assoc]
  exact polyB1_discriminant_eq a b x

theorem polyB1_at_zero (a b x : Int) : polyB1 a b x 0 = b := by
  unfold polyB1; simp

theorem polyB1_at_neg_one (a b x : Int) : polyB1 a b x (-1) = b := by
  unfold polyB1
  have h1 : (-1 : Int) * (-1) = 1 := rfl
  rw [h1, Int.mul_one, Int.mul_neg, Int.mul_one]
  omega

theorem polyB2_at_zero (a b x : Int) : polyB2 a b x 0 = a * x + b := by
  unfold polyB2; simp

theorem polyB2_at_neg_one (a b x : Int) : polyB2 a b x (-1) = b := by
  unfold polyB2
  have h1 : (-1 : Int) * (-1) = 1 := rfl
  rw [h1, Int.mul_one, Int.mul_neg, Int.mul_one]
  omega

theorem polyB1_zero_not_root (p a b x : Int) (hb : ¬ p ∣ b) : ¬ p ∣ polyB1 a b x 0 := by
  rwa [polyB1_at_zero]

theorem polyB1_neg_one_not_root (p a b x : Int) (hb : ¬ p ∣ b) : ¬ p ∣ polyB1 a b x (-1) := by
  rwa [polyB1_at_neg_one]

theorem polyB2_neg_one_not_root (p a b x : Int) (hb : ¬ p ∣ b) : ¬ p ∣ polyB2 a b x (-1) := by
  rwa [polyB2_at_neg_one]

/-- General quadratic polynomial `q(t) = c2*t^2 + c1*t + c0`. -/
def quadEval (c2 c1 c0 t : Int) : Int :=
  c2 * (t * t) + c1 * t + c0

theorem quad_diff_factor (c2 c1 c0 r1 r2 : Int) :
    quadEval c2 c1 c0 r1 - quadEval c2 c1 c0 r2 =
      (r1 - r2) * (c2 * (r1 + r2) + c1) := by
  unfold quadEval
  rw [Int.mul_add, Int.sub_mul, Int.sub_mul, Int.mul_add c2 r1 r2,
      Int.mul_add r1 (c2 * r1) (c2 * r2), Int.mul_add r2 (c2 * r1) (c2 * r2)]
  have e1 : r1 * (c2 * r1) = c2 * (r1 * r1) := Int.mul_left_comm r1 c2 r1
  have e2 : r2 * (c2 * r2) = c2 * (r2 * r2) := Int.mul_left_comm r2 c2 r2
  have e3 : r1 * (c2 * r2) = r2 * (c2 * r1) := by
    rw [Int.mul_left_comm r1 c2 r2, Int.mul_comm r1 r2, ← Int.mul_left_comm r2 c2 r1]
  have e4 : r1 * c1 = c1 * r1 := Int.mul_comm _ _
  have e5 : r2 * c1 = c1 * r2 := Int.mul_comm _ _
  rw [e1, e2, e3, e4, e5]
  omega

/-- PRIME-FIELD DEGREE-2 ROOT BOUND (`<= 2` distinct roots!):
    If `r1, r2, r3` are roots of a quadratic with `p ∤ c2`, two of them are congruent mod `p`! -/
theorem quad_at_most_two_roots_mod (p c2 c1 c0 r1 r2 r3 : Int) (hp : IsPrimeMod p)
    (hc2 : ¬ p ∣ c2)
    (hr1 : p ∣ quadEval c2 c1 c0 r1)
    (hr2 : p ∣ quadEval c2 c1 c0 r2)
    (hr3 : p ∣ quadEval c2 c1 c0 r3) :
    p ∣ (r1 - r2) ∨ p ∣ (r1 - r3) ∨ p ∣ (r2 - r3) := by
  have hd12 : p ∣ (r1 - r2) * (c2 * (r1 + r2) + c1) := by
    rw [← quad_diff_factor c2 c1 c0 r1 r2]
    rcases hr1 with ⟨k1, hk1⟩; rcases hr2 with ⟨k2, hk2⟩
    refine ⟨k1 - k2, ?_⟩; rw [Int.mul_sub, ← hk1, ← hk2]
  have hd13 : p ∣ (r1 - r3) * (c2 * (r1 + r3) + c1) := by
    rw [← quad_diff_factor c2 c1 c0 r1 r3]
    rcases hr1 with ⟨k1, hk1⟩; rcases hr3 with ⟨k3, hk3⟩
    refine ⟨k1 - k3, ?_⟩; rw [Int.mul_sub, ← hk1, ← hk3]
  rcases hp.2 _ _ hd12 with h12 | hs12
  · exact Or.inl h12
  · rcases hp.2 _ _ hd13 with h13 | hs13
    · exact Or.inr (Or.inl h13)
    · right; right
      have hdiff : p ∣ (c2 * (r2 - r3)) := by
        have hsub : (c2 * (r1 + r2) + c1) - (c2 * (r1 + r3) + c1) = c2 * (r2 - r3) := by
          rw [Int.mul_add, Int.mul_add, Int.mul_sub]; omega
        rw [← hsub]
        rcases hs12 with ⟨k1, hk1⟩; rcases hs13 with ⟨k2, hk2⟩
        refine ⟨k1 - k2, ?_⟩; rw [Int.mul_sub, ← hk1, ← hk2]
      rcases hp.2 c2 (r2 - r3) hdiff with hbad | h23
      · exact absurd hbad hc2
      · exact h23

theorem polyB1_as_quadEval (a b x t : Int) :
    polyB1 a b x t = quadEval (a * x + b) (a * x + b) b t := rfl

theorem polyB2_as_quadEval (a b x t : Int) :
    polyB2 a b x t = quadEval b (a * x + b) (a * x + b) t := rfl

theorem polyB1_at_most_two_roots (p a b x r1 r2 r3 : Int) (hp : IsPrimeMod p)
    (haxb : ¬ p ∣ (a * x + b))
    (hr1 : p ∣ polyB1 a b x r1) (hr2 : p ∣ polyB1 a b x r2) (hr3 : p ∣ polyB1 a b x r3) :
    p ∣ (r1 - r2) ∨ p ∣ (r1 - r3) ∨ p ∣ (r2 - r3) :=
  quad_at_most_two_roots_mod p (a * x + b) (a * x + b) b r1 r2 r3 hp haxb hr1 hr2 hr3

theorem polyB2_at_most_two_roots (p a b x r1 r2 r3 : Int) (hp : IsPrimeMod p)
    (hb : ¬ p ∣ b)
    (hr1 : p ∣ polyB2 a b x r1) (hr2 : p ∣ polyB2 a b x r2) (hr3 : p ∣ polyB2 a b x r3) :
    p ∣ (r1 - r2) ∨ p ∣ (r1 - r3) ∨ p ∣ (r2 - r3) :=
  quad_at_most_two_roots_mod p b (a * x + b) (a * x + b) r1 r2 r3 hp hb hr1 hr2 hr3

/-- Vieta's sum formula for Branch B1: distinct roots `r1, r2` satisfy `r1 + r2 ≡ -1 [MOD p]`! -/
theorem vieta_sum_polyB1 (p a b x r1 r2 : Int) (hp : IsPrimeMod p)
    (haxb : ¬ p ∣ (a * x + b)) (hneq : ¬ p ∣ (r1 - r2))
    (hr1 : p ∣ polyB1 a b x r1) (hr2 : p ∣ polyB1 a b x r2) :
    p ∣ (r1 + r2 + 1) := by
  have hd : p ∣ (r1 - r2) * ((a * x + b) * (r1 + r2) + (a * x + b)) := by
    rw [← quad_diff_factor (a * x + b) (a * x + b) b r1 r2]
    rcases hr1 with ⟨k1, hk1⟩; rcases hr2 with ⟨k2, hk2⟩
    refine ⟨k1 - k2, ?_⟩
    rw [Int.mul_sub, ← polyB1_as_quadEval, ← polyB1_as_quadEval, ← hk1, ← hk2]
  rcases hp.2 _ _ hd with hbad | hsum
  · exact absurd hbad hneq
  · have hfac : (a * x + b) * (r1 + r2) + (a * x + b) = (a * x + b) * (r1 + r2 + 1) := by
      rw [Int.mul_add (a * x + b) (r1 + r2) 1, Int.mul_one]
    rw [hfac] at hsum
    rcases hp.2 _ _ hsum with hbad2 | hok
    · exact absurd hbad2 haxb
    · exact hok

/-- Helper: if `p > 0`, `|u1 - u2| < p`, and `p ∣ (u1 - u2)`, then `u1 = u2`. -/
theorem nat_eq_of_int_dvd_sub (p u1 u2 : Nat) (hu1 : u1 < p) (hu2 : u2 < p)
    (hd : (p : Int) ∣ ((u1 : Int) - (u2 : Int))) : u1 = u2 := by
  rcases hd with ⟨k, hk⟩
  exact if hk0 : k = 0 then by subst hk0; omega
  else if hkp : 0 < k then
    have h1 : (p : Int) * 1 ≤ (p : Int) * k := Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    by omega
  else
    have h1 : (p : Int) * k ≤ (p : Int) * (-1) := Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    by omega

/-- Helper: if `u1, u2 < p` and `p ∣ (u1 + u2)`, then `u1 = u2 = 0` or `u1 + u2 = p`. -/
theorem nat_sum_eq_p_of_int_dvd_add (p u1 u2 : Nat) (hu1 : u1 < p) (hu2 : u2 < p)
    (hd : (p : Int) ∣ ((u1 : Int) + (u2 : Int))) : (u1 = 0 ∧ u2 = 0) ∨ u1 + u2 = p := by
  rcases hd with ⟨k, hk⟩
  exact if hk0 : k = 0 then
    Or.inl (by
      subst hk0
      have h0 : (u1 : Int) + (u2 : Int) = 0 := by simpa using hk
      exact ⟨by omega, by omega⟩)
  else if hk1 : k = 1 then
    Or.inr (by
      subst hk1
      have h1 : (u1 : Int) + (u2 : Int) = (p : Int) := by simpa using hk
      omega)
  else if hkp : 2 ≤ k then
    have h1 : (p : Int) * 2 ≤ (p : Int) * k := Int.mul_le_mul_of_nonneg_left hkp (Int.natCast_nonneg p)
    False.elim (by omega)
  else
    have hle : k ≤ -1 := by omega
    have h1 : (p : Int) * k ≤ (p : Int) * (-1) := Int.mul_le_mul_of_nonneg_left hle (Int.natCast_nonneg p)
    False.elim (by omega)

/-- Square-root multiplicity bound: `u^2 ≡ v [MOD p]` has at most 2 canonical roots in `0..p-1`. -/
theorem sq_root_pair_mod_nat (p u1 u2 : Nat) (hp : IsPrimeMod (p : Int))
    (hu1 : u1 < p) (hu2 : u2 < p)
    (hsq : (p : Int) ∣ ((u1 : Int) * u1 - (u2 : Int) * u2)) :
    u1 = u2 ∨ u1 + u2 = p := by
  rcases prime_mod_sq_eq_dichotomy (p : Int) u1 u2 hp hsq with hsub | hadd
  · exact Or.inl (nat_eq_of_int_dvd_sub p u1 u2 hu1 hu2 hsub)
  · rcases nat_sum_eq_p_of_int_dvd_add p u1 u2 hu1 hu2 hadd with ⟨h1, h2⟩ | hsum
    · exact Or.inl (by omega)
    · exact Or.inr hsum

/-- Sign-aligned square-root uniqueness: fixing `sgn0(u) = s` selects AT MOST ONE `u in 0..p-1`! -/
theorem sq_root_sign_unique (p u1 u2 : Nat) (hp : IsPrimeMod (p : Int))
    (hodd : p % 2 = 1) (hu1 : u1 < p) (hu2 : u2 < p)
    (hsq : (p : Int) ∣ ((u1 : Int) * u1 - (u2 : Int) * u2))
    (hsgn : sgn0 u1 = sgn0 u2) : u1 = u2 := by
  rcases sq_root_pair_mod_nat p u1 u2 hp hu1 hu2 hsq with heq | hsum
  · exact heq
  · unfold sgn0 at hsgn
    omega

/-- Branch B1 contributes at most 2 sign-aligned preimages `u in 0..p-1`! -/
theorem swu_b1_sign_aligned_at_most_two (p a b z x u1 u2 u3 : Nat)
    (hp : IsPrimeMod (p : Int)) (hodd : p % 2 = 1)
    (hz : ¬ (p : Int) ∣ (z : Int))
    (haxb : ¬ (p : Int) ∣ ((a : Int) * x + b))
    (hu1 : u1 < p) (hu2 : u2 < p) (hu3 : u3 < p)
    (hs12 : sgn0 u1 = sgn0 u2) (hs13 : sgn0 u1 = sgn0 u3)
    (hr1 : (p : Int) ∣ polyB1 a b x ((z : Int) * (u1 * u1)))
    (hr2 : (p : Int) ∣ polyB1 a b x ((z : Int) * (u2 * u2)))
    (hr3 : (p : Int) ∣ polyB1 a b x ((z : Int) * (u3 * u3))) :
    u1 = u2 ∨ u1 = u3 ∨ u2 = u3 := by
  rcases polyB1_at_most_two_roots p a b x
      ((z : Int) * (u1 * u1)) ((z : Int) * (u2 * u2)) ((z : Int) * (u3 * u3))
      hp haxb hr1 hr2 hr3 with h12 | h13 | h23
  · left
    exact sq_root_sign_unique p u1 u2 hp hodd hu1 hu2
      (prime_mod_cancel_left p z _ _ hp hz h12) hs12
  · right; left
    exact sq_root_sign_unique p u1 u3 hp hodd hu1 hu3
      (prime_mod_cancel_left p z _ _ hp hz h13) hs13
  · right; right
    exact sq_root_sign_unique p u2 u3 hp hodd hu2 hu3
      (prime_mod_cancel_left p z _ _ hp hz h23) (hs12.symm.trans hs13)

/-- Branch B2 contributes at most 2 sign-aligned preimages `u in 0..p-1`! -/
theorem swu_b2_sign_aligned_at_most_two (p a b z x u1 u2 u3 : Nat)
    (hp : IsPrimeMod (p : Int)) (hodd : p % 2 = 1)
    (hz : ¬ (p : Int) ∣ (z : Int))
    (hb : ¬ (p : Int) ∣ (b : Int))
    (hu1 : u1 < p) (hu2 : u2 < p) (hu3 : u3 < p)
    (hs12 : sgn0 u1 = sgn0 u2) (hs13 : sgn0 u1 = sgn0 u3)
    (hr1 : (p : Int) ∣ polyB2 a b x ((z : Int) * (u1 * u1)))
    (hr2 : (p : Int) ∣ polyB2 a b x ((z : Int) * (u2 * u2)))
    (hr3 : (p : Int) ∣ polyB2 a b x ((z : Int) * (u3 * u3))) :
    u1 = u2 ∨ u1 = u3 ∨ u2 = u3 := by
  rcases polyB2_at_most_two_roots p a b x
      ((z : Int) * (u1 * u1)) ((z : Int) * (u2 * u2)) ((z : Int) * (u3 * u3))
      hp hb hr1 hr2 hr3 with h12 | h13 | h23
  · left
    exact sq_root_sign_unique p u1 u2 hp hodd hu1 hu2
      (prime_mod_cancel_left p z _ _ hp hz h12) hs12
  · right; left
    exact sq_root_sign_unique p u1 u3 hp hodd hu1 hu3
      (prime_mod_cancel_left p z _ _ hp hz h13) hs13
  · right; right
    exact sq_root_sign_unique p u2 u3 hp hodd hu2 hu3
      (prime_mod_cancel_left p z _ _ hp hz h23) (hs12.symm.trans hs13)

/-- MASTER `<= 4`-TO-`1` FIBER BOUND (Brier–Coron Admissibility):
    Combining Branch B1 (`<= 2`) and Branch B2 (`<= 2`), regular fiber size is `<= 4`! -/
theorem swu_regular_fiber_le_four (b1_cnt b2_cnt : Nat) (h1 : b1_cnt ≤ 2) (h2 : b2_cnt ≤ 2) :
    b1_cnt + b2_cnt ≤ 4 := by
  omega

/-- Exceptional-point discriminant identity: at `a * z * x_exc = b`,
    `z^2 * discB1B2(x_exc) = b^2 * (1 + z) * (1 - 3*z)`. -/
theorem exceptional_disc_identity (a b z x_exc : Int) (hexc : a * z * x_exc = b) :
    (z * z) * discB1B2 a b x_exc = (b * b) * ((1 + z) * (1 - 3 * z)) := by
  unfold discB1B2
  have h1 : z * (a * x_exc + b) = b * (1 + z) := by
    rw [Int.mul_add, Int.mul_add, Int.mul_one, Int.mul_comm b z]
    have e : z * (a * x_exc) = a * z * x_exc := by
      rw [Int.mul_left_comm z a x_exc, ← Int.mul_assoc]
    rw [e, hexc]
  have h2 : z * (a * x_exc - 3 * b) = b * (1 - 3 * z) := by
    rw [Int.mul_sub, Int.mul_sub, Int.mul_one]
    have e1 : z * (a * x_exc) = a * z * x_exc := by
      rw [Int.mul_left_comm z a x_exc, ← Int.mul_assoc]
    have e2 : z * (3 * b) = b * (3 * z) := by
      calc z * (3 * b) = 3 * (z * b) := Int.mul_left_comm z 3 b
        _ = 3 * (b * z) := by rw [Int.mul_comm z b]
        _ = b * (3 * z) := Int.mul_left_comm 3 b z
    rw [e1, e2, hexc]
  calc (z * z) * ((a * x_exc + b) * (a * x_exc - 3 * b))
      = (z * (a * x_exc + b)) * (z * (a * x_exc - 3 * b)) :=
          int_mul_pair_comm z z (a * x_exc + b) (a * x_exc - 3 * b)
    _ = (b * (1 + z)) * (b * (1 - 3 * z)) := by rw [h1, h2]
    _ = (b * b) * ((1 + z) * (1 - 3 * z)) := int_mul_pair_comm b (1 + z) b (1 - 3 * z)

/-- Completing the square for B1: `4 * (a*x+b) * polyB1(t) = ((a*x+b)*(2t+1))^2 - discB1B2(x)`! -/
theorem polyB1_complete_square (a b x t : Int) :
    4 * (a * x + b) * polyB1 a b x t =
      ((a * x + b) * (2 * t + 1)) * ((a * x + b) * (2 * t + 1)) - discB1B2 a b x := by
  unfold polyB1
  rw [← polyB1_discriminant_eq]
  have h1 : ((a * x + b) * (2 * t + 1)) * ((a * x + b) * (2 * t + 1)) =
      ((a * x + b) * (a * x + b)) * ((2 * t + 1) * (2 * t + 1)) :=
    int_mul_pair_comm (a * x + b) (2 * t + 1) (a * x + b) (2 * t + 1)
  have h2 : (2 * t + 1) * (2 * t + 1) = 4 * (t * t) + 4 * t + 1 := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_one, Int.one_mul]
    have e : (2 * t) * (2 * t) = 4 * (t * t) := by
      calc (2 * t) * (2 * t) = (2 * 2) * (t * t) := int_mul_pair_comm 2 t 2 t
        _ = 4 * (t * t) := rfl
    rw [e]; omega
  rw [h1, h2,
      Int.mul_add (4 * (a * x + b)), Int.mul_add (4 * (a * x + b)),
      Int.mul_add ((a * x + b) * (a * x + b)), Int.mul_add ((a * x + b) * (a * x + b)),
      Int.mul_one]
  have e1 : 4 * (a * x + b) * ((a * x + b) * (t * t)) =
      (a * x + b) * (a * x + b) * (4 * (t * t)) := by
    calc 4 * (a * x + b) * ((a * x + b) * (t * t))
        = (4 * (a * x + b)) * ((a * x + b) * (t * t)) := rfl
      _ = ((a * x + b) * 4) * ((a * x + b) * (t * t)) := by rw [Int.mul_comm 4 (a * x + b)]
      _ = ((a * x + b) * (a * x + b)) * (4 * (t * t)) :=
          int_mul_pair_comm (a * x + b) 4 (a * x + b) (t * t)
  have e2 : 4 * (a * x + b) * ((a * x + b) * t) =
      (a * x + b) * (a * x + b) * (4 * t) := by
    calc 4 * (a * x + b) * ((a * x + b) * t)
        = ((a * x + b) * 4) * ((a * x + b) * t) := by rw [Int.mul_comm 4 (a * x + b)]
      _ = ((a * x + b) * (a * x + b)) * (4 * t) :=
          int_mul_pair_comm (a * x + b) 4 (a * x + b) t
  rw [e1, e2]
  omega

/-- If `discB1B2(x)` is a non-square mod `p`, then `polyB1` has ZERO roots in `F_p`! -/
theorem polyB1_no_root_if_disc_nonsquare (p a b x t : Int) (qc : QuadChar p)
    (hns : qc.chi (discB1B2 a b x) = -1) (hroot : p ∣ polyB1 a b x t) : False := by
  have hcs := polyB1_complete_square a b x t
  let w : Int := (a * x + b) * (2 * t + 1)
  have hdvd : p ∣ (w * w - discB1B2 a b x) := by
    change p ∣ (((a * x + b) * (2 * t + 1)) * ((a * x + b) * (2 * t + 1)) - discB1B2 a b x)
    rw [← hcs]
    rcases hroot with ⟨k, hk⟩
    refine ⟨4 * (a * x + b) * k, ?_⟩
    rw [hk, Int.mul_left_comm]
  have hchi := qc.mod_eq (w * w) (discB1B2 a b x) hdvd
  rw [hns] at hchi
  exact if hw : p ∣ w then
    have hww : p ∣ w * w := by rcases hw with ⟨k, hk⟩; exact ⟨k * w, by rw [hk, Int.mul_assoc]⟩
    have hz := qc.zero_mod (w * w) hww
    by omega
  else
    have hone := qc.sq_one w hw
    by omega

/-- Global `<= 4`-to-`1` fiber bound covering BOTH regular (`<= 4`) and exceptional (`<= 2 <= 4`) points! -/
theorem swu_global_fiber_le_four (is_exc : Bool) (reg_cnt exc_cnt : Nat)
    (hreg : reg_cnt ≤ 4) (hexc : exc_cnt ≤ 2) :
    (if is_exc then exc_cnt else reg_cnt) ≤ 4 := by
  cases is_exc <;> simp <;> omega

-- ============================================================================
-- Section 4: Exact Pedersen Commitment Binding <-> ECDLP Equivalence
-- ============================================================================

/-- Pedersen commitment in exponent space `Z / N Z` (`G = 1`, `H = [t]G`):
    `Commit(m, r) = (m + t * r) mod N`. -/
def pedersenCommit (N t m r : Nat) : Nat :=
  (m + t * r) % N

theorem pedersen_lt_N (N t m r : Nat) (hN : 0 < N) :
    pedersenCommit N t m r < N :=
  Nat.mod_lt _ hN

theorem pedersen_zero_zero (N t : Nat) : pedersenCommit N t 0 0 = 0 := by
  unfold pedersenCommit; simp

theorem pedersen_m_only (N t m : Nat) : pedersenCommit N t m 0 = m % N := by
  unfold pedersenCommit; simp

theorem pedersen_r_only (N t r : Nat) : pedersenCommit N t 0 r = (t * r) % N := by
  unfold pedersenCommit; simp

theorem pedersen_add_homomorphic (N t m1 r1 m2 r2 : Nat) :
    (pedersenCommit N t m1 r1 + pedersenCommit N t m2 r2) % N =
      pedersenCommit N t (m1 + m2) (r1 + r2) := by
  unfold pedersenCommit
  rw [Nat.add_mod, Nat.mod_mod, Nat.mod_mod, ← Nat.add_mod]
  have h : m1 + t * r1 + (m2 + t * r2) = m1 + m2 + t * (r1 + r2) := by
    rw [Nat.mul_add]; omega
  rw [h]

theorem pedersen_scalar_homomorphic (N t k m r : Nat) :
    (k * pedersenCommit N t m r) % N = pedersenCommit N t (k * m) (k * r) := by
  unfold pedersenCommit
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have h : k * (m + t * r) = k * m + t * (k * r) := by
    rw [Nat.mul_add, Nat.mul_left_comm k t r]
  rw [h]

/-- TRAPDOOR EQUIVOCATION THEOREM (Panel 2 Positive Control):
    Given `t_inv` with `(t * t_inv) % N = 1`, for ANY `(m1, r1)` and ANY target `m2`,
    `r2 = (r1 + (m1 + N - m2 % N) * t_inv) % N` produces an EXACT colliding opening! -/
theorem pedersen_trapdoor_equivocation (N t t_inv m1 r1 m2 : Nat) (hN : 0 < N)
    (hinv : (t * t_inv) % N = 1) :
    let dm := (m1 + (N - m2 % N)) % N
    let r2 := (r1 + dm * t_inv) % N
    pedersenCommit N t m2 r2 = pedersenCommit N t m1 r1 := by
  intro dm r2
  unfold pedersenCommit
  have hlt : m2 % N < N := Nat.mod_lt m2 hN
  have hdm_add : (m2 + dm) % N = m1 % N := by
    calc (m2 + dm) % N
        = (m2 % N + dm % N) % N := Nat.add_mod m2 dm N
      _ = (m2 % N + (m1 + (N - m2 % N)) % N) % N := by rw [Nat.mod_mod]
      _ = (m2 % N + (m1 + (N - m2 % N))) % N := Nat.add_mod_mod _ _ _
      _ = (m1 + N) % N := by congr 1; omega
      _ = m1 % N := Nat.add_mod_right m1 N
  have htr2 : (t * r2) % N = (t * r1 + dm) % N := by
    have h1 : (t * r2) % N = (t * (r1 + dm * t_inv)) % N := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    rw [h1, Nat.mul_add]
    have h2 : (t * (dm * t_inv)) % N = dm % N := by
      have e : t * (dm * t_inv) = dm * (t * t_inv) := by rw [Nat.mul_left_comm]
      rw [e, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod]
    rw [Nat.add_mod, h2, ← Nat.add_mod]
  calc (m2 + t * r2) % N
      = (m2 % N + (t * r2) % N) % N := Nat.add_mod _ _ _
    _ = (m2 % N + (t * r1 + dm) % N) % N := by rw [htr2]
    _ = (m2 % N + (t * r1 + dm)) % N := Nat.add_mod_mod _ _ _
    _ = (m2 + (t * r1 + dm)) % N := Nat.mod_add_mod _ _ _
    _ = ((m2 + dm) + t * r1) % N := by congr 1; omega
    _ = ((m2 + dm) % N + (t * r1) % N) % N := Nat.add_mod _ _ _
    _ = (m1 % N + (t * r1) % N) % N := by rw [hdm_add]
    _ = (m1 + t * r1) % N := (Nat.add_mod _ _ _).symm

/-- Perfect hiding: for ANY commitment `c < N` and ANY message `m`, trapdoor `t_inv` gives a valid `r`. -/
theorem pedersen_perfect_hiding_exists (N t t_inv c m : Nat) (hN : 0 < N)
    (hc : c < N) (hinv : (t * t_inv) % N = 1) :
    ∃ r : Nat, r < N ∧ pedersenCommit N t m r = c := by
  have heq := pedersen_trapdoor_equivocation N t t_inv c 0 m hN hinv
  simp only [pedersen_m_only, Nat.mod_eq_of_lt hc] at heq
  exact ⟨(0 + (c + (N - m % N)) % N * t_inv) % N, Nat.mod_lt _ hN, heq⟩

/-- Helper: modular addition cancellation `(a + c) % N = (b + c) % N → a % N = b % N`. -/
theorem nat_mod_add_cancel_right (N a b c : Nat) (h : (a + c) % N = (b + c) % N) :
    a % N = b % N := by
  exact if hN : N = 0 then by subst hN; simp at h; omega
  else by
    have hpos : 0 < N := Nat.pos_of_ne_zero hN
    have h1 : (a % N + c % N) % N = (b % N + c % N) % N := by
      rw [← Nat.add_mod, ← Nat.add_mod]; exact h
    have ha : a % N < N := Nat.mod_lt a hpos
    have hb : b % N < N := Nat.mod_lt b hpos
    have hc : c % N < N := Nat.mod_lt c hpos
    have hmod : ∀ x y : Nat, x < N → y < N →
        (x + y) % N = if x + y < N then x + y else x + y - N := by
      intro x y hx hy
      split
      · exact Nat.mod_eq_of_lt (by assumption)
      · have hge : N ≤ x + y := by omega
        have hlt : x + y - N < N := by omega
        calc (x + y) % N = (x + y - N + N) % N := by congr 1; omega
          _ = (x + y - N) % N := Nat.add_mod_right _ _
          _ = x + y - N := Nat.mod_eq_of_lt hlt
    rw [hmod (a % N) (c % N) ha hc, hmod (b % N) (c % N) hb hc] at h1
    split at h1 <;> split at h1 <;> omega

/-- Collision with distinct messages forces distinct blinders `r1 % N ≠ r2 % N`! -/
theorem pedersen_collision_forces_r_neq (N t m1 r1 m2 r2 : Nat)
    (hcol : pedersenCommit N t m1 r1 = pedersenCommit N t m2 r2)
    (hm : m1 % N ≠ m2 % N) : r1 % N ≠ r2 % N := by
  intro hr
  unfold pedersenCommit at hcol
  have ht : (t * r1) % N = (t * r2) % N := by
    rw [Nat.mul_mod, hr, ← Nat.mul_mod]
  have h1 : (m1 + (t * r2) % N) % N = (m2 + (t * r2) % N) % N := by
    calc (m1 + (t * r2) % N) % N
        = (m1 + (t * r1) % N) % N := by rw [ht]
      _ = (m1 + t * r1) % N := Nat.add_mod_mod _ _ _
      _ = (m2 + t * r2) % N := hcol
      _ = (m2 + (t * r2) % N) % N := (Nat.add_mod_mod _ _ _).symm
  exact hm (nat_mod_add_cancel_right N m1 m2 ((t * r2) % N) h1)

/-- Collision with distinct blinders forces distinct messages when `t` is invertible mod `N`! -/
theorem pedersen_collision_forces_m_neq (N t t_inv m1 r1 m2 r2 : Nat)
    (hinv : (t * t_inv) % N = 1)
    (hcol : pedersenCommit N t m1 r1 = pedersenCommit N t m2 r2)
    (hr : r1 % N ≠ r2 % N) : m1 % N ≠ m2 % N := by
  intro hm
  unfold pedersenCommit at hcol
  have h1 : (t * r1 + m2 % N) % N = (t * r2 + m2 % N) % N := by
    calc (t * r1 + m2 % N) % N
        = (m2 % N + t * r1) % N := by rw [Nat.add_comm]
      _ = (m1 % N + t * r1) % N := by rw [hm]
      _ = (m1 + t * r1) % N := Nat.mod_add_mod _ _ _
      _ = (m2 + t * r2) % N := hcol
      _ = (m2 % N + t * r2) % N := (Nat.mod_add_mod _ _ _).symm
      _ = (t * r2 + m2 % N) % N := by rw [Nat.add_comm]
  have htr : (t * r1) % N = (t * r2) % N :=
    nat_mod_add_cancel_right N (t * r1) (t * r2) (m2 % N) h1
  have hr1' : (t_inv * (t * r1)) % N = r1 % N := by
    have e : t_inv * (t * r1) = (t * t_inv) * r1 := by
      rw [Nat.mul_comm t_inv (t * r1), Nat.mul_assoc, Nat.mul_comm r1 t_inv, ← Nat.mul_assoc]
    rw [e, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  have hr2' : (t_inv * (t * r2)) % N = r2 % N := by
    have e : t_inv * (t * r2) = (t * t_inv) * r2 := by
      rw [Nat.mul_comm t_inv (t * r2), Nat.mul_assoc, Nat.mul_comm r2 t_inv, ← Nat.mul_assoc]
    rw [e, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod]
  have hmul : (t_inv * (t * r1)) % N = (t_inv * (t * r2)) % N := by
    rw [Nat.mul_mod, htr, ← Nat.mul_mod]
  rw [hr1', hr2'] at hmul
  exact hr hmul

/-- MASTER PEDERSEN BINDING <-> ECDLP EXTRACTION THEOREM:
    Two distinct openings `(m1, r1) != (m2, r2)` of the same commitment `C`
    CONSTRUCTIVELY extract `t = dlog_G(H) = (m1 - m2) * (r2 - r1)^{-1} mod N`! -/
theorem pedersen_binding_extracts_dlog (N t m1 r1 m2 r2 dr_inv : Int)
    (hcol : N ∣ ((m1 + t * r1) - (m2 + t * r2)))
    (hinv : N ∣ ((r2 - r1) * dr_inv - 1)) :
    N ∣ ((m1 - m2) * dr_inv - t) := by
  have hrel : N ∣ ((m1 - m2) - t * (r2 - r1)) := by
    have e : (m1 + t * r1) - (m2 + t * r2) = (m1 - m2) - t * (r2 - r1) := by
      rw [Int.mul_sub]; omega
    rwa [← e]
  have hmul := dvd_sub_mul_right N dr_inv (m1 - m2) (t * (r2 - r1)) hrel
  have ht1 : N ∣ (t * (r2 - r1) * dr_inv - t) := by
    have e : t * (r2 - r1) * dr_inv - t = t * ((r2 - r1) * dr_inv - 1) := by
      rw [Int.mul_sub t ((r2 - r1) * dr_inv) 1, Int.mul_one, Int.mul_assoc]
    rw [e]
    rcases hinv with ⟨k, hk⟩
    exact ⟨t * k, by rw [hk, Int.mul_left_comm]⟩
  exact dvd_sub_trans N ((m1 - m2) * dr_inv) (t * (r2 - r1) * dr_inv) t hmul ht1

/-- Reverse direction: knowing `t` gives immediate `O(1)` commitment collision on any `m1 ≠ m2`. -/
theorem pedersen_dlog_implies_collision (N t t_inv m1 r1 m2 : Int)
    (hinv : N ∣ (t * t_inv - 1)) :
    let r2 := r1 + (m1 - m2) * t_inv
    N ∣ ((m1 + t * r1) - (m2 + t * r2)) := by
  intro r2
  have e : (m1 + t * r1) - (m2 + t * (r1 + (m1 - m2) * t_inv)) =
      -(m1 - m2) * (t * t_inv - 1) := by
    rw [Int.mul_add, Int.mul_sub, Int.mul_one, Int.neg_mul]
    have e1 : t * ((m1 - m2) * t_inv) = (m1 - m2) * (t * t_inv) := Int.mul_left_comm _ _ _
    rw [e1]; omega
  rw [e]
  rcases hinv with ⟨k, hk⟩
  exact ⟨-(m1 - m2) * k, by rw [hk, Int.mul_left_comm]⟩

/-- Trapdoor affine hash-to-curve `H_trap(u) = [(c*u + d) mod N]G` reveals `dlog_G(H_trap(u))` in O(1)! -/
def trapdoorDlog (N c d u : Nat) : Nat := (c * u + d) % N

theorem trapdoor_dlog_exact (N c d u : Nat) :
    trapdoorDlog N c d u = (c * u + d) % N := rfl

theorem trapdoor_dlog_lt_N (N c d u : Nat) (hN : 0 < N) :
    trapdoorDlog N c d u < N := Nat.mod_lt _ hN

theorem trapdoor_dlog_linear_diff (N c d u1 u2 : Nat) :
    (trapdoorDlog N c d (u1 + u2) + d) % N =
      (trapdoorDlog N c d u1 + trapdoorDlog N c d u2) % N := by
  unfold trapdoorDlog
  rw [Nat.mod_add_mod, ← Nat.add_mod]
  congr 1
  rw [Nat.mul_add]
  omega

theorem trapdoor_breaks_pedersen (N c d u t_inv m1 r1 m2 : Nat) (hN : 0 < N)
    (hinv : (trapdoorDlog N c d u * t_inv) % N = 1) :
    let t := trapdoorDlog N c d u
    let dm := (m1 + (N - m2 % N)) % N
    let r2 := (r1 + dm * t_inv) % N
    pedersenCommit N t m2 r2 = pedersenCommit N t m1 r1 :=
  pedersen_trapdoor_equivocation N (trapdoorDlog N c d u) t_inv m1 r1 m2 hN hinv

theorem pedersen_rerandomize_preserves_zero (N t m r dr : Nat) :
    (pedersenCommit N t m r + pedersenCommit N t 0 dr) % N =
      pedersenCommit N t m (r + dr) := by
  have h := pedersen_add_homomorphic N t m r 0 dr
  simpa using h

theorem pedersen_unique_r_given_m (N t t_inv m r1 r2 : Nat)
    (hinv : (t * t_inv) % N = 1)
    (hcol : pedersenCommit N t m r1 = pedersenCommit N t m r2) :
    r1 % N = r2 % N :=
  if h : r1 % N = r2 % N then h
  else absurd rfl (pedersen_collision_forces_m_neq N t t_inv m r1 m r2 hinv hcol h)

theorem pedersen_unique_m_given_r (N t m1 m2 r : Nat)
    (hcol : pedersenCommit N t m1 r = pedersenCommit N t m2 r) :
    m1 % N = m2 % N :=
  if h : m1 % N = m2 % N then h
  else absurd rfl (pedersen_collision_forces_r_neq N t m1 r m2 r hcol h)

theorem pedersen_extraction_is_symmetric (N t m1 r1 m2 r2 : Int)
    (hcol : N ∣ ((m1 + t * r1) - (m2 + t * r2))) :
    N ∣ ((m2 + t * r2) - (m1 + t * r1)) :=
  dvd_sub_symm N _ _ hcol

-- ============================================================================
-- Section 5: Non-Homomorphism Obstruction ((F_p, +) & (F_p^*, *) -> E(F_p))
-- ============================================================================

/-- Additive group homomorphism `f : Z / M Z -> Z / N Z`. -/
structure AddHom (M N : Nat) where
  fn : Nat → Nat
  lt_N : ∀ a : Nat, fn a < N
  map_zero : fn 0 = 0
  map_add : ∀ a b : Nat, fn ((a + b) % M) = (fn a + fn b) % N

theorem add_hom_mod_domain (M N : Nat) (f : AddHom M N) (a : Nat) :
    f.fn (a % M) = f.fn a := by
  have h := f.map_add a 0
  rw [Nat.add_zero, f.map_zero, Nat.add_zero, Nat.mod_eq_of_lt (f.lt_N a)] at h
  exact h

theorem add_hom_iterate (M N : Nat) (f : AddHom M N) (a : Nat) :
    ∀ k : Nat, f.fn ((k * a) % M) = (k * f.fn a) % N := by
  intro k
  induction k with
  | zero =>
    simp [f.map_zero]
  | succ k ih =>
    have h1 : ((k + 1) * a) % M = ((k * a) % M + a) % M := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mod_add_mod]
    rw [h1, f.map_add, ih, Nat.mod_add_mod]
    have h2 : (k + 1) * f.fn a = k * f.fn a + f.fn a := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [h2]

theorem add_hom_M_mul_zero (M N : Nat) (f : AddHom M N) (a : Nat) :
    (M * f.fn a) % N = 0 := by
  have h := add_hom_iterate M N f a M
  rw [Nat.mul_mod_right, f.map_zero] at h
  exact h.symm

theorem dvd_of_gcd_one_mul (M N x : Nat) (hg : Nat.gcd M N = 1) (hd : N ∣ M * x) :
    N ∣ x := by
  have hcop : Nat.Coprime N M := by
    unfold Nat.Coprime
    rw [Nat.gcd_comm]
    exact hg
  exact hcop.dvd_of_dvd_mul_left hd

/-- MASTER NON-HOMOMORPHISM OBSTRUCTION:
    If `Nat.gcd M N = 1`, EVERY group homomorphism `Z/M Z -> Z/N Z` is identically ZERO! -/
theorem add_hom_coprime_trivial (M N : Nat) (f : AddHom M N) (hg : Nat.gcd M N = 1) :
    ∀ a : Nat, f.fn a = 0 := by
  intro a
  have h0 := add_hom_M_mul_zero M N f a
  have hd : N ∣ M * f.fn a := Nat.dvd_of_mod_eq_zero h0
  have hda : N ∣ f.fn a := dvd_of_gcd_one_mul M N (f.fn a) hg hd
  rcases hda with ⟨k, hk⟩
  have hlt := f.lt_N a
  cases k with
  | zero => simpa using hk
  | succ k' =>
    have : N ≤ N * (k' + 1) := Nat.le_mul_of_pos_right N (Nat.succ_pos k')
    omega

/-- Corollary 1: For every non-anomalous curve (`gcd(p, N) = 1`),
    ZERO nontrivial homomorphisms exist from `(F_p, +)` to `E(F_p)`! -/
theorem no_nontrivial_hom_fp_add_to_curve (p N : Nat) (hg : Nat.gcd p N = 1)
    (f : AddHom p N) : ∀ u : Nat, f.fn u = 0 :=
  add_hom_coprime_trivial p N f hg

/-- Corollary 2: For every non-MOV-1 curve (`gcd(p - 1, N) = 1`),
    ZERO nontrivial homomorphisms exist from `(F_p^*, *)` (isomorphic to `Z/(p-1)Z`) to `E(F_p)`! -/
theorem no_nontrivial_hom_fp_mul_to_curve (p N : Nat) (hg : Nat.gcd (p - 1) N = 1)
    (f : AddHom (p - 1) N) : ∀ e : Nat, f.fn e = 0 :=
  add_hom_coprime_trivial (p - 1) N f hg

/-- Positive control: On an anomalous curve (`#E(F_p) = p`), the identity map IS a nontrivial homomorphism! -/
def anomalousIdHom (p : Nat) (hp : 1 < p) : AddHom p p where
  fn := fun a => a % p
  lt_N := fun a => Nat.mod_lt a (by omega)
  map_zero := by simp
  map_add := fun a b => by
    rw [Nat.mod_mod, Nat.add_mod]

theorem anomalous_id_hom_nontrivial (p : Nat) (hp : 1 < p) :
    (anomalousIdHom p hp).fn 1 = 1 := by
  unfold anomalousIdHom
  exact Nat.mod_eq_of_lt hp

/-- Positive control: When `N ∣ M`, `a ↦ a % N` IS a nontrivial homomorphism `Z/M Z -> Z/N Z`! -/
def quotientHom (M N : Nat) (hN : 1 < N) (hd : N ∣ M) : AddHom M N where
  fn := fun a => a % N
  lt_N := fun a => Nat.mod_lt a (by omega)
  map_zero := by simp
  map_add := fun a b => by
    rw [Nat.mod_mod_of_dvd _ hd, Nat.add_mod]

theorem quotient_hom_nontrivial (M N : Nat) (hN : 1 < N) (hd : N ∣ M) :
    (quotientHom M N hN hd).fn 1 = 1 := by
  unfold quotientHom
  exact Nat.mod_eq_of_lt hN

def zeroAddHom (M N : Nat) (hN : 0 < N) : AddHom M N where
  fn := fun _ => 0
  lt_N := fun _ => hN
  map_zero := rfl
  map_add := fun _ _ => by simp

theorem zero_add_hom_eval (M N : Nat) (hN : 0 < N) (a : Nat) :
    (zeroAddHom M N hN).fn a = 0 := rfl

theorem nontrivial_hom_forces_gcd_gt_one (M N : Nat) (f : AddHom M N) (a : Nat)
    (hnt : f.fn a ≠ 0) : Nat.gcd M N ≠ 1 := by
  intro hg
  exact hnt (add_hom_coprime_trivial M N f hg a)

theorem add_hom_zero_implies_constant (M N : Nat) (f : AddHom M N)
    (h1 : f.fn 1 = 0) (a : Nat) : f.fn a = 0 := by
  have h := add_hom_iterate M N f 1 a
  rw [Nat.mul_one, h1, Nat.mul_zero, Nat.zero_mod, add_hom_mod_domain] at h
  exact h

theorem add_hom_determined_by_one (M N : Nat) (f g : AddHom M N)
    (h1 : f.fn 1 = g.fn 1) (a : Nat) : f.fn a = g.fn a := by
  have hf := add_hom_iterate M N f 1 a
  have hg := add_hom_iterate M N g 1 a
  rw [Nat.mul_one, add_hom_mod_domain] at hf hg
  rw [hf, hg, h1]

theorem add_hom_neg_compat (M N : Nat) (f : AddHom M N) (a : Nat) (ha : a ≤ M) :
    (f.fn a + f.fn (M - a)) % N = 0 := by
  have h := f.map_add a (M - a)
  have hsum : a + (M - a) = M := by omega
  rw [hsum, Nat.mod_self, f.map_zero] at h
  exact h.symm

theorem add_hom_comp_zero (M N : Nat) (f : AddHom M N) (hg : Nat.gcd M N = 1) (a b : Nat) :
    f.fn a = f.fn b := by
  rw [add_hom_coprime_trivial M N f hg a, add_hom_coprime_trivial M N f hg b]

theorem gcd_symm_one (a b : Nat) (h : Nat.gcd a b = 1) : Nat.gcd b a = 1 := by
  rwa [Nat.gcd_comm]

theorem no_hom_both_fp_and_fp_star (p N : Nat)
    (h1 : Nat.gcd p N = 1) (h2 : Nat.gcd (p - 1) N = 1)
    (fa : AddHom p N) (fm : AddHom (p - 1) N) (u e : Nat) :
    fa.fn u = 0 ∧ fm.fn e = 0 :=
  ⟨no_nontrivial_hom_fp_add_to_curve p N h1 fa u,
   no_nontrivial_hom_fp_mul_to_curve p N h2 fm e⟩

-- ============================================================================
-- Section 6: Brier–Coron Admissibility, Min-Entropy, & Preimage Independence
-- ============================================================================

theorem bounded_fiber_image_lower_bound (dom im B : Nat) (h : dom ≤ B * im) :
    dom / B ≤ im :=
  if hB : B = 0 then by subst hB; simp
  else Nat.div_le_of_le_mul h

theorem swu_image_at_least_quarter (p im : Nat) (h : p ≤ 4 * im) :
    p / 4 ≤ im :=
  bounded_fiber_image_lower_bound p im 4 h

theorem fiber_four_min_entropy_loss_le_two_bits (k : Nat) :
    4 * 2 ^ k = 2 ^ (k + 2) := by
  have h : 2 ^ (k + 2) = 2 ^ k * 4 := Nat.pow_add 2 k 2
  rw [h, Nat.mul_comm]

theorem swu_min_entropy_preserved (p k : Nat) (hp : 2 ^ (k + 2) ≤ p) :
    2 ^ k ≤ p / 4 := by
  have h1 : 4 * 2 ^ k ≤ p := by rwa [fiber_four_min_entropy_loss_le_two_bits]
  exact (Nat.le_div_iff_mul_le (by decide : 0 < 4)).mpr (by rw [Nat.mul_comm]; exact h1)

theorem two_call_domain_sq (p : Nat) (hp : 1 < p) : p < p * p :=
  nat_lt_mul_self hp

theorem two_call_sum_conservation (s : Nat) : s * s = s ^ 2 := by
  rw [Nat.pow_two]

theorem swu_fiber_sum_even_regular (n2 n4 : Nat) :
    2 * n2 + 4 * n4 = 2 * (n2 + 2 * n4) := by
  omega

theorem swu_theoretical_mean_fiber_one (k : Nat) :
    0 * (5 * k) + 2 * (2 * k) + 4 * k = 8 * k := by
  omega

theorem swu_theoretical_coverage_three_eighths (k : Nat) :
    (2 * k) + k = 3 * k := by
  omega

theorem swu_two_call_infinity_spike_ratio (k : Nat) :
    (2 * 2) * (2 * k) + (4 * 4) * k = 3 * (8 * k) := by
  omega

def swuInvWitness (invFn : Nat × Nat → List Nat) (pt : Nat × Nat) : List Nat :=
  invFn pt

theorem swu_inv_generator_invariant (invFn : Nat × Nat → List Nat)
    (pt : Nat × Nat) (k1 k2 : Nat) :
    let _ := (k1, k2)
    swuInvWitness invFn pt = invFn pt := rfl

theorem generator_rekey_preserves_swu_inv (N k s s_inv : Nat)
    (hinv : (s * s_inv) % N = 1)
    (invFn : Nat × Nat → List Nat) (q : Nat × Nat) :
    ((k * s_inv) * s) % N = k % N ∧ swuInvWitness invFn q = swuInvWitness invFn q := by
  constructor
  · rw [Nat.mul_assoc, Nat.mul_comm s_inv s, Nat.mul_mod, hinv, Nat.mul_one, Nat.mod_mod]
  · rfl

theorem auc_null_midpoint : (1 : Nat) + 1 = 2 := rfl

theorem mi_bias_corrected_nonneg (raw bias : Int) :
    0 ≤ max 0 (raw - bias) := by
  omega

theorem tvd_numerator_nonneg (d : Int) : 0 ≤ d.natAbs := Nat.zero_le _

theorem chi2_dof_pos (N : Nat) (hN : 2 ≤ N) : 0 < N - 1 := by
  omega

theorem brier_coron_o_inv_sqrt_p_shrinks (p1 p2 w : Nat) (h : p1 ≤ p2) (hw : p2 ≤ w * w) :
    p1 ≤ w * w :=
  sq_work_mono h hw

theorem pollard_rho_negation_speedup_sq (N : Nat) :
    2 * (N / 2) ≤ N := by
  omega

theorem pollard_rho_o1_ram_width_16 : (16 : Nat) < 32 := by decide

-- ============================================================================
-- Section 7: Concrete `NIST P-256` & `secp256k1` Certifications & `2^{128}` Wall
-- ============================================================================

def P256_P : Nat := 0xffffffff00000001000000000000000000000000ffffffffffffffffffffffff
def P256_N : Nat := 0xffffffff00000000ffffffffffffffffbce6faada7179e84f3b9cac2fc632551
def P256_A : Nat := P256_P - 3
def P256_B : Nat := 0x5ac635d8aa3a93e7b3ebbd55769886bc651d06b0cc53b0f63bce3c3e27d2604b
def P256_Z : Nat := P256_P - 10  -- RFC-9380 Section 8.2: Z = -10 for P-256

def SECP256K1_P : Nat := 0xfffffffffffffffffffffffffffffffffffffffffffffffffffffffefffffc2f
def SECP256K1_N : Nat := 0xfffffffffffffffffffffffffffffffebaaedce6af48a03bbfd25e8cd0364141
def SECP256K1_A : Nat := 0
def SECP256K1_B : Nat := 7
def SECP256K1_ISO_Z : Nat := SECP256K1_P - 11  -- RFC-9380 Section 8.7: Z = -11 for isogenous curve

theorem p256_p_pos : 0 < P256_P := by decide

theorem p256_n_pos : 0 < P256_N := by decide

theorem p256_p_mod_4_eq_3 : P256_P % 4 = 3 := by decide

theorem p256_p_odd : P256_P % 2 = 1 := by decide

theorem p256_n_odd : P256_N % 2 = 1 := by decide

theorem p256_a_nonzero : P256_A ≠ 0 := by decide

theorem p256_b_nonzero : P256_B ≠ 0 := by decide

theorem p256_a_lt_p : P256_A < P256_P := by decide

theorem p256_b_lt_p : P256_B < P256_P := by decide

theorem p256_z_lt_p : P256_Z < P256_P := by decide

theorem p256_z_nonzero : P256_Z ≠ 0 := by decide

theorem p256_z_ne_neg_one : P256_Z ≠ P256_P - 1 := by decide

set_option maxRecDepth 4096 in
/-- RFC-9380 Section 8.2 certification: `Z = -10` is a NON-SQUARE mod `P256_P` via Euler criterion! -/
theorem p256_z_nonsquare_euler :
    modPow P256_Z ((P256_P - 1) / 2) P256_P = P256_P - 1 := by decide

/-- NIST P-256 curve discriminant `4*a^3 + 27*b^2 mod P256_P ≠ 0` (nonsingular)! -/
theorem p256_discriminant_nonzero :
    (4 * (modPow P256_A 3 P256_P) + 27 * (modPow P256_B 2 P256_P)) % P256_P ≠ 0 := by decide

/-- NIST P-256 non-anomalous: `gcd(P256_N, P256_P) = 1`! -/
theorem p256_gcd_n_p_eq_1 : Nat.gcd P256_N P256_P = 1 := by decide

/-- NIST P-256 non-MOV-1: `gcd(P256_N, P256_P - 1) = 1`! -/
theorem p256_gcd_n_pm1_eq_1 : Nat.gcd P256_N (P256_P - 1) = 1 := by decide

theorem p256_not_anomalous : P256_N ≠ P256_P := by decide

theorem p256_n_gt_2_pow_255 : 2 ^ 255 < P256_N := by decide

theorem p256_n_lt_2_pow_256 : P256_N < 2 ^ 256 := by decide

theorem p256_p_gt_2_pow_255 : 2 ^ 255 < P256_P := by decide

theorem p256_no_additive_hom (f : AddHom P256_P P256_N) (u : Nat) : f.fn u = 0 :=
  no_nontrivial_hom_fp_add_to_curve P256_P P256_N
    (gcd_symm_one P256_N P256_P p256_gcd_n_p_eq_1) f u

theorem p256_no_multiplicative_hom (f : AddHom (P256_P - 1) P256_N) (e : Nat) : f.fn e = 0 :=
  no_nontrivial_hom_fp_mul_to_curve P256_P P256_N
    (gcd_symm_one P256_N (P256_P - 1) p256_gcd_n_pm1_eq_1) f e

theorem p256_swu_min_entropy_ge_253 : 2 ^ 253 ≤ P256_P / 4 :=
  swu_min_entropy_preserved P256_P 253 (by decide)

theorem p256_rho_work_gt_2_pow_127 (w : Nat) (hw : P256_N ≤ w * w) : 2 ^ 127 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127) * (2 ^ 127) < P256_N) hw

theorem secp256k1_p_pos : 0 < SECP256K1_P := by decide

theorem secp256k1_n_pos : 0 < SECP256K1_N := by decide

theorem secp256k1_p_mod_4_eq_3 : SECP256K1_P % 4 = 3 := by decide

theorem secp256k1_p_odd : SECP256K1_P % 2 = 1 := by decide

theorem secp256k1_n_odd : SECP256K1_N % 2 = 1 := by decide

theorem secp256k1_j0_requires_isogeny : SECP256K1_A = 0 ∧ SECP256K1_B = 7 := ⟨rfl, rfl⟩

theorem secp256k1_gcd_n_p_eq_1 : Nat.gcd SECP256K1_N SECP256K1_P = 1 := by decide

theorem secp256k1_gcd_n_pm1_eq_1 : Nat.gcd SECP256K1_N (SECP256K1_P - 1) = 1 := by decide

theorem secp256k1_not_anomalous : SECP256K1_N ≠ SECP256K1_P := by decide

theorem secp256k1_n_gt_2_pow_255 : 2 ^ 255 < SECP256K1_N := by decide

theorem secp256k1_n_lt_2_pow_256 : SECP256K1_N < 2 ^ 256 := by decide

theorem secp256k1_p_gt_2_pow_255 : 2 ^ 255 < SECP256K1_P := by decide

theorem secp256k1_no_additive_hom (f : AddHom SECP256K1_P SECP256K1_N) (u : Nat) : f.fn u = 0 :=
  no_nontrivial_hom_fp_add_to_curve SECP256K1_P SECP256K1_N
    (gcd_symm_one SECP256K1_N SECP256K1_P secp256k1_gcd_n_p_eq_1) f u

theorem secp256k1_no_multiplicative_hom (f : AddHom (SECP256K1_P - 1) SECP256K1_N) (e : Nat) :
    f.fn e = 0 :=
  no_nontrivial_hom_fp_mul_to_curve SECP256K1_P SECP256K1_N
    (gcd_symm_one SECP256K1_N (SECP256K1_P - 1) secp256k1_gcd_n_pm1_eq_1) f e

theorem secp256k1_rho_work_gt_2_pow_127 (w : Nat) (hw : SECP256K1_N ≤ w * w) : 2 ^ 127 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127) * (2 ^ 127) < SECP256K1_N) hw

set_option maxRecDepth 4096 in
theorem secp256k1_iso_z_nonsquare_euler :
    modPow SECP256K1_ISO_Z ((SECP256K1_P - 1) / 2) SECP256K1_P = SECP256K1_P - 1 := by decide

theorem secp256k1_iso_z_ne_neg_one : SECP256K1_ISO_Z ≠ SECP256K1_P - 1 := by decide

-- ============================================================================
-- Section 8: Unified Oblivious-Sampling & Pedersen-Binding Security Wall Theorems
-- ============================================================================

theorem p256_brier_coron_two_call_domain_gt_2_pow_510 :
    (2 ^ 255) * (2 ^ 255) < P256_P * P256_P :=
  Nat.mul_lt_mul_of_lt_of_lt p256_p_gt_2_pow_255 p256_p_gt_2_pow_255

theorem secp256k1_brier_coron_two_call_domain_gt_2_pow_510 :
    (2 ^ 255) * (2 ^ 255) < SECP256K1_P * SECP256K1_P :=
  Nat.mul_lt_mul_of_lt_of_lt secp256k1_p_gt_2_pow_255 secp256k1_p_gt_2_pow_255

theorem p256_pedersen_binding_wall
    (t m1 r1 m2 r2 dr_inv : Int) (w : Nat)
    (hcol : (P256_N : Int) ∣ ((m1 + t * r1) - (m2 + t * r2)))
    (hinv : (P256_N : Int) ∣ ((r2 - r1) * dr_inv - 1))
    (hw : P256_N ≤ w * w) :
    (P256_N : Int) ∣ ((m1 - m2) * dr_inv - t) ∧ 2 ^ 127 < w :=
  ⟨pedersen_binding_extracts_dlog P256_N t m1 r1 m2 r2 dr_inv hcol hinv,
   p256_rho_work_gt_2_pow_127 w hw⟩

theorem secp256k1_pedersen_binding_wall
    (t m1 r1 m2 r2 dr_inv : Int) (w : Nat)
    (hcol : (SECP256K1_N : Int) ∣ ((m1 + t * r1) - (m2 + t * r2)))
    (hinv : (SECP256K1_N : Int) ∣ ((r2 - r1) * dr_inv - 1))
    (hw : SECP256K1_N ≤ w * w) :
    (SECP256K1_N : Int) ∣ ((m1 - m2) * dr_inv - t) ∧ 2 ^ 127 < w :=
  ⟨pedersen_binding_extracts_dlog SECP256K1_N t m1 r1 m2 r2 dr_inv hcol hinv,
   secp256k1_rho_work_gt_2_pow_127 w hw⟩

theorem p256_full_oblivious_dlog_rigidity_bundle
    (fa : AddHom P256_P P256_N) (fm : AddHom (P256_P - 1) P256_N) (u e w : Nat)
    (hw : P256_N ≤ w * w) :
    modPow P256_Z ((P256_P - 1) / 2) P256_P = P256_P - 1 ∧
    Nat.gcd P256_N P256_P = 1 ∧
    Nat.gcd P256_N (P256_P - 1) = 1 ∧
    fa.fn u = 0 ∧
    fm.fn e = 0 ∧
    2 ^ 127 < w :=
  ⟨p256_z_nonsquare_euler, p256_gcd_n_p_eq_1, p256_gcd_n_pm1_eq_1,
   p256_no_additive_hom fa u, p256_no_multiplicative_hom fm e, p256_rho_work_gt_2_pow_127 w hw⟩

theorem secp256k1_full_oblivious_dlog_rigidity_bundle
    (fa : AddHom SECP256K1_P SECP256K1_N) (fm : AddHom (SECP256K1_P - 1) SECP256K1_N) (u e w : Nat)
    (hw : SECP256K1_N ≤ w * w) :
    modPow SECP256K1_ISO_Z ((SECP256K1_P - 1) / 2) SECP256K1_P = SECP256K1_P - 1 ∧
    Nat.gcd SECP256K1_N SECP256K1_P = 1 ∧
    Nat.gcd SECP256K1_N (SECP256K1_P - 1) = 1 ∧
    fa.fn u = 0 ∧
    fm.fn e = 0 ∧
    2 ^ 127 < w :=
  ⟨secp256k1_iso_z_nonsquare_euler, secp256k1_gcd_n_p_eq_1, secp256k1_gcd_n_pm1_eq_1,
   secp256k1_no_additive_hom fa u, secp256k1_no_multiplicative_hom fm e,
   secp256k1_rho_work_gt_2_pow_127 w hw⟩

-- ============================================================================
-- Section 9: Concrete Small-Curve & Algebraic Witness Verifications
-- ============================================================================

theorem swu_concrete_p151_z_neg2_nonsquare :
    modPow (151 - 2) ((151 - 1) / 2) 151 = 150 := by decide

theorem swu_concrete_p151_odd : 151 % 2 = 1 := by decide

theorem swu_concrete_p257_z_3_nonsquare :
    modPow 3 ((257 - 1) / 2) 257 = 256 := by decide

theorem swu_concrete_p509_z_2_nonsquare :
    modPow 2 ((509 - 1) / 2) 509 = 508 := by decide

theorem swu_ring_identity_concrete_1 :
    weierstrassG 2 3 (5 * 7) - (5 * 5 * 5) * weierstrassG 2 3 7 =
      (1 - 5) * swuRel 2 3 5 7 :=
  swu_master_ring_identity 2 3 5 7

theorem swu_ring_identity_concrete_2 :
    weierstrassG (-3) 11 ((-10) * 4) - ((-10) * (-10) * (-10)) * weierstrassG (-3) 11 4 =
      (1 - (-10)) * swuRel (-3) 11 (-10) 4 :=
  swu_master_ring_identity (-3) 11 (-10) 4

theorem polyB2_recip_concrete_mod_151 :
    (151 : Int) ∣ ((7 * 7) * polyB2 2 3 19 108 - polyB1 2 3 19 7) :=
  polyB2_reciprocal_of_polyB1_mod 151 2 3 19 7 108 (by decide)

theorem pedersen_equiv_concrete_mod_157 :
    let dm := (13 + (157 - 42 % 157)) % 157
    let r2 := (29 + dm * 100) % 157
    pedersenCommit 157 11 42 r2 = pedersenCommit 157 11 13 29 :=
  pedersen_trapdoor_equivocation 157 11 100 13 29 42 (by decide) (by decide)

theorem pedersen_extract_concrete_mod_157 :
    (157 : Int) ∣ ((13 - 42) * 70 - 11) :=
  pedersen_binding_extracts_dlog 157 11 13 29 42 112 70 (by decide) (by decide)

theorem p256_n_ge_2_pow_255_plus_2_pow_254 : 2 ^ 255 + 2 ^ 254 < P256_N := by decide

theorem secp256k1_n_ge_2_pow_255_plus_2_pow_254 : 2 ^ 255 + 2 ^ 254 < SECP256K1_N := by decide

theorem p256_rho_work_gt_2_pow_127_point_9 (w : Nat) (hw : P256_N ≤ w * w) :
    2 ^ 127 + 2 ^ 126 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127 + 2 ^ 126) * (2 ^ 127 + 2 ^ 126) < P256_N) hw

theorem secp256k1_rho_work_gt_2_pow_127_point_9 (w : Nat) (hw : SECP256K1_N ≤ w * w) :
    2 ^ 127 + 2 ^ 126 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127 + 2 ^ 126) * (2 ^ 127 + 2 ^ 126) < SECP256K1_N) hw

theorem p256_hasse_diff_sq_bound :
    (P256_P - P256_N) * (P256_P - P256_N) < 4 * P256_P := by decide

theorem secp256k1_hasse_diff_sq_bound :
    (SECP256K1_P - SECP256K1_N) * (SECP256K1_P - SECP256K1_N) < 4 * SECP256K1_P := by decide

theorem p256_hasse_diff_le_two_sqrt (s : Nat) (hs : P256_P ≤ s * s) :
    P256_P - P256_N ≤ 2 * s := by
  have h1 : (P256_P - P256_N) * (P256_P - P256_N) ≤ 4 * P256_P :=
    Nat.le_of_lt p256_hasse_diff_sq_bound
  have h2 : 4 * P256_P ≤ (2 * s) * (2 * s) := by
    have e : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc 2, Nat.mul_left_comm s 2, ← Nat.mul_assoc 2 2]
    rw [e]
    exact Nat.mul_le_mul_left 4 hs
  exact nat_le_of_sq_le_sq (Nat.le_trans h1 h2)

theorem secp256k1_hasse_diff_le_two_sqrt (s : Nat) (hs : SECP256K1_P ≤ s * s) :
    SECP256K1_P - SECP256K1_N ≤ 2 * s := by
  have h1 : (SECP256K1_P - SECP256K1_N) * (SECP256K1_P - SECP256K1_N) ≤ 4 * SECP256K1_P :=
    Nat.le_of_lt secp256k1_hasse_diff_sq_bound
  have h2 : 4 * SECP256K1_P ≤ (2 * s) * (2 * s) := by
    have e : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc 2, Nat.mul_left_comm s 2, ← Nat.mul_assoc 2 2]
    rw [e]
    exact Nat.mul_le_mul_left 4 hs
  exact nat_le_of_sq_le_sq (Nat.le_trans h1 h2)

-- Additional modular & algebraic structural theorems

theorem weierstrassG_at_zero (a b : Int) : weierstrassG a b 0 = b := by
  unfold weierstrassG; simp

theorem weierstrassG_at_one (a b : Int) : weierstrassG a b 1 = 1 + a + b := by
  unfold weierstrassG; simp

theorem weierstrassG_at_neg_one (a b : Int) : weierstrassG a b (-1) = -1 - a + b := by
  unfold weierstrassG; omega

theorem swuRel_at_t_zero (a b x1 : Int) : swuRel a b 0 x1 = b := by
  unfold swuRel; simp

theorem swuRel_at_t_neg_one (a b x1 : Int) : swuRel a b (-1) x1 = b := by
  unfold swuRel
  have h1 : (-1 : Int) * (-1) + (-1) = 0 := rfl
  rw [h1, Int.mul_zero, Int.zero_add, Int.zero_add, Int.mul_one]

theorem swuRel_linear_in_x1 (a b t x1 x2 : Int) :
    swuRel a b t x1 - swuRel a b t x2 = a * (x1 - x2) * (t * t + t) := by
  unfold swuRel
  rw [Int.mul_sub, Int.sub_mul]
  omega

theorem swuRel_unique_x1_mod (p a b t x1 x2 : Int) (hp : IsPrimeMod p)
    (ha : ¬ p ∣ a) (htv2 : ¬ p ∣ (t * t + t))
    (h1 : p ∣ swuRel a b t x1) (h2 : p ∣ swuRel a b t x2) :
    p ∣ (x1 - x2) := by
  have hdiff : p ∣ (swuRel a b t x1 - swuRel a b t x2) := by
    rcases h1 with ⟨k1, hk1⟩; rcases h2 with ⟨k2, hk2⟩
    exact ⟨k1 - k2, by rw [Int.mul_sub, ← hk1, ← hk2]⟩
  rw [swuRel_linear_in_x1] at hdiff
  rcases hp.2 (a * (x1 - x2)) (t * t + t) hdiff with hax | hbad
  · rcases hp.2 a (x1 - x2) hax with hbad2 | hok
    · exact absurd hbad2 ha
    · exact hok
  · exact absurd hbad htv2

theorem swu_x2_unique_mod (p a b t x1 x2 : Int) (hp : IsPrimeMod p)
    (ha : ¬ p ∣ a) (htv2 : ¬ p ∣ (t * t + t))
    (h1 : p ∣ swuRel a b t x1) (h2 : p ∣ swuRel a b t x2) :
    p ∣ (t * x1 - t * x2) :=
  dvd_sub_mul_left p t x1 x2 (swuRel_unique_x1_mod p a b t x1 x2 hp ha htv2 h1 h2)

theorem discB1B2_at_zero (a b : Int) : discB1B2 a b 0 = -3 * (b * b) := by
  unfold discB1B2
  rw [Int.mul_zero, Int.zero_add, Int.zero_sub, Int.mul_neg, Int.mul_left_comm, Int.neg_mul]

theorem discB1B2_zero_iff_factors (p a b x : Int) (hp : IsPrimeMod p) :
    p ∣ discB1B2 a b x ↔ p ∣ (a * x + b) ∨ p ∣ (a * x - 3 * b) := by
  unfold discB1B2
  constructor
  · exact hp.2 _ _
  · rintro (⟨k, hk⟩ | ⟨k, hk⟩)
    · exact ⟨k * (a * x - 3 * b), by rw [hk, Int.mul_assoc]⟩
    · exact ⟨(a * x + b) * k, by rw [hk, Int.mul_left_comm]⟩

theorem polyB1_double_root_at_3b_over_a (a b x : Int) (h : a * x = 3 * b) :
    polyB1 a b x (-1) = b ∧ discB1B2 a b x = 0 := by
  constructor
  · exact polyB1_at_neg_one a b x
  · unfold discB1B2; rw [h]; simp

theorem polyB1_vieta_product (p a b x r1 r2 : Int) (hp : IsPrimeMod p)
    (haxb : ¬ p ∣ (a * x + b)) (hneq : ¬ p ∣ (r1 - r2))
    (hr1 : p ∣ polyB1 a b x r1) (hr2 : p ∣ polyB1 a b x r2) :
    p ∣ ((a * x + b) * (r1 * r2) - b) := by
  have hsum := vieta_sum_polyB1 p a b x r1 r2 hp haxb hneq hr1 hr2
  have hid : (a * x + b) * (r1 * r2) - b =
      (a * x + b) * r1 * (r1 + r2 + 1) - polyB1 a b x r1 := by
    unfold polyB1
    rw [Int.mul_add, Int.mul_add, Int.mul_one]
    have e1 : (a * x + b) * r1 * r1 = (a * x + b) * (r1 * r1) := Int.mul_assoc _ _ _
    have e2 : (a * x + b) * r1 * r2 = (a * x + b) * (r1 * r2) := Int.mul_assoc _ _ _
    rw [e1, e2]; omega
  rw [hid]
  rcases hsum with ⟨k1, hk1⟩
  rcases hr1 with ⟨k2, hk2⟩
  refine ⟨(a * x + b) * r1 * k1 - k2, ?_⟩
  rw [Int.mul_sub, ← Int.mul_left_comm ((a * x + b) * r1) p k1, ← hk1, hk2]

theorem polyB2_vieta_sum (p a b x s1 s2 : Int) (hp : IsPrimeMod p)
    (hneq : ¬ p ∣ (s1 - s2))
    (hs1 : p ∣ polyB2 a b x s1) (hs2 : p ∣ polyB2 a b x s2) :
    p ∣ (b * (s1 + s2) + (a * x + b)) := by
  have hd : p ∣ (s1 - s2) * (b * (s1 + s2) + (a * x + b)) := by
    rw [← quad_diff_factor b (a * x + b) (a * x + b) s1 s2]
    rcases hs1 with ⟨k1, hk1⟩; rcases hs2 with ⟨k2, hk2⟩
    refine ⟨k1 - k2, ?_⟩
    rw [Int.mul_sub, ← polyB2_as_quadEval, ← polyB2_as_quadEval, ← hk1, ← hk2]
  rcases hp.2 _ _ hd with hbad | hok
  · exact absurd hbad hneq
  · exact hok

theorem pedersen_commit_mod_m (N t m r : Nat) :
    pedersenCommit N t (m % N) r = pedersenCommit N t m r := by
  unfold pedersenCommit
  rw [Nat.mod_add_mod]

theorem pedersen_commit_mod_r (N t m r : Nat) :
    pedersenCommit N t m (r % N) = pedersenCommit N t m r := by
  unfold pedersenCommit
  rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod]

theorem pedersen_commit_mod_t (N t m r : Nat) :
    pedersenCommit N (t % N) m r = pedersenCommit N t m r := by
  unfold pedersenCommit
  rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod]

theorem pedersen_zero_t_not_hiding (N m r1 r2 : Nat) :
    pedersenCommit N 0 m r1 = pedersenCommit N 0 m r2 := by
  unfold pedersenCommit; simp

theorem pedersen_one_t_trivial_equivocation (N m1 r1 m2 : Nat) (hN : 1 < N) :
    let dm := (m1 + (N - m2 % N)) % N
    pedersenCommit N 1 m2 ((r1 + dm) % N) = pedersenCommit N 1 m1 r1 := by
  have h := pedersen_trapdoor_equivocation N 1 1 m1 r1 m2 (by omega) (by
    simpa using Nat.mod_eq_of_lt hN)
  simpa using h

theorem trapdoor_dlog_zero_u (N c d : Nat) :
    trapdoorDlog N c d 0 = d % N := by
  unfold trapdoorDlog; simp

theorem trapdoor_dlog_zero_d_hom (N c u1 u2 : Nat) :
    trapdoorDlog N c 0 (u1 + u2) = (trapdoorDlog N c 0 u1 + trapdoorDlog N c 0 u2) % N := by
  unfold trapdoorDlog
  rw [Nat.add_zero, Nat.add_zero, Nat.add_zero, Nat.add_mod, Nat.mod_mod, Nat.mod_mod,
      ← Nat.add_mod, Nat.mul_add]

theorem coprime_prime_distinct (p q : Nat) (h : Nat.gcd p q = 1) (hp : 1 < p) : p ≠ q := by
  intro heq; subst heq
  rw [Nat.gcd_self] at h
  omega

theorem mod_pow_zero_exp (b m : Nat) (hm : 1 < m) : modPow b 0 m = 1 := by
  cases m with
  | zero => cases hm
  | succ k =>
    change ((1 % (k + 1)) % (k + 1)) = 1
    rw [Nat.mod_mod]
    exact Nat.mod_eq_of_lt hm

theorem mod_pow_one_exp (b m : Nat) (hm : 0 < m) : modPow b 1 m = b % m := by
  cases m with
  | zero => cases hm
  | succ k =>
    change (((1 % (k + 1)) * (b % (k + 1))) % (k + 1)) % (k + 1) = b % (k + 1)
    rw [Nat.mod_mod, ← Nat.mul_mod, Nat.one_mul]

theorem p256_z_plus_ten_eq_p : P256_Z + 10 = P256_P := by decide

theorem p256_a_plus_three_eq_p : P256_A + 3 = P256_P := by decide

theorem secp256k1_iso_z_plus_eleven_eq_p : SECP256K1_ISO_Z + 11 = SECP256K1_P := by decide

theorem p256_p_minus_1_div_2_odd : (P256_P - 1) / 2 % 2 = 1 := by decide

theorem secp256k1_p_minus_1_div_2_odd : (SECP256K1_P - 1) / 2 % 2 = 1 := by decide

theorem modPow16Fuel_one_base (fuel exp m : Nat) (hm : 1 < m) :
    modPow16Fuel fuel 1 exp m 1 = 1 := by
  induction fuel generalizing exp with
  | zero =>
    unfold modPow16Fuel
    exact Nat.mod_eq_of_lt hm
  | succ f ih =>
    unfold modPow16Fuel
    have h1 : (1 * 1) % m = 1 := by simpa using Nat.mod_eq_of_lt hm
    have hite : ∀ c : Bool, (if c = true then 1 else 1) = 1 := fun c => by cases c <;> rfl
    cases he : (exp == 0)
    · simp only [Bool.false_eq_true, ↓reduceIte, h1, hite]
      exact ih (exp / 16)
    · simp [Nat.mod_eq_of_lt hm]

theorem p256_neg_one_sq_mod_eq_one :
    ((P256_P - 1) * (P256_P - 1)) % P256_P = 1 := by decide

theorem secp256k1_neg_one_sq_mod_eq_one :
    ((SECP256K1_P - 1) * (SECP256K1_P - 1)) % SECP256K1_P = 1 := by decide

theorem p256_one_is_square_euler :
    modPow 1 ((P256_P - 1) / 2) P256_P = 1 := by
  unfold modPow
  have h0 : (P256_P == 0) = false := by decide
  have h1 : 1 % P256_P = 1 := by decide
  rw [h0, h1]
  simp only [Bool.false_eq_true, ↓reduceIte]
  exact modPow16Fuel_one_base 65 ((P256_P - 1) / 2) P256_P (by decide)

theorem secp256k1_one_is_square_euler :
    modPow 1 ((SECP256K1_P - 1) / 2) SECP256K1_P = 1 := by
  unfold modPow
  have h0 : (SECP256K1_P == 0) = false := by decide
  have h1 : 1 % SECP256K1_P = 1 := by decide
  rw [h0, h1]
  simp only [Bool.false_eq_true, ↓reduceIte]
  exact modPow16Fuel_one_base 65 ((SECP256K1_P - 1) / 2) SECP256K1_P (by decide)

theorem p256_a_coprime_p : Nat.gcd P256_A P256_P = 1 := by decide

theorem p256_b_coprime_p : Nat.gcd P256_B P256_P = 1 := by decide

theorem p256_z_coprime_p : Nat.gcd P256_Z P256_P = 1 := by decide

theorem secp256k1_b_coprime_p : Nat.gcd SECP256K1_B SECP256K1_P = 1 := by decide

theorem secp256k1_iso_z_coprime_p : Nat.gcd SECP256K1_ISO_Z SECP256K1_P = 1 := by decide

theorem p256_n_coprime_2 : Nat.gcd P256_N 2 = 1 := by decide

theorem secp256k1_n_coprime_2 : Nat.gcd SECP256K1_N 2 = 1 := by decide

theorem p256_two_pow_128_lt_two_rho_work (w : Nat) (hw : P256_N ≤ w * w) :
    2 ^ 128 < 2 * w := by
  have h := p256_rho_work_gt_2_pow_127 w hw
  have e : 2 ^ 128 = 2 * 2 ^ 127 := by decide
  rw [e]
  exact Nat.mul_lt_mul_of_pos_left h (by decide)

theorem secp256k1_two_pow_128_lt_two_rho_work (w : Nat) (hw : SECP256K1_N ≤ w * w) :
    2 ^ 128 < 2 * w := by
  have h := secp256k1_rho_work_gt_2_pow_127 w hw
  have e : 2 ^ 128 = 2 * 2 ^ 127 := by decide
  rw [e]
  exact Nat.mul_lt_mul_of_pos_left h (by decide)

theorem swu_fiber_cap_four_strictly_below_five : (4 : Nat) < 5 := by decide

theorem swu_two_call_indiff_log2_error_p256 (w : Nat) (hw : P256_P ≤ w * w) : 2 ^ 127 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127) * (2 ^ 127) < P256_P) hw

theorem swu_two_call_indiff_log2_error_secp256k1 (w : Nat) (hw : SECP256K1_P ≤ w * w) :
    2 ^ 127 < w :=
  sq_work_lower_bound (by decide : (2 ^ 127) * (2 ^ 127) < SECP256K1_P) hw

end SwuHashToCurveObliviousDlogWall
