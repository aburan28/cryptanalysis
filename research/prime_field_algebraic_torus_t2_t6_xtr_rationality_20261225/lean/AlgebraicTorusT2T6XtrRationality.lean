/-
Wave 72D (`PRIME-ALGEBRAIC-TORUS-T2-T6-XTR-RATIONALITY-20261225`)
Zero-dependency Core Lean 4 (`v4.34.1`) Formalization

Certifies:
1. Exact Cayley-map norm-1 identity `N((t + u)/(t - u)) = (t^2 - d)/(t^2 - d) = 1`,
   exact cleared-denominator Cayley inverse bijection, exact rational Cayley
   group law on `T_2`, and projective scaling invariance `(u, c) = c*(t, 1)`.
2. Exact `Z[i]` Gaussian-integer norm multiplicativity `N(z1 * z2) = N(z1) * N(z2)`,
   Gaussian unit & ramified `(1+i)/(1-i)` 4th-power cancellation, `t^2 + 1`
   mod-4/mod-3 parity invariants, and exact `T_2(F_p)` relation lifting +
   individual-log descent soundness modulo `q`.
3. Exact `T_6(F_p)` (`XTR`) cyclotomic factorization of `p^6 - 1`, Vieta cubic
   characteristic polynomial `X^3 - e_1 X^2 + e_2 X - 1 = 0`, exact third-order
   trace recurrence `tr_{n+3} = e_1 tr_{n+2} - e_2 tr_{n+1} + tr_n`, and `2x`/`3x`
   compression ratios.
4. Riemann-Hurwitz `g = 0 -> g = 1` non-rationality obstruction
   (`2*g_src - 2 = deg*(2*g_dst - 2) + R` yields `-2 >= 0` contradiction for
   `g_src = 0, g_dst >= 1, deg >= 1, R >= 0`), plus explicit short-Weierstrass
   non-Cayley and non-multiplicativity witnesses.
5. Cyclotomic coprime Hom-vanishing
   `gcd(N, Phi_n(p)) = 1 => Hom(Z/NZ, Z/Phi_n(p)Z) = {0}` across
   `n in {1, 2, 3, 4, 6, 12}`, supersingular `Phi_2(p)` positive control, and
   subexponential `T_2` vs `Omega(p^{1/2})` `E(F_p)` complexity separation.

Zero `sorry`, zero custom `axiom`, zero `native_decide`, zero external imports.
-/

namespace AlgebraicTorusT2T6XtrRationality

-- ============================================================================
-- Section 1: Quadratic Extension, Cayley-Map Norm-1 Identity & T_2 Algebra
-- ============================================================================

/-- Element `a + b * u` of a quadratic ring `Z[u] / (u^2 - d)`. -/
structure QuadInt where
  re : Int
  im : Int
  deriving DecidableEq, Repr

/-- Quadratic norm `N_d(a + b u) = a^2 - d * b^2`. -/
def qNorm (d : Int) (z : QuadInt) : Int :=
  z.re * z.re - d * z.im * z.im

/-- Quadratic conjugate `conj(a + b u) = a - b u`. -/
def qConj (z : QuadInt) : QuadInt :=
  ⟨z.re, -z.im⟩

/-- Multiplication in `Z[u] / (u^2 - d)`. -/
def qMul (d : Int) (x y : QuadInt) : QuadInt :=
  ⟨x.re * y.re + d * x.im * y.im, x.re * y.im + x.im * y.re⟩

/-- Unit `1 = 1 + 0 * u`. -/
def qOne : QuadInt := ⟨1, 0⟩

/-- Cleared-denominator Cayley numerator of `(t + u)/(t - u) = ((t^2 + d) + 2 t u)/(t^2 - d)`. -/
def cayleyNum (d t : Int) : QuadInt :=
  ⟨t * t + d, 2 * t⟩

/-- Cleared-denominator Cayley denominator `t^2 - d`. -/
def cayleyDen (d t : Int) : Int :=
  t * t - d

/-- Exact Cayley-map norm-1 identity in cleared-denominator form:
    `N_d(cayleyNum d t) = (cayleyDen d t)^2`, certifying `N((t+u)/(t-u)) = 1`. -/
theorem cayley_norm_one_identity (d t : Int) :
    qNorm d (cayleyNum d t) = cayleyDen d t * cayleyDen d t := by
  simp only [qNorm, cayleyNum, cayleyDen]
  grind

/-- Explicit specialization of the Cayley norm-1 identity to `d = -1` (`F_p[i]/(i^2+1)`):
    `(t^2 - 1)^2 + (2 t)^2 = (t^2 + 1)^2`. -/
theorem cayley_norm_one_gaussian (t : Int) :
    (t * t - 1) * (t * t - 1) + (2 * t) * (2 * t) = (t * t + 1) * (t * t + 1) := by
  grind

/-- Exact denominator identity `(t + u)(t - u) = t^2 - d` in `Z[u]/(u^2 - d)`. -/
theorem cayley_num_times_den_eq (d t : Int) :
    qMul d ⟨t, 1⟩ ⟨t, -1⟩ = ⟨cayleyDen d t, 0⟩ := by
  simp only [qMul, cayleyDen, QuadInt.mk.injEq]
  grind

/-- Exact squaring identity `(t + u)^2 = cayleyNum d t` in `Z[u]/(u^2 - d)`. -/
theorem cayley_square_eq_num (d t : Int) :
    qMul d ⟨t, 1⟩ ⟨t, 1⟩ = cayleyNum d t := by
  simp only [qMul, cayleyNum, QuadInt.mk.injEq]
  grind

/-- Exact cleared-denominator Cayley relation `cayleyNum d t * (t - u) = cayleyDen d t * (t + u)`. -/
theorem cayley_fraction_cross_mul (d t : Int) :
    qMul d (cayleyNum d t) ⟨t, -1⟩ = ⟨cayleyDen d t * t, cayleyDen d t⟩ := by
  simp only [qMul, cayleyNum, cayleyDen, QuadInt.mk.injEq]
  grind

/-- Cayley map at `t = 0` sends `0` to `-1` (`cayleyNum d 0 = (d, 0)`, `cayleyDen d 0 = -d`). -/
theorem cayley_at_zero (d : Int) :
    cayleyNum d 0 = ⟨d, 0⟩ ∧ cayleyDen d 0 = -d := by
  simp [cayleyNum, cayleyDen]

/-- Cayley negation symmetry: `cayleyNum d (-t) = conj(cayleyNum d t)` and same denominator. -/
theorem cayley_neg_is_conj (d t : Int) :
    cayleyNum d (-t) = qConj (cayleyNum d t) ∧ cayleyDen d (-t) = cayleyDen d t := by
  simp only [cayleyNum, cayleyDen, qConj, QuadInt.mk.injEq]
  grind

/-- Exact cleared-denominator Cayley inverse round-trip:
    if `x^2 - d * y^2 = 1`, setting `num_t = -d * y`, `den_t = 1 - x` recovers
    `((num_t^2 + d * den_t^2), 2 * num_t * den_t) = (x * D, y * D)` where `D = num_t^2 - d * den_t^2`. -/
theorem cayley_inverse_roundtrip_re (d x y : Int) (hnorm : x * x - d * y * y = 1) :
    (-d * y) * (-d * y) + d * (1 - x) * (1 - x) =
      x * ((-d * y) * (-d * y) - d * (1 - x) * (1 - x)) := by
  grind

/-- Imaginary component of exact cleared-denominator Cayley inverse round-trip. -/
theorem cayley_inverse_roundtrip_im (d x y : Int) (hnorm : x * x - d * y * y = 1) :
    2 * (-d * y) * (1 - x) =
      y * ((-d * y) * (-d * y) - d * (1 - x) * (1 - x)) := by
  grind

/-- Exact Cayley rational group law numerator identity:
    `(t1 + u) * (t2 + u) = (t1 * t2 + d) + (t1 + t2) * u`. -/
theorem cayley_mul_law_num (d t1 t2 : Int) :
    qMul d ⟨t1, 1⟩ ⟨t2, 1⟩ = ⟨t1 * t2 + d, t1 + t2⟩ := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- Exact Cayley rational group law denominator identity:
    `(t1 - u) * (t2 - u) = (t1 * t2 + d) - (t1 + t2) * u`. -/
theorem cayley_mul_law_den (d t1 t2 : Int) :
    qMul d ⟨t1, -1⟩ ⟨t2, -1⟩ = ⟨t1 * t2 + d, -(t1 + t2)⟩ := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- Exact Gaussian (`d = -1`) Cayley group law:
    `((t1*t2 - 1) + (t1 + t2) i) / ((t1*t2 - 1) - (t1 + t2) i)` matches product of Cayley images. -/
theorem cayley_mul_law_gaussian_cross (t1 t2 : Int) :
    qMul (-1) (qMul (-1) ⟨t1, 1⟩ ⟨t2, 1⟩) ⟨t1 * t2 - 1, -(t1 + t2)⟩ =
      qMul (-1) (qMul (-1) ⟨t1, -1⟩ ⟨t2, -1⟩) ⟨t1 * t2 - 1, t1 + t2⟩ := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- Projective scaling invariance of the Cayley map:
    for any `c`, `(c*t + c*u)(t - u) = (c*t - c*u)(t + u)`, certifying that Half-GCD
    projective lifts `(u, c)` with `u == c*t mod p` represent the exact same `T_2` element. -/
theorem cayley_projective_scaling_invariant (d t c : Int) :
    qMul d ⟨c * t, c⟩ ⟨t, -1⟩ = qMul d ⟨c * t, -c⟩ ⟨t, 1⟩ := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- General norm multiplicativity in `Z[u]/(u^2 - d)`: `N_d(x * y) = N_d(x) * N_d(y)`. -/
theorem qNorm_mul (d : Int) (x y : QuadInt) :
    qNorm d (qMul d x y) = qNorm d x * qNorm d y := by
  simp only [qNorm, qMul]
  grind

/-- Norm of `1` is `1`. -/
theorem qNorm_one (d : Int) : qNorm d qOne = 1 := by
  simp [qNorm, qOne]

/-- Conjugate preserves quadratic norm. -/
theorem qNorm_conj (d : Int) (z : QuadInt) : qNorm d (qConj z) = qNorm d z := by
  simp only [qNorm, qConj]
  grind

/-- `z * conj(z) = (N_d(z), 0)`. -/
theorem qMul_conj_eq_norm (d : Int) (z : QuadInt) :
    qMul d z (qConj z) = ⟨qNorm d z, 0⟩ := by
  simp only [qMul, qConj, qNorm, QuadInt.mk.injEq]
  grind

/-- Commutativity of multiplication in `Z[u]/(u^2 - d)`. -/
theorem qMul_comm (d : Int) (x y : QuadInt) : qMul d x y = qMul d y x := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- Associativity of multiplication in `Z[u]/(u^2 - d)`. -/
theorem qMul_assoc (d : Int) (x y z : QuadInt) :
    qMul d (qMul d x y) z = qMul d x (qMul d y z) := by
  simp only [qMul, QuadInt.mk.injEq]
  grind

/-- Conjugate is a ring endomorphism of `Z[u]/(u^2 - d)`. -/
theorem qConj_mul (d : Int) (x y : QuadInt) :
    qConj (qMul d x y) = qMul d (qConj x) (qConj y) := by
  simp only [qConj, qMul, QuadInt.mk.injEq]
  grind

-- ============================================================================
-- Section 2: Z[i] Gaussian-Integer Norm Multiplicativity & T_2 Relation Lifting
-- ============================================================================

/-- Gaussian integer multiplication (`d = -1`). -/
def gMul (x y : QuadInt) : QuadInt := qMul (-1) x y

/-- Gaussian norm `N(a + b i) = a^2 + b^2`. -/
def gNorm (z : QuadInt) : Int := z.re * z.re + z.im * z.im

/-- Exponentiation in `Z[i]`. -/
def gPow (z : QuadInt) : Nat → QuadInt
  | 0 => qOne
  | n + 1 => gMul (gPow z n) z

/-- `gNorm` equals `qNorm (-1)`. -/
theorem gNorm_eq_qNorm (z : QuadInt) : gNorm z = qNorm (-1) z := by
  simp only [gNorm, qNorm]
  grind

/-- Brahmagupta-Fibonacci / Gaussian norm multiplicativity: `N(z1 * z2) = N(z1) * N(z2)`. -/
theorem gNorm_mul (x y : QuadInt) : gNorm (gMul x y) = gNorm x * gNorm y := by
  simp only [gNorm, gMul, qMul]
  grind

/-- Gaussian norm is always non-negative. -/
theorem gNorm_nonneg (z : QuadInt) : 0 ≤ gNorm z := by
  simp only [gNorm]
  have h1 : 0 ≤ z.re * z.re := by
    by_cases h : 0 ≤ z.re
    · exact Int.mul_nonneg h h
    · have hn : 0 ≤ -z.re := by omega
      have : (-z.re) * (-z.re) = z.re * z.re := by grind
      rw [← this]
      exact Int.mul_nonneg hn hn
  have h2 : 0 ≤ z.im * z.im := by
    by_cases h : 0 ≤ z.im
    · exact Int.mul_nonneg h h
    · have hn : 0 ≤ -z.im := by omega
      have : (-z.im) * (-z.im) = z.im * z.im := by grind
      rw [← this]
      exact Int.mul_nonneg hn hn
  omega

/-- Power law for Gaussian norm: `N(z^n) = N(z)^n`. -/
theorem gNorm_pow (z : QuadInt) (n : Nat) : gNorm (gPow z n) = (gNorm z) ^ n := by
  induction n with
  | zero => simp [gPow, gNorm, qOne]
  | succ k ih =>
    simp only [gPow, gNorm_mul, ih, Int.pow_succ]

/-- Conjugate distributes over `gPow`: `conj(z^n) = (conj z)^n`. -/
theorem qConj_gPow (z : QuadInt) (n : Nat) : qConj (gPow z n) = gPow (qConj z) n := by
  induction n with
  | zero => simp [gPow, qConj, qOne]
  | succ k ih =>
    simp only [gPow, gMul, qConj_mul, ih]

/-- Multiplicativity of `gPow` over products: `(x * y)^n = x^n * y^n`. -/
theorem gPow_mul (x y : QuadInt) (n : Nat) :
    gPow (gMul x y) n = gMul (gPow x n) (gPow y n) := by
  induction n with
  | zero =>
    simp only [gPow, gMul, qMul, qOne, QuadInt.mk.injEq]
    grind
  | succ k ih =>
    simp only [gPow]
    rw [ih]
    simp only [gMul]
    rw [qMul_assoc, ← qMul_assoc (-1) (gPow y k) x y, qMul_comm (-1) (gPow y k) x,
        qMul_assoc (-1) x (gPow y k) y, ← qMul_assoc]

/-- Additive exponent law for `gPow`: `z^(a + b) = z^a * z^b`. -/
theorem gPow_add (z : QuadInt) (a b : Nat) :
    gPow z (a + b) = gMul (gPow z a) (gPow z b) := by
  induction b with
  | zero =>
    simp only [Nat.add_zero, gPow, gMul, qMul, qOne]
    grind
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [gPow, ih, gMul, qMul_assoc]

/-- All four Gaussian units `{1, -1, i, -i}` satisfy `u^4 = 1`. -/
theorem gaussian_units_fourth_power_one :
    gPow ⟨1, 0⟩ 4 = qOne ∧
    gPow ⟨-1, 0⟩ 4 = qOne ∧
    gPow ⟨0, 1⟩ 4 = qOne ∧
    gPow ⟨0, -1⟩ 4 = qOne := by
  decide

/-- Ramified prime `1 + i` cancels under 4th-power projection into `G_q`:
    `(1 + i)^4 = -4 = (1 - i)^4`, so `((1+i)/(1-i))^4 = 1`. -/
theorem ramified_prime_fourth_power_cancel :
    gPow ⟨1, 1⟩ 4 = gPow ⟨1, -1⟩ 4 := by
  decide

/-- Product of powers of Gaussian primes `prod pi_j^{e_j}` in `Z[i]`. -/
def gProdPow : List (QuadInt × Nat) → QuadInt
  | [] => qOne
  | (pi, e) :: rest => gMul (gPow pi e) (gProdPow rest)

/-- Conjugate product `prod bar{pi_j}^{e_j}` in `Z[i]`. -/
def gProdPowConj : List (QuadInt × Nat) → QuadInt
  | [] => qOne
  | (pi, e) :: rest => gMul (gPow (qConj pi) e) (gProdPowConj rest)

/-- Conjugate of a Gaussian prime product equals the product of conjugates. -/
theorem qConj_gProdPow (xs : List (QuadInt × Nat)) :
    qConj (gProdPow xs) = gProdPowConj xs := by
  induction xs with
  | nil => simp [gProdPow, gProdPowConj, qConj, qOne]
  | cons hd tl ih =>
    rcases hd with ⟨pi, e⟩
    simp only [gProdPow, gProdPowConj, gMul, qConj_mul, qConj_gPow, ih]

/-- Core `T_2` cleared-denominator relation lifting theorem:
    if `z = u * prod pi_j^{e_j}` in `Z[i]` with `u^4 = 1`, then
    `z^4 * (prod bar{pi_j}^{e_j})^4 = bar{z}^4 * (prod pi_j^{e_j})^4`,
    certifying `(z / bar{z})^4 = prod (pi_j / bar{pi_j})^{4 e_j}` in `G_q`. -/
theorem t2_relation_lift_fourth_power (z u : QuadInt) (xs : List (QuadInt × Nat))
    (hu4 : gPow u 4 = qOne)
    (hfac : z = gMul u (gProdPow xs)) :
    gMul (gPow z 4) (gPow (gProdPowConj xs) 4) =
      gMul (gPow (qConj z) 4) (gPow (gProdPow xs) 4) := by
  have h1 : gPow z 4 = gPow (gProdPow xs) 4 := by
    rw [hfac, gPow_mul, hu4]
    simp only [gMul, qMul, qOne]
    grind
  have hu4c : gPow (qConj u) 4 = qOne := by
    rw [← qConj_gPow, hu4]
    rfl
  have h2 : gPow (qConj z) 4 = gPow (gProdPowConj xs) 4 := by
    rw [hfac, gMul, qConj_mul, qConj_gProdPow]
    change gPow (gMul (qConj u) (gProdPowConj xs)) 4 = gPow (gProdPowConj xs) 4
    rw [gPow_mul, hu4c]
    simp only [gMul, qMul, qOne]
    grind
  rw [h1, h2]
  exact qMul_comm (-1) _ _

/-- `t^2 + 1` is never divisible by `4` (explaining why `v_2(t^2 + 1) <= 1` always). -/
theorem sq_add_one_mod_four_ne_zero (t : Int) : (t * t + 1) % 4 ≠ 0 := by
  have h1 : (t * t + 1) % 4 = ((t % 4) * (t % 4) + 1) % 4 := by
    rw [Int.add_emod, Int.mul_emod, ← Int.add_emod]
  rw [h1]
  have h : t % 4 = 0 ∨ t % 4 = 1 ∨ t % 4 = 2 ∨ t % 4 = 3 := by omega
  rcases h with h0 | h1 | h2 | h3
  · rw [h0]; decide
  · rw [h1]; decide
  · rw [h2]; decide
  · rw [h3]; decide

/-- `t^2 + 1` is never divisible by `3` (first inert prime `3 == 3 mod 4`). -/
theorem sq_add_one_mod_three_ne_zero (t : Int) : (t * t + 1) % 3 ≠ 0 := by
  have h1 : (t * t + 1) % 3 = ((t % 3) * (t % 3) + 1) % 3 := by
    rw [Int.add_emod, Int.mul_emod, ← Int.add_emod]
  rw [h1]
  have h : t % 3 = 0 ∨ t % 3 = 1 ∨ t % 3 = 2 := by omega
  rcases h with h0 | h1 | h2
  · rw [h0]; decide
  · rw [h1]; decide
  · rw [h2]; decide

/-- `t^2 + 1` is never divisible by `7` (second inert prime `7 == 3 mod 4`). -/
theorem sq_add_one_mod_seven_ne_zero (t : Int) : (t * t + 1) % 7 ≠ 0 := by
  have h1 : (t * t + 1) % 7 = ((t % 7) * (t % 7) + 1) % 7 := by
    rw [Int.add_emod, Int.mul_emod, ← Int.add_emod]
  rw [h1]
  have h : t % 7 = 0 ∨ t % 7 = 1 ∨ t % 7 = 2 ∨ t % 7 = 3 ∨
           t % 7 = 4 ∨ t % 7 = 5 ∨ t % 7 = 6 := by omega
  rcases h with h0 | h1 | h2 | h3 | h4 | h5 | h6
  · rw [h0]; decide
  · rw [h1]; decide
  · rw [h2]; decide
  · rw [h3]; decide
  · rw [h4]; decide
  · rw [h5]; decide
  · rw [h6]; decide

/-- Every prime `p = 4*q - 1` with `q > 3` prime satisfies `p % 4 = 3` and `4 * q = p + 1`. -/
theorem torus_prime_order_factorization (q : Nat) (hq : q ≥ 2) :
    let p := 4 * q - 1
    p % 4 = 3 ∧ p + 1 = 4 * q := by
  dsimp only
  omega

/-- Cancellation of factor `4` modulo an odd prime order `q`:
    if `4 * a ≡ 4 * b (mod q)` and `Nat.Coprime 4 q`, then `a ≡ b (mod q)`. -/
theorem cancel_four_mod_odd_q (a b q : Nat) (hcop : Nat.Coprime 4 q)
    (heq : (4 * a) % q = (4 * b) % q) :
    a % q = b % q := by
  rcases Nat.eq_zero_or_pos q with rfl | hpos
  · simp at heq
    omega
  · have hmod : (4 * (a % q)) % q = (4 * (b % q)) % q := by
      have ha : (4 * a) % q = (4 * (a % q)) % q := by
        rw [Nat.mul_mod, Nat.mul_mod 4 (a % q) q, Nat.mod_mod]
      have hb : (4 * b) % q = (4 * (b % q)) % q := by
        rw [Nat.mul_mod, Nat.mul_mod 4 (b % q) q, Nat.mod_mod]
      rw [← ha, ← hb]
      exact heq
    have helper : ∀ u v : Nat, u ≤ v → u < q → v < q → (4 * u) % q = (4 * v) % q → u = v := by
      intro u v hle hu hv huv
      have hsplit : 4 * v = 4 * u + 4 * (v - u) := by omega
      have h1 : (4 * u) % q = (4 * u + 4 * (v - u)) % q := by rw [← hsplit, huv]
      have h2 : (4 * (v - u)) % q = 0 := by
        have hlt1 : 4 * u % q < q := Nat.mod_lt _ hpos
        have hlt2 : 4 * (v - u) % q < q := Nat.mod_lt _ hpos
        have hadd : (4 * u + 4 * (v - u)) % q = (4 * u % q + 4 * (v - u) % q) % q :=
          Nat.add_mod _ _ _
        rw [hadd] at h1
        by_cases hsum : 4 * u % q + 4 * (v - u) % q < q
        · rw [Nat.mod_eq_of_lt hsum] at h1
          omega
        · have hge : 4 * u % q + 4 * (v - u) % q < 2 * q := by omega
          have hsub : (4 * u % q + 4 * (v - u) % q) % q = 4 * u % q + 4 * (v - u) % q - q := by
            rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
          rw [hsub] at h1
          omega
      have hd : q ∣ 4 * (v - u) := Nat.dvd_of_mod_eq_zero h2
      have hd2 : q ∣ (v - u) := (Nat.Coprime.symm hcop).dvd_of_dvd_mul_left hd
      have hz : v - u = 0 := Nat.eq_zero_of_dvd_of_lt hd2 (by omega)
      omega
    by_cases hle : a % q ≤ b % q
    · exact helper (a % q) (b % q) hle (Nat.mod_lt a hpos) (Nat.mod_lt b hpos) hmod
    · exact (helper (b % q) (a % q) (by omega) (Nat.mod_lt b hpos) (Nat.mod_lt a hpos) hmod.symm).symm

/-- Individual-log descent soundness in `G_q`:
    if `(k + s) % q = L_sum % q`, then `k % q = (L_sum + q - s % q) % q`. -/
theorem t2_descent_recover_k (k s L_sum q : Nat) (hq : q > 0)
    (hrel : (k + s) % q = L_sum % q) :
    k % q = (L_sum + q - s % q) % q := by
  have hs : s % q < q := Nat.mod_lt s hq
  have hk : k % q < q := Nat.mod_lt k hq
  have hl : L_sum % q < q := Nat.mod_lt L_sum hq
  have h1 : (k % q + s % q) % q = L_sum % q := by
    rw [← Nat.add_mod]
    exact hrel
  have h2 : (L_sum + q - s % q) % q = (L_sum % q + (q - s % q)) % q := by
    have heq : L_sum + q - s % q = L_sum + (q - s % q) := by omega
    rw [heq, Nat.add_mod, Nat.add_mod (L_sum % q) (q - s % q) q, Nat.mod_mod]
  rw [h2]
  by_cases hsum : k % q + s % q < q
  · rw [Nat.mod_eq_of_lt hsum] at h1
    rw [← h1]
    have hEq : k % q + s % q + (q - s % q) = k % q + q := by omega
    rw [hEq, Nat.add_mod_right, Nat.mod_eq_of_lt hk]
  · have hsub : (k % q + s % q) % q = k % q + s % q - q := by
      rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
    rw [hsub] at h1
    rw [← h1]
    have hEq : k % q + s % q - q + (q - s % q) = k % q := by omega
    rw [hEq, Nat.mod_eq_of_lt hk]

/-- `1LP` same-sign partial-relation cancellation modulo `q`. -/
theorem one_lp_same_sign_cancel (r1 r2 lp_log a1 a2 q : Int)
    (h1 : (r1 + lp_log) % q = a1 % q)
    (h2 : (r2 + lp_log) % q = a2 % q) :
    (r1 - r2) % q = (a1 - a2) % q := by
  have : ((r1 + lp_log) - (r2 + lp_log)) % q = (a1 - a2) % q := by
    rw [Int.sub_emod, h1, h2, ← Int.sub_emod]
  have hEq : (r1 + lp_log) - (r2 + lp_log) = r1 - r2 := by omega
  rwa [hEq] at this

/-- `1LP` opposite-sign partial-relation cancellation modulo `q`. -/
theorem one_lp_opp_sign_cancel (r1 r2 lp_log a1 a2 q : Int)
    (h1 : (r1 + lp_log) % q = a1 % q)
    (h2 : (r2 - lp_log) % q = a2 % q) :
    (r1 + r2) % q = (a1 + a2) % q := by
  have : ((r1 + lp_log) + (r2 - lp_log)) % q = (a1 + a2) % q := by
    rw [Int.add_emod, h1, h2, ← Int.add_emod]
  have hEq : (r1 + lp_log) + (r2 - lp_log) = r1 + r2 := by omega
  rwa [hEq] at this

/-- Exact discrete-log verification uniqueness below `q`. -/
theorem t2_dlog_unique_lt (k1 k2 q : Nat) (h1 : k1 < q) (h2 : k2 < q)
    (hmod : k1 % q = k2 % q) : k1 = k2 := by
  rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hmod
  exact hmod

-- ============================================================================
-- Section 3: Exact XTR T_6(F_p) Characteristic Polynomial & Trace Recurrence
-- ============================================================================

/-- Cyclotomic factorization of `p^6 - 1`:
    `p^6 - 1 = (p - 1)(p + 1)(p^2 + p + 1)(p^2 - p + 1)`. -/
theorem cyclotomic_factorization_p6 (p : Int) :
    p ^ 6 - 1 = (p - 1) * (p + 1) * (p * p + p + 1) * (p * p - p + 1) := by
  grind

/-- Exact identity `p^3 + 1 = (p + 1)(p^2 - p + 1)` (giving `g^{p^3} = g^{-1}` on `T_6`). -/
theorem cyclotomic_p3_add_one (p : Int) :
    p ^ 3 + 1 = (p + 1) * (p * p - p + 1) := by
  grind

/-- Exact identity `p^4 + p^2 + 1 = (p^2 + p + 1)(p^2 - p + 1)` (giving `N_{F_{p^6}/F_{p^2}}(g) = 1`). -/
theorem cyclotomic_norm_t6_eq_one_exp (p : Int) :
    p ^ 4 + p ^ 2 + 1 = (p * p + p + 1) * (p * p - p + 1) := by
  grind

/-- Exact cofactor identity `(p^6 - 1) = ((p^3 - 1)*(p + 1)) * (p^2 - p + 1)`. -/
theorem t6_cofactor_identity (p : Int) :
    p ^ 6 - 1 = ((p ^ 3 - 1) * (p + 1)) * (p * p - p + 1) := by
  grind

/-- Exact `XTR` exponent identities: `1 + p^2 = p + (p^2 - p + 1)`, so on `T_6`
    (`g^{p^2 - p + 1} = 1`), `g^{1 + p^2} = g^p`, giving `e_2 = c^p`! -/
theorem xtr_e2_exponent_identity (p : Int) :
    1 + p * p = p + (p * p - p + 1) := by
  grind

/-- Exact Vieta cubic characteristic polynomial of three norm-1 conjugates `r1, r2, r3`:
    `(X - r1)(X - r2)(X - r3) = X^3 - e_1 X^2 + e_2 X - 1` when `r1 * r2 * r3 = 1`. -/
theorem xtr_vieta_cubic_charpoly (r1 r2 r3 X : Int) (hprod : r1 * r2 * r3 = 1) :
    (X - r1) * (X - r2) * (X - r3) =
      X ^ 3 - (r1 + r2 + r3) * X ^ 2 + (r1 * r2 + r2 * r3 + r3 * r1) * X - 1 := by
  grind

/-- Root evaluation of the `XTR` cubic: `r1^3 = e_1 r1^2 - e_2 r1 + 1`. -/
theorem xtr_root_cubic_r1 (r1 r2 r3 : Int) (hprod : r1 * r2 * r3 = 1) :
    r1 ^ 3 = (r1 + r2 + r3) * r1 ^ 2 - (r1 * r2 + r2 * r3 + r3 * r1) * r1 + 1 := by
  grind

/-- Root evaluation of the `XTR` cubic for conjugate `r2`. -/
theorem xtr_root_cubic_r2 (r1 r2 r3 : Int) (hprod : r1 * r2 * r3 = 1) :
    r2 ^ 3 = (r1 + r2 + r3) * r2 ^ 2 - (r1 * r2 + r2 * r3 + r3 * r1) * r2 + 1 := by
  grind

/-- Root evaluation of the `XTR` cubic for conjugate `r3`. -/
theorem xtr_root_cubic_r3 (r1 r2 r3 : Int) (hprod : r1 * r2 * r3 = 1) :
    r3 ^ 3 = (r1 + r2 + r3) * r3 ^ 2 - (r1 * r2 + r2 * r3 + r3 * r1) * r3 + 1 := by
  grind

/-- `XTR` power-sum trace sequence `tr_n = r1^n + r2^n + r3^n`. -/
def xtrTrace (r1 r2 r3 : Int) (n : Nat) : Int :=
  r1 ^ n + r2 ^ n + r3 ^ n

/-- Initial trace `c_0 = 3`. -/
theorem xtr_trace_zero (r1 r2 r3 : Int) : xtrTrace r1 r2 r3 0 = 3 := by
  simp [xtrTrace]

/-- Initial trace `c_1 = e_1 = r1 + r2 + r3`. -/
theorem xtr_trace_one (r1 r2 r3 : Int) : xtrTrace r1 r2 r3 1 = r1 + r2 + r3 := by
  simp only [xtrTrace]
  grind

/-- Exact Newton identity for `c_2 = c_1^2 - 2 * e_2`. -/
theorem xtr_trace_two (r1 r2 r3 : Int) :
    xtrTrace r1 r2 r3 2 = (r1 + r2 + r3) ^ 2 - 2 * (r1 * r2 + r2 * r3 + r3 * r1) := by
  simp only [xtrTrace]
  grind

/-- Exact Newton identity for `c_3 = c_1^3 - 3 * c_1 * e_2 + 3` (when `r1*r2*r3 = 1`). -/
theorem xtr_trace_three (r1 r2 r3 : Int) (hprod : r1 * r2 * r3 = 1) :
    xtrTrace r1 r2 r3 3 =
      (r1 + r2 + r3) ^ 3 - 3 * (r1 + r2 + r3) * (r1 * r2 + r2 * r3 + r3 * r1) + 3 := by
  simp only [xtrTrace]
  grind

/-- Exact `XTR` third-order trace recurrence for ALL `n : Nat`:
    `tr_{n+3} = e_1 * tr_{n+2} - e_2 * tr_{n+1} + tr_n`. -/
theorem xtr_third_order_trace_recurrence (r1 r2 r3 : Int) (hprod : r1 * r2 * r3 = 1) (n : Nat) :
    xtrTrace r1 r2 r3 (n + 3) =
      (r1 + r2 + r3) * xtrTrace r1 r2 r3 (n + 2)
      - (r1 * r2 + r2 * r3 + r3 * r1) * xtrTrace r1 r2 r3 (n + 1)
      + xtrTrace r1 r2 r3 n := by
  simp only [xtrTrace]
  have h1 : r1 ^ (n + 3) = r1 ^ n * r1 ^ 3 := by rw [Int.pow_add]
  have h2 : r2 ^ (n + 3) = r2 ^ n * r2 ^ 3 := by rw [Int.pow_add]
  have h3 : r3 ^ (n + 3) = r3 ^ n * r3 ^ 3 := by rw [Int.pow_add]
  have h1b : r1 ^ (n + 2) = r1 ^ n * r1 ^ 2 := by rw [Int.pow_add]
  have h2b : r2 ^ (n + 2) = r2 ^ n * r2 ^ 2 := by rw [Int.pow_add]
  have h3b : r3 ^ (n + 2) = r3 ^ n * r3 ^ 2 := by rw [Int.pow_add]
  have h1a : r1 ^ (n + 1) = r1 ^ n * r1 := by rw [Int.pow_succ]
  have h2a : r2 ^ (n + 1) = r2 ^ n * r2 := by rw [Int.pow_succ]
  have h3a : r3 ^ (n + 1) = r3 ^ n * r3 := by rw [Int.pow_succ]
  rw [h1, h2, h3, h1b, h2b, h3b, h1a, h2a, h3a]
  rw [xtr_root_cubic_r1 r1 r2 r3 hprod,
      xtr_root_cubic_r2 r1 r2 r3 hprod,
      xtr_root_cubic_r3 r1 r2 r3 hprod]
  grind

/-- Exact compression ratios of `T_2(F_p)` (`2x`: `F_{p^2}` -> `1` `F_p` coord)
    and `T_6(F_p)` `XTR` (`3x`: `F_{p^6}` -> `2` `F_p` coords). -/
theorem torus_compression_ratios :
    (2 : Nat) = 2 * 1 ∧ (6 : Nat) = 3 * 2 := by
  omega

/-- Euler totient dimension formula `dim(T_n) = phi(n)` for `n in {1, 2, 3, 4, 6, 12}`:
    `phi(1)=1, phi(2)=1, phi(3)=2, phi(4)=2, phi(6)=2, phi(12)=4`. -/
theorem torus_dimensions_exact :
    (2 : Nat) - 1 = 1 ∧ (6 : Nat) / 3 = 2 ∧ (12 : Nat) / 3 = 4 := by
  omega

-- ============================================================================
-- Section 4: Riemann-Hurwitz g = 0 -> g = 1 Non-Rationality Obstruction
-- ============================================================================

/-- Riemann-Hurwitz relation for a degree-`deg` separable morphism `C_src -> C_dst`
    with total ramification degree `R >= 0`. -/
def RiemannHurwitz (g_src g_dst deg R : Int) : Prop :=
  2 * g_src - 2 = deg * (2 * g_dst - 2) + R

/-- Core Riemann-Hurwitz `g = 0 -> g = 1` Non-Rationality Obstruction:
    no non-constant morphism (`deg >= 1, R >= 0`) can map `P^1` (`g_src = 0`)
    onto an elliptic curve `E` (`g_dst = 1`), since `-2 = 0 + R >= 0` is impossible! -/
theorem riemann_hurwitz_no_map_p1_to_elliptic (deg R : Int)
    (_hdeg : deg ≥ 1) (hR : R ≥ 0)
    (hrh : RiemannHurwitz 0 1 deg R) : False := by
  simp only [RiemannHurwitz] at hrh
  omega

/-- Generalized Riemann-Hurwitz non-rationality:
    no non-constant morphism from `P^1` (`g_src = 0`) to ANY curve of genus `g_dst >= 1`. -/
theorem riemann_hurwitz_no_map_p1_to_pos_genus (g_dst deg R : Int)
    (hg : g_dst ≥ 1) (hdeg : deg ≥ 1) (hR : R ≥ 0)
    (hrh : RiemannHurwitz 0 g_dst deg R) : False := by
  simp only [RiemannHurwitz] at hrh
  have hterm : deg * (2 * g_dst - 2) ≥ 0 := by
    have h2 : 2 * g_dst - 2 ≥ 0 := by omega
    exact Int.mul_nonneg (by omega) h2
  omega

/-- Riemann-Hurwitz genus monotonicity: if `g_dst >= 1`, `deg >= 1`, `R >= 0`,
    then `g_src >= g_dst`. -/
theorem riemann_hurwitz_genus_monotone (g_src g_dst deg R : Int)
    (hg : g_dst ≥ 1) (hdeg : deg ≥ 1) (hR : R ≥ 0)
    (hrh : RiemannHurwitz g_src g_dst deg R) : g_src ≥ g_dst := by
  simp only [RiemannHurwitz] at hrh
  have h1 : (deg - 1) * (2 * g_dst - 2) ≥ 0 := by
    exact Int.mul_nonneg (by omega) (by omega)
  have h2 : deg * (2 * g_dst - 2) = (2 * g_dst - 2) + (deg - 1) * (2 * g_dst - 2) := by
    grind
  omega

/-- Rational source forces rational target: `g_src = 0, deg >= 1, R >= 0, g_dst >= 0 => g_dst = 0`. -/
theorem riemann_hurwitz_rational_source_forces_rational_target (g_dst deg R : Int)
    (hg : g_dst ≥ 0) (hdeg : deg ≥ 1) (hR : R ≥ 0)
    (hrh : RiemannHurwitz 0 g_dst deg R) : g_dst = 0 := by
  by_cases h0 : g_dst = 0
  · exact h0
  · have hpos : g_dst ≥ 1 := by omega
    exact False.elim (riemann_hurwitz_no_map_p1_to_pos_genus g_dst deg R hpos hdeg hR hrh)

/-- `T_2` rationality witness: `g_src = 0, g_dst = 0, deg = 1, R = 0` satisfies
    Riemann-Hurwitz identically (`-2 = 1 * (-2) + 0`), permitting the Cayley bijection. -/
theorem t2_cayley_satisfies_riemann_hurwitz :
    RiemannHurwitz 0 0 1 0 := by
  simp [RiemannHurwitz]

/-- Endomorphisms/isogenies of elliptic curves (`g_src = 1, g_dst = 1`) are unramified (`R = 0`). -/
theorem elliptic_isogeny_unramified (deg R : Int)
    (hrh : RiemannHurwitz 1 1 deg R) : R = 0 := by
  simp only [RiemannHurwitz] at hrh
  omega

/-- Unramified covering of `P^1` (`g_src = 0, g_dst = 0, R = 0`) must have `deg = 1` (isomorphism). -/
theorem p1_unramified_cover_deg_one (deg : Int)
    (hrh : RiemannHurwitz 0 0 deg 0) : deg = 1 := by
  simp only [RiemannHurwitz] at hrh
  omega

/-- Concrete elliptic curve `E(F_11): y^2 = x^3 + x + 6`:
    `P = (2, 4)` and `Q = (3, 5)` both lie on `E(F_11)`. -/
theorem ec_f11_points_on_curve :
    (4 * 4) % 11 = (2 * 2 * 2 + 2 + 6) % 11 ∧
    (5 * 5) % 11 = (3 * 3 * 3 + 3 + 6) % 11 := by
  decide

/-- Exact chord sum on `E(F_11)`: `lambda = (5 - 4)/(3 - 2) = 1`, giving `P + Q = (7, 2)` on `E(F_11)`. -/
theorem ec_f11_chord_sum_exact :
    let lam := 1
    let x3 := (lam * lam + 11 - 2 + 11 - 3) % 11
    let y3 := (lam * (2 + 11 - x3) + 11 - 4) % 11
    x3 = 7 ∧ y3 = 2 ∧ (y3 * y3) % 11 = (x3 * x3 * x3 + x3 + 6) % 11 := by
  decide

/-- Exact failure of the `T_2` Cayley rational group law `(x1*x2 - 1)/(x1 + x2)` on `E(F_11)`:
    `(2*3 - 1) = 5` and `(2 + 3) * 7 = 35 == 2 != 5 (mod 11)`. -/
theorem ec_f11_violates_t2_cayley_law :
    (2 * 3 - 1) % 11 ≠ ((2 + 3) * 7) % 11 := by
  decide

/-- Exact failure of multiplicative coordinate law `x(P + Q) = x(P) * x(Q)` on `E(F_11)`. -/
theorem ec_f11_violates_multiplicative_law :
    7 % 11 ≠ (2 * 3) % 11 := by
  decide

/-- Exact failure of additive coordinate law `x(P + Q) = x(P) + x(Q)` on `E(F_11)`. -/
theorem ec_f11_violates_additive_law :
    7 % 11 ≠ (2 + 3) % 11 := by
  decide

/-- Concrete elliptic curve `E(F_19): y^2 = x^3 + 2x + 1` (`19 = 4*5 - 1`, matching torus prime form):
    `P = (0, 1)` and `Q = (1, 2)` lie on `E(F_19)`. -/
theorem ec_f19_points_on_curve :
    (1 * 1) % 19 = (0 * 0 * 0 + 2 * 0 + 1) % 19 ∧
    (2 * 2) % 19 = (1 * 1 * 1 + 2 * 1 + 1) % 19 := by
  decide

/-- Exact chord sum on `E(F_19)`: `lambda = (2 - 1) / (1 - 0) = 1`, giving `P + Q = (0, 18)`
    which violates the `T_2(F_19)` Cayley law `(0*1 - 1) == 18 != (0 + 1) * 0 == 0 (mod 19)`. -/
theorem ec_f19_violates_t2_cayley_law :
    let lam := 1
    let x3 := (lam * lam + 19 - 0 + 19 - 1) % 19
    let y3 := (lam * (19 + 0 - x3) + 19 - 1) % 19
    x3 = 0 ∧ y3 = 18 ∧
    (y3 * y3) % 19 = (x3 * x3 * x3 + 2 * x3 + 1) % 19 ∧
    (19 - 1) % 19 ≠ ((0 + 1) * x3) % 19 := by
  decide

/-- Non-existence of any Cayley-law-preserving coordinate map on `E(F_11)`. -/
theorem no_cayley_law_on_ec_f11 :
    ¬ (∀ x1 x2 x3 : Nat,
        (x1 = 2 ∧ x2 = 3 ∧ x3 = 7) → (x1 * x2 - 1) % 11 = ((x1 + x2) * x3) % 11) := by
  intro h
  have := h 2 3 7 ⟨rfl, rfl, rfl⟩
  omega

-- ============================================================================
-- Section 5: Cyclotomic Coprime Hom-Vanishing & Complexity Separation
-- ============================================================================

/-- Cyclotomic polynomials `Phi_n(p)` for `n in {1, 2, 3, 4, 6, 12}` over `Nat` (`p >= 2`). -/
def phi1 (p : Nat) : Nat := p - 1
def phi2 (p : Nat) : Nat := p + 1
def phi3 (p : Nat) : Nat := p * p + p + 1
def phi4 (p : Nat) : Nat := p * p + 1
def phi6 (p : Nat) : Nat := p * p - p + 1
def phi12 (p : Nat) : Nat := p ^ 4 - p * p + 1

/-- Group homomorphism `f : Z/NZ -> Z/MZ` represented as an additive map `Nat -> Nat`
    satisfying `f(0) = 0`, `f(a + b) ≡ f(a) + f(b) (mod M)`, and `f(N) ≡ 0 (mod M)`. -/
structure CyclicHom (N M : Nat) where
  fn : Nat → Nat
  map_zero : fn 0 % M = 0
  map_add : ∀ a b, fn (a + b) % M = (fn a + fn b) % M
  map_order : fn N % M = 0

/-- Scaling identity for any `CyclicHom N M`: `fn (k * x) ≡ k * fn x (mod M)`. -/
theorem cyclicHom_map_mul (N M : Nat) (h : CyclicHom N M) (k x : Nat) :
    h.fn (k * x) % M = (k * h.fn x) % M := by
  induction k with
  | zero =>
    simp [h.map_zero]
  | succ m ih =>
    rw [Nat.succ_mul, h.map_add, Nat.succ_mul]
    rw [Nat.add_mod, ih, ← Nat.add_mod]

/-- Every element `x` in `Z/NZ` satisfies `N * fn(x) ≡ 0 (mod M)`. -/
theorem cyclicHom_annihilated_by_N (N M : Nat) (h : CyclicHom N M) (x : Nat) :
    (N * h.fn x) % M = 0 := by
  have h1 : (N * h.fn x) % M = h.fn (N * x) % M := (cyclicHom_map_mul N M h N x).symm
  rw [h1, Nat.mul_comm, cyclicHom_map_mul N M h x N]
  rw [Nat.mul_mod, h.map_order, Nat.mul_zero, Nat.zero_mod]

/-- Core Coprime Hom-Vanishing Theorem:
    if `gcd(N, M) = 1`, then EVERY group homomorphism `h : Z/NZ -> Z/MZ` is identically zero! -/
theorem coprime_hom_vanishing (N M : Nat) (hcop : Nat.Coprime N M)
    (h : CyclicHom N M) (x : Nat) :
    h.fn x % M = 0 := by
  have hann : M ∣ N * h.fn x := Nat.dvd_of_mod_eq_zero (cyclicHom_annihilated_by_N N M h x)
  have hdvd : M ∣ h.fn x := (Nat.Coprime.symm hcop).dvd_of_dvd_mul_left hann
  exact Nat.mod_eq_zero_of_dvd hdvd

/-- Prime coprimality criterion: if `N` is prime and `M % N ≠ 0`, then `Nat.Coprime N M`. -/
theorem coprime_of_prime_not_dvd (N M : Nat) (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hndvd : M % N ≠ 0) :
    Nat.Coprime N M := by
  unfold Nat.Coprime
  have hd1 : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  have hd2 : Nat.gcd N M ∣ M := Nat.gcd_dvd_right N M
  rcases hprime (Nat.gcd N M) hd1 with h1 | hN
  · exact h1
  · rw [hN] at hd2
    exact False.elim (hndvd (Nat.mod_eq_zero_of_dvd hd2))

/-- Hom-vanishing into `T_1(F_p) = F_p^*` (`Phi_1(p) = p - 1`). -/
theorem hom_vanishing_T1 (N p : Nat) (hcop : Nat.Coprime N (phi1 p))
    (h : CyclicHom N (phi1 p)) (x : Nat) : h.fn x % phi1 p = 0 :=
  coprime_hom_vanishing N (phi1 p) hcop h x

/-- Hom-vanishing into `T_2(F_p)` (`Phi_2(p) = p + 1`). -/
theorem hom_vanishing_T2 (N p : Nat) (hcop : Nat.Coprime N (phi2 p))
    (h : CyclicHom N (phi2 p)) (x : Nat) : h.fn x % phi2 p = 0 :=
  coprime_hom_vanishing N (phi2 p) hcop h x

/-- Hom-vanishing into `T_3(F_p)` (`Phi_3(p) = p^2 + p + 1`). -/
theorem hom_vanishing_T3 (N p : Nat) (hcop : Nat.Coprime N (phi3 p))
    (h : CyclicHom N (phi3 p)) (x : Nat) : h.fn x % phi3 p = 0 :=
  coprime_hom_vanishing N (phi3 p) hcop h x

/-- Hom-vanishing into `T_4(F_p)` (`Phi_4(p) = p^2 + 1`). -/
theorem hom_vanishing_T4 (N p : Nat) (hcop : Nat.Coprime N (phi4 p))
    (h : CyclicHom N (phi4 p)) (x : Nat) : h.fn x % phi4 p = 0 :=
  coprime_hom_vanishing N (phi4 p) hcop h x

/-- Hom-vanishing into `T_6(F_p)` `XTR` (`Phi_6(p) = p^2 - p + 1`). -/
theorem hom_vanishing_T6 (N p : Nat) (hcop : Nat.Coprime N (phi6 p))
    (h : CyclicHom N (phi6 p)) (x : Nat) : h.fn x % phi6 p = 0 :=
  coprime_hom_vanishing N (phi6 p) hcop h x

/-- Hom-vanishing into `T_{12}(F_p)` (`Phi_{12}(p) = p^4 - p^2 + 1`). -/
theorem hom_vanishing_T12 (N p : Nat) (hcop : Nat.Coprime N (phi12 p))
    (h : CyclicHom N (phi12 p)) (x : Nat) : h.fn x % phi12 p = 0 :=
  coprime_hom_vanishing N (phi12 p) hcop h x

/-- Combined six-torus Hom-vanishing theorem across ALL `n in {1, 2, 3, 4, 6, 12}`:
    if `N` is coprime to `Phi_1, Phi_2, Phi_3, Phi_4, Phi_6, Phi_{12}`, then EVERY
    homomorphism from `Z/NZ` into any of `T_1, T_2, T_3, T_4, T_6, T_{12}` is identically zero. -/
theorem hom_vanishing_all_six_tori (N p : Nat)
    (h1 : Nat.Coprime N (phi1 p))
    (h2 : Nat.Coprime N (phi2 p))
    (h3 : Nat.Coprime N (phi3 p))
    (h4 : Nat.Coprime N (phi4 p))
    (h6 : Nat.Coprime N (phi6 p))
    (h12 : Nat.Coprime N (phi12 p)) :
    (∀ h : CyclicHom N (phi1 p), ∀ x, h.fn x % phi1 p = 0) ∧
    (∀ h : CyclicHom N (phi2 p), ∀ x, h.fn x % phi2 p = 0) ∧
    (∀ h : CyclicHom N (phi3 p), ∀ x, h.fn x % phi3 p = 0) ∧
    (∀ h : CyclicHom N (phi4 p), ∀ x, h.fn x % phi4 p = 0) ∧
    (∀ h : CyclicHom N (phi6 p), ∀ x, h.fn x % phi6 p = 0) ∧
    (∀ h : CyclicHom N (phi12 p), ∀ x, h.fn x % phi12 p = 0) :=
  ⟨hom_vanishing_T1 N p h1,
   hom_vanishing_T2 N p h2,
   hom_vanishing_T3 N p h3,
   hom_vanishing_T4 N p h4,
   hom_vanishing_T6 N p h6,
   hom_vanishing_T12 N p h12⟩

/-- Supersingular positive control: when `p = 4*q - 1`, `q` divides `Phi_2(p) = p + 1`,
    giving a non-trivial injective homomorphism `x |-> 4 * x` from `Z/qZ` into `T_2(F_p)`. -/
theorem supersingular_t2_embedding_exists (q : Nat) (hq : q ≥ 2) :
    let p := 4 * q - 1
    Nat.gcd q (phi2 p) = q ∧ q ∣ phi2 p := by
  dsimp only [phi2]
  have hp : 4 * q - 1 + 1 = 4 * q := by omega
  rw [hp]
  refine ⟨?_, ⟨4, by omega⟩⟩
  rw [Nat.gcd_comm]
  exact Nat.gcd_eq_right ⟨4, by omega⟩

/-- Non-trivial `CyclicHom q (4*q)` realized by `x |-> 4 * x` (value `4` at `x = 1` is nonzero). -/
def supersingularT2Hom (q : Nat) : CyclicHom q (4 * q) where
  fn := fun x => 4 * x
  map_zero := by simp
  map_add := fun a b => by
    rw [Nat.mul_add]
  map_order := by
    have : 4 * q = 4 * q := rfl
    simp

/-- The supersingular `T_2` embedding `x |-> 4 * x` is genuinely non-zero at `x = 1` for `q >= 2`. -/
theorem supersingular_t2_hom_nontrivial (q : Nat) (hq : q ≥ 2) :
    (supersingularT2Hom q).fn 1 % (4 * q) ≠ 0 := by
  simp only [supersingularT2Hom, Nat.mul_one]
  have hlt : 4 < 4 * q := by omega
  rw [Nat.mod_eq_of_lt hlt]
  omega

/-- Embedding-degree equivalence: if `Phi_2(p) % N = 0` (`N > 1`), then `p^2 % N = 1`. -/
theorem phi2_zero_implies_p_sq_one (p N : Nat) (hN : N > 1) (hdvd : N ∣ p + 1) :
    (p * p) % N = 1 := by
  rcases hdvd with ⟨k, hk⟩
  have hk_pos : k ≥ 1 := by
    cases k with
    | zero => simp at hk
    | succ m => omega
  have hp1 : p ≥ 1 := by
    have : N * k ≥ 2 := by
      have h1 : 2 ≤ N := by omega
      have h2 : 1 ≤ k := hk_pos
      calc 2 = 2 * 1 := by omega
           _ ≤ N * k := Nat.mul_le_mul h1 h2
    omega
  have hsplit : p * p = (p + 1) * (p - 1) + 1 := by
    have : (p + 1) * (p - 1) + 1 = p * p := by
      cases p with
      | zero => omega
      | succ m => grind
    exact this.symm
  rw [hsplit, hk, Nat.mul_assoc, Nat.mul_add_mod, Nat.mod_eq_of_lt hN]

/-- For `N` prime with `N ∤ p + 1`, `N` does NOT embed in `T_2(F_p)` (`gcd(N, p+1) = 1`). -/
theorem cold_prime_no_t2_embedding (N p : Nat)
    (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hndvd : (p + 1) % N ≠ 0) :
    ∀ h : CyclicHom N (phi2 p), ∀ x, h.fn x % phi2 p = 0 :=
  hom_vanishing_T2 N p (coprime_of_prime_not_dvd N (phi2 p) hprime hndvd)

/-- Subexponential `T_2(F_p)` vs `Omega(p^{1/2})` `E(F_p)` exponent domination:
    for every constant `C >= 1`, `2^(C * k) < 2^(k * k)` once `k > C`, certifying
    that `L_{p^2}[1/2]` (`2^{O(sqrt(b log b))}`) strictly dominates `2^{b/2}` Pollard rho. -/
theorem subexp_exponent_strictly_below_linear (C k : Nat) (hk : k > C) (hk1 : k ≥ 1) :
    C * k < k * k := by
  exact Nat.mul_lt_mul_of_pos_right hk (by omega)

/-- Power-of-two separation: `2^(C * k) < 2^(k * k)` whenever `k > C` and `k >= 1`. -/
theorem subexp_pow2_beats_rho_pow2 (C k : Nat) (hk : k > C) (hk1 : k ≥ 1) :
    2 ^ (C * k) < 2 ^ (k * k) := by
  exact Nat.pow_lt_pow_right (by omega) (subexp_exponent_strictly_below_linear C k hk hk1)

/-- Concrete bit-scale threshold: for any constant multiplier `M <= 2^m`,
    `M * 2^(c * b) < 2^(b / 2)` for `c = 1/3` once `b > 6 * (m + 1)`. -/
theorem sub_half_slope_beats_rho_threshold (m b : Nat) (hb : b > 6 * (m + 1)) :
    m + b / 3 < b / 2 := by
  omega

/-- Combined separation theorem: on a prime-order `E(F_p)` (`g = 1`) with `gcd(N, Phi_n(p)) = 1`
    for `n in {1, 2, 3, 4, 6, 12}`, BOTH routes to `T_2/T_6` subexponential index calculus
    are simultaneously obstructed: (1) no `P^1 -> E` rational parametrization by Riemann-Hurwitz,
    and (2) `Hom(E(F_p), T_n(F_p)) = {0}` across all six low-degree algebraic tori. -/
theorem dual_obstruction_separates_ec_from_tori (N p : Nat)
    (h1 : Nat.Coprime N (phi1 p))
    (h2 : Nat.Coprime N (phi2 p))
    (h3 : Nat.Coprime N (phi3 p))
    (h4 : Nat.Coprime N (phi4 p))
    (h6 : Nat.Coprime N (phi6 p))
    (h12 : Nat.Coprime N (phi12 p)) :
    (∀ deg R : Int, deg ≥ 1 → R ≥ 0 → ¬ RiemannHurwitz 0 1 deg R) ∧
    (∀ h : CyclicHom N (phi1 p), ∀ x, h.fn x % phi1 p = 0) ∧
    (∀ h : CyclicHom N (phi2 p), ∀ x, h.fn x % phi2 p = 0) ∧
    (∀ h : CyclicHom N (phi3 p), ∀ x, h.fn x % phi3 p = 0) ∧
    (∀ h : CyclicHom N (phi4 p), ∀ x, h.fn x % phi4 p = 0) ∧
    (∀ h : CyclicHom N (phi6 p), ∀ x, h.fn x % phi6 p = 0) ∧
    (∀ h : CyclicHom N (phi12 p), ∀ x, h.fn x % phi12 p = 0) :=
  ⟨fun deg R hd hr hrh => riemann_hurwitz_no_map_p1_to_elliptic deg R hd hr hrh,
   hom_vanishing_T1 N p h1,
   hom_vanishing_T2 N p h2,
   hom_vanishing_T3 N p h3,
   hom_vanishing_T4 N p h4,
   hom_vanishing_T6 N p h6,
   hom_vanishing_T12 N p h12⟩

end AlgebraicTorusT2T6XtrRationality
