/-
  KFirstCnf.lean — Core Lean 4 (zero external dependencies) formalization
  for Experiment S1 (`prime_field_s1_kfirst_cnf_20261220`).

  Proves that the affine Weierstrass point-addition slope/abscissa/ordinate
  equations encoded by the bit-blasted CNF:
    lam * (x2 - x1) = y2 - y1
    x3 = lam^2 - x1 - x2
    y3 = lam * (x1 - x3) - y1
  imply that `(x3, y3)` lies on `y^2 = x^3 + A * x + B` whenever `(x1, y1)`
  and `(x2, y2)` lie on `y^2 = x^3 + A * x + B` and `x1 != x2`.

  Proved both over `Int` (exact integral-domain identity) and over any prime
  modulus `p` (via `Int` congruences modulo `p`), with zero external
  dependencies, zero `sorry`, and standard Lean axioms only.
-/

namespace KFirstCnf

/-- Short Weierstrass curve membership equation over `Int`. -/
def OnCurve (A B x y : Int) : Prop :=
  y * y = x * x * x + A * x + B

/-- Exact polynomial identity for the curve residual of `(x3', y3')` where
    `x3' = lam^2 - x1 - x2` and `y3' = lam * (x1 - x3') - y1`. -/
theorem affine_add_residual_decomp (A B x1 y1 x2 y2 lam : Int) :
    let x3' := lam * lam - x1 - x2
    let y3' := lam * (x1 - x3') - y1
    let e1 := y1 * y1 - (x1 * x1 * x1 + A * x1 + B)
    let e2 := y2 * y2 - (x2 * x2 * x2 + A * x2 + B)
    let el := lam * (x2 - x1) - (y2 - y1)
    (x2 - x1) * (y3' * y3' - (x3' * x3' * x3' + A * x3' + B)) =
      (x2 - x1) * e1 + (x1 - x3') * (e1 - e2 - el * (2 * y2 + el)) := by
  dsimp only
  grind

/-- Key polynomial identity: `(x2 - x1) * (y3^2 - (x3^3 + A*x3 + B)) = 0`
    follows directly from the curve equations for `(x1, y1)`, `(x2, y2)` and
    the affine point-addition equations for `(lam, x3, y3)`. -/
theorem affine_add_curve_residual_mul_dx
    (A B x1 y1 x2 y2 lam x3 y3 : Int)
    (h1 : OnCurve A B x1 y1)
    (h2 : OnCurve A B x2 y2)
    (hlam : lam * (x2 - x1) = y2 - y1)
    (hx3 : x3 = lam * lam - x1 - x2)
    (hy3 : y3 = lam * (x1 - x3) - y1) :
    (x2 - x1) * (y3 * y3 - (x3 * x3 * x3 + A * x3 + B)) = 0 := by
  unfold OnCurve at h1 h2
  have h := affine_add_residual_decomp A B x1 y1 x2 y2 lam
  dsimp only at h
  rw [hx3, hy3, h1, h2, hlam] at *
  grind

/-- Main theorem over `Int`: if `(x1, y1)` and `(x2, y2)` lie on
    `y^2 = x^3 + A*x + B` with `x1 != x2`, and `(lam, x3, y3)` satisfy the
    affine addition equations, then `(x3, y3)` lies on `y^2 = x^3 + A*x + B`. -/
theorem affine_add_on_curve_int
    (A B x1 y1 x2 y2 lam x3 y3 : Int)
    (h1 : OnCurve A B x1 y1)
    (h2 : OnCurve A B x2 y2)
    (hne : x1 ≠ x2)
    (hlam : lam * (x2 - x1) = y2 - y1)
    (hx3 : x3 = lam * lam - x1 - x2)
    (hy3 : y3 = lam * (x1 - x3) - y1) :
    OnCurve A B x3 y3 := by
  have hmul := affine_add_curve_residual_mul_dx A B x1 y1 x2 y2 lam x3 y3 h1 h2 hlam hx3 hy3
  have hdx : x2 - x1 ≠ 0 := by omega
  have hzero : y3 * y3 - (x3 * x3 * x3 + A * x3 + B) = 0 := by
    rcases Int.mul_eq_zero.mp hmul with h0 | h0
    · exact absurd h0 hdx
    · exact h0
  unfold OnCurve
  omega

/-- Congruence modulo `p` on `Int`. -/
def ModEq (p a b : Int) : Prop :=
  p ∣ (a - b)

/-- Short Weierstrass curve membership modulo `p`. -/
def OnCurveMod (p A B x y : Int) : Prop :=
  ModEq p (y * y) (x * x * x + A * x + B)

/-- Modular polynomial identity: `p ∣ (x2 - x1) * (y3^2 - (x3^3 + A*x3 + B))`. -/
theorem affine_add_curve_residual_mul_dx_mod
    (p A B x1 y1 x2 y2 lam x3 y3 : Int)
    (h1 : OnCurveMod p A B x1 y1)
    (h2 : OnCurveMod p A B x2 y2)
    (hlam : ModEq p (lam * (x2 - x1)) (y2 - y1))
    (hx3 : ModEq p x3 (lam * lam - x1 - x2))
    (hy3 : ModEq p y3 (lam * (x1 - x3) - y1)) :
    p ∣ (x2 - x1) * (y3 * y3 - (x3 * x3 * x3 + A * x3 + B)) := by
  rcases h1 with ⟨k1, hk1⟩
  rcases h2 with ⟨k2, hk2⟩
  rcases hlam with ⟨kl, hkl⟩
  rcases hx3 with ⟨kx, hkx⟩
  rcases hy3 with ⟨ky, hky⟩
  let x3' := lam * lam - x1 - x2
  let y3' := lam * (x1 - x3') - y1
  have hx3_eq : x3 = x3' + p * kx := by
    change x3 - x3' = p * kx at hkx
    omega
  have hy3_eq : y3 = y3' + p * (ky - lam * kx) := by
    have hdiff : y3 - y3' = (y3 - (lam * (x1 - x3) - y1)) - lam * (x3 - x3') := by
      dsimp only [y3']
      grind
    change x3 - x3' = p * kx at hkx
    change y3 - (lam * (x1 - x3) - y1) = p * ky at hky
    have hstep : y3 - y3' = p * (ky - lam * kx) := by
      rw [hdiff, hky, hkx]
      grind
    omega
  have hshift :
      p ∣ ((y3 * y3 - (x3 * x3 * x3 + A * x3 + B)) -
           (y3' * y3' - (x3' * x3' * x3' + A * x3' + B))) := by
    refine ⟨(ky - lam * kx) * (2 * y3' + p * (ky - lam * kx)) -
            kx * (3 * x3' * x3' + 3 * x3' * (p * kx) + (p * kx) * (p * kx) + A), ?_⟩
    rw [hx3_eq, hy3_eq]
    grind
  have hbase : p ∣ (x2 - x1) * (y3' * y3' - (x3' * x3' * x3' + A * x3' + B)) := by
    have hdecomp := affine_add_residual_decomp A B x1 y1 x2 y2 lam
    dsimp only at hdecomp
    refine ⟨(x2 - x1) * k1 + (x1 - x3') * (k1 - k2 - kl * (2 * y2 + p * kl)), ?_⟩
    change (x2 - x1) * (y3' * y3' - (x3' * x3' * x3' + A * x3' + B)) = _
    rw [hdecomp, hk1, hk2, hkl]
    grind
  rcases hshift with ⟨ks, hks⟩
  rcases hbase with ⟨kb, hkb⟩
  refine ⟨(x2 - x1) * ks + kb, ?_⟩
  have hcombine :
      (x2 - x1) * (y3 * y3 - (x3 * x3 * x3 + A * x3 + B)) =
        (x2 - x1) * ((y3 * y3 - (x3 * x3 * x3 + A * x3 + B)) -
                     (y3' * y3' - (x3' * x3' * x3' + A * x3' + B))) +
        (x2 - x1) * (y3' * y3' - (x3' * x3' * x3' + A * x3' + B)) := by
    grind
  rw [hcombine, hks, hkb]
  grind

/-- Main theorem modulo a prime (any `p` with the prime divisibility property):
    if `(x1, y1)` and `(x2, y2)` lie on `y^2 ≡ x^3 + A*x + B (mod p)` with
    `¬ (p ∣ (x2 - x1))`, and `(lam, x3, y3)` satisfy the affine addition
    congruences modulo `p`, then `(x3, y3)` lies on the curve modulo `p`. -/
theorem affine_add_on_curve_mod_prime
    (p A B x1 y1 x2 y2 lam x3 y3 : Int)
    (hprime : ∀ u v : Int, p ∣ u * v → p ∣ u ∨ p ∣ v)
    (h1 : OnCurveMod p A B x1 y1)
    (h2 : OnCurveMod p A B x2 y2)
    (hne : ¬ p ∣ (x2 - x1))
    (hlam : ModEq p (lam * (x2 - x1)) (y2 - y1))
    (hx3 : ModEq p x3 (lam * lam - x1 - x2))
    (hy3 : ModEq p y3 (lam * (x1 - x3) - y1)) :
    OnCurveMod p A B x3 y3 := by
  have hdiv := affine_add_curve_residual_mul_dx_mod p A B x1 y1 x2 y2 lam x3 y3 h1 h2 hlam hx3 hy3
  rcases hprime _ _ hdiv with h0 | h0
  · exact absurd h0 hne
  · exact h0

#print axioms affine_add_on_curve_int
#print axioms affine_add_on_curve_mod_prime

end KFirstCnf
