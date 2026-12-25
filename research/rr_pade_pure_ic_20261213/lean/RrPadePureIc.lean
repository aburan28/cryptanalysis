import Lean

/-!
# Formal Algebraic Foundations of `RR-Padé` (`m = 2`, `m = 3`) and `EQ-SBM` Pure Index Calculus

Machine-checked in core Lean 4 (`leanprover/lean4:v4.35.0-rc4`, `Lean.Grind` commutative-ring and
field classes) with zero `sorry` and zero custom axioms (`propext`, `Classical.choice`, `Quot.sound`
only). As with sibling corpus modules `PrimeM3PencilRatchet.lean` and `PrimeM4Ratchet.lean`,
`lakefile.toml` retains the repository's mandatory `mathlib` revision pin
(`021c46bdd042f67b538b9f9871d556a93713a9a9`) enforced by `tools/lean/registered-mathlib-sources-20261117.json`,
while importing only `Lean` so native corpus and `AuditHeckeAxioms` verification compile directly
with zero `Pi` typeclass instance shadowing:

1. Elliptic Padé norm zero-parasitic-root identities (direct substitution `A_0(ξ) = B_0(ξ) U(ξ)`
   over any commutative ring, finite-chart Padé-determinant clearing `A_0(ξ) V(ξ) - B_0(ξ) U(ξ) = 0`
   with `V(ξ) ≠ 0` over any field, and boundary power-factor stripping `u ≠ 0 → u^k * g = 0 → g = 0`).
2. `m = 2` (`RR-Padé-4B`) shifted secant norm factorization
   `(-y_R + λ z)^2 - ((z + x_R)^3 + a(z + x_R) + b) = -z * N_λ(z)`,
   quadratic Horner step invariance, same-sign `(++, --)` distinct-root equivalence,
   4-branch Padé-Vieta mixed-sign `(+- / -+)` eliminant identities (`M_1(λ) = 0 ∧ M_0(λ) = 0`),
   and degree-4 tangent double discriminant equivalence.
3. `m = 3` (`RR-Padé-S4`) shifted parabola norm factorization
   `(-y_R u + s z + z^2)^2 - u^2 ((z + x_R)^3 + a(z + x_R) + b) = z * N_{s, u}(z)`
   and exact `(2, 1)`-weighted exponent inequalities for reduction step invariance and
   `(B - 3, B - 1, B - 2)` remainder weight bounds.
4. `EQ-SBM` étale product-of-fields (`ι → F`) pointwise nilpotent-freeness and unconditional
   principal-ideal square radicality (`(∃ y, piSq f = piMul q y) ↔ (∃ z, f = piMul q z)`).
-/

namespace RrPadePureIc

/-- Pointwise multiplication on `ι → R` without registering a local `Mul` instance that could
    shadow Mathlib's `Pi.instMul`. -/
def piMul {ι R : Type} [Mul R] (a b : ι → R) : ι → R := fun i => a i * b i

/-- Pointwise zero on `ι → R` without shadowing `Pi.instZero`. -/
def piZero {ι R : Type} [Zero R] : ι → R := fun _ => 0

/-- Pointwise square on `ι → R` without shadowing `Pi.instPow`. -/
def piSq {ι R : Type} [Mul R] (a : ι → R) : ι → R := fun i => a i * a i

/-- Theorem 1a: Elliptic Padé norm zero-parasitic-root lemma over any commutative ring `K`.
    Whenever `A_0(ξ) = B_0(ξ) * U(ξ)` and `U(ξ)^2 = ξ^3 + a*ξ + b`, the elliptic norm
    `A_0(ξ)^2 - (ξ^3 + a*ξ + b) * B_0(ξ)^2` vanishes identically. -/
theorem elliptic_pade_norm_zero_parasitic {K : Type} [Lean.Grind.CommRing K]
    (a0 b0 u xi a b : K)
    (hpade : a0 = b0 * u)
    (hcurve : u ^ 2 = xi ^ 3 + a * xi + b) :
    a0 ^ 2 - (xi ^ 3 + a * xi + b) * b0 ^ 2 = 0 := by
  grind

/-- Theorem 1b: Finite-chart (`V(ξ) ≠ 0`) Padé determinant zero-parasitic-root lemma over any field `K`.
    If `V(ξ) ≠ 0`, `A_0(ξ)*V(ξ) - B_0(ξ)*U(ξ) = 0`, and `U(ξ)^2 - (ξ^3 + a*ξ + b)*V(ξ)^2 = 0`,
    then `A_0(ξ)^2 - (ξ^3 + a*ξ + b)*B_0(ξ)^2 = 0`, forcing `ξ` into the factor-base abscissa set. -/
theorem elliptic_pade_determinant_norm_annihilation {K : Type} [Lean.Grind.Field K]
    (a0 b0 u v xi a b : K)
    (hv : v ≠ 0)
    (hdet : a0 * v - b0 * u = 0)
    (hwnorm : u ^ 2 - (xi ^ 3 + a * xi + b) * v ^ 2 = 0) :
    a0 ^ 2 - (xi ^ 3 + a * xi + b) * b0 ^ 2 = 0 := by
  have hv2 : v ^ 2 ≠ 0 := by grind
  have hid :
      v ^ 2 * (a0 ^ 2 - (xi ^ 3 + a * xi + b) * b0 ^ 2) =
        (a0 * v - b0 * u) * (a0 * v + b0 * u) +
          b0 ^ 2 * (u ^ 2 - (xi ^ 3 + a * xi + b) * v ^ 2) := by
    grind
  have hz : v ^ 2 * (a0 ^ 2 - (xi ^ 3 + a * xi + b) * b0 ^ 2) = 0 := by grind
  grind

/-- Theorem 1c: Projective chart-boundary power-factor stripping over any field `K`.
    Stripping trivial chart-infinity powers `u^k` (`u = 1/w_2` at `m = 3` or `v_0` at `m ≥ 4`)
    preserves every finite-chart solution `u ≠ 0` and introduces zero nonzero parasitic roots. -/
theorem chart_boundary_power_stripping {K : Type} [Lean.Grind.Field K]
    (u g : K) (k : Nat)
    (hu : u ≠ 0) :
    u ^ k * g = 0 ↔ g = 0 := by
  induction k with
  | zero =>
    have h0 : u ^ 0 = (1 : K) := by grind
    rw [h0]
    grind
  | succ n ih =>
    have hsucc : u ^ (n + 1) * g = u * (u ^ n * g) := by grind
    rw [hsucc]
    constructor
    · intro hprod
      have hsub : u ^ n * g = 0 := by grind
      exact ih.mp hsub
    · intro hg
      have hsub : u ^ n * g = 0 := ih.mpr hg
      rw [hsub]
      grind

/-- Theorem 2a: `m = 2` shifted secant norm factorization around `(x_R, y_R)` on `E`:
    when `y_R^2 = x_R^3 + a*x_R + b`, substituting `x = z + x_R` and `y = -y_R + λ*z` gives
    `(-y_R + λ*z)^2 - ((z + x_R)^3 + a*(z + x_R) + b) = -z * (z^2 + (3*x_R - λ^2)*z + (3*x_R^2 + a + 2*y_R*λ))`. -/
theorem m2_shifted_secant_norm_factorization {K : Type} [Lean.Grind.CommRing K]
    (xR yR a b lam z : K)
    (hcurve : yR ^ 2 = xR ^ 3 + a * xR + b) :
    (-yR + lam * z) ^ 2 - ((z + xR) ^ 3 + a * (z + xR) + b) =
      -z * (z ^ 2 + (3 * xR - lam ^ 2) * z + (3 * xR ^ 2 + a + 2 * yR * lam)) := by
  grind

/-- Theorem 2b: Exact Horner reduction step modulo `N_λ(z) = z^2 + c_1*z + c_0`. -/
theorem m2_horner_step_mod_shifted_norm {K : Type} [Lean.Grind.CommRing K]
    (r1 r0 ck c1 c0 z : K) :
    (r1 * z + r0) * z + ck =
      r1 * (z ^ 2 + c1 * z + c0) + ((r0 - r1 * c1) * z + (ck - r1 * c0)) := by
  grind

/-- Theorem 2c: Same-sign `(++, --)` branch univariate collapse over any field `K`:
    for distinct shifted roots `z_1 ≠ z_2`, `(a_1 - ε*b_1)*z + (a_0 - ε*b_0)` vanishes at both
    `z_1` and `z_2` iff `a_1 - ε*b_1 = 0 ∧ a_0 - ε*b_0 = 0`. -/
theorem m2_same_sign_branch_iff {K : Type} [Lean.Grind.Field K]
    (a1 a0 b1 b0 eps z1 z2 : K)
    (hneq : z1 ≠ z2) :
    ((a1 - eps * b1) * z1 + (a0 - eps * b0) = 0 ∧
     (a1 - eps * b1) * z2 + (a0 - eps * b0) = 0) ↔
    (a1 - eps * b1 = 0 ∧ a0 - eps * b0 = 0) := by
  constructor
  · intro ⟨h1, h2⟩
    have hsub : (a1 - eps * b1) * (z1 - z2) = 0 := by grind
    have hsl : a1 - eps * b1 = 0 := by grind
    exact ⟨hsl, by grind⟩
  · intro ⟨hsl, hct⟩
    grind

/-- Theorem 2d: 4-branch Padé-Vieta mixed-sign `(+- / -+)` eliminant identities:
    over any commutative ring `K`, whenever `(a_1 - b_1)*z_1 + (a_0 - b_0) = 0`,
    `(a_1 + b_1)*z_2 + (a_0 + b_0) = 0`, `z_1 + z_2 = -c_1`, and `z_1 * z_2 = c_0`,
    both mixed-sign univariate eliminants `M_1(λ)` and `M_0(λ)` vanish identically. -/
theorem m2_four_branch_mixed_sign_eliminant_identities {K : Type} [Lean.Grind.CommRing K]
    (a1 a0 b1 b0 z1 z2 c1 c0 : K)
    (hz1 : (a1 - b1) * z1 + (a0 - b0) = 0)
    (hz2 : (a1 + b1) * z2 + (a0 + b0) = 0)
    (hsum : z1 + z2 = -c1)
    (hprod : z1 * z2 = c0) :
    2 * (a1 * a0 - b1 * b0) - c1 * (a1 ^ 2 - b1 ^ 2) = 0 ∧
    (a0 ^ 2 - b0 ^ 2) - c0 * (a1 ^ 2 - b1 ^ 2) = 0 := by
  grind

/-- Theorem 2e: Degree-4 tangent double (`[±2]P_i = R`) discriminant characterization:
    when `2` is regular in `K` and `z_1 + z_1 = -c_1`, `z_1 * z_1 = c_0` iff `c_1^2 - 4*c_0 = 0`. -/
theorem m2_tangent_double_discriminant_iff {K : Type} [Lean.Grind.CommRing K]
    (z1 c1 c0 : K)
    (htwo : ∀ w : K, 2 * w = 0 → w = 0)
    (hsum : z1 + z1 = -c1) :
    z1 * z1 = c0 ↔ c1 ^ 2 - 4 * c0 = 0 := by
  have hid : c1 ^ 2 - 4 * c0 = 2 * (2 * (z1 * z1 - c0)) := by grind
  constructor
  · intro hprod
    grind
  · intro hdisc
    have h1 : 2 * (z1 * z1 - c0) = 0 := htwo _ (by grind)
    have h2 : z1 * z1 - c0 = 0 := htwo _ h1
    have hzc : z1 * z1 = (z1 * z1 - c0) + c0 := by grind
    rw [h2] at hzc
    have hc0 : (0 : K) + c0 = c0 := by grind
    exact hzc.trans hc0

/-- Theorem 3a: `m = 3` (`RR-Padé-S4`) shifted parabola norm factorization:
    when `y_R^2 = x_R^3 + a*x_R + b`, substituting `x = z + x_R` and `u*y = -y_R*u + s*z + z^2`
    factors out the trivial root `z = 0` cleanly to give the monic cubic shifted norm `N_{s, u}(z)`. -/
theorem m3_shifted_parabola_norm_factorization {K : Type} [Lean.Grind.CommRing K]
    (xR yR a b s u z : K)
    (hcurve : yR ^ 2 = xR ^ 3 + a * xR + b) :
    (-yR * u + s * z + z ^ 2) ^ 2 - u ^ 2 * ((z + xR) ^ 3 + a * (z + xR) + b) =
      z * (z ^ 3 + (2 * s - u ^ 2) * z ^ 2 +
        (s ^ 2 - 2 * yR * u - 3 * xR * u ^ 2) * z -
        (2 * yR * s * u + (3 * xR ^ 2 + a) * u ^ 2)) := by
  grind

/-- Theorem 3b: Exponent-level `(2, 1)`-weighted step degree invariance (`wt(z) = 2, wt(s) = 2, wt(u) = 1`):
    reducing `s^i * u^j * z^k` (`k ≥ 3`) via `z^3 -> -(2*s - u^2)*z^2 - (s^2 - 2*y_R*u - 3*x_R*u^2)*z
    + (2*y_R*s*u + (3*x_R^2 + a)*u^2)` produces 7 monomials `(i', j', k')` all satisfying
    `2*i' + j' + 2*k' ≤ 2*i + j + 2*k` (and dropping total weight by at least `3` on the `z^{k-3}` terms). -/
theorem m3_weighted_step_degree_invariance
    (i j k : Nat) (hk : 3 ≤ k) :
    2 * (i + 1) + j + 2 * (k - 1) ≤ 2 * i + j + 2 * k ∧
    2 * i + (j + 2) + 2 * (k - 1) ≤ 2 * i + j + 2 * k ∧
    2 * (i + 2) + j + 2 * (k - 2) ≤ 2 * i + j + 2 * k ∧
    2 * i + (j + 1) + 2 * (k - 2) ≤ 2 * i + j + 2 * k ∧
    2 * i + (j + 2) + 2 * (k - 2) ≤ 2 * i + j + 2 * k ∧
    2 * (i + 1) + (j + 1) + 2 * (k - 3) + 3 ≤ 2 * i + j + 2 * k ∧
    2 * i + (j + 2) + 2 * (k - 3) + 4 ≤ 2 * i + j + 2 * k := by
  omega

/-- Theorem 3c: Exponent-level `(B - 3, B - 1, B - 2)` `(2, 1)`-weighted remainder bounds and `deg_s ≤ (B - 1)/2`
    for `R_2(s, u), R_1(s, u), R_0(s, u)` starting from `wt_{(2, 1, 2)}(P_{s, u}(z)) ≤ B + 1` (`B ≥ 4`). -/
theorem m3_weighted_remainder_degree_bounds
    (B i2 j2 i1 j1 i0 j0 i3 j3 : Nat)
    (hB : 4 ≤ B)
    (hr2 : 2 * i2 + j2 + 2 * 2 ≤ B + 1)
    (hr1 : 2 * i1 + j1 + 2 * 1 ≤ B + 1)
    (hr0 : 2 * i0 + j0 ≤ 1 ∨ (2 * i3 + j3 + 2 * 3 ≤ B + 1 ∧ 2 * i0 + j0 ≤ 2 * i3 + j3 + 3)) :
    (2 * i2 + j2 ≤ B - 3 ∧ i2 ≤ (B - 1) / 2) ∧
    (2 * i1 + j1 ≤ B - 1 ∧ i1 ≤ (B - 1) / 2) ∧
    (2 * i0 + j0 ≤ B - 2 ∧ i0 ≤ (B - 1) / 2) := by
  omega

/-- Theorem 4a (`EQ-SBM`): Étale product-of-fields ideal radicality / nilpotent-freeness in `ι → F`
    over any field `F`: `piSq (piMul q x) = piZero → piMul q x = piZero`. -/
theorem eq_sbm_etale_nilpotent_zero {ι F : Type} [Lean.Grind.Field F]
    (q x : ι → F)
    (h : piSq (piMul q x) = piZero) :
    piMul q x = piZero := by
  funext i
  have hi : (q i * x i) * (q i * x i) = 0 := congrFun h i
  show q i * x i = 0
  grind

/-- Theorem 4b (`EQ-SBM`): Unconditional radicality of every principal ideal `(q)` in the split étale
    multiset quotient `ι → F` (`F_p[e_1, ..., e_m]/I_grid(D) ≅ F_p^N`):
    `f^2 ∈ (q)` holds if and only if `f ∈ (q)`. -/
theorem eq_sbm_etale_square_radical {ι F : Type} [Lean.Grind.Field F]
    (q f : ι → F) :
    (∃ y : ι → F, piSq f = piMul q y) ↔ (∃ z : ι → F, f = piMul q z) := by
  open Classical in
  constructor
  · rintro ⟨y, hy⟩
    refine ⟨fun i => if q i = 0 then 0 else f i / q i, ?_⟩
    funext i
    have hpt : f i * f i = q i * y i := congrFun hy i
    by_cases hqi : q i = 0
    · have hfi : f i = 0 := by grind
      show f i = q i * (if q i = 0 then 0 else f i / q i)
      simp only [hqi, ↓reduceIte]
      grind
    · show f i = q i * (if q i = 0 then 0 else f i / q i)
      simp only [hqi, ↓reduceIte]
      grind
  · rintro ⟨z, rfl⟩
    refine ⟨fun i => q i * (z i * z i), ?_⟩
    funext i
    show (q i * z i) * (q i * z i) = q i * (q i * (z i * z i))
    grind

#print axioms elliptic_pade_norm_zero_parasitic
#print axioms elliptic_pade_determinant_norm_annihilation
#print axioms chart_boundary_power_stripping
#print axioms m2_shifted_secant_norm_factorization
#print axioms m2_horner_step_mod_shifted_norm
#print axioms m2_same_sign_branch_iff
#print axioms m2_four_branch_mixed_sign_eliminant_identities
#print axioms m2_tangent_double_discriminant_iff
#print axioms m3_shifted_parabola_norm_factorization
#print axioms m3_weighted_step_degree_invariance
#print axioms m3_weighted_remainder_degree_bounds
#print axioms eq_sbm_etale_nilpotent_zero
#print axioms eq_sbm_etale_square_radical

end RrPadePureIc
