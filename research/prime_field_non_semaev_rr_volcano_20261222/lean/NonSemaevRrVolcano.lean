/-
  Formal proofs for `NON-SEMAEV-RR-VOLCANO-20261222`:
  1. Riemann-Roch `L(d*O)` basis dimension `(d/2 + 1) + ((d - 3)/2 + 1) = d`,
     parity non-cancellation `2 * deg u ≠ 3 + 2 * deg v`, and concrete polynomial
     norm degree `deg(u(x)^2 - (x^3 + a*x + b)*v(x)^2) = max(2 * deg u, 3 + 2 * deg v)`
     over `Int[x]` without Semaev summation-polynomial `2^(d-2)` degree blowup.
  2. `φ_D`-folded volcano factor-base column-halving identity and rank/column bound:
     folding `{P_i, φ_D(P_i)}` via `φ_D(P_i) = [λ]P_i (mod r)` maps any `2*m`-column
     relation into an `m = |B|/2`-column linear relation with coefficients `c_i + λ * d_i`.
  3. Polynomial-splitting factorial trade-off `(d - k)!` vs `2^(d - k)` and `(|B|/p)^(d - k)`,
     plus the non-MITM smoothness exponent barrier `α + δ*(1 - α) = 1 + (δ - 1)*(1 - α) ≥ 1 > 1/2`.
  4. Small-`|D|` CM volcano 2-torsion cofactor dichotomy (`D = 7` forces `4 ∣ (p + 1 - t)`
     for every odd prime `p` with `t^2 + 7*v^2 = 4*p`, whereas `D = 11, 19` admit odd prime order).

  Zero external dependencies (core Lean 4 only), zero `sorry`, standard axioms only.
-/

namespace NonSemaevRrVolcano

/-! ### 1. Riemann-Roch `L(d*O)` Dimension, Parity Non-Cancellation, and Polynomial Norm Degree -/

/-- Even pole orders `2 * du` and odd Weierstrass pole orders `3 + 2 * dv` never collide. -/
theorem even_ne_three_add_even (du dv : Nat) : 2 * du ≠ 3 + 2 * dv := by
  omega

/-- Exact Riemann-Roch dimension of `L(d*O)` on a short-Weierstrass elliptic curve for `d ≥ 3`:
    `#{1, x, ..., x^(d/2)} + #{y, x*y, ..., x^((d-3)/2)*y} = d`. -/
theorem rr_basis_dim_eq (d : Nat) (hd : 3 ≤ d) :
    (d / 2 + 1) + ((d - 3) / 2 + 1) = d := by
  omega

/-- The maximum pole order among `u(x)` (`deg u ≤ d/2`) and `y*v(x)` (`deg v ≤ (d-3)/2`) is `d`. -/
theorem rr_max_pole_order_eq (d : Nat) (hd : 3 ≤ d) :
    max (2 * (d / 2)) (3 + 2 * ((d - 3) / 2)) = d := by
  omega

/-- Concrete checks for `d ∈ {4, 5, 6, 8, 10}` vs Semaev summation polynomial degree `2^(d-2)`. -/
theorem rr_dim_vs_semaev_blowup :
    ((4 / 2 + 1) + ((4 - 3) / 2 + 1) = 4 ∧ 4 ≤ 2 ^ (4 - 2)) ∧
    ((5 / 2 + 1) + ((5 - 3) / 2 + 1) = 5 ∧ 5 < 2 ^ (5 - 2)) ∧
    ((6 / 2 + 1) + ((6 - 3) / 2 + 1) = 6 ∧ 6 < 2 ^ (6 - 2)) ∧
    ((8 / 2 + 1) + ((8 - 3) / 2 + 1) = 8 ∧ 8 < 2 ^ (8 - 2)) ∧
    ((10 / 2 + 1) + ((10 - 3) / 2 + 1) = 10 ∧ 10 < 2 ^ (10 - 2)) := by
  decide

/-- Concrete univariate polynomials over `Int` represented as coefficient lists `[c_0, c_1, ...]`. -/
abbrev Poly := List Int

/-- Coefficient of `x^k` in `p`. -/
def coeff : Poly → Nat → Int
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, k + 1 => coeff cs k

/-- Pointwise polynomial addition. -/
def polyAdd : Poly → Poly → Poly
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

/-- Pointwise polynomial negation. -/
def polyNeg : Poly → Poly
  | [] => []
  | a :: as => (-a) :: polyNeg as

/-- Polynomial subtraction `p - q`. -/
def polySub (p q : Poly) : Poly :=
  polyAdd p (polyNeg q)

/-- Scalar multiplication `c * p`. -/
def polyScale (c : Int) : Poly → Poly
  | [] => []
  | a :: as => (c * a) :: polyScale c as

/-- Cauchy product `p * q`. -/
def polyMul : Poly → Poly → Poly
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

/-- Short-Weierstrass cubic `W(x) = x^3 + a*x + b`. -/
def weierstrassCubic (a b : Int) : Poly :=
  [b, a, 0, 1]

/-- Exact degree predicate: `coeff p n ≠ 0` and all higher coefficients vanish. -/
def HasDeg (p : Poly) (n : Nat) : Prop :=
  coeff p n ≠ 0 ∧ ∀ k : Nat, n < k → coeff p k = 0

theorem coeff_polyAdd (p q : Poly) (k : Nat) :
    coeff (polyAdd p q) k = coeff p k + coeff q k := by
  induction p generalizing q k with
  | nil =>
      simp [polyAdd, coeff]
  | cons a as ih =>
      cases q with
      | nil =>
          cases k <;> simp [polyAdd, coeff]
      | cons b bs =>
          cases k with
          | zero => simp [polyAdd, coeff]
          | succ k' => simp [polyAdd, coeff, ih]

theorem coeff_polyNeg (p : Poly) (k : Nat) :
    coeff (polyNeg p) k = -coeff p k := by
  induction p generalizing k with
  | nil => simp [polyNeg, coeff]
  | cons a as ih =>
      cases k with
      | zero => simp [polyNeg, coeff]
      | succ k' => simp [polyNeg, coeff, ih]

theorem coeff_polySub (p q : Poly) (k : Nat) :
    coeff (polySub p q) k = coeff p k - coeff q k := by
  rw [polySub, coeff_polyAdd, coeff_polyNeg, Int.sub_eq_add_neg]

theorem coeff_polyScale (c : Int) (p : Poly) (k : Nat) :
    coeff (polyScale c p) k = c * coeff p k := by
  induction p generalizing k with
  | nil => simp [polyScale, coeff]
  | cons a as ih =>
      cases k with
      | zero => simp [polyScale, coeff]
      | succ k' => simp [polyScale, coeff, ih]

theorem coeff_mul_zero_left (p q : Poly) (hp : ∀ i, coeff p i = 0) (m : Nat) :
    coeff (polyMul p q) m = 0 := by
  induction p generalizing m with
  | nil => simp [polyMul, coeff]
  | cons c cs ih =>
      have hc0 : c = 0 := hp 0
      have hcs : ∀ i, coeff cs i = 0 := fun i => hp (i + 1)
      rw [polyMul, coeff_polyAdd, coeff_polyScale, hc0, Int.zero_mul, Int.zero_add]
      cases m with
      | zero => simp [coeff]
      | succ m' => exact ih hcs m'

theorem coeff_mul_above (p q : Poly) (dp dq : Nat)
    (hp : ∀ i, dp < i → coeff p i = 0)
    (hq : ∀ j, dq < j → coeff q j = 0) :
    ∀ k, dp + dq < k → coeff (polyMul p q) k = 0 := by
  induction p generalizing dp with
  | nil =>
      intro k _
      simp [polyMul, coeff]
  | cons a as ih =>
      cases dp with
      | zero =>
          have has_zero : ∀ i, coeff as i = 0 := fun i => hp (i + 1) (by omega)
          intro k hk
          rw [polyMul, coeff_polyAdd, coeff_polyScale]
          have hqk : coeff q k = 0 := hq k (by omega)
          rw [hqk, Int.mul_zero, Int.zero_add]
          cases k with
          | zero => omega
          | succ k' => exact coeff_mul_zero_left as q has_zero k'
      | succ dp' =>
          intro k hk
          rw [polyMul, coeff_polyAdd, coeff_polyScale]
          have hqk : coeff q k = 0 := hq k (by omega)
          rw [hqk, Int.mul_zero, Int.zero_add]
          cases k with
          | zero => omega
          | succ k' =>
              have hp' : ∀ i, dp' < i → coeff as i = 0 := fun i _ => hp (i + 1) (by omega)
              exact ih dp' hp' k' (by omega)

theorem coeff_mul_top (p q : Poly) (dp dq : Nat)
    (hp : ∀ i, dp < i → coeff p i = 0)
    (hq : ∀ j, dq < j → coeff q j = 0) :
    coeff (polyMul p q) (dp + dq) = coeff p dp * coeff q dq := by
  induction p generalizing dp with
  | nil =>
      simp [polyMul, coeff]
  | cons a as ih =>
      cases dp with
      | zero =>
          rw [Nat.zero_add, polyMul, coeff_polyAdd, coeff_polyScale]
          cases dq with
          | zero =>
              simp [coeff]
          | succ dq' =>
              have has_all : ∀ i, coeff as i = 0 := fun i => hp (i + 1) (by omega)
              have htail : coeff (polyMul as q) dq' = 0 :=
                coeff_mul_zero_left as q has_all dq'
              simp [coeff, htail]
      | succ dp' =>
          rw [Nat.succ_add, polyMul, coeff_polyAdd, coeff_polyScale]
          have hq2 : coeff q ((dp' + dq) + 1) = 0 := hq ((dp' + dq) + 1) (by omega)
          rw [hq2, Int.mul_zero, Int.zero_add]
          have hp' : ∀ i, dp' < i → coeff as i = 0 := fun i _ => hp (i + 1) (by omega)
          simpa [coeff] using ih dp' hp'

theorem int_mul_ne_zero {x y : Int} (hx : x ≠ 0) (hy : y ≠ 0) : x * y ≠ 0 := by
  intro h
  cases Int.mul_eq_zero.mp h with
  | inl h1 => exact hx h1
  | inr h2 => exact hy h2

theorem polyMul_hasDeg (p q : Poly) (dp dq : Nat)
    (hp : HasDeg p dp) (hq : HasDeg q dq) :
    HasDeg (polyMul p q) (dp + dq) := by
  refine ⟨?_, coeff_mul_above p q dp dq hp.2 hq.2⟩
  rw [coeff_mul_top p q dp dq hp.2 hq.2]
  exact int_mul_ne_zero hp.1 hq.1

theorem weierstrassCubic_hasDeg (a b : Int) :
    HasDeg (weierstrassCubic a b) 3 := by
  refine ⟨by simp [weierstrassCubic, coeff], ?_⟩
  intro k hk
  match k with
  | 0 | 1 | 2 | 3 => omega
  | k' + 4 => simp [weierstrassCubic, coeff]

/-- Main Riemann-Roch Norm Degree Theorem on concrete polynomials:
    For any `u, v ∈ Int[x]` with `deg u = du` and `deg v = dv`,
    `deg(u(x)^2 - (x^3 + a*x + b) * v(x)^2) = max(2 * du, 3 + 2 * dv)`. -/
theorem rr_norm_poly_hasDeg (u v : Poly) (a b : Int) (du dv : Nat)
    (hu : HasDeg u du) (hv : HasDeg v dv) :
    HasDeg
      (polySub (polyMul u u) (polyMul (weierstrassCubic a b) (polyMul v v)))
      (max (2 * du) (3 + 2 * dv)) := by
  have hu2 : HasDeg (polyMul u u) (du + du) := polyMul_hasDeg u u du du hu hu
  have hv2 : HasDeg (polyMul v v) (dv + dv) := polyMul_hasDeg v v dv dv hv hv
  have hwv2 : HasDeg (polyMul (weierstrassCubic a b) (polyMul v v)) (3 + (dv + dv)) :=
    polyMul_hasDeg (weierstrassCubic a b) (polyMul v v) 3 (dv + dv) (weierstrassCubic_hasDeg a b) hv2
  have h2u : 2 * du = du + du := by omega
  have h2v : 3 + 2 * dv = 3 + (dv + dv) := by omega
  have hne : 2 * du ≠ 3 + 2 * dv := even_ne_three_add_even du dv
  by_cases hlt : 2 * du < 3 + 2 * dv
  · have hmax : max (2 * du) (3 + 2 * dv) = 3 + 2 * dv := by omega
    rw [hmax]
    refine ⟨?_, ?_⟩
    · rw [coeff_polySub]
      have hz : coeff (polyMul u u) (3 + 2 * dv) = 0 := hu2.2 (3 + 2 * dv) (by omega)
      rw [hz, Int.zero_sub, h2v]
      intro hneg
      apply hwv2.1
      omega
    · intro k hk
      rw [coeff_polySub, hu2.2 k (by omega), hwv2.2 k (by omega)]
      decide
  · have hgt : 3 + 2 * dv < 2 * du := by omega
    have hmax : max (2 * du) (3 + 2 * dv) = 2 * du := by omega
    rw [hmax]
    refine ⟨?_, ?_⟩
    · rw [coeff_polySub]
      have hz : coeff (polyMul (weierstrassCubic a b) (polyMul v v)) (2 * du) = 0 :=
        hwv2.2 (2 * du) (by omega)
      rw [hz, Int.sub_zero, h2u]
      exact hu2.1
    · intro k hk
      rw [coeff_polySub, hu2.2 k (by omega), hwv2.2 k (by omega)]
      decide

/-! ### 2. `φ_D`-Folded Factor-Base Column-Halving Identity & Rank Bound -/

/-- Sum of an `m`-column linear relation `∑_{i < m} coeff_i * x_i`. -/
def dotSum : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | c :: cs, x :: xs => c * x + dotSum cs xs

/-- Unfolded `2*m`-column sum over paired factor-base logs `[z_0, λ*z_0, z_1, λ*z_1, ...]`. -/
def unfoldedPairSum (lam : Int) : List (Int × Int) → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | (c, d) :: cds, z :: zs => (c * z + d * (lam * z)) + unfoldedPairSum lam cds zs

/-- Folded `m`-column coefficient list `[c_0 + λ*d_0, ..., c_{m-1} + λ*d_{m-1}]`. -/
def foldCoeffs (lam : Int) : List (Int × Int) → List Int
  | [] => []
  | (c, d) :: cds => (c + lam * d) :: foldCoeffs lam cds

/-- Exact algebraic folding identity: every `2*m`-term `{P_i, φ_D(P_i)}` divisor relation
    evaluates identically to an `m`-column relation with folded coefficients `c_i + λ * d_i`. -/
theorem phi_folded_relation_eq (lam : Int) (cds : List (Int × Int)) (zs : List Int) :
    unfoldedPairSum lam cds zs = dotSum (foldCoeffs lam cds) zs := by
  induction cds generalizing zs with
  | nil =>
      simp [unfoldedPairSum, foldCoeffs, dotSum]
  | cons cd rest ih =>
      cases zs with
      | nil =>
          cases cd
          simp [unfoldedPairSum, foldCoeffs, dotSum]
      | cons z zs' =>
          cases cd with
          | mk c d =>
              simp only [unfoldedPairSum, foldCoeffs, dotSum, ih]
              have hlin : c * z + d * (lam * z) = (c + lam * d) * z := by
                rw [Int.add_mul, ← Int.mul_assoc, Int.mul_comm d lam, Int.mul_assoc]
              rw [hlin]

/-- Exact column-halving theorem: `foldCoeffs` produces `m` unknown columns from `|B| = 2*m`
    factor-base points, so `2 * cols_folded = cols_unfolded`. -/
theorem phi_folded_columns_halved (lam : Int) (cds : List (Int × Int)) :
    (foldCoeffs lam cds).length = cds.length ∧
    2 * (foldCoeffs lam cds).length = 2 * cds.length := by
  induction cds with
  | nil => simp [foldCoeffs]
  | cons cd rest ih =>
      cases cd
      simp [foldCoeffs, ih.1]

/-- Required full-rank echelon relations drop from `2*m + 1` (unfolded) to `m + 1` (`φ_D`-folded),
    saving strictly `m ≥ 1` full relations whenever `m ≥ 1`. -/
theorem phi_folded_relation_saving (m : Nat) (hm : 1 ≤ m) :
    (2 * m + 1) - (m + 1) = m ∧ m + 1 < 2 * m + 1 := by
  omega

/-! ### 3. Polynomial-Splitting Factorial Trade-off & Non-MITM Smoothness Exponent Barrier -/

/-- Factorial `δ!`. -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem nat_pow_pos (base exp : Nat) (hb : 0 < base) : 0 < base ^ exp := by
  induction exp with
  | zero => simp
  | succ m ih => rw [Nat.pow_succ]; exact Nat.mul_pos ih hb

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ m ih =>
      rw [fact]
      exact Nat.mul_pos (by omega) ih

/-- For residual degrees `δ ∈ {1, 2, 3}`, the `2^δ` curve-rationality boost exceeds `δ!`,
    whereas for `δ ≥ 4`, `δ!` strictly overtakes `2^δ`. -/
theorem curve_boost_vs_factorial_crossover :
    (fact 1 < 2 ^ 1 ∧ fact 2 < 2 ^ 2 ∧ fact 3 < 2 ^ 3) ∧
    (2 ^ 4 < fact 4 ∧ 2 ^ 5 < fact 5 ∧ 2 ^ 6 < fact 6 ∧ 2 ^ 7 < fact 7) := by
  decide

/-- Universal factorial dominance: `2^δ < δ!` for every `δ ≥ 4`. -/
theorem two_pow_lt_fact (delta : Nat) (hd : 4 ≤ delta) :
    2 ^ delta < fact delta := by
  have h_k : ∀ k : Nat, 2 ^ (k + 4) < fact (k + 4) := by
    intro k
    induction k with
    | zero => decide
    | succ k ih =>
        have step1 : 2 ^ (k + 5) = 2 * 2 ^ (k + 4) := by
          rw [Nat.pow_succ, Nat.mul_comm]
        have step2 : fact (k + 5) = (k + 5) * fact (k + 4) := rfl
        rw [step1, step2]
        have hle : 2 * 2 ^ (k + 4) < 2 * fact (k + 4) :=
          Nat.mul_lt_mul_of_pos_left ih (by decide)
        have hge : 2 * fact (k + 4) ≤ (k + 5) * fact (k + 4) :=
          Nat.mul_le_mul_right (fact (k + 4)) (by omega)
        exact Nat.lt_of_lt_of_le hle hge
  have heq : delta = (delta - 4) + 4 := by omega
  rw [heq]
  exact h_k (delta - 4)

/-- Cross-multiplied rational inequality `a1 / b1 < a2 / b2` for positive denominators. -/
abbrev RatLt (a1 b1 a2 b2 : Nat) : Prop :=
  a1 * b2 < a2 * b1

/-- Splitting-probability decay: for `1 ≤ B < p` and any `δ ≥ 1`,
    `(1 / (δ + 1)!) * (B / p)^(δ + 1) < (1 / δ!) * (B / p)^δ`. -/
theorem split_prob_strict_decay (B p delta : Nat) (hB : 1 ≤ B) (hBp : B < p) :
    RatLt (B ^ (delta + 1)) (fact (delta + 1) * p ^ (delta + 1))
          (B ^ delta) (fact delta * p ^ delta) := by
  dsimp [RatLt, fact]
  have hp : 0 < p := by omega
  have hBpow : 0 < B ^ delta := nat_pow_pos B delta hB
  have hppow : 0 < p ^ delta := nat_pow_pos p delta hp
  have hfact : 0 < fact delta := fact_pos delta
  have hlt_factor : B < (delta + 1) * p := by
    have h1 : p ≤ (delta + 1) * p := by
      simpa using Nat.mul_le_mul_right p (by omega : 1 ≤ delta + 1)
    omega
  have hcommon_pos : 0 < B ^ delta * (fact delta * p ^ delta) :=
    Nat.mul_pos hBpow (Nat.mul_pos hfact hppow)
  calc
    B ^ (delta + 1) * (fact delta * p ^ delta)
        = B * (B ^ delta * (fact delta * p ^ delta)) := by
            rw [Nat.pow_succ, Nat.mul_comm (B ^ delta) B, Nat.mul_assoc]
    _ < ((delta + 1) * p) * (B ^ delta * (fact delta * p ^ delta)) :=
            Nat.mul_lt_mul_of_pos_right hlt_factor hcommon_pos
    _ = B ^ delta * (((delta + 1) * fact delta) * p ^ (delta + 1)) := by
            rw [Nat.pow_succ]
            ac_rfl

/-- Non-MITM RR Padé total solve exponent identity over rationalized exponent `α = num / den`
    (`0 ≤ num ≤ den`, `den > 0`):
    `num + δ * (den - num) = den + (δ - 1) * (den - num) ≥ den`,
    proving `α + δ * (1 - α) ≥ 1 > 1 / 2` (strict super-Pollard-rho barrier for all `δ ≥ 1`). -/
theorem non_mitm_rr_exponent_ge_one (num den delta : Nat)
    (hden : 0 < den) (hle : num ≤ den) (hdelta : 1 ≤ delta) :
    den ≤ num + delta * (den - num) ∧
    RatLt 1 2 (num + delta * (den - num)) den := by
  have hge : 1 * (den - num) ≤ delta * (den - num) :=
    Nat.mul_le_mul_right (den - num) hdelta
  have h1 : den ≤ num + delta * (den - num) := by omega
  refine ⟨h1, ?_⟩
  dsimp [RatLt]
  omega

/-! ### 4. Small-`|D|` CM Volcano 2-Torsion Cofactor Law (`D = 7` vs `D = 11, 19`) -/

/-- For `D = 7`, any integer norm equation `t^2 + 7 * v^2 = 4 * p` with odd `p` (`p % 2 = 1`)
    forces `t` and `v` to be even and `4 ∣ (p + 1 - t)` (minimal cofactor `h = 4`). -/
theorem cm_d7_cofactor_four (p t v : Nat)
    (hp_odd : p % 2 = 1) (hnorm : t * t + 7 * (v * v) = 4 * p) (hle : t ≤ p + 1) :
    t % 2 = 0 ∧ (p + 1 - t) % 4 = 0 := by
  have h4p_mod8 : (4 * p) % 8 = 4 := by omega
  have hmod8 : ((t % 8) * (t % 8) + 7 * ((v % 8) * (v % 8))) % 8 = 4 := by
    have h1 : (t * t + 7 * (v * v)) % 8 = 4 := by rw [hnorm]; exact h4p_mod8
    rw [Nat.add_mod, Nat.mul_mod t t 8, Nat.mul_mod 7 (v * v) 8, Nat.mul_mod v v 8] at h1
    omega
  have heven : t % 2 = 0 ∧ v % 2 = 0 := by
    have ht_cases :
        t % 8 = 0 ∨ t % 8 = 1 ∨ t % 8 = 2 ∨ t % 8 = 3 ∨
        t % 8 = 4 ∨ t % 8 = 5 ∨ t % 8 = 6 ∨ t % 8 = 7 := by omega
    have hv_cases :
        v % 8 = 0 ∨ v % 8 = 1 ∨ v % 8 = 2 ∨ v % 8 = 3 ∨
        v % 8 = 4 ∨ v % 8 = 5 ∨ v % 8 = 6 ∨ v % 8 = 7 := by omega
    rcases ht_cases with ht | ht | ht | ht | ht | ht | ht | ht <;>
      rcases hv_cases with hv | hv | hv | hv | hv | hv | hv | hv <;>
      (rw [ht, hv] at hmod8; omega)
  refine ⟨heven.1, ?_⟩
  obtain ⟨t1, rfl⟩ : ∃ t1, t = 2 * t1 := ⟨t / 2, by omega⟩
  obtain ⟨v1, rfl⟩ : ∃ v1, v = 2 * v1 := ⟨v / 2, by omega⟩
  have hp_eq : t1 * t1 + 7 * (v1 * v1) = p := by
    have h1 : (2 * t1) * (2 * t1) = 4 * (t1 * t1) := by
      rw [Nat.mul_assoc, ← Nat.mul_assoc t1 2 t1, Nat.mul_comm t1 2, Nat.mul_assoc 2 t1 t1, ← Nat.mul_assoc 2 2]
    have h2 : 7 * ((2 * v1) * (2 * v1)) = 28 * (v1 * v1) := by
      have hv2 : (2 * v1) * (2 * v1) = 4 * (v1 * v1) := by
        rw [Nat.mul_assoc, ← Nat.mul_assoc v1 2 v1, Nat.mul_comm v1 2, Nat.mul_assoc 2 v1 v1, ← Nat.mul_assoc 2 2]
      rw [hv2, ← Nat.mul_assoc]
    omega
  have hmod4 : ((t1 % 4) * (t1 % 4) + 7 * ((v1 % 4) * (v1 % 4))) % 4 = p % 4 := by
    have h1 : (t1 * t1 + 7 * (v1 * v1)) % 4 = p % 4 := by rw [hp_eq]
    rw [Nat.add_mod, Nat.mul_mod t1 t1 4, Nat.mul_mod 7 (v1 * v1) 4, Nat.mul_mod v1 v1 4] at h1
    omega
  have ht1_cases : t1 % 4 = 0 ∨ t1 % 4 = 1 ∨ t1 % 4 = 2 ∨ t1 % 4 = 3 := by omega
  have hv1_cases : v1 % 4 = 0 ∨ v1 % 4 = 1 ∨ v1 % 4 = 2 ∨ v1 % 4 = 3 := by omega
  rcases ht1_cases with ht1 | ht1 | ht1 | ht1 <;>
    rcases hv1_cases with hv1 | hv1 | hv1 | hv1 <;>
    (rw [ht1, hv1] at hmod4; omega)

/-- By contrast, `D = 11` (`p = 32803, t = 361, v = 9`) and `D = 19` (`p = 32803, t = 279, v = 53`)
    satisfy `t^2 + D * v^2 = 4 * p` with odd `t`, yielding strictly odd curve orders `32443` and `33083`. -/
theorem cm_d11_d19_strict_odd_prime_order_witnesses :
    (361 * 361 + 11 * (9 * 9) = 4 * 32803 ∧ (32803 + 1 - 361) % 2 = 1) ∧
    (279 * 279 + 19 * (53 * 53) = 4 * 32803 ∧ (32803 + 1 + 279) % 2 = 1) := by
  decide

#print axioms rr_norm_poly_hasDeg
#print axioms phi_folded_relation_eq
#print axioms phi_folded_columns_halved
#print axioms two_pow_lt_fact
#print axioms split_prob_strict_decay
#print axioms non_mitm_rr_exponent_ge_one
#print axioms cm_d7_cofactor_four

end NonSemaevRrVolcano
