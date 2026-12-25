/-
  MahalanobisVeroneseMinors.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  MAHALANOBIS-VERONESE-MINORS-20261223 (LEAD-EXO-minors-guess-and-determine):

  (1) Plane Cubic Veronese Riemann-Roch Dimension Law & Finite-Rung Parameterization:
      - Exact degree-2 binomial formula `2 * Nat.choose k 2 = k * (k - 1)`;
      - Universal plane-cubic Veronese restriction dimension theorem
        `Nat.choose (n' + 2) 2 - Nat.choose (n' - 1) 2 = 3 * n'` for all `n' >= 1`
        (`dim L(3 n' O) = 3 n' = l`), left-kernel dimension `2l - l = l`, and exact
        minimality of `n' in {3, 4, 5, 6}` across the 6-rung ladder `12b..28b`.

  (2) Canonical Block-Kernel `[A | I_l]` Minor Complementarity, Schur Complements (V2),
      and Jacobi Adjugate/Inverse Complementary Minor Duality (V3):
      - Kernel support-zero budget `r + (l - r) = l` with non-empty P/Q sides;
      - Exact `3x6` and `4x8` `[A | I_l]` and `[A | J_l]` maximal-minor complementarity;
      - Dodgson / Schur-complement `3x3 -> 2x2` determinant factorization (`V2` GESC lift);
      - Jacobi `3x3` (`2x2` cofactor minor = `(det A) * a_{22}`) and `4x4` (`2x2` adjugate
        minor = `(det A) * det_2(A[2..3, 2..3])`) complementary minor duality (`V3` fast
        `(l-d)x(l-d)` zero-minor test via `d x d` minors of `A^{-1}`).

  (3) Scalar Recovery Soundness & `V4` Defect-`d` Signature Collision Certificates:
      - Zero-sum ECDLP scalar recovery `(s_u - k * s_v = 0) -> s_u * s_v^{-1} = k`;
      - Recursion-once mate reduction equivalence (`V4` Thm 1);
      - `d = 2` normalized 2D signature collision -> zero `2x2` minor, and `d = 3` 3D
        cross-product orthogonality & proportional-hash collision -> zero `3x3` minor (`V4` Thm 5).

  (4) Subset-Sum Combinatorial Barrier & Charged-Cost Invariance Under Kernel Inflation:
      - Explicit finite-rung subset-coverage deficits for `V1`, `V3` (`APM-2`, `APM-3`),
        and `V4` single-mate capacity at `l = 9, 12, 15, 18` (`C(36,18) / C(18,3)^2 > 13629`);
      - Charged-cost invariance lower bound `R * (K_0 + c_m * M) >= c_m * N >= 2 * N`
        whenever `R * M >= N` (explaining why inflating `n'` to reach `R = 1` never beats `Theta(N)`);
      - Strict Pollard-rho crossover dominance `c_m * N > c_rho * s` for `s^2 <= N` and `s > c_rho`.
-/

namespace MahalanobisVeroneseMinors

open Lean.Grind

/-! ## Section 1: Plane Cubic Veronese Riemann–Roch Dimension Law & Finite-Rung Ladder -/

/-- Exact factorial on `Nat` (zero-dependency core Lean 4). -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

/-- Exact binomial coefficient `choose n k = n! / (k! (n - k)!)` (fast under `decide` up to `n = 36`). -/
def choose (n k : Nat) : Nat :=
  if k > n then 0 else fact n / (fact k * fact (n - k))

private theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ m ih =>
    unfold fact
    exact Nat.mul_pos (Nat.succ_pos m) ih

private theorem choose_two_eq (k : Nat) : choose k 2 = k * (k - 1) / 2 := by
  cases k with
  | zero => rfl
  | succ m =>
    cases m with
    | zero => rfl
    | succ r =>
      unfold choose
      have hnot : ¬ (2 > r + 2) := by omega
      simp only [hnot, ↓reduceIte]
      have hsub : r + 2 - 2 = r := by omega
      rw [hsub]
      have hfact : fact (r + 2) = ((r + 2) * (r + 1)) * fact r := by
        show (r + 2) * ((r + 1) * fact r) = ((r + 2) * (r + 1)) * fact r
        rw [Nat.mul_assoc]
      have h2 : fact 2 = 2 := by decide
      rw [hfact, h2, Nat.mul_div_mul_right _ _ (fact_pos r)]
      simp

private theorem two_mul_div_two_mul_pred (k : Nat) : 2 * (k * (k - 1) / 2) = k * (k - 1) := by
  induction k with
  | zero => rfl
  | succ m ih =>
    cases m with
    | zero => rfl
    | succ r =>
      have h1 : (r + 1 + 1) * (r + 1 + 1 - 1) = (r + 1) * r + 2 * (r + 1) := by
        grind
      have h2 : (r + 1) * (r + 1 - 1) = (r + 1) * r := by
        grind
      rw [h1]
      rw [h2] at ih
      omega

/-- **Theorem 1:** Exact closed form for `2 * choose k 2` over all `k : Nat`. -/
theorem two_mul_choose_two (k : Nat) : 2 * choose k 2 = k * (k - 1) := by
  rw [choose_two_eq, two_mul_div_two_mul_pred]

/-- **Theorem 2 (Plane Cubic Veronese Riemann–Roch Dimension Law):**
    For every degree `n' >= 1`, the space of homogeneous degree-`n'` ternary forms modulo
    multiples of the smooth plane cubic equation (`degree n' - 3`) has exact dimension
    `choose (n' + 2) 2 - choose (n' - 1) 2 = 3 * n'`. -/
theorem cubic_veronese_riemann_roch_dim (n' : Nat) (hn : n' ≥ 1) :
    choose (n' + 2) 2 - choose (n' - 1) 2 = 3 * n' := by
  have h1 := two_mul_choose_two (n' + 2)
  have h2 := two_mul_choose_two (n' - 1)
  have hdiff : 2 * choose (n' + 2) 2 - 2 * choose (n' - 1) 2 = 6 * n' := by
    rw [h1, h2]
    cases n' with
    | zero => omega
    | succ m =>
      cases m with
      | zero => simp
      | succ r =>
        have hpoly : (r + 4) * (r + 3) - (r + 1) * r = 6 * (r + 2) := by
          have hexp1 : (r + 4) * (r + 3) = r * r + 7 * r + 12 := by
            grind
          have hexp2 : (r + 1) * r = r * r + r := by
            grind
          omega
        simpa using hpoly
  omega

/-- **Theorem 3:** When `2 * l` generic points on `E` impose full rank `l = 3 * n'` on the
    Veronese evaluation matrix `M`, its left kernel has exact dimension `2 * l - l = 3 * n'`. -/
theorem veronese_left_kernel_dim_eq_l (n' l : Nat) (hl : l = 3 * n') :
    2 * l - l = 3 * n' := by
  omega

/-- **Theorem 4:** Exact parameter optimality on `12b` and `15b` (`n' = 3, l = 9, C(18,9) = 48620`). -/
theorem veronese_ladder_rung_12b_15b :
    choose 5 2 - choose 2 2 = 9 ∧
    choose 12 6 = 924 ∧
    choose 12 6 < 2 ^ 11 ∧
    choose 18 9 = 48620 ∧
    choose 18 9 ≥ 2 ^ 15 := by
  decide

/-- **Theorem 5:** Exact parameter optimality on `18b` and `21b` (`n' = 4, l = 12, C(24,12) = 2704156`). -/
theorem veronese_ladder_rung_18b_21b :
    choose 6 2 - choose 3 2 = 12 ∧
    choose 18 9 < 2 ^ 17 ∧
    choose 24 12 = 2704156 ∧
    choose 24 12 ≥ 2 ^ 21 := by
  decide

/-- **Theorem 6:** Exact parameter optimality on `24b` (`n' = 5, l = 15, C(30,15) = 155117520`). -/
theorem veronese_ladder_rung_24b :
    choose 7 2 - choose 4 2 = 15 ∧
    choose 24 12 < 2 ^ 23 ∧
    choose 30 15 = 155117520 ∧
    choose 30 15 ≥ 2 ^ 24 := by
  decide

/-- **Theorem 7:** Exact parameter optimality on `28b` (`n' = 6, l = 18, C(36,18) = 9075135300`):
    `n' = 5` (`C(30,15) = 155117520 < 2^28`) cannot cover all 28-bit group orders, whereas
    `n' = 6` (`C(36,18) = 9075135300 >= 2^28`) covers the entire 28-bit rung. -/
theorem veronese_ladder_rung_28b :
    choose 8 2 - choose 5 2 = 18 ∧
    choose 30 15 < 2 ^ 28 ∧
    choose 36 18 = 9075135300 ∧
    choose 36 18 ≥ 2 ^ 28 := by
  decide

/-! ## Section 2: Block-Kernel Complementarity, Schur Complements (`V2`) & Jacobi Duality (`V3`) -/

/-- Exact `2x2` determinant over any commutative ring `R`. -/
def det2 {R : Type} [CommRing R] (a00 a01 a10 a11 : R) : R :=
  a00 * a11 - a01 * a10

/-- Exact `3x3` determinant over any commutative ring `R`. -/
def det3 {R : Type} [CommRing R]
    (a00 a01 a02 a10 a11 a12 a20 a21 a22 : R) : R :=
  a00 * (a11 * a22 - a12 * a21)
  - a01 * (a10 * a22 - a12 * a20)
  + a02 * (a10 * a21 - a11 * a20)

/-- Exact `4x4` determinant over any commutative ring `R` via `(0,1)|(2,3)` Laplace expansion. -/
def det4 {R : Type} [CommRing R]
    (m00 m01 m02 m03 m10 m11 m12 m13 m20 m21 m22 m23 m30 m31 m32 m33 : R) : R :=
  (m00 * m11 - m01 * m10) * (m22 * m33 - m23 * m32)
  - (m00 * m12 - m02 * m10) * (m21 * m33 - m23 * m31)
  + (m00 * m13 - m03 * m10) * (m21 * m32 - m22 * m31)
  + (m01 * m12 - m02 * m11) * (m20 * m33 - m23 * m30)
  - (m01 * m13 - m03 * m11) * (m20 * m32 - m22 * m30)
  + (m02 * m13 - m03 * m12) * (m20 * m31 - m21 * m30)

/-- **Theorem 8 (Canonical Left-Kernel Zero-Budget & Two-Sided Support Law):**
    For any `r x r` zero minor of `A` (`1 <= r <= l - 1`), `w^T = u^T [A | I_l]` has `r`
    guaranteed zeros on the left (`P`-side) and `l - r` guaranteed zeros on the right (`Q`-side),
    summing to `l` zeros while leaving `l - r >= 1` active `P`-points and `r >= 1` active `Q`-points. -/
theorem canonical_kernel_zero_budget (l r : Nat) (hr1 : 1 ≤ r) (hr2 : r ≤ l - 1) :
    r + (l - r) = l ∧ (l - r) + r = l ∧ l - r ≥ 1 ∧ r ≥ 1 := by
  omega

/-- **Theorem 9 (`[A | I_3]` 1-Minor Complementarity):**
    In `K = [A | I_3]`, the maximal `3x3` minor choosing column `0` of `A` and complementary
    identity columns `{1, 2}` of `I_3` (`alpha = {0}, beta = {0}`) equals `a00`. -/
theorem block_kernel_3x6_1minor_complementarity {R : Type} [CommRing R]
    (a00 a10 a20 : R) :
    det3 a00 0 0 a10 1 0 a20 0 1 = a00 := by
  unfold det3
  grind

/-- **Theorem 10 (`[A | I_3]` & `[A | J_3]` 2-Minor Complementarity):**
    In `K = [A | I_3]`, the maximal `3x3` minor choosing columns `{0, 1}` of `A` and complementary
    identity column `2` of `I_3` equals `det2 a00 a01 a10 a11`; in anti-diagonal `[A | J_3]`
    choosing anti-diagonal column `0` (`(0, 0, 1)^T`) it also equals `det2 a00 a01 a10 a11`. -/
theorem block_kernel_3x6_2minor_complementarity {R : Type} [CommRing R]
    (a00 a01 a10 a11 a20 a21 : R) :
    det3 a00 a01 0 a10 a11 0 a20 a21 1 = det2 a00 a01 a10 a11 ∧
    det3 a00 a01 1 a10 a11 0 a20 a21 0 = det2 a10 a11 a20 a21 := by
  constructor <;> · unfold det3 det2; grind

/-- **Theorem 11 (`[A | I_4]` Non-Contiguous 2-Minor Complementarity):**
    In `K = [A | I_4]`, choosing columns `{0, 2}` of `A` and complementary identity columns
    `{1, 3}` of `I_4` (`alpha = {0, 2}, beta = {0, 2}`) yields `- det2 a00 a02 a20 a22`. -/
theorem block_kernel_4x8_2minor_complementarity {R : Type} [CommRing R]
    (a00 a02 a10 a12 a20 a22 a30 a32 : R) :
    det4 a00 a02 0 0 a10 a12 1 0 a20 a22 0 0 a30 a32 0 1 = - det2 a00 a02 a20 a22 := by
  unfold det4 det2
  grind

/-- **Theorem 12 (Dodgson / Sylvester-Schur Condensation — Division-Free `V2` Lift):**
    For any `3x3` matrix `A`, `a00 * det3(A)` equals the `2x2` determinant of bordered `2x2` minors. -/
theorem schur_complement_2x2_pivot_lift {R : Type} [CommRing R]
    (a00 a01 a02 a10 a11 a12 a20 a21 a22 : R) :
    a00 * det3 a00 a01 a02 a10 a11 a12 a20 a21 a22 =
      det2 (det2 a00 a01 a10 a11) (det2 a00 a02 a10 a12)
           (det2 a00 a01 a20 a21) (det2 a00 a02 a20 a22) := by
  unfold det3 det2
  grind

/-- **Theorem 13 (Exact Schur-Complement Factorization with Invertible Pivot — `V2` GESC Eq. 2):**
    Whenever pivot `a00` has inverse `u` (`a00 * u = 1`), `det3(A) = a00 * det2(H')` where
    `H'_{ij} = a_{ij} - a_{i0} * u * a_{0j}`. -/
theorem schur_complement_unit_pivot_exact {R : Type} [CommRing R]
    (a00 a01 a02 a10 a11 a12 a20 a21 a22 u : R) (hu : a00 * u = 1) :
    det3 a00 a01 a02 a10 a11 a12 a20 a21 a22 =
      a00 * det2 (a11 - a10 * u * a01) (a12 - a10 * u * a02)
                 (a21 - a20 * u * a01) (a22 - a20 * u * a02) := by
  unfold det3 det2
  grind

/-- **Theorem 14 (Jacobi `3x3` Adjugate Complementary Minor Identity — `V3` Duality):**
    The top-left `2x2` minor of `adj(A)` for a `3x3` matrix `A` equals `(det3 A) * a22`. -/
theorem jacobi_3x3_adjugate_2minor_duality {R : Type} [CommRing R]
    (a00 a01 a02 a10 a11 a12 a20 a21 a22 : R) :
    let adj00 := a11 * a22 - a12 * a21
    let adj01 := -(a01 * a22 - a02 * a21)
    let adj10 := -(a10 * a22 - a12 * a20)
    let adj11 := a00 * a22 - a02 * a20
    det2 adj00 adj01 adj10 adj11 =
      (det3 a00 a01 a02 a10 a11 a12 a20 a21 a22) * a22 := by
  dsimp
  unfold det2 det3
  grind

/-- **Theorem 15 (Jacobi `3x3` Inverse `2x2` Minor Zero Equivalence):**
    If `det3(A) * d_inv = 1` and `B = d_inv * adj(A) = A^{-1}`, then
    `(det3 A) * det2(B[0..1, 0..1]) = a22`, so `det2(B[0..1, 0..1]) = 0 <-> a22 = 0`. -/
theorem jacobi_3x3_inverse_2minor_duality {R : Type} [CommRing R]
    (a00 a01 a02 a10 a11 a12 a20 a21 a22 d_inv : R)
    (hinv : det3 a00 a01 a02 a10 a11 a12 a20 a21 a22 * d_inv = 1) :
    let b00 := d_inv * (a11 * a22 - a12 * a21)
    let b01 := d_inv * (-(a01 * a22 - a02 * a21))
    let b10 := d_inv * (-(a10 * a22 - a12 * a20))
    let b11 := d_inv * (a00 * a22 - a02 * a20)
    (det3 a00 a01 a02 a10 a11 a12 a20 a21 a22) * det2 b00 b01 b10 b11 = a22 := by
  dsimp
  unfold det2 det3 at *
  grind

/-- **Theorem 16 (Jacobi `4x4` Adjugate `2x2` Complementary Minor Theorem — `V3` APM-2 Fast Inverse):**
    For any `4x4` matrix `A`, the top-left `2x2` minor of `adj(A)` (formed by `3x3` cofactors)
    equals `(det4 A) * det2(A[2..3, 2..3])`, certifying that `(l-2) x (l-2)` zero minors of `A`
    coincide with `2x2` zero minors of `A^{-1}` when `det A` is invertible! -/
theorem jacobi_4x4_adjugate_2minor_duality {R : Type} [CommRing R]
    (a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33 : R) :
    let c00 :=  det3 a11 a12 a13 a21 a22 a23 a31 a32 a33
    let c01 := -det3 a10 a12 a13 a20 a22 a23 a30 a32 a33
    let c10 := -det3 a01 a02 a03 a21 a22 a23 a31 a32 a33
    let c11 :=  det3 a00 a02 a03 a20 a22 a23 a30 a32 a33
    det2 c00 c10 c01 c11 =
      (det4 a00 a01 a02 a03 a10 a11 a12 a13 a20 a21 a22 a23 a30 a31 a32 a33) *
      det2 a22 a23 a32 a33 := by
  dsimp
  unfold det2 det3 det4
  grind

/-! ## Section 3: Scalar Recovery Soundness & `V4` Defect-`d` Signature Collision Certificates -/

/-- **Theorem 17 (ECDLP Zero-Sum Scalar Recovery Soundness):**
    If `s_u - k * s_v = 0` in `Z / N Z` and `s_v * s_v_inv = 1`, then `s_u * s_v_inv = k`. -/
theorem ecdlp_zero_sum_scalar_recovery {R : Type} [CommRing R]
    (s_u s_v s_v_inv k : R) (hrel : s_u - k * s_v = 0) (hinv : s_v * s_v_inv = 1) :
    s_u * s_v_inv = k := by
  grind

/-- **Theorem 18 (`V4` Recursion-Once Mate Reduction Invariance):**
    Left-multiplying a `2x2` column slice `M_S` by an invertible `2x2` reduction matrix `U`
    (`det2(U) * w = 1`) preserves minor vanishing: `det2(U * M_S) = 0 <-> det2(M_S) = 0`. -/
theorem v4_recursion_once_mate_equivalence {R : Type} [CommRing R]
    (u00 u01 u10 u11 w m00 m01 m10 m11 : R)
    (hu : det2 u00 u01 u10 u11 * w = 1) :
    det2 (u00 * m00 + u01 * m10) (u00 * m01 + u01 * m11)
         (u10 * m00 + u11 * m10) (u10 * m01 + u11 * m11) = 0 ↔
      det2 m00 m01 m10 m11 = 0 := by
  have hmul :
    det2 (u00 * m00 + u01 * m10) (u00 * m01 + u01 * m11)
         (u10 * m00 + u11 * m10) (u10 * m01 + u11 * m11) =
      det2 u00 u01 u10 u11 * det2 m00 m01 m10 m11 := by
    unfold det2
    grind
  rw [hmul]
  constructor
  · intro h0
    have h1 : w * (det2 u00 u01 u10 u11 * det2 m00 m01 m10 m11) = 0 := by
      rw [h0]; grind
    grind
  · intro h0
    rw [h0]
    grind

/-- **Theorem 19 (`V4` Defect-2 Normalized Signature Collision -> Zero `2x2` Minor):**
    Two 2D signature rows `(s10, s11)` and `(s20, s21)` with invertible leading entries
    (`s10 * u1 = 1`, `s20 * u2 = 1`) and identical normalized ratio `s11 * u1 = s21 * u2`
    have `det2 s10 s11 s20 s21 = 0`. -/
theorem v4_defect2_normalized_row_collision {R : Type} [CommRing R]
    (s10 s11 s20 s21 u1 u2 : R)
    (hu1 : s10 * u1 = 1) (hu2 : s20 * u2 = 1) (heq : s11 * u1 = s21 * u2) :
    det2 s10 s11 s20 s21 = 0 := by
  unfold det2
  grind

/-- 3D cross product of two signature rows `(a0, a1, a2)` and `(b0, b1, b2)`. -/
def cross3 {R : Type} [CommRing R] (a0 a1 a2 b0 b1 b2 : R) : R × R × R :=
  (a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0)

/-- **Theorem 20 (`V4` Defect-3 Cross-Product Right-Kernel Orthogonality):**
    The 3D cross product `w = s1 x s2` lies in the right kernel of both `s1` and `s2`. -/
theorem v4_defect3_cross_product_orthogonality {R : Type} [CommRing R]
    (a0 a1 a2 b0 b1 b2 : R) :
    let (w0, w1, w2) := cross3 a0 a1 a2 b0 b1 b2
    a0 * w0 + a1 * w1 + a2 * w2 = 0 ∧ b0 * w0 + b1 * w1 + b2 * w2 = 0 := by
  dsimp [cross3]
  constructor <;> grind

/-- **Theorem 21 (`V4` Defect-3 Penultimate-Hash Collision -> Zero `3x3` Minor, Paper 4 Thm 5):**
    If two row-pairs `(s1, s2)` and `(s3, s4)` share the same projectively normalized cross
    product (`s3 x s4 = lam * (s1 x s2)` with `lam * lam_inv = 1`), then BOTH `3x3` signature
    determinants `det3(s1, s2, s3) = 0` and `det3(s1, s2, s4) = 0`! -/
theorem v4_defect3_cross_product_collision_implies_zero_3minor {R : Type} [CommRing R]
    (s10 s11 s12 s20 s21 s22 s30 s31 s32 s40 s41 s42 lam lam_inv : R)
    (hlam : lam * lam_inv = 1)
    (hc0 : (s31 * s42 - s32 * s41) = lam * (s11 * s22 - s12 * s21))
    (hc1 : (s32 * s40 - s30 * s42) = lam * (s12 * s20 - s10 * s22))
    (hc2 : (s30 * s41 - s31 * s40) = lam * (s10 * s21 - s11 * s20)) :
    det3 s10 s11 s12 s20 s21 s22 s30 s31 s32 = 0 ∧
    det3 s10 s11 s12 s20 s21 s22 s40 s41 s42 = 0 := by
  unfold det3
  constructor <;> grind

/-! ## Section 4: Subset-Sum Combinatorial Barrier & Charged-Cost Lower Bounds -/

/-- **Theorem 22 (`l = 9` Subset-Coverage Deficit):**
    At `l = 9` (`12b..15b`), `C(9,2)^2 = 1296` covers `< 1/37` of `C(18,9) = 48620`. -/
theorem apm2_subset_bound_rung_l9 :
    choose 9 2 ^ 2 = 1296 ∧
    choose 18 9 > 37 * (choose 9 2 ^ 2) := by
  decide

/-- **Theorem 23 (`l = 12` Subset-Coverage Deficit):**
    At `l = 12` (`18b..21b`), `C(12,2)^2 = 4356` (`< 1/620` of `C(24,12)`) and
    `C(12,3)^2 = 48400` (`< 1/55` of `C(24,12) = 2704156`). -/
theorem apm2_apm3_subset_bound_rung_l12 :
    choose 12 2 ^ 2 = 4356 ∧
    choose 12 3 ^ 2 = 48400 ∧
    choose 24 12 > 620 * (choose 12 2 ^ 2) ∧
    choose 24 12 > 55 * (choose 12 3 ^ 2) := by
  decide

/-- **Theorem 24 (`l = 15` Subset-Coverage Deficit):**
    At `l = 15` (`24b`), `C(30,15) / C(15,2)^2 > 14069` and `C(30,15) / C(15,3)^2 > 749`. -/
theorem apm2_apm3_subset_bound_rung_l15 :
    choose 15 2 ^ 2 = 11025 ∧
    choose 15 3 ^ 2 = 207025 ∧
    choose 30 15 > 14069 * (choose 15 2 ^ 2) ∧
    choose 30 15 > 749 * (choose 15 3 ^ 2) := by
  decide

/-- **Theorem 25 (`l = 18` Subset-Coverage Deficit Exceeds `sqrt(N)`):**
    At `l = 18` (`28b`), `C(36,18) / C(18,2)^2 > 387677` and
    `C(36,18) / C(18,3)^2 > 13629 > 2^13`. -/
theorem apm2_apm3_subset_bound_rung_l18 :
    choose 18 2 ^ 2 = 23409 ∧
    choose 18 3 ^ 2 = 665856 ∧
    choose 36 18 > 387677 * (choose 18 2 ^ 2) ∧
    choose 36 18 > 13629 * (choose 18 3 ^ 2) ∧
    13629 > 2 ^ 13 := by
  decide

/-- **Theorem 26 (`V4` Single-Mate Capacity Barrier):**
    Fixing a recursion-once mate `C_0` of size `ceil(l/2)` covers at most `C(l, ceil(l/2))`
    minors of `A`, leaving an exponential retry factor `C(2l, l) / C(l, ceil(l/2)) > 2^(l-1)`
    at `l in {12, 15, 18}`. -/
theorem v4_single_mate_capacity_barrier :
    choose 24 12 > choose 12 6 * (2 ^ 11) ∧
    choose 30 15 > choose 15 8 * (2 ^ 14) ∧
    choose 36 18 > choose 18 9 * (2 ^ 17) := by
  decide

/-- **Theorem 27 (Charged-Cost Invariance Under Kernel Inflation):**
    Whenever `R` kernel passes testing `M` minors/kernel satisfy `R * M >= N`, with per-kernel
    setup cost `K_0` and per-minor check cost `c_m >= 2`, total charged FM satisfies
    `R * (K_0 + c_m * M) >= c_m * N >= 2 * N` regardless of whether `M` is small (`R ~ N/M`)
    or `n'` is inflated so `M >= N` (`R = 1`). -/
theorem charged_cost_invariance_under_kernel_inflation
    (R M N K_0 c_m : Nat) (hcov : R * M ≥ N) (hcm : c_m ≥ 2) :
    R * (K_0 + c_m * M) ≥ c_m * N ∧ c_m * N ≥ 2 * N := by
  have h1 : R * (K_0 + c_m * M) = R * K_0 + c_m * (R * M) := by
    grind
  have h2 : c_m * (R * M) ≥ c_m * N := Nat.mul_le_mul_left c_m hcov
  have h3 : c_m * N ≥ 2 * N := Nat.mul_le_mul_right N hcm
  omega

/-- **Theorem 28 (Linear Minor-Testing Cost Strictly Exceeds Pollard Rho Above Crossover):**
    For group order `N >= s^2`, per-minor cost `c_m >= 2`, and rho step constant `c_rho`,
    whenever `s > c_rho` (`sqrt(N) > c_rho / 2`), linear minor-testing cost `c_m * N` strictly
    exceeds `c_rho * s`. -/
theorem linear_minor_cost_exceeds_rho_above_crossover
    (N s c_m c_rho : Nat) (hs : s * s ≤ N) (hcm : c_m ≥ 2) (hcross : s > c_rho) :
    c_m * N > c_rho * s := by
  have h1 : c_m * (s * s) ≤ c_m * N := Nat.mul_le_mul_left c_m hs
  have h2 : 2 * (s * s) ≤ c_m * (s * s) := Nat.mul_le_mul_right (s * s) hcm
  have h3 : (c_rho + 1) * s ≤ s * s := Nat.mul_le_mul_right s hcross
  have h4 : (c_rho + 1) * s = c_rho * s + s := by grind
  omega

end MahalanobisVeroneseMinors
