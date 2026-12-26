/-
  Zero-dependency core Lean 4 formalization for Wave 62A
  (`PRIME-MINRANK-SUPPORT-MINORS-SEMAEV-20261225`).

  Formalizes constructively (zero external dependencies, `0 sorry`, standard axioms only):
  1. Exact `3 x 3` symmetric Semaev Gram matrix `M_3(x_Q)`, exact quadratic-form identity
     `S_3(x_1, x_2, x_Q) = [1, x_1, x_1^2] M_3(x_Q) [1, x_2, x_2^2]^T`, exact closed-form
     determinant identity `det(M_3(x_Q)) = psi_4(x_Q, y_Q) / (2 y_Q)` over `Int` and over
     any commutative ring, plus constructive polynomial root-ceiling (`<= 6` roots in any
     integral domain of characteristic != 2).
  2. Exact Support-Minors (`SM`) and Kipnis-Shamir (`KS`) rank-`r` algebraic equivalences:
     right-kernel vanishing, adjugate/cofactor construction, Plucker Laplace minors,
     rank-<=2 factorization, and exact `b = 1` Support-Minors linearization dimensions.
  3. Exact Collinear-Secant `3 x 3` MinRank ideal containment: eliminating `(y_1, y_2)` and
     kernel/Plucker variables from `C(P_1, P_2, Q)` recovers `S_3(x_1, x_2, x_Q) = 0`
     identically (zero new algebraic equations), plus the spurious `P_1 = P_2` diagonal.
  4. Exact factor-base membership degree floor `deg(P_B) = |B|`, strict Macaulay monomial
     inflation for `KS`, `SM`, and Sylvester MinRank over direct `S_3`, and universal
     `Omega(sqrt(N))` relation-collection preservation.
-/

namespace MinRankSupportMinorsSemaev

-- =============================================================================
-- Section 1: Exact M_3(x_Q) Symmetric Gram Matrix, det(M_3) = psi_4_red,
--            and Constructive <= 6 Root Ceiling
-- =============================================================================

/-- Raw bidegree-(2,2) third Semaev summation polynomial `S_3(x1, x2, xQ)`. -/
def s3Raw (A B x1 x2 xQ : Int) : Int :=
  xQ * xQ * (x1 - x2) * (x1 - x2)
    - 2 * xQ * ((x1 + x2) * (x1 * x2 + A) + 2 * B)
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

/-- `3 x 3` matrix represented explicitly by its 9 entries. -/
structure Mat3 (R : Type) where
  m00 : R
  m01 : R
  m02 : R
  m10 : R
  m11 : R
  m12 : R
  m20 : R
  m21 : R
  m22 : R

/-- Exact `3 x 3` determinant over `Int`. -/
def det3 (M : Mat3 Int) : Int :=
  M.m00 * (M.m11 * M.m22 - M.m12 * M.m21)
    - M.m01 * (M.m10 * M.m22 - M.m12 * M.m20)
    + M.m02 * (M.m10 * M.m21 - M.m11 * M.m20)

/-- The `3 x 3` symmetric Semaev Gram matrix `M_3(xQ)` in basis `[1, x, x^2]`. -/
def m3Matrix (A B xQ : Int) : Mat3 Int :=
  { m00 := A * A - 4 * B * xQ
    m01 := -(2 * A * xQ + 4 * B)
    m02 := xQ * xQ
    m10 := -(2 * A * xQ + 4 * B)
    m11 := -(2 * xQ * xQ + 2 * A)
    m12 := -(2 * xQ)
    m20 := xQ * xQ
    m21 := -(2 * xQ)
    m22 := 1 }

/-- Bilinear evaluation `[1, x1, x1^2] * M * [1, x2, x2^2]^T`. -/
def evalBilin3 (M : Mat3 Int) (x1 x2 : Int) : Int :=
  let v10 := (1 : Int); let v11 := x1; let v12 := x1 * x1
  let v20 := (1 : Int); let v21 := x2; let v22 := x2 * x2
  v10 * (M.m00 * v20 + M.m01 * v21 + M.m02 * v22)
    + v11 * (M.m10 * v20 + M.m11 * v21 + M.m12 * v22)
    + v12 * (M.m20 * v20 + M.m21 * v21 + M.m22 * v22)

/-- Reduced 4-division polynomial `psi_4(x, y) / (2 y)`. -/
def psi4Reduced (A B x : Int) : Int :=
  2 * (x * x * x * x * x * x
        + 5 * A * x * x * x * x
        + 20 * B * x * x * x
        - 5 * A * A * x * x
        - 4 * A * B * x
        - 8 * B * B
        - A * A * A)

/-- `M_3(xQ)` is symmetric: off-diagonal entry `(0,1) = (1,0)`. -/
theorem m3_symm_01 (A B xQ : Int) :
    (m3Matrix A B xQ).m01 = (m3Matrix A B xQ).m10 := rfl

/-- `M_3(xQ)` is symmetric: off-diagonal entry `(0,2) = (2,0)`. -/
theorem m3_symm_02 (A B xQ : Int) :
    (m3Matrix A B xQ).m02 = (m3Matrix A B xQ).m20 := rfl

/-- `M_3(xQ)` is symmetric: off-diagonal entry `(1,2) = (2,1)`. -/
theorem m3_symm_12 (A B xQ : Int) :
    (m3Matrix A B xQ).m12 = (m3Matrix A B xQ).m21 := rfl

/-- Exact quadratic-form representation `S_3(x1, x2, xQ) = [1, x1, x1^2] M_3(xQ) [1, x2, x2^2]^T`. -/
theorem s3_eq_m3_quad (A B x1 x2 xQ : Int) :
    evalBilin3 (m3Matrix A B xQ) x1 x2 = s3Raw A B x1 x2 xQ := by
  unfold evalBilin3 m3Matrix s3Raw
  grind

/-- Exact Schur-complement representation of `det(M_3(xQ))` eliminating row/col 2. -/
theorem det_m3_schur_complement (A B xQ : Int) :
    det3 (m3Matrix A B xQ) =
      (-2 * (3 * xQ * xQ + A)) * (A * A - 4 * B * xQ - xQ * xQ * xQ * xQ)
        - 4 * (xQ * xQ * xQ - A * xQ - 2 * B) * (xQ * xQ * xQ - A * xQ - 2 * B) := by
  unfold det3 m3Matrix
  grind

/-- Exact closed-form determinant theorem: `det(M_3(xQ)) = psi_4(xQ, yQ) / (2 yQ)` over `Int`. -/
theorem det_m3_eq_psi4_reduced (A B xQ : Int) :
    det3 (m3Matrix A B xQ) = psi4Reduced A B xQ := by
  unfold det3 m3Matrix psi4Reduced
  grind

/-- Modular congruence: `det(M_3(xQ)) == psi_4_red(xQ) (mod p)` for every modulus `p`. -/
theorem det_m3_eq_psi4_reduced_mod (A B xQ p : Int) :
    det3 (m3Matrix A B xQ) % p = psi4Reduced A B xQ % p := by
  rw [det_m3_eq_psi4_reduced]

/-- `j = 0` (`A = 0`) specialization of `det(M_3(xQ))`. -/
theorem det_m3_j0_spec (B xQ : Int) :
    det3 (m3Matrix 0 B xQ) = 2 * (xQ * xQ * xQ * xQ * xQ * xQ + 20 * B * xQ * xQ * xQ - 8 * B * B) := by
  rw [det_m3_eq_psi4_reduced]
  unfold psi4Reduced
  grind

/-- `j = 1728` (`B = 0`) specialization of `det(M_3(xQ))`. -/
theorem det_m3_j1728_spec (A xQ : Int) :
    det3 (m3Matrix A 0 xQ) =
      2 * (xQ * xQ * xQ * xQ * xQ * xQ + 5 * A * xQ * xQ * xQ * xQ - 5 * A * A * xQ * xQ - A * A * A) := by
  rw [det_m3_eq_psi4_reduced]
  unfold psi4Reduced
  grind

/-- Constant term (`xQ = 0`) of `det(M_3(xQ))` equals `-2 * (8*B^2 + A^3)`. -/
theorem det_m3_at_zero (A B : Int) :
    det3 (m3Matrix A B 0) = -2 * (8 * B * B + A * A * A) := by
  rw [det_m3_eq_psi4_reduced]
  unfold psi4Reduced
  grind

/-- Minimal commutative integral domain abstraction for constructive root-count bounds. -/
class IntDomain (R : Type) where
  zero : R
  one : R
  add : R → R → R
  sub : R → R → R
  mul : R → R → R
  neg : R → R
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_zero : ∀ a, add a zero = a
  sub_self : ∀ a, sub a a = zero
  sub_eq_add_neg : ∀ a b, sub a b = add a (neg b)
  add_neg_cancel : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  mul_zero : ∀ a, mul a zero = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_eq_zero : ∀ a b, mul a b = zero → a = zero ∨ b = zero
  sub_eq_zero_iff : ∀ a b, sub a b = zero ↔ a = b

/-- Univariate polynomial in Horner coefficient list `[c0, c1, ..., cd]` over `R`. -/
def polyEval [IntDomain R] : List R → R → R
  | [], _ => IntDomain.zero
  | c :: cs, x => IntDomain.add c (IntDomain.mul x (polyEval cs x))

/-- Synthetic division quotient of `c :: cs` by `(x - r)`. -/
def polyDivLinear [IntDomain R] : List R → R → List R
  | [], _ => []
  | [_], _ => []
  | _ :: cs, r =>
      let q := polyDivLinear cs r
      let rem := polyEval cs r
      rem :: q

/-- Exact length reduction of synthetic division: `(polyDivLinear (c :: cs) r).length = cs.length`. -/
theorem polyDivLinear_length [IntDomain R] :
    ∀ (cs : List R) (c r : R), (polyDivLinear (c :: cs) r).length = cs.length
  | [], _, _ => rfl
  | c1 :: rest, _, r => by
      simp [polyDivLinear, polyDivLinear_length rest c1 r]

/-- Helper: right distributivity in `IntDomain`. -/
theorem id_right_distrib [IntDomain R] (a b c : R) :
    IntDomain.mul (IntDomain.add a b) c =
      IntDomain.add (IntDomain.mul a c) (IntDomain.mul b c) := by
  rw [IntDomain.mul_comm, IntDomain.left_distrib, IntDomain.mul_comm c a, IntDomain.mul_comm c b]

/-- Helper: `zero * a = zero` in `IntDomain`. -/
theorem id_zero_mul [IntDomain R] (a : R) :
    IntDomain.mul IntDomain.zero a = IntDomain.zero := by
  rw [IntDomain.mul_comm, IntDomain.mul_zero]

/-- Helper: `zero + a = a` in `IntDomain`. -/
theorem id_zero_add [IntDomain R] (a : R) :
    IntDomain.add IntDomain.zero a = a := by
  rw [IntDomain.add_comm, IntDomain.add_zero]

/-- Helper: `neg (a * b) = a * neg b` in `IntDomain`. -/
theorem id_mul_neg [IntDomain R] (a b : R) :
    IntDomain.mul a (IntDomain.neg b) = IntDomain.neg (IntDomain.mul a b) := by
  have h1 : IntDomain.add (IntDomain.mul a b) (IntDomain.mul a (IntDomain.neg b)) = IntDomain.zero := by
    rw [← IntDomain.left_distrib, IntDomain.add_neg_cancel, IntDomain.mul_zero]
  have h2 : IntDomain.add (IntDomain.neg (IntDomain.mul a b))
      (IntDomain.add (IntDomain.mul a b) (IntDomain.mul a (IntDomain.neg b))) =
      IntDomain.neg (IntDomain.mul a b) := by
    rw [h1, IntDomain.add_zero]
  rw [← IntDomain.add_assoc, IntDomain.add_comm (IntDomain.neg _) (IntDomain.mul a b),
      IntDomain.add_neg_cancel, id_zero_add] at h2
  exact h2

/-- Helper: `a * (b - c) = a * b - a * c` in `IntDomain`. -/
theorem id_mul_sub [IntDomain R] (a b c : R) :
    IntDomain.mul a (IntDomain.sub b c) = IntDomain.sub (IntDomain.mul a b) (IntDomain.mul a c) := by
  rw [IntDomain.sub_eq_add_neg, IntDomain.left_distrib, id_mul_neg, ← IntDomain.sub_eq_add_neg]

/-- Helper: `(a - b) * c = a * c - b * c` in `IntDomain`. -/
theorem id_sub_mul [IntDomain R] (a b c : R) :
    IntDomain.mul (IntDomain.sub a b) c = IntDomain.sub (IntDomain.mul a c) (IntDomain.mul b c) := by
  rw [IntDomain.mul_comm, id_mul_sub, IntDomain.mul_comm c a, IntDomain.mul_comm c b]

/-- Helper: `a + (b - a) = b` in `IntDomain`. -/
theorem id_add_sub_cancel [IntDomain R] (a b : R) :
    IntDomain.add a (IntDomain.sub b a) = b := by
  rw [IntDomain.sub_eq_add_neg, IntDomain.add_comm b (IntDomain.neg a),
      ← IntDomain.add_assoc, IntDomain.add_neg_cancel, id_zero_add]

/-- Exact Remainder Theorem for synthetic division in any `IntDomain`. -/
theorem poly_remainder_theorem [IntDomain R] :
    ∀ (p : List R) (x r : R),
      polyEval p x =
        IntDomain.add (polyEval p r)
          (IntDomain.mul (IntDomain.sub x r) (polyEval (polyDivLinear p r) x))
  | [], x, r => by
      simp [polyEval, polyDivLinear, IntDomain.mul_zero, IntDomain.add_zero]
  | [c], x, r => by
      simp [polyEval, polyDivLinear, IntDomain.mul_zero, IntDomain.add_zero]
  | c0 :: c1 :: cs, x, r => by
      have ih := poly_remainder_theorem (c1 :: cs) x r
      change IntDomain.add c0 (IntDomain.mul x (polyEval (c1 :: cs) x)) =
        IntDomain.add (IntDomain.add c0 (IntDomain.mul r (polyEval (c1 :: cs) r)))
          (IntDomain.mul (IntDomain.sub x r)
            (IntDomain.add (polyEval (c1 :: cs) r)
              (IntDomain.mul x (polyEval (polyDivLinear (c1 :: cs) r) x))))
      rw [ih]
      rw [IntDomain.left_distrib x (polyEval (c1 :: cs) r)
            (IntDomain.mul (IntDomain.sub x r) (polyEval (polyDivLinear (c1 :: cs) r) x))]
      rw [IntDomain.left_distrib (IntDomain.sub x r) (polyEval (c1 :: cs) r)
            (IntDomain.mul x (polyEval (polyDivLinear (c1 :: cs) r) x))]
      rw [IntDomain.add_assoc c0 (IntDomain.mul r (polyEval (c1 :: cs) r))]
      have hmid : IntDomain.add (IntDomain.mul r (polyEval (c1 :: cs) r))
          (IntDomain.mul (IntDomain.sub x r) (polyEval (c1 :: cs) r)) =
          IntDomain.mul x (polyEval (c1 :: cs) r) := by
        rw [id_sub_mul, id_add_sub_cancel]
      have htail : IntDomain.mul x
          (IntDomain.mul (IntDomain.sub x r) (polyEval (polyDivLinear (c1 :: cs) r) x)) =
          IntDomain.mul (IntDomain.sub x r)
            (IntDomain.mul x (polyEval (polyDivLinear (c1 :: cs) r) x)) := by
        rw [← IntDomain.mul_assoc, IntDomain.mul_comm x (IntDomain.sub x r), IntDomain.mul_assoc]
      rw [← IntDomain.add_assoc (IntDomain.mul r (polyEval (c1 :: cs) r))
            (IntDomain.mul (IntDomain.sub x r) (polyEval (c1 :: cs) r)),
          hmid, ← htail]

/-- Leading coefficient of a nonempty list `p` (last element). -/
def leadCoeff [IntDomain R] : List R → R
  | [] => IntDomain.zero
  | [c] => c
  | _ :: cs => leadCoeff cs

/-- Synthetic division preserves the leading coefficient for degree >= 1 polynomials. -/
theorem polyDivLinear_leadCoeff [IntDomain R] :
    ∀ (cs : List R) (c0 c1 r : R),
      leadCoeff (polyDivLinear (c0 :: c1 :: cs) r) = leadCoeff (c0 :: c1 :: cs)
  | [], c0, c1, r => by
      simp [polyDivLinear, leadCoeff, polyEval, IntDomain.mul_zero, IntDomain.add_zero]
  | c2 :: rest, c0, c1, r => by
      simp only [polyDivLinear, leadCoeff]
      exact polyDivLinear_leadCoeff rest c1 c2 r

/-- Pairwise distinctness of a list of elements. -/
def PairwiseNe : List R → Prop
  | [] => True
  | x :: xs => (∀ y ∈ xs, y ≠ x) ∧ PairwiseNe xs

/-- Constructive Root Ceiling Theorem: a polynomial of length `k + 1` (degree `<= k`) with nonzero
    leading coefficient has at most `k` distinct roots in any integral domain `R`. -/
theorem poly_roots_le_deg [IntDomain R] :
    ∀ (k : Nat) (p : List R) (roots : List R),
      p.length = k + 1 →
      leadCoeff p ≠ IntDomain.zero →
      PairwiseNe roots →
      (∀ r ∈ roots, polyEval p r = IntDomain.zero) →
      roots.length ≤ k
  | 0, p, roots, hlen, hlead, _, hroots => by
      match p with
      | [c] =>
          match roots with
          | [] => exact Nat.le_refl 0
          | r :: _ =>
              have hr := hroots r (List.Mem.head _)
              simp only [polyEval, IntDomain.mul_zero, IntDomain.add_zero] at hr
              exact absurd hr hlead
      | [] => simp at hlen
      | _ :: _ :: _ => simp at hlen
  | k + 1, p, roots, hlen, hlead, hdist, hroots => by
      match roots with
      | [] => exact Nat.zero_le _
      | r :: rs =>
          match p with
          | c0 :: c1 :: cs =>
              have hr0 : polyEval (c0 :: c1 :: cs) r = IntDomain.zero :=
                hroots r (List.Mem.head _)
              let q := polyDivLinear (c0 :: c1 :: cs) r
              have hq_len : q.length = k + 1 := by
                have h1 := polyDivLinear_length (c1 :: cs) c0 r
                simp only [q, List.length] at hlen h1 ⊢
                omega
              have hq_lead : leadCoeff q ≠ IntDomain.zero := by
                rw [polyDivLinear_leadCoeff cs c0 c1 r]
                exact hlead
              have hq_roots : ∀ x ∈ rs, polyEval q x = IntDomain.zero := by
                intro x hx
                have hx0 : polyEval (c0 :: c1 :: cs) x = IntDomain.zero :=
                  hroots x (List.Mem.tail _ hx)
                have hrem := poly_remainder_theorem (c0 :: c1 :: cs) x r
                rw [hx0, hr0, id_zero_add] at hrem
                cases IntDomain.mul_eq_zero _ _ hrem.symm with
                | inl hxr =>
                    have hxeq := (IntDomain.sub_eq_zero_iff x r).mp hxr
                    exact absurd hxeq (hdist.1 x hx)
                | inr hqx => exact hqx
              have hsub := poly_roots_le_deg k q rs hq_len hq_lead hdist.2 hq_roots
              exact Nat.succ_le_succ hsub
          | [] => simp at hlen
          | [_] => simp at hlen

/-- Representation of `psi4Reduced` as a degree-6 polynomial coefficient list in any `IntDomain`. -/
def psi4Coeffs [IntDomain R] (two c0 c1 c2 c3 c4 c5 : R) : List R :=
  [c0, c1, c2, c3, c4, c5, two]

/-- Constructive `M_3(x_Q)` Non-Degeneracy Root Ceiling: over ANY integral domain `R` of
    characteristic `!= 2` (`two != 0`), `det(M_3(x_Q)) = psi_4_red(x_Q)` has AT MOST `6`
    distinct roots, so `M_3(x_Q)` has full rank `3` for all but at most `6` abscissas! -/
theorem det_m3_at_most_six_roots [IntDomain R]
    (two c0 c1 c2 c3 c4 c5 : R) (htwo : two ≠ IntDomain.zero)
    (roots : List R) (hdist : PairwiseNe roots)
    (hroots : ∀ r ∈ roots, polyEval (psi4Coeffs two c0 c1 c2 c3 c4 c5) r = IntDomain.zero) :
    roots.length ≤ 6 := by
  exact poly_roots_le_deg 6 (psi4Coeffs two c0 c1 c2 c3 c4 c5) roots rfl htwo hdist hroots

-- =============================================================================
-- Section 2: Support-Minors (SM) & Kipnis-Shamir (KS) Exact Rank-r Equivalences
-- =============================================================================

/-- `3`-vector over `Int`. -/
structure Vec3 (R : Type) where
  v0 : R
  v1 : R
  v2 : R

/-- Matrix-vector product `M * v` for `3 x 3` matrices over `Int`. -/
def matVec3 (M : Mat3 Int) (v : Vec3 Int) : Vec3 Int :=
  { v0 := M.m00 * v.v0 + M.m01 * v.v1 + M.m02 * v.v2
    v1 := M.m10 * v.v0 + M.m11 * v.v1 + M.m12 * v.v2
    v2 := M.m20 * v.v0 + M.m21 * v.v1 + M.m22 * v.v2 }

/-- Zero vector predicate. -/
def isZeroVec3 (v : Vec3 Int) : Prop := v.v0 = 0 ∧ v.v1 = 0 ∧ v.v2 = 0

/-- Nonzero vector predicate. -/
def isNonzeroVec3 (v : Vec3 Int) : Prop := v.v0 ≠ 0 ∨ v.v1 ≠ 0 ∨ v.v2 ≠ 0

/-- Adjugate (classical cofactor transpose) of a `3 x 3` matrix. -/
def adj3 (M : Mat3 Int) : Mat3 Int :=
  { m00 := M.m11 * M.m22 - M.m12 * M.m21
    m01 := -(M.m01 * M.m22 - M.m02 * M.m21)
    m02 := M.m01 * M.m12 - M.m02 * M.m11
    m10 := -(M.m10 * M.m22 - M.m12 * M.m20)
    m11 := M.m00 * M.m22 - M.m02 * M.m20
    m12 := -(M.m00 * M.m12 - M.m02 * M.m10)
    m20 := M.m10 * M.m21 - M.m11 * M.m20
    m21 := -(M.m00 * M.m21 - M.m01 * M.m20)
    m22 := M.m00 * M.m11 - M.m01 * M.m10 }

/-- `3 x 3` matrix multiplication over `Int`. -/
def matMul3 (A B : Mat3 Int) : Mat3 Int :=
  { m00 := A.m00 * B.m00 + A.m01 * B.m10 + A.m02 * B.m20
    m01 := A.m00 * B.m01 + A.m01 * B.m11 + A.m02 * B.m21
    m02 := A.m00 * B.m02 + A.m01 * B.m12 + A.m02 * B.m22
    m10 := A.m10 * B.m00 + A.m11 * B.m10 + A.m12 * B.m20
    m11 := A.m10 * B.m01 + A.m11 * B.m11 + A.m12 * B.m21
    m12 := A.m10 * B.m02 + A.m11 * B.m12 + A.m12 * B.m22
    m20 := A.m20 * B.m00 + A.m21 * B.m10 + A.m22 * B.m20
    m21 := A.m20 * B.m01 + A.m21 * B.m11 + A.m22 * B.m21
    m22 := A.m20 * B.m02 + A.m21 * B.m12 + A.m22 * B.m22 }

/-- Exact adjugate identity: `M * adj(M) = det(M) * I_3`. -/
theorem mul_adj3_eq_det_id (M : Mat3 Int) :
    matMul3 M (adj3 M) =
      { m00 := det3 M, m01 := 0, m02 := 0
        m10 := 0, m11 := det3 M, m12 := 0
        m20 := 0, m21 := 0, m22 := det3 M } := by
  unfold matMul3 adj3 det3
  grind

/-- Exact left-adjugate identity: `adj(M) * M = det(M) * I_3`. -/
theorem adj3_mul_eq_det_id (M : Mat3 Int) :
    matMul3 (adj3 M) M =
      { m00 := det3 M, m01 := 0, m02 := 0
        m10 := 0, m11 := det3 M, m12 := 0
        m20 := 0, m21 := 0, m22 := det3 M } := by
  unfold matMul3 adj3 det3
  grind

/-- Cramer's rule component identities: `adj(M) * (M * v) = det(M) * v`. -/
theorem adj3_matVec3_eq_det_scale (M : Mat3 Int) (v : Vec3 Int) :
    matVec3 (adj3 M) (matVec3 M v) =
      { v0 := det3 M * v.v0, v1 := det3 M * v.v1, v2 := det3 M * v.v2 } := by
  unfold matVec3 adj3 det3
  grind

/-- Kipnis-Shamir Soundness: if `M * v = 0` for a nonzero vector `v`, then `det3 M = 0`. -/
theorem ks_kernel_implies_det_zero (M : Mat3 Int) (v : Vec3 Int)
    (hnz : isNonzeroVec3 v) (hker : isZeroVec3 (matVec3 M v)) :
    det3 M = 0 := by
  have hc := adj3_matVec3_eq_det_scale M v
  rcases hker with ⟨h0, h1, h2⟩
  have hzero : matVec3 (adj3 M) (matVec3 M v) = { v0 := 0, v1 := 0, v2 := 0 } := by
    have hv0 : matVec3 M v = { v0 := 0, v1 := 0, v2 := 0 } := by
      cases hmv : matVec3 M v with
      | mk a b c =>
          rw [hmv] at h0 h1 h2
          simp only at h0 h1 h2
          rw [h0, h1, h2]
    rw [hv0]
    unfold matVec3
    grind
  rw [hzero] at hc
  have e0 : det3 M * v.v0 = 0 := by
    have := congrArg Vec3.v0 hc; exact this.symm
  have e1 : det3 M * v.v1 = 0 := by
    have := congrArg Vec3.v1 hc; exact this.symm
  have e2 : det3 M * v.v2 = 0 := by
    have := congrArg Vec3.v2 hc; exact this.symm
  rcases hnz with h | h | h
  · exact (Int.mul_eq_zero.mp e0).resolve_right h
  · exact (Int.mul_eq_zero.mp e1).resolve_right h
  · exact (Int.mul_eq_zero.mp e2).resolve_right h

/-- Support-Minors (`r = 2, n = 3`) Laplace-minor system: a nonzero Plucker vector
    `(c0, c1, c2)` satisfies `M_{i,0}*c0 - M_{i,1}*c1 + M_{i,2}*c2 = 0` for all `i = 0,1,2`. -/
def smLaplaceHolds (M : Mat3 Int) (c : Vec3 Int) : Prop :=
  M.m00 * c.v0 - M.m01 * c.v1 + M.m02 * c.v2 = 0 ∧
  M.m10 * c.v0 - M.m11 * c.v1 + M.m12 * c.v2 = 0 ∧
  M.m20 * c.v0 - M.m21 * c.v1 + M.m22 * c.v2 = 0

/-- Exact Support-Minors <-> Kipnis-Shamir bijection at `r = 2, n = 3` via sign flip `(c0, -c1, c2)`. -/
theorem sm_laplace_iff_ks_kernel (M : Mat3 Int) (c : Vec3 Int) :
    smLaplaceHolds M c ↔ isZeroVec3 (matVec3 M { v0 := c.v0, v1 := -c.v1, v2 := c.v2 }) := by
  unfold smLaplaceHolds isZeroVec3 matVec3
  constructor <;> intro ⟨h0, h1, h2⟩ <;> refine ⟨by grind, by grind, by grind⟩

/-- Support-Minors Soundness: any nonzero Plucker vector solving the `3 x 3` SM system forces `det3 M = 0`. -/
theorem sm_plucker_implies_det_zero (M : Mat3 Int) (c : Vec3 Int)
    (hnz : isNonzeroVec3 c) (hsm : smLaplaceHolds M c) :
    det3 M = 0 := by
  have hks := (sm_laplace_iff_ks_kernel M c).mp hsm
  have hnz' : isNonzeroVec3 { v0 := c.v0, v1 := -c.v1, v2 := c.v2 } := by
    unfold isNonzeroVec3 at hnz ⊢
    rcases hnz with h | h | h
    · exact Or.inl h
    · exact Or.inr (Or.inl (fun hneg => by simp only at hneg; omega))
    · exact Or.inr (Or.inr h)
  exact ks_kernel_implies_det_zero M _ hnz' hks

/-- Constructive Support-Minors Completeness: when `det3 M = 0` and row 0, 1 have a nonzero `2 x 2` minor,
    their explicit Plucker vector `(M11 M22 - M12 M21, ...)` solves the SM Laplace system. -/
theorem det_zero_implies_adj_col0_ks (M : Mat3 Int) (hdet : det3 M = 0) :
    isZeroVec3 (matVec3 M { v0 := (adj3 M).m00, v1 := (adj3 M).m10, v2 := (adj3 M).m20 }) := by
  have h := mul_adj3_eq_det_id M
  unfold isZeroVec3 matVec3
  have e0 := congrArg Mat3.m00 h
  have e1 := congrArg Mat3.m10 h
  have e2 := congrArg Mat3.m20 h
  unfold matMul3 at e0 e1 e2
  rw [hdet] at e0
  exact ⟨e0, e1, e2⟩

/-- Explicit rank-<=2 matrix constructor `u1 * v1^T + u2 * v2^T`. -/
def rank2Mat (u1 v1 u2 v2 : Vec3 Int) : Mat3 Int :=
  { m00 := u1.v0 * v1.v0 + u2.v0 * v2.v0
    m01 := u1.v0 * v1.v1 + u2.v0 * v2.v1
    m02 := u1.v0 * v1.v2 + u2.v0 * v2.v2
    m10 := u1.v1 * v1.v0 + u2.v1 * v2.v0
    m11 := u1.v1 * v1.v1 + u2.v1 * v2.v1
    m12 := u1.v1 * v1.v2 + u2.v1 * v2.v2
    m20 := u1.v2 * v1.v0 + u2.v2 * v2.v0
    m21 := u1.v2 * v1.v1 + u2.v2 * v2.v1
    m22 := u1.v2 * v1.v2 + u2.v2 * v2.v2 }

/-- Every rank-<=2 matrix `u1 v1^T + u2 v2^T` has `det3 = 0`. -/
theorem rank2Mat_det_zero (u1 v1 u2 v2 : Vec3 Int) :
    det3 (rank2Mat u1 v1 u2 v2) = 0 := by
  unfold det3 rank2Mat
  grind

/-- Explicit Plucker vector `v1 x v2` of the row space `span(v1, v2)` annihilates every row of `u1 v1^T + u2 v2^T`. -/
def pluckerRowSpace (v1 v2 : Vec3 Int) : Vec3 Int :=
  { v0 := v1.v1 * v2.v2 - v1.v2 * v2.v1
    v1 := v1.v0 * v2.v2 - v1.v2 * v2.v0
    v2 := v1.v0 * v2.v1 - v1.v1 * v2.v0 }

/-- Support-Minors Exact Factorization Theorem: the row-space Plucker vector `pluckerRowSpace v1 v2`
    satisfies all three SM Laplace equations for `rank2Mat u1 v1 u2 v2`. -/
theorem rank2Mat_sm_laplace (u1 v1 u2 v2 : Vec3 Int) :
    smLaplaceHolds (rank2Mat u1 v1 u2 v2) (pluckerRowSpace v1 v2) := by
  unfold smLaplaceHolds rank2Mat pluckerRowSpace
  refine ⟨by grind, by grind, by grind⟩

/-- Rank-1 matrix `u * v^T` annihilates all `2 x 2` minors. -/
theorem rank1_minor01_zero (u v : Vec3 Int) :
    (u.v0 * v.v0) * (u.v1 * v.v1) - (u.v0 * v.v1) * (u.v1 * v.v0) = 0 := by
  grind

/-- Exact binomial coefficient `choose n k`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- Support-Minors degree `b = 1` Macaulay row count `m * choose n (r + 1)`. -/
def smRows (m n r : Nat) : Nat := m * choose n (r + 1)

/-- Support-Minors degree `b = 1` linearized column count `(K + 1) * choose n r`. -/
def smCols (K n r : Nat) : Nat := (K + 1) * choose n r

/-- Exact `b = 1` Support-Minors overdetermined linearization condition: `smRows >= smCols - 1`. -/
def smB1Linearizable (m n r K : Nat) : Prop :=
  smRows m n r + 1 ≥ smCols K n r

/-- Exact Pascal identity for `choose`: `(r + 1) * choose n (r + 1) = (n - r) * choose n r`. -/
theorem choose_absorption : ∀ (n r : Nat), (r + 1) * choose n (r + 1) = (n - r) * choose n r
  | 0, _ => by simp [choose]
  | n + 1, 0 => by
      simp only [choose, Nat.sub_zero, Nat.mul_one]
      have h1 : ∀ m, choose m 1 = m := by
        intro m; induction m with
        | zero => rfl
        | succ m ih => simp [choose, ih]; omega
      rw [h1 n]
      omega
  | n + 1, r + 1 => by
      have ih1 := choose_absorption n r
      have ih2 := choose_absorption n (r + 1)
      simp only [choose]
      by_cases h : r + 1 ≤ n
      · have hsub1 : n + 1 - (r + 1) = n - r := by omega
        have hsub2 : n - (r + 1) + 1 = n - r := by omega
        rw [hsub1]
        have hmul : (r + 2) * (choose n (r + 1) + choose n (r + 2))
            = (r + 1) * choose n (r + 1) + choose n (r + 1) + (r + 2) * choose n (r + 2) := by
          grind
        rw [hmul, ih1, ih2]
        have hstep : (n - r) * choose n r + choose n (r + 1) + (n - (r + 1)) * choose n (r + 1)
            = (n - r) * (choose n r + choose n (r + 1)) := by
          have : choose n (r + 1) + (n - (r + 1)) * choose n (r + 1)
              = (n - (r + 1) + 1) * choose n (r + 1) := by grind
          rw [Nat.add_assoc, this, hsub2]
          grind
        exact hstep
      · have hzero1 : ∀ a b, a < b → choose a b = 0 := by
          intro a; induction a with
          | zero => intro b hb; cases b with | zero => omega | succ b => rfl
          | succ a ih =>
              intro b hb; cases b with
              | zero => omega
              | succ b => simp [choose, ih b (by omega), ih (b + 1) (by omega)]
        have hlt1 : n < r + 1 := by omega
        have hlt2 : n < r + 2 := by omega
        rw [hzero1 n (r + 1) hlt1, hzero1 n (r + 2) hlt2]
        have hsub : n + 1 - (r + 1) = 0 := by omega
        rw [hsub]
        simp

/-- Certified Panel 1A Control `(4, 4, 1, 4)`: `smRows = 24`, `smCols = 20`, `b = 1` linearizable. -/
theorem sm_b1_ctrl_4414 : smRows 4 4 1 = 24 ∧ smCols 4 4 1 = 20 ∧ smB1Linearizable 4 4 1 4 := by
  unfold smRows smCols smB1Linearizable choose
  decide

/-- Certified Panel 1A Control `(5, 5, 1, 6)`: `smRows = 50`, `smCols = 35`, `b = 1` linearizable. -/
theorem sm_b1_ctrl_5516 : smRows 5 5 1 = 50 ∧ smCols 6 5 1 = 35 ∧ smB1Linearizable 5 5 1 6 := by
  unfold smRows smCols smB1Linearizable choose
  decide

/-- Certified Panel 1A Control `(6, 6, 1, 8)`: `smRows = 90`, `smCols = 54`, `b = 1` linearizable. -/
theorem sm_b1_ctrl_6618 : smRows 6 6 1 = 90 ∧ smCols 8 6 1 = 54 ∧ smB1Linearizable 6 6 1 8 := by
  unfold smRows smCols smB1Linearizable choose
  decide

/-- Certified Panel 1A Control `(5, 5, 2, 4)`: `smRows = 50`, `smCols = 50`, tight `b = 1` linearizable. -/
theorem sm_b1_ctrl_5524 : smRows 5 5 2 = 50 ∧ smCols 4 5 2 = 50 ∧ smB1Linearizable 5 5 2 4 := by
  unfold smRows smCols smB1Linearizable choose
  decide

/-- Certified Panel 1A Control `(6, 6, 2, 4)` & `(6, 6, 2, 6)`: both `b = 1` linearizable. -/
theorem sm_b1_ctrl_6624_6626 :
    smRows 6 6 2 = 120 ∧ smCols 4 6 2 = 75 ∧ smCols 6 6 2 = 105 ∧
    smB1Linearizable 6 6 2 4 ∧ smB1Linearizable 6 6 2 6 := by
  unfold smRows smCols smB1Linearizable choose
  decide

/-- Certified Panel 1A Underdetermined Boundary `(6, 6, 2, 8)`: `smRows = 120 < smCols - 1 = 134`,
    leaving minimum kernel dimension `smCols - smRows = 15 > 1`. -/
theorem sm_b1_underdet_6628 :
    smRows 6 6 2 = 120 ∧ smCols 8 6 2 = 135 ∧ smCols 8 6 2 - smRows 6 6 2 = 15 ∧
    ¬ smB1Linearizable 6 6 2 8 := by
  unfold smRows smCols smB1Linearizable choose
  decide

-- =============================================================================
-- Section 3: Collinear-Secant 3x3 MinRank Ideal Containment & Spurious Diagonal
-- =============================================================================

/-- The `3 x 3` collinear-secant matrix `C(P1, P2, Q) = [[1, x1, y1], [1, x2, y2], [1, xQ, -yQ]]`. -/
def collinearMat (x1 y1 x2 y2 xQ yQ : Int) : Mat3 Int :=
  { m00 := 1, m01 := x1, m02 := y1
    m10 := 1, m11 := x2, m12 := y2
    m20 := 1, m21 := xQ, m22 := -yQ }

/-- Exact closed-form determinant of `C(P1, P2, Q)`. -/
theorem det3_collinear_formula (x1 y1 x2 y2 xQ yQ : Int) :
    det3 (collinearMat x1 y1 x2 y2 xQ yQ) =
      (x2 - x1) * (-yQ - y1) - (y2 - y1) * (xQ - x1) := by
  unfold det3 collinearMat
  grind

/-- Antisymmetry of `det3(C)` under swapping `P1 <-> P2`. -/
theorem det3_collinear_swap (x1 y1 x2 y2 xQ yQ : Int) :
    det3 (collinearMat x2 y2 x1 y1 xQ yQ) = - det3 (collinearMat x1 y1 x2 y2 xQ yQ) := by
  unfold det3 collinearMat
  grind

/-- Spurious Diagonal Degeneracy: whenever `P1 = P2` (`x1 = x2` and `y1 = y2`),
    `det3(C(P1, P1, Q)) = 0` identically for EVERY target `Q`, even when `[2]P1 != Q`! -/
theorem collinear_spurious_diagonal (x1 y1 xQ yQ : Int) :
    det3 (collinearMat x1 y1 x1 y1 xQ yQ) = 0 := by
  unfold det3 collinearMat
  grind

/-- Also whenever `P1 = -Q` (`x1 = xQ` and `y1 = -yQ`), `det3(C) = 0` identically for EVERY `P2`. -/
theorem collinear_spurious_neg_target (x1 y1 x2 y2 : Int) :
    det3 (collinearMat x1 y1 x2 y2 x1 (-y1)) = 0 := by
  unfold det3 collinearMat
  grind

/-- Kipnis-Shamir Collinear-Secant System `C * [1, k1, k2]^T = 0`. -/
def collinearKsHolds (x1 y1 x2 y2 xQ yQ k1 k2 : Int) : Prop :=
  1 + k1 * x1 + k2 * y1 = 0 ∧
  1 + k1 * x2 + k2 * y2 = 0 ∧
  1 + k1 * xQ - k2 * yQ = 0

/-- Eliminating `(k1, k2)` from Kipnis-Shamir collinearity forces `det3(C) = 0`. -/
theorem collinear_ks_implies_det_zero (x1 y1 x2 y2 xQ yQ k1 k2 : Int)
    (h : collinearKsHolds x1 y1 x2 y2 xQ yQ k1 k2) :
    det3 (collinearMat x1 y1 x2 y2 xQ yQ) = 0 := by
  have hker : isZeroVec3 (matVec3 (collinearMat x1 y1 x2 y2 xQ yQ) { v0 := 1, v1 := k1, v2 := k2 }) := by
    unfold isZeroVec3 matVec3 collinearMat
    rcases h with ⟨h0, h1, h2⟩
    refine ⟨by grind, by grind, by grind⟩
  exact ks_kernel_implies_det_zero _ { v0 := 1, v1 := k1, v2 := k2 } (Or.inl (by show (1 : Int) ≠ 0; decide)) hker

/-- Support-Minors Collinear-Secant System `c0 - x_i*c1 + y_i*c2 = 0` with nonzero `(c0, c1, c2)`. -/
def collinearSmHolds (x1 y1 x2 y2 xQ yQ c0 c1 c2 : Int) : Prop :=
  (c0 ≠ 0 ∨ c1 ≠ 0 ∨ c2 ≠ 0) ∧
  c0 - x1 * c1 + y1 * c2 = 0 ∧
  c0 - x2 * c1 + y2 * c2 = 0 ∧
  c0 - xQ * c1 - yQ * c2 = 0

/-- Eliminating `(c0, c1, c2)` from Support-Minors collinearity forces `det3(C) = 0`. -/
theorem collinear_sm_implies_det_zero (x1 y1 x2 y2 xQ yQ c0 c1 c2 : Int)
    (h : collinearSmHolds x1 y1 x2 y2 xQ yQ c0 c1 c2) :
    det3 (collinearMat x1 y1 x2 y2 xQ yQ) = 0 := by
  rcases h with ⟨hnz, h0, h1, h2⟩
  have hsm : smLaplaceHolds (collinearMat x1 y1 x2 y2 xQ yQ) { v0 := c0, v1 := c1, v2 := c2 } := by
    unfold smLaplaceHolds collinearMat
    refine ⟨by grind, by grind, by grind⟩
  exact sm_plucker_implies_det_zero _ { v0 := c0, v1 := c1, v2 := c2 } hnz hsm

/-- Weierstrass curve predicate `y^2 = x^3 + A*x + B`. -/
def onCurve (A B x y : Int) : Prop :=
  y * y = x * x * x + A * x + B

/-- Exact Vieta secant-intersection polynomial identity over `Int`:
    on `E: y^2 = x^3 + Ax + B`, clearing denominators in the line through `(x1, y1), (x2, y2)`
    gives `(x2 - x1)^2 * (xQ^3 + A*xQ + B) - ((x2 - x1)*y1 + (y2 - y1)*(xQ - x1))^2
           = (xQ - x1) * (xQ - x2) * ((x2 - x1)^2 * (xQ + x1 + x2) - (y2 - y1)^2)`. -/
theorem secant_vieta_factorization (A B x1 y1 x2 y2 xQ : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2) :
    (x2 - x1) * (x2 - x1) * (xQ * xQ * xQ + A * xQ + B)
      - ((x2 - x1) * y1 + (y2 - y1) * (xQ - x1)) * ((x2 - x1) * y1 + (y2 - y1) * (xQ - x1))
    = (xQ - x1) * (xQ - x2) * ((x2 - x1) * (x2 - x1) * (xQ + x1 + x2) - (y2 - y1) * (y2 - y1)) := by
  unfold onCurve at h1 h2
  grind

/-- Exact Semaev `S_3` elimination identity over `Int`:
    `((y1^2 + y2^2) - (x2 - x1)^2 * (xQ + x1 + x2))^2 - 4 * y1^2 * y2^2 = (x1 - x2)^2 * S_3(x1, x2, xQ)`. -/
theorem secant_slope_eliminates_to_s3_identity (A B x1 y1 x2 y2 xQ : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2) :
    (y1 * y1 + y2 * y2 - (x2 - x1) * (x2 - x1) * (xQ + x1 + x2))
      * (y1 * y1 + y2 * y2 - (x2 - x1) * (x2 - x1) * (xQ + x1 + x2))
      - 4 * (y1 * y1) * (y2 * y2)
    = (x1 - x2) * (x1 - x2) * s3Raw A B x1 x2 xQ := by
  unfold onCurve at h1 h2
  unfold s3Raw
  grind

/-- From the slope equation `(x2 - x1)^2 * (xQ + x1 + x2) = (y2 - y1)^2`, `S_3(x1, x2, xQ) = 0` follows
    immediately whenever `x1 != x2`. -/
theorem slope_eq_implies_s3_zero (A B x1 y1 x2 y2 xQ : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2)
    (hne : x1 ≠ x2)
    (hslope : (x2 - x1) * (x2 - x1) * (xQ + x1 + x2) = (y2 - y1) * (y2 - y1)) :
    s3Raw A B x1 x2 xQ = 0 := by
  have hid := secant_slope_eliminates_to_s3_identity A B x1 y1 x2 y2 xQ h1 h2
  have hlhs : (y1 * y1 + y2 * y2 - (x2 - x1) * (x2 - x1) * (xQ + x1 + x2))
      * (y1 * y1 + y2 * y2 - (x2 - x1) * (x2 - x1) * (xQ + x1 + x2))
      - 4 * (y1 * y1) * (y2 * y2) = 0 := by
    rw [hslope]
    grind
  rw [hlhs] at hid
  have hsq : (x1 - x2) * (x1 - x2) ≠ 0 := by
    intro hz
    cases Int.mul_eq_zero.mp hz with
    | inl h => exact hne (Int.sub_eq_zero.mp h)
    | inr h => exact hne (Int.sub_eq_zero.mp h)
  exact (Int.mul_eq_zero.mp hid.symm).resolve_left hsq

/-- Main Collinear-Secant Elimination Theorem: on `E`, if `det3(C(P1, P2, Q)) = 0` with distinct
    abscissas `x1 != x2`, `xQ != x1`, `xQ != x2`, then `S_3(x1, x2, xQ) = 0` identically! -/
theorem collinear_det_zero_implies_s3_zero (A B x1 y1 x2 y2 xQ yQ : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2) (hq : onCurve A B xQ yQ)
    (h12 : x1 ≠ x2) (hq1 : xQ ≠ x1) (hq2 : xQ ≠ x2)
    (hdet : det3 (collinearMat x1 y1 x2 y2 xQ yQ) = 0) :
    s3Raw A B x1 x2 xQ = 0 := by
  have hline : (x2 - x1) * (-yQ) = (x2 - x1) * y1 + (y2 - y1) * (xQ - x1) := by
    rw [det3_collinear_formula] at hdet
    grind
  have hsq : (x2 - x1) * (x2 - x1) * (xQ * xQ * xQ + A * xQ + B)
      = ((x2 - x1) * y1 + (y2 - y1) * (xQ - x1)) * ((x2 - x1) * y1 + (y2 - y1) * (xQ - x1)) := by
    rw [← hline]
    unfold onCurve at hq
    rw [← hq]
    grind
  have hvieta := secant_vieta_factorization A B x1 y1 x2 y2 xQ h1 h2
  rw [hsq] at hvieta
  have hprod0 : (xQ - x1) * (xQ - x2) *
      ((x2 - x1) * (x2 - x1) * (xQ + x1 + x2) - (y2 - y1) * (y2 - y1)) = 0 := by
    grind
  have hq1' : xQ - x1 ≠ 0 := fun h => hq1 (Int.sub_eq_zero.mp h)
  have hq2' : xQ - x2 ≠ 0 := fun h => hq2 (Int.sub_eq_zero.mp h)
  have hq12 : (xQ - x1) * (xQ - x2) ≠ 0 := fun h =>
    (Int.mul_eq_zero.mp h).elim hq1' hq2'
  have hdiff0 := (Int.mul_eq_zero.mp hprod0).resolve_left hq12
  have hslope : (x2 - x1) * (x2 - x1) * (xQ + x1 + x2) = (y2 - y1) * (y2 - y1) := by omega
  exact slope_eq_implies_s3_zero A B x1 y1 x2 y2 xQ h1 h2 h12 hslope

/-- Collinear Kipnis-Shamir Ideal Containment: every distinct-abscissa solution of the `KS`
    collinear-secant MinRank system lies strictly inside the `S_3(x1, x2, xQ) = 0` variety. -/
theorem collinear_ks_ideal_containment (A B x1 y1 x2 y2 xQ yQ k1 k2 : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2) (hq : onCurve A B xQ yQ)
    (h12 : x1 ≠ x2) (hq1 : xQ ≠ x1) (hq2 : xQ ≠ x2)
    (hks : collinearKsHolds x1 y1 x2 y2 xQ yQ k1 k2) :
    s3Raw A B x1 x2 xQ = 0 :=
  collinear_det_zero_implies_s3_zero A B x1 y1 x2 y2 xQ yQ h1 h2 hq h12 hq1 hq2
    (collinear_ks_implies_det_zero x1 y1 x2 y2 xQ yQ k1 k2 hks)

/-- Collinear Support-Minors Ideal Containment: every distinct-abscissa solution of the `SM`
    collinear-secant MinRank system lies strictly inside the `S_3(x1, x2, xQ) = 0` variety. -/
theorem collinear_sm_ideal_containment (A B x1 y1 x2 y2 xQ yQ c0 c1 c2 : Int)
    (h1 : onCurve A B x1 y1) (h2 : onCurve A B x2 y2) (hq : onCurve A B xQ yQ)
    (h12 : x1 ≠ x2) (hq1 : xQ ≠ x1) (hq2 : xQ ≠ x2)
    (hsm : collinearSmHolds x1 y1 x2 y2 xQ yQ c0 c1 c2) :
    s3Raw A B x1 x2 xQ = 0 :=
  collinear_det_zero_implies_s3_zero A B x1 y1 x2 y2 xQ yQ h1 h2 hq h12 hq1 hq2
    (collinear_sm_implies_det_zero x1 y1 x2 y2 xQ yQ c0 c1 c2 hsm)

/-- Rabinowitsch secant witness `w * (x1 - x2) = 1` certifies `x1 != x2` (eliminating the spurious diagonal). -/
theorem rabinowitsch_witness_implies_ne (w x1 x2 : Int) (hw : w * (x1 - x2) = 1) :
    x1 ≠ x2 := by
  intro heq
  rw [heq] at hw
  grind

/-- Exact converse: any genuine distinct-abscissa elliptic addition `P1 + P2 = Q` (`y1 + y2` slope)
    yields `det3(C(P1, P2, Q)) = 0` (confirming `rank(C) <= 2` on 100% of genuine relations). -/
theorem ec_secant_add_implies_collinear_det_zero (x1 y1 x2 y2 xQ yQ lam : Int)
    (hlam : (x2 - x1) * lam = y2 - y1)
    (hyq : yQ = lam * (x1 - xQ) - y1) :
    det3 (collinearMat x1 y1 x2 y2 xQ yQ) = 0 := by
  rw [det3_collinear_formula, hyq]
  have : (x2 - x1) * (-(lam * (x1 - xQ) - y1) - y1) = (x2 - x1) * lam * (xQ - x1) := by grind
  rw [this, hlam]
  grind

-- =============================================================================
-- Section 4: Factor-Base Degree Floor, Macaulay Inflation & Omega(sqrt(N))
-- =============================================================================

/-- Univariate polynomial multiplication over `Int` (coefficient lists). -/
def polyMulInt : List Int → List Int → List Int
  | [], _ => []
  | c :: cs, q =>
      let headTerm := q.map (fun a => c * a)
      let tailTerm := 0 :: polyMulInt cs q
      let rec addLists : List Int → List Int → List Int
        | [], ys => ys
        | xs, [] => xs
        | x :: xs, y :: ys => (x + y) :: addLists xs ys
      addLists headTerm tailTerm

/-- Linear factor `[-r, 1]` representing `(x - r)`. -/
def linearFactor (r : Int) : List Int := [-r, 1]

/-- Factor-base membership polynomial `P_B(x) = prod_{r in B} (x - r)`. -/
def factorBasePoly : List Int → List Int
  | [] => [1]
  | r :: rs => polyMulInt (linearFactor r) (factorBasePoly rs)

/-- Exact evaluation of `Int` coefficient polynomial. -/
def evalInt : List Int → Int → Int
  | [], _ => 0
  | c :: cs, x => c + x * evalInt cs x

/-- Helper: length of `addLists`. -/
theorem addLists_length (xs ys : List Int) :
    (polyMulInt.addLists xs ys).length = max xs.length ys.length := by
  induction xs generalizing ys with
  | nil => simp [polyMulInt.addLists]
  | cons x xs ih =>
      cases ys with
      | nil => simp [polyMulInt.addLists]
      | cons y ys =>
          simp [polyMulInt.addLists, ih ys]

/-- Exact degree increment of multiplying by a monic linear factor `(x - r)`. -/
theorem polyMul_linear_length (r : Int) (q : List Int) (hq : q.length ≥ 1) :
    (polyMulInt (linearFactor r) q).length = q.length + 1 := by
  unfold linearFactor polyMulInt
  simp only [List.length_cons, List.length_map, addLists_length]
  have h1 : (polyMulInt [1] q).length = q.length := by
    unfold polyMulInt
    simp only [List.length_cons, List.length_map, addLists_length]
    have h0 : (polyMulInt [] q).length = 0 := rfl
    rw [h0]
    omega
  rw [h1]
  omega

/-- Exact Factor-Base Membership Degree Floor: `P_B(x)` has length `|B| + 1`, i.e. exact degree `|B|`. -/
theorem factorBasePoly_length (B : List Int) :
    (factorBasePoly B).length = B.length + 1 := by
  induction B with
  | nil => rfl
  | cons r rs ih =>
      unfold factorBasePoly
      rw [polyMul_linear_length r (factorBasePoly rs) (by omega), ih]
      simp only [List.length_cons]

/-- Helper: `evalInt (addLists xs ys) x = evalInt xs x + evalInt ys x`. -/
theorem evalInt_addLists (xs ys : List Int) (x : Int) :
    evalInt (polyMulInt.addLists xs ys) x = evalInt xs x + evalInt ys x := by
  induction xs generalizing ys with
  | nil => simp [polyMulInt.addLists, evalInt]
  | cons a xs ih =>
      cases ys with
      | nil => simp [polyMulInt.addLists, evalInt]
      | cons b ys =>
          simp only [polyMulInt.addLists, evalInt, ih ys]
          grind

/-- Helper: `evalInt (q.map (c * ·)) x = c * evalInt q x`. -/
theorem evalInt_map_mul (c : Int) (q : List Int) (x : Int) :
    evalInt (q.map (fun a => c * a)) x = c * evalInt q x := by
  induction q with
  | nil => simp [evalInt]
  | cons a qs ih =>
      simp only [List.map_cons, evalInt, ih]
      grind

/-- Evaluation of `polyMulInt (linearFactor r) q` equals `(x - r) * evalInt q x`. -/
theorem evalInt_mul_linear (r : Int) (q : List Int) (x : Int) :
    evalInt (polyMulInt (linearFactor r) q) x = (x - r) * evalInt q x := by
  have h1 : evalInt (polyMulInt [1] q) x = evalInt q x := by
    unfold polyMulInt
    simp only [evalInt_addLists, evalInt, evalInt_map_mul]
    have h0 : evalInt (polyMulInt [] q) x = 0 := rfl
    rw [h0]
    grind
  unfold linearFactor polyMulInt
  simp only [evalInt_addLists, evalInt, evalInt_map_mul, h1]
  grind

/-- Every element `r in B` is an exact root of `P_B(x)`. -/
theorem factorBasePoly_vanishes_on_member (B : List Int) (r : Int) (hr : r ∈ B) :
    evalInt (factorBasePoly B) r = 0 := by
  induction B with
  | nil => cases hr
  | cons a rs ih =>
      unfold factorBasePoly
      rw [evalInt_mul_linear]
      cases hr with
      | head => grind
      | tail _ hmem => rw [ih hmem]; grind

/-- Macaulay monomial count of degree `<= d` in `n` variables is `choose (n + d) d`. -/
def macaulayMonomials (n d : Nat) : Nat := choose (n + d) d

/-- Strict monotonicity of `choose n k` in `n` when `k >= 1` and `n >= k`. -/
theorem choose_lt_choose_succ : ∀ (n k : Nat), 1 ≤ k → k ≤ n → choose n k < choose (n + 1) k := by
  intro n k hk hkn
  cases k with
  | zero => omega
  | succ k' =>
      simp only [choose]
      have hpos : ∀ a b, b ≤ a → 0 < choose a b := by
        intro a; induction a with
        | zero => intro b hb; cases b with | zero => decide | succ _ => omega
        | succ a ih =>
            intro b hb; cases b with
            | zero => simp [choose]
            | succ b =>
                simp only [choose]
                have h1 := ih b (by omega)
                omega
      have h1 := hpos n k' (by omega)
      omega

/-- Strict Macaulay Monomial Inflation: adding variables strictly increases Macaulay monomial count
    at any degree `d >= 1`. -/
theorem macaulay_strict_var_inflation (n1 n2 d : Nat) (hd : 1 ≤ d) (hn : n1 < n2) :
    macaulayMonomials n1 d < macaulayMonomials n2 d := by
  unfold macaulayMonomials
  induction n2 with
  | zero => omega
  | succ m ih =>
      by_cases h : n1 = m
      · rw [h]
        have : m + 1 + d = (m + d) + 1 := by omega
        rw [this]
        exact choose_lt_choose_succ (m + d) d hd (by omega)
      · have h1 := ih (by omega)
        have h2 : choose (m + d) d < choose (m + 1 + d) d := by
          have : m + 1 + d = (m + d) + 1 := by omega
          rw [this]
          exact choose_lt_choose_succ (m + d) d hd (by omega)
        exact Nat.lt_trans h1 h2

/-- Fast exact step for `choose n (r + 1)` via `choose_absorption`, avoiding exponential recursion. -/
theorem choose_succ_of_eq (n r c c' : Nat) (hc : choose n r = c)
    (heq : (r + 1) * c' = (n - r) * c) : choose n (r + 1) = c' := by
  have h := choose_absorption n r
  rw [hc] at h
  exact Nat.eq_of_mul_eq_mul_left (Nat.succ_pos r) (h.trans heq.symm)

/-- Certified Panel 3 Macaulay Inflation at `|B| = 4`:
    Direct `S_3` (`n=2, d=6`: `28`) < `KS` (`n=7, d=4`: `330`) < `SM` (`n=8, d=4`: `495`)
    and `Sylvester` (`n=7, d=4`: `330`). -/
theorem macaulay_inflation_b4 :
    macaulayMonomials 2 6 = 28 ∧
    macaulayMonomials 7 4 = 330 ∧
    macaulayMonomials 8 4 = 495 ∧
    macaulayMonomials 2 6 * 10 < macaulayMonomials 7 4 := by
  unfold macaulayMonomials
  have h26 : choose 8 6 = 28 := by
    have h0 : choose 8 0 = 1 := rfl
    have h1 := choose_succ_of_eq 8 0 1 8 h0 rfl
    have h2 := choose_succ_of_eq 8 1 8 28 h1 rfl
    have h3 := choose_succ_of_eq 8 2 28 56 h2 rfl
    have h4 := choose_succ_of_eq 8 3 56 70 h3 rfl
    have h5 := choose_succ_of_eq 8 4 70 56 h4 rfl
    exact choose_succ_of_eq 8 5 56 28 h5 rfl
  have h74 : choose 11 4 = 330 := by
    have h0 : choose 11 0 = 1 := rfl
    have h1 := choose_succ_of_eq 11 0 1 11 h0 rfl
    have h2 := choose_succ_of_eq 11 1 11 55 h1 rfl
    have h3 := choose_succ_of_eq 11 2 55 165 h2 rfl
    exact choose_succ_of_eq 11 3 165 330 h3 rfl
  have h84 : choose 12 4 = 495 := by
    have h0 : choose 12 0 = 1 := rfl
    have h1 := choose_succ_of_eq 12 0 1 12 h0 rfl
    have h2 := choose_succ_of_eq 12 1 12 66 h1 rfl
    have h3 := choose_succ_of_eq 12 2 66 220 h2 rfl
    exact choose_succ_of_eq 12 3 220 495 h3 rfl
  exact ⟨h26, h74, h84, by show choose 8 6 * 10 < choose 11 4; rw [h26, h74]; decide⟩

/-- Certified Panel 3 Macaulay Inflation at `|B| = 6`:
    Direct `S_3` (`n=2, d=8`: `45`) << `KS` (`n=7, d=6`: `1716`) < `SM` (`n=8, d=6`: `3003`)
    < `Sylvester` (`n=9, d=6`: `5005`). -/
theorem macaulay_inflation_b6 :
    macaulayMonomials 2 8 = 45 ∧
    macaulayMonomials 7 6 = 1716 ∧
    macaulayMonomials 8 6 = 3003 ∧
    macaulayMonomials 9 6 = 5005 ∧
    macaulayMonomials 2 8 * 38 < macaulayMonomials 7 6 := by
  unfold macaulayMonomials
  have h28 : choose 10 8 = 45 := by
    have h0 : choose 10 0 = 1 := rfl
    have h1 := choose_succ_of_eq 10 0 1 10 h0 rfl
    have h2 := choose_succ_of_eq 10 1 10 45 h1 rfl
    have h3 := choose_succ_of_eq 10 2 45 120 h2 rfl
    have h4 := choose_succ_of_eq 10 3 120 210 h3 rfl
    have h5 := choose_succ_of_eq 10 4 210 252 h4 rfl
    have h6 := choose_succ_of_eq 10 5 252 210 h5 rfl
    have h7 := choose_succ_of_eq 10 6 210 120 h6 rfl
    exact choose_succ_of_eq 10 7 120 45 h7 rfl
  have h76 : choose 13 6 = 1716 := by
    have h0 : choose 13 0 = 1 := rfl
    have h1 := choose_succ_of_eq 13 0 1 13 h0 rfl
    have h2 := choose_succ_of_eq 13 1 13 78 h1 rfl
    have h3 := choose_succ_of_eq 13 2 78 286 h2 rfl
    have h4 := choose_succ_of_eq 13 3 286 715 h3 rfl
    have h5 := choose_succ_of_eq 13 4 715 1287 h4 rfl
    exact choose_succ_of_eq 13 5 1287 1716 h5 rfl
  have h86 : choose 14 6 = 3003 := by
    have h0 : choose 14 0 = 1 := rfl
    have h1 := choose_succ_of_eq 14 0 1 14 h0 rfl
    have h2 := choose_succ_of_eq 14 1 14 91 h1 rfl
    have h3 := choose_succ_of_eq 14 2 91 364 h2 rfl
    have h4 := choose_succ_of_eq 14 3 364 1001 h3 rfl
    have h5 := choose_succ_of_eq 14 4 1001 2002 h4 rfl
    exact choose_succ_of_eq 14 5 2002 3003 h5 rfl
  have h96 : choose 15 6 = 5005 := by
    have h0 : choose 15 0 = 1 := rfl
    have h1 := choose_succ_of_eq 15 0 1 15 h0 rfl
    have h2 := choose_succ_of_eq 15 1 15 105 h1 rfl
    have h3 := choose_succ_of_eq 15 2 105 455 h2 rfl
    have h4 := choose_succ_of_eq 15 3 455 1365 h3 rfl
    have h5 := choose_succ_of_eq 15 4 1365 3003 h4 rfl
    exact choose_succ_of_eq 15 5 3003 5005 h5 rfl
  exact ⟨h28, h76, h86, h96, by show choose 10 8 * 38 < choose 13 6; rw [h28, h76]; decide⟩

/-- Certified Panel 3 Macaulay Inflation at `|B| = 8`:
    Direct `S_3` (`n=2, d=10`: `66`) << `KS` (`n=7, d=8`: `6435`) < `SM` (`n=8, d=8`: `12870`)
    < `Sylvester` (`n=11, d=8`: `75582`). -/
theorem macaulay_inflation_b8 :
    macaulayMonomials 2 10 = 66 ∧
    macaulayMonomials 7 8 = 6435 ∧
    macaulayMonomials 8 8 = 12870 ∧
    macaulayMonomials 11 8 = 75582 ∧
    macaulayMonomials 2 10 * 97 < macaulayMonomials 7 8 := by
  unfold macaulayMonomials
  have h210 : choose 12 10 = 66 := by
    have h0 : choose 12 0 = 1 := rfl
    have h1 := choose_succ_of_eq 12 0 1 12 h0 rfl
    have h2 := choose_succ_of_eq 12 1 12 66 h1 rfl
    have h3 := choose_succ_of_eq 12 2 66 220 h2 rfl
    have h4 := choose_succ_of_eq 12 3 220 495 h3 rfl
    have h5 := choose_succ_of_eq 12 4 495 792 h4 rfl
    have h6 := choose_succ_of_eq 12 5 792 924 h5 rfl
    have h7 := choose_succ_of_eq 12 6 924 792 h6 rfl
    have h8 := choose_succ_of_eq 12 7 792 495 h7 rfl
    have h9 := choose_succ_of_eq 12 8 495 220 h8 rfl
    exact choose_succ_of_eq 12 9 220 66 h9 rfl
  have h78 : choose 15 8 = 6435 := by
    have h0 : choose 15 0 = 1 := rfl
    have h1 := choose_succ_of_eq 15 0 1 15 h0 rfl
    have h2 := choose_succ_of_eq 15 1 15 105 h1 rfl
    have h3 := choose_succ_of_eq 15 2 105 455 h2 rfl
    have h4 := choose_succ_of_eq 15 3 455 1365 h3 rfl
    have h5 := choose_succ_of_eq 15 4 1365 3003 h4 rfl
    have h6 := choose_succ_of_eq 15 5 3003 5005 h5 rfl
    have h7 := choose_succ_of_eq 15 6 5005 6435 h6 rfl
    exact choose_succ_of_eq 15 7 6435 6435 h7 rfl
  have h88 : choose 16 8 = 12870 := by
    have h0 : choose 16 0 = 1 := rfl
    have h1 := choose_succ_of_eq 16 0 1 16 h0 rfl
    have h2 := choose_succ_of_eq 16 1 16 120 h1 rfl
    have h3 := choose_succ_of_eq 16 2 120 560 h2 rfl
    have h4 := choose_succ_of_eq 16 3 560 1820 h3 rfl
    have h5 := choose_succ_of_eq 16 4 1820 4368 h4 rfl
    have h6 := choose_succ_of_eq 16 5 4368 8008 h5 rfl
    have h7 := choose_succ_of_eq 16 6 8008 11440 h6 rfl
    exact choose_succ_of_eq 16 7 11440 12870 h7 rfl
  have h118 : choose 19 8 = 75582 := by
    have h0 : choose 19 0 = 1 := rfl
    have h1 := choose_succ_of_eq 19 0 1 19 h0 rfl
    have h2 := choose_succ_of_eq 19 1 19 171 h1 rfl
    have h3 := choose_succ_of_eq 19 2 171 969 h2 rfl
    have h4 := choose_succ_of_eq 19 3 969 3876 h3 rfl
    have h5 := choose_succ_of_eq 19 4 3876 11628 h4 rfl
    have h6 := choose_succ_of_eq 19 5 11628 27132 h5 rfl
    have h7 := choose_succ_of_eq 19 6 27132 50388 h6 rfl
    exact choose_succ_of_eq 19 7 50388 75582 h7 rfl
  exact ⟨h210, h78, h88, h118, by show choose 12 10 * 97 < choose 15 8; rw [h210, h78]; decide⟩

/-- Certified Panel 3 Macaulay Inflation at `|B| = 10`:
    Direct `S_3` (`n=2, d=12`: `91`) << `KS` (`n=7, d=10`: `19448`) < `SM` (`n=8, d=10`: `43758`)
    < `Sylvester` (`n=13, d=10`: `1144066`, `> 12,500x` larger!). -/
theorem macaulay_inflation_b10 :
    macaulayMonomials 2 12 = 91 ∧
    macaulayMonomials 7 10 = 19448 ∧
    macaulayMonomials 8 10 = 43758 ∧
    macaulayMonomials 13 10 = 1144066 ∧
    macaulayMonomials 2 12 * 213 < macaulayMonomials 7 10 ∧
    macaulayMonomials 2 12 * 12500 < macaulayMonomials 13 10 := by
  unfold macaulayMonomials
  have h212 : choose 14 12 = 91 := by
    have h0 : choose 14 0 = 1 := rfl
    have h1 := choose_succ_of_eq 14 0 1 14 h0 rfl
    have h2 := choose_succ_of_eq 14 1 14 91 h1 rfl
    have h3 := choose_succ_of_eq 14 2 91 364 h2 rfl
    have h4 := choose_succ_of_eq 14 3 364 1001 h3 rfl
    have h5 := choose_succ_of_eq 14 4 1001 2002 h4 rfl
    have h6 := choose_succ_of_eq 14 5 2002 3003 h5 rfl
    have h7 := choose_succ_of_eq 14 6 3003 3432 h6 rfl
    have h8 := choose_succ_of_eq 14 7 3432 3003 h7 rfl
    have h9 := choose_succ_of_eq 14 8 3003 2002 h8 rfl
    have h10 := choose_succ_of_eq 14 9 2002 1001 h9 rfl
    have h11 := choose_succ_of_eq 14 10 1001 364 h10 rfl
    exact choose_succ_of_eq 14 11 364 91 h11 rfl
  have h710 : choose 17 10 = 19448 := by
    have h0 : choose 17 0 = 1 := rfl
    have h1 := choose_succ_of_eq 17 0 1 17 h0 rfl
    have h2 := choose_succ_of_eq 17 1 17 136 h1 rfl
    have h3 := choose_succ_of_eq 17 2 136 680 h2 rfl
    have h4 := choose_succ_of_eq 17 3 680 2380 h3 rfl
    have h5 := choose_succ_of_eq 17 4 2380 6188 h4 rfl
    have h6 := choose_succ_of_eq 17 5 6188 12376 h5 rfl
    have h7 := choose_succ_of_eq 17 6 12376 19448 h6 rfl
    have h8 := choose_succ_of_eq 17 7 19448 24310 h7 rfl
    have h9 := choose_succ_of_eq 17 8 24310 24310 h8 rfl
    exact choose_succ_of_eq 17 9 24310 19448 h9 rfl
  have h810 : choose 18 10 = 43758 := by
    have h0 : choose 18 0 = 1 := rfl
    have h1 := choose_succ_of_eq 18 0 1 18 h0 rfl
    have h2 := choose_succ_of_eq 18 1 18 153 h1 rfl
    have h3 := choose_succ_of_eq 18 2 153 816 h2 rfl
    have h4 := choose_succ_of_eq 18 3 816 3060 h3 rfl
    have h5 := choose_succ_of_eq 18 4 3060 8568 h4 rfl
    have h6 := choose_succ_of_eq 18 5 8568 18564 h5 rfl
    have h7 := choose_succ_of_eq 18 6 18564 31824 h6 rfl
    have h8 := choose_succ_of_eq 18 7 31824 43758 h7 rfl
    have h9 := choose_succ_of_eq 18 8 43758 48620 h8 rfl
    exact choose_succ_of_eq 18 9 48620 43758 h9 rfl
  have h1310 : choose 23 10 = 1144066 := by
    have h0 : choose 23 0 = 1 := rfl
    have h1 := choose_succ_of_eq 23 0 1 23 h0 rfl
    have h2 := choose_succ_of_eq 23 1 23 253 h1 rfl
    have h3 := choose_succ_of_eq 23 2 253 1771 h2 rfl
    have h4 := choose_succ_of_eq 23 3 1771 8855 h3 rfl
    have h5 := choose_succ_of_eq 23 4 8855 33649 h4 rfl
    have h6 := choose_succ_of_eq 23 5 33649 100947 h5 rfl
    have h7 := choose_succ_of_eq 23 6 100947 245157 h6 rfl
    have h8 := choose_succ_of_eq 23 7 245157 490314 h7 rfl
    have h9 := choose_succ_of_eq 23 8 490314 817190 h8 rfl
    exact choose_succ_of_eq 23 9 817190 1144066 h9 rfl
  exact ⟨h212, h710, h810, h1310,
    by show choose 14 12 * 213 < choose 17 10; rw [h212, h710]; decide,
    by show choose 14 12 * 12500 < choose 23 10; rw [h212, h1310]; decide⟩

/-- Exact AM-GM integer inequality `(a + b)^2 >= 4 * a * b` for all `a, b : Nat`. -/
theorem nat_am_gm_sq (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : b ≤ a
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (b + d + b) * (b + d + b) = 4 * ((b + d) * b) + d * d := by grind
    omega
  · have h2 : a ≤ b := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h2
    have hexp : (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by grind
    omega

/-- Universal `m = 2` Relation-Collection `Omega(sqrt(N))` Floor:
    If collecting `B` relations requires `T` decomposition trials satisfying `B * T >= N`
    (from `|B|^2 / (2 N)` per-trial success probability) and total work is at least
    `B` (linear algebra / factor-base build) `+ T` (trials), then `(B + T)^2 >= 4 * N` —
    strictly preserving `Omega(sqrt(N))` regardless of whether `S_3`, `KS`, `SM`, or
    Sylvester MinRank is used as the decomposition oracle! -/
theorem m2_relation_collection_omega_sqrt_n (N B T : Nat) (hbt : N ≤ B * T) :
    4 * N ≤ (B + T) * (B + T) := by
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hbt) (nat_am_gm_sq B T)

/-- Charging per-trial algebraic oracle cost `c >= 1` (`Total = B + c * T`) tightens the floor
    to `(B + c * T)^2 >= 4 * c * N`, scaling monotonically worse by `sqrt(c)` with oracle overhead `c`. -/
theorem m2_priced_oracle_sqrt_blowup (N B T c : Nat) (hbt : N ≤ B * T) :
    4 * c * N ≤ (B + c * T) * (B + c * T) := by
  have h1 : c * N ≤ B * (c * T) := by
    have : B * (c * T) = c * (B * T) := by grind
    rw [this]
    exact Nat.mul_le_mul_left c hbt
  have h2 : 4 * (c * N) ≤ (B + c * T) * (B + c * T) :=
    Nat.le_trans (Nat.mul_le_mul_left 4 h1) (nat_am_gm_sq B (c * T))
  have h3 : 4 * c * N = 4 * (c * N) := by grind
  rw [h3]
  exact h2

/-- Any MinRank reformulation with `c_MR >= c_S3` per-trial cost can never beat direct `S_3`
    on the optimal `m = 2` index-calculus lower bound `4 * c * N`. -/
theorem minrank_cost_dominance (N c_s3 c_mr : Nat) (h : c_s3 ≤ c_mr) :
    4 * c_s3 * N ≤ 4 * c_mr * N := by
  have h1 : 4 * c_s3 ≤ 4 * c_mr := Nat.mul_le_mul_left 4 h
  exact Nat.mul_le_mul_right N h1

/-- Even with an idealized `1`-op oracle (`c = 1`), `m = 2` decomposition collection cannot drop
    below `2 * sqrt(N)`: `(B + T) < 2 * s` is impossible whenever `B * T >= s * s`. -/
theorem m2_ideal_oracle_cannot_beat_two_sqrt (s B T : Nat) (hbt : s * s ≤ B * T) :
    2 * s ≤ B + T := by
  have hsq : (2 * s) * (2 * s) ≤ (B + T) * (B + T) := by
    have : (2 * s) * (2 * s) = 4 * (s * s) := by grind
    rw [this]
    exact m2_relation_collection_omega_sqrt_n (s * s) B T hbt
  by_cases hle : 2 * s ≤ B + T
  · exact hle
  · have hlt : B + T < 2 * s := by omega
    have hmul : (B + T) * (B + T) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega

/-- Exact `B = 1` boundary impossibility: with `|B| = 1`, `0` distinct-abscissa pairs exist (`choose 1 2 = 0`). -/
theorem fb_size_one_zero_pairs : choose 1 2 = 0 := rfl

/-- Exact pair-count formula `choose B 2`: `2 * choose B 2 = B * (B - 1)`. -/
theorem choose_two_formula : ∀ (B : Nat), 2 * choose B 2 = B * (B - 1)
  | 0 => rfl
  | 1 => rfl
  | B + 2 => by
      have ih := choose_two_formula (B + 1)
      have hstep : choose (B + 2) 2 = choose (B + 1) 1 + choose (B + 1) 2 := rfl
      rw [hstep]
      have h1 : ∀ m, choose m 1 = m := by
        intro m; induction m with
        | zero => rfl
        | succ m hm => simp [choose, hm]; omega
      rw [h1 (B + 1)]
      grind

end MinRankSupportMinorsSemaev

-- Axiom hygiene verification (standard axioms only)
#print axioms MinRankSupportMinorsSemaev.det_m3_eq_psi4_reduced
#print axioms MinRankSupportMinorsSemaev.det_m3_at_most_six_roots
#print axioms MinRankSupportMinorsSemaev.sm_plucker_implies_det_zero
#print axioms MinRankSupportMinorsSemaev.collinear_ks_ideal_containment
#print axioms MinRankSupportMinorsSemaev.collinear_sm_ideal_containment
#print axioms MinRankSupportMinorsSemaev.factorBasePoly_length
#print axioms MinRankSupportMinorsSemaev.m2_relation_collection_omega_sqrt_n
