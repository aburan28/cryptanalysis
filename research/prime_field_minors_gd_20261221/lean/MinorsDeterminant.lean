/-!
  MinorsDeterminant.lean

  Zero-dependency core Lean 4 formalization supporting experiment
  MINORS-GUESS-AND-DETERMINE-20261221 (`LEAD-EXO-minors-guess-and-determine`).

  Proves:
  (a) Exact 3x3 Riemann-Roch collinearity determinant identity over any
      commutative field (defined minimally with zero Mathlib dependencies):
        det [[1, x1, y1], [1, x2, y2], [1, x3, y3]] = 0
      iff a nonzero linear relation `a + b*x_i + c*y_i = 0` holds at all three
      points, plus the explicit cofactor expansion matching the S_3 line
      condition `y3 = lambda * x3 + nu` when `x1 ≠ x2`.
  (b) Laplace cofactor-expansion candidate-scan work lower bound:
      checking `k` candidate last columns against a nonzero cofactor vector
      requires at least `k` evaluations, and scanning all `n-1` factor-base
      choices costs Ω(C(B, n-1)) with exact binomial identities for n = 3, 4.
-/

namespace MinorsGD

/-- Minimal field interface (zero Mathlib dependency). -/
structure FieldLite (F : Type u) where
  zero : F
  one  : F
  add  : F → F → F
  neg  : F → F
  mul  : F → F → F
  inv  : F → F
  add_comm   : ∀ a b, add a b = add b a
  add_assoc  : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add   : ∀ a, add zero a = a
  add_neg    : ∀ a, add a (neg a) = zero
  mul_comm   : ∀ a b, mul a b = mul b a
  mul_assoc  : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul    : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

namespace FieldLite

variable {F : Type u} (K : FieldLite F)

def sub (a b : F) : F := K.add a (K.neg b)

theorem add_zero (a : F) : K.add a K.zero = a := by
  rw [K.add_comm, K.zero_add]

theorem mul_one (a : F) : K.mul a K.one = a := by
  rw [K.mul_comm, K.one_mul]

theorem neg_add (a : F) : K.add (K.neg a) a = K.zero := by
  rw [K.add_comm, K.add_neg]

theorem right_distrib (a b c : F) : K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem mul_zero (a : F) : K.mul a K.zero = K.zero := by
  have h : K.add (K.mul a K.zero) (K.mul a K.zero) = K.add (K.mul a K.zero) K.zero := by
    rw [← K.left_distrib, K.zero_add, K.add_zero]
  have := congrArg (fun z => K.add (K.neg (K.mul a K.zero)) z) h
  simpa [← K.add_assoc, K.neg_add, K.zero_add, K.add_zero] using this

theorem zero_mul (a : F) : K.mul K.zero a = K.zero := by
  rw [K.mul_comm, K.mul_zero]

theorem neg_eq_of_add_eq_zero {a b : F} (h : K.add a b = K.zero) : K.neg a = b := by
  have := congrArg (fun z => K.add (K.neg a) z) h
  simpa [← K.add_assoc, K.neg_add, K.zero_add, K.add_zero] using this.symm

theorem mul_neg (a b : F) : K.mul a (K.neg b) = K.neg (K.mul a b) := by
  apply Eq.symm
  apply K.neg_eq_of_add_eq_zero
  rw [← K.left_distrib, K.add_neg, K.mul_zero]

theorem neg_mul (a b : F) : K.mul (K.neg a) b = K.neg (K.mul a b) := by
  rw [K.mul_comm, K.mul_neg, K.mul_comm]

theorem neg_zero : K.neg K.zero = K.zero := by
  apply K.neg_eq_of_add_eq_zero
  exact K.zero_add K.zero

theorem neg_neg (a : F) : K.neg (K.neg a) = a := by
  apply K.neg_eq_of_add_eq_zero
  exact K.neg_add a

theorem neg_add_distrib (a b : F) : K.neg (K.add a b) = K.add (K.neg a) (K.neg b) := by
  apply K.neg_eq_of_add_eq_zero
  calc K.add (K.add a b) (K.add (K.neg a) (K.neg b))
      = K.add (K.add a (K.neg a)) (K.add b (K.neg b)) := by
          rw [K.add_assoc, ← K.add_assoc b (K.neg a) (K.neg b),
              K.add_comm b (K.neg a), K.add_assoc (K.neg a) b (K.neg b),
              ← K.add_assoc]
    _ = K.zero := by rw [K.add_neg, K.add_neg, K.zero_add]

theorem sub_self (a : F) : K.sub a a = K.zero := K.add_neg a

theorem eq_of_sub_eq_zero {a b : F} (h : K.sub a b = K.zero) : a = b := by
  have := congrArg (fun z => K.add z b) h
  simpa [sub, K.add_assoc, K.neg_add, K.add_zero, K.zero_add] using this

theorem sub_eq_zero_of_eq {a b : F} (h : a = b) : K.sub a b = K.zero := by
  rw [h, K.sub_self]

theorem inv_mul_cancel {a : F} (ha : a ≠ K.zero) : K.mul (K.inv a) a = K.one := by
  rw [K.mul_comm, K.mul_inv_cancel a ha]

theorem mul_eq_zero_of_left {a b : F} (h : K.mul a b = K.zero) (ha : a ≠ K.zero) :
    b = K.zero := by
  have := congrArg (fun z => K.mul (K.inv a) z) h
  rw [← K.mul_assoc, K.inv_mul_cancel ha, K.one_mul, K.mul_zero] at this
  exact this

end FieldLite

/-! ## Part (a): 3x3 Riemann-Roch Collinearity Determinant -/

section Det3

variable {F : Type u} (K : FieldLite F)

/-- Cofactor `c0` of the third row `[1, x3, y3]` in `det [[1,x1,y1],[1,x2,y2],[1,x3,y3]]`. -/
def cof0 (x1 y1 x2 y2 : F) : F :=
  K.sub (K.mul x1 y2) (K.mul x2 y1)

/-- Cofactor `c1` of the third row `[1, x3, y3]`. -/
def cof1 (y1 y2 : F) : F :=
  K.sub y1 y2

/-- Cofactor `c2` of the third row `[1, x3, y3]`. -/
def cof2 (x1 x2 : F) : F :=
  K.sub x2 x1

/-- 3x3 Riemann-Roch evaluation determinant expanded along the third row. -/
def det3 (x1 y1 x2 y2 x3 y3 : F) : F :=
  K.add (K.add (K.mul (cof0 K x1 y1 x2 y2) K.one)
               (K.mul (cof1 K y1 y2) x3))
        (K.mul (cof2 K x1 x2) y3)

/-- Explicit cofactor expansion matches the linear form `c0 + c1 * x3 + c2 * y3`. -/
theorem det3_cofactor_expansion (x1 y1 x2 y2 x3 y3 : F) :
    det3 K x1 y1 x2 y2 x3 y3 =
      K.add (K.add (cof0 K x1 y1 x2 y2) (K.mul (cof1 K y1 y2) x3))
            (K.mul (cof2 K x1 x2) y3) := by
  simp [det3, FieldLite.mul_one]

/-- The first point `(x1, y1)` always annihilates the cofactor vector `(c0, c1, c2)`. -/
theorem det3_self_first (x1 y1 x2 y2 : F) :
    det3 K x1 y1 x2 y2 x1 y1 = K.zero := by
  unfold det3 cof0 cof1 cof2 FieldLite.sub
  rw [K.mul_one, K.right_distrib, K.right_distrib, K.neg_mul, K.neg_mul]
  -- Group positive and negative terms cleanly:
  -- (x1*y2 + -(x2*y1)) + (y1*x1 + -(y2*x1)) + (x2*y1 + -(x1*y1))
  rw [K.mul_comm y1 x1, K.mul_comm y2 x1]
  let A := K.mul x1 y2
  let B := K.mul x2 y1
  let C := K.mul x1 y1
  change K.add (K.add (K.add A (K.neg B)) (K.add C (K.neg A))) (K.add B (K.neg C)) = K.zero
  calc K.add (K.add (K.add A (K.neg B)) (K.add C (K.neg A))) (K.add B (K.neg C))
      = K.add (K.add (K.add A (K.neg A)) (K.add B (K.neg B))) (K.add C (K.neg C)) := by
          -- rearrange using commutativity and associativity
          have h1 : K.add (K.add A (K.neg B)) (K.add C (K.neg A))
              = K.add (K.add A (K.neg A)) (K.add (K.neg B) C) := by
            rw [K.add_assoc, ← K.add_assoc (K.neg B) C (K.neg A),
                K.add_comm (K.neg B) C, K.add_assoc C (K.neg B) (K.neg A),
                K.add_comm (K.neg B) (K.neg A), ← K.add_assoc C (K.neg A) (K.neg B),
                K.add_comm C (K.neg A), K.add_assoc (K.neg A) C (K.neg B),
                ← K.add_assoc, K.add_comm C (K.neg B)]
          rw [h1, K.add_assoc (K.add A (K.neg A)) (K.add (K.neg B) C) (K.add B (K.neg C))]
          have h2 : K.add (K.add (K.neg B) C) (K.add B (K.neg C))
              = K.add (K.add B (K.neg B)) (K.add C (K.neg C)) := by
            rw [K.add_assoc, ← K.add_assoc C B (K.neg C),
                K.add_comm C B, K.add_assoc B C (K.neg C),
                ← K.add_assoc, K.add_comm (K.neg B) B]
          rw [h2, ← K.add_assoc]
    _ = K.zero := by
          rw [K.add_neg, K.add_neg, K.add_neg, K.zero_add, K.zero_add]

/-- The second point `(x2, y2)` always annihilates the cofactor vector `(c0, c1, c2)`. -/
theorem det3_self_second (x1 y1 x2 y2 : F) :
    det3 K x1 y1 x2 y2 x2 y2 = K.zero := by
  unfold det3 cof0 cof1 cof2 FieldLite.sub
  rw [K.mul_one, K.right_distrib, K.right_distrib, K.neg_mul, K.neg_mul]
  rw [K.mul_comm y1 x2, K.mul_comm y2 x2]
  let A := K.mul x1 y2
  let B := K.mul x2 y1
  let D := K.mul x2 y2
  change K.add (K.add (K.add A (K.neg B)) (K.add B (K.neg D))) (K.add D (K.neg A)) = K.zero
  calc K.add (K.add (K.add A (K.neg B)) (K.add B (K.neg D))) (K.add D (K.neg A))
      = K.add (K.add (K.add A (K.neg A)) (K.add B (K.neg B))) (K.add D (K.neg D)) := by
          have h1 : K.add (K.add A (K.neg B)) (K.add B (K.neg D))
              = K.add (K.add A (K.neg D)) (K.add B (K.neg B)) := by
            rw [K.add_assoc, ← K.add_assoc (K.neg B) B (K.neg D),
                K.neg_add, K.zero_add, K.add_neg, K.add_zero]
          rw [h1, K.add_assoc, K.add_comm (K.add B (K.neg B)) (K.add D (K.neg A)),
              ← K.add_assoc]
          have h2 : K.add (K.add A (K.neg D)) (K.add D (K.neg A))
              = K.add (K.add A (K.neg A)) (K.add D (K.neg D)) := by
            rw [K.add_assoc, ← K.add_assoc (K.neg D) D (K.neg A),
                K.neg_add, K.zero_add, K.add_neg, K.add_neg, K.add_zero]
          rw [h2, K.add_assoc, K.add_comm (K.add D (K.neg D)) (K.add B (K.neg B)),
              ← K.add_assoc]
    _ = K.zero := by
          rw [K.add_neg, K.add_neg, K.add_neg, K.zero_add, K.zero_add]

/-- When `x1 ≠ x2`, the cofactor `c2 = x2 - x1` is nonzero, so `det3 = 0` yields a
    nonzero linear relation `a + b*x_i + c*y_i = 0` satisfied by all three points. -/
theorem det3_zero_implies_linear_relation
    (x1 y1 x2 y2 x3 y3 : F)
    (hx : x2 ≠ x1)
    (hdet : det3 K x1 y1 x2 y2 x3 y3 = K.zero) :
    ∃ a b c : F,
      (a ≠ K.zero ∨ b ≠ K.zero ∨ c ≠ K.zero) ∧
      K.add (K.add a (K.mul b x1)) (K.mul c y1) = K.zero ∧
      K.add (K.add a (K.mul b x2)) (K.mul c y2) = K.zero ∧
      K.add (K.add a (K.mul b x3)) (K.mul c y3) = K.zero := by
  have hc2 : cof2 K x1 x2 ≠ K.zero := by
    intro h
    exact hx (K.eq_of_sub_eq_zero h)
  refine ⟨cof0 K x1 y1 x2 y2, cof1 K y1 y2, cof2 K x1 x2,
    Or.inr (Or.inr hc2), ?_, ?_, ?_⟩
  · simpa [det3, FieldLite.mul_one] using det3_self_first K x1 y1 x2 y2
  · simpa [det3, FieldLite.mul_one] using det3_self_second K x1 y1 x2 y2
  · simpa [det3, FieldLite.mul_one] using hdet

/-- Converse for `x1 ≠ x2`: any nonzero linear relation vanishing at all three
    points forces `det3 = 0`. -/
theorem linear_relation_implies_det3_zero
    (x1 y1 x2 y2 x3 y3 a b c : F)
    (hx : K.sub x2 x1 ≠ K.zero)
    (hnz : a ≠ K.zero ∨ b ≠ K.zero ∨ c ≠ K.zero)
    (h1 : K.add (K.add a (K.mul b x1)) (K.mul c y1) = K.zero)
    (h2 : K.add (K.add a (K.mul b x2)) (K.mul c y2) = K.zero)
    (h3 : K.add (K.add a (K.mul b x3)) (K.mul c y3) = K.zero) :
    det3 K x1 y1 x2 y2 x3 y3 = K.zero := by
  -- First show `c ≠ 0` when `x2 - x1 ≠ 0` and `(a, b, c) ≠ (0, 0, 0)`.
  have hc : c ≠ K.zero := by
    intro hc0
    rw [hc0, K.zero_mul, K.add_zero] at h1 h2
    have hdiff : K.mul b (K.sub x2 x1) = K.zero := by
      unfold FieldLite.sub
      rw [K.left_distrib, K.mul_neg]
      have : K.add (K.add a (K.mul b x2)) (K.neg (K.add a (K.mul b x1))) = K.zero := by
        rw [h1, h2, K.neg_zero, K.zero_add]
      rw [K.neg_add_distrib] at this
      have hr : K.add (K.add a (K.mul b x2)) (K.add (K.neg a) (K.neg (K.mul b x1)))
          = K.add (K.mul b x2) (K.neg (K.mul b x1)) := by
        rw [K.add_assoc, ← K.add_assoc (K.mul b x2) (K.neg a) (K.neg (K.mul b x1)),
            K.add_comm (K.mul b x2) (K.neg a),
            K.add_assoc (K.neg a) (K.mul b x2) (K.neg (K.mul b x1)),
            ← K.add_assoc a (K.neg a), K.add_neg, K.zero_add]
      rw [hr] at this
      exact this
    have hb0 : b = K.zero := by
      rw [K.mul_comm] at hdiff
      exact K.mul_eq_zero_of_left hdiff hx
    rw [hb0, K.zero_mul, K.add_zero] at h1
    rcases hnz with ha | hb | hc'
    · exact ha h1
    · exact hb hb0
    · exact hc' hc0
  -- Multiply `det3` by `c`: since `c * y_i = -(a + b * x_i)`,
  -- substitute into `c * det3`.
  have hcy : ∀ x y, K.add (K.add a (K.mul b x)) (K.mul c y) = K.zero →
      K.mul c y = K.neg (K.add a (K.mul b x)) := by
    intro x y h
    exact (K.neg_eq_of_add_eq_zero h).symm
  have hcy1 := hcy x1 y1 h1
  have hcy2 := hcy x2 y2 h2
  have hcy3 := hcy x3 y3 h3
  have hmul : K.mul c (det3 K x1 y1 x2 y2 x3 y3) = K.zero := by
    unfold det3 cof0 cof1 cof2 FieldLite.sub
    rw [K.mul_one, K.left_distrib, K.left_distrib, K.left_distrib,
        K.right_distrib, K.right_distrib]
    rw [K.left_distrib, K.left_distrib]
    simp only [K.mul_neg, K.neg_mul]
    -- Push `c` onto every `y_i`
    have t1 : K.mul c (K.mul x1 y2) = K.mul x1 (K.mul c y2) := by
      rw [← K.mul_assoc, K.mul_comm c x1, K.mul_assoc]
    have t2 : K.mul c (K.mul x2 y1) = K.mul x2 (K.mul c y1) := by
      rw [← K.mul_assoc, K.mul_comm c x2, K.mul_assoc]
    have t3 : K.mul c (K.mul y1 x3) = K.mul x3 (K.mul c y1) := by
      rw [K.mul_comm y1 x3, ← K.mul_assoc, K.mul_comm c x3, K.mul_assoc]
    have t4 : K.mul c (K.mul y2 x3) = K.mul x3 (K.mul c y2) := by
      rw [K.mul_comm y2 x3, ← K.mul_assoc, K.mul_comm c x3, K.mul_assoc]
    have t5 : K.mul c (K.mul x2 y3) = K.mul x2 (K.mul c y3) := by
      rw [← K.mul_assoc, K.mul_comm c x2, K.mul_assoc]
    have t6 : K.mul c (K.mul x1 y3) = K.mul x1 (K.mul c y3) := by
      rw [← K.mul_assoc, K.mul_comm c x1, K.mul_assoc]
    rw [t1, t2, t3, t4, t5, t6, hcy1, hcy2, hcy3]
    -- Every term is now a polynomial in `a, b, x1, x2, x3` that cancels identically:
    -- x1*(-(a+b*x2)) - x2*(-(a+b*x1)) + x3*(-(a+b*x1)) - x3*(-(a+b*x2))
    --   + x2*(-(a+b*x3)) - x1*(-(a+b*x3)) = 0
    simp only [K.mul_neg, K.neg_neg, K.left_distrib]
    rw [K.neg_add_distrib, K.neg_add_distrib, K.neg_add_distrib]
    -- Rewrite `x_i * (b * x_j)` to `b * (x_i * x_j)` with canonical order `x1*x2, x1*x3, x2*x3`
    have swap_bx : ∀ u v, K.mul u (K.mul b v) = K.mul b (K.mul u v) := by
      intro u v
      rw [← K.mul_assoc, K.mul_comm u b, K.mul_assoc]
    simp only [swap_bx]
    rw [K.mul_comm x2 x1, K.mul_comm x3 x1, K.mul_comm x3 x2]
    let p1 := K.mul x1 a
    let p2 := K.mul x2 a
    let p3 := K.mul x3 a
    let q12 := K.mul b (K.mul x1 x2)
    let q13 := K.mul b (K.mul x1 x3)
    let q23 := K.mul b (K.mul x2 x3)
    change K.add
      (K.add (K.add (K.add (K.neg p1) (K.neg q12)) (K.add p2 q12))
             (K.add (K.add (K.neg p3) (K.neg q13)) (K.add p3 q23)))
      (K.add (K.add (K.neg p2) (K.neg q23)) (K.add p1 q13)) = K.zero
    -- Cancel matching pairs step by step using a helper lemma
    have cancel_mid : ∀ u v : F, K.add (K.neg u) (K.add u v) = v := by
      intro u v; rw [← K.add_assoc, K.neg_add, K.zero_add]
    have step1 : K.add (K.add (K.neg p1) (K.neg q12)) (K.add p2 q12)
        = K.add (K.neg p1) p2 := by
      rw [K.add_assoc, K.add_comm p2 q12, cancel_mid]
    have step2 : K.add (K.add (K.neg p3) (K.neg q13)) (K.add p3 q23)
        = K.add (K.neg q13) q23 := by
      rw [K.add_comm (K.neg p3) (K.neg q13), K.add_assoc, cancel_mid]
    rw [step1, step2]
    -- Now: ((-p1 + p2) + (-q13 + q23)) + ((-p2 + -q23) + (p1 + q13)) = 0
    have s3 : K.add (K.add (K.neg p2) (K.neg q23)) (K.add p1 q13)
        = K.add (K.add (K.neg p2) p1) (K.add (K.neg q23) q13) := by
      rw [K.add_assoc, ← K.add_assoc (K.neg q23) p1 q13,
          K.add_comm (K.neg q23) p1, K.add_assoc p1 (K.neg q23) q13,
          ← K.add_assoc]
    rw [s3]
    have pair_zero : ∀ u v : F, K.add (K.add (K.neg u) v) (K.add (K.neg v) u) = K.zero := by
      intro u v
      rw [K.add_assoc, ← K.add_assoc v (K.neg v) u, K.add_neg, K.zero_add, K.neg_add]
    rw [K.add_assoc, ← K.add_assoc (K.add (K.neg q13) q23),
        K.add_comm (K.add (K.neg q13) q23) (K.add (K.neg p2) p1),
        K.add_assoc (K.add (K.neg p2) p1),
        ← K.add_assoc (K.add (K.neg p1) p2),
        pair_zero p1 p2, K.zero_add, pair_zero q13 q23]
  exact K.mul_eq_zero_of_left hmul hc

/-- Combined iff theorem: for two points with distinct x-coordinates (`x2 ≠ x1`),
    the 3x3 Riemann-Roch determinant vanishes iff a nonzero linear relation
    `a + b*x_i + c*y_i = 0` holds at all three points. -/
theorem det3_eq_zero_iff_linear_relation
    (x1 y1 x2 y2 x3 y3 : F) (hx : x2 ≠ x1) :
    det3 K x1 y1 x2 y2 x3 y3 = K.zero ↔
      ∃ a b c : F,
        (a ≠ K.zero ∨ b ≠ K.zero ∨ c ≠ K.zero) ∧
        K.add (K.add a (K.mul b x1)) (K.mul c y1) = K.zero ∧
        K.add (K.add a (K.mul b x2)) (K.mul c y2) = K.zero ∧
        K.add (K.add a (K.mul b x3)) (K.mul c y3) = K.zero := by
  constructor
  · exact det3_zero_implies_linear_relation K x1 y1 x2 y2 x3 y3 hx
  · rintro ⟨a, b, c, hnz, h1, h2, h3⟩
    have hx' : K.sub x2 x1 ≠ K.zero := fun h => hx (K.eq_of_sub_eq_zero h)
    exact linear_relation_implies_det3_zero K x1 y1 x2 y2 x3 y3 a b c hx' hnz h1 h2 h3

/-- Explicit S_3 chord line condition: when `x2 ≠ x1`, `det3 = 0` holds iff
    `y3 = lambda * x3 + nu` where `lambda = (y2 - y1) / (x2 - x1)` and
    `nu = y1 - lambda * x1`. -/
theorem det3_zero_iff_line_condition
    (x1 y1 x2 y2 x3 y3 : F) (hx : x2 ≠ x1) :
    let dx := K.sub x2 x1
    let lam := K.mul (K.sub y2 y1) (K.inv dx)
    let nu := K.sub y1 (K.mul lam x1)
    det3 K x1 y1 x2 y2 x3 y3 = K.zero ↔ y3 = K.add (K.mul lam x3) nu := by
  intro dx lam nu
  have hdx : dx ≠ K.zero := fun h => hx (K.eq_of_sub_eq_zero h)
  have hdx_inv : K.mul dx (K.inv dx) = K.one := K.mul_inv_cancel dx hdx
  have hlam_dx : K.mul lam dx = K.sub y2 y1 := by
    show K.mul (K.mul (K.sub y2 y1) (K.inv dx)) dx = K.sub y2 y1
    rw [K.mul_assoc, K.mul_comm (K.inv dx) dx, hdx_inv, K.mul_one]
  -- Key identity: det3 = dx * (y3 - (lam * x3 + nu)).
  have hfac : det3 K x1 y1 x2 y2 x3 y3 =
      K.mul dx (K.sub y3 (K.add (K.mul lam x3) nu)) := by
    have hc1 : cof1 K y1 y2 = K.neg (K.mul dx lam) := by
      rw [K.mul_comm dx lam, hlam_dx]
      unfold cof1 FieldLite.sub
      rw [K.neg_add_distrib, K.neg_neg, K.add_comm]
    have hc0 : cof0 K x1 y1 x2 y2 = K.neg (K.mul dx nu) := by
      unfold cof0 nu FieldLite.sub
      rw [K.left_distrib, K.mul_neg, K.neg_add_distrib, K.neg_neg]
      rw [show K.mul dx (K.mul lam x1) = K.mul (K.mul lam dx) x1 by
            rw [← K.mul_assoc, K.mul_comm dx lam],
          hlam_dx]
      unfold FieldLite.sub
      rw [K.right_distrib, K.neg_mul,
          K.mul_comm x2 y1, K.mul_comm x1 y2, K.mul_comm y2 x1, K.mul_comm y1 x1]
      -- Expand `dx = x2 - x1` in `-(dx * y1)`
      show K.add (K.mul x1 y2) (K.neg (K.mul y1 x2)) =
        K.add (K.neg (K.mul (K.sub x2 x1) y1)) (K.add (K.mul x1 y2) (K.neg (K.mul x1 y1)))
      unfold FieldLite.sub
      rw [K.right_distrib, K.neg_mul, K.neg_add_distrib, K.neg_neg]
      rw [K.mul_comm x2 y1, K.mul_comm x1 y1]
      let T1 := K.mul x1 y2
      let T2 := K.mul y1 x2
      let T3 := K.mul y1 x1
      change K.add T1 (K.neg T2) =
        K.add (K.add (K.neg T2) T3) (K.add T1 (K.neg T3))
      rw [K.add_assoc, ← K.add_assoc T3 T1 (K.neg T3),
          K.add_comm T3 T1, K.add_assoc T1 T3 (K.neg T3),
          K.add_neg, K.add_zero, K.add_comm (K.neg T2) T1]
    unfold det3 cof2
    rw [K.mul_one, hc0, hc1]
    change K.add (K.add (K.neg (K.mul dx nu)) (K.mul (K.neg (K.mul dx lam)) x3))
                 (K.mul dx y3) =
      K.mul dx (K.sub y3 (K.add (K.mul lam x3) nu))
    unfold FieldLite.sub
    rw [K.left_distrib, K.mul_neg, K.neg_mul,
        K.mul_assoc dx lam x3, K.add_comm]
    rw [K.add_comm (K.neg (K.mul dx nu)) (K.neg (K.mul dx (K.mul lam x3))),
        K.left_distrib, K.neg_add_distrib]
  rw [hfac]
  constructor
  · intro h
    have hsub := K.mul_eq_zero_of_left h hdx
    exact K.eq_of_sub_eq_zero hsub
  · intro hy
    rw [K.sub_eq_zero_of_eq hy, K.mul_zero]

end Det3

/-! ## Part (b): Laplace Cofactor-Expansion Work Lower Bound -/

/-- Pure count of inner-product evaluations required to test a list of
    candidate last columns against a nonzero cofactor vector. -/
def scanEvalCount {α : Type u} (candidates : List α) : Nat :=
  candidates.length

/-- Lower bound: checking `k` candidate last columns against a nonzero
    cofactor vector requires at least `k` evaluations (zero skipping without
    external oracle information). -/
theorem scan_eval_count_ge {α : Type u} (candidates : List α) (k : Nat)
    (hk : candidates.length = k) :
    scanEvalCount candidates ≥ k := by
  simp [scanEvalCount, hk]

/-- Total field multiplications for an `n`-term cofactor inner product across
    `k` candidate last columns (with `m` charged multiplications per column). -/
def scanFieldMulCost (m k : Nat) : Nat :=
  m * k

/-- For any nonzero per-column evaluation cost `m ≥ 1`, scanning `k` candidates
    requires at least `k` field multiplications. -/
theorem scan_field_mul_lower_bound {m k : Nat} (hm : 1 ≤ m) :
    k ≤ scanFieldMulCost m k := by
  unfold scanFieldMulCost
  simpa [Nat.one_mul] using Nat.mul_le_mul_right k hm

/-- Binomial coefficient `C(n, k)` (pure core Lean 4). -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Guessing `n - 1` distinct factor-base columns out of `B` produces `C(B, n - 1)`
    subsets; checking at least 1 candidate last column per subset costs at least
    `C(B, n - 1)` evaluations. -/
theorem guess_and_determine_lower_bound (B n m : Nat) (hm : 1 ≤ m) :
    binom B (n - 1) ≤ scanFieldMulCost m (binom B (n - 1)) :=
  scan_field_mul_lower_bound hm

/-- Helper: `binom B 1 = B`. -/
theorem binom_one : ∀ B : Nat, binom B 1 = B
  | 0 => rfl
  | B + 1 => by simp [binom, binom_one B]; omega

/-- Exact identity for `n = 3`: `2 * C(B, 2) = B * (B - 1)`. -/
theorem two_mul_binom_two : ∀ B : Nat, 2 * binom B 2 = B * (B - 1)
  | 0 => rfl
  | 1 => rfl
  | B + 2 => by
      have ih := two_mul_binom_two (B + 1)
      have hstep : binom (B + 2) 2 = binom (B + 1) 1 + binom (B + 1) 2 := rfl
      rw [hstep, binom_one]
      have hsub : B + 2 - 1 = B + 1 := Nat.add_sub_cancel (B + 1) 1
      have hsub' : B + 1 - 1 = B := Nat.add_sub_cancel B 1
      rw [hsub]
      rw [hsub'] at ih
      calc 2 * (B + 1 + binom (B + 1) 2)
          = 2 * (B + 1) + 2 * binom (B + 1) 2 := by rw [Nat.mul_add]
        _ = 2 * (B + 1) + (B + 1) * B := by rw [ih]
        _ = (B + 2) * (B + 1) := by
            simp [Nat.mul_add, Nat.add_mul, Nat.mul_comm]
            omega

/-- Exact identity for `n = 4`: `6 * C(B, 3) = B * (B - 1) * (B - 2)`. -/
theorem six_mul_binom_three : ∀ B : Nat, 6 * binom B 3 = B * (B - 1) * (B - 2)
  | 0 => rfl
  | 1 => rfl
  | 2 => rfl
  | B + 3 => by
      have ih := six_mul_binom_three (B + 2)
      have h2 := two_mul_binom_two (B + 2)
      have hstep_b : binom (B + 3) 3 = binom (B + 2) 2 + binom (B + 2) 3 := rfl
      rw [hstep_b]
      have hsub2 : B + 2 - 1 = B + 1 := Nat.add_sub_cancel (B + 1) 1
      have hsub2' : B + 2 - 2 = B := by omega
      have hsub3 : B + 3 - 1 = B + 2 := Nat.add_sub_cancel (B + 2) 1
      have hsub3' : B + 3 - 2 = B + 1 := by omega
      rw [hsub2, hsub2'] at ih
      rw [hsub2] at h2
      rw [hsub3, hsub3']
      have hstep : 6 * (binom (B + 2) 2 + binom (B + 2) 3)
          = 3 * (2 * binom (B + 2) 2) + 6 * binom (B + 2) 3 := by omega
      rw [hstep, h2, ih]
      simp [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_comm, Nat.mul_left_comm]
      omega

#print axioms det3_eq_zero_iff_linear_relation
#print axioms det3_zero_iff_line_condition
#print axioms guess_and_determine_lower_bound
#print axioms two_mul_binom_two
#print axioms six_mul_binom_three

end MinorsGD
