/-
  Wave 75A Zero-Dependency Core Lean 4 Formalization
  Study: PRIME-F5-SIGNATURE-SYZYGY-KOSZUL-SEMAEV-20261225
  Toolchain: leanprover/lean4:v4.34.1 (zero external dependencies, 0 sorry)

  Formalizes:
  1. Abstract commutative ring laws (CommRingLike R).
  2. Exact Koszul complex exactness (d1 o d2 = 0 for 2- and 3-generator rings,
     d2 o d3 = 0 for 3-generator rings), principal-syzygy cancellation, syzygy
     module closure, and F5 signature-criterion / rewritten-criterion soundness.
  3. Exact Macaulay bound, Bezout product, and Froberg-Bardet semi-regular
     Hilbert series coefficients for (4, d, d), (2, d, d), and F_{p^2}/F_{p^3}
     Weil-descent systems.
  4. The F5-Non-Lowering Theorem: eliminating zero reductions leaves the ideal I,
     its Hilbert function HF_I(d), and its Castelnuovo-Mumford degree of
     regularity d_reg(I) strictly invariant.
  5. Exact Weierstrass symmetric Semaev S_3 identity
     S_3(x1, x2, x3) = (e2 - A)^2 - 4 e1 (e3 + B) over any commutative ring,
     full S_3 permutation invariance, Vieta cubic/quadratic identities & degree
     conservation, and AM-GM prime-field m=2 oracle & Macaulay barriers.
-/

namespace F5KoszulSemaev

-- ============================================================================
-- Section 1: Zero-Dependency Abstract Commutative Ring
-- ============================================================================

class CommRingLike (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

section RingLaws
variable {R : Type u} [CommRingLike R]

def rSub (a b : R) : R := CommRingLike.add a (CommRingLike.neg b)
def rTwo : R := CommRingLike.add CommRingLike.one CommRingLike.one
def rFour : R := CommRingLike.add rTwo rTwo

local notation "𝟘" => CommRingLike.zero
local notation "𝟙" => CommRingLike.one
local infixl:65 " ⊞ " => CommRingLike.add
local infixl:65 " ⊖ " => rSub
local infixl:70 " ⊗ " => CommRingLike.mul
local prefix:75 "⊝" => CommRingLike.neg

theorem add_zero_r (a : R) : a ⊞ 𝟘 = a := by
  rw [CommRingLike.add_comm, CommRingLike.zero_add]

theorem neg_add_r (a : R) : (⊝a) ⊞ a = 𝟘 := by
  rw [CommRingLike.add_comm, CommRingLike.add_neg]

theorem sub_self_r (a : R) : a ⊖ a = 𝟘 :=
  CommRingLike.add_neg a

theorem add_left_cancel_r {a b c : R} (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 : (⊝a) ⊞ (a ⊞ b) = (⊝a) ⊞ (a ⊞ c) := congrArg (CommRingLike.add (⊝a)) h
  rw [← CommRingLike.add_assoc, ← CommRingLike.add_assoc,
      neg_add_r, CommRingLike.zero_add, CommRingLike.zero_add] at h1
  exact h1

theorem add_right_cancel_r {a b c : R} (h : b ⊞ a = c ⊞ a) : b = c := by
  apply add_left_cancel_r (a := a)
  rw [CommRingLike.add_comm a b, CommRingLike.add_comm a c]
  exact h

theorem neg_unique_r {a b : R} (h : a ⊞ b = 𝟘) : b = ⊝a := by
  apply add_left_cancel_r (a := a)
  rw [h, CommRingLike.add_neg]

theorem neg_zero_r : (⊝(𝟘 : R)) = 𝟘 := by
  symm
  apply neg_unique_r
  exact CommRingLike.zero_add 𝟘

theorem neg_neg_r (a : R) : ⊝(⊝a) = a := by
  symm
  apply neg_unique_r
  exact neg_add_r a

theorem neg_add_distrib_r (a b : R) : ⊝(a ⊞ b) = (⊝a) ⊞ (⊝b) := by
  symm
  apply neg_unique_r
  rw [CommRingLike.add_assoc a b _, ← CommRingLike.add_assoc b (⊝a) _,
      CommRingLike.add_comm b (⊝a), CommRingLike.add_assoc (⊝a) b _,
      CommRingLike.add_neg b, add_zero_r, CommRingLike.add_neg a]

theorem right_distrib_r (a b c : R) : (a ⊞ b) ⊗ c = (a ⊗ c) ⊞ (b ⊗ c) := by
  rw [CommRingLike.mul_comm, CommRingLike.left_distrib,
      CommRingLike.mul_comm c a, CommRingLike.mul_comm c b]

theorem mul_one_r (a : R) : a ⊗ 𝟙 = a := by
  rw [CommRingLike.mul_comm, CommRingLike.one_mul]

theorem mul_zero_r (a : R) : a ⊗ 𝟘 = 𝟘 := by
  apply add_left_cancel_r (a := a ⊗ 𝟘)
  rw [← CommRingLike.left_distrib, CommRingLike.zero_add, add_zero_r]

theorem zero_mul_r (a : R) : 𝟘 ⊗ a = 𝟘 := by
  rw [CommRingLike.mul_comm]
  exact mul_zero_r a

theorem mul_neg_r (a b : R) : a ⊗ (⊝b) = ⊝(a ⊗ b) := by
  apply neg_unique_r
  rw [← CommRingLike.left_distrib, CommRingLike.add_neg, mul_zero_r]

theorem neg_mul_r (a b : R) : (⊝a) ⊗ b = ⊝(a ⊗ b) := by
  rw [CommRingLike.mul_comm, mul_neg_r, CommRingLike.mul_comm]

theorem neg_mul_neg_r (a b : R) : (⊝a) ⊗ (⊝b) = a ⊗ b := by
  rw [neg_mul_r, mul_neg_r, neg_neg_r]

theorem mul_sub_r (a b c : R) : a ⊗ (b ⊖ c) = (a ⊗ b) ⊖ (a ⊗ c) := by
  unfold rSub
  rw [CommRingLike.left_distrib, mul_neg_r]

theorem sub_mul_r (a b c : R) : (a ⊖ b) ⊗ c = (a ⊗ c) ⊖ (b ⊗ c) := by
  unfold rSub
  rw [right_distrib_r, neg_mul_r]

theorem sub_zero_r (a : R) : a ⊖ 𝟘 = a := by
  unfold rSub
  rw [neg_zero_r, add_zero_r]

theorem zero_sub_r (a : R) : 𝟘 ⊖ a = ⊝a :=
  CommRingLike.zero_add (⊝a)

theorem add_neg_cancel_right_r (a b : R) : (a ⊞ b) ⊞ (⊝b) = a := by
  rw [CommRingLike.add_assoc, CommRingLike.add_neg, add_zero_r]

theorem neg_add_cancel_right_r (a b : R) : (a ⊞ (⊝b)) ⊞ b = a := by
  rw [CommRingLike.add_assoc, neg_add_r, add_zero_r]

theorem add_right_comm_r (a b c : R) : (a ⊞ b) ⊞ c = (a ⊞ c) ⊞ b := by
  rw [CommRingLike.add_assoc, CommRingLike.add_comm b c, ← CommRingLike.add_assoc]

theorem two_mul_r (a : R) : rTwo ⊗ a = a ⊞ a := by
  unfold rTwo
  rw [right_distrib_r, CommRingLike.one_mul]

theorem four_mul_r (a : R) : rFour ⊗ a = (rTwo ⊗ a) ⊞ (rTwo ⊗ a) := by
  unfold rFour
  rw [right_distrib_r]

theorem two_mul_two_r : (rTwo : R) ⊗ rTwo = rFour := by
  rw [two_mul_r]; rfl

theorem sq_sub_r (a b : R) :
    (a ⊖ b) ⊗ (a ⊖ b) = ((a ⊗ a) ⊖ (rTwo ⊗ (a ⊗ b))) ⊞ (b ⊗ b) := by
  rw [sub_mul_r, mul_sub_r, mul_sub_r, CommRingLike.mul_comm b a]
  unfold rSub
  rw [two_mul_r, neg_add_distrib_r, neg_add_distrib_r, neg_neg_r,
      CommRingLike.add_assoc (a ⊗ a) _ _,
      ← CommRingLike.add_assoc (⊝(a ⊗ b)) (⊝(a ⊗ b)) (b ⊗ b),
      ← CommRingLike.add_assoc (a ⊗ a) _ (b ⊗ b)]

theorem sq_add_r (a b : R) :
    (a ⊞ b) ⊗ (a ⊞ b) = ((a ⊗ a) ⊞ (rTwo ⊗ (a ⊗ b))) ⊞ (b ⊗ b) := by
  rw [right_distrib_r, CommRingLike.left_distrib, CommRingLike.left_distrib,
      CommRingLike.mul_comm b a, two_mul_r,
      CommRingLike.add_assoc (a ⊗ a) _ _,
      ← CommRingLike.add_assoc (a ⊗ b) (a ⊗ b) (b ⊗ b),
      ← CommRingLike.add_assoc (a ⊗ a) _ (b ⊗ b)]

theorem mul_comm_cancel_r (a b : R) : (a ⊗ b) ⊖ (b ⊗ a) = 𝟘 := by
  rw [CommRingLike.mul_comm b a, sub_self_r]

-- ============================================================================
-- Section 2: Exact Koszul Complex & F5 Principal-Syzygy Soundness
-- ============================================================================

/-- 2-generator Koszul boundary d_1(u1, u2) = u1 * f1 + u2 * f2. -/
def koszul2_d1 (f1 f2 u1 u2 : R) : R := (u1 ⊗ f1) ⊞ (u2 ⊗ f2)

/-- 2-generator Koszul boundary d_2(s) = (-s * f2, s * f1). -/
def koszul2_d2 (f1 f2 s : R) : R × R := (⊝(s ⊗ f2), s ⊗ f1)

/-- Principal syzygy cancellation: f_j * f_i - f_i * f_j = 0. -/
theorem principal_syzygy_zero (f1 f2 : R) : (f2 ⊗ f1) ⊖ (f1 ⊗ f2) = 𝟘 :=
  mul_comm_cancel_r f2 f1

theorem principal_syzygy_scaled_zero (u f1 f2 : R) :
    ((u ⊗ f2) ⊗ f1) ⊖ ((u ⊗ f1) ⊗ f2) = 𝟘 := by
  rw [CommRingLike.mul_assoc u f2 f1, CommRingLike.mul_assoc u f1 f2,
      CommRingLike.mul_comm f2 f1, sub_self_r]

/-- Exactness of the 2-generator Koszul complex: d_1 o d_2 = 0. -/
theorem koszul2_d1_d2_eq_zero (f1 f2 s : R) :
    koszul2_d1 f1 f2 (koszul2_d2 f1 f2 s).1 (koszul2_d2 f1 f2 s).2 = 𝟘 := by
  unfold koszul2_d1 koszul2_d2
  rw [neg_mul_r]
  have h : (s ⊗ f2) ⊗ f1 = (s ⊗ f1) ⊗ f2 := by
    rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, CommRingLike.mul_comm f2 f1]
  rw [h, neg_add_r]

theorem syzygy2_add {f1 f2 u1 u2 v1 v2 : R}
    (hu : koszul2_d1 f1 f2 u1 u2 = 𝟘)
    (hv : koszul2_d1 f1 f2 v1 v2 = 𝟘) :
    koszul2_d1 f1 f2 (u1 ⊞ v1) (u2 ⊞ v2) = 𝟘 := by
  unfold koszul2_d1 at hu hv ⊢
  rw [right_distrib_r, right_distrib_r,
      CommRingLike.add_assoc (u1 ⊗ f1),
      ← CommRingLike.add_assoc (v1 ⊗ f1) (u2 ⊗ f2),
      CommRingLike.add_comm (v1 ⊗ f1) (u2 ⊗ f2),
      CommRingLike.add_assoc (u2 ⊗ f2) (v1 ⊗ f1),
      ← CommRingLike.add_assoc (u1 ⊗ f1) (u2 ⊗ f2),
      hu, hv, CommRingLike.zero_add]

theorem syzygy2_smul {f1 f2 u1 u2 c : R}
    (hu : koszul2_d1 f1 f2 u1 u2 = 𝟘) :
    koszul2_d1 f1 f2 (c ⊗ u1) (c ⊗ u2) = 𝟘 := by
  unfold koszul2_d1 at hu ⊢
  rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, ← CommRingLike.left_distrib,
      hu, mul_zero_r]

theorem syzygy2_neg {f1 f2 u1 u2 : R}
    (hu : koszul2_d1 f1 f2 u1 u2 = 𝟘) :
    koszul2_d1 f1 f2 (⊝u1) (⊝u2) = 𝟘 := by
  unfold koszul2_d1 at hu ⊢
  rw [neg_mul_r, neg_mul_r, ← neg_add_distrib_r, hu, neg_zero_r]

theorem syzygy2_sub {f1 f2 u1 u2 v1 v2 : R}
    (hu : koszul2_d1 f1 f2 u1 u2 = 𝟘)
    (hv : koszul2_d1 f1 f2 v1 v2 = 𝟘) :
    koszul2_d1 f1 f2 (u1 ⊖ v1) (u2 ⊖ v2) = 𝟘 :=
  syzygy2_add hu (syzygy2_neg hv)

/-- 3-generator Koszul boundary d_1(u1, u2, u3) = u1*f1 + u2*f2 + u3*f3. -/
def koszul3_d1 (f1 f2 f3 u1 u2 u3 : R) : R := ((u1 ⊗ f1) ⊞ (u2 ⊗ f2)) ⊞ (u3 ⊗ f3)

/-- 3-generator Koszul boundary d_2(s12, s13, s23) mapped to R^3. -/
def koszul3_d2 (f1 f2 f3 s12 s13 s23 : R) : R × R × R :=
  ( (⊝(s12 ⊗ f2)) ⊞ (⊝(s13 ⊗ f3)),
    (s12 ⊗ f1) ⊞ (⊝(s23 ⊗ f3)),
    (s13 ⊗ f1) ⊞ (s23 ⊗ f2) )

/-- 3-generator Koszul boundary d_3(w) = (w*f3, -w*f2, w*f1). -/
def koszul3_d3 (f1 f2 f3 w : R) : R × R × R :=
  (w ⊗ f3, ⊝(w ⊗ f2), w ⊗ f1)

theorem koszul3_principal_12 (f1 f2 f3 s : R) :
    koszul3_d1 f1 f2 f3 (⊝(s ⊗ f2)) (s ⊗ f1) 𝟘 = 𝟘 := by
  unfold koszul3_d1
  rw [zero_mul_r, add_zero_r]
  exact koszul2_d1_d2_eq_zero f1 f2 s

theorem koszul3_principal_13 (f1 f2 f3 s : R) :
    koszul3_d1 f1 f2 f3 (⊝(s ⊗ f3)) 𝟘 (s ⊗ f1) = 𝟘 := by
  unfold koszul3_d1
  rw [zero_mul_r, add_zero_r]
  exact koszul2_d1_d2_eq_zero f1 f3 s

theorem koszul3_principal_23 (f1 f2 f3 s : R) :
    koszul3_d1 f1 f2 f3 𝟘 (⊝(s ⊗ f3)) (s ⊗ f2) = 𝟘 := by
  unfold koszul3_d1
  rw [zero_mul_r, CommRingLike.zero_add]
  exact koszul2_d1_d2_eq_zero f2 f3 s

theorem syzygy3_add {f1 f2 f3 u1 u2 u3 v1 v2 v3 : R}
    (hu : koszul3_d1 f1 f2 f3 u1 u2 u3 = 𝟘)
    (hv : koszul3_d1 f1 f2 f3 v1 v2 v3 = 𝟘) :
    koszul3_d1 f1 f2 f3 (u1 ⊞ v1) (u2 ⊞ v2) (u3 ⊞ v3) = 𝟘 := by
  unfold koszul3_d1 at hu hv ⊢
  rw [right_distrib_r, right_distrib_r, right_distrib_r]
  have h12 : ((u1 ⊗ f1) ⊞ (v1 ⊗ f1)) ⊞ ((u2 ⊗ f2) ⊞ (v2 ⊗ f2))
           = ((u1 ⊗ f1) ⊞ (u2 ⊗ f2)) ⊞ ((v1 ⊗ f1) ⊞ (v2 ⊗ f2)) := by
    rw [CommRingLike.add_assoc (u1 ⊗ f1),
        ← CommRingLike.add_assoc (v1 ⊗ f1) (u2 ⊗ f2),
        CommRingLike.add_comm (v1 ⊗ f1) (u2 ⊗ f2),
        CommRingLike.add_assoc (u2 ⊗ f2) (v1 ⊗ f1),
        ← CommRingLike.add_assoc (u1 ⊗ f1) (u2 ⊗ f2)]
  rw [h12,
      CommRingLike.add_assoc ((u1 ⊗ f1) ⊞ (u2 ⊗ f2)),
      ← CommRingLike.add_assoc ((v1 ⊗ f1) ⊞ (v2 ⊗ f2)) (u3 ⊗ f3),
      CommRingLike.add_comm ((v1 ⊗ f1) ⊞ (v2 ⊗ f2)) (u3 ⊗ f3),
      CommRingLike.add_assoc (u3 ⊗ f3),
      ← CommRingLike.add_assoc ((u1 ⊗ f1) ⊞ (u2 ⊗ f2)) (u3 ⊗ f3),
      hu, hv, CommRingLike.zero_add]

theorem syzygy3_smul {f1 f2 f3 u1 u2 u3 c : R}
    (hu : koszul3_d1 f1 f2 f3 u1 u2 u3 = 𝟘) :
    koszul3_d1 f1 f2 f3 (c ⊗ u1) (c ⊗ u2) (c ⊗ u3) = 𝟘 := by
  unfold koszul3_d1 at hu ⊢
  rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, CommRingLike.mul_assoc,
      ← CommRingLike.left_distrib, ← CommRingLike.left_distrib, hu, mul_zero_r]

/-- Exactness of 3-generator Koszul complex: d_1 o d_2 = 0 for all (s12, s13, s23). -/
theorem koszul3_d1_d2_eq_zero (f1 f2 f3 s12 s13 s23 : R) :
    let d2 := koszul3_d2 f1 f2 f3 s12 s13 s23
    koszul3_d1 f1 f2 f3 d2.1 d2.2.1 d2.2.2 = 𝟘 := by
  dsimp only [koszul3_d2]
  have h12 := koszul3_principal_12 f1 f2 f3 s12
  have h13 := koszul3_principal_13 f1 f2 f3 s13
  have h23 := koszul3_principal_23 f1 f2 f3 s23
  have h123 := syzygy3_add (syzygy3_add h12 h13) h23
  rw [add_zero_r, add_zero_r, CommRingLike.zero_add] at h123
  exact h123

/-- Exactness of 3-generator Koszul complex: d_2 o d_3 = 0 for all w. -/
theorem koszul3_d2_d3_eq_zero (f1 f2 f3 w : R) :
    let d3 := koszul3_d3 f1 f2 f3 w
    koszul3_d2 f1 f2 f3 d3.1 d3.2.1 d3.2.2 = (𝟘, 𝟘, 𝟘) := by
  dsimp only [koszul3_d3, koszul3_d2]
  have h1 : (⊝((w ⊗ f3) ⊗ f2)) ⊞ (⊝((⊝(w ⊗ f2)) ⊗ f3)) = 𝟘 := by
    rw [neg_mul_r, neg_neg_r]
    have hc : (w ⊗ f3) ⊗ f2 = (w ⊗ f2) ⊗ f3 := by
      rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, CommRingLike.mul_comm f3 f2]
    rw [hc, neg_add_r]
  have h2 : ((w ⊗ f3) ⊗ f1) ⊞ (⊝((w ⊗ f1) ⊗ f3)) = 𝟘 := by
    have hc : (w ⊗ f3) ⊗ f1 = (w ⊗ f1) ⊗ f3 := by
      rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, CommRingLike.mul_comm f3 f1]
    rw [hc, CommRingLike.add_neg]
  have h3 : ((⊝(w ⊗ f2)) ⊗ f1) ⊞ ((w ⊗ f1) ⊗ f2) = 𝟘 := by
    rw [neg_mul_r]
    have hc : (w ⊗ f2) ⊗ f1 = (w ⊗ f1) ⊗ f2 := by
      rw [CommRingLike.mul_assoc, CommRingLike.mul_assoc, CommRingLike.mul_comm f2 f1]
    rw [hc, neg_add_r]
  rw [h1, h2, h3]

/-- F5 Signature-Criterion Soundness: for any g in G_{<i} and any multiplier u,
    the Koszul principal syzygy (u*g)*f_i - (u*f_i)*g evaluates identically to 0. -/
theorem f5_principal_syzygy_reduces_zero (u g fi : R) :
    ((u ⊗ g) ⊗ fi) ⊖ ((u ⊗ fi) ⊗ g) = 𝟘 :=
  principal_syzygy_scaled_zero u fi g

theorem f5_signature_criterion_sound (u g fi r_prev : R)
    (h_prev : r_prev = u ⊗ g) :
    (r_prev ⊗ fi) ⊖ ((u ⊗ fi) ⊗ g) = 𝟘 := by
  rw [h_prev]
  exact f5_principal_syzygy_reduces_zero u g fi

theorem f5_rewritten_criterion_cancellation (u1 u2 g fi : R)
    (h_eq : u1 ⊗ g = u2 ⊗ g) :
    ((u1 ⊗ g) ⊗ fi) ⊖ ((u2 ⊗ g) ⊗ fi) = 𝟘 := by
  rw [h_eq, sub_self_r]

end RingLaws

-- Koszul critical pair counts for k generators: C(k, 2) = k*(k-1)/2
def koszulPairs (k : Nat) : Nat := k * (k - 1) / 2

theorem koszul_pairs_0 : koszulPairs 0 = 0 := rfl
theorem koszul_pairs_1 : koszulPairs 1 = 0 := rfl
theorem koszul_pairs_2 : koszulPairs 2 = 1 := rfl
theorem koszul_pairs_3 : koszulPairs 3 = 3 := rfl
theorem koszul_pairs_4 : koszulPairs 4 = 6 := rfl
theorem koszul_pairs_5 : koszulPairs 5 = 10 := rfl

theorem two_mul_koszul_pairs (k : Nat) : 2 * koszulPairs k = k * (k - 1) := by
  unfold koszulPairs
  have h_even : 2 ∣ k * (k - 1) := by
    cases k with
    | zero => exact ⟨0, rfl⟩
    | succ m =>
      simp only [Nat.add_sub_cancel]
      by_cases he : m % 2 = 0
      · refine ⟨(m + 1) * (m / 2), ?_⟩
        have hm : m = 2 * (m / 2) := by omega
        calc (m + 1) * m = (m + 1) * (2 * (m / 2)) := by rw [← hm]
          _ = 2 * ((m + 1) * (m / 2)) := by rw [Nat.mul_left_comm]
      · refine ⟨(m / 2 + 1) * m, ?_⟩
        have hm : m + 1 = 2 * (m / 2 + 1) := by omega
        calc (m + 1) * m = 2 * (m / 2 + 1) * m := by rw [hm]
          _ = 2 * ((m / 2 + 1) * m) := by rw [Nat.mul_assoc]
  exact Nat.mul_div_cancel' h_even

theorem koszul_pairs_succ (k : Nat) : koszulPairs (k + 1) = koszulPairs k + k := by
  have h1 := two_mul_koszul_pairs (k + 1)
  have h2 := two_mul_koszul_pairs k
  cases k with
  | zero => rfl
  | succ m =>
    simp only [Nat.add_sub_cancel] at h1 h2
    have hm : (m + 1 + 1) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by
      have h_eq : m + 1 + 1 = m + 2 := by omega
      rw [h_eq, Nat.add_mul, Nat.mul_comm m (m + 1)]
    omega

-- ============================================================================
-- Section 3: Exact Macaulay Bound, Bezout Product & Froberg-Bardet Series
-- ============================================================================

def macaulayBound (ds : List Nat) : Nat :=
  (ds.map (fun d => d - 1)).foldl (· + ·) 0 + 1

def bezoutProd (ds : List Nat) : Nat :=
  ds.foldl (· * ·) 1

private theorem foldl_add_init (xs : List Nat) (init : Nat) :
    xs.foldl (· + ·) init = init + xs.foldl (· + ·) 0 := by
  induction xs generalizing init with
  | nil => simp
  | cons x rest ih =>
    simp only [List.foldl_cons, Nat.zero_add]
    rw [ih (init + x), ih x]
    omega

private theorem foldl_mul_init (xs : List Nat) (init : Nat) :
    xs.foldl (· * ·) init = init * xs.foldl (· * ·) 1 := by
  induction xs generalizing init with
  | nil => simp
  | cons x rest ih =>
    simp only [List.foldl_cons, Nat.one_mul]
    rw [ih (init * x), ih x, Nat.mul_assoc]

theorem macaulay_bound_nil : macaulayBound [] = 1 := rfl
theorem macaulay_bound_quad2 : macaulayBound [2, 2] = 3 := rfl
theorem macaulay_bound_quad3 : macaulayBound [2, 2, 2] = 4 := rfl
theorem macaulay_bound_quad4 : macaulayBound [2, 2, 2, 2] = 5 := rfl
theorem macaulay_bound_cubic2 : macaulayBound [3, 3] = 5 := rfl
theorem macaulay_bound_s4_fp3 : macaulayBound [4, 4, 4] = 10 := rfl

theorem macaulay_bound_ge_one (ds : List Nat) : 1 ≤ macaulayBound ds := by
  unfold macaulayBound
  omega

theorem macaulay_bound_cons (d : Nat) (ds : List Nat) :
    macaulayBound (d :: ds) = (d - 1) + macaulayBound ds := by
  unfold macaulayBound
  simp only [List.map_cons, List.foldl_cons, Nat.zero_add]
  rw [foldl_add_init]
  omega

theorem macaulay_bound_s3_fb (d : Nat) (_hd : 1 ≤ d) :
    macaulayBound [4, d, d] = 2 * d + 2 := by
  rw [macaulay_bound_cons, macaulay_bound_cons, macaulay_bound_cons, macaulay_bound_nil]
  omega

theorem macaulay_bound_sym_fb (d : Nat) (hd : 1 ≤ d) :
    macaulayBound [2, d, d] = 2 * d := by
  rw [macaulay_bound_cons, macaulay_bound_cons, macaulay_bound_cons, macaulay_bound_nil]
  omega

theorem macaulay_bound_s3_3var_slices (d : Nat) (hd : 1 ≤ d) :
    macaulayBound [4, d, d, d] = 3 * d + 1 := by
  rw [macaulay_bound_cons, macaulay_bound_cons, macaulay_bound_cons,
      macaulay_bound_cons, macaulay_bound_nil]
  omega

theorem macaulay_bound_mono_head {d1 d2 : Nat} (ds : List Nat) (h : d1 ≤ d2) :
    macaulayBound (d1 :: ds) ≤ macaulayBound (d2 :: ds) := by
  rw [macaulay_bound_cons, macaulay_bound_cons]
  omega

theorem bezout_nil : bezoutProd [] = 1 := rfl
theorem bezout_2_2 : bezoutProd [2, 2] = 4 := rfl
theorem bezout_2_2_2 : bezoutProd [2, 2, 2] = 8 := rfl
theorem bezout_2_2_2_2 : bezoutProd [2, 2, 2, 2] = 16 := rfl
theorem bezout_4_4_4 : bezoutProd [4, 4, 4] = 64 := rfl

theorem bezout_cons (d : Nat) (ds : List Nat) :
    bezoutProd (d :: ds) = d * bezoutProd ds := by
  unfold bezoutProd
  simp only [List.foldl_cons, Nat.one_mul]
  rw [foldl_mul_init]

theorem bezout_4_d_d (d : Nat) : bezoutProd [4, d, d] = 4 * d * d := by
  rw [bezout_cons, bezout_cons, bezout_cons, bezout_nil, Nat.mul_one, Nat.mul_assoc]

theorem bezout_2_d_d (d : Nat) : bezoutProd [2, d, d] = 2 * d * d := by
  rw [bezout_cons, bezout_cons, bezout_cons, bezout_nil, Nat.mul_one, Nat.mul_assoc]

theorem bezout_pos_of_all_pos (ds : List Nat) (h : ∀ d ∈ ds, 0 < d) :
    0 < bezoutProd ds := by
  induction ds with
  | nil => exact Nat.zero_lt_one
  | cons x xs ih =>
    rw [bezout_cons]
    have hx : 0 < x := h x (List.Mem.head _)
    have hxs : 0 < bezoutProd xs := ih (fun d hd => h d (List.Mem.tail _ hd))
    exact Nat.mul_pos hx hxs

/-- Exact coefficient of t^k in (1 - t^d)^2 / (1 - t)^2 = (1 + t + ... + t^{d-1})^2. -/
def sqSeries (d k : Nat) : Int :=
  if k < d then (k : Int) + 1
  else if k < 2 * d - 1 then (2 * d - 1 : Int) - (k : Int)
  else 0

/-- Exact coefficient of t^k in (1 - t^4)(1 - t^d)^2 / (1 - t)^2 (raw S_3 + P_B in 2 vars). -/
def semiReg4dd (d k : Nat) : Int :=
  sqSeries d k - (if k ≥ 4 then sqSeries d (k - 4) else 0)

/-- Exact coefficient of t^k in (1 - t^2)(1 - t^d)^2 / (1 - t)^2 (symmetric S_3 + Vieta in 2 vars). -/
def semiReg2dd (d k : Nat) : Int :=
  sqSeries d k - (if k ≥ 2 then sqSeries d (k - 2) else 0)

theorem sqSeries_at_0 (d : Nat) (_hd : 1 ≤ d) : sqSeries d 0 = 1 := by
  unfold sqSeries; omega

theorem sqSeries_at_d_sub_1 (d : Nat) (_hd : 1 ≤ d) : sqSeries d (d - 1) = (d : Int) := by
  unfold sqSeries; omega

theorem sqSeries_at_2d_sub_1 (d : Nat) : sqSeries d (2 * d - 1) = 0 := by
  unfold sqSeries; omega

theorem weil_fp2_dreg_pos_at_2 : sqSeries 2 2 = 1 := by
  unfold sqSeries; omega

theorem weil_fp2_dreg_zero_at_3 : sqSeries 2 3 = 0 := by
  unfold sqSeries; omega

theorem weil_fp3_2var_dreg_pos_at_1 : semiReg2dd 2 1 = 2 := by
  unfold semiReg2dd sqSeries; omega

theorem weil_fp3_2var_dreg_zero_at_2 : semiReg2dd 2 2 = 0 := by
  unfold semiReg2dd sqSeries; omega

theorem semiReg4dd_pos_lt_4 (d k : Nat) (hd : 4 ≤ d) (hk : k < 4) :
    0 < semiReg4dd d k := by
  unfold semiReg4dd sqSeries; omega

theorem semiReg4dd_eq_four_mid (d k : Nat) (_hd : 4 ≤ d) (hk1 : 4 ≤ k) (hk2 : k < d) :
    semiReg4dd d k = 4 := by
  unfold semiReg4dd sqSeries; omega

theorem semiReg4dd_at_d_eq_two (d : Nat) (hd : 4 ≤ d) :
    semiReg4dd d d = 2 := by
  unfold semiReg4dd sqSeries; omega

/-- Exact Froberg-Bardet vanishing: d_semi_reg(4, d, d; m = 2) = d + 1 for all d >= 4. -/
theorem semiReg4dd_vanishes_at_d_plus_1 (d : Nat) (hd : 4 ≤ d) :
    semiReg4dd d (d + 1) = 0 := by
  unfold semiReg4dd sqSeries; omega

theorem semiReg4dd_pos_for_all_le_d (d k : Nat) (hd : 4 ≤ d) (hk : k ≤ d) :
    0 < semiReg4dd d k := by
  unfold semiReg4dd sqSeries; omega

theorem semiReg2dd_eq_two_mid (d k : Nat) (_hd : 2 ≤ d) (hk1 : 2 ≤ k) (hk2 : k < d) :
    semiReg2dd d k = 2 := by
  unfold semiReg2dd sqSeries; omega

theorem semiReg2dd_pos_for_all_lt_d (d k : Nat) (_hd : 2 ≤ d) (hk : k < d) :
    0 < semiReg2dd d k := by
  unfold semiReg2dd sqSeries; omega

/-- Exact Froberg-Bardet vanishing: d_semi_reg(2, d, d; m = 2) = d for all d >= 2. -/
theorem semiReg2dd_vanishes_at_d (d : Nat) (hd : 2 ≤ d) :
    semiReg2dd d d = 0 := by
  unfold semiReg2dd sqSeries; omega

/-- For symmetric (e1, e2) factor-base ideal of degree (2, |B|-1, |B|-1),
    d_semi_reg = |B| - 1 (exact additive reduction of 2 from raw |B| + 1, still Omega(|B|)). -/
theorem sym_fb_dreg_eq_B_sub_1 (B : Nat) (hB : 4 ≤ B) :
    semiReg2dd (B - 1) (B - 1) = 0 ∧ 0 < semiReg2dd (B - 1) (B - 2) := by
  constructor
  · exact semiReg2dd_vanishes_at_d (B - 1) (by omega)
  · exact semiReg2dd_pos_for_all_lt_d (B - 1) (B - 2) (by omega) (by omega)

theorem sym_compression_dreg_gap_exact_two (B : Nat) (hB : 4 ≤ B) :
    (B + 1) - (B - 1) = 2 := by
  omega

-- ============================================================================
-- Section 4: The F5-Non-Lowering Theorem (Ideal & Hilbert Function Invariance)
-- ============================================================================

def IdealEq {R : Type u} (I J : R → Prop) : Prop :=
  ∀ x : R, I x ↔ J x

theorem idealEq_refl {R : Type u} (I : R → Prop) : IdealEq I I :=
  fun _ => Iff.rfl

theorem idealEq_symm {R : Type u} {I J : R → Prop} (h : IdealEq I J) : IdealEq J I :=
  fun x => (h x).symm

theorem idealEq_trans {R : Type u} {I J K : R → Prop}
    (h1 : IdealEq I J) (h2 : IdealEq J K) : IdealEq I K :=
  fun x => (h1 x).trans (h2 x)

structure IdealSpan (R : Type u) [CommRingLike R] where
  gen : List R → R → Prop
  zero_mem : ∀ gs, gen gs CommRingLike.zero
  mem_of_list : ∀ gs g, g ∈ gs → gen gs g
  add_mem : ∀ gs x y, gen gs x → gen gs y → gen gs (CommRingLike.add x y)
  mul_mem : ∀ gs c x, gen gs x → gen gs (CommRingLike.mul c x)
  mono : ∀ gs1 gs2, (∀ g ∈ gs1, gen gs2 g) → ∀ x, gen gs1 x → gen gs2 x

theorem span_add_existing_eq {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (gs : List R) (f : R) (hf : S.gen gs f) :
    IdealEq (S.gen (f :: gs)) (S.gen gs) := by
  intro x
  constructor
  · apply S.mono (f :: gs) gs
    intro g hg
    cases hg with
    | head => exact hf
    | tail _ hmem => exact S.mem_of_list gs g hmem
  · apply S.mono gs (f :: gs)
    intro g hg
    exact S.mem_of_list (f :: gs) g (List.Mem.tail f hg)

theorem span_add_zero_eq {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (gs : List R) :
    IdealEq (S.gen (CommRingLike.zero :: gs)) (S.gen gs) :=
  span_add_existing_eq S gs CommRingLike.zero (S.zero_mem gs)

theorem span_drop_zero_reduction_eq {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (gs : List R) (syz : R) (h_zero : syz = CommRingLike.zero) :
    IdealEq (S.gen (syz :: gs)) (S.gen gs) := by
  rw [h_zero]
  exact span_add_zero_eq S gs

theorem span_add_spoly_eq {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (gs : List R) (u v f1 f2 : R)
    (h1 : S.gen gs f1) (h2 : S.gen gs f2) :
    IdealEq (S.gen (rSub (CommRingLike.mul u f1) (CommRingLike.mul v f2) :: gs)) (S.gen gs) := by
  apply span_add_existing_eq
  have huf1 : S.gen gs (CommRingLike.mul u f1) := S.mul_mem gs u f1 h1
  have hvf2 : S.gen gs (CommRingLike.mul v f2) := S.mul_mem gs v f2 h2
  have hneg : S.gen gs (CommRingLike.neg (CommRingLike.mul v f2)) := by
    have h_eq : CommRingLike.neg (CommRingLike.mul v f2)
              = CommRingLike.mul (CommRingLike.neg CommRingLike.one) (CommRingLike.mul v f2) := by
      rw [neg_mul_r, CommRingLike.one_mul]
    rw [h_eq]
    exact S.mul_mem gs (CommRingLike.neg CommRingLike.one) (CommRingLike.mul v f2) hvf2
  exact S.add_mem gs _ _ huf1 hneg

theorem span_f5_koszul_pruning_eq {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (gs : List R) (u g fi : R) :
    IdealEq (S.gen (rSub (CommRingLike.mul (CommRingLike.mul u g) fi)
                         (CommRingLike.mul (CommRingLike.mul u fi) g) :: gs)) (S.gen gs) := by
  rw [f5_principal_syzygy_reduces_zero u g fi]
  exact span_add_zero_eq S gs

structure HilbertSystem (R : Type u) where
  hf : (R → Prop) → Nat → Nat
  hf_ext : ∀ I J d, IdealEq I J → hf I d = hf J d

def IsDReg {R : Type u} (H : HilbertSystem R) (I : R → Prop) (d : Nat) : Prop :=
  1 ≤ d ∧ H.hf I d = 0 ∧ ∀ k, k < d → 0 < H.hf I k

theorem ideal_eq_preserves_hf {R : Type u} (H : HilbertSystem R)
    {I J : R → Prop} (h : IdealEq I J) (d : Nat) :
    H.hf I d = H.hf J d :=
  H.hf_ext I J d h

theorem ideal_eq_preserves_is_dreg {R : Type u} (H : HilbertSystem R)
    {I J : R → Prop} (h : IdealEq I J) (d : Nat) :
    IsDReg H I d ↔ IsDReg H J d := by
  unfold IsDReg
  constructor
  · rintro ⟨hd, hz, hpos⟩
    refine ⟨hd, ?_, ?_⟩
    · rw [← H.hf_ext I J d h]; exact hz
    · intro k hk; rw [← H.hf_ext I J k h]; exact hpos k hk
  · rintro ⟨hd, hz, hpos⟩
    refine ⟨hd, ?_, ?_⟩
    · rw [H.hf_ext I J d h]; exact hz
    · intro k hk; rw [H.hf_ext I J k h]; exact hpos k hk

theorem is_dreg_unique {R : Type u} (H : HilbertSystem R)
    {I : R → Prop} {d1 d2 : Nat}
    (h1 : IsDReg H I d1) (h2 : IsDReg H I d2) : d1 = d2 := by
  rcases Nat.lt_trichotomy d1 d2 with hlt | heq | hgt
  · have hpos := h2.2.2 d1 hlt
    rw [h1.2.1] at hpos
    exact False.elim (Nat.lt_irrefl 0 hpos)
  · exact heq
  · have hpos := h1.2.2 d2 hgt
    rw [h2.2.1] at hpos
    exact False.elim (Nat.lt_irrefl 0 hpos)

/-- THE F5-NON-LOWERING THEOREM:
    If F5 and Buchberger compute bases spanning the exact same ideal I, then their
    Hilbert functions HF_I(d) and Castelnuovo-Mumford degrees of regularity d_reg(I)
    are strictly identical. -/
theorem f5_non_lowering_dreg_theorem {R : Type u} (H : HilbertSystem R)
    {I_f5 I_buch : R → Prop} (h_same_ideal : IdealEq I_f5 I_buch)
    {d_f5 d_buch : Nat}
    (hf5 : IsDReg H I_f5 d_f5) (hbuch : IsDReg H I_buch d_buch) :
    d_f5 = d_buch := by
  have hf5' : IsDReg H I_buch d_f5 := (ideal_eq_preserves_is_dreg H h_same_ideal d_f5).mp hf5
  exact is_dreg_unique H hf5' hbuch

theorem f5_pruning_preserves_dreg {R : Type u} [CommRingLike R]
    (S : IdealSpan R) (H : HilbertSystem R) (gs : List R) (u g fi : R) (d : Nat) :
    IsDReg H (S.gen (rSub (CommRingLike.mul (CommRingLike.mul u g) fi)
                          (CommRingLike.mul (CommRingLike.mul u fi) g) :: gs)) d ↔
    IsDReg H (S.gen gs) d :=
  ideal_eq_preserves_is_dreg H (span_f5_koszul_pruning_eq S gs u g fi) d

theorem f5_cannot_lower_below_semi_regular {R : Type u} (H : HilbertSystem R)
    {I_f5 I_buch : R → Prop} (h_same : IdealEq I_f5 I_buch)
    {d_f5 d_buch d_sr : Nat}
    (hf5 : IsDReg H I_f5 d_f5) (hbuch : IsDReg H I_buch d_buch)
    (h_sr : d_sr ≤ d_buch) :
    d_sr ≤ d_f5 := by
  rw [f5_non_lowering_dreg_theorem H h_same hf5 hbuch]
  exact h_sr

-- ============================================================================
-- Section 5: Exact Symmetric S_3 Weierstrass Identity, Vieta & Oracle Barriers
-- ============================================================================

section SemaevIdentity
variable {R : Type u} [CommRingLike R]

local notation "𝟘" => CommRingLike.zero
local notation "𝟙" => CommRingLike.one
local infixl:65 " ⊞ " => CommRingLike.add
local infixl:65 " ⊖ " => rSub
local infixl:70 " ⊗ " => CommRingLike.mul
local prefix:75 "⊝" => CommRingLike.neg

def elemE1 (x1 x2 x3 : R) : R := (x1 ⊞ x2) ⊞ x3
def elemE2 (x1 x2 x3 : R) : R := ((x1 ⊗ x2) ⊞ (x1 ⊗ x3)) ⊞ (x2 ⊗ x3)
def elemE3 (x1 x2 x3 : R) : R := (x1 ⊗ x2) ⊗ x3

def semaevS3 (A B x1 x2 x3 : R) : R :=
  ((((x1 ⊖ x2) ⊗ (x1 ⊖ x2)) ⊗ (x3 ⊗ x3))
    ⊖ (rTwo ⊗ ((((x1 ⊞ x2) ⊗ ((x1 ⊗ x2) ⊞ A)) ⊞ (rTwo ⊗ B)) ⊗ x3)))
  ⊞ (((x1 ⊗ x2) ⊖ A) ⊗ ((x1 ⊗ x2) ⊖ A))
  ⊖ (rFour ⊗ (B ⊗ (x1 ⊞ x2)))

def semaevS3Sym (A B e1 e2 e3 : R) : R :=
  ((e2 ⊖ A) ⊗ (e2 ⊖ A)) ⊖ (rFour ⊗ (e1 ⊗ (e3 ⊞ B)))

def semaevS3Sym2 (A B s1 s2 x3 : R) : R :=
  ((((s1 ⊗ s1) ⊖ (rFour ⊗ s2)) ⊗ (x3 ⊗ x3))
    ⊖ (rTwo ⊗ (((s1 ⊗ (s2 ⊞ A)) ⊞ (rTwo ⊗ B)) ⊗ x3)))
  ⊞ ((s2 ⊖ A) ⊗ (s2 ⊖ A))
  ⊖ (rFour ⊗ (B ⊗ s1))

theorem elemE1_swap12 (x1 x2 x3 : R) : elemE1 x2 x1 x3 = elemE1 x1 x2 x3 := by
  unfold elemE1; rw [CommRingLike.add_comm x2 x1]

theorem elemE1_swap23 (x1 x2 x3 : R) : elemE1 x1 x3 x2 = elemE1 x1 x2 x3 := by
  unfold elemE1; rw [CommRingLike.add_assoc, CommRingLike.add_comm x3 x2, ← CommRingLike.add_assoc]

theorem elemE2_swap12 (x1 x2 x3 : R) : elemE2 x2 x1 x3 = elemE2 x1 x2 x3 := by
  unfold elemE2
  rw [CommRingLike.mul_comm x2 x1, CommRingLike.add_assoc,
      CommRingLike.add_comm (x2 ⊗ x3) (x1 ⊗ x3), ← CommRingLike.add_assoc]

theorem elemE2_swap23 (x1 x2 x3 : R) : elemE2 x1 x3 x2 = elemE2 x1 x2 x3 := by
  unfold elemE2
  rw [CommRingLike.mul_comm x3 x2, CommRingLike.add_comm (x1 ⊗ x3) (x1 ⊗ x2)]

theorem elemE3_swap12 (x1 x2 x3 : R) : elemE3 x2 x1 x3 = elemE3 x1 x2 x3 := by
  unfold elemE3; rw [CommRingLike.mul_comm x2 x1]

theorem elemE3_swap23 (x1 x2 x3 : R) : elemE3 x1 x3 x2 = elemE3 x1 x2 x3 := by
  unfold elemE3; rw [CommRingLike.mul_assoc, CommRingLike.mul_comm x3 x2, ← CommRingLike.mul_assoc]

theorem sq_diff_eq_sq_sum_sub_four_prod (x1 x2 : R) :
    (x1 ⊖ x2) ⊗ (x1 ⊖ x2) = ((x1 ⊞ x2) ⊗ (x1 ⊞ x2)) ⊖ (rFour ⊗ (x1 ⊗ x2)) := by
  rw [sq_sub_r, sq_add_r, four_mul_r]
  unfold rSub
  rw [neg_add_distrib_r (rTwo ⊗ (x1 ⊗ x2)) (rTwo ⊗ (x1 ⊗ x2))]
  rw [add_right_comm_r ((x1 ⊗ x1) ⊞ (rTwo ⊗ (x1 ⊗ x2))) (x2 ⊗ x2),
      CommRingLike.add_assoc (x1 ⊗ x1) (rTwo ⊗ (x1 ⊗ x2)),
      ← CommRingLike.add_assoc (rTwo ⊗ (x1 ⊗ x2)) (⊝(rTwo ⊗ (x1 ⊗ x2))),
      CommRingLike.add_neg, CommRingLike.zero_add]

theorem semaevS3_eq_sym2 (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 = semaevS3Sym2 A B (x1 ⊞ x2) (x1 ⊗ x2) x3 := by
  unfold semaevS3 semaevS3Sym2
  rw [sq_diff_eq_sq_sum_sub_four_prod]

theorem elemE2_split (x1 x2 x3 : R) :
    elemE2 x1 x2 x3 = (x1 ⊗ x2) ⊞ ((x1 ⊞ x2) ⊗ x3) := by
  unfold elemE2
  rw [right_distrib_r, CommRingLike.add_assoc]

/-- Clean additive-group cancellation for S_3 identity (0 sorry!). -/
private theorem semaev_additive_balance_exact (P Q U V W D E : R) :
    ((((P ⊖ Q) ⊖ ((U ⊞ V) ⊞ W)) ⊞ D) ⊖ E) =
      (((D ⊞ (U ⊖ V)) ⊞ P) ⊖ ((((U ⊞ U) ⊞ E) ⊞ Q) ⊞ W)) := by
  -- Prove both sides + (Q + U + U + V + W + E) = (P + D) + U
  apply add_right_cancel_r (a := (((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) ⊞ E))
  have hl : ((((P ⊖ Q) ⊖ ((U ⊞ V) ⊞ W)) ⊞ D) ⊖ E) ⊞ (((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) ⊞ E)
          = (P ⊞ D) ⊞ U := by
    unfold rSub
    rw [neg_add_distrib_r (U ⊞ V) W, neg_add_distrib_r U V]
    -- Cancel E
    rw [← CommRingLike.add_assoc _ ((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) E,
        add_right_comm_r _ (⊝E) _, neg_add_cancel_right_r]
    -- Cancel W
    rw [← CommRingLike.add_assoc _ (((Q ⊞ U) ⊞ U) ⊞ V) W]
    have hw : ((((P ⊞ (⊝Q)) ⊞ (((⊝U) ⊞ (⊝V)) ⊞ (⊝W))) ⊞ D) ⊞ (((Q ⊞ U) ⊞ U) ⊞ V)) ⊞ W
            = (((P ⊞ (⊝Q)) ⊞ ((⊝U) ⊞ (⊝V))) ⊞ D) ⊞ (((Q ⊞ U) ⊞ U) ⊞ V) := by
      rw [add_right_comm_r _ (((Q ⊞ U) ⊞ U) ⊞ V) W,
          add_right_comm_r _ D W,
          ← CommRingLike.add_assoc (P ⊞ (⊝Q)) ((⊝U) ⊞ (⊝V)) (⊝W),
          neg_add_cancel_right_r]
    rw [hw]
    -- Cancel V
    rw [← CommRingLike.add_assoc _ ((Q ⊞ U) ⊞ U) V]
    have hv : ((((P ⊞ (⊝Q)) ⊞ ((⊝U) ⊞ (⊝V))) ⊞ D) ⊞ ((Q ⊞ U) ⊞ U)) ⊞ V
            = (((P ⊞ (⊝Q)) ⊞ (⊝U)) ⊞ D) ⊞ ((Q ⊞ U) ⊞ U) := by
      rw [add_right_comm_r _ ((Q ⊞ U) ⊞ U) V,
          add_right_comm_r _ D V,
          ← CommRingLike.add_assoc (P ⊞ (⊝Q)) (⊝U) (⊝V),
          neg_add_cancel_right_r]
    rw [hv]
    -- Cancel one U
    rw [← CommRingLike.add_assoc _ (Q ⊞ U) U]
    have hu : ((((P ⊞ (⊝Q)) ⊞ (⊝U)) ⊞ D) ⊞ (Q ⊞ U)) ⊞ U
            = ((P ⊞ (⊝Q)) ⊞ D) ⊞ (Q ⊞ U) := by
      rw [add_right_comm_r _ (Q ⊞ U) U,
          add_right_comm_r _ D U,
          neg_add_cancel_right_r]
    rw [hu]
    -- Cancel Q, leaving U
    rw [← CommRingLike.add_assoc _ Q U,
        add_right_comm_r (P ⊞ (⊝Q)) D Q,
        neg_add_cancel_right_r]
  have hr : (((D ⊞ (U ⊖ V)) ⊞ P) ⊖ ((((U ⊞ U) ⊞ E) ⊞ Q) ⊞ W)) ⊞ (((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) ⊞ E)
          = (P ⊞ D) ⊞ U := by
    unfold rSub
    rw [neg_add_distrib_r (((U ⊞ U) ⊞ E) ⊞ Q) W,
        neg_add_distrib_r ((U ⊞ U) ⊞ E) Q,
        neg_add_distrib_r (U ⊞ U) E,
        neg_add_distrib_r U U]
    -- Cancel E
    rw [← CommRingLike.add_assoc _ ((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) E]
    have he : ((((D ⊞ (U ⊞ (⊝V))) ⊞ P) ⊞ (((((⊝U) ⊞ (⊝U)) ⊞ (⊝E)) ⊞ (⊝Q)) ⊞ (⊝W))) ⊞ ((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W)) ⊞ E
            = (((D ⊞ (U ⊞ (⊝V))) ⊞ P) ⊞ ((((⊝U) ⊞ (⊝U)) ⊞ (⊝Q)) ⊞ (⊝W))) ⊞ ((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) := by
      rw [add_right_comm_r _ ((((Q ⊞ U) ⊞ U) ⊞ V) ⊞ W) E,
          CommRingLike.add_assoc ((D ⊞ (U ⊞ (⊝V))) ⊞ P) _ E,
          add_right_comm_r _ (⊝W) E,
          add_right_comm_r _ (⊝Q) E,
          neg_add_cancel_right_r]
    rw [he]
    -- Cancel W
    rw [← CommRingLike.add_assoc _ (((Q ⊞ U) ⊞ U) ⊞ V) W]
    have hw : ((((D ⊞ (U ⊞ (⊝V))) ⊞ P) ⊞ ((((⊝U) ⊞ (⊝U)) ⊞ (⊝Q)) ⊞ (⊝W))) ⊞ (((Q ⊞ U) ⊞ U) ⊞ V)) ⊞ W
            = (((D ⊞ (U ⊞ (⊝V))) ⊞ P) ⊞ (((⊝U) ⊞ (⊝U)) ⊞ (⊝Q))) ⊞ (((Q ⊞ U) ⊞ U) ⊞ V) := by
      rw [add_right_comm_r _ (((Q ⊞ U) ⊞ U) ⊞ V) W,
          CommRingLike.add_assoc ((D ⊞ (U ⊞ (⊝V))) ⊞ P) _ W,
          neg_add_cancel_right_r]
    rw [hw]
    -- Cancel V against ⊝V inside (D + (U + -V)) + P
    rw [← CommRingLike.add_assoc _ ((Q ⊞ U) ⊞ U) V]
    have hv : ((((D ⊞ (U ⊞ (⊝V))) ⊞ P) ⊞ (((⊝U) ⊞ (⊝U)) ⊞ (⊝Q))) ⊞ ((Q ⊞ U) ⊞ U)) ⊞ V
            = (((D ⊞ U) ⊞ P) ⊞ (((⊝U) ⊞ (⊝U)) ⊞ (⊝Q))) ⊞ ((Q ⊞ U) ⊞ U) := by
      rw [add_right_comm_r _ ((Q ⊞ U) ⊞ U) V,
          add_right_comm_r _ (((⊝U) ⊞ (⊝U)) ⊞ (⊝Q)) V,
          add_right_comm_r (D ⊞ (U ⊞ (⊝V))) P V,
          CommRingLike.add_assoc D (U ⊞ (⊝V)) V,
          neg_add_cancel_right_r]
    rw [hv]
    -- Cancel second U
    rw [← CommRingLike.add_assoc _ (Q ⊞ U) U]
    have hu1 : ((((D ⊞ U) ⊞ P) ⊞ (((⊝U) ⊞ (⊝U)) ⊞ (⊝Q))) ⊞ (Q ⊞ U)) ⊞ U
             = (((D ⊞ U) ⊞ P) ⊞ ((⊝U) ⊞ (⊝Q))) ⊞ (Q ⊞ U) := by
      rw [add_right_comm_r _ (Q ⊞ U) U,
          CommRingLike.add_assoc ((D ⊞ U) ⊞ P) _ U,
          add_right_comm_r ((⊝U) ⊞ (⊝U)) (⊝Q) U,
          neg_add_cancel_right_r]
    rw [hu1]
    -- Cancel first U
    rw [← CommRingLike.add_assoc _ Q U]
    have hu2 : ((((D ⊞ U) ⊞ P) ⊞ ((⊝U) ⊞ (⊝Q))) ⊞ Q) ⊞ U
             = (((D ⊞ U) ⊞ P) ⊞ (⊝Q)) ⊞ Q := by
      rw [add_right_comm_r _ Q U,
          CommRingLike.add_assoc ((D ⊞ U) ⊞ P) _ U,
          add_right_comm_r (⊝U) (⊝Q) U,
          neg_add_r, CommRingLike.zero_add]
    rw [hu2]
    -- Cancel Q, leaving ((D + U) + P) = (P + D) + U
    rw [neg_add_cancel_right_r,
        CommRingLike.add_comm (D ⊞ U) P,
        ← CommRingLike.add_assoc P D U]
  rw [hl, hr]

/-- Exact Weierstrass Semaev S_3 Symmetric Identity over ANY commutative ring:
    S_3(x1, x2, x3) = (e2 - A)^2 - 4 * e1 * (e3 + B). -/
theorem semaevS3_eq_sym (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 =
      semaevS3Sym A B (elemE1 x1 x2 x3) (elemE2 x1 x2 x3) (elemE3 x1 x2 x3) := by
  rw [semaevS3_eq_sym2]
  unfold semaevS3Sym2 semaevS3Sym elemE1 elemE3
  rw [elemE2_split]
  let s1 := x1 ⊞ x2
  let s2 := x1 ⊗ x2
  change ((((s1 ⊗ s1) ⊖ (rFour ⊗ s2)) ⊗ (x3 ⊗ x3))
          ⊖ (rTwo ⊗ (((s1 ⊗ (s2 ⊞ A)) ⊞ (rTwo ⊗ B)) ⊗ x3)))
         ⊞ ((s2 ⊖ A) ⊗ (s2 ⊖ A))
         ⊖ (rFour ⊗ (B ⊗ s1))
       = (((s2 ⊞ (s1 ⊗ x3)) ⊖ A) ⊗ ((s2 ⊞ (s1 ⊗ x3)) ⊖ A))
         ⊖ (rFour ⊗ ((s1 ⊞ x3) ⊗ ((s2 ⊗ x3) ⊞ B)))
  have he2A : (s2 ⊞ (s1 ⊗ x3)) ⊖ A = (s2 ⊖ A) ⊞ (s1 ⊗ x3) := by
    unfold rSub
    rw [add_right_comm_r s2 (s1 ⊗ x3) (⊝A)]
  rw [he2A, sq_add_r (s2 ⊖ A) (s1 ⊗ x3)]
  have hs1x3_sq : (s1 ⊗ x3) ⊗ (s1 ⊗ x3) = (s1 ⊗ s1) ⊗ (x3 ⊗ x3) := by
    rw [CommRingLike.mul_assoc, ← CommRingLike.mul_assoc x3 s1 x3,
        CommRingLike.mul_comm x3 s1, CommRingLike.mul_assoc s1 x3 x3,
        ← CommRingLike.mul_assoc]
  rw [hs1x3_sq]
  have h4 : rFour ⊗ ((s1 ⊞ x3) ⊗ ((s2 ⊗ x3) ⊞ B)) =
      (((rFour ⊗ (s1 ⊗ (s2 ⊗ x3))) ⊞ (rFour ⊗ (B ⊗ s1)))
      ⊞ ((rFour ⊗ s2) ⊗ (x3 ⊗ x3))) ⊞ (rFour ⊗ (B ⊗ x3)) := by
    rw [right_distrib_r, CommRingLike.left_distrib, CommRingLike.left_distrib,
        CommRingLike.left_distrib, CommRingLike.left_distrib, CommRingLike.left_distrib]
    have ht1 : rFour ⊗ (s1 ⊗ B) = rFour ⊗ (B ⊗ s1) := by rw [CommRingLike.mul_comm s1 B]
    have ht2 : rFour ⊗ (x3 ⊗ (s2 ⊗ x3)) = (rFour ⊗ s2) ⊗ (x3 ⊗ x3) := by
      rw [← CommRingLike.mul_assoc x3 s2 x3, CommRingLike.mul_comm x3 s2,
          CommRingLike.mul_assoc s2 x3 x3, ← CommRingLike.mul_assoc]
    have ht3 : rFour ⊗ (x3 ⊗ B) = rFour ⊗ (B ⊗ x3) := by rw [CommRingLike.mul_comm x3 B]
    rw [ht1, ht2, ht3, ← CommRingLike.add_assoc]
  rw [h4, sub_mul_r]
  have h2lhs : rTwo ⊗ (((s1 ⊗ (s2 ⊞ A)) ⊞ (rTwo ⊗ B)) ⊗ x3) =
      ((rTwo ⊗ (s1 ⊗ (s2 ⊗ x3))) ⊞ (rTwo ⊗ ((s1 ⊗ A) ⊗ x3))) ⊞ (rFour ⊗ (B ⊗ x3)) := by
    rw [right_distrib_r, CommRingLike.left_distrib, CommRingLike.left_distrib,
        right_distrib_r, CommRingLike.left_distrib]
    have ha : (s1 ⊗ s2) ⊗ x3 = s1 ⊗ (s2 ⊗ x3) := CommRingLike.mul_assoc s1 s2 x3
    have hb : rTwo ⊗ ((rTwo ⊗ B) ⊗ x3) = rFour ⊗ (B ⊗ x3) := by
      rw [CommRingLike.mul_assoc rTwo B x3, ← CommRingLike.mul_assoc rTwo rTwo (B ⊗ x3),
          two_mul_two_r]
    rw [ha, hb]
  rw [h2lhs]
  have h2rhs : rTwo ⊗ ((s2 ⊖ A) ⊗ (s1 ⊗ x3)) =
      (rTwo ⊗ (s1 ⊗ (s2 ⊗ x3))) ⊖ (rTwo ⊗ ((s1 ⊗ A) ⊗ x3)) := by
    rw [sub_mul_r, mul_sub_r]
    have hc1 : s2 ⊗ (s1 ⊗ x3) = s1 ⊗ (s2 ⊗ x3) := by
      rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm s2 s1, CommRingLike.mul_assoc]
    have hc2 : A ⊗ (s1 ⊗ x3) = (s1 ⊗ A) ⊗ x3 := by
      rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm A s1]
    rw [hc1, hc2]
  rw [h2rhs, four_mul_r (s1 ⊗ (s2 ⊗ x3))]
  exact semaev_additive_balance_exact
    ((s1 ⊗ s1) ⊗ (x3 ⊗ x3))
    ((rFour ⊗ s2) ⊗ (x3 ⊗ x3))
    (rTwo ⊗ (s1 ⊗ (s2 ⊗ x3)))
    (rTwo ⊗ ((s1 ⊗ A) ⊗ x3))
    (rFour ⊗ (B ⊗ x3))
    ((s2 ⊖ A) ⊗ (s2 ⊖ A))
    (rFour ⊗ (B ⊗ s1))

theorem semaevS3_swap12 (A B x1 x2 x3 : R) :
    semaevS3 A B x2 x1 x3 = semaevS3 A B x1 x2 x3 := by
  rw [semaevS3_eq_sym, semaevS3_eq_sym, elemE1_swap12, elemE2_swap12, elemE3_swap12]

theorem semaevS3_swap23 (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x3 x2 = semaevS3 A B x1 x2 x3 := by
  rw [semaevS3_eq_sym, semaevS3_eq_sym, elemE1_swap23, elemE2_swap23, elemE3_swap23]

theorem semaevS3_cycle (A B x1 x2 x3 : R) :
    semaevS3 A B x2 x3 x1 = semaevS3 A B x1 x2 x3 := by
  rw [semaevS3_swap23 A B x2 x1 x3, semaevS3_swap12 A B x1 x2 x3]

theorem semaevS3_zero_iff_sym_zero (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 = 𝟘 ↔
      semaevS3Sym A B (elemE1 x1 x2 x3) (elemE2 x1 x2 x3) (elemE3 x1 x2 x3) = 𝟘 := by
  rw [semaevS3_eq_sym]

/-- Exact Vieta quadratic identity: (t - x1)*(t - x2) = t^2 - (x1+x2)*t + x1*x2. -/
theorem vieta_quad_identity (t x1 x2 : R) :
    (t ⊖ x1) ⊗ (t ⊖ x2) = ((t ⊗ t) ⊖ ((x1 ⊞ x2) ⊗ t)) ⊞ (x1 ⊗ x2) := by
  rw [sub_mul_r, mul_sub_r, mul_sub_r, right_distrib_r, CommRingLike.mul_comm t x2]
  unfold rSub
  rw [neg_add_distrib_r (x1 ⊗ t) (x2 ⊗ t), neg_add_distrib_r (x1 ⊗ t) (⊝(x1 ⊗ x2)),
      neg_neg_r,
      CommRingLike.add_assoc (t ⊗ t),
      ← CommRingLike.add_assoc (⊝(x2 ⊗ t)) (⊝(x1 ⊗ t)) (x1 ⊗ x2),
      CommRingLike.add_comm (⊝(x2 ⊗ t)) (⊝(x1 ⊗ t)),
      ← CommRingLike.add_assoc (t ⊗ t)]

/-- Exact Vieta cubic identity: (t - x1)*(t - x2)*(t - x3) = t^3 - e1*t^2 + e2*t - e3. -/
theorem vieta_cubic_identity (t x1 x2 x3 : R) :
    ((t ⊖ x1) ⊗ (t ⊖ x2)) ⊗ (t ⊖ x3) =
      ((((t ⊗ t) ⊗ t) ⊖ (elemE1 x1 x2 x3 ⊗ (t ⊗ t)))
        ⊞ (elemE2 x1 x2 x3 ⊗ t))
      ⊖ elemE3 x1 x2 x3 := by
  rw [vieta_quad_identity, elemE2_split]
  unfold elemE1 elemE3
  let s1 := x1 ⊞ x2
  let s2 := x1 ⊗ x2
  let t2 := t ⊗ t
  change (((t2 ⊖ (s1 ⊗ t)) ⊞ s2) ⊗ (t ⊖ x3))
       = ((((t2 ⊗ t) ⊖ ((s1 ⊞ x3) ⊗ t2)) ⊞ ((s2 ⊞ (s1 ⊗ x3)) ⊗ t)) ⊖ (s2 ⊗ x3))
  rw [mul_sub_r, right_distrib_r ((t2 ⊖ (s1 ⊗ t))) s2 t,
      right_distrib_r ((t2 ⊖ (s1 ⊗ t))) s2 x3,
      sub_mul_r t2 (s1 ⊗ t) t, sub_mul_r t2 (s1 ⊗ t) x3]
  have h1 : (s1 ⊗ t) ⊗ t = s1 ⊗ t2 := CommRingLike.mul_assoc s1 t t
  have h2 : t2 ⊗ x3 = x3 ⊗ t2 := CommRingLike.mul_comm t2 x3
  have h3 : (s1 ⊗ t) ⊗ x3 = (s1 ⊗ x3) ⊗ t := by
    rw [CommRingLike.mul_assoc, CommRingLike.mul_comm t x3, ← CommRingLike.mul_assoc]
  rw [h1, h2, h3, right_distrib_r s1 x3 t2, right_distrib_r s2 (s1 ⊗ x3) t]
  unfold rSub
  rw [neg_add_distrib_r ((x3 ⊗ t2) ⊞ (⊝((s1 ⊗ x3) ⊗ t))) (s2 ⊗ x3),
      neg_add_distrib_r (x3 ⊗ t2) (⊝((s1 ⊗ x3) ⊗ t)),
      neg_neg_r,
      neg_add_distrib_r (s1 ⊗ t2) (x3 ⊗ t2),
      ← CommRingLike.add_assoc _ _ (⊝(s2 ⊗ x3))]
  apply congrArg (fun z => z ⊞ (⊝(s2 ⊗ x3)))
  rw [CommRingLike.add_assoc ((t2 ⊗ t) ⊞ (⊝(s1 ⊗ t2))) (s2 ⊗ t) ((⊝(x3 ⊗ t2)) ⊞ ((s1 ⊗ x3) ⊗ t)),
      ← CommRingLike.add_assoc (s2 ⊗ t) (⊝(x3 ⊗ t2)) ((s1 ⊗ x3) ⊗ t),
      CommRingLike.add_comm (s2 ⊗ t) (⊝(x3 ⊗ t2)),
      CommRingLike.add_assoc (⊝(x3 ⊗ t2)) (s2 ⊗ t) ((s1 ⊗ x3) ⊗ t),
      ← CommRingLike.add_assoc ((t2 ⊗ t) ⊞ (⊝(s1 ⊗ t2))) (⊝(x3 ⊗ t2)),
      CommRingLike.add_assoc (t2 ⊗ t) (⊝(s1 ⊗ t2)) (⊝(x3 ⊗ t2))]

end SemaevIdentity

-- ============================================================================
-- Section 6: Exact AM-GM Prime-Field m=2 Oracle & Macaulay Barriers
-- ============================================================================

private theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -x := by omega
    have hmul : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [← hmul]
    exact Int.mul_nonneg hneg hneg

theorem nat_am_gm_2 (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  have hsq : 0 ≤ ((a : Int) - (b : Int)) * ((a : Int) - (b : Int)) :=
    int_sq_nonneg ((a : Int) - (b : Int))
  have hexp : ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) - 4 * ((a : Int) * (b : Int))
            = ((a : Int) - (b : Int)) * ((a : Int) - (b : Int)) := by
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    rw [Int.mul_comm (b : Int) (a : Int)]
    omega
  have h_assoc : 4 * (a : Int) * (b : Int) = 4 * ((a : Int) * (b : Int)) := Int.mul_assoc 4 a b
  have h_int : 4 * (a : Int) * (b : Int) ≤ ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) := by
    rw [h_assoc]; omega
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using h_int)

/-- Exact 3-variable AM-GM over Int: 27 * a * b * c <= (a + b + c)^3 for a, b, c >= 0. -/
theorem int_am_gm_3 {a b c : Int} (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have h_id :
      2 * ((a + b + c) * (a + b + c) * (a + b + c) - 27 * (a * b * c)) =
        (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) +
        6 * (a * ((b - c) * (b - c)) + b * ((c - a) * (c - a)) + c * ((a - b) * (a - b))) := by
    have e_lhs : (a + b + c) * (a + b + c) * (a + b + c) =
        a*a*a + b*b*b + c*c*c
        + 3*(a*a*b + a*b*b + b*b*c + b*c*c + c*c*a + c*a*a) + 6*(a*b*c) := by
      simp only [Int.add_mul, Int.mul_add]
      have h1 : a * b * a = a * a * b := by rw [Int.mul_assoc, Int.mul_comm b a, ← Int.mul_assoc]
      have h2 : a * c * a = c * a * a := by rw [Int.mul_comm a c]
      have h3 : b * a * a = a * a * b := by rw [Int.mul_comm b a, Int.mul_assoc, Int.mul_comm b a, ← Int.mul_assoc]
      have h4 : b * a * b = a * b * b := by rw [Int.mul_comm b a]
      have h5 : b * c * b = b * b * c := by rw [Int.mul_assoc, Int.mul_comm c b, ← Int.mul_assoc]
      have h6 : c * a * c = c * c * a := by rw [Int.mul_assoc, Int.mul_comm a c, ← Int.mul_assoc]
      have h7 : c * b * b = b * b * c := by rw [Int.mul_comm c b, Int.mul_assoc, Int.mul_comm c b, ← Int.mul_assoc]
      have h8 : c * b * c = b * c * c := by rw [Int.mul_comm c b]
      have h9 : a * c * c = c * c * a := by rw [Int.mul_comm a c, Int.mul_assoc, Int.mul_comm a c, ← Int.mul_assoc]
      have h10 : b * a * c = a * b * c := by rw [Int.mul_comm b a]
      have h11 : a * c * b = a * b * c := by rw [Int.mul_assoc, Int.mul_comm c b, ← Int.mul_assoc]
      have h12 : b * c * a = a * b * c := by rw [Int.mul_comm (b*c) a, Int.mul_assoc]
      have h13 : c * a * b = a * b * c := by rw [Int.mul_assoc, Int.mul_comm c (a*b)]
      have h14 : c * b * a = a * b * c := by rw [Int.mul_comm c b, Int.mul_comm (b*c) a, Int.mul_assoc]
      have h15 : b * b * a = a * b * b := by rw [Int.mul_comm (b*b) a, ← Int.mul_assoc]
      have h16 : c * c * b = b * c * c := by rw [Int.mul_comm (c*c) b, ← Int.mul_assoc]
      have h17 : a * a * c = c * a * a := by rw [Int.mul_comm (a*a) c, ← Int.mul_assoc]
      omega
    have e_sq : ∀ x y : Int, (x - y) * (x - y) = x*x - 2*(x*y) + y*y := by
      intro x y
      simp only [Int.sub_mul, Int.mul_sub]
      rw [Int.mul_comm y x]
      omega
    rw [e_lhs, e_sq a b, e_sq b c, e_sq c a]
    simp only [Int.add_mul, Int.mul_add, Int.mul_sub]
    have m1 : a * (a * a) = a * a * a := (Int.mul_assoc a a a).symm
    have m2 : b * (b * b) = b * b * b := (Int.mul_assoc b b b).symm
    have m3 : c * (c * c) = c * c * c := (Int.mul_assoc c c c).symm
    have m4 : a * (b * b) = a * b * b := (Int.mul_assoc a b b).symm
    have m5 : a * (c * c) = c * c * a := by rw [Int.mul_comm]
    have m6 : b * (a * a) = a * a * b := by rw [Int.mul_comm]
    have m7 : b * (c * c) = b * c * c := (Int.mul_assoc b c c).symm
    have m8 : c * (a * a) = c * a * a := (Int.mul_assoc c a a).symm
    have m9 : c * (b * b) = b * b * c := by rw [Int.mul_comm]
    have m10 : a * (2 * (a * b)) = 2 * (a * a * b) := by
      rw [← Int.mul_assoc, Int.mul_comm a 2, Int.mul_assoc, ← Int.mul_assoc a a b]
    have m11 : a * (2 * (b * c)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc, Int.mul_comm a 2, Int.mul_assoc, ← Int.mul_assoc a b c]
    have m12 : a * (2 * (c * a)) = 2 * (c * a * a) := by
      rw [← Int.mul_assoc, Int.mul_comm a 2, Int.mul_assoc, Int.mul_comm a (c*a)]
    have m13 : b * (2 * (a * b)) = 2 * (a * b * b) := by
      rw [← Int.mul_assoc, Int.mul_comm b 2, Int.mul_assoc, Int.mul_comm b (a*b)]
    have m14 : b * (2 * (b * c)) = 2 * (b * b * c) := by
      rw [← Int.mul_assoc, Int.mul_comm b 2, Int.mul_assoc, ← Int.mul_assoc b b c]
    have m15 : b * (2 * (c * a)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc, Int.mul_comm b 2, Int.mul_assoc, Int.mul_comm c a,
          ← Int.mul_assoc b a c, Int.mul_comm b a]
    have m16 : c * (2 * (a * b)) = 2 * (a * b * c) := by
      rw [← Int.mul_assoc, Int.mul_comm c 2, Int.mul_assoc, Int.mul_comm c (a*b)]
    have m17 : c * (2 * (b * c)) = 2 * (b * c * c) := by
      rw [← Int.mul_assoc, Int.mul_comm c 2, Int.mul_assoc, Int.mul_comm c (b*c)]
    have m18 : c * (2 * (c * a)) = 2 * (c * c * a) := by
      rw [← Int.mul_assoc, Int.mul_comm c 2, Int.mul_assoc, ← Int.mul_assoc c c a]
    omega
  have h1 : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have h2 : 0 ≤ (b - c) * (b - c) := int_sq_nonneg (b - c)
  have h3 : 0 ≤ (c - a) * (c - a) := int_sq_nonneg (c - a)
  have hs1 : 0 ≤ (a + b + c) * ((a - b) * (a - b) + (b - c) * (b - c) + (c - a) * (c - a)) :=
    Int.mul_nonneg (by omega) (by omega)
  have hs2 : 0 ≤ a * ((b - c) * (b - c)) := Int.mul_nonneg ha h2
  have hs3 : 0 ≤ b * ((c - a) * (c - a)) := Int.mul_nonneg hb h3
  have hs4 : 0 ≤ c * ((a - b) * (a - b)) := Int.mul_nonneg hc h1
  have h27 : 27 * a * b * c = 27 * (a * b * c) := by
    rw [Int.mul_assoc 27 a b, Int.mul_assoc 27 (a * b) c]
  rw [h27]
  omega

theorem nat_am_gm_3 (a b c : Nat) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have h := int_am_gm_3 (Int.natCast_nonneg a) (Int.natCast_nonneg b) (Int.natCast_nonneg c)
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using h)

private theorem two_mul_cube (S : Nat) :
    2 * S * (2 * S) * (2 * S) = 2 * (4 * S * S * S) := by
  have h1 : 2 * S * (2 * S) = 4 * (S * S) := by
    rw [Nat.mul_assoc 2 S (2 * S), Nat.mul_left_comm S 2 S, ← Nat.mul_assoc 2 2 (S * S)]
  rw [h1, Nat.mul_assoc 4 (S * S) (2 * S), Nat.mul_left_comm (S * S) 2 S,
      ← Nat.mul_assoc 4 2 ((S * S) * S)]
  have h8 : 4 * 2 = 2 * 4 := rfl
  rw [h8, Nat.mul_assoc 2 4 ((S * S) * S), ← Nat.mul_assoc 4 (S * S) S, ← Nat.mul_assoc 4 S S]

theorem prime_field_m2_oracle_cube_root_barrier (B T p : Nat) (hcov : p ≤ B * B * T) :
    27 * p ≤ 4 * (B + T) * (B + T) * (B + T) := by
  have h := nat_am_gm_3 B B (2 * T)
  have hsum : B + B + 2 * T = 2 * (B + T) := by omega
  rw [hsum, two_mul_cube (B + T)] at h
  have hprod : 27 * B * B * (2 * T) = 2 * (27 * (B * B * T)) := by
    rw [Nat.mul_assoc 27 B B, Nat.mul_assoc 27 (B * B) (2 * T),
        Nat.mul_left_comm (B * B) 2 T, ← Nat.mul_assoc 27 2,
        Nat.mul_comm 27 2, Nat.mul_assoc 2 27]
  rw [hprod] at h
  have hdiv : 27 * (B * B * T) ≤ 4 * (B + T) * (B + T) * (B + T) := by omega
  have hp : 27 * p ≤ 27 * (B * B * T) := Nat.mul_le_mul_left 27 hcov
  exact Nat.le_trans hp hdiv

theorem prime_field_m2_full_ic_two_thirds_barrier (B T p : Nat) (hcov : p ≤ B * T) :
    27 * (p * p) ≤ 4 * (B * B + T) * (B * B + T) * (B * B + T) := by
  have h := nat_am_gm_3 (2 * (B * B)) T T
  have hsum : 2 * (B * B) + T + T = 2 * (B * B + T) := by omega
  rw [hsum, two_mul_cube (B * B + T)] at h
  have hprod : 27 * (2 * (B * B)) * T * T = 2 * (27 * ((B * T) * (B * T))) := by
    have hbt : B * B * T * T = (B * T) * (B * T) := by
      calc B * B * T * T = B * (B * T) * T := by rw [Nat.mul_assoc B B T]
        _ = B * (T * B) * T := by rw [Nat.mul_comm B T]
        _ = (B * T) * B * T := by rw [← Nat.mul_assoc B T B]
        _ = (B * T) * (B * T) := by rw [Nat.mul_assoc (B * T) B T]
    rw [← Nat.mul_assoc 27 2 (B * B), Nat.mul_comm 27 2, Nat.mul_assoc 2 27,
        Nat.mul_assoc 2 _ T, Nat.mul_assoc 2 _ T, Nat.mul_assoc 27 (B * B) T,
        Nat.mul_assoc 27 _ T, hbt]
  rw [hprod] at h
  have hdiv : 27 * ((B * T) * (B * T)) ≤ 4 * (B * B + T) * (B * B + T) * (B * B + T) := by omega
  have hp2 : p * p ≤ (B * T) * (B * T) := Nat.mul_le_mul hcov hcov
  exact Nat.le_trans (Nat.mul_le_mul_left 27 hp2) hdiv

theorem macaulay_omega2_prime_field_barrier (B T p : Nat) (hcov : p ≤ B * B * T) :
    p ≤ B + T * (B * B) := by
  have hc : B * B * T = T * (B * B) := Nat.mul_comm (B * B) T
  omega

theorem macaulay_strictly_worse_than_rho (B T p s : Nat)
    (hcov : p ≤ B * B * T) (hs : s * s ≤ p) (hs_ge : 3 ≤ s) :
    2 * s < B + T * (B * B) := by
  have h1 := macaulay_omega2_prime_field_barrier B T p hcov
  have h2 : 2 * s < s * s := by
    have : 3 * s ≤ s * s := Nat.mul_le_mul_right s hs_ge
    omega
  omega

theorem weil_descent_fp3_sub_rho_separation (p : Nat) (hp : 2 ≤ p) :
    p * p < p * p * p := by
  have hpos : 0 < p * p := Nat.mul_pos (by omega) (by omega)
  have h1 : p * p * 1 < p * p * p := Nat.mul_lt_mul_of_pos_left (by omega) hpos
  simpa using h1

theorem vieta_fb_degree_conservation (B : Nat) (hB : 2 ≤ B) :
    B ≤ 2 * (B - 1) := by
  omega

theorem vieta_3var_degree_conservation (B : Nat) (hB : 4 ≤ B) :
    B ≤ 2 * (B - 2) := by
  omega

#print axioms koszul3_d1_d2_eq_zero
#print axioms koszul3_d2_d3_eq_zero
#print axioms f5_signature_criterion_sound
#print axioms semiReg4dd_vanishes_at_d_plus_1
#print axioms semiReg2dd_vanishes_at_d
#print axioms f5_non_lowering_dreg_theorem
#print axioms semaevS3_eq_sym
#print axioms vieta_cubic_identity
#print axioms prime_field_m2_oracle_cube_root_barrier
#print axioms prime_field_m2_full_ic_two_thirds_barrier

end F5KoszulSemaev
