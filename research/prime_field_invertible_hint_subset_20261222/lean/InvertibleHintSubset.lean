/-
  InvertibleHintSubset.lean
  Zero-dependency core Lean 4 formalization for:
    INVERTIBLE-HINT-MAX-AGREEMENT-20261222 (closing LEAD-EXO-invertible-hint-subset)

  Proves three theorem families with 0 sorry and standard axioms only:
    (i)   Random self-reduction hit cost n / |D| < sqrt(n) <-> |D| > sqrt(n),
          exponent duality 1 - alpha < 1/2 <-> alpha > 1/2, and the
          Bernstein-Lange P * T >= n preprocessing floor (T < sqrt(n) -> P > sqrt(n)).
    (ii)  Polynomial Remainder Theorem over an arbitrary abstract field F,
          two distinct degree-d polynomials over F agree on at most d distinct
          abscissas, Welch-Berlekamp unique decoding (2*B > m + d), and the
          exact Cassels-Johnson list-decoding bound L * B^2 + m * d <= L * d * m + m * B
          (bounding list size whenever B^2 > d * m).
    (iii) Elliptic 2-to-1 x-fiber disagreement obstruction (no univariate f(x) of
          any degree interpolates a disagreeing fiber; <= 1/2 agreement cap across
          disagreeing fibers) and exact Lange-Winterhof-style subset interpolation
          degree lower bounds (deg >= |D| - 1 under one-point disagreement, shift
          invariance breakdown, or Weierstrass bivariate 2-to-1 fiber disagreement).
-/

namespace InvertibleHintSubset

/-! ## Section 1: Random Self-Reduction Hit Cost & Preprocessing Accounting -/

/-- Exact rational cross-multiplied equivalence of `(n / |D|)^2 < n <-> |D|^2 > n`
    (i.e. `n / |D| < sqrt(n) <-> |D| > sqrt(n)` without integer-division rounding). -/
theorem self_reduction_sub_sqrt_iff (n d : Nat) (hn : 0 < n) :
    n * n < n * (d * d) ↔ n < d * d :=
  Nat.mul_lt_mul_left hn

/-- Exact integer square-root version: when `n = r * r` (`r = sqrt(n) > 0`) and `d | n`,
    expected random self-reduction steps `n / d` beat `sqrt(n) = r` iff `d > sqrt(n) = r`. -/
theorem self_reduction_exact_sqrt_div_iff (r d : Nat) (hr : 0 < r) (hd : 0 < d)
    (hdiv : (r * r) % d = 0) :
    (r * r) / d < r ↔ r < d := by
  have hmul : ((r * r) / d) * d = r * r := by
    have h := Nat.div_add_mod (r * r) d
    rw [hdiv, Nat.add_zero, Nat.mul_comm] at h
    exact h
  constructor
  · intro hlt
    have h1 : ((r * r) / d) * d < r * d := Nat.mul_lt_mul_of_pos_right hlt hd
    rw [hmul] at h1
    exact (Nat.mul_lt_mul_left hr).mp h1
  · intro hgt
    have h1 : r * r < r * d := (Nat.mul_lt_mul_left hr).mpr hgt
    rw [← hmul] at h1
    exact (Nat.mul_lt_mul_right hd).mp h1

/-- Direct product threshold: `n < sqrt(n) * |D| <-> sqrt(n) < |D|` for `n = r * r, r > 0`. -/
theorem self_reduction_product_iff (r d : Nat) (hr : 0 < r) :
    r * r < r * d ↔ r < d :=
  Nat.mul_lt_mul_left hr

/-- Exponent-level duality (`N = log n`, `A = alpha * log n`, hit cost `N - A` vs `N / 2`):
    `1 - alpha < 1/2 <-> alpha > 1/2`. -/
theorem alpha_exponent_sub_half_iff (N A : Nat) (_hle : A ≤ N) :
    2 * (N - A) < N ↔ N < 2 * A := by
  omega

/-- At `alpha = 2/3` (`3 * A = 2 * N`), random self-reduction achieves `n^{1/3}` steps (`3 * (N - A) = N`). -/
theorem alpha_two_thirds_cube_root (N A : Nat) (h : 3 * A = 2 * N) :
    3 * (N - A) = N := by
  omega

/-- Bernstein-Lange `P * T >= n` preprocessing wall (`RQ-ECDLP-bc7a54`):
    any filter-built advice satisfying `P * T >= n` with online cost `T^2 < n`
    necessarily requires offline precomputation `P^2 > n` (`P > sqrt(n)`). -/
theorem bernstein_lange_pt_floor (n P T : Nat) (hn : 0 < n)
    (hpt : n ≤ P * T) (ht : T * T < n) :
    n < P * P := by
  have hn2 : n * n ≤ (P * T) * (P * T) := Nat.mul_le_mul hpt hpt
  have hswap : (P * T) * (P * T) = (P * P) * (T * T) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm T P T, ← Nat.mul_assoc]
  rw [hswap] at hn2
  exact Classical.byContradiction fun hnot => by
    have hple : P * P ≤ n := Nat.le_of_not_lt hnot
    have hstrict : (P * P) * (T * T) ≤ n * (T * T) := Nat.mul_le_mul_right (T * T) hple
    have hlt : n * (T * T) < n * n := (Nat.mul_lt_mul_left hn).mpr ht
    omega

/-! ## Section 2: Abstract Field Polynomials, Pairwise Overlap <= d & Johnson Bound -/

/-- Minimal zero-dependency specification of a commutative field `F`. -/
structure FieldSpec (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  neg : F → F
  inv : F → F
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one
  one_ne_zero : one ≠ zero

namespace FieldSpec

def sub {F : Type} (K : FieldSpec F) (a b : F) : F := K.add a (K.neg b)

theorem add_zero {F : Type} (K : FieldSpec F) (a : F) : K.add a K.zero = a := by
  rw [K.add_comm, K.zero_add]

theorem add_right_neg {F : Type} (K : FieldSpec F) (a : F) : K.add a (K.neg a) = K.zero := by
  rw [K.add_comm, K.add_left_neg]

theorem add_left_cancel {F : Type} (K : FieldSpec F) {a b c : F}
    (h : K.add a b = K.add a c) : b = c := by
  have h1 : K.add (K.neg a) (K.add a b) = K.add (K.neg a) (K.add a c) := by rw [h]
  rw [← K.add_assoc, ← K.add_assoc, K.add_left_neg, K.zero_add, K.zero_add] at h1
  exact h1

theorem mul_zero {F : Type} (K : FieldSpec F) (a : F) : K.mul a K.zero = K.zero := by
  have h : K.add (K.mul a K.zero) (K.mul a K.zero) = K.add (K.mul a K.zero) K.zero := by
    rw [← K.left_distrib, K.zero_add, add_zero K]
  exact add_left_cancel K h

theorem zero_mul {F : Type} (K : FieldSpec F) (a : F) : K.mul K.zero a = K.zero := by
  rw [K.mul_comm, mul_zero K]

theorem right_distrib {F : Type} (K : FieldSpec F) (a b c : F) :
    K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem sub_self {F : Type} (K : FieldSpec F) (a : F) : sub K a a = K.zero :=
  add_right_neg K a

theorem sub_eq_zero_iff {F : Type} (K : FieldSpec F) (a b : F) :
    sub K a b = K.zero ↔ a = b := by
  constructor
  · intro h
    have h1 : K.add (sub K a b) b = K.add K.zero b := by rw [h]
    unfold sub at h1
    rw [K.add_assoc, K.add_left_neg, add_zero K, K.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact sub_self K b

theorem add_sub_cancel {F : Type} (K : FieldSpec F) (a b : F) :
    K.add (sub K a b) b = a := by
  unfold sub
  rw [K.add_assoc, K.add_left_neg, add_zero K]

theorem mul_eq_zero {F : Type} (K : FieldSpec F) {a b : F}
    (h : K.mul a b = K.zero) : a = K.zero ∨ b = K.zero := by
  by_cases ha : a = K.zero
  · exact Or.inl ha
  · apply Or.inr
    have hinv : K.mul (K.inv a) (K.mul a b) = K.mul (K.inv a) K.zero := by rw [h]
    rw [← K.mul_assoc, K.mul_comm (K.inv a) a, K.mul_inv_cancel a ha, K.one_mul, mul_zero K] at hinv
    exact hinv

theorem neg_mul {F : Type} (K : FieldSpec F) (a b : F) :
    K.mul a (K.neg b) = K.neg (K.mul a b) := by
  have h : K.add (K.mul a b) (K.mul a (K.neg b)) = K.add (K.mul a b) (K.neg (K.mul a b)) := by
    rw [← K.left_distrib, add_right_neg K, mul_zero K, add_right_neg K]
  exact add_left_cancel K h

theorem neg_add {F : Type} (K : FieldSpec F) (a b : F) :
    K.neg (K.add a b) = K.add (K.neg a) (K.neg b) := by
  have h : K.add (K.add a b) (K.neg (K.add a b)) =
      K.add (K.add a b) (K.add (K.neg a) (K.neg b)) := by
    rw [add_right_neg K]
    have h2 : K.add (K.add a b) (K.add (K.neg a) (K.neg b)) =
        K.add (K.add a (K.neg a)) (K.add b (K.neg b)) := by
      rw [K.add_assoc, ← K.add_assoc b (K.neg a) (K.neg b), K.add_comm b (K.neg a),
          K.add_assoc (K.neg a) b (K.neg b), ← K.add_assoc]
    rw [h2, add_right_neg K, add_right_neg K, K.zero_add]
  exact add_left_cancel K h

/-- Non-vacuity witness: `F_2` (`Bool`) satisfies `FieldSpec`. -/
def boolField : FieldSpec Bool where
  zero := false
  one := true
  add := xor
  mul := and
  neg := id
  inv := id
  add_assoc := by decide
  add_comm := by decide
  zero_add := by decide
  add_left_neg := by decide
  mul_assoc := by decide
  mul_comm := by decide
  one_mul := by decide
  left_distrib := by decide
  mul_inv_cancel := by decide
  one_ne_zero := by decide

/-- Polynomials over `F` in little-endian coefficient list representation `[c_0, c_1, ...]`. -/
abbrev Poly (F : Type) := List F

/-- Horner evaluation `p(x)` over `K`. -/
def eval {F : Type} (K : FieldSpec F) : Poly F → F → F
  | [], _ => K.zero
  | c :: cs, x => K.add c (K.mul x (eval K cs x))

/-- Pointwise polynomial subtraction `(f - g)(x) = f(x) - g(x)`. -/
def polySub {F : Type} (K : FieldSpec F) : Poly F → Poly F → Poly F
  | [], [] => []
  | c :: cs, [] => c :: cs
  | [], d :: ds => K.neg d :: polySub K [] ds
  | c :: cs, d :: ds => sub K c d :: polySub K cs ds

theorem eval_polySub {F : Type} (K : FieldSpec F) : ∀ (f g : Poly F) (x : F),
    eval K (polySub K f g) x = sub K (eval K f x) (eval K g x)
  | [], [], x => by
    simp [polySub, eval, sub]
    rw [add_right_neg K K.zero]
  | c :: cs, [], x => by
    simp [polySub, eval]
    unfold sub
    have hz : K.neg K.zero = K.zero := by
      have h := K.add_left_neg K.zero
      rw [add_zero K] at h
      exact h
    rw [hz, add_zero K]
  | [], d :: ds, x => by
    simp only [polySub, eval]
    rw [eval_polySub K [] ds x]
    simp only [eval]
    unfold sub
    rw [K.zero_add, K.zero_add, neg_mul K, neg_add K]
  | c :: cs, d :: ds, x => by
    simp only [polySub, eval]
    rw [eval_polySub K cs ds x]
    unfold sub
    rw [K.left_distrib, neg_mul K]
    rw [K.add_assoc c (K.neg d) (K.add (K.mul x (eval K cs x)) (K.neg (K.mul x (eval K ds x))))]
    rw [← K.add_assoc (K.neg d) (K.mul x (eval K cs x)) (K.neg (K.mul x (eval K ds x)))]
    rw [K.add_comm (K.neg d) (K.mul x (eval K cs x))]
    rw [K.add_assoc (K.mul x (eval K cs x)) (K.neg d) (K.neg (K.mul x (eval K ds x)))]
    rw [← neg_add K d (K.mul x (eval K ds x))]
    rw [← K.add_assoc]

theorem length_polySub {F : Type} (K : FieldSpec F) : ∀ (f g : Poly F),
    (polySub K f g).length ≤ max f.length g.length
  | [], [] => by simp [polySub]
  | c :: cs, [] => by simp [polySub]
  | [], d :: ds => by
    simp only [polySub, List.length_cons, List.length_nil]
    have ih := length_polySub K [] ds
    simp only [List.length_nil] at ih
    omega
  | c :: cs, d :: ds => by
    simp only [polySub, List.length_cons]
    have ih := length_polySub K cs ds
    omega

/-- Synthetic division by `(X - r)`: returns `(quotient, remainder)` with
    `p(x) = (x - r) * q(x) + rem` and `rem = p(r)`. -/
def divModLinear {F : Type} (K : FieldSpec F) : Poly F → F → Poly F × F
  | [], _ => ([], K.zero)
  | [c], _ => ([], c)
  | c :: d :: cs, r =>
    let qr := divModLinear K (d :: cs) r
    (qr.2 :: qr.1, K.add c (K.mul r qr.2))

theorem divModLinear_rem {F : Type} (K : FieldSpec F) : ∀ (p : Poly F) (r : F),
    (divModLinear K p r).2 = eval K p r
  | [], _ => rfl
  | [c], r => by
    simp only [divModLinear, eval]
    rw [mul_zero K, add_zero K]
  | c :: d :: cs, r => by
    have ih := divModLinear_rem K (d :: cs) r
    change K.add c (K.mul r (divModLinear K (d :: cs) r).2) = K.add c (K.mul r (eval K (d :: cs) r))
    rw [ih]

theorem divModLinear_length {F : Type} (K : FieldSpec F) : ∀ (p : Poly F) (r : F),
    (divModLinear K p r).1.length = p.length - 1
  | [], _ => rfl
  | [_], _ => rfl
  | c :: d :: cs, r => by
    have ih := divModLinear_length K (d :: cs) r
    simp only [divModLinear, List.length_cons] at ih ⊢
    omega

/-- Bézout's Polynomial Remainder Theorem over any field `K`:
    `p(x) = (x - r) * q(x) + p(r)`. -/
theorem eval_divModLinear {F : Type} (K : FieldSpec F) : ∀ (p : Poly F) (r x : F),
    eval K p x = K.add (K.mul (sub K x r) (eval K (divModLinear K p r).1 x)) (eval K p r)
  | [], r, x => by
    simp only [divModLinear, eval]
    rw [mul_zero K, add_zero K]
  | [c], r, x => by
    simp only [divModLinear, eval]
    rw [mul_zero K, mul_zero K, mul_zero K, K.zero_add, add_zero K]
  | c :: d :: cs, r, x => by
    rw [← divModLinear_rem K (c :: d :: cs) r]
    have hrem := divModLinear_rem K (d :: cs) r
    have ih := eval_divModLinear K (d :: cs) r x
    change K.add c (K.mul x (eval K (d :: cs) x)) =
      K.add (K.mul (sub K x r) (K.add (divModLinear K (d :: cs) r).2
        (K.mul x (eval K (divModLinear K (d :: cs) r).1 x))))
        (K.add c (K.mul r (divModLinear K (d :: cs) r).2))
    rw [hrem, ih]
    let qx := eval K (divModLinear K (d :: cs) r).1 x
    let csr := eval K (d :: cs) r
    change K.add c (K.mul x (K.add (K.mul (sub K x r) qx) csr)) =
      K.add (K.mul (sub K x r) (K.add csr (K.mul x qx))) (K.add c (K.mul r csr))
    rw [K.left_distrib x (K.mul (sub K x r) qx) csr]
    rw [K.left_distrib (sub K x r) csr (K.mul x qx)]
    have hmul_swap : K.mul x (K.mul (sub K x r) qx) = K.mul (sub K x r) (K.mul x qx) := by
      rw [← K.mul_assoc, K.mul_comm x (sub K x r), K.mul_assoc]
    rw [hmul_swap]
    have hsub_add : K.add (K.mul (sub K x r) csr) (K.mul r csr) = K.mul x csr := by
      rw [← right_distrib K, add_sub_cancel K]
    rw [K.add_comm (K.mul (sub K x r) csr) (K.mul (sub K x r) (K.mul x qx))]
    rw [K.add_assoc (K.mul (sub K x r) (K.mul x qx)) (K.mul (sub K x r) csr) (K.add c (K.mul r csr))]
    rw [← K.add_assoc (K.mul (sub K x r) csr) c (K.mul r csr)]
    rw [K.add_comm (K.mul (sub K x r) csr) c]
    rw [K.add_assoc c (K.mul (sub K x r) csr) (K.mul r csr)]
    rw [hsub_add]
    rw [← K.add_assoc c (K.mul (sub K x r) (K.mul x qx)) (K.mul x csr)]
    rw [K.add_comm c (K.mul (sub K x r) (K.mul x qx)), K.add_assoc]

/-- Root bound over any field `K`: a non-identically-zero polynomial `p` with
    `p.length <= d + 1` (degree `<= d`) has at most `d` pairwise-distinct roots. -/
theorem poly_roots_le_deg {F : Type} (K : FieldSpec F) :
    ∀ (d : Nat) (p : Poly F) (xs : List F),
    p.length ≤ d + 1 →
    xs.Pairwise (· ≠ ·) →
    (∀ x ∈ xs, eval K p x = K.zero) →
    (∃ w : F, eval K p w ≠ K.zero) →
    xs.length ≤ d
  | 0, [], _, _, _, _, ⟨w, hw⟩ => by
    simp [eval] at hw
  | 0, [c], xs, _, _, hroots, ⟨w, hw⟩ => by
    cases xs with
    | nil => simp
    | cons r rs =>
      have hr : eval K [c] r = K.zero := hroots r List.mem_cons_self
      simp only [eval] at hr hw
      rw [mul_zero K, add_zero K] at hr hw
      exact False.elim (hw hr)
  | 0, _ :: _ :: _, _, hlen, _, _, _ => by
    simp at hlen
  | d + 1, p, [], _, _, _, _ => by
    simp
  | d + 1, p, r :: rs, hlen, hpw, hroots, ⟨w, hw⟩ => by
    have hr : eval K p r = K.zero := hroots r List.mem_cons_self
    have hq_len : (divModLinear K p r).1.length ≤ d + 1 := by
      rw [divModLinear_length K p r]
      omega
    have hpw_cons := List.pairwise_cons.mp hpw
    have hr_not_in : ∀ x ∈ rs, r ≠ x := hpw_cons.1
    have hrs_pw : rs.Pairwise (· ≠ ·) := hpw_cons.2
    have hq_roots : ∀ x ∈ rs, eval K (divModLinear K p r).1 x = K.zero := by
      intro x hx
      have hpx : eval K p x = K.zero := hroots x (List.mem_cons_of_mem r hx)
      have hbez := eval_divModLinear K p r x
      rw [hpx, hr, add_zero K] at hbez
      cases mul_eq_zero K hbez.symm with
      | inl hsub =>
        have heq : x = r := (sub_eq_zero_iff K x r).mp hsub
        exact False.elim (hr_not_in x hx heq.symm)
      | inr hqx => exact hqx
    have hq_nz : ∃ w' : F, eval K (divModLinear K p r).1 w' ≠ K.zero := by
      refine ⟨w, ?_⟩
      intro hqw
      have hbez := eval_divModLinear K p r w
      rw [hqw, hr, mul_zero K, add_zero K] at hbez
      exact hw hbez
    have ih := poly_roots_le_deg K d (divModLinear K p r).1 rs hq_len hrs_pw hq_roots hq_nz
    simp only [List.length_cons]
    omega

/-- Theorem (ii-a): Two distinct degree-`<= d` polynomials `f, g` over any field `K`
    agree on at most `d` pairwise-distinct abscissas. -/
theorem distinct_deg_d_agree_at_most_d {F : Type} (K : FieldSpec F)
    (d : Nat) (f g : Poly F) (xs : List F)
    (hf : f.length ≤ d + 1) (hg : g.length ≤ d + 1)
    (hpw : xs.Pairwise (· ≠ ·))
    (hagree : ∀ x ∈ xs, eval K f x = eval K g x)
    (hdist : ∃ w : F, eval K f w ≠ eval K g w) :
    xs.length ≤ d := by
  have hmax : max f.length g.length ≤ d + 1 := Nat.max_le.mpr ⟨hf, hg⟩
  have hlen : (polySub K f g).length ≤ d + 1 :=
    Nat.le_trans (length_polySub K f g) hmax
  have hroots : ∀ x ∈ xs, eval K (polySub K f g) x = K.zero := by
    intro x hx
    rw [eval_polySub K, (sub_eq_zero_iff K _ _).mpr (hagree x hx)]
  rcases hdist with ⟨w, hw⟩
  have hnz : ∃ w' : F, eval K (polySub K f g) w' ≠ K.zero := by
    refine ⟨w, ?_⟩
    rw [eval_polySub K]
    intro hz
    exact hw ((sub_eq_zero_iff K _ _).mp hz)
  exact poly_roots_le_deg K d (polySub K f g) xs hlen hpw hroots hnz

end FieldSpec

/-- Welch-Berlekamp unique-decoding overlap bound: if two degree-`<= d` polynomials
    each agree with `>= B` points out of `m` distinct abscissas (`a1 + a2 <= m + overlap`)
    and `2 * B > m + d`, their overlap exceeds `d`, forcing equality (`L <= 1`). -/
theorem welch_berlekamp_unique_radius (m d B a1 a2 ov : Nat)
    (ha1 : B ≤ a1) (ha2 : B ≤ a2) (hinc : a1 + a2 ≤ m + ov)
    (hwb : m + d < 2 * B) :
    d < ov := by
  omega

/-- Auxiliary sum helpers for the exact Cassels-Johnson second-moment bound. -/
def sumNat : List Nat → Nat
  | [] => 0
  | x :: xs => x + sumNat xs

def sumSqNat : List Nat → Nat
  | [] => 0
  | x :: xs => x * x + sumSqNat xs

def sumPairsNat : List Nat → Nat
  | [] => 0
  | x :: xs => x * (x - 1) + sumPairsNat xs

theorem two_mul_am_gm (x y : Nat) : 2 * (x * y) ≤ x * x + y * y := by
  by_cases hle : x ≤ y
  · let k := y - x
    have hy : y = x + k := by omega
    rw [hy]
    simp only [Nat.mul_add, Nat.add_mul, Nat.two_mul]
    have hxk : x * k = k * x := Nat.mul_comm x k
    omega
  · let k := x - y
    have hx : x = y + k := by omega
    rw [hx]
    simp only [Nat.mul_add, Nat.add_mul, Nat.two_mul]
    have hyk : y * k = k * y := Nat.mul_comm y k
    omega

/-- Exact Cauchy-Schwarz inequality over `Nat`: `(sum cs)^2 <= cs.length * sum (c^2)`. -/
theorem cauchy_schwarz_nat : ∀ (cs : List Nat),
    (sumNat cs) * (sumNat cs) ≤ cs.length * sumSqNat cs
  | [] => by simp [sumNat, sumSqNat]
  | x :: xs => by
    simp only [sumNat, sumSqNat, List.length_cons]
    have ih := cauchy_schwarz_nat xs
    have hcross : ∀ (ys : List Nat),
        2 * (x * sumNat ys) ≤ ys.length * (x * x) + sumSqNat ys := by
      intro ys
      induction ys with
      | nil => simp [sumNat, sumSqNat]
      | cons y yt ihy =>
        simp only [sumNat, sumSqNat, List.length_cons]
        have h2xy := two_mul_am_gm x y
        have hadd : (yt.length + 1) * (x * x) = yt.length * (x * x) + x * x := by
          rw [Nat.add_mul, Nat.one_mul]
        rw [Nat.mul_add x y (sumNat yt), Nat.mul_add 2 (x * y) (x * sumNat yt), hadd]
        omega
    let S := sumNat xs
    let Q := sumSqNat xs
    let n := xs.length
    have hc : 2 * (x * S) ≤ n * (x * x) + Q := hcross xs
    have hcs_step : (x + S) * (x + S) = x * x + 2 * (x * S) + S * S := by
      simp only [Nat.mul_add, Nat.add_mul, Nat.two_mul]
      have hxs : S * x = x * S := Nat.mul_comm S x
      omega
    have hrhs_step : (n + 1) * (x * x + Q) = x * x + (n * (x * x) + Q) + n * Q := by
      simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    change (x + S) * (x + S) ≤ (n + 1) * (x * x + Q)
    rw [hcs_step, hrhs_step]
    change S * S ≤ n * Q at ih
    omega

/-- Second-moment decomposition: `sum (c^2) = sum (c * (c - 1)) + sum c`. -/
theorem sumSq_eq_sumPairs_add_sum : ∀ (cs : List Nat),
    sumSqNat cs = sumPairsNat cs + sumNat cs
  | [] => rfl
  | c :: cs => by
    simp only [sumSqNat, sumPairsNat, sumNat]
    have ih := sumSq_eq_sumPairs_add_sum cs
    have hc : c * c = c * (c - 1) + c := by
      cases c with
      | zero => simp
      | succ k =>
        simp only [Nat.add_sub_cancel, Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]
    omega

/-- Theorem (ii-b): Exact Cassels-Johnson List-Decoding Bound (`B^2 > d * m`).
    If `L > 0` distinct degree-`<= d` polynomials each agree on `>= B` of `m` abscissas
    (so `sum c_i = S >= L * B` and ordered pairwise overlaps satisfy
    `sum c_i(c_i - 1) <= L * (L - 1) * d`), then:
      `L * (B * B) + m * d <= L * (d * m) + m * B`. -/
theorem johnson_list_decoding_quadratic_bound (cs : List Nat) (m d L B : Nat)
    (hm : cs.length = m) (hL : 0 < L)
    (hfirst : L * B ≤ sumNat cs)
    (hpairs : sumPairsNat cs ≤ L * (L - 1) * d) :
    L * (B * B) + m * d ≤ L * (d * m) + m * B := by
  by_cases hcase : L * B ≤ m
  · have h1 : L * (B * B) ≤ m * B := by
      rw [← Nat.mul_assoc]
      exact Nat.mul_le_mul_right B hcase
    have h2 : m * d ≤ L * (d * m) := by
      have h2' : 1 * (d * m) ≤ L * (d * m) := Nat.mul_le_mul_right (d * m) hL
      rw [Nat.one_mul] at h2'
      rw [Nat.mul_comm m d]
      exact h2'
    omega
  · have hgt : m < L * B := Nat.lt_of_not_le hcase
    let S := sumNat cs
    have hcs := cauchy_schwarz_nat cs
    rw [hm, sumSq_eq_sumPairs_add_sum] at hcs
    have hbound : S * S ≤ m * (L * (L - 1) * d + S) := by
      have hle : sumPairsNat cs + S ≤ L * (L - 1) * d + S := Nat.add_le_add_right hpairs S
      exact Nat.le_trans hcs (Nat.mul_le_mul_left m hle)
    have hmono : (L * B) * (L * B) + m * S ≤ S * S + m * (L * B) := by
      let k := S - L * B
      have hS : S = L * B + k := by omega
      rw [hS]
      simp only [Nat.mul_add, Nat.add_mul]
      have hkm : m * k ≤ (L * B + L * B) * k :=
        Nat.mul_le_mul_right k (by omega : m ≤ L * B + L * B)
      rw [Nat.add_mul] at hkm
      have hcomm : k * (L * B) = (L * B) * k := Nat.mul_comm k (L * B)
      omega
    have hcomb : (L * B) * (L * B) ≤ m * (L * (L - 1) * d) + m * (L * B) := by
      rw [Nat.mul_add] at hbound
      omega
    have hL1 : (L - 1) + 1 = L := by omega
    have hfactor : L * (L * (B * B) + m * d) ≤ L * (L * (d * m) + m * B) := by
      have hlhs : L * (L * (B * B) + m * d) = (L * B) * (L * B) + L * (m * d) := by
        rw [Nat.mul_add]
        have hsq : L * (L * (B * B)) = (L * B) * (L * B) := by
          calc L * (L * (B * B))
            _ = L * ((L * B) * B) := by rw [Nat.mul_assoc L B B]
            _ = L * (B * (L * B)) := by rw [Nat.mul_comm (L * B) B]
            _ = (L * B) * (L * B) := by rw [← Nat.mul_assoc L B (L * B)]
        rw [hsq]
      have hrhs : L * (L * (d * m) + m * B) = m * (L * (L - 1) * d) + L * (m * d) + m * (L * B) := by
        rw [Nat.mul_add]
        have hterm1 : L * (L * (d * m)) = m * (L * (L - 1) * d) + L * (m * d) := by
          calc L * (L * (d * m))
            _ = L * (((L - 1) + 1) * (d * m)) := by conv => lhs; rhs; lhs; rw [← hL1]
            _ = L * ((L - 1) * (d * m) + 1 * (d * m)) := by rw [Nat.add_mul]
            _ = L * ((L - 1) * (d * m)) + L * (d * m) := by rw [Nat.one_mul, Nat.mul_add]
            _ = m * (L * (L - 1) * d) + L * (m * d) := by
              have ha : L * ((L - 1) * (d * m)) = m * (L * (L - 1) * d) := by
                calc L * ((L - 1) * (d * m))
                  _ = (L * (L - 1)) * (d * m) := by rw [← Nat.mul_assoc]
                  _ = (L * (L - 1) * d) * m := by rw [← Nat.mul_assoc (L * (L - 1)) d m]
                  _ = m * (L * (L - 1) * d) := by rw [Nat.mul_comm]
              have hb : L * (d * m) = L * (m * d) := by rw [Nat.mul_comm d m]
              rw [ha, hb]
        have hterm2 : L * (m * B) = m * (L * B) := by
          rw [← Nat.mul_assoc, Nat.mul_comm L m, Nat.mul_assoc]
        rw [hterm1, hterm2]
      rw [hlhs, hrhs]
      omega
    exact Nat.le_of_mul_le_mul_left hfactor hL

/-- Explicit Johnson list-size corollary whenever `B^2 > d * m` (`d * m < B * B`):
    `L <= (m * (B - d)) / (B * B - d * m)`. -/
theorem johnson_list_size_explicit (cs : List Nat) (m d L B : Nat)
    (hm : cs.length = m) (hL : 0 < L)
    (hfirst : L * B ≤ sumNat cs)
    (hpairs : sumPairsNat cs ≤ L * (L - 1) * d)
    (hrad : d * m < B * B) :
    L ≤ (m * (B - d)) / (B * B - d * m) := by
  have hquad := johnson_list_decoding_quadratic_bound cs m d L B hm hL hfirst hpairs
  have hd_le_B : d ≤ B := by
    exact Classical.byContradiction fun hgt => by
      have hpos : 1 ≤ L * (B * B - d * m) := by
        have h1 : 1 ≤ B * B - d * m := by omega
        exact Nat.mul_le_mul hL h1
      have hsub1 : L * (B * B - d * m) = L * (B * B) - L * (d * m) :=
        Nat.mul_sub_left_distrib L (B * B) (d * m)
      have hm_lt : m * d < m * B := by omega
      have hm_pos : 0 < m := by
        exact Classical.byContradiction fun hm0 => by
          have hm_eq : m = 0 := by omega
          subst hm_eq
          simp at hm_lt
      have hd_lt_B : d < B := (Nat.mul_lt_mul_left hm_pos).mp hm_lt
      omega
  have hsub : L * (B * B - d * m) ≤ m * (B - d) := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_sub_left_distrib]
    omega
  have hdenom : 0 < B * B - d * m := by omega
  exact (Nat.le_div_iff_mul_le hdenom).mpr hsub

/-! ## Section 3: Elliptic 2-to-1 x-Fiber Disagreement & Lange-Winterhof Subset Degree Lower Bounds -/

/-- Theorem (iii-a): On any elliptic 2-to-1 `x`-fiber `{P_plus, P_minus}` (`x(P_plus) = x(P_minus)`)
    whose discrete logs disagree (`k_plus != k_minus`), NO univariate function/polynomial `f(x)`
    of ANY degree can agree with both points simultaneously. -/
theorem two_to_one_x_fiber_disagreement {F : Type} (K : FieldSpec F)
    (f : FieldSpec.Poly F) (x_P k_plus k_minus : F) (hdis : k_plus ≠ k_minus) :
    ¬ (FieldSpec.eval K f x_P = k_plus ∧ FieldSpec.eval K f x_P = k_minus) := by
  intro ⟨h1, h2⟩
  apply hdis
  rw [← h1, ← h2]

/-- Count how many points out of a list of 2-to-1 `x`-fibers `(x_i, k_i_plus, k_i_minus)`
    agree with `f(x)`. -/
def fiberAgreeCount {F : Type} [DecidableEq F] (K : FieldSpec F)
    (f : FieldSpec.Poly F) : List (F × F × F) → Nat
  | [] => 0
  | (x, kp, km) :: rest =>
    (if FieldSpec.eval K f x = kp then 1 else 0) +
    (if FieldSpec.eval K f x = km then 1 else 0) +
    fiberAgreeCount K f rest

/-- Across `m` disagreeing 2-to-1 `x`-fibers (`2 * m` curve points total), ANY univariate
    `x`-polynomial `f(X)` of arbitrarily high degree agrees on at most `m` points (`<= 1/2`). -/
theorem disagreeing_x_fibers_half_cap {F : Type} [DecidableEq F] (K : FieldSpec F)
    (f : FieldSpec.Poly F) (fibers : List (F × F × F))
    (hdis : ∀ fib ∈ fibers, fib.2.1 ≠ fib.2.2) :
    fiberAgreeCount K f fibers ≤ fibers.length := by
  induction fibers with
  | nil => simp [fiberAgreeCount]
  | cons fib rest ih =>
    rcases fib with ⟨x, kp, km⟩
    have hneq : kp ≠ km := hdis (x, kp, km) List.mem_cons_self
    have ih' := ih (fun fb hfb => hdis fb (List.mem_cons_of_mem _ hfb))
    simp only [fiberAgreeCount, List.length_cons]
    by_cases h1 : FieldSpec.eval K f x = kp
    · have h2 : FieldSpec.eval K f x ≠ km := by
        intro h2eq
        exact hneq (h1.symm.trans h2eq)
      have t1 : (if FieldSpec.eval K f x = kp then 1 else 0) = 1 := by simp [h1]
      have t2 : (if FieldSpec.eval K f x = km then 1 else 0) = 0 := by simp [h2]
      rw [t1, t2]
      omega
    · by_cases h2 : FieldSpec.eval K f x = km
      · have t1 : (if FieldSpec.eval K f x = kp then 1 else 0) = 0 := by simp [h1]
        have t2 : (if FieldSpec.eval K f x = km then 1 else 0) = 1 := by simp [h2]
        rw [t1, t2]
        omega
      · have t1 : (if FieldSpec.eval K f x = kp then 1 else 0) = 0 := by simp [h1]
        have t2 : (if FieldSpec.eval K f x = km then 1 else 0) = 0 := by simp [h2]
        rw [t1, t2]
        omega

/-- Theorem (iii-b): Subset Interpolation Degree Lower Bound (`deg(f) >= |D| - 1`).
    For ANY subset `D = x_star :: xs_rest` of `|D|` distinct abscissas and any baseline polynomial `h`
    of degree `< |D| - 1` (`h.length <= |D| - 1 = xs_rest.length`, e.g. constant `h` whenever `|D| >= 2`),
    if `f` agrees with `h` on `xs_rest` (`|D| - 1` points) and disagrees at `x_star`, then
    `f.length >= |D|` (so `deg(f) >= |D| - 1`). -/
theorem sharp_subset_deg_ge_card_sub_one {F : Type} (K : FieldSpec F)
    (f h : FieldSpec.Poly F) (x_star : F) (xs_rest : List F)
    (hpw_rest : xs_rest.Pairwise (· ≠ ·))
    (hh_deg : h.length ≤ xs_rest.length)
    (hagree : ∀ x ∈ xs_rest, FieldSpec.eval K f x = FieldSpec.eval K h x)
    (hdis : FieldSpec.eval K f x_star ≠ FieldSpec.eval K h x_star) :
    (x_star :: xs_rest).length ≤ f.length := by
  cases xs_rest with
  | nil =>
    have hhnil : h = [] := List.eq_nil_of_length_eq_zero (by simpa using hh_deg)
    subst hhnil
    cases f with
    | nil => exact False.elim (hdis rfl)
    | cons _ _ => simp
  | cons y ys =>
    exact Classical.byContradiction fun hlt => by
      have hf_len : f.length ≤ ys.length + 1 := by
        simp only [List.length_cons] at hlt
        omega
      have hh_len : h.length ≤ ys.length + 1 := by
        simp only [List.length_cons] at hh_deg
        exact hh_deg
      have habs := FieldSpec.distinct_deg_d_agree_at_most_d K ys.length f h (y :: ys)
        hf_len hh_len hpw_rest hagree ⟨x_star, hdis⟩
      simp only [List.length_cons] at habs
      omega

/-- Theorem (iii-c): Lange-Winterhof Shift / Step-Relation Subset Degree Lower Bound (`deg(f) >= |D| - 1`).
    If a degree-preserving step/difference polynomial `delta_f` associated to `f`
    (`delta_f.length <= f.length`, e.g. `f(sigma(X)) - f(X) - 1` for an affine shift `sigma`,
    whose failure at a wraparound or boundary witness `x_star` ensures `delta_f(x_star) != 0`)
    vanishes on `|D| - 1` pairwise-distinct points `xs_rest` of `D = x_star :: xs_rest`,
    then `f.length >= |D|` (i.e. `deg(f) >= |D| - 1`). -/
theorem lange_winterhof_shift_deg_lower_bound {F : Type} (K : FieldSpec F)
    (f delta_f : FieldSpec.Poly F) (x_star : F) (xs_rest : List F)
    (hpw_rest : xs_rest.Pairwise (· ≠ ·))
    (hdeg_pres : delta_f.length ≤ f.length)
    (hstep_zero : ∀ x ∈ xs_rest, FieldSpec.eval K delta_f x = K.zero)
    (hwrap_nz : FieldSpec.eval K delta_f x_star ≠ K.zero) :
    (x_star :: xs_rest).length ≤ f.length := by
  have hdelta : (x_star :: xs_rest).length ≤ delta_f.length :=
    sharp_subset_deg_ge_card_sub_one K delta_f [] x_star xs_rest
      hpw_rest (by simp) (by intro x hx; simpa [FieldSpec.eval] using hstep_zero x hx)
      (by simpa [FieldSpec.eval] using hwrap_nz)
  exact Nat.le_trans hdelta hdeg_pres

/-- Theorem (iii-d): Weierstrass Bivariate `H(x, y) = A(x) + y * B(x)` 2-to-1 Fiber Disagreement
    Degree Lower Bound (`deg(B) >= |D_x| - 1`).
    On `|D_x|` distinct elliptic 2-to-1 `x`-fibers `D_x = x_star :: xs_sym` (each with `y != 0`),
    if `H(x, y) = H(x, -y)` on `xs_sym` (`|D_x| - 1` fibers where `B(x_i) = 0`)
    while the `x_star` 2-to-1 fiber disagrees (`H(x_star, y_star) != H(x_star, -y_star)`,
    forcing `B(x_star) != 0`), then `B.length >= |D_x|` (`deg(B) >= |D_x| - 1`). -/
def evalWeierstrass {F : Type} (K : FieldSpec F) (A B : FieldSpec.Poly F) (x y : F) : F :=
  K.add (FieldSpec.eval K A x) (K.mul y (FieldSpec.eval K B x))

theorem weierstrass_bivariate_fiber_deg_lower_bound {F : Type} (K : FieldSpec F)
    (A B : FieldSpec.Poly F) (x_star y_star : F) (xs_sym : List F)
    (hpw_sym : xs_sym.Pairwise (· ≠ ·))
    (hsym_zero : ∀ x ∈ xs_sym, FieldSpec.eval K B x = K.zero)
    (hfiber_disagree : evalWeierstrass K A B x_star y_star ≠
                       evalWeierstrass K A B x_star (K.neg y_star)) :
    (x_star :: xs_sym).length ≤ B.length := by
  have hB_nz : FieldSpec.eval K B x_star ≠ K.zero := by
    intro hBz
    apply hfiber_disagree
    unfold evalWeierstrass
    rw [hBz, FieldSpec.mul_zero K, FieldSpec.mul_zero K]
  exact lange_winterhof_shift_deg_lower_bound K B B x_star xs_sym hpw_sym
    (Nat.le_refl _) hsym_zero hB_nz

/-! ## Axiom Hygiene Verification -/
#print axioms self_reduction_sub_sqrt_iff
#print axioms self_reduction_exact_sqrt_div_iff
#print axioms bernstein_lange_pt_floor
#print axioms FieldSpec.eval_divModLinear
#print axioms FieldSpec.distinct_deg_d_agree_at_most_d
#print axioms welch_berlekamp_unique_radius
#print axioms johnson_list_decoding_quadratic_bound
#print axioms johnson_list_size_explicit
#print axioms two_to_one_x_fiber_disagreement
#print axioms disagreeing_x_fibers_half_cap
#print axioms sharp_subset_deg_ge_card_sub_one
#print axioms lange_winterhof_shift_deg_lower_bound
#print axioms weierstrass_bivariate_fiber_deg_lower_bound

end InvertibleHintSubset
