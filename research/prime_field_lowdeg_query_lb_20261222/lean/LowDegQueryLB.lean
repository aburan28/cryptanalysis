/-
  LowDegQueryLB.lean
  Zero-dependency core Lean 4 formalization (leanprover/lean4:v4.34.1).

  Proves:
    1. `poly_zero_of_many_roots`: over any field, a univariate polynomial of
       length ≤ n (degree < n) vanishing at n distinct points vanishes everywhere.
    2. `poly_eq_const_of_many_eq`: over any field, a univariate polynomial of
       degree < n matching a constant c at n distinct points equals c everywhere.
    3. `lagrange_uniqueness`: over any field, two univariate polynomials of
       degree < n agreeing at n distinct points agree everywhere.
-/

namespace LowDegQueryLB

/-- Minimal self-contained field interface (zero Mathlib dependency). -/
class SimpleField (K : Type u) extends Add K, Sub K, Mul K, Neg K, Zero K, One K, Inv K where
  add_assoc : ∀ a b c : K, (a + b) + c = a + (b + c)
  add_comm : ∀ a b : K, a + b = b + a
  zero_add : ∀ a : K, 0 + a = a
  add_neg : ∀ a : K, a + (-a) = 0
  mul_assoc : ∀ a b c : K, (a * b) * c = a * (b * c)
  mul_comm : ∀ a b : K, a * b = b * a
  one_mul : ∀ a : K, 1 * a = a
  zero_mul : ∀ a : K, 0 * a = 0
  left_distrib : ∀ a b c : K, a * (b + c) = a * b + a * c
  sub_eq_add_neg : ∀ a b : K, a - b = a + (-b)
  mul_inv_cancel : ∀ a : K, a ≠ 0 → a * a⁻¹ = 1
  mul_eq_zero : ∀ a b : K, a * b = 0 → a = 0 ∨ b = 0

section FieldLemmas
variable {K : Type u} [SimpleField K]

theorem add_zero' (a : K) : a + 0 = a := by
  rw [SimpleField.add_comm, SimpleField.zero_add]

theorem mul_one' (a : K) : a * 1 = a := by
  rw [SimpleField.mul_comm, SimpleField.one_mul]

theorem mul_zero' (a : K) : a * 0 = 0 := by
  rw [SimpleField.mul_comm, SimpleField.zero_mul]

theorem add_left_comm' (a b c : K) : a + (b + c) = b + (a + c) := by
  rw [← SimpleField.add_assoc, SimpleField.add_comm a b, SimpleField.add_assoc]

theorem neg_add' (a : K) : (-a) + a = 0 := by
  rw [SimpleField.add_comm, SimpleField.add_neg]

theorem right_distrib' (a b c : K) : (a + b) * c = a * c + b * c := by
  rw [SimpleField.mul_comm, SimpleField.left_distrib, SimpleField.mul_comm c a, SimpleField.mul_comm c b]

theorem sub_self' (a : K) : a - a = 0 := by
  rw [SimpleField.sub_eq_add_neg, SimpleField.add_neg]

theorem eq_of_sub_eq_zero' {a b : K} (h : a - b = 0) : a = b := by
  have h1 : (a - b) + b = 0 + b := congrArg (· + b) h
  rw [SimpleField.zero_add, SimpleField.sub_eq_add_neg, SimpleField.add_assoc, neg_add', add_zero'] at h1
  exact h1

theorem sub_ne_zero_of_ne' {a b : K} (h : a ≠ b) : a - b ≠ 0 := by
  intro hz
  exact h (eq_of_sub_eq_zero' hz)

theorem neg_mul' (a b : K) : (-a) * b = -(a * b) := by
  have h : (-a) * b + a * b = 0 := by
    rw [← right_distrib', neg_add', SimpleField.zero_mul]
  have h2 : ((-a) * b + a * b) + (-(a * b)) = 0 + (-(a * b)) := congrArg (· + (-(a * b))) h
  rw [SimpleField.add_assoc, SimpleField.add_neg, add_zero', SimpleField.zero_add] at h2
  exact h2

theorem mul_sub' (a b c : K) : a * (b - c) = a * b - a * c := by
  rw [SimpleField.sub_eq_add_neg, SimpleField.sub_eq_add_neg, SimpleField.left_distrib,
      SimpleField.mul_comm a (-c), neg_mul', SimpleField.mul_comm c a]

theorem sub_mul' (a b c : K) : (a - b) * c = a * c - b * c := by
  rw [SimpleField.mul_comm, mul_sub', SimpleField.mul_comm c a, SimpleField.mul_comm c b]

end FieldLemmas

/-- Polynomial represented as a little-endian coefficient list `[c0, c1, ..., cd]`. -/
abbrev Poly (K : Type u) := List K

/-- Horner evaluation of a polynomial at `x`. -/
def eval {K : Type u} [SimpleField K] : Poly K → K → K
  | [], _ => 0
  | c :: cs, x => c + x * eval cs x

/-- Pointwise subtraction of two polynomials. -/
def psub {K : Type u} [SimpleField K] : Poly K → Poly K → Poly K
  | [], [] => []
  | a :: as, [] => a :: as
  | [], b :: bs => (-b) :: psub [] bs
  | a :: as, b :: bs => (a - b) :: psub as bs

/-- Constant polynomial `c`. -/
def pconst {K : Type u} [SimpleField K] (c : K) : Poly K := [c]

theorem psub_length_le {K : Type u} [SimpleField K] (p q : Poly K) :
    (psub p q).length ≤ max p.length q.length := by
  induction p generalizing q with
  | nil =>
    cases q with
    | nil => simp [psub]
    | cons b bs =>
      simp only [psub, List.length_cons, List.length_nil]
      have h := psub_length_le_nil bs
      omega
  | cons a as ih =>
    cases q with
    | nil => simp [psub]
    | cons b bs =>
      simp only [psub, List.length_cons]
      have := ih bs
      omega
where
  psub_length_le_nil {K : Type u} [SimpleField K] (bs : Poly K) : (psub [] bs).length ≤ bs.length := by
    induction bs with
    | nil => simp [psub]
    | cons b bs ih =>
      simp [psub]
      exact ih

theorem eval_psub_nil_left {K : Type u} [SimpleField K] (q : Poly K) (x : K) :
    eval (psub [] q) x = -(eval q x) := by
  induction q with
  | nil =>
    change (0 : K) = -(0 : K)
    have h := SimpleField.add_neg (0 : K)
    rw [SimpleField.zero_add] at h
    exact h.symm
  | cons b bs ih =>
    change (-b) + x * eval (psub [] bs) x = -(b + x * eval bs x)
    rw [ih, SimpleField.mul_comm x (-(eval bs x)), neg_mul', SimpleField.mul_comm (eval bs x) x]
    have h : ((-b) + (-(x * eval bs x))) + (b + x * eval bs x) = 0 := by
      rw [SimpleField.add_assoc, SimpleField.add_comm (-(x * eval bs x)) (b + x * eval bs x),
          SimpleField.add_assoc, SimpleField.add_neg, add_zero', neg_add']
    have h2 : (((-b) + (-(x * eval bs x))) + (b + x * eval bs x)) + (-(b + x * eval bs x))
            = 0 + (-(b + x * eval bs x)) := congrArg (· + (-(b + x * eval bs x))) h
    rw [SimpleField.add_assoc, SimpleField.add_neg, add_zero', SimpleField.zero_add] at h2
    exact h2

theorem eval_psub {K : Type u} [SimpleField K] (p q : Poly K) (x : K) :
    eval (psub p q) x = eval p x - eval q x := by
  induction p generalizing q with
  | nil =>
    simp [eval, SimpleField.sub_eq_add_neg, SimpleField.zero_add, eval_psub_nil_left]
  | cons a as ih =>
    cases q with
    | nil =>
      simp [psub, eval, SimpleField.sub_eq_add_neg]
      have hz : -(0 : K) = 0 := by
        have h := SimpleField.add_neg (0 : K)
        rw [SimpleField.zero_add] at h
        exact h
      rw [hz, add_zero']
    | cons b bs =>
      change (a - b) + x * eval (psub as bs) x = (a + x * eval as x) - (b + x * eval bs x)
      rw [ih bs, mul_sub', SimpleField.sub_eq_add_neg, SimpleField.sub_eq_add_neg, SimpleField.sub_eq_add_neg]
      -- Goal: (a + -b) + (x*ea + -(x*eb)) = (a + x*ea) + -(b + x*eb)
      have hneg : -(b + x * eval bs x) = (-b) + (-(x * eval bs x)) := by
        have h : ((-b) + (-(x * eval bs x))) + (b + x * eval bs x) = 0 := by
          rw [SimpleField.add_assoc, SimpleField.add_comm (-(x * eval bs x)) (b + x * eval bs x),
              SimpleField.add_assoc, SimpleField.add_neg, add_zero', neg_add']
        have h2 : (((-b) + (-(x * eval bs x))) + (b + x * eval bs x)) + (-(b + x * eval bs x))
                = 0 + (-(b + x * eval bs x)) := congrArg (· + (-(b + x * eval bs x))) h
        rw [SimpleField.add_assoc, SimpleField.add_neg, add_zero', SimpleField.zero_add] at h2
        exact h2.symm
      rw [hneg, SimpleField.add_assoc, SimpleField.add_assoc,
          ← SimpleField.add_assoc (-b) (x * eval as x) (-(x * eval bs x)),
          SimpleField.add_comm (-b) (x * eval as x),
          SimpleField.add_assoc (x * eval as x) (-b) (-(x * eval bs x))]

theorem eval_pconst {K : Type u} [SimpleField K] (c x : K) : eval (pconst c) x = c := by
  change c + x * 0 = c
  rw [mul_zero', add_zero']

/-- Synthetic division step: quotient of `p` by `(x - r)`. -/
def divLinear {K : Type u} [SimpleField K] (r : K) : Poly K → Poly K × K
  | [] => ([], 0)
  | [c] => ([], c)
  | c :: cs =>
    let (q, rem) := divLinear r cs
    (rem :: q, c + r * rem)

/-- Length of quotient from `divLinear` is at most `p.length - 1`. -/
theorem divLinear_length {K : Type u} [SimpleField K] (r : K) (p : Poly K) :
    (divLinear r p).1.length ≤ p.length - 1 := by
  induction p with
  | nil => simp [divLinear]
  | cons c cs ih =>
    cases cs with
    | nil => simp [divLinear]
    | cons d ds =>
      simp only [divLinear, List.length_cons] at ih ⊢
      omega

/-- Exact Factor/Remainder Theorem for synthetic division:
    `eval p x = (x - r) * eval q x + rem`. -/
theorem divLinear_spec {K : Type u} [SimpleField K] (r : K) (p : Poly K) (x : K) :
    eval p x = (x - r) * eval (divLinear r p).1 x + (divLinear r p).2 := by
  induction p with
  | nil =>
    simp [divLinear, eval, mul_zero', add_zero']
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp [divLinear, eval, mul_zero', add_zero', SimpleField.zero_add]
    | cons d ds =>
      simp only [divLinear]
      let qr := divLinear r (d :: ds)
      change c + x * eval (d :: ds) x = (x - r) * (qr.2 + x * eval qr.1 x) + (c + r * qr.2)
      have ih' : eval (d :: ds) x = (x - r) * eval qr.1 x + qr.2 := ih
      rw [ih']
      rw [SimpleField.left_distrib x ((x - r) * eval qr.1 x) qr.2]
      rw [SimpleField.left_distrib (x - r) qr.2 (x * eval qr.1 x)]
      have hsplit : (x - r) * qr.2 + r * qr.2 = x * qr.2 := by
        rw [← right_distrib', SimpleField.sub_eq_add_neg, SimpleField.add_assoc, neg_add', add_zero']
      have hcomm : x * ((x - r) * eval qr.1 x) = (x - r) * (x * eval qr.1 x) := by
        rw [← SimpleField.mul_assoc, ← SimpleField.mul_assoc, SimpleField.mul_comm x (x - r)]
      rw [hcomm]
      let A := (x - r) * (x * eval qr.1 x)
      let B := (x - r) * qr.2
      let C := r * qr.2
      calc
        c + (A + x * qr.2)
            = c + (A + (B + C)) := by rw [← hsplit]
        _ = c + (B + (A + C)) := by rw [add_left_comm' A B C]
        _ = B + (c + (A + C)) := by rw [add_left_comm' c B (A + C)]
        _ = B + (A + (c + C)) := by rw [add_left_comm' c A C]
        _ = (B + A) + (c + C) := by rw [← SimpleField.add_assoc]

theorem eval_eq_zero_of_divLinear_zero {K : Type u} [SimpleField K] (r : K) (p : Poly K)
    (hrem : (divLinear r p).2 = 0) (x : K) :
    eval p x = (x - r) * eval (divLinear r p).1 x := by
  have h := divLinear_spec r p x
  rw [hrem, add_zero'] at h
  exact h

/-- Remainder equals evaluation at `r`. -/
theorem divLinear_rem_eq_eval {K : Type u} [SimpleField K] (r : K) (p : Poly K) :
    (divLinear r p).2 = eval p r := by
  have h := divLinear_spec r p r
  rw [sub_self', SimpleField.zero_mul, SimpleField.zero_add] at h
  exact h.symm

/-- **Theorem 1 (Root-count bound over a field):**
    A polynomial of length `≤ n` (degree `< n`) that vanishes at `n` distinct points
    evaluates identically to `0` at every point in `K`. -/
theorem poly_zero_of_many_roots {K : Type u} [SimpleField K]
    (pts : List K) (hnd : pts.Nodup) (p : Poly K) (hlen : p.length ≤ pts.length)
    (hroots : ∀ r ∈ pts, eval p r = 0) :
    ∀ x : K, eval p x = 0 := by
  induction pts generalizing p with
  | nil =>
    cases p with
    | nil => intro x; rfl
    | cons _ _ => simp at hlen
  | cons r rs ih =>
    have ⟨hr_not_in, hrs_nd⟩ := List.nodup_cons.mp hnd
    have hrem : (divLinear r p).2 = 0 := by
      rw [divLinear_rem_eq_eval]
      exact hroots r (List.mem_cons_self ..)
    have hq_len : (divLinear r p).1.length ≤ rs.length := by
      have h1 := divLinear_length r p
      simp only [List.length_cons] at hlen
      omega
    have hq_roots : ∀ s ∈ rs, eval (divLinear r p).1 s = 0 := by
      intro s hs
      have hps : eval p s = 0 := hroots s (List.mem_cons_of_mem r hs)
      have hfac := eval_eq_zero_of_divLinear_zero r p hrem s
      rw [hps] at hfac
      have hne : s - r ≠ 0 := sub_ne_zero_of_ne' (fun heq => hr_not_in (heq ▸ hs))
      cases SimpleField.mul_eq_zero (s - r) (eval (divLinear r p).1 s) hfac.symm with
      | inl h => exact absurd h hne
      | inr h => exact h
    have hq_zero := ih hrs_nd (divLinear r p).1 hq_len hq_roots
    intro x
    rw [eval_eq_zero_of_divLinear_zero r p hrem x, hq_zero x, mul_zero']

/-- **Theorem 2 (Constant-value saturation):**
    A polynomial of length `≤ n` (degree `< n`) taking a constant value `c` at `n`
    distinct points equals `c` everywhere. -/
theorem poly_eq_const_of_many_eq {K : Type u} [SimpleField K]
    (pts : List K) (hnd : pts.Nodup) (p : Poly K) (c : K)
    (hpos : 0 < pts.length) (hlen : p.length ≤ pts.length)
    (heq : ∀ r ∈ pts, eval p r = c) :
    ∀ x : K, eval p x = c := by
  have hdiff_len : (psub p (pconst c)).length ≤ pts.length := by
    have h1 := psub_length_le p (pconst c)
    have h2 : (pconst c).length = 1 := rfl
    omega
  have hdiff_roots : ∀ r ∈ pts, eval (psub p (pconst c)) r = 0 := by
    intro r hr
    rw [eval_psub, eval_pconst, heq r hr, sub_self']
  have hdiff_zero := poly_zero_of_many_roots pts hnd (psub p (pconst c)) hdiff_len hdiff_roots
  intro x
  have h := hdiff_zero x
  rw [eval_psub, eval_pconst] at h
  exact eq_of_sub_eq_zero' h

/-- **Theorem 3 (Lagrange uniqueness):**
    Two polynomials `p` and `q` of length `≤ n` (degree `< n`) that agree on `n`
    distinct points agree identically everywhere in `K`. -/
theorem lagrange_uniqueness {K : Type u} [SimpleField K]
    (pts : List K) (hnd : pts.Nodup) (p q : Poly K)
    (hp : p.length ≤ pts.length) (hq : q.length ≤ pts.length)
    (hagree : ∀ r ∈ pts, eval p r = eval q r) :
    ∀ x : K, eval p x = eval q x := by
  have hdiff_len : (psub p q).length ≤ pts.length := by
    have h1 := psub_length_le p q
    omega
  have hdiff_roots : ∀ r ∈ pts, eval (psub p q) r = 0 := by
    intro r hr
    rw [eval_psub, hagree r hr, sub_self']
  have hdiff_zero := poly_zero_of_many_roots pts hnd (psub p q) hdiff_len hdiff_roots
  intro x
  have h := hdiff_zero x
  rw [eval_psub] at h
  exact eq_of_sub_eq_zero' h

#print axioms poly_zero_of_many_roots
#print axioms poly_eq_const_of_many_eq
#print axioms lagrange_uniqueness

end LowDegQueryLB
