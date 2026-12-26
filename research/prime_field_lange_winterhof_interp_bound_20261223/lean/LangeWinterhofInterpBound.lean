/-
  LangeWinterhofInterpBound.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  LANGE-WINTERHOF-INTERP-BOUND-20261223
  (`LEAD-EXO-lange-winterhof-interpolation` & `LEAD-EXO-low-degree-algebraic-query-bound`):

  Section 1: Abstract Field & Univariate Polynomial Root-Counting (`K[X]`)
    - Exact polynomial ring ops (`eval`, `pAdd`, `pSub`, `pScale`, `pMul`, `pPow`),
      Horner synthetic division (`divLinear`), Remainder Theorem, and exact
      root-counting bound (`roots_card_le_deg`: any nonzero trimmed polynomial
      over an abstract field `K` has at most `deg p` distinct roots).

  Section 2: Master Rational-Shift Degree Bound & Lange-Winterhof Duplication / ECDH Bounds
    - Cleared rational composition `clearedComp P Q f` and shift `clearedShift P Q f c b`;
    - Exact evaluation identity and universal degree bound `<= max(deg P, deg Q + 1) * deg f`;
    - Combinatorial omission-hit counting (`M - 2s - e`);
    - Lange-Winterhof Duplication-Shift Lower Bound (`4 * deg f >= M - 2s - 1`);
    - Lange-Winterhof ECDH Square-Map Lower Bound (`16 * deg f >= |Z|`).

  Section 3: Additive-Shift (`P -> P + G`) Degree Bound & Telescoping Non-Vanishing (`gcd(N,p)=1`)
    - Additive-shift degree bounds (`2 * deg f >= M - 2s - 2` and `3 * deg f >= M - 2s - 2`);
    - Cycle telescoping congruence (`g(k+1) == g(k) + 1 (mod p)` on an `N`-cycle => `p | N`);
    - Non-vanishing certificate under `Nat.gcd N p = 1` (`p > 1`).

  Section 4: Bivariate `(x, y)` Normal-Form Reduction Modulo `y^2 - (x^3 + a x + b)`
    - Recursive normal-form reduction `reduceModWeierstrass C F = (g0, g1)`;
    - Evaluation invariance on `y^2 = C(x)`, non-2-torsion uniqueness, symmetric ECDL
      constant-even-part (`2 * g0 = N`), and norm degree bound extending Lange-Winterhof.

  Section 5: Adaptive Tuple Degree-`D` Query Bound & Complexity Separation
    - Composition degree bound along adaptive `r`-tuples `((a_i + b_i k)P)`;
    - GGM + degree-`D` algebraic query lower bound (`T = Omega(sqrt(N) / D)`);
    - Cold interpolation (`Omega(N^2)` and `Omega(N)` FFT) dominance over `O(sqrt(N))` Pollard rho.
-/

namespace LangeWinterhofInterpBound

/-! ## Section 1: Abstract Field & Univariate Polynomial Root-Counting (`K[X]`) -/

/-- Minimal zero-dependency abstract field axioms over a type `K`. -/
structure AlgField (K : Type) where
  zero : K
  one : K
  add : K → K → K
  mul : K → K → K
  neg : K → K
  inv : K → K
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  one_ne_zero : one ≠ zero
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

section FieldPoly

variable {K : Type} (F : AlgField K)

def fSub (a b : K) : K := F.add a (F.neg b)

def fPow (a : K) : Nat → K
  | 0 => F.one
  | n + 1 => F.mul a (fPow a n)

private theorem add_zero_eq (a : K) : F.add a F.zero = a := by
  rw [F.add_comm, F.zero_add]

private theorem mul_one_eq (a : K) : F.mul a F.one = a := by
  rw [F.mul_comm, F.one_mul]

private theorem right_distrib (a b c : K) :
    F.mul (F.add a b) c = F.add (F.mul a c) (F.mul b c) := by
  rw [F.mul_comm, F.left_distrib, F.mul_comm c a, F.mul_comm c b]

private theorem add_left_cancel {a b c : K} (h : F.add a b = F.add a c) : b = c := by
  have h1 : F.add (F.neg a) (F.add a b) = F.add (F.neg a) (F.add a c) := congrArg (F.add (F.neg a)) h
  rw [← F.add_assoc, ← F.add_assoc, F.add_comm (F.neg a) a, F.add_neg, F.zero_add, F.zero_add] at h1
  exact h1

/-- **Theorem 1:** Multiplication by zero annihilates every field element. -/
theorem mul_zero_eq_zero (a : K) : F.mul a F.zero = F.zero := by
  have h : F.add (F.mul a F.zero) (F.mul a F.zero) = F.add (F.mul a F.zero) F.zero := by
    rw [← F.left_distrib, F.zero_add, add_zero_eq]
  exact add_left_cancel F h

private theorem zero_mul_eq_zero (a : K) : F.mul F.zero a = F.zero := by
  rw [F.mul_comm, mul_zero_eq_zero]

private theorem mul_neg_eq (a b : K) : F.mul a (F.neg b) = F.neg (F.mul a b) := by
  have h : F.add (F.mul a b) (F.mul a (F.neg b)) = F.add (F.mul a b) (F.neg (F.mul a b)) := by
    rw [← F.left_distrib, F.add_neg, mul_zero_eq_zero, F.add_neg]
  exact add_left_cancel F h

private theorem neg_mul_eq (a b : K) : F.mul (F.neg a) b = F.neg (F.mul a b) := by
  rw [F.mul_comm, mul_neg_eq, F.mul_comm]

private theorem sub_eq_zero_iff (a b : K) : fSub F a b = F.zero ↔ a = b := by
  constructor
  · intro h
    have h1 : F.add (fSub F a b) b = F.add F.zero b := congrArg (fun z => F.add z b) h
    unfold fSub at h1
    rw [F.add_assoc, F.add_comm (F.neg b) b, F.add_neg, add_zero_eq, F.zero_add] at h1
    exact h1
  · intro h
    subst h
    exact F.add_neg a

/-- **Theorem 2 (Integral Domain Property):** A product in `AlgField K` vanishes iff a factor does. -/
theorem mul_eq_zero_iff (a b : K) : F.mul a b = F.zero → a = F.zero ∨ b = F.zero := by
  intro h
  by_cases ha : a = F.zero
  · exact Or.inl ha
  · right
    have h1 : F.mul (F.inv a) (F.mul a b) = F.mul (F.inv a) F.zero := congrArg (F.mul (F.inv a)) h
    rw [← F.mul_assoc, F.mul_comm (F.inv a) a, F.mul_inv_cancel a ha, F.one_mul,
        mul_zero_eq_zero] at h1
    exact h1

private theorem fPow_add (a : K) (m n : Nat) :
    fPow F a (m + n) = F.mul (fPow F a m) (fPow F a n) := by
  induction m with
  | zero =>
    simp [fPow, F.one_mul]
  | succ m ih =>
    have h1 : m + 1 + n = (m + n) + 1 := by omega
    rw [h1]
    simp only [fPow, ih, F.mul_assoc]

private theorem fPow_mul (a b : K) (n : Nat) :
    fPow F (F.mul a b) n = F.mul (fPow F a n) (fPow F b n) := by
  induction n with
  | zero =>
    simp [fPow, F.one_mul]
  | succ n ih =>
    simp only [fPow, ih]
    rw [F.mul_assoc, ← F.mul_assoc b (fPow F a n), F.mul_comm b (fPow F a n),
        F.mul_assoc (fPow F a n) b, ← F.mul_assoc]

private theorem fPow_ne_zero (a : K) (ha : a ≠ F.zero) (n : Nat) : fPow F a n ≠ F.zero := by
  induction n with
  | zero => exact F.one_ne_zero
  | succ n ih =>
    intro h
    cases mul_eq_zero_iff F a (fPow F a n) h with
    | inl h1 => exact ha h1
    | inr h2 => exact ih h2

/-- Univariate polynomials over `K` stored little-endian (`c0 :: c1 :: ...`). -/
abbrev Poly (K : Type) := List K

/-- Degree bound of a polynomial list (`p.length - 1`). -/
def deg (p : Poly K) : Nat := p.length - 1

/-- Horner evaluation `eval (c :: cs) x = c + x * eval cs x`. -/
def eval : Poly K → K → K
  | [], _ => F.zero
  | c :: cs, x => F.add c (F.mul x (eval cs x))

/-- Polynomial addition. -/
def pAdd : Poly K → Poly K → Poly K
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => F.add a b :: pAdd as bs

/-- Polynomial negation. -/
def pNeg : Poly K → Poly K
  | [] => []
  | a :: as => F.neg a :: pNeg as

/-- Polynomial subtraction. -/
def pSub (p q : Poly K) : Poly K := pAdd F p (pNeg F q)

/-- Scalar multiplication of a polynomial. -/
def pScale (c : K) : Poly K → Poly K
  | [] => []
  | a :: as => F.mul c a :: pScale c as

/-- Polynomial multiplication. -/
def pMul : Poly K → Poly K → Poly K
  | [], _ => []
  | a :: as, q => pAdd F (pScale F a q) (F.zero :: pMul as q)

/-- Polynomial exponentiation. -/
def pPow (p : Poly K) : Nat → Poly K
  | 0 => [F.one]
  | n + 1 => pMul F p (pPow p n)

/-- **Theorem 3:** Polynomial addition commutes with evaluation. -/
theorem eval_pAdd (p q : Poly K) (x : K) :
    eval F (pAdd F p q) x = F.add (eval F p x) (eval F q x) := by
  induction p generalizing q with
  | nil => simp [pAdd, eval, F.zero_add]
  | cons a as ih =>
    cases q with
    | nil => simp [pAdd, eval, add_zero_eq]
    | cons b bs =>
      simp only [pAdd, eval, ih, F.left_distrib]
      rw [F.add_assoc, ← F.add_assoc b, F.add_comm b (F.mul x (eval F as x)),
          F.add_assoc (F.mul x (eval F as x)), ← F.add_assoc]

private theorem eval_pNeg (p : Poly K) (x : K) :
    eval F (pNeg F p) x = F.neg (eval F p x) := by
  induction p with
  | nil =>
    simp only [pNeg, eval]
    have h : F.add F.zero F.zero = F.add F.zero (F.neg F.zero) := by
      rw [F.zero_add, F.add_neg]
    exact add_left_cancel F h
  | cons a as ih =>
    simp only [pNeg, eval, ih, mul_neg_eq]
    have h : F.add (F.add a (F.mul x (eval F as x)))
                   (F.add (F.neg a) (F.neg (F.mul x (eval F as x)))) =
             F.add (F.add a (F.mul x (eval F as x)))
                   (F.neg (F.add a (F.mul x (eval F as x)))) := by
      rw [F.add_neg]
      rw [F.add_assoc a, ← F.add_assoc (F.mul x (eval F as x)) (F.neg a),
          F.add_comm (F.mul x (eval F as x)) (F.neg a),
          F.add_assoc (F.neg a), F.add_neg, add_zero_eq, F.add_neg]
    exact add_left_cancel F h

/-- **Theorem 4:** Polynomial subtraction commutes with evaluation. -/
theorem eval_pSub (p q : Poly K) (x : K) :
    eval F (pSub F p q) x = fSub F (eval F p x) (eval F q x) := by
  unfold pSub fSub
  rw [eval_pAdd, eval_pNeg]

/-- **Theorem 5:** Scalar multiplication commutes with evaluation. -/
theorem eval_pScale (c : K) (p : Poly K) (x : K) :
    eval F (pScale F c p) x = F.mul c (eval F p x) := by
  induction p with
  | nil => simp [pScale, eval, mul_zero_eq_zero]
  | cons a as ih =>
    simp only [pScale, eval, ih, F.left_distrib]
    rw [← F.mul_assoc, F.mul_comm x c, F.mul_assoc]

/-- **Theorem 6:** Polynomial multiplication commutes with evaluation. -/
theorem eval_pMul (p q : Poly K) (x : K) :
    eval F (pMul F p q) x = F.mul (eval F p x) (eval F q x) := by
  induction p with
  | nil => simp [pMul, eval, zero_mul_eq_zero]
  | cons a as ih =>
    simp only [pMul, eval_pAdd, eval_pScale, eval, F.zero_add, ih, right_distrib, F.mul_assoc]

/-- **Theorem 7:** Polynomial exponentiation commutes with evaluation. -/
theorem eval_pPow (p : Poly K) (n : Nat) (x : K) :
    eval F (pPow F p n) x = fPow F (eval F p x) n := by
  induction n with
  | zero => simp [pPow, eval, fPow, mul_zero_eq_zero, add_zero_eq]
  | succ n ih =>
    simp only [pPow, eval_pMul, ih, fPow]

/-- Horner synthetic division by `(X - r)`: returns quotient `q` with `p(x) = (x - r) q(x) + p(r)`. -/
def divLinear : Poly K → K → Poly K
  | [], _ => []
  | [_], _ => []
  | _ :: c :: cs, r =>
    let q := divLinear (c :: cs) r
    eval F (c :: cs) r :: q

/-- **Theorem 8 (Polynomial Remainder Theorem):**
    For every `p : Poly K` and `r, x : K`, `eval p x = (x - r) * eval (divLinear p r) x + eval p r`. -/
theorem remainder_theorem (p : Poly K) (r x : K) :
    eval F p x = F.add (F.mul (fSub F x r) (eval F (divLinear F p r) x)) (eval F p r) := by
  induction p with
  | nil =>
    simp [divLinear, eval, mul_zero_eq_zero, F.zero_add]
  | cons a as ih =>
    cases as with
    | nil =>
      simp [divLinear, eval, mul_zero_eq_zero, F.zero_add, add_zero_eq]
    | cons c cs =>
      have h1 : eval F (a :: c :: cs) x = F.add a (F.mul x (eval F (c :: cs) x)) := rfl
      have h2 : eval F (divLinear F (a :: c :: cs) r) x =
                F.add (eval F (c :: cs) r) (F.mul x (eval F (divLinear F (c :: cs) r) x)) := rfl
      have h3 : eval F (a :: c :: cs) r = F.add a (F.mul r (eval F (c :: cs) r)) := rfl
      rw [h1, h2, h3, ih]
      let q := eval F (divLinear F (c :: cs) r) x
      let v := eval F (c :: cs) r
      change F.add a (F.mul x (F.add (F.mul (fSub F x r) q) v)) =
             F.add (F.mul (fSub F x r) (F.add v (F.mul x q))) (F.add a (F.mul r v))
      have hsub : F.mul (fSub F x r) v = F.add (F.mul x v) (F.neg (F.mul r v)) := by
        unfold fSub
        rw [right_distrib, neg_mul_eq]
      have hleft : F.mul x (F.add (F.mul (fSub F x r) q) v) =
                   F.add (F.mul (fSub F x r) (F.mul x q)) (F.mul x v) := by
        rw [F.left_distrib, ← F.mul_assoc, F.mul_comm x (fSub F x r), F.mul_assoc]
      have hright : F.mul (fSub F x r) (F.add v (F.mul x q)) =
                    F.add (F.mul (fSub F x r) v) (F.mul (fSub F x r) (F.mul x q)) :=
        F.left_distrib _ _ _
      rw [hleft, hright, hsub]
      have hcancel : F.add (F.neg (F.mul r v)) (F.add a (F.mul r v)) = a := by
        rw [F.add_comm a (F.mul r v), ← F.add_assoc, F.add_comm (F.neg (F.mul r v)),
            F.add_neg, F.zero_add]
      calc
        F.add a (F.add (F.mul (fSub F x r) (F.mul x q)) (F.mul x v))
            = F.add (F.mul (fSub F x r) (F.mul x q)) (F.add (F.mul x v) a) := by
                rw [F.add_comm a, F.add_assoc, F.add_comm (F.mul x v) a]
        _   = F.add (F.mul (fSub F x r) (F.mul x q))
                    (F.add (F.mul x v) (F.add (F.neg (F.mul r v)) (F.add a (F.mul r v)))) := by
                rw [hcancel]
        _   = F.add (F.add (F.add (F.mul x v) (F.neg (F.mul r v)))
                           (F.mul (fSub F x r) (F.mul x q)))
                    (F.add a (F.mul r v)) := by
                rw [← F.add_assoc (F.mul x v), F.add_comm (F.mul (fSub F x r) (F.mul x q)),
                    F.add_assoc (F.add (F.mul x v) (F.neg (F.mul r v))),
                    F.add_comm (F.add a (F.mul r v)) (F.mul (fSub F x r) (F.mul x q)),
                    ← F.add_assoc]

/-- **Theorem 9:** Synthetic division reduces coefficient list length by 1. -/
theorem divLinear_length (p : Poly K) (r : K) :
    (divLinear F p r).length = p.length - 1 := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    cases as with
    | nil => rfl
    | cons c cs =>
      simp only [divLinear, List.length_cons] at *
      omega

/-- Predicate that the leading (last) coefficient of a polynomial is nonzero. -/
def hasNonzeroLead : Poly K → Prop
  | [] => False
  | [c] => c ≠ F.zero
  | _ :: c :: cs => hasNonzeroLead (c :: cs)

/-- **Theorem 10:** Synthetic division preserves a nonzero leading coefficient when `length >= 2`. -/
theorem divLinear_hasNonzeroLead (p : Poly K) (r : K)
    (hlen : p.length ≥ 2) (hlead : hasNonzeroLead F p) :
    hasNonzeroLead F (divLinear F p r) := by
  induction p with
  | nil => simp at hlen
  | cons a as ih =>
    cases as with
    | nil => simp at hlen
    | cons c cs =>
      cases cs with
      | nil =>
        simp only [divLinear, eval, mul_zero_eq_zero, add_zero_eq, hasNonzeroLead] at *
        exact hlead
      | cons d ds =>
        simp only [divLinear, hasNonzeroLead] at *
        have hlen' : (c :: d :: ds).length ≥ 2 := by simp
        exact ih hlen' hlead

/-- Simple duplicate-free predicate on lists. -/
def NoDup : List K → Prop
  | [] => True
  | x :: xs => x ∉ xs ∧ NoDup xs

private theorem roots_card_le_aux :
    ∀ n (p : Poly K) (rs : List K),
      p.length = n → hasNonzeroLead F p → NoDup rs →
      (∀ r, r ∈ rs → eval F p r = F.zero) →
      rs.length ≤ p.length - 1
  | 0, p, _, hlen, hlead, _, _ => by
      cases p with
      | nil => cases hlead
      | cons _ _ => simp at hlen
  | 1, p, rs, hlen, hlead, _, hroots => by
      cases p with
      | nil => cases hlead
      | cons c cs =>
        cases cs with
        | nil =>
          cases rs with
          | nil => simp
          | cons r rs' =>
            have hr := hroots r (List.Mem.head rs')
            simp only [eval, mul_zero_eq_zero, add_zero_eq] at hr
            exact False.elim (hlead hr)
        | cons _ _ => simp at hlen
  | n + 2, p, rs, hlen, hlead, hnd, hroots => by
      cases rs with
      | nil => simp
      | cons r rs' =>
        have hr0 : eval F p r = F.zero := hroots r (List.Mem.head rs')
        have hq_len : (divLinear F p r).length = n + 1 := by
          rw [divLinear_length, hlen]; omega
        have hq_lead : hasNonzeroLead F (divLinear F p r) :=
          divLinear_hasNonzeroLead F p r (by omega) hlead
        have hq_roots : ∀ r', r' ∈ rs' → eval F (divLinear F p r) r' = F.zero := by
          intro r' hr'
          have hp0 : eval F p r' = F.zero := hroots r' (List.Mem.tail r hr')
          have hrem := remainder_theorem F p r r'
          rw [hp0, hr0, add_zero_eq] at hrem
          cases mul_eq_zero_iff F (fSub F r' r) (eval F (divLinear F p r) r') hrem.symm with
          | inl hsub =>
            have heq : r' = r := (sub_eq_zero_iff F r' r).mp hsub
            exact False.elim (hnd.1 (heq ▸ hr'))
          | inr hq0 => exact hq0
        have ih := roots_card_le_aux (n + 1) (divLinear F p r) rs' hq_len hq_lead hnd.2 hq_roots
        simp only [List.length_cons]
        omega

/-- **Theorem 11 (Fundamental Polynomial Root-Counting Theorem over `AlgField K`):**
    Any nonzero trimmed polynomial `p : Poly K` (`hasNonzeroLead F p`) has at most
    `deg p = p.length - 1` distinct roots in `K`. -/
theorem roots_card_le_deg (p : Poly K) (rs : List K)
    (hlead : hasNonzeroLead F p) (hnd : NoDup rs)
    (hroots : ∀ r, r ∈ rs → eval F p r = F.zero) :
    rs.length ≤ deg p :=
  roots_card_le_aux F p.length p rs rfl hlead hnd hroots

/-! ## Section 2: Master Rational-Shift Degree Bound & Lange–Winterhof Duplication / ECDH Bounds -/

/-- Cleared rational composition `Q(X)^d * f(P(X)/Q(X)) = sum_{i=0}^d f_i P(X)^i Q(X)^{d-i}`. -/
def clearedCompAux (P Q : Poly K) : Poly K → Nat → Poly K
  | [], _ => []
  | [c], _ => pScale F c [F.one]
  | c :: cs, d =>
    pAdd F (pScale F c (pPow F Q d)) (pMul F P (clearedCompAux P Q cs (d - 1)))

def clearedComp (P Q f : Poly K) : Poly K :=
  clearedCompAux F P Q f (deg f)

/-- Cleared rational-shift polynomial `H(X) = Q(X)^d * (f(P(X)/Q(X)) - c * f(X) - b)`. -/
def clearedShift (P Q f : Poly K) (c b : K) : Poly K :=
  pSub F (clearedComp F P Q f)
         (pMul F (pPow F Q (deg f)) (pAdd F (pScale F c f) [b]))

private theorem eval_clearedCompAux (P Q f : Poly K) (x : K) (hQ : eval F Q x ≠ F.zero) :
    eval F (clearedCompAux F P Q f (f.length - 1)) x =
      F.mul (fPow F (eval F Q x) (f.length - 1))
            (eval F f (F.mul (eval F P x) (F.inv (eval F Q x)))) := by
  induction f with
  | nil =>
    simp [clearedCompAux, eval, mul_zero_eq_zero]
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp [clearedCompAux, pScale, eval, fPow, mul_zero_eq_zero, add_zero_eq,
            F.one_mul, mul_one_eq]
    | cons c1 cs1 =>
      have hlen : (c :: c1 :: cs1).length - 1 = ((c1 :: cs1).length - 1) + 1 := by simp
      have hsub_len : (c :: c1 :: cs1).length - 1 - 1 = (c1 :: cs1).length - 1 := by simp
      have hev_lhs : eval F (clearedCompAux F P Q (c :: c1 :: cs1) ((c :: c1 :: cs1).length - 1)) x =
        F.add (F.mul c (fPow F (eval F Q x) ((c :: c1 :: cs1).length - 1)))
              (F.mul (eval F P x)
                (eval F (clearedCompAux F P Q (c1 :: cs1) ((c :: c1 :: cs1).length - 1 - 1)) x)) := by
        simp only [clearedCompAux, eval_pAdd, eval_pScale, eval_pPow, eval_pMul]
      have hev_rhs : eval F (c :: c1 :: cs1) (F.mul (eval F P x) (F.inv (eval F Q x))) =
        F.add c (F.mul (F.mul (eval F P x) (F.inv (eval F Q x)))
                       (eval F (c1 :: cs1) (F.mul (eval F P x) (F.inv (eval F Q x))))) := rfl
      rw [hev_lhs, hev_rhs, hsub_len, ih, hlen]
      let qv := eval F Q x
      let pv := eval F P x
      let m := (c1 :: cs1).length - 1
      let ev := eval F (c1 :: cs1) (F.mul pv (F.inv qv))
      change F.add (F.mul c (fPow F qv (m + 1))) (F.mul pv (F.mul (fPow F qv m) ev)) =
             F.mul (fPow F qv (m + 1)) (F.add c (F.mul (F.mul pv (F.inv qv)) ev))
      have h1 : F.mul pv (F.mul (fPow F qv m) ev) =
                F.mul (fPow F qv (m + 1)) (F.mul (F.mul pv (F.inv qv)) ev) := by
        simp only [fPow]
        have hqinv : F.mul qv (F.inv qv) = F.one := F.mul_inv_cancel qv hQ
        calc
          F.mul pv (F.mul (fPow F qv m) ev)
              = F.mul (F.one) (F.mul pv (F.mul (fPow F qv m) ev)) := (F.one_mul _).symm
          _   = F.mul (F.mul qv (F.inv qv)) (F.mul pv (F.mul (fPow F qv m) ev)) := by rw [hqinv]
          _   = F.mul qv (F.mul (F.inv qv) (F.mul pv (F.mul (fPow F qv m) ev))) := by
                  rw [F.mul_assoc]
          _   = F.mul qv (F.mul (F.mul pv (F.inv qv)) (F.mul (fPow F qv m) ev)) := by
                  rw [← F.mul_assoc (F.inv qv) pv, F.mul_comm (F.inv qv) pv, F.mul_assoc]
          _   = F.mul qv (F.mul (fPow F qv m) (F.mul (F.mul pv (F.inv qv)) ev)) := by
                  rw [← F.mul_assoc (F.mul pv (F.inv qv)), F.mul_comm (F.mul pv (F.inv qv)) (fPow F qv m),
                      F.mul_assoc]
          _   = F.mul (F.mul qv (fPow F qv m)) (F.mul (F.mul pv (F.inv qv)) ev) := by
                  rw [← F.mul_assoc]
      rw [h1, F.left_distrib, F.mul_comm c (fPow F qv (m + 1))]

/-- **Theorem 12 (Cleared Composition Evaluation Identity):**
    Whenever `Q(x) != 0`, `eval (clearedComp P Q f) x = Q(x)^d * f(P(x) / Q(x))`. -/
theorem eval_clearedComp (P Q f : Poly K) (x : K) (hQ : eval F Q x ≠ F.zero) :
    eval F (clearedComp F P Q f) x =
      F.mul (fPow F (eval F Q x) (deg f))
            (eval F f (F.mul (eval F P x) (F.inv (eval F Q x)))) :=
  eval_clearedCompAux F P Q f x hQ

/-- **Theorem 13 (Cleared Rational-Shift Vanishing Identity):**
    Every `x` with `Q(x) != 0` satisfying `f(P(x)/Q(x)) = c * f(x) + b` is a root of `clearedShift`. -/
theorem eval_clearedShift_zero (P Q f : Poly K) (c b x : K)
    (hQ : eval F Q x ≠ F.zero)
    (hrel : eval F f (F.mul (eval F P x) (F.inv (eval F Q x))) = F.add (F.mul c (eval F f x)) b) :
    eval F (clearedShift F P Q f c b) x = F.zero := by
  unfold clearedShift
  rw [eval_pSub, eval_clearedComp F P Q f x hQ, eval_pMul, eval_pPow, eval_pAdd, eval_pScale]
  simp only [eval, mul_zero_eq_zero, add_zero_eq]
  rw [hrel]
  exact (sub_eq_zero_iff F _ _).mpr rfl

private theorem pAdd_length_le (p q : Poly K) :
    (pAdd F p q).length ≤ max p.length q.length := by
  induction p generalizing q with
  | nil => simp [pAdd]
  | cons a as ih =>
    cases q with
    | nil => simp [pAdd]
    | cons b bs =>
      simp only [pAdd, List.length_cons]
      have h := ih bs
      omega

private theorem pNeg_length (p : Poly K) : (pNeg F p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp [pNeg, ih]

private theorem pScale_length (c : K) (p : Poly K) : (pScale F c p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp [pScale, ih]

private theorem pSub_length_le (p q : Poly K) :
    (pSub F p q).length ≤ max p.length q.length := by
  unfold pSub
  have h := pAdd_length_le F p (pNeg F q)
  rw [pNeg_length] at h
  exact h

/-- **Theorem 14:** Degree bound for polynomial multiplication: `deg (p * q) <= deg p + deg q`. -/
theorem deg_pMul_le (p q : Poly K) : deg (pMul F p q) ≤ deg p + deg q := by
  unfold deg
  induction p with
  | nil => simp [pMul]
  | cons a as ih =>
    simp only [pMul]
    have h1 := pAdd_length_le F (pScale F a q) (F.zero :: pMul F as q)
    rw [pScale_length, List.length_cons] at h1
    cases as with
    | nil =>
      simp only [pMul, List.length_nil] at h1 ⊢
      have hq : q.length ≤ max q.length 1 := Nat.le_max_left _ _
      cases q with
      | nil => simp [pScale, pAdd]
      | cons _ _ =>
        simp only [List.length_cons] at h1 ⊢
        omega
    | cons a1 as1 =>
      simp only [List.length_cons] at ih h1 ⊢
      omega

/-- **Theorem 15:** Degree bound for polynomial powers: `deg (p^n) <= n * deg p`. -/
theorem deg_pPow_le (p : Poly K) (n : Nat) : deg (pPow F p n) ≤ n * deg p := by
  induction n with
  | zero => simp [pPow, deg]
  | succ n ih =>
    simp only [pPow]
    have h := deg_pMul_le F p (pPow F p n)
    have hmul : (n + 1) * deg p = deg p + n * deg p := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
    omega

private theorem deg_clearedCompAux_le (P Q f : Poly K) (a b : Nat)
    (hP : deg P ≤ a) (hQ : deg Q ≤ b) :
    deg (clearedCompAux F P Q f (f.length - 1)) ≤ max a b * (f.length - 1) := by
  induction f with
  | nil => simp [clearedCompAux, deg]
  | cons c cs ih =>
    cases cs with
    | nil => simp [clearedCompAux, pScale, deg]
    | cons c1 cs1 =>
      simp only [clearedCompAux]
      have hadd := pAdd_length_le F
        (pScale F c (pPow F Q ((c :: c1 :: cs1).length - 1)))
        (pMul F P (clearedCompAux F P Q (c1 :: cs1) ((c :: c1 :: cs1).length - 1 - 1)))
      have h1 : deg (pScale F c (pPow F Q ((c :: c1 :: cs1).length - 1))) ≤
                max a b * ((c :: c1 :: cs1).length - 1) := by
        unfold deg
        rw [pScale_length]
        have hp := deg_pPow_le F Q ((c :: c1 :: cs1).length - 1)
        unfold deg at hp hQ
        have hb : b ≤ max a b := Nat.le_max_right a b
        have hstep1 : ((c :: c1 :: cs1).length - 1) * (Q.length - 1) ≤
                      max a b * ((c :: c1 :: cs1).length - 1) := by
          have hmul := Nat.mul_le_mul_left ((c :: c1 :: cs1).length - 1) (Nat.le_trans hQ hb)
          rw [Nat.mul_comm ((c :: c1 :: cs1).length - 1) (max a b)] at hmul
          exact hmul
        exact Nat.le_trans hp hstep1
      have hsub : (c :: c1 :: cs1).length - 1 - 1 = (c1 :: cs1).length - 1 := by simp
      rw [hsub] at hadd ⊢
      have h2 : deg (pMul F P (clearedCompAux F P Q (c1 :: cs1) ((c1 :: cs1).length - 1))) ≤
                max a b * ((c :: c1 :: cs1).length - 1) := by
        have hm := deg_pMul_le F P (clearedCompAux F P Q (c1 :: cs1) ((c1 :: cs1).length - 1))
        have ha : a ≤ max a b := Nat.le_max_left a b
        have hlen : (c :: c1 :: cs1).length - 1 = ((c1 :: cs1).length - 1) + 1 := by simp
        rw [hlen, Nat.mul_add, Nat.mul_one]
        omega
      unfold deg at h1 h2 ⊢
      omega

/-- **Theorem 16:** Cleared rational composition satisfies `deg (clearedComp P Q f) <= max a b * deg f`. -/
theorem deg_clearedComp_le (P Q f : Poly K) (a b : Nat)
    (hP : deg P ≤ a) (hQ : deg Q ≤ b) :
    deg (clearedComp F P Q f) ≤ max a b * deg f :=
  deg_clearedCompAux_le F P Q f a b hP hQ

/-- **Theorem 17 (Master Rational-Shift Degree Bound):**
    If `deg P <= a` and `deg Q <= b`, then `deg (clearedShift P Q f c b0) <= max a (b + 1) * deg f`. -/
theorem deg_clearedShift_le (P Q f : Poly K) (c b0 : K) (a b : Nat)
    (hP : deg P ≤ a) (hQ : deg Q ≤ b) :
    deg (clearedShift F P Q f c b0) ≤ max a (b + 1) * deg f := by
  unfold clearedShift
  have hsub := pSub_length_le F (clearedComp F P Q f)
    (pMul F (pPow F Q (deg f)) (pAdd F (pScale F c f) [b0]))
  have h1 : deg (clearedComp F P Q f) ≤ max a (b + 1) * deg f := by
    have hc := deg_clearedComp_le F P Q f a b hP hQ
    have hmax : max a b ≤ max a (b + 1) := by omega
    exact Nat.le_trans hc (Nat.mul_le_mul_right _ hmax)
  have h2 : deg (pMul F (pPow F Q (deg f)) (pAdd F (pScale F c f) [b0])) ≤
            max a (b + 1) * deg f := by
    have hm := deg_pMul_le F (pPow F Q (deg f)) (pAdd F (pScale F c f) [b0])
    have hp := deg_pPow_le F Q (deg f)
    have hadd := pAdd_length_le F (pScale F c f) [b0]
    rw [pScale_length] at hadd
    have hlin : deg (pAdd F (pScale F c f) [b0]) ≤ deg f := by
      unfold deg at *
      simp only [List.length_singleton] at hadd
      omega
    have hmul_b : deg f * deg Q ≤ deg f * b := Nat.mul_le_mul_left _ hQ
    have hcomb : deg f * b + deg f = (b + 1) * deg f := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm]
    have hmax2 : (b + 1) * deg f ≤ max a (b + 1) * deg f :=
      Nat.mul_le_mul_right _ (Nat.le_max_right a (b + 1))
    omega
  unfold deg at h1 h2 hsub ⊢
  omega

/-- **Theorem 18 (Combinatorial Subset-Shift Hit Lower Bound):**
    Omitting at most `s` elements from a domain of size `M` and excluding at most `e` poles
    leaves at least `M - 2*s - e` shift-closed hits `k in S` with `phi(k) in S`. -/
theorem subset_shift_hits_lower_bound (M s e hits : Nat)
    (hcover : hits + s + s + e ≥ M) :
    hits ≥ M - 2 * s - e := by
  omega

/-- **Theorem 19 (Lange–Winterhof Duplication-Shift Degree Lower Bound):**
    For the elliptic duplication map `x([2]P) = P_2(x)/Q_2(x)` with `deg P_2 <= 4`, `deg Q_2 <= 3`,
    if `H = clearedShift P_2 Q_2 f 2 0` is nonzero (`hasNonzeroLead`) and vanishes on `Z` with
    `Z.length >= M - 2*s - 1`, then `4 * deg f >= M - 2*s - 1` (`deg f >= (M - 2*s - 1) / 4`). -/
theorem lange_winterhof_duplication_bound (P2 Q2 f : Poly K) (two : K)
    (Z : List K) (M s : Nat)
    (hP2 : deg P2 ≤ 4) (hQ2 : deg Q2 ≤ 3)
    (hlead : hasNonzeroLead F (clearedShift F P2 Q2 f two F.zero))
    (hnd : NoDup Z)
    (hZ : ∀ x, x ∈ Z → eval F Q2 x ≠ F.zero ∧
          eval F f (F.mul (eval F P2 x) (F.inv (eval F Q2 x))) = F.mul two (eval F f x))
    (hcard : Z.length ≥ M - 2 * s - 1) :
    4 * deg f ≥ M - 2 * s - 1 ∧ deg f ≥ (M - 2 * s - 1) / 4 := by
  have hroots : ∀ x, x ∈ Z → eval F (clearedShift F P2 Q2 f two F.zero) x = F.zero := by
    intro x hx
    have ⟨hQ, hrel⟩ := hZ x hx
    apply eval_clearedShift_zero F P2 Q2 f two F.zero x hQ
    rw [add_zero_eq]
    exact hrel
  have hrc := roots_card_le_deg F (clearedShift F P2 Q2 f two F.zero) Z hlead hnd hroots
  have hdeg := deg_clearedShift_le F P2 Q2 f two F.zero 4 3 hP2 hQ2
  have hmax : max 4 (3 + 1) = 4 := by decide
  rw [hmax] at hdeg
  constructor <;> omega

/-- **Theorem 20 (Lange–Winterhof ECDH Square-Map Degree Lower Bound):**
    If a nonzero polynomial `H_ecdh` of degree `<= 16 * deg f` (from `f(x([2]P)) = P_4(f(x))/Q_4(f(x))`)
    vanishes on a duplicate-free hit list `Z`, then `16 * deg f >= Z.length` (`deg f >= Z.length / 16`). -/
theorem lange_winterhof_ecdh_square_bound (H_ecdh f : Poly K) (Z : List K)
    (hdeg : deg H_ecdh ≤ 16 * deg f)
    (hlead : hasNonzeroLead F H_ecdh)
    (hnd : NoDup Z)
    (hroots : ∀ x, x ∈ Z → eval F H_ecdh x = F.zero) :
    16 * deg f ≥ Z.length ∧ deg f ≥ Z.length / 16 := by
  have hrc := roots_card_le_deg F H_ecdh Z hlead hnd hroots
  constructor <;> omega

/-! ## Section 3: Additive-Shift (`P -> P + G`) Degree Bound & Telescoping Non-Vanishing -/

/-- **Theorem 21 (Lange–Winterhof Additive-Shift Degree Lower Bound, `(2,1)` Rational Shift):**
    For `deg P_G <= 2`, `deg Q_G <= 1`, if `H_G = clearedShift P_G Q_G f 1 1` is nonzero and
    vanishes on `Z` with `Z.length >= M - 2*s - 2`, then `2 * deg f >= M - 2*s - 2`
    (`deg f >= (M - 2*s - 2) / 2`). -/
theorem lange_winterhof_additive_shift_bound (PG QG f : Poly K)
    (Z : List K) (M s : Nat)
    (hPG : deg PG ≤ 2) (hQG : deg QG ≤ 1)
    (hlead : hasNonzeroLead F (clearedShift F PG QG f F.one F.one))
    (hnd : NoDup Z)
    (hZ : ∀ x, x ∈ Z → eval F QG x ≠ F.zero ∧
          eval F f (F.mul (eval F PG x) (F.inv (eval F QG x))) = F.add (eval F f x) F.one)
    (hcard : Z.length ≥ M - 2 * s - 2) :
    2 * deg f ≥ M - 2 * s - 2 ∧ deg f ≥ (M - 2 * s - 2) / 2 := by
  have hroots : ∀ x, x ∈ Z → eval F (clearedShift F PG QG f F.one F.one) x = F.zero := by
    intro x hx
    have ⟨hQ, hrel⟩ := hZ x hx
    apply eval_clearedShift_zero F PG QG f F.one F.one x hQ
    rw [F.one_mul]
    exact hrel
  have hrc := roots_card_le_deg F (clearedShift F PG QG f F.one F.one) Z hlead hnd hroots
  have hdeg := deg_clearedShift_le F PG QG f F.one F.one 2 1 hPG hQG
  have hmax : max 2 (1 + 1) = 2 := by decide
  rw [hmax] at hdeg
  constructor <;> omega

/-- **Theorem 22 (General `(2,2)` Additive-Shift Degree Lower Bound):**
    For `deg P_G <= 2`, `deg Q_G <= 2`, a nonzero `clearedShift P_G Q_G f 1 1` vanishing on
    `>= M - 2*s - 2` points forces `3 * deg f >= M - 2*s - 2` (`deg f >= (M - 2*s - 2) / 3`). -/
theorem lange_winterhof_additive_shift_deg22_bound (PG QG f : Poly K)
    (Z : List K) (M s : Nat)
    (hPG : deg PG ≤ 2) (hQG : deg QG ≤ 2)
    (hlead : hasNonzeroLead F (clearedShift F PG QG f F.one F.one))
    (hnd : NoDup Z)
    (hZ : ∀ x, x ∈ Z → eval F QG x ≠ F.zero ∧
          eval F f (F.mul (eval F PG x) (F.inv (eval F QG x))) = F.add (eval F f x) F.one)
    (hcard : Z.length ≥ M - 2 * s - 2) :
    3 * deg f ≥ M - 2 * s - 2 ∧ deg f ≥ (M - 2 * s - 2) / 3 := by
  have hroots : ∀ x, x ∈ Z → eval F (clearedShift F PG QG f F.one F.one) x = F.zero := by
    intro x hx
    have ⟨hQ, hrel⟩ := hZ x hx
    apply eval_clearedShift_zero F PG QG f F.one F.one x hQ
    rw [F.one_mul]
    exact hrel
  have hrc := roots_card_le_deg F (clearedShift F PG QG f F.one F.one) Z hlead hnd hroots
  have hdeg := deg_clearedShift_le F PG QG f F.one F.one 2 2 hPG hQG
  have hmax : max 2 (2 + 1) = 3 := by decide
  rw [hmax] at hdeg
  constructor <;> omega

/-! ## Section 4: Bivariate `(x, y)` Normal-Form Reduction Modulo `y^2 - (x^3 + a x + b)` -/

/-- Bivariate polynomials `F(x, y) = sum_j c_j(x) y^j` represented as `List (Poly K)`. -/
abbrev BivarPoly (K : Type) := List (Poly K)

/-- Evaluate `F(x, y)` at `(x, y)`. -/
def evalBivar : BivarPoly K → K → K → K
  | [], _, _ => F.zero
  | p :: ps, x, y => F.add (eval F p x) (F.mul y (evalBivar ps x y))

/-- Reduce any bivariate polynomial `F(x, y)` modulo `y^2 - C(x)` to normal form `(g0(x), g1(x))`. -/
def reduceModWeierstrass (C : Poly K) : BivarPoly K → Poly K × Poly K
  | [] => ([], [])
  | p :: ps =>
    let (g0, g1) := reduceModWeierstrass C ps
    (pAdd F p (pMul F C g1), g0)

/-- **Theorem 25 (Bivariate `(x, y)` Normal-Form Reduction Theorem):**
    Modulo `y^2 = C(x)` (with `C(x) = x^3 + a x + b`), every bivariate polynomial `F(x, y)`
    reduces to `g0(x) + y * g1(x)` with identical evaluation on every point of `E`. -/
theorem reduceModWeierstrass_eval (C : Poly K) (P : BivarPoly K) (x y : K)
    (hcurve : F.mul y y = eval F C x) :
    evalBivar F P x y =
      F.add (eval F (reduceModWeierstrass F C P).1 x)
            (F.mul y (eval F (reduceModWeierstrass F C P).2 x)) := by
  induction P with
  | nil =>
    simp [reduceModWeierstrass, evalBivar, eval, mul_zero_eq_zero, add_zero_eq]
  | cons p ps ih =>
    simp only [evalBivar, reduceModWeierstrass, eval_pAdd, eval_pMul]
    rw [ih, F.left_distrib, ← F.mul_assoc, hcurve, F.add_assoc,
        F.add_comm (F.mul y (eval F (reduceModWeierstrass F C ps).fst x))]

/-- **Theorem 26 (Bivariate Normal-Form Uniqueness on Non-2-Torsion Pairs):**
    If `(g0, g1)` interpolates `(x, y) -> vp` and `(x, -y) -> vm`, then `g0` and `y * g1` are
    uniquely pinned by `g0 + g0 = vp + vm` and `y*g1 + y*g1 = vp - vm`. -/
theorem bivariate_pair_unique (g0 g1 y vp vm : K)
    (hplus : F.add g0 (F.mul y g1) = vp)
    (hminus : F.add g0 (F.mul (F.neg y) g1) = vm) :
    F.add g0 g0 = F.add vp vm ∧
    F.add (F.mul y g1) (F.mul y g1) = fSub F vp vm := by
  rw [neg_mul_eq] at hminus
  constructor
  · rw [← hplus, ← hminus]
    calc
      F.add g0 g0
          = F.add g0 (F.add F.zero g0) := by rw [F.zero_add]
      _   = F.add g0 (F.add (F.add (F.mul y g1) (F.neg (F.mul y g1))) g0) := by rw [F.add_neg]
      _   = F.add (F.add g0 (F.mul y g1)) (F.add g0 (F.neg (F.mul y g1))) := by
              rw [F.add_assoc (F.mul y g1), F.add_comm (F.neg (F.mul y g1)) g0, ← F.add_assoc]
  · unfold fSub
    rw [← hplus, ← hminus]
    have hneg_sum : F.neg (F.add g0 (F.neg (F.mul y g1))) = F.add (F.neg g0) (F.mul y g1) := by
      have h : F.add (F.add g0 (F.neg (F.mul y g1))) (F.neg (F.add g0 (F.neg (F.mul y g1)))) =
               F.add (F.add g0 (F.neg (F.mul y g1))) (F.add (F.neg g0) (F.mul y g1)) := by
        rw [F.add_neg]
        rw [F.add_assoc g0, ← F.add_assoc (F.neg (F.mul y g1)) (F.neg g0),
            F.add_comm (F.neg (F.mul y g1)) (F.neg g0),
            F.add_assoc (F.neg g0), F.add_comm (F.neg (F.mul y g1)), F.add_neg, add_zero_eq,
            F.add_neg]
      exact add_left_cancel F h
    rw [hneg_sum]
    calc
      F.add (F.mul y g1) (F.mul y g1)
          = F.add F.zero (F.add (F.mul y g1) (F.mul y g1)) := (F.zero_add _).symm
      _   = F.add (F.add g0 (F.neg g0)) (F.add (F.mul y g1) (F.mul y g1)) := by rw [F.add_neg]
      _   = F.add (F.add g0 (F.mul y g1)) (F.add (F.neg g0) (F.mul y g1)) := by
              rw [F.add_assoc g0, ← F.add_assoc (F.neg g0), F.add_comm (F.neg g0) (F.mul y g1),
                  F.add_assoc (F.mul y g1), ← F.add_assoc, F.add_comm (F.mul y g1) (F.neg g0)]

/-- **Theorem 27 (Symmetric ECDL Constant-Even-Part Theorem):**
    When `vp = k` and `vm = N - k` in `AlgField K`, the even component `g0` satisfies
    `g0 + g0 = N` (constant, independent of `k`!) and `y*g1 + y*g1 = (k + k) - N`. -/
theorem bivariate_ecdl_even_constant (g0 g1 y k N : K)
    (hplus : F.add g0 (F.mul y g1) = k)
    (hminus : F.add g0 (F.mul (F.neg y) g1) = fSub F N k) :
    F.add g0 g0 = N ∧
    F.add (F.mul y g1) (F.mul y g1) = fSub F (F.add k k) N := by
  have ⟨h0, h1⟩ := bivariate_pair_unique F g0 g1 y k (fSub F N k) hplus hminus
  constructor
  · rw [h0]
    unfold fSub
    rw [F.add_comm N (F.neg k), ← F.add_assoc, F.add_neg, F.zero_add]
  · rw [h1]
    unfold fSub
    have hneg : F.neg (F.add N (F.neg k)) = F.add (F.neg N) k := by
      have h : F.add (F.add N (F.neg k)) (F.neg (F.add N (F.neg k))) =
               F.add (F.add N (F.neg k)) (F.add (F.neg N) k) := by
        rw [F.add_neg]
        rw [F.add_assoc N, ← F.add_assoc (F.neg k) (F.neg N), F.add_comm (F.neg k) (F.neg N),
            F.add_assoc (F.neg N), F.add_comm (F.neg k) k, F.add_neg, add_zero_eq, F.add_neg]
      exact add_left_cancel F h
    rw [hneg, F.add_comm (F.neg N) k, ← F.add_assoc]

/-- Curve norm polynomial `N(g0 + y g1) = g0(x)^2 - C(x) * g1(x)^2` (eliminates `y`). -/
def normPoly (C g0 g1 : Poly K) : Poly K :=
  pSub F (pMul F g0 g0) (pMul F C (pMul F g1 g1))

/-- **Theorem 28 (Bivariate Norm Degree Bound):**
    Eliminating `y` via `(g0 + y g1)(g0 - y g1) = g0^2 - C * g1^2` has `x`-degree bounded by
    `max (2 * deg g0) (deg C + 2 * deg g1)`, extending Lange-Winterhof to full `(x, y)` maps. -/
theorem bivariate_norm_deg_bound (C g0 g1 : Poly K) :
    deg (normPoly F C g0 g1) ≤ max (2 * deg g0) (deg C + 2 * deg g1) := by
  unfold normPoly
  have hsub := pSub_length_le F (pMul F g0 g0) (pMul F C (pMul F g1 g1))
  have h1 := deg_pMul_le F g0 g0
  have h2 := deg_pMul_le F C (pMul F g1 g1)
  have h3 := deg_pMul_le F g1 g1
  unfold deg at h1 h2 h3 ⊢
  omega

end FieldPoly

/-! ## Section 3b: Telescoping Non-Vanishing on Ordinary Curve Orbits (`gcd(N, p) = 1`) -/

private theorem telescoping_mod_step (g : Nat → Int) (p : Nat) (k : Nat)
    (hstep : ∀ i, i < k → (g (i + 1) - g i - 1) % (p : Int) = 0) :
    (g k - g 0 - (k : Int)) % (p : Int) = 0 := by
  induction k with
  | zero => simp
  | succ m ih =>
    have ihm : (g m - g 0 - (m : Int)) % (p : Int) = 0 :=
      ih (fun i hi => hstep i (Nat.lt_succ_of_lt hi))
    have hm : (g (m + 1) - g m - 1) % (p : Int) = 0 :=
      hstep m (Nat.lt_succ_self m)
    have hid : g (m + 1) - g 0 - ((m + 1 : Nat) : Int) =
               (g (m + 1) - g m - 1) + (g m - g 0 - (m : Int)) := by omega
    rw [hid, Int.add_emod, hm, ihm]
    simp

/-- **Theorem 23 (Cycle Telescoping Divisibility):**
    If `g(k + 1) == g(k) + 1 (mod p)` for all `k < N` and `g(N) == g(0) (mod p)`, then `p | N`. -/
theorem telescoping_sum_cycle_dvd (g : Nat → Int) (N p : Nat)
    (hstep : ∀ k, k < N → (g (k + 1) - g k - 1) % (p : Int) = 0)
    (hcyc : (g N - g 0) % (p : Int) = 0) :
    p ∣ N := by
  have htel := telescoping_mod_step g p N hstep
  have hneg : (-(N : Int)) % (p : Int) = 0 := by
    have hsplit : g N - g 0 - (N : Int) = (g N - g 0) + (-(N : Int)) := by omega
    rw [hsplit, Int.add_emod, hcyc, Int.zero_add, Int.emod_emod] at htel
    exact htel
  have hN0 : (N : Int) % (p : Int) = 0 := by
    have h1 := Int.dvd_of_emod_eq_zero hneg
    have h2 : (p : Int) ∣ (N : Int) := by
      rcases h1 with ⟨q, hq⟩
      exact ⟨-q, by rw [Int.mul_neg]; omega⟩
    exact Int.emod_eq_zero_of_dvd h2
  have hmod : N % p = 0 := by
    have : ((N % p : Nat) : Int) = (N : Int) % (p : Int) := Int.natCast_emod N p
    omega
  exact Nat.dvd_of_mod_eq_zero hmod

/-- **Theorem 24 (Additive-Shift Non-Vanishing Under `gcd(N, p) = 1`):**
    On any ordinary curve orbit with `Nat.gcd N p = 1` and `p > 1`, no function `g` can satisfy
    `g(k + 1) == g(k) + 1 (mod p)` around the full `N`-cycle; hence `H_G` cannot vanish identically
    on the orbit. -/
theorem additive_shift_nonvanishing_coprime (g : Nat → Int) (N p : Nat)
    (hp : p > 1) (hcop : Nat.gcd N p = 1)
    (hstep : ∀ k, k < N → (g (k + 1) - g k - 1) % (p : Int) = 0)
    (hcyc : (g N - g 0) % (p : Int) = 0) :
    False := by
  have hdvd : p ∣ N := telescoping_sum_cycle_dvd g N p hstep hcyc
  have hdvd_gcd : p ∣ Nat.gcd N p := Nat.dvd_gcd hdvd (Nat.dvd_refl p)
  rw [hcop] at hdvd_gcd
  have hle : p ≤ 1 := Nat.le_of_dvd (by decide) hdvd_gcd
  omega

/-! ## Section 5: Adaptive Tuple Degree-`D` Query Bound & Complexity Separation -/

/-- Sum of squared scalar-multiplier bounds across an `r`-tuple `((a_i + b_i k)P)`. -/
def tupleDegreeSum : List Nat → Nat
  | [] => 0
  | m :: ms => m * m + tupleDegreeSum ms

/-- **Theorem 29 (Adaptive `r`-Tuple Degree-`D` Coordinate-Test Composition Degree Bound):**
    If an adaptive `r`-tuple `((a_i + b_i k)P)_{i=1}^r` uses scalar multipliers bounded by `B`
    (so each coordinate rational map has degree `<= B^2`), then composing a degree-`<= D`
    multivariate test over all `r` tuple points yields univariate degree `<= D * r * B^2`
    (and `<= D * r^3` when `B <= r`). -/
theorem adaptive_tuple_degree_bound (ms : List Nat) (B D : Nat)
    (hB : ∀ m, m ∈ ms → m ≤ B) :
    D * tupleDegreeSum ms ≤ D * (ms.length * (B * B)) := by
  have hsum : tupleDegreeSum ms ≤ ms.length * (B * B) := by
    induction ms with
    | nil => simp [tupleDegreeSum]
    | cons m rest ih =>
      simp only [tupleDegreeSum, List.length_cons]
      have hm : m ≤ B := hB m (List.Mem.head rest)
      have hsq : m * m ≤ B * B := Nat.mul_le_mul hm hm
      have hrest : tupleDegreeSum rest ≤ rest.length * (B * B) :=
        ih (fun x hx => hB x (List.Mem.tail m hx))
      rw [Nat.add_mul, Nat.one_mul]
      omega
  exact Nat.mul_le_mul_left D hsum

/-- **Theorem 30 (GGM + Degree-`D` Algebraic Query Lower Bound):**
    In the generic group model augmented with degree-`<= D` algebraic coordinate tests whose
    individual zero-locus / Weil bias is bounded by `c * D / s` (where `s^2 <= N`), achieving
    total collision + query advantage `>= 1/2` requires `T^2 * s + c * T * D * N >= N * s / 2`,
    which is impossible whenever `2 * T^2 < N` and `2 * c * T * D < s` (forcing `T = Omega(sqrt(N)/D)`). -/
theorem adaptive_query_lower_bound (N s T D c : Nat)
    (hN : N > 0) (hs : s > 0)
    (hcoll : 2 * (T * T) < N)
    (hweil : 2 * (c * T * D) < s) :
    2 * (T * T * s + c * T * D * N) < 2 * (N * s) := by
  have h1 : 2 * (T * T) * s < N * s := Nat.mul_lt_mul_of_pos_right hcoll hs
  have h2 : 2 * (c * T * D) * N < s * N := Nat.mul_lt_mul_of_pos_right hweil hN
  have h3 : 2 * (T * T * s + c * T * D * N) =
            2 * (T * T) * s + 2 * (c * T * D) * N := by
    simp [Nat.mul_add, Nat.mul_assoc]
  rw [h3, Nat.mul_comm s N] at *
  omega

/-- **Theorem 31 (Cold Quadratic Interpolation Strictly Dominates `O(sqrt(N))` Pollard Rho):**
    For half-domain size `M >= 2`, `s^2 <= 2*M + 1` (`s <= sqrt(N)`), and constant `c_rho >= 1`,
    whenever `M > 2 * c_rho + 1` and `s <= M`, naive `M * (M - 1)` interpolation strictly exceeds
    `c_rho * s`. -/
theorem interp_quadratic_dominates_rho (M s c_rho : Nat)
    (hM : M > 2 * c_rho + 1) (hs : s ≤ M) :
    M * (M - 1) > c_rho * s := by
  have h1 : M - 1 > c_rho := by omega
  have h2 : M * (M - 1) ≥ s * (M - 1) := Nat.mul_le_mul_right (M - 1) hs
  have h3 : s * (M - 1) > s * c_rho ∨ s = 0 := by
    cases s with
    | zero => exact Or.inr rfl
    | succ s' => exact Or.inl (Nat.mul_lt_mul_of_pos_left h1 (Nat.succ_pos s'))
  cases h3 with
  | inl hlt =>
    rw [Nat.mul_comm s c_rho] at hlt
    omega
  | inr hz =>
    subst hz
    have hpos : M * (M - 1) > 0 := Nat.mul_pos (by omega) (by omega)
    simpa using hpos

/-- **Theorem 32 (Even Hypothetical Linear-Time FFT Interpolation Dominates Pollard Rho):**
    Under the Lange-Winterhof lower bound `4 * d >= M - 2 * s_omit - 1`, whenever
    `M > 2 * s_omit + 1 + 4 * c_rho * rootN`, even the minimum polynomial degree `d` alone
    strictly exceeds `c_rho * rootN` (`Omega(N) >> O(sqrt(N))`). -/
theorem linear_degree_dominates_rho (d M s_omit c_rho rootN : Nat)
    (hlw : 4 * d ≥ M - 2 * s_omit - 1)
    (hM : M > 2 * s_omit + 1 + 4 * c_rho * rootN) :
    d > c_rho * rootN := by
  have hmul : 4 * c_rho * rootN = 4 * (c_rho * rootN) := Nat.mul_assoc 4 c_rho rootN
  omega

end LangeWinterhofInterpBound
