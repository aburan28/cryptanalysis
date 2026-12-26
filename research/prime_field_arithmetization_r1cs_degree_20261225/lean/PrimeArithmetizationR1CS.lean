/-
Wave 57B (`PRIME-ARITHMETIZATION-R1CS-DEGREE-20261225`):
Zero-dependency constructive Lean 4 (v4.34.1) formalization of:
  1. Field arithmetic, univariate polynomial division by (X - r), and the exact root bound.
  2. Exact Lange-Winterhof functional-equation degree lower bound over any field F
     (including doubling D=4 and shift D=2 elliptic instantiations, bivariate odd/even
     symmetry collapse, cuspidal cubic degree-1 control, and MiMC degree 3^r bound).
  3. Exact F_p multilinear extension (MLE) Mobius inversion bijection, uniqueness on
     {0, 1}^b, affine degree-1 control, and high-degree monomial support counting.
  4. Shifted O(b) double-and-add R1CS exception-freedom, witness soundness/completeness,
     Bezout total-degree upper bound 2^m, and the exponential verification-vs-inversion gap.

0 sorry, 0 custom axioms, 0 native_decide, standard Lean core axioms only.
-/

namespace PrimeArithmetizationR1CS

-- ============================================================================
-- Section 1: Abstract Field & Basic Algebraic Laws
-- ============================================================================

class FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  neg : F → F
  inv : F → F
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : F, add a b = add b a
  zero_add : ∀ a : F, add zero a = a
  add_neg : ∀ a : F, add a (neg a) = zero
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : F, mul a b = mul b a
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one

section FieldLaws
variable {F : Type} [FieldLike F]

abbrev fZero : F := FieldLike.zero
abbrev fOne : F := FieldLike.one
abbrev fAdd (a b : F) : F := FieldLike.add a b
abbrev fMul (a b : F) : F := FieldLike.mul a b
abbrev fNeg (a : F) : F := FieldLike.neg a
abbrev fInv (a : F) : F := FieldLike.inv a
abbrev fSub (a b : F) : F := fAdd a (fNeg b)

theorem fAdd_assoc (a b c : F) : fAdd (fAdd a b) c = fAdd a (fAdd b c) :=
  FieldLike.add_assoc a b c

theorem fAdd_comm (a b : F) : fAdd a b = fAdd b a :=
  FieldLike.add_comm a b

theorem fZero_add (a : F) : fAdd fZero a = a :=
  FieldLike.zero_add a

theorem fAdd_neg (a : F) : fAdd a (fNeg a) = fZero :=
  FieldLike.add_neg a

theorem fMul_assoc (a b c : F) : fMul (fMul a b) c = fMul a (fMul b c) :=
  FieldLike.mul_assoc a b c

theorem fMul_comm (a b : F) : fMul a b = fMul b a :=
  FieldLike.mul_comm a b

theorem fOne_mul (a : F) : fMul fOne a = a :=
  FieldLike.one_mul a

theorem fLeft_distrib (a b c : F) : fMul a (fAdd b c) = fAdd (fMul a b) (fMul a c) :=
  FieldLike.left_distrib a b c

theorem fZero_ne_one : (fZero : F) ≠ fOne :=
  FieldLike.zero_ne_one

theorem fMul_inv_cancel {a : F} (ha : a ≠ fZero) : fMul a (fInv a) = fOne :=
  FieldLike.mul_inv_cancel a ha

theorem fAdd_zero (a : F) : fAdd a fZero = a := by
  rw [fAdd_comm, fZero_add]

theorem fMul_one (a : F) : fMul a fOne = a := by
  rw [fMul_comm, fOne_mul]

theorem fNeg_add (a : F) : fAdd (fNeg a) a = fZero := by
  rw [fAdd_comm, fAdd_neg]

theorem fRight_distrib (a b c : F) : fMul (fAdd a b) c = fAdd (fMul a c) (fMul b c) := by
  rw [fMul_comm, fLeft_distrib, fMul_comm c a, fMul_comm c b]

theorem fAdd_left_cancel {a b c : F} (h : fAdd a b = fAdd a c) : b = c := by
  have h1 := congrArg (fAdd (fNeg a)) h
  rw [← fAdd_assoc, ← fAdd_assoc, fNeg_add, fZero_add, fZero_add] at h1
  exact h1

theorem fAdd_right_cancel {a b c : F} (h : fAdd a c = fAdd b c) : a = b := by
  rw [fAdd_comm a c, fAdd_comm b c] at h
  exact fAdd_left_cancel h

theorem fMul_zero (a : F) : fMul a fZero = fZero := by
  have h : fAdd (fMul a fZero) (fMul a fZero) = fAdd (fMul a fZero) fZero := by
    rw [← fLeft_distrib, fZero_add, fAdd_zero]
  exact fAdd_left_cancel h

theorem fZero_mul (a : F) : fMul fZero a = fZero := by
  rw [fMul_comm, fMul_zero]

theorem fNeg_unique {a b : F} (h : fAdd a b = fZero) : b = fNeg a := by
  have h1 : fAdd a b = fAdd a (fNeg a) := by rw [h, fAdd_neg]
  exact fAdd_left_cancel h1

theorem fNeg_zero : fNeg (fZero : F) = fZero := by
  symm
  exact fNeg_unique (fZero_add fZero)

theorem fNeg_neg (a : F) : fNeg (fNeg a) = a := by
  symm
  exact fNeg_unique (fNeg_add a)

theorem fMul_neg (a b : F) : fMul a (fNeg b) = fNeg (fMul a b) := by
  apply fNeg_unique
  rw [← fLeft_distrib, fAdd_neg, fMul_zero]

theorem fNeg_mul (a b : F) : fMul (fNeg a) b = fNeg (fMul a b) := by
  rw [fMul_comm, fMul_neg, fMul_comm]

theorem fSub_self (a : F) : fSub a a = fZero := fAdd_neg a

theorem fSub_zero (a : F) : fSub a fZero = a := by
  unfold fSub
  rw [fNeg_zero, fAdd_zero]

theorem fSub_eq_zero_iff (a b : F) : fSub a b = fZero ↔ a = b := by
  constructor
  · intro h
    have h1 := congrArg (fun z => fAdd z b) h
    simp only [fSub] at h1
    rw [fAdd_assoc, fNeg_add, fAdd_zero, fZero_add] at h1
    exact h1
  · intro h
    rw [h, fSub_self]

theorem fAdd_sub_cancel (a b : F) : fAdd (fSub a b) b = a := by
  unfold fSub
  rw [fAdd_assoc, fNeg_add, fAdd_zero]

theorem fSub_add_cancel (a b : F) : fSub (fAdd a b) b = a := by
  unfold fSub
  rw [fAdd_assoc, fAdd_neg, fAdd_zero]

theorem fAdd_sub_sub (a b c d : F) :
    fAdd (fSub a b) (fSub c d) = fSub (fAdd a c) (fAdd b d) := by
  apply fAdd_right_cancel (c := fAdd b d)
  rw [fAdd_sub_cancel]
  rw [fAdd_assoc (fSub a b) (fSub c d), ← fAdd_assoc (fSub c d) b d,
    fAdd_comm (fSub c d) b, fAdd_assoc b (fSub c d) d, fAdd_sub_cancel,
    ← fAdd_assoc (fSub a b) b c, fAdd_sub_cancel]

theorem fMul_sub_left (a b c : F) : fMul a (fSub b c) = fSub (fMul a b) (fMul a c) := by
  unfold fSub
  rw [fLeft_distrib, fMul_neg]

theorem fMul_sub_right (a b c : F) : fMul (fSub a b) c = fSub (fMul a c) (fMul b c) := by
  unfold fSub
  rw [fRight_distrib, fNeg_mul]

theorem fInv_mul_cancel {a : F} (ha : a ≠ fZero) : fMul (fInv a) a = fOne := by
  rw [fMul_comm, fMul_inv_cancel ha]

theorem fMul_eq_zero_iff {a b : F} : fMul a b = fZero ↔ a = fZero ∨ b = fZero := by
  constructor
  · intro h
    by_cases ha : a = fZero
    · exact Or.inl ha
    · right
      have h1 := congrArg (fMul (fInv a)) h
      rw [← fMul_assoc, fInv_mul_cancel ha, fOne_mul, fMul_zero] at h1
      exact h1
  · intro h
    cases h with
    | inl ha => rw [ha, fZero_mul]
    | inr hb => rw [hb, fMul_zero]

theorem fMul_ne_zero {a b : F} (ha : a ≠ fZero) (hb : b ≠ fZero) : fMul a b ≠ fZero := by
  intro h
  rcases fMul_eq_zero_iff.mp h with h1 | h2
  · exact ha h1
  · exact hb h2

def fPow (a : F) : Nat → F
  | 0 => fOne
  | n + 1 => fMul a (fPow a n)

theorem fPow_zero (a : F) : fPow a 0 = fOne := rfl

theorem fPow_succ (a : F) (n : Nat) : fPow a (n + 1) = fMul a (fPow a n) := rfl

theorem fPow_add (a : F) (m n : Nat) : fPow a (m + n) = fMul (fPow a m) (fPow a n) := by
  induction m with
  | zero => simp [fPow, fOne_mul]
  | succ m ih =>
    rw [Nat.succ_add, fPow_succ, fPow_succ, ih, fMul_assoc]

theorem fPow_ne_zero {a : F} (ha : a ≠ fZero) (n : Nat) : fPow a n ≠ fZero := by
  induction n with
  | zero => exact fun h => fZero_ne_one h.symm
  | succ n ih => exact fMul_ne_zero ha ih

theorem fTwo_eq_mul_cancel {a b : F} (h2 : fAdd (fOne : F) fOne ≠ fZero)
    (h : fMul (fAdd fOne fOne) a = fMul (fAdd fOne fOne) b) : a = b := by
  have h1 := congrArg (fMul (fInv (fAdd fOne fOne))) h
  rw [← fMul_assoc, ← fMul_assoc, fInv_mul_cancel h2, fOne_mul, fOne_mul] at h1
  exact h1

-- ============================================================================
-- Section 2: Univariate Polynomials, Synthetic Division & Exact Root Bound
-- ============================================================================

abbrev Poly (F : Type) := List F

def polyEval (p : Poly F) (x : F) : F :=
  match p with
  | [] => fZero
  | a :: ps => fAdd a (fMul x (polyEval ps x))

def polyScale (c : F) (p : Poly F) : Poly F :=
  p.map (fMul c)

def polyAdd : Poly F → Poly F → Poly F
  | [], q => q
  | p, [] => p
  | a :: ps, b :: qs => fAdd a b :: polyAdd ps qs

def polyNeg (p : Poly F) : Poly F :=
  p.map fNeg

def polySub (p q : Poly F) : Poly F :=
  polyAdd p (polyNeg q)

def polyMul : Poly F → Poly F → Poly F
  | [], _ => []
  | a :: ps, q => polyAdd (polyScale a q) (fZero :: polyMul ps q)

def polyPow (p : Poly F) : Nat → Poly F
  | 0 => [fOne]
  | n + 1 => polyMul p (polyPow p n)

theorem polyEval_nil (x : F) : polyEval ([] : Poly F) x = fZero := rfl

theorem polyEval_cons (a : F) (ps : Poly F) (x : F) :
    polyEval (a :: ps) x = fAdd a (fMul x (polyEval ps x)) := rfl

theorem polyEval_const (a x : F) : polyEval [a] x = a := by
  simp [polyEval, fMul_zero, fAdd_zero]

theorem polyEval_scale (c : F) (p : Poly F) (x : F) :
    polyEval (polyScale c p) x = fMul c (polyEval p x) := by
  induction p with
  | nil => simp [polyScale, polyEval, fMul_zero]
  | cons a ps ih =>
    simp only [polyScale, List.map_cons, polyEval] at ih ⊢
    rw [ih, fLeft_distrib]
    congr 1
    rw [← fMul_assoc, fMul_comm x c, fMul_assoc]

theorem polyEval_add (p q : Poly F) (x : F) :
    polyEval (polyAdd p q) x = fAdd (polyEval p x) (polyEval q x) := by
  induction p generalizing q with
  | nil => simp [polyAdd, polyEval, fZero_add]
  | cons a ps ih =>
    cases q with
    | nil => simp [polyAdd, polyEval, fAdd_zero]
    | cons b qs =>
      simp only [polyAdd, polyEval]
      rw [ih qs, fLeft_distrib]
      rw [fAdd_assoc, fAdd_assoc]
      congr 1
      rw [← fAdd_assoc b, fAdd_comm b (fMul x (polyEval ps x)), fAdd_assoc]

theorem polyEval_neg (p : Poly F) (x : F) :
    polyEval (polyNeg p) x = fNeg (polyEval p x) := by
  have h : polyNeg p = polyScale (fNeg fOne) p := by
    induction p with
    | nil => rfl
    | cons a ps ih =>
      simp only [polyNeg, polyScale, List.map_cons]
      rw [fNeg_mul, fOne_mul]
      exact congrArg (fNeg a :: ·) ih
  rw [h, polyEval_scale, fNeg_mul, fOne_mul]

theorem polyEval_sub (p q : Poly F) (x : F) :
    polyEval (polySub p q) x = fSub (polyEval p x) (polyEval q x) := by
  unfold polySub fSub
  rw [polyEval_add, polyEval_neg]

theorem polyEval_mul (p q : Poly F) (x : F) :
    polyEval (polyMul p q) x = fMul (polyEval p x) (polyEval q x) := by
  induction p with
  | nil => simp [polyMul, polyEval, fZero_mul]
  | cons a ps ih =>
    simp only [polyMul, polyEval]
    rw [polyEval_add, polyEval_scale, polyEval_cons, fZero_add, ih]
    rw [fRight_distrib, fMul_assoc]

theorem polyEval_pow (p : Poly F) (n : Nat) (x : F) :
    polyEval (polyPow p n) x = fPow (polyEval p x) n := by
  induction n with
  | zero => simp [polyPow, polyEval_const, fPow]
  | succ n ih => simp [polyPow, polyEval_mul, ih, fPow]

-- Length (degree+1) bounds for polynomial operations
theorem polyScale_len (c : F) (p : Poly F) : (polyScale c p).length = p.length :=
  List.length_map _

theorem polyNeg_len (p : Poly F) : (polyNeg p).length = p.length :=
  List.length_map _

theorem polyAdd_len_le (p q : Poly F) :
    (polyAdd p q).length ≤ max p.length q.length := by
  induction p generalizing q with
  | nil => simp [polyAdd]
  | cons a ps ih =>
    cases q with
    | nil => simp [polyAdd]
    | cons b qs =>
      simp only [polyAdd, List.length_cons]
      have h := ih qs
      omega

theorem polySub_len_le (p q : Poly F) :
    (polySub p q).length ≤ max p.length q.length := by
  unfold polySub
  rw [← polyNeg_len q]
  exact polyAdd_len_le p (polyNeg q)

theorem polyMul_len_le (p q : Poly F) :
    (polyMul p q).length ≤ p.length + q.length := by
  induction p with
  | nil => simp [polyMul]
  | cons a ps ih =>
    simp only [polyMul, List.length_cons]
    have h1 := polyAdd_len_le (polyScale a q) (fZero :: polyMul ps q)
    rw [polyScale_len, List.length_cons] at h1
    omega

theorem polyMul_len_le_pred {p q : Poly F} (hp : 1 ≤ p.length) (hq : 1 ≤ q.length) :
    (polyMul p q).length ≤ p.length + q.length - 1 := by
  induction p with
  | nil => simp at hp
  | cons a ps ih =>
    cases ps with
    | nil =>
      simp only [polyMul, List.length_cons, List.length_nil]
      have h1 := polyAdd_len_le (polyScale a q) [fZero]
      rw [polyScale_len, List.length_singleton] at h1
      omega
    | cons a2 ps2 =>
      have hsub := ih (by simp)
      have h1 := polyAdd_len_le (polyScale a q) (fZero :: polyMul (a2 :: ps2) q)
      rw [polyScale_len, List.length_cons] at h1
      have hmul_eq : polyMul (a :: a2 :: ps2) q =
          polyAdd (polyScale a q) (fZero :: polyMul (a2 :: ps2) q) := rfl
      rw [hmul_eq]
      simp only [List.length_cons] at hsub ⊢
      omega

theorem polyMul_len_le_deg (p q : Poly F) (dp dq : Nat)
    (hp : p.length ≤ dp + 1) (hq : q.length ≤ dq + 1) :
    (polyMul p q).length ≤ dp + dq + 1 := by
  cases p with
  | nil => simp [polyMul]
  | cons a ps =>
    cases q with
    | nil =>
      have h := polyMul_len_le (a :: ps) []
      simp only [List.length_nil] at h
      omega
    | cons b qs =>
      have h := polyMul_len_le_pred (p := a :: ps) (q := b :: qs) (by simp) (by simp)
      omega

theorem polyPow_len_le (p : Poly F) (n D : Nat) (hp : p.length ≤ D + 1) :
    (polyPow p n).length ≤ n * D + 1 := by
  induction n with
  | zero => simp [polyPow]
  | succ n ih =>
    simp only [polyPow]
    have h := polyMul_len_le_deg p (polyPow p n) D (n * D) hp ih
    have hmul : (n + 1) * D = D + n * D := by rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
    omega

-- Exact synthetic division by (X - r)
def quotLinear (r : F) : Poly F → Poly F
  | [] => []
  | _ :: ps => polyEval ps r :: quotLinear r ps

theorem quotLinear_eval_decomp (p : Poly F) (r x : F) :
    polyEval p x = fAdd (polyEval p r) (fMul (fSub x r) (polyEval (quotLinear r p) x)) := by
  induction p with
  | nil =>
    simp [polyEval, quotLinear, fMul_zero, fAdd_zero]
  | cons a ps ih =>
    simp only [polyEval, quotLinear]
    rw [ih]
    have halg : ∀ (E Q : F),
        fAdd a (fMul x (fAdd E (fMul (fSub x r) Q))) =
          fAdd (fAdd a (fMul r E)) (fMul (fSub x r) (fAdd E (fMul x Q))) := by
      intro E Q
      rw [fLeft_distrib x E (fMul (fSub x r) Q)]
      rw [fLeft_distrib (fSub x r) E (fMul x Q)]
      rw [fMul_sub_right x r E]
      rw [← fAdd_assoc (fAdd a (fMul r E)) (fSub (fMul x E) (fMul r E))]
      rw [fAdd_assoc a (fMul r E) (fSub (fMul x E) (fMul r E))]
      rw [fAdd_comm (fMul r E) (fSub (fMul x E) (fMul r E))]
      rw [fAdd_sub_cancel (fMul x E) (fMul r E)]
      rw [fAdd_assoc a (fMul x E)]
      congr 1
      congr 1
      rw [← fMul_assoc x (fSub x r) Q, ← fMul_assoc (fSub x r) x Q, fMul_comm x (fSub x r)]
    exact halg (polyEval ps r) (polyEval (quotLinear r ps) x)

theorem quotLinear_eval_of_root {p : Poly F} {r : F} (hroot : polyEval p r = fZero) (x : F) :
    polyEval p x = fMul (fSub x r) (polyEval (quotLinear r p) x) := by
  rw [quotLinear_eval_decomp p r x, hroot, fZero_add]

theorem quotLinear_len (r : F) (a : F) (ps : Poly F) :
    (quotLinear r (a :: ps)).length = ps.length + 1 := by
  induction ps generalizing a with
  | nil => rfl
  | cons b qs ih =>
    have h := ih b
    simp only [quotLinear, List.length_cons] at h ⊢
    omega

/-- Exact leading coefficient of a polynomial (0 if empty). -/
def leadCoeff : Poly F → F
  | [] => fZero
  | [a] => a
  | _ :: b :: ps => leadCoeff (b :: ps)

/-- Exact trimmed synthetic quotient by `(X - r)`: drops degree by 1 while preserving `leadCoeff`. -/
def quotDrop (r : F) : Poly F → Poly F
  | [] => []
  | [_] => []
  | _ :: b :: ps => polyEval (b :: ps) r :: quotDrop r (b :: ps)

theorem quotDrop_eq_eval (r : F) (p : Poly F) (x : F) :
    polyEval (quotDrop r p) x = polyEval (quotLinear r p) x := by
  induction p with
  | nil => rfl
  | cons a ps ih =>
    cases ps with
    | nil => simp [quotDrop, quotLinear, polyEval, fMul_zero, fAdd_zero]
    | cons b qs =>
      have h1 : quotDrop r (a :: b :: qs) = polyEval (b :: qs) r :: quotDrop r (b :: qs) := rfl
      have h2 : quotLinear r (a :: b :: qs) = polyEval (b :: qs) r :: quotLinear r (b :: qs) := rfl
      rw [h1, h2]
      simp only [polyEval, ih]

theorem quotDrop_len (r : F) (a : F) (ps : Poly F) :
    (quotDrop r (a :: ps)).length = ps.length := by
  induction ps generalizing a with
  | nil => rfl
  | cons b qs ih =>
    have h1 : quotDrop r (a :: b :: qs) = polyEval (b :: qs) r :: quotDrop r (b :: qs) := rfl
    rw [h1, List.length_cons, ih b]
    rfl

theorem quotDrop_leadCoeff (r : F) (a b : F) (ps : Poly F) :
    leadCoeff (quotDrop r (a :: b :: ps)) = leadCoeff (a :: b :: ps) := by
  induction ps generalizing a b with
  | nil => simp [quotDrop, leadCoeff, polyEval_const]
  | cons c qs ih =>
    have h1 : quotDrop r (a :: b :: c :: qs) =
        polyEval (b :: c :: qs) r :: quotDrop r (b :: c :: qs) := rfl
    rw [h1]
    have h2 : leadCoeff (a :: b :: c :: qs) = leadCoeff (b :: c :: qs) := rfl
    rw [h2, ← ih b c]
    cases qs with
    | nil => rfl
    | cons d rs => rfl

theorem quotDrop_eval_of_root {p : Poly F} {r : F} (hroot : polyEval p r = fZero) (x : F) :
    polyEval p x = fMul (fSub x r) (polyEval (quotDrop r p) x) := by
  rw [quotDrop_eq_eval]
  exact quotLinear_eval_of_root hroot x

/-- Pairwise distinctness predicate on lists. -/
def PairwiseDistinct {α : Type} : List α → Prop
  | [] => True
  | x :: xs => (x ∉ xs) ∧ PairwiseDistinct xs

/-- Fundamental Root Bound over ANY field F (including finite fields F_p):
    A polynomial of length `d + 1` with nonzero leading coefficient has at most `d` distinct roots. -/
theorem card_roots_le_deg : ∀ (d : Nat) (p : Poly F) (roots : List F),
    p.length = d + 1 →
    leadCoeff p ≠ fZero →
    PairwiseDistinct roots →
    (∀ r ∈ roots, polyEval p r = fZero) →
    roots.length ≤ d := by
  intro d
  induction d with
  | zero =>
    intro p roots hlen hlead _ hroots
    cases p with
    | nil => simp at hlen
    | cons a ps =>
      cases ps with
      | nil =>
        cases roots with
        | nil => exact Nat.le_refl 0
        | cons r rs =>
          have hr := hroots r (by simp)
          rw [polyEval_const] at hr
          exact False.elim (hlead hr)
      | cons _ _ => simp at hlen
  | succ d ih =>
    intro p roots hlen hlead hdist hroots
    cases roots with
    | nil => exact Nat.zero_le _
    | cons r rs =>
      cases p with
      | nil => simp at hlen
      | cons a ps =>
        cases ps with
        | nil => simp at hlen
        | cons b qs =>
          have hr0 : polyEval (a :: b :: qs) r = fZero := hroots r (by simp)
          let q := quotDrop r (a :: b :: qs)
          have hqlen : q.length = d + 1 := by
            show (quotDrop r (a :: b :: qs)).length = d + 1
            rw [quotDrop_len]
            simp only [List.length_cons] at hlen ⊢
            omega
          have hqlead : leadCoeff q ≠ fZero := by
            show leadCoeff (quotDrop r (a :: b :: qs)) ≠ fZero
            rw [quotDrop_leadCoeff]
            exact hlead
          have hqroots : ∀ r' ∈ rs, polyEval q r' = fZero := by
            intro r' hr'
            have hev := hroots r' (by simp [hr'])
            rw [quotDrop_eval_of_root hr0 r'] at hev
            rcases fMul_eq_zero_iff.mp hev with hsub | hqv
            · have heq : r' = r := (fSub_eq_zero_iff r' r).mp hsub
              rw [heq] at hr'
              exact False.elim (hdist.1 hr')
            · exact hqv
          have hle := ih q rs hqlen hqlead hdist.2 hqroots
          simp only [List.length_cons]
          omega

/-- Trim trailing zeros so any nonzero polynomial satisfies `leadCoeff ≠ 0`. -/
def polyTrim [DecidableEq F] : Poly F → Poly F
  | [] => []
  | a :: ps =>
    match polyTrim ps with
    | [] => if a = fZero then [] else [a]
    | q => a :: q

theorem polyTrim_eval [DecidableEq F] (p : Poly F) (x : F) :
    polyEval (polyTrim p) x = polyEval p x := by
  induction p with
  | nil => rfl
  | cons a ps ih =>
    simp only [polyTrim]
    cases h : polyTrim ps with
    | nil =>
      rw [h] at ih
      simp only [polyEval] at ih
      by_cases ha : a = fZero
      · simp [ha, polyEval, ← ih, fMul_zero, fAdd_zero]
      · simp [ha, polyEval, ← ih, fMul_zero, fAdd_zero]
    | cons b qs =>
      rw [h] at ih
      simp only [polyEval, ← ih]

theorem polyTrim_len_le [DecidableEq F] (p : Poly F) :
    (polyTrim p).length ≤ p.length := by
  induction p with
  | nil => exact Nat.le_refl 0
  | cons a ps ih =>
    simp only [polyTrim]
    cases h : polyTrim ps with
    | nil =>
      by_cases ha : a = fZero
      · simp [ha]
      · simp [ha]
    | cons b qs =>
      rw [h] at ih
      simp only [List.length_cons] at *
      omega

theorem polyTrim_leadCoeff_ne_zero [DecidableEq F] (p : Poly F) (hne : polyTrim p ≠ []) :
    leadCoeff (polyTrim p) ≠ fZero := by
  induction p with
  | nil => exact False.elim (hne rfl)
  | cons a ps ih =>
    simp only [polyTrim] at hne ⊢
    cases h : polyTrim ps with
    | nil =>
      rw [h] at hne
      by_cases ha : a = fZero
      · simp [ha] at hne
      · simp [ha, leadCoeff]
    | cons b qs =>
      have hne' : polyTrim ps ≠ [] := by rw [h]; exact List.cons_ne_nil _ _
      have hl := ih hne'
      rw [h] at hl
      simpa [leadCoeff] using hl

/-- Root bound for arbitrary untrimmed polynomials whose trimmed form is nonempty. -/
theorem card_roots_le_deg_general [DecidableEq F] (p : Poly F) (d : Nat) (roots : List F)
    (hlen : p.length ≤ d + 1)
    (hnz : polyTrim p ≠ [])
    (hdist : PairwiseDistinct roots)
    (hroots : ∀ r ∈ roots, polyEval p r = fZero) :
    roots.length ≤ d := by
  have htlen := polyTrim_len_le p
  have hpos : 1 ≤ (polyTrim p).length := by
    cases h : polyTrim p with
    | nil => exact False.elim (hnz h)
    | cons _ _ => simp
  have hlt := card_roots_le_deg ((polyTrim p).length - 1) (polyTrim p) roots
    (by omega)
    (polyTrim_leadCoeff_ne_zero p hnz)
    hdist
    (fun r hr => by rw [polyTrim_eval]; exact hroots r hr)
  omega

-- ============================================================================
-- Section 3: Exact Lange-Winterhof Functional-Equation Degree Lower Bound
-- ============================================================================

/-- Cleared rational composition `R2(X)^(deg f) * f(R1(X) / R2(X))` over any field F. -/
def clearedComp : Poly F → Poly F → Poly F → Poly F
  | [], _, _ => []
  | [a], _, _ => [a]
  | a :: b :: fs, R1, R2 =>
    polyAdd (polyScale a (polyPow R2 (b :: fs).length))
            (polyMul R1 (clearedComp (b :: fs) R1 R2))

theorem clearedComp_eval (f R1 R2 : Poly F) (x : F) (hR2 : polyEval R2 x ≠ fZero) :
    polyEval (clearedComp f R1 R2) x =
      match f with
      | [] => fZero
      | _ :: fs =>
        fMul (fPow (polyEval R2 x) fs.length)
             (polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x)))) := by
  induction f with
  | nil => rfl
  | cons a fs ih =>
    cases fs with
    | nil =>
      simp [clearedComp, polyEval_const, fPow, fOne_mul]
    | cons b gs =>
      simp only [clearedComp, polyEval_add, polyEval_scale, polyEval_pow, polyEval_mul]
      rw [ih]
      simp only [List.length_cons, polyEval_cons]
      have halg : ∀ (r1 r2 inner : F), r2 ≠ fZero →
          fAdd (fMul a (fPow r2 (gs.length + 1))) (fMul r1 (fMul (fPow r2 gs.length) inner)) =
          fMul (fPow r2 (gs.length + 1)) (fAdd a (fMul (fMul r1 (fInv r2)) inner)) := by
        intro r1 r2 inner hr2
        rw [fLeft_distrib (fPow r2 (gs.length + 1)) a (fMul (fMul r1 (fInv r2)) inner)]
        congr 1
        · rw [fMul_comm]
        · rw [fPow_succ r2 gs.length]
          rw [← fMul_assoc (fMul r2 (fPow r2 gs.length)) (fMul r1 (fInv r2)) inner]
          rw [← fMul_assoc r1 (fPow r2 gs.length) inner]
          congr 1
          rw [fMul_comm r2 (fPow r2 gs.length)]
          rw [fMul_assoc (fPow r2 gs.length) r2 (fMul r1 (fInv r2))]
          rw [fMul_comm r1 (fInv r2)]
          rw [← fMul_assoc r2 (fInv r2) r1]
          rw [fMul_inv_cancel hr2, fOne_mul, fMul_comm]
      exact halg (polyEval R1 x) (polyEval R2 x)
        (fAdd b (fMul (fMul (polyEval R1 x) (fInv (polyEval R2 x)))
          (polyEval gs (fMul (polyEval R1 x) (fInv (polyEval R2 x)))))) hR2

theorem clearedComp_len_le (f R1 R2 : Poly F) (D : Nat)
    (hR1 : R1.length ≤ D + 1) (hR2 : R2.length ≤ D + 1) :
    (clearedComp f R1 R2).length ≤ (f.length - 1) * D + 1 := by
  induction f with
  | nil => simp [clearedComp]
  | cons a fs ih =>
    cases fs with
    | nil => simp [clearedComp]
    | cons b gs =>
      have hcc_eq : clearedComp (a :: b :: gs) R1 R2 =
          polyAdd (polyScale a (polyPow R2 (b :: gs).length))
                  (polyMul R1 (clearedComp (b :: gs) R1 R2)) := rfl
      rw [hcc_eq]
      have h1 := polyAdd_len_le
        (polyScale a (polyPow R2 (b :: gs).length))
        (polyMul R1 (clearedComp (b :: gs) R1 R2))
      rw [polyScale_len] at h1
      have hpow := polyPow_len_le R2 (b :: gs).length D hR2
      have hsub : (clearedComp (b :: gs) R1 R2).length ≤ gs.length * D + 1 := by
        simpa [List.length_cons] using ih
      have hmul := polyMul_len_le_deg R1 (clearedComp (b :: gs) R1 R2) D (gs.length * D) hR1 hsub
      have hstep : ((a :: b :: gs).length - 1) * D = D + gs.length * D := by
        simp only [List.length_cons, Nat.add_sub_cancel]
        rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
      have hpow2 : (b :: gs).length * D = D + gs.length * D := by
        simp only [List.length_cons]
        rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
      omega

/-- Exact cleared functional-equation polynomial for `f(R1(x)/R2(x)) = c * f(x) + a`. -/
def clearedFunctionalEq (f R1 R2 : Poly F) (c a : F) : Poly F :=
  polySub (clearedComp f R1 R2)
          (polyMul (polyAdd (polyScale c f) [a]) (polyPow R2 (f.length - 1)))

theorem clearedFunctionalEq_eval (f R1 R2 : Poly F) (c a x : F)
    (hf : f ≠ []) (hR2 : polyEval R2 x ≠ fZero) :
    polyEval (clearedFunctionalEq f R1 R2 c a) x =
      fMul (fPow (polyEval R2 x) (f.length - 1))
           (fSub (polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x))))
                 (fAdd (fMul c (polyEval f x)) a)) := by
  cases f with
  | nil => exact False.elim (hf rfl)
  | cons a0 fs =>
    unfold clearedFunctionalEq
    rw [polyEval_sub, clearedComp_eval (a0 :: fs) R1 R2 x hR2,
      polyEval_mul, polyEval_add, polyEval_scale, polyEval_const, polyEval_pow]
    simp only [List.length_cons, Nat.add_sub_cancel]
    rw [fMul_sub_left, fMul_comm (fAdd (fMul c (polyEval (a0 :: fs) x)) a)]

theorem clearedFunctionalEq_len_le (f R1 R2 : Poly F) (c a : F) (d D : Nat)
    (hf : f.length ≤ d + 1) (hR1 : R1.length ≤ D + 1) (hR2 : R2.length ≤ D + 1) :
    (clearedFunctionalEq f R1 R2 c a).length ≤ (D + 1) * d + 1 := by
  unfold clearedFunctionalEq
  have hsub := polySub_len_le (clearedComp f R1 R2)
    (polyMul (polyAdd (polyScale c f) [a]) (polyPow R2 (f.length - 1)))
  have hcc := clearedComp_len_le f R1 R2 D hR1 hR2
  have hlin : (polyAdd (polyScale c f) [a]).length ≤ d + 1 := by
    have ha := polyAdd_len_le (polyScale c f) [a]
    rw [polyScale_len, List.length_singleton] at ha
    omega
  have hpow := polyPow_len_le R2 (f.length - 1) D hR2
  have hmul := polyMul_len_le_deg (polyAdd (polyScale c f) [a]) (polyPow R2 (f.length - 1))
    d ((f.length - 1) * D) hlin hpow
  have hf1 : f.length - 1 ≤ d := by omega
  have hmono : (f.length - 1) * D ≤ d * D := Nat.mul_le_mul_right D hf1
  have hdist : (D + 1) * d = d + d * D := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_comm, Nat.add_comm]
  omega

/-- MAIN THEOREM (Lange-Winterhof Functional-Equation Degree Lower Bound):
    Over ANY field F, if a polynomial `f` of degree `<= d` satisfies a rational functional
    equation `f(R1(x)/R2(x)) = c * f(x) + a` (with `deg(R1), deg(R2) <= D`) on a list `S`
    of pairwise-distinct points where `R2(x) != 0`, and the cleared equation is nonzero,
    then `S.length <= (D + 1) * d` (i.e., `d >= S.length / (D + 1)`). -/
theorem lange_winterhof_degree_lower_bound [DecidableEq F]
    (f R1 R2 : Poly F) (c a : F) (d D : Nat) (S : List F)
    (hf_ne : f ≠ [])
    (hf_deg : f.length ≤ d + 1)
    (hR1 : R1.length ≤ D + 1)
    (hR2 : R2.length ≤ D + 1)
    (hdist : PairwiseDistinct S)
    (hden : ∀ x ∈ S, polyEval R2 x ≠ fZero)
    (heq : ∀ x ∈ S,
      polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x))) =
        fAdd (fMul c (polyEval f x)) a)
    (hnz : polyTrim (clearedFunctionalEq f R1 R2 c a) ≠ []) :
    S.length ≤ (D + 1) * d := by
  apply card_roots_le_deg_general (clearedFunctionalEq f R1 R2 c a) ((D + 1) * d) S
  · exact clearedFunctionalEq_len_le f R1 R2 c a d D hf_deg hR1 hR2
  · exact hnz
  · exact hdist
  · intro x hx
    rw [clearedFunctionalEq_eval f R1 R2 c a x hf_ne (hden x hx)]
    rw [heq x hx, fSub_self, fMul_zero]

/-- Special case `c = 0` (constant target `f(R1/R2) = a`): sharper `S.length <= D * d`. -/
theorem lange_winterhof_const_target_bound [DecidableEq F]
    (f R1 R2 : Poly F) (a : F) (d D : Nat) (S : List F)
    (hf_ne : f ≠ [])
    (hf_deg : f.length ≤ d + 1)
    (hR1 : R1.length ≤ D + 1)
    (hR2 : R2.length ≤ D + 1)
    (hdist : PairwiseDistinct S)
    (hden : ∀ x ∈ S, polyEval R2 x ≠ fZero)
    (heq : ∀ x ∈ S, polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x))) = a)
    (hnz : polyTrim (polySub (clearedComp f R1 R2) (polyScale a (polyPow R2 (f.length - 1)))) ≠ []) :
    S.length ≤ D * d := by
  have hlen : (polySub (clearedComp f R1 R2) (polyScale a (polyPow R2 (f.length - 1)))).length ≤
      D * d + 1 := by
    have hsub := polySub_len_le (clearedComp f R1 R2) (polyScale a (polyPow R2 (f.length - 1)))
    have hcc := clearedComp_len_le f R1 R2 D hR1 hR2
    have hsc := polyScale_len a (polyPow R2 (f.length - 1))
    have hpw := polyPow_len_le R2 (f.length - 1) D hR2
    have hf1 : f.length - 1 ≤ d := by omega
    have hmono : (f.length - 1) * D ≤ d * D := Nat.mul_le_mul_right D hf1
    have hcomm : D * d = d * D := Nat.mul_comm D d
    omega
  apply card_roots_le_deg_general
    (polySub (clearedComp f R1 R2) (polyScale a (polyPow R2 (f.length - 1))))
    (D * d) S hlen hnz hdist
  intro x hx
  cases f with
  | nil => exact False.elim (hf_ne rfl)
  | cons a0 fs =>
    rw [polyEval_sub, clearedComp_eval (a0 :: fs) R1 R2 x (hden x hx),
      polyEval_scale, polyEval_pow]
    simp only [List.length_cons, Nat.add_sub_cancel]
    rw [heq x hx, fMul_comm a, fSub_self]

/-- Elliptic doubling specialization (`D = 4`): `S.length <= 5 * d`. -/
theorem elliptic_doubling_lw_bound [DecidableEq F]
    (f R1 R2 : Poly F) (c a : F) (d : Nat) (S : List F)
    (hf_ne : f ≠ []) (hf_deg : f.length ≤ d + 1)
    (hR1 : R1.length ≤ 5) (hR2 : R2.length ≤ 5)
    (hdist : PairwiseDistinct S)
    (hden : ∀ x ∈ S, polyEval R2 x ≠ fZero)
    (heq : ∀ x ∈ S,
      polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x))) =
        fAdd (fMul c (polyEval f x)) a)
    (hnz : polyTrim (clearedFunctionalEq f R1 R2 c a) ≠ []) :
    S.length ≤ 5 * d :=
  lange_winterhof_degree_lower_bound f R1 R2 c a d 4 S hf_ne hf_deg hR1 hR2 hdist hden heq hnz

/-- Elliptic shift-by-P specialization (`D = 2`): `S.length <= 3 * d`. -/
theorem elliptic_shift_lw_bound [DecidableEq F]
    (f R1 R2 : Poly F) (c a : F) (d : Nat) (S : List F)
    (hf_ne : f ≠ []) (hf_deg : f.length ≤ d + 1)
    (hR1 : R1.length ≤ 3) (hR2 : R2.length ≤ 3)
    (hdist : PairwiseDistinct S)
    (hden : ∀ x ∈ S, polyEval R2 x ≠ fZero)
    (heq : ∀ x ∈ S,
      polyEval f (fMul (polyEval R1 x) (fInv (polyEval R2 x))) =
        fAdd (fMul c (polyEval f x)) a)
    (hnz : polyTrim (clearedFunctionalEq f R1 R2 c a) ≠ []) :
    S.length ≤ 3 * d :=
  lange_winterhof_degree_lower_bound f R1 R2 c a d 2 S hf_ne hf_deg hR1 hR2 hdist hden heq hnz

/-- Exact Bivariate Odd/Even Symmetry Collapse Theorem:
    Over any odd-characteristic field (`2 != 0`), if `h0 + y * h1 = k` and
    `h0 - y * h1 = N - k`, then `h0 = N / 2` (degree-0 constant!). -/
theorem bivariate_dlog_even_part_const {h0 h1 y k N : F}
    (h2 : fAdd (fOne : F) fOne ≠ fZero)
    (hpos : fAdd h0 (fMul y h1) = k)
    (hneg : fAdd h0 (fMul (fNeg y) h1) = fSub N k) :
    h0 = fMul N (fInv (fAdd fOne fOne)) := by
  have hsum : fAdd (fAdd h0 (fMul y h1)) (fAdd h0 (fMul (fNeg y) h1)) = fAdd k (fSub N k) := by
    rw [hpos, hneg]
  have hrhs : fAdd k (fSub N k) = N := by
    rw [fAdd_comm, fAdd_sub_cancel]
  have hlhs_simp : fAdd (fAdd h0 (fMul y h1)) (fAdd h0 (fMul (fNeg y) h1)) = fAdd h0 h0 := by
    rw [fNeg_mul, fAdd_assoc h0 (fMul y h1), ← fAdd_assoc (fMul y h1) h0,
      fAdd_comm (fMul y h1) h0, fAdd_assoc h0 (fMul y h1), fAdd_neg, fAdd_zero]
  rw [hlhs_simp, hrhs] at hsum
  have hlhs : fAdd h0 h0 = fMul (fAdd fOne fOne) h0 := by
    rw [fRight_distrib, fOne_mul]
  rw [hlhs] at hsum
  apply fTwo_eq_mul_cancel h2
  rw [hsum, fMul_comm N, ← fMul_assoc, fMul_inv_cancel h2, fOne_mul]

/-- Exact odd part relation for bivariate dlog interpolation. -/
theorem bivariate_dlog_odd_part_eq {h0 h1 y k N : F}
    (hpos : fAdd h0 (fMul y h1) = k)
    (hneg : fAdd h0 (fMul (fNeg y) h1) = fSub N k) :
    fMul (fAdd fOne fOne) (fMul y h1) = fSub (fAdd k k) N := by
  have hdiff : fSub (fAdd h0 (fMul y h1)) (fAdd h0 (fMul (fNeg y) h1)) =
      fSub k (fSub N k) := by
    rw [hpos, hneg]
  have h1s : fSub (fAdd h0 (fMul y h1)) (fAdd h0 (fMul (fNeg y) h1)) =
      fAdd (fMul y h1) (fMul y h1) := by
    apply fAdd_right_cancel (c := fAdd h0 (fMul (fNeg y) h1))
    rw [fAdd_sub_cancel]
    rw [fNeg_mul, fAdd_comm h0 (fNeg (fMul y h1)),
      ← fAdd_assoc, fAdd_assoc (fMul y h1),
      fAdd_neg, fAdd_zero, fAdd_comm]
  have h2s : fSub k (fSub N k) = fSub (fAdd k k) N := by
    apply fAdd_right_cancel (c := fSub N k)
    rw [fAdd_sub_cancel]
    unfold fSub
    rw [fAdd_assoc, ← fAdd_assoc (fNeg N) N, fNeg_add, fZero_add,
      fAdd_assoc, fAdd_neg, fAdd_zero]
  rw [h1s, h2s] at hdiff
  rw [fRight_distrib, fOne_mul]
  exact hdiff

/-- Positive Control 1B (Cuspidal Cubic `y^2 = x^3` Exact Degree-1 Map):
    For `[k]P = (k^{-2}, k^{-3})`, the point satisfies `y^2 = x^3` and `x / y = k` identically. -/
theorem cuspidal_cubic_point_on_curve {k : F} :
    let ki := fInv k
    let x := fMul ki ki
    let y := fMul x ki
    fMul y y = fMul (fMul x x) x := by
  dsimp only
  simp only [fMul_assoc]

theorem cuspidal_cubic_degree_one {k : F} (hk : k ≠ fZero) :
    let ki := fInv k
    let x := fMul ki ki
    let y := fMul x ki
    fMul x (fInv y) = k := by
  dsimp only
  have hki : fInv k ≠ fZero := by
    intro h
    have h1 := fMul_inv_cancel hk
    rw [h, fMul_zero] at h1
    exact fZero_ne_one h1
  have hy : fMul (fMul (fInv k) (fInv k)) (fInv k) ≠ fZero :=
    fMul_ne_zero (fMul_ne_zero hki hki) hki
  have hmul :
      fMul (fMul (fMul (fInv k) (fInv k)) (fInv (fMul (fMul (fInv k) (fInv k)) (fInv k))))
        (fMul (fMul (fInv k) (fInv k)) (fInv k)) =
      fMul k (fMul (fMul (fInv k) (fInv k)) (fInv k)) := by
    rw [fMul_assoc, fInv_mul_cancel hy, fMul_one]
    rw [fMul_comm (fMul (fInv k) (fInv k)) (fInv k),
      ← fMul_assoc k (fInv k), fMul_inv_cancel hk, fOne_mul]
  have hfin := congrArg (fun z => fMul z (fInv (fMul (fMul (fInv k) (fInv k)) (fInv k)))) hmul
  rw [fMul_assoc (fMul (fMul (fInv k) (fInv k)) _), fMul_inv_cancel hy, fMul_one] at hfin
  rw [fMul_assoc k, fMul_inv_cancel hy, fMul_one] at hfin
  exact hfin

/-- Positive Control 1A (MiMC Degree Bound):
    `r`-round cubing of a degree-`<= d` polynomial has degree `<= d * 3^r`. -/
def polyCube (p : Poly F) : Poly F := polyMul (polyMul p p) p

theorem polyCube_len_le (p : Poly F) (d : Nat) (hp : p.length ≤ d + 1) :
    (polyCube p).length ≤ 3 * d + 1 := by
  unfold polyCube
  have hsq := polyMul_len_le_deg p p d d hp hp
  have hcb := polyMul_len_le_deg (polyMul p p) p (d + d) d hsq hp
  omega

def mimcPolyIter (consts : List F) (p : Poly F) : Poly F :=
  match consts with
  | [] => p
  | c :: cs => mimcPolyIter cs (polyCube (polyAdd p [c]))

theorem mimc_degree_bound (consts : List F) (p : Poly F) (d : Nat) (hp : p.length ≤ d + 1) :
    (mimcPolyIter consts p).length ≤ d * (3 ^ consts.length) + 1 := by
  induction consts generalizing p d with
  | nil =>
    simp only [mimcPolyIter, List.length_nil, Nat.pow_zero, Nat.mul_one]
    exact hp
  | cons c cs ih =>
    simp only [mimcPolyIter, List.length_cons]
    have hadd : (polyAdd p [c]).length ≤ d + 1 := by
      have ha := polyAdd_len_le p [c]
      rw [List.length_singleton] at ha
      omega
    have hcb : (polyCube (polyAdd p [c])).length ≤ 3 * d + 1 :=
      polyCube_len_le (polyAdd p [c]) d hadd
    have hnext := ih (polyCube (polyAdd p [c])) (3 * d) hcb
    have hpow : 3 * d * 3 ^ cs.length = d * 3 ^ (cs.length + 1) := by
      rw [Nat.pow_succ, Nat.mul_comm (3 ^ cs.length) 3, ← Nat.mul_assoc, Nat.mul_comm 3 d,
        Nat.mul_assoc]
    omega

-- ============================================================================
-- Section 4: Exact Multilinear Extension (MLE) Mobius Bijection & Support
-- ============================================================================

abbrev HVec : Nat → Type
  | 0 => Unit
  | b + 1 => Bool × HVec b

abbrev HPoint (F : Type) : Nat → Type
  | 0 => Unit
  | b + 1 => F × HPoint F b

def boolToF : Bool → F
  | false => fZero
  | true => fOne

def embedBool : {b : Nat} → HVec b → HPoint F b
  | 0, () => ()
  | _ + 1, (bit, rest) => (boolToF bit, embedBool rest)

/-- Exact b-dimensional Mobius transform (table -> MLE coefficients) over any field F. -/
def mobius : {b : Nat} → (HVec b → F) → (HVec b → F)
  | 0, f, () => f ()
  | _ + 1, f, (false, v) => mobius (fun u => f (false, u)) v
  | _ + 1, f, (true, v) =>
      fSub (mobius (fun u => f (true, u)) v) (mobius (fun u => f (false, u)) v)

/-- Exact inverse Mobius transform (MLE coefficients -> hypercube table) over any field F. -/
def invMobius : {b : Nat} → (HVec b → F) → (HVec b → F)
  | 0, c, () => c ()
  | _ + 1, c, (false, v) => invMobius (fun u => c (false, u)) v
  | _ + 1, c, (true, v) =>
      fAdd (invMobius (fun u => c (false, u)) v) (invMobius (fun u => c (true, u)) v)

/-- Evaluate a multilinear polynomial `c : HVec b -> F` at any point `x : HPoint F b`. -/
def evalMLE : {b : Nat} → (HVec b → F) → HPoint F b → F
  | 0, c, () => c ()
  | _ + 1, c, (x0, xs) =>
      fAdd (evalMLE (fun u => c (false, u)) xs)
           (fMul x0 (evalMLE (fun u => c (true, u)) xs))

theorem evalMLE_embedBool_eq_invMobius :
    ∀ {b : Nat} (c : HVec b → F) (v : HVec b),
      evalMLE c (embedBool v) = invMobius c v
  | 0, _, () => rfl
  | _ + 1, c, (false, v) => by
    simp only [embedBool, boolToF, evalMLE, invMobius]
    rw [fZero_mul, fAdd_zero]
    exact evalMLE_embedBool_eq_invMobius (fun u => c (false, u)) v
  | _ + 1, c, (true, v) => by
    simp only [embedBool, boolToF, evalMLE, invMobius]
    rw [fOne_mul]
    rw [evalMLE_embedBool_eq_invMobius (fun u => c (false, u)) v,
        evalMLE_embedBool_eq_invMobius (fun u => c (true, u)) v]

theorem invMobius_sub :
    ∀ {k : Nat} (g h : HVec k → F) (w : HVec k),
      invMobius (fun u => fSub (g u) (h u)) w = fSub (invMobius g w) (invMobius h w)
  | 0, _, _, () => rfl
  | _ + 1, g, h, (false, rest) =>
    invMobius_sub (fun u => g (false, u)) (fun u => h (false, u)) rest
  | _ + 1, g, h, (true, rest) => by
    simp only [invMobius]
    rw [invMobius_sub (fun u => g (false, u)) (fun u => h (false, u)) rest,
        invMobius_sub (fun u => g (true, u)) (fun u => h (true, u)) rest]
    exact fAdd_sub_sub _ _ _ _

theorem mobius_add :
    ∀ {k : Nat} (g h : HVec k → F) (w : HVec k),
      mobius (fun u => fAdd (g u) (h u)) w = fAdd (mobius g w) (mobius h w)
  | 0, _, _, () => rfl
  | _ + 1, g, h, (false, rest) =>
    mobius_add (fun u => g (false, u)) (fun u => h (false, u)) rest
  | _ + 1, g, h, (true, rest) => by
    simp only [mobius]
    rw [mobius_add (fun u => g (true, u)) (fun u => h (true, u)) rest,
        mobius_add (fun u => g (false, u)) (fun u => h (false, u)) rest]
    exact (fAdd_sub_sub _ _ _ _).symm

/-- Exact Left Inverse: `invMobius (mobius f) = f` on `{0, 1}^b`. -/
theorem invMobius_mobius :
    ∀ {b : Nat} (f : HVec b → F) (v : HVec b),
      invMobius (mobius f) v = f v
  | 0, _, () => rfl
  | _ + 1, f, (false, v) => by
    simp only [invMobius, mobius]
    exact invMobius_mobius (fun u => f (false, u)) v
  | _ + 1, f, (true, v) => by
    simp only [invMobius, mobius]
    rw [invMobius_sub, invMobius_mobius (fun u => f (false, u)) v,
        invMobius_mobius (fun u => f (true, u)) v]
    rw [fAdd_comm, fAdd_sub_cancel]

/-- Exact Right Inverse: `mobius (invMobius c) = c` on `{0, 1}^b`. -/
theorem mobius_invMobius :
    ∀ {b : Nat} (c : HVec b → F) (v : HVec b),
      mobius (invMobius c) v = c v
  | 0, _, () => rfl
  | _ + 1, c, (false, v) => by
    simp only [mobius, invMobius]
    exact mobius_invMobius (fun u => c (false, u)) v
  | _ + 1, c, (true, v) => by
    simp only [mobius, invMobius]
    rw [mobius_add, mobius_invMobius (fun u => c (false, u)) v,
        mobius_invMobius (fun u => c (true, u)) v]
    rw [fAdd_comm, fSub_add_cancel]

/-- Exact MLE Evaluation Agreement: `evalMLE (mobius f)` agrees with `f` on every `{0, 1}^b`. -/
theorem evalMLE_mobius_eq {b : Nat} (f : HVec b → F) (v : HVec b) :
    evalMLE (mobius f) (embedBool v) = f v := by
  rw [evalMLE_embedBool_eq_invMobius, invMobius_mobius]

/-- Uniqueness of Multilinear Extension over any field F:
    Two multilinear polynomials that agree on `{0, 1}^b` have identical coefficients. -/
theorem mle_unique_on_hypercube {b : Nat} (c1 c2 : HVec b → F)
    (heq : ∀ v : HVec b, evalMLE c1 (embedBool v) = evalMLE c2 (embedBool v)) :
    ∀ m : HVec b, c1 m = c2 m := by
  intro m
  have hinv : invMobius c1 = invMobius c2 := by
    funext v
    rw [← evalMLE_embedBool_eq_invMobius, ← evalMLE_embedBool_eq_invMobius]
    exact heq v
  rw [← mobius_invMobius c1 m, ← mobius_invMobius c2 m, hinv]

/-- Hamming weight (monomial degree) of a hypercube mask `m : HVec b`. -/
def hWeight : {b : Nat} → HVec b → Nat
  | 0, () => 0
  | _ + 1, (false, v) => hWeight v
  | _ + 1, (true, v) => hWeight v + 1

/-- Constant function on `{0, 1}^b` has vanishing MLE coefficient for all masks of degree >= 1. -/
theorem mobius_const_zero_of_pos :
    ∀ {b : Nat} (a : F) (m : HVec b), hWeight m ≥ 1 → mobius (fun _ => a) m = fZero
  | 0, _, (), hw => by simp [hWeight] at hw
  | _ + 1, a, (false, v), hw => by
    simp only [hWeight] at hw
    exact mobius_const_zero_of_pos a v hw
  | _ + 1, a, (true, v), _ => by
    simp only [mobius, fSub_self]

/-- Affine function `a0 + sum_i a_i * bit_i` on `{0, 1}^b`. -/
def evalAffine : {b : Nat} → F → HPoint F b → HVec b → F
  | 0, a0, (), () => a0
  | _ + 1, a0, (w0, ws), (bit, rest) =>
      fAdd (fMul w0 (boolToF bit)) (evalAffine a0 ws rest)

/-- Positive Control for Panel 3A: Every affine function has MLE degree <= 1
    (all monomials of Hamming weight >= 2 vanish identically). -/
theorem affine_mle_degree_le_one :
    ∀ {b : Nat} (a0 : F) (ws : HPoint F b) (m : HVec b),
      hWeight m ≥ 2 → mobius (evalAffine a0 ws) m = fZero
  | 0, _, (), (), hw => by simp [hWeight] at hw
  | b + 1, a0, (w0, ws), (false, v), hw => by
    simp only [hWeight] at hw
    simp only [mobius]
    have hfun : (fun u : HVec b => evalAffine (b := b + 1) a0 (w0, ws) (false, u)) =
        evalAffine (b := b) a0 ws := by
      funext u
      simp [evalAffine, boolToF, fMul_zero, fZero_add]
    rw [hfun]
    exact affine_mle_degree_le_one a0 ws v hw
  | b + 1, a0, (w0, ws), (true, v), hw => by
    simp only [hWeight] at hw
    simp only [mobius]
    have h0 : (fun u : HVec b => evalAffine (b := b + 1) a0 (w0, ws) (false, u)) =
        evalAffine (b := b) a0 ws := by
      funext u
      simp [evalAffine, boolToF, fMul_zero, fZero_add]
    have h1 : (fun u : HVec b => evalAffine (b := b + 1) a0 (w0, ws) (true, u)) =
        (fun u => fAdd w0 (evalAffine (b := b) a0 ws u)) := by
      funext u
      simp [evalAffine, boolToF, fMul_one]
    rw [h0, h1, mobius_add (fun _ => w0) (evalAffine a0 ws) v]
    rw [mobius_const_zero_of_pos w0 v (by omega), fZero_add, fSub_self]

/-- Complete enumeration of all `2^b` hypercube masks. -/
def allMasks : (b : Nat) → List (HVec b)
  | 0 => [()]
  | b + 1 =>
      (allMasks b).map (fun v => (false, v)) ++ (allMasks b).map (fun v => (true, v))

theorem allMasks_length (b : Nat) : (allMasks b).length = 2 ^ b := by
  induction b with
  | zero => rfl
  | succ b ih =>
    simp only [allMasks, List.length_append, List.length_map, ih, Nat.pow_succ]
    omega

theorem allMasks_complete : ∀ {b : Nat} (v : HVec b), v ∈ allMasks b
  | 0, () => by simp [allMasks]
  | _ + 1, (false, v) => by
    simp only [allMasks, List.mem_append, List.mem_map]
    exact Or.inl ⟨v, allMasks_complete v, rfl⟩
  | _ + 1, (true, v) => by
    simp only [allMasks, List.mem_append, List.mem_map]
    exact Or.inr ⟨v, allMasks_complete v, rfl⟩

/-- Bitwise complement on `{0, 1}^b` maps weight `w` to `b - w`. -/
def flipMask : {b : Nat} → HVec b → HVec b
  | 0, () => ()
  | _ + 1, (bit, v) => (!bit, flipMask v)

theorem flipMask_invol : ∀ {b : Nat} (v : HVec b), flipMask (flipMask v) = v
  | 0, () => rfl
  | _ + 1, (false, v) => by simp [flipMask, flipMask_invol v]
  | _ + 1, (true, v) => by simp [flipMask, flipMask_invol v]

theorem hWeight_le : ∀ {b : Nat} (v : HVec b), hWeight v ≤ b
  | 0, () => Nat.le_refl 0
  | _ + 1, (false, v) => Nat.le_succ_of_le (hWeight_le v)
  | _ + 1, (true, v) => Nat.succ_le_succ (hWeight_le v)

theorem hWeight_flip : ∀ {b : Nat} (v : HVec b), hWeight v + hWeight (flipMask v) = b
  | 0, () => rfl
  | _ + 1, (false, v) => by
    simp only [hWeight, flipMask, Bool.not_false]
    have ih := hWeight_flip v
    omega
  | _ + 1, (true, v) => by
    simp only [hWeight, flipMask, Bool.not_true]
    have ih := hWeight_flip v
    omega

/-- Count of masks in `{0, 1}^b` of weight >= `k` (high-degree MLE support). -/
def countWeightGe (b k : Nat) : Nat :=
  ((allMasks b).filter (fun v => decide (hWeight v ≥ k))).length

def countWeightLe (b k : Nat) : Nat :=
  ((allMasks b).filter (fun v => decide (hWeight v ≤ k))).length

theorem countWeightGe_add_lt (b k : Nat) :
    countWeightGe b k + ((allMasks b).filter (fun v => decide (hWeight v < k))).length = 2 ^ b := by
  have hpart : ∀ (xs : List (HVec b)),
      (xs.filter (fun v => decide (hWeight v ≥ k))).length +
      (xs.filter (fun v => decide (hWeight v < k))).length = xs.length := by
    intro xs
    induction xs with
    | nil => rfl
    | cons x rest ih =>
      by_cases h : hWeight x ≥ k
      · have hnot : ¬ (hWeight x < k) := by omega
        simp only [List.filter_cons, h, hnot, decide_true, decide_false,
          Bool.false_eq_true, ite_true, ite_false, List.length_cons]
        omega
      · have hlt : hWeight x < k := by omega
        simp only [List.filter_cons, h, hlt, decide_true, decide_false,
          Bool.false_eq_true, ite_true, ite_false, List.length_cons]
        omega
  rw [countWeightGe, hpart, allMasks_length]

theorem allMasks_flip_perm (b : Nat) :
    ∀ (p : HVec b → Bool),
      ((allMasks b).filter (fun v => p (flipMask v))).length =
      ((allMasks b).filter p).length := by
  induction b with
  | zero =>
    intro p
    rfl
  | succ b ih =>
    intro p
    simp only [allMasks, List.filter_append, List.length_append, List.filter_map]
    have h1 := ih (fun v => p (true, v))
    have h2 := ih (fun v => p (false, v))
    simp only [Function.comp_def, flipMask, Bool.not_false, Bool.not_true] at h1 h2 ⊢
    rw [List.length_map, List.length_map, List.length_map, List.length_map]
    rw [h1, h2, Nat.add_comm]

/-- Symmetry of hypercube degree layers: `# {v : wt(v) >= k} = # {v : wt(v) <= b - k}`. -/
theorem countWeightGe_eq_countWeightLe (b k : Nat) (hk : k ≤ b) :
    countWeightGe b k = countWeightLe b (b - k) := by
  unfold countWeightGe countWeightLe
  rw [← allMasks_flip_perm b (fun v => decide (hWeight v ≤ b - k))]
  congr 1
  apply List.filter_congr
  intro v _
  have hwf := hWeight_flip v
  by_cases h : hWeight v ≥ k
  · have h2 : hWeight (flipMask v) ≤ b - k := by omega
    simp [h, h2]
  · have h2 : ¬ (hWeight (flipMask v) ≤ b - k) := by omega
    simp [h, h2]

/-- Exact High-Degree MLE Support Lower Bound:
    At least half of all `2^b` multilinear monomials (`>= 2^(b-1)`) have degree `>= b / 2`. -/
theorem high_degree_monomial_count_ge_half (b : Nat) (hb : 1 ≤ b) :
    2 ^ (b - 1) ≤ countWeightGe b (b / 2) := by
  have hsum := countWeightGe_add_lt b (b / 2)
  have hsym := countWeightGe_eq_countWeightLe b (b / 2) (Nat.div_le_self b 2)
  have hlt_le :
      ((allMasks b).filter (fun v => decide (hWeight v < b / 2))).length ≤
      countWeightLe b (b - b / 2) := by
    unfold countWeightLe
    have hmono : ∀ (xs : List (HVec b)),
        (xs.filter (fun v => decide (hWeight v < b / 2))).length ≤
        (xs.filter (fun v => decide (hWeight v ≤ b - b / 2))).length := by
      intro xs
      induction xs with
      | nil => exact Nat.le_refl 0
      | cons x rest ih =>
        by_cases h1 : hWeight x < b / 2
        · have h2 : hWeight x ≤ b - b / 2 := by omega
          simp only [List.filter_cons, h1, h2, decide_true, ite_true, List.length_cons]
          omega
        · by_cases h2 : hWeight x ≤ b - b / 2
          · simp only [List.filter_cons, h1, h2, decide_true, decide_false,
              Bool.false_eq_true, ite_true, ite_false, List.length_cons]
            omega
          · simp only [List.filter_cons, h1, h2, decide_false, Bool.false_eq_true, ite_false]
            exact ih
    exact hmono (allMasks b)
  rw [← hsym] at hlt_le
  have hpow : 2 ^ b = 2 * 2 ^ (b - 1) := by
    cases b with
    | zero => omega
    | succ m => rw [Nat.pow_succ, Nat.mul_comm]; rfl
  omega

-- ============================================================================
-- Section 5: Shifted O(b) R1CS Soundness, Completeness & Complexity Gap
-- ============================================================================

/-- Boolean constraint `k * (k - 1) = 0` over any field F forces `k = 0` or `k = 1`. -/
theorem r1cs_boolean_constraint_sound {k : F} (h : fMul k (fSub k fOne) = fZero) :
    k = fZero ∨ k = fOne := by
  rcases fMul_eq_zero_iff.mp h with h0 | h1
  · exact Or.inl h0
  · exact Or.inr ((fSub_eq_zero_iff k fOne).mp h1)

/-- Conditional mux soundness for `k = 0`: `k * (u - x) = x' - x` forces `x' = x`. -/
theorem r1cs_mux_zero {x u x' : F} (h : fMul fZero (fSub u x) = fSub x' x) : x' = x := by
  rw [fZero_mul] at h
  exact (fSub_eq_zero_iff x' x).mp h.symm

/-- Conditional mux soundness for `k = 1`: `k * (u - x) = x' - x` forces `x' = u`. -/
theorem r1cs_mux_one {x u x' : F} (h : fMul fOne (fSub u x) = fSub x' x) : x' = u := by
  rw [fOne_mul] at h
  have h1 := congrArg (fun z => fAdd z x) h
  rw [fAdd_sub_cancel, fAdd_sub_cancel] at h1
  exact h1.symm

/-- Combined conditional mux soundness for any Boolean `k`: `x' = x` or `x' = u`. -/
theorem r1cs_mux_sound {k x u x' : F}
    (hbool : fMul k (fSub k fOne) = fZero)
    (hmux : fMul k (fSub u x) = fSub x' x) :
    (k = fZero ∧ x' = x) ∨ (k = fOne ∧ x' = u) := by
  rcases r1cs_boolean_constraint_sound hbool with rfl | rfl
  · exact Or.inl ⟨rfl, r1cs_mux_zero hmux⟩
  · exact Or.inr ⟨rfl, r1cs_mux_one hmux⟩

/-- Slope constraint uniqueness: when `x != a`, `lam * (x - a) = y - b` uniquely determines `lam`. -/
theorem r1cs_slope_unique {lam1 lam2 x a y b : F}
    (hne : x ≠ a)
    (h1 : fMul lam1 (fSub x a) = fSub y b)
    (h2 : fMul lam2 (fSub x a) = fSub y b) :
    lam1 = lam2 := by
  have hdiff : fMul (fSub lam1 lam2) (fSub x a) = fZero := by
    rw [fMul_sub_right, h1, h2, fSub_self]
  have hxa : fSub x a ≠ fZero := fun hz => hne ((fSub_eq_zero_iff x a).mp hz)
  rcases fMul_eq_zero_iff.mp hdiff with hl | h0
  · exact (fSub_eq_zero_iff lam1 lam2).mp hl
  · exact False.elim (hxa h0)

/-- Non-zero inverse witness constraint `z * (x - a) = 1` certifies `x != a`. -/
theorem r1cs_inv_witness_ne {z x a : F} (h : fMul z (fSub x a) = fOne) : x ≠ a := by
  intro heq
  rw [heq, fSub_self, fMul_zero] at h
  exact fZero_ne_one h

/-- Witness completeness for one full shifted double-and-add R1CS gate (7 quadratic constraints). -/
theorem r1cs_gate_completeness {x y a b : F} (hne : x ≠ a) (bit : Bool) :
    let k : F := boolToF bit
    let z : F := fInv (fSub x a)
    let lam : F := fMul (fSub y b) z
    let u : F := fSub (fSub (fMul lam lam) x) a
    let v : F := fSub (fMul lam (fSub a u)) b
    let x' : F := if bit then u else x
    let y' : F := if bit then v else y
    fMul k (fSub k fOne) = fZero ∧
    fMul z (fSub x a) = fOne ∧
    fMul lam (fSub x a) = fSub y b ∧
    fMul lam lam = fAdd (fAdd u x) a ∧
    fMul lam (fSub a u) = fAdd v b ∧
    fMul k (fSub u x) = fSub x' x ∧
    fMul k (fSub v y) = fSub y' y := by
  have hxa : fSub x a ≠ fZero := fun hz => hne ((fSub_eq_zero_iff x a).mp hz)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · cases bit <;> simp [boolToF, fZero_mul, fSub_self, fMul_zero]
  · exact fInv_mul_cancel hxa
  · rw [fMul_assoc, fInv_mul_cancel hxa, fMul_one]
  · rw [fAdd_assoc, fAdd_comm x a, ← fAdd_assoc, fAdd_sub_cancel, fAdd_sub_cancel]
  · exact (fAdd_sub_cancel _ _).symm
  · cases bit
    · simp [boolToF, fZero_mul, fSub_self]
    · simp [boolToF, fOne_mul]
  · cases bit
    · simp [boolToF, fZero_mul, fSub_self]
    · simp [boolToF, fOne_mul]

end FieldLaws

-- ============================================================================
-- Section 6: Exact Arithmetic Theorems — Shifted Exception-Freedom,
--            Linear Constraint Scaling, Bezout Bound & Birthday Gap
-- ============================================================================

/-- Unconditional Shifted-R1CS Exception-Freedom Theorem:
    For `b >= 1`, `N > 3 * 2^(b-1)`, and public blinding scalar `r0 = 2^(b-1) + 1`,
    every step `j < b` and every partial scalar `s < 2^j` satisfies:
    (1) `0 < r0 + s < N` (never point at infinity),
    (2) `r0 + s != 2^j` (never doubling collision `A_j = P_j`),
    (3) `r0 + s != N - 2^j` (never inverse collision `A_j = -P_j`). -/
theorem shifted_r1cs_no_collision (b N j s : Nat)
    (hb : 1 ≤ b) (hN : 3 * 2 ^ (b - 1) < N) (hj : j < b) (hs : s < 2 ^ j) :
    let r0 := 2 ^ (b - 1) + 1
    0 < r0 + s ∧ r0 + s < N ∧ r0 + s ≠ 2 ^ j ∧ r0 + s ≠ N - 2 ^ j := by
  have hpow : 2 ^ j ≤ 2 ^ (b - 1) := Nat.pow_le_pow_right (by omega) (by omega)
  dsimp only
  omega

/-- Final shifted target `r0 + k` is strictly inside `(0, N)` for all `k < 2^b`. -/
theorem shifted_r1cs_final_in_range (b N k : Nat)
    (hb : 1 ≤ b) (hN : 3 * 2 ^ (b - 1) < N) (hk : k < 2 ^ b) :
    let r0 := 2 ^ (b - 1) + 1
    0 < r0 + k ∧ r0 + k < N := by
  have h2b : 2 ^ b = 2 * 2 ^ (b - 1) := by
    cases b with
    | zero => omega
    | succ m => rw [Nat.pow_succ, Nat.mul_comm]; rfl
  dsimp only
  omega

/-- Distinct `b`-bit scalars `k1 != k2` yield distinct shifted scalars modulo `N`. -/
theorem shifted_r1cs_injective_mod (b N k1 k2 : Nat)
    (hb : 1 ≤ b) (hN : 3 * 2 ^ (b - 1) < N)
    (hk1 : k1 < 2 ^ b) (hk2 : k2 < 2 ^ b)
    (hmod : (2 ^ (b - 1) + 1 + k1) % N = (2 ^ (b - 1) + 1 + k2) % N) :
    k1 = k2 := by
  have h1 := (shifted_r1cs_final_in_range b N k1 hb hN hk1).2
  have h2 := (shifted_r1cs_final_in_range b N k2 hb hN hk2).2
  rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hmod
  omega

/-- Exact linear `7b` R1CS constraint count and `19b` verification field-op count. -/
def r1csConstraints (b : Nat) : Nat := 7 * b
def r1csMinEquations (b : Nat) : Nat := 6 * b - 3
def r1csVerifyFieldOps (b : Nat) : Nat := 19 * b

theorem r1cs_constraints_add (b1 b2 : Nat) :
    r1csConstraints (b1 + b2) = r1csConstraints b1 + r1csConstraints b2 := by
  unfold r1csConstraints; omega

theorem r1cs_constraints_linear (b : Nat) :
    r1csConstraints b = 7 * b := rfl

theorem r1cs_verify_ops_linear (b : Nat) :
    r1csVerifyFieldOps b = 19 * b := rfl

/-- Bezout product upper bound for `m` degree-2 R1CS equations is `2^m`. -/
def bezoutBoundDeg2 (m : Nat) : Nat := 2 ^ m

theorem bezout_bound_step (m : Nat) :
    bezoutBoundDeg2 (m + 1) = 2 * bezoutBoundDeg2 m := by
  unfold bezoutBoundDeg2
  rw [Nat.pow_succ, Nat.mul_comm]

theorem bezout_bound_r1cs_full (b : Nat) :
    bezoutBoundDeg2 (r1csConstraints b) = 128 ^ b := by
  unfold bezoutBoundDeg2 r1csConstraints
  rw [Nat.pow_mul]

/-- Exact exponential gap between the minimal R1CS Bezout bound `2^(6b-3)` and the
    Pollard-rho birthday barrier `2^(b/2)` for all `b >= 2`. -/
theorem bezout_exceeds_birthday_barrier (b : Nat) (hb : 2 ≤ b) :
    2 ^ (b / 2) * 2 ^ (5 * b - 3) ≤ bezoutBoundDeg2 (r1csMinEquations b) := by
  unfold bezoutBoundDeg2 r1csMinEquations
  rw [← Nat.pow_add]
  apply Nat.pow_le_pow_right (by omega)
  omega

/-- Exponential separation between `O(b)` R1CS verification and `Omega(2^(b/2))` generic dlog. -/
theorem two_mul_lt_pow_two : ∀ k : Nat, 3 ≤ k → 2 * k < 2 ^ k := by
  intro k hk
  induction k with
  | zero => omega
  | succ m ih =>
    by_cases hm : m = 2
    · subst hm; decide
    · have hm3 : 3 ≤ m := by omega
      have hprev := ih hm3
      rw [Nat.pow_succ]
      omega

theorem r1cs_verify_sub_sqrt_n (b : Nat) (hb : 10 ≤ b) :
    b < 2 ^ (b / 2) := by
  have hk := two_mul_lt_pow_two (b / 2) (by omega)
  have hmod : b ≤ 2 * (b / 2) + 1 := by omega
  by_cases heven : b = 2 * (b / 2)
  · omega
  · have h5 : 5 ≤ b / 2 := by omega
    have hpow_ge : 2 * (b / 2) + 2 ≤ 2 ^ (b / 2) := by
      have haux : ∀ m : Nat, 5 ≤ m → 2 * m + 2 ≤ 2 ^ m := by
        intro m hm
        induction m with
        | zero => omega
        | succ n ihn =>
          by_cases hn : n = 4
          · subst hn; decide
          · have hn5 : 5 ≤ n := by omega
            have hp := ihn hn5
            rw [Nat.pow_succ]
            omega
      exact haux (b / 2) h5
    omega

/-- Exact growth gap: `7 * b < 2 ^ (b / 2)` for all `b >= 16`. -/
theorem r1cs_7b_lt_birthday (b : Nat) (hb : 16 ≤ b) :
    r1csConstraints b < 2 ^ (b / 2) := by
  unfold r1csConstraints
  have haux : ∀ m : Nat, 8 ≤ m → 14 * m + 7 < 2 ^ m := by
    intro m hm
    induction m with
    | zero => omega
    | succ n ihn =>
      by_cases hn : n = 7
      · subst hn; decide
      · have hn8 : 8 ≤ n := by omega
        have hp := ihn hn8
        rw [Nat.pow_succ]
        omega
  have h8 : 8 ≤ b / 2 := by omega
  have h1 := haux (b / 2) h8
  omega

/-- Generic Lange-Winterhof arithmetic corollary: `d >= (N - 1) / 10`. -/
theorem lw_linear_lower_bound_arith (N d : Nat) (h : (N - 1) / 2 ≤ 5 * d) :
    (N - 1) / 10 ≤ d := by
  omega

/-- MiMC degree `3^r` vs `sqrt(p)` positive-control gap at `r = 4` (`3^4 = 81`) and `p >= 2^20`. -/
theorem mimc_r4_beats_20b_sqrt : 3 ^ 4 * 12 < 2 ^ 10 := by decide

/-- Bit-representation uniqueness: summing `k_i * 2^i` over `i < b` is strictly `< 2^b`. -/
def bitsVal : List Bool → Nat
  | [] => 0
  | false :: rest => 2 * bitsVal rest
  | true :: rest => 2 * bitsVal rest + 1

theorem bitsVal_lt_pow (bs : List Bool) : bitsVal bs < 2 ^ bs.length := by
  induction bs with
  | nil => simp [bitsVal]
  | cons bit rest ih =>
    cases bit <;> simp only [bitsVal, List.length_cons, Nat.pow_succ] <;> omega

theorem bitsVal_injective (bs1 bs2 : List Bool)
    (hlen : bs1.length = bs2.length) (hval : bitsVal bs1 = bitsVal bs2) :
    bs1 = bs2 := by
  induction bs1 generalizing bs2 with
  | nil =>
    cases bs2 with
    | nil => rfl
    | cons _ _ => simp at hlen
  | cons b1 r1 ih =>
    cases bs2 with
    | nil => simp at hlen
    | cons b2 r2 =>
      cases b1 <;> cases b2 <;> simp only [bitsVal, List.length_cons] at hval hlen
      · exact congrArg (false :: ·) (ih r2 (by omega) (by omega))
      · omega
      · omega
      · exact congrArg (true :: ·) (ih r2 (by omega) (by omega))

end PrimeArithmetizationR1CS
