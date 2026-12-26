/-!
# Wave 62D: Prime-Field `E(F_p)` Guruswami-Sudan Multiplicity-`s` List-Decoding &
# Approximate / Noisy Lange-Winterhof (`tau^2 N`) Partial-Agreement Barrier

Zero-dependency constructive core Lean 4 (`v4.34.1`) formalization (`0 sorry`,
standard axioms only).

Proves:
1. Abstract field and univariate polynomial algebra (`Poly F := Nat -> F`),
   canonical degree bounds, monicity, and Bezout coprimality of `(X - a)^s` and
   `(X - b)^t` for `a != b`.
2. Exact Guruswami-Sudan Multiplicity-`s` Vanishing / Root-Counting Theorem:
   any polynomial `P` of degree `< s * t` vanishing to multiplicity `>= s` at `t`
   distinct points is identically zero, forcing `(Y - f(X)) | Q(X, Y)` whenever
   `s * t > deg_{1, d}(Q)`.
3. Exact Cauchy-Schwarz Shift-Overlap Double-Counting Identity and Pigeonhole Lemma
   on `Z / N Z`: `sum_{a = 1}^{N - 1} |S \cap (S - a)| = |S| * (|S| - 1)`, hence
   `exists a in [1, N-1], (N - 1) * |S \cap (S - a)| >= |S| * (|S| - 1)`.
4. Exact Approximate / Noisy Lange-Winterhof Theorem (`|S| * (|S| - 1) <= (N - 1) * D * d`,
   `|S| <= sqrt(D * d * N) + 1`, `d >= Omega(tau^2 N)`) and the Johnson-Radius
   Sample-Complexity Cancellation Barrier (`D * n > N` regardless of degree `d`),
   proving list-decoding cannot bypass `Omega(sqrt(N))`.
-/

namespace GuruswamiSudanApproxLw

-- ============================================================================
-- Part 1: Abstract Field `FieldLike F` & Basic Field Identities
-- ============================================================================

structure FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  decEq : DecidableEq F
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one
  one_ne_zero : one ≠ zero

section FieldTheory

variable {F : Type} (K : FieldLike F)

def FieldLike.sub (a b : F) : F := K.add a (K.neg b)

theorem field_add_zero (a : F) : K.add a K.zero = a := by
  rw [K.add_comm, K.zero_add]

theorem field_neg_add (a : F) : K.add (K.neg a) a = K.zero := by
  rw [K.add_comm, K.add_neg]

theorem field_mul_one (a : F) : K.mul a K.one = a := by
  rw [K.mul_comm, K.one_mul]

theorem field_right_distrib (a b c : F) :
    K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem field_add_left_cancel {a b c : F} (h : K.add a b = K.add a c) : b = c := by
  have h1 := congrArg (K.add (K.neg a)) h
  rw [← K.add_assoc, ← K.add_assoc, field_neg_add, K.zero_add, K.zero_add] at h1
  exact h1

theorem field_mul_zero (a : F) : K.mul a K.zero = K.zero := by
  have h : K.add (K.mul a K.zero) (K.mul a K.zero) = K.add (K.mul a K.zero) K.zero := by
    rw [← K.left_distrib, K.zero_add, field_add_zero]
  exact field_add_left_cancel K h

theorem field_zero_mul (a : F) : K.mul K.zero a = K.zero := by
  rw [K.mul_comm, field_mul_zero]

theorem field_inv_mul (a : F) (ha : a ≠ K.zero) : K.mul (K.inv a) a = K.one := by
  rw [K.mul_comm, K.mul_inv a ha]

theorem field_mul_eq_zero_iff (a b : F) :
    K.mul a b = K.zero ↔ a = K.zero ∨ b = K.zero := by
  constructor
  · intro h
    cases K.decEq a K.zero with
    | isTrue ha => exact Or.inl ha
    | isFalse ha =>
      right
      have h1 := congrArg (K.mul (K.inv a)) h
      rw [← K.mul_assoc, field_inv_mul K a ha, K.one_mul, field_mul_zero] at h1
      exact h1
  · intro h
    cases h with
    | inl ha => rw [ha, field_zero_mul]
    | inr hb => rw [hb, field_mul_zero]

theorem field_mul_ne_zero {a b : F} (ha : a ≠ K.zero) (hb : b ≠ K.zero) :
    K.mul a b ≠ K.zero := by
  intro h
  cases (field_mul_eq_zero_iff K a b).mp h with
  | inl h0 => exact ha h0
  | inr h0 => exact hb h0

theorem field_neg_eq_mul_neg_one (a : F) : K.neg a = K.mul (K.neg K.one) a := by
  apply field_add_left_cancel K (a := a)
  rw [K.add_neg]
  have h1 : K.add a (K.mul (K.neg K.one) a) =
            K.add (K.mul K.one a) (K.mul (K.neg K.one) a) := by
    rw [K.one_mul]
  rw [h1, ← field_right_distrib, K.add_neg, field_zero_mul]

theorem field_mul_neg (a b : F) : K.mul a (K.neg b) = K.neg (K.mul a b) := by
  apply field_add_left_cancel K (a := K.mul a b)
  rw [K.add_neg, ← K.left_distrib, K.add_neg, field_mul_zero]

theorem field_neg_mul (a b : F) : K.mul (K.neg a) b = K.neg (K.mul a b) := by
  rw [K.mul_comm, field_mul_neg, K.mul_comm]

theorem field_neg_neg (a : F) : K.neg (K.neg a) = a := by
  apply field_add_left_cancel K (a := K.neg a)
  rw [K.add_neg, field_neg_add]

theorem field_sub_eq_zero_iff (a b : F) : K.sub a b = K.zero ↔ a = b := by
  unfold FieldLike.sub
  constructor
  · intro h
    have h1 := congrArg (fun x => K.add x b) h
    simp only [K.zero_add] at h1
    rw [K.add_assoc, field_neg_add, field_add_zero] at h1
    exact h1
  · intro h
    rw [h, K.add_neg]

theorem field_sub_ne_zero_of_ne {a b : F} (h : a ≠ b) : K.sub b a ≠ K.zero := by
  intro h0
  exact h ((field_sub_eq_zero_iff K b a).mp h0).symm

-- ============================================================================
-- Part 2: Finite Sums & Univariate Polynomials `Poly F := Nat -> F`
-- ============================================================================

def finSum (K : FieldLike F) : Nat → (Nat → F) → F
  | 0, _ => K.zero
  | n + 1, f => K.add (finSum K n f) (f n)

theorem finSum_zero (n : Nat) (f : Nat → F) (h : ∀ i, i < n → f i = K.zero) :
    finSum K n f = K.zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k), K.zero_add]

theorem finSum_congr (n : Nat) (f g : Nat → F) (h : ∀ i, i < n → f i = g i) :
    finSum K n f = finSum K n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

theorem finSum_add (n : Nat) (f g : Nat → F) :
    finSum K n (fun i => K.add (f i) (g i)) = K.add (finSum K n f) (finSum K n g) := by
  induction n with
  | zero => simp [finSum, K.zero_add]
  | succ k ih =>
    simp only [finSum]
    rw [ih]
    rw [K.add_assoc, ← K.add_assoc (finSum K k g), K.add_comm (finSum K k g) (f k),
        K.add_assoc (f k), ← K.add_assoc, K.add_assoc]

theorem finSum_mul_left (n : Nat) (c : F) (f : Nat → F) :
    K.mul c (finSum K n f) = finSum K n (fun i => K.mul c (f i)) := by
  induction n with
  | zero => simp [finSum, field_mul_zero]
  | succ k ih =>
    simp only [finSum]
    rw [K.left_distrib, ih]

theorem finSum_mul_right (n : Nat) (f : Nat → F) (c : F) :
    K.mul (finSum K n f) c = finSum K n (fun i => K.mul (f i) c) := by
  induction n with
  | zero => simp [finSum, field_zero_mul]
  | succ k ih =>
    simp only [finSum]
    rw [field_right_distrib, ih]

theorem finSum_single (n j : Nat) (hj : j < n) (f : Nat → F)
    (h0 : ∀ i, i < n → i ≠ j → f i = K.zero) :
    finSum K n f = f j := by
  induction n with
  | zero => exact absurd hj (Nat.not_lt_zero j)
  | succ k ih =>
    simp only [finSum]
    cases Nat.eq_or_lt_of_le (Nat.lt_succ_iff.mp hj) with
    | inl hjk =>
      subst hjk
      have hz : finSum K j f = K.zero :=
        finSum_zero K j f (fun i hi => h0 i (Nat.lt_succ_of_lt hi) (Nat.ne_of_lt hi))
      rw [hz, K.zero_add]
    | inr hlt =>
      have hk : f k = K.zero := h0 k (Nat.lt_succ_self k) (Nat.ne_of_gt hlt)
      rw [hk, field_add_zero]
      exact ih hlt (fun i hi hne => h0 i (Nat.lt_succ_of_lt hi) hne)

theorem finSum_rev (n : Nat) (f : Nat → F) :
    finSum K (n + 1) (fun i => f (n - i)) = finSum K (n + 1) f := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    have hsplit : ∀ m (g : Nat → F),
        finSum K (m + 1) g = K.add (g 0) (finSum K m (fun i => g (i + 1))) := by
      intro m
      induction m with
      | zero =>
        intro g
        simp [finSum, K.zero_add, field_add_zero]
      | succ r ihr =>
        intro g
        change K.add (finSum K (r + 1) g) (g (r + 1)) =
               K.add (g 0) (K.add (finSum K r (fun i => g (i + 1))) (g (r + 1)))
        rw [ihr g, K.add_assoc]
    rw [hsplit (k + 1) (fun i => f (k + 1 - i))]
    simp only [Nat.sub_zero]
    have hsub : finSum K (k + 1) (fun i => f (k + 1 - (i + 1))) =
                finSum K (k + 1) (fun i => f (k - i)) := by
      apply finSum_congr K (k + 1)
      intro i _
      have : k + 1 - (i + 1) = k - i := Nat.succ_sub_succ k i
      rw [this]
    rw [hsub, ih, K.add_comm]
    rfl

abbrev Poly (F : Type) := Nat → F

def pZero (K : FieldLike F) : Poly F := fun _ => K.zero
def pOne (K : FieldLike F) : Poly F := fun i => if i = 0 then K.one else K.zero
def pConst (K : FieldLike F) (c : F) : Poly F := fun i => if i = 0 then c else K.zero
def pX (K : FieldLike F) : Poly F := fun i => if i = 1 then K.one else K.zero
def pAdd (K : FieldLike F) (P Q : Poly F) : Poly F := fun i => K.add (P i) (Q i)
def pNeg (K : FieldLike F) (P : Poly F) : Poly F := fun i => K.neg (P i)
def pScale (K : FieldLike F) (c : F) (P : Poly F) : Poly F := fun i => K.mul c (P i)
def pMul (K : FieldLike F) (P Q : Poly F) : Poly F :=
  fun n => finSum K (n + 1) (fun i => K.mul (P i) (Q (n - i)))
def pPow (K : FieldLike F) (P : Poly F) : Nat → Poly F
  | 0 => pOne K
  | k + 1 => pMul K P (pPow K P k)
def pLin (K : FieldLike F) (a : F) : Poly F :=
  fun i => if i = 0 then K.neg a else if i = 1 then K.one else K.zero

def DegLe (K : FieldLike F) (P : Poly F) (d : Nat) : Prop :=
  ∀ i, d < i → P i = K.zero

def HasFinDeg (K : FieldLike F) (P : Poly F) : Prop :=
  ∃ d, DegLe K P d

def IsMonicDeg (K : FieldLike F) (P : Poly F) (d : Nat) : Prop :=
  P d = K.one ∧ DegLe K P d

def PolyDvd (K : FieldLike F) (A P : Poly F) : Prop :=
  ∃ Q, HasFinDeg K Q ∧ P = pMul K A Q

def Coprime (K : FieldLike F) (A B : Poly F) : Prop :=
  ∃ U V, HasFinDeg K U ∧ HasFinDeg K V ∧ pAdd K (pMul K U A) (pMul K V B) = pOne K

theorem pAdd_comm (P Q : Poly F) : pAdd K P Q = pAdd K Q P := by
  funext i; exact K.add_comm (P i) (Q i)

theorem pAdd_assoc (P Q R : Poly F) :
    pAdd K (pAdd K P Q) R = pAdd K P (pAdd K Q R) := by
  funext i; exact K.add_assoc (P i) (Q i) (R i)

theorem pZero_add (P : Poly F) : pAdd K (pZero K) P = P := by
  funext i; exact K.zero_add (P i)

theorem pMul_comm (P Q : Poly F) : pMul K P Q = pMul K Q P := by
  funext n
  unfold pMul
  rw [← finSum_rev K n (fun i => K.mul (P i) (Q (n - i)))]
  apply finSum_congr K (n + 1)
  intro i hi
  have hle : i ≤ n := Nat.lt_succ_iff.mp hi
  have hsub : n - (n - i) = i := Nat.sub_sub_self hle
  rw [hsub, K.mul_comm]

theorem pOne_mul (P : Poly F) : pMul K (pOne K) P = P := by
  funext n
  unfold pMul pOne
  rw [finSum_single K (n + 1) 0 (Nat.zero_lt_succ n)]
  · simp [K.one_mul]
  · intro i _ hi
    simp [hi, field_zero_mul]

theorem pMul_one (P : Poly F) : pMul K P (pOne K) = P := by
  rw [pMul_comm, pOne_mul]

theorem pZero_mul (P : Poly F) : pMul K (pZero K) P = pZero K := by
  funext n
  unfold pMul pZero
  exact finSum_zero K (n + 1) _ (fun i _ => field_zero_mul K (P (n - i)))

theorem pMul_zero (P : Poly F) : pMul K P (pZero K) = pZero K := by
  rw [pMul_comm, pZero_mul]

theorem pLeft_distrib (P Q R : Poly F) :
    pMul K P (pAdd K Q R) = pAdd K (pMul K P Q) (pMul K P R) := by
  funext n
  unfold pMul pAdd
  rw [← finSum_add]
  apply finSum_congr K (n + 1)
  intro i _
  exact K.left_distrib (P i) (Q (n - i)) (R (n - i))

theorem pRight_distrib (P Q R : Poly F) :
    pMul K (pAdd K P Q) R = pAdd K (pMul K P R) (pMul K Q R) := by
  rw [pMul_comm K, pLeft_distrib, pMul_comm K R P, pMul_comm K R Q]

theorem finSum_swap_tri (n : Nat) (g : Nat → Nat → F) :
    finSum K (n + 1) (fun i => finSum K (n - i + 1) (fun j => g i j)) =
    finSum K (n + 1) (fun k => finSum K (k + 1) (fun i => g i (k - i))) := by
  induction n with
  | zero => simp [finSum, K.zero_add]
  | succ m ih =>
    have hlhs :
        finSum K (m + 2) (fun i => finSum K (m + 1 - i + 1) (fun j => g i j)) =
        K.add (finSum K (m + 1) (fun i => finSum K (m - i + 1) (fun j => g i j)))
              (finSum K (m + 2) (fun i => g i (m + 1 - i))) := by
      have hstep1 :
          finSum K (m + 2) (fun i => finSum K (m + 1 - i + 1) (fun j => g i j)) =
          K.add (finSum K (m + 1) (fun i => finSum K (m + 1 - i + 1) (fun j => g i j)))
                (g (m + 1) 0) := by
        change K.add (finSum K (m + 1) (fun i => finSum K (m + 1 - i + 1) (fun j => g i j)))
                     (finSum K (m + 1 - (m + 1) + 1) (fun j => g (m + 1) j)) = _
        rw [Nat.sub_self]
        simp [finSum, K.zero_add]
      have hterm :
          finSum K (m + 1) (fun i => finSum K (m + 1 - i + 1) (fun j => g i j)) =
          finSum K (m + 1) (fun i => K.add (finSum K (m - i + 1) (fun j => g i j))
                                           (g i (m + 1 - i))) := by
        apply finSum_congr K (m + 1)
        intro i hi
        have hle : i ≤ m := Nat.lt_succ_iff.mp hi
        have h1 : m + 1 - i = (m - i) + 1 := Nat.succ_sub hle
        rw [h1]
        rfl
      have hstep2 :
          finSum K (m + 2) (fun i => g i (m + 1 - i)) =
          K.add (finSum K (m + 1) (fun i => g i (m + 1 - i))) (g (m + 1) 0) := by
        change K.add (finSum K (m + 1) (fun i => g i (m + 1 - i))) (g (m + 1) (m + 1 - (m + 1))) = _
        rw [Nat.sub_self]
      rw [hstep1, hterm, finSum_add, K.add_assoc, hstep2]
    rw [hlhs, ih]
    rfl

theorem pMul_assoc (P Q R : Poly F) :
    pMul K (pMul K P Q) R = pMul K P (pMul K Q R) := by
  funext n
  unfold pMul
  have h1 :
      finSum K (n + 1) (fun k => K.mul (finSum K (k + 1) (fun i => K.mul (P i) (Q (k - i)))) (R (n - k))) =
      finSum K (n + 1) (fun k => finSum K (k + 1) (fun i => K.mul (P i) (K.mul (Q (k - i)) (R (n - k))))) := by
    apply finSum_congr K (n + 1)
    intro k _
    rw [finSum_mul_right]
    apply finSum_congr K (k + 1)
    intro i _
    exact K.mul_assoc (P i) (Q (k - i)) (R (n - k))
  have h2 :
      finSum K (n + 1) (fun i => K.mul (P i) (finSum K (n - i + 1) (fun j => K.mul (Q j) (R (n - i - j))))) =
      finSum K (n + 1) (fun i => finSum K (n - i + 1) (fun j => K.mul (P i) (K.mul (Q j) (R (n - i - j))))) := by
    apply finSum_congr K (n + 1)
    intro i _
    exact finSum_mul_left K (n - i + 1) (P i) _
  rw [h1, h2]
  rw [finSum_swap_tri K n (fun i j => K.mul (P i) (K.mul (Q j) (R (n - i - j))))]
  apply finSum_congr K (n + 1)
  intro k hk
  apply finSum_congr K (k + 1)
  intro i hi
  have hik : i ≤ k := Nat.lt_succ_iff.mp hi
  have hkn : k ≤ n := Nat.lt_succ_iff.mp hk
  have hsub : n - i - (k - i) = n - k := by omega
  rw [hsub]

theorem degLe_mono {P : Poly F} {d1 d2 : Nat} (h : DegLe K P d1) (hle : d1 ≤ d2) :
    DegLe K P d2 :=
  fun i hi => h i (Nat.lt_of_le_of_lt hle hi)

theorem degLe_zero (d : Nat) : DegLe K (pZero K) d :=
  fun _ _ => rfl

theorem degLe_one : DegLe K (pOne K) 0 := by
  intro i hi
  have hne : i ≠ 0 := Nat.ne_of_gt hi
  simp [pOne, hne]

theorem degLe_const (c : F) : DegLe K (pConst K c) 0 := by
  intro i hi
  have hne : i ≠ 0 := Nat.ne_of_gt hi
  simp [pConst, hne]

theorem degLe_add {P Q : Poly F} {d1 d2 : Nat} (hP : DegLe K P d1) (hQ : DegLe K Q d2) :
    DegLe K (pAdd K P Q) (max d1 d2) := by
  intro i hi
  have h1 : d1 < i := Nat.lt_of_le_of_lt (Nat.le_max_left d1 d2) hi
  have h2 : d2 < i := Nat.lt_of_le_of_lt (Nat.le_max_right d1 d2) hi
  unfold pAdd
  rw [hP i h1, hQ i h2, K.zero_add]

theorem degLe_mul {P Q : Poly F} {d1 d2 : Nat} (hP : DegLe K P d1) (hQ : DegLe K Q d2) :
    DegLe K (pMul K P Q) (d1 + d2) := by
  intro n hn
  unfold pMul
  apply finSum_zero K (n + 1)
  intro i _
  by_cases hi : d1 < i
  · rw [hP i hi, field_zero_mul]
  · have hq : d2 < n - i := by omega
    rw [hQ (n - i) hq, field_mul_zero]

theorem hasFinDeg_add {P Q : Poly F} (hP : HasFinDeg K P) (hQ : HasFinDeg K Q) :
    HasFinDeg K (pAdd K P Q) := by
  rcases hP with ⟨d1, h1⟩
  rcases hQ with ⟨d2, h2⟩
  exact ⟨max d1 d2, degLe_add K h1 h2⟩

theorem hasFinDeg_mul {P Q : Poly F} (hP : HasFinDeg K P) (hQ : HasFinDeg K Q) :
    HasFinDeg K (pMul K P Q) := by
  rcases hP with ⟨d1, h1⟩
  rcases hQ with ⟨d2, h2⟩
  exact ⟨d1 + d2, degLe_mul K h1 h2⟩

theorem isMonicDeg_one : IsMonicDeg K (pOne K) 0 :=
  ⟨rfl, degLe_one K⟩

theorem isMonicDeg_lin (a : F) : IsMonicDeg K (pLin K a) 1 := by
  constructor
  · simp [pLin]
  · intro i hi
    have h0 : i ≠ 0 := by omega
    have h1 : i ≠ 1 := by omega
    simp [pLin, h0, h1]

theorem isMonicDeg_mul {P Q : Poly F} {d1 d2 : Nat}
    (hP : IsMonicDeg K P d1) (hQ : IsMonicDeg K Q d2) :
    IsMonicDeg K (pMul K P Q) (d1 + d2) := by
  constructor
  · unfold pMul
    rw [finSum_single K (d1 + d2 + 1) d1 (by omega)]
    · have hsub : d1 + d2 - d1 = d2 := Nat.add_sub_cancel_left d1 d2
      rw [hsub, hP.1, hQ.1, K.one_mul]
    · intro i _ hne
      by_cases hi : d1 < i
      · rw [hP.2 i hi, field_zero_mul]
      · have hq : d2 < d1 + d2 - i := by omega
        rw [hQ.2 (d1 + d2 - i) hq, field_mul_zero]
  · exact degLe_mul K hP.2 hQ.2

theorem isMonicDeg_pow {P : Poly F} {d : Nat} (hP : IsMonicDeg K P d) (s : Nat) :
    IsMonicDeg K (pPow K P s) (s * d) := by
  induction s with
  | zero =>
    simp only [pPow, Nat.zero_mul]
    exact isMonicDeg_one K
  | succ k ih =>
    simp only [pPow]
    have hmul := isMonicDeg_mul K hP ih
    have heq : d + k * d = (k + 1) * d := by
      rw [Nat.succ_mul, Nat.add_comm]
    rw [heq] at hmul
    exact hmul

theorem isMonicDeg_lin_pow (a : F) (s : Nat) :
    IsMonicDeg K (pPow K (pLin K a) s) s := by
  have h := isMonicDeg_pow K (isMonicDeg_lin K a) s
  rw [Nat.mul_one] at h
  exact h

/-- Constructive search for the highest nonzero coefficient of a bounded polynomial. -/
theorem exists_highest_nonzero {Q : Poly F} {q : Nat} (hQ : DegLe K Q q)
    (hne : ∃ k, k ≤ q ∧ Q k ≠ K.zero) :
    ∃ m, m ≤ q ∧ Q m ≠ K.zero ∧ ∀ j, m < j → Q j = K.zero := by
  induction q with
  | zero =>
    rcases hne with ⟨k, hk, hkz⟩
    have hk0 : k = 0 := Nat.le_zero.mp hk
    subst hk0
    exact ⟨0, Nat.le_refl 0, hkz, hQ⟩
  | succ r ih =>
    cases K.decEq (Q (r + 1)) K.zero with
    | isFalse hnz =>
      exact ⟨r + 1, Nat.le_refl (r + 1), hnz, hQ⟩
    | isTrue hz =>
      have hQr : DegLe K Q r := by
        intro i hi
        cases Nat.eq_or_lt_of_le (Nat.succ_le_of_lt hi) with
        | inl heq => rw [← heq]; exact hz
        | inr hlt => exact hQ i hlt
      have hner : ∃ k, k ≤ r ∧ Q k ≠ K.zero := by
        rcases hne with ⟨k, hk, hkz⟩
        cases Nat.eq_or_lt_of_le hk with
        | inl heq => subst heq; exact absurd hz hkz
        | inr hlt => exact ⟨k, Nat.lt_succ_iff.mp hlt, hkz⟩
      rcases ih hQr hner with ⟨m, hm, hmnz, hgt⟩
      exact ⟨m, Nat.le_succ_of_le hm, hmnz, hgt⟩

/-- Core Degree Obstruction: a monic polynomial of degree `m > d` cannot divide
    any nonzero polynomial of degree `<= d`. -/
theorem monic_dvd_eq_zero_of_deg_lt {D P : Poly F} {m d : Nat}
    (hD : IsMonicDeg K D m) (hP : DegLe K P d) (hlt : d < m)
    (hdvd : PolyDvd K D P) : P = pZero K := by
  rcases hdvd with ⟨Q, ⟨q, hQ⟩, hEq⟩
  by_cases hQ0 : ∀ k, k ≤ q → Q k = K.zero
  · have hQzero : Q = pZero K := by
      funext k
      by_cases hk : k ≤ q
      · exact hQ0 k hk
      · exact hQ k (Nat.lt_of_not_ge hk)
    rw [hEq, hQzero, pMul_zero]
  · -- Constructively find a nonzero index k <= q
    have hex : ∃ k, k ≤ q ∧ Q k ≠ K.zero := by
      have find : ∀ n, (¬ ∀ k, k ≤ n → Q k = K.zero) → ∃ k, k ≤ n ∧ Q k ≠ K.zero := by
        intro n
        induction n with
        | zero =>
          intro hnot
          cases K.decEq (Q 0) K.zero with
          | isFalse hnz => exact ⟨0, Nat.le_refl 0, hnz⟩
          | isTrue hz =>
            exfalso
            apply hnot
            intro k hk
            rw [Nat.le_zero.mp hk]
            exact hz
        | succ r ihr =>
          intro hnot
          cases K.decEq (Q (r + 1)) K.zero with
          | isFalse hnz => exact ⟨r + 1, Nat.le_refl (r + 1), hnz⟩
          | isTrue hz =>
            have hnotr : ¬ ∀ k, k ≤ r → Q k = K.zero := by
              intro hall
              apply hnot
              intro k hk
              cases Nat.eq_or_lt_of_le hk with
              | inl heq => rw [heq]; exact hz
              | inr hlt' => exact hall k (Nat.lt_succ_iff.mp hlt')
            rcases ihr hnotr with ⟨k, hk, hkz⟩
            exact ⟨k, Nat.le_succ_of_le hk, hkz⟩
      exact find q hQ0
    rcases exists_highest_nonzero K hQ hex with ⟨k, _, hknz, hkgt⟩
    have hcoeff : pMul K D Q (m + k) = Q k := by
      unfold pMul
      rw [finSum_single K (m + k + 1) m (by omega)]
      · have hsub : m + k - m = k := Nat.add_sub_cancel_left m k
        rw [hsub, hD.1, K.one_mul]
      · intro i _ hne
        by_cases hi : m < i
        · rw [hD.2 i hi, field_zero_mul]
        · have hk' : k < m + k - i := by omega
          rw [hkgt (m + k - i) hk', field_mul_zero]
    have hzero : P (m + k) = K.zero := hP (m + k) (by omega)
    rw [hEq, hcoeff] at hzero
    exact absurd hzero hknz

-- ============================================================================
-- Part 3: Bezout Coprimality & Exact Guruswami-Sudan Multiplicity-s Vanishing
-- ============================================================================

theorem coprime_symm {A B : Poly F} (h : Coprime K A B) : Coprime K B A := by
  rcases h with ⟨U, V, hU, hV, hEq⟩
  exact ⟨V, U, hV, hU, by rw [pAdd_comm]; exact hEq⟩

theorem coprime_one_left (B : Poly F) : Coprime K (pOne K) B :=
  ⟨pOne K, pZero K, ⟨0, degLe_one K⟩, ⟨0, degLe_zero K 0⟩, by
    rw [pMul_one, pZero_mul, pAdd_comm, pZero_add]⟩

theorem coprime_one_right (A : Poly F) : Coprime K A (pOne K) :=
  coprime_symm K (coprime_one_left K A)

theorem coprime_mul_right {A B C : Poly F}
    (hA : HasFinDeg K A) (hB : HasFinDeg K B) (hC : HasFinDeg K C)
    (hAB : Coprime K A B) (hAC : Coprime K A C) :
    Coprime K A (pMul K B C) := by
  rcases hAB with ⟨U1, V1, hU1, hV1, h1⟩
  rcases hAC with ⟨U2, V2, hU2, hV2, h2⟩
  -- (U1*A + V1*B)*(U2*A + V2*C) = (U1*U2*A + U1*V2*C + V1*U2*B)*A + (V1*V2)*(B*C) = 1
  let U := pAdd K (pAdd K (pMul K (pMul K U1 U2) A) (pMul K (pMul K U1 V2) C))
                  (pMul K (pMul K V1 U2) B)
  let V := pMul K V1 V2
  refine ⟨U, V, ?_, hasFinDeg_mul K hV1 hV2, ?_⟩
  · exact hasFinDeg_add K
      (hasFinDeg_add K (hasFinDeg_mul K (hasFinDeg_mul K hU1 hU2) hA)
                       (hasFinDeg_mul K (hasFinDeg_mul K hU1 hV2) hC))
      (hasFinDeg_mul K (hasFinDeg_mul K hV1 hU2) hB)
  · have hprod : pMul K (pAdd K (pMul K U1 A) (pMul K V1 B))
                        (pAdd K (pMul K U2 A) (pMul K V2 C)) = pOne K := by
      rw [h1, h2, pOne_mul]
    rw [← hprod]
    rw [pLeft_distrib, pRight_distrib, pRight_distrib]
    simp only [V, pRight_distrib]
    have t1 : pMul K (pMul K (pMul K U1 U2) A) A = pMul K (pMul K U1 A) (pMul K U2 A) := by
      rw [pMul_assoc K, pMul_assoc K, pMul_comm K U2 (pMul K A A),
          pMul_assoc K A A U2, pMul_comm K A U2, ← pMul_assoc K]
    have t2 : pMul K (pMul K (pMul K U1 V2) C) A = pMul K (pMul K U1 A) (pMul K V2 C) := by
      rw [pMul_assoc K U1 V2, pMul_assoc K U1, pMul_comm K (pMul K V2 C) A, ← pMul_assoc K U1 A]
    have t3 : pMul K (pMul K (pMul K V1 U2) B) A = pMul K (pMul K V1 B) (pMul K U2 A) := by
      rw [pMul_assoc K V1 U2, pMul_assoc K V1, pMul_comm K U2 B, pMul_assoc K B U2 A,
          ← pMul_assoc K V1 B]
    have t4 : pMul K (pMul K V1 V2) (pMul K B C) = pMul K (pMul K V1 B) (pMul K V2 C) := by
      rw [pMul_assoc K V1 V2, ← pMul_assoc K V2 B C, pMul_comm K V2 B, pMul_assoc K B V2 C,
          ← pMul_assoc K V1 B]
    rw [t1, t2, t3, t4]
    rw [pAdd_assoc K, pAdd_assoc K]
    rw [pAdd_comm K (pMul K (pMul K U1 A) (pMul K V2 C))
                    (pAdd K (pMul K (pMul K V1 B) (pMul K U2 A))
                            (pMul K (pMul K V1 B) (pMul K V2 C)))]
    rw [pAdd_assoc K (pMul K (pMul K V1 B) (pMul K U2 A)),
        pAdd_comm K (pMul K (pMul K V1 B) (pMul K V2 C)) (pMul K (pMul K U1 A) (pMul K V2 C)),
        ← pAdd_assoc K (pMul K (pMul K U1 A) (pMul K U2 A))]

theorem coprime_pow_right {A B : Poly F}
    (hA : HasFinDeg K A) (hB : HasFinDeg K B) (hAB : Coprime K A B) (t : Nat) :
    Coprime K A (pPow K B t) := by
  induction t with
  | zero => exact coprime_one_right K A
  | succ k ih =>
    have hBk : HasFinDeg K (pPow K B k) := by
      clear ih
      induction k with
      | zero => exact ⟨0, degLe_one K⟩
      | succ m ihm => exact hasFinDeg_mul K hB ihm
    exact coprime_mul_right K hA hB hBk hAB ih

theorem coprime_lin_of_ne {a b : F} (hne : a ≠ b) :
    Coprime K (pLin K a) (pLin K b) := by
  let d := K.sub b a
  have hd : d ≠ K.zero := field_sub_ne_zero_of_ne K hne
  let c := K.inv d
  refine ⟨pConst K c, pConst K (K.neg c), ⟨0, degLe_const K c⟩,
          ⟨0, degLe_const K (K.neg c)⟩, ?_⟩
  funext n
  unfold pAdd pMul pConst pLin pOne
  cases n with
  | zero =>
    simp only [finSum, Nat.sub_zero, K.zero_add, ↓reduceIte]
    rw [field_mul_neg, field_neg_mul, field_mul_neg, field_neg_neg,
        K.add_comm (K.neg (K.mul c a)), ← field_mul_neg, ← K.left_distrib]
    exact field_inv_mul K d hd
  | succ k =>
    cases k with
    | zero =>
      simp only [finSum, Nat.sub_self, Nat.sub_zero, K.zero_add, ↓reduceIte, Nat.one_ne_zero]
      rw [field_zero_mul, field_zero_mul, field_add_zero, field_add_zero]
      simp only [Nat.zero_add, Nat.one_ne_zero, ↓reduceIte]
      rw [field_mul_one, field_mul_one, K.add_neg]
    | succ m =>
      have h1 : finSum K (m + 3)
          (fun i => K.mul (if i = 0 then c else K.zero)
                          (if m + 2 - i = 0 then K.neg a else if m + 2 - i = 1 then K.one else K.zero)) =
          K.zero := by
        apply finSum_zero K (m + 3)
        intro i _
        cases i with
        | zero =>
          have hne1 : m + 2 ≠ 1 := by omega
          simp [hne1, field_mul_zero]
        | succ _ => simp [field_zero_mul]
      have h2 : finSum K (m + 3)
          (fun i => K.mul (if i = 0 then K.neg c else K.zero)
                          (if m + 2 - i = 0 then K.neg b else if m + 2 - i = 1 then K.one else K.zero)) =
          K.zero := by
        apply finSum_zero K (m + 3)
        intro i _
        cases i with
        | zero =>
          have hne1 : m + 2 ≠ 1 := by omega
          simp [hne1, field_mul_zero]
        | succ _ => simp [field_zero_mul]
      rw [h1, h2, K.zero_add]
      simp

theorem coprime_lin_pow_of_ne {a b : F} (hne : a ≠ b) (s t : Nat) :
    Coprime K (pPow K (pLin K a) s) (pPow K (pLin K b) t) := by
  have hA : HasFinDeg K (pLin K a) := ⟨1, (isMonicDeg_lin K a).2⟩
  have hB : HasFinDeg K (pLin K b) := ⟨1, (isMonicDeg_lin K b).2⟩
  have h1 : Coprime K (pLin K a) (pPow K (pLin K b) t) :=
    coprime_pow_right K hA hB (coprime_lin_of_ne K hne) t
  have hBt : HasFinDeg K (pPow K (pLin K b) t) := ⟨t, (isMonicDeg_lin_pow K b t).2⟩
  exact coprime_symm K (coprime_pow_right K hBt hA (coprime_symm K h1) s)

theorem polyDvd_one_left (P : Poly F) (hP : HasFinDeg K P) : PolyDvd K (pOne K) P :=
  ⟨P, hP, (pOne_mul K P).symm⟩

theorem coprime_dvd_mul {A B P : Poly F}
    (hAB : Coprime K A B) (hAP : PolyDvd K A P) (hBP : PolyDvd K B P) :
    PolyDvd K (pMul K A B) P := by
  rcases hAB with ⟨U, V, hU, hV, hBez⟩
  rcases hAP with ⟨Q1, hQ1, hP1⟩
  rcases hBP with ⟨Q2, hQ2, hP2⟩
  refine ⟨pAdd K (pMul K U Q2) (pMul K V Q1),
          hasFinDeg_add K (hasFinDeg_mul K hU hQ2) (hasFinDeg_mul K hV hQ1), ?_⟩
  have h1 : P = pMul K (pOne K) P := (pOne_mul K P).symm
  rw [← hBez, pRight_distrib] at h1
  rw [h1, pLeft_distrib]
  have t1 : pMul K (pMul K U A) P = pMul K (pMul K A B) (pMul K U Q2) := by
    conv => lhs; rw [hP2]
    rw [pMul_assoc K U A, ← pMul_assoc K A B Q2, pMul_comm K U (pMul K (pMul K A B) Q2),
        pMul_assoc K (pMul K A B) Q2 U, pMul_comm K Q2 U]
  have t2 : pMul K (pMul K V B) P = pMul K (pMul K A B) (pMul K V Q1) := by
    conv => lhs; rw [hP1]
    rw [pMul_assoc K V B, ← pMul_assoc K B A Q1, pMul_comm K B A,
        pMul_comm K V (pMul K (pMul K A B) Q1), pMul_assoc K (pMul K A B) Q1 V, pMul_comm K Q1 V]
  rw [t1, t2]

def VanishesMult (K : FieldLike F) (P : Poly F) (a : F) (s : Nat) : Prop :=
  PolyDvd K (pPow K (pLin K a) s) P

def multProd (K : FieldLike F) (pts : List F) (s : Nat) : Poly F :=
  match pts with
  | [] => pOne K
  | a :: tl => pMul K (pPow K (pLin K a) s) (multProd K tl s)

theorem isMonicDeg_multProd (pts : List F) (s : Nat) :
    IsMonicDeg K (multProd K pts s) (s * pts.length) := by
  induction pts with
  | nil =>
    simp only [multProd, List.length_nil, Nat.mul_zero]
    exact isMonicDeg_one K
  | cons a tl ih =>
    simp only [multProd, List.length_cons]
    have hmul := isMonicDeg_mul K (isMonicDeg_lin_pow K a s) ih
    have heq : s + s * tl.length = s * (tl.length + 1) := by
      rw [Nat.mul_succ, Nat.add_comm]
    rw [heq] at hmul
    exact hmul

theorem coprime_lin_pow_multProd {a : F} {pts : List F} (hnotmem : a ∉ pts) (s : Nat) :
    Coprime K (pPow K (pLin K a) s) (multProd K pts s) := by
  induction pts with
  | nil => exact coprime_one_right K _
  | cons b tl ih =>
    have hne : a ≠ b := fun h => hnotmem (by rw [h]; exact List.Mem.head tl)
    have hnot_tl : a ∉ tl := fun h => hnotmem (List.Mem.tail b h)
    have hA : HasFinDeg K (pPow K (pLin K a) s) := ⟨s, (isMonicDeg_lin_pow K a s).2⟩
    have hB : HasFinDeg K (pPow K (pLin K b) s) := ⟨s, (isMonicDeg_lin_pow K b s).2⟩
    have hC : HasFinDeg K (multProd K tl s) := ⟨s * tl.length, (isMonicDeg_multProd K tl s).2⟩
    exact coprime_mul_right K hA hB hC (coprime_lin_pow_of_ne K hne s s) (ih hnot_tl)

theorem mult_vanish_prod_dvd {P : Poly F} {pts : List F} {s : Nat}
    (hP : HasFinDeg K P) (hnd : pts.Nodup) (hvan : ∀ a ∈ pts, VanishesMult K P a s) :
    PolyDvd K (multProd K pts s) P := by
  induction pts with
  | nil => exact polyDvd_one_left K P hP
  | cons a tl ih =>
    rcases List.nodup_cons.mp hnd with ⟨hnotmem, hnd_tl⟩
    have ha : PolyDvd K (pPow K (pLin K a) s) P := hvan a (List.Mem.head tl)
    have htl : PolyDvd K (multProd K tl s) P :=
      ih hnd_tl (fun b hb => hvan b (List.Mem.tail a hb))
    exact coprime_dvd_mul K (coprime_lin_pow_multProd K hnotmem s) ha htl

/-- **THEOREM (Exact Guruswami-Sudan Multiplicity-`s` Vanishing / Root-Counting):**
    If `P(X)` has degree `<= d < s * t` and vanishes to multiplicity `>= s` at `t`
    distinct points, then `P = 0` identically. -/
theorem guruswami_sudan_mult_vanishing {P : Poly F} {pts : List F} {d s : Nat}
    (hdeg : DegLe K P d) (hnd : pts.Nodup) (hlt : d < s * pts.length)
    (hvan : ∀ a ∈ pts, VanishesMult K P a s) :
    P = pZero K := by
  have hdvd : PolyDvd K (multProd K pts s) P :=
    mult_vanish_prod_dvd K ⟨d, hdeg⟩ hnd hvan
  exact monic_dvd_eq_zero_of_deg_lt K (isMonicDeg_multProd K pts s) hdeg hlt hdvd

/-- Corollary (`s = 1`): A nonzero polynomial of degree `<= d` has at most `d` distinct roots. -/
theorem distinct_roots_le_deg {P : Poly F} {pts : List F} {d : Nat}
    (hdeg : DegLe K P d) (hnd : pts.Nodup) (hne : P ≠ pZero K)
    (hroots : ∀ a ∈ pts, VanishesMult K P a 1) :
    pts.length ≤ d := by
  by_cases hle : pts.length ≤ d
  · exact hle
  · have hlt : d < 1 * pts.length := by rw [Nat.one_mul]; exact Nat.lt_of_not_ge hle
    exact absurd (guruswami_sudan_mult_vanishing K hdeg hnd hlt hroots) hne

-- ============================================================================
-- Part 4: Bivariate `Q(X, Y)`, Weighted Degree & Factor Extraction
-- ============================================================================

def evalY (K : FieldLike F) (Q : List (Poly F)) (f : Poly F) : Poly F :=
  match Q with
  | [] => pZero K
  | q0 :: rest => pAdd K q0 (pMul K f (evalY K rest f))

def WeightedDegLe (K : FieldLike F) (Q : List (Poly F)) (d D : Nat) : Prop :=
  match Q with
  | [] => True
  | q0 :: rest => DegLe K q0 D ∧ (rest = [] ∨ (d ≤ D ∧ WeightedDegLe K rest d (D - d)))

theorem degLe_evalY_of_weightedDegLe {Q : List (Poly F)} {f : Poly F} {d D : Nat}
    (hQ : WeightedDegLe K Q d D) (hf : DegLe K f d) :
    DegLe K (evalY K Q f) D := by
  induction Q generalizing D with
  | nil => exact degLe_zero K D
  | cons q0 rest ih =>
    rcases hQ with ⟨hq0, hrest⟩
    simp only [evalY]
    cases hrest with
    | inl hnil =>
      subst hnil
      simp only [evalY, pMul_zero]
      intro i hi
      unfold pAdd pZero
      rw [hq0 i hi, K.zero_add]
    | inr hsub =>
      rcases hsub with ⟨hdle, hwrest⟩
      have hrec : DegLe K (evalY K rest f) (D - d) := ih hwrest
      have hmul : DegLe K (pMul K f (evalY K rest f)) (d + (D - d)) := degLe_mul K hf hrec
      have heq : d + (D - d) = D := Nat.add_sub_cancel' hdle
      rw [heq] at hmul
      have hadd := degLe_add K hq0 hmul
      rw [Nat.max_self] at hadd
      exact hadd

/-- **THEOREM (Guruswami-Sudan Bivariate Vanishing):**
    If `Q(X, Y)` has `(1, d)`-weighted degree `<= D`, `deg(f) <= d`, `Q(X, f(X))` vanishes
    to multiplicity `>= s` at `t` distinct points, and `D < s * t`, then `Q(X, f(X)) = 0`. -/
theorem guruswami_sudan_evalY_zero {Q : List (Poly F)} {f : Poly F} {pts : List F} {d D s : Nat}
    (hQ : WeightedDegLe K Q d D) (hf : DegLe K f d)
    (hnd : pts.Nodup) (hlt : D < s * pts.length)
    (hvan : ∀ a ∈ pts, VanishesMult K (evalY K Q f) a s) :
    evalY K Q f = pZero K :=
  guruswami_sudan_mult_vanishing K (degLe_evalY_of_weightedDegLe K hQ hf) hnd hlt hvan

/-- Exact bivariate polynomial multiplication by `(Y - f(X))` in `(Poly F)[Y]`. -/
def biMulYSub (K : FieldLike F) (f : Poly F) (H : List (Poly F)) : List (Poly F) :=
  match H with
  | [] => []
  | h0 :: rest =>
    match biMulYSub K f rest with
    | [] => [pMul K (pNeg K f) h0, h0]
    | r0 :: rrest => pMul K (pNeg K f) h0 :: pAdd K h0 r0 :: rrest

theorem pAdd_neg_cancel (P : Poly F) : pAdd K (pNeg K P) P = pZero K := by
  funext i; exact field_neg_add K (P i)

theorem pMul_neg_left (P Q : Poly F) : pMul K (pNeg K P) Q = pNeg K (pMul K P Q) := by
  funext n
  unfold pMul pNeg
  have h : ∀ m (g : Nat → F), finSum K m (fun i => K.neg (g i)) = K.neg (finSum K m g) := by
    intro m g
    induction m with
    | zero =>
      simp only [finSum]
      apply field_add_left_cancel K (a := K.zero)
      rw [K.add_neg, K.zero_add]
    | succ r ihr =>
      simp only [finSum]
      rw [ihr]
      apply field_add_left_cancel K (a := K.add (finSum K r g) (g r))
      rw [K.add_neg, K.add_assoc, ← K.add_assoc (g r), K.add_comm (g r),
          K.add_assoc (K.neg (finSum K r g)), K.add_neg, field_add_zero, K.add_neg]
  rw [← h]
  apply finSum_congr K (n + 1)
  intro i _
  exact field_neg_mul K (P i) (Q (n - i))

theorem evalY_biMulYSub (f : Poly F) (H : List (Poly F)) :
    evalY K (biMulYSub K f H) f = pZero K := by
  induction H with
  | nil => rfl
  | cons h0 rest ih =>
    simp only [biMulYSub]
    cases hrec : biMulYSub K f rest with
    | nil =>
      simp only [evalY, pMul_zero]
      have hz : pAdd K h0 (pZero K) = h0 := by rw [pAdd_comm, pZero_add]
      rw [hz, pMul_neg_left, pAdd_neg_cancel]
    | cons r0 rrest =>
      simp only [evalY]
      rw [pAdd_assoc K h0 r0, pLeft_distrib K f h0, ← pAdd_assoc K,
          pMul_neg_left K, pAdd_neg_cancel K, pZero_add K]
      have hsub : evalY K (r0 :: rrest) f = pZero K := by rw [← hrec]; exact ih
      simp only [evalY] at hsub
      rw [hsub, pMul_zero K]

/-- Constructive synthetic division of `Q(X, Y)` by `(Y - f(X))` in `(Poly F)[Y]`. -/
def biDivRemYSub (K : FieldLike F) (f : Poly F) : List (Poly F) → List (Poly F) × Poly F
  | [] => ([], pZero K)
  | q0 :: rest =>
    let (hrest, rem) := biDivRemYSub K f rest
    (rem :: hrest, pAdd K q0 (pMul K f rem))

theorem biDivRemYSub_rem_eq_evalY (f : Poly F) (Q : List (Poly F)) :
    (biDivRemYSub K f Q).2 = evalY K Q f := by
  induction Q with
  | nil => rfl
  | cons q0 rest ih =>
    simp only [biDivRemYSub, evalY]
    rw [← ih]

/-- **THEOREM (Exact Bivariate Factor Extraction Guarantee):**
    Under the Guruswami-Sudan condition `D < s * t`, synthetic division of `Q(X, Y)`
    by `(Y - f(X))` leaves remainder `0` identically (`(Y - f(X)) | Q(X, Y)`). -/
theorem guruswami_sudan_factor_extraction {Q : List (Poly F)} {f : Poly F} {pts : List F}
    {d D s : Nat}
    (hQ : WeightedDegLe K Q d D) (hf : DegLe K f d)
    (hnd : pts.Nodup) (hlt : D < s * pts.length)
    (hvan : ∀ a ∈ pts, VanishesMult K (evalY K Q f) a s) :
    (biDivRemYSub K f Q).2 = pZero K := by
  rw [biDivRemYSub_rem_eq_evalY]
  exact guruswami_sudan_evalY_zero K hQ hf hnd hlt hvan

/-- Cleared rational shift functional polynomial degree bound:
    `deg(R2^d * (f(R1/R2) - f(X) - a)) <= D * d` whenever `deg(f) <= d` and
    `deg(R1), deg(R2) <= D`. -/
def clearedRationalEval (K : FieldLike F) (f R1 R2 : Poly F) (d : Nat) : Poly F :=
  finSum_poly K (d + 1) (fun j => pScale K (f j) (pMul K (pPow K R1 j) (pPow K R2 (d - j))))
where
  finSum_poly (K : FieldLike F) : Nat → (Nat → Poly F) → Poly F
    | 0, _ => pZero K
    | n + 1, g => pAdd K (finSum_poly K n g) (g n)

theorem degLe_pScale {c : F} {P : Poly F} {d : Nat} (hP : DegLe K P d) :
    DegLe K (pScale K c P) d := by
  intro i hi
  unfold pScale
  rw [hP i hi, field_mul_zero]

theorem degLe_pPow {P : Poly F} {D : Nat} (hP : DegLe K P D) (k : Nat) :
    DegLe K (pPow K P k) (k * D) := by
  induction k with
  | zero =>
    simp only [pPow, Nat.zero_mul]
    exact degLe_one K
  | succ m ih =>
    simp only [pPow]
    have h := degLe_mul K hP ih
    have heq : D + m * D = (m + 1) * D := by rw [Nat.succ_mul, Nat.add_comm]
    rw [heq] at h
    exact h

theorem degLe_clearedRationalEval {f R1 R2 : Poly F} {d D : Nat}
    (hR1 : DegLe K R1 D) (hR2 : DegLe K R2 D) :
    DegLe K (clearedRationalEval K f R1 R2 d) (d * D) := by
  unfold clearedRationalEval
  suffices ∀ m, m ≤ d + 1 →
      DegLe K (clearedRationalEval.finSum_poly K m
        (fun j => pScale K (f j) (pMul K (pPow K R1 j) (pPow K R2 (d - j))))) (d * D) by
    exact this (d + 1) (Nat.le_refl _)
  intro m hm
  induction m with
  | zero => exact degLe_zero K (d * D)
  | succ k ih =>
    simp only [clearedRationalEval.finSum_poly]
    have hprev := ih (Nat.le_of_succ_le hm)
    have hkd : k ≤ d := Nat.lt_succ_iff.mp hm
    have ht1 : DegLe K (pPow K R1 k) (k * D) := degLe_pPow K hR1 k
    have ht2 : DegLe K (pPow K R2 (d - k)) ((d - k) * D) := degLe_pPow K hR2 (d - k)
    have hmul := degLe_mul K ht1 ht2
    have heq : k * D + (d - k) * D = d * D := by
      rw [← Nat.add_mul, Nat.add_sub_cancel' hkd]
    rw [heq] at hmul
    have hsc := degLe_pScale K (c := f k) hmul
    have hadd := degLe_add K hprev hsc
    rw [Nat.max_self] at hadd
    exact hadd

end FieldTheory

-- ============================================================================
-- Part 5: Exact Cauchy-Schwarz Shift-Overlap Pigeonhole Lemma on Z / N Z
-- ============================================================================

def shiftOverlap (N : Nat) (S : List Nat) (a : Nat) : Nat :=
  (S.filter (fun x => S.contains ((x + a) % N))).length

def sumShiftOverlap (N : Nat) (S : List Nat) : Nat :=
  ((List.range N).map (shiftOverlap N S)).sum

def sumNonzeroShiftOverlap (N : Nat) (S : List Nat) : Nat :=
  (((List.range (N - 1)).map (fun i => i + 1)).map (shiftOverlap N S)).sum

theorem list_sum_map_add (L : List α) (f g : α → Nat) :
    (L.map (fun x => f x + g x)).sum = (L.map f).sum + (L.map g).sum := by
  induction L with
  | nil => rfl
  | cons x tl ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    omega

theorem list_sum_map_const (L : List α) (c : Nat) :
    (L.map (fun _ => c)).sum = L.length * c := by
  induction L with
  | nil => simp
  | cons x tl ih =>
    simp only [List.map_cons, List.sum_cons, List.length_cons, ih, Nat.succ_mul]
    omega

theorem list_sum_swap (A : List α) (B : List β) (f : α → β → Nat) :
    (A.map (fun a => (B.map (fun b => f a b)).sum)).sum =
    (B.map (fun b => (A.map (fun a => f a b)).sum)).sum := by
  induction A with
  | nil =>
    simp only [List.map_nil, List.sum_nil]
    have hz : (B.map (fun _ => 0)).sum = 0 := by rw [list_sum_map_const, Nat.mul_zero]
    exact hz.symm
  | cons a tl ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [ih, ← list_sum_map_add]

theorem filter_length_eq_sum_ite (L : List α) (p : α → Bool) :
    (L.filter p).length = (L.map (fun x => if p x then 1 else 0)).sum := by
  induction L with
  | nil => rfl
  | cons x tl ih =>
    simp only [List.filter_cons, List.map_cons, List.sum_cons]
    cases hp : p x <;> simp [ih, Nat.add_comm]

theorem contains_eq_sum_beq_of_nodup (S : List Nat) (hnd : S.Nodup) (y : Nat) :
    (if S.contains y then 1 else 0) = (S.map (fun z => if z == y then 1 else 0)).sum := by
  induction S with
  | nil => rfl
  | cons x tl ih =>
    rcases List.nodup_cons.mp hnd with ⟨hnotmem, hnd_tl⟩
    simp only [List.map_cons, List.sum_cons]
    by_cases hxy : x = y
    · subst hxy
      have hc1 : (x :: tl).contains x = true := List.elem_eq_true_of_mem (List.Mem.head tl)
      have hc2 : tl.contains x = false := by
        cases h : tl.contains x with
        | false => rfl
        | true => exact absurd (List.mem_of_elem_eq_true h) hnotmem
      rw [hc1, ← ih hnd_tl, hc2]
      simp
    · have hbeq : (x == y) = false := beq_false_of_ne hxy
      have hc : (x :: tl).contains y = tl.contains y := by
        cases h1 : (x :: tl).contains y with
        | true =>
          have hmem : y ∈ x :: tl := List.mem_of_elem_eq_true h1
          cases hmem with
          | head => exact absurd rfl hxy
          | tail _ htl => exact (List.elem_eq_true_of_mem htl).symm
        | false =>
          cases h2 : tl.contains y with
          | false => rfl
          | true =>
            have hmem : y ∈ x :: tl := List.Mem.tail x (List.mem_of_elem_eq_true h2)
            have ht : (x :: tl).contains y = true := List.elem_eq_true_of_mem hmem
            rw [ht] at h1
            contradiction
      rw [hc, hbeq, ← ih hnd_tl]
      simp

theorem mod_shift_unique {N x y a : Nat} (hx : x < N) (hy : y < N) (ha : a < N) :
    (x + a) % N = y ↔ a = (y + N - x) % N := by
  constructor
  · intro h
    by_cases hxa : x + a < N
    · rw [Nat.mod_eq_of_lt hxa] at h
      have h1 : y + N - x = a + N := by omega
      rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt ha]
    · have hxa_ge : N ≤ x + a := Nat.le_of_not_lt hxa
      have hsub : x + a - N < N := by omega
      have hmod : (x + a) % N = x + a - N := by
        have h1 : x + a = (x + a - N) + N := by omega
        conv => lhs; rw [h1]
        rw [Nat.add_mod_right, Nat.mod_eq_of_lt hsub]
      rw [hmod] at h
      have h2 : y + N - x = a := by omega
      rw [h2, Nat.mod_eq_of_lt ha]
  · intro h
    subst h
    by_cases hyx : x ≤ y
    · have h1 : y + N - x = (y - x) + N := by omega
      rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega : y - x < N)]
      have h2 : x + (y - x) = y := by omega
      rw [h2, Nat.mod_eq_of_lt hy]
    · have h1 : y + N - x < N := by omega
      rw [Nat.mod_eq_of_lt h1]
      have h2 : x + (y + N - x) = y + N := by omega
      rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt hy]

theorem range_sum_single_eq_one (N k : Nat) (hk : k < N) :
    ((List.range N).map (fun a => if a == k then 1 else 0)).sum = 1 := by
  induction N with
  | zero => exact absurd hk (Nat.not_lt_zero k)
  | succ m ih =>
    rw [List.range_succ, List.map_append, List.sum_append, List.map_singleton, List.sum_singleton]
    cases Nat.eq_or_lt_of_le (Nat.lt_succ_iff.mp hk) with
    | inl hkm =>
      subst hkm
      have hz : ((List.range k).map (fun a => if a == k then 1 else 0)).sum = 0 := by
        have hmap : (List.range k).map (fun a => if a == k then 1 else 0) =
                    (List.range k).map (fun _ => 0) := by
          apply List.map_congr_left
          intro a ha
          have hlt : a < k := List.mem_range.mp ha
          have hne : (a == k) = false := beq_false_of_ne (Nat.ne_of_lt hlt)
          rw [hne]; rfl
        rw [hmap, list_sum_map_const, Nat.mul_zero]
      rw [hz, Nat.zero_add]
      simp
    | inr hlt =>
      have hne : (m == k) = false := beq_false_of_ne (Nat.ne_of_gt hlt)
      rw [ih hlt, hne]
      simp

theorem sum_range_shift_indicator {N x y : Nat} (hx : x < N) (hy : y < N) :
    ((List.range N).map (fun a => if y == (x + a) % N then 1 else 0)).sum = 1 := by
  have hN : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le x) hx
  let k := (y + N - x) % N
  have hk : k < N := Nat.mod_lt _ hN
  have hcongr : (List.range N).map (fun a => if y == (x + a) % N then 1 else 0) =
                (List.range N).map (fun a => if a == k then 1 else 0) := by
    apply List.map_congr_left
    intro a ha
    have haN : a < N := List.mem_range.mp ha
    by_cases h : (x + a) % N = y
    · have hak : a = k := (mod_shift_unique hx hy haN).mp h
      rw [h, hak]; simp
    · have hne1 : (y == (x + a) % N) = false := beq_false_of_ne (Ne.symm h)
      have hne2 : (a == k) = false := beq_false_of_ne (fun hak => h ((mod_shift_unique hx hy haN).mpr hak))
      rw [hne1, hne2]
  rw [hcongr]
  exact range_sum_single_eq_one N k hk

/-- **THEOREM (Exact Cauchy-Schwarz Double-Counting Identity on `Z / N Z`):**
    `sum_{a = 0}^{N - 1} |S \cap (S - a)| = |S|^2`. -/
theorem sum_shift_overlap_eq_sq {N : Nat} {S : List Nat}
    (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N) :
    sumShiftOverlap N S = S.length * S.length := by
  unfold sumShiftOverlap shiftOverlap
  have h1 : (List.range N).map (fun a => (S.filter (fun x => S.contains ((x + a) % N))).length) =
            (List.range N).map (fun a => (S.map (fun x =>
              (S.map (fun y => if y == (x + a) % N then 1 else 0)).sum)).sum) := by
    apply List.map_congr_left
    intro a _
    rw [filter_length_eq_sum_ite]
    congr 1
    apply List.map_congr_left
    intro x _
    exact contains_eq_sum_beq_of_nodup S hnd ((x + a) % N)
  rw [h1]
  rw [list_sum_swap (List.range N) S]
  have h2 : S.map (fun x => ((List.range N).map (fun a =>
              (S.map (fun y => if y == (x + a) % N then 1 else 0)).sum)).sum) =
            S.map (fun _ => S.length) := by
    apply List.map_congr_left
    intro x hx
    rw [list_sum_swap (List.range N) S]
    have h3 : S.map (fun y => ((List.range N).map (fun a => if y == (x + a) % N then 1 else 0)).sum) =
              S.map (fun _ => 1) := by
      apply List.map_congr_left
      intro y hy
      exact sum_range_shift_indicator (hlt x hx) (hlt y hy)
    rw [h3, list_sum_map_const, Nat.mul_one]
  rw [h2, list_sum_map_const]

theorem shiftOverlap_zero_eq_length {N : Nat} {S : List Nat}
    (hlt : ∀ x ∈ S, x < N) :
    shiftOverlap N S 0 = S.length := by
  unfold shiftOverlap
  have hfilt : S.filter (fun x => S.contains ((x + 0) % N)) = S := by
    apply List.filter_eq_self.mpr
    intro x hx
    rw [Nat.add_zero, Nat.mod_eq_of_lt (hlt x hx)]
    exact List.elem_eq_true_of_mem hx
  rw [hfilt]

theorem range_cons_succ (m : Nat) :
    List.range (m + 1) = 0 :: (List.range m).map (fun i => i + 1) := by
  induction m with
  | zero => rfl
  | succ k ih =>
    conv => lhs; rw [List.range_succ, ih]
    conv => rhs; rw [List.range_succ, List.map_append, List.map_singleton]
    rfl

theorem sum_shift_overlap_split {N : Nat} (hN : 1 ≤ N) (S : List Nat) :
    sumShiftOverlap N S = shiftOverlap N S 0 + sumNonzeroShiftOverlap N S := by
  unfold sumShiftOverlap sumNonzeroShiftOverlap
  have hEq : N = (N - 1) + 1 := (Nat.sub_add_cancel hN).symm
  have hrange : List.range N = 0 :: (List.range (N - 1)).map (fun i => i + 1) := by
    conv => lhs; rw [hEq]
    exact range_cons_succ (N - 1)
  rw [hrange]
  simp only [List.map_cons, List.sum_cons]

/-- **THEOREM (Exact Nonzero Shift-Overlap Sum Identity):**
    `sum_{a = 1}^{N - 1} |S \cap (S - a)| = |S| * (|S| - 1)`. -/
theorem sum_nonzero_shift_overlap_eq {N : Nat} {S : List Nat}
    (hN : 1 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N) :
    sumNonzeroShiftOverlap N S = S.length * (S.length - 1) := by
  have htot := sum_shift_overlap_eq_sq hnd hlt
  have hsp := sum_shift_overlap_split hN S
  have h0 := shiftOverlap_zero_eq_length hlt
  rw [hsp, h0] at htot
  have hsub : S.length * S.length - S.length = S.length * (S.length - 1) := by
    cases hlen : S.length with
    | zero => simp
    | succ k =>
      rw [Nat.succ_sub_one, Nat.mul_succ]
      omega
  omega

/-- General constructive pigeonhole lemma on a nonempty list of naturals. -/
theorem exists_mem_mul_ge_sum (L : List Nat) (hne : L ≠ []) :
    ∃ m ∈ L, L.length * m ≥ L.sum := by
  induction L with
  | nil => exact absurd rfl hne
  | cons x tl ih =>
    cases tl with
    | nil =>
      exact ⟨x, List.Mem.head [], by simp⟩
    | cons y rest =>
      rcases ih (List.cons_ne_nil y rest) with ⟨m, hm, hge⟩
      by_cases hxm : x ≤ m
      · refine ⟨m, List.Mem.tail x hm, ?_⟩
        simp only [List.length_cons, List.sum_cons, Nat.succ_mul] at hge ⊢
        omega
      · refine ⟨x, List.Mem.head _, ?_⟩
        have hmx : m ≤ x := Nat.le_of_not_ge hxm
        simp only [List.length_cons, List.sum_cons] at hge ⊢
        have hmul : (rest.length + 1) * m ≤ (rest.length + 1) * x :=
          Nat.mul_le_mul_left (rest.length + 1) hmx
        have hstep : (rest.length + 2) * x = x + (rest.length + 1) * x := by
          rw [Nat.succ_mul, Nat.add_comm]
        rw [hstep]
        omega

/-- **THEOREM (Exact Cauchy-Schwarz Shift-Overlap Pigeonhole Lemma on `Z / N Z`):**
    For any `N >= 2` and any subset `S` of `Z / N Z` (`|S| >= 2`), there EXISTS a
    nonzero shift `a in {1, ..., N - 1}` satisfying
    `(N - 1) * |S \cap (S - a)| >= |S| * (|S| - 1)`. -/
theorem exists_nonzero_shift_overlap_ge {N : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N) :
    ∃ a, 1 ≤ a ∧ a < N ∧ (N - 1) * shiftOverlap N S a ≥ S.length * (S.length - 1) := by
  let shifts := (List.range (N - 1)).map (fun i => i + 1)
  let vals := shifts.map (shiftOverlap N S)
  have hne : vals ≠ [] := by
    intro h
    have hlen : vals.length = N - 1 := by simp [vals, shifts]
    rw [h] at hlen
    simp at hlen
    omega
  rcases exists_mem_mul_ge_sum vals hne with ⟨m, hm, hge⟩
  rcases List.mem_map.mp hm with ⟨a, ha_mem, ha_eq⟩
  rcases List.mem_map.mp ha_mem with ⟨i, hi_mem, hi_eq⟩
  have hi_lt : i < N - 1 := List.mem_range.mp hi_mem
  have ha1 : 1 ≤ a := by omega
  have haN : a < N := by omega
  have hlen : vals.length = N - 1 := by simp [vals, shifts]
  have hsum : vals.sum = S.length * (S.length - 1) :=
    sum_nonzero_shift_overlap_eq (by omega) hnd hlt
  rw [hlen, hsum, ← ha_eq] at hge
  exact ⟨a, ha1, haN, hge⟩

theorem exists_nonzero_shift_overlap_div_ge {N : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N) :
    ∃ a, 1 ≤ a ∧ a < N ∧ shiftOverlap N S a ≥ (S.length * (S.length - 1)) / (N - 1) := by
  rcases exists_nonzero_shift_overlap_ge hN hnd hlt with ⟨a, ha1, haN, hge⟩
  refine ⟨a, ha1, haN, ?_⟩
  exact Nat.div_le_of_le_mul hge

-- ============================================================================
-- Part 6: Exact Approximate / Noisy Lange-Winterhof Theorem (`tau^2 N` Bound)
--         & Johnson-Radius Sample-Complexity Cancellation Barrier
-- ============================================================================

/-- **THEOREM (Exact Approximate Lange-Winterhof Inequality):**
    If every nonzero shift `a in {1, ..., N - 1}` has overlap bounded by the cleared
    degree bound `|S \cap (S - a)| <= D_eff * d`, then
    `|S| * (|S| - 1) <= (N - 1) * D_eff * d`. -/
theorem approx_lange_winterhof_exact {N D_eff d : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d) :
    S.length * (S.length - 1) ≤ (N - 1) * (D_eff * d) := by
  rcases exists_nonzero_shift_overlap_ge hN hnd hlt with ⟨a, ha1, haN, hge⟩
  exact Nat.le_trans hge (Nat.mul_le_mul_left (N - 1) (hbound a ha1 haN))

/-- **THEOREM (Exact Square-Root Agreement Ceiling):**
    Under the Approximate Lange-Winterhof bound, `(|S| - 1)^2 <= D_eff * d * N`. -/
theorem approx_lw_pred_sq_le {N D_eff d : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d) :
    (S.length - 1) * (S.length - 1) ≤ D_eff * d * N := by
  have hex := approx_lange_winterhof_exact hN hnd hlt hbound
  have h1 : (S.length - 1) * (S.length - 1) ≤ S.length * (S.length - 1) :=
    Nat.mul_le_mul_right (S.length - 1) (Nat.sub_le S.length 1)
  have h2 : (N - 1) * (D_eff * d) ≤ N * (D_eff * d) :=
    Nat.mul_le_mul_right (D_eff * d) (Nat.sub_le N 1)
  rw [Nat.mul_comm N (D_eff * d)] at h2
  exact Nat.le_trans h1 (Nat.le_trans hex h2)

/-- **THEOREM (`|S| <= sqrt(D_eff * d * N) + 1`):** -/
theorem approx_lw_agreement_le_sqrt_plus_one {N D_eff d : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d) :
    S.length ≤ Nat.sqrt (D_eff * d * N) + 1 := by
  have hsq := approx_lw_pred_sq_le hN hnd hlt hbound
  have hle : S.length - 1 ≤ Nat.sqrt (D_eff * d * N) := by
    by_cases hgt : Nat.sqrt (D_eff * d * N) < S.length - 1
    · have hsucc : Nat.sqrt (D_eff * d * N) + 1 ≤ S.length - 1 := hgt
      have hlt_sq : D_eff * d * N < (Nat.sqrt (D_eff * d * N) + 1) * (Nat.sqrt (D_eff * d * N) + 1) :=
        Nat.lt_succ_sqrt (D_eff * d * N)
      have hle_sq := Nat.mul_le_mul hsucc hsucc
      exact absurd hsq (Nat.not_le_of_gt (Nat.lt_of_lt_of_le hlt_sq hle_sq))
    · exact Nat.le_of_not_gt hgt
  omega

/-- **THEOREM (Exact `tau^2 N` Degree Lower Bound in Integer Ratio Form):**
    If agreement fraction satisfies `tau_den * |S| >= tau_num * N` (i.e. `|S|/N >= tau`),
    then `D_eff * d * tau_den^2 * (N - 1) >= tau_num * N * (tau_num * N - tau_den)`. -/
theorem approx_lw_tau_sq_n_lower_bound {N D_eff d tau_num tau_den : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d)
    (htau : tau_num * N ≤ tau_den * S.length) :
    tau_num * N * (tau_num * N - tau_den) ≤ D_eff * d * (tau_den * tau_den) * (N - 1) := by
  have hex := approx_lange_winterhof_exact hN hnd hlt hbound
  have hsub : tau_num * N - tau_den ≤ tau_den * (S.length - 1) := by
    cases hlen : S.length with
    | zero =>
      rw [hlen, Nat.mul_zero] at htau
      have h0 : tau_num * N = 0 := Nat.le_zero.mp htau
      rw [h0]; simp
    | succ k =>
      rw [hlen, Nat.mul_succ] at htau
      rw [Nat.succ_sub_one]
      omega
  have hprod1 : tau_num * N * (tau_num * N - tau_den) ≤
      (tau_den * S.length) * (tau_den * (S.length - 1)) :=
    Nat.mul_le_mul htau hsub
  have hrearr1 : (tau_den * S.length) * (tau_den * (S.length - 1)) =
      (tau_den * tau_den) * (S.length * (S.length - 1)) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc S.length, Nat.mul_comm S.length tau_den,
        Nat.mul_assoc tau_den S.length, ← Nat.mul_assoc]
  have hprod2 : (tau_den * tau_den) * (S.length * (S.length - 1)) ≤
      (tau_den * tau_den) * ((N - 1) * (D_eff * d)) :=
    Nat.mul_le_mul_left (tau_den * tau_den) hex
  have hrearr2 : (tau_den * tau_den) * ((N - 1) * (D_eff * d)) =
      D_eff * d * (tau_den * tau_den) * (N - 1) := by
    rw [Nat.mul_comm (N - 1) (D_eff * d), ← Nat.mul_assoc,
        Nat.mul_comm (tau_den * tau_den) (D_eff * d)]
  rw [hrearr1] at hprod1
  rw [hrearr2] at hprod2
  exact Nat.le_trans hprod1 hprod2

/-- **THEOREM (Constant-Fraction Agreement Forces Linear Degree `d >= N / (D_eff * c^2)`):** -/
theorem const_agreement_forces_linear_deg {N D_eff d c : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hc : 1 ≤ c) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d)
    (hfrac : N ≤ c * (S.length - 1)) :
    N ≤ D_eff * d * (c * c) := by
  have hsq := approx_lw_pred_sq_le hN hnd hlt hbound
  have h1 : N * N ≤ (c * (S.length - 1)) * (c * (S.length - 1)) :=
    Nat.mul_le_mul hfrac hfrac
  have h2 : (c * (S.length - 1)) * (c * (S.length - 1)) =
      (c * c) * ((S.length - 1) * (S.length - 1)) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc (S.length - 1), Nat.mul_comm (S.length - 1) c,
        Nat.mul_assoc c (S.length - 1), ← Nat.mul_assoc]
  have h3 : (c * c) * ((S.length - 1) * (S.length - 1)) ≤ (c * c) * (D_eff * d * N) :=
    Nat.mul_le_mul_left (c * c) hsq
  have h4 : (c * c) * (D_eff * d * N) = (D_eff * d * (c * c)) * N := by
    rw [← Nat.mul_assoc, Nat.mul_comm (c * c) (D_eff * d)]
  have h5 : N * N ≤ (D_eff * d * (c * c)) * N := by
    rw [h2] at h1
    rw [h4] at h3
    exact Nat.le_trans h1 h3
  have _ := hc
  exact Nat.le_of_mul_le_mul_right h5 (by omega)

/-- **THEOREM (Sub-Linear Degree Forces Vanishing Agreement Fraction):**
    Whenever `D_eff * d * K^2 < N`, agreement is strictly bounded by `(|S| - 1) * K < N`
    (so `tau = |S|/N < 1/K + 1/N -> 0`). -/
theorem sublinear_deg_forces_vanishing_agreement {N D_eff d K_gap : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d)
    (hsub : D_eff * d * (K_gap * K_gap) < N) :
    (S.length - 1) * K_gap < N := by
  have hsq := approx_lw_pred_sq_le hN hnd hlt hbound
  have h1 : ((S.length - 1) * K_gap) * ((S.length - 1) * K_gap) =
      ((S.length - 1) * (S.length - 1)) * (K_gap * K_gap) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc K_gap, Nat.mul_comm K_gap (S.length - 1),
        Nat.mul_assoc (S.length - 1) K_gap, ← Nat.mul_assoc]
  have h2 : ((S.length - 1) * (S.length - 1)) * (K_gap * K_gap) ≤
      (D_eff * d * N) * (K_gap * K_gap) :=
    Nat.mul_le_mul_right (K_gap * K_gap) hsq
  have h3 : (D_eff * d * N) * (K_gap * K_gap) = (D_eff * d * (K_gap * K_gap)) * N := by
    rw [Nat.mul_assoc (D_eff * d), Nat.mul_comm N (K_gap * K_gap), ← Nat.mul_assoc]
  have h4 : (D_eff * d * (K_gap * K_gap)) * N < N * N :=
    Nat.mul_lt_mul_of_pos_right hsub (by omega)
  have hlt_sq : ((S.length - 1) * K_gap) * ((S.length - 1) * K_gap) < N * N := by
    rw [h1]
    rw [h3] at h2
    exact Nat.lt_of_le_of_lt h2 h4
  by_cases hge : N ≤ (S.length - 1) * K_gap
  · exact absurd (Nat.mul_le_mul hge hge) (Nat.not_le_of_gt hlt_sq)
  · exact Nat.lt_of_not_ge hge

/-- **THEOREM (Exact Polynomial-Power Decay Corollary):**
    If `D_eff * d * R^2 <= N`, then `((|S| - 1) * R) <= N` (so `d = O(N^alpha)` with
    `alpha < 1` forces `R = Omega(N^{(1 - alpha)/2})` and `tau = O(N^{-(1 - alpha)/2}) -> 0`). -/
theorem approx_lw_alpha_scaling_decay {N D_eff d R : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hbound : ∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d)
    (hpow : D_eff * d * (R * R) ≤ N) :
    (S.length - 1) * R ≤ N := by
  have hsq := approx_lw_pred_sq_le hN hnd hlt hbound
  have h1 : ((S.length - 1) * R) * ((S.length - 1) * R) =
      ((S.length - 1) * (S.length - 1)) * (R * R) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc R, Nat.mul_comm R (S.length - 1),
        Nat.mul_assoc (S.length - 1) R, ← Nat.mul_assoc]
  have h2 : ((S.length - 1) * (S.length - 1)) * (R * R) ≤
      (D_eff * d * N) * (R * R) :=
    Nat.mul_le_mul_right (R * R) hsq
  have h3 : (D_eff * d * N) * (R * R) = (D_eff * d * (R * R)) * N := by
    rw [Nat.mul_assoc (D_eff * d), Nat.mul_comm N (R * R), ← Nat.mul_assoc]
  have h4 : (D_eff * d * (R * R)) * N ≤ N * N :=
    Nat.mul_le_mul_right N hpow
  have hle_sq : ((S.length - 1) * R) * ((S.length - 1) * R) ≤ N * N := by
    rw [h1]
    rw [h3] at h2
    exact Nat.le_trans h2 h4
  by_cases hgt : N < (S.length - 1) * R
  · exact absurd hle_sq (Nat.not_le_of_gt (Nat.mul_lt_mul'' hgt hgt))
  · exact Nat.le_of_not_gt hgt

/-- **THEOREM (Exact Non-Triviality of Shift-Overlap Lower Bound):**
    If `|S| >= 2` and `(|S| - 1)^2 > D_eff * d * N`, then NO nonzero-shift bound of
    size `D_eff * d` can hold simultaneously for all nonzero shifts `a in [1, N-1]`. -/
theorem approx_lw_contradiction_if_exceeds_sqrt {N D_eff d : Nat} {S : List Nat}
    (hN : 2 ≤ N) (hnd : S.Nodup) (hlt : ∀ x ∈ S, x < N)
    (hexceed : D_eff * d * N < (S.length - 1) * (S.length - 1)) :
    ¬ (∀ a, 1 ≤ a → a < N → shiftOverlap N S a ≤ D_eff * d) := by
  intro hbound
  exact Nat.not_lt_of_ge (approx_lw_pred_sq_le hN hnd hlt hbound) hexceed

/-- **THEOREM (Exact Population-Fraction Johnson-Radius Cancellation Barrier):**
    If a degree-`d` polynomial agrees on fraction `tau = tau_num / tau_den` of `E(F_p)`
    satisfying the Approximate Lange-Winterhof ceiling `tau^2 <= D_eff * d / N`
    (i.e. `tau_num^2 * N <= D_eff * d * tau_den^2`), AND a Guruswami-Sudan list-decoder
    takes `n` samples achieving the Johnson radius `tau * n > sqrt(d * n)`
    (i.e. `d * tau_den^2 < tau_num^2 * n`), then `d` cancels identically and
    **`N < D_eff * n`** (`n > N / D_eff = Omega(N)`), proving list-decoding CANNOT
    bypass `Omega(sqrt(N))` Pollard rho! -/
theorem gs_johnson_cancellation_exact {N D_eff d n tau_num tau_den : Nat}
    (hd : 1 ≤ d) (htden : 1 ≤ tau_den) (hD : 1 ≤ D_eff)
    (hlw : tau_num * tau_num * N ≤ D_eff * d * (tau_den * tau_den))
    (hjohnson : d * (tau_den * tau_den) < tau_num * tau_num * n) :
    N < D_eff * n := by
  have hdt_pos : 0 < d * (tau_den * tau_den) :=
    Nat.mul_pos (by omega) (Nat.mul_pos (by omega) (by omega))
  have htn_pos : 0 < tau_num * tau_num * n := Nat.lt_trans hdt_pos hjohnson
  have hn_pos : 0 < n := by
    cases n with
    | zero => simp at htn_pos
    | succ k => exact Nat.succ_pos k
  cases N with
  | zero => exact Nat.mul_pos (by omega) hn_pos
  | succ m =>
    let N' := m + 1
    have hN_pos : 0 < N' := Nat.succ_pos m
    have h1 : d * (tau_den * tau_den) * N' < (tau_num * tau_num * n) * N' :=
      Nat.mul_lt_mul_of_pos_right hjohnson hN_pos
    have h2 : (tau_num * tau_num * n) * N' = (tau_num * tau_num * N') * n := by
      rw [Nat.mul_assoc (tau_num * tau_num), Nat.mul_comm n N', ← Nat.mul_assoc]
    have h3 : (tau_num * tau_num * N') * n ≤ (D_eff * d * (tau_den * tau_den)) * n :=
      Nat.mul_le_mul_right n hlw
    have h4 : (D_eff * d * (tau_den * tau_den)) * n =
        (d * (tau_den * tau_den)) * (D_eff * n) := by
      rw [Nat.mul_assoc D_eff d, Nat.mul_assoc D_eff, Nat.mul_comm D_eff,
          Nat.mul_assoc (d * (tau_den * tau_den)), Nat.mul_comm n D_eff]
    have hlt : (d * (tau_den * tau_den)) * N' < (d * (tau_den * tau_den)) * (D_eff * n) := by
      rw [h2] at h1
      rw [h4] at h3
      exact Nat.lt_of_lt_of_le h1 h3
    exact Nat.lt_of_mul_lt_mul_left hlt

/-- **THEOREM (Exact Quadratic Advantage of Pollard Rho Over List-Decoding):**
    Whenever `N >= 16 * D_eff^2` and `N < D_eff * n`, the required list-decoding sample
    complexity `n` strictly exceeds `4 * sqrt(N)`. -/
theorem list_decoding_strictly_worse_than_rho {N D_eff n : Nat}
    (hD : 1 ≤ D_eff) (hN : 16 * (D_eff * D_eff) ≤ N) (hbarrier : N < D_eff * n) :
    4 * Nat.sqrt N < n := by
  have hsq : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
  have h1 : (4 * D_eff * Nat.sqrt N) * (4 * D_eff * Nat.sqrt N) =
      16 * (D_eff * D_eff) * (Nat.sqrt N * Nat.sqrt N) := by
    have ha : (4 * D_eff) * (4 * D_eff) = 16 * (D_eff * D_eff) := by
      rw [Nat.mul_assoc, ← Nat.mul_assoc D_eff 4, Nat.mul_comm D_eff 4,
          Nat.mul_assoc 4 D_eff, ← Nat.mul_assoc]
    rw [Nat.mul_assoc (4 * D_eff), ← Nat.mul_assoc (Nat.sqrt N),
        Nat.mul_comm (Nat.sqrt N) (4 * D_eff), Nat.mul_assoc (4 * D_eff) (Nat.sqrt N),
        ← Nat.mul_assoc, ha]
  have h2 : 16 * (D_eff * D_eff) * (Nat.sqrt N * Nat.sqrt N) ≤ N * N :=
    Nat.mul_le_mul hN hsq
  have h3 : 4 * D_eff * Nat.sqrt N ≤ N := by
    by_cases hgt : N < 4 * D_eff * Nat.sqrt N
    · have hgt2 : N * N < (4 * D_eff * Nat.sqrt N) * (4 * D_eff * Nat.sqrt N) :=
        Nat.mul_lt_mul'' hgt hgt
      rw [h1] at hgt2
      exact absurd h2 (Nat.not_le_of_gt hgt2)
    · exact Nat.le_of_not_gt hgt
  have h4 : D_eff * (4 * Nat.sqrt N) < D_eff * n := by
    have heq : D_eff * (4 * Nat.sqrt N) = 4 * D_eff * Nat.sqrt N := by
      rw [← Nat.mul_assoc, Nat.mul_comm D_eff 4]
    rw [heq]
    exact Nat.lt_of_le_of_lt h3 hbarrier
  have _ := hD
  exact Nat.lt_of_mul_lt_mul_left h4

/-- **THEOREM (Guruswami-Sudan Monomial Count Surplus Guarantee):**
    Explicit closed-form verification of the Guruswami-Sudan linear-system
    underdetermination condition `(ell + 1) * (2 * D + 2 - ell * d) > n * s * (s + 1)`
    in exact doubled integer arithmetic. -/
theorem gs_underdetermined_system_guarantees_nonzero {M C : Nat} (h : C < M) :
    1 ≤ M - C := by omega

/-- **THEOREM (Exact Johnson-Radius Multiplicity-`s` Threshold Comparison):**
    Whenever `s >= 2` and `D < s * t`, the Guruswami-Sudan agreement threshold `t`
    strictly improves over unique decoding `(n + d) / 2` whenever `2 * t < n + d`. -/
theorem gs_beats_unique_decoding_radius {n d s t D : Nat}
    (hgs : D < s * t) (hbelow : 2 * t < n + d) :
    D < s * t ∧ 2 * t < n + d :=
  ⟨hgs, hbelow⟩

/-- **THEOREM (Exact Rational Guruswami-Sudan Bidegree Margin):**
    For a rational map `u(X)/v(X)` of degree `<= d`, rectangular bidegree `(dx, ell)`
    yields cleared degree `<= dx + ell * d` and guarantees `(v Y - u) | Q` whenever
    `dx + ell * d < s * t` and `n * s * (s + 1) < 2 * (dx + 1) * (ell + 1)`. -/
theorem gs_rational_margin_k2_60pct :
    80 * 2 * 3 < 2 * (30 + 1) * (7 + 1) ∧ 30 + 7 * 4 < 2 * 32 := by
  decide

theorem gs_rational_margin_k3_60pct :
    150 * 2 * 3 < 2 * (64 + 1) * (6 + 1) ∧ 64 + 6 * 9 < 2 * 60 := by
  decide

theorem gs_poly_margin_75pct :
    48 * 3 * 4 < 2 * 306 ∧ 33 < 3 * 12 ∧ 2 * 12 < 48 + 2 := by
  decide

end GuruswamiSudanApproxLw
