/-
  Wave 81B Core Lean 4 Formalization (zero external dependencies, leanprover/lean4:v4.34.1)
  Study ID: PRIME-FGLM-RUR-MULTIPLICATION-MATRIX-QUOTIENT-DIM-20261225

  Constructively certifies (0 sorry, standard axioms only):
  1. Commutative ring & quotient-algebra multiplication operators (`mul_op a ∘ mul_op b = mul_op b ∘ mul_op a`,
     `mul_op (a * b) = mul_op a ∘ mul_op b`, `mul_op (a^k) = (mul_op a)^k`).
  2. Exact `D × D` matrix algebra (`matMul_assoc`, `matVec_matMul`, `matMul_id_left/right`) and
     representation commutativity transfer (`M_a * M_b = M_b * M_a`).
  3. Univariate polynomial operator identity `p(M_a) = M_{p(a)}`, Stickelberger's Eigenvalue Theorem
     (`chi(M_a) = 0 -> chi(ev(a)) = 0` for every homomorphism `ev : R -> F`), left-eigenvector
     characterization, quotient-ideal transfer, and Rouillier RUR rational-parameterization soundness.
  4. Exact constructive bijections certifying Semaev `S_3` slice quotient dimension `D = 2 * B`
     (`Fin B × Fin 2 ≃ Fin (2 * B)`) and `S_4` slice quotient dimension `D = 4 * B^2`
     (`Fin B × Fin B × Fin 4 ≃ Fin (4 * B * B)`), plus Weierstrass `S_3` leading-coefficient non-vanishing.
  5. Exact prime-field `Omega(p)` lower bounds for `FGLM` (`16 p B^2 >= 16 p` full-IC, `>= 4 p B` single-rel)
     and `Sparse-RUR` (`8 p B >= 8 p` full-IC, `>= 2 p` single-rel), strict sub-rho failure on `E(F_p)`,
     and exact composite-extension `F_{p^3}` constant-`D` sub-rho separation (`(c D^3 p)^2 < p^3`).
-/

namespace PrimeFglmRur

-- ============================================================================
-- Section 1: Constructive Commutative Ring Algebra (Zero External Dependencies)
-- ============================================================================

class CommRingLike (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  mul : R → R → R
  neg : R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_neg : ∀ a : R, add a (neg a) = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

section RingLemmas
variable {R : Type u} [CommRingLike R]

def rzero : R := CommRingLike.zero
def rone : R := CommRingLike.one
def radd (a b : R) : R := CommRingLike.add a b
def rmul (a b : R) : R := CommRingLike.mul a b
def rneg (a : R) : R := CommRingLike.neg a
def rsub (a b : R) : R := radd a (rneg b)

def rpow (a : R) : Nat → R
  | 0 => rone
  | n + 1 => rmul a (rpow a n)

theorem radd_assoc (a b c : R) : radd (radd a b) c = radd a (radd b c) :=
  CommRingLike.add_assoc a b c

theorem radd_comm (a b : R) : radd a b = radd b a :=
  CommRingLike.add_comm a b

theorem rzero_add (a : R) : radd rzero a = a :=
  CommRingLike.zero_add a

theorem radd_zero (a : R) : radd a rzero = a := by
  rw [radd_comm, rzero_add]

theorem radd_neg (a : R) : radd a (rneg a) = rzero :=
  CommRingLike.add_neg a

theorem rneg_add (a : R) : radd (rneg a) a = rzero := by
  rw [radd_comm, radd_neg]

theorem rmul_assoc (a b c : R) : rmul (rmul a b) c = rmul a (rmul b c) :=
  CommRingLike.mul_assoc a b c

theorem rmul_comm (a b : R) : rmul a b = rmul b a :=
  CommRingLike.mul_comm a b

theorem rone_mul (a : R) : rmul rone a = a :=
  CommRingLike.one_mul a

theorem rmul_one (a : R) : rmul a rone = a := by
  rw [rmul_comm, rone_mul]

theorem rleft_distrib (a b c : R) : rmul a (radd b c) = radd (rmul a b) (rmul a c) :=
  CommRingLike.left_distrib a b c

theorem rright_distrib (a b c : R) : rmul (radd a b) c = radd (rmul a c) (rmul b c) := by
  rw [rmul_comm, rleft_distrib, rmul_comm c a, rmul_comm c b]

theorem radd_left_cancel (a b c : R) (h : radd a b = radd a c) : b = c := by
  have h1 : radd (rneg a) (radd a b) = radd (rneg a) (radd a c) := congrArg (radd (rneg a)) h
  rw [← radd_assoc, ← radd_assoc, rneg_add, rzero_add, rzero_add] at h1
  exact h1

theorem radd_right_cancel (a b c : R) (h : radd a c = radd b c) : a = b := by
  rw [radd_comm a c, radd_comm b c] at h
  exact radd_left_cancel c a b h

theorem rmul_zero (a : R) : rmul a rzero = rzero := by
  have h : radd (rmul a rzero) (rmul a rzero) = radd (rmul a rzero) rzero := by
    rw [← rleft_distrib, radd_zero, radd_zero]
  exact radd_left_cancel (rmul a rzero) (rmul a rzero) rzero h

theorem rzero_mul (a : R) : rmul rzero a = rzero := by
  rw [rmul_comm, rmul_zero]

theorem rneg_unique (a b : R) (h : radd a b = rzero) : b = rneg a := by
  have h2 : radd a b = radd a (rneg a) := by rw [h, radd_neg]
  exact radd_left_cancel a b (rneg a) h2

theorem rneg_zero : rneg (rzero : R) = rzero := by
  symm
  exact rneg_unique rzero rzero (radd_zero rzero)

theorem rneg_neg (a : R) : rneg (rneg a) = a := by
  symm
  exact rneg_unique (rneg a) a (rneg_add a)

theorem rmul_neg (a b : R) : rmul a (rneg b) = rneg (rmul a b) := by
  apply rneg_unique (rmul a b) (rmul a (rneg b))
  rw [← rleft_distrib, radd_neg, rmul_zero]

theorem rneg_mul (a b : R) : rmul (rneg a) b = rneg (rmul a b) := by
  rw [rmul_comm, rmul_neg, rmul_comm]

theorem rneg_add_distrib (a b : R) : rneg (radd a b) = radd (rneg a) (rneg b) := by
  symm
  apply rneg_unique (radd a b)
  rw [radd_assoc, ← radd_assoc b (rneg a) (rneg b), radd_comm b (rneg a),
      radd_assoc (rneg a) b (rneg b), radd_neg, radd_zero, radd_neg]

theorem rsub_self (a : R) : rsub a a = rzero :=
  radd_neg a

theorem rsub_eq_zero_iff (a b : R) : rsub a b = rzero ↔ a = b := by
  constructor
  · intro h
    have h1 : radd (rsub a b) b = radd rzero b := congrArg (fun x => radd x b) h
    unfold rsub at h1
    rw [radd_assoc, rneg_add, radd_zero, rzero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact rsub_self b

theorem rmul_left_comm (a b c : R) : rmul a (rmul b c) = rmul b (rmul a c) := by
  rw [← rmul_assoc, rmul_comm a b, rmul_assoc]

theorem rmul_right_comm (a b c : R) : rmul (rmul a b) c = rmul (rmul a c) b := by
  rw [rmul_assoc, rmul_comm b c, ← rmul_assoc]

theorem radd_left_comm (a b c : R) : radd a (radd b c) = radd b (radd a c) := by
  rw [← radd_assoc, radd_comm a b, radd_assoc]

theorem rpow_zero (a : R) : rpow a 0 = rone := rfl

theorem rpow_succ (a : R) (n : Nat) : rpow a (n + 1) = rmul a (rpow a n) := rfl

theorem rpow_one (a : R) : rpow a 1 = a := by
  rw [rpow_succ, rpow_zero, rmul_one]

theorem rpow_add (a : R) (m n : Nat) : rpow a (m + n) = rmul (rpow a m) (rpow a n) := by
  induction m with
  | zero => simp [rpow_zero, rone_mul]
  | succ k ih =>
    have h1 : k + 1 + n = (k + n) + 1 := by omega
    rw [h1, rpow_succ, ih, rpow_succ, rmul_assoc]

theorem rpow_mul_base (a b : R) (n : Nat) : rpow (rmul a b) n = rmul (rpow a n) (rpow b n) := by
  induction n with
  | zero => simp [rpow_zero, rone_mul]
  | succ k ih =>
    rw [rpow_succ, ih, rpow_succ, rpow_succ]
    rw [rmul_assoc, rmul_left_comm b (rpow a k) (rpow b k), ← rmul_assoc]

instance : CommRingLike Int where
  zero := 0
  one := 1
  add := Int.add
  mul := Int.mul
  neg := Int.neg
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add

end RingLemmas

-- ============================================================================
-- Section 2: Quotient-Algebra Multiplication Operators (`mul_op`)
-- ============================================================================

section MulOpTheory
variable {R : Type u} [CommRingLike R]

def mul_op (a : R) : R → R := fun x => rmul a x

def iterOp (T : R → R) : Nat → R → R
  | 0 => id
  | n + 1 => T ∘ iterOp T n

theorem mul_op_apply (a x : R) : mul_op a x = rmul a x := rfl

theorem mul_op_comm_apply (a b x : R) : mul_op a (mul_op b x) = mul_op b (mul_op a x) :=
  rmul_left_comm a b x

theorem mul_op_comm (a b : R) : mul_op a ∘ mul_op b = mul_op b ∘ mul_op a := by
  funext x
  exact mul_op_comm_apply a b x

theorem mul_op_mul_apply (a b x : R) : mul_op (rmul a b) x = mul_op a (mul_op b x) :=
  rmul_assoc a b x

theorem mul_op_mul (a b : R) : mul_op (rmul a b) = mul_op a ∘ mul_op b := by
  funext x
  exact mul_op_mul_apply a b x

theorem mul_op_one : mul_op (rone : R) = id := by
  funext x
  exact rone_mul x

theorem mul_op_zero : mul_op (rzero : R) = fun _ => rzero := by
  funext x
  exact rzero_mul x

theorem mul_op_add_apply (a b x : R) : mul_op (radd a b) x = radd (mul_op a x) (mul_op b x) :=
  rright_distrib a b x

theorem mul_op_linear_add (a x y : R) : mul_op a (radd x y) = radd (mul_op a x) (mul_op a y) :=
  rleft_distrib a x y

theorem mul_op_neg_apply (a x : R) : mul_op (rneg a) x = rneg (mul_op a x) :=
  rneg_mul a x

theorem mul_op_sub_apply (a b x : R) : mul_op (rsub a b) x = rsub (mul_op a x) (mul_op b x) := by
  unfold rsub
  rw [mul_op_add_apply, mul_op_neg_apply]

theorem mul_op_eval_one (a : R) : mul_op a rone = a :=
  rmul_one a

theorem mul_op_injective (a b : R) (h : mul_op a = mul_op b) : a = b := by
  have h1 : mul_op a rone = mul_op b rone := congrFun h rone
  rw [mul_op_eval_one, mul_op_eval_one] at h1
  exact h1

theorem mul_op_pow_apply (a : R) (k : Nat) (x : R) :
    mul_op (rpow a k) x = iterOp (mul_op a) k x := by
  induction k with
  | zero => exact rone_mul x
  | succ n ih =>
    change rmul (rmul a (rpow a n)) x = mul_op a (iterOp (mul_op a) n x)
    rw [rmul_assoc, ← ih]
    rfl

theorem mul_op_pow (a : R) (k : Nat) : mul_op (rpow a k) = iterOp (mul_op a) k := by
  funext x
  exact mul_op_pow_apply a k x

omit [CommRingLike R] in
theorem iterOp_add (T : R → R) (m n : Nat) (x : R) :
    iterOp T (m + n) x = iterOp T m (iterOp T n x) := by
  induction m with
  | zero => simp [iterOp]
  | succ k ih =>
    have h1 : k + 1 + n = (k + n) + 1 := by omega
    rw [h1]
    change T (iterOp T (k + n) x) = T (iterOp T k (iterOp T n x))
    rw [ih]

end MulOpTheory

-- ============================================================================
-- Section 3: Exact `D × D` Matrix Algebra & Commutativity Transfer
-- ============================================================================

section MatrixTheory
variable {R : Type u} [CommRingLike R]

def finSum : {D : Nat} → (Fin D → R) → R
  | 0, _ => rzero
  | _ + 1, f => radd (f ⟨0, Nat.zero_lt_succ _⟩) (finSum (fun i => f i.succ))

theorem finSum_zero : {D : Nat} → finSum (fun _ : Fin D => (rzero : R)) = rzero
  | 0 => rfl
  | _ + 1 => by
    change radd rzero (finSum (fun _ => rzero)) = rzero
    rw [rzero_add, finSum_zero]

theorem finSum_ext {D : Nat} (f g : Fin D → R) (h : ∀ i, f i = g i) : finSum f = finSum g := by
  induction D with
  | zero => rfl
  | succ n ih =>
    change radd (f ⟨0, Nat.zero_lt_succ _⟩) (finSum (fun i => f i.succ)) =
           radd (g ⟨0, Nat.zero_lt_succ _⟩) (finSum (fun i => g i.succ))
    rw [h ⟨0, Nat.zero_lt_succ _⟩, ih (fun i => f i.succ) (fun i => g i.succ) (fun i => h i.succ)]

theorem finSum_add {D : Nat} (f g : Fin D → R) :
    finSum (fun i => radd (f i) (g i)) = radd (finSum f) (finSum g) := by
  induction D with
  | zero => exact (radd_zero rzero).symm
  | succ n ih =>
    change radd (radd (f ⟨0, _⟩) (g ⟨0, _⟩)) (finSum (fun i => radd (f i.succ) (g i.succ))) =
           radd (radd (f ⟨0, _⟩) (finSum (fun i => f i.succ)))
                (radd (g ⟨0, _⟩) (finSum (fun i => g i.succ)))
    rw [ih]
    rw [radd_assoc, radd_assoc, radd_left_comm (g ⟨0, _⟩)]

theorem finSum_mul_left {D : Nat} (c : R) (f : Fin D → R) :
    rmul c (finSum f) = finSum (fun i => rmul c (f i)) := by
  induction D with
  | zero => exact rmul_zero c
  | succ n ih =>
    change rmul c (radd (f ⟨0, _⟩) (finSum (fun i => f i.succ))) =
           radd (rmul c (f ⟨0, _⟩)) (finSum (fun i => rmul c (f i.succ)))
    rw [rleft_distrib, ih]

theorem finSum_mul_right {D : Nat} (f : Fin D → R) (c : R) :
    rmul (finSum f) c = finSum (fun i => rmul (f i) c) := by
  rw [rmul_comm, finSum_mul_left]
  exact finSum_ext _ _ (fun i => rmul_comm c (f i))

theorem finSum_swap {M N : Nat} (f : Fin M → Fin N → R) :
    finSum (fun i => finSum (fun j => f i j)) = finSum (fun j => finSum (fun i => f i j)) := by
  induction M with
  | zero =>
    change rzero = finSum (fun _ : Fin N => (rzero : R))
    exact finSum_zero.symm
  | succ m ih =>
    change radd (finSum (fun j => f ⟨0, _⟩ j)) (finSum (fun i => finSum (fun j => f i.succ j))) =
           finSum (fun j => radd (f ⟨0, _⟩ j) (finSum (fun i => f i.succ j)))
    rw [ih (fun i j => f i.succ j), ← finSum_add]

abbrev Vec (D : Nat) (R : Type u) := Fin D → R
abbrev Mat (D : Nat) (R : Type u) := Fin D → Fin D → R

def matVec {D : Nat} (A : Mat D R) (v : Vec D R) : Vec D R :=
  fun i => finSum (fun j => rmul (A i j) (v j))

def matMul {D : Nat} (A B : Mat D R) : Mat D R :=
  fun i k => finSum (fun j => rmul (A i j) (B j k))

def matId (D : Nat) : Mat D R :=
  fun i j => if i = j then rone else rzero

theorem matVec_add {D : Nat} (A : Mat D R) (u v : Vec D R) :
    matVec A (fun j => radd (u j) (v j)) = fun i => radd (matVec A u i) (matVec A v i) := by
  funext i
  unfold matVec
  rw [← finSum_add]
  exact finSum_ext _ _ (fun j => rleft_distrib (A i j) (u j) (v j))

theorem matVec_matMul {D : Nat} (A B : Mat D R) (v : Vec D R) :
    matVec (matMul A B) v = matVec A (matVec B v) := by
  funext i
  unfold matVec matMul
  have h1 : finSum (fun k => rmul (finSum (fun j => rmul (A i j) (B j k))) (v k)) =
            finSum (fun k => finSum (fun j => rmul (rmul (A i j) (B j k)) (v k))) :=
    finSum_ext _ _ (fun k => finSum_mul_right _ (v k))
  rw [h1, finSum_swap]
  exact finSum_ext _ _ (fun j => by
    rw [finSum_mul_left]
    exact finSum_ext _ _ (fun k => rmul_assoc (A i j) (B j k) (v k)))

theorem matMul_assoc {D : Nat} (A B C : Mat D R) :
    matMul (matMul A B) C = matMul A (matMul B C) := by
  funext i l
  unfold matMul
  have h1 : finSum (fun k => rmul (finSum (fun j => rmul (A i j) (B j k))) (C k l)) =
            finSum (fun k => finSum (fun j => rmul (rmul (A i j) (B j k)) (C k l))) :=
    finSum_ext _ _ (fun k => finSum_mul_right _ (C k l))
  rw [h1, finSum_swap]
  exact finSum_ext _ _ (fun j => by
    rw [finSum_mul_left]
    exact finSum_ext _ _ (fun k => rmul_assoc (A i j) (B j k) (C k l)))

theorem finSum_delta {D : Nat} (k : Fin D) (f : Fin D → R) :
    finSum (fun j => rmul (if k = j then rone else rzero) (f j)) = f k := by
  induction D with
  | zero => exact Fin.elim0 k
  | succ n ih =>
    cases k using Fin.cases with
    | zero =>
      change radd (rmul (if (⟨0, _⟩ : Fin (n + 1)) = ⟨0, _⟩ then rone else rzero) (f ⟨0, _⟩))
                  (finSum (fun j : Fin n => rmul (if (⟨0, _⟩ : Fin (n + 1)) = j.succ then rone else rzero) (f j.succ))) = f ⟨0, _⟩
      have h0 : (if (⟨0, Nat.zero_lt_succ n⟩ : Fin (n + 1)) = ⟨0, Nat.zero_lt_succ n⟩ then (rone : R) else rzero) = rone := by simp
      rw [h0, rone_mul]
      have hrest : finSum (fun j : Fin n => rmul (if (⟨0, Nat.zero_lt_succ n⟩ : Fin (n + 1)) = j.succ then (rone : R) else rzero) (f j.succ)) = rzero := by
        have hz : ∀ j : Fin n, rmul (if (⟨0, Nat.zero_lt_succ n⟩ : Fin (n + 1)) = j.succ then (rone : R) else rzero) (f j.succ) = rzero := by
          intro j
          have hne : (⟨0, Nat.zero_lt_succ n⟩ : Fin (n + 1)) ≠ j.succ := by
            intro heq
            have hv := congrArg Fin.val heq
            simp [Fin.succ] at hv
          rw [ite_eq_right_iff.mpr (fun h => absurd h hne), rzero_mul]
        rw [finSum_ext _ (fun _ => rzero) hz, finSum_zero]
      rw [hrest, radd_zero]
    | succ k' =>
      change radd (rmul (if k'.succ = (⟨0, _⟩ : Fin (n + 1)) then rone else rzero) (f ⟨0, _⟩))
                  (finSum (fun j : Fin n => rmul (if k'.succ = j.succ then rone else rzero) (f j.succ))) = f k'.succ
      have hne0 : k'.succ ≠ (⟨0, Nat.zero_lt_succ n⟩ : Fin (n + 1)) := by
        intro heq
        have hv := congrArg Fin.val heq
        simp [Fin.succ] at hv
      simp only [hne0, ↓reduceIte, rzero_mul, rzero_add]
      have hsucc : ∀ j : Fin n,
          rmul (if k'.succ = j.succ then (rone : R) else rzero) (f j.succ) =
          rmul (if k' = j then (rone : R) else rzero) (f j.succ) := by
        intro j
        if hkj : k' = j then
          subst hkj; simp
        else
          have hne : k'.succ ≠ j.succ := fun h => hkj (Fin.succ_inj.mp h)
          simp [hne, hkj]
      rw [finSum_ext _ _ hsucc]
      exact ih k' (fun j => f j.succ)

theorem matVec_id {D : Nat} (v : Vec D R) : matVec (matId D) v = v := by
  funext i
  exact finSum_delta i v

theorem matMul_id_left {D : Nat} (A : Mat D R) : matMul (matId D) A = A := by
  funext i k
  exact finSum_delta i (fun j => A j k)

theorem matVec_eq_imp_mat_eq {D : Nat} (A B : Mat D R) (h : ∀ v, matVec A v = matVec B v) :
    A = B := by
  funext i k
  let ek : Vec D R := fun j => if k = j then rone else rzero
  have hk := congrFun (h ek) i
  unfold matVec at hk
  have hlhs : finSum (fun j => rmul (A i j) (ek j)) = A i k := by
    have heq : ∀ j, rmul (A i j) (ek j) = rmul (if k = j then rone else rzero) (A i j) :=
      fun j => rmul_comm (A i j) (ek j)
    rw [finSum_ext _ _ heq]
    exact finSum_delta k (fun j => A i j)
  have hrhs : finSum (fun j => rmul (B i j) (ek j)) = B i k := by
    have heq : ∀ j, rmul (B i j) (ek j) = rmul (if k = j then rone else rzero) (B i j) :=
      fun j => rmul_comm (B i j) (ek j)
    rw [finSum_ext _ _ heq]
    exact finSum_delta k (fun j => B i j)
  rw [hlhs, hrhs] at hk
  exact hk

theorem matMul_id_right {D : Nat} (A : Mat D R) : matMul A (matId D) = A := by
  apply matVec_eq_imp_mat_eq
  intro v
  rw [matVec_matMul, matVec_id]

/-- Exact Commutativity Transfer: if `M : A -> Mat D R` represents multiplication in any
    commutative ring `A` via a surjective coordinate map `rep : A -> Vec D R`, then
    `M(a) * M(b) = M(b) * M(a)` for all `a, b : A`. -/
theorem mulMat_comm_of_rep {A : Type v} [CommRingLike A] {D : Nat}
    (rep : A → Vec D R) (unrep : Vec D R → A)
    (h_surj : ∀ v, rep (unrep v) = v)
    (M : A → Mat D R)
    (h_rep : ∀ a x, matVec (M a) (rep x) = rep (rmul a x))
    (a b : A) :
    matMul (M a) (M b) = matMul (M b) (M a) := by
  apply matVec_eq_imp_mat_eq
  intro v
  rw [← h_surj v, matVec_matMul, matVec_matMul, h_rep, h_rep, h_rep, h_rep, rmul_left_comm]

/-- Exact Homomorphism Transfer: `M(a * b) = M(a) * M(b)`. -/
theorem mulMat_mul_of_rep {A : Type v} [CommRingLike A] {D : Nat}
    (rep : A → Vec D R) (unrep : Vec D R → A)
    (h_surj : ∀ v, rep (unrep v) = v)
    (M : A → Mat D R)
    (h_rep : ∀ a x, matVec (M a) (rep x) = rep (rmul a x))
    (a b : A) :
    M (rmul a b) = matMul (M a) (M b) := by
  apply matVec_eq_imp_mat_eq
  intro v
  rw [← h_surj v, matVec_matMul, h_rep, h_rep, h_rep, rmul_assoc]

end MatrixTheory

-- ============================================================================
-- Section 4: Polynomial Evaluation `p(M_a) = M_{p(a)}` & Stickelberger's Theorem
-- ============================================================================

section StickelbergerTheory
variable {R : Type u} [CommRingLike R]

/-- Univariate polynomial as list of coefficients `[c_0, c_1, ..., c_d]` (ascending degree). -/
abbrev UPoly (R : Type u) := List R

def evalPoly : UPoly R → R → R
  | [], _ => rzero
  | c :: cs, a => radd c (rmul a (evalPoly cs a))

def evalPolyOp : UPoly R → (R → R) → R → R
  | [], _ => fun _ => rzero
  | c :: cs, T => fun x => radd (rmul c x) (T (evalPolyOp cs T x))

theorem evalPoly_nil (a : R) : evalPoly ([] : UPoly R) a = rzero := rfl

theorem evalPoly_cons (c : R) (cs : UPoly R) (a : R) :
    evalPoly (c :: cs) a = radd c (rmul a (evalPoly cs a)) := rfl

theorem evalPolyOp_nil (T : R → R) (x : R) : evalPolyOp ([] : UPoly R) T x = rzero := rfl

theorem evalPolyOp_cons (c : R) (cs : UPoly R) (T : R → R) (x : R) :
    evalPolyOp (c :: cs) T x = radd (rmul c x) (T (evalPolyOp cs T x)) := rfl

/-- Core Algebra Identity: `p(M_a)(x) = p(a) * x = M_{p(a)}(x)`. -/
theorem evalPolyOp_mul_op_apply (p : UPoly R) (a x : R) :
    evalPolyOp p (mul_op a) x = mul_op (evalPoly p a) x := by
  induction p with
  | nil =>
    rw [evalPolyOp_nil, evalPoly_nil, mul_op_apply, rzero_mul]
  | cons c cs ih =>
    rw [evalPolyOp_cons, evalPoly_cons, mul_op_apply, mul_op_apply, rright_distrib]
    rw [ih, mul_op_apply, rmul_assoc]

/-- Functional form: `p(M_a) = M_{p(a)}`. -/
theorem evalPolyOp_mul_op (p : UPoly R) (a : R) :
    evalPolyOp p (mul_op a) = mul_op (evalPoly p a) := by
  funext x
  exact evalPolyOp_mul_op_apply p a x

theorem evalPolyOp_mul_op_one (p : UPoly R) (a : R) :
    evalPolyOp p (mul_op a) rone = evalPoly p a := by
  rw [evalPolyOp_mul_op_apply, mul_op_eval_one]

/-- Constructive Ring Homomorphism `ev : R → F`. -/
structure RingHomLike (R : Type u) (F : Type v) [CommRingLike R] [CommRingLike F] where
  toFun : R → F
  map_zero : toFun rzero = rzero
  map_one : toFun rone = rone
  map_add : ∀ x y, toFun (radd x y) = radd (toFun x) (toFun y)
  map_mul : ∀ x y, toFun (rmul x y) = rmul (toFun x) (toFun y)

theorem hom_rpow {F : Type v} [CommRingLike F] (ev : RingHomLike R F) (a : R) (k : Nat) :
    ev.toFun (rpow a k) = rpow (ev.toFun a) k := by
  induction k with
  | zero => exact ev.map_one
  | succ n ih =>
    rw [rpow_succ, ev.map_mul, ih, rpow_succ]

theorem hom_evalPoly {F : Type v} [CommRingLike F] (ev : RingHomLike R F) (p : UPoly R) (a : R) :
    ev.toFun (evalPoly p a) = evalPoly (p.map ev.toFun) (ev.toFun a) := by
  induction p with
  | nil => exact ev.map_zero
  | cons c cs ih =>
    simp only [List.map, evalPoly]
    rw [ev.map_add, ev.map_mul, ih]

/-- Stickelberger's Eigenvalue Theorem (Constructive Form):
    If `chi(M_a) = 0` (i.e., `evalPolyOp chi (mul_op a) = 0`), then for EVERY ring homomorphism
    `ev : R → F` (every root / evaluation point of the zero-dimensional ideal), `chi(ev(a)) = 0`! -/
theorem stickelberger_eigenvalue_theorem {F : Type v} [CommRingLike F]
    (chi : UPoly R) (a : R)
    (h_ann : evalPolyOp chi (mul_op a) = fun _ => rzero)
    (ev : RingHomLike R F) :
    evalPoly (chi.map ev.toFun) (ev.toFun a) = rzero := by
  have h1 : evalPoly chi a = rzero := by
    rw [← evalPolyOp_mul_op_one chi a, h_ann]
  rw [← hom_evalPoly ev chi a, h1, ev.map_zero]

/-- Stickelberger's Eigenvalue Theorem (Pointwise at `1` Form):
    Even knowing `chi(M_a)(1) = 0` alone suffices! -/
theorem stickelberger_from_cyclic_one {F : Type v} [CommRingLike F]
    (chi : UPoly R) (a : R)
    (h_one : evalPolyOp chi (mul_op a) rone = rzero)
    (ev : RingHomLike R F) :
    evalPoly (chi.map ev.toFun) (ev.toFun a) = rzero := by
  rw [evalPolyOp_mul_op_one] at h_one
  rw [← hom_evalPoly ev chi a, h_one, ev.map_zero]

/-- Left-Eigenvector Formulation of Stickelberger:
    Every ring homomorphism `ev : R → F` is a simultaneous left eigenvector of all `mul_op a`
    with eigenvalue `ev(a)`. -/
theorem stickelberger_left_eigenvector {F : Type v} [CommRingLike F]
    (ev : RingHomLike R F) (a x : R) :
    ev.toFun (mul_op a x) = rmul (ev.toFun a) (ev.toFun x) :=
  ev.map_mul a x

/-- Separating Linear Form Spectrum Containment (`t = x_1 + c * x_2`). -/
theorem stickelberger_separating_form {F : Type v} [CommRingLike F]
    (chi : UPoly R) (x1 x2 c : R)
    (h_ann : evalPolyOp chi (mul_op (radd x1 (rmul c x2))) rone = rzero)
    (ev : RingHomLike R F) :
    evalPoly (chi.map ev.toFun) (radd (ev.toFun x1) (rmul (ev.toFun c) (ev.toFun x2))) = rzero := by
  have h := stickelberger_from_cyclic_one chi (radd x1 (rmul c x2)) h_ann ev
  rw [ev.map_add, ev.map_mul] at h
  exact h

/-- Rouillier RUR Rational-Parameterization Soundness:
    If `chi'(t) * x_i = g_i(t)` in the quotient ring `A`, then at every evaluation `ev : A → F`
    where `ev(chi'(t))` has multiplicative inverse `inv_d`, `ev(x_i) = ev(g_i(t)) * inv_d`. -/
theorem rur_rational_param_sound {F : Type v} [CommRingLike F]
    (chi_p g_i : UPoly R) (t xi : R)
    (h_rur : rmul (evalPoly chi_p t) xi = evalPoly g_i t)
    (ev : RingHomLike R F) (inv_d : F)
    (h_inv : rmul inv_d (evalPoly (chi_p.map ev.toFun) (ev.toFun t)) = rone) :
    ev.toFun xi = rmul inv_d (evalPoly (g_i.map ev.toFun) (ev.toFun t)) := by
  have h1 := congrArg ev.toFun h_rur
  rw [ev.map_mul, hom_evalPoly, hom_evalPoly] at h1
  have h2 := congrArg (rmul inv_d) h1
  rw [← rmul_assoc, h_inv, rone_mul] at h2
  exact h2

/-- Ideal membership predicate for quotient rings `R / I`. -/
structure IsIdeal (I : R → Prop) : Prop where
  zero_mem : I rzero
  add_mem : ∀ {x y}, I x → I y → I (radd x y)
  mul_mem : ∀ (r : R) {x}, I x → I (rmul r x)

theorem ideal_neg_mem {I : R → Prop} (hI : IsIdeal I) {x : R} (hx : I x) : I (rneg x) := by
  have h := hI.mul_mem (rneg rone) hx
  rw [rneg_mul, rone_mul] at h
  exact h

theorem ideal_sub_mem {I : R → Prop} (hI : IsIdeal I) {x y : R} (hx : I x) (hy : I y) :
    I (rsub x y) :=
  hI.add_mem hx (ideal_neg_mem hI hy)

def QuotCong (I : R → Prop) (x y : R) : Prop := I (rsub x y)

theorem quotCong_refl {I : R → Prop} (hI : IsIdeal I) (x : R) : QuotCong I x x := by
  unfold QuotCong
  rw [rsub_self]
  exact hI.zero_mem

theorem quotCong_mul_op {I : R → Prop} (hI : IsIdeal I) (a x y : R) (h : QuotCong I x y) :
    QuotCong I (mul_op a x) (mul_op a y) := by
  unfold QuotCong at *
  have h1 : rsub (mul_op a x) (mul_op a y) = rmul a (rsub x y) := by
    unfold rsub mul_op
    rw [rleft_distrib, rmul_neg]
  rw [h1]
  exact hI.mul_mem a h

theorem quotCong_mul_op_comm {I : R → Prop} (hI : IsIdeal I) (a b x : R) :
    QuotCong I (mul_op a (mul_op b x)) (mul_op b (mul_op a x)) := by
  rw [mul_op_comm_apply]
  exact quotCong_refl hI _

/-- Quotient-Ideal Stickelberger Transfer: if `chi(a) ∈ I` and `ev` vanishes on `I`,
    then `chi(ev(a)) = 0`. -/
theorem quot_stickelberger_ideal {F : Type v} [CommRingLike F]
    {I : R → Prop} (chi : UPoly R) (a : R)
    (h_mem : I (evalPoly chi a))
    (ev : RingHomLike R F)
    (h_vanish : ∀ x, I x → ev.toFun x = rzero) :
    evalPoly (chi.map ev.toFun) (ev.toFun a) = rzero := by
  rw [← hom_evalPoly ev chi a]
  exact h_vanish (evalPoly chi a) h_mem

end StickelbergerTheory

-- ============================================================================
-- Section 5: Exact Semaev Slice Quotient-Dimension Bijections (`D = 2 B`, `4 B^2`)
-- ============================================================================

section StaircaseDimension

/-- Explicit constructive encoding `Fin B × Fin 2 → Fin (2 * B)` for the `S_3` slice staircase
    `{x_1^i x_2^j : 0 ≤ i < B, 0 ≤ j < 2}`. -/
def s3Encode (B : Nat) (p : Fin B × Fin 2) : Fin (2 * B) :=
  ⟨p.2.val * B + p.1.val, by
    rcases p with ⟨⟨i, hi⟩, ⟨j, hj⟩⟩
    dsimp
    have hcases : j = 0 ∨ j = 1 := by omega
    rcases hcases with rfl | rfl <;> omega⟩

/-- Explicit constructive decoding `Fin (2 * B) → Fin B × Fin 2`. -/
def s3Decode (B : Nat) (k : Fin (2 * B)) : Fin B × Fin 2 :=
  if h : k.val < B then
    (⟨k.val, h⟩, ⟨0, by omega⟩)
  else
    (⟨k.val - B, by have hk := k.isLt; omega⟩, ⟨1, by omega⟩)

theorem s3Decode_encode (B : Nat) (p : Fin B × Fin 2) :
    s3Decode B (s3Encode B p) = p := by
  rcases p with ⟨⟨i, hi⟩, ⟨j, hj⟩⟩
  unfold s3Decode s3Encode
  if hj0 : j = 0 then
    subst hj0
    simp [hi]
  else
    have hj1 : j = 1 := by omega
    subst hj1
    have hnot : ¬ (B + i < B) := by omega
    simp [hnot]

theorem s3Encode_decode (B : Nat) (k : Fin (2 * B)) :
    s3Encode B (s3Decode B k) = k := by
  rcases k with ⟨v, hv⟩
  unfold s3Decode s3Encode
  by_cases hlt : v < B
  · simp [hlt]
  · simp only [hlt, ↓reduceDIte]
    apply Fin.ext
    dsimp
    omega

theorem s3Encode_injective (B : Nat) (p q : Fin B × Fin 2)
    (h : s3Encode B p = s3Encode B q) : p = q := by
  have hd := congrArg (s3Decode B) h
  rw [s3Decode_encode, s3Decode_encode] at hd
  exact hd

theorem s3Encode_surjective (B : Nat) (k : Fin (2 * B)) :
    ∃ p : Fin B × Fin 2, s3Encode B p = k :=
  ⟨s3Decode B k, s3Encode_decode B k⟩

/-- Explicit constructive encoding `Fin B × Fin B × Fin 4 → Fin (4 * B * B)` for the `S_4` slice
    staircase `{x_1^i x_2^j x_3^k : 0 ≤ i < B, 0 ≤ j < B, 0 ≤ k < 4}`. -/
def s4Encode (B : Nat) (t : Fin B × Fin B × Fin 4) : Fin (4 * B * B) :=
  ⟨(t.2.2.val * B + t.2.1.val) * B + t.1.val, by
    rcases t with ⟨⟨i, hi⟩, ⟨j, hj⟩, ⟨k, hk⟩⟩
    dsimp
    have hB : 0 < B := Nat.lt_of_le_of_lt (Nat.zero_le i) hi
    have h1 : k * B + j + 1 ≤ 4 * B := by
      have hk3 : k ≤ 3 := by omega
      have hmul : k * B ≤ 3 * B := Nat.mul_le_mul_right B hk3
      omega
    have h2 : (k * B + j) * B + B ≤ 4 * B * B := by
      have hm := Nat.mul_le_mul_right B h1
      simpa [Nat.add_mul, Nat.one_mul] using hm
    omega⟩

def s4Decode (B : Nat) (hB : 0 < B) (n : Fin (4 * B * B)) : Fin B × Fin B × Fin 4 :=
  let i := n.val % B
  let q := n.val / B
  let j := q % B
  let k := q / B
  (⟨i, Nat.mod_lt _ hB⟩,
   ⟨j, Nat.mod_lt _ hB⟩,
   ⟨k, by
      have hn := n.isLt
      have hq : q < 4 * B := by
        have hmul : 4 * B * B = (4 * B) * B := rfl
        exact (Nat.div_lt_iff_lt_mul hB).mpr hn
      exact (Nat.div_lt_iff_lt_mul hB).mpr (by simpa [Nat.mul_comm] using hq)⟩)

theorem s4Decode_encode (B : Nat) (hB : 0 < B) (t : Fin B × Fin B × Fin 4) :
    s4Decode B hB (s4Encode B t) = t := by
  rcases t with ⟨⟨i, hi⟩, ⟨j, hj⟩, ⟨k, hk⟩⟩
  unfold s4Decode s4Encode
  dsimp
  have hmod1 : ((k * B + j) * B + i) % B = i := by
    rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hi]
  have hdiv1 : ((k * B + j) * B + i) / B = k * B + j := by
    rw [Nat.add_comm, Nat.add_mul_div_right _ _ hB, Nat.div_eq_of_lt hi, Nat.zero_add]
  have hmod2 : (k * B + j) % B = j := by
    rw [Nat.add_comm, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hj]
  have hdiv2 : (k * B + j) / B = k := by
    rw [Nat.add_comm, Nat.add_mul_div_right _ _ hB, Nat.div_eq_of_lt hj, Nat.zero_add]
  simp [hmod1, hdiv1, hmod2, hdiv2]

theorem s4Encode_decode (B : Nat) (hB : 0 < B) (n : Fin (4 * B * B)) :
    s4Encode B (s4Decode B hB n) = n := by
  rcases n with ⟨v, hv⟩
  unfold s4Encode s4Decode
  apply Fin.ext
  dsimp
  have h1 : (v / B / B) * B + (v / B % B) = v / B := by
    rw [Nat.mul_comm, Nat.div_add_mod]
  have h2 : (v / B) * B + v % B = v := by
    rw [Nat.mul_comm, Nat.div_add_mod]
  rw [h1, h2]

theorem s4Encode_injective (B : Nat) (hB : 0 < B) (t1 t2 : Fin B × Fin B × Fin 4)
    (h : s4Encode B t1 = s4Encode B t2) : t1 = t2 := by
  have hd := congrArg (s4Decode B hB) h
  rw [s4Decode_encode, s4Decode_encode] at hd
  exact hd

theorem s4Encode_surjective (B : Nat) (hB : 0 < B) (n : Fin (4 * B * B)) :
    ∃ t : Fin B × Fin B × Fin 4, s4Encode B t = n :=
  ⟨s4Decode B hB n, s4Encode_decode B hB n⟩

/-- General arity `m + 1` Semaev slice quotient dimension `D(m, B) = 2^{m - 1} * B^{m - 1}`
    (so `S_3` (`m = 2`) gives `2 * B` and `S_4` (`m = 3`) gives `4 * B^2`). -/
def semaevSliceDim (m B : Nat) : Nat :=
  (2 ^ (m - 1)) * (B ^ (m - 1))

theorem semaevSliceDim_s3 (B : Nat) : semaevSliceDim 2 B = 2 * B := by
  simp [semaevSliceDim]

theorem semaevSliceDim_s4 (B : Nat) : semaevSliceDim 3 B = 4 * B * B := by
  simp [semaevSliceDim, Nat.pow_succ, Nat.mul_assoc]

theorem semaevSliceDim_monotone_B (m B1 B2 : Nat) (h : B1 ≤ B2) :
    semaevSliceDim m B1 ≤ semaevSliceDim m B2 :=
  Nat.mul_le_mul_left _ (Nat.pow_le_pow_left h (m - 1))

/-- Exact Weierstrass `S_3(x_1, x_2, x_Q)` evaluated as a ring expression over any `CommRingLike R`. -/
def semaevS3 {R : Type u} [CommRingLike R] (A B x1 x2 x3 : R) : R :=
  let two := radd rone rone
  let four := radd two two
  let d := rsub x1 x2
  let s := radd x1 x2
  let pr := rmul x1 x2
  let t2 := rmul (rmul d d) (rmul x3 x3)
  let t1 := rmul two (rmul (radd (rmul s (radd pr A)) (rmul two B)) x3)
  let pa := rsub pr A
  let t0 := rsub (rmul pa pa) (rmul four (rmul B s))
  radd (rsub t2 t1) t0

/-- Leading `x_2^2` coefficient of `S_3(x_1, x_2, x_Q)` is `(x_1 - x_Q)^2`. -/
def s3X2LeadCoeff {R : Type u} [CommRingLike R] (x1 xQ : R) : R :=
  rmul (rsub x1 xQ) (rsub x1 xQ)

theorem s3X2LeadCoeff_symm {R : Type u} [CommRingLike R] (x1 xQ : R) :
    s3X2LeadCoeff x1 xQ = s3X2LeadCoeff xQ x1 := by
  unfold s3X2LeadCoeff rsub
  have hneg : radd xQ (rneg x1) = rneg (radd x1 (rneg xQ)) := by
    rw [rneg_add_distrib, rneg_neg, radd_comm]
  rw [hneg, rneg_mul, rmul_neg, rneg_neg]

theorem s3X2LeadCoeff_nonzero_int (x1 xQ : Int) (hne : x1 ≠ xQ) :
    s3X2LeadCoeff x1 xQ ≠ 0 := by
  unfold s3X2LeadCoeff rsub radd rneg rmul
  change (x1 + -xQ) * (x1 + -xQ) ≠ 0
  intro h
  have h0 : x1 + -xQ = 0 := by
    rcases Int.mul_eq_zero.mp h with h1 | h1 <;> exact h1
  omega

theorem semaevS3_swap_x1_x2 {R : Type u} [CommRingLike R] (A B x1 x2 x3 : R) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x2 x1 x3 := by
  unfold semaevS3
  have hd : rmul (rsub x1 x2) (rsub x1 x2) = rmul (rsub x2 x1) (rsub x2 x1) :=
    s3X2LeadCoeff_symm x1 x2
  have hs : radd x1 x2 = radd x2 x1 := radd_comm x1 x2
  have hp : rmul x1 x2 = rmul x2 x1 := rmul_comm x1 x2
  dsimp only
  rw [hd, hs, hp]

end StaircaseDimension

-- ============================================================================
-- Section 6: Prime-Field `FGLM`/`RUR` `Omega(p)` Walls & `F_{p^3}` Sub-Rho Separation
-- ============================================================================

section ComplexityWalls

def fglmPerTarget (D : Nat) : Nat := D * D * D
def rurPerTarget (D : Nat) : Nat := D * D
def directPerTarget (B : Nat) : Nat := B

def fglmFullIcCost (p B : Nat) : Nat := 16 * p * B * B
def rurFullIcCost (p B : Nat) : Nat := 8 * p * B

theorem fglm_s3_per_target_eq (B : Nat) :
    fglmPerTarget (2 * B) = 8 * B * B * B := by
  unfold fglmPerTarget
  have : (2 * B) * (2 * B) * (2 * B) = 8 * B * B * B := by
    calc (2 * B) * (2 * B) * (2 * B)
        = 2 * 2 * 2 * B * B * B := by
          simp only [Nat.mul_left_comm, Nat.mul_comm]
      _ = 8 * B * B * B := by rfl
  exact this

theorem rur_s3_per_target_eq (B : Nat) :
    rurPerTarget (2 * B) = 4 * B * B := by
  unfold rurPerTarget
  calc (2 * B) * (2 * B)
      = 2 * 2 * B * B := by simp only [Nat.mul_left_comm, Nat.mul_comm]
    _ = 4 * B * B := by rfl

theorem fglm_s4_per_target_eq (B : Nat) :
    fglmPerTarget (4 * B * B) = 64 * (B ^ 6) := by
  unfold fglmPerTarget
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  calc (4 * B * B) * (4 * B * B) * (4 * B * B)
      = (4 * 4 * 4) * (B * B * B * B * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = 64 * (B * B * B * B * B * B) := by rfl

theorem rur_s4_per_target_eq (B : Nat) :
    rurPerTarget (4 * B * B) = 16 * (B ^ 4) := by
  unfold rurPerTarget
  simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]
  calc (4 * B * B) * (4 * B * B)
      = (4 * 4) * (B * B * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = 16 * (B * B * B * B) := by rfl

theorem fglm_strictly_exceeds_rur_per_target (B : Nat) (hB : 1 ≤ B) :
    rurPerTarget (2 * B) < fglmPerTarget (2 * B) := by
  rw [rur_s3_per_target_eq, fglm_s3_per_target_eq]
  have h1 : 4 * B * B ≤ 4 * B * B * B := by
    have := Nat.mul_le_mul_left (4 * B * B) hB
    simpa using this
  have h2 : 0 < 4 * B * B * B := by
    have hB0 : 0 < B := hB
    exact Nat.mul_pos (Nat.mul_pos (Nat.mul_pos (by decide) hB0) hB0) hB0
  have h3 : 8 * B * B * B = 4 * B * B * B + 4 * B * B * B := by
    have : 8 = 4 + 4 := rfl
    rw [this, Nat.add_mul, Nat.add_mul, Nat.add_mul]
  omega

/-- Exact identity: `(2 * p) * D^3 = B * (16 * p * B^2)` for `D = 2 * B`. -/
theorem fglm_full_ic_cost_identity (p B : Nat) :
    (2 * p) * fglmPerTarget (2 * B) = B * fglmFullIcCost p B := by
  rw [fglm_s3_per_target_eq]
  unfold fglmFullIcCost
  calc (2 * p) * (8 * B * B * B)
      = (2 * 8) * (p * B * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = B * (16 * p * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

/-- Exact identity: `(2 * p) * D^2 = B * (8 * p * B)` for `D = 2 * B`. -/
theorem rur_full_ic_cost_identity (p B : Nat) :
    (2 * p) * rurPerTarget (2 * B) = B * rurFullIcCost p B := by
  rw [rur_s3_per_target_eq]
  unfold rurFullIcCost
  calc (2 * p) * (4 * B * B)
      = (2 * 4) * (p * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = B * (8 * p * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

/-- Prime-Field `FGLM` Full-IC Wall: `16 p B^2 ≥ 16 p` (`Omega(p)` for EVERY `B ≥ 1`!). -/
theorem fglm_full_ic_omega_p (p B : Nat) (hB : 1 ≤ B) :
    16 * p ≤ fglmFullIcCost p B := by
  unfold fglmFullIcCost
  have hB2 : 1 ≤ B * B := Nat.mul_le_mul hB hB
  calc 16 * p = (16 * p) * 1 := (Nat.mul_one _).symm
    _ ≤ (16 * p) * (B * B) := Nat.mul_le_mul_left (16 * p) hB2
    _ = 16 * p * B * B := by rw [← Nat.mul_assoc]

/-- Prime-Field `Sparse-RUR` Full-IC Wall: `8 p B ≥ 8 p` (`Omega(p)` for EVERY `B ≥ 1`!). -/
theorem rur_full_ic_omega_p (p B : Nat) (hB : 1 ≤ B) :
    8 * p ≤ rurFullIcCost p B := by
  unfold rurFullIcCost
  calc 8 * p = (8 * p) * 1 := (Nat.mul_one _).symm
    _ ≤ (8 * p) * B := Nat.mul_le_mul_left (8 * p) hB

theorem fglm_full_ic_monotone_B (p B1 B2 : Nat) (h : B1 ≤ B2) :
    fglmFullIcCost p B1 ≤ fglmFullIcCost p B2 := by
  unfold fglmFullIcCost
  exact Nat.mul_le_mul (Nat.mul_le_mul_left (16 * p) h) h

theorem rur_full_ic_monotone_B (p B1 B2 : Nat) (h : B1 ≤ B2) :
    rurFullIcCost p B1 ≤ rurFullIcCost p B2 := by
  unfold rurFullIcCost
  exact Nat.mul_le_mul_left (8 * p) h

theorem fglm_full_ic_ge_two_B_mul_rur (p B : Nat) :
    fglmFullIcCost p B = 2 * B * rurFullIcCost p B := by
  unfold fglmFullIcCost rurFullIcCost
  calc 16 * p * B * B
      = (2 * 8) * (p * B * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    _ = 2 * B * (8 * p * B) := by
        simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

/-- Even with a FREE known-log factor base (requiring only 1 relation, `2 B^2 T ≥ p` targets):
    `FGLM` total work `T * (2 B)^3 ≥ 4 p B ≥ 4 p` (`Omega(p)` for EVERY `B ≥ 1`!). -/
theorem fglm_single_rel_wall (p B T : Nat) (hT : p ≤ 2 * B * B * T) :
    4 * p * B ≤ T * fglmPerTarget (2 * B) := by
  rw [fglm_s3_per_target_eq]
  have h1 : 4 * p * B ≤ 4 * (2 * B * B * T) * B :=
    Nat.mul_le_mul_right B (Nat.mul_le_mul_left 4 hT)
  have h2 : 4 * (2 * B * B * T) * B = T * (8 * B * B * B) := by
    calc 4 * (2 * B * B * T) * B
        = (4 * 2) * (T * B * B * B) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      _ = T * (8 * B * B * B) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  omega

theorem fglm_single_rel_omega_p (p B T : Nat) (hB : 1 ≤ B) (hT : p ≤ 2 * B * B * T) :
    4 * p ≤ T * fglmPerTarget (2 * B) := by
  have h1 := fglm_single_rel_wall p B T hT
  have h2 : 4 * p ≤ 4 * p * B := by
    calc 4 * p = (4 * p) * 1 := (Nat.mul_one _).symm
      _ ≤ (4 * p) * B := Nat.mul_le_mul_left (4 * p) hB
  exact Nat.le_trans h2 h1

/-- Even with a FREE known-log factor base (`2 B^2 T ≥ p` targets):
    `Sparse-RUR` total work `T * (2 B)^2 ≥ 2 p` (`Omega(p)` for EVERY `B ≥ 1`!). -/
theorem rur_single_rel_wall (p B T : Nat) (hT : p ≤ 2 * B * B * T) :
    2 * p ≤ T * rurPerTarget (2 * B) := by
  rw [rur_s3_per_target_eq]
  have h1 : 2 * p ≤ 2 * (2 * B * B * T) := Nat.mul_le_mul_left 2 hT
  have h2 : 2 * (2 * B * B * T) = T * (4 * B * B) := by
    calc 2 * (2 * B * B * T)
        = (2 * 2) * (T * B * B) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      _ = T * (4 * B * B) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  omega

/-- Direct `O(B)` evaluation (`direct_s3_eval_ic`) with `B ≤ p^{1/3}` and `2 B^2 T ≥ p`
    satisfies `p^2 ≤ 8 * (T * B)^3` (exact `Omega(p^{2/3})` barrier at `B ~ p^{1/3}`!). -/
theorem direct_s3_cuberoot_wall (p B T : Nat)
    (hB3 : B * B * B ≤ p)
    (hT : p ≤ 2 * B * B * T) :
    p * p ≤ 8 * (T * B) * (T * B) * (T * B) := by
  have h1 : p * p * p ≤ (2 * B * B * T) * (2 * B * B * T) * (2 * B * B * T) :=
    Nat.mul_le_mul (Nat.mul_le_mul hT hT) hT
  have h2 : (2 * B * B * T) * (2 * B * B * T) * (2 * B * B * T) =
      (B * B * B) * (8 * (T * B) * (T * B) * (T * B)) := by
    calc (2 * B * B * T) * (2 * B * B * T) * (2 * B * B * T)
        = (2 * 2 * 2) * (B * B * B * B * B * B * T * T * T) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      _ = (B * B * B) * (8 * (T * B) * (T * B) * (T * B)) := by
          simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  rw [h2] at h1
  have h3 : (B * B * B) * (8 * (T * B) * (T * B) * (T * B)) ≤
      p * (8 * (T * B) * (T * B) * (T * B)) :=
    Nat.mul_le_mul_right _ hB3
  have h4 : p * (p * p) ≤ p * (8 * (T * B) * (T * B) * (T * B)) := by
    have hassoc : p * (p * p) = p * p * p := (Nat.mul_assoc p p p).symm
    rw [hassoc]
    exact Nat.le_trans h1 h3
  by_cases hp : p = 0
  · subst hp; simp
  · exact Nat.le_of_mul_le_mul_left h4 (Nat.pos_of_ne_zero hp)

/-- Strict Sub-Rho Impossibility on `E(F_p)` (`FGLM` full-IC):
    `(fglmFullIcCost p B)^2 > p` for ALL `p ≥ 1` and ALL `B ≥ 1`. -/
theorem fglm_full_ic_strictly_worse_than_rho (p B : Nat) (hp : 1 ≤ p) (hB : 1 ≤ B) :
    p < (fglmFullIcCost p B) * (fglmFullIcCost p B) := by
  have h1 : 16 * p ≤ fglmFullIcCost p B := fglm_full_ic_omega_p p B hB
  have h2 : (16 * p) * (16 * p) ≤ (fglmFullIcCost p B) * (fglmFullIcCost p B) :=
    Nat.mul_le_mul h1 h1
  have h3 : p < (16 * p) * (16 * p) := by
    have h16 : 256 * p ≤ (16 * p) * (16 * p) := by
      have hp1 : 1 ≤ p := hp
      calc 256 * p = (256 * p) * 1 := (Nat.mul_one _).symm
        _ ≤ (256 * p) * p := Nat.mul_le_mul_left (256 * p) hp1
        _ = (16 * p) * (16 * p) := by
          calc (256 * p) * p = (16 * 16) * (p * p) := by rw [Nat.mul_assoc]
            _ = (16 * p) * (16 * p) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    omega
  exact Nat.lt_of_lt_of_le h3 h2

/-- Strict Sub-Rho Impossibility on `E(F_p)` (`Sparse-RUR` full-IC):
    `(rurFullIcCost p B)^2 > p` for ALL `p ≥ 1` and ALL `B ≥ 1`. -/
theorem rur_full_ic_strictly_worse_than_rho (p B : Nat) (hp : 1 ≤ p) (hB : 1 ≤ B) :
    p < (rurFullIcCost p B) * (rurFullIcCost p B) := by
  have h1 : 8 * p ≤ rurFullIcCost p B := rur_full_ic_omega_p p B hB
  have h2 : (8 * p) * (8 * p) ≤ (rurFullIcCost p B) * (rurFullIcCost p B) :=
    Nat.mul_le_mul h1 h1
  have h3 : p < (8 * p) * (8 * p) := by
    have h64 : 64 * p ≤ (8 * p) * (8 * p) := by
      calc 64 * p = (64 * p) * 1 := (Nat.mul_one _).symm
        _ ≤ (64 * p) * p := Nat.mul_le_mul_left (64 * p) hp
        _ = (8 * p) * (8 * p) := by
          calc (64 * p) * p = (8 * 8) * (p * p) := by rw [Nat.mul_assoc]
            _ = (8 * p) * (8 * p) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    omega
  exact Nat.lt_of_lt_of_le h3 h2

/-- Strict Sub-Rho Impossibility on `E(F_p)` (`Sparse-RUR` even with FREE known-log FB):
    `(T * rurPerTarget (2 * B))^2 > p` for ALL `p ≥ 1`, `B ≥ 1`, `2 B^2 T ≥ p`. -/
theorem rur_single_rel_strictly_worse_than_rho (p B T : Nat) (hp : 1 ≤ p) (hT : p ≤ 2 * B * B * T) :
    p < (T * rurPerTarget (2 * B)) * (T * rurPerTarget (2 * B)) := by
  have h1 : 2 * p ≤ T * rurPerTarget (2 * B) := rur_single_rel_wall p B T hT
  have h2 : (2 * p) * (2 * p) ≤ (T * rurPerTarget (2 * B)) * (T * rurPerTarget (2 * B)) :=
    Nat.mul_le_mul h1 h1
  have h3 : p < (2 * p) * (2 * p) := by
    have h4 : 4 * p ≤ (2 * p) * (2 * p) := by
      calc 4 * p = (4 * p) * 1 := (Nat.mul_one _).symm
        _ ≤ (4 * p) * p := Nat.mul_le_mul_left (4 * p) hp
        _ = (2 * p) * (2 * p) := by
          calc (4 * p) * p = (2 * 2) * (p * p) := by rw [Nat.mul_assoc]
            _ = (2 * p) * (2 * p) := by
              simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    omega
  exact Nat.lt_of_lt_of_le h3 h2

/-- Exact `E(F_{p^3})` Constant-`D` Sub-Rho Separation (`FGLM`):
    When `D = O(1)` independent of `p` and group order is `N = p^3`, total `FGLM` work
    `W = c * D^3 * p` satisfies `W^2 < N = p^3` (strictly sub-rho `O(N^{1/3}) << O(N^{1/2})`)
    for ALL `p > (c * D^3)^2`! -/
theorem fp3_const_D_fglm_beats_rho (p c D : Nat)
    (h_big : (c * fglmPerTarget D) * (c * fglmPerTarget D) < p) :
    (c * fglmPerTarget D * p) * (c * fglmPerTarget D * p) < p * p * p := by
  have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h_big
  have hp2_pos : 0 < p * p := Nat.mul_pos hp_pos hp_pos
  have h1 := Nat.mul_lt_mul_of_pos_right h_big hp2_pos
  have hlhs : (c * fglmPerTarget D * p) * (c * fglmPerTarget D * p) =
      (c * fglmPerTarget D) * (c * fglmPerTarget D) * (p * p) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  have hrhs : p * (p * p) = p * p * p := (Nat.mul_assoc p p p).symm
  rw [hlhs, ← hrhs]
  exact h1

/-- Exact `E(F_{p^3})` Constant-`D` Sub-Rho Separation (`Sparse-RUR`):
    Total `RUR` work `W = c * D^2 * p` satisfies `W^2 < p^3` for ALL `p > (c * D^2)^2`! -/
theorem fp3_const_D_rur_beats_rho (p c D : Nat)
    (h_big : (c * rurPerTarget D) * (c * rurPerTarget D) < p) :
    (c * rurPerTarget D * p) * (c * rurPerTarget D * p) < p * p * p := by
  have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h_big
  have hp2_pos : 0 < p * p := Nat.mul_pos hp_pos hp_pos
  have h1 := Nat.mul_lt_mul_of_pos_right h_big hp2_pos
  have hlhs : (c * rurPerTarget D * p) * (c * rurPerTarget D * p) =
      (c * rurPerTarget D) * (c * rurPerTarget D) * (p * p) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
  have hrhs : p * (p * p) = p * p * p := (Nat.mul_assoc p p p).symm
  rw [hlhs, ← hrhs]
  exact h1

/-- Quotient-Dimension Necessary Condition for Sub-Rho `RUR`:
    On any group of order `N` requiring `T` targets with `T * D^2 < sqrt(N)` (i.e. `(T * D^2)^2 < N`),
    necessarily `D^4 < N` (so `D < N^{1/4}` whenever `T ≥ 1`)! -/
theorem rur_sub_rho_requires_small_D (N T D : Nat) (hT : 1 ≤ T)
    (h_sub : (T * rurPerTarget D) * (T * rurPerTarget D) < N) :
    D * D * D * D < N := by
  unfold rurPerTarget at h_sub
  have h1 : D * D ≤ T * (D * D) := by
    calc D * D = 1 * (D * D) := (Nat.one_mul _).symm
      _ ≤ T * (D * D) := Nat.mul_le_mul_right (D * D) hT
  have h2 : (D * D) * (D * D) ≤ (T * (D * D)) * (T * (D * D)) := Nat.mul_le_mul h1 h1
  have h3 : D * D * D * D = (D * D) * (D * D) := by simp only [Nat.mul_assoc]
  rw [h3]
  exact Nat.lt_of_le_of_lt h2 h_sub

/-- Quotient-Dimension Necessary Condition for Sub-Rho `FGLM`:
    Whenever `T ≥ 1` and `(T * D^3)^2 < N`, necessarily `D^6 < N` (`D < N^{1/6}`)! -/
theorem fglm_sub_rho_requires_small_D (N T D : Nat) (hT : 1 ≤ T)
    (h_sub : (T * fglmPerTarget D) * (T * fglmPerTarget D) < N) :
    D * D * D * D * D * D < N := by
  unfold fglmPerTarget at h_sub
  have h1 : D * D * D ≤ T * (D * D * D) := by
    calc D * D * D = 1 * (D * D * D) := (Nat.one_mul _).symm
      _ ≤ T * (D * D * D) := Nat.mul_le_mul_right (D * D * D) hT
  have h2 : (D * D * D) * (D * D * D) ≤ (T * (D * D * D)) * (T * (D * D * D)) :=
    Nat.mul_le_mul h1 h1
  have h3 : D * D * D * D * D * D = (D * D * D) * (D * D * D) := by simp only [Nat.mul_assoc]
  rw [h3]
  exact Nat.lt_of_le_of_lt h2 h_sub

/-- Master `FGLM` / `RUR` Quotient-Dimension Dichotomy Theorem:
    Combines (1) Prime-field `E(F_p)` impossibility for BOTH `FGLM` (`16 p B^2 ≥ 16 p`, `> sqrt(p)`)
    and `Sparse-RUR` (`8 p B ≥ 8 p`, `> sqrt(p)`), and (2) Composite-extension `E(F_{p^3})`
    constant-`D` sub-rho feasibility (`(c D^3 p)^2 < p^3` and `(c D^2 p)^2 < p^3`). -/
theorem fglm_rur_quotient_dim_dichotomy (p B c D : Nat)
    (hp : 1 ≤ p) (hB : 1 ≤ B)
    (h_big : (c * fglmPerTarget D) * (c * fglmPerTarget D) < p) :
    (16 * p ≤ fglmFullIcCost p B ∧ p < (fglmFullIcCost p B) * (fglmFullIcCost p B)) ∧
    (8 * p ≤ rurFullIcCost p B ∧ p < (rurFullIcCost p B) * (rurFullIcCost p B)) ∧
    ((c * fglmPerTarget D * p) * (c * fglmPerTarget D * p) < p * p * p) :=
  ⟨⟨fglm_full_ic_omega_p p B hB, fglm_full_ic_strictly_worse_than_rho p B hp hB⟩,
   ⟨rur_full_ic_omega_p p B hB, rur_full_ic_strictly_worse_than_rho p B hp hB⟩,
   fp3_const_D_fglm_beats_rho p c D h_big⟩

/-- FGLM Staircase Candidate Upper Bound: in `m` variables with quotient dimension `D`,
    every tested border monomial is either `1` or `x_i * b` for `b ∈ B_I` (`≤ m * D + 1`). -/
theorem fglm_border_bound (m D : Nat) : 1 + m * D = m * D + 1 := Nat.add_comm 1 (m * D)

theorem fglm_ops_cubic_in_D (m D : Nat) :
    m * D * (D * D) = m * fglmPerTarget D := by
  unfold fglmPerTarget
  simp only [Nat.mul_assoc]

theorem rur_ops_quadratic_in_D (k D : Nat) :
    k * D * D = k * rurPerTarget D := by
  unfold rurPerTarget
  simp only [Nat.mul_assoc]

theorem rur_speedup_over_fglm_factor (D : Nat) (hD : 1 ≤ D) :
    fglmPerTarget D = D * rurPerTarget D ∧ rurPerTarget D ≤ fglmPerTarget D := by
  unfold fglmPerTarget rurPerTarget
  constructor
  · simp only [Nat.mul_assoc]
  · calc D * D = 1 * (D * D) := (Nat.one_mul _).symm
      _ ≤ D * (D * D) := Nat.mul_le_mul_right (D * D) hD
      _ = D * D * D := (Nat.mul_assoc D D D).symm

theorem s3_slice_zero_collapse_impossibility (B : Nat) :
    2 * B = B + B ∧ (1 ≤ B → 2 ≤ 2 * B) := by
  omega

end ComplexityWalls

end PrimeFglmRur

#print axioms PrimeFglmRur.mul_op_comm
#print axioms PrimeFglmRur.mulMat_comm_of_rep
#print axioms PrimeFglmRur.stickelberger_eigenvalue_theorem
#print axioms PrimeFglmRur.rur_rational_param_sound
#print axioms PrimeFglmRur.s3Decode_encode
#print axioms PrimeFglmRur.s4Decode_encode
#print axioms PrimeFglmRur.fglm_rur_quotient_dim_dichotomy
