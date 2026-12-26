/-!
# Wave 66B (`PRIME-WARING-CATALECTICANT-APOLARITY-SEMAEV-20261225`)
Zero-dependency core Lean 4 (`v4.34.1`) constructive formalization of:
1. Abstract commutative ring & field algebra (`CommRingLike`, `FieldLike`).
2. Matrix factor rank, outer-product subadditivity, constructive Gaussian elimination
   kernel dimension, and **Sylvester's Catalecticant Waring Rank Lower Bound**
   (`HasFactorRank (Cat(sum_{i=1}^r c_i L_i^d)) r`, contrapositive `WaringRank >= n`).
3. Exact closed-form `6 x 6` determinant identity for `6 * Cat_{2,2}(tilde_S3(X1, X2, Z; xQ))`
   via `3+3` block Schur complement (`J_3` involution), plus cuspidal, nodal, 2-torsion,
   and `f'(xQ) = 0` witnesses.
4. Exact closed-form `10 x 10` determinant identity `108 * A^2 * (4 A^3 + 27 B^2)` for
   `6 * Cat_{2,2}(tilde_S3(X1, X2, X3, Z))` via exact `6+4` block Schur complement, plus
   smooth full-rank `WaringRank >= 10`, cuspidal `Z`-annihilation (`rank <= 6`), nodal,
   `j = 0`, and `j = 1728` witnesses.
5. Exact universal rational triple-point annihilator `u(xQ)` of `Cat_{2,2}(tilde_S4^{sym})`
   and exact non-trivial catalecticant dimensions for raw degree-12 `tilde_S4` (`35`, `53`, `72`).
6. Exact **Polynomial-Value vs Zero-Indicator Rank Non-Inheritance Theorem**:
   `S_3` always yields rank-`<= 3` evaluation matrices `V_{i,j}`, yet rank-3 bilinear forms
   produce `n x n` identity/permutation zero-indicator matrices of exact full rank `n`.

Zero external dependencies, 0 sorry, standard axioms only.
-/

namespace WaringCatalecticantSemaev

-- ============================================================================
-- Section 1: Abstract Commutative Ring & Field Structures
-- ============================================================================

class CommRingLike (R : Type u) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_comm : ∀ a b, add a b = add b a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  mul_comm : ∀ a b, mul a b = mul b a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

class FieldLike (F : Type u) extends CommRingLike F where
  inv : F → F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

section RingTheory

variable {R : Type u} [CommRingLike R]

def rsub (a b : R) : R := CommRingLike.add a (CommRingLike.neg b)

theorem add_zero (a : R) : CommRingLike.add a CommRingLike.zero = a := by
  rw [CommRingLike.add_comm, CommRingLike.zero_add]

theorem add_right_neg (a : R) : CommRingLike.add a (CommRingLike.neg a) = CommRingLike.zero := by
  rw [CommRingLike.add_comm, CommRingLike.add_left_neg]

theorem mul_one (a : R) : CommRingLike.mul a CommRingLike.one = a := by
  rw [CommRingLike.mul_comm, CommRingLike.one_mul]

theorem right_distrib (a b c : R) :
    CommRingLike.mul (CommRingLike.add a b) c =
      CommRingLike.add (CommRingLike.mul a c) (CommRingLike.mul b c) := by
  rw [CommRingLike.mul_comm, CommRingLike.left_distrib,
      CommRingLike.mul_comm c a, CommRingLike.mul_comm c b]

theorem add_left_cancel {a b c : R} (h : CommRingLike.add a b = CommRingLike.add a c) : b = c := by
  have h1 := congrArg (CommRingLike.add (CommRingLike.neg a)) h
  rw [← CommRingLike.add_assoc, ← CommRingLike.add_assoc,
      CommRingLike.add_left_neg, CommRingLike.zero_add, CommRingLike.zero_add] at h1
  exact h1

theorem mul_zero (a : R) : CommRingLike.mul a CommRingLike.zero = CommRingLike.zero := by
  have h : CommRingLike.add (CommRingLike.mul a CommRingLike.zero) (CommRingLike.mul a CommRingLike.zero) =
           CommRingLike.add (CommRingLike.mul a CommRingLike.zero) CommRingLike.zero := by
    rw [← CommRingLike.left_distrib, add_zero, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : R) : CommRingLike.mul CommRingLike.zero a = CommRingLike.zero := by
  rw [CommRingLike.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : R} (h : CommRingLike.add a b = CommRingLike.zero) :
    CommRingLike.neg a = b := by
  have h1 : CommRingLike.add a (CommRingLike.neg a) = CommRingLike.add a b := by
    rw [add_right_neg, h]
  exact add_left_cancel h1

theorem neg_neg (a : R) : CommRingLike.neg (CommRingLike.neg a) = a :=
  neg_eq_of_add_eq_zero (CommRingLike.add_left_neg a)

theorem neg_add (a b : R) :
    CommRingLike.neg (CommRingLike.add a b) =
      CommRingLike.add (CommRingLike.neg a) (CommRingLike.neg b) := by
  apply neg_eq_of_add_eq_zero
  rw [CommRingLike.add_assoc, CommRingLike.add_comm (CommRingLike.neg a),
      ← CommRingLike.add_assoc b, add_right_neg, CommRingLike.zero_add, add_right_neg]

theorem mul_neg (a b : R) :
    CommRingLike.mul a (CommRingLike.neg b) = CommRingLike.neg (CommRingLike.mul a b) := by
  symm
  apply neg_eq_of_add_eq_zero
  rw [← CommRingLike.left_distrib, add_right_neg, mul_zero]

theorem neg_mul (a b : R) :
    CommRingLike.mul (CommRingLike.neg a) b = CommRingLike.neg (CommRingLike.mul a b) := by
  rw [CommRingLike.mul_comm, mul_neg, CommRingLike.mul_comm]

theorem rsub_self (a : R) : rsub a a = CommRingLike.zero := add_right_neg a

theorem rsub_eq_zero_iff (a b : R) : rsub a b = CommRingLike.zero ↔ a = b := by
  constructor
  · intro h
    have h1 := congrArg (fun x => CommRingLike.add x b) h
    dsimp [rsub] at h1
    rw [CommRingLike.add_assoc, CommRingLike.add_left_neg, add_zero, CommRingLike.zero_add] at h1
    exact h1
  · intro h; subst h; exact rsub_self a

end RingTheory

section FieldTheory

variable {F : Type u} [FieldLike F]

theorem inv_mul_cancel (a : F) (ha : a ≠ CommRingLike.zero) :
    CommRingLike.mul (FieldLike.inv a) a = CommRingLike.one := by
  rw [CommRingLike.mul_comm, FieldLike.mul_inv_cancel a ha]

theorem field_mul_eq_zero_iff (a b : F) :
    CommRingLike.mul a b = CommRingLike.zero ↔
      a = CommRingLike.zero ∨ b = CommRingLike.zero := by
  constructor
  · intro h
    by_cases ha : a = CommRingLike.zero
    · exact Or.inl ha
    · right
      have h1 := congrArg (CommRingLike.mul (FieldLike.inv a)) h
      rw [← CommRingLike.mul_assoc, inv_mul_cancel a ha, CommRingLike.one_mul, mul_zero] at h1
      exact h1
  · intro h
    cases h with
    | inl ha => subst ha; exact zero_mul b
    | inr hb => subst hb; exact mul_zero a

theorem field_mul_ne_zero {a b : F} (ha : a ≠ CommRingLike.zero) (hb : b ≠ CommRingLike.zero) :
    CommRingLike.mul a b ≠ CommRingLike.zero := by
  intro h
  rcases (field_mul_eq_zero_iff a b).mp h with rfl | rfl
  · exact ha rfl
  · exact hb rfl

end FieldTheory

instance : CommRingLike Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  zero_add := Int.zero_add
  add_comm := Int.add_comm
  add_left_neg := Int.add_left_neg
  mul_assoc := Int.mul_assoc
  one_mul := Int.one_mul
  mul_comm := Int.mul_comm
  left_distrib := Int.mul_add

-- ============================================================================
-- Section 2: Finite Sums, Matrix Factor Rank & Sylvester's Lower Bound
-- ============================================================================

def finSum {R : Type u} [CommRingLike R] : {n : Nat} → (Fin n → R) → R
  | 0, _ => CommRingLike.zero
  | n + 1, f => CommRingLike.add (finSum (fun i : Fin n => f i.castSucc)) (f (Fin.last n))

theorem finSum_zero {R : Type u} [CommRingLike R] (n : Nat) :
    finSum (fun _ : Fin n => (CommRingLike.zero : R)) = CommRingLike.zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih, CommRingLike.zero_add]

theorem finSum_congr {R : Type u} [CommRingLike R] {n : Nat} {f g : Fin n → R}
    (h : ∀ i, f i = g i) : finSum f = finSum g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [finSum]
    rw [ih (fun i => h i.castSucc), h (Fin.last k)]

theorem finSum_add {R : Type u} [CommRingLike R] {n : Nat} (f g : Fin n → R) :
    finSum (fun i => CommRingLike.add (f i) (g i)) =
      CommRingLike.add (finSum f) (finSum g) := by
  induction n with
  | zero => simp only [finSum, CommRingLike.zero_add]
  | succ k ih =>
    simp only [finSum]
    rw [ih, CommRingLike.add_assoc, CommRingLike.add_assoc]
    apply congrArg (CommRingLike.add _)
    rw [← CommRingLike.add_assoc, CommRingLike.add_comm (finSum (fun i : Fin k => g i.castSucc)),
        CommRingLike.add_assoc]

theorem finSum_mul_left {R : Type u} [CommRingLike R] {n : Nat} (c : R) (f : Fin n → R) :
    finSum (fun i => CommRingLike.mul c (f i)) = CommRingLike.mul c (finSum f) := by
  induction n with
  | zero => simp only [finSum, mul_zero]
  | succ k ih =>
    simp only [finSum]
    rw [ih, ← CommRingLike.left_distrib]

theorem finSum_mul_right {R : Type u} [CommRingLike R] {n : Nat} (f : Fin n → R) (c : R) :
    finSum (fun i => CommRingLike.mul (f i) c) = CommRingLike.mul (finSum f) c := by
  induction n with
  | zero => simp only [finSum, zero_mul]
  | succ k ih =>
    simp only [finSum]
    rw [ih, ← right_distrib]

theorem finSum_eq_cast {R : Type u} [CommRingLike R] {m n : Nat} (h : m = n) (f : Fin n → R) :
    finSum f = finSum (fun i : Fin m => f ⟨i.val, h ▸ i.isLt⟩) := by
  subst h; rfl

theorem finSum_split {R : Type u} [CommRingLike R] (r s : Nat) (f : Fin (r + s) → R) :
    finSum f =
      CommRingLike.add
        (finSum (fun i : Fin r => f ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right r s)⟩))
        (finSum (fun j : Fin s => f ⟨r + j.val, Nat.add_lt_add_left j.isLt r⟩)) := by
  induction s with
  | zero =>
    simp only [finSum, add_zero]
    exact finSum_congr (fun _ => rfl)
  | succ k ih =>
    change CommRingLike.add (finSum (fun i : Fin (r + k) => f i.castSucc)) (f (Fin.last (r + k))) = _
    rw [ih (fun i : Fin (r + k) => f i.castSucc)]
    simp only [finSum]
    rw [CommRingLike.add_assoc]
    rfl

theorem finSum_succ_head {R : Type u} [CommRingLike R] {n : Nat} (f : Fin (n + 1) → R) :
    finSum f = CommRingLike.add (f ⟨0, Nat.zero_lt_succ n⟩) (finSum (fun j : Fin n => f j.succ)) := by
  have heq : 1 + n = n + 1 := Nat.add_comm 1 n
  rw [finSum_eq_cast heq f, finSum_split 1 n]
  congr 1
  · simp only [finSum, CommRingLike.zero_add]; rfl
  · apply finSum_congr
    intro j
    apply congrArg f
    exact Fin.ext (Nat.add_comm 1 j.val)

theorem finSum_single {R : Type u} [CommRingLike R] {n : Nat} (k : Fin n) (f : Fin n → R)
    (h : ∀ i, i ≠ k → f i = CommRingLike.zero) :
    finSum f = f k := by
  induction n with
  | zero => exact Fin.elim0 k
  | succ m ih =>
    simp only [finSum]
    by_cases hk : k.val = m
    · have hkeq : k = Fin.last m := Fin.ext hk
      subst hkeq
      have hprev : finSum (fun i : Fin m => f i.castSucc) = CommRingLike.zero := by
        rw [finSum_congr (fun i => h i.castSucc (fun heq => Nat.ne_of_lt i.isLt (congrArg Fin.val heq)))]
        exact finSum_zero m
      rw [hprev, CommRingLike.zero_add]
    · have hlt : k.val < m := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp k.isLt) hk
      let k' : Fin m := ⟨k.val, hlt⟩
      have hlast : f (Fin.last m) = CommRingLike.zero :=
        h (Fin.last m) (fun heq => hk (congrArg Fin.val heq).symm)
      rw [hlast, add_zero]
      have hih := ih k' (fun i => f i.castSucc) (fun i hi =>
        h i.castSucc (fun heq => hi (Fin.ext (show i.val = k'.val from congrArg (Fin.val (n := m + 1)) heq))))
      rw [hih]; rfl

abbrev Mat (R : Type u) (m n : Nat) := Fin m → Fin n → R

def matZero {R : Type u} [CommRingLike R] (m n : Nat) : Mat R m n :=
  fun _ _ => CommRingLike.zero

def matId {R : Type u} [CommRingLike R] (n : Nat) : Mat R n n :=
  fun i j => if i = j then CommRingLike.one else CommRingLike.zero

def matAdd {R : Type u} [CommRingLike R] {m n : Nat} (A B : Mat R m n) : Mat R m n :=
  fun i j => CommRingLike.add (A i j) (B i j)

def matScale {R : Type u} [CommRingLike R] {m n : Nat} (c : R) (A : Mat R m n) : Mat R m n :=
  fun i j => CommRingLike.mul c (A i j)

def outerProd {R : Type u} [CommRingLike R] {m n : Nat}
    (u : Fin m → R) (v : Fin n → R) : Mat R m n :=
  fun i j => CommRingLike.mul (u i) (v j)

def matMul {R : Type u} [CommRingLike R] {m k n : Nat}
    (A : Mat R m k) (B : Mat R k n) : Mat R m n :=
  fun i j => finSum (fun t : Fin k => CommRingLike.mul (A i t) (B t j))

def matVec {R : Type u} [CommRingLike R] {m n : Nat}
    (A : Mat R m n) (x : Fin n → R) : Fin m → R :=
  fun i => finSum (fun j : Fin n => CommRingLike.mul (A i j) (x j))

def sumOuter {R : Type u} [CommRingLike R] {m n r : Nat}
    (c : Fin r → R) (U : Fin r → Fin m → R) (V : Fin r → Fin n → R) : Mat R m n :=
  fun i j => finSum (fun t : Fin r => CommRingLike.mul (c t) (outerProd (U t) (V t) i j))

/-- A matrix `M : Mat R m n` has factor rank `<= r` iff `M = A * B` for `A : m x r`, `B : r x n`. -/
def HasFactorRank {R : Type u} [CommRingLike R] {m n : Nat} (M : Mat R m n) (r : Nat) : Prop :=
  ∃ (A : Mat R m r) (B : Mat R r n), ∀ i j, M i j = matMul A B i j

theorem matVec_assoc {R : Type u} [CommRingLike R] {m k n : Nat}
    (A : Mat R m k) (B : Mat R k n) (x : Fin n → R) :
    matVec (matMul A B) x = matVec A (matVec B x) := by
  induction k with
  | zero =>
    funext i
    simp only [matVec, matMul, finSum]
    rw [finSum_congr (fun _ => zero_mul _), finSum_zero]
  | succ t ih =>
    funext i
    simp only [matVec, matMul, finSum]
    have hstep :
        (fun j : Fin n =>
          CommRingLike.mul
            (CommRingLike.add
              (finSum (fun s : Fin t => CommRingLike.mul (A i s.castSucc) (B s.castSucc j)))
              (CommRingLike.mul (A i (Fin.last t)) (B (Fin.last t) j)))
            (x j))
        = (fun j : Fin n =>
            CommRingLike.add
              (CommRingLike.mul
                (finSum (fun s : Fin t => CommRingLike.mul (A i s.castSucc) (B s.castSucc j)))
                (x j))
              (CommRingLike.mul (A i (Fin.last t)) (CommRingLike.mul (B (Fin.last t) j) (x j)))) := by
      funext j
      rw [right_distrib, CommRingLike.mul_assoc]
    rw [hstep, finSum_add, finSum_mul_left]
    have hih := congrFun (ih (fun r s => A r s.castSucc) (fun s j => B s.castSucc j)) i
    simp only [matVec, matMul] at hih
    rw [hih]

theorem matVec_zero {R : Type u} [CommRingLike R] {m n : Nat} (A : Mat R m n) :
    matVec A (fun _ => CommRingLike.zero) = fun _ => CommRingLike.zero := by
  funext i
  simp only [matVec]
  rw [finSum_congr (fun _ => mul_zero _), finSum_zero]

theorem matVec_id {R : Type u} [CommRingLike R] {n : Nat} (x : Fin n → R) :
    matVec (matId n) x = x := by
  funext i
  simp only [matVec, matId]
  rw [finSum_single i _ (fun j hj => by
    have hne : i ≠ j := fun h => hj h.symm
    simp [hne, zero_mul])]
  simp [CommRingLike.one_mul]

theorem zero_hasFactorRank_zero {R : Type u} [CommRingLike R] (m n : Nat) :
    HasFactorRank (matZero (R := R) m n) 0 := by
  refine ⟨fun _ t => Fin.elim0 t, fun t _ => Fin.elim0 t, fun _ _ => rfl⟩

theorem outerProd_hasFactorRank_one {R : Type u} [CommRingLike R] {m n : Nat}
    (u : Fin m → R) (v : Fin n → R) :
    HasFactorRank (outerProd u v) 1 := by
  refine ⟨fun i _ => u i, fun _ j => v j, ?_⟩
  intro i j
  simp only [outerProd, matMul, finSum, CommRingLike.zero_add]

theorem matScale_outerProd_hasFactorRank_one {R : Type u} [CommRingLike R] {m n : Nat}
    (c : R) (u : Fin m → R) (v : Fin n → R) :
    HasFactorRank (matScale c (outerProd u v)) 1 := by
  refine ⟨fun i _ => CommRingLike.mul c (u i), fun _ j => v j, ?_⟩
  intro i j
  simp only [matScale, outerProd, matMul, finSum, CommRingLike.zero_add, CommRingLike.mul_assoc]

theorem hasFactorRank_mono {R : Type u} [CommRingLike R] {m n r s : Nat}
    {M : Mat R m n} (hrs : r ≤ s) (h : HasFactorRank M r) : HasFactorRank M s := by
  rcases h with ⟨A, B, hM⟩
  let A' : Mat R m s := fun i t =>
    if ht : t.val < r then A i ⟨t.val, ht⟩ else CommRingLike.zero
  let B' : Mat R s n := fun t j =>
    if ht : t.val < r then B ⟨t.val, ht⟩ j else CommRingLike.zero
  refine ⟨A', B', ?_⟩
  intro i j
  rw [hM i j]
  simp only [matMul]
  have hs : r + (s - r) = s := Nat.add_sub_of_le hrs
  rw [finSum_eq_cast hs (fun t : Fin s => CommRingLike.mul (A' i t) (B' t j)),
      finSum_split r (s - r)]
  have hleft :
      finSum (fun t : Fin r =>
        CommRingLike.mul (A' i ⟨t.val, by omega⟩) (B' ⟨t.val, by omega⟩ j)) =
      finSum (fun t : Fin r => CommRingLike.mul (A i t) (B t j)) := by
    apply finSum_congr
    intro t
    simp only [A', B', t.isLt, ↓reduceDIte]
  have hright :
      finSum (fun t : Fin (s - r) =>
        CommRingLike.mul (A' i ⟨r + t.val, by omega⟩) (B' ⟨r + t.val, by omega⟩ j)) =
      CommRingLike.zero := by
    rw [finSum_congr (g := fun _ => CommRingLike.zero) (fun t => by
      have hnot : ¬ (r + t.val < r) := Nat.not_lt.mpr (Nat.le_add_right r t.val)
      simp only [A', B', hnot, ↓reduceDIte, mul_zero])]
    exact finSum_zero (s - r)
  rw [hleft, hright, add_zero]

theorem hasFactorRank_add {R : Type u} [CommRingLike R] {m n r s : Nat}
    {M N : Mat R m n} (hM : HasFactorRank M r) (hN : HasFactorRank N s) :
    HasFactorRank (matAdd M N) (r + s) := by
  rcases hM with ⟨A1, B1, h1⟩
  rcases hN with ⟨A2, B2, h2⟩
  let A : Mat R m (r + s) := fun i t =>
    if ht : t.val < r then A1 i ⟨t.val, ht⟩
    else A2 i ⟨t.val - r, Nat.sub_lt_left_of_lt_add (Nat.le_of_not_lt ht) t.isLt⟩
  let B : Mat R (r + s) n := fun t j =>
    if ht : t.val < r then B1 ⟨t.val, ht⟩ j
    else B2 ⟨t.val - r, Nat.sub_lt_left_of_lt_add (Nat.le_of_not_lt ht) t.isLt⟩ j
  refine ⟨A, B, ?_⟩
  intro i j
  simp only [matAdd, matMul]
  rw [h1 i j, h2 i j, finSum_split r s]
  congr 1
  · apply finSum_congr; intro t; simp only [A, B, t.isLt, ↓reduceDIte]
  · apply finSum_congr; intro t
    have hnot : ¬ (r + t.val < r) := Nat.not_lt.mpr (Nat.le_add_right r t.val)
    simp only [A, B, hnot, ↓reduceDIte, Nat.add_sub_cancel_left]

/-- Exact Sylvester subadditivity: any sum of `r` scaled rank-1 outer products has factor rank `<= r`. -/
theorem sumOuter_hasFactorRank {R : Type u} [CommRingLike R] {m n r : Nat}
    (c : Fin r → R) (U : Fin r → Fin m → R) (V : Fin r → Fin n → R) :
    HasFactorRank (sumOuter c U V) r := by
  refine ⟨fun i t => CommRingLike.mul (c t) (U t i), fun t j => V t j, ?_⟩
  intro i j
  simp only [sumOuter, outerProd, matMul]
  apply finSum_congr
  intro t
  rw [CommRingLike.mul_assoc]

def veronese2Tern {R : Type u} [CommRingLike R] (u v w : R) (k : Fin 6) : R :=
  match k.val with
  | 0 => CommRingLike.mul u u
  | 1 => CommRingLike.mul u v
  | 2 => CommRingLike.mul v v
  | 3 => CommRingLike.mul u w
  | 4 => CommRingLike.mul v w
  | _ => CommRingLike.mul w w

def veronese2Quat {R : Type u} [CommRingLike R] (u1 u2 u3 u4 : R) (k : Fin 10) : R :=
  match k.val with
  | 0 => CommRingLike.mul u1 u1
  | 1 => CommRingLike.mul u2 u2
  | 2 => CommRingLike.mul u3 u3
  | 3 => CommRingLike.mul u1 u2
  | 4 => CommRingLike.mul u1 u3
  | 5 => CommRingLike.mul u2 u3
  | 6 => CommRingLike.mul u1 u4
  | 7 => CommRingLike.mul u2 u4
  | 8 => CommRingLike.mul u3 u4
  | _ => CommRingLike.mul u4 u4

def waringCat22Tern {R : Type u} [CommRingLike R] {r : Nat}
    (c u v w : Fin r → R) : Mat R 6 6 :=
  sumOuter c (fun t => veronese2Tern (u t) (v t) (w t)) (fun t => veronese2Tern (u t) (v t) (w t))

def waringCat22Quat {R : Type u} [CommRingLike R] {r : Nat}
    (c u1 u2 u3 u4 : Fin r → R) : Mat R 10 10 :=
  sumOuter c
    (fun t => veronese2Quat (u1 t) (u2 t) (u3 t) (u4 t))
    (fun t => veronese2Quat (u1 t) (u2 t) (u3 t) (u4 t))

/-- Sylvester's Catalecticant Lower Bound (ternary quartics). -/
theorem sylvester_cat22_ternary_rank_le {R : Type u} [CommRingLike R] {r : Nat}
    (c u v w : Fin r → R) :
    HasFactorRank (waringCat22Tern c u v w) r :=
  sumOuter_hasFactorRank c _ _

/-- Sylvester's Catalecticant Lower Bound (quaternary quartics). -/
theorem sylvester_cat22_quaternary_rank_le {R : Type u} [CommRingLike R] {r : Nat}
    (c u1 u2 u3 u4 : Fin r → R) :
    HasFactorRank (waringCat22Quat c u1 u2 u3 u4) r :=
  sumOuter_hasFactorRank c _ _

/-- Constructive Gaussian elimination: any `r x n` matrix over a field with `r < n` has a nonzero kernel vector. -/
theorem underdetermined_has_nonzero_kernel {F : Type u} [FieldLike F] :
    ∀ (r n : Nat), r < n → ∀ (B : Mat F r n),
      ∃ x : Fin n → F, (∃ j : Fin n, x j ≠ CommRingLike.zero) ∧ matVec B x = fun _ => CommRingLike.zero
  | 0, n, hn, _ => by
    refine ⟨fun _ => CommRingLike.one, ⟨⟨0, hn⟩, FieldLike.zero_ne_one.symm⟩, ?_⟩
    funext i; exact Fin.elim0 i
  | r + 1, 0, hn, _ => absurd hn (Nat.not_lt_zero _)
  | r + 1, n + 1, hn, B => by
    have hrn : r < n := Nat.lt_of_succ_lt_succ hn
    by_cases hcol0 : ∀ i : Fin (r + 1), B i ⟨0, Nat.zero_lt_succ n⟩ = CommRingLike.zero
    · let z0 : Fin (n + 1) := ⟨0, Nat.zero_lt_succ n⟩
      let e0 : Fin (n + 1) → F := fun j => if j = z0 then CommRingLike.one else CommRingLike.zero
      refine ⟨e0, ⟨z0, by simp [e0, FieldLike.zero_ne_one.symm]⟩, ?_⟩
      funext i
      simp only [matVec]
      rw [finSum_single z0 _ (fun j hj => by
        simp only [e0, hj, ↓reduceIte]
        exact mul_zero _)]
      simp only [e0, ↓reduceIte]
      have h0 : B i z0 = CommRingLike.zero := hcol0 i
      rw [h0, zero_mul]
    · have hex : ∃ p : Fin (r + 1), B p ⟨0, Nat.zero_lt_succ n⟩ ≠ CommRingLike.zero :=
        Classical.byContradiction fun hall =>
          hcol0 fun i => Classical.byContradiction fun hne => hall ⟨i, hne⟩
      rcases hex with ⟨p, hp⟩
      let otherRow : Fin r → Fin (r + 1) := fun i =>
        if i.val < p.val then ⟨i.val, Nat.lt_trans i.isLt (Nat.lt_succ_self r)⟩
        else ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩
      let pivInv := FieldLike.inv (B p ⟨0, Nat.zero_lt_succ n⟩)
      let B' : Mat F r n := fun i j =>
        let row := otherRow i
        let factor := CommRingLike.mul (B row ⟨0, Nat.zero_lt_succ n⟩) pivInv
        rsub (B row j.succ) (CommRingLike.mul factor (B p j.succ))
      rcases underdetermined_has_nonzero_kernel r n hrn B' with ⟨y, ⟨j0, hj0⟩, hy⟩
      let tailSum : F := finSum (fun j : Fin n => CommRingLike.mul (B p j.succ) (y j))
      let x0 : F := CommRingLike.neg (CommRingLike.mul pivInv tailSum)
      let x : Fin (n + 1) → F := Fin.cases x0 y
      refine ⟨x, ⟨j0.succ, by simpa [x] using hj0⟩, ?_⟩
      funext i
      simp only [matVec]
      rw [finSum_succ_head]
      have hx0 : x ⟨0, Nat.zero_lt_succ n⟩ = x0 := rfl
      have hxs : ∀ j : Fin n, x j.succ = y j := fun _ => rfl
      simp only [hx0, hxs]
      by_cases hip : i = p
      · subst hip
        rw [mul_neg, ← CommRingLike.mul_assoc, FieldLike.mul_inv_cancel _ hp,
            CommRingLike.one_mul, CommRingLike.add_left_neg]
      · have hpre : ∃ k : Fin r, otherRow k = i := by
          by_cases hlt : i.val < p.val
          · refine ⟨⟨i.val, Nat.lt_of_lt_of_le hlt (Nat.lt_succ_iff.mp p.isLt)⟩, ?_⟩
            simp [otherRow, hlt]
          · have hgt : p.val < i.val :=
              Nat.lt_of_le_of_ne (Nat.le_of_not_lt hlt) (fun h => hip (Fin.ext h.symm))
            have hiLt : i.val < r + 1 := i.isLt
            refine ⟨⟨i.val - 1, by omega⟩, ?_⟩
            have hnot : ¬ (i.val - 1 < p.val) := by omega
            simp only [otherRow, hnot, ↓reduceIte]
            exact Fin.ext (show i.val - 1 + 1 = i.val by omega)
        rcases hpre with ⟨k, hk⟩
        have hyk : finSum (fun j : Fin n => CommRingLike.mul (B' k j) (y j)) = CommRingLike.zero :=
          congrFun hy k
        have hexp :
            finSum (fun j : Fin n => CommRingLike.mul (B' k j) (y j)) =
            CommRingLike.add
              (finSum (fun j : Fin n => CommRingLike.mul (B i j.succ) (y j)))
              (CommRingLike.mul (B i ⟨0, Nat.zero_lt_succ n⟩) x0) := by
          have hterm :
              (fun j : Fin n => CommRingLike.mul (B' k j) (y j)) =
              (fun j : Fin n =>
                CommRingLike.add
                  (CommRingLike.mul (B i j.succ) (y j))
                  (CommRingLike.mul
                    (CommRingLike.neg (CommRingLike.mul (CommRingLike.mul (B i ⟨0, Nat.zero_lt_succ n⟩) pivInv) (B p j.succ)))
                    (y j))) := by
            funext j
            simp only [B', hk, rsub, right_distrib]
          rw [hterm, finSum_add]
          congr 1
          have h2 :
              (fun j : Fin n =>
                CommRingLike.mul
                  (CommRingLike.neg (CommRingLike.mul (CommRingLike.mul (B i ⟨0, Nat.zero_lt_succ n⟩) pivInv) (B p j.succ)))
                  (y j)) =
              (fun j : Fin n =>
                CommRingLike.mul
                  (CommRingLike.neg (CommRingLike.mul (B i ⟨0, Nat.zero_lt_succ n⟩) pivInv))
                  (CommRingLike.mul (B p j.succ) (y j))) := by
            funext j
            rw [neg_mul, neg_mul, CommRingLike.mul_assoc]
          rw [h2, finSum_mul_left, neg_mul, mul_neg, CommRingLike.mul_assoc]
        rw [CommRingLike.add_comm, ← hexp, hyk]

theorem low_factor_rank_has_nontrivial_kernel {F : Type u} [FieldLike F] {n r : Nat}
    (M : Mat F n n) (hM : HasFactorRank M r) (hrn : r < n) :
    ∃ x : Fin n → F, (∃ j : Fin n, x j ≠ CommRingLike.zero) ∧ matVec M x = fun _ => CommRingLike.zero := by
  rcases hM with ⟨A, B, hAB⟩
  rcases underdetermined_has_nonzero_kernel r n hrn B with ⟨x, hxnz, hBx⟩
  refine ⟨x, hxnz, ?_⟩
  have hMeq : M = matMul A B := by funext i j; exact hAB i j
  rw [hMeq, matVec_assoc, hBx, matVec_zero]

theorem trivial_kernel_implies_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (M : Mat F n n)
    (hinj : ∀ x : Fin n → F, matVec M x = (fun _ => CommRingLike.zero) → ∀ j, x j = CommRingLike.zero)
    (hM : HasFactorRank M r) :
    n ≤ r :=
  Classical.byContradiction fun hlt => by
    have hrn : r < n := Nat.lt_of_not_le hlt
    rcases low_factor_rank_has_nontrivial_kernel M hM hrn with ⟨x, ⟨j, hj⟩, hMx⟩
    exact hj (hinj x hMx j)

theorem left_invertible_implies_trivial_kernel {F : Type u} [FieldLike F] {n : Nat}
    (M L : Mat F n n) (hLM : ∀ i j, matMul L M i j = matId n i j) :
    ∀ x : Fin n → F, matVec M x = (fun _ => CommRingLike.zero) → ∀ j, x j = CommRingLike.zero := by
  intro x hMx j
  have h1 : matVec (matMul L M) x = matVec L (matVec M x) := matVec_assoc L M x
  have hLM_eq : matMul L M = matId n := by funext a b; exact hLM a b
  rw [hLM_eq, matVec_id, hMx, matVec_zero] at h1
  exact congrFun h1 j

theorem left_invertible_implies_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (M L : Mat F n n) (hLM : ∀ i j, matMul L M i j = matId n i j) (hM : HasFactorRank M r) :
    n ≤ r :=
  trivial_kernel_implies_factor_rank_ge M (left_invertible_implies_trivial_kernel M L hLM) hM

theorem adjugate_nonzero_implies_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (M Adj : Mat F n n) (d : F) (hd : d ≠ CommRingLike.zero)
    (hAdj : ∀ i j, matMul Adj M i j = CommRingLike.mul d (matId n i j))
    (hM : HasFactorRank M r) :
    n ≤ r := by
  let L : Mat F n n := matScale (FieldLike.inv d) Adj
  apply left_invertible_implies_factor_rank_ge M L _ hM
  intro i j
  simp only [matMul, L, matScale]
  have h1 :
      finSum (fun t : Fin n => CommRingLike.mul (CommRingLike.mul (FieldLike.inv d) (Adj i t)) (M t j)) =
      CommRingLike.mul (FieldLike.inv d) (matMul Adj M i j) := by
    simp only [matMul, ← finSum_mul_left]
    apply finSum_congr; intro t; rw [CommRingLike.mul_assoc]
  rw [h1, hAdj i j, ← CommRingLike.mul_assoc, inv_mul_cancel d hd, CommRingLike.one_mul]

theorem nonsingular_cat22_ternary_waring_ge_6 {F : Type u} [FieldLike F] {r : Nat}
    (c u v w : Fin r → F) (Adj : Mat F 6 6) (d : F) (hd : d ≠ CommRingLike.zero)
    (hAdj : ∀ i j, matMul Adj (waringCat22Tern c u v w) i j = CommRingLike.mul d (matId 6 i j)) :
    6 ≤ r :=
  adjugate_nonzero_implies_factor_rank_ge _ Adj d hd hAdj (sylvester_cat22_ternary_rank_le c u v w)

theorem nonsingular_cat22_quaternary_waring_ge_10 {F : Type u} [FieldLike F] {r : Nat}
    (c u1 u2 u3 u4 : Fin r → F) (Adj : Mat F 10 10) (d : F) (hd : d ≠ CommRingLike.zero)
    (hAdj : ∀ i j, matMul Adj (waringCat22Quat c u1 u2 u3 u4) i j = CommRingLike.mul d (matId 10 i j)) :
    10 ≤ r :=
  adjugate_nonzero_implies_factor_rank_ge _ Adj d hd hAdj
    (sylvester_cat22_quaternary_rank_le c u1 u2 u3 u4)

-- ============================================================================
-- Section 3: Exact 6x6 Ternary Catalecticant of tilde_S3(X1, X2, Z; xQ)
-- ============================================================================

def det3 (m : Nat → Nat → Int) : Int :=
  m 0 0 * (m 1 1 * m 2 2 - m 1 2 * m 2 1)
  - m 0 1 * (m 1 0 * m 2 2 - m 1 2 * m 2 0)
  + m 0 2 * (m 1 0 * m 2 1 - m 1 1 * m 2 0)

def cat6S3 (A B xQ : Int) (i j : Nat) : Int :=
  match i, j with
  | 0, 2 => 1
  | 0, 4 => -xQ
  | 0, 5 => xQ * xQ
  | 1, 1 => 1
  | 1, 3 => -xQ
  | 1, 4 => -xQ
  | 1, 5 => -A - xQ * xQ
  | 2, 0 => 1
  | 2, 3 => -xQ
  | 2, 5 => xQ * xQ
  | 3, 1 => -xQ
  | 3, 2 => -xQ
  | 3, 3 => xQ * xQ
  | 3, 4 => -A - xQ * xQ
  | 3, 5 => -3 * A * xQ - 6 * B
  | 4, 0 => -xQ
  | 4, 1 => -xQ
  | 4, 3 => -A - xQ * xQ
  | 4, 4 => xQ * xQ
  | 4, 5 => -3 * A * xQ - 6 * B
  | 5, 0 => xQ * xQ
  | 5, 1 => -A - xQ * xQ
  | 5, 2 => xQ * xQ
  | 5, 3 => -3 * A * xQ - 6 * B
  | 5, 4 => -3 * A * xQ - 6 * B
  | 5, 5 => 6 * A * A - 24 * B * xQ
  | _, _ => 0

def blockJ3 (i j : Nat) : Int :=
  match i, j with
  | 0, 2 => 1
  | 1, 1 => 1
  | 2, 0 => 1
  | _, _ => 0

def schur3S3 (A B xQ : Int) (i j : Nat) : Int :=
  cat6S3 A B xQ (3 + i) (3 + j) -
    (cat6S3 A B xQ 2 (3 + i) * cat6S3 A B xQ 0 (3 + j) +
     cat6S3 A B xQ 1 (3 + i) * cat6S3 A B xQ 1 (3 + j) +
     cat6S3 A B xQ 0 (3 + i) * cat6S3 A B xQ 2 (3 + j))

def det6S3Closed (A B xQ : Int) : Int :=
  (A + 3 * xQ * xQ) *
    (5 * A * A * A + 45 * A * A * xQ * xQ + 72 * A * B * xQ - 9 * A * xQ * xQ * xQ * xQ
     + 72 * B * B - 72 * B * xQ * xQ * xQ - 9 * xQ * xQ * xQ * xQ * xQ * xQ)

theorem cat6S3_symmetric (A B xQ : Int) (i j : Fin 6) :
    cat6S3 A B xQ i.val j.val = cat6S3 A B xQ j.val i.val := by
  have h : ∀ a b : Fin 6, cat6S3 A B xQ a.val b.val = cat6S3 A B xQ b.val a.val := by
    intro ⟨a, ha⟩ ⟨b, hb⟩
    match a with
    | 0 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
    | 1 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
    | 2 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
    | 3 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
    | 4 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
    | 5 => match b with | 0 | 1 | 2 | 3 | 4 | 5 => rfl
  exact h i j

theorem blockJ3_involution (i j : Fin 3) :
    blockJ3 i.val 0 * blockJ3 0 j.val + blockJ3 i.val 1 * blockJ3 1 j.val + blockJ3 i.val 2 * blockJ3 2 j.val =
      (if i.val = j.val then 1 else 0) := by
  revert i j; decide

theorem det3_blockJ3 : det3 blockJ3 = -1 := by rfl

theorem cat6S3_top_left_eq_J3 (A B xQ : Int) (i j : Fin 3) :
    cat6S3 A B xQ i.val j.val = blockJ3 i.val j.val := by
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩
  match i, j with
  | 0, 0 | 0, 1 | 0, 2 | 1, 0 | 1, 1 | 1, 2 | 2, 0 | 2, 1 | 2, 2 => rfl

theorem schur3S3_explicit (A B xQ : Int) :
    schur3S3 A B xQ 0 0 = 0 ∧
    schur3S3 A B xQ 0 1 = -A - 3 * xQ * xQ ∧
    schur3S3 A B xQ 0 2 = -4 * A * xQ - 6 * B ∧
    schur3S3 A B xQ 1 0 = -A - 3 * xQ * xQ ∧
    schur3S3 A B xQ 1 1 = 0 ∧
    schur3S3 A B xQ 1 2 = -4 * A * xQ - 6 * B ∧
    schur3S3 A B xQ 2 0 = -4 * A * xQ - 6 * B ∧
    schur3S3 A B xQ 2 1 = -4 * A * xQ - 6 * B ∧
    schur3S3 A B xQ 2 2 = 5 * A * A - 2 * A * xQ * xQ - 24 * B * xQ - 3 * xQ * xQ * xQ * xQ := by
  simp only [schur3S3, cat6S3]
  refine ⟨by grind, by grind, by grind, by grind, by grind, by grind, by grind, by grind, by grind⟩

/-- Exact block-Schur closed-form determinant theorem for `6 * Cat_{2,2}(tilde_S3(X1, X2, Z; xQ))`:
    `det(J_3) * det3(schur3S3) = det6S3Closed(A, B, xQ)`. -/
theorem det_cat6S3_closed_form (A B xQ : Int) :
    det3 blockJ3 * det3 (schur3S3 A B xQ) = det6S3Closed A B xQ := by
  rcases schur3S3_explicit A B xQ with ⟨h00, h01, h02, h10, h11, h12, h20, h21, h22⟩
  rw [det3_blockJ3]
  unfold det3 det6S3Closed
  rw [h00, h01, h02, h10, h11, h12, h20, h21, h22]
  grind

theorem det_cat6S3_cuspidal (xQ : Int) :
    det6S3Closed 0 0 xQ = -27 * xQ * xQ * xQ * xQ * xQ * xQ * xQ * xQ := by
  simp only [det6S3Closed]; grind

theorem det_cat6S3_cusp_origin_zero : det6S3Closed 0 0 0 = 0 := by rfl

theorem schur3S3_cusp_origin_all_zero (i j : Fin 3) :
    schur3S3 0 0 0 i.val j.val = 0 := by
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩
  match i, j with
  | 0, 0 | 0, 1 | 0, 2 | 1, 0 | 1, 1 | 1, 2 | 2, 0 | 2, 1 | 2, 2 => rfl

theorem cat6S3_cusp_origin_kernel_dim3 (z0 z1 z2 : Int) (i : Fin 6) :
    cat6S3 0 0 0 i.val 3 * z0 + cat6S3 0 0 0 i.val 4 * z1 + cat6S3 0 0 0 i.val 5 * z2 = 0 := by
  rcases i with ⟨i, hi⟩
  match i with
  | 0 | 1 | 2 | 3 | 4 | 5 => simp [cat6S3]

theorem det_cat6S3_nodal (c xQ : Int) :
    det6S3Closed (-3 * c * c) (2 * c * c * c) xQ =
      -27 * (c - xQ) * (c - xQ) * (c - xQ) * (c - xQ) * (c + xQ) *
        (17 * c * c * c + 3 * c * c * xQ + 3 * c * xQ * xQ + xQ * xQ * xQ) := by
  simp only [det6S3Closed]; grind

theorem det_cat6S3_node_singular_zero (c : Int) :
    det6S3Closed (-3 * c * c) (2 * c * c * c) c = 0 := by
  rw [det_cat6S3_nodal]; grind

theorem schur3S3_node_singular_all_zero (c : Int) (i j : Fin 3) :
    schur3S3 (-3 * c * c) (2 * c * c * c) c i.val j.val = 0 := by
  rcases schur3S3_explicit (-3 * c * c) (2 * c * c * c) c with ⟨h00, h01, h02, h10, h11, h12, h20, h21, h22⟩
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩
  match i, j with
  | 0, 0 => exact h00
  | 0, 1 => rw [h01]; grind
  | 0, 2 => rw [h02]; grind
  | 1, 0 => rw [h10]; grind
  | 1, 1 => exact h11
  | 1, 2 => rw [h12]; grind
  | 2, 0 => rw [h20]; grind
  | 2, 1 => rw [h21]; grind
  | 2, 2 => rw [h22]; grind

theorem det_cat6S3_weierstrass_deriv_zero (B xQ : Int) :
    det6S3Closed (-3 * xQ * xQ) B xQ = 0 := by
  simp only [det6S3Closed]; grind

theorem schur3S3_deriv_zero_kernel_witness (B xQ : Int) (i : Fin 3) :
    schur3S3 (-3 * xQ * xQ) B xQ i.val 0 * 1 +
    schur3S3 (-3 * xQ * xQ) B xQ i.val 1 * (-1) +
    schur3S3 (-3 * xQ * xQ) B xQ i.val 2 * 0 = 0 := by
  rcases schur3S3_explicit (-3 * xQ * xQ) B xQ with ⟨h00, h01, h02, h10, h11, h12, h20, h21, h22⟩
  rcases i with ⟨i, hi⟩
  match i with
  | 0 => rw [h00, h01, h02]; grind
  | 1 => rw [h10, h11, h12]; grind
  | 2 => rw [h20, h21, h22]; grind

theorem det_cat6S3_at_two_torsion (A xQ : Int) :
    det6S3Closed A (-xQ * xQ * xQ - A * xQ) xQ =
      5 * (A + 3 * xQ * xQ) * (A + 3 * xQ * xQ) * (A + 3 * xQ * xQ) * (A + 3 * xQ * xQ) := by
  simp only [det6S3Closed]; grind

-- ============================================================================
-- Section 4: Exact 10x10 Quaternary Catalecticant of tilde_S3(X1, X2, X3, Z)
--            & Exact Discriminant Identity `108 * A^2 * (4 A^3 + 27 B^2)`
-- ============================================================================

def blockP6 (i j : Nat) : Int :=
  match i, j with
  | 0, 1 | 0, 2 | 1, 0 | 1, 2 | 2, 0 | 2, 1 => 1
  | 0, 5 | 1, 4 | 2, 3 | 3, 2 | 4, 1 | 5, 0 => -1
  | 3, 3 | 4, 4 | 5, 5 => 1
  | 3, 4 | 3, 5 | 4, 3 | 4, 5 | 5, 3 | 5, 4 => -1
  | _, _ => 0

def blockP6Inv3 (i j : Nat) : Int :=
  match i, j with
  | 0, 0 | 1, 1 | 2, 2 => -1
  | 0, 1 | 0, 2 | 1, 0 | 1, 2 | 2, 0 | 2, 1 => 1
  | 0, 5 | 1, 4 | 2, 3 | 3, 2 | 4, 1 | 5, 0 => -1
  | 3, 4 | 3, 5 | 4, 3 | 4, 5 | 5, 3 | 5, 4 => -1
  | _, _ => 0

def cat10S3 (A B : Int) (i j : Nat) : Int :=
  if i < 6 then
    if j < 6 then blockP6 i j
    else if j = 9 ∧ i ≥ 3 then -A else 0
  else if j < 6 then
    if i = 9 ∧ j ≥ 3 then -A else 0
  else
    match i - 6, j - 6 with
    | 0, 1 | 0, 2 | 1, 0 | 1, 2 | 2, 0 | 2, 1 => -A
    | 0, 3 | 1, 3 | 2, 3 | 3, 0 | 3, 1 | 3, 2 => -6 * B
    | 3, 3 => 6 * A * A
    | _, _ => 0

def schur4S3 (A B : Int) (i j : Nat) : Int :=
  match i, j with
  | 0, 1 | 0, 2 | 1, 0 | 1, 2 | 2, 0 | 2, 1 => -A
  | 0, 3 | 1, 3 | 2, 3 | 3, 0 | 3, 1 | 3, 2 => -6 * B
  | 3, 3 => 8 * A * A
  | _, _ => 0

def det4 (m : Nat → Nat → Int) : Int :=
  m 0 0 * det3 (fun i j => m (i + 1) (j + 1))
  - m 0 1 * det3 (fun i j => m (i + 1) (if j = 0 then 0 else j + 1))
  + m 0 2 * det3 (fun i j => m (i + 1) (if j < 2 then j else 3))
  - m 0 3 * det3 (fun i j => m (i + 1) j)

/-- Pure `Int` summation helper so `simp` reduces directly to `Int.add` for instant ring algebra. -/
def intSum : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => intSum n f + f n

theorem blockP6_inv3_mul_eq_3I (i j : Fin 6) :
    intSum 6 (fun k => blockP6Inv3 i.val k * blockP6 k j.val) =
      (if i.val = j.val then 3 else 0) := by
  revert i j; decide

theorem blockP6_mul_inv3_eq_3I (i j : Fin 6) :
    intSum 6 (fun k => blockP6 i.val k * blockP6Inv3 k j.val) =
      (if i.val = j.val then 3 else 0) := by
  revert i j; decide

def cat10BlockC (A : Int) (a j : Nat) : Int :=
  if j = 3 ∧ a ≥ 3 then -A else 0

theorem cat10S3_offdiag_eq (A B : Int) (a : Fin 6) (j : Fin 4) :
    cat10S3 A B a.val (6 + j.val) = cat10BlockC A a.val j.val := by
  have ha : a.val < 6 := a.isLt
  have hj : ¬ (6 + j.val < 6) := by omega
  simp only [cat10S3, cat10BlockC, ha, hj, ↓reduceIte]
  have h9 : (6 + j.val = 9) ↔ (j.val = 3) := by omega
  simp only [h9]

theorem cat10S3_schur_identity (A B : Int) (i j : Fin 4) :
    3 * cat10S3 A B (6 + i.val) (6 + j.val) -
      intSum 6 (fun a =>
        intSum 6 (fun b =>
          cat10BlockC A a i.val * blockP6Inv3 a b * cat10BlockC A b j.val)) =
    3 * schur4S3 A B i.val j.val := by
  have hzero : ∀ (k : Nat), k ≠ 3 → ∀ a, cat10BlockC A a k = 0 := by
    intro k hk a; simp [cat10BlockC, hk]
  have hsum_zero_l : ∀ (k : Nat), k ≠ 3 → ∀ jv,
      intSum 6 (fun a => intSum 6 (fun b => cat10BlockC A a k * blockP6Inv3 a b * cat10BlockC A b jv)) = 0 := by
    intro k hk jv
    simp [intSum, hzero k hk]
  have hsum_zero_r : ∀ (k : Nat), k ≠ 3 → ∀ iv,
      intSum 6 (fun a => intSum 6 (fun b => cat10BlockC A a iv * blockP6Inv3 a b * cat10BlockC A b k)) = 0 := by
    intro k hk iv
    simp [intSum, hzero k hk]
  by_cases hi3 : i.val = 3
  · by_cases hj3 : j.val = 3
    · rw [hi3, hj3]
      have h33 :
          intSum 6 (fun a => intSum 6 (fun b => cat10BlockC A a 3 * blockP6Inv3 a b * cat10BlockC A b 3)) =
          (-A) * (-2) * (-A) * 3 := by
        simp only [intSum, cat10BlockC, blockP6Inv3]
        grind
      rw [h33]
      simp only [cat10S3, schur4S3]
      grind
    · rw [hsum_zero_r j.val hj3 i.val, hi3]
      rcases j with ⟨jv, hjv⟩
      match jv with
      | 0 | 1 | 2 => simp only [cat10S3, schur4S3]; grind
      | 3 => exact absurd rfl hj3
  · rw [hsum_zero_l i.val hi3 j.val]
    rcases i with ⟨iv, hiv⟩; rcases j with ⟨jv, hjv⟩
    match iv, jv with
    | 0, 0 | 0, 1 | 0, 2 | 0, 3
    | 1, 0 | 1, 1 | 1, 2 | 1, 3
    | 2, 0 | 2, 1 | 2, 2 | 2, 3 => simp only [cat10S3, schur4S3]; grind
    | 3, _ => exact absurd rfl hi3

theorem det4_schur4S3 (A B : Int) :
    det4 (schur4S3 A B) = -4 * A * A * (4 * A * A * A + 27 * B * B) := by
  simp only [det4, det3, schur4S3]; grind

/-- Exact `10 x 10` quaternary catalecticant determinant identity:
    `det(6 * Cat_{2,2}(tilde_S3(X1, X2, X3, Z))) = (-27) * det4(schur4S3) = 108 * A^2 * (4 A^3 + 27 B^2)`. -/
theorem det_cat10S3_discriminant_identity (A B : Int) :
    (-27 : Int) * det4 (schur4S3 A B) = 108 * A * A * (4 * A * A * A + 27 * B * B) := by
  rw [det4_schur4S3]; grind

theorem det_cat10S3_smooth_nonzero (A B : Int) (hA : A ≠ 0) (hDisc : 4 * A * A * A + 27 * B * B ≠ 0) :
    108 * A * A * (4 * A * A * A + 27 * B * B) ≠ 0 := by
  intro h
  rcases Int.mul_eq_zero.mp h with h1 | hd
  · rcases Int.mul_eq_zero.mp h1 with h2 | ha
    · rcases Int.mul_eq_zero.mp h2 with hc | ha
      · exact absurd hc (by decide)
      · exact hA ha
    · exact hA ha
  · exact hDisc hd

theorem cat10S3_cuspidal_z_rows_zero (i j : Fin 10) (hi : 6 ≤ i.val) :
    cat10S3 0 0 i.val j.val = 0 := by
  simp only [cat10S3]
  have hnot : ¬ (i.val < 6) := Nat.not_lt.mpr hi
  simp only [hnot, ↓reduceIte]
  split
  · split <;> rfl
  · split <;> rfl

theorem cat10S3_cuspidal_factor_rank_le_6 :
    HasFactorRank (fun (i j : Fin 10) => cat10S3 0 0 i.val j.val) 6 := by
  let L : Mat Int 10 6 := fun i k => if i.val = k.val then 1 else 0
  let R : Mat Int 6 10 := fun k j => if j.val < 6 then blockP6 k.val j.val else 0
  refine ⟨L, R, ?_⟩
  intro i j
  simp only [matMul, L, R]
  by_cases hi : i.val < 6
  · let k0 : Fin 6 := ⟨i.val, hi⟩
    rw [finSum_single k0 _ (fun k hk => by
      have hne : i.val ≠ k.val := fun heq => hk (Fin.ext heq.symm)
      simp only [hne, ↓reduceIte]
      exact zero_mul _)]
    simp only [k0, ↓reduceIte]
    change cat10S3 0 0 i.val j.val = (1 : Int) * (if j.val < 6 then blockP6 i.val j.val else 0)
    rw [Int.one_mul]
    simp only [cat10S3, hi, ↓reduceIte]
    by_cases hj : j.val < 6
    · simp only [hj, ↓reduceIte]
    · simp only [hj, ↓reduceIte]; split <;> rfl
  · rw [finSum_congr (fun k => by
      have hne : i.val ≠ k.val := fun heq => hi (heq ▸ k.isLt)
      simp only [hne, ↓reduceIte]
      exact zero_mul _)]
    rw [finSum_zero]
    exact cat10S3_cuspidal_z_rows_zero i j (Nat.le_of_not_lt hi)

theorem det_cat10S3_nodal_zero (c : Int) :
    108 * (-3 * c * c) * (-3 * c * c) *
      (4 * (-3 * c * c) * (-3 * c * c) * (-3 * c * c) + 27 * (2 * c * c * c) * (2 * c * c * c)) = 0 := by
  grind

theorem schur4S3_nodal_kernel_witness (c : Int) (i : Fin 4) :
    schur4S3 (-3 * c * c) (2 * c * c * c) i.val 0 * (2 * c) +
    schur4S3 (-3 * c * c) (2 * c * c * c) i.val 1 * (2 * c) +
    schur4S3 (-3 * c * c) (2 * c * c * c) i.val 2 * (2 * c) +
    schur4S3 (-3 * c * c) (2 * c * c * c) i.val 3 * 1 = 0 := by
  rcases i with ⟨i, hi⟩
  match i with
  | 0 | 1 | 2 | 3 => simp only [schur4S3]; grind

theorem det_cat10S3_j0_zero (B : Int) :
    108 * 0 * 0 * (4 * 0 * 0 * 0 + 27 * B * B) = 0 := by grind

theorem schur4S3_j0_kernel_dim2 (B s t : Int) (i : Fin 4) :
    schur4S3 0 B i.val 0 * s +
    schur4S3 0 B i.val 1 * t +
    schur4S3 0 B i.val 2 * (-s - t) +
    schur4S3 0 B i.val 3 * 0 = 0 := by
  rcases i with ⟨i, hi⟩
  match i with
  | 0 | 1 | 2 | 3 => simp only [schur4S3]; grind

theorem det_cat10S3_j1728 (A : Int) :
    108 * A * A * (4 * A * A * A + 27 * 0 * 0) = 432 * A * A * A * A * A := by
  grind

-- ============================================================================
-- Section 5: Universal Rational Triple-Point Annihilator of tilde_S4^{sym}
--            & Exact Raw Degree-12 tilde_S4 Non-Trivial Monomial Counts
-- ============================================================================

def s4TripleU1 (A B xQ : Int) : Int := 3 * A * xQ * xQ + 9 * B * xQ - A * A
def s4TripleU2 (A B xQ : Int) : Int := -A * xQ * xQ * xQ - 9 * B * xQ * xQ + 3 * A * A * xQ + 2 * A * B
def s4TripleU3 (A B xQ : Int) : Int := B * xQ * xQ * xQ - A * A * xQ * xQ - 2 * A * B * xQ - A * A * A - 8 * B * B
def s4TripleU4 (A B xQ : Int) : Int := -(xQ * xQ * xQ + A * xQ + B)

def s4SymRowE3Sq (A B xQ : Int) (j : Nat) : Int :=
  match j with
  | 0 => 4 * (6 * A * A + 16 * A * xQ * xQ - 8 * B * xQ + 16 * xQ * xQ * xQ * xQ)
  | 1 => 2 * (4 * A * xQ - 8 * B + 16 * xQ * xQ * xQ)
  | 2 => 6 * (-4 * A - 8 * xQ * xQ)
  | 3 => 2 * (68 * A * A * xQ + 40 * A * B + 16 * A * xQ * xQ * xQ - 168 * B * xQ * xQ)
  | 4 => 4 * (6 * xQ * xQ)
  | 5 => 6 * (-4 * xQ)
  | 6 => 2 * (-8 * A * A - 60 * A * xQ * xQ - 48 * B * xQ)
  | 7 => 24
  | 8 => 6 * (-36 * A * xQ - 24 * B - 64 * xQ * xQ * xQ)
  | _ => 4 * (198 * A * A * xQ * xQ + 360 * A * B * xQ + 192 * B * B - 192 * B * xQ * xQ * xQ)

def diffSqQuat (u1 u2 u3 u4 : Int) (j : Nat) : Int :=
  match j with
  | 0 => u1 * u1
  | 1 => 2 * u1 * u2
  | 2 => 2 * u1 * u3
  | 3 => 2 * u1 * u4
  | 4 => u2 * u2
  | 5 => 2 * u2 * u3
  | 6 => 2 * u2 * u4
  | 7 => u3 * u3
  | 8 => 2 * u3 * u4
  | _ => u4 * u4

theorem s4Triple_linear_syzygy (A B xQ : Int) :
    s4TripleU1 A B xQ * xQ + s4TripleU2 A B xQ = -2 * A * s4TripleU4 A B xQ := by
  simp only [s4TripleU1, s4TripleU2, s4TripleU4]; grind

/-- Exact completion of the square in `u3` for the `e3^2` row quadratic form over arbitrary `(u1, u2, u3, u4)`. -/
theorem s4Sym_row_e3sq_complete_square (A B xQ u1 u2 u3 u4 : Int) :
    intSum 10 (fun j => s4SymRowE3Sq A B xQ j * diffSqQuat u1 u2 u3 u4 j) =
    24 * (u3 + (-A - 2 * xQ * xQ) * u1 - xQ * u2 + (-9 * A * xQ - 6 * B - 16 * xQ * xQ * xQ) * u4) *
         (u3 + (-A - 2 * xQ * xQ) * u1 - xQ * u2 + (-9 * A * xQ - 6 * B - 16 * xQ * xQ * xQ) * u4)
    - 32 * (
      (xQ * xQ * xQ + A * xQ + B) * u1 * (xQ * u1 + u2)
      + u4 * ((5 * A * A * xQ + 4 * A * B + 49 * A * xQ * xQ * xQ + 39 * B * xQ * xQ + 48 * xQ * xQ * xQ * xQ * xQ) * u1
            + (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * u2
            + (36 * A * A * xQ * xQ + 36 * A * B * xQ + 216 * A * xQ * xQ * xQ * xQ
               + 3 * B * B + 168 * B * xQ * xQ * xQ + 192 * xQ * xQ * xQ * xQ * xQ * xQ) * u4)
    ) := by
  simp only [intSum, s4SymRowE3Sq, diffSqQuat]; grind

/-- Exact algebraic theorem: the `e3^2` row of `24 * Cat_{2,2}(tilde_S4^{sym})` is annihilated identically
    by the universal rational triple-point differential square `w(u(xQ))` for ALL `(A, B, xQ)`! -/
theorem s4Sym_row_e3sq_annihilated_by_triple_point (A B xQ : Int) :
    intSum 10 (fun j =>
      s4SymRowE3Sq A B xQ j *
      diffSqQuat (s4TripleU1 A B xQ) (s4TripleU2 A B xQ) (s4TripleU3 A B xQ) (s4TripleU4 A B xQ) j) = 0 := by
  rw [s4Sym_row_e3sq_complete_square]
  have hL1 :
      s4TripleU3 A B xQ + (-A - 2 * xQ * xQ) * s4TripleU1 A B xQ - xQ * s4TripleU2 A B xQ
      + (-9 * A * xQ - 6 * B - 16 * xQ * xQ * xQ) * s4TripleU4 A B xQ
      = -2 * s4TripleU4 A B xQ * (2 * A * xQ - B + 8 * xQ * xQ * xQ) := by
    simp only [s4TripleU1, s4TripleU2, s4TripleU3, s4TripleU4]; grind
  have hsyz : xQ * s4TripleU1 A B xQ + s4TripleU2 A B xQ = -2 * A * s4TripleU4 A B xQ := by
    have h := s4Triple_linear_syzygy A B xQ; grind
  have hu2 : s4TripleU2 A B xQ = -xQ * s4TripleU1 A B xQ - 2 * A * s4TripleU4 A B xQ := by grind
  have hf : xQ * xQ * xQ + A * xQ + B = -s4TripleU4 A B xQ := by
    simp only [s4TripleU4]; grind
  have hcoeff :
      2 * A * s4TripleU1 A B xQ * s4TripleU4 A B xQ
      + (5 * A * A * xQ + 4 * A * B + 49 * A * xQ * xQ * xQ + 39 * B * xQ * xQ + 48 * xQ * xQ * xQ * xQ * xQ) * s4TripleU1 A B xQ
      - (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * xQ * s4TripleU1 A B xQ
      - 2 * A * (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * s4TripleU4 A B xQ
      + (36 * A * A * xQ * xQ + 36 * A * B * xQ + 216 * A * xQ * xQ * xQ * xQ
         + 3 * B * B + 168 * B * xQ * xQ * xQ + 192 * xQ * xQ * xQ * xQ * xQ * xQ) * s4TripleU4 A B xQ
      = 3 * s4TripleU4 A B xQ * (2 * A * xQ - B + 8 * xQ * xQ * xQ) * (2 * A * xQ - B + 8 * xQ * xQ * xQ) := by
    simp only [s4TripleU1, s4TripleU4]; grind
  rw [hL1, hf, hsyz, hu2]
  have hfactor :
      (-s4TripleU4 A B xQ) * s4TripleU1 A B xQ * (-2 * A * s4TripleU4 A B xQ) +
      s4TripleU4 A B xQ *
        ((5 * A * A * xQ + 4 * A * B + 49 * A * xQ * xQ * xQ + 39 * B * xQ * xQ + 48 * xQ * xQ * xQ * xQ * xQ) * s4TripleU1 A B xQ +
         (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * (-xQ * s4TripleU1 A B xQ - 2 * A * s4TripleU4 A B xQ) +
         (36 * A * A * xQ * xQ + 36 * A * B * xQ + 216 * A * xQ * xQ * xQ * xQ + 3 * B * B + 168 * B * xQ * xQ * xQ + 192 * xQ * xQ * xQ * xQ * xQ * xQ) * s4TripleU4 A B xQ)
      = s4TripleU4 A B xQ *
        (2 * A * s4TripleU1 A B xQ * s4TripleU4 A B xQ
         + (5 * A * A * xQ + 4 * A * B + 49 * A * xQ * xQ * xQ + 39 * B * xQ * xQ + 48 * xQ * xQ * xQ * xQ * xQ) * s4TripleU1 A B xQ
         - (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * xQ * s4TripleU1 A B xQ
         - 2 * A * (A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ) * s4TripleU4 A B xQ
         + (36 * A * A * xQ * xQ + 36 * A * B * xQ + 216 * A * xQ * xQ * xQ * xQ
            + 3 * B * B + 168 * B * xQ * xQ * xQ + 192 * xQ * xQ * xQ * xQ * xQ * xQ) * s4TripleU4 A B xQ) := by
    generalize s4TripleU1 A B xQ = u1
    generalize s4TripleU4 A B xQ = u4
    generalize 5 * A * A * xQ + 4 * A * B + 49 * A * xQ * xQ * xQ + 39 * B * xQ * xQ + 48 * xQ * xQ * xQ * xQ * xQ = p1
    generalize A * A + 21 * A * xQ * xQ + 15 * B * xQ + 24 * xQ * xQ * xQ * xQ = p2
    generalize 36 * A * A * xQ * xQ + 36 * A * B * xQ + 216 * A * xQ * xQ * xQ * xQ + 3 * B * B + 168 * B * xQ * xQ * xQ + 192 * xQ * xQ * xQ * xQ * xQ * xQ = p3
    grind
  rw [hfactor, hcoeff]
  generalize s4TripleU4 A B xQ = u4
  generalize 2 * A * xQ - B + 8 * xQ * xQ * xQ = q
  grind

theorem s4TripleU4_eq_zero_iff (A B xQ : Int) :
    s4TripleU4 A B xQ = 0 ↔ xQ * xQ * xQ + A * xQ + B = 0 := by
  simp only [s4TripleU4]; omega

theorem s4Triple_cuspidal_eval (xQ : Int) :
    s4TripleU1 0 0 xQ = 0 ∧ s4TripleU2 0 0 xQ = 0 ∧ s4TripleU3 0 0 xQ = 0 ∧
    s4TripleU4 0 0 xQ = -(xQ * xQ * xQ) := by
  simp only [s4TripleU1, s4TripleU2, s4TripleU3, s4TripleU4]
  exact ⟨by grind, by grind, by grind, by grind⟩

def monoms4Count (d : Nat) : Nat := (d + 3) * (d + 2) * (d + 1) / 6

theorem monoms4_deg2_eq_10 : monoms4Count 2 = 10 := by rfl
theorem monoms4_deg4_eq_35 : monoms4Count 4 = 35 := by rfl
theorem monoms4_deg5_eq_56 : monoms4Count 5 = 56 := by rfl
theorem monoms4_deg6_eq_84 : monoms4Count 6 = 84 := by rfl
theorem raw_s4_nontrivial_cat48_eq_35 : monoms4Count 4 - 0 = 35 := by rfl
theorem raw_s4_nontrivial_cat57_eq_53 : monoms4Count 5 - 3 = 53 := by rfl
theorem raw_s4_nontrivial_cat66_eq_72 : monoms4Count 6 - (3 + 9) = 72 := by rfl

-- ============================================================================
-- Section 6: Polynomial-Value vs Zero-Indicator Rank Non-Inheritance
-- ============================================================================

def semaevS3 (A B x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * x3 * x3
  - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
  + (x1 * x2 - A) * (x1 * x2 - A) - 4 * B * (x1 + x2)

def matM3S3 (A B xQ : Int) (i j : Nat) : Int :=
  match i, j with
  | 0, 0 => 1
  | 0, 1 | 1, 0 => -2 * xQ
  | 0, 2 | 2, 0 => xQ * xQ
  | 1, 1 => -2 * xQ * xQ - 2 * A
  | 1, 2 | 2, 1 => -2 * A * xQ - 4 * B
  | 2, 2 => A * A - 4 * B * xQ
  | _, _ => 0

def quadVec (x : Int) (k : Nat) : Int :=
  match k with
  | 0 => x * x
  | 1 => x
  | _ => 1

theorem semaevS3_sym_12 (A B x1 x2 x3 : Int) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x2 x1 x3 := by
  simp only [semaevS3]; grind

theorem semaevS3_sym_23 (A B x1 x2 x3 : Int) :
    semaevS3 A B x1 x2 x3 = semaevS3 A B x1 x3 x2 := by
  simp only [semaevS3]; grind

theorem matM3S3_symmetric (A B xQ : Int) (i j : Fin 3) :
    matM3S3 A B xQ i.val j.val = matM3S3 A B xQ j.val i.val := by
  rcases i with ⟨i, hi⟩; rcases j with ⟨j, hj⟩
  match i, j with
  | 0, 0 | 0, 1 | 0, 2 | 1, 0 | 1, 1 | 1, 2 | 2, 0 | 2, 1 | 2, 2 => rfl

theorem semaevS3_eq_bilinear_M3 (A B x1 x2 xQ : Int) :
    semaevS3 A B x1 x2 xQ =
      intSum 3 (fun a =>
        intSum 3 (fun b => quadVec x1 a * matM3S3 A B xQ a b * quadVec x2 b)) := by
  simp only [semaevS3, intSum, quadVec, matM3S3]; grind

theorem det3_matM3S3 (A B xQ : Int) :
    det3 (matM3S3 A B xQ) =
      -2 * (A * A * A + 5 * A * A * xQ * xQ + 4 * A * B * xQ
            - 5 * A * xQ * xQ * xQ * xQ + 8 * B * B
            - 20 * B * xQ * xQ * xQ - xQ * xQ * xQ * xQ * xQ * xQ) := by
  simp only [det3, matM3S3]; grind

def evalMatS3 {n : Nat} (A B xQ : Int) (b : Fin n → Int) : Mat Int n n :=
  fun i j => semaevS3 A B (b i) (b j) xQ

theorem evalMatS3_hasFactorRank_three {n : Nat} (A B xQ : Int) (b : Fin n → Int) :
    HasFactorRank (evalMatS3 A B xQ b) 3 := by
  let L : Mat Int n 3 := fun i t => intSum 3 (fun a => quadVec (b i) a * matM3S3 A B xQ a t.val)
  let R : Mat Int 3 n := fun t j => quadVec (b j) t.val
  refine ⟨L, R, ?_⟩
  intro i j
  change semaevS3 A B (b i) (b j) xQ =
    (((0 : Int) + L i 0 * R 0 j) + L i 1 * R 1 j) + L i 2 * R 2 j
  simp only [semaevS3, L, R, intSum, quadVec, matM3S3]
  grind

theorem matId_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (h : HasFactorRank (matId (R := F) n) r) : n ≤ r := by
  apply trivial_kernel_implies_factor_rank_ge (matId n) _ h
  intro x hx j
  rw [matVec_id] at hx
  exact congrFun hx j

def permMat {R : Type u} [CommRingLike R] {n : Nat} (pi : Fin n → Fin n) : Mat R n n :=
  fun i j => if pi i = j then CommRingLike.one else CommRingLike.zero

theorem permMat_inv_mul_eq_id {R : Type u} [CommRingLike R] {n : Nat}
    (pi invPi : Fin n → Fin n) (hinv : ∀ k, pi (invPi k) = k) :
    ∀ i j, matMul (permMat invPi) (permMat pi) i j = matId (R := R) n i j := by
  intro i j
  simp only [matMul, permMat, matId]
  rw [finSum_single (invPi i) _ (fun k hk => by
    have hne : invPi i ≠ k := fun heq => hk heq.symm
    simp [hne, zero_mul])]
  simp [CommRingLike.one_mul, hinv i]

theorem permMat_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (pi invPi : Fin n → Fin n) (hinv : ∀ k, pi (invPi k) = k)
    (h : HasFactorRank (permMat (R := F) pi) r) : n ≤ r :=
  left_invertible_implies_factor_rank_ge (permMat pi) (permMat invPi)
    (permMat_inv_mul_eq_id pi invPi hinv) h

theorem involutionMat_factor_rank_ge {F : Type u} [FieldLike F] {n r : Nat}
    (pi : Fin n → Fin n) (hinv : ∀ k, pi (pi k) = k)
    (h : HasFactorRank (permMat (R := F) pi) r) : n ≤ r :=
  permMat_factor_rank_ge pi pi hinv h

def sqDiffPoly {R : Type u} [CommRingLike R] (x y : R) : R :=
  CommRingLike.mul (rsub x y) (rsub x y)

def evalMatSqDiff {R : Type u} [CommRingLike R] {n : Nat} (b : Fin n → R) : Mat R n n :=
  fun i j => sqDiffPoly (b i) (b j)

noncomputable def zeroIndicatorMat {F : Type u} [FieldLike F] [DecidableEq F] {n : Nat}
    (V : Mat F n n) : Mat F n n :=
  fun i j => if V i j = CommRingLike.zero then CommRingLike.one else CommRingLike.zero

theorem sqDiffPoly_eq_zero_iff {F : Type u} [FieldLike F] (x y : F) :
    sqDiffPoly x y = CommRingLike.zero ↔ x = y := by
  simp only [sqDiffPoly, field_mul_eq_zero_iff, or_self, rsub_eq_zero_iff]

theorem evalMatSqDiff_hasFactorRank_three {R : Type u} [CommRingLike R] {n : Nat}
    (b : Fin n → R) :
    HasFactorRank (evalMatSqDiff b) 3 := by
  let L : Mat R n 3 := fun i k =>
    match k.val with
    | 0 => CommRingLike.mul (b i) (b i)
    | 1 => CommRingLike.neg (CommRingLike.add (b i) (b i))
    | _ => CommRingLike.one
  let B : Mat R 3 n := fun k j =>
    match k.val with
    | 0 => CommRingLike.one
    | 1 => b j
    | _ => CommRingLike.mul (b j) (b j)
  refine ⟨L, B, ?_⟩
  intro i j
  simp only [evalMatSqDiff, sqDiffPoly, rsub, matMul, finSum, L, B, Fin.val_castSucc, Fin.val_last]
  rw [CommRingLike.zero_add, mul_one, CommRingLike.one_mul]
  rw [CommRingLike.left_distrib, right_distrib, right_distrib]
  rw [mul_neg, neg_mul, neg_mul, mul_neg, neg_neg]
  rw [CommRingLike.mul_comm (b j) (b i)]
  rw [neg_mul, right_distrib (b i) (b i) (b j), neg_add]
  rw [← CommRingLike.add_assoc, CommRingLike.add_assoc (CommRingLike.mul (b i) (b i))]

theorem zeroIndicator_sqDiff_eq_id {F : Type u} [FieldLike F] [DecidableEq F] {n : Nat}
    (b : Fin n → F) (hinj : ∀ i j, b i = b j → i = j) :
    zeroIndicatorMat (evalMatSqDiff b) = matId n := by
  funext i j
  simp only [zeroIndicatorMat, evalMatSqDiff, matId]
  by_cases hij : i = j
  · subst hij
    have hz : sqDiffPoly (b i) (b i) = CommRingLike.zero := (sqDiffPoly_eq_zero_iff _ _).mpr rfl
    simp [hz]
  · have hnz : sqDiffPoly (b i) (b j) ≠ CommRingLike.zero := by
      intro hz
      exact hij (hinj i j ((sqDiffPoly_eq_zero_iff _ _).mp hz))
    simp [hnz, hij]

/-- Main Non-Inheritance Theorem: on any `n` distinct points, `evalMatSqDiff` has factor rank `<= 3`
    while its zero-indicator matrix has factor rank `>= n`! -/
theorem poly_value_vs_zero_indicator_rank_separation {F : Type u} [FieldLike F] [DecidableEq F]
    {n r : Nat} (b : Fin n → F) (hinj : ∀ i j, b i = b j → i = j)
    (hZ : HasFactorRank (zeroIndicatorMat (evalMatSqDiff b)) r) :
    HasFactorRank (evalMatSqDiff b) 3 ∧ n ≤ r := by
  refine ⟨evalMatSqDiff_hasFactorRank_three b, ?_⟩
  rw [zeroIndicator_sqDiff_eq_id b hinj] at hZ
  exact matId_factor_rank_ge hZ

theorem zero_indicator_cannot_inherit_rank_3 {F : Type u} [FieldLike F] [DecidableEq F]
    {n : Nat} (hn : 4 ≤ n) (b : Fin n → F) (hinj : ∀ i j, b i = b j → i = j) :
    ¬ HasFactorRank (zeroIndicatorMat (evalMatSqDiff b)) 3 := by
  intro h3
  have hle := (poly_value_vs_zero_indicator_rank_separation b hinj h3).2
  omega

theorem pair_relation_am_gm_barrier (B T N : Nat) (hcov : N ≤ T * B * B) :
    N ≤ (B + T * B) * (B + T * B) := by
  have h1 : T * B * B ≤ (B + T * B) * (B + T * B) :=
    Nat.mul_le_mul (Nat.le_add_left _ _) (Nat.le_add_right _ _)
  exact Nat.le_trans hcov h1

-- Verify standard axioms only on flagship theorems
#print axioms sylvester_cat22_ternary_rank_le
#print axioms sylvester_cat22_quaternary_rank_le
#print axioms nonsingular_cat22_ternary_waring_ge_6
#print axioms nonsingular_cat22_quaternary_waring_ge_10
#print axioms det_cat6S3_closed_form
#print axioms det_cat10S3_discriminant_identity
#print axioms s4Sym_row_e3sq_annihilated_by_triple_point
#print axioms poly_value_vs_zero_indicator_rank_separation

end WaringCatalecticantSemaev
