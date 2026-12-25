/-
  U2Energy.lean — Core Lean 4 (zero external dependencies) formalization of
  the finite-dimensional quadratic-form / Rayleigh quotient identity
  `v^T (A^T A) v = ||A v||^2 >= 0` and monotonicity under scalar scaling.
-/

namespace U2Energy

/-- Sum of `f i` over `i : Fin n`, defined by structural recursion on `n`. -/
def sumFin : (n : Nat) → (Fin n → Int) → Int
  | 0, _ => 0
  | n + 1, f => sumFin n (fun i => f i.castSucc) + f (Fin.last n)

theorem sumFin_add (n : Nat) (f g : Fin n → Int) :
    sumFin n (fun i => f i + g i) = sumFin n f + sumFin n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumFin]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    omega

theorem sumFin_mul_left (n : Nat) (c : Int) (f : Fin n → Int) :
    sumFin n (fun i => c * f i) = c * sumFin n f := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp only [sumFin]
    rw [ih (fun i => f i.castSucc), Int.mul_add]

theorem sumFin_mul_right (n : Nat) (f : Fin n → Int) (c : Int) :
    sumFin n (fun i => f i * c) = sumFin n f * c := by
  induction n with
  | zero => simp [sumFin]
  | succ n ih =>
    simp only [sumFin]
    rw [ih (fun i => f i.castSucc), Int.add_mul]

theorem sumFin_swap (m n : Nat) (f : Fin m → Fin n → Int) :
    sumFin m (fun i => sumFin n (fun j => f i j)) =
    sumFin n (fun j => sumFin m (fun i => f i j)) := by
  induction m with
  | zero =>
    induction n with
    | zero => rfl
    | succ n ih =>
      simp only [sumFin]
      have h0 : (0 : Int) = sumFin n (fun _ => 0) := ih (fun i j => f i j.castSucc)
      omega
  | succ m ih =>
    simp only [sumFin]
    rw [ih (fun i j => f i.castSucc j)]
    rw [← sumFin_add n (fun j => sumFin m (fun i => f i.castSucc j)) (fun j => f (Fin.last m) j)]

theorem sumFin_nonneg (n : Nat) (f : Fin n → Int) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sumFin n f := by
  induction n with
  | zero => exact Int.le_refl 0
  | succ n ih =>
    simp only [sumFin]
    have h1 : 0 ≤ sumFin n (fun i => f i.castSucc) := ih _ (fun i => h i.castSucc)
    have h2 : 0 ≤ f (Fin.last n) := h (Fin.last n)
    omega

theorem sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have h := Int.mul_nonneg hnx hnx
    have heq : (-x) * (-x) = x * x := by
      rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [heq] at h
    exact h

/-- Inner product of two length-`n` integer vectors. -/
def dot (n : Nat) (x y : Fin n → Int) : Int :=
  sumFin n (fun i => x i * y i)

/-- Squared Euclidean norm `||x||^2`. -/
def normSq (n : Nat) (x : Fin n → Int) : Int :=
  dot n x x

/-- Matrix-vector product `(A v)_i = sum_j A_{i,j} v_j`. -/
def matVec (m n : Nat) (A : Fin m → Fin n → Int) (v : Fin n → Int) : Fin m → Int :=
  fun i => dot n (A i) v

/-- Gram / moment operator `(A^T A)_{j,k} = sum_i A_{i,j} A_{i,k}`. -/
def gram (m n : Nat) (A : Fin m → Fin n → Int) : Fin n → Fin n → Int :=
  fun j k => sumFin m (fun i => A i j * A i k)

/-- Quadratic form `v^T (A^T A) v`. -/
def quadForm (m n : Nat) (A : Fin m → Fin n → Int) (v : Fin n → Int) : Int :=
  dot n v (matVec n n (gram m n A) v)

/-- Squared norm is always nonnegative: `||x||^2 >= 0`. -/
theorem normSq_nonneg (n : Nat) (x : Fin n → Int) : 0 ≤ normSq n x := by
  exact sumFin_nonneg n (fun i => x i * x i) (fun i => sq_nonneg (x i))

/-- Finite-dimensional quadratic-form identity: `v^T (A^T A) v = ||A v||^2`. -/
theorem quadForm_eq_normSq_matVec (m n : Nat) (A : Fin m → Fin n → Int) (v : Fin n → Int) :
    quadForm m n A v = normSq m (matVec m n A v) := by
  unfold quadForm normSq matVec gram dot
  -- Expand LHS: sum_j v_j * sum_k (sum_i A_{i,j} A_{i,k}) v_k
  have h1 :
      sumFin n (fun j => v j * sumFin n (fun k => sumFin m (fun i => A i j * A i k) * v k)) =
      sumFin n (fun j => sumFin n (fun k => sumFin m (fun i => v j * (A i j * A i k * v k)))) := by
    congr 1
    funext j
    rw [← sumFin_mul_left n (v j)]
    congr 1
    funext k
    rw [← sumFin_mul_right m (fun i => A i j * A i k) (v k)]
    rw [← sumFin_mul_left m (v j)]
  rw [h1]
  -- Swap sums to bring `i` to the outside
  have h2 :
      sumFin n (fun j => sumFin n (fun k => sumFin m (fun i => v j * (A i j * A i k * v k)))) =
      sumFin m (fun i => sumFin n (fun j => sumFin n (fun k => v j * (A i j * A i k * v k)))) := by
    have step1 :
        sumFin n (fun j => sumFin n (fun k => sumFin m (fun i => v j * (A i j * A i k * v k)))) =
        sumFin n (fun j => sumFin m (fun i => sumFin n (fun k => v j * (A i j * A i k * v k)))) := by
      congr 1
      funext j
      exact sumFin_swap n m (fun k i => v j * (A i j * A i k * v k))
    rw [step1]
    exact sumFin_swap n m (fun j i => sumFin n (fun k => v j * (A i j * A i k * v k)))
  rw [h2]
  -- Match each `i` term with `(sum_j A_{i,j} v_j) * (sum_k A_{i,k} v_k)`
  congr 1
  funext i
  rw [← sumFin_mul_right n (fun j => A i j * v j) (sumFin n (fun k => A i k * v k))]
  congr 1
  funext j
  rw [← sumFin_mul_left n (A i j * v j) (fun k => A i k * v k)]
  congr 1
  funext k
  have hmul : v j * (A i j * A i k * v k) = A i j * v j * (A i k * v k) := by
    rw [Int.mul_assoc (A i j) (A i k) (v k)]
    rw [← Int.mul_assoc (v j) (A i j) (A i k * v k)]
    rw [Int.mul_comm (v j) (A i j)]
  exact hmul

/-- Positive semidefiniteness of the moment operator: `v^T (A^T A) v >= 0`. -/
theorem quadForm_nonneg (m n : Nat) (A : Fin m → Fin n → Int) (v : Fin n → Int) :
    0 ≤ quadForm m n A v := by
  rw [quadForm_eq_normSq_matVec]
  exact normSq_nonneg m (matVec m n A v)

/-- Scalar scaling of `matVec`: `A (c v) = c (A v)`. -/
theorem matVec_smul (m n : Nat) (A : Fin m → Fin n → Int) (c : Int) (v : Fin n → Int) (i : Fin m) :
    matVec m n A (fun j => c * v j) i = c * matVec m n A v i := by
  unfold matVec dot
  rw [← sumFin_mul_left n c]
  congr 1
  funext j
  rw [← Int.mul_assoc, Int.mul_comm (A i j) c, Int.mul_assoc]

/-- Quadratic scaling of `normSq`: `||c x||^2 = c^2 ||x||^2`. -/
theorem normSq_smul (n : Nat) (c : Int) (x : Fin n → Int) :
    normSq n (fun i => c * x i) = (c * c) * normSq n x := by
  unfold normSq dot
  rw [← sumFin_mul_left n (c * c)]
  congr 1
  funext i
  have h : (c * x i) * (c * x i) = (c * c) * (x i * x i) := by
    rw [Int.mul_assoc c (x i) (c * x i)]
    rw [← Int.mul_assoc (x i) c (x i)]
    rw [Int.mul_comm (x i) c]
    rw [Int.mul_assoc c (x i) (x i)]
    rw [← Int.mul_assoc c c (x i * x i)]
  exact h

/-- Quadratic scaling of the `U^2` energy form: `(c v)^T (A^T A) (c v) = c^2 * (v^T (A^T A) v)`. -/
theorem quadForm_smul (m n : Nat) (A : Fin m → Fin n → Int) (c : Int) (v : Fin n → Int) :
    quadForm m n A (fun j => c * v j) = (c * c) * quadForm m n A v := by
  rw [quadForm_eq_normSq_matVec, quadForm_eq_normSq_matVec]
  have hfun : matVec m n A (fun j => c * v j) = fun i => c * matVec m n A v i := by
    funext i
    exact matVec_smul m n A c v i
  rw [hfun, normSq_smul]

/-- Monotonicity under scalar scaling: if `c1^2 <= c2^2`, then `Q(c1 v) <= Q(c2 v)`. -/
theorem quadForm_smul_mono (m n : Nat) (A : Fin m → Fin n → Int) (v : Fin n → Int)
    (c1 c2 : Int) (hle : c1 * c1 ≤ c2 * c2) :
    quadForm m n A (fun j => c1 * v j) ≤ quadForm m n A (fun j => c2 * v j) := by
  rw [quadForm_smul, quadForm_smul]
  have hq : 0 ≤ quadForm m n A v := quadForm_nonneg m n A v
  have hdiff : 0 ≤ (c2 * c2 - c1 * c1) * quadForm m n A v :=
    Int.mul_nonneg (by omega) hq
  rw [Int.sub_mul] at hdiff
  omega

/-- Exact integral Rayleigh-quotient scale invariance:
    `Q(c v) * ||v||^2 = Q(v) * ||c v||^2`. -/
theorem rayleigh_scale_invariant (m n : Nat) (A : Fin m → Fin n → Int) (c : Int) (v : Fin n → Int) :
    quadForm m n A (fun j => c * v j) * normSq n v =
    quadForm m n A v * normSq n (fun j => c * v j) := by
  rw [quadForm_smul, normSq_smul]
  rw [Int.mul_assoc (c * c) (quadForm m n A v) (normSq n v)]
  rw [Int.mul_comm (c * c) (quadForm m n A v * normSq n v)]
  rw [Int.mul_assoc (quadForm m n A v) (normSq n v) (c * c)]
  rw [Int.mul_comm (normSq n v) (c * c)]

end U2Energy
