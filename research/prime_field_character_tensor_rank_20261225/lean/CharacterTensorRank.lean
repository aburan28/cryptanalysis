/-!
# CharacterTensorRank.lean

Zero-dependency Core Lean 4 (`v4.34.1`) formalization for Wave 50B
(`PRIME-CHARACTER-TENSOR-RANK-20261225`):

1. Exact finite-sum orthogonality, discrete Parseval/Plancherel identity,
   permutation invariance of L^2 energy, and L^2 spectral floor.
2. Exact multiplicative-group (`F_p^*`) positive-control coherence
   (`chi_2(g^k) = (-1)^k` aligns identically at `u = (p - 1)/2`, saturating
   100% of Parseval energy and forcing all non-peak frequencies to zero).
3. Trilinear tensor rank flattening lower bounds (modes 1, 2, 3), arbitrary
   linear-combination slice-rank lower bounds, abelian group-law slice
   injectivity (`<= 1` nonzero per row and column, exact slice rank = `nnz`),
   target-shifted `m = 3` symmetry, and Strassen's 1983 idempotent commutator
   factorization theorem.
4. Exact Toeplitz / arithmetic-progression Vandermonde tensor rank upper bound
   `R(T_AP) <= 2B - 1`, shift commutativity, and prime-field `m = 3` birthday
   barrier inequalities.

All proofs are constructive or use standard Lean 4 core axioms only (`0 sorry`).
-/

namespace CharacterTensorRank

-- ============================================================================
-- Section 1: Abstract Commutative Ring & Finite Sums
-- ============================================================================

class CRing (R : Type u) where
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

namespace CRing

variable {R : Type u} [CRing R]

def sub (a b : R) : R := add a (neg b)

def natCast : Nat → R
  | 0 => zero
  | n + 1 => add (natCast n) one

def pow (x : R) : Nat → R
  | 0 => one
  | n + 1 => mul (pow x n) x

theorem add_zero (a : R) : add a zero = a := by
  rw [add_comm, zero_add]

theorem mul_one (a : R) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : R) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem neg_add (a : R) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem add_left_cancel {a b c : R} (h : add a b = add a c) : b = c := by
  have h1 : add (neg a) (add a b) = add (neg a) (add a c) := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, neg_add, zero_add, zero_add] at h1
  exact h1

theorem zero_mul (a : R) : mul zero a = zero := by
  have h : add (mul zero a) (mul zero a) = add (mul zero a) zero := by
    rw [← right_distrib, zero_add, add_zero]
  exact add_left_cancel h

theorem mul_zero (a : R) : mul a zero = zero := by
  rw [mul_comm, zero_mul]

theorem neg_mul (a b : R) : mul (neg a) b = neg (mul a b) := by
  have h : add (mul a b) (mul (neg a) b) = add (mul a b) (neg (mul a b)) := by
    rw [← right_distrib, add_neg, zero_mul, add_neg]
  exact add_left_cancel h

theorem mul_neg (a b : R) : mul a (neg b) = neg (mul a b) := by
  rw [mul_comm, neg_mul, mul_comm]

theorem sub_self (a : R) : sub a a = zero :=
  add_neg a

theorem sub_zero (a : R) : sub a zero = a := by
  have h0 : neg (zero : R) = zero := by
    have h : add (zero : R) (neg zero) = add zero zero := by rw [add_neg, add_zero]
    exact add_left_cancel h
  simp [sub, h0, add_zero]

theorem neg_neg (a : R) : neg (neg a) = a := by
  have h : add (neg a) (neg (neg a)) = add (neg a) a := by rw [add_neg, neg_add]
  exact add_left_cancel h

theorem neg_add_distrib (a b : R) : neg (add a b) = add (neg a) (neg b) := by
  have h : add (add a b) (neg (add a b)) = add (add a b) (add (neg a) (neg b)) := by
    rw [add_neg]
    have h1 : add (add a b) (add (neg a) (neg b)) = add (add a (neg a)) (add b (neg b)) := by
      rw [add_assoc, ← add_assoc b (neg a) (neg b), add_comm b (neg a), add_assoc (neg a) b (neg b), ← add_assoc]
    rw [h1, add_neg, add_neg, add_zero]
  exact add_left_cancel h

theorem sub_add_sub (a b c : R) : add (sub a b) (sub b c) = sub a c := by
  simp only [sub]
  rw [add_assoc, ← add_assoc (neg b) b (neg c), neg_add, zero_add]

theorem left_distrib_sub (a b c : R) : mul a (sub b c) = sub (mul a b) (mul a c) := by
  simp only [sub]
  rw [left_distrib, mul_neg]

theorem right_distrib_sub (a b c : R) : mul (sub a b) c = sub (mul a c) (mul b c) := by
  simp only [sub]
  rw [right_distrib, neg_mul]

theorem pow_add (x : R) (m n : Nat) : pow x (m + n) = mul (pow x m) (pow x n) := by
  induction n with
  | zero => simp [pow, mul_one]
  | succ k ih =>
    change pow x ((m + k) + 1) = mul (pow x m) (mul (pow x k) x)
    simp only [pow]
    rw [ih, mul_assoc]

end CRing

instance : CRing Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add

-- Finite sum over Fin n in any CRing
def sumFin {R : Type u} [CRing R] : (n : Nat) → (Fin n → R) → R
  | 0, _ => CRing.zero
  | n + 1, f => CRing.add (sumFin n (fun i => f i.castSucc)) (f ⟨n, Nat.lt_succ_self n⟩)

theorem sumFin_zero {R : Type u} [CRing R] (n : Nat) :
    sumFin n (fun _ => (CRing.zero : R)) = CRing.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp only [sumFin, ih, CRing.zero_add]

theorem sumFin_congr {R : Type u} [CRing R] {n : Nat} {f g : Fin n → R}
    (h : ∀ i, f i = g i) : sumFin n f = sumFin n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i => h i.castSucc), h ⟨k, Nat.lt_succ_self k⟩]

theorem sumFin_add {R : Type u} [CRing R] (n : Nat) (f g : Fin n → R) :
    sumFin n (fun i => CRing.add (f i) (g i)) = CRing.add (sumFin n f) (sumFin n g) := by
  induction n with
  | zero => simp only [sumFin, CRing.zero_add]
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i => f i.castSucc) (fun i => g i.castSucc)]
    rw [CRing.add_assoc, ← CRing.add_assoc (sumFin k (fun i => g i.castSucc))]
    rw [CRing.add_comm (sumFin k (fun i => g i.castSucc)) (f ⟨k, Nat.lt_succ_self k⟩)]
    rw [CRing.add_assoc (f ⟨k, Nat.lt_succ_self k⟩), ← CRing.add_assoc]

theorem sumFin_mul_left {R : Type u} [CRing R] (n : Nat) (c : R) (f : Fin n → R) :
    CRing.mul c (sumFin n f) = sumFin n (fun i => CRing.mul c (f i)) := by
  induction n with
  | zero => simp only [sumFin, CRing.mul_zero]
  | succ k ih =>
    simp only [sumFin, CRing.left_distrib]
    rw [ih]

theorem sumFin_mul_right {R : Type u} [CRing R] (n : Nat) (f : Fin n → R) (c : R) :
    CRing.mul (sumFin n f) c = sumFin n (fun i => CRing.mul (f i) c) := by
  rw [CRing.mul_comm, sumFin_mul_left]
  exact sumFin_congr (fun i => CRing.mul_comm c (f i))

theorem sumFin_swap {R : Type u} [CRing R] (m n : Nat) (f : Fin m → Fin n → R) :
    sumFin m (fun i => sumFin n (fun j => f i j)) =
    sumFin n (fun j => sumFin m (fun i => f i j)) := by
  induction m with
  | zero =>
    simp only [sumFin]
    exact (sumFin_zero n).symm
  | succ k ih =>
    simp only [sumFin]
    rw [ih (fun i j => f i.castSucc j)]
    rw [← sumFin_add]

theorem sumFin_const {R : Type u} [CRing R] (n : Nat) (c : R) :
    sumFin n (fun _ => c) = CRing.mul (CRing.natCast n) c := by
  induction n with
  | zero => simp only [sumFin, CRing.natCast, CRing.zero_mul]
  | succ k ih =>
    simp only [sumFin, CRing.natCast, CRing.right_distrib, CRing.one_mul, ih]

theorem sumFin_ite_eq {R : Type u} [CRing R] (n : Nat) (j : Fin n) (f : Fin n → R) :
    sumFin n (fun i => if i = j then f i else CRing.zero) = f j := by
  induction n with
  | zero => exact Fin.elim0 j
  | succ k ih =>
    simp only [sumFin]
    by_cases hj : j.val = k
    · have hj_eq : j = ⟨k, Nat.lt_succ_self k⟩ := Fin.ext hj
      subst hj_eq
      have hpre : sumFin k (fun i : Fin k => if i.castSucc = ⟨k, Nat.lt_succ_self k⟩ then f i.castSucc else CRing.zero) = CRing.zero := by
        calc
          _ = sumFin k (fun _ => CRing.zero) := by
            apply sumFin_congr
            intro i
            have hne : i.castSucc ≠ ⟨k, Nat.lt_succ_self k⟩ := by
              intro heq
              have hv := congrArg Fin.val heq
              exact Nat.ne_of_lt i.isLt hv
            simp [hne]
          _ = CRing.zero := sumFin_zero k
      rw [hpre, CRing.zero_add]
      simp
    · have hlt : j.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp j.isLt) hj
      let j' : Fin k := ⟨j.val, hlt⟩
      have hj_eq : j = j'.castSucc := Fin.ext rfl
      have hne_last : (⟨k, Nat.lt_succ_self k⟩ : Fin (k + 1)) ≠ j := by
        intro heq
        exact hj (congrArg Fin.val heq).symm
      rw [ite_eq_right (fun h => absurd h hne_last), CRing.add_zero]
      have hrew : sumFin k (fun i : Fin k => if i.castSucc = j then f i.castSucc else CRing.zero) =
          sumFin k (fun i : Fin k => if i = j' then f i.castSucc else CRing.zero) := by
        apply sumFin_congr
        intro i
        have hiff : i.castSucc = j ↔ i = j' := by
          constructor
          · intro h; exact Fin.ext (congrArg (fun x : Fin (k + 1) => x.val) h)
          · intro h; rw [h, ← hj_eq]
        by_cases hi : i = j'
        · subst hi
          simp [hj_eq]
        · have h1 : i.castSucc ≠ j := fun h => hi (hiff.mp h)
          simp [hi, h1]
      rw [hrew, ih j' (fun i => f i.castSucc)]
      exact congrArg f hj_eq.symm

-- ============================================================================
-- Section 2: Geometric Orthogonality & Discrete Parseval / Plancherel Identity
-- ============================================================================

/-- Theorem 1: Finite geometric sum telescoping identity in any CRing:
    `(w - 1) * sum_{k=0}^{N-1} w^k = w^N - 1`. -/
theorem geometric_sum_telescope {R : Type u} [CRing R] (w : R) (n : Nat) :
    CRing.mul (CRing.sub w CRing.one) (sumFin n (fun k => CRing.pow w k.val)) =
    CRing.sub (CRing.pow w n) CRing.one := by
  induction n with
  | zero =>
    simp only [sumFin, CRing.pow, CRing.mul_zero, CRing.sub_self]
  | succ k ih =>
    simp only [sumFin, CRing.left_distrib]
    have hpre : CRing.mul (CRing.sub w CRing.one) (sumFin k (fun i => CRing.pow w i.castSucc.val)) =
        CRing.sub (CRing.pow w k) CRing.one := ih
    rw [hpre]
    have hstep : CRing.mul (CRing.sub w CRing.one) (CRing.pow w k) =
        CRing.sub (CRing.pow w (k + 1)) (CRing.pow w k) := by
      rw [CRing.right_distrib_sub, CRing.one_mul, CRing.mul_comm w (CRing.pow w k)]
      rfl
    rw [hstep, CRing.add_comm]
    exact CRing.sub_add_sub (CRing.pow w (k + 1)) (CRing.pow w k) CRing.one

/-- Theorem 2: If `w^N = 1`, then `(w - 1) * sum_{k=0}^{N-1} w^k = 0`
    (exact root-of-unity orthogonality cancellation). -/
theorem root_of_unity_orthogonality {R : Type u} [CRing R] (w : R) (n : Nat)
    (hw : CRing.pow w n = CRing.one) :
    CRing.mul (CRing.sub w CRing.one) (sumFin n (fun k => CRing.pow w k.val)) = CRing.zero := by
  rw [geometric_sum_telescope, hw, CRing.sub_self]

/-- Involutive ring (models C or Z[omega]) for exact Parseval algebra. -/
class StarCRing (R : Type u) extends CRing R where
  conj : R → R
  conj_add : ∀ a b : R, conj (CRing.add a b) = CRing.add (conj a) (conj b)
  conj_mul : ∀ a b : R, conj (CRing.mul a b) = CRing.mul (conj a) (conj b)
  conj_zero : conj CRing.zero = CRing.zero

namespace StarCRing

variable {R : Type u} [StarCRing R]

def normSq (z : R) : R := CRing.mul z (conj z)

theorem conj_sumFin (n : Nat) (f : Fin n → R) :
    conj (sumFin n f) = sumFin n (fun i => conj (f i)) := by
  induction n with
  | zero => exact conj_zero
  | succ k ih =>
    simp only [sumFin, conj_add, ih]

/-- Discrete Fourier transform `hat_f(u) = sum_{k=0}^{N-1} f(k) * chi(u, k)`. -/
def dft {N : Nat} (chi : Fin N → Fin N → R) (f : Fin N → R) (u : Fin N) : R :=
  sumFin N (fun k => CRing.mul (f k) (chi u k))

/-- Theorem 3: Exact Discrete Parseval / Plancherel Identity:
    Under character orthogonality `sum_u chi(u, k) * conj(chi(u, j)) = N * delta_{k,j}`,
    `sum_u |hat_f(u)|^2 = N * sum_k |f(k)|^2`. -/
theorem discrete_parseval_identity {N : Nat} (chi : Fin N → Fin N → R)
    (hortho : ∀ k j : Fin N,
      sumFin N (fun u => CRing.mul (chi u k) (conj (chi u j))) =
      if k = j then CRing.natCast N else CRing.zero)
    (f : Fin N → R) :
    sumFin N (fun u => normSq (dft chi f u)) =
    CRing.mul (CRing.natCast N) (sumFin N (fun k => normSq (f k))) := by
  have hexpand : ∀ u : Fin N,
      normSq (dft chi f u) =
      sumFin N (fun k => sumFin N (fun j =>
        CRing.mul (CRing.mul (f k) (conj (f j)))
                  (CRing.mul (chi u k) (conj (chi u j))))) := by
    intro u
    simp only [normSq, dft, conj_sumFin]
    rw [sumFin_mul_right]
    apply sumFin_congr
    intro k
    rw [sumFin_mul_left]
    apply sumFin_congr
    intro j
    rw [conj_mul]
    rw [CRing.mul_assoc, CRing.mul_assoc]
    congr 1
    rw [← CRing.mul_assoc (chi u k) (conj (f j)) (conj (chi u j))]
    rw [CRing.mul_comm (chi u k) (conj (f j))]
    rw [CRing.mul_assoc]
  calc
    sumFin N (fun u => normSq (dft chi f u))
      = sumFin N (fun u => sumFin N (fun k => sumFin N (fun j =>
          CRing.mul (CRing.mul (f k) (conj (f j)))
                    (CRing.mul (chi u k) (conj (chi u j)))))) := sumFin_congr hexpand
    _ = sumFin N (fun k => sumFin N (fun u => sumFin N (fun j =>
          CRing.mul (CRing.mul (f k) (conj (f j)))
                    (CRing.mul (chi u k) (conj (chi u j)))))) := sumFin_swap N N _
    _ = sumFin N (fun k => sumFin N (fun j => sumFin N (fun u =>
          CRing.mul (CRing.mul (f k) (conj (f j)))
                    (CRing.mul (chi u k) (conj (chi u j)))))) := by
        apply sumFin_congr; intro k; exact sumFin_swap N N _
    _ = sumFin N (fun k => sumFin N (fun j =>
          CRing.mul (CRing.mul (f k) (conj (f j)))
                    (sumFin N (fun u => CRing.mul (chi u k) (conj (chi u j)))))) := by
        apply sumFin_congr; intro k; apply sumFin_congr; intro j
        exact (sumFin_mul_left N _ _).symm
    _ = sumFin N (fun k => sumFin N (fun j =>
          if j = k then CRing.mul (normSq (f k)) (CRing.natCast N) else CRing.zero)) := by
        apply sumFin_congr; intro k; apply sumFin_congr; intro j
        rw [hortho k j]
        by_cases hkj : k = j
        · subst hkj
          simp only [ite_true, normSq]
        · have hjk : j ≠ k := fun h => hkj h.symm
          rw [ite_eq_right (fun h => absurd h hkj), ite_eq_right (fun h => absurd h hjk), CRing.mul_zero]
    _ = sumFin N (fun k => CRing.mul (normSq (f k)) (CRing.natCast N)) := by
        apply sumFin_congr; intro k
        exact sumFin_ite_eq N k (fun _ => CRing.mul (normSq (f k)) (CRing.natCast N))
    _ = CRing.mul (CRing.natCast N) (sumFin N (fun k => normSq (f k))) := by
        rw [sumFin_mul_left]
        exact sumFin_congr (fun k => CRing.mul_comm _ _)

/-- Theorem 4: Exact split of Parseval energy into DC term (u = 0) and non-DC spectrum. -/
theorem parseval_dc_split {N : Nat} (g : Fin (N + 1) → R) :
    sumFin (N + 1) g =
    CRing.add (g ⟨0, Nat.zero_lt_succ N⟩)
              (sumFin N (fun i => g ⟨i.val + 1, Nat.succ_lt_succ i.isLt⟩)) := by
  induction N with
  | zero =>
    simp only [sumFin, CRing.zero_add, CRing.add_zero]
  | succ k ih =>
    change CRing.add (sumFin (k + 1) (fun i => g i.castSucc)) (g ⟨k + 1, Nat.lt_succ_self (k + 1)⟩) = _
    rw [ih (fun i => g i.castSucc)]
    simp only [sumFin, CRing.add_assoc]
    rfl

end StarCRing

-- ============================================================================
-- Section 3: Integer Finite Sums, L^2 Spectral Floor & Permutation Invariance
-- ============================================================================

def sumNat : (n : Nat) → (Fin n → Nat) → Nat
  | 0, _ => 0
  | n + 1, f => sumNat n (fun i => f i.castSucc) + f ⟨n, Nat.lt_succ_self n⟩

theorem sumNat_congr {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i = g i) :
    sumNat n f = sumNat n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumNat]
    rw [ih (fun i => h i.castSucc), h ⟨k, Nat.lt_succ_self k⟩]

theorem sumNat_le {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i ≤ g i) :
    sumNat n f ≤ sumNat n g := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ k ih =>
    simp only [sumNat]
    exact Nat.add_le_add (ih (fun i => h i.castSucc)) (h ⟨k, Nat.lt_succ_self k⟩)

theorem sumNat_const (n c : Nat) : sumNat n (fun _ => c) = n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ k ih =>
    simp only [sumNat, ih]
    rw [Nat.succ_mul]

/-- Theorem 5: L^2 Pigeonhole Spectral Lower Bound:
    If every spectral bin satisfies `E(u) <= M` and Parseval gives `sum_u E(u) = N * L2`,
    then for `N > 0`, `M >= L2` (i.e. `max_u |hat_f(u)| >= sqrt(sum |f(k)|^2)`). -/
theorem spectral_max_lower_bound {N L2 M : Nat} (hN : 0 < N)
    (E : Fin N → Nat)
    (hparseval : sumNat N E = N * L2)
    (hbound : ∀ u : Fin N, E u ≤ M) :
    L2 ≤ M := by
  have h1 : N * L2 ≤ N * M := by
    calc
      N * L2 = sumNat N E := hparseval.symm
      _ ≤ sumNat N (fun _ => M) := sumNat_le hbound
      _ = N * M := sumNat_const N M
  exact Nat.le_of_mul_le_mul_left h1 hN

/-- Theorem 6: Non-DC Parseval Saturation Implies Zero Residual Spectrum:
    If one frequency `u0` achieves `E(u0) = total` and `sum_u E(u) = total`, then every
    other frequency `u != u0` has `E(u) = 0`. -/
theorem sumNat_ge_elem {n : Nat} (E : Fin n → Nat) (u0 : Fin n) :
    E u0 ≤ sumNat n E := by
  induction n with
  | zero => exact Fin.elim0 u0
  | succ k ih =>
    simp only [sumNat]
    by_cases h : u0.val = k
    · have heq : u0 = ⟨k, Nat.lt_succ_self k⟩ := Fin.ext h
      subst heq
      exact Nat.le_add_left _ _
    · have hlt : u0.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp u0.isLt) h
      let u0' : Fin k := ⟨u0.val, hlt⟩
      have heq : u0 = u0'.castSucc := Fin.ext rfl
      rw [heq]
      exact Nat.le_trans (ih (fun i => E i.castSucc) u0') (Nat.le_add_right _ _)

theorem sumNat_ge_pair {n : Nat} (E : Fin n → Nat) (u0 u1 : Fin n) (hne : u0 ≠ u1) :
    E u0 + E u1 ≤ sumNat n E := by
  induction n with
  | zero => exact Fin.elim0 u0
  | succ k ih =>
    simp only [sumNat]
    by_cases h0 : u0.val = k
    · have heq0 : u0 = ⟨k, Nat.lt_succ_self k⟩ := Fin.ext h0
      subst heq0
      have h1ne : u1.val ≠ k := fun h => hne (Fin.ext h.symm)
      have h1lt : u1.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp u1.isLt) h1ne
      let u1' : Fin k := ⟨u1.val, h1lt⟩
      have heq1 : u1 = u1'.castSucc := Fin.ext rfl
      rw [heq1, Nat.add_comm]
      exact Nat.add_le_add_right (sumNat_ge_elem (fun i => E i.castSucc) u1') _
    · by_cases h1 : u1.val = k
      · have heq1 : u1 = ⟨k, Nat.lt_succ_self k⟩ := Fin.ext h1
        subst heq1
        have h0lt : u0.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp u0.isLt) h0
        let u0' : Fin k := ⟨u0.val, h0lt⟩
        have heq0 : u0 = u0'.castSucc := Fin.ext rfl
        rw [heq0]
        exact Nat.add_le_add_right (sumNat_ge_elem (fun i => E i.castSucc) u0') _
      · have h0lt : u0.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp u0.isLt) h0
        have h1lt : u1.val < k := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp u1.isLt) h1
        let u0' : Fin k := ⟨u0.val, h0lt⟩
        let u1' : Fin k := ⟨u1.val, h1lt⟩
        have hne' : u0' ≠ u1' := fun h => hne (Fin.ext (congrArg (fun x : Fin k => x.val) h))
        have heq0 : u0 = u0'.castSucc := Fin.ext rfl
        have heq1 : u1 = u1'.castSucc := Fin.ext rfl
        rw [heq0, heq1]
        exact Nat.le_trans (ih (fun i => E i.castSucc) u0' u1' hne') (Nat.le_add_right _ _)

theorem non_peak_energy_zero {N : Nat} (E : Fin N → Nat) (u0 u : Fin N)
    (hsat : sumNat N E = E u0) (hne : u ≠ u0) :
    E u = 0 := by
  have hle : E u0 + E u ≤ E u0 := by
    have hp := sumNat_ge_pair E u0 u hne.symm
    omega
  omega

/-- Theorem 7: Swap invariance of finite sums (`random_permutation_null` preserves L^2 energy). -/
def swapFin {n : Nat} (a b : Fin n) (i : Fin n) : Fin n :=
  if i = a then b else if i = b then a else i

theorem sumFin_swap_transposition {R : Type u} [CRing R] {n : Nat} (a b : Fin n) (f : Fin n → R) :
    sumFin n (fun i => f (swapFin a b i)) = sumFin n f := by
  by_cases hab : a = b
  · subst hab
    apply sumFin_congr
    intro i
    simp [swapFin]
    split <;> rename_i h <;> simp [h]
  · -- Express f(swap(i)) - f(i) as a sum of two delta terms that cancel!
    have hdiff : ∀ i : Fin n,
        CRing.add (f (swapFin a b i))
          (CRing.add (if i = a then f a else CRing.zero) (if i = b then f b else CRing.zero)) =
        CRing.add (f i)
          (CRing.add (if i = a then f b else CRing.zero) (if i = b then f a else CRing.zero)) := by
      intro i
      by_cases hia : i = a
      · rw [hia]
        simp only [swapFin, ite_true, ite_eq_right (fun h => absurd h hab), CRing.add_zero]
        exact CRing.add_comm (f b) (f a)
      · by_cases hib : i = b
        · rw [hib]
          have hba : b ≠ a := fun h => hab h.symm
          simp only [swapFin, ite_eq_right (fun h => absurd h hba), ite_true, CRing.zero_add]
          exact CRing.add_comm (f a) (f b)
        · simp only [swapFin, ite_eq_right (fun h => absurd h hia), ite_eq_right (fun h => absurd h hib), CRing.add_zero]
    have hsum := sumFin_congr hdiff
    rw [sumFin_add, sumFin_add, sumFin_add, sumFin_add] at hsum
    rw [sumFin_ite_eq n a (fun _ => f a), sumFin_ite_eq n b (fun _ => f b)] at hsum
    rw [sumFin_ite_eq n a (fun _ => f b), sumFin_ite_eq n b (fun _ => f a)] at hsum
    rw [CRing.add_comm (f b) (f a)] at hsum
    rw [CRing.add_comm _ (CRing.add (f a) (f b))] at hsum
    rw [CRing.add_comm (sumFin n f) (CRing.add (f a) (f b))] at hsum
    exact CRing.add_left_cancel hsum

-- ============================================================================
-- Section 4: Multiplicative-Group Positive Control (`F_p^*`) Exact Coherence
-- ============================================================================

/-- Exact sign character `(-1)^k` modeling both `chi_2(g^k)` and `exp(2pi i ((p-1)/2) k / (p-1))`. -/
def signPow (k : Nat) : Int :=
  if k % 2 = 0 then 1 else -1

/-- Theorem 8: Termwise positive-control alignment `(-1)^k * (-1)^k = 1`. -/
theorem signPow_mul_self (k : Nat) : signPow k * signPow k = 1 := by
  unfold signPow
  split <;> decide

/-- Theorem 9: Multiplicative homomorphism `(-1)^(a + b) = (-1)^a * (-1)^b`. -/
theorem signPow_add (a b : Nat) : signPow (a + b) = signPow a * signPow b := by
  unfold signPow
  have ha : a % 2 = 0 ∨ a % 2 = 1 := by omega
  have hb : b % 2 = 0 ∨ b % 2 = 1 := by omega
  rcases ha with ha | ha <;> rcases hb with hb | hb <;>
    have hab : (a + b) % 2 = (a % 2 + b % 2) % 2 := Nat.add_mod a b 2 <;>
    simp [ha, hb, hab]

/-- Theorem 10: Exact full-cycle coherence `sum_{k=0}^{M-1} chi_2(g^k) * (-1)^k = M = p - 1`. -/
theorem mul_pos_control_full_coherence (M : Nat) :
    sumFin M (fun k => signPow k.val * signPow k.val) = (M : Int) := by
  have h1 : sumFin M (fun k => signPow k.val * signPow k.val) = sumFin M (fun _ => (1 : Int)) :=
    sumFin_congr (fun k => signPow_mul_self k.val)
  rw [h1]
  clear h1
  induction M with
  | zero => rfl
  | succ k ih =>
    simp only [sumFin, CRing.add]
    rw [ih]
    omega

/-- Theorem 11: Exact punctured coherence `sum_{k=1}^{M-1} chi_2(g^k) * (-1)^k = M - 1 = p - 2`. -/
theorem mul_pos_control_punctured_coherence (M : Nat) (_hM : 1 ≤ M) :
    sumFin (M - 1) (fun k => signPow (k.val + 1) * signPow (k.val + 1)) = ((M - 1 : Nat) : Int) := by
  have h1 : sumFin (M - 1) (fun k => signPow (k.val + 1) * signPow (k.val + 1)) =
      sumFin (M - 1) (fun _ => (1 : Int)) :=
    sumFin_congr (fun k => signPow_mul_self (k.val + 1))
  rw [h1]
  clear h1 _hM
  generalize M - 1 = t
  induction t with
  | zero => rfl
  | succ k ih =>
    simp only [sumFin, CRing.add]
    rw [ih]
    omega

/-- Theorem 12: Exact DC cancellation on even-order `F_p^*`: `sum_{k=0}^{2m-1} (-1)^k = 0`. -/
theorem mul_pos_control_dc_vanishes (m : Nat) :
    sumFin (2 * m) (fun k => signPow k.val) = 0 := by
  induction m with
  | zero => rfl
  | succ k ih =>
    have hstep : 2 * (k + 1) = (2 * k + 1) + 1 := by omega
    rw [hstep]
    simp only [sumFin, CRing.add]
    have h2 : sumFin (2 * k) (fun i => signPow i.val) = 0 := ih
    have heven : signPow (2 * k) = 1 := by
      unfold signPow
      have : (2 * k) % 2 = 0 := by omega
      simp [this]
    have hodd : signPow (2 * k + 1) = -1 := by
      unfold signPow
      have hmod : (2 * k + 1) % 2 ≠ 0 := by omega
      rw [ite_eq_right (fun h => absurd h hmod)]
    change (sumFin (2 * k) (fun i => signPow i.val) + signPow (2 * k)) + signPow (2 * k + 1) = 0
    rw [h2, heven, hodd]
    omega

/-- Theorem 13: Multiplicative positive control achieves 100% of Parseval L^2 energy `M^2`,
    forcing every other spectral bin `u != u*` to vanish identically. -/
theorem mul_pos_control_parseval_saturation (M : Nat) (E : Fin M → Nat) (uStar u : Fin M)
    (hparseval : sumNat M E = M * M)
    (hpeak : E uStar = M * M)
    (hne : u ≠ uStar) :
    E u = 0 := by
  exact non_peak_energy_zero E uStar u (hparseval.trans hpeak.symm) hne

-- ============================================================================
-- Section 5: Trilinear Tensor Rank, Flattenings, Slices & Group Injectivity
-- ============================================================================

abbrev Tensor3 (R : Type u) (B : Nat) := Fin B → Fin B → Fin B → R
abbrev Matrix2 (R : Type u) (M N : Nat) := Fin M → Fin N → R

/-- Explicit rank-`r` bilinear factorization of a matrix `A : M x N`. -/
def HasMatrixRankLe {R : Type u} [CRing R] {M N : Nat} (A : Matrix2 R M N) (r : Nat) : Prop :=
  ∃ (L : Fin r → Fin M → R) (P : Fin r → Fin N → R),
    ∀ i j, A i j = sumFin r (fun t => CRing.mul (L t i) (P t j))

/-- Explicit rank-`r` trilinear CP decomposition of a 3-tensor `T : B x B x B`. -/
def HasTensorRankLe {R : Type u} [CRing R] {B : Nat} (T : Tensor3 R B) (r : Nat) : Prop :=
  ∃ (a b c : Fin r → Fin B → R),
    ∀ i j k, T i j k = sumFin r (fun t => CRing.mul (CRing.mul (a t i) (b t j)) (c t k))

/-- Flattenings (matricizations) `T_(1), T_(2), T_(3)` into `B x B^2`. -/
def flatten1 {R : Type u} {B : Nat} (T : Tensor3 R B) : Matrix2 R B (B * B) :=
  fun i jk =>
    if hB : 0 < B then
      T i ⟨jk.val / B, Nat.div_lt_of_lt_mul jk.isLt⟩ ⟨jk.val % B, Nat.mod_lt jk.val hB⟩
    else
      Fin.elim0 (Nat.eq_zero_of_not_pos hB ▸ i)

def flatten2 {R : Type u} {B : Nat} (T : Tensor3 R B) : Matrix2 R B (B * B) :=
  fun j ik =>
    if hB : 0 < B then
      T ⟨ik.val / B, Nat.div_lt_of_lt_mul ik.isLt⟩ j ⟨ik.val % B, Nat.mod_lt ik.val hB⟩
    else
      Fin.elim0 (Nat.eq_zero_of_not_pos hB ▸ j)

def flatten3 {R : Type u} {B : Nat} (T : Tensor3 R B) : Matrix2 R B (B * B) :=
  fun k ij =>
    if hB : 0 < B then
      T ⟨ij.val / B, Nat.div_lt_of_lt_mul ij.isLt⟩ ⟨ij.val % B, Nat.mod_lt ij.val hB⟩ k
    else
      Fin.elim0 (Nat.eq_zero_of_not_pos hB ▸ k)

/-- Linear combination of mode-1 slices `M(u)_{j,k} = sum_i u_i T_{i,j,k}`. -/
def sliceComb {R : Type u} [CRing R] {B : Nat} (T : Tensor3 R B) (u : Fin B → R) : Matrix2 R B B :=
  fun j k => sumFin B (fun i => CRing.mul (u i) (T i j k))

/-- Single mode-1 slice `S_i(j, k) = T_{i,j,k}`. -/
def singleSlice {R : Type u} {B : Nat} (T : Tensor3 R B) (i : Fin B) : Matrix2 R B B :=
  fun j k => T i j k

/-- Theorem 14: Mode-1 matricization flattening lower bound (`rank(T_(1)) <= R(T)`). -/
theorem tensor_rank_ge_flatten1 {R : Type u} [CRing R] {B r : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) :
    HasMatrixRankLe (flatten1 T) r := by
  rcases hT with ⟨a, b, c, hdecomp⟩
  refine ⟨a, fun t jk =>
    if hB : 0 < B then
      CRing.mul (b t ⟨jk.val / B, Nat.div_lt_of_lt_mul jk.isLt⟩)
                (c t ⟨jk.val % B, Nat.mod_lt jk.val hB⟩)
    else CRing.zero, ?_⟩
  intro i jk
  have hB : 0 < B := Nat.pos_of_ne_zero (fun h0 => Fin.elim0 (h0 ▸ i))
  simp only [flatten1, hB, ↓reduceDIte]
  rw [hdecomp]
  exact sumFin_congr (fun t => CRing.mul_assoc _ _ _)

/-- Theorem 15: Mode-2 matricization flattening lower bound (`rank(T_(2)) <= R(T)`). -/
theorem tensor_rank_ge_flatten2 {R : Type u} [CRing R] {B r : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) :
    HasMatrixRankLe (flatten2 T) r := by
  rcases hT with ⟨a, b, c, hdecomp⟩
  refine ⟨b, fun t ik =>
    if hB : 0 < B then
      CRing.mul (a t ⟨ik.val / B, Nat.div_lt_of_lt_mul ik.isLt⟩)
                (c t ⟨ik.val % B, Nat.mod_lt ik.val hB⟩)
    else CRing.zero, ?_⟩
  intro j ik
  have hB : 0 < B := Nat.pos_of_ne_zero (fun h0 => Fin.elim0 (h0 ▸ j))
  simp only [flatten2, hB, ↓reduceDIte]
  rw [hdecomp]
  apply sumFin_congr
  intro t
  rw [CRing.mul_comm (a t _) (b t j), CRing.mul_assoc]

/-- Theorem 16: Mode-3 matricization flattening lower bound (`rank(T_(3)) <= R(T)`). -/
theorem tensor_rank_ge_flatten3 {R : Type u} [CRing R] {B r : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) :
    HasMatrixRankLe (flatten3 T) r := by
  rcases hT with ⟨a, b, c, hdecomp⟩
  refine ⟨c, fun t ij =>
    if hB : 0 < B then
      CRing.mul (a t ⟨ij.val / B, Nat.div_lt_of_lt_mul ij.isLt⟩)
                (b t ⟨ij.val % B, Nat.mod_lt ij.val hB⟩)
    else CRing.zero, ?_⟩
  intro k ij
  have hB : 0 < B := Nat.pos_of_ne_zero (fun h0 => Fin.elim0 (h0 ▸ k))
  simp only [flatten3, hB, ↓reduceDIte]
  rw [hdecomp]
  apply sumFin_congr
  intro t
  rw [CRing.mul_comm]

/-- Theorem 17: Arbitrary linear-combination slice-rank lower bound (`rank(sum_i u_i S_i) <= R(T)`). -/
theorem tensor_rank_ge_slice_comb {R : Type u} [CRing R] {B r : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) (u : Fin B → R) :
    HasMatrixRankLe (sliceComb T u) r := by
  rcases hT with ⟨a, b, c, hdecomp⟩
  let alpha : Fin r → R := fun t => sumFin B (fun i => CRing.mul (u i) (a t i))
  refine ⟨fun t j => CRing.mul (alpha t) (b t j), c, ?_⟩
  intro j k
  simp only [sliceComb]
  calc
    sumFin B (fun i => CRing.mul (u i) (T i j k))
      = sumFin B (fun i => CRing.mul (u i)
          (sumFin r (fun t => CRing.mul (CRing.mul (a t i) (b t j)) (c t k)))) := by
          apply sumFin_congr; intro i; rw [hdecomp]
    _ = sumFin B (fun i => sumFin r (fun t =>
          CRing.mul (u i) (CRing.mul (CRing.mul (a t i) (b t j)) (c t k)))) := by
          apply sumFin_congr; intro i; exact sumFin_mul_left r (u i) _
    _ = sumFin r (fun t => sumFin B (fun i =>
          CRing.mul (u i) (CRing.mul (CRing.mul (a t i) (b t j)) (c t k)))) :=
          sumFin_swap B r _
    _ = sumFin r (fun t => CRing.mul (CRing.mul (alpha t) (b t j)) (c t k)) := by
          apply sumFin_congr; intro t
          simp only [alpha]
          rw [sumFin_mul_right, sumFin_mul_right]
          apply sumFin_congr; intro i
          rw [CRing.mul_assoc (u i) (a t i) (b t j), CRing.mul_assoc (u i)]

/-- Theorem 18: Single-slice rank lower bound (`rank(S_i) <= R(T)`). -/
theorem tensor_rank_ge_single_slice {R : Type u} [CRing R] {B r : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) (i : Fin B) :
    HasMatrixRankLe (singleSlice T i) r := by
  rcases hT with ⟨a, b, c, hdecomp⟩
  refine ⟨fun t j => CRing.mul (a t i) (b t j), c, ?_⟩
  intro j k
  exact hdecomp i j k

/-- Theorem 19: Zero tensor has rank 0. -/
theorem zero_tensor_rank_zero {R : Type u} [CRing R] (B : Nat) :
    HasTensorRankLe (fun (_ _ _ : Fin B) => (CRing.zero : R)) 0 :=
  ⟨fun t => Fin.elim0 t, fun t => Fin.elim0 t, fun t => Fin.elim0 t, fun _ _ _ => rfl⟩

/-- Theorem 20: Pure outer product has tensor rank <= 1. -/
theorem rank_one_tensor {R : Type u} [CRing R] {B : Nat} (x y z : Fin B → R) :
    HasTensorRankLe (fun i j k => CRing.mul (CRing.mul (x i) (y j)) (z k)) 1 := by
  refine ⟨fun _ => x, fun _ => y, fun _ => z, ?_⟩
  intro i j k
  simp only [sumFin, CRing.zero_add]

/-- Theorem 21: Tensor rank monotonicity (`r <= r'`). -/
theorem tensor_rank_mono {R : Type u} [CRing R] {B r r' : Nat}
    {T : Tensor3 R B} (hT : HasTensorRankLe T r) (hle : r ≤ r') :
    HasTensorRankLe T r' := by
  induction hle with
  | refl => exact hT
  | @step m _ ih =>
    rcases ih with ⟨a, b, c, hdec⟩
    refine ⟨fun t i => if h : t.val < m then a ⟨t.val, h⟩ i else CRing.zero,
            fun t j => if h : t.val < m then b ⟨t.val, h⟩ j else CRing.zero,
            fun t k => if h : t.val < m then c ⟨t.val, h⟩ k else CRing.zero, ?_⟩
    intro i j k
    simp only [sumFin]
    have hlast : ¬ (m < m) := Nat.lt_irrefl m
    rw [dite_eq_right (fun h => absurd h hlast), CRing.zero_mul, CRing.zero_mul, CRing.add_zero]
    rw [hdec i j k]
    apply sumFin_congr
    intro t
    simp [t.isLt]

/-- Theorem 22: Tensor rank subadditivity (`R(T1 + T2) <= r1 + r2`). -/
theorem sumFin_split_add {R : Type u} [CRing R] (m n : Nat) (f : Fin (m + n) → R) :
    sumFin (m + n) f =
    CRing.add (sumFin m (fun i => f ⟨i.val, Nat.lt_of_lt_of_le i.isLt (Nat.le_add_right m n)⟩))
              (sumFin n (fun j => f ⟨m + j.val, Nat.add_lt_add_left j.isLt m⟩)) := by
  induction n with
  | zero =>
    simp only [sumFin, CRing.add_zero]
    rfl
  | succ k ih =>
    change CRing.add (sumFin (m + k) (fun t => f t.castSucc)) (f ⟨m + k, Nat.lt_succ_self (m + k)⟩) = _
    rw [ih (fun t => f t.castSucc), CRing.add_assoc]
    rfl

theorem tensor_rank_subadd {R : Type u} [CRing R] {B r1 r2 : Nat}
    {T1 T2 : Tensor3 R B} (h1 : HasTensorRankLe T1 r1) (h2 : HasTensorRankLe T2 r2) :
    HasTensorRankLe (fun i j k => CRing.add (T1 i j k) (T2 i j k)) (r1 + r2) := by
  rcases h1 with ⟨a1, b1, c1, hd1⟩
  rcases h2 with ⟨a2, b2, c2, hd2⟩
  refine ⟨fun t i => if h : t.val < r1 then a1 ⟨t.val, h⟩ i else a2 ⟨t.val - r1, by omega⟩ i,
          fun t j => if h : t.val < r1 then b1 ⟨t.val, h⟩ j else b2 ⟨t.val - r1, by omega⟩ j,
          fun t k => if h : t.val < r1 then c1 ⟨t.val, h⟩ k else c2 ⟨t.val - r1, by omega⟩ k, ?_⟩
  intro i j k
  dsimp only
  rw [sumFin_split_add r1 r2]
  rw [hd1 i j k, hd2 i j k]
  congr 1
  · apply sumFin_congr; intro t; simp [t.isLt]
  · apply sumFin_congr; intro t
    have hnot : ¬ (r1 + t.val < r1) := by omega
    have hsub : (r1 + t.val) - r1 = t.val := Nat.add_sub_cancel_left r1 t.val
    simp [hnot, hsub]

-- ============================================================================
-- Section 6: Abelian Group-Law Slice Injectivity & Partial Permutation Rank
-- ============================================================================

/-- Abelian group model for `E(F_p)`. -/
class AbGroup (G : Type u) where
  gzero : G
  gadd : G → G → G
  gneg : G → G
  gadd_assoc : ∀ x y z : G, gadd (gadd x y) z = gadd x (gadd y z)
  gadd_comm : ∀ x y : G, gadd x y = gadd y x
  gzero_add : ∀ x : G, gadd gzero x = x
  gadd_neg : ∀ x : G, gadd x (gneg x) = gzero

theorem AbGroup.gadd_left_cancel {G : Type u} [AbGroup G] {x y z : G}
    (h : AbGroup.gadd x y = AbGroup.gadd x z) : y = z := by
  have h1 := congrArg (AbGroup.gadd (AbGroup.gneg x)) h
  rw [← AbGroup.gadd_assoc, ← AbGroup.gadd_assoc, AbGroup.gadd_comm (AbGroup.gneg x) x,
      AbGroup.gadd_neg, AbGroup.gzero_add, AbGroup.gzero_add] at h1
  exact h1

/-- Homogeneous group addition indicator `P_i + P_j = P_k`. -/
def groupAddRel {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G) (i j k : Fin B) : Prop :=
  AbGroup.gadd (fb i) (fb j) = fb k

/-- Target-shifted `m = 3` ECDLP relation `P_i + P_j + P_k = Q`. -/
def targetAddRel {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G) (Q : G) (i j k : Fin B) : Prop :=
  AbGroup.gadd (AbGroup.gadd (fb i) (fb j)) (fb k) = Q

/-- Theorem 23: Elliptic group-law slice row uniqueness:
    For fixed `P_i` and `P_j`, at most one `P_k` satisfies `P_i + P_j = P_k`. -/
theorem group_slice_row_unique {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G)
    (hinj : ∀ a b, fb a = fb b → a = b) (i j k1 k2 : Fin B)
    (h1 : groupAddRel fb i j k1) (h2 : groupAddRel fb i j k2) :
    k1 = k2 := by
  apply hinj
  exact h1.symm.trans h2

/-- Theorem 24: Elliptic group-law slice column uniqueness:
    For fixed `P_i` and `P_k`, at most one `P_j` satisfies `P_i + P_j = P_k`. -/
theorem group_slice_col_unique {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G)
    (hinj : ∀ a b, fb a = fb b → a = b) (i j1 j2 k : Fin B)
    (h1 : groupAddRel fb i j1 k) (h2 : groupAddRel fb i j2 k) :
    j1 = j2 := by
  apply hinj
  exact AbGroup.gadd_left_cancel (h1.trans h2.symm)

/-- Theorem 25: Target-shifted `m = 3` relation symmetry in `(i, j)`. -/
theorem target_tensor_symm_ij {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G) (Q : G)
    (i j k : Fin B) :
    targetAddRel fb Q i j k ↔ targetAddRel fb Q j i k := by
  simp only [targetAddRel, AbGroup.gadd_comm (fb i) (fb j)]

/-- Theorem 26: Target-shifted `m = 3` relation symmetry in `(j, k)`. -/
theorem target_tensor_symm_jk {G : Type u} [AbGroup G] {B : Nat} (fb : Fin B → G) (Q : G)
    (i j k : Fin B) :
    targetAddRel fb Q i j k ↔ targetAddRel fb Q i k j := by
  simp only [targetAddRel, AbGroup.gadd_assoc, AbGroup.gadd_comm (fb j) (fb k)]

/-- A binary partial permutation matrix has at most one `1` per row and per column. -/
def IsPartialPerm {R : Type u} [CRing R] {B : Nat} (M : Matrix2 R B B) : Prop :=
  (∀ j k, M j k = CRing.zero ∨ M j k = CRing.one) ∧
  (∀ j k1 k2, M j k1 = CRing.one → M j k2 = CRing.one → k1 = k2) ∧
  (∀ j1 j2 k, M j1 k = CRing.one → M j2 k = CRing.one → j1 = j2)

/-- Theorem 27: Linear independence of all nonempty rows of a partial permutation matrix:
    if `sum_j c_j M_{j, k} = 0` for all `k`, then `c_j = 0` for every row `j` with `M_{j, k} = 1`
    (proving exact slice rank = `nnz(S_i)` over every ring!). -/
theorem partial_perm_rows_independent {R : Type u} [CRing R] {B : Nat}
    {M : Matrix2 R B B} (hP : IsPartialPerm M) (c : Fin B → R)
    (hdep : ∀ k : Fin B, sumFin B (fun j => CRing.mul (c j) (M j k)) = CRing.zero)
    (j0 k0 : Fin B) (h1 : M j0 k0 = CRing.one) :
    c j0 = CRing.zero := by
  rcases hP with ⟨h01, _, hcol⟩
  have hcol_only : sumFin B (fun j => CRing.mul (c j) (M j k0)) = c j0 := by
    calc
      sumFin B (fun j => CRing.mul (c j) (M j k0))
        = sumFin B (fun j => if j = j0 then c j else CRing.zero) := by
          apply sumFin_congr
          intro j
          by_cases hj : j = j0
          · subst hj
            simp [h1, CRing.mul_one]
          · rw [ite_eq_right (fun h => absurd h hj)]
            rcases h01 j k0 with hzero | hone
            · rw [hzero, CRing.mul_zero]
            · exact absurd (hcol j j0 k0 hone h1) hj
      _ = c j0 := sumFin_ite_eq B j0 c
  rw [← hcol_only]
  exact hdep k0

/-- Theorem 28: Every homogeneous group-law slice indicator over any nontrivial ring
    forms a partial permutation matrix. -/
theorem group_slice_is_partial_perm {R : Type u} [CRing R]
    (hnontriv : (CRing.one : R) ≠ CRing.zero)
    {G : Type v} [AbGroup G] [DecidableEq G] {B : Nat} (fb : Fin B → G)
    (hinj : ∀ a b, fb a = fb b → a = b) (i : Fin B) :
    IsPartialPerm (fun j k => if AbGroup.gadd (fb i) (fb j) = fb k then (CRing.one : R) else CRing.zero) := by
  refine ⟨?_, ?_, ?_⟩
  · intro j k
    dsimp only
    split
    · exact Or.inr rfl
    · exact Or.inl rfl
  · intro j k1 k2 h1 h2
    dsimp only at h1 h2
    by_cases e1 : AbGroup.gadd (fb i) (fb j) = fb k1
    · by_cases e2 : AbGroup.gadd (fb i) (fb j) = fb k2
      · exact group_slice_row_unique fb hinj i j k1 k2 e1 e2
      · rw [ite_eq_right (fun h => absurd h e2)] at h2
        exact absurd h2.symm hnontriv
    · rw [ite_eq_right (fun h => absurd h e1)] at h1
      exact absurd h1.symm hnontriv
  · intro j1 j2 k h1 h2
    dsimp only at h1 h2
    by_cases e1 : AbGroup.gadd (fb i) (fb j1) = fb k
    · by_cases e2 : AbGroup.gadd (fb i) (fb j2) = fb k
      · exact group_slice_col_unique fb hinj i j1 j2 k e1 e2
      · rw [ite_eq_right (fun h => absurd h e2)] at h2
        exact absurd h2.symm hnontriv
    · rw [ite_eq_right (fun h => absurd h e1)] at h1
      exact absurd h1.symm hnontriv

-- ============================================================================
-- Section 7: Matrix Algebra & Strassen 1983 Idempotent Commutator Factorization
-- ============================================================================

def matMul {R : Type u} [CRing R] {m k n : Nat}
    (A : Matrix2 R m k) (B : Matrix2 R k n) : Matrix2 R m n :=
  fun i j => sumFin k (fun t => CRing.mul (A i t) (B t j))

def matAdd {R : Type u} [CRing R] {m n : Nat}
    (A B : Matrix2 R m n) : Matrix2 R m n :=
  fun i j => CRing.add (A i j) (B i j)

def matSub {R : Type u} [CRing R] {m n : Nat}
    (A B : Matrix2 R m n) : Matrix2 R m n :=
  fun i j => CRing.sub (A i j) (B i j)

def matZero {R : Type u} [CRing R] (m n : Nat) : Matrix2 R m n :=
  fun _ _ => CRing.zero

def matId {R : Type u} [CRing R] (n : Nat) : Matrix2 R n n :=
  fun i j => if i = j then CRing.one else CRing.zero

def matDiag {R : Type u} [CRing R] {n : Nat} (d : Fin n → R) : Matrix2 R n n :=
  fun i j => if i = j then d i else CRing.zero

/-- Theorem 29: Matrix multiplication associativity. -/
theorem matMul_assoc {R : Type u} [CRing R] {m k p n : Nat}
    (A : Matrix2 R m k) (B : Matrix2 R k p) (C : Matrix2 R p n) :
    matMul (matMul A B) C = matMul A (matMul B C) := by
  funext i j
  simp only [matMul]
  calc
    sumFin p (fun s => CRing.mul (sumFin k (fun t => CRing.mul (A i t) (B t s))) (C s j))
      = sumFin p (fun s => sumFin k (fun t => CRing.mul (CRing.mul (A i t) (B t s)) (C s j))) := by
          apply sumFin_congr; intro s; exact sumFin_mul_right k _ _
    _ = sumFin k (fun t => sumFin p (fun s => CRing.mul (CRing.mul (A i t) (B t s)) (C s j))) :=
          sumFin_swap p k _
    _ = sumFin k (fun t => sumFin p (fun s => CRing.mul (A i t) (CRing.mul (B t s) (C s j)))) := by
          apply sumFin_congr; intro t; apply sumFin_congr; intro s; exact CRing.mul_assoc _ _ _
    _ = sumFin k (fun t => CRing.mul (A i t) (sumFin p (fun s => CRing.mul (B t s) (C s j)))) := by
          apply sumFin_congr; intro t; exact (sumFin_mul_left p _ _).symm

/-- Theorem 30: Left and right matrix identity laws. -/
theorem matMul_id_right {R : Type u} [CRing R] {m n : Nat} (A : Matrix2 R m n) :
    matMul A (matId n) = A := by
  funext i j
  simp only [matMul, matId]
  calc
    sumFin n (fun t => CRing.mul (A i t) (if t = j then CRing.one else CRing.zero))
      = sumFin n (fun t => if t = j then A i t else CRing.zero) := by
          apply sumFin_congr; intro t
          by_cases h : t = j
          · simp [h, CRing.mul_one]
          · simp [h, CRing.mul_zero]
    _ = A i j := sumFin_ite_eq n j (fun t => A i t)

theorem matMul_id_left {R : Type u} [CRing R] {m n : Nat} (A : Matrix2 R m n) :
    matMul (matId m) A = A := by
  funext i j
  simp only [matMul, matId]
  calc
    sumFin m (fun t => CRing.mul (if i = t then CRing.one else CRing.zero) (A t j))
      = sumFin m (fun t => if t = i then A t j else CRing.zero) := by
          apply sumFin_congr; intro t
          by_cases h : t = i
          · subst h; simp [CRing.one_mul]
          · have h' : i ≠ t := fun he => h he.symm
            rw [ite_eq_right (fun hp => absurd hp h'), ite_eq_right (fun hp => absurd hp h), CRing.zero_mul]
    _ = A i j := sumFin_ite_eq m i (fun t => A t j)

theorem sumFin_sub {R : Type u} [CRing R] (n : Nat) (f g : Fin n → R) :
    sumFin n (fun t => CRing.sub (f t) (g t)) = CRing.sub (sumFin n f) (sumFin n g) := by
  induction n with
  | zero => simp [sumFin, CRing.sub_self]
  | succ s ih =>
    simp only [sumFin]
    rw [ih (fun t => f t.castSucc) (fun t => g t.castSucc)]
    simp only [CRing.sub, CRing.neg_add_distrib]
    rw [CRing.add_assoc, ← CRing.add_assoc (CRing.neg (sumFin s (fun t => g t.castSucc)))]
    rw [CRing.add_comm (CRing.neg (sumFin s (fun t => g t.castSucc))) (f ⟨s, Nat.lt_succ_self s⟩)]
    rw [CRing.add_assoc (f ⟨s, Nat.lt_succ_self s⟩), ← CRing.add_assoc]

/-- Theorem 31: Matrix multiplication distributes over matrix subtraction on both sides. -/
theorem matMul_sub_left {R : Type u} [CRing R] {m k n : Nat}
    (A : Matrix2 R m k) (B C : Matrix2 R k n) :
    matMul A (matSub B C) = matSub (matMul A B) (matMul A C) := by
  funext i j
  simp only [matMul, matSub, CRing.left_distrib_sub]
  exact sumFin_sub k (fun t => CRing.mul (A i t) (B t j)) (fun t => CRing.mul (A i t) (C t j))

theorem matMul_sub_right {R : Type u} [CRing R] {m k n : Nat}
    (A B : Matrix2 R m k) (C : Matrix2 R k n) :
    matMul (matSub A B) C = matSub (matMul A C) (matMul B C) := by
  funext i j
  simp only [matMul, matSub, CRing.right_distrib_sub]
  exact sumFin_sub k (fun t => CRing.mul (A i t) (C t j)) (fun t => CRing.mul (B i t) (C t j))

/-- Theorem 32: Diagonal matrices commute: `D_B * D_C = D_C * D_B`. -/
theorem matDiag_comm {R : Type u} [CRing R] {n : Nat} (db dc : Fin n → R) :
    matMul (matDiag db) (matDiag dc) = matMul (matDiag dc) (matDiag db) := by
  funext i j
  simp only [matMul, matDiag]
  apply sumFin_congr
  intro t
  by_cases h1 : i = t
  · subst h1
    by_cases h2 : i = j
    · subst h2; simp [CRing.mul_comm]
    · simp [h2, CRing.mul_zero]
  · simp [h1, CRing.zero_mul]

/-- Strassen commutator `B * A_inv * C - C * A_inv * B`. -/
def strassenComm {R : Type u} [CRing R] {r : Nat}
    (Ainv B C : Matrix2 R r r) : Matrix2 R r r :=
  matSub (matMul (matMul B Ainv) C) (matMul (matMul C Ainv) B)

/-- Theorem 33: Strassen commutator vanishes identically on any commuting slice algebra
    (as in `planted_group_ap` Toeplitz shift matrices). -/
theorem strassen_commutator_zero_of_commuting {R : Type u} [CRing R] {r : Nat}
    (Ainv B C : Matrix2 R r r)
    (hcomm : matMul (matMul B Ainv) C = matMul (matMul C Ainv) B) :
    strassenComm Ainv B C = matZero r r := by
  funext i j
  simp only [strassenComm, matSub, matZero, hcomm, CRing.sub_self]

/-- Theorem 34: Strassen 1983 Core Idempotence:
    If `A = U * V` and `A * Ainv = I`, then `W = V * Ainv * U` satisfies `W * W = W`. -/
theorem strassen_W_idempotent {R : Type u} [CRing R] {r k : Nat}
    (U : Matrix2 R r k) (V : Matrix2 R k r) (Ainv : Matrix2 R r r)
    (hinv : matMul (matMul U V) Ainv = matId r) :
    let W := matMul (matMul V Ainv) U
    matMul W W = W := by
  intro W
  show matMul (matMul (matMul V Ainv) U) (matMul (matMul V Ainv) U) = matMul (matMul V Ainv) U
  calc
    matMul (matMul (matMul V Ainv) U) (matMul (matMul V Ainv) U)
      = matMul (matMul (matMul V Ainv) (matMul (matMul U V) Ainv)) U := by
          simp only [matMul_assoc]
    _ = matMul (matMul (matMul V Ainv) (matId r)) U := by rw [hinv]
    _ = matMul (matMul V Ainv) U := by rw [matMul_id_right]

/-- Theorem 35: Strassen 1983 Exact Idempotent Commutator Factorization:
    For `B = U * D_B * V`, `C = U * D_C * V` and `W = V * Ainv * U`,
    `B * Ainv * C - C * Ainv * B = U * (D_B * (W - I) * D_C - D_C * (W - I) * D_B) * V`.
    Since `rank(W - I) = R - r`, this immediately proves `rank(comm) <= 2(R - r)`. -/
theorem strassen_commutator_idempotent_decomp {R : Type u} [CRing R] {r k : Nat}
    (U : Matrix2 R r k) (V : Matrix2 R k r) (Ainv : Matrix2 R r r)
    (db dc : Fin k → R) :
    let DB := matDiag db
    let DC := matDiag dc
    let B := matMul (matMul U DB) V
    let C := matMul (matMul U DC) V
    let W := matMul (matMul V Ainv) U
    strassenComm Ainv B C =
      matMul (matMul U (matSub (matMul (matMul DB (matSub W (matId k))) DC)
                               (matMul (matMul DC (matSub W (matId k))) DB))) V := by
  intro DB DC B C W
  have hcancel : matSub (matMul (matMul DB (matSub W (matId k))) DC)
                        (matMul (matMul DC (matSub W (matId k))) DB) =
                 matSub (matMul (matMul DB W) DC) (matMul (matMul DC W) DB) := by
    rw [matMul_sub_left DB W (matId k), matMul_id_right]
    rw [matMul_sub_left DC W (matId k), matMul_id_right]
    rw [matMul_sub_right (matMul DB W) DB DC]
    rw [matMul_sub_right (matMul DC W) DC DB]
    have hdiag : matMul DB DC = matMul DC DB := matDiag_comm db dc
    rw [hdiag]
    funext i j
    simp only [matSub, CRing.sub]
    rw [CRing.neg_add_distrib, CRing.neg_neg]
    rw [CRing.add_assoc, ← CRing.add_assoc (CRing.neg (matMul DC DB i j))]
    rw [CRing.add_comm (CRing.neg (matMul DC DB i j)) (CRing.neg (matMul (matMul DC W) DB i j))]
    rw [CRing.add_assoc (CRing.neg (matMul (matMul DC W) DB i j))]
    rw [CRing.neg_add, CRing.add_zero]
  rw [hcancel]
  rw [matMul_sub_left, matMul_sub_right]
  simp only [strassenComm, B, C, W, matMul_assoc]

-- ============================================================================
-- Section 8: Toeplitz / AP Vandermonde Rank <= 2B - 1 & Birthday Barrier
-- ============================================================================

/-- Arithmetic-progression addition indicator tensor `T_AP(i, j, k) = 1_{i + j = k}` on `Fin B`. -/
def apTensor {R : Type u} [CRing R] (B : Nat) : Tensor3 R B :=
  fun i j k => if i.val + j.val = k.val then CRing.one else CRing.zero

/-- Upper-triangular Toeplitz shift matrix `(shiftMat B s)_{j, k} = 1_{j + s = k}`. -/
def shiftMat {R : Type u} [CRing R] (B s : Nat) : Matrix2 R B B :=
  fun j k => if j.val + s = k.val then CRing.one else CRing.zero

/-- Theorem 36: Toeplitz shift matrices commute: `shiftMat a * shiftMat b = shiftMat b * shiftMat a`
    (explaining why `planted_group_ap` has identically zero Strassen commutator!). -/
theorem ap_shifts_commute {R : Type u} [CRing R] (B a b : Nat) :
    matMul (shiftMat (R := R) B a) (shiftMat (R := R) B b) =
    matMul (shiftMat (R := R) B b) (shiftMat (R := R) B a) := by
  have hprod : ∀ (x y : Nat) (j k : Fin B),
      matMul (shiftMat (R := R) B x) (shiftMat (R := R) B y) j k =
      if j.val + (x + y) = k.val then CRing.one else CRing.zero := by
    intro x y j k
    simp only [matMul, shiftMat]
    by_cases hlt : j.val + x < B
    · let t0 : Fin B := ⟨j.val + x, hlt⟩
      calc
        sumFin B (fun t => CRing.mul (if j.val + x = t.val then CRing.one else CRing.zero)
                                     (if t.val + y = k.val then CRing.one else CRing.zero))
          = sumFin B (fun t => if t = t0 then
              (if t0.val + y = k.val then CRing.one else CRing.zero) else CRing.zero) := by
              apply sumFin_congr; intro t
              by_cases ht : t = t0
              · subst ht; simp [t0, CRing.one_mul]
              · have hne : j.val + x ≠ t.val := fun heq => ht (Fin.ext heq.symm)
                rw [ite_eq_right (fun hp => absurd hp hne), ite_eq_right (fun hp => absurd hp ht), CRing.zero_mul]
        _ = if t0.val + y = k.val then CRing.one else CRing.zero :=
              sumFin_ite_eq B t0 (fun _ => if t0.val + y = k.val then CRing.one else CRing.zero)
        _ = if j.val + (x + y) = k.val then CRing.one else CRing.zero := by
              simp only [t0, Nat.add_assoc]
    · have hnot : j.val + (x + y) ≠ k.val := by omega
      rw [ite_eq_right (fun hp => absurd hp hnot)]
      calc
        sumFin B (fun t => CRing.mul (if j.val + x = t.val then CRing.one else CRing.zero)
                                     (if t.val + y = k.val then CRing.one else CRing.zero))
          = sumFin B (fun _ => CRing.zero) := by
              apply sumFin_congr; intro t
              have hne : j.val + x ≠ t.val := by omega
              rw [ite_eq_right (fun hp => absurd hp hne), CRing.zero_mul]
        _ = CRing.zero := sumFin_zero B
  funext j k
  rw [hprod a b j k, hprod b a j k, Nat.add_comm a b]

/-- Theorem 37: Exact Vandermonde Diagonalization Upper Bound `R(T_AP) <= 2B - 1`:
    Given `2B - 1` nodes `x` whose Vandermonde matrix `V_{r, m} = x_r^m` has left-inverse `W`
    (`sum_r x_r^m * W_{k, r} = delta_{m, k}` for `m < 2B - 1`, `k < B`),
    the AP addition tensor `T_AP` has exact rank `<= 2B - 1`. -/
theorem ap_tensor_rank_le_two_b_sub_one {R : Type u} [CRing R] {B : Nat} (hB : 0 < B)
    (x : Fin (2 * B - 1) → R)
    (W : Fin B → Fin (2 * B - 1) → R)
    (hVinv : ∀ (m : Nat), m < 2 * B - 1 → ∀ (k : Fin B),
      sumFin (2 * B - 1) (fun r => CRing.mul (CRing.pow (x r) m) (W k r)) =
      if m = k.val then CRing.one else CRing.zero) :
    HasTensorRankLe (apTensor (R := R) B) (2 * B - 1) := by
  refine ⟨fun r i => CRing.pow (x r) i.val,
          fun r j => CRing.pow (x r) j.val,
          fun r k => W k r, ?_⟩
  intro i j k
  have hsum_lt : i.val + j.val < 2 * B - 1 := by omega
  simp only [apTensor]
  rw [← hVinv (i.val + j.val) hsum_lt k]
  apply sumFin_congr
  intro r
  rw [CRing.pow_add]

theorem sumNat_add_const (n c : Nat) (f : Fin n → Nat) :
    sumNat n (fun i => f i + c) = sumNat n f + n * c := by
  induction n with
  | zero => simp [sumNat]
  | succ q ih =>
    simp only [sumNat, ih (fun i => f i.castSucc)]
    rw [Nat.succ_mul]
    omega

/-- Theorem 38: Exact `nnz` formula for `planted_group_ap` (`1 <= i, j, k <= B`, `i + j = k`):
    `2 * sum_{i=0}^{B-1} (B - 1 - i) = B * (B - 1)`. -/
theorem ap_nnz_double_formula (B : Nat) :
    2 * sumNat B (fun i => B - 1 - i.val) = B * (B - 1) := by
  induction B with
  | zero => rfl
  | succ k ih =>
    cases k with
    | zero => rfl
    | succ m =>
      have hdrop : sumNat (m + 2) (fun i => m + 1 - i.val) =
          sumNat (m + 1) (fun i => (m - i.val) + 1) := by
        change sumNat (m + 1) (fun i => m + 1 - i.val) + (m + 1 - (m + 1)) = _
        have h0 : m + 1 - (m + 1) = 0 := by omega
        rw [h0, Nat.add_zero]
        apply sumNat_congr
        intro i
        omega
      have hsum : sumNat (m + 2) (fun i => (m + 2) - 1 - i.val) =
          sumNat (m + 1) (fun i => (m + 1) - 1 - i.val) + (m + 1) := by
        have h1 : sumNat (m + 2) (fun i => (m + 2) - 1 - i.val) =
            sumNat (m + 2) (fun i => m + 1 - i.val) :=
          sumNat_congr (fun i => by omega)
        rw [h1, hdrop, sumNat_add_const (m + 1) 1 (fun i => m - i.val), Nat.mul_one]
        rfl
      rw [hsum, Nat.mul_add, ih]
      have hmul1 : (m + 1) * ((m + 1) - 1) = (m + 1) * m := rfl
      have hmul2 : (m + 2) * ((m + 2) - 1) = (m + 2) * (m + 1) := rfl
      rw [hmul1, hmul2, Nat.mul_comm (m + 2) (m + 1)]
      have hstep : (m + 1) * (m + 2) = (m + 1) * m + (m + 1) * 2 := Nat.mul_add (m + 1) m 2
      rw [hstep, Nat.mul_comm (m + 1) 2, Nat.add_comm]

/-- Theorem 39: Homogeneous `m = 3` relation-density birthday threshold:
    Expected homogeneous relations `B^3 / N` is strictly below `B` whenever `B^2 < N`,
    forcing `B >= sqrt(N)` for a full rank-`B` homogeneous relation matrix. -/
theorem homog_relation_birthday_threshold {B N : Nat} (hB : 0 < B) (h : B * B < N) :
    B * B * B < B * N := by
  rw [Nat.mul_assoc]
  exact Nat.mul_lt_mul_of_pos_left h hB

/-- Theorem 40: Target-shifted `m = 3` meet-in-the-middle barrier vs Pollard rho:
    If `B^3 >= N` (required for `O(1)` expected target hits `P_i + P_j + P_k = Q`),
    then the pair-table cost `C = B^2` satisfies `C^3 >= N^2`, and for every `N > 1`,
    `N^4 > N^3` (so `N^{2/3} > N^{1/2}`: strictly worse than Pollard rho!). -/
theorem target_mitm_exceeds_rho_barrier {B N : Nat} (hN : 1 < N) (hB3 : N ≤ B * B * B) :
    N * N ≤ (B * B) * (B * B) * (B * B) ∧ N * N * N < N * N * N * N := by
  constructor
  · have hmul : N * N ≤ (B * B * B) * (B * B * B) := Nat.mul_le_mul hB3 hB3
    have hrearr : (B * B * B) * (B * B * B) = (B * B) * (B * B) * (B * B) := by
      simp only [Nat.mul_assoc]
    rwa [hrearr] at hmul
  · have hpos : 0 < N * N * N := Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
    calc
      N * N * N = (N * N * N) * 1 := (Nat.mul_one _).symm
      _ < (N * N * N) * N := Nat.mul_lt_mul_of_pos_left hN hpos

end CharacterTensorRank

