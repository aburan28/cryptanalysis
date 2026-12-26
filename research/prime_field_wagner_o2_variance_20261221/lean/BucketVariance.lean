/-
  BucketVariance.lean — Zero-dependency core Lean 4 proofs for
  WAGNER-KTREE-O2-VARIANCE-20261221.

  Proves:
  (a) Discrete relative bucket variance non-negativity (Cauchy-Schwarz over Int):
      For any list `cs : List Int` of length `M = cs.length`,
      `M * sum(c_i^2) >= (sum c_i)^2`,
      with equality iff all elements of `cs` are equal.
  (b) Planted Pohlig-Hellman homomorphism obstruction:
      For any `r M : Nat` with `Nat.Coprime r M`, every additive homomorphism
      `phi : ZMod r -> ZMod M` (modeled cleanly via `phi : Fin r -> Fin M`
      satisfying `phi (a + b mod r) = (phi a + phi b) mod M`) is identically zero
      (`forall x, (phi x).val = 0`).
-/

namespace BucketVariance

/-- Sum of a list of integers. -/
def sumInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumInt xs

/-- Sum of squares of a list of integers. -/
def sumSqInt : List Int → Int
  | [] => 0
  | x :: xs => x * x + sumSqInt xs

/-- Sum of squared differences `sum_{y in ys} (x - y)^2`. -/
def sumDiffSq (x : Int) : List Int → Int
  | [] => 0
  | y :: ys => (x - y) * (x - y) + sumDiffSq x ys

/-- Double sum of squared differences over a list. -/
def pairDiffSq : List Int → Int
  | [] => 0
  | x :: xs => sumDiffSq x xs + pairDiffSq xs

/-- Non-negativity of a square over `Int`. -/
private theorem sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -a := by omega
    have heq : a * a = (-a) * (-a) := by
      simp [Int.neg_mul_neg]
    rw [heq]
    exact Int.mul_nonneg hneg hneg

/-- `sumDiffSq x ys >= 0`. -/
private theorem sumDiffSq_nonneg (x : Int) (ys : List Int) : 0 ≤ sumDiffSq x ys := by
  induction ys with
  | nil => simp [sumDiffSq]
  | cons y ys ih =>
    simp [sumDiffSq]
    exact Int.add_nonneg (sq_nonneg (x - y)) ih

/-- `pairDiffSq xs >= 0`. -/
private theorem pairDiffSq_nonneg (xs : List Int) : 0 ≤ pairDiffSq xs := by
  induction xs with
  | nil => simp [pairDiffSq]
  | cons x xs ih =>
    simp [pairDiffSq]
    exact Int.add_nonneg (sumDiffSq_nonneg x xs) ih

/-- Key algebraic identity:
    `sumDiffSq x ys = ys.length * x^2 - 2 * x * sumInt ys + sumSqInt ys`. -/
private theorem sumDiffSq_eq (x : Int) (ys : List Int) :
    sumDiffSq x ys =
      (ys.length : Int) * (x * x) - 2 * x * sumInt ys + sumSqInt ys := by
  induction ys with
  | nil => simp [sumDiffSq, sumInt, sumSqInt]
  | cons y ys ih =>
    simp [sumDiffSq, sumInt, sumSqInt, ih, Int.mul_sub, Int.sub_mul, Int.mul_add, Int.add_mul]
    rw [Int.mul_comm y x, Int.mul_assoc 2 x y]
    omega

/-- Exact variance identity (Lagrange's identity):
    `(xs.length : Int) * sumSqInt xs - (sumInt xs) * (sumInt xs) = pairDiffSq xs`. -/
theorem lagrange_variance_identity (xs : List Int) :
    (xs.length : Int) * sumSqInt xs - sumInt xs * sumInt xs = pairDiffSq xs := by
  induction xs with
  | nil => simp [sumInt, sumSqInt, pairDiffSq]
  | cons x xs ih =>
    have hdiff := sumDiffSq_eq x xs
    simp [List.length_cons, sumInt, sumSqInt, pairDiffSq]
    have hexpand :
        ((xs.length : Int) + 1) * (x * x + sumSqInt xs) -
          (x + sumInt xs) * (x + sumInt xs) =
        ((xs.length : Int) * (x * x) - 2 * x * sumInt xs + sumSqInt xs) +
          ((xs.length : Int) * sumSqInt xs - sumInt xs * sumInt xs) := by
      simp [Int.add_mul, Int.mul_add]
      rw [Int.mul_comm (sumInt xs) x, Int.mul_assoc]
      omega
    rw [hexpand, ← hdiff, ih]

/-- (a1) Relative bucket variance non-negativity (discrete Cauchy-Schwarz):
    For any bucket count list `cs`, `M * sum c_i^2 >= (sum c_i)^2` where `M = cs.length`. -/
theorem bucket_variance_nonneg (cs : List Int) :
    sumInt cs * sumInt cs ≤ (cs.length : Int) * sumSqInt cs := by
  have hid := lagrange_variance_identity cs
  have hnn := pairDiffSq_nonneg cs
  omega

/-- If `a * a = 0` over `Int`, then `a = 0`. -/
private theorem sq_eq_zero_imp_zero {a : Int} (h : a * a = 0) : a = 0 := by
  exact (Int.mul_eq_zero.mp h).elim id id

/-- `sumDiffSq x ys = 0` implies every `y in ys` equals `x`. -/
private theorem sumDiffSq_eq_zero_iff (x : Int) (ys : List Int) :
    sumDiffSq x ys = 0 ↔ ∀ y ∈ ys, y = x := by
  induction ys with
  | nil => simp [sumDiffSq]
  | cons y ys ih =>
    simp only [sumDiffSq, List.mem_cons, forall_eq_or_imp]
    constructor
    · intro h
      have h1 := sq_nonneg (x - y)
      have h2 := sumDiffSq_nonneg x ys
      have hsq : (x - y) * (x - y) = 0 := by omega
      have hrest : sumDiffSq x ys = 0 := by omega
      have hy : y = x := by
        have := sq_eq_zero_imp_zero hsq
        omega
      exact ⟨hy, ih.mp hrest⟩
    · rintro ⟨hy, hrest⟩
      rw [hy, ih.mpr hrest]
      simp

/-- `pairDiffSq xs = 0` implies all elements of `xs` are pairwise equal. -/
private theorem pairDiffSq_eq_zero_iff (xs : List Int) :
    pairDiffSq xs = 0 ↔ ∀ a ∈ xs, ∀ b ∈ xs, a = b := by
  induction xs with
  | nil => simp [pairDiffSq]
  | cons x xs ih =>
    simp only [pairDiffSq, List.mem_cons, forall_eq_or_imp]
    constructor
    · intro h
      have h1 := sumDiffSq_nonneg x xs
      have h2 := pairDiffSq_nonneg xs
      have hsd : sumDiffSq x xs = 0 := by omega
      have hpr : pairDiffSq xs = 0 := by omega
      have hx : ∀ y ∈ xs, y = x := (sumDiffSq_eq_zero_iff x xs).mp hsd
      have hxs : ∀ a ∈ xs, ∀ b ∈ xs, a = b := ih.mp hpr
      refine ⟨⟨True.intro, fun a ha => (hx a ha).symm⟩, ?_⟩
      intro a ha
      exact ⟨hx a ha, hxs a ha⟩
    · rintro ⟨⟨_, hx_sym⟩, hrest⟩
      have hx : ∀ y ∈ xs, y = x := fun y hy => (hx_sym y hy).symm
      have hpr : ∀ a ∈ xs, ∀ b ∈ xs, a = b := fun a ha b hb => (hrest a ha).2 b hb
      rw [(sumDiffSq_eq_zero_iff x xs).mpr hx, ih.mpr hpr]
      simp

/-- (a2) Equality case of discrete Cauchy-Schwarz:
    `M * sum c_i^2 = (sum c_i)^2` iff all bucket counts are equal. -/
theorem bucket_variance_eq_zero_iff (cs : List Int) :
    (cs.length : Int) * sumSqInt cs = sumInt cs * sumInt cs ↔
      ∀ a ∈ cs, ∀ b ∈ cs, a = b := by
  have hid := lagrange_variance_identity cs
  constructor
  · intro heq
    exact (pairDiffSq_eq_zero_iff cs).mp (by omega)
  · intro hall
    have hpd := (pairDiffSq_eq_zero_iff cs).mpr hall
    omega

/-- (b) Additive homomorphism `phi : Z/rZ -> Z/MZ` represented directly on `Nat`
    values modulo `r` and `M`: `phi (a % r) = phi a`, values `< M`, and
    `phi ((a + b) % r) = (phi a + phi b) % M`. -/
structure AddHomMod (r M : Nat) where
  hr : 0 < r
  hM : 0 < M
  toFun : Nat → Nat
  lt_M : ∀ x, toFun x < M
  map_mod : ∀ x, toFun (x % r) = toFun x
  map_add : ∀ a b, toFun ((a + b) % r) = (toFun a + toFun b) % M

/-- Helper: `phi (0) = 0`. -/
theorem AddHomMod.map_zero {r M : Nat} (φ : AddHomMod r M) : φ.toFun 0 = 0 := by
  have h := φ.map_add 0 0
  have hmod : (0 + 0) % r = 0 := by simp
  rw [hmod] at h
  have hlt := φ.lt_M 0
  by_cases hsum : φ.toFun 0 + φ.toFun 0 < M
  · rw [Nat.mod_eq_of_lt hsum] at h
    omega
  · have hsub : (φ.toFun 0 + φ.toFun 0) % M = φ.toFun 0 + φ.toFun 0 - M := by
      have hle : M ≤ φ.toFun 0 + φ.toFun 0 := by omega
      have hlt2 : φ.toFun 0 + φ.toFun 0 - M < M := by omega
      rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt hlt2]
    rw [hsub] at h
    omega

/-- Helper: `phi (k * x) = (k * phi x) % M`. -/
theorem AddHomMod.map_nsmul {r M : Nat} (φ : AddHomMod r M) (k x : Nat) :
    φ.toFun (k * x) = (k * φ.toFun x) % M := by
  induction k with
  | zero =>
    simp [φ.map_zero]
  | succ k ih =>
    have hstep : (k + 1) * x = k * x + x := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hstep, ← φ.map_mod (k * x + x), φ.map_add, ih]
    have hadd_mod : ((k * φ.toFun x) % M + φ.toFun x) % M =
        (k * φ.toFun x + φ.toFun x) % M := by
      simp [Nat.add_mod]
    rw [hadd_mod]
    congr 1
    rw [Nat.add_mul, Nat.one_mul]

/-- (b) Planted Pohlig-Hellman homomorphism obstruction:
    If `gcd(r, M) = 1`, then every additive homomorphism `phi : Z/rZ -> Z/MZ`
    is identically zero. -/
theorem addHom_trivial_of_coprime {r M : Nat} (φ : AddHomMod r M) (hcop : Nat.Coprime r M) :
    ∀ x : Nat, φ.toFun x = 0 := by
  intro x
  have h1 : (r * φ.toFun x) % M = 0 := by
    rw [← φ.map_nsmul r x]
    have hmod : (r * x) % r = 0 := Nat.mul_mod_right r x
    rw [← φ.map_mod (r * x), hmod, φ.map_zero]
  have hdvd : M ∣ r * φ.toFun x := Nat.dvd_of_mod_eq_zero h1
  have hsym : Nat.Coprime M r := hcop.symm
  have hdvd_val : M ∣ φ.toFun x := hsym.dvd_of_dvd_mul_left hdvd
  have hlt : φ.toFun x < M := φ.lt_M x
  exact Nat.eq_zero_of_dvd_of_lt hdvd_val hlt

end BucketVariance
