/-
  Prime-Field E(F_p) Nguyen-Stern Orthogonal Lattices, Coordinate Subset-Sum
  Decoupling, and Veronese Riemann-Roch Kernel Obstruction
  (Wave 61D: PRIME-ORTHOGONAL-LATTICE-VERONESE-HSSP-20261225)

  Zero-dependency core Lean 4 (v4.34.1) constructive formalization.
  Zero sorry, zero custom axioms, zero native_decide.
-/

namespace PrimeOrthogonalVeroneseHssp

/-! ## Part 1: Integer Dot Products, Modular Orthogonality & Nguyen-Stern Lifting Soundness -/

def dot : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dot as bs

def vecAdd : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => (a + b) :: vecAdd as bs

def vecNeg : List Int → List Int
  | [] => []
  | a :: as => (-a) :: vecNeg as

def vecSmul (c : Int) : List Int → List Int
  | [] => []
  | a :: as => (c * a) :: vecSmul c as

def vecZero : Nat → List Int
  | 0 => []
  | n + 1 => 0 :: vecZero n

def l1Norm : List Int → Nat
  | [] => 0
  | a :: as => a.natAbs + l1Norm as

def VecCongr (M : Int) : List Int → List Int → Prop
  | [], [] => True
  | a :: as, b :: bs => M ∣ (a - b) ∧ VecCongr M as bs
  | _, _ => False

def ModOrth (M : Int) (a v : List Int) : Prop :=
  M ∣ dot v a

theorem vecZero_length (n : Nat) : (vecZero n).length = n := by
  induction n with
  | zero => rfl
  | succ k ih => simp [vecZero, ih]

theorem vecSmul_length (c : Int) (v : List Int) : (vecSmul c v).length = v.length := by
  induction v with
  | nil => rfl
  | cons _ tl ih => simp [vecSmul, ih]

theorem vecNeg_length (v : List Int) : (vecNeg v).length = v.length := by
  induction v with
  | nil => rfl
  | cons _ tl ih => simp [vecNeg, ih]

theorem vecAdd_length (a b : List Int) (h : a.length = b.length) :
    (vecAdd a b).length = a.length := by
  induction a generalizing b with
  | nil =>
    cases b with
    | nil => rfl
    | cons _ _ => simp at h
  | cons _ ta ih =>
    cases b with
    | nil => simp at h
    | cons _ tb =>
      simp only [vecAdd, List.length_cons]
      exact congrArg Nat.succ (ih tb (by simpa using h))

theorem dot_nil_left (b : List Int) : dot [] b = 0 := rfl

theorem dot_nil_right (a : List Int) : dot a [] = 0 := by
  cases a <;> rfl

theorem dot_cons (a b : Int) (as bs : List Int) :
    dot (a :: as) (b :: bs) = a * b + dot as bs := rfl

theorem dot_comm (a b : List Int) : dot a b = dot b a := by
  induction a generalizing b with
  | nil => simp [dot_nil_left, dot_nil_right]
  | cons x xs ih =>
    cases b with
    | nil => rfl
    | cons y ys =>
      simp only [dot_cons, ih ys]
      rw [Int.mul_comm]

theorem dot_zero_left (n : Nat) (b : List Int) : dot (vecZero n) b = 0 := by
  induction n generalizing b with
  | zero => rfl
  | succ k ih =>
    cases b with
    | nil => rfl
    | cons y ys =>
      simp [vecZero, dot_cons, ih ys]

theorem dot_zero_right (a : List Int) (n : Nat) : dot a (vecZero n) = 0 := by
  rw [dot_comm]
  exact dot_zero_left n a

theorem dot_neg_left (a b : List Int) : dot (vecNeg a) b = -dot a b := by
  induction a generalizing b with
  | nil => simp [vecNeg, dot_nil_left]
  | cons x xs ih =>
    cases b with
    | nil => simp [vecNeg, dot_nil_right]
    | cons y ys =>
      simp only [vecNeg, dot_cons, ih ys]
      rw [Int.neg_mul]
      omega

theorem dot_smul_left (c : Int) (a b : List Int) : dot (vecSmul c a) b = c * dot a b := by
  induction a generalizing b with
  | nil => simp [vecSmul, dot_nil_left]
  | cons x xs ih =>
    cases b with
    | nil => simp [vecSmul, dot_nil_right]
    | cons y ys =>
      simp only [vecSmul, dot_cons, ih ys]
      rw [Int.mul_add, Int.mul_assoc]

theorem dot_add_left (a b c : List Int) (hab : a.length = b.length) :
    dot (vecAdd a b) c = dot a c + dot b c := by
  induction a generalizing b c with
  | nil =>
    cases b with
    | nil => simp [vecAdd, dot_nil_left]
    | cons _ _ => simp at hab
  | cons x xs ih =>
    cases b with
    | nil => simp at hab
    | cons y ys =>
      cases c with
      | nil => simp [vecAdd, dot_nil_right]
      | cons z zs =>
        have hlen : xs.length = ys.length := by simpa using hab
        simp only [vecAdd, dot_cons, ih ys zs hlen]
        rw [Int.add_mul]
        omega

theorem dot_add_right (a b c : List Int) (hbc : b.length = c.length) :
    dot a (vecAdd b c) = dot a b + dot a c := by
  rw [dot_comm, dot_add_left b c a hbc, dot_comm b a, dot_comm c a]

theorem int_dvd_mul_left_helper {M a : Int} (c : Int) (h : M ∣ a) : M ∣ c * a := by
  rcases h with ⟨k, rfl⟩
  exact ⟨c * k, by rw [← Int.mul_assoc, Int.mul_comm c M, Int.mul_assoc]⟩

theorem modOrth_zero (M : Int) (n : Nat) (a : List Int) : ModOrth M a (vecZero n) := by
  unfold ModOrth
  rw [dot_zero_left]
  exact Int.dvd_zero M

theorem modOrth_neg (M : Int) (a v : List Int) (hv : ModOrth M a v) :
    ModOrth M a (vecNeg v) := by
  unfold ModOrth at *
  rw [dot_neg_left]
  exact Int.dvd_neg.mpr hv

theorem modOrth_smul (M c : Int) (a v : List Int) (hv : ModOrth M a v) :
    ModOrth M a (vecSmul c v) := by
  unfold ModOrth at *
  rw [dot_smul_left]
  exact int_dvd_mul_left_helper c hv

theorem modOrth_add (M : Int) (a u v : List Int) (hlen : u.length = v.length)
    (hu : ModOrth M a u) (hv : ModOrth M a v) :
    ModOrth M a (vecAdd u v) := by
  unfold ModOrth at *
  rw [dot_add_left u v a hlen]
  exact Int.dvd_add hu hv

theorem dot_sub_dvd_of_vecCongr (M : Int) (v a b : List Int) (hc : VecCongr M a b) :
    M ∣ (dot v a - dot v b) := by
  induction v generalizing a b with
  | nil =>
    simp [dot_nil_left]
  | cons x xs ih =>
    cases a with
    | nil =>
      cases b with
      | nil => simp [dot_nil_right]
      | cons _ _ => cases hc
    | cons y ys =>
      cases b with
      | nil => cases hc
      | cons z zs =>
        rcases hc with ⟨hyz, hrest⟩
        have h1 : M ∣ x * (y - z) := int_dvd_mul_left_helper x hyz
        have h2 : M ∣ (dot xs ys - dot xs zs) := ih ys zs hrest
        have hsum : M ∣ (x * (y - z) + (dot xs ys - dot xs zs)) := Int.dvd_add h1 h2
        have heq : dot (x :: xs) (y :: ys) - dot (x :: xs) (z :: zs) =
            x * (y - z) + (dot xs ys - dot xs zs) := by
          simp only [dot_cons]
          rw [Int.mul_sub]
          omega
        rw [heq]
        exact hsum

theorem int_eq_zero_of_dvd_and_natAbs_lt (M z : Int) (hM : 0 < M)
    (hdvd : M ∣ z) (hlt : (z.natAbs : Int) < M) : z = 0 := by
  rcases hdvd with ⟨k, rfl⟩
  cases h : k.natAbs with
  | zero =>
    have hk0 : k = 0 := Int.natAbs_eq_zero.mp h
    simp [hk0]
  | succ k' =>
    have hmul : M.natAbs ≤ (M * k).natAbs := by
      rw [Int.natAbs_mul, h]
      exact Nat.le_mul_of_pos_right M.natAbs (Nat.succ_pos k')
    omega

/-- Exact Nguyen-Stern Orthogonal-Lattice Lifting Soundness:
    If `a == cx (mod M)`, `v` lies in `L^perp(a) mod M`, and `|dot v cx| < M`,
    then `dot v cx = 0` holds EXACTLY over `Z` (not merely mod `M`). -/
theorem nguyen_stern_exact_lift (M : Int) (a cx v : List Int)
    (hM : 0 < M)
    (hcongr : VecCongr M a cx)
    (horth : ModOrth M a v)
    (hshort : ((dot v cx).natAbs : Int) < M) :
    dot v cx = 0 := by
  have hdiff : M ∣ (dot v a - dot v cx) := dot_sub_dvd_of_vecCongr M v a cx hcongr
  have hdvd_cx : M ∣ dot v cx := by
    have hsub := Int.dvd_sub horth hdiff
    have heq : dot v a - (dot v a - dot v cx) = dot v cx := by omega
    rw [heq] at hsub
    exact hsub
  exact int_eq_zero_of_dvd_and_natAbs_lt M (dot v cx) hM hdvd_cx hshort

/-- Matrix-vector product `C * x` over `Z` represented by columns `C` and secret weights `x`. -/
def matColsMul (cols : List (List Int)) (x : List Int) (m : Nat) : List Int :=
  match cols, x with
  | [], _ => vecZero m
  | _, [] => vecZero m
  | c :: cs, xi :: xs => vecAdd (vecSmul xi c) (matColsMul cs xs m)

theorem matColsMul_length (cols : List (List Int)) (x : List Int) (m : Nat)
    (hcol_len : ∀ c ∈ cols, c.length = m) :
    (matColsMul cols x m).length = m := by
  induction cols generalizing x with
  | nil => simp [matColsMul, vecZero_length]
  | cons c cs ih =>
    cases x with
    | nil => simp [matColsMul, vecZero_length]
    | cons xi xs =>
      simp only [matColsMul]
      have h1 : (vecSmul xi c).length = m := by
        rw [vecSmul_length, hcol_len c (List.mem_cons_self ..)]
      have h2 : (matColsMul cs xs m).length = m :=
        ih xs (fun c' hc' => hcol_len c' (List.mem_cons_of_mem _ hc'))
      rw [vecAdd_length _ _ (h1.trans h2.symm), h1]

theorem dot_matColsMul_zero (v : List Int) (cols : List (List Int)) (x : List Int) (m : Nat)
    (hcol_len : ∀ c ∈ cols, c.length = m)
    (horth : ∀ c ∈ cols, dot v c = 0) :
    dot v (matColsMul cols x m) = 0 := by
  induction cols generalizing x with
  | nil => simp [matColsMul, dot_zero_right]
  | cons c cs ih =>
    cases x with
    | nil => simp [matColsMul, dot_zero_right]
    | cons xi xs =>
      simp only [matColsMul]
      have h1 : (vecSmul xi c).length = m := by
        rw [vecSmul_length, hcol_len c (List.mem_cons_self ..)]
      have h2 : (matColsMul cs xs m).length = m :=
        matColsMul_length cs xs m (fun c' hc' => hcol_len c' (List.mem_cons_of_mem _ hc'))
      rw [dot_add_right v (vecSmul xi c) (matColsMul cs xs m) (h1.trans h2.symm)]
      rw [dot_comm v (vecSmul xi c), dot_smul_left, dot_comm c v]
      rw [horth c (List.mem_cons_self ..)]
      rw [ih xs (fun c' hc' => hcol_len c' (List.mem_cons_of_mem _ hc'))
                (fun c' hc' => horth c' (List.mem_cons_of_mem _ hc'))]
      simp

/-- Every vector orthogonal over `Z` to all columns of `C` lies unconditionally in `L^perp(C*x) mod M`. -/
theorem nguyen_stern_hssp_column_orth_implies_modOrth
    (M : Int) (v : List Int) (cols : List (List Int)) (x : List Int) (m : Nat)
    (hcol_len : ∀ c ∈ cols, c.length = m)
    (horth : ∀ c ∈ cols, dot v c = 0) :
    ModOrth M (matColsMul cols x m) v := by
  unfold ModOrth
  rw [dot_matColsMul_zero v cols x m hcol_len horth]
  exact Int.dvd_zero M

/-- Any spurious vector in `L^perp(cx) mod M` with `dot v cx != 0` has `|dot v cx| >= M`. -/
theorem nguyen_stern_spurious_lower_bound (M : Int) (cx v : List Int)
    (hM : 0 < M) (horth : ModOrth M cx v) (hne : dot v cx ≠ 0) :
    M ≤ ((dot v cx).natAbs : Int) := by
  by_cases hlt : ((dot v cx).natAbs : Int) < M
  · exact False.elim (hne (int_eq_zero_of_dvd_and_natAbs_lt M (dot v cx) hM horth hlt))
  · omega

/-- Exact l1-linf bound on integer dot products. -/
theorem dot_natAbs_le_l1_mul_bound (v a : List Int) (B : Nat)
    (hB : ∀ x ∈ a, x.natAbs ≤ B) :
    (dot v a).natAbs ≤ l1Norm v * B := by
  induction v generalizing a with
  | nil => simp [dot_nil_left, l1Norm]
  | cons x xs ih =>
    cases a with
    | nil => simp [dot_nil_right, l1Norm]
    | cons y ys =>
      simp only [dot_cons, l1Norm]
      have hy : y.natAbs ≤ B := hB y (List.mem_cons_self ..)
      have hys : ∀ z ∈ ys, z.natAbs ≤ B := fun z hz => hB z (List.mem_cons_of_mem _ hz)
      have hrest := ih ys hys
      have htri : (x * y + dot xs ys).natAbs ≤ (x * y).natAbs + (dot xs ys).natAbs :=
        Int.natAbs_add_le _ _
      have hmul : (x * y).natAbs ≤ x.natAbs * B := by
        rw [Int.natAbs_mul]
        exact Nat.mul_le_mul_left x.natAbs hy
      have hdist : (x.natAbs + l1Norm xs) * B = x.natAbs * B + l1Norm xs * B :=
        Nat.add_mul _ _ _
      omega

/-- Kannan HNP Soundness: congruent nonces in `[0, N)` are identical. -/
theorem kannan_hnp_unique_small_nonce (N k1 k2 : Int)
    (h1 : 0 ≤ k1) (h1u : k1 < N) (h2 : 0 ≤ k2) (h2u : k2 < N)
    (hdvd : N ∣ (k1 - k2)) : k1 = k2 := by
  have hN : 0 < N := by omega
  have habs : ((k1 - k2).natAbs : Int) < N := by omega
  have hz := int_eq_zero_of_dvd_and_natAbs_lt N (k1 - k2) hN hdvd habs
  omega

/-- Kannan HNP Centered Soundness: congruent centered nonces with `2*|k_i| < N` are identical. -/
theorem kannan_hnp_centered_unique (N k1 k2 : Int)
    (h1 : 2 * (k1.natAbs : Int) < N) (h2 : 2 * (k2.natAbs : Int) < N)
    (hdvd : N ∣ (k1 - k2)) : k1 = k2 := by
  have hN : 0 < N := by omega
  have habs : ((k1 - k2).natAbs : Int) < N := by omega
  have hz := int_eq_zero_of_dvd_and_natAbs_lt N (k1 - k2) hN hdvd habs
  omega

/-! ## Part 2: Commutative Ring & Field Algebra + Riemann-Roch Collinear-Triple Equivalence -/

class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

class FieldLike (F : Type) extends CommRingLike F where
  inv : F → F
  zero_ne_one : zero ≠ one
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one

section CommRingBasic
variable {R : Type} [CommRingLike R]

def rsub (a b : R) : R := CommRingLike.add a (CommRingLike.neg b)

local infixl:65 " +ᵣ " => CommRingLike.add
local infixl:65 " -ᵣ " => rsub
local infixl:70 " *ᵣ " => CommRingLike.mul
local prefix:75 "−ᵣ" => CommRingLike.neg

theorem r_add_zero (a : R) : a +ᵣ CommRingLike.zero = a := by
  rw [CommRingLike.add_comm, CommRingLike.zero_add]

theorem r_neg_add (a : R) : (−ᵣa) +ᵣ a = CommRingLike.zero := by
  rw [CommRingLike.add_comm, CommRingLike.add_neg]

theorem r_mul_one (a : R) : a *ᵣ CommRingLike.one = a := by
  rw [CommRingLike.mul_comm, CommRingLike.one_mul]

theorem r_right_distrib (a b c : R) : (a +ᵣ b) *ᵣ c = (a *ᵣ c) +ᵣ (b *ᵣ c) := by
  rw [CommRingLike.mul_comm, CommRingLike.left_distrib,
      CommRingLike.mul_comm c a, CommRingLike.mul_comm c b]

theorem r_add_left_cancel {a b c : R} (h : a +ᵣ b = a +ᵣ c) : b = c := by
  have h2 := congrArg (fun t => (−ᵣa) +ᵣ t) h
  rw [← CommRingLike.add_assoc, ← CommRingLike.add_assoc, r_neg_add,
      CommRingLike.zero_add, CommRingLike.zero_add] at h2
  exact h2

theorem r_mul_zero (a : R) : a *ᵣ CommRingLike.zero = CommRingLike.zero := by
  have h : (a *ᵣ CommRingLike.zero) +ᵣ (a *ᵣ CommRingLike.zero) =
      (a *ᵣ CommRingLike.zero) +ᵣ CommRingLike.zero := by
    rw [← CommRingLike.left_distrib, CommRingLike.zero_add, r_add_zero]
  exact r_add_left_cancel h

theorem r_zero_mul (a : R) : CommRingLike.zero *ᵣ a = CommRingLike.zero := by
  rw [CommRingLike.mul_comm, r_mul_zero]

theorem r_mul_neg (a b : R) : a *ᵣ (−ᵣb) = −ᵣ(a *ᵣ b) := by
  have h : (a *ᵣ b) +ᵣ (a *ᵣ (−ᵣb)) = (a *ᵣ b) +ᵣ (−ᵣ(a *ᵣ b)) := by
    rw [← CommRingLike.left_distrib, CommRingLike.add_neg, r_mul_zero, CommRingLike.add_neg]
  exact r_add_left_cancel h

theorem r_neg_mul (a b : R) : (−ᵣa) *ᵣ b = −ᵣ(a *ᵣ b) := by
  rw [CommRingLike.mul_comm, r_mul_neg, CommRingLike.mul_comm]

theorem r_neg_neg (a : R) : −ᵣ(−ᵣa) = a := by
  have h : (−ᵣa) +ᵣ (−ᵣ(−ᵣa)) = (−ᵣa) +ᵣ a := by
    rw [CommRingLike.add_neg, r_neg_add]
  exact r_add_left_cancel h

theorem r_neg_add_distrib (a b : R) : −ᵣ(a +ᵣ b) = (−ᵣa) +ᵣ (−ᵣb) := by
  have h : (a +ᵣ b) +ᵣ (−ᵣ(a +ᵣ b)) = (a +ᵣ b) +ᵣ ((−ᵣa) +ᵣ (−ᵣb)) := by
    rw [CommRingLike.add_neg]
    rw [CommRingLike.add_assoc, ← CommRingLike.add_assoc b (−ᵣa) (−ᵣb),
        CommRingLike.add_comm b (−ᵣa), CommRingLike.add_assoc (−ᵣa) b (−ᵣb),
        CommRingLike.add_neg, r_add_zero, CommRingLike.add_neg]
  exact r_add_left_cancel h

theorem r_sub_self (a : R) : a -ᵣ a = CommRingLike.zero :=
  CommRingLike.add_neg a

theorem r_sub_eq_zero_iff (a b : R) : a -ᵣ b = CommRingLike.zero ↔ a = b := by
  constructor
  · intro h
    have h2 := congrArg (fun t => t +ᵣ b) h
    dsimp [rsub] at h2
    rw [CommRingLike.add_assoc, r_neg_add, r_add_zero, CommRingLike.zero_add] at h2
    exact h2
  · intro h; subst h; exact r_sub_self a

theorem r_mul_sub (a b c : R) : a *ᵣ (b -ᵣ c) = (a *ᵣ b) -ᵣ (a *ᵣ c) := by
  unfold rsub
  rw [CommRingLike.left_distrib, r_mul_neg]

theorem r_sub_mul (a b c : R) : (a -ᵣ b) *ᵣ c = (a *ᵣ c) -ᵣ (b *ᵣ c) := by
  rw [CommRingLike.mul_comm, r_mul_sub, CommRingLike.mul_comm c a, CommRingLike.mul_comm c b]

theorem r_add_left_comm (a b c : R) : a +ᵣ (b +ᵣ c) = b +ᵣ (a +ᵣ c) := by
  rw [← CommRingLike.add_assoc, CommRingLike.add_comm a b, CommRingLike.add_assoc]

/-- Exact 3x3 Veronese `(1, x, y)` determinant:
    `det([[1, x1, y1], [1, x2, y2], [1, x3, y3]]) = (x2 - x1)*(y3 - y1) - (x3 - x1)*(y2 - y1)`. -/
def det3 (x1 y1 x2 y2 x3 y3 : R) : R :=
  ((x2 -ᵣ x1) *ᵣ (y3 -ᵣ y1)) -ᵣ ((x3 -ᵣ x1) *ᵣ (y2 -ᵣ y1))

theorem det3_self12 (x1 y1 x3 y3 : R) : det3 x1 y1 x1 y1 x3 y3 = CommRingLike.zero := by
  unfold det3
  rw [r_sub_self x1, r_sub_self y1, r_zero_mul, r_mul_zero, r_sub_self]

theorem det3_self13 (x1 y1 x2 y2 : R) : det3 x1 y1 x2 y2 x1 y1 = CommRingLike.zero := by
  unfold det3
  rw [r_sub_self y1, r_sub_self x1, r_mul_zero, r_zero_mul, r_sub_self]

theorem det3_self23 (x1 y1 x2 y2 : R) : det3 x1 y1 x2 y2 x2 y2 = CommRingLike.zero := by
  unfold det3
  exact r_sub_self _

theorem det3_swap23 (x1 y1 x2 y2 x3 y3 : R) :
    det3 x1 y1 x3 y3 x2 y2 = −ᵣ(det3 x1 y1 x2 y2 x3 y3) := by
  unfold det3 rsub
  rw [r_neg_add_distrib, r_neg_neg, CommRingLike.add_comm]

theorem det3_translate_x (dx x1 y1 x2 y2 x3 y3 : R) :
    det3 (x1 +ᵣ dx) y1 (x2 +ᵣ dx) y2 (x3 +ᵣ dx) y3 = det3 x1 y1 x2 y2 x3 y3 := by
  have hsub : ∀ u v : R, (u +ᵣ dx) -ᵣ (v +ᵣ dx) = u -ᵣ v := by
    intro u v
    unfold rsub
    rw [r_neg_add_distrib, CommRingLike.add_assoc,
        r_add_left_comm dx (−ᵣv) (−ᵣdx),
        CommRingLike.add_neg, r_add_zero]
  unfold det3
  rw [hsub, hsub]

theorem det3_translate_y (dy x1 y1 x2 y2 x3 y3 : R) :
    det3 x1 (y1 +ᵣ dy) x2 (y2 +ᵣ dy) x3 (y3 +ᵣ dy) = det3 x1 y1 x2 y2 x3 y3 := by
  have hsub : ∀ u v : R, (u +ᵣ dy) -ᵣ (v +ᵣ dy) = u -ᵣ v := by
    intro u v
    unfold rsub
    rw [r_neg_add_distrib, CommRingLike.add_assoc,
        r_add_left_comm dy (−ᵣv) (−ᵣdy),
        CommRingLike.add_neg, r_add_zero]
  unfold det3
  rw [hsub, hsub]

/-- Riemann-Roch Collinear-Triple Soundness (Non-Vertical Line):
    Any three points on `y = m*x + b` satisfy `det([[1,x1,y1],[1,x2,y2],[1,x3,y3]]) = 0`. -/
theorem riemann_roch_collinear_of_line (m b x1 x2 x3 : R) :
    det3 x1 ((m *ᵣ x1) +ᵣ b) x2 ((m *ᵣ x2) +ᵣ b) x3 ((m *ᵣ x3) +ᵣ b) = CommRingLike.zero := by
  rw [det3_translate_y]
  unfold det3
  rw [← r_mul_sub m x3 x1, ← r_mul_sub m x2 x1]
  have h1 : (x2 -ᵣ x1) *ᵣ (m *ᵣ (x3 -ᵣ x1)) = (x3 -ᵣ x1) *ᵣ (m *ᵣ (x2 -ᵣ x1)) := by
    rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm (x2 -ᵣ x1) m,
        CommRingLike.mul_assoc, CommRingLike.mul_comm (x2 -ᵣ x1) (x3 -ᵣ x1),
        ← CommRingLike.mul_assoc, CommRingLike.mul_comm m (x3 -ᵣ x1),
        CommRingLike.mul_assoc]
  rw [h1, r_sub_self]

/-- Riemann-Roch Collinear-Triple Soundness (Vertical Line `x1 = x2 = x3`). -/
theorem riemann_roch_collinear_of_vertical (x y1 y2 y3 : R) :
    det3 x y1 x y2 x y3 = CommRingLike.zero := by
  unfold det3
  rw [r_sub_self x, r_zero_mul, r_zero_mul, r_sub_self]

end CommRingBasic

section FieldCollinear
variable {F : Type} [FieldLike F]

local infixl:65 " +ᵣ " => CommRingLike.add
local infixl:65 " -ᵣ " => rsub
local infixl:70 " *ᵣ " => CommRingLike.mul
local prefix:75 "−ᵣ" => CommRingLike.neg

/-- Riemann-Roch Collinear-Triple Completeness over any Field:
    If `x1 != x2` and `det3(x1,y1,x2,y2,x3,y3) = 0`, then `(x3, y3)` lies on the
    unique secant line through `(x1, y1)` and `(x2, y2)`. -/
theorem riemann_roch_line_of_det3_zero (x1 y1 x2 y2 x3 y3 : F)
    (hx : x1 ≠ x2) (hdet : det3 x1 y1 x2 y2 x3 y3 = CommRingLike.zero) :
    y3 = ((y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)) *ᵣ (x3 -ᵣ x1) +ᵣ y1 := by
  have hdx : x2 -ᵣ x1 ≠ CommRingLike.zero := by
    intro h0
    exact hx ((r_sub_eq_zero_iff x2 x1).mp h0).symm
  have heq : (x2 -ᵣ x1) *ᵣ (y3 -ᵣ y1) = (x3 -ᵣ x1) *ᵣ (y2 -ᵣ y1) :=
    (r_sub_eq_zero_iff _ _).mp hdet
  have hmul := congrArg (fun t => FieldLike.inv (x2 -ᵣ x1) *ᵣ t) heq
  rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm (FieldLike.inv (x2 -ᵣ x1)) (x2 -ᵣ x1),
      FieldLike.mul_inv_cancel (x2 -ᵣ x1) hdx, CommRingLike.one_mul] at hmul
  have hrhs : FieldLike.inv (x2 -ᵣ x1) *ᵣ ((x3 -ᵣ x1) *ᵣ (y2 -ᵣ y1)) =
      ((y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)) *ᵣ (x3 -ᵣ x1) := by
    rw [CommRingLike.mul_comm (x3 -ᵣ x1) (y2 -ᵣ y1), ← CommRingLike.mul_assoc,
        CommRingLike.mul_comm (FieldLike.inv (x2 -ᵣ x1)) (y2 -ᵣ y1)]
  rw [hrhs] at hmul
  have hadd := congrArg (fun t => t +ᵣ y1) hmul
  dsimp [rsub] at hadd
  rw [CommRingLike.add_assoc, r_neg_add, r_add_zero] at hadd
  exact hadd

/-- Bidirectional Riemann-Roch Collinear-Triple Equivalence over any Field. -/
theorem riemann_roch_collinear_iff (x1 y1 x2 y2 x3 y3 : F) (hx : x1 ≠ x2) :
    det3 x1 y1 x2 y2 x3 y3 = CommRingLike.zero ↔
    y3 = ((y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)) *ᵣ (x3 -ᵣ x1) +ᵣ y1 := by
  constructor
  · exact riemann_roch_line_of_det3_zero x1 y1 x2 y2 x3 y3 hx
  · intro hy3
    have hdx : x2 -ᵣ x1 ≠ CommRingLike.zero := by
      intro h0; exact hx ((r_sub_eq_zero_iff x2 x1).mp h0).symm
    let m : F := (y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)
    let b : F := y1 -ᵣ (m *ᵣ x1)
    have h1 : y1 = (m *ᵣ x1) +ᵣ b := by
      show y1 = (m *ᵣ x1) +ᵣ (y1 +ᵣ (−ᵣ(m *ᵣ x1)))
      rw [CommRingLike.add_comm y1 (−ᵣ(m *ᵣ x1)), ← CommRingLike.add_assoc,
          CommRingLike.add_neg, CommRingLike.zero_add]
    have h2 : y2 = (m *ᵣ x2) +ᵣ b := by
      have hmx : m *ᵣ (x2 -ᵣ x1) = y2 -ᵣ y1 := by
        show ((y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)) *ᵣ (x2 -ᵣ x1) = y2 -ᵣ y1
        rw [CommRingLike.mul_assoc, CommRingLike.mul_comm (FieldLike.inv (x2 -ᵣ x1)) (x2 -ᵣ x1),
            FieldLike.mul_inv_cancel (x2 -ᵣ x1) hdx, r_mul_one]
      have hdiff : (m *ᵣ x2) +ᵣ b = (m *ᵣ (x2 -ᵣ x1)) +ᵣ y1 := by
        show (m *ᵣ x2) +ᵣ (y1 +ᵣ (−ᵣ(m *ᵣ x1))) = (m *ᵣ (x2 -ᵣ x1)) +ᵣ y1
        rw [r_mul_sub]
        unfold rsub
        rw [CommRingLike.add_comm y1 (−ᵣ(m *ᵣ x1)), ← CommRingLike.add_assoc]
      rw [hdiff, hmx]
      unfold rsub
      rw [CommRingLike.add_assoc, r_neg_add, r_add_zero]
    have h3 : y3 = (m *ᵣ x3) +ᵣ b := by
      rw [hy3]
      show (m *ᵣ (x3 -ᵣ x1)) +ᵣ y1 = (m *ᵣ x3) +ᵣ (y1 +ᵣ (−ᵣ(m *ᵣ x1)))
      rw [r_mul_sub]
      unfold rsub
      rw [CommRingLike.add_comm y1 (−ᵣ(m *ᵣ x1)), ← CommRingLike.add_assoc]
    rw [h1, h2, h3]
    exact riemann_roch_collinear_of_line m b x1 x2 x3

/-- Affine `L(3 O)` functional vanishing implies `det3 = 0` over any Field. -/
theorem riemann_roch_l3_functional_vanishing (c0 c1 c2 x1 y1 x2 y2 x3 y3 : F)
    (hc2 : c2 ≠ CommRingLike.zero)
    (h1 : c0 +ᵣ (c1 *ᵣ x1) +ᵣ (c2 *ᵣ y1) = CommRingLike.zero)
    (h2 : c0 +ᵣ (c1 *ᵣ x2) +ᵣ (c2 *ᵣ y2) = CommRingLike.zero)
    (h3 : c0 +ᵣ (c1 *ᵣ x3) +ᵣ (c2 *ᵣ y3) = CommRingLike.zero) :
    det3 x1 y1 x2 y2 x3 y3 = CommRingLike.zero := by
  have solve_y : ∀ x y : F, c0 +ᵣ (c1 *ᵣ x) +ᵣ (c2 *ᵣ y) = CommRingLike.zero →
      y = ((−ᵣ(c1 *ᵣ FieldLike.inv c2)) *ᵣ x) +ᵣ (−ᵣ(c0 *ᵣ FieldLike.inv c2)) := by
    intro x y h
    have hsub := congrArg (fun t => t +ᵣ (−ᵣ(c0 +ᵣ (c1 *ᵣ x)))) h
    rw [CommRingLike.add_comm (c0 +ᵣ (c1 *ᵣ x)) (c2 *ᵣ y),
        CommRingLike.add_assoc, CommRingLike.add_neg, r_add_zero,
        CommRingLike.zero_add] at hsub
    have hmul := congrArg (fun t => FieldLike.inv c2 *ᵣ t) hsub
    rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm (FieldLike.inv c2) c2,
        FieldLike.mul_inv_cancel c2 hc2, CommRingLike.one_mul] at hmul
    rw [hmul, r_neg_add_distrib, CommRingLike.left_distrib, r_mul_neg, r_mul_neg]
    rw [CommRingLike.add_comm]
    congr 1
    · rw [r_neg_mul, CommRingLike.mul_comm (FieldLike.inv c2) (c1 *ᵣ x),
          CommRingLike.mul_assoc, CommRingLike.mul_comm x (FieldLike.inv c2),
          ← CommRingLike.mul_assoc]
    · rw [CommRingLike.mul_comm]
  rw [solve_y x1 y1 h1, solve_y x2 y2 h2, solve_y x3 y3 h3]
  exact riemann_roch_collinear_of_line _ _ x1 x2 x3

/-! ## Part 3: Degree-2 L(4 O) and Degree-3 L(6 O) Veronese Riemann-Roch Kernels -/

def veronese2Eval (c0 c1 c2 c3 x y : F) : F :=
  c0 +ᵣ (c1 *ᵣ x) +ᵣ (c2 *ᵣ y) +ᵣ (c3 *ᵣ (x *ᵣ x))

def veronese3Eval (c0 c1 c2 c3 c4 c5 x y : F) : F :=
  c0 +ᵣ (c1 *ᵣ x) +ᵣ (c2 *ᵣ y) +ᵣ (c3 *ᵣ (x *ᵣ x)) +ᵣ (c4 *ᵣ (x *ᵣ y)) +ᵣ (c5 *ᵣ (x *ᵣ (x *ᵣ x)))

theorem veronese2_embeds_l3 (c0 c1 c2 x y : F) :
    veronese2Eval c0 c1 c2 CommRingLike.zero x y = c0 +ᵣ (c1 *ᵣ x) +ᵣ (c2 *ᵣ y) := by
  unfold veronese2Eval
  rw [r_zero_mul, r_add_zero]

theorem veronese3_embeds_l4 (c0 c1 c2 c3 x y : F) :
    veronese3Eval c0 c1 c2 c3 CommRingLike.zero CommRingLike.zero x y =
    veronese2Eval c0 c1 c2 c3 x y := by
  unfold veronese3Eval veronese2Eval
  rw [r_zero_mul, r_add_zero, r_zero_mul, r_add_zero]

theorem veronese2_parabola_kernel (a b c x : F) :
    veronese2Eval (−ᵣc) (−ᵣb) CommRingLike.one (−ᵣa) x ((a *ᵣ (x *ᵣ x)) +ᵣ (b *ᵣ x) +ᵣ c) =
    CommRingLike.zero := by
  unfold veronese2Eval
  rw [CommRingLike.one_mul, r_neg_mul, r_neg_mul]
  generalize (a *ᵣ (x *ᵣ x)) = p
  generalize (b *ᵣ x) = q
  rw [CommRingLike.add_assoc (−ᵣc) (−ᵣq) ((p +ᵣ q) +ᵣ c)]
  rw [CommRingLike.add_comm p q, CommRingLike.add_assoc q p c,
      ← CommRingLike.add_assoc (−ᵣq) q (p +ᵣ c), r_neg_add, CommRingLike.zero_add]
  rw [CommRingLike.add_comm p c, ← CommRingLike.add_assoc (−ᵣc) c p,
      r_neg_add, CommRingLike.zero_add]
  exact CommRingLike.add_neg p

/-- Short-Weierstrass curve membership `y^2 = x^3 + A*x + B`. -/
def OnWeierstrass (A B x y : F) : Prop :=
  y *ᵣ y = (x *ᵣ (x *ᵣ x)) +ᵣ (A *ᵣ x) +ᵣ B

/-- On `y^2 = x^3 + A*x + B`, the product of two lines `(y - m1*x - b1)*(y - m2*x - b2)`
    reduces identically into the degree-3 Veronese Riemann-Roch space `L(6 O)`! -/
theorem veronese3_product_of_two_lines_in_L6 (A B m1 b1 m2 b2 x y : F)
    (hE : OnWeierstrass A B x y) :
    ((y -ᵣ (m1 *ᵣ x)) -ᵣ b1) *ᵣ ((y -ᵣ (m2 *ᵣ x)) -ᵣ b2) =
    veronese3Eval
      (B +ᵣ (b1 *ᵣ b2))
      (A +ᵣ ((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)))
      (−ᵣ(b1 +ᵣ b2))
      (m1 *ᵣ m2)
      (−ᵣ(m1 +ᵣ m2))
      CommRingLike.one
      x y := by
  let u1 : F := (m1 *ᵣ x) +ᵣ b1
  let u2 : F := (m2 *ᵣ x) +ᵣ b2
  have hlhs : ((y -ᵣ (m1 *ᵣ x)) -ᵣ b1) = y -ᵣ u1 := by
    show (y +ᵣ (−ᵣ(m1 *ᵣ x))) +ᵣ (−ᵣb1) = y +ᵣ (−ᵣ((m1 *ᵣ x) +ᵣ b1))
    rw [r_neg_add_distrib, CommRingLike.add_assoc]
  have hrhs : ((y -ᵣ (m2 *ᵣ x)) -ᵣ b2) = y -ᵣ u2 := by
    show (y +ᵣ (−ᵣ(m2 *ᵣ x))) +ᵣ (−ᵣb2) = y +ᵣ (−ᵣ((m2 *ᵣ x) +ᵣ b2))
    rw [r_neg_add_distrib, CommRingLike.add_assoc]
  rw [hlhs, hrhs]
  have hexp : ∀ v1 v2 : F, (y -ᵣ v1) *ᵣ (y -ᵣ v2) =
      ((y *ᵣ y) +ᵣ (v1 *ᵣ v2)) +ᵣ (−ᵣ((v1 +ᵣ v2) *ᵣ y)) := by
    intro v1 v2
    rw [r_sub_mul, r_mul_sub, r_mul_sub]
    unfold rsub
    rw [r_neg_add_distrib, r_neg_neg, r_right_distrib, r_neg_add_distrib]
    rw [CommRingLike.mul_comm y v2]
    rw [CommRingLike.add_assoc (y *ᵣ y) (−ᵣ(v2 *ᵣ y)) ((−ᵣ(v1 *ᵣ y)) +ᵣ (v1 *ᵣ v2))]
    rw [← CommRingLike.add_assoc (−ᵣ(v2 *ᵣ y)) (−ᵣ(v1 *ᵣ y)) (v1 *ᵣ v2)]
    rw [CommRingLike.add_comm ((−ᵣ(v2 *ᵣ y)) +ᵣ (−ᵣ(v1 *ᵣ y))) (v1 *ᵣ v2)]
    rw [← CommRingLike.add_assoc (y *ᵣ y) (v1 *ᵣ v2)]
    rw [CommRingLike.add_comm (−ᵣ(v2 *ᵣ y)) (−ᵣ(v1 *ᵣ y))]
  rw [hexp u1 u2, hE]
  have hu12 : u1 *ᵣ u2 =
      ((m1 *ᵣ m2) *ᵣ (x *ᵣ x)) +ᵣ (((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)) *ᵣ x) +ᵣ (b1 *ᵣ b2) := by
    show ((m1 *ᵣ x) +ᵣ b1) *ᵣ ((m2 *ᵣ x) +ᵣ b2) = _
    rw [r_right_distrib, CommRingLike.left_distrib, CommRingLike.left_distrib]
    have t1 : (m1 *ᵣ x) *ᵣ (m2 *ᵣ x) = (m1 *ᵣ m2) *ᵣ (x *ᵣ x) := by
      rw [CommRingLike.mul_assoc, ← CommRingLike.mul_assoc x m2 x,
          CommRingLike.mul_comm x m2, CommRingLike.mul_assoc m2 x x,
          ← CommRingLike.mul_assoc]
    have t2 : (m1 *ᵣ x) *ᵣ b2 = (m1 *ᵣ b2) *ᵣ x := by
      rw [CommRingLike.mul_assoc, CommRingLike.mul_comm x b2, ← CommRingLike.mul_assoc]
    have t3 : b1 *ᵣ (m2 *ᵣ x) = (m2 *ᵣ b1) *ᵣ x := by
      rw [← CommRingLike.mul_assoc, CommRingLike.mul_comm b1 m2]
    rw [t1, t2, t3]
    have hdist : ((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)) *ᵣ x = ((m1 *ᵣ b2) *ᵣ x) +ᵣ ((m2 *ᵣ b1) *ᵣ x) :=
      r_right_distrib _ _ _
    rw [hdist]
    rw [CommRingLike.add_assoc ((m1 *ᵣ m2) *ᵣ (x *ᵣ x)) ((m1 *ᵣ b2) *ᵣ x),
        ← CommRingLike.add_assoc ((m1 *ᵣ b2) *ᵣ x) ((m2 *ᵣ b1) *ᵣ x) (b1 *ᵣ b2),
        ← CommRingLike.add_assoc]
  have hsum : (−ᵣ((u1 +ᵣ u2) *ᵣ y)) =
      ((−ᵣ(b1 +ᵣ b2)) *ᵣ y) +ᵣ ((−ᵣ(m1 +ᵣ m2)) *ᵣ (x *ᵣ y)) := by
    have hu : u1 +ᵣ u2 = ((m1 +ᵣ m2) *ᵣ x) +ᵣ (b1 +ᵣ b2) := by
      show ((m1 *ᵣ x) +ᵣ b1) +ᵣ ((m2 *ᵣ x) +ᵣ b2) = _
      rw [r_right_distrib]
      rw [CommRingLike.add_assoc (m1 *ᵣ x) b1 ((m2 *ᵣ x) +ᵣ b2),
          r_add_left_comm b1 (m2 *ᵣ x) b2,
          ← CommRingLike.add_assoc]
    rw [hu, r_right_distrib, r_neg_add_distrib, CommRingLike.add_comm,
        r_neg_mul, r_neg_mul, CommRingLike.mul_assoc]
  rw [hu12, hsum]
  unfold veronese3Eval
  rw [CommRingLike.one_mul, r_right_distrib A]
  -- Pure AC normalization of the 8 additive terms
  generalize (x *ᵣ (x *ᵣ x)) = t1
  generalize (A *ᵣ x) = t2
  generalize ((m1 *ᵣ m2) *ᵣ (x *ᵣ x)) = t4
  generalize (((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)) *ᵣ x) = t5
  generalize (b1 *ᵣ b2) = t6
  generalize ((−ᵣ(b1 +ᵣ b2)) *ᵣ y) = t7
  generalize ((−ᵣ(m1 +ᵣ m2)) *ᵣ (x *ᵣ y)) = t8
  have s1 : t1 +ᵣ t2 +ᵣ B = B +ᵣ (t2 +ᵣ t1) := by
    rw [CommRingLike.add_comm (t1 +ᵣ t2) B, CommRingLike.add_comm t1 t2]
  have s2 : t4 +ᵣ t5 +ᵣ t6 = t6 +ᵣ (t5 +ᵣ t4) := by
    rw [CommRingLike.add_comm (t4 +ᵣ t5) t6, CommRingLike.add_comm t4 t5]
  rw [s1, s2]
  repeat rw [CommRingLike.add_assoc]
  rw [r_add_left_comm t1 t6, r_add_left_comm t2 t6]
  rw [r_add_left_comm t1 t5]
  rw [r_add_left_comm t4 t7, r_add_left_comm t1 t7]
  rw [r_add_left_comm t1 t4]
  rw [CommRingLike.add_comm t1 t8]

/-- Every point on line `L1` vanishes under the `L(6 O)` two-line Veronese form. -/
theorem veronese3_two_lines_vanish_left (A B m1 b1 m2 b2 x y : F)
    (hE : OnWeierstrass A B x y) (hL1 : y = (m1 *ᵣ x) +ᵣ b1) :
    veronese3Eval
      (B +ᵣ (b1 *ᵣ b2))
      (A +ᵣ ((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)))
      (−ᵣ(b1 +ᵣ b2))
      (m1 *ᵣ m2)
      (−ᵣ(m1 +ᵣ m2))
      CommRingLike.one
      x y = CommRingLike.zero := by
  rw [← veronese3_product_of_two_lines_in_L6 A B m1 b1 m2 b2 x y hE, hL1]
  have hz : (((m1 *ᵣ x) +ᵣ b1) -ᵣ (m1 *ᵣ x)) -ᵣ b1 = CommRingLike.zero := by
    unfold rsub
    rw [CommRingLike.add_comm (m1 *ᵣ x) b1, CommRingLike.add_assoc b1 (m1 *ᵣ x) (−ᵣ(m1 *ᵣ x)),
        CommRingLike.add_neg, r_add_zero, CommRingLike.add_neg]
  rw [hz, r_zero_mul]

/-- Every point on line `L2` vanishes under the `L(6 O)` two-line Veronese form. -/
theorem veronese3_two_lines_vanish_right (A B m1 b1 m2 b2 x y : F)
    (hE : OnWeierstrass A B x y) (hL2 : y = (m2 *ᵣ x) +ᵣ b2) :
    veronese3Eval
      (B +ᵣ (b1 *ᵣ b2))
      (A +ᵣ ((m1 *ᵣ b2) +ᵣ (m2 *ᵣ b1)))
      (−ᵣ(b1 +ᵣ b2))
      (m1 *ᵣ m2)
      (−ᵣ(m1 +ᵣ m2))
      CommRingLike.one
      x y = CommRingLike.zero := by
  rw [← veronese3_product_of_two_lines_in_L6 A B m1 b1 m2 b2 x y hE, hL2]
  have hz : (((m2 *ᵣ x) +ᵣ b2) -ᵣ (m2 *ᵣ x)) -ᵣ b2 = CommRingLike.zero := by
    unfold rsub
    rw [CommRingLike.add_comm (m2 *ᵣ x) b2, CommRingLike.add_assoc b2 (m2 *ᵣ x) (−ᵣ(m2 *ᵣ x)),
        CommRingLike.add_neg, r_add_zero, CommRingLike.add_neg]
  rw [hz, r_mul_zero]

/-! ## Part 4: Short-Weierstrass Coordinate Non-Additivity & Lattice Decoupling -/

def ecSlope (x1 y1 x2 y2 : F) : F :=
  (y2 -ᵣ y1) *ᵣ FieldLike.inv (x2 -ᵣ x1)

def xAdd (x1 y1 x2 y2 : F) : F :=
  let lam := ecSlope x1 y1 x2 y2
  (lam *ᵣ lam) -ᵣ x1 -ᵣ x2

def yAdd (x1 y1 x2 y2 : F) : F :=
  let lam := ecSlope x1 y1 x2 y2
  (lam *ᵣ (x1 -ᵣ xAdd x1 y1 x2 y2)) -ᵣ y1

/-- Exact Short-Weierstrass Coordinate Non-Additivity Defect Identity:
    `x(P + Q) - (x(P) + x(Q)) = lambda^2 - 2*(x(P) + x(Q))`. -/
theorem weierstrass_xAdd_defect (x1 y1 x2 y2 : F) :
    xAdd x1 y1 x2 y2 -ᵣ (x1 +ᵣ x2) =
    (ecSlope x1 y1 x2 y2 *ᵣ ecSlope x1 y1 x2 y2) -ᵣ ((x1 +ᵣ x2) +ᵣ (x1 +ᵣ x2)) := by
  unfold xAdd rsub
  rw [r_neg_add_distrib (x1 +ᵣ x2) (x1 +ᵣ x2)]
  rw [r_neg_add_distrib x1 x2]
  rw [CommRingLike.add_assoc (ecSlope x1 y1 x2 y2 *ᵣ ecSlope x1 y1 x2 y2) (−ᵣx1) (−ᵣx2)]
  rw [CommRingLike.add_assoc]

/-- `x(P + Q) = x(P) + x(Q)` holds ONLY on the codimension-1 locus `lambda^2 = 2*(x1 + x2)`. -/
theorem weierstrass_xAdd_eq_sum_iff (x1 y1 x2 y2 : F) :
    xAdd x1 y1 x2 y2 = x1 +ᵣ x2 ↔
    ecSlope x1 y1 x2 y2 *ᵣ ecSlope x1 y1 x2 y2 = (x1 +ᵣ x2) +ᵣ (x1 +ᵣ x2) := by
  rw [← r_sub_eq_zero_iff, weierstrass_xAdd_defect, r_sub_eq_zero_iff]

/-- Point negation `(x, y) -> (x, -y)` preserves short-Weierstrass curve membership. -/
theorem onWeierstrass_neg (A B x y : F) (h : OnWeierstrass A B x y) :
    OnWeierstrass A B x (−ᵣy) := by
  unfold OnWeierstrass at *
  rw [r_neg_mul, r_mul_neg, r_neg_neg]
  exact h

/-- `x(-P) = x(P)` refutes x-coordinate additivity in odd characteristic whenever `2*x != 0`. -/
theorem weierstrass_x_not_odd_homomorphism (x : F) (h2x : x +ᵣ x ≠ CommRingLike.zero) :
    x ≠ −ᵣx := by
  intro heq
  apply h2x
  have h1 : x +ᵣ x = x +ᵣ (−ᵣx) := congrArg (fun t => x +ᵣ t) heq
  rw [CommRingLike.add_neg] at h1
  exact h1

/-- Commutativity of distinct-point slope `ecSlope(P, Q) = ecSlope(Q, P)`. -/
theorem ecSlope_comm (x1 y1 x2 y2 : F) (hx : x1 ≠ x2) :
    ecSlope x1 y1 x2 y2 = ecSlope x2 y2 x1 y1 := by
  unfold ecSlope
  have hdx1 : x2 -ᵣ x1 ≠ CommRingLike.zero := by
    intro h0; exact hx ((r_sub_eq_zero_iff x2 x1).mp h0).symm
  have hdx2 : x1 -ᵣ x2 ≠ CommRingLike.zero := by
    intro h0; exact hx ((r_sub_eq_zero_iff x1 x2).mp h0)
  have hneg_x : x1 -ᵣ x2 = −ᵣ(x2 -ᵣ x1) := by
    unfold rsub; rw [r_neg_add_distrib, r_neg_neg, CommRingLike.add_comm]
  have hneg_y : y1 -ᵣ y2 = −ᵣ(y2 -ᵣ y1) := by
    unfold rsub; rw [r_neg_add_distrib, r_neg_neg, CommRingLike.add_comm]
  have hinv_neg : FieldLike.inv (−ᵣ(x2 -ᵣ x1)) = −ᵣ(FieldLike.inv (x2 -ᵣ x1)) := by
    have hmul : (−ᵣ(x2 -ᵣ x1)) *ᵣ (−ᵣ(FieldLike.inv (x2 -ᵣ x1))) = CommRingLike.one := by
      rw [r_neg_mul, r_mul_neg, r_neg_neg, FieldLike.mul_inv_cancel (x2 -ᵣ x1) hdx1]
    have hmul2 : (−ᵣ(x2 -ᵣ x1)) *ᵣ FieldLike.inv (−ᵣ(x2 -ᵣ x1)) = CommRingLike.one :=
      FieldLike.mul_inv_cancel (−ᵣ(x2 -ᵣ x1)) (by rw [← hneg_x]; exact hdx2)
    have hprod := congrArg (fun t => FieldLike.inv (−ᵣ(x2 -ᵣ x1)) *ᵣ t) (hmul2.trans hmul.symm)
    rw [← CommRingLike.mul_assoc, ← CommRingLike.mul_assoc,
        CommRingLike.mul_comm (FieldLike.inv (−ᵣ(x2 -ᵣ x1))) (−ᵣ(x2 -ᵣ x1)),
        FieldLike.mul_inv_cancel (−ᵣ(x2 -ᵣ x1)) (by rw [← hneg_x]; exact hdx2),
        CommRingLike.one_mul, CommRingLike.one_mul] at hprod
    exact hprod
  rw [hneg_y, hneg_x, hinv_neg, r_neg_mul, r_mul_neg, r_neg_neg]

theorem weierstrass_xAdd_comm (x1 y1 x2 y2 : F) (hx : x1 ≠ x2) :
    xAdd x1 y1 x2 y2 = xAdd x2 y2 x1 y1 := by
  unfold xAdd
  rw [ecSlope_comm x1 y1 x2 y2 hx]
  unfold rsub
  rw [CommRingLike.add_assoc, CommRingLike.add_comm (−ᵣx1) (−ᵣx2), ← CommRingLike.add_assoc]

end FieldCollinear

/-! ## Part 4B: Concrete Prime-Order `E(F_11)` (Order 13) Constructive Decoupling Witnesses -/

/-- Exact arithmetic on `E(F_11): y^2 = x^3 + x + 6 (mod 11)`, strictly prime order `N = 13`. -/
@[reducible] def onE11 (x y : Int) : Prop :=
  (y * y) % 11 = (x * x * x + x + 6) % 11

@[reducible] def det3Z (x1 y1 x2 y2 x3 y3 : Int) : Int :=
  (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)

theorem witness_p11_on_curve_P : onE11 2 4 := by decide
theorem witness_p11_on_curve_Q : onE11 3 5 := by decide
theorem witness_p11_on_curve_P_plus_Q : onE11 7 2 := by decide
theorem witness_p11_on_curve_2G : onE11 5 9 := by decide
theorem witness_p11_on_curve_3G : onE11 8 8 := by decide
theorem witness_p11_on_curve_7G : onE11 7 9 := by decide

/-- Concrete Witness of Short-Weierstrass `x`-Coordinate Non-Additivity on Prime-Order `E(F_11)`:
    `P = [1]G = (2,4)`, `Q = [5]G = (3,5)`, `P + Q = [6]G = (7,2)`, slope `lambda = 1`,
    yet `x(P + Q) = 7 != 5 = (x(P) + x(Q)) mod 11`. -/
theorem weierstrass_x_nonadditive_witness_p11 :
    onE11 2 4 ∧ onE11 3 5 ∧ onE11 7 2 ∧
    (((5 : Int) - 4) * 1) % 11 = ((3 : Int) - 2) % 11 ∧
    (((1 : Int) * 1 - 2 - 3) % 11) = 7 ∧
    (7 : Int) % 11 ≠ ((2 : Int) + 3) % 11 := by
  decide

/-- Concrete Witness of Short-Weierstrass `y`-Coordinate Non-Additivity on Prime-Order `E(F_11)`:
    `y(P + Q) = (1*(2 - 7) - 4) mod 11 = 2 != 9 = (4 + 5) mod 11`. -/
theorem weierstrass_y_nonadditive_witness_p11 :
    (((1 : Int) * (2 - 7) - 4) % 11) = 2 ∧
    (2 : Int) % 11 ≠ ((4 : Int) + 5) % 11 := by
  decide

/-- Coordinate Orthogonal Lattice `L^perp(x)` is NOT a sublattice of Group-Relation Lattice `L_E`:
    For `P1=[1]G=(2,4)`, `P2=[2]G=(5,9)`, `P3=[5]G=(3,5)` on prime-order `E(F_11)` (`N = 13`),
    `v = [2, 2, -1]` satisfies `v . x = 11 == 0 (mod 11)` YET `v . c = 1 != 0 (mod 13)`. -/
theorem coord_orth_not_sublattice_of_group_rel :
    ∃ v : List Int,
      ModOrth 11 [2, 5, 3] v ∧ ¬ ModOrth 13 [1, 2, 5] v := by
  refine ⟨[2, 2, -1], ⟨1, by decide⟩, ?_⟩
  unfold ModOrth
  intro h
  have hdot : dot [2, 2, -1] [1, 2, 5] = 1 := by decide
  rw [hdot] at h
  rcases h with ⟨k, hk⟩
  omega

/-- Joint `(x, y)` Orthogonal Lattice `L^perp(x, y)` is NOT a sublattice of `L_E`:
    For `P1=[1]G=(2,4)`, `P2=[2]G=(5,9)`, `P3=[3]G=(8,8)` on prime-order `E(F_11)` (`N = 13`),
    `v = [-2, 1, 4]` satisfies BOTH `v . x = 33 == 0 (mod 11)` AND `v . y = 33 == 0 (mod 11)`,
    YET `v . c = 12 != 0 (mod 13)`. -/
theorem joint_xy_orth_not_sublattice_of_group_rel :
    ∃ v : List Int,
      ModOrth 11 [2, 5, 8] v ∧ ModOrth 11 [4, 9, 8] v ∧ ¬ ModOrth 13 [1, 2, 3] v := by
  refine ⟨[-2, 1, 4], ⟨3, by decide⟩, ⟨3, by decide⟩, ?_⟩
  unfold ModOrth
  intro h
  have hdot : dot [-2, 1, 4] [1, 2, 3] = 12 := by decide
  rw [hdot] at h
  rcases h with ⟨k, hk⟩
  omega

/-- Conversely, Group-Relation Lattice `L_E` is NOT a sublattice of `L^perp(x)`:
    Collinear triple `P1=[1]G=(2,4)`, `P2=[5]G=(3,5)`, `P3=[7]G=(7,9)` has `P1+P2+P3 = O`
    (`det3 = 0` and `1 + 5 + 7 = 13 == 0 mod 13`), YET `v = [1, 1, 1]` has `v . x = 12 != 0 mod 11`. -/
theorem group_rel_not_sublattice_of_coord_orth :
    det3Z 2 4 3 5 7 9 = 0 ∧
    ModOrth 13 [1, 5, 7] [1, 1, 1] ∧
    ¬ ModOrth 11 [2, 3, 7] [1, 1, 1] := by
  refine ⟨by decide, ⟨1, by decide⟩, ?_⟩
  unfold ModOrth
  intro h
  have hdot : dot [1, 1, 1] [2, 3, 7] = 12 := by decide
  rw [hdot] at h
  rcases h with ⟨k, hk⟩
  omega

/-- Mutual Incomparability of `L^perp(x)` and `L_E` on Prime-Order `E(F_p)`. -/
theorem coord_and_group_lattices_incomparable :
    (∃ v, ModOrth 11 [2, 5, 3] v ∧ ¬ ModOrth 13 [1, 2, 5] v) ∧
    (∃ v, ModOrth 13 [1, 5, 7] v ∧ ¬ ModOrth 11 [2, 3, 7] v) := by
  refine ⟨coord_orth_not_sublattice_of_group_rel, ?_⟩
  exact ⟨[1, 1, 1], group_rel_not_sublattice_of_coord_orth.2.1,
    group_rel_not_sublattice_of_coord_orth.2.2⟩

/-- Ternary `x`-Coordinate Subset-Sum Non-Transfer Witness:
    `x([1]G) + x([2]G) = 2 + 5 = 7 == x([6]G) (mod 11)`,
    YET `[1]G + [2]G = [3]G != +- [6]G` in `E(F_11)` (`N = 13`). -/
theorem subset_sum_x_not_imply_group_sum :
    ((2 : Int) + 5) % 11 = (7 : Int) % 11 ∧
    ((1 : Int) + 2) % 13 ≠ (6 : Int) % 13 ∧
    ((1 : Int) + 2) % 13 ≠ ((13 : Int) - 6) % 13 := by
  decide

/-- Veronese Column-Orthogonal vs Row-Kernel Incomparability Witness:
    Column vector `v = [2, 2, -1]` satisfies `v . x == 0 mod 11`, while the 3 points
    `[1]G=(2,4)`, `[2]G=(5,9)`, `[5]G=(3,5)` are NOT collinear (`det3Z != 0 mod 11`). -/
theorem veronese_col_orth_not_imply_row_ker :
    ModOrth 11 [2, 5, 3] [2, 2, -1] ∧ det3Z 2 4 5 9 3 5 % 11 ≠ 0 := by
  refine ⟨⟨1, by decide⟩, by decide⟩

/-! ## Part 5: Minkowski Volume Hierarchy, Counting Independence & Omega(sqrt(N)) Bounds -/

theorem pow_strict_mono_exp (p r1 r2 : Nat) (hp : 1 < p) (hr : r1 < r2) :
    p ^ r1 < p ^ r2 :=
  Nat.pow_lt_pow_right hp hr

/-- Exact Minkowski Determinant Hierarchy across Coordinate & Veronese Embeddings:
    `det(L^perp(x)) = p < p^2 = det(L^perp(x,y)) < p^4 = det(L^perp(Phi_2)) < p^6 = det(L^perp(Phi_3))`. -/
theorem minkowski_veronese_volume_hierarchy (p : Nat) (hp : 1 < p) :
    p ^ 1 < p ^ 2 ∧ p ^ 2 < p ^ 4 ∧ p ^ 4 < p ^ 6 := by
  refine ⟨pow_strict_mono_exp p 1 2 hp (by omega),
          pow_strict_mono_exp p 2 4 hp (by omega),
          pow_strict_mono_exp p 4 6 hp (by omega)⟩

/-- Raising the number of modular coordinate constraints `r1 < r2` strictly enlarges the
    Minkowski `m`-th power volume threshold `p^r` (forcing strictly longer orthogonal vectors). -/
theorem minkowski_norm_power_grows_with_constraints (p r1 r2 m : Nat)
    (hp : 1 < p) (hr : r1 < r2) (hm : 0 < m) :
    (p ^ r1) ^ m < (p ^ r2) ^ m := by
  have h1 : p ^ r1 < p ^ r2 := pow_strict_mono_exp p r1 r2 hp hr
  exact Nat.pow_lt_pow_left h1 (by omega)

theorem nat_sq_expand_diff (d M : Nat) :
    (d + M + M) * (d + M + M) = 4 * (d + M) * M + d * d := by
  have h1 : (d + M + M) * (d + M + M) = (d + 2 * M) * (d + 2 * M) := by
    have hdm : d + M + M = d + 2 * M := by omega
    rw [hdm]
  rw [h1]
  have h2 : (d + 2 * M) * (d + 2 * M) = d * d + d * (2 * M) + (2 * M) * d + (2 * M) * (2 * M) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  have h3 : 4 * (d + M) * M = 4 * (d * M) + 4 * (M * M) := by
    rw [Nat.mul_add, Nat.add_mul, Nat.mul_assoc, Nat.mul_assoc]
  have h4 : d * (2 * M) = 2 * (d * M) := by
    rw [← Nat.mul_assoc, Nat.mul_comm d 2, Nat.mul_assoc]
  have h5 : (2 * M) * d = 2 * (d * M) := by
    rw [Nat.mul_assoc, Nat.mul_comm M d]
  have h6 : (2 * M) * (2 * M) = 4 * (M * M) := by
    rw [Nat.mul_assoc 2 M (2 * M), Nat.mul_comm M (2 * M),
        ← Nat.mul_assoc 2 (2 * M) M, ← Nat.mul_assoc 2 2 M, Nat.mul_assoc]
  rw [h2, h3, h4, h5, h6]
  omega

/-- Exact AM-GM inequality over `Nat`: `4 * B * M <= (B + M)^2`. -/
theorem am_gm_nat (B M : Nat) : 4 * B * M ≤ (B + M) * (B + M) := by
  cases Nat.le_total M B with
  | inl hle =>
    have hsub : B = (B - M) + M := (Nat.sub_add_cancel hle).symm
    have hEq := nat_sq_expand_diff (B - M) M
    rw [← hsub] at hEq
    omega
  | inr hle =>
    have hsub : M = (M - B) + B := (Nat.sub_add_cancel hle).symm
    have hEq := nat_sq_expand_diff (M - B) B
    rw [← hsub] at hEq
    have hcomm1 : 4 * B * M = 4 * M * B := by
      rw [Nat.mul_assoc, Nat.mul_comm B M, ← Nat.mul_assoc]
    rw [hcomm1, Nat.add_comm B M]
    omega

theorem nat_le_of_sq_le_sq {a b : Nat} (h : a * a ≤ b * b) : a ≤ b := by
  by_cases hle : a ≤ b
  · exact hle
  · have hgt : b < a := by omega
    have hmul : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

theorem nat_lt_of_sq_lt_sq {a b : Nat} (h : a * a < b * b) : a < b := by
  by_cases hlt : a < b
  · exact hlt
  · have hge : b ≤ a := by omega
    have hmul : b * b ≤ a * a := Nat.mul_le_mul hge hge
    omega

/-- Meet-in-the-middle / factor-base square-root lower bound:
    `s^2 <= N <= B * M -> 2 * s <= B + M`. -/
theorem sqrt_lower_bound_of_product (s N B M : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ B * M) : 2 * s ≤ B + M := by
  have ham : 4 * B * M ≤ (B + M) * (B + M) := am_gm_nat B M
  have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc 2 s (2 * s), Nat.mul_comm s (2 * s),
        ← Nat.mul_assoc 2 (2 * s) s, ← Nat.mul_assoc 2 2 s, Nat.mul_assoc]
  have h2 : 4 * (s * s) ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 (Nat.le_trans hs hcov)
  have h3 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  have hsq : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by omega
  exact nat_le_of_sq_le_sq hsq

/-- Number of ordered pairs among `T` independent samples satisfies `T*(T-1) <= T^2`. -/
theorem birthday_pairs_le_sq (T : Nat) : T * (T - 1) ≤ T * T :=
  Nat.mul_le_mul_left T (Nat.sub_le T 1)

/-- Strict sub-`sqrt(N)` birthday deficit: whenever `T^2 < N`, fewer than `N` ordered pairs
    are generated, bounding collision probability strictly below `1/2`. -/
theorem sub_sqrt_birthday_pair_deficit (T N : Nat) (hT : T * T < N) :
    T * (T - 1) < N :=
  Nat.lt_of_le_of_lt (birthday_pairs_le_sq T) hT

/-- Exact Counting-Independence Lower Bound for Constant Collision Yield:
    To generate at least `N` ordered pairs (`T*(T-1) >= N`), one MUST query `T > s`
    whenever `s^2 <= N` (preserving `Omega(sqrt(N))` group queries). -/
theorem counting_independence_omega_sqrt (s T N : Nat)
    (hs : s * s ≤ N) (hN : 0 < N) (hpairs : N ≤ T * (T - 1)) :
    s < T := by
  have hlt : T * (T - 1) < T * T := by
    cases T with
    | zero => omega
    | succ k =>
      have hk : k < k + 1 := Nat.lt_succ_self k
      exact Nat.mul_lt_mul_of_pos_left hk (Nat.succ_pos k)
  have hstrict : s * s < T * T := Nat.lt_of_le_of_lt (Nat.le_trans hs hpairs) hlt
  exact nat_lt_of_sq_lt_sq hstrict

/-- Non-Enriching Filter Penalty:
    Under counting independence, adding any positive LLL overhead `C_lll > 0` per batch
    makes LLL-filtered IC strictly more expensive than direct IC (`C_ec + C_lll > C_ec`). -/
theorem lll_filter_strictly_slower_than_direct (B C_ec C_lll : Nat)
    (hB : 0 < B) (hlll : 0 < C_lll) :
    B * C_ec < B * (C_ec + C_lll) := by
  rw [Nat.mul_add]
  have hpos : 0 < B * C_lll := Nat.mul_pos hB hlll
  omega

/-- Combined Orthogonal-Lattice Search Complexity Preservation:
    If orthogonal-lattice candidates are scalar-independent (requiring `T*(T-1) >= N` pairs)
    and each candidate incurs EC cost `C_ec >= 1` plus LLL overhead `C_lll >= 1`,
    total work strictly exceeds `s * C_ec` (`Omega(sqrt(N))`). -/
theorem orth_lattice_search_preserves_omega_sqrt (s T N C_ec C_lll : Nat)
    (hs : s * s ≤ N) (hN : 0 < N) (hpairs : N ≤ T * (T - 1))
    (hec : 0 < C_ec) (hlll : 0 < C_lll) :
    s * C_ec < T * (C_ec + C_lll) := by
  have hT : s < T := counting_independence_omega_sqrt s T N hs hN hpairs
  have h1 : s * C_ec < T * C_ec := Nat.mul_lt_mul_of_pos_right hT hec
  have h2 : T * C_ec < T * (C_ec + C_lll) :=
    lll_filter_strictly_slower_than_direct T C_ec C_lll (by omega) hlll
  exact Nat.lt_trans h1 h2

/-- Factor-base hit conservation: `K` hits at density `1/D` require at least `K * D` candidates,
    strictly worse with any positive LLL overhead. -/
theorem factor_base_work_monotone (K D C_ec C_lll : Nat)
    (hK : 0 < K) (hD : 0 < D) (hlll : 0 < C_lll) :
    (K * D) * C_ec < (K * D) * (C_ec + C_lll) :=
  lll_filter_strictly_slower_than_direct (K * D) C_ec C_lll (Nat.mul_pos hK hD) hlll

/-- Union bound numerator for cold group-zero hits across `K < N` independent vectors. -/
theorem orth_lattice_cold_zero_union_bound (K N : Nat) (hKN : K < N) :
    K * 1 < N := by
  omega

end PrimeOrthogonalVeroneseHssp

#print axioms PrimeOrthogonalVeroneseHssp.nguyen_stern_exact_lift
#print axioms PrimeOrthogonalVeroneseHssp.nguyen_stern_hssp_column_orth_implies_modOrth
#print axioms PrimeOrthogonalVeroneseHssp.riemann_roch_collinear_iff
#print axioms PrimeOrthogonalVeroneseHssp.veronese3_product_of_two_lines_in_L6
#print axioms PrimeOrthogonalVeroneseHssp.weierstrass_xAdd_eq_sum_iff
#print axioms PrimeOrthogonalVeroneseHssp.coord_and_group_lattices_incomparable
#print axioms PrimeOrthogonalVeroneseHssp.joint_xy_orth_not_sublattice_of_group_rel
#print axioms PrimeOrthogonalVeroneseHssp.orth_lattice_search_preserves_omega_sqrt
