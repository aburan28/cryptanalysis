/-
  TwoCoreColGPivot.lean — Core Lean 4 (v4.34.1, zero Mathlib) formalization for
  experiment BANDED-2CORE-COLG-PIVOT-20261221:
  (a) `colG_pivot_zero_fb_soundness` & `colG_pivot_recovers_unique_secret`:
      In homogeneous Pure Index Calculus over `Z/rZ`, if `u^T A` vanishes (mod `r`) on all
      factor-base columns `0..B-1`, equals `1` (mod `r`) on `col_G`, and equals `c_Q` (mod `r`)
      on `col_Q`, and every row of `A` vanishes (mod `r`) against the true discrete-log vector
      `(z_0, ..., z_{B-1}, 1, x_secret)^T`, then `r ∣ (1 + c_Q * x_secret)` (and hence
      `(1 + c_Q * x_secret) % r = 0`), regardless of how many factor-base columns `j < B` have
      zero column weight (unseen coupon-collector singletons!).
  (b) `degree1_leaf_peeling_preserves_fb_kernel`:
      If factor-base column `j0 < B` has nonzero weight mod `r` in only a single row `i0 < R`
      whose entry `A_fb i0 j0` is invertible mod `r`, then every row-combination `u` that
      vanishes mod `r` on all factor-base columns `0..B-1` satisfies `r ∣ u i0`; hence setting
      `u_peeled i0 = 0` (deleting row `i0`) preserves factor-base vanishing and preserves the
      `col_G` and `col_Q` projections modulo `r`.
  (c) `banded_single_window_bound`, `banded_conditional_hit_rate_bound`, and
      `banded_sliding_window_tradeoff`:
      Exact natural-number binomial bounds proving `B^m * C(w, m) ≤ w^m * C(B, m)`,
      `B^(m-1) * C(w-1, m-1) ≤ w^(m-1) * C(B-1, m-1)`, and
      `B^m * C(w-1, m-1) ≤ m * w^(m-1) * C(B, m)` (plus `C(w, 2) * B ≤ w * B * C(w-1, 1)`).
-/

namespace TwoCoreColGPivot

/-! ### Section 1: Finite Integer Sums & Modular Divisibility Infrastructure -/

/-- Sum `f 0 + f 1 + ... + f (n - 1)` over `Int`. -/
def finSum : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n + 1, f => finSum n f + f n

theorem finSum_add (n : Nat) (f g : Nat → Int) :
    finSum n (fun i => f i + g i) = finSum n f + finSum n g := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp [finSum, ih]
    omega

theorem finSum_mul_left (n : Nat) (c : Int) (f : Nat → Int) :
    finSum n (fun i => c * f i) = c * finSum n f := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp [finSum, ih, Int.mul_add]

theorem finSum_mul_right (n : Nat) (f : Nat → Int) (c : Int) :
    finSum n (fun i => f i * c) = finSum n f * c := by
  induction n with
  | zero => simp [finSum]
  | succ k ih =>
    simp [finSum, ih, Int.add_mul]

/-- Fubini / bilinear sum interchange for `R x B` integer matrices. -/
theorem finSum_comm_bilinear (R B : Nat) (u : Nat → Int) (A : Nat → Nat → Int) (z : Nat → Int) :
    finSum R (fun i => u i * finSum B (fun j => A i j * z j)) =
      finSum B (fun j => finSum R (fun i => u i * A i j) * z j) := by
  induction R with
  | zero =>
    induction B with
    | zero => simp [finSum]
    | succ b ihb =>
      simp [finSum] at ihb ⊢
      omega
  | succ k ih =>
    rw [finSum, ih]
    have h_row :
        u k * finSum B (fun j => A k j * z j) =
          finSum B (fun j => (u k * A k j) * z j) := by
      rw [← finSum_mul_left]
      congr 1
      funext j
      rw [Int.mul_assoc]
    rw [h_row, ← finSum_add]
    congr 1
    funext j
    simp [finSum, Int.add_mul]

theorem dvd_add_int {r a b : Int} (ha : r ∣ a) (hb : r ∣ b) : r ∣ (a + b) := by
  rcases ha with ⟨ka, rfl⟩
  rcases hb with ⟨kb, rfl⟩
  exact ⟨ka + kb, by rw [Int.mul_add]⟩

theorem dvd_sub_int {r a b : Int} (ha : r ∣ a) (hb : r ∣ b) : r ∣ (a - b) := by
  rcases ha with ⟨ka, rfl⟩
  rcases hb with ⟨kb, rfl⟩
  exact ⟨ka - kb, by rw [Int.mul_sub]⟩

theorem dvd_mul_left_int {r a : Int} (c : Int) (ha : r ∣ a) : r ∣ (c * a) := by
  rcases ha with ⟨k, rfl⟩
  exact ⟨c * k, by rw [← Int.mul_assoc, Int.mul_comm c r, Int.mul_assoc]⟩

theorem dvd_mul_right_int {r a : Int} (ha : r ∣ a) (c : Int) : r ∣ (a * c) := by
  rcases ha with ⟨k, rfl⟩
  exact ⟨k * c, by rw [Int.mul_assoc]⟩

theorem dvd_finSum (n : Nat) (r : Int) (f : Nat → Int)
    (h : ∀ i, i < n → r ∣ f i) : r ∣ finSum n f := by
  induction n with
  | zero => exact ⟨0, by simp [finSum]⟩
  | succ k ih =>
    rw [finSum]
    apply dvd_add_int
    · exact ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    · exact h k (Nat.lt_succ_self k)

/-! ### Section 2: Theorem (a) — `col_G`-Pivot Zero-Factor-Base Soundness -/

/--
  **Theorem (a1) (`colG_pivot_zero_fb_soundness`):**
  Suppose every row `i < R` of `[A_fb | A_g | A_q]` vanishes modulo `r` against the true
  discrete-log vector `(z_0, ..., z_{B-1}, 1, x_secret)^T`, and a row-combination `u` satisfies:
  - `(u^T A_fb)_j ≡ 0 (mod r)` for every factor-base column `j < B`,
  - `u^T A_g ≡ 1 (mod r)` (`col_G` is a monic pivot),
  - `u^T A_q ≡ c_Q (mod r)` (`col_Q` remains free with entry `c_Q`).
  Then `r ∣ (1 + c_Q * x_secret)` and `(1 + c_Q * x_secret) % r = 0`, even when arbitrarily many
  factor-base columns `j < B` are completely unseen (`∀ i, A_fb i j = 0`).
-/
theorem colG_pivot_zero_fb_soundness
    (R B : Nat) (r x_secret c_Q : Int)
    (A_fb : Nat → Nat → Int) (A_g A_q u z : Nat → Int)
    (h_rows : ∀ i, i < R → r ∣ (finSum B (fun j => A_fb i j * z j) + A_g i + A_q i * x_secret))
    (h_fb_zero : ∀ j, j < B → r ∣ finSum R (fun i => u i * A_fb i j))
    (h_g_piv : r ∣ (finSum R (fun i => u i * A_g i) - 1))
    (h_q_val : r ∣ (finSum R (fun i => u i * A_q i) - c_Q)) :
    r ∣ (1 + c_Q * x_secret) ∧ (1 + c_Q * x_secret) % r = 0 := by
  have h_comb :
      r ∣ finSum R (fun i => u i * (finSum B (fun j => A_fb i j * z j) + A_g i + A_q i * x_secret)) :=
    dvd_finSum R r _ (fun i hi => dvd_mul_left_int (u i) (h_rows i hi))
  have h_expand :
      finSum R (fun i => u i * (finSum B (fun j => A_fb i j * z j) + A_g i + A_q i * x_secret)) =
        finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) +
          finSum R (fun i => u i * A_g i) +
          finSum R (fun i => u i * A_q i) * x_secret := by
    have h1 :
        finSum R (fun i => u i * (finSum B (fun j => A_fb i j * z j) + A_g i + A_q i * x_secret)) =
          finSum R (fun i =>
            (u i * finSum B (fun j => A_fb i j * z j) + u i * A_g i) + (u i * A_q i) * x_secret) := by
      congr 1
      funext i
      rw [Int.mul_add, Int.mul_add, Int.mul_assoc]
    rw [h1, finSum_add, finSum_add, finSum_comm_bilinear, finSum_mul_right]
  rw [h_expand] at h_comb
  have h_fb_sum : r ∣ finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) :=
    dvd_finSum B r _ (fun j hj => dvd_mul_right_int (h_fb_zero j hj) (z j))
  have h_gq :
      r ∣ (finSum R (fun i => u i * A_g i) + finSum R (fun i => u i * A_q i) * x_secret) := by
    have h_reassoc :
        finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) +
            finSum R (fun i => u i * A_g i) +
            finSum R (fun i => u i * A_q i) * x_secret =
          finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) +
            (finSum R (fun i => u i * A_g i) + finSum R (fun i => u i * A_q i) * x_secret) := by
      omega
    rw [h_reassoc] at h_comb
    have h_diff := dvd_sub_int h_comb h_fb_sum
    have h_cancel :
        (finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) +
          (finSum R (fun i => u i * A_g i) + finSum R (fun i => u i * A_q i) * x_secret)) -
          finSum B (fun j => finSum R (fun i => u i * A_fb i j) * z j) =
          finSum R (fun i => u i * A_g i) + finSum R (fun i => u i * A_q i) * x_secret := by
      omega
    rw [h_cancel] at h_diff
    exact h_diff
  have h_qx : r ∣ ((finSum R (fun i => u i * A_q i) - c_Q) * x_secret) :=
    dvd_mul_right_int h_q_val x_secret
  have h_shift := dvd_sub_int (dvd_sub_int h_gq h_g_piv) h_qx
  have h_id :
      (finSum R (fun i => u i * A_g i) + finSum R (fun i => u i * A_q i) * x_secret) -
          (finSum R (fun i => u i * A_g i) - 1) -
          (finSum R (fun i => u i * A_q i) - c_Q) * x_secret =
        1 + c_Q * x_secret := by
    rw [Int.sub_mul]
    omega
  rw [h_id] at h_shift
  refine ⟨h_shift, ?_⟩
  exact Int.emod_eq_zero_of_dvd h_shift

/--
  **Theorem (a2) (`colG_pivot_recovers_unique_secret`):**
  Whenever `(-c_Q) * x_rec ≡ 1 (mod r)` (`x_rec = (-c_Q)^{-1} mod r`), the `col_G` pivot
  uniquely certifies `x_secret ≡ x_rec (mod r)` (`(x_secret - x_rec) % r = 0`).
-/
theorem colG_pivot_recovers_unique_secret
    (r x_secret c_Q x_rec : Int)
    (h_eq : r ∣ (1 + c_Q * x_secret))
    (h_inv : r ∣ ((-c_Q) * x_rec - 1)) :
    r ∣ (x_secret - x_rec) ∧ (x_secret - x_rec) % r = 0 := by
  have h1 : r ∣ (x_rec * (1 + c_Q * x_secret)) := dvd_mul_left_int x_rec h_eq
  have h2 : r ∣ (((-c_Q) * x_rec - 1) * x_secret) := dvd_mul_right_int h_inv x_secret
  have h_sum := dvd_add_int h1 h2
  have h_alg :
      x_rec * (1 + c_Q * x_secret) + ((-c_Q) * x_rec - 1) * x_secret =
        -(x_secret - x_rec) := by
    rw [Int.mul_add, Int.sub_mul, Int.neg_mul, Int.neg_mul,
        Int.mul_comm x_rec (c_Q * x_secret), Int.mul_right_comm c_Q x_secret x_rec]
    omega
  rw [h_alg] at h_sum
  have h_neg := dvd_mul_left_int (-1) h_sum
  have h_clean : (-1 : Int) * -(x_secret - x_rec) = x_secret - x_rec := by omega
  rw [h_clean] at h_neg
  exact ⟨h_neg, Int.emod_eq_zero_of_dvd h_neg⟩

/-! ### Section 3: Theorem (b) — Degree-1 Leaf-Peeling Preservation -/

theorem finSum_congr (n : Nat) (f g : Nat → Int) (h : ∀ i, i < n → f i = g i) :
    finSum n f = finSum n g := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [finSum, finSum, ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k)]

/-- Replacing a single index `i0 < R` by `0` subtracts `f i0` from `finSum R f`. -/
theorem finSum_erase_at (R i0 : Nat) (f : Nat → Int) (h_lt : i0 < R) :
    finSum R (fun i => if i = i0 then 0 else f i) = finSum R f - f i0 := by
  induction R with
  | zero => exact absurd h_lt (Nat.not_lt_zero i0)
  | succ k ih =>
    by_cases h_eq : i0 = k
    · subst h_eq
      have h_prev :
          finSum i0 (fun i => if i = i0 then 0 else f i) = finSum i0 f :=
        finSum_congr i0 _ _ (fun i hi => by
          have hne : i ≠ i0 := Nat.ne_of_lt hi
          simp [hne])
      have h_self : (if i0 = i0 then (0 : Int) else f i0) = 0 := by simp
      rw [finSum, finSum, h_self, h_prev]
      omega
    · have h_lt_k : i0 < k := Nat.lt_of_le_of_ne (Nat.le_of_lt_succ h_lt) h_eq
      have h_ne_k : k ≠ i0 := fun h => h_eq h.symm
      simp [finSum, h_ne_k, ih h_lt_k]
      omega

/-- If `f i ≡ 0 (mod r)` for all `i < R` with `i ≠ i0`, then `finSum R f ≡ f i0 (mod r)`. -/
theorem finSum_single_support_mod (R i0 : Nat) (r : Int) (f : Nat → Int)
    (h_lt : i0 < R)
    (h_zero_other : ∀ i, i < R → i ≠ i0 → r ∣ f i) :
    r ∣ (finSum R f - f i0) := by
  have h_erased : r ∣ finSum R (fun i => if i = i0 then 0 else f i) := by
    apply dvd_finSum
    intro i hi
    by_cases heq : i = i0
    · subst heq
      have hz : (if i = i then (0 : Int) else f i) = 0 := by simp
      rw [hz]
      exact ⟨0, by simp⟩
    · have hnz : (if i = i0 then (0 : Int) else f i) = f i := by simp [heq]
      rw [hnz]
      exact h_zero_other i hi heq
  rw [finSum_erase_at R i0 f h_lt] at h_erased
  exact h_erased

/--
  **Theorem (b) (`degree1_leaf_peeling_preserves_fb_kernel`):**
  Suppose column `j0 < B` has degree `1` in row `i0 < R`: every other row `i ≠ i0` has
  `r ∣ A_fb i j0`, while `A_fb i0 j0` has a modular inverse `inv_a` (`r ∣ (A_fb i0 j0 * inv_a - 1)`).
  Then ANY row-combination `u` that vanishes mod `r` on all factor-base columns `0..B-1` MUST
  satisfy `r ∣ u i0`. Consequently, deleting row `i0` (`u_peeled i = if i = i0 then 0 else u i`)
  preserves factor-base vanishing on every column `j < B` AND preserves `(u^T A_g) mod r` and
  `(u^T A_q) mod r`.
-/
theorem degree1_leaf_peeling_preserves_fb_kernel
    (R B i0 j0 : Nat) (r inv_a : Int)
    (A_fb : Nat → Nat → Int) (A_g A_q u : Nat → Int)
    (hi0 : i0 < R) (hj0 : j0 < B)
    (h_singleton : ∀ i, i < R → i ≠ i0 → r ∣ A_fb i j0)
    (h_inv : r ∣ (A_fb i0 j0 * inv_a - 1))
    (h_fb_zero : ∀ j, j < B → r ∣ finSum R (fun i => u i * A_fb i j)) :
    let u_peeled := fun i => if i = i0 then (0 : Int) else u i
    r ∣ u i0 ∧
      (∀ j, j < B → r ∣ finSum R (fun i => u_peeled i * A_fb i j)) ∧
      r ∣ (finSum R (fun i => u_peeled i * A_g i) - finSum R (fun i => u i * A_g i)) ∧
      r ∣ (finSum R (fun i => u_peeled i * A_q i) - finSum R (fun i => u i * A_q i)) := by
  intro u_peeled
  have h_col_j0 := h_fb_zero j0 hj0
  have h_isolate : r ∣ (finSum R (fun i => u i * A_fb i j0) - u i0 * A_fb i0 j0) :=
    finSum_single_support_mod R i0 r (fun i => u i * A_fb i j0) hi0
      (fun i hi hne => dvd_mul_left_int (u i) (h_singleton i hi hne))
  have h_prod : r ∣ (u i0 * A_fb i0 j0) := by
    have hd := dvd_sub_int h_col_j0 h_isolate
    have hc : finSum R (fun i => u i * A_fb i j0) -
        (finSum R (fun i => u i * A_fb i j0) - u i0 * A_fb i0 j0) = u i0 * A_fb i0 j0 := by
      omega
    rw [hc] at hd
    exact hd
  have h_ui0 : r ∣ u i0 := by
    have hm1 : r ∣ ((u i0 * A_fb i0 j0) * inv_a) := dvd_mul_right_int h_prod inv_a
    have hm2 : r ∣ (u i0 * (A_fb i0 j0 * inv_a - 1)) := dvd_mul_left_int (u i0) h_inv
    have hd := dvd_sub_int hm1 hm2
    have hc : (u i0 * A_fb i0 j0) * inv_a - u i0 * (A_fb i0 j0 * inv_a - 1) = u i0 := by
      rw [Int.mul_sub, Int.mul_assoc]
      omega
    rw [hc] at hd
    exact hd
  have h_erase_vec : ∀ (v : Nat → Int),
      finSum R (fun i => u_peeled i * v i) = finSum R (fun i => u i * v i) - u i0 * v i0 := by
    intro v
    have h_fn : (fun i => u_peeled i * v i) = (fun i => if i = i0 then 0 else u i * v i) := by
      funext i
      dsimp [u_peeled]
      by_cases h : i = i0 <;> simp [h]
    rw [h_fn, finSum_erase_at R i0 (fun i => u i * v i) hi0]
  refine ⟨h_ui0, ?_, ?_, ?_⟩
  · intro j hj
    rw [h_erase_vec (fun i => A_fb i j)]
    exact dvd_sub_int (h_fb_zero j hj) (dvd_mul_right_int h_ui0 (A_fb i0 j))
  · rw [h_erase_vec A_g]
    have hc : (finSum R (fun i => u i * A_g i) - u i0 * A_g i0) -
        finSum R (fun i => u i * A_g i) = -(u i0 * A_g i0) := by omega
    rw [hc]
    have hm := dvd_mul_left_int (-1) (dvd_mul_right_int h_ui0 (A_g i0))
    have hneg : (-1 : Int) * (u i0 * A_g i0) = -(u i0 * A_g i0) := by omega
    rw [hneg] at hm
    exact hm
  · rw [h_erase_vec A_q]
    have hc : (finSum R (fun i => u i * A_q i) - u i0 * A_q i0) -
        finSum R (fun i => u i * A_q i) = -(u i0 * A_q i0) := by omega
    rw [hc]
    have hm := dvd_mul_left_int (-1) (dvd_mul_right_int h_ui0 (A_q i0))
    have hneg : (-1 : Int) * (u i0 * A_q i0) = -(u i0 * A_q i0) := by omega
    rw [hneg] at hm
    exact hm

/-! ### Section 4: Theorem (c) — Banded-Window Hit-Rate Trade-Off Inequalities -/

/-- Standard binomial coefficient `C(n, k)` via Pascal's recursion. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_one_right (n : Nat) : binom n 1 = n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [binom, ih]
    omega

/-- Binomial absorption identity: `(k + 1) * C(n + 1, k + 1) = (n + 1) * C(n, k)`. -/
theorem binom_absorption (n k : Nat) :
    (k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => rfl
    | succ k' => simp [binom]
  | succ m ih =>
    cases k with
    | zero =>
      simp [binom_one_right, binom]
      omega
    | succ k' =>
      have h_pas : binom (m + 2) (k' + 2) = binom (m + 1) (k' + 1) + binom (m + 1) (k' + 2) := rfl
      rw [h_pas, Nat.mul_add]
      have h_split :
          (k' + 2) * binom (m + 1) (k' + 1) =
            (k' + 1) * binom (m + 1) (k' + 1) + binom (m + 1) (k' + 1) := by
        rw [Nat.succ_mul]
      rw [h_split, ih k', ih (k' + 1)]
      have h_pas2 : binom (m + 1) (k' + 1) = binom m k' + binom m (k' + 1) := rfl
      calc
        (m + 1) * binom m k' + binom (m + 1) (k' + 1) + (m + 1) * binom m (k' + 1)
            = (m + 1) * (binom m k' + binom m (k' + 1)) + binom (m + 1) (k' + 1) := by
              rw [Nat.mul_add]
              omega
        _ = (m + 1) * binom (m + 1) (k' + 1) + binom (m + 1) (k' + 1) := by rw [← h_pas2]
        _ = (m + 2) * binom (m + 1) (k' + 1) := by rw [← Nat.succ_mul]

theorem pow_cross_le (k a b c d : Nat) (h : a * b ≤ c * d) :
    a ^ k * b ^ k ≤ c ^ k * d ^ k := by
  induction k with
  | zero => simp
  | succ m ih =>
    simp [Nat.pow_succ]
    calc
      (a ^ m * a) * (b ^ m * b)
          = (a ^ m * b ^ m) * (a * b) := by
            simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
      _ ≤ (c ^ m * d ^ m) * (c * d) := Nat.mul_le_mul ih h
      _ = (c ^ m * c) * (d ^ m * d) := by
            simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]

theorem pow_pos_nat (x k : Nat) (hx : 0 < x) : 0 < x ^ k := by
  induction k with
  | zero => exact Nat.zero_lt_one
  | succ m ih =>
    rw [Nat.pow_succ]
    exact Nat.mul_pos ih hx

/--
  **Theorem (c1) (`banded_single_window_bound`):**
  For every arity `m` and window width `w ≤ B`, `B^m * C(w, m) ≤ w^m * C(B, m)`
  (i.e. `C(w, m) / C(B, m) ≤ (w / B)^m`).
-/
theorem banded_single_window_bound (m w B : Nat) (hwB : w ≤ B) :
    B ^ m * binom w m ≤ w ^ m * binom B m := by
  induction m generalizing w B with
  | zero => simp [binom]
  | succ k ih =>
    cases w with
    | zero => simp [binom]
    | succ w' =>
      cases B with
      | zero => omega
      | succ B' =>
        have hw' : w' ≤ B' := by omega
        have h_ih := ih w' B' hw'
        have h_step_pow : (B' + 1) ^ k * binom w' k ≤ (w' + 1) ^ k * binom B' k := by
          cases w' with
          | zero =>
            cases k with
            | zero => simp [binom]
            | succ k' => simp [binom]
          | succ w'' =>
            have h_wpos : 0 < w'' + 1 := Nat.succ_pos w''
            have h_Bpos : 0 < B' := Nat.lt_of_lt_of_le h_wpos hw'
            have h_cross_base : (B' + 1) * (w'' + 1) ≤ (w'' + 2) * B' := by
              calc
                (B' + 1) * (w'' + 1) = B' * (w'' + 1) + (w'' + 1) := Nat.succ_mul B' (w'' + 1)
                _ ≤ B' * (w'' + 1) + B' := Nat.add_le_add_left hw' _
                _ = B' * (w'' + 2) := by rw [← Nat.mul_succ B' (w'' + 1)]
                _ = (w'' + 2) * B' := Nat.mul_comm _ _
            have h_cross_k := pow_cross_le k (B' + 1) (w'' + 1) (w'' + 2) B' h_cross_base
            have h_pos_prod : 0 < (w'' + 1) ^ k * B' ^ k :=
              Nat.mul_pos (pow_pos_nat (w'' + 1) k h_wpos) (pow_pos_nat B' k h_Bpos)
            have h_mul := Nat.mul_le_mul h_cross_k h_ih
            have h_lhs :
                ((B' + 1) ^ k * (w'' + 1) ^ k) * (B' ^ k * binom (w'' + 1) k) =
                  ((B' + 1) ^ k * binom (w'' + 1) k) * ((w'' + 1) ^ k * B' ^ k) := by
              simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
            have h_rhs :
                ((w'' + 2) ^ k * B' ^ k) * ((w'' + 1) ^ k * binom B' k) =
                  ((w'' + 2) ^ k * binom B' k) * ((w'' + 1) ^ k * B' ^ k) := by
              simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
            rw [h_lhs, h_rhs] at h_mul
            exact Nat.le_of_mul_le_mul_right h_mul h_pos_prod
        have h_scaled :
            (k + 1) * ((B' + 1) ^ (k + 1) * binom (w' + 1) (k + 1)) ≤
              (k + 1) * ((w' + 1) ^ (k + 1) * binom (B' + 1) (k + 1)) := by
          calc
            (k + 1) * ((B' + 1) ^ (k + 1) * binom (w' + 1) (k + 1))
                = (B' + 1) ^ (k + 1) * ((k + 1) * binom (w' + 1) (k + 1)) := by
                  rw [← Nat.mul_assoc, Nat.mul_comm (k + 1) ((B' + 1) ^ (k + 1)), Nat.mul_assoc]
            _ = (B' + 1) ^ (k + 1) * ((w' + 1) * binom w' k) := by
                  rw [binom_absorption w' k]
            _ = ((B' + 1) * (w' + 1)) * ((B' + 1) ^ k * binom w' k) := by
                  rw [Nat.pow_succ]
                  simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
            _ ≤ ((B' + 1) * (w' + 1)) * ((w' + 1) ^ k * binom B' k) :=
                  Nat.mul_le_mul_left _ h_step_pow
            _ = (w' + 1) ^ (k + 1) * ((B' + 1) * binom B' k) := by
                  rw [Nat.pow_succ]
                  simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
            _ = (w' + 1) ^ (k + 1) * ((k + 1) * binom (B' + 1) (k + 1)) := by
                  rw [← binom_absorption B' k]
            _ = (k + 1) * ((w' + 1) ^ (k + 1) * binom (B' + 1) (k + 1)) := by
                  rw [← Nat.mul_assoc, Nat.mul_comm ((w' + 1) ^ (k + 1)) (k + 1), Nat.mul_assoc]
        exact Nat.le_of_mul_le_mul_left h_scaled (Nat.succ_pos k)

/--
  **Theorem (c2) (`banded_conditional_hit_rate_bound`):**
  For `1 ≤ m ≤ w ≤ B`, conditioned on the leftmost index `i_1`, the remaining `m - 1` indices
  land inside `[i_1 + 1, i_1 + w - 1]` with probability `C(w - 1, m - 1) / C(B - 1, m - 1) ≤ (w / B)^(m - 1)`:
  `B^(m - 1) * C(w - 1, m - 1) ≤ w^(m - 1) * C(B - 1, m - 1)`.
-/
theorem banded_conditional_hit_rate_bound (m w B : Nat)
    (hm : 1 ≤ m) (hmw : m ≤ w) (hwB : w ≤ B) :
    B ^ (m - 1) * binom (w - 1) (m - 1) ≤ w ^ (m - 1) * binom (B - 1) (m - 1) := by
  cases m with
  | zero => omega
  | succ k =>
    cases w with
    | zero => omega
    | succ w' =>
      cases B with
      | zero => omega
      | succ B' =>
        simp
        have hw' : w' ≤ B' := by omega
        have h_base := banded_single_window_bound k w' B' hw'
        cases w' with
        | zero =>
          have hk0 : k = 0 := by omega
          subst hk0
          simp [binom]
        | succ w'' =>
          have h_wpos : 0 < w'' + 1 := Nat.succ_pos w''
          have h_Bpos : 0 < B' := Nat.lt_of_lt_of_le h_wpos hw'
          have h_cross_base : (B' + 1) * (w'' + 1) ≤ (w'' + 2) * B' := by
            calc
              (B' + 1) * (w'' + 1) = B' * (w'' + 1) + (w'' + 1) := Nat.succ_mul B' (w'' + 1)
              _ ≤ B' * (w'' + 1) + B' := Nat.add_le_add_left hw' _
              _ = B' * (w'' + 2) := by rw [← Nat.mul_succ B' (w'' + 1)]
              _ = (w'' + 2) * B' := Nat.mul_comm _ _
          have h_cross_k := pow_cross_le k (B' + 1) (w'' + 1) (w'' + 2) B' h_cross_base
          have h_pos_prod : 0 < (w'' + 1) ^ k * B' ^ k :=
            Nat.mul_pos (pow_pos_nat (w'' + 1) k h_wpos) (pow_pos_nat B' k h_Bpos)
          have h_mul := Nat.mul_le_mul h_cross_k h_base
          have h_lhs :
              ((B' + 1) ^ k * (w'' + 1) ^ k) * (B' ^ k * binom (w'' + 1) k) =
                ((B' + 1) ^ k * binom (w'' + 1) k) * ((w'' + 1) ^ k * B' ^ k) := by
            simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
          have h_rhs :
              ((w'' + 2) ^ k * B' ^ k) * ((w'' + 1) ^ k * binom B' k) =
                ((w'' + 2) ^ k * binom B' k) * ((w'' + 1) ^ k * B' ^ k) := by
            simp [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
          rw [h_lhs, h_rhs] at h_mul
          exact Nat.le_of_mul_le_mul_right h_mul h_pos_prod

/--
  **Theorem (c3) (`banded_sliding_window_tradeoff`):**
  Across all `B` sliding cyclic/interval windows `[j, j + w)` (`1 ≤ m ≤ w ≤ B`), the total number
  of banded `m`-subsets `B * C(w - 1, m - 1)` satisfies:
  `B^m * C(w - 1, m - 1) ≤ m * w^(m - 1) * C(B, m)`
  (i.e. `B * C(w - 1, m - 1) ≤ m * (w / B)^(m - 1) * C(B, m)`),
  and for `m = 2`: `B * C(w, 2) ≤ w * B * C(w - 1, 1)`.
-/
theorem banded_sliding_window_tradeoff (m w B : Nat)
    (hm : 1 ≤ m) (hmw : m ≤ w) (hwB : w ≤ B) :
    B ^ m * binom (w - 1) (m - 1) ≤ m * w ^ (m - 1) * binom B m ∧
      B * binom w 2 ≤ w * B * binom (w - 1) 1 := by
  have h_cond := banded_conditional_hit_rate_bound m w B hm hmw hwB
  refine ⟨?_, ?_⟩
  · cases m with
    | zero => omega
    | succ k =>
      cases B with
      | zero => omega
      | succ B' =>
        simp at h_cond ⊢
        calc
          (B' + 1) ^ (k + 1) * binom (w - 1) k
              = (B' + 1) * ((B' + 1) ^ k * binom (w - 1) k) := by
                rw [Nat.pow_succ]
                simp [Nat.mul_assoc, Nat.mul_comm]
          _ ≤ (B' + 1) * (w ^ k * binom B' k) := Nat.mul_le_mul_left _ h_cond
          _ = w ^ k * ((B' + 1) * binom B' k) := by
                rw [← Nat.mul_assoc, Nat.mul_comm (B' + 1) (w ^ k), Nat.mul_assoc]
          _ = w ^ k * ((k + 1) * binom (B' + 1) (k + 1)) := by
                rw [← binom_absorption B' k]
          _ = (k + 1) * w ^ k * binom (B' + 1) (k + 1) := by
                rw [← Nat.mul_assoc, Nat.mul_comm (w ^ k) (k + 1)]
  · cases w with
    | zero => omega
    | succ w' =>
      have h_abs := binom_absorption w' 1
      have h2 : binom (w' + 1) 2 ≤ (w' + 1) * binom w' 1 := by
        calc
          binom (w' + 1) 2 ≤ 2 * binom (w' + 1) 2 := Nat.le_mul_of_pos_left _ (by decide)
          _ = (w' + 1) * binom w' 1 := h_abs
      calc
        B * binom (w' + 1) 2 ≤ B * ((w' + 1) * binom w' 1) := Nat.mul_le_mul_left B h2
        _ = (w' + 1) * B * binom w' 1 := by
          rw [← Nat.mul_assoc, Nat.mul_comm B (w' + 1)]

end TwoCoreColGPivot

#print axioms TwoCoreColGPivot.colG_pivot_zero_fb_soundness
#print axioms TwoCoreColGPivot.colG_pivot_recovers_unique_secret
#print axioms TwoCoreColGPivot.degree1_leaf_peeling_preserves_fb_kernel
#print axioms TwoCoreColGPivot.banded_single_window_bound
#print axioms TwoCoreColGPivot.banded_conditional_hit_rate_bound
#print axioms TwoCoreColGPivot.banded_sliding_window_tradeoff
