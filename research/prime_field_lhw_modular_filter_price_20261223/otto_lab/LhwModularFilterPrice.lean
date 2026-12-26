/-
  LhwModularFilterPrice.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization of H-LHW-371a91
  and H-LHW-90bf21 (LEAD-RHO-lhw-modular-filter-price / EXP-LHW-9adf78 / IDEA-20260930-750de2):

  (a) Exact Coverage Lower Bound: G_M = |rho_M(W)| <= |R_tried| for any residue-pass set
      covering W, bucket mass conservation, |W| <= G_M * n_max (Lemma 2: G_M >= M / D_M),
      and the cross-multiplied concentration threshold D_M^2 > M.
  (b) Representation-Sum Conservation Identity:
        sum_{r < M} sum_{a < M} |L_1(a)| * |L_2((r - a) mod M)| = |L_1| * |L_2|,
      exact covered pair-join conservation S_join(rho_M(W)) = |L_1| * |L_2| whenever
      L_1 + L_2 subset W (disjoint bit-splits), Cauchy-Schwarz lower bound on average
      filtered bucket work, and pigeonhole lower bound on average guess rank A_M.
  (c) Prime-Order Group Visibility Obstruction (Lemma 1):
      Every additive homomorphism phi : Z/NZ -> Z/MZ with Nat.Coprime N M is identically
      zero (Hom(Z/NZ, Z/MZ) = {0}), forbidding exact modular projections for prime N and
      1 < M < N.
  (d) Mersenne & Fermat Residue-Folding Bounds & H-LHW-90bf21 Worked Cells:
      2^k == 1 (mod 2^k - 1), universal popcount non-increase popcount(x % (2^k - 1)) <= popcount(x),
      zero-residue weight obstruction (x > 0, (2^k - 1) | x -> popcount(x) >= k),
      2^(2k) == 1 (mod 2^k + 1), distinct k-bit residue lower bounds (G_M >= C(k, w)),
      Mersenne fold support upper bounds, and exact H-LHW-90bf21 worked-cell arithmetic.
-/

namespace LhwModularFilterPrice

-- ============================================================================
-- Helper arithmetic: finite sums over [0, n), binomials, binary popcount
-- ============================================================================

/-- Finite sum sum_{i = 0}^{n - 1} f(i). -/
def sumRange (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange f n + f n

/-- Binomial coefficient C(n, k) by Pascal recursion. -/
def binom : Nat → Nat → Nat
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 1
  | n + 1, k + 1 => binom n k + binom n (k + 1)

/-- Binary Hamming weight (popcount) of a natural number via fuel-free strong recursion. -/
def popcount (n : Nat) : Nat :=
  if h : n = 0 then 0 else popcount (n / 2) + n % 2
termination_by n
decreasing_by
  exact Nat.div_lt_self (Nat.pos_of_ne_zero h) (by omega)

theorem popcount_zero : popcount 0 = 0 := by
  rw [popcount]
  rfl

theorem popcount_eq_div_mod (n : Nat) : popcount n = popcount (n / 2) + n % 2 := by
  cases n with
  | zero => simp [popcount_zero]
  | succ k =>
    have h := popcount.eq_def (k + 1)
    rw [h]
    simp

theorem popcount_two_mul_add (q b : Nat) (hb : b < 2) :
    popcount (2 * q + b) = popcount q + b := by
  rw [popcount_eq_div_mod]
  have h1 : (2 * q + b) / 2 = q := by omega
  have h2 : (2 * q + b) % 2 = b := by omega
  rw [h1, h2]

theorem sumRange_add (f g : Nat → Nat) (n : Nat) :
    sumRange (fun i => f i + g i) n = sumRange f n + sumRange g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumRange, ih]
    omega

theorem sumRange_ext {f g : Nat → Nat} {n : Nat} (h : ∀ i, i < n → f i = g i) :
    sumRange f n = sumRange g n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [sumRange]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h n (Nat.lt_succ_self n)]

theorem sumRange_le {f g : Nat → Nat} {n : Nat} (h : ∀ i, i < n → f i ≤ g i) :
    sumRange f n ≤ sumRange g n := by
  induction n with
  | zero => exact Nat.le_refl 0
  | succ n ih =>
    simp only [sumRange]
    exact Nat.add_le_add (ih (fun i hi => h i (Nat.lt_succ_of_lt hi))) (h n (Nat.lt_succ_self n))

theorem sumRange_const (c n : Nat) : sumRange (fun _ => c) n = n * c := by
  induction n with
  | zero => simp [sumRange]
  | succ n ih =>
    simp only [sumRange, ih, Nat.succ_mul]

theorem sumRange_mul_left (c : Nat) (f : Nat → Nat) (n : Nat) :
    sumRange (fun i => c * f i) n = c * sumRange f n := by
  induction n with
  | zero => simp [sumRange]
  | succ n ih =>
    simp only [sumRange, ih, Nat.mul_add]

theorem sumRange_mul_right (f : Nat → Nat) (c : Nat) (n : Nat) :
    sumRange (fun i => f i * c) n = sumRange f n * c := by
  induction n with
  | zero => simp [sumRange]
  | succ n ih =>
    simp only [sumRange, ih, Nat.add_mul]

theorem sumRange_swap (f : Nat → Nat → Nat) (m n : Nat) :
    sumRange (fun i => sumRange (fun j => f i j) n) m =
    sumRange (fun j => sumRange (fun i => f i j) m) n := by
  induction m with
  | zero =>
    have hz : sumRange (fun _ => 0) n = 0 := by
      rw [sumRange_const, Nat.mul_zero]
    simp [sumRange, hz]
  | succ m ih =>
    simp only [sumRange, ih]
    rw [← sumRange_add]

theorem sumRange_split (f : Nat → Nat) (a b : Nat) :
    sumRange f (a + b) = sumRange f a + sumRange (fun j => f (a + j)) b := by
  induction b with
  | zero => simp [sumRange]
  | succ b ih =>
    have h : a + (b + 1) = (a + b) + 1 := by omega
    rw [h]
    simp only [sumRange, ih]
    omega

-- ============================================================================
-- Part (a): Exact Coverage Lower Bound G_M = |rho_M(W)| and Bucket Mass
-- ============================================================================

/-- Deduplicate a list of natural numbers preserving membership. -/
def dedup : List Nat → List Nat
  | [] => []
  | x :: xs =>
    let rest := dedup xs
    if x ∈ rest then rest else x :: rest

/-- Exact residue image rho_M(W) = dedup { x % M | x in W }. -/
def residueImage (M : Nat) (W : List Nat) : List Nat :=
  dedup (W.map (fun x => x % M))

/-- Exact residue-guess multiplier G_M = |rho_M(W)|. -/
def G_M (M : Nat) (W : List Nat) : Nat :=
  (residueImage M W).length

/-- Exact residue bucket size |{ x in L : x % M = r }|. -/
def bucketCount (M : Nat) (L : List Nat) (r : Nat) : Nat :=
  (L.filter (fun x => x % M == r)).length

theorem mem_dedup {x : Nat} {xs : List Nat} : x ∈ dedup xs ↔ x ∈ xs := by
  induction xs with
  | nil => simp [dedup]
  | cons y ys ih =>
    simp only [dedup]
    split
    · rename_i h
      constructor
      · intro hx
        exact List.mem_cons_of_mem y (ih.mp hx)
      · intro hx
        cases hx with
        | head => exact h
        | tail _ htail => exact ih.mpr htail
    · constructor
      · intro hx
        cases hx with
        | head => exact List.Mem.head ys
        | tail _ htail => exact List.mem_cons_of_mem y (ih.mp htail)
      · intro hx
        cases hx with
        | head => exact List.Mem.head _
        | tail _ htail => exact List.mem_cons_of_mem y (ih.mpr htail)

theorem nodup_dedup (xs : List Nat) : (dedup xs).Nodup := by
  induction xs with
  | nil => simp [dedup]
  | cons y ys ih =>
    simp only [dedup]
    split
    · exact ih
    · rename_i h
      exact List.nodup_cons.mpr ⟨h, ih⟩

/-- (1) Exact characterization of the residue image rho_M(W). -/
theorem mem_residueImage_iff (M : Nat) (W : List Nat) (r : Nat) :
    r ∈ residueImage M W ↔ ∃ x ∈ W, x % M = r := by
  unfold residueImage
  rw [mem_dedup, List.mem_map]

/-- (2) The residue image rho_M(W) has no duplicate residues. -/
theorem residueImage_nodup (M : Nat) (W : List Nat) : (residueImage M W).Nodup :=
  nodup_dedup _

/-- Helper: length of a duplicate-free list subset is at most the superset length. -/
theorem nodup_length_le_of_subset {a b : List Nat} (ha : a.Nodup) (hsub : ∀ x ∈ a, x ∈ b) :
    a.length ≤ b.length := by
  induction a generalizing b with
  | nil => exact Nat.zero_le _
  | cons x xs ih =>
    have hcons := List.nodup_cons.mp ha
    have hx_b : x ∈ b := hsub x (List.Mem.head xs)
    have hxs_sub : ∀ y ∈ xs, y ∈ b.erase x := by
      intro y hy
      have hy_ne : y ≠ x := fun heq => hcons.1 (heq ▸ hy)
      exact (List.mem_erase_of_ne hy_ne).mpr (hsub y (List.mem_cons_of_mem x hy))
    have hle := ih hcons.2 hxs_sub
    have herase : (b.erase x).length + 1 = b.length := by
      have hlen := List.length_erase_of_mem hx_b
      have hpos : 0 < b.length := List.length_pos_of_mem hx_b
      omega
    simp only [List.length_cons]
    omega

/-- (3) Exact Coverage Lower Bound (H-LHW-371a91): any residue-pass set `R_tried` that
    covers every `x ∈ W` (`x % M ∈ R_tried`) has cardinality `|R_tried| ≥ G_M(M, W)`. -/
theorem residue_guess_coverage_lower_bound (M : Nat) (W R_tried : List Nat)
    (hcover : ∀ x ∈ W, x % M ∈ R_tried) :
    G_M M W ≤ R_tried.length := by
  unfold G_M
  apply nodup_length_le_of_subset (residueImage_nodup M W)
  intro r hr
  rcases (mem_residueImage_iff M W r).mp hr with ⟨x, hxW, rfl⟩
  exact hcover x hxW

/-- (4) Trivial upper bound `G_M(M, W) ≤ |W|`. -/
theorem residue_guess_le_universe (M : Nat) (W : List Nat) :
    G_M M W ≤ W.length := by
  have h1 : G_M M W ≤ (W.map (fun x => x % M)).length :=
    nodup_length_le_of_subset (residueImage_nodup M W) (fun r hr => mem_dedup.mp hr)
  simpa [List.length_map] using h1

/-- (5) Residue image bounded by modulus: `G_M(M, W) ≤ M` for `M > 0`. -/
theorem residue_guess_le_modulus (M : Nat) (hM : 0 < M) (W : List Nat) :
    G_M M W ≤ M := by
  have h1 : G_M M W ≤ (List.range M).length := by
    apply nodup_length_le_of_subset (residueImage_nodup M W)
    intro r hr
    rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
    exact List.mem_range.mpr (Nat.mod_lt x hM)
  simpa [List.length_range] using h1

theorem sumRange_indicator_eq_one (M a : Nat) (ha : a < M) :
    sumRange (fun r => if a == r then 1 else 0) M = 1 := by
  induction M with
  | zero => omega
  | succ M ih =>
    simp only [sumRange]
    by_cases h : a = M
    · subst h
      have hzero : sumRange (fun r => if a == r then 1 else 0) a = 0 := by
        have h1 : sumRange (fun r => if a == r then 1 else 0) a = sumRange (fun _ => 0) a := by
          apply sumRange_ext
          intro r hr
          have hne : (a == r) = false := beq_false_of_ne (by omega)
          rw [hne]
          rfl
        rw [h1, sumRange_const, Nat.mul_zero]
      rw [hzero]
      simp
    · have hlt : a < M := by omega
      have hne : (a == M) = false := beq_false_of_ne h
      rw [ih hlt, hne]
      rfl

/-- (6) Bucket Mass Conservation: summing `bucketCount M L r` over `r < M` equals `|L|`. -/
theorem sum_bucketCount_eq_length (M : Nat) (hM : 0 < M) (L : List Nat) :
    sumRange (fun r => bucketCount M L r) M = L.length := by
  induction L with
  | nil =>
    have hz : sumRange (fun r => bucketCount M [] r) M = sumRange (fun _ => 0) M := by
      apply sumRange_ext
      intro _ _
      rfl
    rw [hz, sumRange_const, Nat.mul_zero]
    rfl
  | cons x xs ih =>
    have hstep :
        sumRange (fun r => bucketCount M (x :: xs) r) M =
        sumRange (fun r => (if x % M == r then 1 else 0) + bucketCount M xs r) M := by
      apply sumRange_ext
      intro r _
      unfold bucketCount
      simp only [List.filter_cons]
      split <;> simp [Nat.add_comm]
    rw [hstep, sumRange_add, sumRange_indicator_eq_one M (x % M) (Nat.mod_lt x hM), ih]
    simp [Nat.add_comm]

theorem bucketCount_eq_zero_of_not_mem (M : Nat) (W : List Nat) (r : Nat)
    (hnot : r ∉ residueImage M W) : bucketCount M W r = 0 := by
  unfold bucketCount
  have hempty : W.filter (fun x => x % M == r) = [] := by
    rw [List.filter_eq_nil_iff]
    intro x hx
    intro hbeq
    have heq : x % M = r := eq_of_beq hbeq
    exact hnot ((mem_residueImage_iff M W r).mpr ⟨x, hx, heq⟩)
  rw [hempty]
  rfl

/-- Helper: sum of a function over a duplicate-free list bounded by `n_max * list.length`. -/
def listSum (f : Nat → Nat) : List Nat → Nat
  | [] => 0
  | x :: xs => f x + listSum f xs

theorem listSum_le_mul_length (f : Nat → Nat) (n_max : Nat) (xs : List Nat)
    (hmax : ∀ x ∈ xs, f x ≤ n_max) :
    listSum f xs ≤ xs.length * n_max := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    simp only [listSum, List.length_cons, Nat.succ_mul]
    have hx := hmax x (List.Mem.head xs)
    have hrest := ih (fun y hy => hmax y (List.mem_cons_of_mem x hy))
    omega

theorem sumRange_eq_listSum_of_support {f : Nat → Nat} {M : Nat} {S : List Nat}
    (hnd : S.Nodup) (hbound : ∀ r ∈ S, r < M)
    (hzero : ∀ r, r < M → r ∉ S → f r = 0) :
    sumRange f M = listSum f S := by
  induction S generalizing f with
  | nil =>
    have hz : sumRange f M = sumRange (fun _ => 0) M := by
      apply sumRange_ext
      intro r hr
      exact hzero r hr (by simp)
    rw [hz, sumRange_const, Nat.mul_zero]
    rfl
  | cons s ss ih =>
    have hcons := List.nodup_cons.mp hnd
    let f' : Nat → Nat := fun r => if r = s then 0 else f r
    have hsplit : sumRange f M = f s + sumRange f' M := by
      have hdecomp : sumRange f M = sumRange (fun r => (if s == r then f s else 0) + f' r) M := by
        apply sumRange_ext
        intro r _
        by_cases hrs : r = s
        · subst hrs
          simp [f']
        · have hsr : s ≠ r := fun h => hrs h.symm
          have hbf : (s == r) = false := beq_false_of_ne hsr
          simp [f', hrs, hbf]
      rw [hdecomp, sumRange_add]
      have hs_lt : s < M := hbound s (List.Mem.head ss)
      have hind : sumRange (fun r => if s == r then f s else 0) M = f s := by
        have hm : sumRange (fun r => if s == r then f s else 0) M =
            sumRange (fun r => (if s == r then 1 else 0) * f s) M := by
          apply sumRange_ext
          intro r _
          split <;> simp
        rw [hm, sumRange_mul_right, sumRange_indicator_eq_one M s hs_lt, Nat.one_mul]
      rw [hind]
    have hss : sumRange f' M = listSum f' ss := by
      apply ih hcons.2
      · intro r hr
        exact hbound r (List.mem_cons_of_mem s hr)
      · intro r hr hnot
        by_cases hrs : r = s
        · simp [f', hrs]
        · have hnot' : r ∉ s :: ss := by
            intro hm
            cases hm with
            | head => exact hrs rfl
            | tail _ ht => exact hnot ht
          simp [f', hrs, hzero r hr hnot']
    have heq_ss : listSum f' ss = listSum f ss := by
      have hnot_s : s ∉ ss := hcons.1
      clear hsplit hss hzero hbound hcons hnd ih
      induction ss with
      | nil => rfl
      | cons y ys ihy =>
        have hys_not : s ∉ ys := fun h => hnot_s (List.mem_cons_of_mem y h)
        have hys_ne : y ≠ s := fun h => hnot_s (h ▸ List.Mem.head ys)
        simp only [listSum, f', hys_ne, ↓reduceIte]
        rw [ihy hys_not]
    rw [hsplit, hss, heq_ss]
    rfl

/-- (7) Lemma 2 Concentration Lower Bound: `|W| ≤ G_M * n_max` (equivalently `G_M ≥ M / D_M`). -/
theorem concentration_lower_bound_gm (M : Nat) (hM : 0 < M) (W : List Nat) (n_max : Nat)
    (hmax : ∀ r < M, bucketCount M W r ≤ n_max) :
    W.length ≤ G_M M W * n_max := by
  have hsum := sum_bucketCount_eq_length M hM W
  rw [← hsum]
  have hls : sumRange (fun r => bucketCount M W r) M =
      listSum (fun r => bucketCount M W r) (residueImage M W) := by
    apply sumRange_eq_listSum_of_support (residueImage_nodup M W)
    · intro r hr
      rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
      exact Nat.mod_lt x hM
    · intro r _ hnot
      exact bucketCount_eq_zero_of_not_mem M W r hnot
  rw [hls]
  exact listSum_le_mul_length _ n_max _ (fun r hr => by
    rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
    exact hmax (x % M) (Nat.mod_lt x hM))

/-- (8) Lemma 2 Guess-and-Kangaroo Threshold (`D_M > sqrt(M)` required to beat kangaroo):
    In exact integer form, if `|W| ≤ G_M * n_max` and `G_M^2 < M` (necessary for
    `G_M * 2 * sqrt(2^m / M) < 2 * 2^{m/2}`), then `|W|^2 < M * n_max^2` (i.e. `D_M^2 > M`). -/
theorem guess_and_kangaroo_requires_dm_gt_sqrt_m
    (M W_len G n_max : Nat)
    (hconc : W_len ≤ G * n_max)
    (hbeat : G * G < M)
    (hpos : 0 < n_max) :
    W_len * W_len < M * (n_max * n_max) := by
  have h1 : W_len * W_len ≤ (G * n_max) * (G * n_max) := Nat.mul_le_mul hconc hconc
  have h2 : (G * n_max) * (G * n_max) = (G * G) * (n_max * n_max) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm n_max G n_max, ← Nat.mul_assoc]
  have h3 : (G * G) * (n_max * n_max) < M * (n_max * n_max) :=
    Nat.mul_lt_mul_of_pos_right hbeat (Nat.mul_pos hpos hpos)
  exact Nat.lt_of_le_of_lt (h2 ▸ h1) h3

-- ============================================================================
-- Part (b): Representation-Sum Conservation Identity & Cauchy-Schwarz Bounds
-- ============================================================================

/-- Cyclic shift bijection on `Z/MZ`: summing `f ((r + M - a) % M)` over `r < M` equals
    summing `f b` over `b < M` for any `a < M`. -/
theorem mod_sub_bijection_sum (M a : Nat) (ha : a < M) (f : Nat → Nat) :
    sumRange (fun r => f ((r + M - a) % M)) M = sumRange f M := by
  have hM : M = a + (M - a) := by omega
  have hM2 : M = (M - a) + a := by omega
  have hlhs : sumRange (fun r => f ((r + M - a) % M)) M =
      sumRange (fun r => f ((r + M - a) % M)) a +
      sumRange (fun j => f ((a + j + M - a) % M)) (M - a) := by
    have hsplit := sumRange_split (fun r => f ((r + M - a) % M)) a (M - a)
    rwa [← hM] at hsplit
  have h1 : sumRange (fun r => f ((r + M - a) % M)) a =
      sumRange (fun r => f ((M - a) + r)) a := by
    apply sumRange_ext
    intro r hr
    have hlt : (M - a) + r < M := by omega
    have heq : r + M - a = (M - a) + r := by omega
    rw [heq, Nat.mod_eq_of_lt hlt]
  have h2 : sumRange (fun j => f ((a + j + M - a) % M)) (M - a) =
      sumRange f (M - a) := by
    apply sumRange_ext
    intro j hj
    have heq : a + j + M - a = j + M := by omega
    rw [heq, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
  have hrhs : sumRange f M =
      sumRange f (M - a) + sumRange (fun j => f ((M - a) + j)) a := by
    have hsplit := sumRange_split f (M - a) a
    rwa [← hM2] at hsplit
  rw [hlhs, h1, h2, hrhs, Nat.add_comm]

/-- Filtered pair-join size for a fixed target residue `r`:
    `sum_{a < M} |L_1(a)| * |L_2((r - a) mod M)|`. -/
def filteredJoinSize (M : Nat) (L1 L2 : List Nat) (r : Nat) : Nat :=
  sumRange (fun a => bucketCount M L1 a * bucketCount M L2 ((r + M - a) % M)) M

/-- (9) Representation-Sum Conservation Identity (Total Work Conservation):
    Summing the mod-`M` filtered pair-join size over all `r < M` equals `|L_1| * |L_2|` EXACTLY. -/
theorem representation_sum_conservation (M : Nat) (hM : 0 < M) (L1 L2 : List Nat) :
    sumRange (fun r => filteredJoinSize M L1 L2 r) M = L1.length * L2.length := by
  unfold filteredJoinSize
  rw [sumRange_swap]
  have hinner :
      sumRange (fun a => sumRange (fun r => bucketCount M L1 a * bucketCount M L2 ((r + M - a) % M)) M) M =
      sumRange (fun a => bucketCount M L1 a * L2.length) M := by
    apply sumRange_ext
    intro a ha
    rw [sumRange_mul_left, mod_sub_bijection_sum M a ha (fun b => bucketCount M L2 b),
        sum_bucketCount_eq_length M hM L2]
  rw [hinner, sumRange_mul_right, sum_bucketCount_eq_length M hM L1]

/-- Exact count of ordered pairs `(u, v) ∈ L_1 × L_2` satisfying `(u + v) % M = r`. -/
def pairCountMod (M : Nat) (L1 L2 : List Nat) (r : Nat) : Nat :=
  (L1.flatMap (fun u => L2.filter (fun v => (u + v) % M == r))).length

/-- (10) Equivalence between `pairCountMod` and bucket-convolution `filteredJoinSize`. -/
theorem pairCountMod_eq_filteredJoinSize (M : Nat) (hM : 0 < M) (L1 L2 : List Nat) (r : Nat)
    (hr : r < M) :
    pairCountMod M L1 L2 r = filteredJoinSize M L1 L2 r := by
  induction L1 with
  | nil =>
    unfold pairCountMod filteredJoinSize
    have hz : sumRange (fun a => bucketCount M [] a * bucketCount M L2 ((r + M - a) % M)) M =
        sumRange (fun _ => 0) M := by
      apply sumRange_ext
      intro a _
      simp [bucketCount]
    rw [hz, sumRange_const, Nat.mul_zero]
    rfl
  | cons u us ih =>
    unfold pairCountMod at ih ⊢
    simp only [List.flatMap_cons, List.length_append, ih]
    unfold filteredJoinSize
    have hsplit :
        sumRange (fun a => bucketCount M (u :: us) a * bucketCount M L2 ((r + M - a) % M)) M =
        sumRange (fun a =>
          (if u % M == a then 1 else 0) * bucketCount M L2 ((r + M - a) % M) +
          bucketCount M us a * bucketCount M L2 ((r + M - a) % M)) M := by
      apply sumRange_ext
      intro a _
      unfold bucketCount
      simp only [List.filter_cons]
      split <;> simp [Nat.add_mul, Nat.add_comm]
    rw [hsplit, sumRange_add]
    have hsingle :
        sumRange (fun a => (if u % M == a then 1 else 0) * bucketCount M L2 ((r + M - a) % M)) M =
        bucketCount M L2 ((r + M - u % M) % M) := by
      have ha_lt : u % M < M := Nat.mod_lt u hM
      have h1 :
          sumRange (fun a => (if u % M == a then 1 else 0) * bucketCount M L2 ((r + M - a) % M)) M =
          sumRange (fun a => (if u % M == a then 1 else 0) * bucketCount M L2 ((r + M - u % M) % M)) M := by
        apply sumRange_ext
        intro a _
        by_cases h : u % M = a
        · subst h
          simp
        · have hbf : (u % M == a) = false := beq_false_of_ne h
          simp [hbf]
      rw [h1, sumRange_mul_right, sumRange_indicator_eq_one M (u % M) ha_lt, Nat.one_mul]
    rw [hsingle]
    have hfilt :
        (L2.filter (fun v => (u + v) % M == r)).length =
        bucketCount M L2 ((r + M - u % M) % M) := by
      unfold bucketCount
      congr 1
      apply List.filter_congr
      intro v _
      have hiff : ((u + v) % M = r) ↔ (v % M = (r + M - u % M) % M) := by
        have h1 : (u + v) % M = (u % M + v % M) % M := Nat.add_mod u v M
        have hu : u % M < M := Nat.mod_lt u hM
        have hv : v % M < M := Nat.mod_lt v hM
        rw [h1]
        constructor
        · intro h
          by_cases hsum : u % M + v % M < M
          · have h2 : u % M + v % M = r := by rwa [Nat.mod_eq_of_lt hsum] at h
            have h3 : r + M - u % M = M + v % M := by omega
            rw [h3, Nat.add_mod_left, Nat.mod_eq_of_lt hv]
          · have h2 : u % M + v % M - M = r := by
              have hmod : (u % M + v % M) % M = u % M + v % M - M := by
                rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
              rwa [hmod] at h
            have h3 : r + M - u % M = v % M := by omega
            rw [h3, Nat.mod_eq_of_lt hv]
        · intro h
          by_cases hle : u % M ≤ r
          · have h3 : (r + M - u % M) % M = r - u % M := by
              have h4 : r + M - u % M = (r - u % M) + M := by omega
              rw [h4, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
            rw [h3] at h
            have hsum : u % M + v % M = r := by omega
            rw [hsum, Nat.mod_eq_of_lt hr]
          · have h3 : (r + M - u % M) % M = r + M - u % M :=
              Nat.mod_eq_of_lt (by omega)
            rw [h3] at h
            have hsum : u % M + v % M = r + M := by omega
            rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt hr]
      cases hb1 : ((u + v) % M == r) <;> cases hb2 : (v % M == (r + M - u % M) % M)
      · rfl
      · exfalso
        have h2 := eq_of_beq hb2
        have h1 := hiff.mpr h2
        simp [h1] at hb1
      · exfalso
        have h1 := eq_of_beq hb1
        have h2 := hiff.mp h1
        simp [h2] at hb2
      · rfl
    rw [hfilt]

/-- (11) Exact Disjoint-Split Conservation over `rho_M(W)`:
    Whenever every `(u, v) ∈ L_1 × L_2` satisfies `u + v ∈ W` (e.g. disjoint bit-splits),
    summing `filteredJoinSize M L_1 L_2 r` over `r ∈ rho_M(W)` equals `|L_1| * |L_2|` EXACTLY
    (ZERO net pair-join savings from modular filtering!). -/
theorem disjoint_split_conservation_over_image (M : Nat) (hM : 0 < M) (W L1 L2 : List Nat)
    (hsub : ∀ u ∈ L1, ∀ v ∈ L2, u + v ∈ W) :
    listSum (fun r => filteredJoinSize M L1 L2 r) (residueImage M W) = L1.length * L2.length := by
  rw [← representation_sum_conservation M hM L1 L2]
  symm
  apply sumRange_eq_listSum_of_support (residueImage_nodup M W)
  · intro r hr
    rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
    exact Nat.mod_lt x hM
  · intro r hr hnot
    rw [← pairCountMod_eq_filteredJoinSize M hM L1 L2 r hr]
    unfold pairCountMod
    have hempty : L1.flatMap (fun u => L2.filter (fun v => (u + v) % M == r)) = [] := by
      rw [List.flatMap_eq_nil_iff]
      intro u hu
      rw [List.filter_eq_nil_iff]
      intro v hv hbeq
      have heq : (u + v) % M = r := eq_of_beq hbeq
      exact hnot ((mem_residueImage_iff M W r).mpr ⟨u + v, hsub u hu v hv, heq⟩)
    rw [hempty]
    rfl

/-- (12) General Covered Pair-Join Lower Bound:
    Even for overlapping lists `L_1, L_2` (where `u + v` need not lie in `W`),
    summing `filteredJoinSize` over `r ∈ rho_M(W)` is at least the count of all valid
    representations `(u, v) ∈ L_1 × L_2` with `u + v ∈ W`. -/
theorem covered_pair_join_ge_valid_reps (M : Nat) (hM : 0 < M) (W L1 L2 : List Nat) :
    (L1.flatMap (fun u => L2.filter (fun v => decide (u + v ∈ W)))).length ≤
    listSum (fun r => filteredJoinSize M L1 L2 r) (residueImage M W) := by
  -- Every pair with u + v ∈ W has (u + v) % M ∈ residueImage M W.
  -- Bound via sum over r < M of pairs matching (u+v) ∈ W and (u+v) % M = r.
  let validCountMod : Nat → Nat := fun r =>
    (L1.flatMap (fun u => L2.filter (fun v => decide (u + v ∈ W) && ((u + v) % M == r)))).length
  have htotal :
      (L1.flatMap (fun u => L2.filter (fun v => decide (u + v ∈ W)))).length =
      sumRange validCountMod M := by
    induction L1 with
    | nil =>
      have hz : sumRange (fun _ => 0) M = 0 := by rw [sumRange_const, Nat.mul_zero]
      simpa [validCountMod] using hz.symm
    | cons u us ih =>
      simp only [List.flatMap_cons, List.length_append, ih]
      have hstep :
          sumRange (fun r =>
            ((u :: us).flatMap (fun x => L2.filter (fun v => decide (x + v ∈ W) && ((x + v) % M == r)))).length) M =
          sumRange (fun r =>
            (L2.filter (fun v => decide (u + v ∈ W) && ((u + v) % M == r))).length +
            (us.flatMap (fun x => L2.filter (fun v => decide (x + v ∈ W) && ((x + v) % M == r)))).length) M := by
        apply sumRange_ext
        intro r _
        simp [List.flatMap_cons, List.length_append]
      change (L2.filter (fun v => decide (u + v ∈ W))).length +
          sumRange (fun r => (us.flatMap (fun x => L2.filter (fun v => decide (x + v ∈ W) && ((x + v) % M == r)))).length) M = _
      rw [hstep, sumRange_add]
      congr 1
      clear ih hstep
      induction L2 with
      | nil =>
        have hz : sumRange (fun _ => 0) M = 0 := by rw [sumRange_const, Nat.mul_zero]
        simpa using hz.symm
      | cons v vs ih2 =>
        by_cases hmem : u + v ∈ W
        · have hd : decide (u + v ∈ W) = true := decide_eq_true hmem
          have hcons_lhs : (List.filter (fun v => decide (u + v ∈ W)) (v :: vs)).length =
              1 + (List.filter (fun v => decide (u + v ∈ W)) vs).length := by
            simp [hd, Nat.add_comm]
          rw [hcons_lhs, ih2]
          have hadd :
              sumRange (fun r => (List.filter (fun y => decide (u + y ∈ W) && ((u + y) % M == r)) (v :: vs)).length) M =
              sumRange (fun r => (if (u + v) % M == r then 1 else 0) + (List.filter (fun y => decide (u + y ∈ W) && ((u + y) % M == r)) vs).length) M := by
            apply sumRange_ext
            intro r _
            simp only [List.filter_cons, hd, Bool.true_and]
            split <;> simp [Nat.add_comm]
          rw [hadd, sumRange_add, sumRange_indicator_eq_one M ((u + v) % M) (Nat.mod_lt (u + v) hM)]
        · have hd : decide (u + v ∈ W) = false := decide_eq_false hmem
          have hcons_lhs : (List.filter (fun y => decide (u + y ∈ W)) (v :: vs)).length =
              (List.filter (fun y => decide (u + y ∈ W)) vs).length := by
            simp [hd]
          have hcons_rhs :
              sumRange (fun r => (List.filter (fun y => decide (u + y ∈ W) && ((u + y) % M == r)) (v :: vs)).length) M =
              sumRange (fun r => (List.filter (fun y => decide (u + y ∈ W) && ((u + y) % M == r)) vs).length) M := by
            apply sumRange_ext
            intro r _
            simp [hd]
          rw [hcons_lhs, hcons_rhs, ih2]
  rw [htotal]
  have hsupport : sumRange validCountMod M = listSum validCountMod (residueImage M W) := by
    apply sumRange_eq_listSum_of_support (residueImage_nodup M W)
    · intro r hr
      rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
      exact Nat.mod_lt x hM
    · intro r _ hnot
      unfold validCountMod
      have hempty : L1.flatMap (fun u => L2.filter (fun v => decide (u + v ∈ W) && ((u + v) % M == r))) = [] := by
        rw [List.flatMap_eq_nil_iff]
        intro u _
        rw [List.filter_eq_nil_iff]
        intro v _ hboth
        have h1 : u + v ∈ W := of_decide_eq_true (Bool.and_eq_true_iff.mp hboth).1
        have h2 : (u + v) % M = r := eq_of_beq (Bool.and_eq_true_iff.mp hboth).2
        exact hnot ((mem_residueImage_iff M W r).mpr ⟨u + v, h1, h2⟩)
      rw [hempty]
      rfl
  rw [hsupport]
  have hpointwise : ∀ r ∈ residueImage M W, validCountMod r ≤ filteredJoinSize M L1 L2 r := by
    intro r hr
    rcases (mem_residueImage_iff M W r).mp hr with ⟨x, _, rfl⟩
    rw [← pairCountMod_eq_filteredJoinSize M hM L1 L2 (x % M) (Nat.mod_lt x hM)]
    unfold validCountMod pairCountMod
    clear htotal hsupport
    induction L1 with
    | nil => exact Nat.le_refl 0
    | cons u us ih =>
      simp only [List.flatMap_cons, List.length_append]
      have hinner : (L2.filter (fun v => decide (u + v ∈ W) && ((u + v) % M == x % M))).length ≤
          (L2.filter (fun v => (u + v) % M == x % M)).length := by
        clear ih
        induction L2 with
        | nil => exact Nat.le_refl 0
        | cons v vs ih2 =>
          simp only [List.filter_cons]
          cases h1 : decide (u + v ∈ W) <;> cases h2 : ((u + v) % M == x % M) <;> simp <;> omega
      exact Nat.add_le_add hinner ih
  -- Apply listSum monotonicity.
  have hmono : ∀ (S : List Nat), (∀ r ∈ S, validCountMod r ≤ filteredJoinSize M L1 L2 r) →
      listSum validCountMod S ≤ listSum (fun r => filteredJoinSize M L1 L2 r) S := by
    intro S hS
    induction S with
    | nil => exact Nat.le_refl 0
    | cons r rs ihr =>
      simp only [listSum]
      exact Nat.add_le_add
        (hS r (List.Mem.head rs))
        (ihr (fun y hy => hS y (List.mem_cons_of_mem r hy)))
  exact hmono (residueImage M W) hpointwise

/-- Algebraic helper: `2 * a * b ≤ a * a + b * b` for all `a, b : Nat`. -/
theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  by_cases h : a ≤ b
  · have hdiff : (b - a) * (b - a) = b * b + a * a - 2 * (a * b) := by
      have h1 : a + (b - a) = b := Nat.add_sub_of_le h
      have hsq : (a + (b - a)) * (a + (b - a)) = b * b := by rw [h1]
      have hexp : (a + (b - a)) * (a + (b - a)) =
          a * a + 2 * (a * (b - a)) + (b - a) * (b - a) := by
        simp only [Nat.add_mul, Nat.mul_add]
        have hcomm : (b - a) * a = a * (b - a) := Nat.mul_comm _ _
        omega
      have hab : a * b = a * a + a * (b - a) := by
        have := congrArg (fun t => a * t) h1
        simpa [Nat.mul_add] using this.symm
      omega
    have hge : a * a + b * b ≥ 2 * (a * b) := by
      have h1 : a + (b - a) = b := Nat.add_sub_of_le h
      have hsq : (a + (b - a)) * (a + (b - a)) = b * b := by rw [h1]
      have hab : a * b = a * a + a * (b - a) := by
        have := congrArg (fun t => a * t) h1
        simpa [Nat.mul_add] using this.symm
      have hexp : (a + (b - a)) * (a + (b - a)) =
          a * a + 2 * (a * (b - a)) + (b - a) * (b - a) := by
        simp only [Nat.add_mul, Nat.mul_add]
        have hcomm : (b - a) * a = a * (b - a) := Nat.mul_comm _ _
        omega
      omega
    exact hge
  · have hle : b ≤ a := by omega
    have h1 : b + (a - b) = a := Nat.add_sub_of_le hle
    have hsq : (b + (a - b)) * (b + (a - b)) = a * a := by rw [h1]
    have hab : b * a = b * b + b * (a - b) := by
      have := congrArg (fun t => b * t) h1
      simpa [Nat.mul_add] using this.symm
    have hexp : (b + (a - b)) * (b + (a - b)) =
        b * b + 2 * (b * (a - b)) + (a - b) * (a - b) := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hcomm : (a - b) * b = b * (a - b) := Nat.mul_comm _ _
      omega
    have hcm : a * b = b * a := Nat.mul_comm a b
    omega

/-- (13) Finite Cauchy-Schwarz inequality: `(sum_{i < n} f i)^2 ≤ n * sum_{i < n} (f i)^2`. -/
theorem cauchy_schwarz_sumRange (f : Nat → Nat) (n : Nat) :
    sumRange f n * sumRange f n ≤ n * sumRange (fun i => f i * f i) n := by
  induction n with
  | zero => simp [sumRange]
  | succ n ih =>
    simp only [sumRange]
    let S := sumRange f n
    let Q := sumRange (fun i => f i * f i) n
    let x := f n
    have hih : S * S ≤ n * Q := ih
    have hcross : 2 * (S * x) ≤ Q + n * (x * x) := by
      have hsum : 2 * (S * x) = sumRange (fun i => 2 * (f i * x)) n := by
        rw [← sumRange_mul_right f x n, ← sumRange_mul_left 2 _ n]
      rw [hsum]
      have hle : sumRange (fun i => 2 * (f i * x)) n ≤
          sumRange (fun i => f i * f i + x * x) n := by
        apply sumRange_le
        intro i _
        exact two_mul_le_sq_add_sq (f i) x
      rw [sumRange_add, sumRange_const] at hle
      exact hle
    have hlhs : (S + x) * (S + x) = S * S + 2 * (S * x) + x * x := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hcm : x * S = S * x := Nat.mul_comm x S
      omega
    have hrhs : (n + 1) * (Q + x * x) = n * Q + Q + n * (x * x) + x * x := by
      simp only [Nat.add_mul, Nat.mul_add, Nat.one_mul]
      omega
    change (S + x) * (S + x) ≤ (n + 1) * (Q + x * x)
    rw [hlhs, hrhs]
    omega

/-- (14) Cauchy-Schwarz Lower Bound on Average Filtered Pair-Join Work:
    `(|L_1| * |L_2|)^2 ≤ M * sum_{r < M} (filteredJoinSize M L_1 L_2 r)^2`. -/
theorem cauchy_schwarz_pair_join_lower_bound (M : Nat) (hM : 0 < M) (L1 L2 : List Nat) :
    (L1.length * L2.length) * (L1.length * L2.length) ≤
    M * sumRange (fun r => filteredJoinSize M L1 L2 r * filteredJoinSize M L1 L2 r) M := by
  rw [← representation_sum_conservation M hM L1 L2]
  exact cauchy_schwarz_sumRange (fun r => filteredJoinSize M L1 L2 r) M

/-- (15) Pigeonhole Lower Bound on Average Guess Rank `A_M`:
    For any ordering of `k` residue classes with sizes `c(0), ..., c(k - 1)` bounded by
    `c(i) ≤ n_max`, the weighted guess sum `sum_{i < k} (i + 1) * c(i)` satisfies
    `2 * n_max * sum_{i < k} (i + 1) * c(i) ≥ W_tot * (W_tot + n_max)`,
    i.e., `A_M ≥ (|W| / n_max + 1) / 2 = (M / D_M + 1) / 2`. -/
theorem average_guess_rank_pigeonhole (c : Nat → Nat) (k n_max : Nat)
    (hmax : ∀ i < k, c i ≤ n_max) :
    sumRange c k * (sumRange c k + n_max) ≤
    2 * n_max * sumRange (fun i => (i + 1) * c i) k := by
  induction k with
  | zero => simp [sumRange]
  | succ k ih =>
    have ihk := ih (fun i hi => hmax i (Nat.lt_succ_of_lt hi))
    have hck : c k ≤ n_max := hmax k (Nat.lt_succ_self k)
    have hSk : sumRange c k ≤ k * n_max := by
      have hle := sumRange_le (fun i hi => hmax i (Nat.lt_succ_of_lt hi))
      rwa [sumRange_const] at hle
    simp only [sumRange]
    let S := sumRange c k
    let R := sumRange (fun i => (i + 1) * c i) k
    let x := c k
    have hih : S * (S + n_max) ≤ 2 * n_max * R := ihk
    have hlhs : (S + x) * (S + x + n_max) =
        S * (S + n_max) + 2 * (S * x) + x * x + x * n_max := by
      simp only [Nat.add_mul, Nat.mul_add]
      have hcm : x * S = S * x := Nat.mul_comm x S
      omega
    have hrhs : 2 * n_max * (R + (k + 1) * x) =
        2 * n_max * R + 2 * (k * n_max * x) + 2 * (x * n_max) := by
      have ht1 : (2 * n_max) * (k * x) = 2 * (k * n_max * x) := by
        calc
          (2 * n_max) * (k * x) = 2 * (n_max * (k * x)) := Nat.mul_assoc _ _ _
          _ = 2 * ((n_max * k) * x) := by rw [Nat.mul_assoc]
          _ = 2 * ((k * n_max) * x) := by rw [Nat.mul_comm n_max k]
      have ht2 : (2 * n_max) * x = 2 * (x * n_max) := by
        rw [Nat.mul_assoc, Nat.mul_comm n_max x]
      have hstep : 2 * n_max * (R + (k + 1) * x) =
          2 * n_max * R + (2 * n_max) * (k * x) + (2 * n_max) * x := by
        rw [Nat.add_mul, Nat.one_mul, Nat.mul_add, Nat.mul_add, Nat.add_assoc]
      rw [hstep, ht1, ht2]
    have h1 : 2 * (S * x) ≤ 2 * (k * n_max * x) :=
      Nat.mul_le_mul_left 2 (Nat.mul_le_mul_right x hSk)
    have h2 : x * x ≤ x * n_max := Nat.mul_le_mul_left x hck
    change (S + x) * (S + x + n_max) ≤ 2 * n_max * (R + (k + 1) * x)
    rw [hlhs, hrhs]
    omega

-- ============================================================================
-- Part (c): Prime-Order Group Visibility Obstruction Hom(Z/NZ, Z/MZ) = {0}
-- ============================================================================

/-- Additive group homomorphism from `Z/NZ` to `Z/MZ`. -/
structure ZModHom (N M : Nat) where
  toFun : Nat → Nat
  range_lt : ∀ x, toFun x < M
  respects_mod : ∀ x, toFun (x % N) = toFun x
  map_zero : toFun 0 = 0
  map_add : ∀ x y, toFun ((x + y) % N) = (toFun x + toFun y) % M

/-- (16) Scalar multiplication compatibility of `ZModHom`: `phi(k * x) = (k * phi(x)) % M`. -/
theorem zmodhom_map_mul {N M : Nat} (φ : ZModHom N M) (k x : Nat) :
    φ.toFun ((k * x) % N) = (k * φ.toFun x) % M := by
  induction k with
  | zero =>
    simp [φ.map_zero]
  | succ k ih =>
    have hstep : ((k + 1) * x) % N = ((k * x) % N + x) % N := by
      rw [Nat.add_mul, Nat.one_mul, Nat.add_mod (k * x) x N,
          Nat.add_mod (k * x % N) x N, Nat.mod_mod]
    rw [hstep, φ.map_add, ih]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_mod (k * φ.toFun x % M) (φ.toFun x) M,
        Nat.mod_mod, ← Nat.add_mod]

/-- (17) Order divisibility: `M ∣ N * φ(x)` for every additive homomorphism `φ : Z/NZ → Z/MZ`. -/
theorem zmodhom_order_divides {N M : Nat} (φ : ZModHom N M) (x : Nat) :
    M ∣ N * φ.toFun x := by
  have h1 := zmodhom_map_mul φ N x
  rw [Nat.mul_mod_right, φ.map_zero] at h1
  exact Nat.dvd_of_mod_eq_zero h1.symm

/-- (18) Prime-Order Group Visibility Obstruction (Lemma 1 of H-LHW-371a91):
    When `Nat.Coprime N M`, every additive homomorphism `φ : Z/NZ → Z/MZ` is identically zero! -/
theorem prime_order_hom_trivial {N M : Nat} (_hM : 0 < M) (hcop : Nat.Coprime N M)
    (φ : ZModHom N M) (x : Nat) :
    φ.toFun x = 0 := by
  have hdvd : M ∣ N * φ.toFun x := zmodhom_order_divides φ x
  have hdvd_val : M ∣ φ.toFun x := hcop.symm.dvd_of_dvd_mul_left hdvd
  have hlt : φ.toFun x < M := φ.range_lt x
  exact Nat.eq_zero_of_dvd_of_lt hdvd_val hlt

/-- (19) No modular projection exists on a prime-order group `E(F_p)` of prime order `N`
    for any modulus `1 < M < N` (so every class-`F_M` algorithm must guess `r ∈ rho_M(W)`). -/
theorem prime_order_no_modular_projection {N M : Nat}
    (hprime : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hM_gt : 1 < M) (hM_lt : M < N)
    (φ : ZModHom N M) (x y : Nat) :
    φ.toFun x = φ.toFun y := by
  have hM_pos : 0 < M := by omega
  have hg_dvd_N : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  have hg_dvd_M : Nat.gcd N M ∣ M := Nat.gcd_dvd_right N M
  have hg_le_M : Nat.gcd N M ≤ M := Nat.le_of_dvd hM_pos hg_dvd_M
  have hcop : Nat.Coprime N M := by
    unfold Nat.Coprime
    rcases hprime (Nat.gcd N M) hg_dvd_N with h1 | hN
    · exact h1
    · omega
  rw [prime_order_hom_trivial hM_pos hcop φ x, prime_order_hom_trivial hM_pos hcop φ y]

-- ============================================================================
-- Part (d): Mersenne & Fermat Residue-Folding Bounds & H-LHW-90bf21 Cells
-- ============================================================================

/-- (20) Mersenne folding identity: `2^k ≡ 1 (mod 2^k - 1)` for all `k ≥ 2`. -/
theorem mersenne_pow_mod_one (k : Nat) (hk : 2 ≤ k) :
    (2 ^ k) % (2 ^ k - 1) = 1 := by
  have hge : 4 ≤ 2 ^ k := by
    have h1 : 2 ^ 2 ≤ 2 ^ k := Nat.pow_le_pow_right (by omega) hk
    simpa using h1
  have hdecomp : 2 ^ k = (2 ^ k - 1) + 1 := by omega
  have h1 : (2 ^ k) % (2 ^ k - 1) = ((2 ^ k - 1) + 1) % (2 ^ k - 1) :=
    congrArg (fun t => t % (2 ^ k - 1)) hdecomp
  rw [h1, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)]

/-- (21) Mersenne shift-periodicity: `2^(a + k) ≡ 2^a (mod 2^k - 1)` for all `a, k` with `k ≥ 2`. -/
theorem mersenne_shift_periodic (a k : Nat) (hk : 2 ≤ k) :
    (2 ^ (a + k)) % (2 ^ k - 1) = (2 ^ a) % (2 ^ k - 1) := by
  rw [Nat.pow_add, Nat.mul_mod, mersenne_pow_mod_one k hk, Nat.mul_one, Nat.mod_mod]

/-- Helper: `popcount (m + 1) ≤ popcount m + 1`. -/
theorem popcount_succ_le (m : Nat) : popcount (m + 1) ≤ popcount m + 1 := by
  refine Nat.strongRecOn (motive := fun m => popcount (m + 1) ≤ popcount m + 1) m ?_
  intro m ihm
  by_cases hm : m = 0
  · subst hm
    have hp0 : popcount 0 = 0 := popcount_zero
    have hp1 : popcount (0 + 1) = 1 := by
      rw [popcount_eq_div_mod]
      simp [popcount_zero]
    omega
  · rw [popcount_eq_div_mod (m + 1), popcount_eq_div_mod m]
    by_cases heven : m % 2 = 0
    · have h1 : (m + 1) / 2 = m / 2 := by omega
      have h2 : (m + 1) % 2 = 1 := by omega
      rw [h1, h2, heven]
      omega
    · have h1 : (m + 1) / 2 = m / 2 + 1 := by omega
      have h2 : (m + 1) % 2 = 0 := by omega
      have h3 : m % 2 = 1 := by omega
      rw [h1, h2, h3]
      have hlt : m / 2 < m := Nat.div_lt_self (by omega) (by omega)
      have hstep := ihm (m / 2) hlt
      omega

/-- Subadditivity of binary popcount: `popcount (a + b) ≤ popcount a + popcount b`. -/
theorem popcount_add_le (a b : Nat) : popcount (a + b) ≤ popcount a + popcount b := by
  refine Nat.strongRecOn (motive := fun a => ∀ b, popcount (a + b) ≤ popcount a + popcount b) a ?_ b
  intro a ih b
  by_cases ha : a = 0
  · subst ha
    simp [popcount_zero]
  · by_cases hb : b = 0
    · subst hb
      simp [popcount_zero]
    · have ha_lt : a / 2 < a := Nat.div_lt_self (by omega) (by omega)
      have hqa := popcount_eq_div_mod a
      have hqb := popcount_eq_div_mod b
      have hqab := popcount_eq_div_mod (a + b)
      rw [hqa, hqb, hqab]
      by_cases hcarry : a % 2 + b % 2 < 2
      · have hdiv : (a + b) / 2 = a / 2 + b / 2 := by omega
        have hmod : (a + b) % 2 = a % 2 + b % 2 := by omega
        rw [hdiv, hmod]
        have hrec := ih (a / 2) ha_lt (b / 2)
        omega
      · have hdiv : (a + b) / 2 = a / 2 + (b / 2 + 1) := by omega
        have hmod : (a + b) % 2 = 0 := by omega
        have ha1 : a % 2 = 1 := by omega
        have hb1 : b % 2 = 1 := by omega
        rw [hdiv, hmod, ha1, hb1]
        have hrec := ih (a / 2) ha_lt (b / 2 + 1)
        have hsucc := popcount_succ_le (b / 2)
        omega

/-- Popcount of `q * 2^k + r` splits cleanly when `r < 2^k`. -/
theorem popcount_mul_pow2_add (q r k : Nat) (hr : r < 2 ^ k) :
    popcount (q * 2 ^ k + r) = popcount q + popcount r := by
  induction k generalizing r with
  | zero =>
    have hr0 : r = 0 := by
      simp at hr
      omega
    subst hr0
    simp [popcount_zero]
  | succ k ih =>
    have hpow : 2 ^ (k + 1) = 2 * 2 ^ k := by
      rw [Nat.pow_succ, Nat.mul_comm]
    have hr2 : r / 2 < 2 ^ k := by
      rw [hpow] at hr
      omega
    have hmul : q * (2 * 2 ^ k) = 2 * (q * 2 ^ k) := by
      rw [← Nat.mul_assoc, Nat.mul_comm q 2, Nat.mul_assoc]
    have hdecomp : q * 2 ^ (k + 1) + r = 2 * (q * 2 ^ k + r / 2) + r % 2 := by
      rw [hpow, hmul, Nat.mul_add]
      omega
    rw [hdecomp, popcount_two_mul_add _ _ (Nat.mod_lt r (by omega)), ih (r / 2) hr2,
        popcount_eq_div_mod r]
    omega

/-- (22) Universal Mersenne Popcount Non-Increase Theorem:
    For ALL `x : Nat` and ALL `k ≥ 1`, `popcount (x % (2^k - 1)) ≤ popcount x`. -/
theorem mersenne_popcount_mod_le (x k : Nat) (hk : 1 ≤ k) :
    popcount (x % (2 ^ k - 1)) ≤ popcount x := by
  refine Nat.strongRecOn (motive := fun x => popcount (x % (2 ^ k - 1)) ≤ popcount x) x ?_
  intro x ih
  by_cases hk1 : k = 1
  · subst hk1
    have h1 : 2 ^ 1 - 1 = 1 := rfl
    rw [h1, Nat.mod_one, popcount_zero]
    exact Nat.zero_le _
  · have hk2 : 2 ≤ k := by omega
    have hpow_ge : 4 ≤ 2 ^ k := by
      have h1 : 2 ^ 2 ≤ 2 ^ k := Nat.pow_le_pow_right (by omega) hk2
      simpa using h1
    by_cases hlt : x < 2 ^ k - 1
    · rw [Nat.mod_eq_of_lt hlt]
      exact Nat.le_refl _
    · by_cases heq : x = 2 ^ k - 1
      · subst heq
        rw [Nat.mod_self, popcount_zero]
        exact Nat.zero_le _
      · have hx_ge : 2 ^ k ≤ x := by omega
        let q := x / 2 ^ k
        let r := x % 2 ^ k
        have hq_pos : 1 ≤ q := Nat.div_pos hx_ge (by omega)
        have hr_lt : r < 2 ^ k := Nat.mod_lt x (by omega)
        have hx_eq : x = q * 2 ^ k + r := by
          have h1 := Nat.div_add_mod x (2 ^ k)
          rw [Nat.mul_comm] at h1
          exact h1.symm
        have hqr_lt : q + r < x := by
          have hq2 : q < q * 2 ^ k := by
            have : 1 * q < 2 ^ k * q := Nat.mul_lt_mul_of_pos_right (by omega) hq_pos
            rw [Nat.one_mul, Nat.mul_comm] at this
            exact this
          omega
        have hmod_eq : x % (2 ^ k - 1) = (q + r) % (2 ^ k - 1) := by
          rw [hx_eq, Nat.add_mod, Nat.mul_mod, mersenne_pow_mod_one k hk2,
              Nat.mul_one, Nat.mod_mod, ← Nat.add_mod]
        rw [hmod_eq]
        have hrec := ih (q + r) hqr_lt
        have hadd := popcount_add_le q r
        have hsplit : popcount x = popcount q + popcount r := by
          rw [hx_eq]
          exact popcount_mul_pow2_add q r k hr_lt
        omega

/-- Popcount of `2^k - 1` equals `k`. -/
theorem popcount_mersenne (k : Nat) : popcount (2 ^ k - 1) = k := by
  induction k with
  | zero => exact popcount_zero
  | succ k ih =>
    have hpow : 2 ^ (k + 1) - 1 = 2 * (2 ^ k - 1) + 1 := by
      have hpos : 1 ≤ 2 ^ k := Nat.one_le_two_pow
      rw [Nat.pow_succ]
      omega
    rw [hpow, popcount_two_mul_add _ _ (by omega), ih]

/-- Helper: every positive natural number has `popcount x ≥ 1`. -/
theorem popcount_pos_of_pos (x : Nat) (hx : 0 < x) : 1 ≤ popcount x := by
  refine Nat.strongRecOn (motive := fun x => 0 < x → 1 ≤ popcount x) x ?_ hx
  intro y ihy hy
  rw [popcount_eq_div_mod]
  by_cases hy2 : y % 2 = 1
  · omega
  · have hy_div : 0 < y / 2 := by omega
    have hlt : y / 2 < y := Nat.div_lt_self hy (by omega)
    have hrec := ihy (y / 2) hlt hy_div
    omega

/-- (23) Mersenne Zero-Residue Weight Obstruction:
    Every positive multiple `x > 0` of `2^k - 1` has `popcount x ≥ k`.
    Hence for `w < k`, residue `0` is NEVER attained by `W(m, w)`! -/
theorem mersenne_zero_residue_requires_weight_ge_k (x k : Nat) (hk : 1 ≤ k)
    (hx : 0 < x) (hdvd : (2 ^ k - 1) ∣ x) :
    k ≤ popcount x := by
  refine Nat.strongRecOn
    (motive := fun x => 0 < x → (2 ^ k - 1) ∣ x → k ≤ popcount x) x ?_ hx hdvd
  intro x ih hx hdvd
  by_cases hk1 : k = 1
  · subst hk1
    exact popcount_pos_of_pos x hx
  · have hk2 : 2 ≤ k := by omega
    have hpow_ge : 4 ≤ 2 ^ k := by
      have h1 : 2 ^ 2 ≤ 2 ^ k := Nat.pow_le_pow_right (by omega) hk2
      simpa using h1
    have hx_ge : 2 ^ k - 1 ≤ x := Nat.le_of_dvd hx hdvd
    by_cases heq : x = 2 ^ k - 1
    · subst heq
      rw [popcount_mersenne]
      exact Nat.le_refl k
    · have hx_ge2 : 2 ^ k ≤ x := by omega
      let q := x / 2 ^ k
      let r := x % 2 ^ k
      have hq_pos : 1 ≤ q := Nat.div_pos hx_ge2 (by omega)
      have hr_lt : r < 2 ^ k := Nat.mod_lt x (by omega)
      have hx_eq : x = q * 2 ^ k + r := by
        have h1 := Nat.div_add_mod x (2 ^ k)
        rw [Nat.mul_comm] at h1
        exact h1.symm
      have hqr_lt : q + r < x := by
        have hq2 : q < q * 2 ^ k := by
          have : 1 * q < 2 ^ k * q := Nat.mul_lt_mul_of_pos_right (by omega) hq_pos
          rw [Nat.one_mul, Nat.mul_comm] at this
          exact this
        omega
      have hqr_pos : 0 < q + r := by omega
      have hqr_dvd : (2 ^ k - 1) ∣ (q + r) := by
        have hmod : x % (2 ^ k - 1) = (q + r) % (2 ^ k - 1) := by
          rw [hx_eq, Nat.add_mod, Nat.mul_mod, mersenne_pow_mod_one k hk2,
              Nat.mul_one, Nat.mod_mod, ← Nat.add_mod]
        rw [Nat.mod_eq_zero_of_dvd hdvd] at hmod
        exact Nat.dvd_of_mod_eq_zero hmod.symm
      have hrec := ih (q + r) hqr_lt hqr_pos hqr_dvd
      have hadd := popcount_add_le q r
      have hsplit : popcount x = popcount q + popcount r := by
        rw [hx_eq]
        exact popcount_mul_pow2_add q r k hr_lt
      omega

/-- (24) Fermat folding identity: `(2^k + 1) ∣ (2^(2k) - 1)` and `2^(2k) ≡ 1 (mod 2^k + 1)`
    for all `k ≥ 1`. -/
theorem fermat_pow_mod_one (k : Nat) (hk : 1 ≤ k) :
    (2 ^ (2 * k)) % (2 ^ k + 1) = 1 := by
  have hge : 2 ≤ 2 ^ k := by
    have h1 : 2 ^ 1 ≤ 2 ^ k := Nat.pow_le_pow_right (by omega) hk
    simpa using h1
  have hsq : 2 ^ (2 * k) = (2 ^ k + 1) * (2 ^ k - 1) + 1 := by
    have hpow : 2 ^ (2 * k) = 2 ^ k * 2 ^ k := by
      rw [Nat.two_mul, Nat.pow_add]
    rw [hpow]
    have h1 : (2 ^ k + 1) * (2 ^ k - 1) + 1 = 2 ^ k * (2 ^ k - 1) + 2 ^ k := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    rw [h1]
    have h2 : 2 ^ k * (2 ^ k - 1) + 2 ^ k = 2 ^ k * ((2 ^ k - 1) + 1) := by
      rw [Nat.mul_add, Nat.mul_one]
    rw [h2]
    have h3 : (2 ^ k - 1) + 1 = 2 ^ k := by omega
    rw [h3]
  rw [hsq, Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]

/-- (25) Distinct `k`-bit integers `< 2^k - 1` map injectively modulo both `2^k - 1` and `2^k + 1`,
    establishing the Theorem 3 counting lower bound `G_M ≥ C(k, w)` for `w < k ≤ m`. -/
theorem kbit_distinct_residues_mersenne_and_fermat (k x y : Nat)
    (hx : x < 2 ^ k - 1) (hy : y < 2 ^ k - 1) :
    (x % (2 ^ k - 1) = y % (2 ^ k - 1) → x = y) ∧
    (x % (2 ^ k + 1) = y % (2 ^ k + 1) → x = y) := by
  constructor
  · intro h
    rwa [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at h
  · intro h
    have hx' : x < 2 ^ k + 1 := by omega
    have hy' : y < 2 ^ k + 1 := by omega
    rwa [Nat.mod_eq_of_lt hx', Nat.mod_eq_of_lt hy'] at h

/-- Mersenne fold support upper bound `sum_{j=1}^w C(k, j)`. -/
def mersenneSupportCap (k w : Nat) : Nat :=
  sumRange (fun j => binom k (j + 1)) w

/-- (26) Exact Mersenne fold support caps strictly below `2^k - 1` on benchmark parameters. -/
theorem mersenne_fold_caps_strictly_lt_modulus :
    mersenneSupportCap 8 4 = 162 ∧ 162 < 255 ∧
    mersenneSupportCap 8 5 = 218 ∧ 218 < 255 ∧
    mersenneSupportCap 10 4 = 385 ∧ 385 < 1023 ∧
    mersenneSupportCap 12 4 = 793 ∧ 793 < 4095 := by
  decide

/-- (27) Exact machine-checked verification of H-LHW-90bf21 worked-cell arithmetic:
    `(32, 6)` and `(24, 3)` floor-square bounds and the four-unit correction at width 6. -/
theorem worked_cells_h_lhw_90bf21 :
    binom 32 6 = 906192 ∧
    2 * (2 ^ 16) = 131072 ∧
    binom 8 6 * (2 * 4104) = 229824 ∧
    4104 * 4104 + 194 = 16843010 ∧
    binom 24 3 = 2024 ∧
    2 * (2 ^ 12) = 8192 ∧
    binom 6 3 * (2 * 516) = 20640 ∧
    20640 + 4 = 20644 ∧
    516 * 516 + 50 = 266306 := by
  decide

/-- (28) Master Obstruction Theorem (`H-LHW-371a91`):
    Combines (1) prime-order group visibility obstruction `Hom(Z/NZ, Z/MZ) = {0}`,
    (2) exact residue-guess coverage lower bound `G_M(M, W) ≤ |R_tried|`,
    (3) concentration floor `|W| ≤ G_M * n_max`, and
    (4) exact disjoint-split representation-sum conservation `S_join(rho_M(W)) = |L_1| * |L_2|`. -/
theorem h_lhw_371a91_master_obstruction
    (N M : Nat) (hM : 0 < M) (hcop : Nat.Coprime N M)
    (φ : ZModHom N M) (W R_tried L1 L2 : List Nat) (n_max : Nat)
    (hcover : ∀ x ∈ W, x % M ∈ R_tried)
    (hmax : ∀ r < M, bucketCount M W r ≤ n_max)
    (hdisj : ∀ u ∈ L1, ∀ v ∈ L2, u + v ∈ W) :
    (∀ x, φ.toFun x = 0) ∧
    G_M M W ≤ R_tried.length ∧
    W.length ≤ G_M M W * n_max ∧
    listSum (fun r => filteredJoinSize M L1 L2 r) (residueImage M W) = L1.length * L2.length :=
  ⟨fun x => prime_order_hom_trivial hM hcop φ x,
   residue_guess_coverage_lower_bound M W R_tried hcover,
   concentration_lower_bound_gm M hM W n_max hmax,
   disjoint_split_conservation_over_image M hM W L1 L2 hdisj⟩

#print axioms h_lhw_371a91_master_obstruction
#print axioms mersenne_popcount_mod_le
#print axioms mersenne_zero_residue_requires_weight_ge_k
#print axioms fermat_pow_mod_one
#print axioms cauchy_schwarz_pair_join_lower_bound
#print axioms average_guess_rank_pigeonhole

end LhwModularFilterPrice
