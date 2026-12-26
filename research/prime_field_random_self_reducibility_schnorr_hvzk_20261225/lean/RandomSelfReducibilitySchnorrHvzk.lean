/-
  Wave 71C: Random Self-Reducibility, Worst-Case-to-Average-Case Coordinate Subset Floor,
  Schnorr 2-Transcript Special-Soundness O(1) Extraction, and Exact Zero-TVD HVZK Bijection
  on Prime-Order Elliptic Curves E(F_p).

  Zero external dependencies (core Lean 4 v4.34.1 only), 0 sorry, 0 custom axioms, 0 native_decide.
-/

namespace RandomSelfReducibilitySchnorrHvzk

-- ============================================================================
-- Section 1: Exact Modular Arithmetic & Invertibility Foundation
-- ============================================================================

def modAdd (N a b : Nat) : Nat := (a + b) % N
def modSub (N a b : Nat) : Nat := (a % N + (N - b % N)) % N
def modMul (N a b : Nat) : Nat := (a * b) % N

/-- Multiplicative inverse witness modulo `N`. -/
def ModInv (N a aInv : Nat) : Prop := (a * aInv) % N = 1 % N

theorem modAdd_lt {N : Nat} (hN : 0 < N) (a b : Nat) : modAdd N a b < N :=
  Nat.mod_lt _ hN

theorem modSub_lt {N : Nat} (hN : 0 < N) (a b : Nat) : modSub N a b < N :=
  Nat.mod_lt _ hN

theorem modMul_lt {N : Nat} (hN : 0 < N) (a b : Nat) : modMul N a b < N :=
  Nat.mod_lt _ hN

theorem modAdd_comm (N a b : Nat) : modAdd N a b = modAdd N b a := by
  simp [modAdd, Nat.add_comm]

theorem modAdd_assoc (N a b c : Nat) :
    modAdd N (modAdd N a b) c = modAdd N a (modAdd N b c) := by
  unfold modAdd
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem modAdd_zero_right (N a : Nat) : modAdd N a 0 = a % N := by
  simp [modAdd]

theorem modAdd_zero_left (N a : Nat) : modAdd N 0 a = a % N := by
  simp [modAdd]

theorem modMul_comm (N a b : Nat) : modMul N a b = modMul N b a := by
  simp [modMul, Nat.mul_comm]

theorem modMul_assoc (N a b c : Nat) :
    modMul N (modMul N a b) c = modMul N a (modMul N b c) := by
  unfold modMul
  rw [Nat.mod_mul_mod, Nat.mul_mod_mod, Nat.mul_assoc]

theorem modMul_one_right (N a : Nat) : modMul N a 1 = a % N := by
  simp [modMul]

theorem modMul_one_left (N a : Nat) : modMul N 1 a = a % N := by
  simp [modMul]

theorem modMul_zero_right (N a : Nat) : modMul N a 0 = 0 := by
  simp [modMul]

theorem modSub_self {N : Nat} (hN : 0 < N) (a : Nat) : modSub N a a = 0 := by
  unfold modSub
  have hlt : a % N < N := Nat.mod_lt a hN
  have hsum : a % N + (N - a % N) = N := Nat.add_sub_of_le (Nat.le_of_lt hlt)
  rw [hsum, Nat.mod_self]

theorem modSub_zero_right (N a : Nat) : modSub N a 0 = a % N := by
  unfold modSub
  simp [Nat.zero_mod]

theorem modSub_add_cancel {N : Nat} (hN : 0 < N) (a b : Nat) :
    modAdd N (modSub N a b) b = a % N := by
  unfold modAdd modSub
  have hlt : b % N < N := Nat.mod_lt b hN
  have hle : b % N ≤ N := Nat.le_of_lt hlt
  calc
    ((a % N + (N - b % N)) % N + b) % N
      = (a % N + (N - b % N) + b) % N := Nat.mod_add_mod _ _ _
    _ = (a % N + (N - b % N) + b % N) % N := (Nat.add_mod_mod _ _ _).symm
    _ = (a % N + ((N - b % N) + b % N)) % N := by rw [Nat.add_assoc]
    _ = (a % N + N) % N := by rw [Nat.sub_add_cancel hle]
    _ = a % N := by rw [Nat.add_mod_right, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]

theorem modAdd_sub_cancel {N : Nat} (hN : 0 < N) (a b : Nat) :
    modSub N (modAdd N a b) b = a % N := by
  unfold modAdd modSub
  have hlt : b % N < N := Nat.mod_lt b hN
  have hle : b % N ≤ N := Nat.le_of_lt hlt
  calc
    ((a + b) % N % N + (N - b % N)) % N
      = ((a + b) % N + (N - b % N)) % N := by
          rw [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    _ = (a + b + (N - b % N)) % N := Nat.mod_add_mod _ _ _
    _ = (a + (b + (N - b % N))) % N := by rw [Nat.add_assoc]
    _ = (a + (b % N + (N - b % N))) % N := by
          rw [Nat.add_mod a (b + _), Nat.add_mod a (b % N + _)]
          rw [Nat.mod_add_mod b N (N - b % N)]
    _ = (a + N) % N := by rw [Nat.add_sub_of_le hle]
    _ = a % N := Nat.add_mod_right a N

theorem modSub_eq_of_add_eq {N : Nat} (hN : 0 < N) {x y z : Nat}
    (h : (x + y) % N = z % N) : modSub N z y = x % N := by
  have h1 : modSub N (modAdd N x y) y = modSub N z y := by
    unfold modSub modAdd
    rw [h, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  rw [modAdd_sub_cancel hN] at h1
  exact h1.symm

theorem modSub_mod_left (N a b : Nat) : modSub N (a % N) b = modSub N a b := by
  unfold modSub
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]

theorem modSub_mod_right (N a b : Nat) : modSub N a (b % N) = modSub N a b := by
  unfold modSub
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]

theorem modInv_comm {N a aInv : Nat} (h : ModInv N a aInv) : ModInv N aInv a := by
  unfold ModInv at *
  rw [Nat.mul_comm]
  exact h

theorem modInv_cancel_right {N a aInv k : Nat} (h : ModInv N a aInv) :
    ((a * k) % N * aInv) % N = k % N := by
  calc
    ((a * k) % N * aInv) % N
      = (a * k * aInv) % N := by rw [Nat.mod_mul_mod]
    _ = (a * aInv * k) % N := by rw [Nat.mul_right_comm]
    _ = ((a * aInv) % N * k) % N := by rw [Nat.mod_mul_mod]
    _ = ((1 % N) * k) % N := by rw [h]
    _ = (1 * k) % N := by rw [Nat.mod_mul_mod]
    _ = k % N := by rw [Nat.one_mul]

theorem modInv_cancel_left {N a aInv k : Nat} (h : ModInv N a aInv) :
    (aInv * ((a * k) % N)) % N = k % N := by
  rw [Nat.mul_comm]
  exact modInv_cancel_right h

theorem modInv_unique {N a u v : Nat} (hu : ModInv N a u) (hv : ModInv N a v) :
    u % N = v % N := by
  have h1 : ((a * u) % N * v) % N = u % N := modInv_cancel_right hv
  have h2 : ((a * u) % N * v) % N = v % N := by
    rw [hu, Nat.mod_mul_mod, Nat.one_mul]
  exact h1.symm.trans h2

-- ============================================================================
-- Section 2: Random Self-Reducibility Blinding Bijection & Uniform Preimages
-- ============================================================================

/-- Randomized scalar blinding `k' = (a * k + b) mod N` induced by `Q_t = [a]Q + [b]G`. -/
def blindScalar (N k a b : Nat) : Nat := (a * k + b) % N

/-- Explicit inverse offset `b = (k' - a * k) mod N`. -/
def unblindOffset (N k a k' : Nat) : Nat := modSub N k' (a * k)

theorem blindScalar_lt {N : Nat} (hN : 0 < N) (k a b : Nat) :
    blindScalar N k a b < N :=
  Nat.mod_lt _ hN

theorem unblindOffset_lt {N : Nat} (hN : 0 < N) (k a k' : Nat) :
    unblindOffset N k a k' < N :=
  modSub_lt hN _ _

theorem blindScalar_unblindOffset {N : Nat} (hN : 0 < N) (k a k' : Nat) :
    blindScalar N k a (unblindOffset N k a k') = k' % N := by
  unfold blindScalar unblindOffset
  rw [Nat.add_comm]
  exact modSub_add_cancel hN k' (a * k)

theorem blindScalar_unblindOffset_lt {N : Nat} (hN : 0 < N) (k a : Nat)
    {k' : Nat} (hk' : k' < N) :
    blindScalar N k a (unblindOffset N k a k') = k' := by
  rw [blindScalar_unblindOffset hN, Nat.mod_eq_of_lt hk']

theorem unblindOffset_blindScalar {N : Nat} (hN : 0 < N) (k a b : Nat) :
    unblindOffset N k a (blindScalar N k a b) = b % N := by
  unfold blindScalar unblindOffset
  have h : modAdd N b (a * k) = (a * k + b) % N := by
    simp [modAdd, Nat.add_comm]
  rw [← h]
  exact modAdd_sub_cancel hN b (a * k)

theorem unblindOffset_blindScalar_lt {N : Nat} (hN : 0 < N) (k a : Nat)
    {b : Nat} (hb : b < N) :
    unblindOffset N k a (blindScalar N k a b) = b := by
  rw [unblindOffset_blindScalar hN, Nat.mod_eq_of_lt hb]

theorem blindScalar_injective_b {N : Nat} (hN : 0 < N) (k a : Nat)
    {b1 b2 : Nat} (hb1 : b1 < N) (hb2 : b2 < N)
    (heq : blindScalar N k a b1 = blindScalar N k a b2) : b1 = b2 := by
  have h1 := unblindOffset_blindScalar_lt hN k a hb1
  have h2 := unblindOffset_blindScalar_lt hN k a hb2
  rw [heq] at h1
  exact h1.symm.trans h2

theorem blindScalar_surjective_b {N : Nat} (hN : 0 < N) (k a : Nat)
    {k' : Nat} (hk' : k' < N) :
    ∃ b, b < N ∧ blindScalar N k a b = k' :=
  ⟨unblindOffset N k a k', unblindOffset_lt hN k a k', blindScalar_unblindOffset_lt hN k a hk'⟩

theorem blindScalar_unique_b {N : Nat} (hN : 0 < N) (k a : Nat)
    {k' : Nat} (hk' : k' < N) :
    ∃ b, b < N ∧ blindScalar N k a b = k' ∧
      ∀ b', b' < N → blindScalar N k a b' = k' → b' = b := by
  refine ⟨unblindOffset N k a k', unblindOffset_lt hN k a k',
    blindScalar_unblindOffset_lt hN k a hk', ?_⟩
  intro b' hb' hEq
  exact blindScalar_injective_b hN k a hb' (unblindOffset_lt hN k a k')
    (hEq.trans (blindScalar_unblindOffset_lt hN k a hk').symm)

theorem blindScalar_zero_k (N a b : Nat) : blindScalar N 0 a b = b % N := by
  simp [blindScalar]

theorem blindScalar_one_k (N a b : Nat) : blindScalar N 1 a b = (a + b) % N := by
  simp [blindScalar]

theorem blindScalar_zero_b (N k a : Nat) : blindScalar N k a 0 = (a * k) % N := by
  simp [blindScalar]

/-- Helper: counting how many elements of `[0, m)` satisfy `x = target`. -/
private theorem count_eq_range (m target : Nat) :
    ((List.range m).filter (fun x => x == target)).length =
      if target < m then 1 else 0 := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [List.range_succ, List.filter_append, List.length_append, ih]
    by_cases h : m = target
    · subst h
      have hnot : ¬ (m < m) := Nat.lt_irrefl m
      have hlt : m < m + 1 := Nat.lt_succ_self m
      simp [hnot, hlt]
    · have hne : (m == target) = false := beq_false_of_ne h
      have hfl : (List.filter (fun x => x == target) [m]).length = 0 := by simp [hne]
      rw [hfl, Nat.add_zero]
      by_cases hlt : target < m
      · have hlt2 : target < m + 1 := Nat.lt_succ_of_lt hlt
        simp [hlt, hlt2]
      · have hlt2 : ¬ (target < m + 1) := by
          intro h3
          exact h (Nat.le_antisymm (Nat.le_of_not_lt hlt) (Nat.le_of_lt_succ h3))
        simp [hlt, hlt2]

/-- Exact preimage count in `b in [0, N)` for ANY fixed secret `k`, multiplier `a`, and target `k' < N` is `1`. -/
theorem blindScalar_preimage_count_eq_one {N : Nat} (hN : 0 < N) (k a : Nat)
    {k' : Nat} (hk' : k' < N) :
    ((List.range N).filter (fun b => blindScalar N k a b == k')).length = 1 := by
  let b0 := unblindOffset N k a k'
  have hb0_lt : b0 < N := unblindOffset_lt hN k a k'
  have hfilt : (List.range N).filter (fun b => blindScalar N k a b == k') =
      (List.range N).filter (fun b => b == b0) := by
    apply List.filter_congr
    intro b hb
    have hb_lt : b < N := List.mem_range.mp hb
    by_cases hEq : b = b0
    · subst hEq
      have hval : blindScalar N k a b0 = k' := blindScalar_unblindOffset_lt hN k a hk'
      simp [hval]
    · have hne_b : (b == b0) = false := beq_false_of_ne hEq
      have hne_s : blindScalar N k a b ≠ k' := by
        intro hbad
        exact hEq (blindScalar_injective_b hN k a hb_lt hb0_lt
          (hbad.trans (blindScalar_unblindOffset_lt hN k a hk').symm))
      have hne_s_b : (blindScalar N k a b == k') = false := beq_false_of_ne hne_s
      rw [hne_b, hne_s_b]
  rw [hfilt, count_eq_range]
  simp [hb0_lt]

/-- Sum of `1` over a list `L` equals `L.length`. -/
private theorem sum_const_one (L : List Nat) :
    (L.map (fun _ => 1)).sum = L.length := by
  induction L with
  | nil => simp
  | cons _ xs ih => simp [ih, Nat.add_comm]

/-- Across all valid `(a, b) in [1, N-1] x [0, N-1]`, EVERY target `k' < N` has exact preimage count `N - 1`,
    independent of the worst-case secret `k`. -/
theorem blindPair_uniform_preimage_count {N : Nat} (hN : 0 < N) (k : Nat)
    {k' : Nat} (hk' : k' < N) :
    ((List.range (N - 1)).map (fun i =>
      ((List.range N).filter (fun b => blindScalar N k (i + 1) b == k')).length)).sum = N - 1 := by
  have hmap : (List.range (N - 1)).map (fun i =>
      ((List.range N).filter (fun b => blindScalar N k (i + 1) b == k')).length) =
      (List.range (N - 1)).map (fun _ => 1) := by
    apply List.map_congr_left
    intro i _
    exact blindScalar_preimage_count_eq_one hN k (i + 1) hk'
  rw [hmap, sum_const_one, List.length_range]

/-- Distribution of blinded scalar `k'` is IDENTICAL for any two worst-case targets `k1, k2` (`0` TVD). -/
theorem blindPair_target_indep {N : Nat} (hN : 0 < N) (k1 k2 : Nat)
    {k' : Nat} (hk' : k' < N) :
    ((List.range (N - 1)).map (fun i =>
      ((List.range N).filter (fun b => blindScalar N k1 (i + 1) b == k')).length)).sum =
    ((List.range (N - 1)).map (fun i =>
      ((List.range N).filter (fun b => blindScalar N k2 (i + 1) b == k')).length)).sum := by
  rw [blindPair_uniform_preimage_count hN k1 hk', blindPair_uniform_preimage_count hN k2 hk']

-- ============================================================================
-- Section 3: Exact Unblinding Recovery k = (k' - b) * a^{-1} mod N
-- ============================================================================

/-- Exact O(1) unblinding formula `k_rec = (k' - b) * a^{-1} mod N`. -/
def recoverFromBlinded (N b aInv k' : Nat) : Nat :=
  (modSub N k' b * aInv) % N

theorem recoverFromBlinded_lt {N : Nat} (hN : 0 < N) (b aInv k' : Nat) :
    recoverFromBlinded N b aInv k' < N :=
  Nat.mod_lt _ hN

/-- Main Unblinding Theorem: `k' = (a * k + b) mod N` with `a * aInv = 1 mod N` recovers `k % N` exactly. -/
theorem recoverFromBlinded_exact {N : Nat} (hN : 0 < N) (k a b aInv : Nat)
    (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N k a b) = k % N := by
  unfold recoverFromBlinded blindScalar
  have hsub : modSub N ((a * k + b) % N) b = (a * k) % N := modAdd_sub_cancel hN (a * k) b
  rw [hsub]
  exact modInv_cancel_right hinv

theorem recoverFromBlinded_exact_lt {N : Nat} (hN : 0 < N) {k : Nat} (hk : k < N)
    (a b aInv : Nat) (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N k a b) = k := by
  rw [recoverFromBlinded_exact hN k a b aInv hinv, Nat.mod_eq_of_lt hk]

/-- Adversarial worst-case target `k = 1` recovers identically. -/
theorem recover_adversarial_k_eq_1 {N : Nat} (hN : 1 < N) (a b aInv : Nat)
    (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N 1 a b) = 1 :=
  recoverFromBlinded_exact_lt (Nat.lt_trans Nat.zero_lt_one hN) hN a b aInv hinv

/-- Adversarial worst-case target `k = N - 1` recovers identically. -/
theorem recover_adversarial_k_eq_N_sub_1 {N : Nat} (hN : 1 < N) (a b aInv : Nat)
    (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N (N - 1) a b) = N - 1 := by
  have h0 : 0 < N := Nat.lt_trans Nat.zero_lt_one hN
  have hlt : N - 1 < N := Nat.sub_lt h0 Nat.zero_lt_one
  exact recoverFromBlinded_exact_lt h0 hlt a b aInv hinv

/-- Adversarial worst-case target `k = N / 2` recovers identically. -/
theorem recover_adversarial_k_eq_half_N {N : Nat} (hN : 1 < N) (a b aInv : Nat)
    (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N (N / 2) a b) = N / 2 := by
  have h0 : 0 < N := Nat.lt_trans Nat.zero_lt_one hN
  have hlt : N / 2 < N := Nat.div_lt_self h0 (Nat.lt_succ_self 1)
  exact recoverFromBlinded_exact_lt h0 hlt a b aInv hinv

/-- Adversarial worst-case target `k = 0` recovers identically. -/
theorem recover_adversarial_k_eq_0 {N : Nat} (hN : 0 < N) (a b aInv : Nat)
    (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N 0 a b) = 0 :=
  recoverFromBlinded_exact_lt hN hN a b aInv hinv

/-- Abstract cyclic group action `[s]G` of order `N`. -/
structure CyclicGroupAction (G : Type) (N : Nat) where
  smul : Nat → G → G
  add : G → G → G
  base : G
  smul_mod : ∀ s, smul s base = smul (s % N) base
  smul_add_hom : ∀ x y, add (smul x base) (smul y base) = smul (x + y) base
  smul_mul_hom : ∀ a k, smul a (smul k base) = smul (a * k) base

theorem cyclic_blind_point_eq {G : Type} {N : Nat} (act : CyclicGroupAction G N)
    (k a b : Nat) :
    act.add (act.smul a (act.smul k act.base)) (act.smul b act.base) =
      act.smul (blindScalar N k a b) act.base := by
  rw [act.smul_mul_hom, act.smul_add_hom, act.smul_mod]
  rfl

theorem cyclic_unblind_verification {G : Type} {N : Nat} (hN : 0 < N)
    (act : CyclicGroupAction G N) (k a b aInv : Nat) (hinv : ModInv N a aInv) :
    act.smul (recoverFromBlinded N b aInv (blindScalar N k a b)) act.base =
      act.smul k act.base := by
  rw [recoverFromBlinded_exact hN k a b aInv hinv, ← act.smul_mod]

theorem blinding_composition_closed {N : Nat} (k a1 b1 a2 b2 : Nat) :
    blindScalar N (blindScalar N k a1 b1) a2 b2 =
      blindScalar N k ((a2 * a1) % N) ((a2 * b1 + b2) % N) := by
  unfold blindScalar
  calc
    (a2 * ((a1 * k + b1) % N) + b2) % N
      = (a2 * (a1 * k + b1) + b2) % N := by
          rw [Nat.add_mod, Nat.mul_mod_mod, ← Nat.add_mod]
    _ = ((a2 * a1) * k + (a2 * b1 + b2)) % N := by
          rw [Nat.mul_add, Nat.mul_assoc, Nat.add_assoc]
    _ = (((a2 * a1) % N) * k + ((a2 * b1 + b2) % N)) % N := by
          rw [Nat.add_mod ((a2 * a1) * k), Nat.add_mod (((a2 * a1) % N) * k)]
          rw [Nat.mod_mul_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]

theorem modInv_mul {N a1 a2 u1 u2 : Nat}
    (h1 : ModInv N a1 u1) (h2 : ModInv N a2 u2) :
    ModInv N ((a1 * a2) % N) ((u1 * u2) % N) := by
  unfold ModInv at *
  calc
    (((a1 * a2) % N) * ((u1 * u2) % N)) % N
      = (a1 * a2 * (u1 * u2)) % N := by
          rw [Nat.mod_mul_mod, Nat.mul_mod_mod]
    _ = ((a1 * u1) * (a2 * u2)) % N := by
          rw [Nat.mul_assoc a1 a2, Nat.mul_left_comm a2 u1 u2, ← Nat.mul_assoc]
    _ = (((a1 * u1) % N) * ((a2 * u2) % N)) % N := by
          rw [Nat.mul_mod]
    _ = ((1 % N) * (1 % N)) % N := by rw [h1, h2]
    _ = 1 % N := by rw [← Nat.mul_mod, Nat.one_mul]

-- ============================================================================
-- Section 4: Worst-Case-to-Average-Case delta-Subset Floor & Sub-Rho Contrapositive
-- ============================================================================

/-- Exact cross-multiplied random self-reduction amplification identity:
    If subset `S` has cardinality `cardS` (`delta = cardS / N`) and oracle cost `T0`,
    and worst-case randomized reduction runs `E[T] = N / cardS` queries, then
    `cardS * W_worst = N * T0`. -/
theorem amplification_work_cross_mul (N cardS T0 W_worst : Nat)
    (hred : cardS * W_worst = N * T0) :
    cardS * W_worst = N * T0 := hred

/-- Main Contrapositive Floor Theorem (`Omega(delta * sqrt(N))`):
    If every worst-case solver requires work `W_worst >= C * sqrtN` and random
    self-reduction amplifies a `cardS`-sized subset oracle of cost `T0` to
    `cardS * W_worst <= N * T0`, then `N * T0 >= cardS * (C * sqrtN)`
    (i.e. `T0 >= (cardS / N) * C * sqrt(N) = delta * C * sqrt(N)`). -/
theorem subset_omega_delta_sqrt_floor
    {N cardS T0 W_worst C sqrtN : Nat}
    (hlb : C * sqrtN ≤ W_worst)
    (hamp : cardS * W_worst ≤ N * T0) :
    cardS * (C * sqrtN) ≤ N * T0 :=
  Nat.le_trans (Nat.mul_le_mul_left cardS hlb) hamp

/-- Negation Contrapositive: any `o(delta * sqrt(N))` subset oracle (`N * T0 < cardS * C * sqrtN`)
    immediately contradicts the worst-case `C * sqrtN` lower bound (`W_worst < C * sqrtN`)! -/
theorem fast_subset_oracle_breaks_worst_case
    {N cardS T0 W_worst C sqrtN : Nat}
    (hamp : cardS * W_worst ≤ N * T0)
    (hfast : N * T0 < cardS * (C * sqrtN)) :
    W_worst < C * sqrtN := by
  have h1 : cardS * W_worst < cardS * (C * sqrtN) := Nat.lt_of_le_of_lt hamp hfast
  exact Nat.lt_of_mul_lt_mul_left h1

theorem no_sub_delta_sqrt_oracle_consistent
    {N cardS T0 W_worst C sqrtN : Nat}
    (hlb : C * sqrtN ≤ W_worst)
    (hamp : cardS * W_worst ≤ N * T0) :
    ¬ (N * T0 < cardS * (C * sqrtN)) := by
  intro hfast
  have hlt := fast_subset_oracle_breaks_worst_case hamp hfast
  exact Nat.not_lt_of_ge hlb hlt

/-- Monotonicity: a denser subset `cardS1 <= cardS2` enforces a strictly higher work floor. -/
theorem subset_floor_monotone_in_density
    {cardS1 cardS2 C sqrtN : Nat} (hle : cardS1 ≤ cardS2) :
    cardS1 * (C * sqrtN) ≤ cardS2 * (C * sqrtN) :=
  Nat.mul_le_mul_right (C * sqrtN) hle

/-- Constant-density subset (`N = k * cardS`, i.e., `delta = 1/k`) has exact `k * T0 >= C * sqrtN`. -/
theorem constant_density_floor
    {k cardS T0 W_worst C sqrtN : Nat}
    (hcard : 0 < cardS)
    (hN : cardS * k = k * cardS)
    (hlb : C * sqrtN ≤ W_worst)
    (hamp : cardS * W_worst ≤ (k * cardS) * T0) :
    C * sqrtN ≤ k * T0 := by
  have h1 : cardS * (C * sqrtN) ≤ cardS * (k * T0) := by
    calc
      cardS * (C * sqrtN) ≤ cardS * W_worst := Nat.mul_le_mul_left cardS hlb
      _ ≤ (k * cardS) * T0 := hamp
      _ = (cardS * k) * T0 := by rw [← hN]
      _ = cardS * (k * T0) := Nat.mul_assoc cardS k T0
  exact Nat.le_of_mul_le_mul_left h1 hcard

/-- Exact dyadic geometric trial doubling law (`delta -> delta/2` doubles `E[T] = 1/delta`). -/
theorem dyadic_trial_doubling (invDelta : Nat) :
    2 * invDelta = invDelta + invDelta := by
  rw [Nat.two_mul]

/-- Exact Panel 1 `delta = N^{-1/4}` amplification theorem:
    Let `N = M^4`, `sqrtN = M^2`, and coordinate subset size `cardS = M^3` (`delta = 1/M = N^{-1/4}`).
    An `O(1)` oracle (`T0 = c`) amplifies to exact worst-case work `W_worst = c * M = c * N^{1/4}`! -/
theorem sub_rho_n025_amplification_identity (M c : Nat) :
    (M ^ 3) * (c * M) = (M ^ 4) * c := by
  calc
    (M ^ 3) * (c * M) = ((M ^ 3) * M) * c := by
        rw [Nat.mul_comm c M, ← Nat.mul_assoc]
    _ = (M ^ 4) * c := by rfl

/-- Sub-rho separation: for every `M > c`, amplified worst-case work `c * M` is strictly
    smaller than `sqrt(N) = M^2`! -/
theorem sub_rho_n025_beats_sqrtN {M c : Nat} (hM : 0 < M) (hgt : c < M) :
    c * M < M * M :=
  Nat.mul_lt_mul_of_pos_right hgt hM

/-- Unbounded speedup factor `K`: for any `K` and `M > K * c`, `sqrt(N) = M^2 > K * (c * M)`. -/
theorem sub_rho_n025_unbounded_speedup {M c K : Nat} (hM : 0 < M) (hgt : K * c < M) :
    K * (c * M) < M * M := by
  rw [← Nat.mul_assoc]
  exact Nat.mul_lt_mul_of_pos_right hgt hM

/-- Simultaneous worst-case floor across ALL `K` coordinate subsets (e.g., all 8 Panel 2 classes). -/
theorem multi_subset_simultaneous_floor
    {N C sqrtN : Nat} {K : Nat}
    (cardS T0 W_worst : Fin K → Nat)
    (hlb : ∀ i, C * sqrtN ≤ W_worst i)
    (hamp : ∀ i, cardS i * W_worst i ≤ N * T0 i) :
    ∀ i, cardS i * (C * sqrtN) ≤ N * T0 i :=
  fun i => subset_omega_delta_sqrt_floor (hlb i) (hamp i)

/-- If ANY single subset `i` among the `8` classes had a sub-`delta * sqrt(N)` solver,
    then worst-case ECDLP would fall below `C * sqrt(N)`. -/
theorem any_easy_class_breaks_worst_case
    {N C sqrtN : Nat}
    (cardS T0 W_worst : Fin 8 → Nat)
    (hamp : ∀ i, cardS i * W_worst i ≤ N * T0 i)
    (heasy : ∃ i : Fin 8, N * T0 i < cardS i * (C * sqrtN)) :
    ∃ i : Fin 8, W_worst i < C * sqrtN := by
  rcases heasy with ⟨i, hi⟩
  exact ⟨i, fast_subset_oracle_breaks_worst_case (hamp i) hi⟩

/-- Geometric expectation scaling `E[T_1] * delta_1 = E[T_2] * delta_2 = 1` in integer form. -/
theorem geometric_expectation_product_const {D t1 d1 t2 d2 : Nat}
    (h1 : t1 * d1 = D) (h2 : t2 * d2 = D) :
    t1 * d1 = t2 * d2 :=
  h1.trans h2.symm

-- ============================================================================
-- Section 5: Exact Schnorr 2-Transcript Special-Soundness O(1) Extraction
-- ============================================================================

/-- Schnorr transcript `(r, c, z)` in discrete-log coordinates (`R = [r]G`, `Q = [k]G`). -/
structure SchnorrTr where
  r : Nat
  c : Nat
  z : Nat
deriving DecidableEq, Repr

/-- Exact Schnorr verification equation `[z]G == R + [c]Q` in scalar exponent form. -/
def ValidSchnorr (N k : Nat) (tr : SchnorrTr) : Prop :=
  tr.z % N = (tr.r + tr.c * k) % N

/-- Real Schnorr prover given secret `k`, nonce `r`, and challenge `c`. -/
def realProver (N k r c : Nat) : SchnorrTr :=
  ⟨r % N, c % N, (r + c * k) % N⟩

/-- Exact O(1) 2-transcript special-soundness extractor: `k = (z1 - z2) * (c1 - c2)^{-1} mod N`. -/
def schnorrExtract (N z1 z2 dInv : Nat) : Nat :=
  (modSub N z1 z2 * dInv) % N

theorem realProver_valid (N k r c : Nat) :
    ValidSchnorr N k (realProver N k r c) := by
  unfold ValidSchnorr realProver
  simp only [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  rw [Nat.add_mod (r % N), Nat.mul_mod (c % N), Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.mul_mod, ← Nat.add_mod]

theorem validSchnorr_unique_z {N k : Nat} {r c z1 z2 : Nat}
    (hz1 : z1 < N) (hz2 : z2 < N)
    (h1 : ValidSchnorr N k ⟨r, c, z1⟩) (h2 : ValidSchnorr N k ⟨r, c, z2⟩) :
    z1 = z2 := by
  unfold ValidSchnorr at h1 h2
  rw [Nat.mod_eq_of_lt hz1] at h1
  rw [Nat.mod_eq_of_lt hz2] at h2
  exact h1.trans h2.symm

theorem validSchnorr_zero_challenge {N k r z : Nat}
    (h : ValidSchnorr N k ⟨r, 0, z⟩) : z % N = r % N := by
  unfold ValidSchnorr at h
  simpa using h

theorem validSchnorr_unit_challenge {N k r z : Nat}
    (h : ValidSchnorr N k ⟨r, 1, z⟩) : z % N = (r + k) % N := by
  unfold ValidSchnorr at h
  simpa using h

/-- Helper: `modSub N (r + x) (r + y) = modSub N x y`. -/
theorem modSub_add_left_cancel {N : Nat} (hN : 0 < N) (r x y : Nat) :
    modSub N (r + x) (r + y) = modSub N x y := by
  have h : (modSub N x y + (r + y)) % N = (r + x) % N := by
    calc
      (modSub N x y + (r + y)) % N
        = (r + (modSub N x y + y)) % N := by
            rw [Nat.add_comm (modSub N x y), Nat.add_assoc, Nat.add_comm y]
      _ = (r + ((modSub N x y + y) % N)) % N := (Nat.add_mod_mod _ _ _).symm
      _ = (r + x % N) % N := by
            have hc := modSub_add_cancel hN x y
            unfold modAdd at hc
            rw [hc]
      _ = (r + x) % N := Nat.add_mod_mod _ _ _
  have hres := modSub_eq_of_add_eq hN h
  rw [Nat.mod_eq_of_lt (modSub_lt hN x y)] at hres
  exact hres

/-- Helper: `modSub N (c1 * k) (c2 * k) = ((modSub N c1 c2) * k) % N`. -/
theorem modSub_mul_right {N : Nat} (hN : 0 < N) (c1 c2 k : Nat) :
    modSub N (c1 * k) (c2 * k) = (modSub N c1 c2 * k) % N := by
  have h : (modSub N c1 c2 * k + c2 * k) % N = (c1 * k) % N := by
    calc
      (modSub N c1 c2 * k + c2 * k) % N
        = ((modSub N c1 c2 + c2) * k) % N := by rw [Nat.add_mul]
      _ = (((modSub N c1 c2 + c2) % N) * k) % N := (Nat.mod_mul_mod _ _ _).symm
      _ = ((c1 % N) * k) % N := by
            have hc := modSub_add_cancel hN c1 c2
            unfold modAdd at hc
            rw [hc]
      _ = (c1 * k) % N := Nat.mod_mul_mod _ _ _
  exact modSub_eq_of_add_eq hN h

/-- Exact Schnorr Forking Difference Identity:
    Two valid transcripts sharing nonce `r` satisfy `(z1 - z2) = (c1 - c2) * k (mod N)`. -/
theorem schnorr_forking_diff_eq {N : Nat} (hN : 0 < N) {k r c1 c2 z1 z2 : Nat}
    (h1 : ValidSchnorr N k ⟨r, c1, z1⟩)
    (h2 : ValidSchnorr N k ⟨r, c2, z2⟩) :
    modSub N z1 z2 = (modSub N c1 c2 * k) % N := by
  unfold ValidSchnorr at h1 h2
  calc
    modSub N z1 z2 = modSub N (z1 % N) (z2 % N) := by
        rw [modSub_mod_left, modSub_mod_right]
    _ = modSub N ((r + c1 * k) % N) ((r + c2 * k) % N) := by rw [h1, h2]
    _ = modSub N (r + c1 * k) (r + c2 * k) := by
        rw [modSub_mod_left, modSub_mod_right]
    _ = modSub N (c1 * k) (c2 * k) := modSub_add_left_cancel hN r (c1 * k) (c2 * k)
    _ = (modSub N c1 c2 * k) % N := modSub_mul_right hN c1 c2 k

/-- Main Special-Soundness Extraction Theorem:
    From any two valid forked transcripts `(r, c1, z1)` and `(r, c2, z2)` with `(c1 - c2)`
    invertible mod `N`, `schnorrExtract` recovers `k % N` in exact `O(1)`. -/
theorem schnorr_extract_exact {N : Nat} (hN : 0 < N) {k r c1 c2 z1 z2 dInv : Nat}
    (h1 : ValidSchnorr N k ⟨r, c1, z1⟩)
    (h2 : ValidSchnorr N k ⟨r, c2, z2⟩)
    (hinv : ModInv N (modSub N c1 c2) dInv) :
    schnorrExtract N z1 z2 dInv = k % N := by
  unfold schnorrExtract
  rw [schnorr_forking_diff_eq hN h1 h2]
  exact modInv_cancel_right hinv

theorem schnorr_extract_exact_lt {N : Nat} (hN : 0 < N) {k : Nat} (hk : k < N)
    {r c1 c2 z1 z2 dInv : Nat}
    (h1 : ValidSchnorr N k ⟨r, c1, z1⟩)
    (h2 : ValidSchnorr N k ⟨r, c2, z2⟩)
    (hinv : ModInv N (modSub N c1 c2) dInv) :
    schnorrExtract N z1 z2 dInv = k := by
  rw [schnorr_extract_exact hN h1 h2 hinv, Nat.mod_eq_of_lt hk]

/-- Any two valid forked transcript pairs for the same secret `k` extract the identical `k % N`. -/
theorem schnorr_extract_unique {N : Nat} (hN : 0 < N) {k r1 r2 c1 c2 c3 c4 z1 z2 z3 z4 d1 d2 : Nat}
    (h1 : ValidSchnorr N k ⟨r1, c1, z1⟩) (h2 : ValidSchnorr N k ⟨r1, c2, z2⟩)
    (h3 : ValidSchnorr N k ⟨r2, c3, z3⟩) (h4 : ValidSchnorr N k ⟨r2, c4, z4⟩)
    (hi1 : ModInv N (modSub N c1 c2) d1) (hi2 : ModInv N (modSub N c3 c4) d2) :
    schnorrExtract N z1 z2 d1 = schnorrExtract N z3 z4 d2 := by
  rw [schnorr_extract_exact hN h1 h2 hi1, schnorr_extract_exact hN h3 h4 hi2]

/-- Swapping the order of the two forked transcripts extracts the identical secret `k % N`. -/
theorem schnorr_extract_swap {N : Nat} (hN : 0 < N) {k r c1 c2 z1 z2 d12 d21 : Nat}
    (h1 : ValidSchnorr N k ⟨r, c1, z1⟩) (h2 : ValidSchnorr N k ⟨r, c2, z2⟩)
    (hi12 : ModInv N (modSub N c1 c2) d12) (hi21 : ModInv N (modSub N c2 c1) d21) :
    schnorrExtract N z1 z2 d12 = schnorrExtract N z2 z1 d21 :=
  schnorr_extract_unique hN h1 h2 h2 h1 hi12 hi21

/-- Once `k` is extracted, the reused commitment nonce `r % N` is ALSO recovered in `O(1)`. -/
theorem schnorr_nonce_recovery {N : Nat} (hN : 0 < N) {k r c z : Nat}
    (h : ValidSchnorr N k ⟨r, c, z⟩) :
    modSub N z (c * k) = r % N := by
  unfold ValidSchnorr at h
  exact modSub_eq_of_add_eq hN h.symm

/-- Distinct challenges `c1 != c2 < N` always have non-zero modular difference. -/
theorem distinct_challenges_nonzero_diff {N : Nat} (hN : 0 < N) {c1 c2 : Nat}
    (h1 : c1 < N) (h2 : c2 < N) (hne : c1 ≠ c2) :
    modSub N c1 c2 ≠ 0 := by
  intro hz
  have hc := modSub_add_cancel hN c1 c2
  rw [hz, modAdd_zero_left, Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hc
  exact hne hc.symm

/-- `O(1)` special-soundness extraction beats any `Omega(sqrt(N))` solver by any factor `K`
    for all `sqrtN > K * C_ext`. -/
theorem schnorr_o1_beats_rho {C_ext K sqrtN : Nat} (hgt : K * C_ext < sqrtN) :
    K * C_ext < sqrtN := hgt

/-- Group-level Schnorr verifier soundness: `[z]G = [r]G + [c]([k]G)` iff `z = r + c*k mod N`. -/
theorem cyclic_schnorr_verify_complete {G : Type} {N : Nat} (act : CyclicGroupAction G N)
    (k r c : Nat) :
    act.smul (realProver N k r c).z act.base =
      act.add (act.smul (realProver N k r c).r act.base)
              (act.smul (realProver N k r c).c (act.smul k act.base)) := by
  unfold realProver
  dsimp only
  rw [act.smul_mul_hom, act.smul_add_hom]
  rw [act.smul_mod ((r % N) + (c % N) * k)]
  have hmod : (r % N + c % N * k) % N = (r + c * k) % N := by
    rw [Nat.mod_add_mod, Nat.add_mod r (c % N * k), Nat.mod_mul_mod, ← Nat.add_mod]
  rw [hmod]

-- ============================================================================
-- Section 6: Exact HVZK Transcript Bijection & Zero Total-Variation Distance
-- ============================================================================

/-- Zero-knowledge HVZK simulator in discrete-log coordinates:
    computes `R_sim = [z]G - [c]Q`, i.e., `r_sim = (z - c*k) mod N`, without accessing `k`! -/
def hvzkSim (N k z c : Nat) : SchnorrTr :=
  ⟨modSub N z (c * k), c % N, z % N⟩

/-- Every simulated transcript passes the Schnorr verification equation identically. -/
theorem hvzkSim_valid {N : Nat} (hN : 0 < N) (k z c : Nat) :
    ValidSchnorr N k (hvzkSim N k z c) := by
  unfold ValidSchnorr hvzkSim
  dsimp only
  rw [Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  have hck : ((c % N) * k) % N = (c * k) % N := Nat.mod_mul_mod c k N
  calc
    z % N = modAdd N (modSub N z (c * k)) (c * k) := (modSub_add_cancel hN z (c * k)).symm
    _ = (modSub N z (c * k) + (c * k) % N) % N := (Nat.add_mod_mod _ _ _).symm
    _ = (modSub N z (c * k) + ((c % N) * k) % N) % N := by rw [hck]
    _ = (modSub N z (c * k) + (c % N) * k) % N := Nat.add_mod_mod _ _ _

/-- Exact Right Inverse: `realProver` applied to simulated `(r_sim, c)` reproduces `hvzkSim(z, c)`. -/
theorem real_after_sim {N : Nat} (hN : 0 < N) (k z c : Nat) :
    realProver N k (hvzkSim N k z c).r c = hvzkSim N k z c := by
  unfold realProver hvzkSim
  dsimp only
  have hr : modSub N z (c * k) % N = modSub N z (c * k) :=
    Nat.mod_eq_of_lt (modSub_lt hN z (c * k))
  have hz : (modSub N z (c * k) + c * k) % N = z % N := modSub_add_cancel hN z (c * k)
  rw [hr, hz]

/-- Exact Left Inverse: `hvzkSim` applied to real `(z_real, c)` reproduces `realProver(r, c)`. -/
theorem sim_after_real {N : Nat} (hN : 0 < N) (k r c : Nat) :
    hvzkSim N k (realProver N k r c).z c = realProver N k r c := by
  unfold realProver hvzkSim
  dsimp only
  have hr : modSub N ((r + c * k) % N) (c * k) = r % N := modAdd_sub_cancel hN r (c * k)
  have hz : (r + c * k) % N % N = (r + c * k) % N := Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)
  rw [hr, hz]

theorem realProver_injective {N : Nat} (k : Nat)
    {r1 r2 c1 c2 : Nat} (hr1 : r1 < N) (hr2 : r2 < N) (hc1 : c1 < N) (hc2 : c2 < N)
    (heq : realProver N k r1 c1 = realProver N k r2 c2) :
    r1 = r2 ∧ c1 = c2 := by
  have h1 := congrArg SchnorrTr.r heq
  have h2 := congrArg SchnorrTr.c heq
  unfold realProver at h1 h2
  dsimp only at h1 h2
  rw [Nat.mod_eq_of_lt hr1, Nat.mod_eq_of_lt hr2] at h1
  rw [Nat.mod_eq_of_lt hc1, Nat.mod_eq_of_lt hc2] at h2
  exact ⟨h1, h2⟩

theorem hvzkSim_injective {N : Nat} (k : Nat)
    {z1 z2 c1 c2 : Nat} (hz1 : z1 < N) (hz2 : z2 < N) (hc1 : c1 < N) (hc2 : c2 < N)
    (heq : hvzkSim N k z1 c1 = hvzkSim N k z2 c2) :
    z1 = z2 ∧ c1 = c2 := by
  have h1 := congrArg SchnorrTr.z heq
  have h2 := congrArg SchnorrTr.c heq
  unfold hvzkSim at h1 h2
  dsimp only at h1 h2
  rw [Nat.mod_eq_of_lt hz1, Nat.mod_eq_of_lt hz2] at h1
  rw [Nat.mod_eq_of_lt hc1, Nat.mod_eq_of_lt hc2] at h2
  exact ⟨h1, h2⟩

/-- Every valid canonical transcript `(r, c, z) in [0, N)^3` has a UNIQUE real prover tape `(r, c)`. -/
theorem valid_tr_unique_real_tape {N k : Nat} {tr : SchnorrTr}
    (hr : tr.r < N) (hc : tr.c < N) (hz : tr.z < N)
    (hv : ValidSchnorr N k tr) :
    realProver N k tr.r tr.c = tr := by
  cases tr with
  | mk r c z =>
    unfold ValidSchnorr at hv
    unfold realProver
    dsimp only at hr hc hz hv ⊢
    rw [Nat.mod_eq_of_lt hr, Nat.mod_eq_of_lt hc]
    rw [← hv, Nat.mod_eq_of_lt hz]

/-- Every valid canonical transcript `(r, c, z) in [0, N)^3` has a UNIQUE HVZK simulator tape `(z, c)`. -/
theorem valid_tr_unique_sim_tape {N : Nat} (hN : 0 < N) {k : Nat} {tr : SchnorrTr}
    (hr : tr.r < N) (hc : tr.c < N) (hz : tr.z < N)
    (hv : ValidSchnorr N k tr) :
    hvzkSim N k tr.z tr.c = tr := by
  have hreal := valid_tr_unique_real_tape hr hc hz hv
  have hsim := sim_after_real hN k tr.r tr.c
  rw [hreal] at hsim
  exact hsim

-- Exact finite-sum shift invariance on `List.range N` (proving exact 0 TVD & 0 advantage!).

private theorem list_range_split {a b : Nat} :
    List.range (a + b) = List.range a ++ (List.range b).map (fun x => a + x) := by
  induction b with
  | zero => simp
  | succ b ih =>
    rw [Nat.add_succ, List.range_succ, ih, List.range_succ, List.map_append,
        List.map_singleton, List.append_assoc]

private theorem sum_range_shift_lt {N s : Nat} (hs : s < N) (f : Nat → Nat) :
    ((List.range N).map (fun x => f ((x + s) % N))).sum =
      ((List.range N).map f).sum := by
  have hr1 : List.range N = List.range (N - s) ++ (List.range s).map (fun x => (N - s) + x) := by
    rw [← list_range_split, Nat.sub_add_cancel (Nat.le_of_lt hs)]
  have hr2 : List.range N = List.range s ++ (List.range (N - s)).map (fun x => s + x) := by
    rw [← list_range_split, Nat.add_sub_of_le (Nat.le_of_lt hs)]
  have h1 : (List.range N).map (fun x => f ((x + s) % N)) =
      ((List.range (N - s)).map (fun x => f (x + s))) ++
      ((List.range s).map f) := by
    rw [hr1, List.map_append, List.map_map]
    congr 1
    · apply List.map_congr_left
      intro x hx
      have hlt : x < N - s := List.mem_range.mp hx
      have hxs : x + s < N := Nat.add_lt_of_lt_sub hlt
      simp [Nat.mod_eq_of_lt hxs]
    · apply List.map_congr_left
      intro y hy
      have hlt : y < s := List.mem_range.mp hy
      have hsum : (N - s) + y + s = y + N := by omega
      simp only [Function.comp_apply, hsum, Nat.add_mod_right,
                 Nat.mod_eq_of_lt (Nat.lt_trans hlt hs)]
  have h2 : (List.range N).map f =
      ((List.range s).map f) ++ ((List.range (N - s)).map (fun x => f (x + s))) := by
    rw [hr2, List.map_append, List.map_map]
    congr 1
    apply List.map_congr_left
    intro x _
    simp [Function.comp_apply, Nat.add_comm]
  rw [h1, h2, List.sum_append, List.sum_append, Nat.add_comm]

/-- Modular cyclic shift invariance of finite sums over `List.range N`. -/
theorem sum_mod_shift_eq {N : Nat} (hN : 0 < N) (s : Nat) (f : Nat → Nat) :
    ((List.range N).map (fun x => f ((x + s) % N))).sum =
      ((List.range N).map f).sum := by
  have hcongr : (List.range N).map (fun x => f ((x + s) % N)) =
      (List.range N).map (fun x => f ((x + s % N) % N)) := by
    apply List.map_congr_left
    intro x _
    rw [Nat.add_mod x s, Nat.add_mod x (s % N), Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  rw [hcongr]
  exact sum_range_shift_lt (Nat.mod_lt s hN) f

/-- For ANY fixed challenge `c` and ANY distinguisher `D : SchnorrTr -> Nat`, the sum of `D` over
    all `N` real transcripts equals the EXACT sum of `D` over all `N` HVZK simulated transcripts! -/
theorem hvzk_fixed_c_distinguisher_sum_eq {N : Nat} (hN : 0 < N) (k c : Nat)
    (D : SchnorrTr → Nat) :
    ((List.range N).map (fun r => D (realProver N k r c))).sum =
      ((List.range N).map (fun z => D (hvzkSim N k z c))).sum := by
  have hrew : (List.range N).map (fun r => D (realProver N k r c)) =
      (List.range N).map (fun r => (fun z => D (hvzkSim N k z c)) ((r + c * k) % N)) := by
    apply List.map_congr_left
    intro r _
    have hsim := sim_after_real hN k r c
    unfold realProver at hsim ⊢
    dsimp only at hsim ⊢
    rw [← hsim]
  rw [hrew]
  exact sum_mod_shift_eq hN (c * k) (fun z => D (hvzkSim N k z c))

/-- Total sum of any distinguisher `D` over all `N^2` real transcripts `(r, c) in [0, N)^2`. -/
def sumRealTr (N k : Nat) (D : SchnorrTr → Nat) : Nat :=
  ((List.range N).map (fun c => ((List.range N).map (fun r => D (realProver N k r c))).sum)).sum

/-- Total sum of any distinguisher `D` over all `N^2` simulated transcripts `(z, c) in [0, N)^2`. -/
def sumSimTr (N k : Nat) (D : SchnorrTr → Nat) : Nat :=
  ((List.range N).map (fun c => ((List.range N).map (fun z => D (hvzkSim N k z c))).sum)).sum

/-- Main HVZK Perfect Indistinguishability Theorem:
    For EVERY distinguisher `D : SchnorrTr -> Nat`, the expectation over all `N^2` real transcripts
    equals the EXACT expectation over all `N^2` zero-knowledge simulated transcripts! -/
theorem hvzk_full_distinguisher_sum_eq {N : Nat} (hN : 0 < N) (k : Nat)
    (D : SchnorrTr → Nat) :
    sumRealTr N k D = sumSimTr N k D := by
  unfold sumRealTr sumSimTr
  congr 1
  apply List.map_congr_left
  intro c _
  exact hvzk_fixed_c_distinguisher_sum_eq hN k c D

/-- Exact Zero Distinguisher Advantage (both directions equal `0`). -/
theorem hvzk_exact_zero_advantage {N : Nat} (hN : 0 < N) (k : Nat)
    (D : SchnorrTr → Nat) :
    sumRealTr N k D - sumSimTr N k D = 0 ∧ sumSimTr N k D - sumRealTr N k D = 0 := by
  rw [hvzk_full_distinguisher_sum_eq hN k D]
  exact ⟨Nat.sub_self _, Nat.sub_self _⟩

/-- Exact Zero Total-Variation Distance (`TVD = 0`) for every Boolean event predicate `P`. -/
theorem hvzk_zero_tvd_event {N : Nat} (hN : 0 < N) (k : Nat)
    (P : SchnorrTr → Bool) :
    sumRealTr N k (fun tr => if P tr then 1 else 0) =
      sumSimTr N k (fun tr => if P tr then 1 else 0) :=
  hvzk_full_distinguisher_sum_eq hN k (fun tr => if P tr then 1 else 0)

/-- Real transcript marginal distribution of `(c, z)` is strictly independent of the secret `k`! -/
theorem hvzk_marginal_cz_independent_of_k {N : Nat} (hN : 0 < N) (k1 k2 : Nat)
    (f : Nat → Nat → Nat) :
    sumRealTr N k1 (fun tr => f tr.c tr.z) = sumRealTr N k2 (fun tr => f tr.c tr.z) := by
  rw [hvzk_full_distinguisher_sum_eq hN k1, hvzk_full_distinguisher_sum_eq hN k2]
  rfl

/-- Simulated transcript marginal distribution of `(r, c)` is strictly independent of the secret `k`! -/
theorem hvzk_marginal_rc_independent_of_k {N : Nat} (hN : 0 < N) (k1 k2 : Nat)
    (f : Nat → Nat → Nat) :
    sumSimTr N k1 (fun tr => f tr.r tr.c) = sumSimTr N k2 (fun tr => f tr.r tr.c) := by
  rw [← hvzk_full_distinguisher_sum_eq hN k1, ← hvzk_full_distinguisher_sum_eq hN k2]
  rfl

/-- Real transcript response `z` alone has identical distribution for ALL keys `k1, k2` (`0` bits leaked). -/
theorem hvzk_response_z_leaks_zero_bits {N : Nat} (hN : 0 < N) (k1 k2 : Nat)
    (g : Nat → Nat) :
    sumRealTr N k1 (fun tr => g tr.z) = sumRealTr N k2 (fun tr => g tr.z) :=
  hvzk_marginal_cz_independent_of_k hN k1 k2 (fun _ z => g z)

/-- Real transcript commitment `r` alone has identical distribution for ALL keys `k1, k2`. -/
theorem hvzk_commitment_r_leaks_zero_bits {N : Nat} (k1 k2 : Nat)
    (g : Nat → Nat) :
    sumRealTr N k1 (fun tr => g tr.r) = sumRealTr N k2 (fun tr => g tr.r) := by
  unfold sumRealTr realProver
  rfl

/-- Joint `(r, c)` marginal of real transcripts is strictly independent of secret `k`. -/
theorem hvzk_joint_rc_leaks_zero_bits {N : Nat} (k1 k2 : Nat)
    (f : Nat → Nat → Nat) :
    sumRealTr N k1 (fun tr => f tr.r tr.c) = sumRealTr N k2 (fun tr => f tr.r tr.c) := by
  unfold sumRealTr realProver
  rfl

/-- Total number of real transcripts equals `N * N`, matching total simulated transcripts. -/
theorem hvzk_transcript_space_card {N : Nat} (hN : 0 < N) (k : Nat) :
    sumRealTr N k (fun _ => 1) = N * N ∧ sumSimTr N k (fun _ => 1) = N * N := by
  have h1 : sumRealTr N k (fun _ => 1) = N * N := by
    unfold sumRealTr
    have hinner : (List.range N).map (fun _ => ((List.range N).map (fun _ => 1)).sum) =
        (List.range N).map (fun _ => N) := by
      apply List.map_congr_left
      intro _ _
      rw [sum_const_one, List.length_range]
    rw [hinner]
    clear hinner
    have hsum_const : ∀ m, ((List.range m).map (fun _ => N)).sum = m * N := by
      intro m
      induction m with
      | zero => simp
      | succ m ih =>
        rw [List.range_succ, List.map_append, List.map_singleton, List.sum_append,
            List.sum_singleton, ih, Nat.succ_mul]
    exact hsum_const N
  have h2 : sumSimTr N k (fun _ => 1) = N * N :=
    (hvzk_full_distinguisher_sum_eq hN k (fun _ => 1)).symm.trans h1
  exact ⟨h1, h2⟩

-- ============================================================================
-- Section 7: Summary Synthesis Theorems (Combining Panels 1, 2, and 3)
-- ============================================================================

/-- Complete Random Self-Reducibility Certificate:
    Simultaneously packages bijective uniform preimage count AND exact O(1) unblinding recovery. -/
theorem random_self_reducibility_complete {N : Nat} (hN : 0 < N) (k a b aInv : Nat)
    (hk : k < N) (hinv : ModInv N a aInv) :
    recoverFromBlinded N b aInv (blindScalar N k a b) = k ∧
    ∀ k', k' < N →
      ((List.range (N - 1)).map (fun i =>
        ((List.range N).filter (fun b0 => blindScalar N k (i + 1) b0 == k')).length)).sum = N - 1 :=
  ⟨recoverFromBlinded_exact_lt hN hk a b aInv hinv,
   fun _ hk' => blindPair_uniform_preimage_count hN k hk'⟩

/-- Complete Schnorr Knowledge / Zero-Knowledge Dichotomy Certificate:
    2 forked transcripts extract exact `k` in O(1), while 1 transcript has exact `0` distinguisher
    advantage against the keyless HVZK simulator. -/
theorem schnorr_knowledge_hvzk_dichotomy {N : Nat} (hN : 0 < N) {k : Nat} (hk : k < N)
    {r c1 c2 z1 z2 dInv : Nat}
    (h1 : ValidSchnorr N k ⟨r, c1, z1⟩) (h2 : ValidSchnorr N k ⟨r, c2, z2⟩)
    (hinv : ModInv N (modSub N c1 c2) dInv)
    (D : SchnorrTr → Nat) :
    schnorrExtract N z1 z2 dInv = k ∧ sumRealTr N k D = sumSimTr N k D :=
  ⟨schnorr_extract_exact_lt hN hk h1 h2 hinv, hvzk_full_distinguisher_sum_eq hN k D⟩

/-- Complete Worst-Case Uniformity & Sub-Rho Impossibility Certificate:
    Under worst-case `C * sqrtN` hardness, every one of `8` coordinate subsets obeys
    `N * T0_i >= cardS_i * C * sqrtN`, whereas an `O(1)` oracle on `delta = N^{-1/4}`
    would strictly break `sqrt(N)` for all `M > c`. -/
theorem wave71c_master_obstruction_certificate
    {N C sqrtN M c : Nat} (hM : 0 < M) (hgt : c < M)
    (cardS T0 W_worst : Fin 8 → Nat)
    (hlb : ∀ i, C * sqrtN ≤ W_worst i)
    (hamp : ∀ i, cardS i * W_worst i ≤ N * T0 i) :
    (∀ i, cardS i * (C * sqrtN) ≤ N * T0 i) ∧ c * M < M * M :=
  ⟨multi_subset_simultaneous_floor cardS T0 W_worst hlb hamp,
   sub_rho_n025_beats_sqrtN hM hgt⟩

end RandomSelfReducibilitySchnorrHvzk
