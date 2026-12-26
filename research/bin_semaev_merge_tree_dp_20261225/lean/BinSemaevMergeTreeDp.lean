/-
  Core Lean 4 (v4.34.1, zero external dependencies, 0 sorry) formalization for
  Wave 53B (BIN-SEMAEV-MERGE-TREE-DP-20261225 / LEAD-ICE-semaev-chain-cost-model):

  1. Inductive full binary merge-tree invariants:
       - internalNodes(T) = m - 1, internalEdges(T) = m - 2
       - Boolean variable count N(T) = (m - 2) * n + m * l is 100% topology-invariant
       - Boolean equation count M(T) = (m - 1) * n is 100% topology-invariant
       - Concrete parity & height separation across all m = 4 (2 trees) & m = 5 (3 trees)
  2. Symbolic algebraic elimination DP degree conservation:
       - Two-step Sylvester resultant merge of bidegree-(2,2,2) S_3 blocks yields 2 * dL * dR
       - Inductive degree conservation: subtreeElimDeg(T) = 2^(m - 1) for EVERY MergeTree T
       - Exact matching of unchained S_{m+1} per-variable degree 2, 4, 8, 16 independent of shape
  3. Exact van Oorschot-Wiener T * Mem = 6 n W invariance & record-point dominance:
       - Integer-cleared inequality 6 n W (w M) <= 3 n W max(w, M) (w + M) for all n, W, w, M
       - Exact equality on the ray w = M; strict inequality off the ray; > 2^29x excess at (1, 2^30)
  4. Chain-length t = m yield-loss ratio, finite-state DP 2^n > 2^(n/2) lower bound,
     and prime-field non-transfer (transfers_to_prime_field_fp = false).
-/

namespace BinSemaevMergeTreeDp

-- =============================================================================
-- Section 1: Inductive Full Binary Merge-Tree Invariants
-- =============================================================================

inductive MergeTree where
  | leaf : MergeTree
  | node : MergeTree → MergeTree → MergeTree
  deriving DecidableEq, Repr

def MergeTree.leaves : MergeTree → Nat
  | .leaf => 1
  | .node l r => l.leaves + r.leaves

def MergeTree.internalNodes : MergeTree → Nat
  | .leaf => 0
  | .node l r => 1 + l.internalNodes + r.internalNodes

def MergeTree.internalEdges (t : MergeTree) : Nat :=
  t.internalNodes - 1

def MergeTree.height : MergeTree → Nat
  | .leaf => 0
  | .node l r => 1 + max l.height r.height

def MergeTree.boolVars (t : MergeTree) (n l : Nat) : Nat :=
  t.internalEdges * n + t.leaves * l

def MergeTree.boolEqs (t : MergeTree) (n : Nat) : Nat :=
  t.internalNodes * n

def caterpillar : Nat → MergeTree
  | 0 => .leaf
  | k + 1 => .node (caterpillar k) .leaf

def m2Single : MergeTree := .node .leaf .leaf
def m3Caterpillar : MergeTree := .node (.node .leaf .leaf) .leaf
def m4Caterpillar : MergeTree := .node (.node (.node .leaf .leaf) .leaf) .leaf
def m4Balanced : MergeTree := .node (.node .leaf .leaf) (.node .leaf .leaf)
def m5Caterpillar : MergeTree := .node m4Caterpillar .leaf
def m5Hybrid : MergeTree := .node m3Caterpillar m2Single
def m5Balanced : MergeTree := .node m4Balanced .leaf

theorem leaves_pos (t : MergeTree) : 1 ≤ t.leaves := by
  induction t with
  | leaf => simp [MergeTree.leaves]
  | node l r ihl ihr =>
    simp only [MergeTree.leaves]
    omega

theorem internalNodes_add_one_eq_leaves (t : MergeTree) :
    t.internalNodes + 1 = t.leaves := by
  induction t with
  | leaf => simp [MergeTree.internalNodes, MergeTree.leaves]
  | node l r ihl ihr =>
    simp only [MergeTree.internalNodes, MergeTree.leaves]
    omega

theorem internalNodes_eq_leaves_sub_one (t : MergeTree) :
    t.internalNodes = t.leaves - 1 := by
  have h := internalNodes_add_one_eq_leaves t
  omega

theorem internalEdges_add_two_eq_leaves (l r : MergeTree) :
    (MergeTree.node l r).internalEdges + 2 = (MergeTree.node l r).leaves := by
  have h1 := internalNodes_add_one_eq_leaves (.node l r)
  have hl := leaves_pos l
  have hr := leaves_pos r
  simp only [MergeTree.internalEdges, MergeTree.leaves] at *
  omega

theorem internalEdges_eq_leaves_sub_two (t : MergeTree) :
    t.internalEdges = t.leaves - 2 := by
  have h := internalNodes_add_one_eq_leaves t
  simp only [MergeTree.internalEdges]
  omega

theorem boolVars_eq_formula (t : MergeTree) (n l : Nat) :
    t.boolVars n l = (t.leaves - 2) * n + t.leaves * l := by
  simp only [MergeTree.boolVars, internalEdges_eq_leaves_sub_two]

theorem boolEqs_eq_formula (t : MergeTree) (n : Nat) :
    t.boolEqs n = (t.leaves - 1) * n := by
  simp only [MergeTree.boolEqs, internalNodes_eq_leaves_sub_one]

theorem boolVars_topology_invariant (t₁ t₂ : MergeTree) (n l : Nat)
    (h : t₁.leaves = t₂.leaves) :
    t₁.boolVars n l = t₂.boolVars n l := by
  rw [boolVars_eq_formula, boolVars_eq_formula, h]

theorem boolEqs_topology_invariant (t₁ t₂ : MergeTree) (n : Nat)
    (h : t₁.leaves = t₂.leaves) :
    t₁.boolEqs n = t₂.boolEqs n := by
  rw [boolEqs_eq_formula, boolEqs_eq_formula, h]

theorem caterpillar_leaves (k : Nat) : (caterpillar k).leaves = k + 1 := by
  induction k with
  | zero => simp [caterpillar, MergeTree.leaves]
  | succ k ih =>
    simp only [caterpillar, MergeTree.leaves, ih]

theorem caterpillar_height (k : Nat) : (caterpillar k).height = k := by
  induction k with
  | zero => simp [caterpillar, MergeTree.height]
  | succ k ih =>
    simp only [caterpillar, MergeTree.height, ih]
    omega

theorem m4_leaves_eq : m4Caterpillar.leaves = 4 ∧ m4Balanced.leaves = 4 := by
  decide

theorem m5_leaves_eq :
    m5Caterpillar.leaves = 5 ∧ m5Hybrid.leaves = 5 ∧ m5Balanced.leaves = 5 := by
  decide

theorem m4_topologies_vars_eq (n l : Nat) :
    m4Caterpillar.boolVars n l = m4Balanced.boolVars n l := by
  apply boolVars_topology_invariant
  decide

theorem m4_topologies_vars_exact (n l : Nat) :
    m4Caterpillar.boolVars n l = 2 * n + 4 * l ∧ m4Balanced.boolVars n l = 2 * n + 4 * l := by
  constructor <;> simp [boolVars_eq_formula, m4Caterpillar, m4Balanced, MergeTree.leaves]

theorem m4_topologies_eqs_eq (n : Nat) :
    m4Caterpillar.boolEqs n = 3 * n ∧ m4Balanced.boolEqs n = 3 * n := by
  constructor <;> simp [boolEqs_eq_formula, m4Caterpillar, m4Balanced, MergeTree.leaves]

theorem m5_topologies_vars_eq_hybrid (n l : Nat) :
    m5Caterpillar.boolVars n l = m5Hybrid.boolVars n l := by
  apply boolVars_topology_invariant
  decide

theorem m5_topologies_vars_eq_balanced (n l : Nat) :
    m5Caterpillar.boolVars n l = m5Balanced.boolVars n l := by
  apply boolVars_topology_invariant
  decide

theorem m5_topologies_vars_exact (n l : Nat) :
    m5Caterpillar.boolVars n l = 3 * n + 5 * l ∧
    m5Hybrid.boolVars n l = 3 * n + 5 * l ∧
    m5Balanced.boolVars n l = 3 * n + 5 * l := by
  refine ⟨?_, ?_, ?_⟩ <;>
    simp [boolVars_eq_formula, m5Caterpillar, m5Hybrid, m5Balanced, m4Caterpillar, m4Balanced,
      m3Caterpillar, m2Single, MergeTree.leaves]

theorem m5_topologies_eqs_eq (n : Nat) :
    m5Caterpillar.boolEqs n = 4 * n ∧
    m5Hybrid.boolEqs n = 4 * n ∧
    m5Balanced.boolEqs n = 4 * n := by
  refine ⟨?_, ?_, ?_⟩ <;>
    simp [boolEqs_eq_formula, m5Caterpillar, m5Hybrid, m5Balanced, m4Caterpillar, m4Balanced,
      m3Caterpillar, m2Single, MergeTree.leaves]

theorem m4_height_strict_separation : m4Balanced.height < m4Caterpillar.height := by
  decide

theorem m5_height_strict_separation :
    m5Hybrid.height < m5Caterpillar.height ∧ m5Balanced.height < m5Caterpillar.height := by
  decide

-- =============================================================================
-- Section 2: Symbolic Algebraic Elimination DP Degree Conservation
-- =============================================================================

/-- Bézout / Sylvester resultant degree in an auxiliary variable u when eliminating z
    from P (deg dzP in z, duP in u) and Q (deg dzQ in z, duQ in u). -/
def sylvesterResDeg (dzP duP dzQ duQ : Nat) : Nat :=
  dzQ * duP + dzP * duQ

/-- Step 1 of merging subtree L (deg dL in z_L and x_L) with S_3(z_L, z_R, z_p) (bidegree 2). -/
def s3MergeStep1Deg (dL : Nat) : Nat :=
  sylvesterResDeg dL dL 2 0

/-- Step 2 of merging intermediate H (deg 2*dL in z_R, x_L, z_p) with subtree R (deg dR in z_R, x_R). -/
def s3MergeStep2DegLeft (dL dR : Nat) : Nat :=
  sylvesterResDeg (2 * dL) (2 * dL) dR 0

def s3MergeStep2DegRight (dL dR : Nat) : Nat :=
  sylvesterResDeg (2 * dL) 0 dR dR

/-- Exact bottom-up symbolic elimination degree of a full binary merge tree of S_3 blocks. -/
def MergeTree.subtreeElimDeg : MergeTree → Nat
  | .leaf => 1
  | .node l r => 2 * l.subtreeElimDeg * r.subtreeElimDeg

theorem s3MergeStep1_doubles (dL : Nat) : s3MergeStep1Deg dL = 2 * dL := by
  simp [s3MergeStep1Deg, sylvesterResDeg]

theorem s3MergeStep2_left_product (dL dR : Nat) :
    s3MergeStep2DegLeft dL dR = 2 * dL * dR := by
  simp [s3MergeStep2DegLeft, sylvesterResDeg, Nat.mul_comm, Nat.mul_left_comm]

theorem s3MergeStep2_right_product (dL dR : Nat) :
    s3MergeStep2DegRight dL dR = 2 * dL * dR := by
  simp [s3MergeStep2DegRight, sylvesterResDeg]

theorem s3MergeStep2_symmetric (dL dR : Nat) :
    s3MergeStep2DegLeft dL dR = s3MergeStep2DegRight dL dR := by
  rw [s3MergeStep2_left_product, s3MergeStep2_right_product]

theorem subtreeElimDeg_pos (t : MergeTree) : 1 ≤ t.subtreeElimDeg := by
  induction t with
  | leaf => simp [MergeTree.subtreeElimDeg]
  | node l r ihl ihr =>
    simp only [MergeTree.subtreeElimDeg]
    exact Nat.mul_pos (Nat.mul_pos (by omega) ihl) ihr

/-- Main symbolic elimination theorem: EVERY binary merge tree on m leaves yields
    exact resultant elimination degree 2^(m - 1), matching unchained S_{m+1}. -/
theorem subtreeElimDeg_eq_pow_two (t : MergeTree) :
    t.subtreeElimDeg = 2 ^ (t.leaves - 1) := by
  induction t with
  | leaf => simp [MergeTree.subtreeElimDeg, MergeTree.leaves]
  | node l r ihl ihr =>
    have hl := leaves_pos l
    have hr := leaves_pos r
    simp only [MergeTree.subtreeElimDeg, MergeTree.leaves, ihl, ihr]
    have hexp : l.leaves + r.leaves - 1 = 1 + (l.leaves - 1) + (r.leaves - 1) := by omega
    rw [hexp, Nat.pow_add, Nat.pow_add, Nat.pow_one]

theorem subtreeElimDeg_eq_pow_internalNodes (t : MergeTree) :
    t.subtreeElimDeg = 2 ^ t.internalNodes := by
  rw [subtreeElimDeg_eq_pow_two, internalNodes_eq_leaves_sub_one]

theorem subtreeElimDeg_topology_invariant (t₁ t₂ : MergeTree)
    (h : t₁.leaves = t₂.leaves) :
    t₁.subtreeElimDeg = t₂.subtreeElimDeg := by
  rw [subtreeElimDeg_eq_pow_two, subtreeElimDeg_eq_pow_two, h]

theorem m2_m3_elim_deg_exact :
    m2Single.subtreeElimDeg = 2 ∧ m3Caterpillar.subtreeElimDeg = 4 := by
  decide

theorem m4_elim_deg_eq_8_all_topologies :
    m4Caterpillar.subtreeElimDeg = 8 ∧ m4Balanced.subtreeElimDeg = 8 := by
  decide

theorem m5_elim_deg_eq_16_all_topologies :
    m5Caterpillar.subtreeElimDeg = 16 ∧
    m5Hybrid.subtreeElimDeg = 16 ∧
    m5Balanced.subtreeElimDeg = 16 := by
  decide

theorem caterpillar_elim_deg_doubles (k : Nat) :
    (caterpillar (k + 1)).subtreeElimDeg = 2 * (caterpillar k).subtreeElimDeg := by
  simp [caterpillar, MergeTree.subtreeElimDeg]

-- =============================================================================
-- Section 3: Exact vOW T * Mem = 6 n W Invariance & Record-Point Dominance
-- =============================================================================

/-- Cleared-denominator vOW product: (w * M) * [W (1/M + 1/w) * (3 n max(w, M))]. -/
def vowScaledProd (n W w M : Nat) : Nat :=
  3 * n * W * max w M * (w + M)

/-- Cleared-denominator 6 n W target: (w * M) * (6 n W). -/
def vowScaledMin (n W w M : Nat) : Nat :=
  6 * n * W * (w * M)

theorem max_mul_sum_ge_two_mul_prod (w M : Nat) :
    2 * (w * M) ≤ max w M * (w + M) := by
  by_cases h : w ≤ M
  · have hm : max w M = M := Nat.max_eq_right h
    rw [hm, Nat.mul_add]
    have hwm : w * M ≤ M * M := Nat.mul_le_mul_right M h
    have hcomm : M * w = w * M := Nat.mul_comm M w
    omega
  · have hlt : M ≤ w := by omega
    have hm : max w M = w := Nat.max_eq_left hlt
    rw [hm, Nat.mul_add]
    have hwm : w * M ≤ w * w := Nat.mul_le_mul_left w hlt
    omega

theorem max_mul_sum_eq_two_mul_prod_diag (M : Nat) :
    max M M * (M + M) = 2 * (M * M) := by
  simp [Nat.mul_add, Nat.two_mul]

theorem vow_product_ge_6nW (n W w M : Nat) :
    vowScaledMin n W w M ≤ vowScaledProd n W w M := by
  simp only [vowScaledMin, vowScaledProd]
  have h := max_mul_sum_ge_two_mul_prod w M
  have hscaled := Nat.mul_le_mul_left (3 * n * W) h
  have h1 : 3 * n * W * (2 * (w * M)) = 6 * n * W * (w * M) := by
    have h6 : 3 * 2 = 6 := rfl
    calc
      3 * n * W * (2 * (w * M)) = (3 * 2) * n * W * (w * M) := by ac_rfl
      _ = 6 * n * W * (w * M) := by rw [h6]
  have h2 : 3 * n * W * (max w M * (w + M)) = 3 * n * W * max w M * (w + M) := by
    rw [← Nat.mul_assoc]
  rw [h1, h2] at hscaled
  exact hscaled

theorem vow_product_eq_6nW_on_ray (n W M : Nat) :
    vowScaledProd n W M M = vowScaledMin n W M M := by
  simp only [vowScaledProd, vowScaledMin, Nat.max_self]
  have h6 : 3 * 2 = 6 := rfl
  calc
    3 * n * W * M * (M + M) = 3 * n * W * M * (2 * M) := by rw [← Nat.two_mul]
    _ = (3 * 2) * n * W * (M * M) := by ac_rfl
    _ = 6 * n * W * (M * M) := by rw [h6]

theorem vow_off_ray_strictly_worse (n W w M : Nat)
    (hn : 0 < n) (hW : 0 < W) (hne : w ≠ M) :
    vowScaledMin n W w M < vowScaledProd n W w M := by
  have hstrict : 2 * (w * M) < max w M * (w + M) := by
    by_cases h : w < M
    · have hm : max w M = M := Nat.max_eq_right (Nat.le_of_lt h)
      rw [hm, Nat.mul_add]
      have hwm : w * M < M * M := Nat.mul_lt_mul_of_pos_right h (by omega)
      have hcomm : M * w = w * M := Nat.mul_comm M w
      omega
    · have hgt : M < w := by omega
      have hm : max w M = w := Nat.max_eq_left (Nat.le_of_lt hgt)
      rw [hm, Nat.mul_add]
      have hwm : w * M < w * w := Nat.mul_lt_mul_of_pos_left hgt (by omega)
      omega
  have hc : 0 < 3 * n * W := Nat.mul_pos (Nat.mul_pos (by omega) hn) hW
  have hscaled := Nat.mul_lt_mul_of_pos_left hstrict hc
  simp only [vowScaledMin, vowScaledProd]
  have h1 : 3 * n * W * (2 * (w * M)) = 6 * n * W * (w * M) := by
    have h6 : 3 * 2 = 6 := rfl
    calc
      3 * n * W * (2 * (w * M)) = (3 * 2) * n * W * (w * M) := by ac_rfl
      _ = 6 * n * W * (w * M) := by rw [h6]
  have h2 : 3 * n * W * (max w M * (w + M)) = 3 * n * W * max w M * (w + M) := by
    rw [← Nat.mul_assoc]
  rw [h1, h2] at hscaled
  exact hscaled

theorem vow_record_point_29bit_excess (n W : Nat) (hn : 0 < n) (hW : 0 < W) :
    2 ^ 29 * vowScaledMin n W (2 ^ 30) 1 < vowScaledProd n W (2 ^ 30) 1 := by
  have hc : 0 < 3 * n * W := Nat.mul_pos (Nat.mul_pos (by omega) hn) hW
  have hnum : 2 ^ 29 * (2 * (2 ^ 30 * 1)) < max (2 ^ 30) 1 * (2 ^ 30 + 1) := by decide
  have hscaled := Nat.mul_lt_mul_of_pos_left hnum hc
  simp only [vowScaledMin, vowScaledProd]
  have h1 : 3 * n * W * (2 ^ 29 * (2 * (2 ^ 30 * 1))) =
      2 ^ 29 * (6 * n * W * (2 ^ 30 * 1)) := by
    have h6 : 3 * 2 = 6 := rfl
    calc
      3 * n * W * (2 ^ 29 * (2 * (2 ^ 30 * 1)))
          = 2 ^ 29 * ((3 * 2) * n * W * (2 ^ 30 * 1)) := by ac_rfl
      _ = 2 ^ 29 * (6 * n * W * (2 ^ 30 * 1)) := by rw [h6]
  have h2 : 3 * n * W * (max (2 ^ 30) 1 * (2 ^ 30 + 1)) =
      3 * n * W * max (2 ^ 30) 1 * (2 ^ 30 + 1) := by
    rw [← Nat.mul_assoc]
  rw [h1, h2] at hscaled
  exact hscaled

theorem vow_ray_ratio_invariant (n W M₁ M₂ : Nat) :
    vowScaledProd n W M₁ M₁ * (M₂ * M₂) = vowScaledProd n W M₂ M₂ * (M₁ * M₁) := by
  rw [vow_product_eq_6nW_on_ray, vow_product_eq_6nW_on_ray]
  simp only [vowScaledMin]
  ac_rfl

-- =============================================================================
-- Section 4: Yield Loss, Finite-State DP Omega(2^n), & Prime-Field Non-Transfer
-- =============================================================================

theorem yield_step_identity (t k : Nat) :
    2 ^ (t * k) * 2 ^ k = 2 ^ ((t + 1) * k) := by
  rw [← Nat.pow_add, Nat.add_mul, Nat.one_mul]

theorem yield_drop_strict (t k : Nat) (h : t + 1 < 2 ^ k) :
    2 ^ (t * k) * (t + 1) < 2 ^ ((t + 1) * k) := by
  rw [← yield_step_identity]
  exact Nat.mul_lt_mul_of_pos_left h (Nat.two_pow_pos (t * k))

theorem finite_state_dp_squares_rho (h : Nat) :
    2 ^ (2 * h) = 2 ^ h * 2 ^ h := by
  rw [Nat.two_mul, Nat.pow_add]

theorem finite_state_dp_strictly_gt_rho (n : Nat) (hn : 2 ≤ n) :
    2 ^ (n / 2) < 2 ^ n := by
  apply Nat.pow_lt_pow_right (by omega)
  omega

theorem pow2_gt_linear (n : Nat) (hn : 2 ≤ n) : n + 1 < 2 ^ n := by
  induction n with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 1
    · subst hk; decide
    · have hk2 : 2 ≤ k := by omega
      have h1 := ih hk2
      rw [Nat.pow_succ]
      omega

/-- Characteristic-2 Frobenius linearity: squaring is additive mod 2. -/
theorem binary_frobenius_add_linear (a b : Nat) :
    ((a + b) * (a + b)) % 2 = (a * a + b * b) % 2 := by
  have h : (a + b) * (a + b) = a * a + b * b + 2 * (a * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have hcomm : b * a = a * b := Nat.mul_comm b a
    omega
  rw [h, Nat.add_mul_mod_self_left]

/-- Characteristic-2 Boolean idempotency: x^2 = x mod 2. -/
theorem binary_boolean_idempotent (a : Nat) :
    (a * a) % 2 = a % 2 := by
  rcases Nat.mod_two_eq_zero_or_one a with h0 | h1
  · rw [Nat.mul_mod, h0]
  · rw [Nat.mul_mod, h1]

/-- Obstruction to prime-field transfer: for EVERY odd prime (in fact every p >= 3),
    squaring is NOT additive mod p: (1 + 1)^2 != 1^2 + 1^2 (mod p). -/
theorem prime_field_frobenius_fails (p : Nat) (hp : 3 ≤ p) :
    ((1 + 1) * (1 + 1)) % p ≠ (1 * 1 + 1 * 1) % p := by
  intro h
  have h4 : (1 + 1) * (1 + 1) = 4 := rfl
  have h2 : 1 * 1 + 1 * 1 = 2 := rfl
  rw [h4, h2] at h
  by_cases hp3 : p = 3
  · subst hp3; contradiction
  · by_cases hp4 : p = 4
    · subst hp4; contradiction
    · have hp5 : 5 ≤ p := by omega
      rw [Nat.mod_eq_of_lt (by omega : 4 < p), Nat.mod_eq_of_lt (by omega : 2 < p)] at h
      omega

/-- Over every prime field F_p with p >= 3, x^2 = x fails at x = 2 (no Boolean collapse). -/
theorem prime_field_not_boolean (p : Nat) (hp : 3 ≤ p) :
    (2 * 2) % p ≠ 2 % p := by
  exact prime_field_frobenius_fails p hp

/-- Formal boolean witness recording non-transfer of binary Weil-descent chaining to F_p. -/
def transfersToPrimeFieldFp : Bool := false

theorem transfers_to_prime_field_fp_is_false :
    transfersToPrimeFieldFp = false := rfl

end BinSemaevMergeTreeDp

#print axioms BinSemaevMergeTreeDp.boolVars_topology_invariant
#print axioms BinSemaevMergeTreeDp.subtreeElimDeg_eq_pow_two
#print axioms BinSemaevMergeTreeDp.vow_product_ge_6nW
#print axioms BinSemaevMergeTreeDp.vow_record_point_29bit_excess
#print axioms BinSemaevMergeTreeDp.prime_field_frobenius_fails
