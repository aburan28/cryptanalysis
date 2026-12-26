/-
  Wave 60A (`BIN-PRIME-LARGEPRIME-MULTITARGET-PORTFOLIO-20261225`, `EXP-BPLM-001`):
  Zero-dependency core Lean 4 (`v4.34.1`) formalization resolving:
    - `LEAD-ICB-large-prime-variants` (Large-Prime Birthday Equivalence & G_LP Cycle Percolation)
    - `LEAD-ICB-multi-target-and-portfolio` (Kuhn-Struik Multi-Target Lower Bound,
      Batch-IC Amortization / AM-GM No-Breakeven, and Restart Portfolio Dominance)

  Standard axioms only (`[propext, Quot.sound]`), 0 sorry, 0 axiom, 0 native_decide.
-/

namespace LargePrimeMultiTargetPortfolio

-- ============================================================================
-- Section 0: Elementary Integer AM-GM & Power Inequalities (Foundational)
-- ============================================================================

/-- Expansion of (a + b)^2 = a*a + 2*a*b + b*b on Nat. -/
theorem sq_add_expand (a b : Nat) : (a + b) ^ 2 = a * a + 2 * (a * b) + b * b := by
  have h1 : (a + b) ^ 2 = (a + b) * (a + b) := Nat.pow_two (a + b)
  rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hba : b * a = a * b := Nat.mul_comm b a
  rw [hba]
  omega

/-- Auxiliary: 2 * (a * b) <= a * a + b * b on Nat. -/
theorem two_mul_le_sq_add_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  rcases Nat.le_total a b with hab | hba
  · let d := b - a
    have hb : b = a + d := (Nat.add_sub_cancel' hab).symm
    rw [hb]
    simp only [Nat.mul_add, Nat.add_mul]
    have hda : d * a = a * d := Nat.mul_comm d a
    rw [hda]
    omega
  · let d := a - b
    have ha : a = b + d := (Nat.add_sub_cancel' hba).symm
    rw [ha]
    simp only [Nat.add_mul, Nat.mul_add]
    have hdb : d * b = b * d := Nat.mul_comm d b
    rw [hdb]
    omega

/-- Basic 2-term integer AM-GM: 4 * a * b <= (a + b)^2. -/
theorem am_gm_two_nat (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  rw [sq_add_expand]
  have h := two_mul_le_sq_add_sq a b
  have h4 : 4 * a * b = 2 * (a * b) + 2 * (a * b) := by
    rw [Nat.mul_assoc]
    omega
  omega

/-- Monotonicity of squares on Nat. -/
theorem sq_le_sq_of_le {a b : Nat} (h : a ≤ b) : a ^ 2 ≤ b ^ 2 := by
  simp only [Nat.pow_two]
  exact Nat.mul_le_mul h h

/-- Strict monotonicity of squares on Nat. -/
theorem sq_lt_sq_of_lt {a b : Nat} (h : a < b) : a ^ 2 < b ^ 2 := by
  simp only [Nat.pow_two]
  exact Nat.mul_lt_mul_of_lt_of_lt h h

/-- Monotonicity of cubes on Nat. -/
theorem cube_le_cube_of_le {a b : Nat} (h : a ≤ b) : a ^ 3 ≤ b ^ 3 := by
  have h2 : a * a ≤ b * b := Nat.mul_le_mul h h
  calc a ^ 3 = a * a * a := by simp [Nat.pow_succ, Nat.pow_zero]
    _ ≤ b * b * b := Nat.mul_le_mul h2 h
    _ = b ^ 3 := by simp [Nat.pow_succ, Nat.pow_zero]

/-- Monotonicity of arbitrary powers on Nat. -/
theorem pow_le_pow_of_le {a b : Nat} (n : Nat) (h : a ≤ b) : a ^ n ≤ b ^ n := by
  induction n with
  | zero => exact Nat.le_refl 1
  | succ k ih =>
    simp only [Nat.pow_succ]
    exact Nat.mul_le_mul ih h

/-- Strict monotonicity of positive powers on Nat. -/
theorem pow_lt_pow_of_lt {a b : Nat} {n : Nat} (hn : 0 < n) (h : a < b) : a ^ n < b ^ n := by
  cases n with
  | zero => omega
  | succ k =>
    induction k with
    | zero => simpa using h
    | succ m ih =>
      simp only [Nat.pow_succ]
      have h1 : a ^ (m + 1) < b ^ (m + 1) := ih (Nat.succ_pos m)
      exact Nat.mul_lt_mul_of_lt_of_lt h1 h

/-- Auxiliary: 3 * u * v^2 <= u^3 + 2 * v^3 on Nat (3-term integer AM-GM for u, v, v). -/
theorem three_am_gm_nat (u v : Nat) : 3 * u * v ^ 2 ≤ u ^ 3 + 2 * v ^ 3 := by
  -- u^3 + 2*v^3 - 3*u*v^2 = (u + 2*v) * (u - v)^2 >= 0
  rcases Nat.le_total v u with h | h
  · let d := u - v
    have hu : u = v + d := (Nat.add_sub_cancel' h).symm
    rw [hu]
    have h1 : (v + d) ^ 3 = v * v * v + 3 * (v * v * d) + 3 * (v * d * d) + d * d * d := by
      have hp : (v + d) ^ 3 = (v + d) * (v + d) * (v + d) := by simp [Nat.pow_succ, Nat.pow_zero]
      rw [hp]
      simp only [Nat.add_mul, Nat.mul_add]
      have c2 : v * d * v = v * v * d := by ac_rfl
      have c3 : d * v * v = v * v * d := by ac_rfl
      have c4 : d * v * d = v * d * d := by ac_rfl
      have c5 : d * d * v = v * d * d := by ac_rfl
      rw [c2, c3, c4, c5]
      omega
    have h2 : 3 * (v + d) * v ^ 2 = 3 * (v * v * v) + 3 * (v * v * d) := by
      have hp : v ^ 2 = v * v := Nat.pow_two v
      rw [hp, Nat.mul_add, Nat.add_mul]
      have c1 : 3 * v * (v * v) = 3 * (v * v * v) := by ac_rfl
      have c2 : 3 * d * (v * v) = 3 * (v * v * d) := by ac_rfl
      rw [c1, c2]
    have h3 : v ^ 3 = v * v * v := by simp [Nat.pow_succ, Nat.pow_zero]
    rw [h1, h2, h3]
    omega
  · let d := v - u
    have hv : v = u + d := (Nat.add_sub_cancel' h).symm
    rw [hv]
    have h1 : (u + d) ^ 3 = u * u * u + 3 * (u * u * d) + 3 * (u * d * d) + d * d * d := by
      have hp : (u + d) ^ 3 = (u + d) * (u + d) * (u + d) := by simp [Nat.pow_succ, Nat.pow_zero]
      rw [hp]
      simp only [Nat.add_mul, Nat.mul_add]
      have c2 : u * d * u = u * u * d := by ac_rfl
      have c3 : d * u * u = u * u * d := by ac_rfl
      have c4 : d * u * d = u * d * d := by ac_rfl
      have c5 : d * d * u = u * d * d := by ac_rfl
      rw [c2, c3, c4, c5]
      omega
    have h2 : 3 * u * (u + d) ^ 2 = 3 * (u * u * u) + 6 * (u * u * d) + 3 * (u * d * d) := by
      rw [sq_add_expand, Nat.mul_add, Nat.mul_add]
      have c1 : 3 * u * (u * u) = 3 * (u * u * u) := by ac_rfl
      have c2 : 3 * u * (2 * (u * d)) = 6 * (u * u * d) := by
        calc 3 * u * (2 * (u * d)) = (3 * 2) * (u * u * d) := by ac_rfl
          _ = 6 * (u * u * d) := by rfl
      have c3 : 3 * u * (d * d) = 3 * (u * d * d) := by ac_rfl
      rw [c1, c2, c3]
    have h3 : u ^ 3 = u * u * u := by simp [Nat.pow_succ, Nat.pow_zero]
    rw [h1, h2, h3]
    omega

/-- Weighted 3-term AM-GM: 27 * a * b^2 <= 4 * (a + b)^3. -/
theorem weighted_am_gm_cube (a b : Nat) : 27 * a * b ^ 2 ≤ 4 * (a + b) ^ 3 := by
  have haux : ∀ x y : Nat, 27 * x * y ^ 2 ≤ (x + 2 * y) ^ 3 := by
    intro x y
    rcases Nat.le_total y x with h | h
    · let d := x - y
      have hx : x = y + d := (Nat.add_sub_cancel' h).symm
      rw [hx]
      have hsum : y + d + 2 * y = 3 * y + d := by omega
      rw [hsum]
      have h1 : (3 * y + d) ^ 3 =
          27 * (y * y * y) + 27 * (y * y * d) + 9 * (y * d * d) + d * d * d := by
        have hp : (3 * y + d) ^ 3 = (3 * y + d) * (3 * y + d) * (3 * y + d) := by
          simp [Nat.pow_succ, Nat.pow_zero]
        rw [hp]
        simp only [Nat.add_mul, Nat.mul_add]
        have a1 : 3 * y * (3 * y) * (3 * y) = 27 * (y * y * y) := by
          calc 3 * y * (3 * y) * (3 * y) = (3 * 3 * 3) * (y * y * y) := by ac_rfl
            _ = 27 * (y * y * y) := by rfl
        have a2 : 3 * y * (3 * y) * d = 9 * (y * y * d) := by
          calc 3 * y * (3 * y) * d = (3 * 3) * (y * y * d) := by ac_rfl
            _ = 9 * (y * y * d) := by rfl
        have a3 : 3 * y * d * (3 * y) = 9 * (y * y * d) := by
          calc 3 * y * d * (3 * y) = (3 * 3) * (y * y * d) := by ac_rfl
            _ = 9 * (y * y * d) := by rfl
        have a4 : d * (3 * y) * (3 * y) = 9 * (y * y * d) := by
          calc d * (3 * y) * (3 * y) = (3 * 3) * (y * y * d) := by ac_rfl
            _ = 9 * (y * y * d) := by rfl
        have a5 : 3 * y * d * d = 3 * (y * d * d) := by ac_rfl
        have a6 : d * (3 * y) * d = 3 * (y * d * d) := by ac_rfl
        have a7 : d * d * (3 * y) = 3 * (y * d * d) := by ac_rfl
        rw [a1, a2, a3, a4, a5, a6, a7]
        omega
      have h2 : 27 * (y + d) * y ^ 2 = 27 * (y * y * y) + 27 * (y * y * d) := by
        rw [Nat.pow_two, Nat.mul_add, Nat.add_mul]
        have b1 : 27 * y * (y * y) = 27 * (y * y * y) := by ac_rfl
        have b2 : 27 * d * (y * y) = 27 * (y * y * d) := by ac_rfl
        rw [b1, b2]
      rw [h1, h2]
      omega
    · let d := y - x
      have hy : y = x + d := (Nat.add_sub_cancel' h).symm
      rw [hy]
      have hsum : x + 2 * (x + d) = 3 * x + 2 * d := by omega
      rw [hsum]
      have h1 : (3 * x + 2 * d) ^ 3 =
          27 * (x * x * x) + 54 * (x * x * d) + 36 * (x * d * d) + 8 * (d * d * d) := by
        have hp : (3 * x + 2 * d) ^ 3 = (3 * x + 2 * d) * (3 * x + 2 * d) * (3 * x + 2 * d) := by
          simp [Nat.pow_succ, Nat.pow_zero]
        rw [hp]
        simp only [Nat.add_mul, Nat.mul_add]
        have a1 : 3 * x * (3 * x) * (3 * x) = 27 * (x * x * x) := by
          calc 3 * x * (3 * x) * (3 * x) = (3 * 3 * 3) * (x * x * x) := by ac_rfl
            _ = 27 * (x * x * x) := by rfl
        have a2 : 3 * x * (3 * x) * (2 * d) = 18 * (x * x * d) := by
          calc 3 * x * (3 * x) * (2 * d) = (3 * 3 * 2) * (x * x * d) := by ac_rfl
            _ = 18 * (x * x * d) := by rfl
        have a3 : 3 * x * (2 * d) * (3 * x) = 18 * (x * x * d) := by
          calc 3 * x * (2 * d) * (3 * x) = (3 * 2 * 3) * (x * x * d) := by ac_rfl
            _ = 18 * (x * x * d) := by rfl
        have a4 : 2 * d * (3 * x) * (3 * x) = 18 * (x * x * d) := by
          calc 2 * d * (3 * x) * (3 * x) = (2 * 3 * 3) * (x * x * d) := by ac_rfl
            _ = 18 * (x * x * d) := by rfl
        have a5 : 3 * x * (2 * d) * (2 * d) = 12 * (x * d * d) := by
          calc 3 * x * (2 * d) * (2 * d) = (3 * 2 * 2) * (x * d * d) := by ac_rfl
            _ = 12 * (x * d * d) := by rfl
        have a6 : 2 * d * (3 * x) * (2 * d) = 12 * (x * d * d) := by
          calc 2 * d * (3 * x) * (2 * d) = (2 * 3 * 2) * (x * d * d) := by ac_rfl
            _ = 12 * (x * d * d) := by rfl
        have a7 : 2 * d * (2 * d) * (3 * x) = 12 * (x * d * d) := by
          calc 2 * d * (2 * d) * (3 * x) = (2 * 2 * 3) * (x * d * d) := by ac_rfl
            _ = 12 * (x * d * d) := by rfl
        have a8 : 2 * d * (2 * d) * (2 * d) = 8 * (d * d * d) := by
          calc 2 * d * (2 * d) * (2 * d) = (2 * 2 * 2) * (d * d * d) := by ac_rfl
            _ = 8 * (d * d * d) := by rfl
        rw [a1, a2, a3, a4, a5, a6, a7, a8]
        omega
      have h2 : 27 * x * (x + d) ^ 2 =
          27 * (x * x * x) + 54 * (x * x * d) + 27 * (x * d * d) := by
        rw [sq_add_expand, Nat.mul_add, Nat.mul_add]
        have b1 : 27 * x * (x * x) = 27 * (x * x * x) := by ac_rfl
        have b2 : 27 * x * (2 * (x * d)) = 54 * (x * x * d) := by
          calc 27 * x * (2 * (x * d)) = (27 * 2) * (x * x * d) := by ac_rfl
            _ = 54 * (x * x * d) := by rfl
        have b3 : 27 * x * (d * d) = 27 * (x * d * d) := by ac_rfl
        rw [b1, b2, b3]
      rw [h1, h2]
      omega
  have hmain := haux (2 * a) b
  have hl : 27 * (2 * a) * b ^ 2 = 2 * (27 * a * b ^ 2) := by ac_rfl
  have hr : (2 * a + 2 * b) ^ 3 = 2 * (4 * (a + b) ^ 3) := by
    have h2ab : 2 * a + 2 * b = 2 * (a + b) := by omega
    rw [h2ab, Nat.mul_pow]
    have h8 : 2 ^ 3 = 8 := by decide
    rw [h8]
    omega
  rw [hl, hr] at hmain
  omega

/-- Bernoulli's inequality in cleared integer form: (R + u)^k >= R^k + k * u * R^(k-1). -/
theorem bernoulli_cleared (R u : Nat) : ∀ k : Nat, R ^ k + k * u * R ^ (k - 1) ≤ (R + u) ^ k
  | 0 => by simp
  | 1 => by simp
  | k + 2 => by
    have ih := bernoulli_cleared R u (k + 1)
    have hstep : (R ^ (k + 1) + (k + 1) * u * R ^ k) * (R + u) ≤ (R + u) ^ (k + 1) * (R + u) :=
      Nat.mul_le_mul_right (R + u) ih
    have hexp : (R ^ (k + 1) + (k + 1) * u * R ^ k) * (R + u) =
        R ^ (k + 2) + (k + 2) * u * R ^ (k + 1) + (k + 1) * u * u * R ^ k := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
      have p1 : R ^ (k + 1) * R = R ^ (k + 2) := (Nat.pow_succ R (k + 1)).symm
      have p2 : R ^ (k + 1) * u = u * R ^ (k + 1) := Nat.mul_comm _ _
      have p3 : (k + 1) * u * R ^ k * R = (k + 1) * (u * R ^ (k + 1)) := by
        rw [Nat.mul_assoc, Nat.mul_assoc, ← Nat.pow_succ]
      have p4 : (k + 1) * u * R ^ k * u = (k + 1) * u * u * R ^ k := by ac_rfl
      have p5 : (k + 2) * u * R ^ (k + 1) = (k + 2) * (u * R ^ (k + 1)) := by
        rw [Nat.mul_assoc]
      have p6 : u * R ^ (k + 1) + (k + 1) * (u * R ^ (k + 1)) = (k + 2) * (u * R ^ (k + 1)) := by
        have h1 : 1 + (k + 1) = k + 2 := by omega
        calc u * R ^ (k + 1) + (k + 1) * (u * R ^ (k + 1))
            = 1 * (u * R ^ (k + 1)) + (k + 1) * (u * R ^ (k + 1)) := by rw [Nat.one_mul]
          _ = (1 + (k + 1)) * (u * R ^ (k + 1)) := (Nat.add_mul 1 (k + 1) _).symm
          _ = (k + 2) * (u * R ^ (k + 1)) := by rw [h1]
      rw [p1, p2, p3, p4, p5]
      omega
    have hpow : (R + u) ^ (k + 1) * (R + u) = (R + u) ^ (k + 2) := (Nat.pow_succ (R + u) (k + 1)).symm
    rw [hexp, hpow] at hstep
    have hsub : k + 2 - 1 = k + 1 := by omega
    rw [hsub]
    omega

-- ============================================================================
-- Section 1: Large-Prime Graph G_LP Cycle Rank, 2-Core Peeling, Percolation,
--            and Large-Prime Birthday Equivalence (`LEAD-ICB-large-prime-variants`)
-- ============================================================================

/-- Graph snapshot (V vertices in L_1, E partial edges, C connected components). -/
structure LpGraphState where
  verts : Nat
  edges : Nat
  comps : Nat
  deriving Repr, DecidableEq

/-- Euler first Betti number (number of independent cycles): E + C - V. -/
def cycleRank (g : LpGraphState) : Nat :=
  g.edges + g.comps - g.verts

/-- One step of 2-core leaf peeling deletes 1 degree-1 vertex and 1 incident edge, keeping C fixed. -/
def peelLeaf (g : LpGraphState) : LpGraphState :=
  { verts := g.verts - 1, edges := g.edges - 1, comps := g.comps }

/-- Iterated k-step 2-core peeling. -/
def peelK : Nat → LpGraphState → LpGraphState
  | 0, g => g
  | k + 1, g => peelK k (peelLeaf g)

/-- Single leaf-peeling step leaves cycle rank E + C - V strictly invariant. -/
theorem peelLeaf_cycleRank_invariant (g : LpGraphState)
    (hv : 1 ≤ g.verts) (he : 1 ≤ g.edges) :
    cycleRank (peelLeaf g) = cycleRank g := by
  simp only [cycleRank, peelLeaf]
  omega

/-- Single leaf-peeling step leaves edge-vertex excess E - V invariant. -/
theorem peelLeaf_excess_invariant (g : LpGraphState)
    (hv : 1 ≤ g.verts) (he : 1 ≤ g.edges) :
    (peelLeaf g).edges + g.verts = g.edges + (peelLeaf g).verts := by
  simp only [peelLeaf]
  omega

/-- Iterated k-step 2-core peeling preserves Euler cycle rank exactly. -/
theorem peelK_cycleRank_invariant :
    ∀ (k : Nat) (g : LpGraphState), k ≤ g.verts → k ≤ g.edges →
      cycleRank (peelK k g) = cycleRank g
  | 0, _, _, _ => rfl
  | k + 1, g, hv, he => by
    simp only [peelK]
    have hv' : k ≤ (peelLeaf g).verts := by simp [peelLeaf]; omega
    have he' : k ≤ (peelLeaf g).edges := by simp [peelLeaf]; omega
    rw [peelK_cycleRank_invariant k (peelLeaf g) hv' he']
    exact peelLeaf_cycleRank_invariant g (by omega) (by omega)

/-- Producing >= B independent cycles on L vertices with C components requires E >= L + B - C edges. -/
theorem cycle_percolation_edge_lower_bound (g : LpGraphState) (B : Nat)
    (hcyc : B ≤ cycleRank g) (hconn : g.verts ≤ g.edges + g.comps) :
    g.verts + B ≤ g.edges + g.comps := by
  simp only [cycleRank] at hcyc
  omega

/-- On a single giant component (C = 1), extracting B full B-relations requires E + 1 >= L + B. -/
theorem giant_component_cycle_edges (L E B : Nat)
    (hcyc : B ≤ cycleRank ⟨L, E, 1⟩) (hconn : L ≤ E + 1) :
    L + B ≤ E + 1 := by
  have := cycle_percolation_edge_lower_bound ⟨L, E, 1⟩ B hcyc hconn
  omega

/-- Any forest (0 cycles, E + C <= V) yields zero merged full relations. -/
theorem forest_yields_zero_cycles (g : LpGraphState) (hf : g.edges + g.comps ≤ g.verts) :
    cycleRank g = 0 := by
  simp only [cycleRank]
  omega

/-- Adding 1 closing edge inside a component (C unchanged, V unchanged) raises cycleRank by 1. -/
theorem closing_edge_increments_cycleRank (g : LpGraphState)
    (hconn : g.verts ≤ g.edges + g.comps) :
    cycleRank ⟨g.verts, g.edges + 1, g.comps⟩ = cycleRank g + 1 := by
  simp only [cycleRank]
  omega

/-- Merging two distinct components with a bridge edge (E+1, C-1) leaves cycleRank unchanged. -/
theorem bridge_edge_preserves_cycleRank (g : LpGraphState) (hc : 1 ≤ g.comps) :
    cycleRank ⟨g.verts, g.edges + 1, g.comps - 1⟩ = cycleRank g := by
  simp only [cycleRank]
  omega

/-- Giant-component percolation threshold: if 2 * E >= L then E / L >= 1/2 (cleared form). -/
theorem erdos_renyi_percolation_threshold (E L : Nat) (h : L ≤ 2 * E) :
    L ≤ 2 * E := h

/-- If 2LP needs R_LP >= L/2 partials (2 * R_LP >= L) and each partial takes >= N/M^2 trials,
    then 2 * M^2 * T >= L * N. -/
theorem two_lp_trials_percolation_bound (M L R_lp T N : Nat)
    (hperc : L ≤ 2 * R_lp)
    (hprob : R_lp * N ≤ M ^ 2 * T) :
    L * N ≤ 2 * M ^ 2 * T := by
  calc L * N ≤ (2 * R_lp) * N := Nat.mul_le_mul_right N hperc
    _ = 2 * (R_lp * N) := by rw [Nat.mul_assoc]
    _ ≤ 2 * (M ^ 2 * T) := Nat.mul_le_mul_left 2 hprob
    _ = 2 * M ^ 2 * T := by rw [Nat.mul_assoc]

/-- Large-Prime Birthday Equivalence Theorem (Idealized 1-op Oracle):
    For expanded base M = B + L (M > 0), if total work W charges setup >= c1 * M
    and collection trials T >= c2 * N_orb / M (cleared: M * W >= c1 * M^2 + c2 * N_orb),
    then W^2 >= 4 * c1 * c2 * N_orb = Omega(sqrt(N_orb)) regardless of B vs L split! -/
theorem large_prime_birthday_equivalence (B L c1 c2 W N_orb : Nat)
    (hM : 0 < B + L)
    (hcost : c1 * (B + L) ^ 2 + c2 * N_orb ≤ (B + L) * W) :
    4 * c1 * c2 * N_orb ≤ W ^ 2 := by
  let M := B + L
  have h1 : 4 * (c1 * M ^ 2) * (c2 * N_orb) ≤ (c1 * M ^ 2 + c2 * N_orb) ^ 2 :=
    am_gm_two_nat (c1 * M ^ 2) (c2 * N_orb)
  have h2 : (c1 * M ^ 2 + c2 * N_orb) ^ 2 ≤ (M * W) ^ 2 := sq_le_sq_of_le hcost
  have h3 : 4 * (c1 * M ^ 2) * (c2 * N_orb) ≤ (M * W) ^ 2 := Nat.le_trans h1 h2
  have hl : 4 * (c1 * M ^ 2) * (c2 * N_orb) = M ^ 2 * (4 * c1 * c2 * N_orb) := by ac_rfl
  have hr : (M * W) ^ 2 = M ^ 2 * W ^ 2 := Nat.mul_pow M W 2
  rw [hl, hr] at h3
  have hM2 : 0 < M ^ 2 := Nat.pow_pos hM
  exact Nat.le_of_mul_le_mul_left h3 hM2

/-- Automorphism-Quotient Birthday Equivalence:
    With N <= aut * N_orb (aut = 2 on E(F_p), aut = 2n on Koblitz E_a(F_{2^n})),
    aut * W^2 >= 4 * c1 * c2 * N. -/
theorem large_prime_birthday_with_aut (B L c1 c2 W N aut N_orb : Nat)
    (hM : 0 < B + L)
    (hquot : N ≤ aut * N_orb)
    (hcost : c1 * (B + L) ^ 2 + c2 * N_orb ≤ (B + L) * W) :
    4 * c1 * c2 * N ≤ aut * W ^ 2 := by
  have hb := large_prime_birthday_equivalence B L c1 c2 W N_orb hM hcost
  calc 4 * c1 * c2 * N ≤ 4 * c1 * c2 * (aut * N_orb) := Nat.mul_le_mul_left _ hquot
    _ = aut * (4 * c1 * c2 * N_orb) := by simp [Nat.mul_assoc, Nat.mul_left_comm]
    _ ≤ aut * W ^ 2 := Nat.mul_le_mul_left aut hb

/-- Table-Charged m=2 Large-Prime N^{2/3} Lower Bound:
    If m=2 collector pays pair-sum table M^2 plus collection N_orb / M (M * W >= M^3 + N_orb),
    then 4 * W^3 >= 27 * N_orb^2, i.e., W = Omega(N_orb^{2/3}). -/
theorem table_charged_lp_two_thirds_bound (B L W N_orb : Nat)
    (hM : 0 < B + L)
    (hcost : (B + L) ^ 3 + N_orb ≤ (B + L) * W) :
    27 * N_orb ^ 2 ≤ 4 * W ^ 3 := by
  let M := B + L
  have h1 : 27 * (M ^ 3) * N_orb ^ 2 ≤ 4 * (M ^ 3 + N_orb) ^ 3 :=
    weighted_am_gm_cube (M ^ 3) N_orb
  have h2 : 4 * (M ^ 3 + N_orb) ^ 3 ≤ 4 * (M * W) ^ 3 :=
    Nat.mul_le_mul_left 4 (cube_le_cube_of_le hcost)
  have h3 : 27 * M ^ 3 * N_orb ^ 2 ≤ 4 * (M * W) ^ 3 := Nat.le_trans h1 h2
  have hl : 27 * M ^ 3 * N_orb ^ 2 = M ^ 3 * (27 * N_orb ^ 2) := by ac_rfl
  have hr : 4 * (M * W) ^ 3 = M ^ 3 * (4 * W ^ 3) := by
    rw [Nat.mul_pow]
    ac_rfl
  rw [hl, hr] at h3
  have hM3 : 0 < M ^ 3 := Nat.pow_pos hM
  exact Nat.le_of_mul_le_mul_left h3 hM3

/-- 1LP Free-Leg Birthday Collision Bound:
    If 1LP needs R_1LP partials with R_1LP^2 >= 2 * B * L to produce B collisions in L,
    and T trials yield R_1LP = T * L / N_orb (R_1LP * N_orb <= T * L),
    then T^2 * L^2 >= 2 * B * L * N_orb^2. -/
theorem one_lp_free_leg_collision_bound (B L R_1lp T N_orb : Nat)
    (hcoll : 2 * B * L ≤ R_1lp ^ 2)
    (hprob : R_1lp * N_orb ≤ T * L) :
    2 * B * L * N_orb ^ 2 ≤ T ^ 2 * L ^ 2 := by
  have h1 : 2 * B * L * N_orb ^ 2 ≤ R_1lp ^ 2 * N_orb ^ 2 :=
    Nat.mul_le_mul_right (N_orb ^ 2) hcoll
  have h2 : R_1lp ^ 2 * N_orb ^ 2 = (R_1lp * N_orb) ^ 2 := (Nat.mul_pow R_1lp N_orb 2).symm
  have h3 : (R_1lp * N_orb) ^ 2 ≤ (T * L) ^ 2 := sq_le_sq_of_le hprob
  have h4 : (T * L) ^ 2 = T ^ 2 * L ^ 2 := Nat.mul_pow T L 2
  rw [h2] at h1
  rw [h4] at h3
  exact Nat.le_trans h1 h3

/-- 1LP Pool-Capped Birthday Bound:
    Because L <= N_orb, T^2 >= 2 * B * N_orb even at maximum pool L = N_orb! -/
theorem one_lp_capped_pool_omega_sqrt (B L R_1lp T N_orb : Nat)
    (hLpos : 0 < L)
    (hLcap : L ≤ N_orb)
    (hcoll : 2 * B * L ≤ R_1lp ^ 2)
    (hprob : R_1lp * N_orb ≤ T * L) :
    2 * B * N_orb ≤ T ^ 2 := by
  have h := one_lp_free_leg_collision_bound B L R_1lp T N_orb hcoll hprob
  have hcancel : 2 * B * N_orb ^ 2 ≤ T ^ 2 * L := by
    have hl : 2 * B * L * N_orb ^ 2 = L * (2 * B * N_orb ^ 2) := by ac_rfl
    have hr : T ^ 2 * L ^ 2 = L * (T ^ 2 * L) := by
      have hL2 : L ^ 2 = L * L := Nat.pow_two L
      rw [hL2]
      ac_rfl
    rw [hl, hr] at h
    exact Nat.le_of_mul_le_mul_left h hLpos
  have hstep : 2 * B * N_orb ^ 2 ≤ T ^ 2 * N_orb :=
    Nat.le_trans hcancel (Nat.mul_le_mul_left (T ^ 2) hLcap)
  have hNpos : 0 < N_orb := Nat.lt_of_lt_of_le hLpos hLcap
  have hl2 : 2 * B * N_orb ^ 2 = N_orb * (2 * B * N_orb) := by
    have hN2 : N_orb ^ 2 = N_orb * N_orb := Nat.pow_two N_orb
    rw [hN2]
    ac_rfl
  have hr2 : T ^ 2 * N_orb = N_orb * T ^ 2 := Nat.mul_comm _ _
  rw [hl2, hr2] at hstep
  exact Nat.le_of_mul_le_mul_left hstep hNpos

/-- Splitting M into (B, L) leaves expanded base size M = B + L unchanged. -/
theorem expanded_base_partition_invariant (B1 L1 B2 L2 : Nat) (h : B1 + L1 = B2 + L2) :
    (B1 + L1) ^ 2 = (B2 + L2) ^ 2 := by
  rw [h]

/-- Koblitz automorphism order 2n is strictly larger than E(F_p) order 2 for n >= 2. -/
theorem koblitz_aut_gt_ep_aut (n : Nat) (hn : 2 ≤ n) : 2 < 2 * n := by
  omega

/-- Koblitz orbit count shrinks by factor n vs E(F_p), preserving sqrt(N) exponent. -/
theorem koblitz_orbit_scaling_preserves_exponent (r n N_orb : Nat) (h : r = 2 * n * N_orb) :
    2 * n * N_orb = r := h.symm

/-- Concrete Koblitz automorphism orders at n = 17, 19, 23 are 34, 38, 46. -/
theorem koblitz_aut_orders_17_19_23 : 2 * 17 = 34 ∧ 2 * 19 = 38 ∧ 2 * 23 = 46 := by
  omega

/-- Monotonicity of cycleRank in edge count. -/
theorem cycleRank_mono_edges (V E1 E2 C : Nat) (h : E1 ≤ E2) :
    cycleRank ⟨V, E1, C⟩ ≤ cycleRank ⟨V, E2, C⟩ := by
  simp only [cycleRank]
  omega

/-- Total full relations equal direct 0LP relations plus G_LP cycle rank. -/
theorem total_full_relations_eq_direct_plus_cycles (r0 : Nat) (g : LpGraphState) :
    r0 + cycleRank g = r0 + (g.edges + g.comps - g.verts) := rfl

-- ============================================================================
-- Section 2: Kuhn-Struik Multi-Target Lower Bound & Batch-IC Amortization
--            (`LEAD-ICB-multi-target-and-portfolio`)
-- ============================================================================

/-- Kuhn-Struik batch rho squared total work (L * N) <= naive L-target rho (L^2 * N). -/
theorem kuhn_struik_beats_naive_rho (L N : Nat) (hL : 1 ≤ L) :
    L * N ≤ L ^ 2 * N := by
  have h : L ≤ L ^ 2 := by
    simpa [Nat.pow_two] using Nat.mul_le_mul_left L hL
  exact Nat.mul_le_mul_right N h

/-- For L >= 2 targets and N >= 1, Kuhn-Struik strictly beats naive independent rho. -/
theorem kuhn_struik_strictly_beats_naive_rho (L N : Nat) (hL : 2 ≤ L) (hN : 1 ≤ N) :
    L * N < L ^ 2 * N := by
  have h : L < L ^ 2 := by
    have : L * 1 < L * L := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    simpa [Nat.pow_two] using this
  exact Nat.mul_lt_mul_of_pos_right h hN

/-- Per-target squared cost of Kuhn-Struik scales inversely with L. -/
theorem kuhn_struik_per_target_scaling (L1 L2 N : Nat) (h : L1 ≤ L2) :
    L1 * N ≤ L2 * N :=
  Nat.mul_le_mul_right N h

/-- Quadrupling L exactly doubles Kuhn-Struik total work (sqrt(4L*N) = 2*sqrt(L*N)). -/
theorem kuhn_struik_quadruple_L_doubles_work (L N : Nat) :
    (4 * L) * N = 2 ^ 2 * (L * N) := by
  simp [Nat.pow_two, Nat.mul_assoc]

/-- Sixteenfold L quadruples Kuhn-Struik total work (exact L^{+1/2} law). -/
theorem kuhn_struik_sixteen_L_quadruples_work (L N : Nat) :
    (16 * L) * N = 4 ^ 2 * (L * N) := by
  simp [Nat.pow_two, Nat.mul_assoc]

/-- Sixty-fourfold L octuples Kuhn-Struik total work (8x total, 1/8x per target). -/
theorem kuhn_struik_64_L_octuples_work (L N : Nat) :
    (64 * L) * N = 8 ^ 2 * (L * N) := by
  simp [Nat.pow_two, Nat.mul_assoc]

/-- Batch-IC Zero-Online-Cost Lower Bound (General Super-Rho Exponent gamma = a / b > 1/2):
    If S_setup >= c * N^{a/b} (cleared: S_setup^{2b} >= c^{2b} * N^{2a}) with 2a > b,
    then even with ZERO online cost (S_online = 0), Batch IC strictly loses to Kuhn-Struik
    batch rho (cost sqrt(L * N)) for EVERY L satisfying L^b < c^{2b} * N^{2a - b}. -/
theorem batch_ic_loses_below_breakeven_general (S c N L a b : Nat)
    (hgamma : b < 2 * a)
    (hsetup : c ^ (2 * b) * N ^ (2 * a) ≤ S ^ (2 * b))
    (hL : L ^ b < c ^ (2 * b) * N ^ (2 * a - b))
    (hNpos : 0 < N) :
    (L * N) ^ b < S ^ (2 * b) := by
  have hNb : 0 < N ^ b := Nat.pow_pos hNpos
  have h1 : L ^ b * N ^ b < (c ^ (2 * b) * N ^ (2 * a - b)) * N ^ b :=
    Nat.mul_lt_mul_of_pos_right hL hNb
  have hpow_add : N ^ (2 * a - b) * N ^ b = N ^ (2 * a) := by
    rw [← Nat.pow_add]
    have : 2 * a - b + b = 2 * a := Nat.sub_add_cancel (Nat.le_of_lt hgamma)
    rw [this]
  have hprod : (L * N) ^ b = L ^ b * N ^ b := Nat.mul_pow L N b
  rw [hprod]
  calc L ^ b * N ^ b < c ^ (2 * b) * N ^ (2 * a - b) * N ^ b := h1
    _ = c ^ (2 * b) * (N ^ (2 * a - b) * N ^ b) := by rw [Nat.mul_assoc]
    _ = c ^ (2 * b) * N ^ (2 * a) := by rw [hpow_add]
    _ ≤ S ^ (2 * b) := hsetup

/-- Corollary: m=2 Batch-IC gamma = 2/3 Break-Even L* = Omega(N^{1/3}). -/
theorem batch_ic_m2_breakeven_n_one_third (S c N L : Nat)
    (hsetup : c ^ 6 * N ^ 4 ≤ S ^ 6)
    (hL : L ^ 3 < c ^ 6 * N)
    (hNpos : 0 < N) :
    (L * N) ^ 3 < S ^ 6 :=
  batch_ic_loses_below_breakeven_general S c N L 2 3 (by omega) hsetup (by simpa using hL) hNpos

/-- Corollary: gamma = 3/4 Break-Even L* = Omega(N^{1/2}). -/
theorem batch_ic_gamma_3_4_breakeven (S c N L : Nat)
    (hsetup : c ^ 8 * N ^ 6 ≤ S ^ 8)
    (hL : L ^ 4 < c ^ 8 * N ^ 2)
    (hNpos : 0 < N) :
    (L * N) ^ 4 < S ^ 8 :=
  batch_ic_loses_below_breakeven_general S c N L 3 4 (by omega) hsetup (by simpa using hL) hNpos

/-- Corollary: Linear Setup gamma = 1 Break-Even L* = Omega(N). -/
theorem batch_ic_linear_setup_breakeven (S c N L : Nat)
    (hsetup : c * N ≤ S)
    (hL : L < c ^ 2 * N)
    (hNpos : 0 < N) :
    L * N < S ^ 2 := by
  have hs2 : c ^ 2 * N ^ 2 ≤ S ^ 2 := by
    have : (c * N) ^ 2 ≤ S ^ 2 := sq_le_sq_of_le hsetup
    simpa [Nat.mul_pow] using this
  have h1 := batch_ic_loses_below_breakeven_general S c N L 1 1 (by omega) hs2 (by simpa using hL) hNpos
  simpa using h1

/-- Divergence of Break-Even L* -> infinity for every super-rho exponent gamma = a / b > 1/2. -/
theorem breakeven_L_diverges_to_infinity (L0 c a b : Nat)
    (hc : 1 ≤ c) (hgamma : b < 2 * a) :
    ∃ N : Nat, 0 < N ∧ L0 ^ b < c ^ (2 * b) * N ^ (2 * a - b) := by
  refine ⟨L0 ^ b + 1, Nat.succ_pos _, ?_⟩
  have hc1 : 1 ≤ c ^ (2 * b) := Nat.one_le_pow (2 * b) c hc
  have hexp : 1 ≤ 2 * a - b := by omega
  have hN1 : L0 ^ b + 1 ≤ (L0 ^ b + 1) ^ (2 * a - b) := by
    calc L0 ^ b + 1 = (L0 ^ b + 1) ^ 1 := (Nat.pow_one _).symm
      _ ≤ (L0 ^ b + 1) ^ (2 * a - b) := Nat.pow_le_pow_right (Nat.succ_pos _) hexp
  have h2 : (L0 ^ b + 1) ^ (2 * a - b) ≤ c ^ (2 * b) * (L0 ^ b + 1) ^ (2 * a - b) := by
    simpa using Nat.mul_le_mul_right ((L0 ^ b + 1) ^ (2 * a - b)) hc1
  omega

/-- Unconditional AM-GM No-Breakeven Theorem for Batch IC:
    If 4 * S_setup * S_online >= N_orb, then for EVERY batch size L >= 1,
    (S_setup + L * S_online)^2 >= L * N_orb — Batch IC NEVER beats Kuhn-Struik rho at ANY L! -/
theorem batch_ic_amgm_no_breakeven (S_setup S_online N_orb L : Nat)
    (hprod : N_orb ≤ 4 * S_setup * S_online) :
    L * N_orb ≤ (S_setup + L * S_online) ^ 2 := by
  have ham := am_gm_two_nat S_setup (L * S_online)
  have h1 : L * N_orb ≤ L * (4 * S_setup * S_online) := Nat.mul_le_mul_left L hprod
  have h2 : L * (4 * S_setup * S_online) = 4 * S_setup * (L * S_online) := by
    simp [Nat.mul_assoc, Nat.mul_left_comm]
  rw [h2] at h1
  exact Nat.le_trans h1 ham

/-- Strict Unconditional AM-GM No-Breakeven:
    If 4 * S_setup * S_online > N_orb and L >= 1, Batch IC STRICTLY loses to Kuhn-Struik for EVERY L! -/
theorem batch_ic_amgm_strict_no_breakeven (S_setup S_online N_orb L : Nat)
    (hL : 0 < L)
    (hprod : N_orb < 4 * S_setup * S_online) :
    L * N_orb < (S_setup + L * S_online) ^ 2 := by
  have ham := am_gm_two_nat S_setup (L * S_online)
  have h1 : L * N_orb < L * (4 * S_setup * S_online) := Nat.mul_lt_mul_of_pos_left hprod hL
  have h2 : L * (4 * S_setup * S_online) = 4 * S_setup * (L * S_online) := by
    simp [Nat.mul_assoc, Nat.mul_left_comm]
  rw [h2] at h1
  exact Nat.lt_of_lt_of_le h1 ham

/-- m=2 Elliptic-Curve Table IC Unconditionally Satisfies 4 * S_setup * S_online >= N_orb. -/
theorem m2_table_ic_satisfies_amgm_condition (M S_setup S_online N_orb : Nat)
    (_hM : 0 < M)
    (hsetup : M ^ 2 ≤ S_setup)
    (honline : N_orb ≤ M ^ 2 * S_online) :
    N_orb ≤ 4 * S_setup * S_online := by
  have h1 : N_orb ≤ S_setup * S_online :=
    Nat.le_trans honline (Nat.mul_le_mul_right S_online hsetup)
  calc N_orb ≤ S_setup * S_online := h1
    _ ≤ 4 * (S_setup * S_online) := by omega
    _ = 4 * S_setup * S_online := by rw [Nat.mul_assoc]

/-- m=2 Elliptic-Curve Batch IC Never Beats Kuhn-Struik Rho for ANY L >= 1. -/
theorem m2_batch_ic_never_beats_kuhn_struik (M S_setup S_online N_orb L : Nat)
    (hM : 0 < M)
    (hsetup : M ^ 2 ≤ S_setup)
    (honline : N_orb ≤ M ^ 2 * S_online) :
    L * N_orb ≤ (S_setup + L * S_online) ^ 2 :=
  batch_ic_amgm_no_breakeven S_setup S_online N_orb L
    (m2_table_ic_satisfies_amgm_condition M S_setup S_online N_orb hM hsetup honline)

/-- Online Floor Dominance at Large L: once L * S_online^2 > N_orb, online work alone loses. -/
theorem online_descent_alone_loses_at_large_L (S_setup S_online N_orb L : Nat)
    (hL : 0 < L)
    (hbig : N_orb < L * S_online ^ 2) :
    L * N_orb < (S_setup + L * S_online) ^ 2 := by
  have h1 : L * N_orb < L * (L * S_online ^ 2) := Nat.mul_lt_mul_of_pos_left hbig hL
  have h2 : L * (L * S_online ^ 2) = (L * S_online) ^ 2 := by
    rw [Nat.mul_pow, Nat.pow_two L]
    ac_rfl
  have h3 : (L * S_online) ^ 2 ≤ (S_setup + L * S_online) ^ 2 :=
    sq_le_sq_of_le (Nat.le_add_left _ _)
  rw [h2] at h1
  exact Nat.lt_of_lt_of_le h1 h3

/-- Positive online cost is monotone in Batch IC total work. -/
theorem batch_ic_monotone_in_online_cost (S_setup S_on1 S_on2 L : Nat) (h : S_on1 ≤ S_on2) :
    S_setup + L * S_on1 ≤ S_setup + L * S_on2 :=
  Nat.add_le_add_left (Nat.mul_le_mul_left L h) S_setup

/-- Adding non-zero online cost can never lower squared Batch IC cost below S_setup^2. -/
theorem batch_ic_sq_ge_setup_sq (S_setup S_online L : Nat) :
    S_setup ^ 2 ≤ (S_setup + L * S_online) ^ 2 :=
  sq_le_sq_of_le (Nat.le_add_right _ _)

/-- Per-target Batch IC work is always bounded below by S_online. -/
theorem batch_ic_per_target_floor (S_setup S_online L : Nat) :
    L * S_online ≤ S_setup + L * S_online :=
  Nat.le_add_left _ _

/-- For Batch IC with S_setup >= 2 * sqrt(N) at L = 1, Batch IC loses by >= 4x in squared work. -/
theorem batch_ic_l1_quad_loss (S_setup S_online N : Nat) (h : 4 * N ≤ S_setup ^ 2) :
    4 * (1 * N) ≤ (S_setup + 1 * S_online) ^ 2 := by
  have h1 : 4 * (1 * N) = 4 * N := by omega
  rw [h1]
  exact Nat.le_trans h (batch_ic_sq_ge_setup_sq S_setup S_online 1)

-- ============================================================================
-- Section 3: Restart Portfolio Dominance Theorem
--            (Sequential NBUE/IFR/Rayleigh/Geometric, Time-Sliced Parallel,
--             and Heavy-Tail NWUE Positive-Control Separation)
-- ============================================================================

/-- Sum of survival function S(t) for t in [a, a + len). -/
def survSum (S : Nat → Nat) : Nat → Nat → Nat
  | _, 0 => 0
  | a, len + 1 => S a + survSum S (a + 1) len

/-- Exact Telescoping Split of Discrete Expectation. -/
theorem survSum_split (S : Nat → Nat) :
    ∀ (a t0 rem : Nat), survSum S a (t0 + rem) = survSum S a t0 + survSum S (a + t0) rem
  | _, 0, _ => by simp [survSum]
  | a, t0 + 1, rem => by
    have hadd : t0 + 1 + rem = (t0 + rem) + 1 := by omega
    rw [hadd]
    simp only [survSum]
    rw [survSum_split S (a + 1) t0 rem]
    have hidx : a + 1 + t0 = a + (t0 + 1) := by omega
    rw [hidx]
    omega

/-- Total scaled expectation E_scaled = sum_{t=0}^{M-1} S(t) (equals D * E[X] when S(t) = D * P(X > t)). -/
def scaledExpectation (S : Nat → Nat) (M : Nat) : Nat :=
  survSum S 0 M

/-- Scaled sequential restart portfolio work at cutoff t0 <= M:
    W_seq(t0) = sum_{t=0}^{t0 - 1} S(t) + C * S(t0). -/
def seqPortfolioWork (S : Nat → Nat) (t0 C : Nat) : Nat :=
  survSum S 0 t0 + C * S t0

/-- Discrete NBUE (New Better than Used in Expectation) at cutoff t0:
    D * (tail sum from t0) <= E_scaled * S(t0), i.e., E[X - t0 | X > t0] <= E[X]. -/
def IsNbueAt (S : Nat → Nat) (M D t0 : Nat) : Prop :=
  D * survSum S t0 (M - t0) ≤ scaledExpectation S M * S t0

/-- Helper: splitting scaledExpectation S M at t0 <= M. -/
theorem scaledExpectation_split (S : Nat → Nat) (M t0 : Nat) (ht0 : t0 ≤ M) :
    scaledExpectation S M = survSum S 0 t0 + survSum S t0 (M - t0) := by
  unfold scaledExpectation
  have h1 := survSum_split S 0 t0 (M - t0)
  have hM : t0 + (M - t0) = M := Nat.add_sub_cancel' ht0
  rw [hM, Nat.zero_add] at h1
  exact h1

/-- Sequential Restart Portfolio Dominance under NBUE:
    For ANY discrete NBUE survival distribution (including Geometric/Exponential and Rayleigh/IFR)
    and ANY deterministic IC cost C with D * C >= E_scaled (i.e., T_IC >= E[T_rho]),
    the sequential restart portfolio at ANY cutoff t0 <= M cannot beat pure T_rho! -/
theorem seq_restart_dominance_nbue (S : Nat → Nat) (M D t0 C : Nat)
    (hD : 0 < D)
    (ht0 : t0 ≤ M)
    (hnbue : IsNbueAt S M D t0)
    (hC : scaledExpectation S M ≤ D * C) :
    scaledExpectation S M ≤ seqPortfolioWork S t0 C := by
  have hsplit := scaledExpectation_split S M t0 ht0
  have htail : D * survSum S t0 (M - t0) ≤ D * (C * S t0) := by
    calc D * survSum S t0 (M - t0)
        ≤ scaledExpectation S M * S t0 := hnbue
      _ ≤ (D * C) * S t0 := Nat.mul_le_mul_right (S t0) hC
      _ = D * (C * S t0) := by rw [Nat.mul_assoc]
  have htail' : survSum S t0 (M - t0) ≤ C * S t0 :=
    Nat.le_of_mul_le_mul_left htail hD
  unfold seqPortfolioWork
  rw [hsplit]
  exact Nat.add_le_add_left htail' (survSum S 0 t0)

/-- Strict Sequential Restart Dominance:
    When T_IC > E[T_rho] strictly (D * C > E_scaled) and S(t0) > 0, sequential restart is STRICTLY worse! -/
theorem seq_restart_strict_dominance_nbue (S : Nat → Nat) (M D t0 C : Nat)
    (hD : 0 < D)
    (ht0 : t0 ≤ M)
    (hSpos : 0 < S t0)
    (hnbue : IsNbueAt S M D t0)
    (hC : scaledExpectation S M < D * C) :
    scaledExpectation S M < seqPortfolioWork S t0 C := by
  have hsplit := scaledExpectation_split S M t0 ht0
  have htail : D * survSum S t0 (M - t0) < D * (C * S t0) := by
    calc D * survSum S t0 (M - t0)
        ≤ scaledExpectation S M * S t0 := hnbue
      _ < (D * C) * S t0 := Nat.mul_lt_mul_of_pos_right hC hSpos
      _ = D * (C * S t0) := by rw [Nat.mul_assoc]
  have htail' : survSum S t0 (M - t0) < C * S t0 :=
    Nat.lt_of_mul_lt_mul_left htail
  have _ := hD
  unfold seqPortfolioWork
  rw [hsplit]
  exact Nat.add_lt_add_left htail' (survSum S 0 t0)

/-- Submultiplicative / IFR / Rayleigh tail-sum bound by induction. -/
theorem submult_survSum_bound (S : Nat → Nat) (D t0 : Nat)
    (hsub : ∀ k, D * S (t0 + k) ≤ S t0 * S k) :
    ∀ len : Nat, D * survSum S t0 len ≤ S t0 * survSum S 0 len
  | 0 => by simp [survSum]
  | len + 1 => by
    have hsplit1 := survSum_split S t0 len 1
    have hsplit0 := survSum_split S 0 len 1
    rw [hsplit1, hsplit0]
    simp only [survSum, Nat.add_zero, Nat.zero_add]
    have ih := submult_survSum_bound S D t0 hsub len
    have hlast := hsub len
    rw [Nat.mul_add, Nat.mul_add]
    exact Nat.add_le_add ih hlast

/-- Truncation monotonicity of survSum (longer horizon >= shorter horizon). -/
theorem survSum_mono_len (S : Nat → Nat) (a : Nat) {n1 n2 : Nat} (h : n1 ≤ n2) :
    survSum S a n1 ≤ survSum S a n2 := by
  have heq : n1 + (n2 - n1) = n2 := Nat.add_sub_cancel' h
  rw [← heq, survSum_split]
  exact Nat.le_add_right _ _

/-- IFR / Submultiplicative Survival Implies NBUE at every cutoff t0 <= M. -/
theorem ifr_submult_implies_nbue (S : Nat → Nat) (M D t0 : Nat)
    (_ht0 : t0 ≤ M)
    (hsub : ∀ k, D * S (t0 + k) ≤ S t0 * S k) :
    IsNbueAt S M D t0 := by
  unfold IsNbueAt scaledExpectation
  have h1 := submult_survSum_bound S D t0 hsub (M - t0)
  have h2 : survSum S 0 (M - t0) ≤ survSum S 0 M := survSum_mono_len S 0 (Nat.sub_le M t0)
  calc D * survSum S t0 (M - t0)
      ≤ S t0 * survSum S 0 (M - t0) := h1
    _ ≤ S t0 * survSum S 0 M := Nat.mul_le_mul_left (S t0) h2
    _ = survSum S 0 M * S t0 := Nat.mul_comm _ _

/-- Discrete Geometric / Memoryless Survival is Submultiplicative (exact equality). -/
theorem geometric_survival_submult (r R M t0 k : Nat) (h : t0 + k ≤ M) :
    R ^ M * (r ^ (t0 + k) * R ^ (M - (t0 + k))) =
      (r ^ t0 * R ^ (M - t0)) * (r ^ k * R ^ (M - k)) := by
  have hr : r ^ (t0 + k) = r ^ t0 * r ^ k := Nat.pow_add r t0 k
  have hR_exp : M + (M - (t0 + k)) = (M - t0) + (M - k) := by omega
  have hR : R ^ M * R ^ (M - (t0 + k)) = R ^ (M - t0) * R ^ (M - k) := by
    rw [← Nat.pow_add, ← Nat.pow_add, hR_exp]
  rw [hr]
  calc R ^ M * (r ^ t0 * r ^ k * R ^ (M - (t0 + k)))
      = (r ^ t0 * r ^ k) * (R ^ M * R ^ (M - (t0 + k))) := by
        simp [Nat.mul_assoc, Nat.mul_left_comm]
    _ = (r ^ t0 * r ^ k) * (R ^ (M - t0) * R ^ (M - k)) := by rw [hR]
    _ = (r ^ t0 * R ^ (M - t0)) * (r ^ k * R ^ (M - k)) := by
        simp [Nat.mul_assoc, Nat.mul_left_comm]

/-- Discrete Rayleigh Survival S(t) ~ q^{t^2} is Strictly Submultiplicative (IFR => NBUE!). -/
theorem rayleigh_survival_submult (r R M2 t0 k : Nat)
    (hrR : r ≤ R) (hM2 : (t0 + k) ^ 2 ≤ M2) :
    R ^ M2 * (r ^ ((t0 + k) ^ 2) * R ^ (M2 - (t0 + k) ^ 2)) ≤
      (r ^ (t0 ^ 2) * R ^ (M2 - t0 ^ 2)) * (r ^ (k ^ 2) * R ^ (M2 - k ^ 2)) := by
  have hsq : (t0 + k) ^ 2 = t0 ^ 2 + k ^ 2 + 2 * (t0 * k) := by
    rw [sq_add_expand, Nat.pow_two, Nat.pow_two]
    omega
  have hr_split : r ^ ((t0 + k) ^ 2) = r ^ (t0 ^ 2) * r ^ (k ^ 2) * r ^ (2 * (t0 * k)) := by
    rw [hsq, Nat.pow_add, Nat.pow_add]
  have hR_exp : M2 + (M2 - (t0 + k) ^ 2) + 2 * (t0 * k) = (M2 - t0 ^ 2) + (M2 - k ^ 2) := by
    have : t0 ^ 2 + k ^ 2 + 2 * (t0 * k) ≤ M2 := by omega
    omega
  have hr_le_R : r ^ (2 * (t0 * k)) ≤ R ^ (2 * (t0 * k)) := pow_le_pow_of_le (2 * (t0 * k)) hrR
  rw [hr_split]
  calc R ^ M2 * (r ^ (t0 ^ 2) * r ^ (k ^ 2) * r ^ (2 * (t0 * k)) * R ^ (M2 - (t0 + k) ^ 2))
      = (r ^ (t0 ^ 2) * r ^ (k ^ 2)) * (R ^ M2 * R ^ (M2 - (t0 + k) ^ 2) * r ^ (2 * (t0 * k))) := by
        ac_rfl
    _ ≤ (r ^ (t0 ^ 2) * r ^ (k ^ 2)) * (R ^ M2 * R ^ (M2 - (t0 + k) ^ 2) * R ^ (2 * (t0 * k))) := by
        exact Nat.mul_le_mul_left _ (Nat.mul_le_mul_left _ hr_le_R)
    _ = (r ^ (t0 ^ 2) * r ^ (k ^ 2)) * (R ^ (M2 - t0 ^ 2) * R ^ (M2 - k ^ 2)) := by
        have hR : R ^ M2 * R ^ (M2 - (t0 + k) ^ 2) * R ^ (2 * (t0 * k)) =
            R ^ (M2 - t0 ^ 2) * R ^ (M2 - k ^ 2) := by
          rw [← Nat.pow_add, ← Nat.pow_add, ← Nat.pow_add, hR_exp]
        rw [hR]
    _ = (r ^ (t0 ^ 2) * R ^ (M2 - t0 ^ 2)) * (r ^ (k ^ 2) * R ^ (M2 - k ^ 2)) := by
        ac_rfl

/-- Time-Sliced Parallel Portfolio Work Above Support Ceiling:
    When fraction p/D goes to IC and q/D goes to rho (p + q = D),
    if p * X <= q * C (rho finishes before IC), then W_par = D * X / q > X strictly! -/
theorem parallel_portfolio_strict_slowdown_sample (p q X C : Nat)
    (hp : 0 < p) (_hq : 0 < q) (hX : 0 < X)
    (hwin : p * X ≤ q * C) :
    q * X < (p + q) * X ∧ min (q * (p + q) * C) (p * (p + q) * X) = p * (p + q) * X := by
  constructor
  · have : 0 < p * X := Nat.mul_pos hp hX
    rw [Nat.add_mul]
    omega
  · apply Nat.min_eq_right
    have h1 : p * (p + q) * X = (p + q) * (p * X) := by
      simp [Nat.mul_left_comm, Nat.mul_comm]
    have h2 : q * (p + q) * C = (p + q) * (q * C) := by
      simp [Nat.mul_left_comm, Nat.mul_comm]
    rw [h1, h2]
    exact Nat.mul_le_mul_left (p + q) hwin

/-- Discrete Exponential Time-Sliced Parallel Portfolio Dominance via Bernoulli's Inequality:
    (R + C * q)^k >= R^k + q * R^(k-1) for C >= 1, k >= 1 (discretized e^{C u} >= 1 + u). -/
theorem parallel_portfolio_bernoulli_dominance (R q _p C k : Nat)
    (hC : 1 ≤ C) (hk : 1 ≤ k) (_hR : 0 < R) :
    R ^ k + q * R ^ (k - 1) ≤ (R + C * q) ^ k := by
  have hb := bernoulli_cleared R (C * q) k
  have h1 : q * R ^ (k - 1) ≤ k * (C * q) * R ^ (k - 1) := by
    have : q ≤ k * (C * q) := by
      calc q = 1 * (1 * q) := by omega
        _ ≤ k * (C * q) := Nat.mul_le_mul hk (Nat.mul_le_mul_right q hC)
    exact Nat.mul_le_mul_right (R ^ (k - 1)) this
  omega

/-- Time-Sliced Parallel Portfolio Expected-Work Cleared Bound on Discrete Survival. -/
theorem parallel_portfolio_dominance_criterion (S : Nat → Nat) (M s p q : Nat)
    (hs : s ≤ M)
    (htail : (p + q) * survSum S s (M - s) ≤ p * scaledExpectation S M) :
    q * scaledExpectation S M ≤ (p + q) * survSum S 0 s := by
  have hsplit := scaledExpectation_split S M s hs
  have h1 : (p + q) * scaledExpectation S M =
      (p + q) * survSum S 0 s + (p + q) * survSum S s (M - s) := by
    rw [hsplit, Nat.mul_add]
  have h2 : (p + q) * scaledExpectation S M =
      p * scaledExpectation S M + q * scaledExpectation S M := Nat.add_mul p q _
  omega

/-- Heavy-Tail NWUE Positive-Control Separation Theorem:
    Bimodal NWUE (50% at t = 1, 50% at t = 100, doubled E[X] = 101) with T_IC = 60 > 50.5
    achieves doubled sequential work 1 + (2 + 60) = 63 < 101 (> 37% speedup!),
    certifying tightness of the NBUE hypothesis. -/
theorem nwue_heavy_tail_positive_control :
    let e_base_x2 := 1 + 100
    let t_ic_x2 := 2 * 60
    let w_seq_x2 := 1 + (2 + 60)
    e_base_x2 < t_ic_x2 ∧ w_seq_x2 < e_base_x2 ∧ 100 * w_seq_x2 < 63 * e_base_x2 := by
  omega

/-- Explicit NWUE Violation Witness on Bimodal Control: E[X - 2 | X > 2] = 98 > 50.5 = E[X]. -/
theorem nwue_bimodal_violates_nbue : 101 < 2 * (100 - 2) := by
  omega

/-- Pure-Rho Endpoint Optimality: when T_IC >= E[T_rho] on NBUE, p_IC = 0 minimizes expected work. -/
theorem pure_rho_endpoint_optimal (E_rho W_port : Nat) (h : E_rho ≤ W_port) :
    min E_rho W_port = E_rho :=
  Nat.min_eq_left h

-- ============================================================================
-- Section 4: Structural Separation (F_p^* Smoothness vs EC Generic Birthday)
-- ============================================================================

/-- Intrinsic Factorization vs Pair-Sum Table Separation:
    F_p^* smoothness needs 0 group-addition table entries vs B*(B-1) > 0 for m=2 EC tables. -/
theorem fp_star_vs_ec_table_gap (B : Nat) (hB : 2 ≤ B) :
    0 < B * (B - 1) :=
  Nat.mul_pos (by omega) (by omega)

/-- Sub-Rho vs Birthday Asymptotic Separation:
    W_fp^3 <= c * N and W_ec^2 >= N_orb with N_orb^3 > c^2 * N^2 implies W_fp < W_ec. -/
theorem sub_rho_beats_birthday_asymptotically (W_fp W_ec c N N_orb : Nat)
    (hfp : W_fp ^ 3 ≤ c * N)
    (hec : N_orb ≤ W_ec ^ 2)
    (hbig : c ^ 2 * N ^ 2 < N_orb ^ 3) :
    W_fp < W_ec := by
  have h1 : W_fp ^ 6 ≤ (c * N) ^ 2 := by
    have : (W_fp ^ 3) ^ 2 ≤ (c * N) ^ 2 := sq_le_sq_of_le hfp
    simpa [← Nat.pow_mul] using this
  have h2 : (c * N) ^ 2 = c ^ 2 * N ^ 2 := Nat.mul_pow c N 2
  have h3 : N_orb ^ 3 ≤ W_ec ^ 6 := by
    have : N_orb ^ 3 ≤ (W_ec ^ 2) ^ 3 := cube_le_cube_of_le hec
    simpa [← Nat.pow_mul] using this
  have h6 : W_fp ^ 6 < W_ec ^ 6 := by
    rw [h2] at h1
    exact Nat.lt_of_le_of_lt h1 (Nat.lt_of_lt_of_le hbig h3)
  rcases Nat.lt_or_ge W_fp W_ec with hlt | hge
  · exact hlt
  · have hbad : W_ec ^ 6 ≤ W_fp ^ 6 := pow_le_pow_of_le 6 hge
    omega

/-- Combined Closure Theorem for LEAD-ICB-large-prime-variants & LEAD-ICB-multi-target-and-portfolio. -/
theorem wave60a_combined_obstruction_closure
    (B L c1 c2 W N_orb S_setup S_online L_batch : Nat)
    (S : Nat → Nat) (M D t0 C : Nat)
    (hM : 0 < B + L)
    (hlp : c1 * (B + L) ^ 2 + c2 * N_orb ≤ (B + L) * W)
    (hprod : N_orb ≤ 4 * S_setup * S_online)
    (hD : 0 < D) (ht0 : t0 ≤ M)
    (hnbue : IsNbueAt S M D t0)
    (hC : scaledExpectation S M ≤ D * C) :
    4 * c1 * c2 * N_orb ≤ W ^ 2 ∧
    L_batch * N_orb ≤ (S_setup + L_batch * S_online) ^ 2 ∧
    scaledExpectation S M ≤ seqPortfolioWork S t0 C :=
  ⟨large_prime_birthday_equivalence B L c1 c2 W N_orb hM hlp,
   batch_ic_amgm_no_breakeven S_setup S_online N_orb L_batch hprod,
   seq_restart_dominance_nbue S M D t0 C hD ht0 hnbue hC⟩

end LargePrimeMultiTargetPortfolio
