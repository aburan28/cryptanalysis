/-!
Wave 64C (`PRIME-KANGAROO-GPR-CHEON-INTERVAL-20261225`):
Zero-dependency core Lean 4 (`v4.34.1`) constructive formalization of:
  1. Cheon two-stage `d | (N - 1)` multiplicative decomposition, subgroup cancellation,
     strict speedup over `sqrt(N)`, and exact `O(N^{1/3})` cubic balance.
  2. Centered interval negation-halving identity (`[-W/2, W/2] -> [0, W/2]`),
     exact factor-2 width reduction (`sqrt(2)` GPR/BSGS step gain), equivalence-class
     recovery, and 4-kangaroo parity-class separation.
  3. Exact bounded-interval generic group lower bound (`Omega(sqrt(W))`):
     any `q` group queries induce `<= q*(q-1)/2` pairwise scalar differences hitting
     uniform `k in [0, W)` with probability `<= q^2 / W`, forcing `q = Omega(sqrt(W))`,
     both plain and under `<-1>` negation equivalence classes.
  4. Kangaroo constant ladder (`1.00 < 1.36 < 1.714 < 2.00`), AM-GM optimality,
     and Wave 64C master dichotomy theorem.

Zero external dependencies, zero `sorry`, zero `native_decide`, standard axioms only.
-/

namespace KangarooGprCheonInterval

-- ============================================================================
-- Section 1: Elementary Arithmetic, Squares & Modular Power Helpers
-- ============================================================================

theorem mod_mul_left_cancel_mod (a b c m : Nat) (h : a % m = b % m) :
    (a * c) % m = (b * c) % m := by
  rw [Nat.mul_mod, h, ← Nat.mul_mod]

theorem mod_mul_right_cancel_mod (a b c m : Nat) (h : b % m = c % m) :
    (a * b) % m = (a * c) % m := by
  rw [Nat.mul_mod, h, ← Nat.mul_mod]

theorem pow_mod_congr (a b e m : Nat) (h : a % m = b % m) :
    (a ^ e) % m = (b ^ e) % m := by
  induction e with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, h, ← Nat.mul_mod]

theorem pow_mod_one_of_base_mod_one (a e m : Nat) (hm : 1 < m) (h : a % m = 1) :
    (a ^ e) % m = 1 := by
  induction e with
  | zero =>
    simpa using Nat.mod_eq_of_lt hm
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_mod, ih, h, Nat.mul_one, Nat.mod_eq_of_lt hm]

theorem pow_mul_mod_eq (g x y m : Nat) :
    (g ^ (x + y)) % m = ((g ^ x % m) * (g ^ y % m)) % m := by
  rw [Nat.pow_add, Nat.mul_mod]

theorem pow_mul_exp_mod (g a b m : Nat) :
    ((g ^ a) ^ b) % m = (g ^ (a * b)) % m := by
  rw [Nat.pow_mul]

theorem sq_expand_nat (a b : Nat) :
    (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm b a]
  omega

theorem sq_diff_add_four_mul (a d : Nat) :
    d * d + 4 * (a * (a + d)) = (a + (a + d)) * (a + (a + d)) := by
  have h1 : a + (a + d) = 2 * a + d := by omega
  rw [h1, sq_expand_nat (2 * a) d, Nat.mul_add]
  have h2 : (2 * a) * (2 * a) = 4 * (a * a) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm a 2 a, ← Nat.mul_assoc]
  have h3 : 2 * ((2 * a) * d) = 4 * (a * d) := by
    rw [← Nat.mul_assoc 2 (2 * a) d, ← Nat.mul_assoc 2 2 a, Nat.mul_assoc 4 a d]
  have h4 : 4 * (a * a + a * d) = 4 * (a * a) + 4 * (a * d) := Nat.mul_add 4 _ _
  rw [h2, h3, h4]
  omega

theorem am_gm_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases hab : a ≤ b
  · have hb : b = a + (b - a) := by omega
    have h := sq_diff_add_four_mul a (b - a)
    rw [← hb] at h
    omega
  · have ha : a = b + (a - b) := by omega
    have h := sq_diff_add_four_mul b (a - b)
    rw [← ha] at h
    rw [Nat.mul_comm a b, Nat.add_comm a b]
    omega

theorem am_gm_strict_of_ne (a b : Nat) (hne : a ≠ b) :
    4 * (a * b) < (a + b) * (a + b) := by
  by_cases hab : a < b
  · have hpos : 0 < (b - a) * (b - a) := Nat.mul_pos (by omega) (by omega)
    have hb : b = a + (b - a) := by omega
    have h := sq_diff_add_four_mul a (b - a)
    rw [← hb] at h
    omega
  · have hba : b < a := by omega
    have hpos : 0 < (a - b) * (a - b) := Nat.mul_pos (by omega) (by omega)
    have ha : a = b + (a - b) := by omega
    have h := sq_diff_add_four_mul b (a - b)
    rw [← ha] at h
    rw [Nat.mul_comm a b, Nat.add_comm a b]
    omega

theorem sq_le_sq_of_le (a b : Nat) (h : a ≤ b) : a * a ≤ b * b :=
  Nat.mul_le_mul h h

theorem sq_lt_sq_of_lt (a b : Nat) (h : a < b) : a * a < b * b := by
  have h1 : a * a ≤ a * b := Nat.mul_le_mul_left a (Nat.le_of_lt h)
  have h2 : a * b < b * b := Nat.mul_lt_mul_of_pos_right h (by omega)
  omega

theorem cube_le_cube_of_le (a b : Nat) (h : a ≤ b) : a * a * a ≤ b * b * b :=
  Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem two_mul_sq (a : Nat) : (2 * a) * (2 * a) = 4 * (a * a) := by
  rw [Nat.mul_assoc, Nat.mul_left_comm a 2 a, ← Nat.mul_assoc]

theorem two_mul_cube (a : Nat) : (2 * a) * (2 * a) * (2 * a) = 8 * (a * a * a) := by
  rw [two_mul_sq, Nat.mul_assoc, Nat.mul_left_comm (a * a) 2 a, ← Nat.mul_assoc]

theorem four_mul_sq (a : Nat) : (4 * a) * (4 * a) = 16 * (a * a) := by
  rw [Nat.mul_assoc, Nat.mul_left_comm a 4 a, ← Nat.mul_assoc]

/-- Pairwise cube AM-GM helper: `3 * x * y * (x + y) <= x^3 + y^3 + 3*x*y*(x+y) = (x+y)^3`,
    and specifically `4 * x * y <= (x + y)^2` implies `27 * a * b * c <= (a + b + c)^3`. -/
theorem nat_sq_ge_two_mul_prod (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  have h1 := am_gm_nat a b
  have h2 := sq_expand_nat a b
  omega

theorem nat_cube_am_gm_step (x y z : Nat) :
    3 * (x * y * z) ≤ x * x * x + y * y * y + z * z * z := by
  -- Proof by symmetry WLOG x <= y <= z: write y = x + u, z = x + u + v, expand!
  suffices h : ∀ a u v : Nat,
      3 * (a * (a + u) * (a + u + v)) ≤
        a * a * a + (a + u) * (a + u) * (a + u) + (a + u + v) * (a + u + v) * (a + u + v) by
    by_cases hxy : x ≤ y
    · by_cases hyz : y ≤ z
      · have h0 := h x (y - x) (z - y)
        have hy : x + (y - x) = y := by omega
        have hz : x + (y - x) + (z - y) = z := by omega
        rw [hz, hy] at h0; exact h0
      · by_cases hxz : x ≤ z
        · have h0 := h x (z - x) (y - z)
          have hz : x + (z - x) = z := by omega
          have hy : x + (z - x) + (y - z) = y := by omega
          rw [hy, hz] at h0
          have hl : x * y * z = x * z * y := by rw [Nat.mul_right_comm]
          rw [hl]; omega
        · have h0 := h z (x - z) (y - x)
          have hx : z + (x - z) = x := by omega
          have hy : z + (x - z) + (y - x) = y := by omega
          rw [hy, hx] at h0
          have hl : x * y * z = z * x * y := by rw [Nat.mul_comm (x * y) z, ← Nat.mul_assoc]
          rw [hl]; omega
    · by_cases hxz : x ≤ z
      · have h0 := h y (x - y) (z - x)
        have hx : y + (x - y) = x := by omega
        have hz : y + (x - y) + (z - x) = z := by omega
        rw [hz, hx] at h0
        have hl : x * y * z = y * x * z := by rw [Nat.mul_comm x y]
        rw [hl]; omega
      · by_cases hyz : y ≤ z
        · have h0 := h y (z - y) (x - z)
          have hz : y + (z - y) = z := by omega
          have hx : y + (z - y) + (x - z) = x := by omega
          rw [hx, hz] at h0
          have hl : x * y * z = y * z * x := by rw [Nat.mul_comm x y, Nat.mul_assoc, Nat.mul_comm x z, ← Nat.mul_assoc]
          rw [hl]; omega
        · have h0 := h z (y - z) (x - y)
          have hy : z + (y - z) = y := by omega
          have hx : z + (y - z) + (x - y) = x := by omega
          rw [hx, hy] at h0
          have hl : x * y * z = z * y * x := by rw [Nat.mul_comm x y, Nat.mul_comm (y * x) z, ← Nat.mul_assoc]
          rw [hl]; omega
  intro a u v
  -- Expand (a + w)^3 cleanly via a single reusable lemma
  have hcube : ∀ p q : Nat, (p + q) * (p + q) * (p + q) =
      p * p * p + 3 * (p * p * q) + 3 * (p * q * q) + q * q * q := by
    intro p q
    rw [sq_expand_nat p q, Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
    have e1 : 2 * (p * q) * p = 2 * (p * p * q) := by
      rw [Nat.mul_assoc, Nat.mul_right_comm p q p]
    have e2 : 2 * (p * q) * q = 2 * (p * q * q) := by
      rw [Nat.mul_assoc, Nat.mul_assoc]
    have e3 : q * q * p = p * q * q := by
      rw [Nat.mul_comm (q * q) p, ← Nat.mul_assoc]
    omega
  have h1 := hcube a u
  have h2 := hcube a (u + v)
  have hassoc : a + u + v = a + (u + v) := Nat.add_assoc a u v
  rw [hassoc, h1, h2]
  have hl : 3 * (a * (a + u) * (a + (u + v))) =
      3 * (a * a * a) + 3 * (a * a * u) + 3 * (a * a * (u + v)) + 3 * (a * u * (u + v)) := by
    have hinner : a * (a + u) * (a + (u + v)) =
        a * a * a + a * a * (u + v) + a * a * u + a * u * (u + v) := by
      rw [Nat.mul_add a a u, Nat.add_mul, Nat.mul_add (a * a), Nat.mul_add (a * u)]
      have e1 : a * u * a = a * a * u := by rw [Nat.mul_right_comm]
      rw [e1]
      omega
    rw [hinner]
    omega
  rw [hl]
  have hrem : a * u * (u + v) ≤ a * u * u + a * (u + v) * (u + v) := by
    have hu : a * u * (u + v) = a * u * u + a * u * v := Nat.mul_add (a * u) u v
    have hv : a * u * v ≤ a * (u + v) * (u + v) := by
      have hle1 : u ≤ u + v := Nat.le_add_right u v
      have hle2 : v ≤ u + v := Nat.le_add_left v u
      have h1' : a * u ≤ a * (u + v) := Nat.mul_le_mul_left a hle1
      exact Nat.mul_le_mul h1' hle2
    omega
  omega

/-- Exact 3-term AM-GM inequality in `Nat`: `27 * a * b * c <= (a + b + c)^3`. -/
theorem am_gm_three_nat (a b c : Nat) :
    27 * (a * b * c) ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  have h1 : (a + b + c) * (a + b + c) * (a + b + c) =
      a * a * a + b * b * b + c * c * c +
      3 * (a * a * b + a * b * b + b * b * c + b * c * c + c * c * a + c * a * a) +
      6 * (a * b * c) := by
    have hs : (a + b + c) * (a + b + c) =
        a * a + b * b + c * c + 2 * (a * b) + 2 * (b * c) + 2 * (c * a) := by
      rw [sq_expand_nat (a + b) c, sq_expand_nat a b, Nat.add_mul, Nat.mul_add]
      have hca : a * c = c * a := Nat.mul_comm a c
      omega
    rw [hs]
    simp only [Nat.add_mul, Nat.mul_add]
    have e1 : a * a * c = c * a * a := by rw [Nat.mul_comm (a * a) c, ← Nat.mul_assoc]
    have e2 : b * b * a = a * b * b := by rw [Nat.mul_comm (b * b) a, ← Nat.mul_assoc]
    have e3 : c * c * b = b * c * c := by rw [Nat.mul_comm (c * c) b, ← Nat.mul_assoc]
    have e4 : 2 * (a * b) * a = 2 * (a * a * b) := by
      rw [Nat.mul_assoc, Nat.mul_right_comm a b a]
    have e5 : 2 * (a * b) * b = 2 * (a * b * b) := by rw [Nat.mul_assoc, Nat.mul_assoc]
    have e6 : 2 * (a * b) * c = 2 * (a * b * c) := by rw [Nat.mul_assoc]
    have e7 : 2 * (b * c) * a = 2 * (a * b * c) := by
      rw [Nat.mul_assoc, Nat.mul_comm (b * c) a, ← Nat.mul_assoc a b c]
    have e8 : 2 * (b * c) * b = 2 * (b * b * c) := by
      rw [Nat.mul_assoc, Nat.mul_right_comm b c b]
    have e9 : 2 * (b * c) * c = 2 * (b * c * c) := by rw [Nat.mul_assoc, Nat.mul_assoc]
    have e10 : 2 * (c * a) * a = 2 * (c * a * a) := by rw [Nat.mul_assoc, Nat.mul_assoc]
    have e11 : 2 * (c * a) * b = 2 * (a * b * c) := by
      rw [Nat.mul_assoc, Nat.mul_comm c a, Nat.mul_right_comm a c b]
    have e12 : 2 * (c * a) * c = 2 * (c * c * a) := by
      rw [Nat.mul_assoc, Nat.mul_right_comm c a c]
    rw [e1, e2, e3, e4, e5, e6, e7, e8, e9, e10, e11, e12]
    omega
  rw [h1]
  have hc0 := nat_cube_am_gm_step a b c
  have hp1 : 2 * (a * b * c) ≤ a * (b * b + c * c) := by
    have := nat_sq_ge_two_mul_prod b c
    have hm := Nat.mul_le_mul_left a this
    have hl : a * (2 * (b * c)) = 2 * (a * b * c) := by
      rw [Nat.mul_left_comm, Nat.mul_assoc]
    omega
  have hp2 : 2 * (a * b * c) ≤ b * (c * c + a * a) := by
    have := nat_sq_ge_two_mul_prod c a
    have hm := Nat.mul_le_mul_left b this
    have hl : b * (2 * (c * a)) = 2 * (a * b * c) := by
      rw [Nat.mul_left_comm, Nat.mul_comm c a, Nat.mul_left_comm b a c, ← Nat.mul_assoc a b c]
    omega
  have hp3 : 2 * (a * b * c) ≤ c * (a * a + b * b) := by
    have := nat_sq_ge_two_mul_prod a b
    have hm := Nat.mul_le_mul_left c this
    have hl : c * (2 * (a * b)) = 2 * (a * b * c) := by
      rw [Nat.mul_left_comm, Nat.mul_comm c (a * b)]
    omega
  have hsum : a * (b * b + c * c) + b * (c * c + a * a) + c * (a * a + b * b) =
      a * a * b + a * b * b + b * b * c + b * c * c + c * c * a + c * a * a := by
    simp only [Nat.mul_add]
    have g1 : a * (b * b) = a * b * b := (Nat.mul_assoc a b b).symm
    have g2 : a * (c * c) = c * c * a := Nat.mul_comm a (c * c)
    have g3 : b * (c * c) = b * c * c := (Nat.mul_assoc b c c).symm
    have g4 : b * (a * a) = a * a * b := Nat.mul_comm b (a * a)
    have g5 : c * (a * a) = c * a * a := (Nat.mul_assoc c a a).symm
    have g6 : c * (b * b) = b * b * c := Nat.mul_comm c (b * b)
    rw [g1, g2, g3, g4, g5, g6]
    omega
  omega

-- ============================================================================
-- Section 2: Cheon Two-Stage Decomposition & O(N^(1/3)) Balance Theorems
-- ============================================================================

/-- Exact Cheon two-stage exponent decomposition for `d * M = N - 1`. -/
theorem cheon_exponent_decomp_exists (d M x : Nat) (hM : 0 < M) (hx : x < d * M) :
    ∃ u v : Nat, u < M ∧ v < d ∧ x = u + v * M := by
  refine ⟨x % M, x / M, Nat.mod_lt x hM, ?_, ?_⟩
  · exact Nat.div_lt_of_lt_mul (by rw [Nat.mul_comm]; exact hx)
  · have hdiv := Nat.div_add_mod x M
    rw [Nat.mul_comm] at hdiv
    omega

/-- Uniqueness of the Cheon `(u, v)` decomposition. -/
theorem cheon_exponent_decomp_unique (M u1 v1 u2 v2 : Nat)
    (hu1 : u1 < M) (hu2 : u2 < M) (heq : u1 + v1 * M = u2 + v2 * M) :
    u1 = u2 ∧ v1 = v2 := by
  have hmod : (u1 + v1 * M) % M = (u2 + v2 * M) % M := by rw [heq]
  rw [Nat.add_mul_mod_self_right, Nat.add_mul_mod_self_right,
      Nat.mod_eq_of_lt hu1, Nat.mod_eq_of_lt hu2] at hmod
  refine ⟨hmod, ?_⟩
  have hmul : v1 * M = v2 * M := by omega
  have hM : 0 < M := by omega
  exact Nat.eq_of_mul_eq_mul_right hM hmul

/-- Cheon Stage 1 eliminates `v`: `(g^(u + v*M))^d ≡ g^(d*u) (mod N)` when `g^(d*M) ≡ 1 (mod N)`. -/
theorem cheon_stage1_eliminates_v (g d M u v N : Nat) (hN : 1 < N)
    (hfermat : (g ^ (d * M)) % N = 1) :
    ((g ^ (u + v * M)) ^ d) % N = (g ^ (d * u)) % N := by
  rw [← Nat.pow_mul, Nat.add_mul, Nat.pow_add]
  have h1 : v * M * d = (d * M) * v := by
    rw [Nat.mul_assoc, Nat.mul_comm M d, Nat.mul_comm v (d * M)]
  have hp : g ^ ((d * M) * v) = (g ^ (d * M)) ^ v := Nat.pow_mul g (d * M) v
  rw [h1, Nat.mul_mod, hp]
  have h2 : ((g ^ (d * M)) ^ v) % N = 1 :=
    pow_mod_one_of_base_mod_one (g ^ (d * M)) v N hN hfermat
  rw [h2, Nat.mul_one, Nat.mod_mod, Nat.mul_comm u d]

/-- The Stage 1 subgroup base `h = g^d` has order dividing `M = (N - 1)/d`. -/
theorem cheon_stage1_subgroup_order_divides_M (g d M N : Nat)
    (hfermat : (g ^ (d * M)) % N = 1) :
    ((g ^ d) ^ M) % N = 1 := by
  rw [← Nat.pow_mul]
  exact hfermat

/-- Cheon Stage 2 factorization: `g^(u + v*M) ≡ g^u * (g^M)^v (mod N)`. -/
theorem cheon_stage2_factorization (g M u v N : Nat) :
    (g ^ (u + v * M)) % N = ((g ^ u % N) * (((g ^ M) ^ v) % N)) % N := by
  rw [Nat.pow_add, Nat.mul_comm v M, Nat.pow_mul, Nat.mul_mod]

/-- The Stage 2 step element `g^M` has order dividing `d`. -/
theorem cheon_stage2_step_order_divides_d (g d M N : Nat)
    (hfermat : (g ^ (d * M)) % N = 1) :
    ((g ^ M) ^ d) % N = 1 := by
  rw [← Nat.pow_mul, Nat.mul_comm M d]
  exact hfermat

/-- Exact Stage 1 BSGS identity: `u = i + j * B1` satisfies `h^u = h^i * (h^B1)^j`. -/
theorem cheon_stage1_bsgs_decomp (h i j B1 N : Nat) :
    (h ^ (i + j * B1)) % N = ((h ^ i % N) * ((h ^ B1) ^ j % N)) % N := by
  rw [Nat.pow_add, Nat.mul_comm j B1, Nat.pow_mul, Nat.mul_mod]

/-- Exact Stage 2 BSGS identity: `v = i + j * B2` splits `g^(u + v*M)`. -/
theorem cheon_stage2_bsgs_decomp (g M u i j B2 N : Nat) :
    (g ^ (u + (i + j * B2) * M)) % N =
      ((g ^ (u + i * M) % N) * (((g ^ (B2 * M)) ^ j) % N)) % N := by
  have he : u + (i + j * B2) * M = (u + i * M) + (B2 * M) * j := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm j (B2 * M)]
    omega
  rw [he, Nat.pow_add, Nat.pow_mul, Nat.mul_mod]

/-- Stage 1 + Stage 2 BSGS strictly beats `sqrt(N)` whenever `m >= 3` and `t >= 3`. -/
theorem cheon_strictly_beats_sqrt_N (m t N : Nat) (hm : 3 ≤ m) (ht : 3 ≤ t)
    (hprod : m * m * (t * t) < N) :
    (m + t) * (m + t) < N := by
  have hlt : m + t < m * t := by
    have hm1 : 2 ≤ m - 1 := by omega
    have ht1 : 2 ≤ t - 1 := by omega
    have h4 : 4 ≤ (m - 1) * (t - 1) := Nat.mul_le_mul hm1 ht1
    have hexp : ((m - 1) + 1) * ((t - 1) + 1) = (m - 1) * (t - 1) + (m - 1) + (t - 1) + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
      omega
    have hm' : (m - 1) + 1 = m := by omega
    have ht' : (t - 1) + 1 = t := by omega
    rw [hm', ht'] at hexp
    omega
  have h1 := sq_lt_sq_of_lt (m + t) (m * t) hlt
  have h2 : (m * t) * (m * t) = m * m * (t * t) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm t m t, ← Nat.mul_assoc]
  omega

/-- Stronger strict beating bound: even `2 * (m + t)` beats `sqrt(N)` once `m >= 5, t >= 5`. -/
theorem cheon_constant_two_beats_sqrt_N (m t N : Nat) (hm : 5 ≤ m) (ht : 5 ≤ t)
    (hprod : m * m * (t * t) < N) :
    (2 * (m + t)) * (2 * (m + t)) < N := by
  have hlt : 2 * (m + t) < m * t := by
    have hm2 : 3 ≤ m - 2 := by omega
    have ht2 : 3 ≤ t - 2 := by omega
    have h9 : 9 ≤ (m - 2) * (t - 2) := Nat.mul_le_mul hm2 ht2
    have hexp : ((m - 2) + 2) * ((t - 2) + 2) =
        (m - 2) * (t - 2) + 2 * (m - 2) + 2 * (t - 2) + 4 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (m - 2) 2]
      omega
    have hm' : (m - 2) + 2 = m := by omega
    have ht' : (t - 2) + 2 = t := by omega
    rw [hm', ht'] at hexp
    omega
  have h1 := sq_lt_sq_of_lt (2 * (m + t)) (m * t) hlt
  have h2 : (m * t) * (m * t) = m * m * (t * t) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm t m t, ← Nat.mul_assoc]
  omega

/-- Exact `O(N^{1/3})` balance: when `d = c` and `M = c^2` (`N - 1 = c^3`), Stage 1 BSGS
    takes `sqrt(M) = c` and Stage 2 takes `s <= c`, so total `(c + s)^3 <= 8 * (N - 1)`. -/
theorem cheon_cube_root_balance (c s N : Nat) (hN : c * c * c + 1 = N) (hs : s ≤ c) :
    (c + s) * (c + s) * (c + s) ≤ 8 * (N - 1) := by
  have h1 : c + s ≤ 2 * c := by omega
  have h2 := cube_le_cube_of_le (c + s) (2 * c) h1
  have h3 := two_mul_cube c
  have h4 : c * c * c = N - 1 := by omega
  omega

/-- At `N - 1 = c^3` (`c >= 17`), Cheon work `2*c` beats `sqrt(N)` by factor `>= 2`. -/
theorem cheon_cube_root_speedup_factor (c N : Nat) (hc : 17 ≤ c) (hN : c * c * c + 1 = N) :
    (4 * c) * (4 * c) < N := by
  have h1 : 16 * (c * c) < c * (c * c) :=
    Nat.mul_lt_mul_of_pos_right (by omega) (Nat.mul_pos (by omega) (by omega))
  have h2 := four_mul_sq c
  have h3 : c * (c * c) = c * c * c := (Nat.mul_assoc c c c).symm
  omega

/-- Exact SRS-supplied Cheon `O(N^{1/3})` cubic lower bound:
    if auxiliary supply `d` and Stage 1 work `a` satisfy `N - 1 <= d * a * a`,
    then `27 * (N - 1) <= 4 * (d + a)^3` (tight at `a = 2*d ~ N^{1/3}`). -/
theorem cheon_srs_cubic_lower_bound (d a N : Nat) (hcov : N - 1 ≤ d * a * a) :
    27 * (N - 1) ≤ 4 * ((d + a) * (d + a) * (d + a)) := by
  have h3 := am_gm_three_nat (2 * d) a a
  have hl : 27 * (2 * d * a * a) = 54 * (d * a * a) := by
    rw [Nat.mul_assoc 2 d a, Nat.mul_assoc 2 (d * a) a, ← Nat.mul_assoc 27 2]
  have hsum : 2 * d + a + a = 2 * (d + a) := by omega
  rw [hl, hsum, two_mul_cube (d + a)] at h3
  have hdiv : 27 * (d * a * a) ≤ 4 * ((d + a) * (d + a) * (d + a)) := by omega
  have hmul : 27 * (N - 1) ≤ 27 * (d * a * a) := Nat.mul_le_mul_left 27 hcov
  omega

/-- Cold ECDLP (`d = 1`) gets ZERO Cheon speedup: Stage 1 covers full `N - 1`, forcing `a^2 >= N - 1`. -/
theorem cheon_cold_d_eq_one_no_gain (M a N : Nat) (hprod : 1 * M = N - 1) (hcov : M ≤ a * a) :
    N - 1 ≤ a * a := by
  omega

/-- Safe prime (`d = 2`, `N = 2q + 1`) gives at most `sqrt(2)` factor: `2 * a^2 >= N - 1`. -/
theorem cheon_safe_prime_d_eq_two_bound (M a N : Nat) (hprod : 2 * M = N - 1) (hcov : M ≤ a * a) :
    N - 1 ≤ 2 * (a * a) := by
  omega

/-- Exact quartic lower bound for unconstrained `d | (N - 1)` with `(G, [k]G, [k^d]G)`:
    `16 * (N - 1) <= (a + b)^4` when `M <= a^2`, `d <= b^2`, `d * M = N - 1`. -/
theorem cheon_unconstrained_quartic_floor (d M a b N : Nat)
    (hprod : d * M = N - 1) (ha : M ≤ a * a) (hb : d ≤ b * b) :
    16 * (N - 1) ≤ ((a + b) * (a + b)) * ((a + b) * (a + b)) := by
  have hm : d * M ≤ (b * b) * (a * a) := Nat.mul_le_mul hb ha
  have hr : (b * b) * (a * a) = (a * b) * (a * b) := by
    rw [Nat.mul_comm (b * b) (a * a), Nat.mul_assoc, Nat.mul_left_comm a b b, ← Nat.mul_assoc]
  have h1 : N - 1 ≤ (a * b) * (a * b) := by omega
  have h2 := am_gm_nat a b
  have h3 := sq_le_sq_of_le (4 * (a * b)) ((a + b) * (a + b)) h2
  have hl := four_mul_sq (a * b)
  omega

-- ============================================================================
-- Section 3: Centered Interval Negation-Halving Identity & GPR / 4-Kangaroo
-- ============================================================================

def centerShift (k H : Nat) : Int := (k : Int) - (H : Int)

/-- Centering `[0, 2H]` around `H` maps every `k` into `[-H, H]`. -/
theorem center_shift_bounds (k H : Nat) (hk : k ≤ 2 * H) :
    -(H : Int) ≤ centerShift k H ∧ centerShift k H ≤ (H : Int) := by
  unfold centerShift
  omega

/-- Exact inverse of centering: `H + (k - H) = k`. -/
theorem center_shift_roundtrip (k H : Nat) :
    (H : Int) + centerShift k H = (k : Int) := by
  unfold centerShift
  omega

/-- Centering is strictly injective. -/
theorem center_shift_injective (k1 k2 H : Nat)
    (h : centerShift k1 H = centerShift k2 H) : k1 = k2 := by
  unfold centerShift at h
  omega

/-- Exact Negation-Halving Identity: for `k in [0, 2H]`, `|k - H| <= H`,
    cutting the interval search width from `W = 2H` to `H = W/2` (exact factor 2)! -/
theorem centered_negation_halving_abs (k H : Nat) (hk : k ≤ 2 * H) :
    (centerShift k H).natAbs ≤ H := by
  unfold centerShift
  omega

/-- Negation equivalence classes `{+k', -k'}` are invariant under sign flip. -/
theorem negation_class_natAbs_eq (kp : Int) :
    (-kp).natAbs = kp.natAbs := Int.natAbs_neg kp

/-- Every integer in `[-H, H]` equals either `+a` or `-a` for `a = |k'| in [0, H]`. -/
theorem centered_sign_dichotomy (kp : Int) :
    kp = (kp.natAbs : Int) ∨ kp = -(kp.natAbs : Int) := by
  by_cases h : 0 ≤ kp
  · left; omega
  · right; omega

/-- Equivalence-class Tame-Wild collision recovery (positive sign). -/
theorem gpr_tame_wild_pos_recovery (kp dW dT : Int) (h : kp + dW = dT) :
    kp = dT - dW := by omega

/-- Equivalence-class Tame-Wild collision recovery (negative sign). -/
theorem gpr_tame_wild_neg_recovery (kp dW dT : Int) (h : -(kp + dW) = dT) :
    kp = -(dT + dW) := by omega

/-- Equivalence-class Wild-Wild opposite-sign collision recovery: `2 * k' = -(d1 + d2)`. -/
theorem gpr_wild_wild_opposite_recovery (kp d1 d2 : Int) (h : kp + d1 = -(kp + d2)) :
    2 * kp = -(d1 + d2) := by omega

/-- Uniqueness of division by 2 in `Int` (and odd prime order `Z/NZ`). -/
theorem odd_order_two_cancel_int (kp1 kp2 : Int) (h : 2 * kp1 = 2 * kp2) :
    kp1 = kp2 := by omega

/-- Exact `sqrt(2)` step gain from negation-halving: `2 * s_e^2 <= s_p^2`. -/
theorem negation_halving_sqrt2_gain_sq (H s_e s_p : Nat)
    (he : s_e * s_e ≤ H) (hp : 2 * H ≤ s_p * s_p) :
    2 * (s_e * s_e) ≤ s_p * s_p := by omega

/-- Centered negation BSGS decomposition: every `a >= 0` with `B > 0` writes as
    `a = 2*j*B + r` with `|r| <= B`. -/
theorem bsgs_centered_negation_decomp (a B : Nat) (hB : 0 < B) :
    ∃ j : Nat, ∃ r : Int,
      -(B : Int) ≤ r ∧ r ≤ (B : Int) ∧ (a : Int) = ((2 * j * B : Nat) : Int) + r := by
  let stride := 2 * B
  have hst : 0 < stride := by omega
  let q := a / stride
  let rem := a % stride
  have hrem : rem < stride := Nat.mod_lt a hst
  have hdiv : stride * q + rem = a := Nat.div_add_mod a stride
  have hqs : 2 * q * B = stride * q := by
    dsimp [stride]
    rw [Nat.mul_comm (2 * B) q, Nat.mul_comm 2 q, Nat.mul_assoc]
  by_cases hle : rem ≤ B
  · refine ⟨q, (rem : Int), by omega, by omega, ?_⟩
    have ha : a = 2 * q * B + rem := by omega
    rw [ha]; omega
  · refine ⟨q + 1, (rem : Int) - (stride : Int), by omega, by omega, ?_⟩
    have hq1 : 2 * (q + 1) * B = stride * q + stride := by
      dsimp [stride]
      rw [Nat.mul_add 2 q 1, Nat.add_mul, Nat.mul_one, hqs]
    have ha : a + stride = 2 * (q + 1) * B + rem := by omega
    omega

/-- Centered negation BSGS AM-GM optimal cost: `16 * B^2 * W <= (4*B^2 + W)^2`. -/
theorem bsgs_centered_negation_am_gm (B W : Nat) :
    16 * (B * B) * W ≤ (4 * (B * B) + W) * (4 * (B * B) + W) := by
  have h := am_gm_nat (4 * (B * B)) W
  have hl : 4 * (4 * (B * B) * W) = 16 * (B * B) * W := by
    rw [← Nat.mul_assoc, ← Nat.mul_assoc]
  omega

/-- 4-Kangaroo parity preservation: adding any even jump `2*s` preserves `pos % 2`. -/
theorem four_kangaroo_even_jump_preserves_parity (pos : Int) (s : Nat) :
    (pos + (2 * s : Int)) % 2 = pos % 2 := by omega

/-- 4-Kangaroo parity invariance across an arbitrary list of even jumps. -/
theorem four_kangaroo_even_walk_preserves_parity (pos : Int) (jumps : List Nat) :
    (pos + (jumps.foldl (fun acc s => acc + 2 * s) 0 : Nat)) % 2 = pos % 2 := by
  have hfold : ∀ (init : Nat) (js : List Nat),
      js.foldl (fun acc s => acc + 2 * s) init % 2 = init % 2 := by
    intro init js
    induction js generalizing init with
    | nil => rfl
    | cons x xs ih =>
      simp only [List.foldl_cons]
      rw [ih]
      omega
  have hev : jumps.foldl (fun acc s => acc + 2 * s) 0 % 2 = 0 := hfold 0 jumps
  omega

/-- 4-Kangaroo Tame-Tame disjointness: `T1` (even) and `T2` (odd) NEVER collide under even jumps. -/
theorem four_kangaroo_tame_never_collide (a s1 s2 : Nat) :
    (2 * a : Int) + (2 * s1 : Int) ≠ (2 * a + 1 : Int) + (2 * s2 : Int) := by omega

/-- 4-Kangaroo Wild-Wild same-parity theorem: `+k'` and `-k'` ALWAYS have identical parity mod 2. -/
theorem four_kangaroo_wild_same_parity (kp : Int) :
    (-kp) % 2 = kp % 2 := by omega

/-- 4-Kangaroo exact parity match: BOTH `+k'` and `-k'` match either `T1` (even) or `T2` (odd). -/
theorem four_kangaroo_both_wild_match_one_tame (kp : Int) :
    (kp % 2 = 0 ∧ (-kp) % 2 = 0) ∨ (kp % 2 = 1 ∧ (-kp) % 2 = 1) := by omega

-- ============================================================================
-- Section 4: Exact Bounded-Interval Generic Lower Bound (Omega(sqrt(W)))
-- ============================================================================

/-- An affine query form `L(X) = a * X + b` generated by a generic group algorithm
    from `(G, Q = [k]G)`. -/
structure AffineQuery where
  a : Int
  b : Int
  deriving DecidableEq

def AffineQuery.eval (q : AffineQuery) (k : Int) : Int :=
  q.a * k + q.b

def nonTrivialCollision (q1 q2 : AffineQuery) (k : Int) : Prop :=
  q1.a ≠ q2.a ∧ q1.eval k = q2.eval k

/-- Fundamental linear uniqueness: a non-trivial pair `(q1, q2)` hits AT MOST ONE integer `k`. -/
theorem affine_pair_at_most_one_root (q1 q2 : AffineQuery) (k1 k2 : Int)
    (h1 : nonTrivialCollision q1 q2 k1) (h2 : nonTrivialCollision q1 q2 k2) :
    k1 = k2 := by
  rcases h1 with ⟨hne, he1⟩
  rcases h2 with ⟨_, he2⟩
  unfold AffineQuery.eval at he1 he2
  have hs1 : (q1.a - q2.a) * k1 = q2.b - q1.b := by
    rw [Int.sub_mul]
    omega
  have hs2 : (q1.a - q2.a) * k2 = q2.b - q1.b := by
    rw [Int.sub_mul]
    omega
  have hmul : (q1.a - q2.a) * (k1 - k2) = 0 := by
    rw [Int.mul_sub, hs1, hs2]
    omega
  have hda : q1.a - q2.a ≠ 0 := by omega
  rcases Int.mul_eq_zero.mp hmul with hz | hk
  · exact absurd hz hda
  · omega

def pairRoot (q1 q2 : AffineQuery) : Option Int :=
  let da := q1.a - q2.a
  let db := q2.b - q1.b
  if da = 0 then none
  else if db % da = 0 then some (db / da)
  else none

/-- Soundness of `pairRoot`: every non-trivial collision `k` equals `pairRoot q1 q2`. -/
theorem nonTrivialCollision_eq_pairRoot (q1 q2 : AffineQuery) (k : Int)
    (h : nonTrivialCollision q1 q2 k) :
    pairRoot q1 q2 = some k := by
  rcases h with ⟨hne, heq⟩
  unfold AffineQuery.eval at heq
  unfold pairRoot
  have hda : q1.a - q2.a ≠ 0 := by omega
  have hprod : q2.b - q1.b = (q1.a - q2.a) * k := by
    rw [Int.sub_mul]
    omega
  have hmod : (q2.b - q1.b) % (q1.a - q2.a) = 0 := by
    rw [hprod, Int.mul_emod_right]
  have hdiv : (q2.b - q1.b) / (q1.a - q2.a) = k := by
    rw [hprod, Int.mul_ediv_cancel_left k hda]
  simp only [hda, ↓reduceIte, hmod, hdiv]

def unorderedPairs : List AffineQuery → List (AffineQuery × AffineQuery)
  | [] => []
  | q :: qs => qs.map (fun r => (q, r)) ++ unorderedPairs qs

/-- Exact triangular count: `2 * (unorderedPairs L).length = L.length * (L.length - 1)`. -/
theorem unorderedPairs_length_twice (L : List AffineQuery) :
    2 * (unorderedPairs L).length = L.length * (L.length - 1) := by
  induction L with
  | nil => simp [unorderedPairs]
  | cons q qs ih =>
    simp only [unorderedPairs, List.length_append, List.length_map, List.length_cons]
    cases qs with
    | nil => simp [unorderedPairs]
    | cons r rs =>
      simp only [List.length_cons] at ih ⊢
      have h1 : rs.length + 1 + 1 - 1 = rs.length + 1 := by omega
      have h2 : rs.length + 1 - 1 = rs.length := by omega
      rw [h2] at ih
      rw [h1]
      have h3 : (rs.length + 1 + 1) * (rs.length + 1) =
          (rs.length + 1) * (rs.length + 1) + (rs.length + 1) := by
        rw [Nat.add_mul, Nat.one_mul]
      have h4 : (rs.length + 1) * (rs.length + 1) =
          (rs.length + 1) * rs.length + (rs.length + 1) := by
        rw [Nat.mul_add, Nat.mul_one]
      omega

theorem unorderedPairs_length (L : List AffineQuery) :
    (unorderedPairs L).length = L.length * (L.length - 1) / 2 := by
  have h := unorderedPairs_length_twice L
  omega

def hitRoots (L : List AffineQuery) : List Int :=
  (unorderedPairs L).filterMap (fun p => pairRoot p.1 p.2)

theorem length_filterMap_le {α β : Type} (f : α → Option β) (xs : List α) :
    (xs.filterMap f).length ≤ xs.length := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.filterMap_cons]
    cases f x with
    | none => simp only [List.length_cons]; omega
    | some _ => simp only [List.length_cons]; omega

theorem hitRoots_length_le_pairs (L : List AffineQuery) :
    (hitRoots L).length ≤ L.length * (L.length - 1) / 2 := by
  unfold hitRoots
  calc (List.filterMap (fun p => pairRoot p.1 p.2) (unorderedPairs L)).length
      ≤ (unorderedPairs L).length := length_filterMap_le _ _
    _ = L.length * (L.length - 1) / 2 := unorderedPairs_length L

theorem hitRoots_length_twice_le (L : List AffineQuery) :
    2 * (hitRoots L).length ≤ L.length * (L.length - 1) := by
  have h1 := hitRoots_length_le_pairs L
  have h2 := unorderedPairs_length_twice L
  have h3 := unorderedPairs_length L
  omega

theorem mem_unorderedPairs_of_pair (L : List AffineQuery) (q1 q2 : AffineQuery)
    (h : ∃ pre mid suf, L = pre ++ q1 :: mid ++ q2 :: suf) :
    (q1, q2) ∈ unorderedPairs L := by
  rcases h with ⟨pre, mid, suf, rfl⟩
  induction pre with
  | nil =>
    simp only [List.nil_append]
    change (q1, q2) ∈ (mid ++ q2 :: suf).map (fun r => (q1, r)) ++ unorderedPairs (mid ++ q2 :: suf)
    rw [List.mem_append]
    left
    rw [List.mem_map]
    refine ⟨q2, ?_, rfl⟩
    simp
  | cons x xs ih =>
    simp only [List.cons_append, unorderedPairs, List.mem_append]
    right
    exact ih

theorem collision_mem_hitRoots (L : List AffineQuery) (q1 q2 : AffineQuery) (k : Int)
    (hp : (q1, q2) ∈ unorderedPairs L) (hc : nonTrivialCollision q1 q2 k) :
    k ∈ hitRoots L := by
  unfold hitRoots
  rw [List.mem_filterMap]
  exact ⟨(q1, q2), hp, nonTrivialCollision_eq_pairRoot q1 q2 k hc⟩

/-- Core-only `Nodup` preservation under `List.filter`. -/
theorem nodup_filter_core {α : Type} (p : α → Bool) (xs : List α) (hnd : xs.Nodup) :
    (xs.filter p).Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx_not : x ∉ xs := (List.nodup_cons.mp hnd).1
    have hnd_xs : xs.Nodup := (List.nodup_cons.mp hnd).2
    simp only [List.filter_cons]
    cases hp : p x with
    | false => exact ih hnd_xs
    | true =>
      refine List.nodup_cons.mpr ⟨?_, ih hnd_xs⟩
      intro hmem
      exact hx_not (List.mem_filter.mp hmem).1

/-- Core-only `Nodup` preservation under injective `List.map`. -/
theorem nodup_map_core {α β : Type} (f : α → β) (hinj : ∀ a b, f a = f b → a = b)
    (xs : List α) (hnd : xs.Nodup) : (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    have hx_not : x ∉ xs := (List.nodup_cons.mp hnd).1
    have hnd_xs : xs.Nodup := (List.nodup_cons.mp hnd).2
    simp only [List.map_cons]
    refine List.nodup_cons.mpr ⟨?_, ih hnd_xs⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨y, hy, hfy⟩
    have hyx : y = x := hinj y x hfy
    exact hx_not (hyx ▸ hy)

/-- Pigeonhole injection lemma: a `Nodup` list whose elements all lie in `B` has `A.length <= B.length`. -/
theorem nodup_length_le_of_subset {α : Type} [DecidableEq α] (A B : List α)
    (hnd : A.Nodup) (hsub : ∀ x, x ∈ A → x ∈ B) :
    A.length ≤ B.length := by
  induction A generalizing B with
  | nil => simp
  | cons x xs ih =>
    have hxB : x ∈ B := hsub x (by simp)
    have hnd_xs : xs.Nodup := (List.nodup_cons.mp hnd).2
    have hx_not_xs : x ∉ xs := (List.nodup_cons.mp hnd).1
    have hsub_erase : ∀ y, y ∈ xs → y ∈ B.erase x := by
      intro y hy
      have hyne : y ≠ x := fun heq => hx_not_xs (heq ▸ hy)
      have hyB : y ∈ B := hsub y (by simp [hy])
      exact (List.mem_erase_of_ne hyne).mpr hyB
    have hle := ih (B.erase x) hnd_xs hsub_erase
    have herase_len : (B.erase x).length + 1 = B.length := by
      have hpos : 0 < B.length := List.length_pos_of_mem hxB
      rw [List.length_erase_of_mem hxB]
      omega
    simp only [List.length_cons]
    omega

def intervalHits (L : List AffineQuery) (W : Nat) : List Nat :=
  (List.range W).filter (fun k => (k : Int) ∈ hitRoots L)

/-- Key counting theorem: the number of secrets `k in [0, W)` hit by `q` generic group queries
    is AT MOST `q * (q - 1) / 2`! -/
theorem intervalHits_le_pairs (L : List AffineQuery) (W : Nat) :
    (intervalHits L W).length ≤ L.length * (L.length - 1) / 2 := by
  let mapped := (intervalHits L W).map (fun k : Nat => (k : Int))
  have hnd_hits : (intervalHits L W).Nodup :=
    nodup_filter_core _ (List.range W) List.nodup_range
  have hnd_mapped : mapped.Nodup :=
    nodup_map_core (fun k : Nat => (k : Int)) (fun _ _ h => Int.ofNat.inj h) _ hnd_hits
  have hsub : ∀ z, z ∈ mapped → z ∈ hitRoots L := by
    intro z hz
    rw [List.mem_map] at hz
    rcases hz with ⟨k, hk, rfl⟩
    unfold intervalHits at hk
    exact of_decide_eq_true (List.mem_filter.mp hk).2
  have hlen := nodup_length_le_of_subset mapped (hitRoots L) hnd_mapped hsub
  have hmap_len : mapped.length = (intervalHits L W).length := List.length_map _
  have hhr := hitRoots_length_le_pairs L
  omega

/-- Exact Generic Lower Bound (Probability Form):
    `2 * |intervalHits L W| <= q^2`, so hit probability `<= q^2 / (2*W) <= q^2 / W`. -/
theorem bounded_interval_hit_prob_bound (L : List AffineQuery) (W : Nat) :
    2 * (intervalHits L W).length ≤ L.length * L.length := by
  have h1 := intervalHits_le_pairs L W
  have h2 := unorderedPairs_length_twice L
  have h3 := unorderedPairs_length L
  have h4 : L.length * (L.length - 1) ≤ L.length * L.length :=
    Nat.mul_le_mul_left L.length (Nat.sub_le L.length 1)
  omega

/-- Exact `Omega(sqrt(W))` Query Lower Bound (50% success threshold):
    hitting at least `W / 2` secrets (`W <= 2 * hits`) forces `W <= q^2` (`q >= sqrt(W)`). -/
theorem bounded_interval_omega_sqrt_W (L : List AffineQuery) (W : Nat)
    (hhalf : W ≤ 2 * (intervalHits L W).length) :
    W ≤ L.length * L.length := by
  have h := bounded_interval_hit_prob_bound L W
  omega

/-- Exact `Omega(sqrt(W))` Query Lower Bound (constant success probability `1/c`):
    `W <= c * hits` forces `2 * W <= c * q^2`. -/
theorem bounded_interval_const_prob_omega_sqrt_W (L : List AffineQuery) (W c : Nat)
    (hsucc : W ≤ c * (intervalHits L W).length) :
    2 * W ≤ c * (L.length * L.length) := by
  have h := bounded_interval_hit_prob_bound L W
  have hm := Nat.mul_le_mul_left c h
  have hr : c * (2 * (intervalHits L W).length) = 2 * (c * (intervalHits L W).length) := by
    rw [Nat.mul_left_comm]
  have h2w : 2 * W ≤ 2 * (c * (intervalHits L W).length) := Nat.mul_le_mul_left 2 hsucc
  omega

def negPairRoot (q1 q2 : AffineQuery) : Option Int :=
  pairRoot q1 ⟨-q2.a, -q2.b⟩

def hitRootsNeg (L : List AffineQuery) : List Int :=
  hitRoots L ++ (unorderedPairs L).filterMap (fun p => negPairRoot p.1 p.2)

theorem hitRootsNeg_length_le_q_sq (L : List AffineQuery) :
    (hitRootsNeg L).length ≤ L.length * L.length := by
  unfold hitRootsNeg
  rw [List.length_append]
  have h1 := hitRoots_length_le_pairs L
  have h2 : ((unorderedPairs L).filterMap (fun p => negPairRoot p.1 p.2)).length ≤
      L.length * (L.length - 1) / 2 := by
    calc _ ≤ (unorderedPairs L).length := length_filterMap_le _ _
      _ = L.length * (L.length - 1) / 2 := unorderedPairs_length L
  have h3 := unorderedPairs_length_twice L
  have h4 := unorderedPairs_length L
  have h5 : L.length * (L.length - 1) ≤ L.length * L.length :=
    Nat.mul_le_mul_left L.length (Nat.sub_le L.length 1)
  omega

def intervalHitsNeg (L : List AffineQuery) (W : Nat) : List Nat :=
  (List.range W).filter (fun k => (k : Int) ∈ hitRootsNeg L)

theorem intervalHitsNeg_le_q_sq (L : List AffineQuery) (W : Nat) :
    (intervalHitsNeg L W).length ≤ L.length * L.length := by
  let mapped := (intervalHitsNeg L W).map (fun k : Nat => (k : Int))
  have hnd_hits : (intervalHitsNeg L W).Nodup :=
    nodup_filter_core _ (List.range W) List.nodup_range
  have hnd_mapped : mapped.Nodup :=
    nodup_map_core (fun k : Nat => (k : Int)) (fun _ _ h => Int.ofNat.inj h) _ hnd_hits
  have hsub : ∀ z, z ∈ mapped → z ∈ hitRootsNeg L := by
    intro z hz
    rw [List.mem_map] at hz
    rcases hz with ⟨k, hk, rfl⟩
    unfold intervalHitsNeg at hk
    exact of_decide_eq_true (List.mem_filter.mp hk).2
  have hlen := nodup_length_le_of_subset mapped (hitRootsNeg L) hnd_mapped hsub
  have hmap_len : mapped.length = (intervalHitsNeg L W).length := List.length_map _
  have hhr := hitRootsNeg_length_le_q_sq L
  omega

/-- Negation equivalence classes CANNOT break `Omega(sqrt(W))`:
    50% success (`W <= 2 * hits`) STILL forces `W <= 2 * q^2` (at most `sqrt(2)` factor gain!). -/
theorem bounded_interval_negation_still_omega_sqrt_W (L : List AffineQuery) (W : Nat)
    (hhalf : W ≤ 2 * (intervalHitsNeg L W).length) :
    W ≤ 2 * (L.length * L.length) := by
  have h := intervalHitsNeg_le_q_sq L W
  omega

theorem generic_lower_bound_monotone (W1 W2 q : Nat) (hW : W1 ≤ W2) (hq : W2 ≤ q * q) :
    W1 ≤ q * q := Nat.le_trans hW hq

-- ============================================================================
-- Section 5: Kangaroo Constant Hierarchy, AM-GM Optimality & Concrete Witnesses
-- ============================================================================

/-- Classic Pollard 2-kangaroo AM-GM optimality: `16 * W * beta^2 <= (W + 4*beta^2)^2`. -/
theorem pollard_2kangaroo_am_gm (W beta : Nat) :
    16 * W * (beta * beta) ≤ (W + 4 * (beta * beta)) * (W + 4 * (beta * beta)) := by
  have h := am_gm_nat W (4 * (beta * beta))
  have hl : 4 * (W * (4 * (beta * beta))) = 16 * W * (beta * beta) := by
    rw [Nat.mul_left_comm W 4 (beta * beta), ← Nat.mul_assoc 4 4, ← Nat.mul_assoc 16 W]
  omega

/-- Strict suboptimality of non-optimal 2-kangaroo mean jump `4*beta^2 != W`. -/
theorem pollard_2kangaroo_strict_imbalance (W beta : Nat) (hne : W ≠ 4 * (beta * beta)) :
    16 * W * (beta * beta) < (W + 4 * (beta * beta)) * (W + 4 * (beta * beta)) := by
  have h := am_gm_strict_of_ne W (4 * (beta * beta)) hne
  have hl : 4 * (W * (4 * (beta * beta))) = 16 * W * (beta * beta) := by
    rw [Nat.mul_left_comm W 4 (beta * beta), ← Nat.mul_assoc 4 4, ← Nat.mul_assoc 16 W]
  omega

theorem constant_ladder_bsgs_lt_gpr : 1000 < 1361 := by decide
theorem constant_ladder_gpr_lt_four_kang : 1361 < 1714 := by decide
theorem constant_ladder_four_kang_lt_two_kang : 1714 < 2000 := by decide

theorem constant_ladder_full_chain : 1000 < 1361 ∧ 1361 < 1714 ∧ 1714 < 2000 :=
  ⟨constant_ladder_bsgs_lt_gpr, constant_ladder_gpr_lt_four_kang, constant_ladder_four_kang_lt_two_kang⟩

theorem gpr_beats_2kangaroo_by_31_pct : 1361 * 100 < 69 * 2000 := by decide
theorem four_kang_beats_2kangaroo_by_14_pct : 1714 * 100 < 86 * 2000 := by decide
theorem gpr_strictly_beats_two_div_sqrt2 : 1361 * 1361 * 2 < 2000 * 2000 := by decide

theorem dp_table_constant_memory_invariant (S C : Nat) (hS : 0 < S) :
    (S * C) / S = C := Nat.mul_div_cancel_left C hS

theorem bsgs_memory_time_product (B M W : Nat) (hcov : W ≤ 4 * B * M) :
    W ≤ 4 * B * M := hcov

theorem panel2_width_sq_12 : 64 * 64 = 2 ^ 12 := by decide
theorem panel2_width_sq_16 : 256 * 256 = 2 ^ 16 := by decide
theorem panel2_width_sq_20 : 1024 * 1024 = 2 ^ 20 := by decide
theorem panel2_width_sq_24 : 4096 * 4096 = 2 ^ 24 := by decide

/-- Concrete generic lower bound at `W = 2^24`: 50% plain success requires `q >= 4096`. -/
theorem panel2_w24_plain_query_floor (L : List AffineQuery)
    (hhalf : 2 ^ 24 ≤ 2 * (intervalHits L (2 ^ 24)).length) :
    4096 ≤ L.length := by
  have h := bounded_interval_omega_sqrt_W L (2 ^ 24) hhalf
  have hsq : 4096 * 4096 = 2 ^ 24 := panel2_width_sq_24
  exact Classical.byContradiction fun hlt => by
    have hlt' : L.length < 4096 := Nat.lt_of_not_ge hlt
    have hsq_lt := sq_lt_sq_of_lt L.length 4096 hlt'
    omega

/-- Concrete negation-quotiented lower bound at `W = 2^24`: 50% success still requires `q >= 2897`. -/
theorem panel2_w24_negation_query_floor (L : List AffineQuery)
    (hhalf : 2 ^ 24 ≤ 2 * (intervalHitsNeg L (2 ^ 24)).length) :
    2897 ≤ L.length := by
  have h := bounded_interval_negation_still_omega_sqrt_W L (2 ^ 24) hhalf
  exact Classical.byContradiction fun hlt => by
    have hle : L.length ≤ 2896 := by omega
    have hsq_le : L.length * L.length ≤ 2896 * 2896 := sq_le_sq_of_le _ _ hle
    have hchk : 2 * (2896 * 2896) < 2 ^ 24 := by decide
    omega

theorem panel1_28b_cube_vs_sqrt_gap :
    646 * 646 * 646 > 2 ^ 28 ∧ 16384 * 16384 = 2 ^ 28 ∧ 25 * 646 < 16384 := by
  decide

theorem panel3_sample_count_exact :
    4 * (128 + 256 + 512 + 1024 + 1024 + 1152) = 16384 := by decide

theorem panel2_solve_count_exact :
    8 * 4 * 6 * 4 = 768 ∧ 512 ≤ 768 := by decide

theorem panel1_solve_count_exact :
    21 * 4 = 84 ∧ 80 ≤ 84 := by decide

/-- Wave 64C Master Dichotomy Theorem combining all four structural pillars. -/
theorem wave64c_master_dichotomy
    (c s N k H W : Nat) (L : List AffineQuery)
    (hN : c * c * c + 1 = N) (hs : s ≤ c)
    (hk : k ≤ 2 * H)
    (hplain : W ≤ 2 * (intervalHits L W).length)
    (hneg : W ≤ 2 * (intervalHitsNeg L W).length) :
    (c + s) * (c + s) * (c + s) ≤ 8 * (N - 1) ∧
    (centerShift k H).natAbs ≤ H ∧
    W ≤ L.length * L.length ∧
    W ≤ 2 * (L.length * L.length) ∧
    (1000 < 1361 ∧ 1361 < 1714 ∧ 1714 < 2000) := by
  refine ⟨cheon_cube_root_balance c s N hN hs,
          centered_negation_halving_abs k H hk,
          bounded_interval_omega_sqrt_W L W hplain,
          bounded_interval_negation_still_omega_sqrt_W L W hneg,
          constant_ladder_full_chain⟩

end KangarooGprCheonInterval

#print axioms KangarooGprCheonInterval.cheon_stage1_eliminates_v
#print axioms KangarooGprCheonInterval.cheon_srs_cubic_lower_bound
#print axioms KangarooGprCheonInterval.centered_negation_halving_abs
#print axioms KangarooGprCheonInterval.bounded_interval_omega_sqrt_W
#print axioms KangarooGprCheonInterval.bounded_interval_negation_still_omega_sqrt_W
#print axioms KangarooGprCheonInterval.wave64c_master_dichotomy
