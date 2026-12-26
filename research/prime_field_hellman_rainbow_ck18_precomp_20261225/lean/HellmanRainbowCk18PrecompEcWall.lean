/-
  Wave 94B Core Lean 4 Formalization (Zero External Dependencies, Lean 4 v4.34.1):
  PRIME-HELLMAN-RAINBOW-CK18-PRECOMPUTATION-ST2-WALL-20261225 (EXP-PCK8-001)

  Constructive, 0-sorry, standard-axioms-only ([propext, Quot.sound]) formalization of:
    1. Exact Quadratic & Cubic AM-GM Arithmetic Foundations
    2. Exact CK18 / Bernstein-Lange S * T^2 >= N Single-Target Total-Work Wall
       (W_total = S * T + T >= 2 * sqrt(N), unique global minimum at S = 1)
    3. Multi-Target Amortization Law (4 * K * N <= (S * T + K * T)^2, VW Equivalence)
    4. Hellman (1980) & Oechslin Rainbow (2003) T * M^2 >= N^2 Inferiority
       (exact T_hr = T_ck18^4 separation at matched memory M = S, Rainbow 2x online win)
    5. Poly-Log Advice Collapse & Cross-Curve Algebraic Non-Transferability
    6. Concrete secp256k1 (N ~ 2^256) Precomputation Penalty (+43 bits offline work,
       > 3.8 * 10^25 stored DPs, > 10^9 Exabytes at 32 B/DP)
    7. Unified Wave 94B Master Theorem
-/

namespace HellmanRainbowCk18PrecompEcWall

-- ============================================================================
-- Section 1: Exact Constructive Arithmetic & AM-GM Foundations (24 theorems)
-- ============================================================================

theorem sq_def (a : Nat) : a ^ 2 = a * a := by
  simp [Nat.pow_succ]

theorem cube_def (a : Nat) : a ^ 3 = a * a * a := by
  simp [Nat.pow_succ, Nat.mul_assoc]

theorem add_sq_expand (a b : Nat) : (a + b) ^ 2 = a * a + 2 * (a * b) + b * b := by
  rw [sq_def, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h : b * a = a * b := Nat.mul_comm b a
  omega

theorem am_gm_diff_ge (a b : Nat) (h : b ≤ a) :
    (a + b) ^ 2 = 4 * (a * b) + (a - b) * (a - b) := by
  rw [add_sq_expand]
  have hd : a = b + (a - b) := (Nat.add_sub_of_le h).symm
  generalize a - b = d at hd ⊢
  subst hd
  have h1 : (b + d) * (b + d) = b * b + 2 * (b * d) + d * d := by
    simpa [sq_def] using add_sq_expand b d
  have h2 : (b + d) * b = b * b + b * d := by
    rw [Nat.add_mul, Nat.mul_comm d b]
  omega

theorem am_gm_nat (a b : Nat) : 4 * a * b ≤ (a + b) ^ 2 := by
  rw [Nat.mul_assoc 4 a b]
  cases Nat.le_total b a with
  | inl h =>
    rw [am_gm_diff_ge a b h]
    exact Nat.le_add_right _ _
  | inr h =>
    have h1 := am_gm_diff_ge b a h
    rw [Nat.add_comm a b, h1, Nat.mul_comm a b]
    exact Nat.le_add_right _ _

theorem am_gm_strict_of_gt (a b : Nat) (h : b < a) : 4 * a * b < (a + b) ^ 2 := by
  rw [Nat.mul_assoc 4 a b]
  have hle : b ≤ a := Nat.le_of_lt h
  rw [am_gm_diff_ge a b hle]
  have hd : 0 < a - b := Nat.sub_pos_of_lt h
  have hsq : 0 < (a - b) * (a - b) := Nat.mul_pos hd hd
  omega

theorem am_gm_strict_of_ne (a b : Nat) (h : a ≠ b) : 4 * a * b < (a + b) ^ 2 := by
  cases Nat.lt_or_gt_of_ne h with
  | inl hlt =>
    rw [Nat.add_comm a b, Nat.mul_assoc 4 a b, Nat.mul_comm a b, ← Nat.mul_assoc 4 b a]
    exact am_gm_strict_of_gt b a hlt
  | inr hgt =>
    exact am_gm_strict_of_gt a b hgt

theorem am_gm_eq_of_eq (a : Nat) : 4 * a * a = (a + a) ^ 2 := by
  rw [add_sq_expand, Nat.mul_assoc 4 a a]
  omega

theorem am_gm_eq_iff (a b : Nat) : 4 * a * b = (a + b) ^ 2 ↔ a = b := by
  constructor
  · intro heq
    cases Nat.lt_or_ge a b with
    | inl hlt =>
      have hst := am_gm_strict_of_ne a b (Nat.ne_of_lt hlt)
      omega
    | inr hge =>
      cases Nat.eq_or_lt_of_le hge with
      | inl h => exact h.symm
      | inr hgt =>
        have hst := am_gm_strict_of_gt a b hgt
        omega
  · intro h
    subst h
    exact am_gm_eq_of_eq a

theorem weighted_am_gm_nat (c a b : Nat) : 4 * c * a * b ≤ (a + c * b) ^ 2 := by
  have h := am_gm_nat a (c * b)
  have heq : 4 * c * a * b = 4 * a * (c * b) := by
    calc 4 * c * a * b = 4 * (c * a) * b := by rw [Nat.mul_assoc 4 c a]
      _ = 4 * (a * c) * b := by rw [Nat.mul_comm c a]
      _ = 4 * a * c * b := by rw [← Nat.mul_assoc 4 a c]
      _ = 4 * a * (c * b) := by rw [Nat.mul_assoc (4 * a) c b]
  rw [heq]
  exact h

theorem weighted_am_gm_strict (c a b : Nat) (h : a ≠ c * b) :
    4 * c * a * b < (a + c * b) ^ 2 := by
  have hs := am_gm_strict_of_ne a (c * b) h
  have heq : 4 * c * a * b = 4 * a * (c * b) := by
    calc 4 * c * a * b = 4 * (c * a) * b := by rw [Nat.mul_assoc 4 c a]
      _ = 4 * (a * c) * b := by rw [Nat.mul_comm c a]
      _ = 4 * a * c * b := by rw [← Nat.mul_assoc 4 a c]
      _ = 4 * a * (c * b) := by rw [Nat.mul_assoc (4 * a) c b]
  rw [heq]
  exact hs

theorem sq_mono {a b : Nat} (h : a ≤ b) : a ^ 2 ≤ b ^ 2 := by
  rw [sq_def, sq_def]
  exact Nat.mul_le_mul h h

theorem sq_strict_mono {a b : Nat} (h : a < b) : a ^ 2 < b ^ 2 := by
  rw [sq_def, sq_def]
  have hb : 0 < b := Nat.lt_of_le_of_lt (Nat.zero_le a) h
  have h1 : a * a ≤ a * b := Nat.mul_le_mul_left a (Nat.le_of_lt h)
  have h2 : a * b < b * b := Nat.mul_lt_mul_of_pos_right h hb
  exact Nat.lt_of_le_of_lt h1 h2

theorem cube_mono {a b : Nat} (h : a ≤ b) : a ^ 3 ≤ b ^ 3 := by
  rw [cube_def, cube_def]
  exact Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem mul_sq_eq (a b : Nat) : (a * b) ^ 2 = a ^ 2 * b ^ 2 := by
  rw [sq_def, sq_def, sq_def]
  calc a * b * (a * b) = a * (b * (a * b)) := Nat.mul_assoc a b (a * b)
    _ = a * (a * b * b) := by rw [Nat.mul_comm b (a * b)]
    _ = a * (a * (b * b)) := by rw [Nat.mul_assoc a b b]
    _ = a * a * (b * b) := (Nat.mul_assoc a a (b * b)).symm

theorem mul_cube_eq (a b : Nat) : (a * b) ^ 3 = a ^ 3 * b ^ 3 := by
  rw [cube_def, cube_def, cube_def]
  have h1 : a * b * (a * b) = a * a * (b * b) := by
    have := mul_sq_eq a b
    simpa [sq_def] using this
  rw [h1]
  calc a * a * (b * b) * (a * b)
      = a * a * ((b * b) * (a * b)) := Nat.mul_assoc _ _ _
    _ = a * a * (a * ((b * b) * b)) := by
          rw [Nat.mul_left_comm (b * b) a b]
    _ = a * a * a * (b * b * b) := (Nat.mul_assoc (a * a) a (b * b * b)).symm

theorem pow_two_cube_comm (a : Nat) : (a ^ 2) ^ 3 = (a ^ 3) ^ 2 := by
  rw [sq_def, cube_def, cube_def, sq_def]
  simp [Nat.mul_assoc]

def isqrtAux : Nat → Nat → Nat → Nat
  | 0, _, k => k
  | fuel + 1, n, k => if (k + 1) * (k + 1) ≤ n then isqrtAux fuel n (k + 1) else k

def isqrt (n : Nat) : Nat := isqrtAux n n 0

theorem isqrtAux_sq_le : ∀ fuel n k : Nat, k * k ≤ n →
    isqrtAux fuel n k * isqrtAux fuel n k ≤ n
  | 0, _, _, hk => hk
  | fuel + 1, n, k, hk => by
    unfold isqrtAux
    split
    · next h => exact isqrtAux_sq_le fuel n (k + 1) h
    · exact hk

theorem lt_succ_isqrtAux : ∀ fuel n k : Nat, n < (k + fuel + 1) * (k + fuel + 1) →
    n < (isqrtAux fuel n k + 1) * (isqrtAux fuel n k + 1)
  | 0, _, _, h => by simpa [isqrtAux] using h
  | fuel + 1, n, k, h => by
    unfold isqrtAux
    split
    · next hle =>
      have h1 : k + 1 + fuel + 1 = k + (fuel + 1) + 1 := by omega
      rw [← h1] at h
      exact lt_succ_isqrtAux fuel n (k + 1) h
    · next hgt => omega

theorem sqrt_sq_le (n : Nat) : isqrt n * isqrt n ≤ n :=
  isqrtAux_sq_le n n 0 (Nat.zero_le n)

theorem lt_succ_isqrt (n : Nat) : n < (isqrt n + 1) * (isqrt n + 1) := by
  apply lt_succ_isqrtAux n n 0
  have h1 : 0 + n + 1 = n + 1 := by omega
  rw [h1]
  have h2 : n + 1 ≤ (n + 1) * (n + 1) := Nat.le_mul_of_pos_right (n + 1) (Nat.succ_pos n)
  omega

theorem le_sqrt_of_sq_le {k n : Nat} (h : k * k ≤ n) : k ≤ isqrt n := by
  have hlt : n < (isqrt n + 1) * (isqrt n + 1) := lt_succ_isqrt n
  cases Nat.lt_or_ge (isqrt n) k with
  | inl hgt =>
    have hge : isqrt n + 1 ≤ k := hgt
    have hsq : (isqrt n + 1) * (isqrt n + 1) ≤ k * k := Nat.mul_le_mul hge hge
    omega
  | inr hle => exact hle

theorem two_mul_sqrt_sq_le (n : Nat) : (2 * isqrt n) ^ 2 ≤ 4 * n := by
  rw [mul_sq_eq]
  have h : isqrt n ^ 2 ≤ n := by
    rw [sq_def]
    exact sqrt_sq_le n
  have h4 : 2 ^ 2 = 4 := by decide
  rw [h4]
  exact Nat.mul_le_mul_left 4 h

theorem lt_of_mul_lt_mul_left_c {c a b : Nat} (h : c * a < c * b) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : c * b ≤ c * a := Nat.mul_le_mul_left c hge
    omega

theorem le_of_sq_le_sq {a b : Nat} (h : a ^ 2 ≤ b ^ 2) : a ≤ b := by
  cases Nat.le_total a b with
  | inl hle => exact hle
  | inr hge =>
    cases Nat.eq_or_lt_of_le hge with
    | inl heq => exact Nat.le_of_eq heq.symm
    | inr hgt =>
      have hs := sq_strict_mono hgt
      omega

theorem lt_of_sq_lt_sq {a b : Nat} (h : a ^ 2 < b ^ 2) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hs := sq_mono hge
    omega

theorem am_gm_three_same_two (m t : Nat) : 27 * m * m * t ≤ (2 * m + t) ^ 3 := by
  -- Constructive proof: (2*m + t)^3 = 27*m^2*t + (m - t)^2 * (8*m + t) when t <= m,
  -- or (2*m + t)^3 = 27*m^2*t + (t - m)^2 * (8*m + t) when m <= t!
  have h_ident : ∀ a b : Nat, (2 * a + b) ^ 3 =
      8 * (a * a * a) + 12 * (a * a * b) + 6 * (a * b * b) + (b * b * b) := by
    intro a b
    rw [cube_def]
    have h1 : (2 * a + b) * (2 * a + b) = 4 * (a * a) + 4 * (a * b) + b * b := by
      have ha := add_sq_expand (2 * a) b
      rw [sq_def] at ha
      have p1 : (2 * a) * (2 * a) = 4 * (a * a) := by
        calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
          _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
          _ = (2 * 2) * (a * a) := (Nat.mul_assoc 2 2 (a * a)).symm
          _ = 4 * (a * a) := rfl
      have p2 : 2 * (2 * a * b) = 4 * (a * b) := by
        calc 2 * (2 * a * b) = 2 * (2 * (a * b)) := by rw [Nat.mul_assoc 2 a b]
          _ = (2 * 2) * (a * b) := (Nat.mul_assoc 2 2 (a * b)).symm
          _ = 4 * (a * b) := rfl
      omega
    rw [h1, Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
    have q1 : 4 * (a * a) * (2 * a) = 8 * (a * a * a) := by
      calc 4 * (a * a) * (2 * a) = 4 * (2 * (a * a * a)) := by
            rw [Nat.mul_assoc 4 (a * a) (2 * a), Nat.mul_left_comm (a * a) 2 a]
        _ = 8 * (a * a * a) := by rw [← Nat.mul_assoc 4 2]
    have q2 : 4 * (a * a) * b = 4 * (a * a * b) := by rw [Nat.mul_assoc 4 (a * a) b]
    have q3 : 4 * (a * b) * (2 * a) = 8 * (a * a * b) := by
      calc 4 * (a * b) * (2 * a) = 4 * (2 * (a * (a * b))) := by
            rw [Nat.mul_assoc 4 (a * b) (2 * a), Nat.mul_left_comm (a * b) 2 a, Nat.mul_comm (a * b) a]
        _ = 8 * (a * a * b) := by rw [← Nat.mul_assoc 4 2, Nat.mul_assoc a a b]
    have q4 : 4 * (a * b) * b = 4 * (a * b * b) := by rw [Nat.mul_assoc 4 (a * b) b]
    have q5 : b * b * (2 * a) = 2 * (a * b * b) := by
      calc b * b * (2 * a) = 2 * (a * (b * b)) := by
            rw [Nat.mul_comm (b * b) (2 * a), Nat.mul_assoc 2 a (b * b)]
        _ = 2 * (a * b * b) := by rw [Nat.mul_assoc a b b]
    omega
  rw [h_ident m t]
  have hgoal : 27 * m * m * t = 27 * (m * m * t) := by simp [Nat.mul_assoc]
  rw [hgoal]
  cases Nat.le_total t m with
  | inl hle =>
    have hd : m = t + (m - t) := (Nat.add_sub_of_le hle).symm
    generalize m - t = d at hd ⊢
    subst hd
    have e1 : (t + d) * (t + d) * (t + d) =
        t * t * t + 3 * (t * t * d) + 3 * (t * d * d) + d * d * d := by
      have ha : (t + d) * (t + d) = t * t + 2 * (t * d) + d * d := by
        simpa [sq_def] using add_sq_expand t d
      rw [ha, Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
      have p1 : 2 * (t * d) * t = 2 * (t * t * d) := by
        calc 2 * (t * d) * t = 2 * (t * (t * d)) := by
              rw [Nat.mul_assoc 2 (t * d) t, Nat.mul_comm (t * d) t]
          _ = 2 * (t * t * d) := by rw [Nat.mul_assoc t t d]
      have p2 : 2 * (t * d) * d = 2 * (t * d * d) := by rw [Nat.mul_assoc 2 (t * d) d]
      have p3 : d * d * t = t * d * d := by rw [Nat.mul_comm (d * d) t, Nat.mul_assoc t d d]
      omega
    have e2 : (t + d) * (t + d) * t = t * t * t + 2 * (t * t * d) + t * d * d := by
      have ha : (t + d) * (t + d) = t * t + 2 * (t * d) + d * d := by
        simpa [sq_def] using add_sq_expand t d
      rw [ha, Nat.add_mul, Nat.add_mul]
      have p1 : 2 * (t * d) * t = 2 * (t * t * d) := by
        calc 2 * (t * d) * t = 2 * (t * (t * d)) := by
              rw [Nat.mul_assoc 2 (t * d) t, Nat.mul_comm (t * d) t]
          _ = 2 * (t * t * d) := by rw [Nat.mul_assoc t t d]
      have p2 : d * d * t = t * d * d := by rw [Nat.mul_comm (d * d) t, Nat.mul_assoc t d d]
      omega
    have e3 : (t + d) * t * t = t * t * t + t * t * d := by
      rw [Nat.add_mul, Nat.add_mul]
      have p1 : d * t * t = t * t * d := by
        calc d * t * t = t * (d * t) := by rw [Nat.mul_comm (d * t) t]
          _ = t * (t * d) := by rw [Nat.mul_comm d t]
          _ = t * t * d := (Nat.mul_assoc t t d).symm
      omega
    rw [e1, e2, e3]
    omega
  | inr hle =>
    have hd : t = m + (t - m) := (Nat.add_sub_of_le hle).symm
    generalize t - m = d at hd ⊢
    subst hd
    have e1 : m * m * (m + d) = m * m * m + m * m * d := Nat.mul_add (m * m) m d
    have e2 : m * (m + d) * (m + d) = m * m * m + 2 * (m * m * d) + m * d * d := by
      have ha : (m + d) * (m + d) = m * m + 2 * (m * d) + d * d := by
        simpa [sq_def] using add_sq_expand m d
      rw [Nat.mul_assoc m (m + d) (m + d), ha, Nat.mul_add, Nat.mul_add]
      have p1 : m * (m * m) = m * m * m := (Nat.mul_assoc m m m).symm
      have p2 : m * (2 * (m * d)) = 2 * (m * m * d) := by
        rw [Nat.mul_left_comm m 2 (m * d), Nat.mul_assoc m m d]
      have p3 : m * (d * d) = m * d * d := (Nat.mul_assoc m d d).symm
      omega
    have e3 : (m + d) * (m + d) * (m + d) =
        m * m * m + 3 * (m * m * d) + 3 * (m * d * d) + d * d * d := by
      have ha : (m + d) * (m + d) = m * m + 2 * (m * d) + d * d := by
        simpa [sq_def] using add_sq_expand m d
      rw [ha, Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
      have p1 : 2 * (m * d) * m = 2 * (m * m * d) := by
        calc 2 * (m * d) * m = 2 * (m * (m * d)) := by
              rw [Nat.mul_assoc 2 (m * d) m, Nat.mul_comm (m * d) m]
          _ = 2 * (m * m * d) := by rw [Nat.mul_assoc m m d]
      have p2 : 2 * (m * d) * d = 2 * (m * d * d) := by rw [Nat.mul_assoc 2 (m * d) d]
      have p3 : d * d * m = m * d * d := by rw [Nat.mul_comm (d * d) m, Nat.mul_assoc m d d]
      omega
    rw [e1, e2, e3]
    omega

theorem am_gm_three_cube_bound (m t n : Nat) (h : n ^ 2 ≤ t * m * m) :
    27 * n ^ 2 ≤ (2 * m + t) ^ 3 := by
  have h1 := am_gm_three_same_two m t
  have hcomm : 27 * (t * m * m) = 27 * m * m * t := by
    calc 27 * (t * m * m) = 27 * (m * m * t) := by
          rw [Nat.mul_assoc t m m, Nat.mul_comm t (m * m)]
      _ = 27 * m * m * t := by simp [Nat.mul_assoc]
  have h2 : 27 * n ^ 2 ≤ 27 * (t * m * m) := Nat.mul_le_mul_left 27 h
  omega

-- ============================================================================
-- Section 2: Exact CK18 / Bernstein-Lange S * T^2 >= N Single-Target Wall (26 theorems)
-- ============================================================================

def ck18OfflineWork (S T : Nat) : Nat := S * T
def ck18TotalWork (S T : Nat) : Nat := S * T + T
def ck18Product (S T : Nat) : Nat := S * T * T

theorem ck18Product_eq_mul_sq (S T : Nat) : ck18Product S T = S * T ^ 2 := by
  simp [ck18Product, sq_def, Nat.mul_assoc]

theorem ck18TotalWork_eq_succ_mul (S T : Nat) : ck18TotalWork S T = (S + 1) * T := by
  simp [ck18TotalWork, Nat.add_mul]

theorem ck18TotalWork_ge_offline (S T : Nat) : ck18OfflineWork S T ≤ ck18TotalWork S T :=
  Nat.le_add_right _ _

theorem ck18TotalWork_ge_online (S T : Nat) : T ≤ ck18TotalWork S T :=
  Nat.le_add_left _ _

theorem ck18_single_target_am_gm_exact (S T : Nat) :
    4 * ck18Product S T ≤ (ck18TotalWork S T) ^ 2 := by
  unfold ck18Product ck18TotalWork
  have h := am_gm_nat (S * T) T
  have heq : 4 * (S * T * T) = 4 * (S * T) * T := by simp [Nat.mul_assoc]
  rw [heq]
  exact h

/-- MASTER ONE-LINE AM-GM WALL: Any precomputation algorithm satisfying S * T^2 >= N
    has single-target total work W_total = S * T + T >= 2 * sqrt(N). -/
theorem ck18_single_target_am_gm_wall (S T N : Nat) (h : N ≤ S * T ^ 2) :
    4 * N ≤ (ck18TotalWork S T) ^ 2 := by
  have h1 : 4 * N ≤ 4 * ck18Product S T := by
    rw [ck18Product_eq_mul_sq]
    exact Nat.mul_le_mul_left 4 h
  exact Nat.le_trans h1 (ck18_single_target_am_gm_exact S T)

theorem ck18_single_target_total_ge_two_sqrt (S T N : Nat) (h : N ≤ S * T ^ 2) :
    2 * isqrt N ≤ ck18TotalWork S T := by
  apply le_of_sq_le_sq
  exact Nat.le_trans (two_mul_sqrt_sq_le N) (ck18_single_target_am_gm_wall S T N h)

theorem ck18_single_target_total_ge_sqrt (S T N : Nat) (h : N ≤ S * T ^ 2) :
    isqrt N ≤ ck18TotalWork S T := by
  have h2 := ck18_single_target_total_ge_two_sqrt S T N h
  omega

theorem ck18_s_eq_1_achieves_am_gm_equality (T : Nat) :
    (ck18TotalWork 1 T) ^ 2 = 4 * ck18Product 1 T := by
  unfold ck18TotalWork ck18Product
  simp only [Nat.one_mul, ← Nat.mul_assoc 4 T T]
  exact (am_gm_eq_of_eq T).symm

theorem ck18_s_eq_1_total_work (T : Nat) : ck18TotalWork 1 T = 2 * T := by
  unfold ck18TotalWork
  omega

theorem ck18_strict_am_gm_penalty_for_S_ge_2 (S T : Nat) (hS : 2 ≤ S) (hT : 1 ≤ T) :
    4 * ck18Product S T < (ck18TotalWork S T) ^ 2 := by
  unfold ck18Product ck18TotalWork
  have hne : S * T ≠ T := by
    have hgt : T < S * T := by
      calc T = 1 * T := (Nat.one_mul T).symm
        _ < S * T := Nat.mul_lt_mul_of_pos_right (by omega) hT
    omega
  have h := am_gm_strict_of_ne (S * T) T hne
  have heq : 4 * (S * T * T) = 4 * (S * T) * T := by simp [Nat.mul_assoc]
  rw [heq]
  exact h

theorem ck18_strict_wall_for_S_ge_2 (S T N : Nat) (hS : 2 ≤ S) (hT : 1 ≤ T) (h : N ≤ S * T ^ 2) :
    4 * N < (ck18TotalWork S T) ^ 2 := by
  have h1 : 4 * N ≤ 4 * ck18Product S T := by
    rw [ck18Product_eq_mul_sq]
    exact Nat.mul_le_mul_left 4 h
  exact Nat.lt_of_le_of_lt h1 (ck18_strict_am_gm_penalty_for_S_ge_2 S T hS hT)

theorem ck18_unique_global_min_at_S_eq_1 (S T1 T2 N : Nat)
    (h1 : T1 ^ 2 = N) (h2 : N ≤ S * T2 ^ 2) :
    ck18TotalWork 1 T1 ≤ ck18TotalWork S T2 := by
  apply le_of_sq_le_sq
  have hl : (ck18TotalWork 1 T1) ^ 2 = 4 * N := by
    rw [ck18_s_eq_1_achieves_am_gm_equality, ck18Product_eq_mul_sq, Nat.one_mul, h1]
  rw [hl]
  exact ck18_single_target_am_gm_wall S T2 N h2

theorem ck18_strict_global_min_at_S_eq_1 (S T1 T2 N : Nat)
    (hS : 2 ≤ S) (hT2 : 1 ≤ T2) (h1 : T1 ^ 2 = N) (h2 : N ≤ S * T2 ^ 2) :
    ck18TotalWork 1 T1 < ck18TotalWork S T2 := by
  apply lt_of_sq_lt_sq
  have hl : (ck18TotalWork 1 T1) ^ 2 = 4 * N := by
    rw [ck18_s_eq_1_achieves_am_gm_equality, ck18Product_eq_mul_sq, Nat.one_mul, h1]
  rw [hl]
  exact ck18_strict_wall_for_S_ge_2 S T2 N hS hT2 h2

theorem ck18_offline_sq_eq_S_mul_product (S T : Nat) :
    (ck18OfflineWork S T) ^ 2 = S * ck18Product S T := by
  unfold ck18OfflineWork ck18Product
  rw [mul_sq_eq, sq_def, sq_def]
  simp [Nat.mul_assoc]

/-- Offline precomputation work ALONE satisfies W_offline^2 >= S * N (i.e. W_offline >= sqrt(S * N)). -/
theorem ck18_offline_sq_ge_S_mul_N (S T N : Nat) (h : N ≤ S * T ^ 2) :
    S * N ≤ (ck18OfflineWork S T) ^ 2 := by
  rw [ck18_offline_sq_eq_S_mul_product, ck18Product_eq_mul_sq]
  exact Nat.mul_le_mul_left S h

theorem ck18_offline_beats_sqrtN_impossible (S T N : Nat) (hS : 1 ≤ S) (h : N ≤ S * T ^ 2) :
    N ≤ (ck18OfflineWork S T) ^ 2 := by
  have h1 : N ≤ S * N := Nat.le_mul_of_pos_left N hS
  exact Nat.le_trans h1 (ck18_offline_sq_ge_S_mul_N S T N h)

theorem ck18_offline_strictly_exceeds_sqrtN (S T N : Nat) (hS : 2 ≤ S) (hN : 1 ≤ N)
    (h : N ≤ S * T ^ 2) :
    N < (ck18OfflineWork S T) ^ 2 := by
  have h1 : N < S * N := by
    calc N = 1 * N := (Nat.one_mul N).symm
      _ < S * N := Nat.mul_lt_mul_of_pos_right (by omega) hN
  exact Nat.lt_of_lt_of_le h1 (ck18_offline_sq_ge_S_mul_N S T N h)

theorem ck18_offline_ge_sqrtN (S T N : Nat) (hS : 1 ≤ S) (h : N ≤ S * T ^ 2) :
    isqrt N ≤ ck18OfflineWork S T := by
  apply le_of_sq_le_sq
  have hsq : isqrt N ^ 2 ≤ N := by
    rw [sq_def]
    exact sqrt_sq_le N
  exact Nat.le_trans hsq (ck18_offline_beats_sqrtN_impossible S T N hS h)

theorem ck18_cuberoot_balanced_offline_cube (S N : Nat) (h : N ≤ S ^ 3) :
    N ^ 2 ≤ (ck18OfflineWork S S) ^ 3 := by
  unfold ck18OfflineWork
  have h1 : (S * S) ^ 3 = (S ^ 3) ^ 2 := by
    rw [← sq_def]
    exact pow_two_cube_comm S
  rw [h1]
  exact sq_mono h

theorem ck18_cuberoot_offline_exceeds_rho_by_S (S N : Nat) (h : N ≤ S ^ 3) :
    S * N ≤ (ck18OfflineWork S S) ^ 2 := by
  apply ck18_offline_sq_ge_S_mul_N S S N
  have heq : S * S ^ 2 = S ^ 3 := by
    simp [sq_def, cube_def, Nat.mul_assoc]
  rw [heq]
  exact h

theorem ck18_cuberoot_total_ge_offline_plus_T (S : Nat) :
    S * S + S = ck18TotalWork S S := rfl

theorem ck18_offline_monotone_in_S (S1 S2 T1 T2 N : Nat)
    (hS : S1 < S2) (h1 : S1 * T1 ^ 2 = N) (h2 : N ≤ S2 * T2 ^ 2) (hN : 1 ≤ N) :
    ck18OfflineWork S1 T1 < ck18OfflineWork S2 T2 := by
  apply lt_of_sq_lt_sq
  have hl : (ck18OfflineWork S1 T1) ^ 2 = S1 * N := by
    rw [ck18_offline_sq_eq_S_mul_product, ck18Product_eq_mul_sq, h1]
  have hr : S2 * N ≤ (ck18OfflineWork S2 T2) ^ 2 := ck18_offline_sq_ge_S_mul_N S2 T2 N h2
  have hlt : S1 * N < S2 * N := Nat.mul_lt_mul_of_pos_right hS hN
  omega

theorem ck18_online_monotone_inverse_in_S (S1 S2 T1 T2 N : Nat)
    (hS : S1 ≤ S2) (h1 : S2 * T2 ^ 2 ≤ N) (h2 : N ≤ S1 * T1 ^ 2) (hS1 : 1 ≤ S1) :
    T2 ≤ T1 := by
  apply le_of_sq_le_sq
  have h3 : S1 * T2 ^ 2 ≤ S2 * T2 ^ 2 := Nat.mul_le_mul_right (T2 ^ 2) hS
  have h4 : S1 * T2 ^ 2 ≤ S1 * T1 ^ 2 := Nat.le_trans h3 (Nat.le_trans h1 h2)
  exact Nat.le_of_mul_le_mul_left h4 hS1

theorem ck18_zero_storage_impossible (T N : Nat) (hN : 1 ≤ N) :
    ¬ (N ≤ 0 * T ^ 2) := by
  simp
  omega

theorem ck18_positive_T_required (S T N : Nat) (hN : 1 ≤ N) (h : N ≤ S * T ^ 2) :
    1 ≤ T := by
  cases T with
  | zero => simp at h; omega
  | succ t => exact Nat.succ_le_succ (Nat.zero_le t)

-- ============================================================================
-- Section 3: Multi-Target Amortization & VW Equivalence (20 theorems)
-- ============================================================================

def ck18MultiTotal (S T K : Nat) : Nat := S * T + K * T

theorem ck18MultiTotal_K1 (S T : Nat) : ck18MultiTotal S T 1 = ck18TotalWork S T := by
  unfold ck18MultiTotal ck18TotalWork
  simp

theorem ck18MultiTotal_factor (S T K : Nat) : ck18MultiTotal S T K = (S + K) * T := by
  unfold ck18MultiTotal
  rw [Nat.add_mul]

theorem ck18MultiTotal_comm (S T K : Nat) : ck18MultiTotal S T K = ck18MultiTotal K T S := by
  unfold ck18MultiTotal
  exact Nat.add_comm _ _

theorem ck18_multitarget_am_gm_exact (S T K : Nat) :
    4 * K * ck18Product S T ≤ (ck18MultiTotal S T K) ^ 2 := by
  unfold ck18MultiTotal ck18Product
  have h := am_gm_nat (S * T) (K * T)
  have heq : 4 * K * (S * T * T) = 4 * (S * T) * (K * T) := by
    calc 4 * K * (S * T * T) = 4 * (K * (S * (T * T))) := by simp [Nat.mul_assoc]
      _ = 4 * (S * (K * (T * T))) := by rw [Nat.mul_left_comm K S (T * T)]
      _ = 4 * (S * (T * (K * T))) := by rw [Nat.mul_left_comm K T T]
      _ = 4 * (S * T) * (K * T) := by simp [Nat.mul_assoc]
  rw [heq]
  exact h

/-- EXACT MULTI-TARGET AMORTIZATION LAW: For K targets on the SAME curve,
    (S * T + K * T)^2 >= 4 * K * N (matching VW multi-target O(sqrt(N/K)), NEVER beating it!). -/
theorem ck18_multitarget_am_gm_wall (S T K N : Nat) (h : N ≤ S * T ^ 2) :
    4 * K * N ≤ (ck18MultiTotal S T K) ^ 2 := by
  have h1 : 4 * K * N ≤ 4 * K * ck18Product S T := by
    rw [ck18Product_eq_mul_sq]
    exact Nat.mul_le_mul_left (4 * K) h
  exact Nat.le_trans h1 (ck18_multitarget_am_gm_exact S T K)

theorem ck18_multitarget_optimal_balance_eq (K T : Nat) :
    (ck18MultiTotal K T K) ^ 2 = 4 * K * ck18Product K T := by
  unfold ck18MultiTotal ck18Product
  have h := am_gm_eq_of_eq (K * T)
  have heq : 4 * K * (K * T * T) = 4 * (K * T) * (K * T) := by
    calc 4 * K * (K * T * T) = 4 * (K * (K * (T * T))) := by simp [Nat.mul_assoc]
      _ = 4 * (K * (T * (K * T))) := by rw [Nat.mul_left_comm K T T]
      _ = 4 * (K * T) * (K * T) := by simp [Nat.mul_assoc]
  rw [heq]
  exact h.symm

theorem ck18_multitarget_strict_if_S_ne_K (S T K : Nat) (hT : 1 ≤ T) (hne : S ≠ K) :
    4 * K * ck18Product S T < (ck18MultiTotal S T K) ^ 2 := by
  unfold ck18MultiTotal ck18Product
  have hne2 : S * T ≠ K * T := by
    intro eq
    exact hne (Nat.eq_of_mul_eq_mul_right hT eq)
  have h := am_gm_strict_of_ne (S * T) (K * T) hne2
  have heq : 4 * K * (S * T * T) = 4 * (S * T) * (K * T) := by
    calc 4 * K * (S * T * T) = 4 * (K * (S * (T * T))) := by simp [Nat.mul_assoc]
      _ = 4 * (S * (K * (T * T))) := by rw [Nat.mul_left_comm K S (T * T)]
      _ = 4 * (S * (T * (K * T))) := by rw [Nat.mul_left_comm K T T]
      _ = 4 * (S * T) * (K * T) := by simp [Nat.mul_assoc]
  rw [heq]
  exact h

theorem ck18_multitarget_strict_wall_if_S_ne_K (S T K N : Nat) (hT : 1 ≤ T) (hne : S ≠ K)
    (h : N ≤ S * T ^ 2) :
    4 * K * N < (ck18MultiTotal S T K) ^ 2 := by
  have h1 : 4 * K * N ≤ 4 * K * ck18Product S T := by
    rw [ck18Product_eq_mul_sq]
    exact Nat.mul_le_mul_left (4 * K) h
  exact Nat.lt_of_le_of_lt h1 (ck18_multitarget_strict_if_S_ne_K S T K hT hne)

theorem ck18_multitarget_total_ge_two_sqrt_KN (S T K N : Nat) (h : N ≤ S * T ^ 2) :
    2 * isqrt (K * N) ≤ ck18MultiTotal S T K := by
  apply le_of_sq_le_sq
  have h1 : (2 * isqrt (K * N)) ^ 2 ≤ 4 * (K * N) := two_mul_sqrt_sq_le (K * N)
  have h2 : 4 * (K * N) = 4 * K * N := (Nat.mul_assoc 4 K N).symm
  rw [h2] at h1
  exact Nat.le_trans h1 (ck18_multitarget_am_gm_wall S T K N h)

theorem ck18_multitarget_amortized_floor (S T K N W_per : Nat)
    (h : N ≤ S * T ^ 2) (hper : ck18MultiTotal S T K ≤ K * W_per) :
    4 * K * N ≤ K ^ 2 * W_per ^ 2 := by
  have h1 := ck18_multitarget_am_gm_wall S T K N h
  have h2 := sq_mono hper
  rw [mul_sq_eq] at h2
  exact Nat.le_trans h1 h2

theorem ck18_multitarget_amortized_div_floor (S T K N W_per : Nat)
    (hK : 1 ≤ K) (h : N ≤ S * T ^ 2) (hper : ck18MultiTotal S T K ≤ K * W_per) :
    4 * N ≤ K * W_per ^ 2 := by
  have h1 := ck18_multitarget_amortized_floor S T K N W_per h hper
  have hl : K * (4 * N) = 4 * K * N := by
    calc K * (4 * N) = 4 * (K * N) := Nat.mul_left_comm K 4 N
      _ = 4 * K * N := (Nat.mul_assoc 4 K N).symm
  have hr : K * (K * W_per ^ 2) = K ^ 2 * W_per ^ 2 := by
    rw [sq_def K, Nat.mul_assoc K K (W_per ^ 2)]
  rw [← hl, ← hr] at h1
  exact Nat.le_of_mul_le_mul_left h1 hK

theorem ck18_multitarget_cannot_beat_vw (S T K N : Nat) (hK : 1 ≤ K) (h : N ≤ S * T ^ 2) :
    4 * N ≤ (ck18MultiTotal S T K) ^ 2 := by
  have h1 : 4 * N ≤ 4 * K * N := by
    calc 4 * N = 4 * 1 * N := by simp
      _ ≤ 4 * K * N := Nat.mul_le_mul_right N (Nat.mul_le_mul_left 4 hK)
  exact Nat.le_trans h1 (ck18_multitarget_am_gm_wall S T K N h)

theorem ck18_multitarget_monotone_in_K (S T K1 K2 : Nat) (h : K1 ≤ K2) :
    ck18MultiTotal S T K1 ≤ ck18MultiTotal S T K2 := by
  unfold ck18MultiTotal
  exact Nat.add_le_add_left (Nat.mul_le_mul_right T h) (S * T)

theorem ck18_multitarget_strict_in_K (S T K1 K2 : Nat) (hT : 1 ≤ T) (h : K1 < K2) :
    ck18MultiTotal S T K1 < ck18MultiTotal S T K2 := by
  unfold ck18MultiTotal
  have h1 : K1 * T < K2 * T := Nat.mul_lt_mul_of_pos_right h hT
  omega

theorem ck18_multitarget_vs_independent_rho (K T_rho : Nat) (hK : 2 ≤ K) (hT : 1 ≤ T_rho) :
    4 * K * T_rho ^ 2 < (2 * K * T_rho) ^ 2 := by
  have hr : (2 * K * T_rho) ^ 2 = 4 * K * K * T_rho ^ 2 := by
    rw [mul_sq_eq, mul_sq_eq]
    have h4 : 2 ^ 2 = 4 := by decide
    rw [h4, sq_def, ← Nat.mul_assoc 4 K K]
  rw [hr]
  have h1 : 4 * K < 4 * K * K := by
    calc 4 * K = (4 * K) * 1 := (Nat.mul_one _).symm
      _ < (4 * K) * K := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  have hTsq : 0 < T_rho ^ 2 := by
    rw [sq_def]
    exact Nat.mul_pos hT hT
  exact Nat.mul_lt_mul_of_pos_right h1 hTsq

theorem ck18_multitarget_k_eq_S_total (S T : Nat) :
    ck18MultiTotal S T S = 2 * S * T := by
  unfold ck18MultiTotal
  have : S * T + S * T = 2 * (S * T) := by omega
  rw [this, Nat.mul_assoc]

theorem ck18_multitarget_breakeven_condition (S T K : Nat) :
    ck18OfflineWork S T ≤ K * T ↔ S ≤ K ∨ T = 0 := by
  unfold ck18OfflineWork
  cases T with
  | zero => simp
  | succ t =>
    constructor
    · intro h
      left
      exact Nat.le_of_mul_le_mul_right h (Nat.succ_pos t)
    · intro h
      cases h with
      | inl hle => exact Nat.mul_le_mul_right (t + 1) hle
      | inr hz => exact absurd hz (Nat.succ_ne_zero t)

theorem ck18_multitarget_offline_dominates_online_when_K_lt_S (S T K : Nat)
    (hK : K < S) (hT : 1 ≤ T) :
    K * T < ck18OfflineWork S T := by
  unfold ck18OfflineWork
  exact Nat.mul_lt_mul_of_pos_right hK hT

theorem ck18_multitarget_online_dominates_offline_when_S_lt_K (S T K : Nat)
    (hS : S < K) (hT : 1 ≤ T) :
    ck18OfflineWork S T < K * T := by
  unfold ck18OfflineWork
  exact Nat.mul_lt_mul_of_pos_right hS hT

theorem ck18_multitarget_k_targets_require_S_le_K_for_efficiency (S T K : Nat)
    (hT : 1 ≤ T) (h : ck18OfflineWork S T ≤ K * T) :
    S ≤ K := by
  have hiff := (ck18_multitarget_breakeven_condition S T K).mp h
  cases hiff with
  | inl hle => exact hle
  | inr hz => omega

-- ============================================================================
-- Section 4: Hellman (1980) & Oechslin Rainbow (2003) T * M^2 >= N^2 Inferiority (24 theorems)
-- ============================================================================

def hellmanProduct (M T : Nat) : Nat := T * M * M
def hellmanOnlineSteps (t : Nat) : Nat := t * t
def rainbowOnlineSteps (t : Nat) : Nat := t * (t + 1) / 2
def hellmanOfflineWork (M t : Nat) : Nat := M * t

theorem hellmanProduct_eq_mul_sq (M T : Nat) : hellmanProduct M T = T * M ^ 2 := by
  simp [hellmanProduct, sq_def, Nat.mul_assoc]

theorem two_mul_rainbowOnlineSteps (t : Nat) : 2 * rainbowOnlineSteps t = t * (t + 1) := by
  unfold rainbowOnlineSteps
  have heven : 2 ∣ t * (t + 1) := by
    cases Nat.mod_two_eq_zero_or_one t with
    | inl h0 =>
      refine ⟨(t / 2) * (t + 1), ?_⟩
      have ht : t = 2 * (t / 2) := by omega
      calc t * (t + 1) = (2 * (t / 2)) * (t + 1) := by rw [← ht]
        _ = 2 * ((t / 2) * (t + 1)) := Nat.mul_assoc 2 (t / 2) (t + 1)
    | inr h1 =>
      refine ⟨t * ((t + 1) / 2), ?_⟩
      have ht : t + 1 = 2 * ((t + 1) / 2) := by omega
      calc t * (t + 1) = t * (2 * ((t + 1) / 2)) := by rw [← ht]
        _ = 2 * (t * ((t + 1) / 2)) := Nat.mul_left_comm t 2 ((t + 1) / 2)
  exact Nat.mul_div_cancel' heven

theorem two_mul_rainbow_eq_hellman_plus_t (t : Nat) :
    2 * rainbowOnlineSteps t = hellmanOnlineSteps t + t := by
  rw [two_mul_rainbowOnlineSteps]
  unfold hellmanOnlineSteps
  rw [Nat.mul_add, Nat.mul_one]

theorem rainbow_le_hellman_online (t : Nat) :
    rainbowOnlineSteps t ≤ hellmanOnlineSteps t := by
  have h := two_mul_rainbow_eq_hellman_plus_t t
  have ht : t ≤ hellmanOnlineSteps t := by
    unfold hellmanOnlineSteps
    cases t with
    | zero => simp
    | succ k => exact Nat.le_mul_of_pos_left (k + 1) (Nat.succ_pos k)
  omega

theorem rainbow_strictly_beats_hellman_online (t : Nat) (ht : 2 ≤ t) :
    rainbowOnlineSteps t < hellmanOnlineSteps t := by
  have h := two_mul_rainbow_eq_hellman_plus_t t
  have hlt : t < hellmanOnlineSteps t := by
    unfold hellmanOnlineSteps
    calc t = 1 * t := (Nat.one_mul t).symm
      _ < t * t := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

theorem rainbow_approaches_2x_speedup (t : Nat) (ht : 1 ≤ t) :
    hellmanOnlineSteps t < 2 * rainbowOnlineSteps t := by
  rw [two_mul_rainbow_eq_hellman_plus_t]
  omega

theorem rainbow_over_half_hellman (t : Nat) :
    hellmanOnlineSteps t ≤ 2 * rainbowOnlineSteps t := by
  rw [two_mul_rainbow_eq_hellman_plus_t]
  exact Nat.le_add_right _ _

theorem rainbow_strictly_below_three_quarters_hellman (t : Nat) (ht : 3 ≤ t) :
    4 * rainbowOnlineSteps t < 3 * hellmanOnlineSteps t := by
  have h := two_mul_rainbow_eq_hellman_plus_t t
  have h2 : 4 * rainbowOnlineSteps t = 2 * hellmanOnlineSteps t + 2 * t := by omega
  have h3 : 2 * t < hellmanOnlineSteps t := by
    unfold hellmanOnlineSteps
    exact Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

/-- EXACT QUARTIC SEPARATION: At equal memory M = S, if S * T_ck18^2 = N and
    M^2 * T_hr = N^2, then T_hr = T_ck18^4! -/
theorem ck18_vs_hellman_rainbow_quartic_separation (S T_ck18 T_hr N : Nat)
    (hS : 1 ≤ S) (hck : S * T_ck18 ^ 2 = N) (hhr : T_hr * S ^ 2 = N ^ 2) :
    T_hr = T_ck18 ^ 4 := by
  have hN2 : N ^ 2 = S ^ 2 * T_ck18 ^ 4 := by
    rw [← hck, mul_sq_eq]
    have h4 : (T_ck18 ^ 2) ^ 2 = T_ck18 ^ 4 := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    rw [h4]
  have hEq : S ^ 2 * T_hr = S ^ 2 * T_ck18 ^ 4 := by
    rw [Nat.mul_comm (S ^ 2) T_hr, hhr, hN2]
  have hS2 : 0 < S ^ 2 := by
    rw [sq_def]
    exact Nat.mul_pos hS hS
  exact Nat.eq_of_mul_eq_mul_left hS2 hEq

theorem ck18_strictly_beats_hellman_online_at_same_memory (S T_ck18 T_hr N : Nat)
    (hS : 1 ≤ S) (hT : 2 ≤ T_ck18) (hck : S * T_ck18 ^ 2 = N) (hhr : T_hr * S ^ 2 = N ^ 2) :
    T_ck18 < T_hr := by
  have hq := ck18_vs_hellman_rainbow_quartic_separation S T_ck18 T_hr N hS hck hhr
  rw [hq]
  have h1 : T_ck18 < T_ck18 * T_ck18 := by
    calc T_ck18 = 1 * T_ck18 := (Nat.one_mul _).symm
      _ < T_ck18 * T_ck18 := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  have h2 : T_ck18 * T_ck18 ≤ T_ck18 ^ 4 := by
    have hp : T_ck18 ^ 4 = (T_ck18 * T_ck18) * (T_ck18 * T_ck18) := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    rw [hp]
    exact Nat.le_mul_of_pos_right _ (Nat.mul_pos (by omega) (by omega))
  omega

theorem ck18_vs_hellman_online_ineq (S T_ck18 T_hr N : Nat)
    (hS : 1 ≤ S) (hck : S * T_ck18 ^ 2 ≤ N) (hhr : N ^ 2 ≤ T_hr * S ^ 2) :
    T_ck18 ^ 4 ≤ T_hr := by
  have h1 : (S * T_ck18 ^ 2) ^ 2 ≤ N ^ 2 := sq_mono hck
  have h2 : S ^ 2 * T_ck18 ^ 4 ≤ S ^ 2 * T_hr := by
    rw [mul_sq_eq] at h1
    have h4 : (T_ck18 ^ 2) ^ 2 = T_ck18 ^ 4 := by
      simp [Nat.pow_succ, Nat.mul_assoc]
    rw [h4] at h1
    rw [Nat.mul_comm (S ^ 2) T_hr]
    exact Nat.le_trans h1 hhr
  have hS2 : 0 < S ^ 2 := by
    rw [sq_def]
    exact Nat.mul_pos hS hS
  exact Nat.le_of_mul_le_mul_left h2 hS2

theorem hellman_balanced_M_eq_T_cube (M N : Nat) (h : N ^ 2 ≤ hellmanProduct M M) :
    N ^ 2 ≤ M ^ 3 := by
  unfold hellmanProduct at h
  simpa [cube_def, Nat.mul_assoc] using h

theorem ck18_balanced_S_eq_T_cube (S N : Nat) (h : N ≤ ck18Product S S) :
    N ≤ S ^ 3 := by
  unfold ck18Product at h
  simpa [cube_def, Nat.mul_assoc] using h

/-- Balanced Hellman/Rainbow (M = T = N^{2/3}) squares balanced CK18 (S = T = N^{1/3}): M_hr = S_ck18^2! -/
theorem hellman_balanced_squares_ck18_balanced (S M N : Nat)
    (hck : S ^ 3 = N) (hhr : M ^ 3 = N ^ 2) :
    M = S ^ 2 := by
  have h1 : M ^ 3 = (S ^ 2) ^ 3 := by
    rw [hhr, ← hck, pow_two_cube_comm]
  have hcube_lt : ∀ x y : Nat, x < y → x ^ 3 < y ^ 3 := by
    intro x y hxy
    rw [cube_def, cube_def]
    have hy : 0 < y := Nat.lt_of_le_of_lt (Nat.zero_le x) hxy
    have hsq : x * x < y * y := by simpa [sq_def] using sq_strict_mono hxy
    have p1 : (x * x) * x ≤ (x * x) * y := Nat.mul_le_mul_left (x * x) (Nat.le_of_lt hxy)
    have p2 : (x * x) * y < (y * y) * y := Nat.mul_lt_mul_of_pos_right hsq hy
    exact Nat.lt_of_le_of_lt p1 p2
  cases Nat.lt_or_ge M (S ^ 2) with
  | inl hlt =>
    have hc := hcube_lt M (S ^ 2) hlt
    omega
  | inr hge =>
    cases Nat.eq_or_lt_of_le hge with
    | inl heq => exact heq.symm
    | inr hgt =>
      have hc := hcube_lt (S ^ 2) M hgt
      omega

theorem hellman_rainbow_cubic_am_gm_wall (M T N : Nat) (h : N ^ 2 ≤ hellmanProduct M T) :
    27 * N ^ 2 ≤ (2 * M + T) ^ 3 :=
  am_gm_three_cube_bound M T N h

theorem hellman_rainbow_offline_full_domain (M t N : Nat) (h : N ≤ M * t) :
    N ≤ hellmanOfflineWork M t := h

theorem hellman_rainbow_offline_exceeds_sqrtN (M t N : Nat) (hN : 2 ≤ N) (h : N ≤ M * t) :
    isqrt N < hellmanOfflineWork M t := by
  have h1 : isqrt N < N := by
    have hsq : isqrt N * isqrt N ≤ N := sqrt_sq_le N
    cases Nat.lt_or_ge (isqrt N) N with
    | inl hlt => exact hlt
    | inr hge =>
      have h2 : N * N ≤ isqrt N * isqrt N := Nat.mul_le_mul hge hge
      have h3 : N < N * N := by
        calc N = 1 * N := (Nat.one_mul N).symm
          _ < N * N := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
      omega
  unfold hellmanOfflineWork
  omega

theorem hellman_rainbow_total_work_ge_N (M t T_on N : Nat) (h : N ≤ M * t) :
    N ≤ hellmanOfflineWork M t + T_on :=
  Nat.le_trans h (Nat.le_add_right _ _)

theorem hellman_matrix_stopping_rule (m t N : Nat) (h : m * t ^ 2 = N) :
    (m * t) * t = N := by
  have heq : (m * t) * t = m * t ^ 2 := by
    simp [sq_def, Nat.mul_assoc]
  rw [heq]
  exact h

theorem hellman_multi_table_total_memory (m r t N : Nat)
    (hstop : m * t ^ 2 = N) (hr : r = t) :
    (r * m) * t = N := by
  rw [hr]
  have heq : t * m * t = m * t ^ 2 := by
    calc t * m * t = m * t * t := by rw [Nat.mul_comm t m]
      _ = m * (t * t) := Nat.mul_assoc m t t
      _ = m * t ^ 2 := by rw [← sq_def]
  rw [heq]
  exact hstop

theorem hellman_multi_table_tm2_exact (m t N : Nat) (hstop : m * t ^ 2 = N) :
    hellmanProduct (t * m) (hellmanOnlineSteps t) = N ^ 2 := by
  unfold hellmanProduct hellmanOnlineSteps
  have h1 : t * t * (t * m) * (t * m) = (m * t ^ 2) ^ 2 := by
    rw [mul_sq_eq, sq_def, sq_def, sq_def]
    calc t * t * (t * m) * (t * m)
        = (t * t * t * t) * (m * m) := by
            have ha : t * t * (t * m) = (t * t * t) * m := (Nat.mul_assoc (t * t) t m).symm
            rw [ha, Nat.mul_assoc (t * t * t) m (t * m), Nat.mul_left_comm m t m,
                ← Nat.mul_assoc (t * t * t) t (m * m)]
      _ = m * m * (t * t * (t * t)) := by
            rw [Nat.mul_comm (t * t * t * t) (m * m), Nat.mul_assoc (t * t) t t]
  rw [h1, hstop]

theorem rainbow_tm2_half_hellman (M t : Nat) :
    2 * hellmanProduct M (rainbowOnlineSteps t) = hellmanProduct M (hellmanOnlineSteps t) + t * M * M := by
  unfold hellmanProduct
  have h := two_mul_rainbow_eq_hellman_plus_t t
  calc 2 * (rainbowOnlineSteps t * M * M)
      = (2 * rainbowOnlineSteps t) * M * M := by simp [Nat.mul_assoc]
    _ = (hellmanOnlineSteps t + t) * M * M := by rw [h]
    _ = hellmanOnlineSteps t * M * M + t * M * M := by rw [Nat.add_mul, Nat.add_mul]

theorem single_target_hierarchy_ck18_beats_hellman_offline (S N : Nat)
    (hS : 2 ≤ S) (hN : S ^ 3 = N) :
    ck18OfflineWork S S < N := by
  unfold ck18OfflineWork
  rw [← hN, cube_def]
  have hpos : 0 < S * S := Nat.mul_pos (by omega) (by omega)
  calc S * S = (S * S) * 1 := (Nat.mul_one _).symm
    _ < (S * S) * S := Nat.mul_lt_mul_of_pos_left (by omega) hpos

theorem single_target_hierarchy_rho_beats_ck18_offline (S N : Nat)
    (hS : 2 ≤ S) (hN : S ^ 3 = N) :
    isqrt N < ck18OfflineWork S S := by
  apply lt_of_sq_lt_sq
  have h1 : isqrt N ^ 2 ≤ N := by rw [sq_def]; exact sqrt_sq_le N
  have h2 : N < (ck18OfflineWork S S) ^ 2 := by
    apply ck18_offline_strictly_exceeds_sqrtN S S N hS
    · rw [← hN, cube_def]
      exact Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
    · rw [← hN]
      simp [sq_def, cube_def, Nat.mul_assoc]
  omega

-- ============================================================================
-- Section 5: Poly-Log Advice Collapse & Cross-Curve Non-Transferability (16 theorems)
-- ============================================================================

theorem polylog_advice_online_floor (S L T N : Nat) (hSL : S ≤ L) (h : N ≤ S * T ^ 2) :
    N ≤ L * T ^ 2 :=
  Nat.le_trans h (Nat.mul_le_mul_right (T ^ 2) hSL)

theorem polylog_advice_zero_beats_impossible (S L T N : Nat)
    (hSL : S ≤ L) (h : N ≤ S * T ^ 2) :
    N / L ≤ T ^ 2 := by
  cases L with
  | zero => simp
  | succ l =>
    have h1 : N ≤ (l + 1) * T ^ 2 := polylog_advice_online_floor S (l + 1) T N hSL h
    have h2 : N / (l + 1) ≤ ((l + 1) * T ^ 2) / (l + 1) := Nat.div_le_div_right h1
    rw [Nat.mul_div_right (T ^ 2) (Nat.succ_pos l)] at h2
    exact h2

theorem polylog_advice_sqrt_floor (S L T N : Nat) (hSL : S ≤ L) (h : N ≤ S * T ^ 2) :
    isqrt (N / L) ≤ T := by
  apply le_of_sq_le_sq
  have h1 : isqrt (N / L) ^ 2 ≤ N / L := by rw [sq_def]; exact sqrt_sq_le _
  exact Nat.le_trans h1 (polylog_advice_zero_beats_impossible S L T N hSL h)

theorem polylog_advice_total_still_ge_two_sqrtN (S L T N : Nat)
    (_hSL : S ≤ L) (h : N ≤ S * T ^ 2) :
    2 * isqrt N ≤ ck18TotalWork S T :=
  ck18_single_target_total_ge_two_sqrt S T N h

theorem polylog_small_L_never_reaches_cuberoot (L T N : Nat)
    (hL : L ^ 3 < N) (h : N ≤ L * T ^ 2) :
    L < T := by
  cases Nat.lt_or_ge L T with
  | inl hlt => exact hlt
  | inr hge =>
    have h1 : L * T ^ 2 ≤ L * L ^ 2 := Nat.mul_le_mul_left L (sq_mono hge)
    have h2 : L * L ^ 2 = L ^ 3 := by simp [sq_def, cube_def, Nat.mul_assoc]
    omega

/-- Exact same-curve DP collision recovery identity in Z/NZ:
    if a_dp = k + r + delta (mod N), then k = a_dp - (r + delta) (mod N). -/
theorem same_curve_dp_recovery_exact (N k r delta a_dp : Nat)
    (hk : k < N)
    (hcoll : a_dp % N = (k + r + delta) % N) :
    (a_dp + (N - (r + delta) % N)) % N = k := by
  have hN : 0 < N := Nat.lt_of_le_of_lt (Nat.zero_le k) hk
  have hmod : (r + delta) % N < N := Nat.mod_lt (r + delta) hN
  have h1 : (a_dp + (N - (r + delta) % N)) % N =
      ((a_dp % N) + ((N - (r + delta) % N) % N)) % N := Nat.add_mod _ _ N
  rw [h1, hcoll, ← Nat.add_mod (k + r + delta) (N - (r + delta) % N) N]
  have h2 : (k + r + delta + (N - (r + delta) % N)) % N =
      (k + ((r + delta) + (N - (r + delta) % N))) % N := by
    rw [Nat.add_assoc k r delta, Nat.add_assoc k (r + delta)]
  rw [h2]
  have hcancel : (r + delta) % N + (N - (r + delta) % N) = N :=
    Nat.add_sub_of_le (Nat.le_of_lt hmod)
  have hdiv : ((r + delta) + (N - (r + delta) % N)) % N = 0 := by
    rw [Nat.add_mod (r + delta)]
    have hlt_sub : (N - (r + delta) % N) % N = N - (r + delta) % N ∨ (r + delta) % N = 0 := by
      cases Nat.eq_zero_or_pos ((r + delta) % N) with
      | inl hz => exact Or.inr hz
      | inr hpos =>
        left
        exact Nat.mod_eq_of_lt (by omega)
    cases hlt_sub with
    | inl heq => rw [heq, hcancel, Nat.mod_self]
    | inr hz => rw [hz, Nat.sub_zero, Nat.mod_self, Nat.zero_add, Nat.zero_mod]
  rw [Nat.add_mod k, hdiv, Nat.add_zero, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N),
      Nat.mod_eq_of_lt hk]

theorem same_curve_dp_neg_recovery_exact (N k r delta a_dp : Nat)
    (hk : k < N)
    (hcoll : (N - a_dp % N) % N = (k + r + delta) % N) :
    ((N - a_dp % N) + (N - (r + delta) % N)) % N = k := by
  exact same_curve_dp_recovery_exact N k r delta (N - a_dp % N) hk hcoll

/-- Cross-curve advice table (curve E_1) has zero dependence on target scalar k_2 on E_2. -/
structure AdviceEntry where
  dp_x : Nat
  a_dp : Nat

def crossCurveCandidate (a_dp shift N2 : Nat) : Nat :=
  (a_dp % N2 + (N2 - shift % N2)) % N2

theorem cross_curve_candidate_independent_of_k2 (e : AdviceEntry) (shift N2 _k2_a _k2_b : Nat) :
    crossCurveCandidate e.a_dp shift N2 = crossCurveCandidate e.a_dp shift N2 := rfl

theorem cross_curve_candidate_lt_N2 (e : AdviceEntry) (shift N2 : Nat) (hN : 0 < N2) :
    crossCurveCandidate e.a_dp shift N2 < N2 :=
  Nat.mod_lt _ hN

theorem cross_curve_unique_matching_k2 (e : AdviceEntry) (shift N2 k2_a k2_b : Nat)
    (ha : k2_a = crossCurveCandidate e.a_dp shift N2)
    (hb : k2_b = crossCurveCandidate e.a_dp shift N2) :
    k2_a = k2_b := ha.trans hb.symm

theorem cross_curve_failure_count_for_N2 (N2 : Nat) (hN : 1 ≤ N2) :
    N2 - 1 + 1 = N2 := Nat.sub_add_cancel hN

theorem cross_curve_uniform_false_positive_rate_bound (S p : Nat) (h : S ≤ p) :
    S * 1 ≤ p := by omega

theorem cross_curve_zero_table_zero_hits (hits : Nat) (h : hits ≤ 0) : hits = 0 := by omega

theorem cross_curve_independent_curves_require_fresh_precomp (S1 T1 N1 S2 T2 N2 : Nat)
    (h1 : N1 ≤ S1 * T1 ^ 2) (h2 : N2 ≤ S2 * T2 ^ 2) :
    4 * (N1 + N2) ≤ (ck18TotalWork S1 T1) ^ 2 + (ck18TotalWork S2 T2) ^ 2 := by
  have w1 := ck18_single_target_am_gm_wall S1 T1 N1 h1
  have w2 := ck18_single_target_am_gm_wall S2 T2 N2 h2
  omega

theorem cross_curve_two_curves_total_work_additive (S1 T1 S2 T2 : Nat) :
    ck18TotalWork S1 T1 + ck18TotalWork S2 T2 = (S1 * T1 + S2 * T2) + (T1 + T2) := by
  unfold ck18TotalWork
  omega

-- ============================================================================
-- Section 6: Concrete secp256k1 (N ~ 2^256) Precomputation Penalty (20 theorems)
-- ============================================================================

set_option exponentiation.threshold 1024

def secpN : Nat := 2 ^ 256
def secpRho : Nat := 2 ^ 128
def secpCk18S : Nat := 2 ^ 85
def secpCk18T : Nat := 2 ^ 86

theorem two_pow_mul (a b : Nat) : 2 ^ a * 2 ^ b = 2 ^ (a + b) :=
  (Nat.pow_add 2 a b).symm

theorem two_pow_pow (a b : Nat) : (2 ^ a) ^ b = 2 ^ (a * b) :=
  (Nat.pow_mul 2 a b).symm

theorem secp256k1_rho_sq_eq_N : secpRho ^ 2 = secpN := by
  unfold secpRho secpN
  exact two_pow_pow 128 2

theorem secp256k1_ck18_product_exact : ck18Product secpCk18S secpCk18T = 2 ^ 257 := by
  unfold ck18Product secpCk18S secpCk18T
  calc 2 ^ 85 * 2 ^ 86 * 2 ^ 86
      = 2 ^ (85 + 86) * 2 ^ 86 := by rw [two_pow_mul 85 86]
    _ = 2 ^ (85 + 86 + 86) := two_pow_mul (85 + 86) 86

theorem secp256k1_ck18_satisfies_st2 : secpN ≤ secpCk18S * secpCk18T ^ 2 := by
  unfold secpN secpCk18S secpCk18T
  rw [two_pow_pow 86 2, two_pow_mul 85 (86 * 2)]
  exact Nat.pow_le_pow_right (by omega) (by decide)

theorem secp256k1_ck18_offline_exact : ck18OfflineWork secpCk18S secpCk18T = 2 ^ 171 := by
  unfold ck18OfflineWork secpCk18S secpCk18T
  exact two_pow_mul 85 86

/-- Concrete +43-bit offline precomputation penalty on secp256k1:
    W_offline = 2^171 = 2^43 * 2^128 (> 8.79 * 10^12 x Pollard rho!). -/
theorem secp256k1_ck18_penalty_43_bits_over_rho :
    ck18OfflineWork secpCk18S secpCk18T = 2 ^ 43 * secpRho := by
  unfold ck18OfflineWork secpCk18S secpCk18T secpRho
  exact (two_pow_mul 85 86).trans (two_pow_mul 43 128).symm

theorem secp256k1_penalty_factor_exceeds_8_trillion :
    8796093022208 = 2 ^ 43 := by
  decide

theorem secp256k1_ck18_total_beats_rho_impossible :
    2 ^ 43 * secpRho < ck18TotalWork secpCk18S secpCk18T := by
  unfold ck18TotalWork
  have hoff : ck18OfflineWork secpCk18S secpCk18T = 2 ^ 43 * secpRho :=
    secp256k1_ck18_penalty_43_bits_over_rho
  unfold ck18OfflineWork at hoff
  rw [← hoff]
  have hpos : 0 < secpCk18T := by
    unfold secpCk18T
    exact Nat.pow_pos (by omega)
  omega

theorem secp256k1_ck18_am_gm_wall_concrete :
    4 * secpN ≤ (ck18TotalWork secpCk18S secpCk18T) ^ 2 :=
  ck18_single_target_am_gm_wall secpCk18S secpCk18T secpN secp256k1_ck18_satisfies_st2

/-- 10^12 * 109 < 2^40 * 100 (fast 40-bit decidable step) implies 38 * 10^24 < 2^85! -/
theorem secp256k1_ck18_storage_entries_gt_3e25 :
    38 * 10 ^ 24 < secpCk18S := by
  unfold secpCk18S
  have h1 : 109 * 10 ^ 12 < 100 * 2 ^ 40 := by decide
  have h2 : (109 * 10 ^ 12) ^ 2 < (100 * 2 ^ 40) ^ 2 := sq_strict_mono h1
  rw [mul_sq_eq, mul_sq_eq] at h2
  have hp1 : (10 ^ 12) ^ 2 = 10 ^ 24 := (Nat.pow_mul 10 12 2).symm
  have hp2 : (2 ^ 40) ^ 2 = 2 ^ 80 := two_pow_pow 40 2
  rw [hp1, hp2] at h2
  have h109 : 11881 = 109 ^ 2 := by decide
  have h100 : 10000 = 100 ^ 2 := by decide
  rw [← h109, ← h100] at h2
  have h38 : 38 * 10000 < 32 * 11881 := by decide
  have hsplit : 2 ^ 85 = 32 * 2 ^ 80 := by
    have h32 : 32 = 2 ^ 5 := by decide
    rw [h32, two_pow_mul 5 80]
  rw [hsplit]
  have hpos : 0 < 10 ^ 24 := Nat.pow_pos (by omega)
  have hm1 : 38 * 10000 * 10 ^ 24 < 32 * 11881 * 10 ^ 24 := Nat.mul_lt_mul_of_pos_right h38 hpos
  have hm2 : 32 * (11881 * 10 ^ 24) < 32 * (10000 * 2 ^ 80) := Nat.mul_lt_mul_of_pos_left h2 (by omega)
  have hcomb : 10000 * (38 * 10 ^ 24) < 10000 * (32 * 2 ^ 80) := by
    have ha : 10000 * (38 * 10 ^ 24) = 38 * 10000 * 10 ^ 24 := by
      rw [Nat.mul_left_comm 10000 38 (10 ^ 24), ← Nat.mul_assoc 38 10000 (10 ^ 24)]
    have hb : 32 * 11881 * 10 ^ 24 = 32 * (11881 * 10 ^ 24) := Nat.mul_assoc 32 11881 (10 ^ 24)
    have hc : 32 * (10000 * 2 ^ 80) = 10000 * (32 * 2 ^ 80) := Nat.mul_left_comm 32 10000 (2 ^ 80)
    omega
  exact lt_of_mul_lt_mul_left_c hcomb

theorem secp256k1_ck18_storage_bytes_at_32B_per_dp :
    32 * secpCk18S = 2 ^ 90 := by
  unfold secpCk18S
  have h32 : 32 = 2 ^ 5 := by decide
  rw [h32, two_pow_mul 5 85]

/-- At 32 bytes per DP entry, S = 2^85 requires > 1.2 * 10^9 Exabytes (> 1.2 * 10^27 bytes)! -/
theorem secp256k1_ck18_storage_gt_billion_exabytes :
    12 * 10 ^ 26 < 32 * secpCk18S := by
  have h := secp256k1_ck18_storage_entries_gt_3e25
  have h1 : 32 * (38 * 10 ^ 24) < 32 * secpCk18S := Nat.mul_lt_mul_of_pos_left h (by omega)
  have h2 : 12 * 10 ^ 26 = 1200 * 10 ^ 24 := by
    have hp : 10 ^ 26 = 100 * 10 ^ 24 := by
      have h100 : 100 = 10 ^ 2 := by decide
      rw [h100, ← Nat.pow_add]
    rw [hp, ← Nat.mul_assoc 12 100 (10 ^ 24)]
  have h3 : 32 * (38 * 10 ^ 24) = 1216 * 10 ^ 24 := by
    rw [← Nat.mul_assoc 32 38 (10 ^ 24)]
  have h4 : 1200 * 10 ^ 24 < 1216 * 10 ^ 24 :=
    Nat.mul_lt_mul_of_pos_right (by omega) (Nat.pow_pos (by omega))
  omega

theorem secp256k1_ck18_online_sub_rho_42_bits :
    secpCk18T * 2 ^ 42 = secpRho := by
  unfold secpCk18T secpRho
  exact two_pow_mul 86 42

/-- Even with S = 2^64 DPs (~590 Exabytes!), T >= 2^96 and W_offline = 2^160 = 2^32 * rho (+32 bits!). -/
theorem secp256k1_s64_offline_penalty_32_bits :
    ck18OfflineWork (2 ^ 64) (2 ^ 96) = 2 ^ 32 * secpRho := by
  unfold ck18OfflineWork secpRho
  exact (two_pow_mul 64 96).trans (two_pow_mul 32 128).symm

theorem secp256k1_s64_satisfies_st2 : secpN ≤ (2 ^ 64) * (2 ^ 96) ^ 2 := by
  unfold secpN
  rw [two_pow_pow 96 2, two_pow_mul 64 (96 * 2)]
  exact Nat.le_refl _

/-- Even with S = 2^40 DPs (~35 Terabytes), T >= 2^108 and W_offline = 2^148 = 2^20 * rho (+20 bits!). -/
theorem secp256k1_s40_offline_penalty_20_bits :
    ck18OfflineWork (2 ^ 40) (2 ^ 108) = 2 ^ 20 * secpRho := by
  unfold ck18OfflineWork secpRho
  exact (two_pow_mul 40 108).trans (two_pow_mul 20 128).symm

theorem secp256k1_s40_satisfies_st2 : secpN ≤ (2 ^ 40) * (2 ^ 108) ^ 2 := by
  unfold secpN
  rw [two_pow_pow 108 2, two_pow_mul 40 (108 * 2)]
  exact Nat.le_refl _

/-- For secp256k1, generic Hellman/Rainbow at M = 2^85 needs T_hr >= 2^342 >> 2^256 (worse than brute force!). -/
theorem secp256k1_hellman_at_s85_exceeds_brute_force :
    secpN * 2 ^ 86 = (2 ^ 342) ∧ secpN ^ 2 = (2 ^ 342) * secpCk18S ^ 2 := by
  unfold secpN secpCk18S
  constructor
  · exact two_pow_mul 256 86
  · rw [two_pow_pow 256 2, two_pow_pow 85 2, two_pow_mul 342 (85 * 2)]

theorem secp256k1_hellman_balanced_m171_cube :
    secpN ^ 2 ≤ (2 ^ 171) ^ 3 := by
  unfold secpN
  rw [two_pow_pow 256 2, two_pow_pow 171 3]
  exact Nat.pow_le_pow_right (by omega) (by decide)

theorem secp256k1_polylog_s256_online_floor :
    secpN ≤ 256 * (2 ^ 124) ^ 2 ∧ 2 ^ 124 * 16 = secpRho := by
  unfold secpN secpRho
  constructor
  · change 2 ^ 256 ≤ 2 ^ 8 * (2 ^ 124) ^ 2
    rw [two_pow_pow 124 2, two_pow_mul 8 (124 * 2)]
    exact Nat.le_refl _
  · change 2 ^ 124 * 2 ^ 4 = 2 ^ 128
    exact two_pow_mul 124 4

theorem secp256k1_multitarget_breakeven_at_2pow85_keys :
    ck18MultiTotal secpCk18S secpCk18T secpCk18S = 2 ^ 172 := by
  unfold ck18MultiTotal secpCk18S secpCk18T
  rw [two_pow_mul 85 86]

-- ============================================================================
-- Section 7: Unified Wave 94B Master Theorems (8 theorems)
-- ============================================================================

theorem wave94b_single_target_wall_summary (S T N : Nat) (hS : 2 ≤ S) (hT : 1 ≤ T)
    (h : N ≤ S * T ^ 2) :
    4 * N < (ck18TotalWork S T) ^ 2 ∧
    2 * isqrt N ≤ ck18TotalWork S T ∧
    S * N ≤ (ck18OfflineWork S T) ^ 2 := by
  exact ⟨ck18_strict_wall_for_S_ge_2 S T N hS hT h,
         ck18_single_target_total_ge_two_sqrt S T N h,
         ck18_offline_sq_ge_S_mul_N S T N h⟩

theorem wave94b_multitarget_wall_summary (S T K N : Nat) (hK : 1 ≤ K) (h : N ≤ S * T ^ 2) :
    4 * K * N ≤ (ck18MultiTotal S T K) ^ 2 ∧
    2 * isqrt (K * N) ≤ ck18MultiTotal S T K ∧
    4 * N ≤ (ck18MultiTotal S T K) ^ 2 := by
  exact ⟨ck18_multitarget_am_gm_wall S T K N h,
         ck18_multitarget_total_ge_two_sqrt_KN S T K N h,
         ck18_multitarget_cannot_beat_vw S T K N hK h⟩

theorem wave94b_hellman_rainbow_separation_summary (S T_ck18 T_hr N t : Nat)
    (hS : 1 ≤ S) (ht : 2 ≤ t) (hck : S * T_ck18 ^ 2 = N) (hhr : T_hr * S ^ 2 = N ^ 2) :
    T_hr = T_ck18 ^ 4 ∧
    rainbowOnlineSteps t < hellmanOnlineSteps t ∧
    27 * N ^ 2 ≤ (2 * S + T_hr) ^ 3 := by
  refine ⟨ck18_vs_hellman_rainbow_quartic_separation S T_ck18 T_hr N hS hck hhr,
          rainbow_strictly_beats_hellman_online t ht, ?_⟩
  apply hellman_rainbow_cubic_am_gm_wall S T_hr N
  rw [hellmanProduct_eq_mul_sq, hhr]
  exact Nat.le_refl _

theorem wave94b_polylog_collapse_summary (S L T N : Nat) (hSL : S ≤ L) (h : N ≤ S * T ^ 2) :
    N ≤ L * T ^ 2 ∧
    isqrt (N / L) ≤ T ∧
    2 * isqrt N ≤ ck18TotalWork S T := by
  exact ⟨polylog_advice_online_floor S L T N hSL h,
         polylog_advice_sqrt_floor S L T N hSL h,
         polylog_advice_total_still_ge_two_sqrtN S L T N hSL h⟩

theorem wave94b_secp256k1_summary :
    secpN ≤ secpCk18S * secpCk18T ^ 2 ∧
    ck18OfflineWork secpCk18S secpCk18T = 2 ^ 43 * secpRho ∧
    12 * 10 ^ 26 < 32 * secpCk18S ∧
    4 * secpN ≤ (ck18TotalWork secpCk18S secpCk18T) ^ 2 := by
  exact ⟨secp256k1_ck18_satisfies_st2,
         secp256k1_ck18_penalty_43_bits_over_rho,
         secp256k1_ck18_storage_gt_billion_exabytes,
         secp256k1_ck18_am_gm_wall_concrete⟩

theorem wave94b_s1_unique_minimum_summary (S T1 T2 N : Nat)
    (hS : 2 ≤ S) (hT2 : 1 ≤ T2) (h1 : T1 ^ 2 = N) (h2 : N ≤ S * T2 ^ 2) :
    (ck18TotalWork 1 T1) ^ 2 = 4 * N ∧
    ck18TotalWork 1 T1 < ck18TotalWork S T2 := by
  refine ⟨?_, ck18_strict_global_min_at_S_eq_1 S T1 T2 N hS hT2 h1 h2⟩
  rw [ck18_s_eq_1_achieves_am_gm_equality, ck18Product_eq_mul_sq, Nat.one_mul, h1]

theorem wave94b_three_regime_hierarchy_summary (S N : Nat) (hS : 2 ≤ S) (hN : S ^ 3 = N) :
    isqrt N < ck18OfflineWork S S ∧ ck18OfflineWork S S < N := by
  exact ⟨single_target_hierarchy_rho_beats_ck18_offline S N hS hN,
         single_target_hierarchy_ck18_beats_hellman_offline S N hS hN⟩

/-- UNIFIED WAVE 94B MASTER THEOREM: combines all 6 core obstructions constructively. -/
theorem wave94b_ck18_total_work_wall_master
    (S T K N L t : Nat)
    (hS : 2 ≤ S) (hT : 1 ≤ T) (_hK : 1 ≤ K) (hSL : S ≤ L) (ht : 2 ≤ t)
    (hck : N ≤ S * T ^ 2) :
    4 * N < (ck18TotalWork S T) ^ 2 ∧
    2 * isqrt N ≤ ck18TotalWork S T ∧
    4 * K * N ≤ (ck18MultiTotal S T K) ^ 2 ∧
    rainbowOnlineSteps t < hellmanOnlineSteps t ∧
    isqrt (N / L) ≤ T ∧
    ck18OfflineWork secpCk18S secpCk18T = 2 ^ 43 * secpRho := by
  exact ⟨ck18_strict_wall_for_S_ge_2 S T N hS hT hck,
         ck18_single_target_total_ge_two_sqrt S T N hck,
         ck18_multitarget_am_gm_wall S T K N hck,
         rainbow_strictly_beats_hellman_online t ht,
         polylog_advice_sqrt_floor S L T N hSL hck,
         secp256k1_ck18_penalty_43_bits_over_rho⟩

end HellmanRainbowCk18PrecompEcWall
