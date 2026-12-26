/-!
  TmdTradeoff.lean
  Zero-dependency core Lean 4 (v4.34.1) proofs for RHO-ADVICE-AND-GRUMPY-20261222:
  1. Balanced store-all AM-GM product floor: M * T ≥ N → 4 * N ≤ (M + T)^2,
     with exact tightness when M = T and N = M^2.
  2. Advice-table amortization identity: P + K * T_on = K * (P / K + T_on) + P % K,
     and monotonicity in batch size K.
  3. Bernstein–Lange / Hellman TMD tradeoff product floor: for r = q * S * L and
     T_on = q + L, we have 4 * r ≤ T_on^2 * S.
-/

namespace TmdTradeoff

/-- Core AM-GM inequality over `Nat`: `4 * a * b ≤ (a + b)^2`. -/
theorem am_gm_nat (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    calc
      (a + b) * (a + b)
          = a * (a + b) + b * (a + b) := by rw [Nat.add_mul]
      _ = (a * a + a * b) + (b * a + b * b) := by rw [Nat.mul_add, Nat.mul_add]
      _ = a * a + 2 * (a * b) + b * b := by
            rw [Nat.mul_comm b a]
            omega
  -- Prove `2 * a * b ≤ a * a + b * b` by case split on `a ≤ b` vs `b ≤ a`.
  have hsq : ∀ x y : Nat, x ≤ y → 2 * (x * y) ≤ x * x + y * y := by
    intro x y hxy
    have ⟨d, hd⟩ : ∃ d, y = x + d := ⟨y - x, (Nat.add_sub_of_le hxy).symm⟩
    subst hd
    have hL : 2 * (x * (x + d)) = 2 * (x * x) + 2 * (x * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    have hR : x * x + (x + d) * (x + d) = 2 * (x * x) + 2 * (x * d) + d * d := by
      calc
        x * x + (x + d) * (x + d)
            = x * x + (x * (x + d) + d * (x + d)) := by rw [Nat.add_mul]
        _ = x * x + ((x * x + x * d) + (d * x + d * d)) := by rw [Nat.mul_add, Nat.mul_add]
        _ = 2 * (x * x) + 2 * (x * d) + d * d := by
              rw [Nat.mul_comm d x]
              omega
    omega
  have h2 : 2 * (a * b) ≤ a * a + b * b := by
    cases Nat.le_total a b with
    | inl hab => exact hsq a b hab
    | inr hba =>
      have := hsq b a hba
      rw [Nat.mul_comm b a] at this
      omega
  omega

/-- Balanced store-all AM-GM product floor: `N ≤ M * T → 4 * N ≤ (M + T)^2`,
    which is the squared form of `M + T ≥ 2 * sqrt(N)`. -/
theorem balanced_store_all_am_gm (M T N : Nat) (h : N ≤ M * T) :
    4 * N ≤ (M + T) * (M + T) := by
  have h4 : 4 * N ≤ 4 * (M * T) := Nat.mul_le_mul_left 4 h
  exact Nat.le_trans h4 (am_gm_nat M T)

/-- Exact tightness at the balanced point `M = T`: `4 * (M * M) = (M + M)^2`. -/
theorem balanced_store_all_tight (M : Nat) :
    4 * (M * M) = (M + M) * (M + M) := by
  symm
  calc
    (M + M) * (M + M)
        = M * (M + M) + M * (M + M) := by rw [Nat.add_mul]
    _ = (M * M + M * M) + (M * M + M * M) := by rw [Nat.mul_add]
    _ = 4 * (M * M) := by omega

/-- Advice-table amortization identity (integer Euclidean form):
    total work across `K` targets equals `K * (P / K + T_on) + P % K`. -/
theorem advice_amort_identity (P T_on K : Nat) :
    P + K * T_on = K * (P / K + T_on) + P % K := by
  have hdiv : K * (P / K) + P % K = P := Nat.div_add_mod P K
  rw [Nat.mul_add]
  omega

/-- Exact amortization identity when `K` divides the offline precomputation `P`:
    `cost_amort(K) = P / K + T_on` satisfies `K * cost_amort(K) = P + K * T_on`. -/
theorem advice_amort_exact (P T_on K : Nat) (hdvd : P % K = 0) :
    K * (P / K + T_on) = P + K * T_on := by
  have h := advice_amort_identity P T_on K
  omega

/-- Monotonicity of amortized advice-table cost in batch size `K`:
    reusing the table across more targets never increases `P / K + T_on`. -/
theorem advice_amort_mono (P T_on K1 K2 : Nat) (h1 : 0 < K1) (hle : K1 ≤ K2) :
    P / K2 + T_on ≤ P / K1 + T_on := by
  have hdiv : P / K2 ≤ P / K1 := Nat.div_le_div_left hle h1
  omega

/-- Bernstein–Lange / Hellman TMD tradeoff product floor:
    when `r = q * S * L` and `T_on = q + L`, we have `4 * r ≤ T_on^2 * S`. -/
theorem bl_tradeoff_floor (q S L : Nat) :
    4 * (q * S * L) ≤ (q + L) * (q + L) * S := by
  have h : 4 * (q * L) ≤ (q + L) * (q + L) := am_gm_nat q L
  have hmul : 4 * (q * L) * S ≤ (q + L) * (q + L) * S := Nat.mul_le_mul_right S h
  have hrew : 4 * (q * S * L) = 4 * (q * L) * S := by
    rw [Nat.mul_assoc q S L, Nat.mul_comm S L, ← Nat.mul_assoc q L S, Nat.mul_assoc 4 (q * L) S]
  rw [hrew]
  exact hmul

end TmdTradeoff
