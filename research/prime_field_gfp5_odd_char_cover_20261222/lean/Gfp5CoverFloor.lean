/-
  Gfp5CoverFloor.lean
  Zero-dependency core Lean 4 (v4.34.1) arithmetic & combinatorial invariants
  for GFP5-ODD-CHAR-COVER-20261222.
  No Mathlib, no sorry, standard axioms only.
-/

namespace Gfp5CoverFloor

/-- Degree of the Weil-restriction Frobenius polynomial P_W(T) = T^(2n) - t*T^n + p^n
    for a quintic extension F_{p^5}/F_p (n = 5). -/
def weilRestrictionDeg (n : Nat) : Nat := 2 * n

theorem weil_restriction_deg_5 : weilRestrictionDeg 5 = 10 := by
  rfl

/-- Local factorial definition (zero Mathlib dependency). -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem factorial_4_eq_24 : fact 4 = 24 := by
  rfl

theorem factorial_5_eq_120 : fact 5 = 120 := by
  rfl

/-- Exact divisibility: 24 divides any four consecutive natural numbers m*(m+1)*(m+2)*(m+3). -/
theorem dvd_24_consecutive4 (m : Nat) : 24 ∣ m * (m + 1) * (m + 2) * (m + 3) := by
  have h8 : 8 ∣ m * (m + 1) * (m + 2) * (m + 3) := by
    have hmod : m % 4 = 0 ∨ m % 4 = 1 ∨ m % 4 = 2 ∨ m % 4 = 3 := by omega
    rcases hmod with h | h | h | h
    · have e0 : m = 4 * (m / 4) := by omega
      have e2 : m + 2 = 2 * ((m + 2) / 2) := by omega
      refine ⟨(m / 4) * ((m + 2) / 2) * (m + 1) * (m + 3), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = m * (m + 2) * (m + 1) * (m + 3) := by ac_rfl
        _ = (4 * (m / 4)) * (2 * ((m + 2) / 2)) * (m + 1) * (m + 3) := by rw [← e0, ← e2]
        _ = 2 * (4 * ((m / 4) * ((m + 2) / 2) * (m + 1) * (m + 3))) := by ac_rfl
        _ = (2 * 4) * ((m / 4) * ((m + 2) / 2) * (m + 1) * (m + 3)) := by rw [← Nat.mul_assoc]
        _ = 8 * ((m / 4) * ((m + 2) / 2) * (m + 1) * (m + 3)) := by rfl
    · have e1 : m + 1 = 2 * ((m + 1) / 2) := by omega
      have e3 : m + 3 = 4 * ((m + 3) / 4) := by omega
      refine ⟨((m + 1) / 2) * ((m + 3) / 4) * m * (m + 2), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = (m + 1) * (m + 3) * m * (m + 2) := by ac_rfl
        _ = (2 * ((m + 1) / 2)) * (4 * ((m + 3) / 4)) * m * (m + 2) := by rw [← e1, ← e3]
        _ = 2 * (4 * (((m + 1) / 2) * ((m + 3) / 4) * m * (m + 2))) := by ac_rfl
        _ = (2 * 4) * (((m + 1) / 2) * ((m + 3) / 4) * m * (m + 2)) := by rw [← Nat.mul_assoc]
        _ = 8 * (((m + 1) / 2) * ((m + 3) / 4) * m * (m + 2)) := by rfl
    · have e0 : m = 2 * (m / 2) := by omega
      have e2 : m + 2 = 4 * ((m + 2) / 4) := by omega
      refine ⟨(m / 2) * ((m + 2) / 4) * (m + 1) * (m + 3), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = m * (m + 2) * (m + 1) * (m + 3) := by ac_rfl
        _ = (2 * (m / 2)) * (4 * ((m + 2) / 4)) * (m + 1) * (m + 3) := by rw [← e0, ← e2]
        _ = 2 * (4 * ((m / 2) * ((m + 2) / 4) * (m + 1) * (m + 3))) := by ac_rfl
        _ = (2 * 4) * ((m / 2) * ((m + 2) / 4) * (m + 1) * (m + 3)) := by rw [← Nat.mul_assoc]
        _ = 8 * ((m / 2) * ((m + 2) / 4) * (m + 1) * (m + 3)) := by rfl
    · have e1 : m + 1 = 4 * ((m + 1) / 4) := by omega
      have e3 : m + 3 = 2 * ((m + 3) / 2) := by omega
      refine ⟨((m + 1) / 4) * ((m + 3) / 2) * m * (m + 2), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = (m + 1) * (m + 3) * m * (m + 2) := by ac_rfl
        _ = (4 * ((m + 1) / 4)) * (2 * ((m + 3) / 2)) * m * (m + 2) := by rw [← e1, ← e3]
        _ = 2 * (4 * (((m + 1) / 4) * ((m + 3) / 2) * m * (m + 2))) := by ac_rfl
        _ = (2 * 4) * (((m + 1) / 4) * ((m + 3) / 2) * m * (m + 2)) := by rw [← Nat.mul_assoc]
        _ = 8 * (((m + 1) / 4) * ((m + 3) / 2) * m * (m + 2)) := by rfl
  have h3 : 3 ∣ m * (m + 1) * (m + 2) * (m + 3) := by
    have hmod : m % 3 = 0 ∨ m % 3 = 1 ∨ m % 3 = 2 := by omega
    rcases hmod with h | h | h
    · have e : m = 3 * (m / 3) := by omega
      refine ⟨(m / 3) * (m + 1) * (m + 2) * (m + 3), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = (3 * (m / 3)) * (m + 1) * (m + 2) * (m + 3) := by rw [← e]
        _ = 3 * ((m / 3) * (m + 1) * (m + 2) * (m + 3)) := by ac_rfl
    · have e : m + 2 = 3 * ((m + 2) / 3) := by omega
      refine ⟨((m + 2) / 3) * m * (m + 1) * (m + 3), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = (m + 2) * m * (m + 1) * (m + 3) := by ac_rfl
        _ = (3 * ((m + 2) / 3)) * m * (m + 1) * (m + 3) := by rw [← e]
        _ = 3 * (((m + 2) / 3) * m * (m + 1) * (m + 3)) := by ac_rfl
    · have e : m + 1 = 3 * ((m + 1) / 3) := by omega
      refine ⟨((m + 1) / 3) * m * (m + 2) * (m + 3), ?_⟩
      calc m * (m + 1) * (m + 2) * (m + 3)
          = (m + 1) * m * (m + 2) * (m + 3) := by ac_rfl
        _ = (3 * ((m + 1) / 3)) * m * (m + 2) * (m + 3) := by rw [← e]
        _ = 3 * (((m + 1) / 3) * m * (m + 2) * (m + 3)) := by ac_rfl
  obtain ⟨a, ha⟩ := h8
  obtain ⟨b, hb⟩ := h3
  have hmod : a % 3 = 0 ∨ a % 3 = 1 ∨ a % 3 = 2 := by omega
  rcases hmod with h | h | h
  · refine ⟨a / 3, ?_⟩
    omega
  · omega
  · omega

/-- Number of 4-multisets from m items: m*(m+1)*(m+2)*(m+3) / 24. -/
def multiset4 (m : Nat) : Nat :=
  m * (m + 1) * (m + 2) * (m + 3) / 24

theorem multiset4_mul_24 (m : Nat) : 24 * multiset4 m = m * (m + 1) * (m + 2) * (m + 3) :=
  Nat.mul_div_cancel' (dvd_24_consecutive4 m)

/-- Under the Weil-restriction dimension floor g >= 5, the Gaudry-Thome-Theriault-Diem
    index-calculus exponent (2 - 2/g) satisfies:
      (a) 2 - 2/g >= 8/5 = 1.6  (clearing denominator: 5 * (2*g - 2) >= 8 * g), and
      (b) 2 - 2/g < 5/2 = 2.5   (clearing denominator: 2 * (2*g - 2) < 5 * g). -/
theorem diem_g_floor_lower_bound (g : Nat) (hg : g ≥ 5) : 5 * (2 * g - 2) ≥ 8 * g := by
  omega

theorem diem_g_floor_below_rho_asymptotic (g : Nat) (hg : g ≥ 1) : 2 * (2 * g - 2) < 5 * g := by
  omega

/-- Exact integer arithmetic for the JV (n-1) full-ECDLP crossover at p = 2^64 - 2^32 + 1
    against Pollard rho bound sqrt(p^5) ~ 2^160:
      24 * p^2 * 2^27 < 2^160 < 24 * p^2 * 2^28. -/
def goldilocksP : Nat := 2 ^ 64 - 2 ^ 32 + 1

theorem jv_n_minus_1_crossover_lower :
    24 * goldilocksP * goldilocksP * (2 ^ 27) < 2 ^ 160 := by
  decide

theorem jv_n_minus_1_crossover_upper :
    2 ^ 160 < 24 * goldilocksP * goldilocksP * (2 ^ 28) := by
  decide

end Gfp5CoverFloor
