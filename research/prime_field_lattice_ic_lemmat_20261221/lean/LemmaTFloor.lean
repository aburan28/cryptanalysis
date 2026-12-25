/-!
# Lemma T: Target-Free Relation-Source Cost Floors (Core Lean 4)

Zero-dependency proofs of the two cost-floor inequalities used by
`LATTICE-IC-LEMMA-T-20261221` (`LEAD-ICP-lattice-ic-relation-construction`):

1. **AM-GM Floor (`lemma_t_am_gm_nat`)**:
   Whenever a factor base of size `B` and online target-connection cost `T`
   satisfy `r ≤ B * T`, we have `4 * r ≤ (B + T) ^ 2` (i.e., `B + T ≥ 2 √r`).

2. **Quadratic-LA Coupled Floor (`lemma_t_quadratic_la_tight_nat` and
   `lemma_t_quadratic_la_nat`)**:
   Whenever `r ≤ B * T` and total cost is `C = B^2 + T` (quadratic linear
   algebra over the factor base), we have `4 * r ^ 2 ≤ C ^ 3` and
   `r ^ 2 ≤ C ^ 3` (i.e., `C ≥ 4^(1/3) * r^(2/3)`).
-/

namespace LemmaTFloor

/-- Helper: `4 * (x * (x + d)) ≤ (2 * x + d) ^ 2`. -/
private theorem four_mul_self_add_le (x d : Nat) :
    4 * (x * (x + d)) ≤ (2 * x + d) ^ 2 := by
  have hlhs : 4 * (x * (x + d)) = 4 * (x * x) + 4 * (x * d) := by
    rw [Nat.mul_add, Nat.mul_add]
  have hrhs : (2 * x + d) ^ 2 = 4 * (x * x) + 4 * (x * d) + d * d := by
    rw [Nat.pow_two, Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have h1 : (2 * x) * (2 * x) = 4 * (x * x) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    have h2 : (2 * x) * d = 2 * (x * d) := by
      simp only [Nat.mul_assoc]
    have h3 : d * (2 * x) = 2 * (x * d) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [h1, h2, h3]
    omega
  rw [hlhs, hrhs]
  exact Nat.le_add_right _ _

/-- Helper: for any `B T : Nat`, `4 * (B * T) ≤ (B + T) ^ 2`. -/
theorem four_mul_le_add_sq (B T : Nat) : 4 * (B * T) ≤ (B + T) ^ 2 := by
  by_cases h : B ≤ T
  · have hT : T = B + (T - B) := by omega
    rw [hT, show B + (B + (T - B)) = 2 * B + (T - B) by omega]
    exact four_mul_self_add_le B (T - B)
  · have hB : B = T + (B - T) := by omega
    rw [hB, Nat.mul_comm (T + (B - T)) T,
        show T + (B - T) + T = 2 * T + (B - T) by omega]
    exact four_mul_self_add_le T (B - T)

/-- **Lemma T (AM-GM Cost Floor).**
For any `r, B, T : Nat` with `r ≤ B * T`, we have `4 * r ≤ (B + T) ^ 2`. -/
theorem lemma_t_am_gm_nat (r B T : Nat) (h : r ≤ B * T) :
    4 * r ≤ (B + T) ^ 2 :=
  Nat.le_trans (Nat.mul_le_mul_left 4 h) (four_mul_le_add_sq B T)

/-- Helper: expansion of `(2 * x + d) ^ 3`. -/
private theorem cube_two_x_add_d (x d : Nat) :
    (2 * x + d) ^ 3 =
      8 * (x * x * x) + 12 * (x * x * d) + 6 * (x * d * d) + d * d * d := by
  have hsq : (2 * x + d) ^ 2 = 4 * (x * x) + 4 * (x * d) + d * d := by
    rw [Nat.pow_two, Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have h1 : (2 * x) * (2 * x) = 4 * (x * x) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    have h2 : (2 * x) * d = 2 * (x * d) := by
      simp only [Nat.mul_assoc]
    have h3 : d * (2 * x) = 2 * (x * d) := by
      simp only [Nat.mul_assoc, Nat.mul_left_comm, Nat.mul_comm]
    rw [h1, h2, h3]
    omega
  calc
    (2 * x + d) ^ 3 = (2 * x + d) ^ 2 * (2 * x + d) := by
      rw [Nat.pow_succ]
    _ = (4 * (x * x) + 4 * (x * d) + d * d) * (2 * x + d) := by rw [hsq]
    _ = 8 * (x * x * x) + 12 * (x * x * d) + 6 * (x * d * d) + d * d * d := by
      rw [Nat.add_mul, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
      have a1 : 4 * (x * x) * (2 * x) = 8 * (x * x * x) := by ac_rfl
      have a2 : 4 * (x * x) * d = 4 * (x * x * d) := by ac_rfl
      have a3 : 4 * (x * d) * (2 * x) = 8 * (x * x * d) := by ac_rfl
      have a4 : 4 * (x * d) * d = 4 * (x * d * d) := by ac_rfl
      have a5 : d * d * (2 * x) = 2 * (x * d * d) := by ac_rfl
      rw [a1, a2, a3, a4, a5]
      omega

/-- Helper: for any `u v : Nat`, `4 * (u * (v ^ 2)) ≤ (u + v) ^ 3`. -/
theorem four_mul_u_v_sq_le_cube (u v : Nat) : 4 * (u * (v ^ 2)) ≤ (u + v) ^ 3 := by
  by_cases h : v ≤ u
  · let d := u - v
    have hu : u = v + d := by omega
    rw [hu, show v + d + v = 2 * v + d by omega, cube_two_x_add_d v d]
    have hlhs : 4 * ((v + d) * v ^ 2) = 4 * (v * v * v) + 4 * (v * v * d) := by
      rw [Nat.pow_two, Nat.add_mul, Nat.mul_add]
      have h1 : d * (v * v) = v * v * d := by
        simp only [Nat.mul_assoc, Nat.mul_comm]
      have h2 : v * (v * v) = v * v * v := by
        simp only [Nat.mul_assoc]
      rw [h1, h2]
    rw [hlhs]
    omega
  · let d := v - u
    have hv : v = u + d := by omega
    rw [hv, show u + (u + d) = 2 * u + d by omega, cube_two_x_add_d u d]
    have hlhs :
        4 * (u * (u + d) ^ 2) =
          4 * (u * u * u) + 8 * (u * u * d) + 4 * (u * d * d) := by
      rw [Nat.pow_two, Nat.add_mul]
      simp only [Nat.mul_add]
      have a1 : u * (u * u) = u * u * u := by ac_rfl
      have a2 : u * (u * d) = u * u * d := by ac_rfl
      have a3 : u * (d * u) = u * u * d := by ac_rfl
      have a4 : u * (d * d) = u * d * d := by ac_rfl
      rw [a1, a2, a3, a4]
      omega
    rw [hlhs]
    omega

/-- **Lemma T (Quadratic-LA Coupled Floor, sharp form).**
Whenever `r ≤ B * T` and `C = B ^ 2 + T`, we have `4 * r ^ 2 ≤ C ^ 3`. -/
theorem lemma_t_quadratic_la_tight_nat (r B T : Nat) (h : r ≤ B * T) :
    4 * (r ^ 2) ≤ (B ^ 2 + T) ^ 3 := by
  have hr2 : r ^ 2 ≤ (B * T) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_le_mul h h
  have hbt : (B * T) ^ 2 = B ^ 2 * T ^ 2 := by
    simp only [Nat.pow_two, Nat.mul_left_comm, Nat.mul_comm]
  calc
    4 * (r ^ 2) ≤ 4 * ((B * T) ^ 2) := Nat.mul_le_mul_left 4 hr2
    _ = 4 * (B ^ 2 * T ^ 2) := by rw [hbt]
    _ ≤ (B ^ 2 + T) ^ 3 := four_mul_u_v_sq_le_cube (B ^ 2) T

/-- **Lemma T (Quadratic-LA Coupled Floor, standard form).**
Whenever `r ≤ B * T` and `C = B ^ 2 + T`, we have `r ^ 2 ≤ C ^ 3`. -/
theorem lemma_t_quadratic_la_nat (r B T : Nat) (h : r ≤ B * T) :
    r ^ 2 ≤ (B ^ 2 + T) ^ 3 := by
  have htight := lemma_t_quadratic_la_tight_nat r B T h
  omega

/-- Concrete non-vacuous sanity check for `r = 65537, B = 256, T = 257`. -/
theorem concrete_check_65537 :
    4 * 65537 ≤ (256 + 257) ^ 2 ∧ 65537 ^ 2 ≤ (256 ^ 2 + 257) ^ 3 := by
  refine ⟨lemma_t_am_gm_nat 65537 256 257 (by decide),
          lemma_t_quadratic_la_nat 65537 256 257 (by decide)⟩

end LemmaTFloor
