/-!
# HNP Lattice Membership Identity (Core Lean 4, zero dependencies)

Formalizes the exact algebraic identity underlying the Kannan-embedding
Hidden Number Problem (HNP) lattice in `HNP-NONCE-LEAK-CONTROL-20261222`:

1. From the ECDSA congruence `s * k - z - r * d ≡ 0 (mod n)` and a modular
   inverse `s * s_inv ≡ 1 (mod n)`, multiplying by `s_inv` yields
   `k ≡ (s_inv * r) * d + (s_inv * z) (mod n)`.
2. Centering by midpoint `K` with `t = s_inv * r` and `u = s_inv * z - K`
   gives an exact integer quotient `q : Int` such that
   `q * n + d * t + u = k - K`.
3. Scaling by `S : Int` places the target vector
   `(S * (k_0 - K), ..., S * (k_{m-1} - K), d, n)`
   inside the integer span of the Kannan-embedding lattice basis rows.
-/

namespace HnpLattice

/-- Congruence modulo `n` over `Int`: `n` divides `a - b`. -/
def ModEq (n a b : Int) : Prop :=
  ∃ q : Int, a - b = q * n

theorem modEq_refl (n a : Int) : ModEq n a a :=
  ⟨0, by simp⟩

theorem modEq_of_dvd (n a b : Int) (h : n ∣ (a - b)) : ModEq n a b := by
  rcases h with ⟨q, hq⟩
  exact ⟨q, by rw [hq, Int.mul_comm]⟩

theorem modEq_symm {n a b : Int} (h : ModEq n a b) : ModEq n b a := by
  rcases h with ⟨q, hq⟩
  refine ⟨-q, ?_⟩
  rw [Int.neg_mul]
  omega

theorem modEq_trans {n a b c : Int} (h1 : ModEq n a b) (h2 : ModEq n b c) :
    ModEq n a c := by
  rcases h1 with ⟨q1, hq1⟩
  rcases h2 with ⟨q2, hq2⟩
  refine ⟨q1 + q2, ?_⟩
  rw [Int.add_mul]
  omega

theorem modEq_mul_left {n a b c : Int} (h : ModEq n a b) :
    ModEq n (c * a) (c * b) := by
  rcases h with ⟨q, hq⟩
  refine ⟨c * q, ?_⟩
  calc
    c * a - c * b = c * (a - b) := by rw [← Int.mul_sub]
    _ = c * (q * n) := by rw [hq]
    _ = (c * q) * n := by rw [Int.mul_assoc]

/-- Core ECDSA-to-HNP reduction:
    if `s * k - z - r * d ≡ 0 (mod n)` and `s_inv * s ≡ 1 (mod n)`, then
    `k ≡ (s_inv * r) * d + (s_inv * z) (mod n)`. -/
theorem ecdsa_to_hnp_modEq
    (n s sInv k z r d : Int)
    (h_sig : ModEq n (s * k - z - r * d) 0)
    (h_inv : ModEq n (sInv * s) 1) :
    ModEq n k ((sInv * r) * d + sInv * z) := by
  rcases h_sig with ⟨q1, hq1⟩
  rcases h_inv with ⟨q2, hq2⟩
  refine ⟨sInv * q1 - q2 * k, ?_⟩
  have h1 : s * k - z - r * d = q1 * n := by omega
  have h2 : sInv * s - 1 = q2 * n := by omega
  have hstep :
      sInv * (s * k - z - r * d) - (sInv * s - 1) * k =
      k - ((sInv * r) * d + sInv * z) := by
    calc
      sInv * (s * k - z - r * d) - (sInv * s - 1) * k
          = (sInv * (s * k) - sInv * z - sInv * (r * d)) - ((sInv * s) * k - 1 * k) := by
              rw [Int.mul_sub, Int.mul_sub, Int.sub_mul]
      _ = ((sInv * s) * k - sInv * z - (sInv * r) * d) - ((sInv * s) * k - k) := by
              rw [Int.mul_assoc sInv s k, Int.mul_assoc sInv r d, Int.one_mul]
      _ = k - ((sInv * r) * d + sInv * z) := by omega
  rw [← hstep, h1, h2]
  calc
    sInv * (q1 * n) - q2 * n * k
        = (sInv * q1) * n - (q2 * k) * n := by
            rw [Int.mul_assoc sInv q1 n]
            have : q2 * n * k = q2 * k * n := by
              rw [Int.mul_assoc q2 n k, Int.mul_comm n k, ← Int.mul_assoc q2 k n]
            rw [this]
    _ = (sInv * q1 - q2 * k) * n := by rw [← Int.sub_mul]

/-- Exact integer witness identity after centering by `K`:
    if `k ≡ t * d + a (mod n)` and `u = a - K`, then there exists `q : Int`
    such that `q * n + d * t + u = k - K`. -/
theorem hnp_centered_witness
    (n k t d a K : Int)
    (h : ModEq n k (t * d + a)) :
    ∃ q : Int, q * n + d * t + (a - K) = k - K := by
  rcases h with ⟨q, hq⟩
  refine ⟨q, ?_⟩
  have hdt : d * t = t * d := Int.mul_comm d t
  omega

/-- Scaled Kannan lattice coordinate identity for a single signature row. -/
theorem kannan_scaled_coord
    (S q n d t u k K : Int)
    (hw : q * n + d * t + u = k - K) :
    q * (S * n) + d * (S * t) + 1 * (S * u) = S * (k - K) := by
  rw [Int.one_mul]
  calc
    q * (S * n) + d * (S * t) + S * u
        = S * (q * n) + S * (d * t) + S * u := by
            have h1 : q * (S * n) = S * (q * n) := by
              rw [← Int.mul_assoc, Int.mul_comm q S, Int.mul_assoc]
            have h2 : d * (S * t) = S * (d * t) := by
              rw [← Int.mul_assoc, Int.mul_comm d S, Int.mul_assoc]
            rw [h1, h2]
    _ = S * (q * n + d * t + u) := by
            rw [← Int.mul_add, ← Int.mul_add]
    _ = S * (k - K) := by rw [hw]

/-- Combined Kannan-embedding target vector theorem:
    for each signature index `i`, the linear combination
    `q_i * r_i + d * r_d + 1 * r_e` matches `S * (k_i - K)`,
    while the scalar coordinate is `d` and the embedding coordinate is `n`. -/
theorem kannan_embedding_membership
    (m : Nat) (S n d K : Int)
    (s sInv k z r : Fin m → Int)
    (h_sig : ∀ i, ModEq n (s i * k i - z i - r i * d) 0)
    (h_inv : ∀ i, ModEq n (sInv i * s i) 1) :
    (∀ i, ∃ q : Int,
      q * (S * n) + d * (S * (sInv i * r i)) + 1 * (S * (sInv i * z i - K)) =
        S * (k i - K)) ∧
    (d * 1 + 1 * 0 = d) ∧
    (d * 0 + 1 * n = n) := by
  refine ⟨?_, by omega, by omega⟩
  intro i
  have hmod := ecdsa_to_hnp_modEq n (s i) (sInv i) (k i) (z i) (r i) d (h_sig i) (h_inv i)
  rcases hnp_centered_witness n (k i) (sInv i * r i) d (sInv i * z i) K hmod with ⟨q, hq⟩
  exact ⟨q, kannan_scaled_coord S q n d (sInv i * r i) (sInv i * z i - K) (k i) K hq⟩

#print axioms HnpLattice.ecdsa_to_hnp_modEq
#print axioms HnpLattice.kannan_embedding_membership

end HnpLattice
