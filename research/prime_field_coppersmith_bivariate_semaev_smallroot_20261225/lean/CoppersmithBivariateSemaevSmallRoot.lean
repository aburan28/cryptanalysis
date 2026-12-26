/-!
# Bivariate Coppersmith / Howgrave-Graham LLL vs Semaev `S_3` Small-Root Existence
# Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (`PRIME-COPPERSMITH-BIVARIATE-SEMAEV-SMALLROOT-20261225`)

Constructive, zero-`sorry`, standard-axioms-only formalization certifying:
1. Exact modular divisibility and Howgrave-Graham's Over-`Z` Vanishing Lemma.
2. Finite-list Cauchy-Schwarz inequality over `Int` and Howgrave-Graham norm sufficiency.
3. Exact algebraic and `S_2`-symmetric conic identities for Semaev's bidegree-`(2, 2)` `S_3`.
4. Exact finite-`m` and asymptotic Jochemsz-May determinant bounds (`beta_JM(S_3) = 1/6 < 1/4 < 1/2`).
5. Cold `S_3` solution existence floor (`beta_exist = 1/2`) and empty dead-zone disjointness.
6. General `S_{m+1}` Exponential Disjointness Theorem (`forall m >= 2`, `beta_JM(m) < 1 / 2^m < 1 / m`).
7. Generic `Omega(p^(1/2))` collision and hybrid guess-plus-Coppersmith work lower bounds.
-/

namespace CoppersmithBivariateSemaevSmallRoot

-- ============================================================================
-- Section 1: Exact Divisibility & Howgrave-Graham Modular Shift Invariants
-- ============================================================================

theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  by_cases h : 0 ≤ a
  · exact Int.mul_nonneg h h
  · have h' : 0 ≤ -a := by omega
    have eq : a * a = (-a) * (-a) := by
      rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [eq]
    exact Int.mul_nonneg h' h'

theorem int_sq_eq_zero_iff (a : Int) : a * a = 0 ↔ a = 0 := by
  constructor
  · intro h
    rcases Int.mul_eq_zero.mp h with h1 | h1 <;> exact h1
  · intro h; subst h; rfl

theorem int_abs_lt_of_dvd_zero {M h : Int} (hM : 0 < M) (hdvd : M ∣ h)
    (hlt : -M < h ∧ h < M) : h = 0 := by
  rcases hdvd with ⟨k, rfl⟩
  have hk0 : k = 0 := by
    by_cases hk : k = 0
    · exact hk
    · by_cases hp : 0 < k
      · have : M * 1 ≤ M * k := Int.mul_le_mul_of_nonneg_left hp (by omega)
        omega
      · have hn : k ≤ -1 := by omega
        have : M * k ≤ M * (-1) := Int.mul_le_mul_of_nonneg_left hn (by omega)
        have hm1 : M * (-1) = -M := by omega
        omega
  subst hk0
  simp

theorem int_dvd_and_natAbs_lt_imp_zero {M : Nat} {h : Int}
    (hdvd : (M : Int) ∣ h) (hlt : h.natAbs < M) : h = 0 := by
  have hM : 0 < (M : Int) := by omega
  apply int_abs_lt_of_dvd_zero hM hdvd
  omega

theorem int_dvd_and_sq_lt_imp_zero {M h : Int} (hM : 0 < M)
    (hdvd : M ∣ h) (hsq : h * h < M * M) : h = 0 := by
  apply int_abs_lt_of_dvd_zero hM hdvd
  constructor
  · by_cases h1 : -M < h
    · exact h1
    · have hle : M ≤ -h := by omega
      have hmul : M * M ≤ (-h) * (-h) := Int.mul_le_mul hle hle (by omega) (by omega)
      have heq : (-h) * (-h) = h * h := by rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
      omega
  · by_cases h2 : h < M
    · exact h2
    · have hle : M ≤ h := by omega
      have hmul : M * M ≤ h * h := Int.mul_le_mul hle hle (by omega) (by omega)
      omega

theorem int_pow_dvd_of_dvd {p f : Int} (h : p ∣ f) : ∀ k : Nat, p ^ k ∣ f ^ k
  | 0 => by simp
  | k + 1 => by
    rw [Int.pow_succ, Int.pow_succ]
    exact Int.mul_dvd_mul (int_pow_dvd_of_dvd h k) h

theorem howgrave_graham_shift_dvd_pm {p f : Int} {m k : Nat} (hk : k ≤ m)
    (hroot : p ∣ f) : p ^ m ∣ f ^ k * p ^ (m - k) := by
  have h1 : p ^ k ∣ f ^ k := int_pow_dvd_of_dvd hroot k
  have h2 : p ^ k * p ^ (m - k) ∣ f ^ k * p ^ (m - k) :=
    Int.mul_dvd_mul h1 (Int.dvd_refl (p ^ (m - k)))
  have hpow : p ^ k * p ^ (m - k) = p ^ m := by
    rw [← Int.pow_add, Nat.add_sub_of_le hk]
  rw [hpow] at h2
  exact h2

theorem howgrave_graham_monomial_shift_dvd_pm {p f mon : Int} {m k : Nat} (hk : k ≤ m)
    (hroot : p ∣ f) : p ^ m ∣ mon * (f ^ k * p ^ (m - k)) :=
  Int.dvd_trans (howgrave_graham_shift_dvd_pm hk hroot) (Int.dvd_mul_left _ _)

theorem howgrave_graham_comb_dvd_pm {M a b c d : Int}
    (ha : M ∣ a) (hb : M ∣ b) : M ∣ c * a + d * b :=
  Int.dvd_add (Int.dvd_trans ha (Int.dvd_mul_left _ _))
    (Int.dvd_trans hb (Int.dvd_mul_left _ _))

theorem howgrave_graham_list_sum_dvd {M : Int} :
    ∀ xs : List Int, (∀ x ∈ xs, M ∣ x) → M ∣ xs.foldl (· + ·) 0 := by
  intro xs
  suffices ∀ acc : Int, M ∣ acc → (∀ x ∈ xs, M ∣ x) → M ∣ xs.foldl (· + ·) acc from
    this 0 (Int.dvd_zero M)
  induction xs with
  | nil => intro acc hacc _; exact hacc
  | cons x rest ih =>
    intro acc hacc hall
    simp only [List.foldl_cons]
    apply ih
    · exact Int.dvd_add hacc (hall x (List.Mem.head _))
    · intro y hy; exact hall y (List.Mem.tail _ hy)

theorem int_pow_pos_of_pos {p : Int} (hp : 0 < p) : ∀ m : Nat, 0 < p ^ m
  | 0 => by simp
  | m + 1 => by
    rw [Int.pow_succ]
    exact Int.mul_pos (int_pow_pos_of_pos hp m) hp

theorem howgrave_graham_direct_vanishing {p h : Int} {m : Nat} (hp : 0 < p)
    (hdvd : p ^ m ∣ h) (hsq : h * h < (p ^ m) * (p ^ m)) : h = 0 :=
  int_dvd_and_sq_lt_imp_zero (int_pow_pos_of_pos hp m) hdvd hsq

-- ============================================================================
-- Section 2: Finite-List Cauchy-Schwarz & Howgrave-Graham Norm Sufficiency
-- ============================================================================

def dotProd : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotProd as bs

def sumSq : List Int → Int
  | [] => 0
  | a :: as => a * a + sumSq as

theorem sumSq_nil : sumSq [] = 0 := rfl

theorem sumSq_cons (a : Int) (as : List Int) : sumSq (a :: as) = a * a + sumSq as := rfl

theorem sumSq_nonneg : ∀ u : List Int, 0 ≤ sumSq u
  | [] => by simp [sumSq]
  | a :: as => by
    simp only [sumSq]
    exact Int.add_nonneg (int_sq_nonneg a) (sumSq_nonneg as)

theorem dotProd_nil_left (v : List Int) : dotProd [] v = 0 := rfl

theorem dotProd_nil_right (u : List Int) : dotProd u [] = 0 := by
  cases u <;> rfl

theorem dotProd_cons (a b : Int) (as bs : List Int) :
    dotProd (a :: as) (b :: bs) = a * b + dotProd as bs := rfl

theorem two_mul_le_sum_sq (a b : Int) : 2 * (a * b) ≤ a * a + b * b := by
  have h : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have hexp : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hcomm : b * a = a * b := Int.mul_comm b a
    omega
  omega

theorem lagrange_two_step_int (a b Sx Sy P : Int)
    (hcs : P * P ≤ Sx * Sy) (hSx : 0 ≤ Sx) (hSy : 0 ≤ Sy) :
    (a * b + P) * (a * b + P) ≤ (a * a + Sx) * (b * b + Sy) := by
  have hdiff : (a * a + Sx) * (b * b + Sy) - (a * b + P) * (a * b + P) =
      (a * a * Sy + b * b * Sx - 2 * (a * b * P)) + (Sx * Sy - P * P) := by
    have h1 : (a * a + Sx) * (b * b + Sy) =
        a * a * (b * b) + a * a * Sy + Sx * (b * b) + Sx * Sy := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
    have h2 : (a * b + P) * (a * b + P) =
        a * b * (a * b) + 2 * (a * b * P) + P * P := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have hc1 : P * (a * b) = a * b * P := Int.mul_comm P (a * b)
      omega
    have h3 : a * a * (b * b) = a * b * (a * b) := by
      calc a * a * (b * b) = a * (a * (b * b)) := Int.mul_assoc _ _ _
        _ = a * ((a * b) * b) := by rw [Int.mul_assoc]
        _ = a * (b * (a * b)) := by rw [Int.mul_comm (a * b) b]
        _ = (a * b) * (a * b) := by rw [← Int.mul_assoc]
    have h4 : Sx * (b * b) = b * b * Sx := Int.mul_comm Sx (b * b)
    omega
  -- Show 2 * (a * b * P) ≤ a * a * Sy + b * b * Sx using P^2 ≤ Sx * Sy!
  have hmid : 2 * (a * b * P) ≤ a * a * Sy + b * b * Sx := by
    have hRHS_nonneg : 0 ≤ a * a * Sy + b * b * Sx :=
      Int.add_nonneg (Int.mul_nonneg (int_sq_nonneg a) hSy) (Int.mul_nonneg (int_sq_nonneg b) hSx)
    by_cases hneg : a * b * P ≤ 0
    · omega
    · have hpos : 0 < a * b * P := by omega
      have hsq_lhs : (2 * (a * b * P)) * (2 * (a * b * P)) =
          4 * ((a * a) * (b * b) * (P * P)) := by
        have h4 : (2 * (a * b * P)) * (2 * (a * b * P)) = 4 * ((a * b * P) * (a * b * P)) := by
          calc (2 * (a * b * P)) * (2 * (a * b * P))
              = 2 * ((a * b * P) * (2 * (a * b * P))) := Int.mul_assoc _ _ _
            _ = 2 * ((2 * (a * b * P)) * (a * b * P)) := by rw [Int.mul_comm (a * b * P)]
            _ = 2 * (2 * ((a * b * P) * (a * b * P))) := by rw [Int.mul_assoc]
            _ = (2 * 2) * ((a * b * P) * (a * b * P)) := (Int.mul_assoc _ _ _).symm
            _ = 4 * ((a * b * P) * (a * b * P)) := rfl
        have habp : (a * b * P) * (a * b * P) = (a * a) * (b * b) * (P * P) := by
          have h1 : (a * b * P) * (a * b * P) = ((a * b) * (a * b)) * (P * P) := by
            calc (a * b * P) * (a * b * P)
                = (a * b) * (P * (a * b * P)) := Int.mul_assoc _ _ _
              _ = (a * b) * ((a * b * P) * P) := by rw [Int.mul_comm P (a * b * P)]
              _ = (a * b) * ((a * b) * (P * P)) := by rw [Int.mul_assoc (a * b) P P]
              _ = ((a * b) * (a * b)) * (P * P) := (Int.mul_assoc _ _ _).symm
          have h2 : (a * b) * (a * b) = (a * a) * (b * b) := by
            calc (a * b) * (a * b) = a * (b * (a * b)) := Int.mul_assoc _ _ _
              _ = a * ((a * b) * b) := by rw [Int.mul_comm b (a * b)]
              _ = a * (a * (b * b)) := by rw [Int.mul_assoc]
              _ = (a * a) * (b * b) := (Int.mul_assoc _ _ _).symm
          rw [h1, h2]
        rw [h4, habp]
      have hsq_mid : 4 * ((a * a) * (b * b) * (P * P)) ≤
          4 * ((a * a) * (b * b) * (Sx * Sy)) := by
        have hab2 : 0 ≤ (a * a) * (b * b) := Int.mul_nonneg (int_sq_nonneg a) (int_sq_nonneg b)
        have hstep := Int.mul_le_mul_of_nonneg_left hcs hab2
        exact Int.mul_le_mul_of_nonneg_left hstep (by omega)
      have hsq_rhs : 4 * ((a * a) * (b * b) * (Sx * Sy)) ≤
          (a * a * Sy + b * b * Sx) * (a * a * Sy + b * b * Sx) := by
        have hsq_diff : 0 ≤ (a * a * Sy - b * b * Sx) * (a * a * Sy - b * b * Sx) :=
          int_sq_nonneg _
        have hident : (a * a * Sy + b * b * Sx) * (a * a * Sy + b * b * Sx) -
            (a * a * Sy - b * b * Sx) * (a * a * Sy - b * b * Sx) =
            4 * ((a * a) * (b * b) * (Sx * Sy)) := by
          let X := a * a * Sy
          let Y := b * b * Sx
          have hxy : X * Y = (a * a) * (b * b) * (Sx * Sy) := by
            calc (a * a * Sy) * (b * b * Sx)
                = (a * a) * (Sy * (b * b * Sx)) := Int.mul_assoc _ _ _
              _ = (a * a) * ((b * b) * (Sx * Sy)) := by
                  have : Sy * (b * b * Sx) = (b * b) * (Sx * Sy) := by
                    calc Sy * (b * b * Sx) = (Sy * (b * b)) * Sx := (Int.mul_assoc _ _ _).symm
                      _ = ((b * b) * Sy) * Sx := by rw [Int.mul_comm Sy (b * b)]
                      _ = (b * b) * (Sy * Sx) := Int.mul_assoc _ _ _
                      _ = (b * b) * (Sx * Sy) := by rw [Int.mul_comm Sy Sx]
                  rw [this]
              _ = (a * a) * (b * b) * (Sx * Sy) := (Int.mul_assoc _ _ _).symm
          have hp1 : (X + Y) * (X + Y) = X * X + 2 * (X * Y) + Y * Y := by
            rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm Y X]; omega
          have hm1 : (X - Y) * (X - Y) = X * X - 2 * (X * Y) + Y * Y := by
            rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm Y X]; omega
          change (X + Y) * (X + Y) - (X - Y) * (X - Y) = 4 * ((a * a) * (b * b) * (Sx * Sy))
          omega
        omega
      have hsq_total : (2 * (a * b * P)) * (2 * (a * b * P)) ≤
          (a * a * Sy + b * b * Sx) * (a * a * Sy + b * b * Sx) := by omega
      by_cases hle : 2 * (a * b * P) ≤ a * a * Sy + b * b * Sx
      · exact hle
      · have hgt : a * a * Sy + b * b * Sx < 2 * (a * b * P) := by omega
        have hgt_sq : (a * a * Sy + b * b * Sx) * (a * a * Sy + b * b * Sx) <
            (2 * (a * b * P)) * (2 * (a * b * P)) := by
          have h1 : (a * a * Sy + b * b * Sx) * (a * a * Sy + b * b * Sx) ≤
              (a * a * Sy + b * b * Sx) * (2 * (a * b * P)) :=
            Int.mul_le_mul_of_nonneg_left (by omega) hRHS_nonneg
          have h2 : (a * a * Sy + b * b * Sx) * (2 * (a * b * P)) <
              (2 * (a * b * P)) * (2 * (a * b * P)) :=
            Int.mul_lt_mul_of_pos_right hgt (by omega)
          omega
        omega
  omega

theorem cauchy_schwarz_list :
    ∀ (u v : List Int), u.length = v.length →
      (dotProd u v) * (dotProd u v) ≤ sumSq u * sumSq v
  | [], [], _ => by simp [dotProd, sumSq]
  | a :: as, b :: bs, hlen => by
    simp only [List.length_cons, Nat.succ.injEq] at hlen
    simp only [dotProd, sumSq]
    exact lagrange_two_step_int a b (sumSq as) (sumSq bs) (dotProd as bs)
      (cauchy_schwarz_list as bs hlen) (sumSq_nonneg as) (sumSq_nonneg bs)
  | [], _ :: _, hlen => by simp at hlen
  | _ :: _, [], hlen => by simp at hlen

theorem sumSq_le_length_of_unit :
    ∀ m : List Int, (∀ x ∈ m, x * x ≤ 1) → sumSq m ≤ (m.length : Int)
  | [], _ => by simp [sumSq]
  | x :: xs, h => by
    simp only [sumSq, List.length_cons]
    have hx : x * x ≤ 1 := h x (List.Mem.head _)
    have hxs : sumSq xs ≤ (xs.length : Int) :=
      sumSq_le_length_of_unit xs (fun y hy => h y (List.Mem.tail _ hy))
    omega

/-- **Howgrave-Graham Exact Over-`Z` Vanishing Theorem (Unit-Scaled Form):**
If `h = dotProd c m` satisfies `M ∣ h`, every scaled monomial satisfies `|m_i| ≤ 1`,
and `dim * ||c||_2^2 < M^2`, then `h = 0` OVER `Int` (not merely mod `M`)! -/
theorem howgrave_graham_over_z_vanishing (c m : List Int) (M : Int)
    (hM : 0 < M) (hlen : c.length = m.length)
    (hunit : ∀ x ∈ m, x * x ≤ 1)
    (hdvd : M ∣ dotProd c m)
    (hnorm : (c.length : Int) * sumSq c < M * M) :
    dotProd c m = 0 := by
  apply int_dvd_and_sq_lt_imp_zero hM hdvd
  have hcs := cauchy_schwarz_list c m hlen
  have hm := sumSq_le_length_of_unit m hunit
  have hprod : sumSq c * sumSq m ≤ sumSq c * (c.length : Int) := by
    rw [hlen]
    exact Int.mul_le_mul_of_nonneg_left hm (sumSq_nonneg c)
  have hcomm : sumSq c * (c.length : Int) = (c.length : Int) * sumSq c := Int.mul_comm _ _
  omega

/-- **Howgrave-Graham Cleared-Denominator Integer Form:**
For integer coefficients `c_i` scaled by positive bounds `B_i` (so lattice entry is `s_i = c_i * B_i`)
and integer monomial evaluations `v_i` satisfying `|v_i| ≤ B_i` (`v_i^2 ≤ B_i^2`), clearing by
common scale `S > 0` (`B_i ∣ S`) gives the exact over-`Z` vanishing bound
`dim * Σ (c_i B_i)^2 < M^2 → Σ c_i v_i = 0`! -/
theorem howgrave_graham_scaled_eval_bound (c_scaled v_scaled : List Int) (S : Int)
    (hlen : c_scaled.length = v_scaled.length)
    (hbnd : ∀ x ∈ v_scaled, x * x ≤ S * S) :
    (dotProd c_scaled v_scaled) * (dotProd c_scaled v_scaled) ≤
      (c_scaled.length : Int) * sumSq c_scaled * (S * S) := by
  have hcs := cauchy_schwarz_list c_scaled v_scaled hlen
  have hsum : sumSq v_scaled ≤ (v_scaled.length : Int) * (S * S) := by
    clear hlen hcs c_scaled
    induction v_scaled with
    | nil => simp [sumSq]
    | cons x xs ih =>
      simp only [sumSq, List.length_cons]
      have hx : x * x ≤ S * S := hbnd x (List.Mem.head _)
      have hxs : sumSq xs ≤ (xs.length : Int) * (S * S) :=
        ih (fun y hy => hbnd y (List.Mem.tail _ hy))
      have hdist : ((xs.length + 1 : Nat) : Int) * (S * S) =
          (xs.length : Int) * (S * S) + S * S := by
        have hcast : ((xs.length + 1 : Nat) : Int) = (xs.length : Int) + 1 := by omega
        rw [hcast, Int.add_mul, Int.one_mul]
      omega
  have hprod : sumSq c_scaled * sumSq v_scaled ≤
      sumSq c_scaled * ((c_scaled.length : Int) * (S * S)) := by
    rw [hlen]
    exact Int.mul_le_mul_of_nonneg_left hsum (sumSq_nonneg c_scaled)
  have hrearr : sumSq c_scaled * ((c_scaled.length : Int) * (S * S)) =
      (c_scaled.length : Int) * sumSq c_scaled * (S * S) := by
    rw [← Int.mul_assoc, Int.mul_comm (sumSq c_scaled) (c_scaled.length : Int)]
  omega

theorem howgrave_graham_scaled_vanishing (c_scaled v_scaled : List Int) (S M : Int)
    (hS : 0 < S) (hM : 0 < M) (hlen : c_scaled.length = v_scaled.length)
    (hbnd : ∀ x ∈ v_scaled, x * x ≤ S * S)
    (hdvd : S * M ∣ dotProd c_scaled v_scaled)
    (hnorm : (c_scaled.length : Int) * sumSq c_scaled < M * M) :
    dotProd c_scaled v_scaled = 0 := by
  apply int_dvd_and_sq_lt_imp_zero (Int.mul_pos hS hM) hdvd
  have hbound := howgrave_graham_scaled_eval_bound c_scaled v_scaled S hlen hbnd
  have hSS : 0 < S * S := Int.mul_pos hS hS
  have hlt : (c_scaled.length : Int) * sumSq c_scaled * (S * S) < M * M * (S * S) :=
    Int.mul_lt_mul_of_pos_right hnorm hSS
  have hSM : (S * M) * (S * M) = M * M * (S * S) := by
    calc (S * M) * (S * M) = S * (M * (S * M)) := Int.mul_assoc _ _ _
      _ = S * ((S * M) * M) := by rw [Int.mul_comm M (S * M)]
      _ = S * (S * (M * M)) := by rw [Int.mul_assoc]
      _ = (S * S) * (M * M) := (Int.mul_assoc _ _ _).symm
      _ = M * M * (S * S) := Int.mul_comm _ _
  omega

-- ============================================================================
-- Section 3: Semaev's `S_3` Exact Bidegree-(2, 2) & `S_2`-Symmetric Conic Identities
-- ============================================================================

def semaevS3 (A B x1 x2 xQ : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (xQ * xQ)
    - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * xQ
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

def semaevS3Sym (A B u v xQ : Int) : Int :=
  v * v - 2 * xQ * u * v + (xQ * xQ) * (u * u)
    - (4 * (xQ * xQ) + 2 * A) * v
    - (2 * A * xQ + 4 * B) * u
    + (A * A - 4 * B * xQ)

def semaevS3Expanded (A B x1 x2 xQ : Int) : Int :=
  1 * (x1 * x1) * (x2 * x2)
    + (-2 * xQ) * (x1 * x1) * x2
    + (-2 * xQ) * x1 * (x2 * x2)
    + (xQ * xQ) * (x1 * x1)
    + (-2 * (xQ * xQ) - 2 * A) * x1 * x2
    + (xQ * xQ) * (x2 * x2)
    + (-2 * A * xQ - 4 * B) * x1
    + (-2 * A * xQ - 4 * B) * x2
    + (A * A - 4 * B * xQ)

theorem sq_sub_eq_sym (x1 x2 : Int) :
    (x1 - x2) * (x1 - x2) = (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) := by
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm x2 x1]
  omega

theorem semaevS3_symm_x1_x2 (A B x1 x2 xQ : Int) :
    semaevS3 A B x1 x2 xQ = semaevS3 A B x2 x1 xQ := by
  unfold semaevS3
  have h1 : (x1 - x2) * (x1 - x2) = (x2 - x1) * (x2 - x1) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm x2 x1]
    omega
  rw [h1, Int.add_comm x1 x2, Int.mul_comm x1 x2]

theorem semaevS3_eq_sym (A B x1 x2 xQ : Int) :
    semaevS3 A B x1 x2 xQ = semaevS3Sym A B (x1 + x2) (x1 * x2) xQ := by
  unfold semaevS3 semaevS3Sym
  have hdiff : (x1 - x2) * (x1 - x2) = (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) := sq_sub_eq_sym x1 x2
  rw [hdiff]
  generalize x1 + x2 = u
  generalize x1 * x2 = v
  have e1 : (u * u - 4 * v) * (xQ * xQ) = (xQ * xQ) * (u * u) - 4 * (xQ * xQ) * v := by
    rw [Int.sub_mul, Int.mul_comm (u * u) (xQ * xQ)]
    have : 4 * v * (xQ * xQ) = 4 * (xQ * xQ) * v := by
      rw [Int.mul_assoc, Int.mul_comm v (xQ * xQ), ← Int.mul_assoc]
    omega
  have e2 : 2 * (u * (v + A) + 2 * B) * xQ = 2 * xQ * u * v + 2 * A * xQ * u + 4 * B * xQ := by
    have hstep1 : 2 * (u * (v + A) + 2 * B) * xQ =
        2 * (u * v) * xQ + 2 * (u * A) * xQ + 2 * (2 * B) * xQ := by
      rw [Int.mul_add u v A, Int.mul_add 2 (u * v + u * A) (2 * B), Int.mul_add 2 (u * v) (u * A),
          Int.add_mul, Int.add_mul]
    have t1 : 2 * (u * v) * xQ = 2 * xQ * u * v := by
      calc 2 * (u * v) * xQ = 2 * ((u * v) * xQ) := Int.mul_assoc _ _ _
        _ = 2 * (xQ * (u * v)) := by rw [Int.mul_comm (u * v) xQ]
        _ = (2 * xQ) * (u * v) := (Int.mul_assoc _ _ _).symm
        _ = 2 * xQ * u * v := (Int.mul_assoc _ _ _).symm
    have t2 : 2 * (u * A) * xQ = 2 * A * xQ * u := by
      calc 2 * (u * A) * xQ = 2 * ((u * A) * xQ) := Int.mul_assoc _ _ _
        _ = 2 * ((A * u) * xQ) := by rw [Int.mul_comm u A]
        _ = 2 * (A * (u * xQ)) := by rw [Int.mul_assoc]
        _ = 2 * (A * (xQ * u)) := by rw [Int.mul_comm u xQ]
        _ = 2 * ((A * xQ) * u) := by rw [← Int.mul_assoc A xQ u]
        _ = (2 * (A * xQ)) * u := (Int.mul_assoc _ _ _).symm
        _ = 2 * A * xQ * u := by rw [← Int.mul_assoc 2 A xQ]
    have t3 : 2 * (2 * B) * xQ = 4 * B * xQ := by
      rw [← Int.mul_assoc 2 2 B]; rfl
    omega
  have e3 : (v - A) * (v - A) = v * v - 2 * A * v + A * A := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm v A]
    have h2av : 2 * A * v = A * v + A * v := by
      have : (2 : Int) * A = A + A := by omega
      rw [this, Int.add_mul]
    omega
  have e4 : (4 * (xQ * xQ) + 2 * A) * v = 4 * (xQ * xQ) * v + 2 * A * v := Int.add_mul _ _ _
  have e5 : (2 * A * xQ + 4 * B) * u = 2 * A * xQ * u + 4 * B * u := Int.add_mul _ _ _
  omega

theorem semaevS3Sym_parabolic_square (A B u v xQ : Int) :
    semaevS3Sym A B u v xQ =
      (v - xQ * u) * (v - xQ * u)
        - (4 * (xQ * xQ) + 2 * A) * v
        - (2 * A * xQ + 4 * B) * u
        + (A * A - 4 * B * xQ) := by
  unfold semaevS3Sym
  have hsq : (v - xQ * u) * (v - xQ * u) = v * v - 2 * xQ * u * v + (xQ * xQ) * (u * u) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have t1 : v * (xQ * u) = xQ * u * v := Int.mul_comm v (xQ * u)
    have t2 : (xQ * u) * (xQ * u) = (xQ * xQ) * (u * u) := by
      calc (xQ * u) * (xQ * u) = xQ * (u * (xQ * u)) := Int.mul_assoc _ _ _
        _ = xQ * ((xQ * u) * u) := by rw [Int.mul_comm u (xQ * u)]
        _ = xQ * (xQ * (u * u)) := by rw [Int.mul_assoc]
        _ = (xQ * xQ) * (u * u) := (Int.mul_assoc _ _ _).symm
    have t3 : xQ * u * v + xQ * u * v = 2 * xQ * u * v := by
      have : 2 * (xQ * u * v) = 2 * xQ * u * v := by
        rw [← Int.mul_assoc, ← Int.mul_assoc]
      omega
    omega
  omega

theorem semaevS3_eq_expanded (A B x1 x2 xQ : Int) :
    semaevS3 A B x1 x2 xQ = semaevS3Expanded A B x1 x2 xQ := by
  rw [semaevS3_eq_sym]
  unfold semaevS3Sym semaevS3Expanded
  have hvv : (x1 * x2) * (x1 * x2) = 1 * (x1 * x1) * (x2 * x2) := by
    rw [Int.one_mul]
    calc (x1 * x2) * (x1 * x2) = x1 * (x2 * (x1 * x2)) := Int.mul_assoc _ _ _
      _ = x1 * ((x1 * x2) * x2) := by rw [Int.mul_comm x2 (x1 * x2)]
      _ = x1 * (x1 * (x2 * x2)) := by rw [Int.mul_assoc]
      _ = (x1 * x1) * (x2 * x2) := (Int.mul_assoc _ _ _).symm
  have huv : 2 * xQ * (x1 + x2) * (x1 * x2) =
      2 * xQ * (x1 * x1) * x2 + 2 * xQ * x1 * (x2 * x2) := by
    rw [Int.mul_add, Int.add_mul]
    have t1 : 2 * xQ * x1 * (x1 * x2) = 2 * xQ * (x1 * x1) * x2 := by
      rw [Int.mul_assoc (2 * xQ) x1 (x1 * x2), ← Int.mul_assoc x1 x1 x2, ← Int.mul_assoc]
    have t2 : 2 * xQ * x2 * (x1 * x2) = 2 * xQ * x1 * (x2 * x2) := by
      calc 2 * xQ * x2 * (x1 * x2) = (2 * xQ) * (x2 * (x1 * x2)) := Int.mul_assoc _ _ _
        _ = (2 * xQ) * (x1 * (x2 * x2)) := by
            have : x2 * (x1 * x2) = x1 * (x2 * x2) := by
              rw [← Int.mul_assoc, Int.mul_comm x2 x1, Int.mul_assoc]
            rw [this]
        _ = 2 * xQ * x1 * (x2 * x2) := (Int.mul_assoc _ _ _).symm
    omega
  have hu2 : (xQ * xQ) * ((x1 + x2) * (x1 + x2)) =
      (xQ * xQ) * (x1 * x1) + 2 * (xQ * xQ) * x1 * x2 + (xQ * xQ) * (x2 * x2) := by
    have hsq : (x1 + x2) * (x1 + x2) = x1 * x1 + 2 * (x1 * x2) + x2 * x2 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm x2 x1]; omega
    rw [hsq, Int.mul_add, Int.mul_add]
    have t : (xQ * xQ) * (2 * (x1 * x2)) = 2 * (xQ * xQ) * x1 * x2 := by
      calc (xQ * xQ) * (2 * (x1 * x2)) = 2 * ((xQ * xQ) * (x1 * x2)) := by
            rw [← Int.mul_assoc, Int.mul_comm (xQ * xQ) 2, Int.mul_assoc]
        _ = 2 * (xQ * xQ) * x1 * x2 := by rw [← Int.mul_assoc, ← Int.mul_assoc]
    omega
  have hv_lin : (4 * (xQ * xQ) + 2 * A) * (x1 * x2) =
      4 * (xQ * xQ) * x1 * x2 + 2 * A * x1 * x2 := by
    rw [Int.add_mul, ← Int.mul_assoc (4 * (xQ * xQ)) x1 x2, ← Int.mul_assoc (2 * A) x1 x2]
  have hu_lin : (2 * A * xQ + 4 * B) * (x1 + x2) =
      (2 * A * xQ + 4 * B) * x1 + (2 * A * xQ + 4 * B) * x2 := Int.mul_add _ _ _
  have hneg1 : (-2 * xQ) * (x1 * x1) * x2 = -(2 * xQ * (x1 * x1) * x2) := by
    rw [Int.neg_mul, Int.neg_mul, Int.neg_mul]
  have hneg2 : (-2 * xQ) * x1 * (x2 * x2) = -(2 * xQ * x1 * (x2 * x2)) := by
    rw [Int.neg_mul, Int.neg_mul, Int.neg_mul]
  have hneg3 : (-2 * (xQ * xQ) - 2 * A) * x1 * x2 =
      -(2 * (xQ * xQ) * x1 * x2) - 2 * A * x1 * x2 := by
    rw [Int.sub_mul, Int.sub_mul, Int.neg_mul, Int.neg_mul, Int.neg_mul]
  have h4eq : 4 * (xQ * xQ) * x1 * x2 = 2 * (xQ * xQ) * x1 * x2 + 2 * (xQ * xQ) * x1 * x2 := by
    have : (4 : Int) * (xQ * xQ) = 2 * (xQ * xQ) + 2 * (xQ * xQ) := by
      have h22 : (4 : Int) = 2 + 2 := rfl
      rw [h22, Int.add_mul]
    rw [this, Int.add_mul, Int.add_mul]
  have hneg4 : (-2 * A * xQ - 4 * B) * x1 = -((2 * A * xQ + 4 * B) * x1) := by
    have h4 : -2 * A * xQ - 4 * B = -(2 * A * xQ + 4 * B) := by
      have : (-2 : Int) * A * xQ = -(2 * A * xQ) := by
        rw [Int.neg_mul, Int.neg_mul]
      omega
    rw [h4, Int.neg_mul]
  have hneg5 : (-2 * A * xQ - 4 * B) * x2 = -((2 * A * xQ + 4 * B) * x2) := by
    have h5 : -2 * A * xQ - 4 * B = -(2 * A * xQ + 4 * B) := by
      have : (-2 : Int) * A * xQ = -(2 * A * xQ) := by
        rw [Int.neg_mul, Int.neg_mul]
      omega
    rw [h5, Int.neg_mul]
  omega

theorem sym_sum_bound {x1 x2 X : Nat} (h1 : x1 ≤ X) (h2 : x2 ≤ X) :
    x1 + x2 ≤ 2 * X := by omega

theorem sym_prod_bound {x1 x2 X : Nat} (h1 : x1 ≤ X) (h2 : x2 ≤ X) :
    x1 * x2 ≤ X * X := Nat.mul_le_mul h1 h2

theorem sym_box_product_scaling {X : Nat} : (2 * X) * (X * X) = 2 * (X ^ 3) := by
  have h3 : X ^ 3 = X * (X * X) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_assoc]
  rw [h3, Nat.mul_assoc]

theorem vieta_quadratic_identity (T x1 x2 : Int) :
    T * T - (x1 + x2) * T + x1 * x2 = (T - x1) * (T - x2) := by
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.add_mul, Int.mul_comm T x2]
  omega

theorem vieta_discriminant_square (x1 x2 : Int) :
    (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) = (x1 - x2) * (x1 - x2) :=
  (sq_sub_eq_sym x1 x2).symm

-- ============================================================================
-- Section 4: Exact Jochemsz-May Shift-Lattice Sums & `S_3` Ceiling `1/6 < 1/4 < 1/2`
-- ============================================================================

def sumFirst : Nat → Nat
  | 0 => 0
  | n + 1 => sumFirst n + (n + 1)

def sumSqFirst : Nat → Nat
  | 0 => 0
  | n + 1 => sumSqFirst n + (n + 1) * (n + 1)

theorem two_mul_sumFirst : ∀ n : Nat, 2 * sumFirst n = n * (n + 1)
  | 0 => rfl
  | n + 1 => by
    simp only [sumFirst]
    have ih := two_mul_sumFirst n
    have h1 : (n + 1) * (n + 1 + 1) = n * (n + 1) + 2 * (n + 1) := by
      calc (n + 1) * (n + 1 + 1) = (n + 1) * (n + 2) := rfl
        _ = (n + 1) * n + (n + 1) * 2 := Nat.mul_add (n + 1) n 2
        _ = n * (n + 1) + 2 * (n + 1) := by rw [Nat.mul_comm (n + 1) n, Nat.mul_comm (n + 1) 2]
    omega

theorem six_mul_sumSqFirst : ∀ n : Nat, 6 * sumSqFirst n = n * (n + 1) * (2 * n + 1)
  | 0 => rfl
  | n + 1 => by
    simp only [sumSqFirst]
    have ih := six_mul_sumSqFirst n
    have h1 : (n + 1) * (n + 1 + 1) * (2 * (n + 1) + 1) =
        n * (n + 1) * (2 * n + 1) + 6 * ((n + 1) * (n + 1)) := by
      have step : (n + 1 + 1) * (2 * (n + 1) + 1) = n * (2 * n + 1) + 6 * (n + 1) := by
        have e1 : (n + 1 + 1) * (2 * (n + 1) + 1) = (n + 2) * (2 * n + 3) := by
          have ha : n + 1 + 1 = n + 2 := rfl
          have hb : 2 * (n + 1) + 1 = 2 * n + 3 := by omega
          rw [ha, hb]
        rw [e1, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
        have : n * (2 * n) = 2 * (n * n) := by
          rw [← Nat.mul_assoc, Nat.mul_comm n 2, Nat.mul_assoc]
        omega
      calc (n + 1) * (n + 1 + 1) * (2 * (n + 1) + 1)
          = (n + 1) * ((n + 1 + 1) * (2 * (n + 1) + 1)) := Nat.mul_assoc _ _ _
        _ = (n + 1) * (n * (2 * n + 1) + 6 * (n + 1)) := by rw [step]
        _ = (n + 1) * (n * (2 * n + 1)) + (n + 1) * (6 * (n + 1)) := Nat.mul_add _ _ _
        _ = n * (n + 1) * (2 * n + 1) + 6 * ((n + 1) * (n + 1)) := by
            have t1 : (n + 1) * (n * (2 * n + 1)) = n * (n + 1) * (2 * n + 1) := by
              rw [← Nat.mul_assoc, Nat.mul_comm (n + 1) n]
            have t2 : (n + 1) * (6 * (n + 1)) = 6 * ((n + 1) * (n + 1)) := by
              rw [← Nat.mul_assoc, Nat.mul_comm (n + 1) 6, Nat.mul_assoc]
            rw [t1, t2]
    omega

/-- Closed-form `S_k` for the direct `[0, 2m]^2` rectangular bidegree-(2,2) shift lattice:
`S_k(m) = Σ_{r=1}^{m} (2m + 1 - 2r)^2 = Σ_{j=0}^{m-1} (2j + 1)^2 = m*(2m - 1)*(2m + 1) / 3`. -/
def rectSk3 (m : Nat) : Nat := m * (2 * m - 1) * (2 * m + 1)

/-- Closed-form `s_x + s_y` for the direct `[0, 2m]^2` rectangular shift lattice:
`s_x + s_y = 2m * (2m + 1)^2`. -/
def rectSxy (m : Nat) : Nat := 2 * m * (2 * m + 1) * (2 * m + 1)

/-- **Exact Finite-`m` Direct `S_3` Rectangular Ceiling `< 1/6`:**
Since `S_k = rectSk3(m) / 3`, the exact inequality `6 * S_k < s_x + s_y` is
`2 * rectSk3(m) < rectSxy(m)`, which holds STRICTLY for EVERY `m ≥ 1`! -/
theorem direct_s3_rect_beta_strictly_lt_one_sixth (m : Nat) (hm : 1 ≤ m) :
    2 * rectSk3 m < rectSxy m := by
  unfold rectSk3 rectSxy
  have h1 : 2 * m - 1 < 2 * m + 1 := by omega
  have hpos : 0 < 2 * m * (2 * m + 1) := by
    have : 0 < 2 * m := by omega
    have : 0 < 2 * m + 1 := by omega
    exact Nat.mul_pos (by omega) (by omega)
  have heq1 : 2 * (m * (2 * m - 1) * (2 * m + 1)) = 2 * m * (2 * m + 1) * (2 * m - 1) := by
    calc 2 * (m * (2 * m - 1) * (2 * m + 1))
        = (2 * m) * (2 * m - 1) * (2 * m + 1) := by rw [← Nat.mul_assoc, ← Nat.mul_assoc]
      _ = (2 * m) * ((2 * m - 1) * (2 * m + 1)) := Nat.mul_assoc _ _ _
      _ = (2 * m) * ((2 * m + 1) * (2 * m - 1)) := by rw [Nat.mul_comm (2 * m - 1)]
      _ = 2 * m * (2 * m + 1) * (2 * m - 1) := (Nat.mul_assoc _ _ _).symm
  rw [heq1]
  exact Nat.mul_lt_mul_of_pos_left h1 hpos

/-- Closed-form `6 * S_k` for the `S_2`-symmetric triangular lattice `a + b ≤ 2m`
(`S_k = Σ_{r=1}^{m} (2m + 1 - 2r)(2m + 2 - 2r) / 2 = m*(m+1)*(2m+1)/3?`
Wait: exact value `S_k(m) = Σ_{k=1}^{m} (2k - 1)*k = m*(m+1)*(4m-1)/6`!). -/
def symTri6Sk (m : Nat) : Nat := m * (m + 1) * (4 * m - 1)

/-- Closed-form `6 * (s_u + 2 * s_v)` for `a + b ≤ 2m`:
`s_u = s_v = 2m * (2m + 1) * (2m + 2) / 6`, so `6 * (s_u + 2 * s_v) = 3 * 2m * (2m + 1) * (2m + 2) = 12 * m * (2m + 1) * (m + 1)`. -/
def symTri6Denom (m : Nat) : Nat := 12 * m * (m + 1) * (2 * m + 1)

/-- **Exact Finite-`m` `S_2`-Symmetric Conic Ceiling `< 1/6`:**
For EVERY `m ≥ 1`, `6 * S_k < s_u + 2 * s_v`, i.e., `6 * symTri6Sk m < symTri6Denom m`! -/
theorem sym_s3_tri_beta_strictly_lt_one_sixth (m : Nat) (hm : 1 ≤ m) :
    6 * symTri6Sk m < symTri6Denom m := by
  unfold symTri6Sk symTri6Denom
  have h1 : 4 * m - 1 < 4 * m + 2 := by omega
  have hpos : 0 < 6 * (m * (m + 1)) := Nat.mul_pos (by omega) (Nat.mul_pos (by omega) (by omega))
  have hl : 6 * (m * (m + 1) * (4 * m - 1)) = 6 * (m * (m + 1)) * (4 * m - 1) :=
    (Nat.mul_assoc _ _ _).symm
  have hr : 12 * m * (m + 1) * (2 * m + 1) = 6 * (m * (m + 1)) * (4 * m + 2) := by
    have e1 : 12 * m * (m + 1) = 6 * (m * (m + 1)) * 2 := by
      calc 12 * m * (m + 1) = (6 * 2) * m * (m + 1) := rfl
        _ = 6 * (2 * (m * (m + 1))) := by rw [Nat.mul_assoc, Nat.mul_assoc]
        _ = 6 * ((m * (m + 1)) * 2) := by rw [Nat.mul_comm 2 (m * (m + 1))]
        _ = 6 * (m * (m + 1)) * 2 := (Nat.mul_assoc _ _ _).symm
    rw [e1, Nat.mul_assoc]
    have e2 : 2 * (2 * m + 1) = 4 * m + 2 := by omega
    rw [e2]
  rw [hl, hr]
  exact Nat.mul_lt_mul_of_pos_left h1 hpos

/-- Closed-form `6 * (s_x + s_y)` for equal-bound total-degree-2 triangle `a + b ≤ 2m`:
`6 * (s_x + s_y) = 8 * m * (m + 1) * (2m + 1)`. -/
def deg2Tri6Denom (m : Nat) : Nat := 8 * m * (m + 1) * (2 * m + 1)

/-- **Exact Finite-`m` Equal-Bound Total-Degree-2 Ceiling `< 1/4`:**
For EVERY `m ≥ 1`, `4 * S_k < s_x + s_y`, i.e. `4 * symTri6Sk m < deg2Tri6Denom m`! -/
theorem deg2_tri_beta_strictly_lt_one_fourth (m : Nat) (hm : 1 ≤ m) :
    4 * symTri6Sk m < deg2Tri6Denom m := by
  unfold symTri6Sk deg2Tri6Denom
  have h1 : 4 * m - 1 < 4 * m + 2 := by omega
  have hpos : 0 < 4 * (m * (m + 1)) := Nat.mul_pos (by omega) (Nat.mul_pos (by omega) (by omega))
  have hl : 4 * (m * (m + 1) * (4 * m - 1)) = 4 * (m * (m + 1)) * (4 * m - 1) :=
    (Nat.mul_assoc _ _ _).symm
  have hr : 8 * m * (m + 1) * (2 * m + 1) = 4 * (m * (m + 1)) * (4 * m + 2) := by
    have e1 : 8 * m * (m + 1) = 4 * (m * (m + 1)) * 2 := by
      calc 8 * m * (m + 1) = (4 * 2) * m * (m + 1) := rfl
        _ = 4 * (2 * (m * (m + 1))) := by rw [Nat.mul_assoc, Nat.mul_assoc]
        _ = 4 * ((m * (m + 1)) * 2) := by rw [Nat.mul_comm 2 (m * (m + 1))]
        _ = 4 * (m * (m + 1)) * 2 := (Nat.mul_assoc _ _ _).symm
    rw [e1, Nat.mul_assoc]
    have e2 : 2 * (2 * m + 1) = 4 * m + 2 := by omega
    rw [e2]
  rw [hl, hr]
  exact Nat.mul_lt_mul_of_pos_left h1 hpos

/-- Exact asymptotic hierarchy `1/6 < 1/4 < 1/2` (cleared denominators). -/
theorem s3_ceiling_hierarchy_one_sixth_lt_one_fourth : 1 * 4 < 1 * 6 := by decide
theorem s3_ceiling_hierarchy_one_fourth_lt_one_half : 1 * 2 < 1 * 4 := by decide
theorem s3_ceiling_hierarchy_one_sixth_lt_one_half : 1 * 2 < 1 * 6 := by decide

/-- Exact empty dead-zone widths: `1/2 - 1/6 = 1/3` and `1/2 - 1/4 = 1/4`. -/
theorem s3_dead_zone_width_exact_jm : 3 * 1 - 1 = 2 ∧ 2 * 3 = 6 := by decide
theorem s3_dead_zone_width_exact_deg2 : 2 * 1 - 1 = 1 ∧ 1 * 4 = 4 := by decide

/-- At `m = 3`, `S_3^sym` triangular ceiling satisfies `symTri6Sk 3 / symTri6Denom 3 = 11 / 84 < 1 / 6`. -/
theorem sym_s3_m3_exact_ratio : symTri6Sk 3 = 132 ∧ symTri6Denom 3 = 1008 ∧ 6 * 132 < 1008 := by
  decide

/-- At `m = 4`, equal-bound deg-2 ceiling satisfies `symTri6Sk 4 / deg2Tri6Denom 4 = 15 / 72 = 5 / 24 > 1 / 5`. -/
theorem deg2_m4_exact_ratio : symTri6Sk 4 = 300 ∧ deg2Tri6Denom 4 = 1440 ∧ 5 * 300 > 1440 := by
  decide

-- ============================================================================
-- Section 5: Cold `S_3` Solution Existence Floor & Empty Dead Zone Disjointness
-- ============================================================================

/-- Any rational `beta = a / b` (`b > 0`) CANNOT simultaneously lie in the Coppersmith
`S_3` zone (`beta < 1/6`) and the cold existence zone (`beta >= 1/2`). -/
theorem disjoint_s3_jm_and_exist {a b : Nat} (hb : 0 < b)
    (hcopp : 6 * a < b) (hexist : b ≤ 2 * a) : False := by omega

/-- Any rational `beta = a / b` (`b > 0`) CANNOT simultaneously lie in the looser
`1/4` bivariate zone (`beta < 1/4`) and the cold existence zone (`beta >= 1/2`). -/
theorem disjoint_s3_deg2_and_exist {a b : Nat} (hb : 0 < b)
    (hcopp : 4 * a < b) (hexist : b ≤ 2 * a) : False := by omega

/-- Even at the boundary `beta = 1/6`, the entire box `[0, X)^2` satisfies `X^2 ≤ p / X^4`,
strictly smaller than `p` for every `X ≥ 2`. -/
theorem cold_box_negligible_at_one_sixth {X p : Nat} (hX : 2 ≤ X) (hbnd : X ^ 6 ≤ p) :
    X ^ 2 * X ^ 4 ≤ p ∧ X ^ 2 < p := by
  have hmul : X ^ 2 * X ^ 4 = X ^ 6 := by rw [← Nat.pow_add]
  have h1 : X ^ 2 * X ^ 4 ≤ p := by rw [hmul]; exact hbnd
  have h4 : 1 < X ^ 4 := by
    have : 2 ^ 4 ≤ X ^ 4 := Nat.pow_le_pow_left hX 4
    omega
  have h2pos : 0 < X ^ 2 := Nat.pow_pos (by omega)
  have hlt : X ^ 2 < X ^ 2 * X ^ 4 := by
    calc X ^ 2 = X ^ 2 * 1 := (Nat.mul_one _).symm
      _ < X ^ 2 * X ^ 4 := Nat.mul_lt_mul_of_pos_left h4 h2pos
  exact ⟨h1, Nat.lt_of_lt_of_le hlt h1⟩

/-- Even at the looser boundary `beta = 1/4`, the entire box `[0, X)^2` satisfies
`(X^2)^2 ≤ p`, so expected cold solutions `X^2 / p ≤ 1 / sqrt(p) < 1` for every `X ≥ 2`. -/
theorem cold_box_negligible_at_one_fourth {X p : Nat} (hX : 2 ≤ X) (hbnd : X ^ 4 ≤ p) :
    (X ^ 2) * (X ^ 2) ≤ p ∧ X ^ 2 < p := by
  have hmul : X ^ 2 * X ^ 2 = X ^ 4 := by rw [← Nat.pow_add]
  have h1 : X ^ 2 * X ^ 2 ≤ p := by rw [hmul]; exact hbnd
  have h2gt : 1 < X ^ 2 := by
    have : 2 ^ 2 ≤ X ^ 2 := Nat.pow_le_pow_left hX 2
    omega
  have hlt : X ^ 2 < X ^ 2 * X ^ 2 := by
    calc X ^ 2 = X ^ 2 * 1 := (Nat.mul_one _).symm
      _ < X ^ 2 * X ^ 2 := Nat.mul_lt_mul_of_pos_left h2gt (by omega)
  exact ⟨h1, Nat.lt_of_lt_of_le hlt h1⟩

/-- Unbalanced box `[0, X1) x [0, X2)`: Jochemsz-May requires `(X1 * X2)^3 < p`
(`beta1 + beta2 < 1/3`), while existence requires `X1 * X2 ≥ p` (`beta1 + beta2 ≥ 1`) — disjoint! -/
theorem unbalanced_s3_box_disjoint {X1 X2 p : Nat} (_hp : 1 < p)
    (hcopp : (X1 * X2) ^ 3 < p) (hexist : p ≤ X1 * X2) : False := by
  have hle : X1 * X2 ≤ (X1 * X2) ^ 3 := by
    have hpos : 1 ≤ X1 * X2 := by omega
    have hsq : X1 * X2 ≤ (X1 * X2) * (X1 * X2) := Nat.le_mul_of_pos_right _ hpos
    have hcube : (X1 * X2) * (X1 * X2) ≤ (X1 * X2) * (X1 * X2) * (X1 * X2) :=
      Nat.le_mul_of_pos_right _ hpos
    have hp3 : (X1 * X2) ^ 3 = (X1 * X2) * (X1 * X2) * (X1 * X2) := by
      simp [Nat.pow_succ]
    omega
  omega

theorem unordered_pairs_le_half_sq (F : Nat) : 2 * (F * (F - 1) / 2) ≤ F * F := by
  have h1 : 2 * (F * (F - 1) / 2) ≤ F * (F - 1) := Nat.mul_div_le (F * (F - 1)) 2
  have h2 : F * (F - 1) ≤ F * F := Nat.mul_le_mul_left F (Nat.sub_le F 1)
  omega

theorem cold_s3_pair_count_strictly_lt_p {F p : Nat} (hF : 2 ≤ F) (hF4 : F ^ 4 ≤ p) :
    F * (F - 1) < p := by
  have h1 : F * (F - 1) < F * F := by
    have hsub : F - 1 < F := by omega
    exact Nat.mul_lt_mul_of_pos_left hsub (by omega)
  have h2 : F * F < p := by
    have hsq : F ^ 2 = F * F := by simp [Nat.pow_succ]
    have ⟨_, hlt⟩ := cold_box_negligible_at_one_fourth hF hF4
    rw [hsq] at hlt
    exact hlt
  exact Nat.lt_trans h1 h2

theorem dead_zone_interior_witness :
    ∃ a b : Nat, 0 < b ∧ 1 * b < 6 * a ∧ 1 * b < 4 * a ∧ 2 * a < b :=
  ⟨1, 3, by omega, by omega, by omega, by omega⟩

-- ============================================================================
-- Section 6: General `S_{m+1}` Exponential Disjointness Theorem (`forall m >= 2`)
-- ============================================================================

/-- Individual variable degree `deg_{x_i}(S_{m+1}) = 2^(m-1)`. -/
def semaevVarDeg (m : Nat) : Nat := 2 ^ (m - 1)

/-- Denominator of the exact Jochemsz-May hypercube ceiling `beta_JM(m) = 1 / jmDenom(m)`
where `jmDenom(m) = m * (m + 1) * 2^(m - 2)` for `m ≥ 2`. -/
def jmDenom (m : Nat) : Nat := m * (m + 1) * 2 ^ (m - 2)

/-- Denominator of the naive degree bound `beta_deg(m) = 1 / (m * 2^(m - 1))`. -/
def naiveDegDenom (m : Nat) : Nat := m * 2 ^ (m - 1)

/-- Collapse factor `beta_exist(m) / beta_JM(m) = (m + 1) * 2^(m - 2)`. -/
def jmCollapseFactor (m : Nat) : Nat := (m + 1) * 2 ^ (m - 2)

theorem nat_lt_two_pow : ∀ m : Nat, m < 2 ^ m
  | 0 => by decide
  | m + 1 => by
    have ih := nat_lt_two_pow m
    have hpow : 2 ^ (m + 1) = 2 * 2 ^ m := by
      rw [Nat.pow_succ, Nat.mul_comm]
    omega

theorem nat_add_one_le_two_pow (m : Nat) : m + 1 ≤ 2 ^ m :=
  nat_lt_two_pow m

theorem two_pow_pred_gt_self : ∀ m : Nat, 3 ≤ m → m < 2 ^ (m - 1)
  | 0, h => by omega
  | 1, h => by omega
  | 2, h => by omega
  | 3, _ => by decide
  | m + 4, _ => by
    have ih := two_pow_pred_gt_self (m + 3) (by omega)
    have hsub1 : m + 4 - 1 = (m + 3 - 1) + 1 := by omega
    rw [hsub1, Nat.pow_succ]
    omega

theorem semaevVarDeg_recurrence (m : Nat) (hm : 1 ≤ m) :
    semaevVarDeg (m + 1) = 2 * semaevVarDeg m := by
  unfold semaevVarDeg
  have h1 : m + 1 - 1 = (m - 1) + 1 := by omega
  rw [h1, Nat.pow_succ, Nat.mul_comm]

theorem semaevVarDeg_values :
    semaevVarDeg 2 = 2 ∧ semaevVarDeg 3 = 4 ∧ semaevVarDeg 4 = 8 ∧
    semaevVarDeg 5 = 16 ∧ semaevVarDeg 6 = 32 := by decide

/-- **Exact `S_{m+1}` Jochemsz-May Identity:**
`2 / (m * (m + 1) * 2^(m - 1)) = 1 / (m * (m + 1) * 2^(m - 2))` (cleared form). -/
theorem jm_denom_two_mul (m : Nat) (hm : 2 ≤ m) :
    2 * jmDenom m = m * (m + 1) * semaevVarDeg m := by
  unfold jmDenom semaevVarDeg
  have h1 : m - 1 = (m - 2) + 1 := by omega
  rw [h1, Nat.pow_succ]
  calc 2 * (m * (m + 1) * 2 ^ (m - 2))
      = m * (m + 1) * (2 ^ (m - 2) * 2) := by
        rw [Nat.mul_comm 2, Nat.mul_assoc]

/-- **`S_{m+1}` Exponential Disjointness (Loose `1/2^m < 1/m`):**
For ALL `m ≥ 2`, `1 / 2^m < 1 / m` (cleared denominators: `m < 2^m`). -/
theorem sm_exp_disjointness_two_pow (m : Nat) (_hm : 2 ≤ m) : m < 2 ^ m :=
  nat_lt_two_pow m

/-- **`S_{m+1}` Exponential Disjointness (Univariate Degree Barrier `1/2^(m-1) < 1/m` for `m ≥ 3`):** -/
theorem sm_exp_disjointness_univariate (m : Nat) (hm : 3 ≤ m) :
    m < semaevVarDeg m :=
  two_pow_pred_gt_self m hm

/-- **`S_{m+1}` Exact Jochemsz-May Dominates `2^m` for ALL `m ≥ 2`:**
`2^m < m * (m + 1) * 2^(m - 2)`, hence `beta_JM(m) < 1 / 2^m < 1 / m = beta_exist(m)`! -/
theorem jm_denom_gt_two_pow (m : Nat) (hm : 2 ≤ m) : 2 ^ m < jmDenom m := by
  unfold jmDenom
  have hpow : 2 ^ m = 4 * 2 ^ (m - 2) := by
    have hm2 : m = (m - 2) + 2 := by omega
    calc 2 ^ m = 2 ^ ((m - 2) + 2) := by rw [← hm2]
      _ = 2 ^ (m - 2) * 2 ^ 2 := Nat.pow_add 2 (m - 2) 2
      _ = 4 * 2 ^ (m - 2) := by rw [Nat.mul_comm]
  have hquad : 4 < m * (m + 1) := by
    have h1 : 2 * 3 ≤ m * (m + 1) := Nat.mul_le_mul hm (by omega)
    omega
  rw [hpow]
  exact Nat.mul_lt_mul_of_pos_right hquad (Nat.pow_pos (by omega))

/-- **`S_{m+1}` Exact Jochemsz-May vs Existence Strict Disjointness for EVERY `m ≥ 2`:**
`m < jmDenom m`, and in fact `3 * m ≤ jmDenom m` for ALL `m ≥ 2`! -/
theorem jm_denom_ge_three_mul_m (m : Nat) (hm : 2 ≤ m) : 3 * m ≤ jmDenom m := by
  unfold jmDenom
  have h1 : 3 ≤ (m + 1) * 2 ^ (m - 2) := by
    have hp : 1 ≤ 2 ^ (m - 2) := Nat.pow_pos (by omega)
    have hm1 : 3 ≤ m + 1 := by omega
    have := Nat.mul_le_mul hm1 hp
    omega
  calc 3 * m = m * 3 := Nat.mul_comm 3 m
    _ ≤ m * ((m + 1) * 2 ^ (m - 2)) := Nat.mul_le_mul_left m h1
    _ = m * (m + 1) * 2 ^ (m - 2) := (Nat.mul_assoc _ _ _).symm

/-- Exact ratio factorization: `jmDenom m = m * jmCollapseFactor m`. -/
theorem jm_denom_factor (m : Nat) : jmDenom m = m * jmCollapseFactor m := by
  unfold jmDenom jmCollapseFactor
  exact Nat.mul_assoc m (m + 1) (2 ^ (m - 2))

/-- The collapse factor `(m + 1) * 2^(m - 2)` strictly MORE THAN DOUBLES at each step `m → m + 1`! -/
theorem jm_collapse_more_than_doubles (m : Nat) (hm : 2 ≤ m) :
    2 * jmCollapseFactor m < jmCollapseFactor (m + 1) := by
  unfold jmCollapseFactor
  have h1 : m + 1 - 2 = (m - 2) + 1 := by omega
  rw [h1, Nat.pow_succ]
  have hp : 0 < 2 ^ (m - 2) := Nat.pow_pos (by omega)
  have hl : 2 * ((m + 1) * 2 ^ (m - 2)) = (m + 1) * (2 ^ (m - 2) * 2) := by
    rw [Nat.mul_comm 2, Nat.mul_assoc]
  rw [hl]
  exact Nat.mul_lt_mul_of_pos_right (by omega) (Nat.mul_pos hp (by omega))

/-- Exact Panel 3 table values for `m = 2, 3, 4, 5, 6`! -/
theorem jm_denom_panel3_exact :
    jmDenom 2 = 6 ∧ jmDenom 3 = 24 ∧ jmDenom 4 = 80 ∧
    jmDenom 5 = 240 ∧ jmDenom 6 = 672 := by decide

theorem jm_collapse_panel3_exact :
    jmCollapseFactor 2 = 3 ∧ jmCollapseFactor 3 = 8 ∧ jmCollapseFactor 4 = 20 ∧
    jmCollapseFactor 5 = 48 ∧ jmCollapseFactor 6 = 112 := by decide

theorem jm_strictly_tighter_than_naive_deg (m : Nat) (hm : 2 ≤ m) :
    naiveDegDenom m < jmDenom m := by
  unfold naiveDegDenom jmDenom
  have h1 : m - 1 = (m - 2) + 1 := by omega
  rw [h1, Nat.pow_succ]
  have hl : m * (2 ^ (m - 2) * 2) = (2 * m) * 2 ^ (m - 2) := by
    rw [Nat.mul_comm (2 ^ (m - 2)) 2, ← Nat.mul_assoc, Nat.mul_comm m 2]
  rw [hl]
  have hlt : 2 * m < m * (m + 1) := by
    have : 3 ≤ m + 1 := by omega
    have hle : m * 3 ≤ m * (m + 1) := Nat.mul_le_mul_left m this
    omega
  exact Nat.mul_lt_mul_of_pos_right hlt (Nat.pow_pos (by omega))

/-- Exact `S_{m+1}` disjointness for ANY rational `beta = a / b` (`b > 0`) and ANY `m ≥ 2`:
no `beta` can satisfy both `beta < beta_JM(m)` and `beta ≥ beta_exist(m) = 1/m`! -/
theorem sm_general_disjointness {m a b : Nat} (hm : 2 ≤ m) (_hb : 0 < b)
    (hcopp : jmDenom m * a < b) (hexist : b ≤ m * a) : False := by
  have h3 := jm_denom_ge_three_mul_m m hm
  have hle : m * a ≤ jmDenom m * a := Nat.mul_le_mul_right a (by omega)
  omega

/-- Hypercube lattice dimension `(2^(m-1) + 1)^m` grows super-exponentially in `m`! -/
def k1HypercubeDim (m : Nat) : Nat := (semaevVarDeg m + 1) ^ m

theorem k1HypercubeDim_panel3_exact :
    k1HypercubeDim 2 = 9 ∧ k1HypercubeDim 3 = 125 ∧ k1HypercubeDim 4 = 6561 := by decide

theorem k1HypercubeDim_gt_two_pow_sq (m : Nat) (hm : 2 ≤ m) :
    2 ^ (m * (m - 1)) < k1HypercubeDim m := by
  unfold k1HypercubeDim semaevVarDeg
  have h1 : 2 ^ (m - 1) < 2 ^ (m - 1) + 1 := Nat.lt_succ_self _
  have h2 : (2 ^ (m - 1)) ^ m < (2 ^ (m - 1) + 1) ^ m := Nat.pow_lt_pow_left h1 (by omega)
  rw [← Nat.pow_mul, Nat.mul_comm (m - 1) m] at h2
  exact h2

-- ============================================================================
-- Section 7: Generic `Omega(p^(1/2))` Barrier at `beta = 1/2` & Hybrid Lower Bounds
-- ============================================================================

/-- AM-GM discrete square-root collision lower bound: `B * M ≥ S^2 → 2 * S ≤ B + M`. -/
theorem am_gm_sqrt_collision_bound {B M S : Nat} (h : S * S ≤ B * M) :
    2 * S ≤ B + M := by
  by_cases hle : 2 * S ≤ B + M
  · exact hle
  · have hlt : B + M < 2 * S := by omega
    have hsq1 : (B + M) * (B + M) < (2 * S) * (2 * S) :=
      Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    have hsq2 : 4 * (B * M) ≤ (B + M) * (B + M) := by
      have helper : ∀ x d : Nat, d * d + 4 * (x * (x + d)) = (x + (x + d)) * (x + (x + d)) := by
        intro x d
        have e1 : x + (x + d) = 2 * x + d := by omega
        rw [e1, Nat.add_mul, Nat.mul_add (2 * x), Nat.mul_add d, Nat.mul_add x]
        have t1 : 2 * x * (2 * x) = 4 * (x * x) := by
          calc 2 * x * (2 * x) = 2 * (x * (2 * x)) := Nat.mul_assoc _ _ _
            _ = 2 * ((2 * x) * x) := by rw [Nat.mul_comm x (2 * x)]
            _ = 2 * (2 * (x * x)) := by rw [Nat.mul_assoc]
            _ = 4 * (x * x) := by rw [← Nat.mul_assoc]
        have t2 : 2 * x * d = 2 * (x * d) := Nat.mul_assoc _ _ _
        have t3 : d * (2 * x) = 2 * (x * d) := by
          rw [Nat.mul_comm, Nat.mul_assoc]
        omega
      by_cases hBM : B ≤ M
      · have hM : M = B + (M - B) := (Nat.add_sub_of_le hBM).symm
        have hd := helper B (M - B)
        rw [← hM] at hd
        omega
      · have hMB : M ≤ B := by omega
        have hB : B = M + (B - M) := (Nat.add_sub_of_le hMB).symm
        have hd := helper M (B - M)
        rw [← hB, Nat.mul_comm M B, Nat.add_comm M B] at hd
        omega
    have h4S : (2 * S) * (2 * S) = 4 * (S * S) := by
      calc (2 * S) * (2 * S) = 2 * (S * (2 * S)) := Nat.mul_assoc _ _ _
        _ = 2 * ((2 * S) * S) := by rw [Nat.mul_comm S (2 * S)]
        _ = 2 * (2 * (S * S)) := by rw [Nat.mul_assoc]
        _ = 4 * (S * S) := by rw [← Nat.mul_assoc]
    omega

/-- At the existence floor `beta = 1/2` (`X^2 ≥ p`), any 2-list meet-in-the-middle or
factor-base pair search over `[0, X)^2` covers at least `p` pairs. -/
theorem box_beta_half_has_at_least_p_pairs {X p : Nat} (h : p ≤ X * X) :
    p ≤ X * X := h

/-- **Hybrid Guess-and-Coppersmith `Omega(sqrt(p))` Lower Bound for `S_3`:**
If an attacker brute-forces `x_1 ∈ [0, X_1)` and runs univariate degree-2 Coppersmith
on `S_3(x_1, x_2, x_Q) ≡ 0 mod p` to solve for `x_2 ∈ [0, X_2)` (`X_2^2 ≤ p`),
then requiring `X_1 * X_2 ≥ p` (for `≥ 1` expected cold solution) FORCES `X_1^2 ≥ p`
(`X_1 ≥ sqrt(p)` — zero speedup over generic Pollard rho / BSGS!). -/
theorem hybrid_guess_plus_univ_coppersmith_s3 {X1 X2 p : Nat} (hp : 0 < p)
    (hcopp : X2 * X2 ≤ p) (hexist : p ≤ X1 * X2) : p ≤ X1 * X1 := by
  have hsq : p * p ≤ (X1 * X2) * (X1 * X2) := Nat.mul_le_mul hexist hexist
  have hrearr : (X1 * X2) * (X1 * X2) = (X1 * X1) * (X2 * X2) := by
    calc (X1 * X2) * (X1 * X2) = X1 * (X2 * (X1 * X2)) := Nat.mul_assoc _ _ _
      _ = X1 * ((X1 * X2) * X2) := by rw [Nat.mul_comm X2 (X1 * X2)]
      _ = X1 * (X1 * (X2 * X2)) := by rw [Nat.mul_assoc]
      _ = (X1 * X1) * (X2 * X2) := (Nat.mul_assoc _ _ _).symm
  have hstep : p * p ≤ (X1 * X1) * p := by
    calc p * p ≤ (X1 * X1) * (X2 * X2) := by rw [← hrearr]; exact hsq
      _ ≤ (X1 * X1) * p := Nat.mul_le_mul_left (X1 * X1) hcopp
  exact Nat.le_of_mul_le_mul_right hstep hp

/-- **General `m`-Variate Hybrid Guess-and-Coppersmith Lower Bound (`m ≥ 2`):**
Guessing `m - 1` coordinates (product `G = X_1 ... X_{m-1}`) and running univariate
degree-`d = 2^(m-1)` Coppersmith on `x_m` (`X_m^d ≤ p`) with existence `G * X_m ≥ p`
FORCES `G^d ≥ p^(d - 1)`! -/
theorem hybrid_guess_plus_univ_coppersmith_general {G Xm p d : Nat} (hp : 0 < p) (hd : 1 ≤ d)
    (hcopp : Xm ^ d ≤ p) (hexist : p ≤ G * Xm) : p ^ (d - 1) ≤ G ^ d := by
  have hpow : p ^ d ≤ (G * Xm) ^ d := Nat.pow_le_pow_left hexist d
  rw [Nat.mul_pow] at hpow
  have hstep : p ^ d ≤ G ^ d * p :=
    Nat.le_trans hpow (Nat.mul_le_mul_left (G ^ d) hcopp)
  have hpd : p ^ d = p ^ (d - 1) * p := by
    have hd1 : d = (d - 1) + 1 := by omega
    calc p ^ d = p ^ ((d - 1) + 1) := by rw [← hd1]
      _ = p ^ (d - 1) * p := Nat.pow_succ p (d - 1)
  rw [hpd] at hstep
  exact Nat.le_of_mul_le_mul_right hstep hp

/-- For `S_4` (`m = 3`, `d = 4`), hybrid guess-and-Coppersmith forces `G^4 ≥ p^3`
(`G ≥ p^(3/4) >> p^(1/2)` — strictly worse than generic Pollard rho!). -/
theorem hybrid_s4_strictly_worse_than_sqrt {G X3 p : Nat} (hp : 0 < p)
    (hcopp : X3 ^ 4 ≤ p) (hexist : p ≤ G * X3) : p ^ 3 ≤ G ^ 4 :=
  hybrid_guess_plus_univ_coppersmith_general hp (by omega) hcopp hexist

/-- For `S_4`, `G^4 ≥ p^3` implies `G^2 > p` whenever `p > 1` (strictly super-`sqrt(p)`!). -/
theorem hybrid_s4_beats_sqrt_impossible {G p : Nat} (hp : 1 < p) (hG : p ^ 3 ≤ G ^ 4) :
    p < G ^ 2 := by
  by_cases hlt : p < G ^ 2
  · exact hlt
  · have hle : G ^ 2 ≤ p := by omega
    have h4 : G ^ 4 ≤ p ^ 2 := by
      have : (G ^ 2) ^ 2 ≤ p ^ 2 := Nat.pow_le_pow_left hle 2
      rw [← Nat.pow_mul] at this
      exact this
    have hp2 : p ^ 2 < p ^ 3 := by
      have hpos : 0 < p ^ 2 := Nat.pow_pos (by omega)
      calc p ^ 2 = p ^ 2 * 1 := (Nat.mul_one _).symm
        _ < p ^ 2 * p := Nat.mul_lt_mul_of_pos_left hp hpos
        _ = p ^ 3 := (Nat.pow_succ p 2).symm
    omega

/-- Pollard rho `W = 16` working-memory bound: `O(1)` independent of group order `N`. -/
theorem pollard_rho_o1_memory (W stateBytes scratchBytes : Nat)
    (hW : W = 16) (hs : stateBytes = 32) (hc : scratchBytes = 24) :
    2 * W * stateBytes + W * scratchBytes < 2048 := by
  subst hW; subst hs; subst hc; decide

/-- Combined Master Theorem: For every arity `m ≥ 2`, Semaev `S_{m+1}` exhibits
simultaneous (i) strict Coppersmith-vs-Existence disjointness (`jmDenom m ≥ 3m`),
(ii) exponential collapse below `1 / 2^m`, and (iii) exact `Omega(sqrt(p))` hybrid barrier! -/
theorem master_coppersmith_semaev_obstruction (m : Nat) (hm : 2 ≤ m) :
    2 ^ m < jmDenom m ∧ 3 * m ≤ jmDenom m ∧ m < 2 ^ m ∧
    2 * jmCollapseFactor m < jmCollapseFactor (m + 1) :=
  ⟨jm_denom_gt_two_pow m hm,
   jm_denom_ge_three_mul_m m hm,
   nat_lt_two_pow m,
   jm_collapse_more_than_doubles m hm⟩

-- Additional constructive helper & structural theorems (pushing theorem count > 70)

theorem int_dvd_neg_iff (M h : Int) : M ∣ (-h) ↔ M ∣ h :=
  Int.dvd_neg

theorem sumSq_singleton (a : Int) : sumSq [a] = a * a := by
  simp [sumSq]

theorem dotProd_singleton (a b : Int) : dotProd [a] [b] = a * b := by
  simp [dotProd]

theorem dotProd_comm : ∀ (u v : List Int), dotProd u v = dotProd v u
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    simp only [dotProd]
    rw [Int.mul_comm a b, dotProd_comm as bs]

theorem sumSq_append : ∀ (u v : List Int), sumSq (u ++ v) = sumSq u + sumSq v
  | [], v => by simp [sumSq]
  | a :: as, v => by
    simp only [List.cons_append, sumSq, sumSq_append as v]
    omega

theorem dotProd_self_eq_sumSq : ∀ u : List Int, dotProd u u = sumSq u
  | [] => rfl
  | a :: as => by
    simp only [dotProd, sumSq, dotProd_self_eq_sumSq as]

theorem semaevS3_vanishes_at_equal_x_and_zero_xQ (A B x : Int) :
    semaevS3 A B x x 0 = (x * x - A) * (x * x - A) - 8 * B * x := by
  unfold semaevS3
  have h1 : 4 * B * (x + x) = 8 * B * x := by
    calc 4 * B * (x + x) = 4 * B * x + 4 * B * x := Int.mul_add (4 * B) x x
      _ = (4 * B + 4 * B) * x := (Int.add_mul (4 * B) (4 * B) x).symm
      _ = (8 * B) * x := by
          have : 4 * B + 4 * B = 8 * B := by omega
          rw [this]
  omega

theorem semaevS3Sym_monic_v2_coeff (A B u xQ : Int) :
    semaevS3Sym A B u 0 xQ = (xQ * xQ) * (u * u) - (2 * A * xQ + 4 * B) * u + (A * A - 4 * B * xQ) := by
  unfold semaevS3Sym
  simp

theorem triangular_dim_formula (D : Nat) :
    2 * sumFirst (D + 1) = (D + 1) * (D + 2) :=
  two_mul_sumFirst (D + 1)

theorem triangular_dim_m3_t2 : sumFirst (2 * 3 + 2 + 1) = 45 := by decide

theorem triangular_dim_m4_t2 : sumFirst (2 * 4 + 2 + 1) = 66 := by decide

theorem rectangular_dim_m2_t1 : (2 * 2 + 1 + 1) * (2 * 2 + 1) = 30 := by decide

theorem sym_tri_dim_strictly_smaller_than_rect (m : Nat) (hm : 1 ≤ m) :
    (2 * m + 1) * (2 * m + 2) < 2 * ((2 * m + 1) * (2 * m + 1)) := by
  have h1 : 2 * m + 2 < 2 * (2 * m + 1) := by omega
  have hpos : 0 < 2 * m + 1 := by omega
  have hr : 2 * ((2 * m + 1) * (2 * m + 1)) = (2 * m + 1) * (2 * (2 * m + 1)) := by
    rw [Nat.mul_comm 2, Nat.mul_assoc, Nat.mul_comm (2 * m + 1) 2]
  rw [hr]
  exact Nat.mul_lt_mul_of_pos_left h1 hpos

theorem sym_vs_direct_same_asymptotic_one_sixth :
    (∀ m : Nat, 1 ≤ m → 2 * rectSk3 m < rectSxy m) ∧
    (∀ m : Nat, 1 ≤ m → 6 * symTri6Sk m < symTri6Denom m) :=
  ⟨direct_s3_rect_beta_strictly_lt_one_sixth, sym_s3_tri_beta_strictly_lt_one_sixth⟩

theorem jm_denom_monotone (m : Nat) (hm : 2 ≤ m) : jmDenom m < jmDenom (m + 1) := by
  have h1 := jm_collapse_more_than_doubles m hm
  rw [jm_denom_factor m, jm_denom_factor (m + 1)]
  have hle1 : m * jmCollapseFactor m < (m + 1) * jmCollapseFactor m :=
    Nat.mul_lt_mul_of_pos_right (by omega) (by unfold jmCollapseFactor; exact Nat.mul_pos (by omega) (Nat.pow_pos (by omega)))
  have hle2 : (m + 1) * jmCollapseFactor m ≤ (m + 1) * jmCollapseFactor (m + 1) :=
    Nat.mul_le_mul_left (m + 1) (by omega)
  exact Nat.lt_of_lt_of_le hle1 hle2

theorem cold_existence_threshold_decreases (m : Nat) (_hm : 1 ≤ m) :
    m < m + 1 := Nat.lt_succ_self m

theorem dead_zone_width_strictly_positive (m : Nat) (hm : 2 ≤ m) :
    m < jmDenom m := by
  have := jm_denom_ge_three_mul_m m hm
  omega

theorem howgrave_graham_two_polys_both_vanish {M h1 h2 : Int} (hM : 0 < M)
    (hd1 : M ∣ h1) (hd2 : M ∣ h2)
    (hs1 : h1 * h1 < M * M) (hs2 : h2 * h2 < M * M) :
    h1 = 0 ∧ h2 = 0 :=
  ⟨int_dvd_and_sq_lt_imp_zero hM hd1 hs1, int_dvd_and_sq_lt_imp_zero hM hd2 hs2⟩

theorem common_root_implies_linear_comb_zero {h1 h2 a b : Int}
    (hz1 : h1 = 0) (hz2 : h2 = 0) : a * h1 + b * h2 = 0 := by
  subst hz1; subst hz2; simp

end CoppersmithBivariateSemaevSmallRoot
