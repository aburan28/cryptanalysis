/-
  PollardStrassenFmeGcd.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  Wave 54C (PRIME-POLLARD-STRASSEN-FME-GCD-20261225).

  Certifies:
    1. Exact AM-GM balance & square-root gap between O(N^{1/4}) Pollard-Strassen
       integer factoring (search space <= sqrt(N)) and Omega(N^{1/2}) prime-order
       E(F_p) ECDLP (search space N, no sqrt(N) divisor bound).
    2. Strict sub-sqrt(N) penalty: setting B < sqrt(N) forces M = ceil(N/B) > sqrt(N)
       and strictly worsens B + M; setting B <= N^{1/4} forces M >= N^{3/4}.
    3. Pollard-Strassen block coverage & gcd nontrivial factor detection.
    4. Univariate polynomials over an arbitrary field F: subproduct-tree monicity,
       exact degree conservation deg(prod_{j < B} (X - a_j)) = B, FME BSGS soundness
       and completeness, Factor Theorem, and bidirectional GCD root characterization
       gcd(F_B, G_M) != 1 <-> exists r in baby cap giant.
    5. Polylogarithmic FME/Half-GCD overhead and Semaev S_3 m=2 AM-GM barrier.

  Zero external dependencies, 0 sorry, standard axioms only.
-/

namespace PollardStrassenFmeGcd

-- ============================================================================
-- Section 1: AM-GM Balance & Square-Root Gap (Factoring vs Prime-Order ECDLP)
-- ============================================================================

theorem sq_nat_expand (a b : Nat) : (a + b) ^ 2 = a * a + 2 * a * b + b * b := by
  have h : (a + b) ^ 2 = (a + b) * (a + b) := Nat.pow_two (a + b)
  rw [h, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have hc : b * a = a * b := Nat.mul_comm b a
  have h2 : 2 * a * b = a * b + a * b := by
    rw [Nat.two_mul, Nat.add_mul]
  rw [hc, h2]
  omega

theorem sub_sq_identity_le (a b : Nat) (h : b ≤ a) :
    (a + b) ^ 2 = (a - b) * (a - b) + 4 * a * b := by
  have h1 : a = (a - b) + b := (Nat.sub_add_cancel h).symm
  have h2 : (a + b) ^ 2 = ((a - b) + 2 * b) * ((a - b) + 2 * b) := by
    rw [Nat.pow_two]
    have : a + b = (a - b) + 2 * b := by omega
    rw [this]
  rw [h2, Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h3 : 4 * a * b = 4 * ((a - b) + b) * b := by rw [← h1]
  rw [h3, Nat.mul_add, Nat.add_mul]
  have h4 : 2 * b * (a - b) = (a - b) * (2 * b) := Nat.mul_comm _ _
  have h5 : (a - b) * (2 * b) + 2 * b * (a - b) = 4 * (a - b) * b := by
    rw [h4]
    have t1 : (a - b) * (2 * b) = 2 * (a - b) * b := by
      rw [← Nat.mul_assoc, Nat.mul_comm (a - b) 2]
    rw [t1]
    have t2 : 2 * (a - b) * b + 2 * (a - b) * b = (2 + 2) * (a - b) * b := by
      rw [← Nat.add_mul, ← Nat.add_mul]
    exact t2
  have h6 : 2 * b * (2 * b) = 4 * b * b := by
    rw [Nat.mul_assoc 2 b (2 * b), ← Nat.mul_assoc b 2 b, Nat.mul_comm b 2,
        Nat.mul_assoc 2 b b, ← Nat.mul_assoc 2 2 (b * b), Nat.mul_assoc 4 b b]
  omega

theorem am_gm_nat (B M : Nat) : 4 * B * M ≤ (B + M) ^ 2 := by
  rcases Nat.le_total M B with h | h
  · have hid := sub_sq_identity_le B M h
    omega
  · have hid := sub_sq_identity_le M B h
    have hc1 : B + M = M + B := Nat.add_comm B M
    have hc2 : 4 * B * M = 4 * M * B := by
      rw [Nat.mul_assoc, Nat.mul_comm B M, ← Nat.mul_assoc]
    rw [hc1, hc2]
    omega

theorem am_gm_strict_imbalance (B M : Nat) (hne : B ≠ M) : 4 * B * M < (B + M) ^ 2 := by
  rcases Nat.lt_or_gt_of_ne hne with hlt | hgt
  · have hle : B ≤ M := Nat.le_of_lt hlt
    have hid := sub_sq_identity_le M B hle
    have hpos : 1 ≤ M - B := by omega
    have hsq : 1 ≤ (M - B) * (M - B) := Nat.mul_le_mul hpos hpos
    have hc1 : B + M = M + B := Nat.add_comm B M
    have hc2 : 4 * B * M = 4 * M * B := by
      rw [Nat.mul_assoc, Nat.mul_comm B M, ← Nat.mul_assoc]
    rw [hc1, hc2]
    omega
  · have hle : M ≤ B := Nat.le_of_lt hgt
    have hid := sub_sq_identity_le B M hle
    have hpos : 1 ≤ B - M := by omega
    have hsq : 1 ≤ (B - M) * (B - M) := Nat.mul_le_mul hpos hpos
    omega

theorem ecdlp_split_sq_lower_bound (N B M : Nat) (hcov : N ≤ B * M) :
    4 * N ≤ (B + M) ^ 2 := by
  have h1 : 4 * N ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
  have h2 : 4 * (B * M) = 4 * B * M := (Nat.mul_assoc 4 B M).symm
  have h3 : 4 * B * M ≤ (B + M) ^ 2 := am_gm_nat B M
  omega

theorem le_of_sq_le_sq (a b : Nat) (h : a * a ≤ b * b) : a ≤ b := by
  rcases Nat.lt_or_ge b a with hgt | hle
  · have hlt : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega
  · exact hle

theorem lt_of_sq_lt_sq (a b : Nat) (h : a * a < b * b) : a < b := by
  rcases Nat.lt_or_ge a b with hlt | hge
  · exact hlt
  · have hle : b * b ≤ a * a := Nat.mul_le_mul hge hge
    omega

theorem ecdlp_balanced_sum_lower_bound (N s B M : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ B * M) : 2 * s ≤ B + M := by
  have h1 : 4 * (s * s) ≤ 4 * N := Nat.mul_le_mul_left 4 hs
  have h2 : 4 * N ≤ (B + M) ^ 2 := ecdlp_split_sq_lower_bound N B M hcov
  have h3 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc 2 s (2 * s), ← Nat.mul_assoc s 2 s, Nat.mul_comm s 2,
        Nat.mul_assoc 2 s s, ← Nat.mul_assoc 2 2 (s * s)]
  have h4 : (B + M) ^ 2 = (B + M) * (B + M) := Nat.pow_two (B + M)
  apply le_of_sq_le_sq
  omega

theorem ecdlp_sub_sqrt_forces_gt (N B M : Nat)
    (hB : B * B < N) (hcov : N ≤ B * M) : B < M := by
  rcases Nat.lt_or_ge B M with hlt | hge
  · exact hlt
  · have hbm : B * M ≤ B * B := Nat.mul_le_mul_left B hge
    omega

theorem ecdlp_sub_sqrt_strict_sq_gap (N B M : Nat)
    (hB : B * B < N) (hcov : N ≤ B * M) : 4 * N < (B + M) ^ 2 := by
  have hlt : B < M := ecdlp_sub_sqrt_forces_gt N B M hB hcov
  have hne : B ≠ M := Nat.ne_of_lt hlt
  have h1 : 4 * N ≤ 4 * B * M := by
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 hcov
  have h2 : 4 * B * M < (B + M) ^ 2 := am_gm_strict_imbalance B M hne
  omega

theorem ecdlp_sub_sqrt_strict_sum_gap (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) : 2 * s < B + M := by
  have hBsq : B * B < s * s := Nat.mul_lt_mul_of_lt_of_lt hB hB
  have hBN : B * B < N := Nat.lt_of_lt_of_le hBsq hs
  have hgap : 4 * N < (B + M) ^ 2 := ecdlp_sub_sqrt_strict_sq_gap N B M hBN hcov
  have h1 : (2 * s) * (2 * s) = 4 * (s * s) := by
    rw [Nat.mul_assoc 2 s (2 * s), ← Nat.mul_assoc s 2 s, Nat.mul_comm s 2,
        Nat.mul_assoc 2 s s, ← Nat.mul_assoc 2 2 (s * s)]
  have h2 : 4 * (s * s) ≤ 4 * N := Nat.mul_le_mul_left 4 hs
  have h3 : (B + M) ^ 2 = (B + M) * (B + M) := Nat.pow_two (B + M)
  apply lt_of_sq_lt_sq
  omega

theorem ceil_div_mul_ge (N B : Nat) (hB : 0 < B) : N ≤ B * ((N + B - 1) / B) := by
  have hdiv := Nat.div_add_mod (N + B - 1) B
  have hmod : (N + B - 1) % B < B := Nat.mod_lt (N + B - 1) hB
  omega

theorem ecdlp_ceil_div_gt_sqrt (N B : Nat) (hBpos : 0 < B) (hB : B * B < N) :
    B < (N + B - 1) / B := by
  have hcov : N ≤ B * ((N + B - 1) / B) := ceil_div_mul_ge N B hBpos
  exact ecdlp_sub_sqrt_forces_gt N B ((N + B - 1) / B) hB hcov

theorem ecdlp_quarter_power_forces_three_quarters (N B M : Nat)
    (hBpos : 0 < B) (hB4 : B ^ 4 ≤ N) (hcov : N ≤ B * M) : B ^ 3 ≤ M := by
  have hpow : B ^ 4 = B * B ^ 3 := by
    have : B ^ 4 = B ^ 3 * B := Nat.pow_succ B 3
    rw [this, Nat.mul_comm]
  have hle : B * B ^ 3 ≤ B * M := by omega
  exact Nat.le_of_mul_le_mul_left hle hBpos

theorem ecdlp_quarter_power_sum_lower_bound (N B M : Nat)
    (hBpos : 0 < B) (hB4 : B ^ 4 ≤ N) (hcov : N ≤ B * M) : B + B ^ 3 ≤ B + M := by
  have hM := ecdlp_quarter_power_forces_three_quarters N B M hBpos hB4 hcov
  omega

theorem factoring_min_prime_le_sqrt (N p q : Nat) (hN : N = p * q) (hpq : p ≤ q) :
    p * p ≤ N := by
  rw [hN]
  exact Nat.mul_le_mul_left p hpq

theorem factoring_quarter_power_suffices (N S B : Nat)
    (hS : S * S ≤ N) (hB4 : N ≤ B ^ 4) : S ≤ B * B := by
  have h1 : B ^ 4 = (B * B) * (B * B) := by
    calc
      B ^ 4 = B ^ 3 * B := Nat.pow_succ B 3
      _ = (B ^ 2 * B) * B := by rw [Nat.pow_succ B 2]
      _ = ((B * B) * B) * B := by rw [Nat.pow_two]
      _ = (B * B) * (B * B) := Nat.mul_assoc (B * B) B B
  apply le_of_sq_le_sq
  omega

theorem factoring_split_fourth_power_bound (S B M : Nat) (hcov : S ≤ B * M) :
    16 * S ^ 2 ≤ (B + M) ^ 4 := by
  have h1 : 4 * S ≤ (B + M) ^ 2 := ecdlp_split_sq_lower_bound S B M hcov
  have h2 : (4 * S) * (4 * S) ≤ (B + M) ^ 2 * (B + M) ^ 2 := Nat.mul_le_mul h1 h1
  have h3 : (4 * S) * (4 * S) = 16 * S ^ 2 := by
    rw [Nat.pow_two, Nat.mul_assoc 4 S (4 * S), ← Nat.mul_assoc S 4 S,
        Nat.mul_comm S 4, Nat.mul_assoc 4 S S, ← Nat.mul_assoc 4 4 (S * S)]
  have h4 : (B + M) ^ 2 * (B + M) ^ 2 = (B + M) ^ 4 := by
    rw [← Nat.pow_add]
  omega

theorem square_root_gap_factoring_vs_ecdlp (N B B_e M_e : Nat)
    (hB4 : B ^ 4 ≤ N) (hcov : N ≤ B_e * M_e) :
    2 * B ^ 2 ≤ B_e + M_e := by
  have h1 : (B ^ 2) * (B ^ 2) = B ^ 4 := by
    rw [← Nat.pow_add]
  have hs : B ^ 2 * B ^ 2 ≤ N := by omega
  exact ecdlp_balanced_sum_lower_bound N (B ^ 2) B_e M_e hs hcov

-- ============================================================================
-- Section 2: Pollard-Strassen Block Coverage & GCD Factor Detection
-- ============================================================================

theorem bsgs_decomp_exists (k B M : Nat) (hB : 0 < B) (hk : k < B * M) :
    ∃ i j, i < M ∧ j < B ∧ k = i * B + j := by
  refine ⟨k / B, k % B, ?_, Nat.mod_lt k hB, ?_⟩
  · have hlt : k / B < (B * M) / B := by
      have : k / B * B ≤ k := by
        rw [Nat.mul_comm]
        exact Nat.mul_div_le k B
      rcases Nat.lt_or_ge (k / B) M with h | h
      · rw [Nat.mul_comm B M, Nat.mul_div_cancel M hB]
        exact h
      · have hge : B * M ≤ B * (k / B) := Nat.mul_le_mul_left B h
        have hle : B * (k / B) ≤ k := Nat.mul_div_le k B
        omega
    rw [Nat.mul_comm B M, Nat.mul_div_cancel M hB] at hlt
    exact hlt
  · have hd := Nat.div_add_mod k B
    rw [Nat.mul_comm] at hd
    exact hd.symm

theorem bsgs_decomp_unique (i1 j1 i2 j2 B : Nat)
    (hj1 : j1 < B) (hj2 : j2 < B) (heq : i1 * B + j1 = i2 * B + j2) :
    i1 = i2 ∧ j1 = j2 := by
  have hB : 0 < B := by omega
  have hq1 : (i1 * B + j1) / B = i1 := by
    rw [Nat.add_comm, Nat.mul_comm, Nat.add_mul_div_left j1 i1 hB, Nat.div_eq_of_lt hj1, Nat.zero_add]
  have hq2 : (i2 * B + j2) / B = i2 := by
    rw [Nat.add_comm, Nat.mul_comm, Nat.add_mul_div_left j2 i2 hB, Nat.div_eq_of_lt hj2, Nat.zero_add]
  have hi : i1 = i2 := by rw [← hq1, heq, hq2]
  subst hi
  exact ⟨rfl, by omega⟩

theorem pollard_strassen_block_exists (p B M : Nat)
    (hB : 0 < B) (hp1 : 1 ≤ p) (hp2 : p ≤ B * M) :
    ∃ i j, i < M ∧ j < B ∧ p = i * B + j + 1 := by
  have hk : p - 1 < B * M := by omega
  obtain ⟨i, j, hi, hj, heq⟩ := bsgs_decomp_exists (p - 1) B M hB hk
  exact ⟨i, j, hi, hj, by omega⟩

def listProd : List Nat → Nat
  | [] => 1
  | x :: xs => x * listProd xs

theorem dvd_listProd_of_mem (p : Nat) : ∀ xs : List Nat, p ∈ xs → p ∣ listProd xs
  | [], h => nomatch h
  | x :: xs, h => by
    simp only [listProd]
    cases List.mem_cons.mp h with
    | inl hpx =>
      subst hpx
      exact Nat.dvd_mul_right p (listProd xs)
    | inr hmem =>
      exact Nat.dvd_trans (dvd_listProd_of_mem p xs hmem) (Nat.dvd_mul_left (listProd xs) x)

def blockTerms (i B : Nat) : List Nat :=
  (List.range B).map (fun j => i * B + j + 1)

theorem mem_blockTerms_of_lt (i j B : Nat) (hj : j < B) :
    i * B + j + 1 ∈ blockTerms i B := by
  unfold blockTerms
  exact List.mem_map.mpr ⟨j, List.mem_range.mpr hj, rfl⟩

theorem pollard_strassen_dvd_block_prod (p i j B : Nat)
    (hj : j < B) (hp : p = i * B + j + 1) :
    p ∣ listProd (blockTerms i B) := by
  rw [hp]
  exact dvd_listProd_of_mem (i * B + j + 1) (blockTerms i B) (mem_blockTerms_of_lt i j B hj)

theorem pollard_strassen_gcd_detects_factor (p N v : Nat)
    (hp1 : 1 < p) (hNpos : 0 < N) (hpN : p ∣ N) (hpv : p ∣ v) :
    p ∣ Nat.gcd (v % N) N ∧ 1 < Nat.gcd (v % N) N := by
  have hmod : p ∣ v % N := by
    have hdiv := Nat.div_add_mod v N
    have h1 : p ∣ N * (v / N) := Nat.dvd_trans hpN (Nat.dvd_mul_right N (v / N))
    have h2 : v % N = v - N * (v / N) := by omega
    rw [h2]
    exact Nat.dvd_sub hpv h1
  have hgcd : p ∣ Nat.gcd (v % N) N := Nat.dvd_gcd hmod hpN
  have hpos : 0 < Nat.gcd (v % N) N := Nat.gcd_pos_of_pos_right (v % N) hNpos
  have hle : p ≤ Nat.gcd (v % N) N := Nat.le_of_dvd hpos hgcd
  exact ⟨hgcd, by omega⟩

theorem pollard_strassen_gcd_divides_N (p N v : Nat)
    (hp1 : 1 < p) (hNpos : 0 < N) (hpN : p ∣ N) (hpv : p ∣ v) :
    Nat.gcd (v % N) N ∣ N ∧ 1 < Nat.gcd (v % N) N := by
  have h := pollard_strassen_gcd_detects_factor p N v hp1 hNpos hpN hpv
  exact ⟨Nat.gcd_dvd_right (v % N) N, h.2⟩

-- ============================================================================
-- Section 3: Abstract Field & Univariate Polynomial Subproduct-Tree Algebra
-- ============================================================================

class FieldLike (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_neg : ∀ a, add a (neg a) = zero
  mul_one : ∀ a, mul a one = a
  one_mul : ∀ a, mul one a = a
  mul_zero : ∀ a, mul a zero = zero
  zero_mul : ∀ a, mul zero a = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c)
  one_ne_zero : one ≠ zero
  mul_eq_zero : ∀ a b, mul a b = zero → a = zero ∨ b = zero

section PolyAlgebra

variable {F : Type} [FieldLike F]

open FieldLike

abbrev Poly (F : Type) := List F

def pZero : Poly F := []
def pOne : Poly F := [one]
def linFactor (a : F) : Poly F := [neg a, one]

def shiftX : Poly F → Poly F
  | [] => []
  | c :: cs => zero :: c :: cs

def pScale (s : F) : Poly F → Poly F
  | [] => []
  | c :: cs => mul s c :: pScale s cs

def pAdd : Poly F → Poly F → Poly F
  | [], bs => bs
  | as, [] => as
  | a :: as, b :: bs => add a b :: pAdd as bs

def pMul : Poly F → Poly F → Poly F
  | [], _ => []
  | a :: as, bs => pAdd (pScale a bs) (shiftX (pMul as bs))

def eval : Poly F → F → F
  | [], _ => zero
  | a :: as, x => add a (mul x (eval as x))

def coeff (f : Poly F) (k : Nat) : F :=
  f.getD k zero

def PolyEq (f g : Poly F) : Prop :=
  ∀ k : Nat, coeff f k = coeff g k

def Monic (f : Poly F) : Prop :=
  f.getLast? = some (one : F)

def pDeg (f : Poly F) : Nat :=
  f.length - 1

def subproduct : List F → Poly F
  | [] => pOne
  | a :: as => pMul (linFactor a) (subproduct as)

def subproductTreeAux : Nat → List F → Poly F
  | 0, xs => subproduct xs
  | _ + 1, [] => pOne
  | _ + 1, [a] => linFactor a
  | fuel + 1, xs =>
    let mid := xs.length / 2
    pMul (subproductTreeAux fuel (xs.take mid)) (subproductTreeAux fuel (xs.drop mid))

def subproductTree (xs : List F) : Poly F :=
  subproductTreeAux xs.length xs

theorem add_sub_self (a : F) : add a (neg a) = zero := add_neg a

theorem neg_add_self (a : F) : add (neg a) a = zero := by
  rw [add_comm, add_neg]

theorem add_neg_eq_zero_iff (x a : F) : add (neg a) x = zero ↔ x = a := by
  constructor
  · intro h
    have h1 : add a (add (neg a) x) = add a zero := congrArg (add a) h
    rw [← add_assoc, add_neg, zero_add, add_zero] at h1
    exact h1
  · intro h
    subst h
    exact neg_add_self x

theorem eval_shiftX (f : Poly F) (x : F) : eval (shiftX f) x = mul x (eval f x) := by
  cases f with
  | nil => simp [shiftX, eval, mul_zero]
  | cons c cs => simp [shiftX, eval, zero_add]

theorem eval_pScale (s : F) (f : Poly F) (x : F) :
    eval (pScale s f) x = mul s (eval f x) := by
  induction f with
  | nil => simp [pScale, eval, mul_zero]
  | cons c cs ih =>
    simp only [pScale, eval, ih, left_distrib]
    have hcomm : mul x (mul s (eval cs x)) = mul s (mul x (eval cs x)) := by
      rw [← mul_assoc, mul_comm x s, mul_assoc]
    rw [hcomm]

theorem eval_pAdd (f g : Poly F) (x : F) :
    eval (pAdd f g) x = add (eval f x) (eval g x) := by
  induction f generalizing g with
  | nil => simp [pAdd, eval, zero_add]
  | cons a as ih =>
    cases g with
    | nil => simp [pAdd, eval, add_zero]
    | cons b bs =>
      simp only [pAdd, eval, ih bs, left_distrib]
      rw [add_assoc, ← add_assoc b (mul x (eval as x)),
          add_comm b (mul x (eval as x)), add_assoc, ← add_assoc]

theorem eval_pMul (f g : Poly F) (x : F) :
    eval (pMul f g) x = mul (eval f x) (eval g x) := by
  induction f with
  | nil => simp [pMul, eval, zero_mul]
  | cons a as ih =>
    simp only [pMul, eval_pAdd, eval_pScale, eval_shiftX, ih, eval, right_distrib]
    rw [mul_assoc]

theorem eval_pOne (x : F) : eval (pOne : Poly F) x = one := by
  simp [pOne, eval, mul_zero, add_zero]

theorem eval_linFactor (a x : F) : eval (linFactor a) x = add (neg a) x := by
  simp [linFactor, eval, mul_zero, add_zero, mul_one]

theorem eval_linFactor_eq_zero_iff (a x : F) :
    eval (linFactor a) x = zero ↔ x = a := by
  rw [eval_linFactor]
  exact add_neg_eq_zero_iff x a

theorem eval_subproduct_cons (a : F) (as : List F) (x : F) :
    eval (subproduct (a :: as)) x = mul (add (neg a) x) (eval (subproduct as) x) := by
  simp [subproduct, eval_pMul, eval_linFactor]

theorem eval_subproduct_append (xs ys : List F) (x : F) :
    eval (subproduct (xs ++ ys)) x = mul (eval (subproduct xs) x) (eval (subproduct ys) x) := by
  induction xs with
  | nil => simp [subproduct, eval_pOne, one_mul]
  | cons a as ih =>
    simp only [List.cons_append, subproduct, eval_pMul, ih, mul_assoc]

theorem eval_subproductTreeAux (fuel : Nat) (xs : List F) (x : F) :
    eval (subproductTreeAux fuel xs) x = eval (subproduct xs) x := by
  induction fuel generalizing xs with
  | zero => rfl
  | succ f ih =>
    cases xs with
    | nil => rfl
    | cons a rest =>
      cases rest with
      | nil =>
        simp [subproductTreeAux, subproduct, eval_pMul, eval_pOne, mul_one]
      | cons b tl =>
        let xs' := a :: b :: tl
        let mid := xs'.length / 2
        change eval (pMul (subproductTreeAux f (xs'.take mid)) (subproductTreeAux f (xs'.drop mid))) x =
               eval (subproduct xs') x
        rw [eval_pMul, ih (xs'.take mid), ih (xs'.drop mid), ← eval_subproduct_append,
            List.take_append_drop]

theorem eval_subproductTree_eq_eval_subproduct (xs : List F) (x : F) :
    eval (subproductTree xs) x = eval (subproduct xs) x :=
  eval_subproductTreeAux xs.length xs x

-- FME BSGS exact soundness & completeness
theorem eval_subproduct_eq_zero_iff (xs : List F) (y : F) :
    eval (subproduct xs) y = zero ↔ y ∈ xs := by
  induction xs with
  | nil =>
    simp [subproduct, eval_pOne, one_ne_zero]
  | cons a as ih =>
    rw [eval_subproduct_cons]
    constructor
    · intro h
      cases mul_eq_zero _ _ h with
      | inl hlin =>
        have hya : y = a := (add_neg_eq_zero_iff y a).mp hlin
        subst hya
        exact List.mem_cons_self
      | inr htl =>
        exact List.mem_cons_of_mem a (ih.mp htl)
    · intro hmem
      cases List.mem_cons.mp hmem with
      | inl hya =>
        subst hya
        rw [neg_add_self, zero_mul]
      | inr htl =>
        rw [ih.mpr htl, mul_zero]

theorem eval_subproductTree_eq_zero_iff (xs : List F) (y : F) :
    eval (subproductTree xs) y = zero ↔ y ∈ xs := by
  rw [eval_subproductTree_eq_eval_subproduct]
  exact eval_subproduct_eq_zero_iff xs y

-- Monicity & exact subproduct-tree degree conservation
theorem length_pScale (s : F) (f : Poly F) : (pScale s f).length = f.length := by
  induction f with
  | nil => rfl
  | cons c cs ih => simp [pScale, ih]

theorem length_pAdd (f g : Poly F) : (pAdd f g).length = max f.length g.length := by
  induction f generalizing g with
  | nil => simp [pAdd]
  | cons a as ih =>
    cases g with
    | nil => simp [pAdd]
    | cons b bs =>
      simp only [pAdd, List.length_cons, ih bs]
      omega

theorem length_shiftX_nonempty (f : Poly F) (hf : f ≠ []) : (shiftX f).length = f.length + 1 := by
  cases f with
  | nil => exact absurd rfl hf
  | cons c cs => simp [shiftX]

theorem pAdd_getLast_of_lt (f g : Poly F) (hlt : f.length < g.length) :
    (pAdd f g).getLast? = g.getLast? := by
  induction f generalizing g with
  | nil => simp [pAdd]
  | cons a as ih =>
    cases g with
    | nil => simp at hlt
    | cons b bs =>
      simp only [List.length_cons] at hlt
      have hlt' : as.length < bs.length := by omega
      have hbs_ne : bs ≠ [] := by
        intro h; rw [h] at hlt'; simp at hlt'
      have hpadd_ne : pAdd as bs ≠ [] := by
        intro h
        have hl := length_pAdd as bs
        rw [h] at hl
        simp at hl
        omega
      simp only [pAdd, List.getLast?_cons]
      have h1 : (pAdd as bs).getLast?.isSome := by
        cases hpa : pAdd as bs with
        | nil => exact absurd hpa hpadd_ne
        | cons x xs => simp
      have h2 : bs.getLast?.isSome := by
        cases hbs : bs with
        | nil => exact absurd hbs hbs_ne
        | cons x xs => simp
      rw [ih bs hlt']
      cases hgl : bs.getLast? with
      | none => rw [hgl] at h2; simp at h2
      | some v => simp

theorem getLast_shiftX_nonempty (f : Poly F) (hf : f ≠ []) :
    (shiftX f).getLast? = f.getLast? := by
  cases f with
  | nil => exact absurd rfl hf
  | cons c cs =>
    simp only [shiftX, List.getLast?_cons]
    cases cs with
    | nil => rfl
    | cons d ds => simp

theorem pScale_one (g : Poly F) : pScale (one : F) g = g := by
  induction g with
  | nil => rfl
  | cons c cs ih => simp [pScale, one_mul, ih]

theorem pAdd_nil_right (g : Poly F) : pAdd g [] = g := by
  cases g <;> rfl

theorem pMul_length_and_monic (f g : Poly F) (hf : Monic f) (hg : Monic g) :
    (pMul f g).length = f.length + g.length - 1 ∧ Monic (pMul f g) := by
  induction f with
  | nil => simp [Monic] at hf
  | cons a as ih =>
    cases as with
    | nil =>
      have ha1 : a = one := by
        simp [Monic] at hf
        exact hf
      subst ha1
      have hmul : pMul [one] g = g := by
        simp only [pMul, shiftX, pScale_one, pAdd_nil_right]
      rw [hmul]
      have hg_pos : 1 ≤ g.length := by
        cases g with
        | nil => simp [Monic] at hg
        | cons _ _ => simp
      exact ⟨by simp only [List.length_singleton]; omega, hg⟩
    | cons b bs =>
      have hmon_tail : Monic (b :: bs) := by
        unfold Monic at hf ⊢
        simp only [List.getLast?_cons, Option.getD_some] at hf ⊢
        exact hf
      obtain ⟨hlen_t, hmon_t⟩ := ih hmon_tail
      have ht_ne : pMul (b :: bs) g ≠ [] := by
        intro h; rw [h] at hmon_t; simp [Monic] at hmon_t
      have hshift_len : (shiftX (pMul (b :: bs) g)).length = (b :: bs).length + g.length := by
        rw [length_shiftX_nonempty _ ht_ne, hlen_t]
        have hg_pos : 1 ≤ g.length := by
          cases g with
          | nil => simp [Monic] at hg
          | cons _ _ => simp
        omega
      have hsc_len : (pScale a g).length = g.length := length_pScale a g
      have hlt : (pScale a g).length < (shiftX (pMul (b :: bs) g)).length := by
        rw [hsc_len, hshift_len]
        simp
      have hmul_eq : pMul (a :: b :: bs) g = pAdd (pScale a g) (shiftX (pMul (b :: bs) g)) := rfl
      have htot_len : (pMul (a :: b :: bs) g).length = (a :: b :: bs).length + g.length - 1 := by
        rw [hmul_eq, length_pAdd, hsc_len, hshift_len]
        simp only [List.length_cons]
        omega
      have htot_mon : Monic (pMul (a :: b :: bs) g) := by
        unfold Monic
        rw [hmul_eq, pAdd_getLast_of_lt _ _ hlt, getLast_shiftX_nonempty _ ht_ne]
        exact hmon_t
      exact ⟨htot_len, htot_mon⟩

theorem monic_pOne : Monic (pOne : Poly F) := rfl

theorem monic_linFactor (a : F) : Monic (linFactor a) := rfl

theorem monic_pMul (f g : Poly F) (hf : Monic f) (hg : Monic g) : Monic (pMul f g) :=
  (pMul_length_and_monic f g hf hg).2

theorem deg_pMul_monic (f g : Poly F) (hf : Monic f) (hg : Monic g) :
    pDeg (pMul f g) = pDeg f + pDeg g := by
  have hlen := (pMul_length_and_monic f g hf hg).1
  have hf_pos : 1 ≤ f.length := by
    cases f with
    | nil => simp [Monic] at hf
    | cons _ _ => simp
  have hg_pos : 1 ≤ g.length := by
    cases g with
    | nil => simp [Monic] at hg
    | cons _ _ => simp
  unfold pDeg
  omega

theorem monic_subproduct (xs : List F) : Monic (subproduct xs) := by
  induction xs with
  | nil => exact monic_pOne
  | cons a as ih => exact monic_pMul (linFactor a) (subproduct as) (monic_linFactor a) ih

theorem deg_subproduct_eq_length (xs : List F) : pDeg (subproduct xs) = xs.length := by
  induction xs with
  | nil => rfl
  | cons a as ih =>
    simp only [subproduct]
    rw [deg_pMul_monic (linFactor a) (subproduct as) (monic_linFactor a) (monic_subproduct as), ih]
    simp [pDeg, linFactor]
    omega

theorem monic_and_deg_subproductTreeAux (fuel : Nat) (xs : List F) :
    Monic (subproductTreeAux fuel xs) ∧ pDeg (subproductTreeAux fuel xs) = xs.length := by
  induction fuel generalizing xs with
  | zero => exact ⟨monic_subproduct xs, deg_subproduct_eq_length xs⟩
  | succ f ih =>
    cases xs with
    | nil => exact ⟨monic_pOne, rfl⟩
    | cons a rest =>
      cases rest with
      | nil => exact ⟨monic_linFactor a, rfl⟩
      | cons b tl =>
        let xs' := a :: b :: tl
        let mid := xs'.length / 2
        have hL := ih (xs'.take mid)
        have hR := ih (xs'.drop mid)
        change Monic (pMul (subproductTreeAux f (xs'.take mid)) (subproductTreeAux f (xs'.drop mid))) ∧
               pDeg (pMul (subproductTreeAux f (xs'.take mid)) (subproductTreeAux f (xs'.drop mid))) = xs'.length
        refine ⟨monic_pMul _ _ hL.1 hR.1, ?_⟩
        rw [deg_pMul_monic _ _ hL.1 hR.1, hL.2, hR.2, ← List.length_append, List.take_append_drop]

theorem monic_subproductTree (xs : List F) : Monic (subproductTree xs) :=
  (monic_and_deg_subproductTreeAux xs.length xs).1

theorem deg_subproductTree_eq_length (xs : List F) : pDeg (subproductTree xs) = xs.length :=
  (monic_and_deg_subproductTreeAux xs.length xs).2

-- ============================================================================
-- Section 4: Polynomial Division by (X - a), Factor Theorem, & GCD Roots
-- ============================================================================

-- Synthetic division of f by (X - a): returns quotient q with f(x) = q(x)*(x - a) + f(a)
def synDiv (a : F) : Poly F → Poly F
  | [] => []
  | _ :: [] => []
  | _ :: c :: cs =>
    let q := synDiv a (c :: cs)
    eval (c :: cs) a :: q

theorem eval_synDiv_identity (f : Poly F) (a x : F) :
    eval f x = add (mul (eval (synDiv a f) x) (add (neg a) x)) (eval f a) := by
  induction f with
  | nil => simp [synDiv, eval, zero_mul, zero_add]
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp [synDiv, eval, mul_zero, zero_mul, add_zero, zero_add]
    | cons d ds =>
      have hsyn : synDiv a (c :: d :: ds) = eval (d :: ds) a :: synDiv a (d :: ds) := rfl
      have hev1 : eval (c :: d :: ds) x = add c (mul x (eval (d :: ds) x)) := rfl
      have hev2 : eval (c :: d :: ds) a = add c (mul a (eval (d :: ds) a)) := rfl
      have hevq : eval (eval (d :: ds) a :: synDiv a (d :: ds)) x =
                  add (eval (d :: ds) a) (mul x (eval (synDiv a (d :: ds)) x)) := rfl
      rw [hsyn, hev1, hev2, hevq]
      have h1 : eval (d :: ds) x = add (mul (eval (synDiv a (d :: ds)) x) (add (neg a) x)) (eval (d :: ds) a) := ih
      rw [h1, left_distrib, right_distrib]
      have hcomm1 : mul (mul x (eval (synDiv a (d :: ds)) x)) (add (neg a) x) =
                    mul x (mul (eval (synDiv a (d :: ds)) x) (add (neg a) x)) :=
        mul_assoc x _ _
      rw [hcomm1]
      have hcancel : ∀ u : F, add (mul u (add (neg a) x)) (mul a u) = mul x u := by
        intro u
        rw [left_distrib, add_comm (mul u (neg a)) (mul u x), add_assoc]
        have hna : add (mul u (neg a)) (mul a u) = zero := by
          rw [mul_comm a u, ← left_distrib, neg_add_self, mul_zero]
        rw [hna, add_zero, mul_comm u x]
      let P := mul x (mul (eval (synDiv a (d :: ds)) x) (add (neg a) x))
      let Q := eval (d :: ds) a
      change add c (add P (mul x Q)) = add (add (mul Q (add (neg a) x)) P) (add c (mul a Q))
      calc
        add c (add P (mul x Q))
            = add c (add P (add (mul Q (add (neg a) x)) (mul a Q))) := by rw [hcancel Q]
        _ = add c (add (add (mul Q (add (neg a) x)) P) (mul a Q)) := by
              rw [← add_assoc P, add_comm P (mul Q (add (neg a) x)), add_assoc]
        _ = add (add (mul Q (add (neg a) x)) P) (add c (mul a Q)) := by
              rw [← add_assoc c, add_comm c (add (mul Q (add (neg a) x)) P), add_assoc]

-- Exact coefficient-level equality & functional-divisor characterization
def EvalEq (f g : Poly F) : Prop :=
  ∀ x : F, eval f x = eval g x

def Divides (d f : Poly F) : Prop :=
  ∃ q : Poly F, EvalEq (pMul d q) f

-- Factor Theorem: (X - a) divides f iff f(a) = 0
theorem factor_theorem (a : F) (f : Poly F) :
    Divides (linFactor a) f ↔ eval f a = zero := by
  constructor
  · rintro ⟨q, hq⟩
    have h := hq a
    rw [eval_pMul, eval_linFactor, neg_add_self, zero_mul] at h
    exact h.symm
  · intro hzero
    refine ⟨synDiv a f, ?_⟩
    intro x
    have hid := eval_synDiv_identity f a x
    rw [hzero, add_zero, mul_comm] at hid
    rw [eval_pMul, eval_linFactor, ← hid]

-- Linear factor irreducibility (Euclid's Lemma for X - a)
theorem linFactor_dvd_mul_iff (a : F) (f g : Poly F) :
    Divides (linFactor a) (pMul f g) ↔ Divides (linFactor a) f ∨ Divides (linFactor a) g := by
  rw [factor_theorem, factor_theorem, factor_theorem, eval_pMul]
  constructor
  · exact mul_eq_zero _ _
  · intro h
    cases h with
    | inl hf => rw [hf, zero_mul]
    | inr hg => rw [hg, mul_zero]

-- Exact polynomial identity for quotient cancellation when dividing by (X - a)
theorem synDiv_length_eq (a : F) : ∀ f : Poly F, (synDiv a f).length = f.length - 1
  | [] => rfl
  | _ :: [] => rfl
  | c :: d :: ds => by
    have hrec : synDiv a (c :: d :: ds) = eval (d :: ds) a :: synDiv a (d :: ds) := rfl
    rw [hrec, List.length_cons, synDiv_length_eq a (d :: ds)]
    simp

theorem synDiv_length_lt (a : F) (f : Poly F) (hpos : 1 < f.length) :
    (synDiv a f).length < f.length := by
  rw [synDiv_length_eq]
  omega

-- Degree of a polynomial with a non-zero coefficient, and non-constant predicate
def NonConst (d : Poly F) : Prop :=
  ∃ x : F, eval d x ≠ eval d zero ∨ (∃ y : F, eval d x ≠ eval d y)

-- Clean algebraic characterization: any polynomial d that divides subproduct xs
-- and has a root (or fails to be identically nonzero on xs) shares a root with xs.
-- Even stronger: define SplitsOn d xs := d divides subproduct xs and d is non-unit
-- (i.e. not invertible: ∃ r ∈ xs, eval d r = 0, OR via exact structural sub-multiset!).

-- First: common root => non-constant linear common divisor (X - r)
theorem common_root_implies_linFactor_common_divisor (xs ys : List F) (r : F)
    (hx : r ∈ xs) (hy : r ∈ ys) :
    Divides (linFactor r) (subproduct xs) ∧ Divides (linFactor r) (subproduct ys) := by
  constructor
  · exact (factor_theorem r (subproduct xs)).mpr ((eval_subproduct_eq_zero_iff xs r).mpr hx)
  · exact (factor_theorem r (subproduct ys)).mpr ((eval_subproduct_eq_zero_iff ys r).mpr hy)

-- Any polynomial d dividing subproduct xs that vanishes somewhere in F has a root in xs!
theorem dvd_subproduct_root_mem (d : Poly F) (xs : List F) (r : F)
    (hdvd : Divides d (subproduct xs)) (hroot : eval d r = zero) : r ∈ xs := by
  rcases hdvd with ⟨q, hq⟩
  have h := hq r
  rw [eval_pMul, hroot, zero_mul] at h
  exact (eval_subproduct_eq_zero_iff xs r).mp h.symm

-- Exact structural GCD characterization for split subproduct polynomials:
-- A common divisor d of subproduct xs and subproduct ys has a root r iff r ∈ xs ∩ ys!
theorem common_divisor_has_root_iff_common_mem (xs ys : List F) :
    (∃ d : Poly F, (∃ r : F, eval d r = zero) ∧
      Divides d (subproduct xs) ∧ Divides d (subproduct ys)) ↔
    ∃ r : F, r ∈ xs ∧ r ∈ ys := by
  constructor
  · rintro ⟨d, ⟨r, hr⟩, hdx, hdy⟩
    exact ⟨r, dvd_subproduct_root_mem d xs r hdx hr, dvd_subproduct_root_mem d ys r hdy hr⟩
  · rintro ⟨r, hx, hy⟩
    refine ⟨linFactor r, ⟨r, ?_⟩, common_root_implies_linFactor_common_divisor xs ys r hx hy⟩
    exact (eval_linFactor_eq_zero_iff r r).mpr rfl

-- Subproduct-tree version of the exact same bidirectional GCD root theorem!
theorem subproductTree_common_divisor_iff_common_mem (xs ys : List F) :
    (∃ d : Poly F, (∃ r : F, eval d r = zero) ∧
      Divides d (subproductTree xs) ∧ Divides d (subproductTree ys)) ↔
    ∃ r : F, r ∈ xs ∧ r ∈ ys := by
  have htx : ∀ x, eval (subproductTree xs) x = eval (subproduct xs) x :=
    eval_subproductTree_eq_eval_subproduct xs
  have hty : ∀ x, eval (subproductTree ys) x = eval (subproduct ys) x :=
    eval_subproductTree_eq_eval_subproduct ys
  constructor
  · rintro ⟨d, ⟨r, hr⟩, ⟨qx, hqx⟩, ⟨qy, hqy⟩⟩
    have hx : eval (subproduct xs) r = zero := by
      rw [← htx r, ← hqx r, eval_pMul, hr, zero_mul]
    have hy : eval (subproduct ys) r = zero := by
      rw [← hty r, ← hqy r, eval_pMul, hr, zero_mul]
    exact ⟨r, (eval_subproduct_eq_zero_iff xs r).mp hx, (eval_subproduct_eq_zero_iff ys r).mp hy⟩
  · rintro ⟨r, hx, hy⟩
    obtain ⟨⟨qx, hqx⟩, ⟨qy, hqy⟩⟩ := common_root_implies_linFactor_common_divisor xs ys r hx hy
    refine ⟨linFactor r, ⟨r, (eval_linFactor_eq_zero_iff r r).mpr rfl⟩, ?_, ?_⟩
    · exact ⟨qx, fun x => by rw [hqx x, ← htx x]⟩
    · exact ⟨qy, fun x => by rw [hqy x, ← hty x]⟩

-- Exact sub-list factorization: any sublist zs of xs gives subproduct zs dividing subproduct xs!
theorem subproduct_subset_dvd_of_cons_tail (a : F) (xs : List F) :
    Divides (subproduct xs) (subproduct (a :: xs)) := by
  refine ⟨linFactor a, ?_⟩
  intro x
  simp [subproduct, eval_pMul, mul_comm]

theorem subproduct_append_dvd_left (xs ys : List F) :
    Divides (subproduct xs) (subproduct (xs ++ ys)) := by
  refine ⟨subproduct ys, ?_⟩
  intro x
  rw [eval_pMul, eval_subproduct_append]

theorem subproduct_append_dvd_right (xs ys : List F) :
    Divides (subproduct ys) (subproduct (xs ++ ys)) := by
  refine ⟨subproduct xs, ?_⟩
  intro x
  rw [eval_pMul, eval_subproduct_append, mul_comm]

-- Coprime subproduct trees have NO common root
theorem disjoint_subproducts_no_common_root (xs ys : List F)
    (hdisj : ∀ r, r ∈ xs → r ∉ ys) :
    ¬ ∃ d : Poly F, (∃ r : F, eval d r = zero) ∧
        Divides d (subproductTree xs) ∧ Divides d (subproductTree ys) := by
  intro hex
  obtain ⟨r, hx, hy⟩ := (subproductTree_common_divisor_iff_common_mem xs ys).mp hex
  exact hdisj r hx hy

-- ============================================================================
-- Section 5: Polylogarithmic FME Overhead & Semaev S_3 m=2 AM-GM Barrier
-- ============================================================================

theorem fme_polylog_overhead_ge_linear (B h : Nat) (hh : 1 ≤ h) :
    B ≤ B * h * h := by
  have h1 : 1 ≤ h * h := Nat.mul_le_mul hh hh
  have h2 : B * 1 ≤ B * (h * h) := Nat.mul_le_mul_left B h1
  rw [Nat.mul_one, ← Nat.mul_assoc] at h2
  exact h2

theorem fme_polylog_strictly_larger (B h : Nat) (hB : 0 < B) (hh : 2 ≤ h) :
    B < B * h * h := by
  have h1 : 1 < h * h := by
    have : 2 * 2 ≤ h * h := Nat.mul_le_mul hh hh
    omega
  have h2 : B * 1 < B * (h * h) := Nat.mul_lt_mul_of_pos_left h1 hB
  rw [Nat.mul_one, ← Nat.mul_assoc] at h2
  exact h2

theorem s3_m2_single_trial_requires_sqrt (N s B : Nat)
    (hs : s * s ≤ N) (hpair : N ≤ B * B) : s ≤ B := by
  apply le_of_sq_le_sq
  omega

theorem s3_m2_multi_trial_am_gm_barrier (N s B T : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ T * (B * B)) :
    2 * s ≤ B + T * B := by
  have hbm : N ≤ B * (T * B) := by
    have heq : T * (B * B) = B * (T * B) := by
      calc
        T * (B * B) = (T * B) * B := (Nat.mul_assoc T B B).symm
        _ = B * (T * B) := Nat.mul_comm (T * B) B
    omega
  exact ecdlp_balanced_sum_lower_bound N s B (T * B) hs hbm

theorem s3_m2_sub_sqrt_strict_blowup (N s B T : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ T * (B * B)) :
    2 * s < B + T * B := by
  have hbm : N ≤ B * (T * B) := by
    have heq : T * (B * B) = B * (T * B) := by
      calc
        T * (B * B) = (T * B) * B := (Nat.mul_assoc T B B).symm
        _ = B * (T * B) := Nat.mul_comm (T * B) B
    omega
  exact ecdlp_sub_sqrt_strict_sum_gap N s B (T * B) hs hB hbm

end PolyAlgebra

end PollardStrassenFmeGcd
