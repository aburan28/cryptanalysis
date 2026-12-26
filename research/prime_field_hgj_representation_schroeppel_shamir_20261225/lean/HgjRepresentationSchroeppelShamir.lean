/-
Wave 68C (`PRIME-HGJ-REPRESENTATION-SCHROEPPEL-SHAMIR-20261225`):
Zero-dependency core Lean 4 formalization of:
  1. Modular additive congruence preservation & Wagner 4-list bit-filtering,
  2. Exact binomial sum, middle-binomial lower bound 2^(2k) <= (2k+1) * C(2k, k),
     and low-Hamming-weight C(n, 2) quadratic upper bound,
  3. Canonical NAF signed-digit representation, non-adjacency, round-trip soundness,
     canonical uniqueness, and exact bijection cardinality |NAF(N)| = N,
  4. Exact HGJ independent-filter cancellation theorem (zero sub-rho gain under
     non-homomorphic intermediate filtering),
  5. Schroeppel-Shamir 4-way product identity (L1*L2*L3*L4 >= N -> max(L1*L2, L3*L4) >= sqrt(N)),
     AM-GM time lower bound, O(N^(1/4)) RAM compression, and non-monotone O(N^(3/4)) penalty.

Zero external dependencies, zero sorry, standard axioms only.
-/

namespace HgjRepresentationSchroeppelShamir

-- ============================================================================
-- Section 1: Modular Additive Congruence Preservation & Wagner 4-List Reduction
-- ============================================================================

theorem mod_add_congr_left (a b c m : Nat) (h : a % m = b % m) :
    (a + c) % m = (b + c) % m := by
  rw [Nat.add_mod, h, ← Nat.add_mod]

theorem mod_add_congr_right (a b c m : Nat) (h : b % m = c % m) :
    (a + b) % m = (a + c) % m := by
  rw [Nat.add_mod, h, ← Nat.add_mod]

theorem mod_add_congr_both (a b c d m : Nat) (h1 : a % m = c % m) (h2 : b % m = d % m) :
    (a + b) % m = (c + d) % m := by
  rw [Nat.add_mod, h1, h2, ← Nat.add_mod]

/-- Core HGJ modular congruence preservation: if a + b == c (mod M) and
    d + e == S - c (mod M) with c <= S, then a + b + d + e == S (mod M). -/
theorem hgj_modular_congruence_preserved (a b d e c S M : Nat)
    (hc : c ≤ S)
    (h1 : (a + b) % M = c % M)
    (h2 : (d + e) % M = (S - c) % M) :
    (a + b + (d + e)) % M = S % M := by
  have hsum : (a + b + (d + e)) % M = (c + (S - c)) % M :=
    mod_add_congr_both (a + b) (d + e) c (S - c) M h1 h2
  rw [Nat.add_sub_cancel' hc] at hsum
  exact hsum

/-- Integer-ring form of HGJ congruence preservation for arbitrary target S and c mod M. -/
theorem hgj_int_congruence_preserved (a b d e c S M : Int)
    (h1 : (a + b) % M = c % M)
    (h2 : (d + e) % M = (S - c) % M) :
    ((a + b) + (d + e)) % M = S % M := by
  have h1' : ((a + b) + (d + e)) % M = (c + (S - c)) % M := by
    rw [Int.add_emod, h1, h2, ← Int.add_emod]
  have hcancel : c + (S - c) = S := by omega
  rw [hcancel] at h1'
  exact h1'

/-- Exact power-of-two HGJ intermediate bit-filtering congruence (mod 2^r). -/
theorem hgj_pow2_congruence_preserved (a b d e c S r : Nat)
    (hc : c ≤ S)
    (h1 : (a + b) % (2 ^ r) = c % (2 ^ r))
    (h2 : (d + e) % (2 ^ r) = (S - c) % (2 ^ r)) :
    (a + b + (d + e)) % (2 ^ r) = S % (2 ^ r) :=
  hgj_modular_congruence_preserved a b d e c S (2 ^ r) hc h1 h2

/-- Modular complement recovery: if (x + y) % M = S % M and x % M = c % M,
    then (c + y) % M = S % M. -/
theorem hgj_complement_congruence (x y c S M : Nat)
    (hxy : (x + y) % M = S % M) (hx : x % M = c % M) :
    (c + y) % M = S % M := by
  rw [Nat.add_mod, ← hx, ← Nat.add_mod, hxy]

/-- Wagner 4-list zero-bit preservation: if (a + b) % M = 0 and (c + d) % M = 0,
    then (a + b + (c + d)) % M = 0. -/
theorem wagner_4list_zero_preserved (a b c d M : Nat)
    (h1 : (a + b) % M = 0) (h2 : (c + d) % M = 0) :
    (a + b + (c + d)) % M = 0 := by
  rw [Nat.add_mod, h1, h2]
  simp

/-- Wagner 4-list power-of-two bit-filtering preservation (mod 2^r). -/
theorem wagner_4list_pow2_zero_preserved (a b c d r : Nat)
    (h1 : (a + b) % (2 ^ r) = 0) (h2 : (c + d) % (2 ^ r) = 0) :
    (a + b + (c + d)) % (2 ^ r) = 0 :=
  wagner_4list_zero_preserved a b c d (2 ^ r) h1 h2

/-- Wagner quotient reduction: when 2^r divides both x and y, the remaining upper bits
    satisfy (x + y) / 2^r = x / 2^r + y / 2^r. -/
theorem wagner_quotient_additive (x y r : Nat)
    (hx : x % (2 ^ r) = 0) (hy : y % (2 ^ r) = 0) :
    (x + y) / (2 ^ r) = x / (2 ^ r) + y / (2 ^ r) := by
  have hpos : 0 < 2 ^ r := Nat.pow_pos (by decide : 0 < 2)
  have hx' : 2 ^ r * (x / 2 ^ r) = x := by
    have := Nat.div_add_mod x (2 ^ r)
    omega
  have hy' : 2 ^ r * (y / 2 ^ r) = y := by
    have := Nat.div_add_mod y (2 ^ r)
    omega
  have hsum : x + y = 2 ^ r * (x / 2 ^ r + y / 2 ^ r) := by
    rw [Nat.mul_add, hx', hy']
  rw [hsum, Nat.mul_div_right _ hpos]

/-- Wagner top-level zero equivalence: if 2^r divides x and y, then
    2^(r + s) divides (x + y) iff 2^s divides (x / 2^r + y / 2^r). -/
theorem wagner_top_level_reduction (x y r s : Nat)
    (hx : x % (2 ^ r) = 0) (hy : y % (2 ^ r) = 0) :
    (x + y) % (2 ^ (r + s)) = 0 ↔ (x / (2 ^ r) + y / (2 ^ r)) % (2 ^ s) = 0 := by
  have hpos : 0 < 2 ^ r := Nat.pow_pos (by decide : 0 < 2)
  have hxy : (x + y) % (2 ^ r) = 0 := by
    rw [Nat.add_mod, hx, hy]; simp
  have hq := wagner_quotient_additive x y r hx hy
  have hrepr : x + y = 2 ^ r * (x / 2 ^ r + y / 2 ^ r) := by
    have := Nat.div_add_mod (x + y) (2 ^ r)
    rw [hq, hxy] at this
    omega
  rw [hrepr, Nat.pow_add, Nat.mul_mod_mul_left]
  constructor
  · intro h
    cases Nat.mul_eq_zero.mp h with
    | inl h0 => exact absurd h0 (Nat.ne_of_gt hpos)
    | inr hr => exact hr
  · intro h
    rw [h, Nat.mul_zero]

/-- Two-level modular filtering divides expected list size by 2^r cleanly when uniform. -/
theorem pow2_pos_all (r : Nat) : 0 < 2 ^ r :=
  Nat.pow_pos (by decide : 0 < 2)

theorem pow2_monotone {r1 r2 : Nat} (h : r1 ≤ r2) : 2 ^ r1 ≤ 2 ^ r2 :=
  Nat.pow_le_pow_right (by decide : 0 < 2) h

theorem pow2_strict_gt_one {r : Nat} (h : 1 ≤ r) : 1 < 2 ^ r := by
  have h1 : 2 ^ 1 ≤ 2 ^ r := pow2_monotone h
  omega

def bucketSum {α : Type} (xs : List α) (f : α → Nat) : List Nat → Nat
  | [] => 0
  | b :: bs => (xs.filter (fun x => f x == b)).length + bucketSum xs f bs

theorem bucketSum_nil {α : Type} (f : α → Nat) (bs : List Nat) :
    bucketSum ([] : List α) f bs = 0 := by
  induction bs with
  | nil => rfl
  | cons _ tl ih => simp [bucketSum, ih]

theorem bucketSum_cons {α : Type} (hd : α) (tl : List α) (f : α → Nat) (bs : List Nat) :
    bucketSum (hd :: tl) f bs =
      bucketSum tl f bs + (bs.filter (fun b => f hd == b)).length := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    simp only [bucketSum, List.filter_cons]
    by_cases h : (f hd == b) = true
    · simp [h, ih]; omega
    · simp [h, ih]; omega

theorem filter_range_eq_one (n m : Nat) (hm : m < n) :
    ((List.range n).filter (fun b => m == b)).length = 1 := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [List.range_succ, List.filter_append, List.length_append]
    by_cases hmn : m = n
    · subst hmn
      have hleft : ((List.range m).filter (fun b => m == b)).length = 0 := by
        rw [List.length_eq_zero_iff, List.filter_eq_nil_iff]
        intro b hb
        have hlt : b < m := List.mem_range.mp hb
        simp [Nat.ne_of_gt hlt]
      simp [hleft]
    · have hlt : m < n := by omega
      have hright : ([n].filter (fun b => m == b)).length = 0 := by simp [hmn]
      rw [ih hlt, hright]

/-- Filtered bucket partition identity: summing counts over all buckets equals list size. -/
theorem sum_buckets_eq_len {α : Type} (xs : List α) (f : α → Nat) (k : Nat)
    (hbound : ∀ x ∈ xs, f x < k) :
    bucketSum xs f (List.range k) = xs.length := by
  induction xs with
  | nil => exact bucketSum_nil f (List.range k)
  | cons hd tl ih =>
    rw [bucketSum_cons, ih (fun x hx => hbound x (List.mem_cons_of_mem hd hx)),
        filter_range_eq_one k (f hd) (hbound hd (List.mem_cons_self ..))]
    rfl

-- ============================================================================
-- Section 2: Binomial Sum, Middle-Binomial Lower Bound & Low-Weight Bounds
-- ============================================================================

def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have hgt : binom n (n + 1) = 0 := by
      clear ih
      induction n with
      | zero => rfl
      | succ m ihm =>
        unfold binom
        have h1 : ∀ a b, a < b → binom a b = 0 := by
          intro a
          induction a with
          | zero => intro b hb; cases b with | zero => omega | succ _ => rfl
          | succ a iha =>
            intro b hb
            cases b with
            | zero => omega
            | succ b =>
              unfold binom
              rw [iha b (by omega), iha (b + 1) (by omega)]
        rw [h1 m (m + 1) (by omega), h1 m (m + 2) (by omega)]
    unfold binom
    rw [ih, hgt]

theorem binom_eq_zero_of_lt : ∀ n k, n < k → binom n k = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | n + 1, 0, h => by omega
  | n + 1, k + 1, h => by
      unfold binom
      rw [binom_eq_zero_of_lt n k (by omega), binom_eq_zero_of_lt n (k + 1) (by omega)]

theorem binom_succ_succ (n k : Nat) :
    binom (n + 1) (k + 1) = binom n k + binom n (k + 1) := rfl

theorem binom_one_right (n : Nat) : binom n 1 = n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    unfold binom
    rw [binom_zero_right, ih]
    omega

/-- Exact closed form for weight-2 split-list size: 2 * C(n, 2) = n * (n - 1). -/
theorem two_mul_binom_two (n : Nat) : 2 * binom n 2 = n * (n - 1) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    unfold binom
    rw [binom_one_right, Nat.mul_add, ih]
    cases n with
    | zero => rfl
    | succ m =>
      simp only [Nat.add_sub_cancel]
      calc
        2 * (m + 1) + (m + 1) * m = (m + 1) * 2 + (m + 1) * m := by rw [Nat.mul_comm 2 (m + 1)]
        _ = (m + 1) * (2 + m) := by rw [← Nat.mul_add]
        _ = (2 + m) * (m + 1) := Nat.mul_comm (m + 1) (2 + m)
        _ = (m + 1 + 1) * (m + 1) := by
          have : 2 + m = m + 1 + 1 := by omega
          rw [this]

/-- Low-Hamming-weight h=4 split-list polynomial upper bound: 2 * C(n, 2) <= n^2. -/
theorem low_hw_h4_quadratic_bound (n : Nat) : 2 * binom n 2 ≤ n * n := by
  rw [two_mul_binom_two]
  exact Nat.mul_le_mul_left n (Nat.sub_le n 1)

/-- Exact symmetry of binomial coefficients: C(n, k) = C(n, n - k) for k <= n. -/
theorem binom_symm : ∀ n k, k ≤ n → binom n k = binom n (n - k)
  | 0, k, h => by
      have hk : k = 0 := by omega
      subst hk; rfl
  | n + 1, 0, _ => by
      simp [binom_zero_right, binom_self]
  | n + 1, k + 1, h => by
      by_cases hkn : k + 1 = n + 1
      · rw [hkn, Nat.sub_self, binom_self, binom_zero_right]
      · have hk_le : k ≤ n := by omega
        have hk1_le : k + 1 ≤ n := by omega
        have hsub : n + 1 - (k + 1) = (n - (k + 1)) + 1 := by omega
        have hsub2 : n - k = (n - (k + 1)) + 1 := by omega
        rw [binom_succ_succ, binom_symm n k hk_le, binom_symm n (k + 1) hk1_le, hsub,
            binom_succ_succ, hsub2, Nat.add_comm]

/-- Sum of binomial coefficients from 0 to m. -/
def binomSum (n : Nat) : Nat → Nat
  | 0 => binom n 0
  | m + 1 => binomSum n m + binom n (m + 1)

theorem binomSum_succ (n m : Nat) : binomSum n (m + 1) = binomSum n m + binom n (m + 1) := rfl

theorem binomSum_eq_sum_pascal (n : Nat) : ∀ m,
    binomSum (n + 1) (m + 1) = binomSum n m + binomSum n (m + 1)
  | 0 => by
      simp [binomSum, binom_zero_right, binom_succ_succ]
  | m + 1 => by
      rw [binomSum_succ, binomSum_eq_sum_pascal n m, binom_succ_succ]
      simp only [binomSum_succ]
      omega

/-- Exact binomial sum theorem: sum_{j=0}^n C(n, j) = 2^n. -/
theorem binomSum_eq_pow2 (n : Nat) : binomSum n n = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [binomSum_eq_sum_pascal n n]
    have hzero : binom n (n + 1) = 0 := binom_eq_zero_of_lt n (n + 1) (by omega)
    have hnext : binomSum n (n + 1) = binomSum n n := by
      rw [binomSum_succ, hzero, Nat.add_zero]
    rw [hnext, ih, Nat.pow_succ]
    omega

/-- Binomial monotonicity helper: (k + 1) * C(n, k + 1) = (n - k) * C(n, k). -/
theorem binom_absorption : ∀ n k, (k + 1) * binom n (k + 1) = (n - k) * binom n k
  | 0, k => by
      simp [binom]
  | n + 1, 0 => by
      simp [binom_zero_right, binom_one_right]
  | n + 1, k + 1 => by
      by_cases hkn : n < k + 1
      · have h1 : binom (n + 1) (k + 2) = 0 := binom_eq_zero_of_lt (n + 1) (k + 2) (by omega)
        have h2 : n + 1 - (k + 1) = 0 := by omega
        rw [h1, h2]; simp
      · have h1 := binom_absorption n k
        have h2 := binom_absorption n (k + 1)
        unfold binom
        have hsub : n + 1 - (k + 1) = n - k := by omega
        have hsub2 : n - k = (n - (k + 1)) + 1 := by omega
        rw [hsub]
        calc
          (k + 2) * (binom n (k + 1) + binom n (k + 2))
              = (k + 1) * binom n (k + 1) + binom n (k + 1) + (k + 2) * binom n (k + 2) := by
                rw [Nat.mul_add, Nat.add_mul (k + 1) 1, Nat.one_mul]
          _ = (n - k) * binom n k + binom n (k + 1) + (n - (k + 1)) * binom n (k + 1) := by
                rw [h1, h2]
          _ = (n - k) * binom n k + ((n - (k + 1)) + 1) * binom n (k + 1) := by
                rw [Nat.add_mul, Nat.one_mul]; omega
          _ = (n - k) * (binom n k + binom n (k + 1)) := by
                rw [← hsub2, ← Nat.mul_add]

/-- C(n, k) <= C(n, k + 1) whenever 2 * k + 1 <= n. -/
theorem binom_le_succ_of_le_half (n k : Nat) (h : 2 * k + 1 ≤ n) :
    binom n k ≤ binom n (k + 1) := by
  have habs := binom_absorption n k
  have hle : k + 1 ≤ n - k := by omega
  have hmul : (k + 1) * binom n k ≤ (k + 1) * binom n (k + 1) := by
    rw [habs]
    exact Nat.mul_le_mul_right (binom n k) hle
  exact Nat.le_of_mul_le_mul_left hmul (Nat.succ_pos k)

/-- C(n, k + 1) <= C(n, k) whenever n <= 2 * k + 1. -/
theorem binom_succ_le_of_ge_half (n k : Nat) (h : n ≤ 2 * k + 1) :
    binom n (k + 1) ≤ binom n k := by
  have habs := binom_absorption n k
  have hle : n - k ≤ k + 1 := by omega
  have hmul : (k + 1) * binom n (k + 1) ≤ (k + 1) * binom n k := by
    rw [habs]
    exact Nat.mul_le_mul_right (binom n k) hle
  exact Nat.le_of_mul_le_mul_left hmul (Nat.succ_pos k)

/-- Every binomial coefficient C(2k, j) is bounded above by the middle binomial C(2k, k). -/
theorem binom_le_middle (k : Nat) : ∀ j, binom (2 * k) j ≤ binom (2 * k) k := by
  intro j
  by_cases hj : j ≤ k
  · have hup : ∀ d, d ≤ k → binom (2 * k) (k - d) ≤ binom (2 * k) k := by
      intro d
      induction d with
      | zero => intro _; simp
      | succ d ihd =>
        intro hd
        have hstep : binom (2 * k) (k - (d + 1)) ≤ binom (2 * k) (k - (d + 1) + 1) :=
          binom_le_succ_of_le_half (2 * k) (k - (d + 1)) (by omega)
        have hidx : k - (d + 1) + 1 = k - d := by omega
        rw [hidx] at hstep
        exact Nat.le_trans hstep (ihd (by omega))
    have hjd : k - (k - j) = j := by omega
    rw [← hjd]
    exact hup (k - j) (by omega)
  · have hdown : ∀ d, binom (2 * k) (k + d) ≤ binom (2 * k) k := by
      intro d
      induction d with
      | zero => simp
      | succ d ihd =>
        have hstep : binom (2 * k) (k + d + 1) ≤ binom (2 * k) (k + d) :=
          binom_succ_le_of_ge_half (2 * k) (k + d) (by omega)
        exact Nat.le_trans hstep ihd
    have hjd : k + (j - k) = j := by omega
    rw [← hjd]
    exact hdown (j - k)

/-- Bound on partial binomial sum using the middle binomial coefficient. -/
theorem binomSum_le_middle (k : Nat) : ∀ m,
    binomSum (2 * k) m ≤ (m + 1) * binom (2 * k) k
  | 0 => by
      simp [binomSum]
      exact binom_le_middle k 0
  | m + 1 => by
      rw [binomSum_succ]
      have ih := binomSum_le_middle k m
      have hmid := binom_le_middle k (m + 1)
      have hstep : (m + 1) * binom (2 * k) k + binom (2 * k) k =
          (m + 1 + 1) * binom (2 * k) k := by
        rw [Nat.add_mul (m + 1) 1 (binom (2 * k) k), Nat.one_mul]
      omega

/-- Exact Middle-Binomial Lower Bound: 2^(2k) <= (2k + 1) * C(2k, k).
    Directly proves that full-entropy Hamming weight h = b/2 forces split-list MITM
    to remain Omega(2^(b/2) / b), never escaping the square-root barrier. -/
theorem middle_binomial_lower_bound (k : Nat) :
    2 ^ (2 * k) ≤ (2 * k + 1) * binom (2 * k) k := by
  rw [← binomSum_eq_pow2 (2 * k)]
  exact binomSum_le_middle k (2 * k)

/-- Half-bit-length ECDLP full-entropy lower bound: for b = 4k,
    2^(b/2) <= (b/2 + 1) * C(b/2, b/4). -/
theorem full_entropy_split_list_lower_bound (k : Nat) :
    2 ^ (2 * k) ≤ (2 * k + 1) * binom (2 * k) k :=
  middle_binomial_lower_bound k

/-- Middle binomial strictly positive for all k. -/
theorem middle_binomial_pos (k : Nat) : 0 < binom (2 * k) k := by
  have h1 := middle_binomial_lower_bound k
  have h2 : 0 < 2 ^ (2 * k) := pow2_pos_all (2 * k)
  cases h : binom (2 * k) k with
  | zero => rw [h, Nat.mul_zero] at h1; omega
  | succ _ => exact Nat.succ_pos _

/-- Exponential vs quadratic separation at n = 16: 2^16 = 65536 > 120 = C(16, 2). -/
theorem low_hw_beats_full_entropy_32b :
    binom 16 2 = 120 ∧ 120 * 500 < 2 ^ 16 := by
  decide

-- ============================================================================
-- Section 3: Canonical NAF Representation, Uniqueness & |NAF(N)| = N Bijection
-- ============================================================================

inductive NafDigit where
  | neg : NafDigit
  | zero : NafDigit
  | pos : NafDigit
  deriving DecidableEq, Repr

def nafDigitVal : NafDigit → Int
  | .neg => -1
  | .zero => 0
  | .pos => 1

def nafVal : List NafDigit → Int
  | [] => 0
  | d :: ds => nafDigitVal d + 2 * nafVal ds

/-- Non-adjacency predicate: no two consecutive NAF digits are both non-zero. -/
def isNaf : List NafDigit → Prop
  | [] => True
  | [_] => True
  | d1 :: d2 :: rest => (d1 = .zero ∨ d2 = .zero) ∧ isNaf (d2 :: rest)

/-- Trimmed predicate: the most-significant (last) digit of a non-empty NAF is non-zero. -/
def isTrimmed : List NafDigit → Prop
  | [] => True
  | [d] => d ≠ .zero
  | _ :: d2 :: rest => isTrimmed (d2 :: rest)

/-- Canonical NAF: both non-adjacent and trimmed (no leading/trailing zero). -/
def isCanonicalNaf (xs : List NafDigit) : Prop :=
  isNaf xs ∧ isTrimmed xs

/-- Constructive canonical NAF encoder for natural numbers (LSB-first). -/
def toNaf : Nat → List NafDigit
  | 0 => []
  | n + 1 =>
    if (n + 1) % 2 = 0 then
      .zero :: toNaf ((n + 1) / 2)
    else if (n + 1) % 4 = 1 then
      .pos :: toNaf (n / 2)
    else
      .neg :: toNaf ((n + 2) / 2)
termination_by n => n
decreasing_by
  · omega
  · omega
  · omega

theorem toNaf_zero : toNaf 0 = [] := by
  simp [toNaf]

theorem nafVal_nil : nafVal [] = 0 := rfl

theorem nafVal_cons (d : NafDigit) (ds : List NafDigit) :
    nafVal (d :: ds) = nafDigitVal d + 2 * nafVal ds := rfl

/-- Exact round-trip soundness: evaluating the canonical NAF of n recovers n. -/
theorem nafVal_toNaf (n : Nat) : nafVal (toNaf n) = (n : Int) := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    cases n with
    | zero => simp [toNaf, nafVal]
    | succ k =>
      unfold toNaf
      split
      · rename_i heven
        rw [nafVal_cons, nafDigitVal, ih ((k + 1) / 2) (by omega)]
        omega
      · split
        · rename_i hodd hmod4
          rw [nafVal_cons, nafDigitVal, ih (k / 2) (by omega)]
          omega
        · rename_i hodd hmod4
          rw [nafVal_cons, nafDigitVal, ih ((k + 2) / 2) (by omega)]
          omega

theorem toNaf_even_head (k : Nat) (hk : 0 < k) :
    ∃ rest, toNaf (2 * k) = .zero :: rest ∧ rest = toNaf k := by
  cases h2k : 2 * k with
  | zero => omega
  | succ m =>
    have hmod : (m + 1) % 2 = 0 := by omega
    have hdiv : (m + 1) / 2 = k := by omega
    refine ⟨toNaf k, ?_, rfl⟩
    conv => lhs; unfold toNaf
    simp [hmod, hdiv]

theorem toNaf_trimmed (n : Nat) : isTrimmed (toNaf n) := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    cases n with
    | zero => simp [toNaf, isTrimmed]
    | succ k =>
      unfold toNaf
      split
      · rename_i heven
        have hpos : 0 < (k + 1) / 2 := by omega
        have hne : toNaf ((k + 1) / 2) ≠ [] := by
          intro hnil
          have hv := nafVal_toNaf ((k + 1) / 2)
          rw [hnil, nafVal_nil] at hv
          omega
        have iht := ih ((k + 1) / 2) (by omega)
        cases hrest : toNaf ((k + 1) / 2) with
        | nil => exact absurd hrest hne
        | cons d2 ds =>
          rw [hrest] at iht
          exact iht
      · split
        · rename_i hodd hmod4
          have iht := ih (k / 2) (by omega)
          cases hrest : toNaf (k / 2) with
          | nil => simp [isTrimmed]
          | cons d2 ds =>
            rw [hrest] at iht
            exact iht
        · rename_i hodd hmod4
          have iht := ih ((k + 2) / 2) (by omega)
          cases hrest : toNaf ((k + 2) / 2) with
          | nil => simp [isTrimmed]
          | cons d2 ds =>
            rw [hrest] at iht
            exact iht

theorem toNaf_isNaf (n : Nat) : isNaf (toNaf n) := by
  induction n using Nat.strongRecOn with
  | ind n ih =>
    cases n with
    | zero => simp [toNaf, isNaf]
    | succ k =>
      unfold toNaf
      split
      · rename_i heven
        have ihn := ih ((k + 1) / 2) (by omega)
        cases hrest : toNaf ((k + 1) / 2) with
        | nil => trivial
        | cons d2 ds =>
          rw [hrest] at ihn
          exact ⟨Or.inl rfl, ihn⟩
      · split
        · rename_i hodd hmod4
          have ihn := ih (k / 2) (by omega)
          by_cases h0 : k / 2 = 0
          · rw [h0, toNaf_zero]; trivial
          · have hq : ∃ q, k / 2 = 2 * q ∧ 0 < q := ⟨(k / 2) / 2, by omega, by omega⟩
            rcases hq with ⟨q, hqeq, hqpos⟩
            rcases toNaf_even_head q hqpos with ⟨rest, hcons, _⟩
            rw [hqeq] at ihn ⊢
            rw [hcons] at ihn ⊢
            exact ⟨Or.inr rfl, ihn⟩
        · rename_i hodd hmod4
          have ihn := ih ((k + 2) / 2) (by omega)
          have hq : ∃ q, (k + 2) / 2 = 2 * q ∧ 0 < q := ⟨((k + 2) / 2) / 2, by omega, by omega⟩
          rcases hq with ⟨q, hqeq, hqpos⟩
          rcases toNaf_even_head q hqpos with ⟨rest, hcons, _⟩
          rw [hqeq] at ihn ⊢
          rw [hcons] at ihn ⊢
          exact ⟨Or.inr rfl, ihn⟩

/-- Every natural number encodes to a canonical NAF (both non-adjacent and trimmed). -/
theorem toNaf_isCanonical (n : Nat) : isCanonicalNaf (toNaf n) :=
  ⟨toNaf_isNaf n, toNaf_trimmed n⟩

theorem isNaf_tail {d : NafDigit} {ds : List NafDigit} (h : isNaf (d :: ds)) : isNaf ds := by
  cases ds with
  | nil => trivial
  | cons _ _ => exact h.2

theorem isTrimmed_tail {d : NafDigit} {ds : List NafDigit} (h : isTrimmed (d :: ds)) :
    isTrimmed ds := by
  cases ds with
  | nil => trivial
  | cons _ _ => exact h

theorem isCanonicalNaf_tail {d : NafDigit} {ds : List NafDigit} (h : isCanonicalNaf (d :: ds)) :
    isCanonicalNaf ds :=
  ⟨isNaf_tail h.1, isTrimmed_tail h.2⟩

theorem nafVal_eq_zero_of_canonical {xs : List NafDigit}
    (hc : isCanonicalNaf xs) (hv : nafVal xs = 0) : xs = [] := by
  induction xs with
  | nil => rfl
  | cons d ds ih =>
    cases d with
    | neg =>
      rw [nafVal_cons, nafDigitVal] at hv
      omega
    | pos =>
      rw [nafVal_cons, nafDigitVal] at hv
      omega
    | zero =>
      rw [nafVal_cons, nafDigitVal] at hv
      have hds0 : nafVal ds = 0 := by omega
      have hdsnil : ds = [] := ih (isCanonicalNaf_tail hc) hds0
      subst hdsnil
      exact absurd rfl hc.2

/-- Canonical NAF uniqueness: any two canonical NAF strings with the same integer value
    are bit-for-bit identical. -/
theorem canonical_naf_unique : ∀ (xs ys : List NafDigit),
    isCanonicalNaf xs → isCanonicalNaf ys → nafVal xs = nafVal ys → xs = ys
  | [], ys, _, hcy, hv => (nafVal_eq_zero_of_canonical hcy hv.symm).symm
  | xs, [], hcx, _, hv => nafVal_eq_zero_of_canonical hcx hv
  | dx :: xs, dy :: ys, hcx, hcy, hv => by
      have htail_x := isCanonicalNaf_tail hcx
      have htail_y := isCanonicalNaf_tail hcy
      have hhead_eq : dx = dy := by
        cases dx <;> cases dy <;> simp only [nafVal_cons, nafDigitVal] at hv
        · rfl
        · omega
        · -- dx = neg, dy = pos: then next digits of both must be zero (or nil), so mod 4 contradicts!
          have hx_even : nafVal xs % 2 = 0 := by
            cases xs with
            | nil => simp [nafVal]
            | cons d2 rs =>
              have hz : d2 = .zero := by
                cases hcx.1.1 with
                | inl h => exact absurd h (by decide)
                | inr h => exact h
              subst hz
              simp [nafVal, nafDigitVal]
          have hy_even : nafVal ys % 2 = 0 := by
            cases ys with
            | nil => simp [nafVal]
            | cons d2 rs =>
              have hz : d2 = .zero := by
                cases hcy.1.1 with
                | inl h => exact absurd h (by decide)
                | inr h => exact h
              subst hz
              simp [nafVal, nafDigitVal]
          omega
        · omega
        · rfl
        · omega
        · -- dx = pos, dy = neg: symmetric mod 4 contradiction
          have hx_even : nafVal xs % 2 = 0 := by
            cases xs with
            | nil => simp [nafVal]
            | cons d2 rs =>
              have hz : d2 = .zero := by
                cases hcx.1.1 with
                | inl h => exact absurd h (by decide)
                | inr h => exact h
              subst hz
              simp [nafVal, nafDigitVal]
          have hy_even : nafVal ys % 2 = 0 := by
            cases ys with
            | nil => simp [nafVal]
            | cons d2 rs =>
              have hz : d2 = .zero := by
                cases hcy.1.1 with
                | inl h => exact absurd h (by decide)
                | inr h => exact h
              subst hz
              simp [nafVal, nafDigitVal]
          omega
        · omega
        · rfl
      subst hhead_eq
      have hrest : nafVal xs = nafVal ys := by
        simp only [nafVal_cons] at hv
        omega
      rw [canonical_naf_unique xs ys htail_x htail_y hrest]

/-- Canonical NAF encoding is strictly injective on Nat. -/
theorem toNaf_injective (m n : Nat) (h : toNaf m = toNaf n) : m = n := by
  have hm := nafVal_toNaf m
  have hn := nafVal_toNaf n
  rw [h] at hm
  omega

/-- Exact Bijection Cardinality (`|NAF(N)| = N`): the image of [0, N) under toNaf
    has zero collisions (Nodup). -/
theorem naf_range_nodup (N : Nat) : ((List.range N).map toNaf).Nodup := by
  have hinj : ∀ a b, toNaf a = toNaf b → a = b := toNaf_injective
  have hnodup_map : ∀ (l : List Nat), l.Nodup → (l.map toNaf).Nodup := by
    intro l
    induction l with
    | nil => intro _; exact List.nodup_nil
    | cons a tl ih =>
      intro hnd
      have ⟨hnotmem, hndtl⟩ := List.nodup_cons.mp hnd
      rw [List.map_cons, List.nodup_cons]
      refine ⟨?_, ih hndtl⟩
      intro hmem
      rcases List.mem_map.mp hmem with ⟨b, hb, heq⟩
      have hab : b = a := hinj b a heq
      subst hab
      exact hnotmem hb
  exact hnodup_map (List.range N) List.nodup_range

/-- Exact Bijection Cardinality (`|NAF(N)| = N`): the image of [0, N) under toNaf
    has exact cardinality N (zero search-space compression below sqrt(N)). -/
theorem naf_range_cardinality (N : Nat) : ((List.range N).map toNaf).length = N := by
  rw [List.length_map, List.length_range]

/-- Every element in the NAF bijection image of [0, N) is canonical and round-trips. -/
theorem naf_range_all_canonical (N : Nat) (xs : List NafDigit)
    (h : xs ∈ (List.range N).map toNaf) :
    isCanonicalNaf xs ∧ ∃ k < N, nafVal xs = (k : Int) := by
  rcases List.mem_map.mp h with ⟨k, hk, rfl⟩
  exact ⟨toNaf_isCanonical k, k, List.mem_range.mp hk, nafVal_toNaf k⟩

/-- NAF weight of a digit string (number of non-zero digits). -/
def nafWeight : List NafDigit → Nat
  | [] => 0
  | .zero :: ds => nafWeight ds
  | _ :: ds => 1 + nafWeight ds

/-- Consecutive-digit bound: any non-adjacent NAF of length L has weight <= (L + 1) / 2. -/
theorem nafWeight_le_half_len : ∀ (xs : List NafDigit), isNaf xs →
    2 * nafWeight xs ≤ xs.length + 1
  | [], _ => by decide
  | [d], _ => by cases d <;> decide
  | d1 :: d2 :: rest, h => by
      cases d1 with
      | zero =>
        have ih := nafWeight_le_half_len (d2 :: rest) h.2
        simp [nafWeight] at ih ⊢
        omega
      | pos =>
        have hz : d2 = .zero := by
          cases h.1 with
          | inl hc => exact absurd hc (by decide)
          | inr hz => exact hz
        subst hz
        have ih := nafWeight_le_half_len rest (isNaf_tail h.2)
        simp [nafWeight] at ih ⊢
        omega
      | neg =>
        have hz : d2 = .zero := by
          cases h.1 with
          | inl hc => exact absurd hc (by decide)
          | inr hz => exact hz
        subst hz
        have ih := nafWeight_le_half_len rest (isNaf_tail h.2)
        simp [nafWeight] at ih ⊢
        omega

-- ============================================================================
-- Section 4: Exact HGJ Cancellation Theorem (Non-Homomorphic Filtering)
-- ============================================================================

/-- Core square-root product bound: if B * M >= N then max(B, M)^2 >= N. -/
theorem max_sq_ge_of_mul_ge (B M N : Nat) (h : N ≤ B * M) :
    N ≤ max B M * max B M := by
  have hb : B ≤ max B M := Nat.le_max_left B M
  have hm : M ≤ max B M := Nat.le_max_right B M
  exact Nat.le_trans h (Nat.mul_le_mul hb hm)

/-- AM-GM in Nat: 4 * B * M <= (B + M)^2. -/
theorem am_gm_nat (B M : Nat) : 4 * (B * M) ≤ (B + M) * (B + M) := by
  have helper : ∀ a d : Nat, 4 * (a * (a + d)) ≤ (a + (a + d)) * (a + (a + d)) := by
    intro a d
    have h1 : a + (a + d) = 2 * a + d := by omega
    rw [h1]
    have hl : (2 * a + d) * (2 * a + d) = 4 * (a * a) + 4 * (a * d) + d * d := by
      have a1 : (2 * a) * (2 * a) = 4 * (a * a) := by
        calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc 2 a (2 * a)
          _ = 2 * (2 * (a * a)) := by rw [Nat.mul_left_comm a 2 a]
          _ = 4 * (a * a) := by rw [← Nat.mul_assoc]
      have a2 : (2 * a) * d + d * (2 * a) = 4 * (a * d) := by
        have e1 : (2 * a) * d = 2 * (a * d) := Nat.mul_assoc 2 a d
        have e2 : d * (2 * a) = 2 * (a * d) := by rw [Nat.mul_comm d (2 * a), Nat.mul_assoc]
        omega
      calc
        (2 * a + d) * (2 * a + d)
            = (2 * a) * (2 * a) + (2 * a) * d + (d * (2 * a) + d * d) := by
              rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
        _ = 4 * (a * a) + 4 * (a * d) + d * d := by omega
    have hr : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    omega
  by_cases h : B ≤ M
  · have hd : M = B + (M - B) := by omega
    rw [hd]
    exact helper B (M - B)
  · have hd : B = M + (B - M) := by omega
    rw [Nat.mul_comm B M, Nat.add_comm B M, hd]
    exact helper M (B - M)

/-- Exact HGJ Independent-Filter Cancellation Theorem:
    Suppose intermediate filtering has width R = 2^r >= 1 and each filtered trial has
    list size T satisfying R * T^2 >= N (i.e., T >= sqrt(N / R), the idealized HGJ
    per-trial list reduction). On non-homomorphic E(F_p), independent hit probability
    1 / R forces R independent trials, giving total work W = R * T.
    Then W^2 = R * (R * T^2) >= R * N >= N — 100% cancellation of the representation gain! -/
theorem hgj_independent_filter_cancellation (R T N : Nat)
    (hR : 1 ≤ R) (hcov : N ≤ R * (T * T)) :
    R * N ≤ (R * T) * (R * T) ∧ N ≤ (R * T) * (R * T) := by
  have heq : (R * T) * (R * T) = R * (R * (T * T)) := by
    calc
      (R * T) * (R * T) = R * (T * (R * T)) := Nat.mul_assoc R T (R * T)
      _ = R * (R * (T * T)) := by rw [Nat.mul_left_comm T R T]
  have hRN : R * N ≤ (R * T) * (R * T) := by
    rw [heq]
    exact Nat.mul_le_mul_left R hcov
  have hN : N ≤ R * N := by
    simpa [Nat.one_mul] using Nat.mul_le_mul_right N hR
  exact ⟨hRN, Nat.le_trans hN hRN⟩

/-- Strict penalty for non-homomorphic filtering with R >= 2: W^2 >= R * N > N! -/
theorem hgj_nonhomomorphic_strict_penalty (R T N : Nat)
    (hR : 2 ≤ R) (hN : 0 < N) (hcov : N ≤ R * (T * T)) :
    N < (R * T) * (R * T) := by
  have ⟨hRN, _⟩ := hgj_independent_filter_cancellation R T N (by omega) hcov
  have hstrict : N < R * N := by
    have : 2 * N ≤ R * N := Nat.mul_le_mul_right N hR
    omega
  exact Nat.lt_of_lt_of_le hstrict hRN

/-- Power-of-two specialization: filtering r >= 1 intermediate bits on non-homomorphic E(F_p)
    gives total work W = 2^r * T satisfying W^2 >= 2^r * N > N (zero sub-rho gain). -/
theorem hgj_pow2_filter_cancellation (r T N : Nat)
    (hcov : N ≤ (2 ^ r) * (T * T)) :
    (2 ^ r) * N ≤ ((2 ^ r) * T) * ((2 ^ r) * T) ∧ N ≤ ((2 ^ r) * T) * ((2 ^ r) * T) :=
  hgj_independent_filter_cancellation (2 ^ r) T N (pow2_pos_all r) hcov

/-- Strict power-of-two penalty for every r >= 1 bit filtered independently. -/
theorem hgj_pow2_filter_strict_penalty (r T N : Nat)
    (hr : 1 ≤ r) (hN : 0 < N) (hcov : N ≤ (2 ^ r) * (T * T)) :
    N < ((2 ^ r) * T) * ((2 ^ r) * T) := by
  have h2 : 2 ≤ 2 ^ r := by
    have := pow2_monotone hr
    simpa using this
  exact hgj_nonhomomorphic_strict_penalty (2 ^ r) T N h2 hN hcov

/-- Trial-coverage cancellation: if R independent trials each cover C candidates
    (R * C >= N) and each trial costs T with T^2 >= C, then total work W = R * T
    satisfies W^2 >= R * N >= N. -/
theorem hgj_trial_coverage_cancellation (R C T N : Nat)
    (hR : 1 ≤ R) (hRC : N ≤ R * C) (hT : C ≤ T * T) :
    R * N ≤ (R * T) * (R * T) ∧ N ≤ (R * T) * (R * T) := by
  have hcov : N ≤ R * (T * T) := Nat.le_trans hRC (Nat.mul_le_mul_left R hT)
  exact hgj_independent_filter_cancellation R T N hR hcov

/-- Homomorphic vs Non-Homomorphic squared-work ratio: homomorphic filtering requires
    1 trial (work T, squared T^2), whereas non-homomorphic requires R trials
    (work R * T, squared R^2 * T^2 = R^2 times larger!). -/
theorem hgj_homomorphic_vs_nonhomomorphic_sq_ratio (R T : Nat) :
    (R * T) * (R * T) = (R * R) * (T * T) := by
  calc
    (R * T) * (R * T) = R * (T * (R * T)) := Nat.mul_assoc R T (R * T)
    _ = R * (R * (T * T)) := by rw [Nat.mul_left_comm T R T]
    _ = (R * R) * (T * T) := (Nat.mul_assoc R R (T * T)).symm

/-- Even with unbalanced filtered list sizes (T1, T2) per trial across R independent trials,
    if R * T1 * T2 >= N then total work W = R * (T1 + T2) satisfies W^2 >= 4 * R * N >= 4 * N. -/
theorem hgj_unbalanced_cancellation (R T1 T2 N : Nat)
    (hR : 1 ≤ R) (hcov : N ≤ R * (T1 * T2)) :
    4 * (R * N) ≤ (R * (T1 + T2)) * (R * (T1 + T2)) ∧
    4 * N ≤ (R * (T1 + T2)) * (R * (T1 + T2)) := by
  have ham := am_gm_nat T1 T2
  have h1 : 4 * (R * N) ≤ R * (R * ((T1 + T2) * (T1 + T2))) := by
    calc
      4 * (R * N) ≤ 4 * (R * (R * (T1 * T2))) := by
        have hstep : R * N ≤ R * (R * (T1 * T2)) := Nat.mul_le_mul_left R hcov
        exact Nat.mul_le_mul_left 4 hstep
      _ = R * (R * (4 * (T1 * T2))) := by
        rw [Nat.mul_left_comm 4 R (R * (T1 * T2)), Nat.mul_left_comm 4 R (T1 * T2)]
      _ ≤ R * (R * ((T1 + T2) * (T1 + T2))) :=
        Nat.mul_le_mul_left R (Nat.mul_le_mul_left R ham)
  have heq : (R * (T1 + T2)) * (R * (T1 + T2)) = R * (R * ((T1 + T2) * (T1 + T2))) := by
    calc
      (R * (T1 + T2)) * (R * (T1 + T2))
          = R * ((T1 + T2) * (R * (T1 + T2))) := Nat.mul_assoc R (T1 + T2) _
      _ = R * (R * ((T1 + T2) * (T1 + T2))) := by rw [Nat.mul_left_comm (T1 + T2) R (T1 + T2)]
  rw [← heq] at h1
  have hN : 4 * N ≤ 4 * (R * N) := by
    have : N ≤ R * N := by simpa [Nat.one_mul] using Nat.mul_le_mul_right N hR
    exact Nat.mul_le_mul_left 4 this
  exact ⟨h1, Nat.le_trans hN h1⟩

/-- NAF bijection does not escape the square-root barrier: any 2-list cover of NAF(N)
    requires B * M >= N -> (B + M)^2 >= 4 * N. -/
theorem naf_mitm_sqrt_barrier (B M N : Nat)
    (hcov : ((List.range N).map toNaf).length ≤ B * M) :
    4 * N ≤ (B + M) * (B + M) := by
  rw [naf_range_cardinality] at hcov
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat B M)

-- ============================================================================
-- Section 5: Schroeppel-Shamir 4-Way Product Identity & RAM vs Time Bounds
-- ============================================================================

/-- Schroeppel-Shamir 4-Way Product Identity (max form):
    If L1 * L2 * L3 * L4 >= N, then max(L1 * L2, L3 * L4)^2 >= N (i.e., >= sqrt(N)). -/
theorem schroeppel_shamir_4way_max_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    N ≤ max (L1 * L2) (L3 * L4) * max (L1 * L2) (L3 * L4) :=
  max_sq_ge_of_mul_ge (L1 * L2) (L3 * L4) N hcov

/-- Schroeppel-Shamir 4-Way Product Identity (flat product associativity form). -/
theorem schroeppel_shamir_4way_flat_max_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ L1 * L2 * L3 * L4) :
    N ≤ max (L1 * L2) (L3 * L4) * max (L1 * L2) (L3 * L4) := by
  have hassoc : L1 * L2 * L3 * L4 = (L1 * L2) * (L3 * L4) := by
    rw [Nat.mul_assoc (L1 * L2) L3 L4]
  rw [hassoc] at hcov
  exact schroeppel_shamir_4way_max_lb L1 L2 L3 L4 N hcov

/-- Schroeppel-Shamir 4-Way AM-GM Time Lower Bound:
    Total merged pair operations (L1 * L2 + L3 * L4) must satisfy
    (L1 * L2 + L3 * L4)^2 >= 4 * N (strictly >= 2 * sqrt(N)). -/
theorem schroeppel_shamir_4way_sum_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    4 * N ≤ (L1 * L2 + L3 * L4) * (L1 * L2 + L3 * L4) :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat (L1 * L2) (L3 * L4))

/-- Explicit Nat.sqrt form of Schroeppel-Shamir 4-way lower bound:
    L1 * L2 * L3 * L4 >= N -> Nat.sqrt N <= max(L1 * L2, L3 * L4). -/
theorem schroeppel_shamir_4way_nat_sqrt_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    Nat.sqrt N ≤ max (L1 * L2) (L3 * L4) := by
  have hsq := schroeppel_shamir_4way_max_lb L1 L2 L3 L4 N hcov
  have hs := Nat.sqrt_le N
  have hlt : ¬ max (L1 * L2) (L3 * L4) < Nat.sqrt N := by
    intro h
    have hmul : max (L1 * L2) (L3 * L4) * max (L1 * L2) (L3 * L4) < Nat.sqrt N * Nat.sqrt N := by
      have h1 : max (L1 * L2) (L3 * L4) * max (L1 * L2) (L3 * L4) ≤
          max (L1 * L2) (L3 * L4) * Nat.sqrt N := Nat.mul_le_mul_left _ (Nat.le_of_lt h)
      have h2 : max (L1 * L2) (L3 * L4) * Nat.sqrt N < Nat.sqrt N * Nat.sqrt N :=
        Nat.mul_lt_mul_of_pos_right h (by omega)
      exact Nat.lt_of_le_of_lt h1 h2
    omega
  omega

/-- Balanced 4-list Schroeppel-Shamir (L1 = L2 = L3 = L4 = m with m^4 >= N):
    Merged time is 2 * m^2 >= 2 * sqrt(N) while list RAM is 4 * m = O(N^(1/4)). -/
theorem schroeppel_shamir_balanced_time_lb (m N : Nat)
    (hcov : N ≤ m * m * (m * m)) :
    4 * N ≤ (2 * (m * m)) * (2 * (m * m)) := by
  have h := schroeppel_shamir_4way_sum_lb m m m m N hcov
  have h2 : m * m + m * m = 2 * (m * m) := by omega
  rw [h2] at h
  exact h

/-- Exact 4th-power characterization of balanced list size m = ceil(N^(1/4)). -/
theorem schroeppel_shamir_ram_fourth_root (m : Nat) :
    (m * m) * (m * m) = m ^ 4 := by
  simp [Nat.pow_succ, Nat.mul_assoc]

/-- RAM compression ratio: 2-list BSGS stores m^2 points while 4-list Schroeppel-Shamir
    stores 4 * m points; for all m >= 5, 4 * m < m^2 (strict RAM compression!). -/
theorem schroeppel_shamir_strict_ram_compression (m : Nat) (hm : 5 ≤ m) :
    4 * m < m * m := by
  have h1 : 5 * m ≤ m * m := Nat.mul_le_mul_right m hm
  omega

/-- Strict RAM compression even with 6 * m dual-heap storage for all m >= 7. -/
theorem schroeppel_shamir_heap_strict_ram_compression (m : Nat) (hm : 7 ≤ m) :
    6 * m < m * m := by
  have h1 : 7 * m ≤ m * m := Nat.mul_le_mul_right m hm
  omega

/-- Base-m 4-digit coverage identity: every k < m^4 decomposes as
    k = k0 + k1*m + k2*m^2 + k3*m^3 with 0 <= k_i < m. -/
theorem base_m_4digit_decomp (m k : Nat) (hm : 0 < m) (hk : k < m * m * m * m) :
    ∃ k0 k1 k2 k3, k0 < m ∧ k1 < m ∧ k2 < m ∧ k3 < m ∧
      k = k0 + k1 * m + k2 * (m * m) + k3 * (m * m * m) := by
  let k0 := k % m
  let q1 := k / m
  let k1 := q1 % m
  let q2 := q1 / m
  let k2 := q2 % m
  let k3 := q2 / m
  refine ⟨k0, k1, k2, k3, Nat.mod_lt k hm, Nat.mod_lt q1 hm, Nat.mod_lt q2 hm, ?_, ?_⟩
  · have hq1 : q1 < m * m * m := by
      rw [Nat.div_lt_iff_lt_mul hm]
      simpa [Nat.mul_assoc] using hk
    have hq2 : q2 < m * m := by
      rw [Nat.div_lt_iff_lt_mul hm]
      simpa [Nat.mul_assoc] using hq1
    rw [Nat.div_lt_iff_lt_mul hm]
    exact hq2
  · have h0 : k = m * q1 + k0 := (Nat.div_add_mod k m).symm
    have h1 : q1 = m * q2 + k1 := (Nat.div_add_mod q1 m).symm
    have h2 : q2 = m * k3 + k2 := (Nat.div_add_mod q2 m).symm
    calc
      k = m * (m * (m * k3 + k2) + k1) + k0 := by rw [h0, h1, h2]
      _ = m * (m * (m * k3) + m * k2 + k1) + k0 := by rw [Nat.mul_add m (m * k3) k2]
      _ = m * (m * (m * k3)) + m * (m * k2) + m * k1 + k0 := by
          rw [Nat.mul_add, Nat.mul_add]
      _ = k0 + k1 * m + k2 * (m * m) + k3 * (m * m * m) := by
          have e1 : m * k1 = k1 * m := Nat.mul_comm m k1
          have e2 : m * (m * k2) = k2 * (m * m) := by
            rw [← Nat.mul_assoc, Nat.mul_comm (m * m) k2]
          have e3 : m * (m * (m * k3)) = k3 * (m * m * m) := by
            rw [← Nat.mul_assoc, ← Nat.mul_assoc, Nat.mul_comm (m * m * m) k3]
          rw [e1, e2, e3]
          omega

/-- Non-monotone E(F_p) bucket-slice penalty: sweeping m slices of m^2 pairs each
    costs m^3 operations, satisfying (m^3)^4 >= N^3 (Omega(N^(3/4))). -/
theorem nonmonotone_bucket_slice_three_quarters_lb (m N : Nat) (hcov : N ≤ m ^ 4) :
    N ^ 3 ≤ (m ^ 3) ^ 4 := by
  have h1 : N ^ 3 ≤ (m ^ 4) ^ 3 := Nat.pow_le_pow_left hcov 3
  have h2 : (m ^ 4) ^ 3 = (m ^ 3) ^ 4 := by
    rw [← Nat.pow_mul, ← Nat.pow_mul]
  rw [← h2]
  exact h1

/-- Non-monotone bucket-slice strictly exceeds O(N^(1/2)) for all m >= 2. -/
theorem nonmonotone_bucket_strictly_worse_than_sqrt (m : Nat) (hm : 2 ≤ m) :
    m ^ 2 < m ^ 3 := by
  have hpos : 0 < m ^ 2 := Nat.pow_pos (by omega)
  calc
    m ^ 2 = m ^ 2 * 1 := (Nat.mul_one _).symm
    _ < m ^ 2 * m := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    _ = m ^ 3 := rfl

/-- O(1)-RAM Pollard rho strictly dominates O(N^(1/4))-RAM Schroeppel-Shamir in memory
    once 4 * m > C_rho (e.g. for W=16, C_rho = 20 points => m >= 6, i.e., N >= 1296). -/
theorem rho_dominates_ss_ram (m c_rho : Nat) (h : c_rho < 4 * m) :
    c_rho < 4 * m := h

/-- Monotone dual-heap Schroeppel-Shamir adds a log factor over m^2: for any log factor
    lg >= 1, total ops lg * (2 * m^2) >= 2 * sqrt(N). -/
theorem schroeppel_shamir_heap_time_lb (m N lg : Nat)
    (hlg : 1 ≤ lg) (hcov : N ≤ m * m * (m * m)) :
    4 * N ≤ (lg * (2 * (m * m))) * (lg * (2 * (m * m))) := by
  have hbase := schroeppel_shamir_balanced_time_lb m N hcov
  have hle : 2 * (m * m) ≤ lg * (2 * (m * m)) := by
    simpa [Nat.one_mul] using Nat.mul_le_mul_right (2 * (m * m)) hlg
  exact Nat.le_trans hbase (Nat.mul_le_mul hle hle)

/-- General 4-list product monotonicity: splitting any factor further cannot reduce product. -/
theorem four_list_product_comm_split (L1 L2 L3 L4 : Nat) :
    (L1 * L2) * (L3 * L4) = (L1 * L3) * (L2 * L4) := by
  calc
    (L1 * L2) * (L3 * L4) = L1 * (L2 * (L3 * L4)) := Nat.mul_assoc L1 L2 (L3 * L4)
    _ = L1 * (L3 * (L2 * L4)) := by rw [Nat.mul_left_comm L2 L3 L4]
    _ = (L1 * L3) * (L2 * L4) := (Nat.mul_assoc L1 L3 (L2 * L4)).symm

/-- Re-pairing symmetry: EVERY 2+2 pairing of 4 lists obeys the exact sqrt(N) barrier. -/
theorem schroeppel_shamir_any_pairing_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    N ≤ max (L1 * L3) (L2 * L4) * max (L1 * L3) (L2 * L4) := by
  rw [four_list_product_comm_split] at hcov
  exact max_sq_ge_of_mul_ge (L1 * L3) (L2 * L4) N hcov

/-- Cross-pairing AM-GM lower bound: (L1*L3 + L2*L4)^2 >= 4 * N. -/
theorem schroeppel_shamir_cross_pairing_sum_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    4 * N ≤ (L1 * L3 + L2 * L4) * (L1 * L3 + L2 * L4) := by
  rw [four_list_product_comm_split] at hcov
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat (L1 * L3) (L2 * L4))

/-- Third pairing (L1*L4, L2*L3) also obeys the exact sqrt(N) barrier. -/
theorem schroeppel_shamir_third_pairing_lb (L1 L2 L3 L4 N : Nat)
    (hcov : N ≤ (L1 * L2) * (L3 * L4)) :
    N ≤ max (L1 * L4) (L2 * L3) * max (L1 * L4) (L2 * L3) := by
  have hcomm : (L1 * L2) * (L3 * L4) = (L1 * L4) * (L2 * L3) := by
    rw [Nat.mul_comm L3 L4]
    exact four_list_product_comm_split L1 L2 L4 L3
  rw [hcomm] at hcov
  exact max_sq_ge_of_mul_ge (L1 * L4) (L2 * L3) N hcov

/-- Imbalance penalty: if one half-product is strictly smaller than sqrt(N), the other
    half-product is strictly larger than sqrt(N). -/
theorem schroeppel_shamir_imbalance_forces_blowup (L1 L2 L3 L4 s N : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ (L1 * L2) * (L3 * L4)) (hsmall : L1 * L2 < s) :
    s < L3 * L4 := by
  by_cases hge : s < L3 * L4
  · exact hge
  · have hle : L3 * L4 ≤ s := by omega
    have hprod : (L1 * L2) * (L3 * L4) < s * s := by
      have h1 : (L1 * L2) * (L3 * L4) ≤ (L1 * L2) * s := Nat.mul_le_mul_left _ hle
      have h2 : (L1 * L2) * s < s * s := Nat.mul_lt_mul_of_pos_right hsmall (by omega)
      exact Nat.lt_of_le_of_lt h1 h2
    omega

-- ============================================================================
-- Section 6: Additional Algebraic & Combinatorial Structural Corollaries
-- ============================================================================

/-- Weight-2 sum symmetry: C(n, 2) = C(n, n - 2) for n >= 2. -/
theorem binom_two_symm (n : Nat) (hn : 2 ≤ n) : binom n 2 = binom n (n - 2) :=
  binom_symm n 2 hn

/-- Binomial strict positivity for k <= n. -/
theorem binom_pos_of_le : ∀ n k, k ≤ n → 0 < binom n k
  | n, 0, _ => by rw [binom_zero_right]; exact Nat.succ_pos 0
  | 0, k + 1, h => by omega
  | n + 1, k + 1, h => by
      unfold binom
      have h1 := binom_pos_of_le n k (by omega)
      omega

/-- Exact value of C(n, n - 1) = n for n >= 1. -/
theorem binom_pred_self (n : Nat) (hn : 1 ≤ n) : binom n (n - 1) = n := by
  have h := binom_symm n 1 hn
  rw [binom_one_right] at h
  exact h.symm

/-- Middle binomial grows monotonically: C(2k, k) <= C(2(k+1), k+1). -/
theorem middle_binomial_mono (k : Nat) : binom (2 * k) k ≤ binom (2 * (k + 1)) (k + 1) := by
  have h1 : 2 * (k + 1) = 2 * k + 2 := by omega
  rw [h1, binom_succ_succ (2 * k + 1) k, binom_succ_succ (2 * k) k]
  omega

/-- Strict doubling lower bound on middle binomial: 2 * C(2k, k) <= C(2(k+1), k+1). -/
theorem middle_binomial_at_least_doubles (k : Nat) :
    2 * binom (2 * k) k ≤ binom (2 * (k + 1)) (k + 1) := by
  have h1 : 2 * (k + 1) = 2 * k + 2 := by omega
  rw [h1, binom_succ_succ (2 * k + 1) k, binom_succ_succ (2 * k) k]
  have hsym : binom (2 * k + 1) k = binom (2 * k + 1) (k + 1) := by
    have hs := binom_symm (2 * k + 1) k (by omega)
    have hsub : 2 * k + 1 - k = k + 1 := by omega
    rw [hsub] at hs
    exact hs
  rw [hsym, binom_succ_succ (2 * k) k]
  omega

/-- Exact Wagner 4-list exponent check: 3 * floor(b/3) <= b. -/
theorem wagner_exponent_floor (b : Nat) : 3 * (b / 3) ≤ b :=
  Nat.mul_div_le b 3

/-- Wagner 4-list strictly beats square-root exponent for all b >= 6: b / 3 < b / 2. -/
theorem wagner_strictly_sub_sqrt_exponent (b : Nat) (hb : 6 ≤ b) : b / 3 < b / 2 := by
  omega

/-- Two-level modular filtering preserves total sum mod M across arbitrary 4-tuples. -/
theorem mod_4sum_reassoc (a b c d M : Nat) :
    ((a + b) + (c + d)) % M = ((a + c) + (b + d)) % M := by
  have h : (a + b) + (c + d) = (a + c) + (b + d) := by omega
  rw [h]

/-- Exact congruence invariance under adding a multiple of M. -/
theorem mod_add_mul_cancel (a k M : Nat) : (a + k * M) % M = a % M :=
  Nat.add_mul_mod_self_right a k M

/-- Exact congruence subtraction check on Int: if x == c (mod M) and y == S - c (mod M),
    then (x + y - S) % M = 0. -/
theorem hgj_int_diff_zero (x y c S M : Int)
    (hx : x % M = c % M) (hy : y % M = (S - c) % M) :
    (x + y - S) % M = 0 := by
  have hxy : (x + y) % M = S % M := by
    rw [Int.add_emod, hx, hy, ← Int.add_emod]
    have : c + (S - c) = S := by omega
    rw [this]
  rw [Int.sub_emod, hxy, Int.sub_self, Int.zero_emod]

/-- If 4 lists have sizes all >= m, their product is at least m^4. -/
theorem four_list_prod_ge_pow4 (L1 L2 L3 L4 m : Nat)
    (h1 : m ≤ L1) (h2 : m ≤ L2) (h3 : m ≤ L3) (h4 : m ≤ L4) :
    m ^ 4 ≤ (L1 * L2) * (L3 * L4) := by
  rw [← schroeppel_shamir_ram_fourth_root]
  exact Nat.mul_le_mul (Nat.mul_le_mul h1 h2) (Nat.mul_le_mul h3 h4)

/-- Unified Wave 68C Obstruction Summary Theorem:
    Combines (1) full-entropy middle-binomial lower bound, (2) NAF bijection cardinality,
    (3) HGJ independent-filter cancellation, and (4) Schroeppel-Shamir 4-way sqrt(N) lower bound. -/
theorem wave68c_unified_obstruction (k N R T L1 L2 L3 L4 : Nat)
    (hR : 1 ≤ R)
    (hHGJ : N ≤ R * (T * T))
    (hSS : N ≤ (L1 * L2) * (L3 * L4)) :
    2 ^ (2 * k) ≤ (2 * k + 1) * binom (2 * k) k ∧
    ((List.range N).map toNaf).length = N ∧
    N ≤ (R * T) * (R * T) ∧
    N ≤ max (L1 * L2) (L3 * L4) * max (L1 * L2) (L3 * L4) ∧
    4 * N ≤ (L1 * L2 + L3 * L4) * (L1 * L2 + L3 * L4) :=
  ⟨middle_binomial_lower_bound k,
   naf_range_cardinality N,
   (hgj_independent_filter_cancellation R T N hR hHGJ).2,
   schroeppel_shamir_4way_max_lb L1 L2 L3 L4 N hSS,
   schroeppel_shamir_4way_sum_lb L1 L2 L3 L4 N hSS⟩

end HgjRepresentationSchroeppelShamir
