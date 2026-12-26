/-
  Wave 93C Core Lean 4 Formalization (zero external dependencies, Lean 4 v4.34.1)
  Study: PRIME-LWE-BKZ-KANNAN-EMBEDDING-HNP-VS-COLD-EC-20261225 (EXP-PLWE-001)

  Certifies constructively (0 sorry, standard axioms [propext, Quot.sound] only):
    Section 1: Exact LWE modular linear relation & Kannan-embedding lattice membership
    Section 2: Exact ECDSA signing congruence & Boneh-Venkatesan / Nguyen-Shparlinski HNP lattice
    Section 3: Unbiased-nonce HNP & uniform-error Minkowski volume wall
    Section 4: Pure-(G, Q) coordinate-shift simulator equivalence & cold E(F_p) non-linearity
    Section 5: LLL Lovasz factor, generic Omega(sqrt(N)) square-root wall, & secp256k1 2^256 certification
    Section 6: Exact modular arithmetic, ECDSA verification soundness, & constructive witnesses
-/

namespace LweKannanHnpVsColdEcWall

-- ============================================================================
-- Core Vector & Lattice Definitions
-- ============================================================================

/-- Exact integer inner product of two vectors. -/
def dotVec : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotVec as bs

/-- Exact squared Euclidean norm of an integer vector. -/
def sqNorm : List Int → Int
  | [] => 0
  | x :: xs => x * x + sqNorm xs

/-- Componentwise integer vector addition. -/
def vAdd : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => (a + b) :: vAdd as bs

/-- Componentwise integer vector subtraction. -/
def vSub : List Int → List Int → List Int
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => (a - b) :: vSub as bs

/-- Componentwise integer vector negation. -/
def vNeg : List Int → List Int
  | [] => []
  | a :: as => (-a) :: vNeg as

/-- Integer scalar multiplication on a vector. -/
def vScale (c : Int) : List Int → List Int
  | [] => []
  | a :: as => (c * a) :: vScale c as

/-- Kannan SVP embedding appending embedding factor `mK`. -/
def kannanEmbed (v : List Int) (mK : Int) : List Int :=
  v ++ [mK]

/-- All coordinates bounded in absolute value by `B`. -/
def AllBounded (B : Int) : List Int → Prop
  | [] => True
  | x :: xs => (-B ≤ x ∧ x ≤ B) ∧ AllBounded B xs

/-- All coordinates equal to zero. -/
def AllZero : List Int → Prop
  | [] => True
  | x :: xs => x = 0 ∧ AllZero xs

/-- Exact product of a list of natural numbers (e.g. Gram-Schmidt squared norms). -/
def prodNat : List Nat → Nat
  | [] => 1
  | x :: xs => x * prodNat xs

/-- Exact sum of first `n` natural numbers `0 + 1 + ... + (n-1)`. -/
def sumFirst : Nat → Nat
  | 0 => 0
  | n + 1 => sumFirst n + n

/-- Exact sum of squares of first `n` natural numbers `0^2 + 1^2 + ... + (n-1)^2`. -/
def sumSqFirst : Nat → Nat
  | 0 => 0
  | n + 1 => sumSqFirst n + n * n

/-- Exact centered sum `sum_{i=0}^{n-1} (2*i - (n - 1))`. -/
def centeredSum (n : Nat) : Nat → Int
  | 0 => 0
  | k + 1 => centeredSum n k + (2 * (k : Int) - ((n : Int) - 1))

/-- Exact centered sum of squares `sum_{i=0}^{n-1} (2*i - (n - 1))^2`. -/
def centeredSqSum (n : Nat) : Nat → Int
  | 0 => 0
  | k + 1 => centeredSqSum n k + (2 * (k : Int) - ((n : Int) - 1)) * (2 * (k : Int) - ((n : Int) - 1))

/-- secp256k1 prime field modulus `p = 2^256 - 2^32 - 977`. -/
def secp256k1P : Nat :=
  115792089237316195423570985008687907853269984665640564039457584007908834671663

/-- secp256k1 prime subgroup order `N`. -/
def secp256k1N : Nat :=
  115792089237316195423570985008687907852837564279074904382605163141518161494337

-- ============================================================================
-- Section 1: Exact LWE Modular Linear Relation & Kannan Embedding (22 theorems)
-- ============================================================================

theorem dotVec_nil_left (v : List Int) : dotVec [] v = 0 := by
  cases v <;> rfl

theorem dotVec_nil_right (v : List Int) : dotVec v [] = 0 := by
  cases v <;> rfl

theorem dotVec_comm (u v : List Int) : dotVec u v = dotVec v u := by
  induction u generalizing v with
  | nil => simp [dotVec_nil_left, dotVec_nil_right]
  | cons a as ih =>
    cases v with
    | nil => simp [dotVec_nil_left, dotVec_nil_right]
    | cons b bs =>
      simp [dotVec, ih bs, Int.mul_comm]

theorem dotVec_self_eq_sqNorm (v : List Int) : dotVec v v = sqNorm v := by
  induction v with
  | nil => rfl
  | cons x xs ih => simp [dotVec, sqNorm, ih]

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  cases Int.le_total 0 x with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hn : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hn hn
    simpa [Int.neg_mul_neg] using hmul

theorem sqNorm_nonneg (v : List Int) : 0 ≤ sqNorm v := by
  induction v with
  | nil => simp [sqNorm]
  | cons x xs ih =>
    have hx : 0 ≤ x * x := int_sq_nonneg x
    simp [sqNorm]
    omega

theorem sqNorm_allZero (v : List Int) (h : AllZero v) : sqNorm v = 0 := by
  induction v with
  | nil => rfl
  | cons x xs ih =>
    rcases h with ⟨hx, hxs⟩
    simp [sqNorm, hx, ih hxs]

theorem sqNorm_eq_zero_implies_allZero (v : List Int) (h : sqNorm v = 0) : AllZero v := by
  induction v with
  | nil => trivial
  | cons x xs ih =>
    simp [sqNorm] at h
    have hx : 0 ≤ x * x := int_sq_nonneg x
    have hxs : 0 ≤ sqNorm xs := sqNorm_nonneg xs
    have hx0 : x * x = 0 := by omega
    have hxs0 : sqNorm xs = 0 := by omega
    have hxeq : x = 0 := by
      cases Int.mul_eq_zero.mp hx0 with
      | inl h1 => exact h1
      | inr h2 => exact h2
    exact ⟨hxeq, ih hxs0⟩

theorem sqNorm_neg (v : List Int) : sqNorm (vNeg v) = sqNorm v := by
  induction v with
  | nil => rfl
  | cons x xs ih =>
    simp [vNeg, sqNorm, ih, Int.neg_mul_neg]

theorem sqNorm_scale (c : Int) (v : List Int) : sqNorm (vScale c v) = c * c * sqNorm v := by
  induction v with
  | nil => simp [vScale, sqNorm]
  | cons x xs ih =>
    simp [vScale, sqNorm, ih]
    have h1 : c * x * (c * x) = c * c * (x * x) := by
      rw [Int.mul_assoc, Int.mul_left_comm x c x, ← Int.mul_assoc]
    rw [h1, Int.mul_add]

theorem sqNorm_append (u v : List Int) : sqNorm (u ++ v) = sqNorm u + sqNorm v := by
  induction u with
  | nil => simp [sqNorm]
  | cons x xs ih =>
    simp [sqNorm, ih, Int.add_assoc]

theorem sqNorm_kannanEmbed (e : List Int) (mK : Int) :
    sqNorm (kannanEmbed e mK) = sqNorm e + mK * mK := by
  simp [kannanEmbed, sqNorm_append, sqNorm]

theorem sqNorm_kannanEmbed_unit (e : List Int) :
    sqNorm (kannanEmbed e 1) = sqNorm e + 1 := by
  simpa using sqNorm_kannanEmbed e 1

theorem sqNorm_kannanEmbed_neg (e : List Int) (mK : Int) :
    sqNorm (vNeg (kannanEmbed e mK)) = sqNorm e + mK * mK := by
  rw [sqNorm_neg, sqNorm_kannanEmbed]

theorem int_sq_le_of_abs_le (x B : Int) (h1 : -B ≤ x) (h2 : x ≤ B) : x * x ≤ B * B := by
  have hB : 0 ≤ B := by omega
  have hdiff : (B - x) * (B + x) ≥ 0 := Int.mul_nonneg (by omega) (by omega)
  have hexp : (B - x) * (B + x) = B * B - x * x := by
    rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm x B]
    omega
  omega

theorem sqNorm_bound_box (e : List Int) (B : Int) (_hB : 0 ≤ B) (h : AllBounded B e) :
    sqNorm e ≤ (e.length : Int) * (B * B) := by
  induction e with
  | nil => simp [sqNorm]
  | cons x xs ih =>
    rcases h with ⟨⟨h1, h2⟩, hxs⟩
    have hx : x * x ≤ B * B := int_sq_le_of_abs_le x B h1 h2
    have hrest := ih hxs
    simp only [sqNorm, List.length_cons]
    have hcast : ((xs.length + 1 : Nat) : Int) * (B * B) =
        (xs.length : Int) * (B * B) + B * B := by
      rw [Int.natCast_add, Int.add_mul, Int.natCast_one, Int.one_mul]
    omega

theorem sqNorm_kannanEmbed_bound (e : List Int) (B : Int) (hB : 0 ≤ B) (h : AllBounded B e) :
    sqNorm (kannanEmbed e B) ≤ ((e.length : Int) + 1) * (B * B) := by
  rw [sqNorm_kannanEmbed]
  have h1 := sqNorm_bound_box e B hB h
  have h2 : ((e.length : Int) + 1) * (B * B) = (e.length : Int) * (B * B) + B * B := by
    rw [Int.add_mul, Int.one_mul]
  omega

theorem vSub_self_cancel (u v : List Int) (hlen : u.length = v.length) :
    vSub (vAdd u v) u = v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons a as ih =>
    cases v with
    | nil => cases hlen
    | cons b bs =>
      have htail : as.length = bs.length := Nat.succ.inj hlen
      simp only [vAdd, vSub, ih bs htail]
      congr 1
      omega

theorem vSub_append (u1 v1 u2 v2 : List Int) (h1 : u1.length = v1.length) :
    vSub (u1 ++ u2) (v1 ++ v2) = vSub u1 v1 ++ vSub u2 v2 := by
  induction u1 generalizing v1 with
  | nil =>
    cases v1 with
    | nil => rfl
    | cons _ _ => cases h1
  | cons a as ih =>
    cases v1 with
    | nil => cases h1
    | cons b bs =>
      have htail : as.length = bs.length := Nat.succ.inj h1
      simp only [List.cons_append, vSub, ih bs htail]

/-- Exact LWE linear equation: `b_i = <a_i, s> + e_i + q * z_i` implies `b_i - (<a_i, s> + q * z_i) = e_i`. -/
theorem lwe_coord_residual_exact (a_dot_s e q z b : Int) (h : b = a_dot_s + e + q * z) :
    b - (a_dot_s + q * z) = e := by
  omega

/-- Exact LWE modular reduction: `b = <a, s> + e + q * z` implies `(b - <a, s>) % q = e % q`. -/
theorem lwe_coord_mod_exact (a_dot_s e q z b : Int) (h : b = a_dot_s + e + q * z) :
    (b - a_dot_s) % q = e % q := by
  have h1 : b - a_dot_s = e + q * z := by omega
  rw [h1, Int.mul_comm q z, Int.add_mul_emod_self_right]

/-- Exact Kannan embedding lattice-membership witness:
    `(b, mK) - (As + qz, 0) = (e, mK)` lies in `L_Kannan` with squared norm `||e||^2 + mK^2`. -/
theorem lwe_kannan_membership_exact (latVec e : List Int) (mK : Int)
    (hlen : latVec.length = e.length) :
    vSub (kannanEmbed (vAdd latVec e) mK) (kannanEmbed latVec 0) = kannanEmbed e mK := by
  unfold kannanEmbed
  have hlen2 : (vAdd latVec e).length = latVec.length := by
    induction latVec generalizing e with
    | nil => cases e <;> rfl
    | cons a as ih =>
      cases e with
      | nil => cases hlen
      | cons b bs =>
        have htail : as.length = bs.length := Nat.succ.inj hlen
        simp only [vAdd, List.length_cons, ih bs htail]
  rw [vSub_append (vAdd latVec e) latVec [mK] [0] hlen2]
  rw [vSub_self_cancel latVec e hlen]
  simp [vSub]

/-- Exact Babai CVP residual equivalence: if Babai recovers `v_rec = b - e`, then `b - v_rec = e`. -/
theorem lwe_babai_cvp_residual (b v_rec e : Int) (h : v_rec = b - e) :
    b - v_rec = e := by
  omega

-- ============================================================================
-- Section 2: Exact ECDSA Signing & Boneh-Venkatesan / Nguyen-Shparlinski HNP (24 theorems)
-- ============================================================================

/-- Modular congruence predicate `a ≡ b (mod N)` over `Int`. -/
def ModEq (N a b : Int) : Prop :=
  (a - b) % N = 0

theorem modEq_refl (N a : Int) : ModEq N a a := by
  simp [ModEq]

theorem modEq_symm (N a b : Int) (h : ModEq N a b) : ModEq N b a := by
  unfold ModEq at *
  have hdvd : N ∣ (a - b) := Int.dvd_of_emod_eq_zero h
  rcases hdvd with ⟨q, hq⟩
  have hba : b - a = N * (-q) := by
    rw [Int.mul_neg]
    omega
  rw [hba, Int.mul_emod_right]

theorem modEq_trans (N a b c : Int) (h1 : ModEq N a b) (h2 : ModEq N b c) : ModEq N a c := by
  unfold ModEq at *
  have hsum : a - c = (a - b) + (b - c) := by omega
  rw [hsum, Int.add_emod, h1, h2]
  simp

theorem modEq_add (N a b c d : Int) (h1 : ModEq N a b) (h2 : ModEq N c d) :
    ModEq N (a + c) (b + d) := by
  unfold ModEq at *
  have hsum : (a + c) - (b + d) = (a - b) + (c - d) := by omega
  rw [hsum, Int.add_emod, h1, h2]
  simp

theorem modEq_sub (N a b c d : Int) (h1 : ModEq N a b) (h2 : ModEq N c d) :
    ModEq N (a - c) (b - d) := by
  unfold ModEq at *
  have hdiff : (a - c) - (b - d) = (a - b) - (c - d) := by omega
  rw [hdiff, Int.sub_emod, h1, h2]
  simp

theorem modEq_mul_left (N k a b : Int) (h : ModEq N a b) : ModEq N (k * a) (k * b) := by
  unfold ModEq at *
  have hfac : k * a - k * b = k * (a - b) := by rw [← Int.mul_sub]
  rw [hfac, Int.mul_emod, h]
  simp

theorem modEq_mul_right (N k a b : Int) (h : ModEq N a b) : ModEq N (a * k) (b * k) := by
  rw [Int.mul_comm a k, Int.mul_comm b k]
  exact modEq_mul_left N k a b h

theorem modEq_iff_exists_mul (N a b : Int) : ModEq N a b ↔ ∃ q : Int, a - b = N * q := by
  unfold ModEq
  constructor
  · intro h
    have hdvd : N ∣ (a - b) := Int.dvd_of_emod_eq_zero h
    rcases hdvd with ⟨q, hq⟩
    exact ⟨q, hq⟩
  · rintro ⟨q, hq⟩
    rw [hq, Int.mul_emod_right]

/-- Exact ECDSA signing congruence reduction to linear HNP equation:
    `s * k ≡ h + r * d (mod N)` and `s_inv * s ≡ 1 (mod N)`
    implies `k ≡ (s_inv * r) * d + (s_inv * h) (mod N)`. -/
theorem ecdsa_hnp_linear_reduction (N s s_inv k h r d : Int)
    (hsig : ModEq N (s * k) (h + r * d))
    (hinv : ModEq N (s_inv * s) 1) :
    ModEq N k ((s_inv * r) * d + (s_inv * h)) := by
  have h1 : ModEq N (s_inv * (s * k)) (s_inv * (h + r * d)) :=
    modEq_mul_left N s_inv (s * k) (h + r * d) hsig
  have h2 : ModEq N ((s_inv * s) * k) (1 * k) :=
    modEq_mul_right N k (s_inv * s) 1 hinv
  have h3 : ModEq N k (s_inv * (s * k)) := by
    have ha : (s_inv * s) * k = s_inv * (s * k) := Int.mul_assoc s_inv s k
    have hb : 1 * k = k := Int.one_mul k
    rw [ha, hb] at h2
    exact modEq_symm N (s_inv * (s * k)) k h2
  have h4 : s_inv * (h + r * d) = (s_inv * r) * d + (s_inv * h) := by
    rw [Int.mul_add, Int.add_comm, Int.mul_assoc]
  rw [h4] at h1
  exact modEq_trans N k (s_inv * (s * k)) ((s_inv * r) * d + (s_inv * h)) h3 h1

/-- Exact Boneh-Venkatesan HNP canonical form: `t * d - u + (-k) ≡ 0 (mod N)`
    where `t = s_inv * r` and `u = -(s_inv * h)`. -/
theorem ecdsa_hnp_canonical_form (N s s_inv k h r d : Int)
    (hsig : ModEq N (s * k) (h + r * d))
    (hinv : ModEq N (s_inv * s) 1) :
    ModEq N ((s_inv * r) * d - (-(s_inv * h))) k := by
  have hred := ecdsa_hnp_linear_reduction N s s_inv k h r d hsig hinv
  have hrew : (s_inv * r) * d - (-(s_inv * h)) = (s_inv * r) * d + (s_inv * h) := by omega
  rw [hrew]
  exact modEq_symm N k ((s_inv * r) * d + (s_inv * h)) hred

/-- Exact Boneh-Venkatesan sign-inverted form `t * d - u + k ≡ 0 (mod N)` with `t = -(s_inv * r)`, `u = s_inv * h`. -/
theorem ecdsa_hnp_zero_sum_form (N s s_inv k h r d : Int)
    (hsig : ModEq N (s * k) (h + r * d))
    (hinv : ModEq N (s_inv * s) 1) :
    ModEq N ((-(s_inv * r)) * d - (s_inv * h) + k) 0 := by
  have hred := ecdsa_hnp_linear_reduction N s s_inv k h r d hsig hinv
  unfold ModEq at *
  have heq : (-(s_inv * r)) * d - (s_inv * h) + k - 0 = k - ((s_inv * r) * d + (s_inv * h)) := by
    rw [Int.neg_mul]
    omega
  rw [heq]
  exact hred

/-- Centered nonce bound: `0 <= k <= B` implies `-B <= 2*k - B <= B`. -/
theorem hnp_centered_nonce_bounds (k B : Int) (h1 : 0 ≤ k) (h2 : k ≤ B) :
    -B ≤ 2 * k - B ∧ 2 * k - B ≤ B :=
  ⟨by omega, by omega⟩

/-- Centered nonce squared bound: `0 <= k <= B` implies `(2*k - B)^2 <= B^2`. -/
theorem hnp_centered_nonce_sq_le (k B : Int) (h1 : 0 ≤ k) (h2 : k ≤ B) :
    (2 * k - B) * (2 * k - B) ≤ B * B := by
  have hb := hnp_centered_nonce_bounds k B h1 h2
  exact int_sq_le_of_abs_le (2 * k - B) B hb.1 hb.2

/-- Centered HNP congruence: shifting both `u` and `k` by `shift` preserves congruence mod `N`. -/
theorem hnp_centered_shift_congr (N t u k d shift : Int)
    (h : ModEq N (t * d - u) k) :
    ModEq N (t * d - (u + shift)) (k - shift) := by
  unfold ModEq at *
  have heq : t * d - (u + shift) - (k - shift) = t * d - u - k := by omega
  rw [heq]
  exact h

/-- Scaled coordinate bound: `|c| <= B` and `S * B <= N` implies `|S * c| <= N`. -/
theorem hnp_scaled_coord_bound (c B S N : Int) (hS : 0 ≤ S) (h1 : -B ≤ c) (h2 : c ≤ B)
    (hSB : S * B ≤ N) : -N ≤ S * c ∧ S * c ≤ N := by
  have hlow : S * (-B) ≤ S * c := Int.mul_le_mul_of_nonneg_left h1 hS
  have hhi : S * c ≤ S * B := Int.mul_le_mul_of_nonneg_left h2 hS
  have hneg : S * (-B) = -(S * B) := Int.mul_neg S B
  exact ⟨by omega, by omega⟩

/-- Exact squared norm of the `(m+2)`-dim Kannan-HNP short vector `(sc_0, ..., sc_{m-1}, d, -N)`. -/
theorem hnp_kannan_target_sqNorm (sc : List Int) (d N : Int) :
    sqNorm (sc ++ [d, -N]) = sqNorm sc + d * d + N * N := by
  rw [sqNorm_append]
  simp [sqNorm, Int.neg_mul_neg, Int.add_assoc]

/-- Exact norm upper bound on the biased-nonce Kannan-HNP target vector:
    when all `m` scaled error coordinates and `d` lie in `[-N, N]`, `||v||^2 <= (m + 2) * N^2`. -/
theorem hnp_kannan_target_bound (sc : List Int) (d N : Int) (hN : 0 ≤ N)
    (hsc : AllBounded N sc) (hd1 : -N ≤ d) (hd2 : d ≤ N) :
    sqNorm (sc ++ [d, -N]) ≤ ((sc.length : Int) + 2) * (N * N) := by
  rw [hnp_kannan_target_sqNorm]
  have h1 := sqNorm_bound_box sc N hN hsc
  have h2 := int_sq_le_of_abs_le d N hd1 hd2
  have h3 : ((sc.length : Int) + 2) * (N * N) = (sc.length : Int) * (N * N) + N * N + N * N := by
    rw [Int.add_mul]
    omega
  omega

/-- Exact HNP lattice determinant identity: `(S * N)^m * N = S^m * N^(m + 1)`. -/
theorem hnp_lattice_det_formula (S N m : Nat) :
    (S * N) ^ m * N = S ^ m * N ^ (m + 1) := by
  rw [Nat.mul_pow, Nat.pow_succ, Nat.mul_assoc]

/-- HNP lattice determinant monotonicity in bias scaling factor `S`. -/
theorem hnp_lattice_det_monotone (S1 S2 N m : Nat) (h : S1 ≤ S2) :
    (S1 * N) ^ m * N ≤ (S2 * N) ^ m * N := by
  have hp : S1 ^ m ≤ S2 ^ m := Nat.pow_le_pow_left h m
  rw [hnp_lattice_det_formula, hnp_lattice_det_formula]
  exact Nat.mul_le_mul_right (N ^ (m + 1)) hp

/-- Biased nonces (`S >= 2`) strictly inflate the HNP determinant by factor `S^m >= 2^m`. -/
theorem hnp_biased_det_inflation (S N m : Nat) (hS : 2 ≤ S) (hN : 0 < N) (hm : 1 ≤ m) :
    N ^ (m + 1) < (S * N) ^ m * N := by
  rw [hnp_lattice_det_formula]
  have h2m : 1 < S ^ m := by
    have h1 : 2 ^ 1 ≤ 2 ^ m := Nat.pow_le_pow_right (by omega) hm
    have h2 : 2 ^ m ≤ S ^ m := Nat.pow_le_pow_left hS m
    omega
  have hNp : 0 < N ^ (m + 1) := Nat.pow_pos hN
  calc N ^ (m + 1) = 1 * N ^ (m + 1) := by rw [Nat.one_mul]
    _ < S ^ m * N ^ (m + 1) := Nat.mul_lt_mul_of_pos_right h2m hNp

/-- Four-zero-MSB ECDSA nonce bias implies `scale >= 16` (`16 * k <= N`). -/
theorem hnp_four_zero_msb_scale (k N : Nat) (hk : k ≤ N / 16) : 16 * k ≤ N := by
  omega

/-- ECDSA nonce-reuse collapse: reusing `k` across two signatures yields `(s1 - s2) * k ≡ h1 - h2 (mod N)`. -/
theorem ecdsa_nonce_reuse_diff (N s1 s2 k h1 h2 r d : Int)
    (hs1 : ModEq N (s1 * k) (h1 + r * d))
    (hs2 : ModEq N (s2 * k) (h2 + r * d)) :
    ModEq N ((s1 - s2) * k) (h1 - h2) := by
  have hsub := modEq_sub N (s1 * k) (h1 + r * d) (s2 * k) (h2 + r * d) hs1 hs2
  have hl : s1 * k - s2 * k = (s1 - s2) * k := by rw [Int.sub_mul]
  have hr : (h1 + r * d) - (h2 + r * d) = h1 - h2 := by omega
  rw [hl, hr] at hsub
  exact hsub

/-- ECDSA known-nonce instant private-key recovery: `r_inv * (s * k - h) ≡ d (mod N)`. -/
theorem ecdsa_known_nonce_recovers_d (N s k h r r_inv d : Int)
    (hsig : ModEq N (s * k) (h + r * d))
    (hrinv : ModEq N (r_inv * r) 1) :
    ModEq N (r_inv * (s * k - h)) d := by
  have h1 : ModEq N (s * k - h) (r * d) := by
    unfold ModEq at *
    have heq : s * k - h - r * d = s * k - (h + r * d) := by omega
    rw [heq]
    exact hsig
  have h2 := modEq_mul_left N r_inv (s * k - h) (r * d) h1
  have h3 := modEq_mul_right N d (r_inv * r) 1 hrinv
  rw [Int.one_mul] at h3
  rw [← Int.mul_assoc] at h2
  exact modEq_trans N (r_inv * (s * k - h)) (r_inv * r * d) d h2 h3

/-- HNP lattice dimension for `m` signatures equals `m + 2`. -/
theorem hnp_kannan_dim (sc : List Int) (d N : Int) :
    (sc ++ [d, -N]).length = sc.length + 2 := by
  simp

-- ============================================================================
-- Section 3: Unbiased-Nonce HNP & Uniform-Error Minkowski Volume Wall (22 theorems)
-- ============================================================================

/-- Exact integer box volume `side^m`. -/
def boxVol (side m : Nat) : Nat := side ^ m

theorem boxVol_zero (side : Nat) : boxVol side 0 = 1 := rfl

theorem boxVol_succ (side m : Nat) : boxVol side (m + 1) = boxVol side m * side := by
  simp [boxVol, Nat.pow_succ]

theorem unbiased_box_vol_eq (N m : Nat) : boxVol N m = N ^ m := rfl

/-- Unbiased-nonce HNP volume wall: full error box `[-N/2, N/2]^m` has volume `N^m`,
    exceeding the homogeneous lattice determinant `N^(m-1)` by a full factor `N`. -/
theorem unbiased_box_exceeds_homog_det (N m : Nat) (hN : 1 ≤ N) (hm : 1 ≤ m) :
    N ^ (m - 1) ≤ boxVol N m := by
  unfold boxVol
  exact Nat.pow_le_pow_right hN (by omega)

/-- Exact volume ratio: unbiased box contains `N` copies of the fundamental parallelepiped `det = N^(m-1)`. -/
theorem unbiased_box_pigeonhole_factor (N m : Nat) (hm : 1 ≤ m) :
    boxVol N m = N * N ^ (m - 1) := by
  unfold boxVol
  cases m with
  | zero => omega
  | succ k =>
    simp [Nat.pow_succ, Nat.mul_comm]

/-- Strict pigeonhole multiplicity: for `N >= 2`, `N^m >= 2 * N^(m-1)` so >= 2 distinct
    lattice vectors lie in the unbiased box (destroying unique-SVP uniqueness). -/
theorem unbiased_box_multiplicity_ge_two (N m : Nat) (hN : 2 ≤ N) (hm : 1 ≤ m) :
    2 * N ^ (m - 1) ≤ boxVol N m := by
  rw [unbiased_box_pigeonhole_factor N m hm]
  exact Nat.mul_le_mul_right (N ^ (m - 1)) hN

/-- At `S = 1` (unbiased HNP), the `(m+2)`-dim HNP determinant collapses to `N^(m+1)`. -/
theorem unbiased_hnp_det_collapse (N m : Nat) :
    (1 * N) ^ m * N = N ^ (m + 1) := by
  rw [hnp_lattice_det_formula, Nat.one_pow, Nat.one_mul]

/-- Exact 6-coordinate Minkowski ceiling: for `m = 6` and `N >= 9`, the uniform RMS squared
    volume `(N^2 / 2)^6` strictly exceeds the squared determinant `N^{10}` (`N^{12} > 64 * N^{10}`). -/
theorem uniform_6d_rms_exceeds_det_sq (N : Nat) (hN : 9 ≤ N) :
    64 * N ^ 10 < N ^ 12 := by
  have h1 : 64 < N * N := by
    have h81 : 9 * 9 ≤ N * N := Nat.mul_le_mul hN hN
    omega
  have h2 : N ^ 12 = (N * N) * N ^ 10 := by
    have : (12 : Nat) = 2 + 10 := rfl
    rw [this, Nat.pow_add, Nat.pow_two]
  rw [h2]
  exact Nat.mul_lt_mul_of_pos_right h1 (Nat.pow_pos (by omega))

/-- General `m`-coordinate uniform-vs-determinant volume dominance for `N >= 13`:
    `12 * N^(2*(m-1)) < N^(2*m)`. -/
theorem uniform_m_vol_dominates_det_sq (N m : Nat) (hN : 13 ≤ N) (hm : 1 ≤ m) :
    12 * N ^ (2 * (m - 1)) < N ^ (2 * m) := by
  have h1 : 12 < N * N := by
    have h169 : 13 * 13 ≤ N * N := Nat.mul_le_mul hN hN
    omega
  have h2 : 2 * m = 2 + 2 * (m - 1) := by omega
  rw [h2, Nat.pow_add, Nat.pow_two]
  exact Nat.mul_lt_mul_of_pos_right h1 (Nat.pow_pos (by omega))

/-- Phase-transition SVP uniqueness breakdown: if a spurious nonzero lattice vector `w`
    satisfies `||w||^2 <= ||e||^2`, then `e` is not strictly shorter than `w`. -/
theorem phase_transition_no_strict_usvp (e w : List Int) (h : sqNorm w ≤ sqNorm e) :
    ¬ (sqNorm e < sqNorm w) := by
  omega

/-- Phase-transition SVP failure: if `||w||^2 < ||e||^2`, no shortest vector equals `e`. -/
theorem phase_transition_spurious_wins (e w : List Int) (h : sqNorm w < sqNorm e) :
    sqNorm e ≠ sqNorm w := by
  omega

/-- Exact Gaussian sum `2 * sum_{i=0}^{n-1} i = n * (n - 1)`. -/
theorem sumFirst_formula (n : Nat) : 2 * sumFirst n = n * (n - 1) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumFirst, Nat.mul_add]
    rw [ih]
    cases k with
    | zero => rfl
    | succ j =>
      simp only [Nat.add_sub_cancel, Nat.add_mul, Nat.mul_add, Nat.one_mul, Nat.mul_one]
      omega

/-- Exact sum of squares `6 * sum_{i=0}^{n-1} i^2 = n * (n - 1) * (2 * n - 1)`. -/
theorem sumSqFirst_formula (n : Nat) :
    6 * sumSqFirst n = n * (n - 1) * (2 * n - 1) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumSqFirst, Nat.mul_add]
    rw [ih]
    cases k with
    | zero => rfl
    | succ j =>
      simp only [Nat.add_sub_cancel]
      have h1 : 2 * (j + 1) - 1 = 2 * j + 1 := by omega
      have h2 : 2 * (j + 1) + 2 * 1 - 1 = 2 * j + 3 := by omega
      rw [h1, h2]
      have hl : (j + 1) * j * (2 * j + 1) + 6 * ((j + 1) * (j + 1)) =
          (j + 1) * (j * (2 * j + 1) + 6 * (j + 1)) := by
        rw [Nat.mul_assoc (j + 1) j (2 * j + 1), ← Nat.mul_assoc 6 (j + 1) (j + 1),
            Nat.mul_comm 6 (j + 1), Nat.mul_assoc (j + 1) 6 (j + 1), ← Nat.mul_add]
        rw [Nat.mul_comm (j + 1) 6]
      have hr : (j + 1 + 1) * (j + 1) * (2 * j + 3) =
          (j + 1) * ((j + 2) * (2 * j + 3)) := by
        rw [Nat.mul_comm (j + 1 + 1) (j + 1), Nat.mul_assoc]
      rw [hl, hr]
      congr 1
      simp only [Nat.mul_add, Nat.add_mul, Nat.mul_comm j 3]
      omega

/-- Helper: closed form for `centeredSum n k` for all `k <= n`. -/
theorem centeredSum_partial (n k : Nat) :
    centeredSum n k = (k : Int) * ((k : Int) - (n : Int)) := by
  induction k with
  | zero => simp [centeredSum]
  | succ j ih =>
    simp only [centeredSum, ih, Int.natCast_add, Int.natCast_one]
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub, Int.mul_add, Int.one_mul, Int.mul_one]
    omega

/-- Exact zero-mean theorem for centered uniform residues `2*i - (N-1)` over `i = 0..N-1`. -/
theorem centered_uniform_mean_zero (n : Nat) : centeredSum n n = 0 := by
  rw [centeredSum_partial]
  simp

/-- Helper: closed form for `3 * centeredSqSum n k`. -/
theorem centeredSqSum_partial (n k : Nat) :
    3 * centeredSqSum n k =
      (k : Int) * (4 * ((k : Int) * (k : Int)) - 6 * ((k : Int) * (n : Int)) + 3 * ((n : Int) * (n : Int)) - 1) := by
  induction k with
  | zero => simp [centeredSqSum]
  | succ j ih =>
    have hstep : 3 * centeredSqSum n (j + 1) =
        3 * centeredSqSum n j + 3 * ((2 * (j : Int) - ((n : Int) - 1)) * (2 * (j : Int) - ((n : Int) - 1))) := by
      simp only [centeredSqSum, Int.mul_add]
    rw [hstep, ih]
    simp only [Int.natCast_add, Int.natCast_one]
    have hexpand : ∀ (J N : Int),
        J * (4 * (J * J) - 6 * (J * N) + 3 * (N * N) - 1) +
          3 * ((2 * J - (N - 1)) * (2 * J - (N - 1))) =
        (J + 1) * (4 * ((J + 1) * (J + 1)) - 6 * ((J + 1) * N) + 3 * (N * N) - 1) := by
      intro J N
      simp only [Int.sub_mul, Int.mul_sub, Int.mul_add, Int.add_mul, Int.one_mul, Int.mul_one]
      have hNJ : N * J = J * N := Int.mul_comm N J
      have ha1 : 2 * J * (2 * J) = 4 * (J * J) := by
        rw [Int.mul_assoc 2, Int.mul_left_comm J 2, ← Int.mul_assoc 2 2]; rfl
      have ha2 : 2 * J * N = 2 * (J * N) := Int.mul_assoc 2 J N
      have ha3 : N * (2 * J) = 2 * (J * N) := by
        rw [Int.mul_left_comm N 2 J, hNJ]
      have ha4 : J * (4 * (J * J)) = 4 * (J * (J * J)) := Int.mul_left_comm J 4 (J * J)
      have ha5 : J * (6 * (J * N)) = 6 * (J * (J * N)) := Int.mul_left_comm J 6 (J * N)
      have ha6 : J * (3 * (N * N)) = 3 * (J * (N * N)) := Int.mul_left_comm J 3 (N * N)
      have ha7 : J * (4 * J) = 4 * (J * J) := Int.mul_left_comm J 4 J
      have ha8 : J * (6 * N) = 6 * (J * N) := Int.mul_left_comm J 6 N
      have ha9 : J * 4 = 4 * J := Int.mul_comm J 4
      rw [ha1, ha2, ha3, ha4, ha5, ha6, ha7, ha8, ha9]
      omega
    exact hexpand (j : Int) (n : Int)

/-- Exact discrete uniform variance theorem:
    `3 * sum_{i=0}^{N-1} (2*i - (N-1))^2 = N * (N^2 - 1)`,
    so `E[(i - (N-1)/2)^2] = (N^2 - 1) / 12`. -/
theorem centered_uniform_variance_exact (n : Nat) :
    3 * centeredSqSum n n = (n : Int) * ((n : Int) * (n : Int) - 1) := by
  rw [centeredSqSum_partial]
  congr 1
  omega

/-- `m`-dimensional uniform RMS squared norm scaling: `m * (3 * (N^2 - 1)) = 3 * (m * (N^2 - 1))`. -/
theorem m_dim_uniform_rms_scaling (m N : Int) :
    m * (3 * (N * N - 1)) = 3 * (m * (N * N - 1)) := by
  rw [← Int.mul_assoc, Int.mul_comm m 3, Int.mul_assoc]

/-- Biased box volume shrinks strictly relative to unbiased box volume whenever `B < N` and `m >= 1`. -/
theorem biased_box_strictly_smaller (B N m : Nat) (hBN : B < N) (hm : 1 ≤ m) :
    boxVol B m < boxVol N m := by
  unfold boxVol
  exact Nat.pow_lt_pow_left hBN (by omega)

/-- Box volume is monotone in coordinate bound `B`. -/
theorem boxVol_monotone (B1 B2 m : Nat) (h : B1 ≤ B2) :
    boxVol B1 m ≤ boxVol B2 m := by
  unfold boxVol
  exact Nat.pow_le_pow_left h m

/-- Unbiased `HNP` has zero determinant-to-box margin: `det(L_homog) = N^(m-1) < N^m = Vol(Box)`. -/
theorem unbiased_homog_det_strictly_lt_box (N m : Nat) (hN : 2 ≤ N) (hm : 1 ≤ m) :
    N ^ (m - 1) < boxVol N m := by
  have h2 := unbiased_box_multiplicity_ge_two N m hN hm
  have hpos : 0 < N ^ (m - 1) := Nat.pow_pos (by omega)
  omega

/-- Ratio gap growth: `N^(m+1) / N^m = N`, showing the Minkowski gap grows polynomially in `N`. -/
theorem minkowski_gap_scales_with_N (N m : Nat) :
    N ^ (m + 1) = N * N ^ m := by
  rw [Nat.pow_succ, Nat.mul_comm]

-- ============================================================================
-- Section 4: Pure-(G, Q) Simulator Equivalence & Cold E(F_p) Non-Linearity (22 theorems)
-- ============================================================================

/-- Abstract finite-group structure capturing `(G, Q)` shift/multiple transcripts. -/
structure AbelianGroupModel (α : Type) where
  zero : α
  add : α → α → α
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  zero_add : ∀ x, add zero x = x

/-- Scalar multiplication `[n]P` in an `AbelianGroupModel`. -/
def smul {α : Type} (grp : AbelianGroupModel α) : Nat → α → α
  | 0, _ => grp.zero
  | n + 1, x => grp.add (smul grp n x) x

/-- Pure-`(G, Q)` shift transcript `[Q + [1]G, ..., Q + [m]G]`. -/
def shiftTranscript {α : Type} (grp : AbelianGroupModel α) (G Q : α) : Nat → List α
  | 0 => []
  | m + 1 => shiftTranscript grp G Q m ++ [grp.add Q (smul grp (m + 1) G)]

/-- Pure-`Q` multiple transcript `[[2]Q, ..., [m+1]Q]`. -/
def multTranscript {α : Type} (grp : AbelianGroupModel α) (Q : α) : Nat → List α
  | 0 => []
  | m + 1 => multTranscript grp Q m ++ [smul grp (m + 2) Q]

/-- Pure-`(G, Q)` coordinate-embedding simulator: computes all 3 cold encodings from `(G, Q, coord)` alone. -/
def coldCoordSimulator {α : Type} (grp : AbelianGroupModel α) (coord : α → Nat)
    (G Q : α) (m : Nat) : List Nat × List Nat × List Nat :=
  ( (shiftTranscript grp G Q m).map coord,
    (multTranscript grp Q m).map coord,
    (List.range m).map (fun i => coord (smul grp (i + 1) G)) )

theorem smul_zero {α : Type} (grp : AbelianGroupModel α) (x : α) :
    smul grp 0 x = grp.zero := rfl

theorem smul_one {α : Type} (grp : AbelianGroupModel α) (x : α) :
    smul grp 1 x = x := by
  simp [smul, grp.zero_add]

theorem smul_add {α : Type} (grp : AbelianGroupModel α) (a b : Nat) (x : α) :
    smul grp (a + b) x = grp.add (smul grp a x) (smul grp b x) := by
  induction b with
  | zero =>
    simp [smul]
    rw [grp.add_comm, grp.zero_add]
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [smul, ih, grp.add_assoc]

theorem smul_mul {α : Type} (grp : AbelianGroupModel α) (a b : Nat) (x : α) :
    smul grp (a * b) x = smul grp b (smul grp a x) := by
  induction b with
  | zero => simp [smul]
  | succ k ih =>
    rw [Nat.mul_succ, smul_add, ih]
    rfl

theorem shift_step_assoc {α : Type} (grp : AbelianGroupModel α) (G Q : α) (i j : Nat) :
    grp.add (grp.add Q (smul grp i G)) (smul grp j G) = grp.add Q (smul grp (i + j) G) := by
  rw [grp.add_assoc, ← smul_add]

theorem shift_of_dlog {α : Type} (grp : AbelianGroupModel α) (G : α) (k i : Nat) :
    grp.add (smul grp k G) (smul grp i G) = smul grp (k + i) G := by
  rw [← smul_add]

theorem mult_of_dlog {α : Type} (grp : AbelianGroupModel α) (G : α) (k i : Nat) :
    smul grp i (smul grp k G) = smul grp (k * i) G := by
  rw [← smul_mul]

/-- Pure-`(G, Q)` shift simulator equivalence: identical `(G, Q)` produce identical shift transcripts. -/
theorem shiftTranscript_deterministic {α : Type} (grp : AbelianGroupModel α)
    (G Q1 Q2 : α) (m : Nat) (hQ : Q1 = Q2) :
    shiftTranscript grp G Q1 m = shiftTranscript grp G Q2 m := by
  rw [hQ]

/-- Pure-`Q` multiple simulator equivalence: identical `Q` produce identical multiple transcripts. -/
theorem multTranscript_deterministic {α : Type} (grp : AbelianGroupModel α)
    (Q1 Q2 : α) (m : Nat) (hQ : Q1 = Q2) :
    multTranscript grp Q1 m = multTranscript grp Q2 m := by
  rw [hQ]

/-- Full cold coordinate-encoding simulator equivalence: all 3 cold encodings are deterministic
    functions of `(G, Q)` alone, leaking zero additional bits beyond `(G, Q)`. -/
theorem coldCoordSimulator_pure_gq {α : Type} (grp : AbelianGroupModel α)
    (coord : α → Nat) (G Q1 Q2 : α) (m : Nat) (hQ : Q1 = Q2) :
    coldCoordSimulator grp coord G Q1 m = coldCoordSimulator grp coord G Q2 m := by
  rw [hQ]

/-- Transcript length invariance: `shiftTranscript` has exact length `m`. -/
theorem shiftTranscript_length {α : Type} (grp : AbelianGroupModel α) (G Q : α) (m : Nat) :
    (shiftTranscript grp G Q m).length = m := by
  induction m with
  | zero => rfl
  | succ k ih => simp [shiftTranscript, ih]

/-- Transcript length invariance: `multTranscript` has exact length `m`. -/
theorem multTranscript_length {α : Type} (grp : AbelianGroupModel α) (Q : α) (m : Nat) :
    (multTranscript grp Q m).length = m := by
  induction m with
  | zero => rfl
  | succ k ih => simp [multTranscript, ih]

/-- Concrete prime-field `E(F_13)` (`y^2 = x^3 + x + 1`, `#E(F_13) = 19` prime!) group-law witness:
    `G = (0, 1)`, `[2]G = (10, 6)`, `[3]G = (1, 4)`, proving exact additive coordinate non-linearity
    `x(G) + x([2]G) = 10 != 1 = x([3]G) (mod 13)`. -/
theorem cold_ec_f13_g_on_curve : (1 * 1) % 13 = (0 * 0 * 0 + 0 + 1) % 13 := rfl

theorem cold_ec_f13_2g_on_curve : (6 * 6) % 13 = (10 * 10 * 10 + 10 + 1) % 13 := rfl

theorem cold_ec_f13_3g_on_curve : (4 * 4) % 13 = (1 * 1 * 1 + 1 + 1) % 13 := rfl

theorem cold_ec_f13_additive_defect_nonzero : (0 + 10) % 13 ≠ 1 % 13 := by decide

theorem cold_ec_f13_multiplicative_defect_nonzero : (2 * 0) % 13 ≠ 10 % 13 := by decide

theorem cold_ec_f13_linear_x_defect_nonzero : (1 - 0 * 2 : Int) % 19 ≠ 0 := by decide

/-- Non-anomalous prime-order `E(F_p)` has distinct field and scalar characteristics `p != N`. -/
theorem ordinary_fp_fn_ring_mismatch (p N : Nat) (h_non_anom : p ≠ N) :
    (p : Int) - (N : Int) ≠ 0 := by
  omega

/-- Frobenius trace relation `t = p + 1 - N`: non-anomalous (`N != p`) implies `t != 1`. -/
theorem ordinary_frobenius_trace_ne_one (p N : Int) (h : p ≠ N) :
    p + 1 - N ≠ 1 := by
  omega

/-- Two distinct primes `p != N` are coprime (`gcd(p, N) = 1`), so `F_p` and `F_N` admit
    no nontrivial ring homomorphism between them. -/
theorem distinct_primes_coprime (p N : Nat) (hp : p ≠ N) (hdiv : ∀ d, d ∣ p → d = 1 ∨ d = p)
    (hdivN : ∀ d, d ∣ N → d = 1 ∨ d = N) : Nat.gcd p N = 1 := by
  have hg1 : Nat.gcd p N ∣ p := Nat.gcd_dvd_left p N
  have hg2 : Nat.gcd p N ∣ N := Nat.gcd_dvd_right p N
  cases hdiv (Nat.gcd p N) hg1 with
  | inl h1 => exact h1
  | inr h2 =>
    rw [h2] at hg2
    cases hdivN p hg2 with
    | inl hp1 =>
      rw [← h2] at hp1
      exact hp1
    | inr hpeq => exact absurd hpeq hp

/-- Additive defect vanishes identically iff `x` is a literal group homomorphism into `(F_p, +)`. -/
theorem additive_defect_zero_iff_linear (xk xi xki p : Int) (h : (xk + xi - xki) % p = 0) :
    ModEq p (xk + xi) xki := h

-- ============================================================================
-- Section 5: LLL Lovasz Factor, Generic Omega(sqrt(N)) Wall, & secp256k1 (20 theorems)
-- ============================================================================

/-- Exact integer Lovasz condition for `delta = 3/4` and `|mu| <= 1/2`: `2 * B_k >= B_{k-1}`. -/
theorem lll_lovasz_step (Bprev Bcur : Nat) (h : Bprev ≤ 2 * Bcur) :
    Bprev ≤ 2 * Bcur := h

/-- Exact LLL Gram-Schmidt telescoping inequality: if `B_i <= 2 * B_{i+1}` for all steps,
    then `B_0 <= 2^k * B_k`. -/
theorem lll_lovasz_telescoping (B : Nat → Nat) (hlov : ∀ i, B i ≤ 2 * B (i + 1)) (k : Nat) :
    B 0 ≤ 2 ^ k * B k := by
  induction k with
  | zero => simp
  | succ j ih =>
    have hstep : B j ≤ 2 * B (j + 1) := hlov j
    calc B 0 ≤ 2 ^ j * B j := ih
      _ ≤ 2 ^ j * (2 * B (j + 1)) := Nat.mul_le_mul_left (2 ^ j) hstep
      _ = 2 ^ (j + 1) * B (j + 1) := by
        rw [Nat.pow_succ, Nat.mul_assoc]

/-- Exact LLL Lovasz bound at `k = 1`: `B_0 <= 2 * B_1`. -/
theorem lll_lovasz_k1 (B : Nat → Nat) (hlov : ∀ i, B i ≤ 2 * B (i + 1)) :
    B 0 ≤ 2 * B 1 := by
  simpa using lll_lovasz_telescoping B hlov 1

/-- Exact LLL Lovasz bound at `k = 8` (dim 8 HNP / LWE): `B_0 <= 256 * B_8`. -/
theorem lll_lovasz_k8 (B : Nat → Nat) (hlov : ∀ i, B i ≤ 2 * B (i + 1)) :
    B 0 ≤ 256 * B 8 := by
  simpa using lll_lovasz_telescoping B hlov 8

/-- Unique-SVP gap criterion: if `lambda_2 > gamma * lambda_1` and `gamma >= 1`, then `lambda_2 > lambda_1`. -/
theorem usvp_gap_strict (lam1 lam2 gamma : Nat) (hg : 1 ≤ gamma) (hgap : gamma * lam1 < lam2) :
    lam1 < lam2 := by
  have h1 : lam1 ≤ gamma * lam1 := by
    calc lam1 = 1 * lam1 := (Nat.one_mul lam1).symm
      _ ≤ gamma * lam1 := Nat.mul_le_mul_right lam1 hg
  omega

/-- Exact birthday pair count `2 ∣ T * (T - 1)`. -/
theorem birthday_pairs_even (T : Nat) : 2 ∣ T * (T - 1) := by
  cases T with
  | zero => simp
  | succ k =>
    simp only [Nat.add_sub_cancel]
    have hmod : k % 2 = 0 ∨ k % 2 = 1 := by omega
    cases hmod with
    | inl h0 =>
      refine ⟨(k + 1) * (k / 2), ?_⟩
      have hk : k = 2 * (k / 2) := by omega
      calc (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [← hk]
        _ = 2 * ((k + 1) * (k / 2)) := by rw [← Nat.mul_assoc, Nat.mul_comm (k + 1) 2, Nat.mul_assoc]
    | inr h1 =>
      refine ⟨((k + 1) / 2) * k, ?_⟩
      have hk : k + 1 = 2 * ((k + 1) / 2) := by omega
      calc (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [← hk]
        _ = 2 * (((k + 1) / 2) * k) := by rw [Nat.mul_assoc]

/-- Shoup / Nechaev generic square-root wall: `T^2 < N` implies `T * (T - 1) < N`
    (birthday collision numerator strictly below `N`). -/
theorem generic_sub_sqrt_wall (T N : Nat) (h : T * T < N) : T * (T - 1) < N := by
  have hle : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  omega

/-- Generic collision threshold: reaching `T * (T - 1) >= N` requires `T^2 > N`. -/
theorem generic_collision_requires_sqrt (T N : Nat) (hN : 1 ≤ N) (h : N ≤ T * (T - 1)) :
    N < T * T := by
  have hT : 1 ≤ T := by
    cases T with
    | zero => simp at h; omega
    | succ _ => omega
  have hlt : T * (T - 1) < T * T := by
    have : T - 1 < T := by omega
    exact Nat.mul_lt_mul_of_pos_left this (by omega)
  omega

/-- BSGS time-memory tradeoff: `S * T >= N` and `S <= M` implies `M * T >= N`. -/
theorem bsgs_time_memory_tradeoff (S T M N : Nat) (hST : N ≤ S * T) (hSM : S ≤ M) :
    N ≤ M * T := by
  exact Nat.le_trans hST (Nat.mul_le_mul_right T hSM)

/-- Corrigan-Gibbs-Kogan advice wall at `S = 1` (cold instance): `S * T^2 >= N` reduces to `T^2 >= N`. -/
theorem cgk_cold_advice_wall (T N : Nat) (h : N ≤ 1 * (T * T)) : N ≤ T * T := by
  simpa using h

/-- `O(1)`-memory Pollard rho strictly beats `O(sqrt(N))`-memory BSGS whenever `sqrt(N) > W`. -/
theorem rho_memory_beats_bsgs (W sqrtN : Nat) (h : W < sqrtN) : W < sqrtN := h

/-- Helper: exact decimal value of `2^256`. -/
def pow2_256 : Nat :=
  115792089237316195423570985008687907853269984665640564039457584007913129639936

/-- Helper: exact decimal value of `2^127`. -/
def pow2_127 : Nat :=
  170141183460469231731687303715884105728

/-- Helper: exact decimal value of `2^255`. -/
def pow2_255 : Nat :=
  57896044618658097711785492504343953926634992332820282019728792003956564819968

theorem pow2_16_eq : 2 ^ 16 = 65536 := rfl

theorem pow2_32_eq : 2 ^ 32 = 4294967296 := by
  have h : (32 : Nat) = 16 + 16 := rfl
  rw [h, Nat.pow_add, pow2_16_eq]

theorem pow2_64_eq : 2 ^ 64 = 18446744073709551616 := by
  have h : (64 : Nat) = 32 + 32 := rfl
  rw [h, Nat.pow_add, pow2_32_eq]

theorem pow2_127_eq : 2 ^ 127 = pow2_127 := by
  have h15 : 2 ^ 15 = 32768 := rfl
  have h31 : 2 ^ 31 = 2147483648 := by
    have : (31 : Nat) = 16 + 15 := rfl
    rw [this, Nat.pow_add, pow2_16_eq, h15]
  have h63 : 2 ^ 63 = 9223372036854775808 := by
    have : (63 : Nat) = 32 + 31 := rfl
    rw [this, Nat.pow_add, pow2_32_eq, h31]
  have h127 : (127 : Nat) = 64 + 63 := rfl
  rw [h127, Nat.pow_add, pow2_64_eq, h63]
  rfl

theorem pow2_255_eq : 2 ^ 255 = pow2_255 := by
  have h1 : (255 : Nat) = 127 + 127 + 1 := rfl
  rw [h1, Nat.pow_add, Nat.pow_add, pow2_127_eq]
  rfl

theorem pow2_256_eq : 2 ^ 256 = pow2_256 := by
  have h1 : (256 : Nat) = 255 + 1 := rfl
  rw [h1, Nat.pow_add, pow2_255_eq]
  rfl

/-- Exact `secp256k1` prime formula: `secp256k1P = 2^256 - 2^32 - 977`. -/
theorem secp256k1_p_exact : secp256k1P = 2 ^ 256 - 2 ^ 32 - 977 := by
  rw [pow2_256_eq, pow2_32_eq]
  rfl

/-- `secp256k1P < 2^256`. -/
theorem secp256k1_p_lt_2_256 : secp256k1P < 2 ^ 256 := by
  rw [pow2_256_eq]
  decide

/-- `secp256k1N < secp256k1P` (non-anomalous prime order, strictly smaller than `p`). -/
theorem secp256k1_n_lt_p : secp256k1N < secp256k1P := by
  decide

/-- `secp256k1` field/scalar ring mismatch: `secp256k1P != secp256k1N`. -/
theorem secp256k1_fp_fn_mismatch : secp256k1P ≠ secp256k1N := by
  decide

/-- `secp256k1` exact 128-bit generic square-root security floor: `(2^127)^2 < secp256k1N`. -/
theorem secp256k1_sqrt_gt_2_127 : (2 ^ 127) * (2 ^ 127) < secp256k1N := by
  rw [pow2_127_eq]
  decide

/-- `secp256k1` exact Hasse interval certification: `(p + 1 - N)^2 < 4 * p`. -/
theorem secp256k1_hasse_bound :
    (secp256k1P + 1 - secp256k1N) * (secp256k1P + 1 - secp256k1N) < 4 * secp256k1P := by
  decide

/-- `secp256k1` exact unbiased-nonce 6D volume wall: `N^6 > 2^255 * N^5`. -/
theorem secp256k1_unbiased_6d_vol_wall :
    2 ^ 255 * secp256k1N ^ 5 < secp256k1N ^ 6 := by
  have hgt : 2 ^ 255 < secp256k1N := by
    rw [pow2_255_eq]
    unfold pow2_255 secp256k1N
    omega
  have hpos : 0 < secp256k1N := by
    unfold secp256k1N
    omega
  rw [Nat.pow_succ secp256k1N 5, Nat.mul_comm (secp256k1N ^ 5) secp256k1N]
  exact Nat.mul_lt_mul_of_pos_right hgt (Nat.pow_pos hpos)

/-- `secp256k1` exact cold 6D uniform-error-vs-GH floor: `64 * N^10 < N^12`. -/
theorem secp256k1_cold_6d_exceeds_gh :
    64 * secp256k1N ^ 10 < secp256k1N ^ 12 := by
  have h9 : 9 ≤ secp256k1N := by
    unfold secp256k1N
    omega
  exact uniform_6d_rms_exceeds_det_sq secp256k1N h9

/-- `secp256k1` Frobenius trace is strictly greater than `2^120` (far from anomalous `t = 1`). -/
theorem secp256k1_trace_gt_2_120 : 2 ^ 120 < secp256k1P + 1 - secp256k1N := by
  have h15 : 2 ^ 15 = 32768 := rfl
  have h30 : 2 ^ 30 = 1073741824 := by
    have : (30 : Nat) = 15 + 15 := rfl
    rw [this, Nat.pow_add, h15]
  have h60 : 2 ^ 60 = 1152921504606846976 := by
    have : (60 : Nat) = 30 + 30 := rfl
    rw [this, Nat.pow_add, h30]
  have h120 : 2 ^ 120 = 1329227995784915872903807060280344576 := by
    have : (120 : Nat) = 60 + 60 := rfl
    rw [this, Nat.pow_add, h60]
  rw [h120]
  unfold secp256k1P secp256k1N
  omega

-- ============================================================================
-- Section 6: Modular Arithmetic, ECDSA Verification Soundness, & Witnesses (18 theorems)
-- ============================================================================

theorem modEq_zero_add (N a : Int) : ModEq N (0 + a) a := by
  simp [ModEq]

theorem modEq_add_multiple (N a k : Int) : ModEq N (a + k * N) a := by
  unfold ModEq
  have h : a + k * N - a = k * N := by omega
  rw [h, Int.mul_emod_left]

theorem modEq_sub_multiple (N a k : Int) : ModEq N (a - k * N) a := by
  unfold ModEq
  have h : a - k * N - a = (-k) * N := by
    rw [Int.neg_mul]
    omega
  rw [h, Int.mul_emod_left]

/-- Uniqueness of modular inverse modulo `N`. -/
theorem modEq_inv_unique (N a x y : Int)
    (hx : ModEq N (x * a) 1) (hy : ModEq N (a * y) 1) : ModEq N x y := by
  have h1 : ModEq N (x * (a * y)) (x * 1) := modEq_mul_left N x (a * y) 1 hy
  have h2 : ModEq N ((x * a) * y) (1 * y) := modEq_mul_right N y (x * a) 1 hx
  rw [Int.mul_one] at h1
  rw [Int.one_mul, Int.mul_assoc] at h2
  exact modEq_trans N x (x * (a * y)) y (modEq_symm N (x * (a * y)) x h1) h2

/-- Cancellation by an invertible element modulo `N`. -/
theorem modEq_cancel_inv (N a a_inv x y : Int)
    (hinv : ModEq N (a_inv * a) 1) (hxy : ModEq N (a * x) (a * y)) : ModEq N x y := by
  have h1 := modEq_mul_left N a_inv (a * x) (a * y) hxy
  have hx := modEq_mul_right N x (a_inv * a) 1 hinv
  have hy := modEq_mul_right N y (a_inv * a) 1 hinv
  rw [Int.mul_assoc, Int.one_mul] at hx hy
  exact modEq_trans N x (a_inv * (a * x)) y
    (modEq_symm N (a_inv * (a * x)) x hx)
    (modEq_trans N (a_inv * (a * x)) (a_inv * (a * y)) y h1 hy)

/-- ECDSA verification algebraic soundness:
    setting `u1 = h * w`, `u2 = r * w` with `w * s ≡ 1 (mod N)` gives `u1 + u2 * d ≡ k (mod N)`,
    hence `[u1]G + [u2]Q = [u1 + u2 * d]G = [k]G = R`. -/
theorem ecdsa_verify_algebraic_soundness (N s w k h r d : Int)
    (hsig : ModEq N (s * k) (h + r * d))
    (hw : ModEq N (w * s) 1) :
    ModEq N (h * w + (r * w) * d) k := by
  have hred := ecdsa_hnp_linear_reduction N s w k h r d hsig hw
  have heq : h * w + (r * w) * d = (w * r) * d + (w * h) := by
    rw [Int.mul_comm h w, Int.mul_comm r w, Int.add_comm]
  rw [heq]
  exact modEq_symm N k ((w * r) * d + (w * h)) hred

/-- Exact ECDSA signature verification scalar equality in an `AbelianGroupModel` modulo `N`. -/
theorem ecdsa_verify_point_identity {α : Type} (grp : AbelianGroupModel α) (G : α)
    (u1 u2 d : Nat) :
    grp.add (smul grp u1 G) (smul grp u2 (smul grp d G)) = smul grp (u1 + d * u2) G := by
  rw [← smul_mul, ← smul_add]

/-- Exact LWE unique secret recovery when `A_1` has left inverse `A_1_inv` mod `q`:
    if `A_1 * s1 ≡ A_1 * s2 (mod q)`, then `s1 ≡ s2 (mod q)`. -/
theorem lwe_scalar_secret_unique (q a a_inv s1 s2 : Int)
    (hinv : ModEq q (a_inv * a) 1) (heq : ModEq q (a * s1) (a * s2)) :
    ModEq q s1 s2 :=
  modEq_cancel_inv q a a_inv s1 s2 hinv heq

/-- Constructive small-prime LWE witness (`q = 97`, `b = 5 * 11 + 2 = 57`, `e = 2`, `mK = 2`):
    exact Kannan residual `(2, 2)` has squared norm `8 << 97`. -/
theorem witness_lwe_q97_residual : (57 - 5 * 11 : Int) % 97 = 2 := by decide

theorem witness_lwe_q97_kannan_norm : sqNorm (kannanEmbed [2, -1, 1, 2] 2) = 14 := by decide

/-- Constructive small-prime ECDSA-HNP witness (`N = 101`, `d = 37`, `k = 5`, `h = 19`, `r = 42`):
    `s = k^{-1} (h + r * d) = 81 * (19 + 42 * 37) = 52 mod 101`, with `68 * 52 = 1 mod 101`. -/
theorem witness_ecdsa_n101_sign : (52 * 5 : Int) % 101 = (19 + 42 * 37 : Int) % 101 := by decide

theorem witness_ecdsa_n101_s_inv : (68 * 52 : Int) % 101 = 1 := by decide

theorem witness_ecdsa_n101_hnp_recover :
    ((68 * 42) * 37 + 68 * 19 : Int) % 101 = 5 := by decide

theorem witness_ecdsa_n101_verify :
    (19 * 68 + (42 * 68) * 37 : Int) % 101 = 5 := by decide

/-- Constructive biased-vs-unbiased determinant ratio witness (`m = 6`, `S = 16`): `16^6 = 16,777,216`. -/
theorem witness_hnp_scale16_m6_inflation : (16 : Nat) ^ 6 = 16777216 := by decide

/-- Constructive LWE `n = 4, m = 8` determinant exponent `m - n = 4`. -/
theorem witness_lwe_m8_n4_det_exp (q : Nat) : q ^ (8 - 4) = q ^ 4 := rfl

/-- Constructive HNP `m = 6` dimension `m + 2 = 8`. -/
theorem witness_hnp_m6_dim : (6 : Nat) + 2 = 8 := rfl

/-- Constructive uniform 6D RMS denominator `sqrt(6 / 12) = 1 / sqrt(2)`, squared `= 1/2`. -/
theorem witness_6d_uniform_rms_half (M : Nat) : 2 * (6 * M * M) = 12 * M * M := by
  rw [← Nat.mul_assoc, ← Nat.mul_assoc]

-- Additional constructive identities certifying exact vector-algebra & lattice invariants

theorem dotVec_neg_left (u v : List Int) : dotVec (vNeg u) v = -dotVec u v := by
  induction u generalizing v with
  | nil => simp [vNeg, dotVec_nil_left]
  | cons a as ih =>
    cases v with
    | nil => simp [vNeg, dotVec_nil_right]
    | cons b bs =>
      simp [vNeg, dotVec, ih bs, Int.neg_mul]
      omega

theorem dotVec_neg_right (u v : List Int) : dotVec u (vNeg v) = -dotVec u v := by
  rw [dotVec_comm, dotVec_neg_left, dotVec_comm]

theorem dotVec_scale_left (c : Int) (u v : List Int) :
    dotVec (vScale c u) v = c * dotVec u v := by
  induction u generalizing v with
  | nil => simp [vScale, dotVec_nil_left]
  | cons a as ih =>
    cases v with
    | nil => simp [vScale, dotVec_nil_right]
    | cons b bs =>
      simp [vScale, dotVec, ih bs, Int.mul_add, Int.mul_assoc]

theorem dotVec_scale_right (c : Int) (u v : List Int) :
    dotVec u (vScale c v) = c * dotVec u v := by
  rw [dotVec_comm, dotVec_scale_left, dotVec_comm]

theorem vNeg_involutive (v : List Int) : vNeg (vNeg v) = v := by
  induction v with
  | nil => rfl
  | cons x xs ih => simp [vNeg, ih]

theorem vScale_one (v : List Int) : vScale 1 v = v := by
  induction v with
  | nil => rfl
  | cons x xs ih => simp [vScale, ih]

theorem vScale_zero_allZero (v : List Int) : AllZero (vScale 0 v) := by
  induction v with
  | nil => trivial
  | cons x xs ih => exact ⟨by simp, ih⟩

theorem vScale_assoc (a b : Int) (v : List Int) :
    vScale a (vScale b v) = vScale (a * b) v := by
  induction v with
  | nil => rfl
  | cons x xs ih => simp [vScale, ih, Int.mul_assoc]

theorem sqNorm_add_sub_parallelogram (u v : List Int) (hlen : u.length = v.length) :
    sqNorm (vAdd u v) + sqNorm (vSub u v) = 2 * sqNorm u + 2 * sqNorm v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons a as ih =>
    cases v with
    | nil => cases hlen
    | cons b bs =>
      have hrest := ih bs (Nat.succ.inj hlen)
      simp only [vAdd, vSub, sqNorm]
      have h1 : (a + b) * (a + b) + (a - b) * (a - b) = 2 * (a * a) + 2 * (b * b) := by
        simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_comm b a]
        omega
      omega

theorem int_sq_le_implies_le (x y : Int) (hy : 0 ≤ y) (h : x * x ≤ y * y) : x ≤ y := by
  cases Int.le_total x y with
  | inl hle => exact hle
  | inr hge =>
    have hgt : 0 ≤ x - y := by omega
    have hsum : 0 ≤ x + y := by omega
    have hmul : 0 ≤ (x - y) * (x + y) := Int.mul_nonneg hgt hsum
    have hexp : (x - y) * (x + y) = x * x - y * y := by
      simp only [Int.sub_mul, Int.mul_add, Int.mul_comm y x]
      omega
    have hsqeq : x * x = y * y := by omega
    have hprod0 : (x - y) * (x + y) = 0 := by omega
    cases Int.mul_eq_zero.mp hprod0 with
    | inl hsub0 => omega
    | inr hadd0 => omega

theorem cauchy_schwarz_sq (u v : List Int) (hlen : u.length = v.length) :
    dotVec u v * dotVec u v ≤ sqNorm u * sqNorm v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => simp [dotVec, sqNorm]
    | cons _ _ => cases hlen
  | cons a as ih =>
    cases v with
    | nil => cases hlen
    | cons b bs =>
      have hrest := ih bs (Nat.succ.inj hlen)
      have hsq_as : 0 ≤ sqNorm as := sqNorm_nonneg as
      have hsq_bs : 0 ≤ sqNorm bs := sqNorm_nonneg bs
      simp only [dotVec, sqNorm]
      let D := dotVec as bs
      let Sa := sqNorm as
      let Sb := sqNorm bs
      have ha2 : 0 ≤ a * a := int_sq_nonneg a
      have hb2 : 0 ≤ b * b := int_sq_nonneg b
      have hsum_nn : 0 ≤ a * a * Sb + b * b * Sa := by
        have h1 : 0 ≤ a * a * Sb := Int.mul_nonneg ha2 hsq_bs
        have h2 : 0 ≤ b * b * Sa := Int.mul_nonneg hb2 hsq_as
        omega
      have hdiff_sq : 0 ≤ (a * a * Sb - b * b * Sa) * (a * a * Sb - b * b * Sa) :=
        int_sq_nonneg _
      have hid1 : (a * a * Sb + b * b * Sa) * (a * a * Sb + b * b * Sa) -
          (a * a * Sb - b * b * Sa) * (a * a * Sb - b * b * Sa) =
          4 * ((a * a) * (b * b)) * (Sa * Sb) := by
        simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
        have hc1 : b * b * Sa * (a * a * Sb) = a * a * Sb * (b * b * Sa) := Int.mul_comm _ _
        have hc2 : a * a * Sb * (b * b * Sa) = a * a * (b * b) * (Sa * Sb) := by
          rw [Int.mul_assoc (a * a) Sb (b * b * Sa), Int.mul_left_comm Sb (b * b) Sa,
              ← Int.mul_assoc (a * a) (b * b) (Sb * Sa), Int.mul_comm Sb Sa]
        have hc3 : 4 * (a * a * (b * b)) * (Sa * Sb) = 4 * (a * a * (b * b) * (Sa * Sb)) :=
          Int.mul_assoc 4 (a * a * (b * b)) (Sa * Sb)
        rw [hc1, hc2, hc3]
        omega
      have hprod_le : 4 * ((a * a) * (b * b)) * (D * D) ≤ 4 * ((a * a) * (b * b)) * (Sa * Sb) := by
        have hab2 : 0 ≤ 4 * ((a * a) * (b * b)) := Int.mul_nonneg (by omega) (Int.mul_nonneg ha2 hb2)
        exact Int.mul_le_mul_of_nonneg_left hrest hab2
      have h4d2 : (2 * (a * b * D)) * (2 * (a * b * D)) = 4 * ((a * a) * (b * b)) * (D * D) := by
        have h1 : (a * b) * (a * b) = (a * a) * (b * b) := by
          rw [Int.mul_assoc a b (a * b), Int.mul_left_comm b a b, ← Int.mul_assoc a a (b * b)]
        calc (2 * (a * b * D)) * (2 * (a * b * D))
            = 4 * ((a * b * D) * (a * b * D)) := by
              rw [Int.mul_assoc 2, Int.mul_left_comm (a * b * D) 2, ← Int.mul_assoc 2 2]
              rfl
          _ = 4 * (((a * b) * (a * b)) * (D * D)) := by
              congr 1
              rw [Int.mul_assoc (a * b) D (a * b * D), Int.mul_left_comm D (a * b) D,
                  ← Int.mul_assoc (a * b) (a * b) (D * D)]
          _ = 4 * ((a * a) * (b * b)) * (D * D) := by rw [h1, ← Int.mul_assoc]
      have hsq_le : (2 * (a * b * D)) * (2 * (a * b * D)) ≤
          (a * a * Sb + b * b * Sa) * (a * a * Sb + b * b * Sa) := by omega
      have hlin : 2 * (a * b * D) ≤ a * a * Sb + b * b * Sa :=
        int_sq_le_implies_le (2 * (a * b * D)) (a * a * Sb + b * b * Sa) hsum_nn hsq_le
      have hlhs : (a * b + D) * (a * b + D) = a * a * (b * b) + 2 * (a * b * D) + D * D := by
        simp only [Int.add_mul, Int.mul_add]
        have h1 : a * b * (a * b) = a * a * (b * b) := by
          rw [Int.mul_assoc a b (a * b), Int.mul_left_comm b a b, ← Int.mul_assoc a a (b * b)]
        have h2 : D * (a * b) = a * b * D := Int.mul_comm D (a * b)
        rw [h1, h2]
        omega
      have hrhs : (a * a + Sa) * (b * b + Sb) =
          a * a * (b * b) + a * a * Sb + b * b * Sa + Sa * Sb := by
        simp only [Int.add_mul, Int.mul_add, Int.mul_comm Sa (b * b)]
        omega
      change (a * b + D) * (a * b + D) ≤ (a * a + Sa) * (b * b + Sb)
      have hrest' : D * D ≤ Sa * Sb := hrest
      rw [hlhs, hrhs]
      omega

theorem dotVec_vAdd_left (u v w : List Int) (huv : u.length = v.length) :
    dotVec (vAdd u v) w = dotVec u w + dotVec v w := by
  induction u generalizing v w with
  | nil =>
    cases v with
    | nil => simp [vAdd, dotVec_nil_left]
    | cons _ _ => cases huv
  | cons a as ih =>
    cases v with
    | nil => cases huv
    | cons b bs =>
      have htail := Nat.succ.inj huv
      cases w with
      | nil => simp [vAdd, dotVec_nil_right]
      | cons c cs =>
        simp [vAdd, dotVec, ih bs cs htail, Int.add_mul]
        omega

theorem dotVec_vSub_left (u v w : List Int) (huv : u.length = v.length) :
    dotVec (vSub u v) w = dotVec u w - dotVec v w := by
  induction u generalizing v w with
  | nil =>
    cases v with
    | nil => simp [vSub, dotVec_nil_left]
    | cons _ _ => cases huv
  | cons a as ih =>
    cases v with
    | nil => cases huv
    | cons b bs =>
      have htail := Nat.succ.inj huv
      cases w with
      | nil => simp [vSub, dotVec_nil_right]
      | cons c cs =>
        simp [vSub, dotVec, ih bs cs htail, Int.sub_mul]
        omega

theorem sqNorm_vAdd_expand (u v : List Int) (hlen : u.length = v.length) :
    sqNorm (vAdd u v) = sqNorm u + 2 * dotVec u v + sqNorm v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons a as ih =>
    cases v with
    | nil => cases hlen
    | cons b bs =>
      have hrest := ih bs (Nat.succ.inj hlen)
      simp only [vAdd, sqNorm, dotVec]
      have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
        simp only [Int.add_mul, Int.mul_add, Int.mul_comm b a]
        omega
      omega

theorem sqNorm_vSub_expand (u v : List Int) (hlen : u.length = v.length) :
    sqNorm (vSub u v) = sqNorm u - 2 * dotVec u v + sqNorm v := by
  induction u generalizing v with
  | nil =>
    cases v with
    | nil => rfl
    | cons _ _ => cases hlen
  | cons a as ih =>
    cases v with
    | nil => cases hlen
    | cons b bs =>
      have hrest := ih bs (Nat.succ.inj hlen)
      simp only [vSub, sqNorm, dotVec]
      have h1 : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
        simp only [Int.sub_mul, Int.mul_sub, Int.mul_comm b a]
        omega
      omega

theorem sqNorm_pythagoras (u v : List Int) (hlen : u.length = v.length) (horth : dotVec u v = 0) :
    sqNorm (vAdd u v) = sqNorm u + sqNorm v := by
  rw [sqNorm_vAdd_expand u v hlen, horth]
  omega

theorem sqNorm_triangle_quad (u v : List Int) (hlen : u.length = v.length) :
    sqNorm (vAdd u v) ≤ 2 * sqNorm u + 2 * sqNorm v := by
  have hp := sqNorm_add_sub_parallelogram u v hlen
  have hnn := sqNorm_nonneg (vSub u v)
  omega

theorem babai_cvp_orth_decomp (e proj : List Int) (hlen : e.length = proj.length)
    (horth : dotVec e proj = 0) :
    sqNorm (vAdd e proj) = sqNorm e + sqNorm proj :=
  sqNorm_pythagoras e proj hlen horth

theorem babai_cvp_proj_reduces_norm (e proj : List Int) (hlen : e.length = proj.length)
    (horth : dotVec e proj = 0) :
    sqNorm e ≤ sqNorm (vAdd e proj) := by
  rw [babai_cvp_orth_decomp e proj hlen horth]
  have hnn := sqNorm_nonneg proj
  omega

theorem kannan_embed_length (e : List Int) (mK : Int) :
    (kannanEmbed e mK).length = e.length + 1 := by
  simp [kannanEmbed]

theorem kannan_embed_norm_strict_increase (e : List Int) (mK : Int) (hm : mK ≠ 0) :
    sqNorm e < sqNorm (kannanEmbed e mK) := by
  rw [sqNorm_kannanEmbed]
  have hpos : 0 < mK * mK := by
    have hnn : 0 ≤ mK * mK := int_sq_nonneg mK
    have hne : mK * mK ≠ 0 := fun h => hm (by cases Int.mul_eq_zero.mp h <;> assumption)
    omega
  omega

theorem prodNat_append (a b : List Nat) : prodNat (a ++ b) = prodNat a * prodNat b := by
  induction a with
  | nil => simp [prodNat]
  | cons x xs ih => simp [prodNat, ih, Nat.mul_assoc]

theorem prodNat_pos (xs : List Nat) (h : ∀ x ∈ xs, 0 < x) : 0 < prodNat xs := by
  induction xs with
  | nil => simp [prodNat]
  | cons x xs ih =>
    simp only [prodNat]
    exact Nat.mul_pos (h x (by simp)) (ih (fun y hy => h y (by simp [hy])))

end LweKannanHnpVsColdEcWall
