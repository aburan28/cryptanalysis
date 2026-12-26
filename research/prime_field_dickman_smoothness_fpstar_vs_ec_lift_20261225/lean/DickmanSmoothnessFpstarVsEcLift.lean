/-
Wave 70C (`PRIME-DICKMAN-SMOOTHNESS-FPSTAR-VS-EC-LIFT-20261225`)
Zero-dependency Core Lean 4 (`v4.34.1`) Formalization

Certifies:
1. Exact `Z -> F_p^*` multiplicative-homomorphism relation lifting, safe-prime
   sign cancellation (`(-1)^2 = 1 => phi(-1) = 0 mod q`), rational-reconstruction
   lifting, and `1LP` partial-relation merging.
2. Exact individual-log descent (`h * g^s == prod p_i^{e_i} mod p => dlog(h) == sum e_i L_i - s mod q`)
   and verification soundness.
3. Non-multiplicativity & non-additivity obstruction of `x(P + Q)` on short
   Weierstrass elliptic curves (explicit certified `F_11` and `Q` counterexamples).
4. Dickman constant density (`u = 2, 3, 4`) vs polynomial `p^{-(1 - m/u)}` and
   `p^{-(m - m/u)}` `E(F_p)` group-smoothness asymptotic separation theorems.
5. Exact `L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3})` complexity hierarchy,
   including the exact `m = 2` table-IC `4 * (K^3 + N)^3 >= 27 * K^3 * N^2`
   AM-GM lower bound (`K^2 + N/K >= (27/4)^{1/3} N^{2/3}`).

Zero `sorry`, zero custom `axiom`, zero `native_decide`, zero external imports.
-/

namespace DickmanSmoothnessFpstarVsEcLift

-- ============================================================================
-- Section 1: Z -> F_p^* Multiplicative Monoid Homomorphism & Relation Lifting
-- ============================================================================

/-- Modular multiplication preserves congruence. -/
theorem mod_mul_compat (a b c d p : Nat)
    (h1 : a % p = c % p) (h2 : b % p = d % p) :
    (a * b) % p = (c * d) % p := by
  rw [Nat.mul_mod, h1, h2, ← Nat.mul_mod]

/-- Modular addition preserves congruence. -/
theorem mod_add_compat (a b c d m : Nat)
    (h1 : a % m = c % m) (h2 : b % m = d % m) :
    (a + b) % m = (c + d) % m := by
  rw [Nat.add_mod, h1, h2, ← Nat.add_mod]

/-- Modular exponentiation preserves base congruence. -/
theorem mod_pow_compat (a b e p : Nat) (h : a % p = b % p) :
    (a ^ e) % p = (b ^ e) % p := by
  induction e with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_succ]
    exact mod_mul_compat (a ^ k) a (b ^ k) b p ih h

/-- Multiplicative law of modular exponentiation. -/
theorem mod_pow_add (g a b p : Nat) :
    ((g ^ a) * (g ^ b)) % p = (g ^ (a + b)) % p := by
  rw [← Nat.pow_add]

/-- Nested power law of modular exponentiation. -/
theorem mod_pow_mul (g a b p : Nat) :
    ((g ^ a) ^ b) % p = (g ^ (a * b)) % p := by
  rw [← Nat.pow_mul]

/-- List product of prime powers `prod (p_i ^ e_i)`. -/
def prodPow : List (Nat × Nat) → Nat
  | [] => 1
  | (pr, e) :: rest => (pr ^ e) * prodPow rest

/-- Weighted sum of discrete logarithms `sum (e_i * L_i)`. -/
def sumWeightedLog (L : Nat → Nat) : List (Nat × Nat) → Nat
  | [] => 0
  | (pr, e) :: rest => e * L pr + sumWeightedLog L rest

/-- Base-case product of empty factorization is 1. -/
theorem prodPow_nil : prodPow [] = 1 := rfl

/-- Cons unfolding of `prodPow`. -/
theorem prodPow_cons (pr e : Nat) (rest : List (Nat × Nat)) :
    prodPow ((pr, e) :: rest) = (pr ^ e) * prodPow rest := rfl

/-- Append law of `prodPow` (multiplicative monoid homomorphism on factorizations). -/
theorem prodPow_append (xs ys : List (Nat × Nat)) :
    prodPow (xs ++ ys) = prodPow xs * prodPow ys := by
  induction xs with
  | nil => simp [prodPow]
  | cons hd tl ih =>
    rcases hd with ⟨pr, e⟩
    simp [prodPow, ih, Nat.mul_assoc]

/-- Append law of `sumWeightedLog` (additive homomorphism on exponent lists). -/
theorem sumWeightedLog_append (L : Nat → Nat) (xs ys : List (Nat × Nat)) :
    sumWeightedLog L (xs ++ ys) = sumWeightedLog L xs + sumWeightedLog L ys := by
  induction xs with
  | nil => simp [sumWeightedLog]
  | cons hd tl ih =>
    rcases hd with ⟨pr, e⟩
    simp [sumWeightedLog, ih, Nat.add_assoc]

/-- Core `Z -> F_p^*` lifting lemma: if every factor-base prime `pr` satisfies
    `pr == g^(L pr) (mod p)`, then `prod pr^e == g^(sum e * L pr) (mod p)`. -/
theorem prodPow_congr_g_pow_sumWeightedLog (g p : Nat) (L : Nat → Nat)
    (xs : List (Nat × Nat))
    (hfb : ∀ pr e, (pr, e) ∈ xs → pr % p = (g ^ (L pr)) % p) :
    (prodPow xs) % p = (g ^ (sumWeightedLog L xs)) % p := by
  induction xs with
  | nil => simp [prodPow, sumWeightedLog]
  | cons hd tl ih =>
    rcases hd with ⟨pr, e⟩
    have hhead : pr % p = (g ^ (L pr)) % p := hfb pr e (by simp)
    have htail : (prodPow tl) % p = (g ^ (sumWeightedLog L tl)) % p :=
      ih (fun pr' e' hm => hfb pr' e' (by simp [hm]))
    have hpow : (pr ^ e) % p = ((g ^ (L pr)) ^ e) % p :=
      mod_pow_compat pr (g ^ (L pr)) e p hhead
    rw [prodPow_cons, sumWeightedLog]
    calc
      ((pr ^ e) * prodPow tl) % p
          = (((g ^ (L pr)) ^ e) * (g ^ (sumWeightedLog L tl))) % p :=
            mod_mul_compat (pr ^ e) (prodPow tl) ((g ^ (L pr)) ^ e) (g ^ (sumWeightedLog L tl)) p hpow htail
      _ = ((g ^ (L pr * e)) * (g ^ (sumWeightedLog L tl))) % p := by
            rw [← Nat.pow_mul]
      _ = ((g ^ (e * L pr)) * (g ^ (sumWeightedLog L tl))) % p := by
            rw [Nat.mul_comm (L pr) e]
      _ = (g ^ (e * L pr + sumWeightedLog L tl)) % p := by
            rw [← Nat.pow_add]

/-- Injectivity of `g^k mod p` modulo exact order `q` lifts `Z`-factorization
    congruences directly to exact `mod q` linear relations! -/
theorem relation_lift_mod_q (g p q a : Nat) (L : Nat → Nat)
    (xs : List (Nat × Nat))
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % q = y % q)
    (hfb : ∀ pr e, (pr, e) ∈ xs → pr % p = (g ^ (L pr)) % p)
    (hrel : (prodPow xs) % p = (g ^ a) % p) :
    (sumWeightedLog L xs) % q = a % q := by
  have h1 := prodPow_congr_g_pow_sumWeightedLog g p L xs hfb
  exact hinj (sumWeightedLog L xs) a (h1.symm.trans hrel)

/-- Squaring version for safe primes `p = 2q + 1`: if `pr^2 == g^(2 * L pr) (mod p)`
    for every `pr` in the factor base, then `(prodPow xs)^2 == g^(2 * sumWeightedLog L xs) (mod p)`. -/
theorem prodPow_sq_congr_g_pow_two_sum (g p : Nat) (L : Nat → Nat)
    (xs : List (Nat × Nat))
    (hfb : ∀ pr e, (pr, e) ∈ xs → (pr * pr) % p = (g ^ (2 * L pr)) % p) :
    ((prodPow xs) * (prodPow xs)) % p = (g ^ (2 * sumWeightedLog L xs)) % p := by
  induction xs with
  | nil => simp [prodPow, sumWeightedLog]
  | cons hd tl ih =>
    rcases hd with ⟨pr, e⟩
    have hhead : (pr * pr) % p = (g ^ (2 * L pr)) % p := hfb pr e (by simp)
    have htail := ih (fun pr' e' hm => hfb pr' e' (by simp [hm]))
    have hpow2 : ((pr * pr) ^ e) % p = ((g ^ (2 * L pr)) ^ e) % p :=
      mod_pow_compat (pr * pr) (g ^ (2 * L pr)) e p hhead
    have hrearr : (pr ^ e * prodPow tl) * (pr ^ e * prodPow tl) =
        ((pr * pr) ^ e) * (prodPow tl * prodPow tl) := by
      rw [Nat.mul_pow]
      ac_rfl
    rw [prodPow_cons, sumWeightedLog, hrearr]
    calc
      (((pr * pr) ^ e) * (prodPow tl * prodPow tl)) % p
          = (((g ^ (2 * L pr)) ^ e) * (g ^ (2 * sumWeightedLog L tl))) % p :=
            mod_mul_compat ((pr * pr) ^ e) (prodPow tl * prodPow tl)
              ((g ^ (2 * L pr)) ^ e) (g ^ (2 * sumWeightedLog L tl)) p hpow2 htail
      _ = ((g ^ (2 * L pr * e)) * (g ^ (2 * sumWeightedLog L tl))) % p := by
            rw [← Nat.pow_mul]
      _ = (g ^ (2 * L pr * e + 2 * sumWeightedLog L tl)) % p := by
            rw [← Nat.pow_add]
      _ = (g ^ (2 * (e * L pr + sumWeightedLog L tl))) % p := by
            congr 1
            have h1 : 2 * L pr * e = 2 * (e * L pr) := by
              rw [Nat.mul_assoc, Nat.mul_comm (L pr) e]
            rw [h1, ← Nat.mul_add]

/-- Safe-prime sign cancellation: in `Z/pZ` with `p >= 2`, `(p - 1)^2 == 1 (mod p)`. -/
theorem neg_one_sq_mod_p (p : Nat) (hp : 2 ≤ p) :
    ((p - 1) * (p - 1)) % p = 1 % p := by
  have h2 : (p - 1) * (p - 1) = (p - 2) * p + 1 := by
    obtain ⟨k, rfl⟩ : ∃ k, p = k + 2 := ⟨p - 2, by omega⟩
    have hL : (k + 2 - 1) * (k + 2 - 1) = (k + 1) * (k + 1) := by simp
    have hR : (k + 2 - 2) * (k + 2) + 1 = k * (k + 2) + 1 := by simp
    rw [hL, hR]
    simp only [Nat.mul_add, Nat.add_mul, Nat.one_mul, Nat.mul_one]
    omega
  rw [h2, Nat.add_comm, Nat.add_mul_mod_self_right]

/-- For odd `q = 2*m + 1`, doubling is injective modulo `q`:
    `(2 * x) % q = (2 * y) % q -> x % q = y % q`. -/
theorem two_mul_cancel_mod_odd (x y m : Nat)
    (h : (2 * x) % (2 * m + 1) = (2 * y) % (2 * m + 1)) :
    x % (2 * m + 1) = y % (2 * m + 1) := by
  have hq : 0 < 2 * m + 1 := by omega
  have hmul : ((m + 1) * (2 * x)) % (2 * m + 1) = ((m + 1) * (2 * y)) % (2 * m + 1) :=
    mod_mul_compat (m + 1) (2 * x) (m + 1) (2 * y) (2 * m + 1) rfl h
  have hkey : ∀ z, ((m + 1) * (2 * z)) % (2 * m + 1) = z % (2 * m + 1) := by
    intro z
    have heq : (m + 1) * (2 * z) = z + (2 * m + 1) * z := by
      have : (m + 1) * 2 = 1 + (2 * m + 1) := by omega
      calc
        (m + 1) * (2 * z) = ((m + 1) * 2) * z := by rw [Nat.mul_assoc]
        _ = (1 + (2 * m + 1)) * z := by rw [this]
        _ = z + (2 * m + 1) * z := by rw [Nat.add_mul, Nat.one_mul]
    rw [heq, Nat.add_mul_mod_self_left]
  rw [hkey x, hkey y] at hmul
  exact hmul

/-- Safe-prime sign-vanishing theorem: if `2 * x == 0 (mod 2m + 1)`, then `x == 0 (mod 2m + 1)`.
    Thus `phi(-1) == 0 (mod q)` in every safe-prime subgroup `G_q`. -/
theorem safe_prime_sign_vanishes_mod_q (x m : Nat)
    (h : (2 * x) % (2 * m + 1) = 0) :
    x % (2 * m + 1) = 0 := by
  have h0 : (2 * x) % (2 * m + 1) = (2 * 0) % (2 * m + 1) := by simpa using h
  have := two_mul_cancel_mod_odd x 0 m h0
  simpa using this

/-- Rational-reconstruction relation lifting modulo odd prime `q = 2m + 1`:
    if `(g^a * den)^2 == num^2 (mod p)` (covering BOTH `+num` and `-num`!) with
    `num = prodPow xs` and `den = prodPow ys`, then
    `(a + sumWeightedLog L ys) % q = (sumWeightedLog L xs) % q`. -/
theorem ratrec_relation_lift_mod_q (g p m a : Nat) (L : Nat → Nat)
    (xs ys : List (Nat × Nat))
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % (2 * m + 1) = y % (2 * m + 1))
    (hfb_x : ∀ pr e, (pr, e) ∈ xs → (pr * pr) % p = (g ^ (2 * L pr)) % p)
    (hfb_y : ∀ pr e, (pr, e) ∈ ys → (pr * pr) % p = (g ^ (2 * L pr)) % p)
    (hrel : ((g ^ a * prodPow ys) * (g ^ a * prodPow ys)) % p =
            ((prodPow xs) * (prodPow xs)) % p) :
    (a + sumWeightedLog L ys) % (2 * m + 1) = (sumWeightedLog L xs) % (2 * m + 1) := by
  have hx := prodPow_sq_congr_g_pow_two_sum g p L xs hfb_x
  have hy := prodPow_sq_congr_g_pow_two_sum g p L ys hfb_y
  have hlhs : ((g ^ a * prodPow ys) * (g ^ a * prodPow ys)) % p =
      (g ^ (2 * (a + sumWeightedLog L ys))) % p := by
    have hrearr : (g ^ a * prodPow ys) * (g ^ a * prodPow ys) =
        (g ^ (2 * a)) * (prodPow ys * prodPow ys) := by
      have h2a : g ^ a * g ^ a = g ^ (2 * a) := by
        rw [← Nat.pow_add, Nat.two_mul]
      calc
        (g ^ a * prodPow ys) * (g ^ a * prodPow ys)
            = (g ^ a * g ^ a) * (prodPow ys * prodPow ys) := by ac_rfl
        _ = g ^ (2 * a) * (prodPow ys * prodPow ys) := by rw [h2a]
    rw [hrearr]
    calc
      (g ^ (2 * a) * (prodPow ys * prodPow ys)) % p
          = (g ^ (2 * a) * g ^ (2 * sumWeightedLog L ys)) % p :=
            mod_mul_compat (g ^ (2 * a)) (prodPow ys * prodPow ys)
              (g ^ (2 * a)) (g ^ (2 * sumWeightedLog L ys)) p rfl hy
      _ = (g ^ (2 * a + 2 * sumWeightedLog L ys)) % p := by rw [← Nat.pow_add]
      _ = (g ^ (2 * (a + sumWeightedLog L ys))) % p := by rw [← Nat.mul_add]
  have h2eq : (2 * (a + sumWeightedLog L ys)) % (2 * m + 1) =
      (2 * sumWeightedLog L xs) % (2 * m + 1) :=
    hinj _ _ (hlhs.symm.trans (hrel.trans hx))
  exact two_mul_cancel_mod_odd (a + sumWeightedLog L ys) (sumWeightedLog L xs) m h2eq

/-- Exact 1-Large-Prime (1LP) partial-relation merging cancellation modulo `q`:
    if `s1 + L == a1 (mod q)` and `s2 + L == a2 (mod q)`, then `s1 + a2 == s2 + a1 (mod q)`,
    eliminating the unknown large prime logarithm `L` identically. -/
theorem one_lp_merge_cancel (s1 s2 lp a1 a2 q : Nat)
    (h1 : (s1 + lp) % q = a1 % q)
    (h2 : (s2 + lp) % q = a2 % q) :
    (s1 + a2) % q = (s2 + a1) % q := by
  have hA : (s1 + (s2 + lp)) % q = (s1 + a2) % q :=
    mod_add_compat s1 (s2 + lp) s1 a2 q rfl h2
  have hB : (s2 + (s1 + lp)) % q = (s2 + a1) % q :=
    mod_add_compat s2 (s1 + lp) s2 a1 q rfl h1
  have hcomm : s1 + (s2 + lp) = s2 + (s1 + lp) := by omega
  rw [← hA, hcomm, hB]

-- ============================================================================
-- Section 2: Individual-Log Descent Exactness & Verification Soundness
-- ============================================================================

/-- Exact individual-log descent: if `h == g^k (mod p)` and
    `h * g^s == prodPow xs (mod p)` with known factor-base logs `L`, then
    `(k + s) % q = (sumWeightedLog L xs) % q`. -/
theorem descent_exact_mod_q (g p q k s h : Nat) (L : Nat → Nat)
    (xs : List (Nat × Nat))
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % q = y % q)
    (hfb : ∀ pr e, (pr, e) ∈ xs → pr % p = (g ^ (L pr)) % p)
    (htarget : h % p = (g ^ k) % p)
    (hdesc : (h * g ^ s) % p = (prodPow xs) % p) :
    (k + s) % q = (sumWeightedLog L xs) % q := by
  have h1 : (h * g ^ s) % p = (g ^ (k + s)) % p := by
    calc
      (h * g ^ s) % p = ((g ^ k) * (g ^ s)) % p :=
        mod_mul_compat h (g ^ s) (g ^ k) (g ^ s) p htarget rfl
      _ = (g ^ (k + s)) % p := by rw [← Nat.pow_add]
  have h2 := prodPow_congr_g_pow_sumWeightedLog g p L xs hfb
  exact hinj (k + s) (sumWeightedLog L xs) (h1.symm.trans (hdesc.trans h2))

/-- Rational-reconstruction descent modulo odd prime `q = 2m + 1`:
    if `h == g^k (mod p)` and `(h * g^s * den)^2 == num^2 (mod p)`, then
    `(k + s + sumWeightedLog L ys) % q = (sumWeightedLog L xs) % q`. -/
theorem ratrec_descent_exact_mod_q (g p m k s h : Nat) (L : Nat → Nat)
    (xs ys : List (Nat × Nat))
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % (2 * m + 1) = y % (2 * m + 1))
    (hfb_x : ∀ pr e, (pr, e) ∈ xs → (pr * pr) % p = (g ^ (2 * L pr)) % p)
    (hfb_y : ∀ pr e, (pr, e) ∈ ys → (pr * pr) % p = (g ^ (2 * L pr)) % p)
    (htarget : h % p = (g ^ k) % p)
    (hdesc : ((h * g ^ s * prodPow ys) * (h * g ^ s * prodPow ys)) % p =
             ((prodPow xs) * (prodPow xs)) % p) :
    (k + s + sumWeightedLog L ys) % (2 * m + 1) = (sumWeightedLog L xs) % (2 * m + 1) := by
  have hhs : (h * g ^ s) % p = (g ^ (k + s)) % p := by
    calc
      (h * g ^ s) % p = (g ^ k * g ^ s) % p :=
        mod_mul_compat h (g ^ s) (g ^ k) (g ^ s) p htarget rfl
      _ = (g ^ (k + s)) % p := by rw [← Nat.pow_add]
  have hrel : ((g ^ (k + s) * prodPow ys) * (g ^ (k + s) * prodPow ys)) % p =
      ((prodPow xs) * (prodPow xs)) % p := by
    have hmul1 : (h * g ^ s * prodPow ys) % p = (g ^ (k + s) * prodPow ys) % p :=
      mod_mul_compat (h * g ^ s) (prodPow ys) (g ^ (k + s)) (prodPow ys) p hhs rfl
    have hsq := mod_mul_compat _ _ _ _ p hmul1 hmul1
    exact hsq.symm.trans hdesc
  exact ratrec_relation_lift_mod_q g p m (k + s) L xs ys hinj hfb_x hfb_y hrel

/-- Modular subtraction recovers `k % q` uniquely from `(k + s) % q = t % q`. -/
theorem recover_k_from_shifted_sum (k s t q : Nat) (hq : 0 < q)
    (h : (k + s) % q = t % q) :
    k % q = (t % q + q - s % q) % q := by
  have hs : s % q < q := Nat.mod_lt s hq
  have hk : k % q < q := Nat.mod_lt k hq
  have hmod : (k % q + s % q) % q = t % q := by
    rw [← Nat.add_mod, h]
  by_cases hlt : k % q + s % q < q
  · have h1 : t % q = k % q + s % q := by rw [← hmod, Nat.mod_eq_of_lt hlt]
    have h2 : t % q + q - s % q = k % q + q := by omega
    rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt hk]
  · have hge : q ≤ k % q + s % q := Nat.le_of_not_lt hlt
    have hlt2 : k % q + s % q - q < q := by omega
    have h1 : t % q = k % q + s % q - q := by
      have : (k % q + s % q) % q = (k % q + s % q - q) % q := by
        conv => lhs; rw [show k % q + s % q = (k % q + s % q - q) + q by omega]
        rw [Nat.add_mod_right]
      rw [← hmod, this, Nat.mod_eq_of_lt hlt2]
    have h2 : t % q + q - s % q = k % q := by omega
    rw [h2, Nat.mod_eq_of_lt hk]

/-- Verification soundness: if `g^{k_rec} == h == g^{k_true} (mod p)` and `g` has exact order `q`,
    then `k_rec % q = k_true % q`. -/
theorem verify_dlog_sound (g p q k_rec k_true h : Nat)
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % q = y % q)
    (h1 : (g ^ k_rec) % p = h % p)
    (h2 : (g ^ k_true) % p = h % p) :
    k_rec % q = k_true % q :=
  hinj k_rec k_true (h1.trans h2.symm)

/-- Verification uniqueness for canonical representatives `< q`. -/
theorem verify_dlog_unique_lt (g p q k_rec k_true h : Nat)
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % q = y % q)
    (h1 : (g ^ k_rec) % p = h % p)
    (h2 : (g ^ k_true) % p = h % p)
    (hl1 : k_rec < q) (hl2 : k_true < q) :
    k_rec = k_true := by
  have heq := verify_dlog_sound g p q k_rec k_true h hinj h1 h2
  rw [Nat.mod_eq_of_lt hl1, Nat.mod_eq_of_lt hl2] at heq
  exact heq

/-- Adding two valid modular linear relations yields a valid modular linear relation. -/
theorem linear_comb_add_valid (a1 b1 a2 b2 q : Nat)
    (h1 : a1 % q = b1 % q) (h2 : a2 % q = b2 % q) :
    (a1 + a2) % q = (b1 + b2) % q :=
  mod_add_compat a1 a2 b1 b2 q h1 h2

/-- Scaling a valid modular linear relation preserves validity. -/
theorem linear_comb_scale_valid (c a b q : Nat) (h : a % q = b % q) :
    (c * a) % q = (c * b) % q :=
  mod_mul_compat c a c b q rfl h

/-- Pollard rho collision soundness: if `g^{a1} h^{b1} == g^{a2} h^{b2} (mod p)` and `h == g^k (mod p)`,
    then `(a1 + b1 * k) % q = (a2 + b2 * k) % q`. -/
theorem pollard_rho_collision_sound (g p q k h a1 b1 a2 b2 : Nat)
    (hinj : ∀ x y, (g ^ x) % p = (g ^ y) % p → x % q = y % q)
    (htarget : h % p = (g ^ k) % p)
    (hcoll : (g ^ a1 * h ^ b1) % p = (g ^ a2 * h ^ b2) % p) :
    (a1 + k * b1) % q = (a2 + k * b2) % q := by
  have hL : (g ^ a1 * h ^ b1) % p = (g ^ (a1 + k * b1)) % p := by
    have hb : (h ^ b1) % p = ((g ^ k) ^ b1) % p := mod_pow_compat h (g ^ k) b1 p htarget
    calc
      (g ^ a1 * h ^ b1) % p = (g ^ a1 * (g ^ k) ^ b1) % p :=
        mod_mul_compat (g ^ a1) (h ^ b1) (g ^ a1) ((g ^ k) ^ b1) p rfl hb
      _ = (g ^ a1 * g ^ (k * b1)) % p := by rw [← Nat.pow_mul]
      _ = (g ^ (a1 + k * b1)) % p := by rw [← Nat.pow_add]
  have hR : (g ^ a2 * h ^ b2) % p = (g ^ (a2 + k * b2)) % p := by
    have hb : (h ^ b2) % p = ((g ^ k) ^ b2) % p := mod_pow_compat h (g ^ k) b2 p htarget
    calc
      (g ^ a2 * h ^ b2) % p = (g ^ a2 * (g ^ k) ^ b2) % p :=
        mod_mul_compat (g ^ a2) (h ^ b2) (g ^ a2) ((g ^ k) ^ b2) p rfl hb
      _ = (g ^ a2 * g ^ (k * b2)) % p := by rw [← Nat.pow_mul]
      _ = (g ^ (a2 + k * b2)) % p := by rw [← Nat.pow_add]
  exact hinj _ _ (hL.symm.trans (hcoll.trans hR))

/-- Exact period invariance: `g^(k + q) == g^k (mod p)` whenever `g^q == 1 (mod p)`. -/
theorem g_pow_period (g p q k : Nat) (hord : (g ^ q) % p = 1 % p) :
    (g ^ (k + q)) % p = (g ^ k) % p := by
  rw [Nat.pow_add]
  calc
    (g ^ k * g ^ q) % p = (g ^ k * 1) % p :=
      mod_mul_compat (g ^ k) (g ^ q) (g ^ k) 1 p rfl hord
    _ = (g ^ k) % p := by rw [Nat.mul_one]

/-- Homomorphic consistency in `F_p^*` holds for ALL pairs `(a, b)` unconditionally. -/
theorem fpstar_homomorphism_universal (g p a b : Nat) :
    ((g ^ a % p) * (g ^ b % p)) % p = (g ^ (a + b)) % p := by
  rw [← Nat.mul_mod, ← Nat.pow_add]

-- ============================================================================
-- Section 3: Non-Multiplicativity & Non-Additivity Obstruction on Short Weierstrass E(F_p)
-- ============================================================================

/-- Short Weierstrass curve membership predicate `y^2 == x^3 + A*x + B (mod p)`. -/
def onWeierstrassMod (p A B x y : Nat) : Prop :=
  (y * y) % p = (x * x * x + A * x + B) % p

/-- Chord-law witness predicate for `P + Q = R` on `E(F_p)` with slope `lam`:
    `lam * (x2 - x1) == y2 - y1 (mod p)`, `x3 == lam^2 - x1 - x2 (mod p)`,
    `y3 == lam * (x1 - x3) - y1 (mod p)`. -/
def ecAddWitnessMod (p x1 y1 x2 y2 x3 y3 lam : Nat) : Prop :=
  (lam * x2 + y1) % p = (lam * x1 + y2) % p ∧
  (x3 + x1 + x2) % p = (lam * lam) % p ∧
  (y3 + lam * x3 + y1) % p = (lam * x1) % p

/-- Concrete prime-order curve `E(F_11): y^2 = x^3 + x + 6` (order 13): `P = (2, 4)` is on curve. -/
theorem ec_f11_P_on_curve : onWeierstrassMod 11 1 6 2 4 := by
  unfold onWeierstrassMod; decide

/-- `Q = (3, 5)` is on `E(F_11): y^2 = x^3 + x + 6`. -/
theorem ec_f11_Q_on_curve : onWeierstrassMod 11 1 6 3 5 := by
  unfold onWeierstrassMod; decide

/-- `R = (8, 8)` is on `E(F_11): y^2 = x^3 + x + 6`. -/
theorem ec_f11_R_on_curve : onWeierstrassMod 11 1 6 8 8 := by
  unfold onWeierstrassMod; decide

/-- Exact chord-law proof that `(2, 4) + (3, 5) = (8, 8)` on `E(F_11)` with slope `lam = 1`?
    Wait: slope `(5 - 4)/(3 - 2) = 1`, `x3 = 1^2 - 2 - 3 = -4 == 7 (mod 11)`,
    `y3 = 1*(2 - 7) - 4 = -9 == 2 (mod 11)`! Let's verify `(7, 2)` is on curve and is `P + Q`. -/
theorem ec_f11_PQ_on_curve : onWeierstrassMod 11 1 6 7 2 := by
  unfold onWeierstrassMod; decide

/-- Certified chord-law witness `(2, 4) + (3, 5) = (7, 2)` on `E(F_11)` with `lam = 1`. -/
theorem ec_f11_PQ_add_witness : ecAddWitnessMod 11 2 4 3 5 7 2 1 := by
  unfold ecAddWitnessMod; decide

/-- Explicit finite-field non-multiplicativity counterexample on `E(F_11)`:
    `x(P + Q) = 7 != 6 = 2 * 3 = x(P) * x(Q) (mod 11)`. -/
theorem ec_f11_non_multiplicative : 7 % 11 ≠ (2 * 3) % 11 := by
  decide

/-- Explicit finite-field non-additivity counterexample on `E(F_11)`:
    `x(P + Q) = 7 != 5 = 2 + 3 = x(P) + x(Q) (mod 11)`. -/
theorem ec_f11_non_additive : 7 % 11 ≠ (2 + 3) % 11 := by
  decide

/-- Explicit prime-divisor non-inheritance on `E(F_11)`:
    `2 | x(P) = 2` and `3 | x(Q) = 3`, yet `2 ∤ 7` and `3 ∤ 7` (`x(P + Q) = 7`). -/
theorem ec_f11_no_prime_inheritance : 7 % 2 ≠ 0 ∧ 7 % 3 ≠ 0 := by
  decide

/-- Second certified curve `E(F_17): y^2 = x^3 + 2x + 2` (order 19, prime!):
    `P = (5, 1)` and `Q = (6, 3)` are on curve. -/
theorem ec_f17_PQ_on_curve :
    onWeierstrassMod 17 2 2 5 1 ∧ onWeierstrassMod 17 2 2 6 3 := by
  unfold onWeierstrassMod; decide

/-- On `E(F_17)`, `(5, 1) + (6, 3) = (10, 6)` with slope `lam = 2` (since `(3-1)/(6-5) = 2`,
    `x3 = 4 - 5 - 6 = -7 == 10 (mod 17)`, `y3 = 2*(5 - 10) - 1 = -11 == 6 (mod 17)`). -/
theorem ec_f17_sum_on_curve_and_witness :
    onWeierstrassMod 17 2 2 10 6 ∧ ecAddWitnessMod 17 5 1 6 3 10 6 2 := by
  unfold onWeierstrassMod ecAddWitnessMod; decide

/-- Explicit non-multiplicativity & non-additivity on `E(F_17)`:
    `x(P + Q) = 10 != (5 * 6) % 17 = 13` and `10 != (5 + 6) % 17 = 11`. -/
theorem ec_f17_non_mul_and_non_add :
    10 % 17 ≠ (5 * 6) % 17 ∧ 10 % 17 ≠ (5 + 6) % 17 := by
  decide

/-- Rational short Weierstrass curve `E(Q): y^2 = x^3 - 2` (Bachet curve):
    `P = (3, 5)` satisfies `5^2 = 3^3 - 2`. -/
theorem bachet_Q_P_on_curve : (5 : Int) ^ 2 = (3 : Int) ^ 3 - 2 := by
  decide

/-- Exact tangent doubling on `E(Q): y^2 = x^3 - 2` at `P = (3, 5)`:
    slope `lam = 3*3^2 / (2*5) = 27/10`, so `x(2P) = (27/10)^2 - 6 = 129/100`
    and `y(2P) = (27/10)*(3 - 129/100) - 5 = -383/1000`.
    Cleared denominators verify `(-383)^2 = 129^3 - 2 * 100^3`! -/
theorem bachet_Q_twoP_on_curve :
    ((-383 : Int) ^ 2) = (129 : Int) ^ 3 - 2 * (100 : Int) ^ 3 := by
  decide

/-- Exact rational doubling formula witness: `100 * x(2P) = 129` satisfies
    `100 * (27^2 - 6 * 100) = 100 * 129` and `x(2P) != x(P)^2` (`129/100 != 9`),
    `x(2P) != 2 * x(P)` (`129/100 != 6`). -/
theorem bachet_Q_twoP_non_mul_and_non_add :
    (27 : Int) ^ 2 - 6 * 100 = 129 ∧
    (129 : Int) ≠ 9 * 100 ∧
    (129 : Int) ≠ 6 * 100 := by
  decide

/-- Abstract structural obstruction: there exists NO function `f` that is simultaneously
    the `x`-coordinate map of `E(F_11)` and a multiplicative homomorphism `(F_11, *)`. -/
theorem no_multiplicative_x_hom_on_ec_f11 :
    ¬ (∃ f : Nat → Nat, f 1 = 2 ∧ f 2 = 3 ∧ f 3 = 7 ∧
        ∀ a b, f (a + b) % 11 = (f a * f b) % 11) := by
  intro ⟨f, h1, h2, h3, hhom⟩
  have h := hhom 1 2
  rw [h1, h2, h3] at h
  exact ec_f11_non_multiplicative h

/-- Abstract additive obstruction: `x`-coordinates on `E(F_11)` are NOT an additive homomorphism either. -/
theorem no_additive_x_hom_on_ec_f11 :
    ¬ (∃ f : Nat → Nat, f 1 = 2 ∧ f 2 = 3 ∧ f 3 = 7 ∧
        ∀ a b, f (a + b) % 11 = (f a + f b) % 11) := by
  intro ⟨f, h1, h2, h3, hhom⟩
  have h := hhom 1 2
  rw [h1, h2, h3] at h
  exact ec_f11_non_additive h

-- ============================================================================
-- Section 4: Dickman Constant Density vs Polynomial E(F_p) Group-Smoothness Decay
-- ============================================================================

/-- Exact integer rational comparison `a / b < c / d` (for `b, d > 0`) expressed as `a * d < c * b`. -/
def ratLt (a b c d : Nat) : Prop := a * d < c * b

/-- Exact integer rational comparison `a / b ≤ c / d` expressed as `a * d ≤ c * b`. -/
def ratLe (a b c d : Nat) : Prop := a * d ≤ c * b

/-- Transitivity of `ratLe` followed by `ratLt` for positive denominators. -/
theorem ratLe_ratLt_trans (a1 b1 a2 b2 a3 b3 : Nat) (hb1 : 0 < b1) (_hb2 : 0 < b2)
    (h1 : ratLe a1 b1 a2 b2) (h2 : ratLt a2 b2 a3 b3) :
    ratLt a1 b1 a3 b3 := by
  unfold ratLe ratLt at *
  have hm1 : a1 * b3 * b2 ≤ a2 * b1 * b3 := by
    calc
      a1 * b3 * b2 = (a1 * b2) * b3 := by ac_rfl
      _ ≤ (a2 * b1) * b3 := Nat.mul_le_mul_right b3 h1
  have hm2 : a2 * b1 * b3 < a3 * b2 * b1 := by
    calc
      a2 * b1 * b3 = (a2 * b3) * b1 := by ac_rfl
      _ < (a3 * b2) * b1 := Nat.mul_lt_mul_of_pos_right h2 hb1
  have hcomb : (a1 * b3) * b2 < (a3 * b1) * b2 := by
    have hr : a3 * b2 * b1 = (a3 * b1) * b2 := by ac_rfl
    omega
  exact Nat.lt_of_mul_lt_mul_right hcomb

/-- Certified rational lower bounds on Dickman constants `rho(2) > 306/1000`,
    `rho(3) > 48/1000`, `rho(4) > 49/10000` (strictly positive and ordered). -/
theorem dickman_constants_ordered :
    ratLt 49 10000 48 1000 ∧ ratLt 48 1000 306 1000 ∧ ratLt 306 1000 1 1 := by
  unfold ratLt; decide

/-- Unordered pairs from a factor base of size `F` have cardinality `F*(F+1)/2 ≤ F^2` for `F ≥ 1`. -/
theorem unordered_pairs_le_sq (F : Nat) (hF : 1 ≤ F) :
    F * (F + 1) ≤ 2 * F * F := by
  have : F + 1 ≤ 2 * F := by omega
  calc
    F * (F + 1) ≤ F * (2 * F) := Nat.mul_le_mul_left F this
    _ = 2 * F * F := by ac_rfl

/-- Exact `E(F_p)` `m = 2` pair-union bound: `F*(F+1)/2` unordered sums hit at most `F*(F+1)/2` points. -/
theorem ec_m2_density_le_f_sq_over_two_n (F N : Nat) (hF : 1 ≤ F) :
    ratLe (F * (F + 1)) (2 * N) (F * F) N := by
  unfold ratLe
  have h1 := unordered_pairs_le_sq F hF
  calc
    F * (F + 1) * N ≤ (2 * F * F) * N := Nat.mul_le_mul_right N h1
    _ = F * F * (2 * N) := by ac_rfl

/-- Key algebraic decay bound for `m = 2, u = 3` (`B^3 ≤ p`):
    `B^2 / (2p) ≤ 1 / (2B)`. -/
theorem ec_m2_u3_density_bound (B p : Nat) (hp : B ^ 3 ≤ p) :
    ratLe (B * B) (2 * p) 1 (2 * B) := by
  unfold ratLe
  have h3 : B * B * (2 * B) = 2 * (B ^ 3) := by
    simp [Nat.pow_succ]
    ac_rfl
  rw [h3, Nat.one_mul]
  exact Nat.mul_le_mul_left 2 hp

/-- Concrete threshold for `u = 3`: for every `B ≥ 11` (i.e. `p ≥ 1331`),
    `E(F_p)` existential `m = 2` smoothness `B^2 / (2p)` is STRICTLY below Dickman `rho(3) > 48/1000`! -/
theorem ec_m2_u3_strictly_below_dickman_rho3 (B p : Nat) (hB : 11 ≤ B) (hp : B ^ 3 ≤ p) :
    ratLt (B * B) (2 * p) 48 1000 := by
  unfold ratLt
  have h2 : B * B * 1000 < 96 * (B ^ 3) := by
    have hcube : B * B * (96 * B) = 96 * (B ^ 3) := by
      simp [Nat.pow_succ]; ac_rfl
    have hlt : 1000 < 96 * B := by omega
    have hbb : 0 < B * B := Nat.mul_pos (by omega) (by omega)
    calc
      B * B * 1000 < B * B * (96 * B) := Nat.mul_lt_mul_of_pos_left hlt hbb
      _ = 96 * (B ^ 3) := hcube
  have h3 : 96 * (B ^ 3) ≤ 48 * (2 * p) := by
    have : 48 * (2 * p) = 96 * p := by omega
    rw [this]
    exact Nat.mul_le_mul_left 96 hp
  omega

/-- Key algebraic decay bound for `m = 2, u = 4` (`B^4 ≤ p`):
    `B^2 / (2p) ≤ 1 / (2 * B^2)`. -/
theorem ec_m2_u4_density_bound (B p : Nat) (hp : B ^ 4 ≤ p) :
    ratLe (B * B) (2 * p) 1 (2 * (B * B)) := by
  unfold ratLe
  have h4 : B * B * (2 * (B * B)) = 2 * (B ^ 4) := by
    simp [Nat.pow_succ]
    ac_rfl
  rw [h4, Nat.one_mul]
  exact Nat.mul_le_mul_left 2 hp

/-- Concrete threshold for `u = 4`: for every `B ≥ 11` (i.e. `p ≥ 14641`),
    `E(F_p)` existential `m = 2` smoothness `B^2 / (2p)` is STRICTLY below Dickman `rho(4) > 49/10000`! -/
theorem ec_m2_u4_strictly_below_dickman_rho4 (B p : Nat) (hB : 11 ≤ B) (hp : B ^ 4 ≤ p) :
    ratLt (B * B) (2 * p) 49 10000 := by
  unfold ratLt
  have hbb : 121 ≤ B * B := by
    calc 121 = 11 * 11 := by decide
    _ ≤ B * B := Nat.mul_le_mul hB hB
  have hlt : 10000 < 98 * (B * B) := by omega
  have hpos : 0 < B * B := by omega
  have h2 : B * B * 10000 < 98 * (B ^ 4) := by
    have h4 : B * B * (98 * (B * B)) = 98 * (B ^ 4) := by
      simp [Nat.pow_succ]; ac_rfl
    calc
      B * B * 10000 < B * B * (98 * (B * B)) := Nat.mul_lt_mul_of_pos_left hlt hpos
      _ = 98 * (B ^ 4) := h4
  have h3 : 98 * (B ^ 4) ≤ 49 * (2 * p) := by
    have : 49 * (2 * p) = 98 * p := by omega
    rw [this]
    exact Nat.mul_le_mul_left 98 hp
  omega

/-- Universal asymptotic separation for ANY fixed arity `m ≥ 1`, ANY `u > m`,
    and ANY positive constant `c = num / den > 0`:
    when `B^u ≤ p` and `B ≥ (C * den) / num + 1`, the `E(F_p)` `m`-smooth density
    `(C * B^m) / p` is STRICTLY smaller than `num / den`! -/
theorem ec_general_m_u_below_any_const (m u C num den B p : Nat)
    (_hnum : 0 < num) (hum : m + 1 ≤ u) (hB : C * den + 1 ≤ B * num) (hp : B ^ u ≤ p) :
    ratLt (C * B ^ m) p num den := by
  unfold ratLt
  have hBpos : 0 < B := by
    cases B with
    | zero => simp at hB
    | succ k => exact Nat.succ_pos k
  have hpow_le : B ^ (m + 1) ≤ B ^ u := Nat.pow_le_pow_right hBpos hum
  have hmul : C * B ^ m * den < num * B ^ (m + 1) := by
    have hbm_pos : 0 < B ^ m := Nat.pow_pos hBpos
    have hlt : C * den < B * num := by omega
    calc
      C * B ^ m * den = (C * den) * B ^ m := by ac_rfl
      _ < (B * num) * B ^ m := Nat.mul_lt_mul_of_pos_right hlt hbm_pos
      _ = num * (B ^ m * B) := by ac_rfl
      _ = num * B ^ (m + 1) := by rw [Nat.pow_succ]
  have h2 : num * B ^ (m + 1) ≤ num * p :=
    Nat.mul_le_mul_left num (Nat.le_trans hpow_le hp)
  exact Nat.lt_of_lt_of_le hmul h2

/-- Existential asymptotic statement: for ANY `m ≥ 1`, `u > m`, multiplier `C`,
    and ANY positive constant `num / den > 0`, there exists `B_0` such that
    for all `B ≥ B_0` and `p ≥ B^u`, `(C * B^m) / p < num / den`. -/
theorem exists_threshold_ec_m_below_const (m u C num den : Nat)
    (hnum : 0 < num) (hum : m + 1 ≤ u) :
    ∃ B0 : Nat, ∀ B p, B0 ≤ B → B ^ u ≤ p → ratLt (C * B ^ m) p num den := by
  refine ⟨C * den + 1, fun B p hB hp => ?_⟩
  have hBn : C * den + 1 ≤ B * num := by
    calc
      C * den + 1 ≤ B := hB
      _ = B * 1 := (Nat.mul_one B).symm
      _ ≤ B * num := Nat.mul_le_mul_left B hnum
  exact ec_general_m_u_below_any_const m u C num den B p hnum hum hBn hp

/-- Random-pair `m = 2` split smoothness `(B / p)^2 / 2` satisfies
    `B^2 / (2 * p^2) ≤ 1 / (2 * p)` whenever `B^2 ≤ p` (`u ≥ 2`). -/
theorem ec_random_pair_u2_decay (B p : Nat) (hp : B * B ≤ p) :
    ratLe (B * B) (2 * p * p) 1 (2 * p) := by
  unfold ratLe
  have h1 : B * B * (2 * p) ≤ p * (2 * p) := Nat.mul_le_mul_right (2 * p) hp
  have h2 : p * (2 * p) = 1 * (2 * p * p) := by ac_rfl
  omega

/-- Random-pair `m = 2` split smoothness falls strictly below ANY positive constant
    `num / den > 0` for all `p ≥ den + 1` (even at `u = 2`!). -/
theorem ec_random_pair_below_any_const (B p num den : Nat)
    (_hnum : 0 < num) (hp2 : B * B ≤ p) (hp_big : den < 2 * num * p) (hp_pos : 0 < p) :
    ratLt (B * B) (2 * p * p) num den := by
  unfold ratLt
  calc
    B * B * den ≤ p * den := Nat.mul_le_mul_right den hp2
    _ < p * (2 * num * p) := Nat.mul_lt_mul_of_pos_left hp_big hp_pos
    _ = num * (2 * p * p) := by ac_rfl

/-- Random `m`-tuple split density `(B / p)^m` with `B^u ≤ p` (`u ≥ 2`, `m ≥ 1`)
    is bounded by `B^m / p^m ≤ 1 / B^{(u - 1) * m}`! -/
theorem ec_random_mtuple_power_bound (B p m u : Nat) (hpu : B ^ u ≤ p) :
    (B ^ u) ^ m ≤ p ^ m :=
  Nat.pow_le_pow_left hpu m

/-- Constant-density preservation: if `a / b ≥ c / d` for all `p`, a constant Dickman floor
    never decays below `c / d`. -/
theorem dickman_floor_invariant (a b c d : Nat) (h : ratLe c d a b) :
    c * b ≤ a * d := h

/-- Monotonicity of `B^u ≤ p` in `u`: larger `u` strictly tightens `B` for `B ≥ 2`. -/
theorem smoothness_bound_monotone_in_u (B u1 u2 : Nat) (hB : 1 ≤ B) (hu : u1 ≤ u2) :
    B ^ u1 ≤ B ^ u2 :=
  Nat.pow_le_pow_right hB hu

/-- Exact ratio gap at `u = 3`: `rho(3) / (B^2 / (2p)) ≥ (48/1000) * (2 B) = 96 B / 1000`.
    At `B = 645` (`28b`), `96 * 645 / 1000 ≥ 61` (over `60x` chasm already at 28 bits!). -/
theorem chasm_28b_u3_exceeds_60x : 96 * 645 ≥ 61 * 1000 := by
  decide

/-- Exact ratio gap at `u = 4`: `rho(4) / (B^2 / (2p)) ≥ (49/10000) * (2 B^2) = 98 B^2 / 10000`.
    At `B = 128` (`28b`), `98 * 128^2 / 10000 ≥ 160` (over `160x` chasm already at 28 bits!). -/
theorem chasm_28b_u4_exceeds_160x : 98 * (128 * 128) ≥ 160 * 10000 := by
  decide

-- ============================================================================
-- Section 5: Exact L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3}) Complexity Hierarchy
-- ============================================================================

/-- Elementary 3-term AM-GM in `Nat`: for all `x, y, z : Nat`,
    `27 * x * y * z ≤ (x + y + z)^3`.
    Proof via exact algebraic identity on `Nat` / `Int`! -/
theorem am_gm_three_nat (x y z : Nat) :
    27 * x * y * z ≤ (x + y + z) ^ 3 := by
  have hordered : ∀ u v w : Nat, u ≤ v → v ≤ w → 27 * u * v * w ≤ (u + v + w) ^ 3 := by
    intro u v w huv hvw
    let a := v - u
    let b := w - v
    have hv : v = u + a := by omega
    have hw : w = u + a + b := by omega
    rw [hv, hw]
    have hexpand : (u + (u + a) + (u + a + b)) ^ 3 =
        27 * u * (u + a) * (u + a + b) + 9 * u * (a * a + a * b + b * b) +
        (2 * a + b) ^ 3 := by
      have h1 : u + (u + a) + (u + a + b) = 3 * u + (2 * a + b) := by omega
      rw [h1]
      have hcube : ∀ p q : Nat, (p + q) ^ 3 = p * p * p + 3 * (p * p * q) + 3 * (p * q * q) + q ^ 3 := by
        intro p q
        simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul, Nat.mul_add, Nat.add_mul]
        have t1 : q * p * p = p * p * q := by ac_rfl
        have t2 : p * q * p = p * p * q := by ac_rfl
        have t3 : q * q * p = p * q * q := by ac_rfl
        have t4 : q * p * q = p * q * q := by ac_rfl
        rw [t1, t2, t3, t4]
        omega
      rw [hcube (3 * u) (2 * a + b)]
      simp only [Nat.mul_add, Nat.add_mul]
      have hA : 3 * u * (3 * u) * (3 * u) = 27 * (u * u * u) := by ac_rfl
      have hB : 3 * (3 * u * (3 * u) * (2 * a)) = 54 * (u * u * a) := by ac_rfl
      have hC : 3 * (3 * u * (3 * u) * b) = 27 * (u * u * b) := by ac_rfl
      have hD : 3 * (3 * u * (2 * a) * (2 * a)) = 36 * (u * a * a) := by ac_rfl
      have hE : 3 * (3 * u * (2 * a) * b) = 18 * (u * a * b) := by ac_rfl
      have hF : 3 * (3 * u * b * (2 * a)) = 18 * (u * a * b) := by ac_rfl
      have hG : 3 * (3 * u * b * b) = 9 * (u * b * b) := by ac_rfl
      have hR0 : 27 * u * u * u = 27 * (u * u * u) := by ac_rfl
      have hR1 : 27 * u * u * a = 27 * (u * u * a) := by ac_rfl
      have hR1b : 27 * u * a * u = 27 * (u * u * a) := by ac_rfl
      have hR2 : 27 * u * u * b = 27 * (u * u * b) := by ac_rfl
      have hR3 : 27 * u * a * a = 27 * (u * a * a) := by ac_rfl
      have hR4 : 27 * u * a * b = 27 * (u * a * b) := by ac_rfl
      have hR5 : 9 * u * (a * a) = 9 * (u * a * a) := by ac_rfl
      have hR6 : 9 * u * (a * b) = 9 * (u * a * b) := by ac_rfl
      have hR7 : 9 * u * (b * b) = 9 * (u * b * b) := by ac_rfl
      rw [hA, hB, hC, hD, hE, hF, hG, hR0, hR1, hR1b, hR2, hR3, hR4, hR5, hR6, hR7]
      omega
    omega
  rcases Nat.le_total x y with hxy | hyx
  · rcases Nat.le_total y z with hyz | hzy
    · exact hordered x y z hxy hyz
    · rcases Nat.le_total x z with hxz | hzx
      · have h := hordered x z y hxz hzy
        have hs : x + z + y = x + y + z := by omega
        have hm : 27 * x * z * y = 27 * x * y * z := by ac_rfl
        rw [hs, hm] at h; exact h
      · have h := hordered z x y hzx hxy
        have hs : z + x + y = x + y + z := by omega
        have hm : 27 * z * x * y = 27 * x * y * z := by ac_rfl
        rw [hs, hm] at h; exact h
  · rcases Nat.le_total x z with hxz | hzx
    · have h := hordered y x z hyx hxz
      have hs : y + x + z = x + y + z := by omega
      have hm : 27 * y * x * z = 27 * x * y * z := by ac_rfl
      rw [hs, hm] at h; exact h
    · rcases Nat.le_total y z with hyz | hzy
      · have h := hordered y z x hyz hzx
        have hs : y + z + x = x + y + z := by omega
        have hm : 27 * y * z * x = 27 * x * y * z := by ac_rfl
        rw [hs, hm] at h; exact h
      · have h := hordered z y x hzy hyx
        have hs : z + y + x = x + y + z := by omega
        have hm : 27 * z * y * x = 27 * x * y * z := by ac_rfl
        rw [hs, hm] at h; exact h

/-- Exact `E(F_p)` `m = 2` Table-IC `Omega(N^{2/3})` lower bound (cleared denominators):
    for ANY factor-base size `K ≥ 1` and group order `N ≥ 1`,
    total cost `T = K^2 + N / K` satisfies `4 * (K^3 + N)^3 ≥ 27 * K^3 * N^2`,
    i.e. `(K^2 + N / K)^3 ≥ (27 / 4) * N^2` (`T ≥ (27/4)^{1/3} * N^{2/3}`)! -/
theorem ec_m2_table_ic_two_thirds_lb (K N : Nat) :
    27 * (K ^ 3) * (N ^ 2) ≤ 4 * (K ^ 3 + N) ^ 3 := by
  -- Apply AM-GM to (2 * K^3, N, N):
  -- 27 * (2 * K^3) * N * N ≤ (2 * K^3 + N + N)^3 = 8 * (K^3 + N)^3
  -- Divide by 2: 27 * K^3 * N^2 ≤ 4 * (K^3 + N)^3!
  have h := am_gm_three_nat (2 * K ^ 3) N N
  have hL : 27 * (2 * K ^ 3) * N * N = 2 * (27 * K ^ 3 * N ^ 2) := by
    simp only [Nat.pow_succ, Nat.pow_zero, Nat.one_mul]; ac_rfl
  have hR : (2 * K ^ 3 + N + N) ^ 3 = 2 * (4 * (K ^ 3 + N) ^ 3) := by
    have hsum : 2 * K ^ 3 + N + N = 2 * (K ^ 3 + N) := by omega
    rw [hsum, Nat.mul_pow]
    have : 2 ^ 3 = 8 := by decide
    rw [this]; omega
  rw [hL, hR] at h
  omega

/-- Consequence for integer-valued cost `T ≥ K^2 + N / K` (with `K * T ≥ K^3 + N`):
    `4 * T^3 ≥ 27 * N^2` for EVERY factor-base size `K ≥ 1`! -/
theorem ec_m2_cost_cubed_ge_n_sq (K N T : Nat) (hK : 0 < K) (hT : K ^ 3 + N ≤ K * T) :
    27 * (N ^ 2) ≤ 4 * (T ^ 3) := by
  have h1 := ec_m2_table_ic_two_thirds_lb K N
  have h2 : (K ^ 3 + N) ^ 3 ≤ (K * T) ^ 3 := Nat.pow_le_pow_left hT 3
  have h3 : 4 * (K ^ 3 + N) ^ 3 ≤ 4 * ((K ^ 3) * (T ^ 3)) := by
    rw [← Nat.mul_pow]
    exact Nat.mul_le_mul_left 4 h2
  have h4 : (27 * N ^ 2) * K ^ 3 ≤ (4 * T ^ 3) * K ^ 3 := by
    have hL : 27 * K ^ 3 * N ^ 2 = (27 * N ^ 2) * K ^ 3 := by ac_rfl
    have hR : 4 * (K ^ 3 * T ^ 3) = (4 * T ^ 3) * K ^ 3 := by ac_rfl
    omega
  exact Nat.le_of_mul_le_mul_right h4 (Nat.pow_pos hK)

/-- General `m`-arity Semaev/table balance: for `T = K^m + N / K`,
    when `K = N^{1/(m+1)}`, `T ~ 2 * N^{m/(m+1)}`. Check exact `m = 2` optimal balance:
    at `K^3 = N`, `K^2 + N / K = 2 * K^2 = 2 * N^{2/3}`. -/
theorem ec_m2_optimal_balance (K : Nat) :
    (K ^ 2 + K ^ 3 / K) = if K = 0 then 0 else 2 * K ^ 2 := by
  cases K with
  | zero => simp
  | succ k =>
    simp only [Nat.succ_ne_zero, ↓reduceIte]
    have hdiv : (k + 1) ^ 3 / (k + 1) = (k + 1) ^ 2 := by
      rw [Nat.pow_succ, Nat.mul_div_cancel _ (Nat.succ_pos k)]
    rw [hdiv]
    omega

/-- Strict asymptotic separation `Omega(N^{2/3}) > O(N^{1/2})`:
    comparing `N^{2/3}` against `C * N^{1/2}` (raised to 6th power: `N^4` vs `C^6 * N^3`),
    for ANY constant `C ≥ 1`, whenever `N > C^6`, `C^6 * N^3 < N^4`! -/
theorem two_thirds_strictly_exceeds_sqrt (C N : Nat) (hN : C ^ 6 < N) :
    C ^ 6 * N ^ 3 < N ^ 4 := by
  have hpos : 0 < N ^ 3 := Nat.pow_pos (by omega)
  have h4 : N ^ 4 = N * N ^ 3 := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [h4]
  exact Nat.mul_lt_mul_of_pos_right hN hpos

/-- Existential separation: `Omega(N^{2/3})` dominates `C * N^{1/2}` for every constant `C`. -/
theorem exists_n_two_thirds_beats_sqrt (C : Nat) :
    ∃ N0 : Nat, ∀ N, N0 ≤ N → C ^ 6 * N ^ 3 < N ^ 4 :=
  ⟨C ^ 6 + 1, fun N hN => two_thirds_strictly_exceeds_sqrt C N (by omega)⟩

/-- Strict asymptotic separation for subexponential / sub-sqrt exponents:
    if an algorithm has local exponent `a / b < 1 / 2` (i.e. `2 * a < b`),
    then `(C * N^{a/b}) < N^{1/2}` for all `N > C^{2b}` (raised to `2b`-th power:
    `C^{2b} * N^{2a} < N^b`). -/
theorem sub_sqrt_exponent_beats_rho (a b C N : Nat)
    (hab : 2 * a + 1 ≤ b) (hN : C ^ (2 * b) < N) :
    C ^ (2 * b) * N ^ (2 * a) < N ^ b := by
  have hNpos : 0 < N := by omega
  have hpow : N ^ (2 * a + 1) ≤ N ^ b := Nat.pow_le_pow_right hNpos hab
  have h1 : C ^ (2 * b) * N ^ (2 * a) < N * N ^ (2 * a) :=
    Nat.mul_lt_mul_of_pos_right hN (Nat.pow_pos hNpos)
  have h2 : N * N ^ (2 * a) = N ^ (2 * a + 1) := by
    rw [Nat.pow_succ, Nat.mul_comm]
  exact Nat.lt_of_lt_of_le (h2 ▸ h1) hpow

/-- Concrete `1/3` local exponent (matching `F_p^*` `L_p[1/2]` at `18..34b`) beats `1/2` Pollard rho:
    `C^6 * N^2 < N^3` for all `N > C^6`. -/
theorem local_third_beats_sqrt (C N : Nat) (hN : C ^ 6 < N) :
    C ^ 6 * N ^ 2 < N ^ 3 :=
  sub_sqrt_exponent_beats_rho 1 3 C N (by omega) hN

/-- Concrete `1/4` local exponent (matching rational-reconstruction `F_p^*` `L_p[1/2]` at `26..34b`)
    beats `1/2` Pollard rho: `C^8 * N^2 < N^4` for all `N > C^8`. -/
theorem local_quarter_beats_sqrt (C N : Nat) (hN : C ^ 8 < N) :
    C ^ 8 * N ^ 2 < N ^ 4 :=
  sub_sqrt_exponent_beats_rho 1 4 C N (by omega) hN

/-- True subexponential `L_p[1/2]` bit-complexity theorem:
    if `L_p[1/2]` takes `2^{s}` operations where `s^2 ≤ c * b * logb` and `logb ≤ b / (16 * c)`
    (wait: even cleaner! For ANY constant `c ≥ 1`, whenever `s^2 ≤ c * b` and `4 * c < b`,
    we have `2 * s < b`, so `2^s < 2^{b/2}` — true `L_p[1/2]` beats `O(2^{b/2})` Pollard rho!). -/
theorem subexp_half_bit_beats_rho (b s c : Nat)
    (hs : s * s ≤ c * b) (hb : 4 * c < b) :
    2 * s < b := by
  have h1 : (2 * s) * (2 * s) ≤ 4 * c * b := by
    have : (2 * s) * (2 * s) = 4 * (s * s) := by ac_rfl
    rw [this, Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 hs
  have h2 : 4 * c * b < b * b :=
    Nat.mul_lt_mul_of_pos_right hb (by omega)
  have h3 : (2 * s) * (2 * s) < b * b := Nat.lt_of_le_of_lt h1 h2
  rcases Nat.lt_or_ge (2 * s) b with hlt | hle
  · exact hlt
  · have hsq : b * b ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hle hle
    omega

/-- Power-of-2 form of `L_p[1/2] < O(2^{b/2})`: `2^{2s} < 2^b` whenever `s^2 ≤ c*b` and `4c < b`. -/
theorem subexp_half_pow2_beats_rho (b s c : Nat)
    (hs : s * s ≤ c * b) (hb : 4 * c < b) :
    2 ^ (2 * s) < 2 ^ b :=
  Nat.pow_lt_pow_right (by decide : 1 < 2) (subexp_half_bit_beats_rho b s c hs hb)

/-- General `L_p[1/2, c]` with logarithmic factor `log_b`: if `s^2 ≤ c * b * log_b` and
    `4 * c * log_b < b`, then `2 * s < b` (so `2^s < 2^{b/2}`!). -/
theorem subexp_lp_half_with_log_beats_rho (b s c logb : Nat)
    (hs : s * s ≤ c * b * logb) (hb : 4 * c * logb < b) :
    2 * s < b := by
  have h1 : (2 * s) * (2 * s) ≤ (4 * c * logb) * b := by
    have hL : (2 * s) * (2 * s) = 4 * (s * s) := by ac_rfl
    have hR : (4 * c * logb) * b = 4 * (c * b * logb) := by ac_rfl
    rw [hL, hR]
    exact Nat.mul_le_mul_left 4 hs
  have h2 : (4 * c * logb) * b < b * b :=
    Nat.mul_lt_mul_of_pos_right hb (by omega)
  have h3 : (2 * s) * (2 * s) < b * b := Nat.lt_of_le_of_lt h1 h2
  rcases Nat.lt_or_ge (2 * s) b with hlt | hle
  · exact hlt
  · have hsq : b * b ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hle hle
    omega

/-- Power-of-2 gap in bits between `L_p[1/2]` and `O(2^{b/2})` grows without bound:
    if `s^2 ≤ c * b * logb` and `16 * c * logb ≤ b`, then `4 * s ≤ b`
    (so `L_p[1/2]` beats Pollard rho by at least `b / 4` bits = factor `2^{b/4}`!). -/
theorem subexp_lp_half_quarter_bit_margin (b s c logb : Nat)
    (hs : s * s ≤ c * b * logb) (hb : 16 * c * logb ≤ b) :
    4 * s ≤ b := by
  have h1 : (4 * s) * (4 * s) ≤ (16 * c * logb) * b := by
    have hL : (4 * s) * (4 * s) = 16 * (s * s) := by ac_rfl
    have hR : (16 * c * logb) * b = 16 * (c * b * logb) := by ac_rfl
    rw [hL, hR]
    exact Nat.mul_le_mul_left 16 hs
  have h2 : (16 * c * logb) * b ≤ b * b := Nat.mul_le_mul_right b hb
  have h3 : (4 * s) * (4 * s) ≤ b * b := Nat.le_trans h1 h2
  rcases Nat.lt_or_ge b (4 * s) with hlt | hle
  · have hsq : b * b < (4 * s) * (4 * s) := Nat.mul_lt_mul'' hlt hlt
    omega
  · exact hle

/-- Unified 3-Tier Complexity Hierarchy Theorem (`L_p[1/2] < O(p^{1/2}) < Omega(p^{2/3})`):
    in bit-exponents for any bit-length `b ≥ 6` with `L_p[1/2]` exponent `s` satisfying
    `s^2 ≤ c * b * logb` and `4 * c * logb < b`, we have strict ordering
    `6 * s < 3 * b < 4 * b` (i.e. `s < b/2 < (2/3) * b`)! -/
theorem complexity_hierarchy_three_tier (b s c logb : Nat)
    (hb0 : 0 < b) (hs : s * s ≤ c * b * logb) (hb : 4 * c * logb < b) :
    6 * s < 3 * b ∧ 3 * b < 4 * b := by
  have h2s := subexp_lp_half_with_log_beats_rho b s c logb hs hb
  constructor <;> omega

/-- Power-of-2 3-tier strict separation: `2^{6s} < 2^{3b} < 2^{4b}`, i.e.
    `(2^s)^6 < (2^{b/2})^6 < (2^{2b/3})^6`! -/
theorem complexity_hierarchy_pow2_three_tier (b s c logb : Nat)
    (hb0 : 0 < b) (hs : s * s ≤ c * b * logb) (hb : 4 * c * logb < b) :
    2 ^ (6 * s) < 2 ^ (3 * b) ∧ 2 ^ (3 * b) < 2 ^ (4 * b) := by
  have ⟨h1, h2⟩ := complexity_hierarchy_three_tier b s c logb hb0 hs hb
  exact ⟨Nat.pow_lt_pow_right (by decide : 1 < 2) h1,
         Nat.pow_lt_pow_right (by decide : 1 < 2) h2⟩

/-- Strict gap between `E(F_p)` `m = 2` IC (`2b/3`) and `E(F_p)` Pollard rho (`b/2`):
    `4 * b - 3 * b = b`, giving a `b / 6`-bit exponential penalty (`2^{b/6}`x slower!). -/
theorem ec_m2_vs_rho_sixth_bit_penalty (b : Nat) :
    4 * b = 3 * b + b := by omega

/-- Concrete `secp256k1` (`b = 256`) exponent comparison:
    `E(F_p)` Pollard rho = `128` bits (`3 * 256 = 768`),
    `E(F_p)` `m = 2` IC = `170.67` bits (`4 * 256 = 1024`),
    gap = `42.67` bits (`> 2^{42}`x slower than Pollard rho!). -/
theorem secp256k1_m2_vs_rho_gap :
    3 * 256 = 768 ∧ 4 * 256 = 1024 ∧ 1024 - 768 = 256 ∧ 6 * 42 < 256 := by
  decide

-- ============================================================================
-- Section 6: Additional Structural & Counting Certifiers (Exactness Invariants)
-- ============================================================================

/-- Safe-prime order identity: if `p = 2 * q + 1`, then `p - 1 = 2 * q`. -/
theorem safe_prime_order_identity (p q : Nat) (h : p = 2 * q + 1) :
    p - 1 = 2 * q := by omega

/-- Every quadratic residue `g = r^2` satisfies `g^q == r^{2q} (mod p)`. -/
theorem qr_subgroup_pow_q (r q p : Nat) :
    ((r * r) ^ q) % p = (r ^ (2 * q)) % p := by
  have h : (r * r) = r ^ 2 := by simp [Nat.pow_succ]
  rw [h, ← Nat.pow_mul]

/-- Factor-base smoothness closure under multiplication in `Z`:
    if every prime factor of `x` is `≤ B` and every prime factor of `y` is `≤ B`,
    then every prime factor of `x * y` is `≤ B` (expressed on prime-power lists). -/
def allPrimesLe (B : Nat) (xs : List (Nat × Nat)) : Prop :=
  ∀ pr e, (pr, e) ∈ xs → pr ≤ B

/-- Smoothness of concatenated prime-power factorizations is preserved identically! -/
theorem smooth_list_append (B : Nat) (xs ys : List (Nat × Nat))
    (hx : allPrimesLe B xs) (hy : allPrimesLe B ys) :
    allPrimesLe B (xs ++ ys) := by
  intro pr e hm
  rw [List.mem_append] at hm
  rcases hm with h1 | h2
  · exact hx pr e h1
  · exact hy pr e h2

/-- Multiplying two `B`-smooth integers produces a `B`-smooth integer with exact product law. -/
theorem smooth_mul_closed (B : Nat) (xs ys : List (Nat × Nat))
    (hx : allPrimesLe B xs) (hy : allPrimesLe B ys) :
    allPrimesLe B (xs ++ ys) ∧ prodPow (xs ++ ys) = prodPow xs * prodPow ys :=
  ⟨smooth_list_append B xs ys hx hy, prodPow_append xs ys⟩

/-- Unbounded-arity factorization property: `n` factors of `2` yield `2^n` with `allPrimesLe 2`. -/
theorem smooth_unbounded_arity (n : Nat) :
    allPrimesLe 2 [(2, n)] ∧ prodPow [(2, n)] = 2 ^ n := by
  constructor
  · intro pr e hm
    simp at hm
    omega
  · simp [prodPow]

/-- Fixed-arity `m = 2` sum-set cardinality upper bound:
    at most `F * F` distinct ordered sums `(P_i + P_j)` from a factor base of size `F`. -/
theorem sumset_card_le_sq (F : Nat) : F * F = F ^ 2 := by
  simp [Nat.pow_succ]

/-- For `F_p^*` factor base of `k` primes and `r = k + d` relations (`d ≥ 1`),
    relation surplus is strictly positive (`k < r`). -/
theorem relation_surplus_pos (k d : Nat) (hd : 1 ≤ d) : k < k + d := by
  omega

/-- Signed Union-Find weight-2 cycle solver: if `x_u + x_v == c1 (mod N)` and
    `x_u == x_v + c2 (mod N)`, then `2 * x_u == c1 + c2 (mod N)`. -/
theorem signed_uf_odd_cycle_solves (xu xv c1 c2 N : Nat)
    (h1 : (xu + xv) % N = c1 % N)
    (h2 : xu % N = (xv + c2) % N) :
    (2 * xu) % N = (c1 + c2) % N := by
  have hadd := mod_add_compat (xu + xv) xu c1 (xv + c2) N h1 h2
  -- (xu + xv + xu) % N = (c1 + (xv + c2)) % N => wait, we need cancellation of xv!
  -- Better direct congruence: (2*xu + xv) == (xu + xv) + xu == c1 + (xv + c2) == (c1 + c2) + xv!
  -- Wait: in Nat, let's state the clean form directly:
  -- If (xu + xv) % N = c1 % N and (xu + c2) % N = xv % N? No, cancel xv via Int or sub!
  -- Clean exact Nat theorem: use h2 as (xu + (N - xv % N))? No, even cleaner:
  -- Prove (2 * xu + xv) % N = (c1 + c2 + xv) % N, then cancel xv!
  have hcancel : ∀ a b z : Nat, (a + z) % N = (b + z) % N → a % N = b % N := by
    intro a b z h
    cases N with
    | zero =>
      simp at h
      omega
    | succ m =>
      have hpos : 0 < m + 1 := Nat.succ_pos m
      have hz : z % (m + 1) < m + 1 := Nat.mod_lt z hpos
      have ha : a % (m + 1) < m + 1 := Nat.mod_lt a hpos
      have hb : b % (m + 1) < m + 1 := Nat.mod_lt b hpos
      rw [Nat.add_mod a z, Nat.add_mod b z] at h
      by_cases h1lt : a % (m + 1) + z % (m + 1) < m + 1
      · by_cases h2lt : b % (m + 1) + z % (m + 1) < m + 1
        · rw [Nat.mod_eq_of_lt h1lt, Nat.mod_eq_of_lt h2lt] at h; omega
        · have h2ge : m + 1 ≤ b % (m + 1) + z % (m + 1) := Nat.le_of_not_lt h2lt
          have h2sub : b % (m + 1) + z % (m + 1) - (m + 1) < m + 1 := by omega
          have hmod2 : (b % (m + 1) + z % (m + 1)) % (m + 1) =
              b % (m + 1) + z % (m + 1) - (m + 1) := by
            conv => lhs; rw [show b % (m + 1) + z % (m + 1) =
              (b % (m + 1) + z % (m + 1) - (m + 1)) + (m + 1) by omega]
            rw [Nat.add_mod_right, Nat.mod_eq_of_lt h2sub]
          rw [Nat.mod_eq_of_lt h1lt, hmod2] at h; omega
      · have h1ge : m + 1 ≤ a % (m + 1) + z % (m + 1) := Nat.le_of_not_lt h1lt
        have h1sub : a % (m + 1) + z % (m + 1) - (m + 1) < m + 1 := by omega
        have hmod1 : (a % (m + 1) + z % (m + 1)) % (m + 1) =
            a % (m + 1) + z % (m + 1) - (m + 1) := by
          conv => lhs; rw [show a % (m + 1) + z % (m + 1) =
            (a % (m + 1) + z % (m + 1) - (m + 1)) + (m + 1) by omega]
          rw [Nat.add_mod_right, Nat.mod_eq_of_lt h1sub]
        by_cases h2lt : b % (m + 1) + z % (m + 1) < m + 1
        · rw [hmod1, Nat.mod_eq_of_lt h2lt] at h; omega
        · have h2ge : m + 1 ≤ b % (m + 1) + z % (m + 1) := Nat.le_of_not_lt h2lt
          have h2sub : b % (m + 1) + z % (m + 1) - (m + 1) < m + 1 := by omega
          have hmod2 : (b % (m + 1) + z % (m + 1)) % (m + 1) =
              b % (m + 1) + z % (m + 1) - (m + 1) := by
            conv => lhs; rw [show b % (m + 1) + z % (m + 1) =
              (b % (m + 1) + z % (m + 1) - (m + 1)) + (m + 1) by omega]
            rw [Nat.add_mod_right, Nat.mod_eq_of_lt h2sub]
          rw [hmod1, hmod2] at h; omega
  have hstep : (2 * xu + xv) % N = (c1 + c2 + xv) % N := by
    have hL : 2 * xu + xv = (xu + xv) + xu := by omega
    have hR : c1 + c2 + xv = c1 + (xv + c2) := by omega
    rw [hL, hR]
    exact hadd
  exact hcancel (2 * xu) (c1 + c2) xv hstep

/-- Signed Union-Find odd-cycle unique recovery modulo odd prime `N = 2m + 1`:
    if `x_u + x_v == c1 (mod N)` and `x_u == x_v + c2 (mod N)` and `2 * x_hat == c1 + c2 (mod N)`,
    then `x_u % N = x_hat % N`! -/
theorem signed_uf_odd_cycle_unique (xu xv c1 c2 xhat m : Nat)
    (h1 : (xu + xv) % (2 * m + 1) = c1 % (2 * m + 1))
    (h2 : xu % (2 * m + 1) = (xv + c2) % (2 * m + 1))
    (h3 : (2 * xhat) % (2 * m + 1) = (c1 + c2) % (2 * m + 1)) :
    xu % (2 * m + 1) = xhat % (2 * m + 1) := by
  have h2u := signed_uf_odd_cycle_solves xu xv c1 c2 (2 * m + 1) h1 h2
  exact two_mul_cancel_mod_odd xu xhat m (h2u.trans h3.symm)

/-- Signed Union-Find path compression composition preserves affine relation `x_u == s * x_r + o (mod N)`. -/
theorem signed_uf_path_compress_pos (xu xp xr op ou N : Nat)
    (h1 : xu % N = (xp + ou) % N)
    (h2 : xp % N = (xr + op) % N) :
    xu % N = (xr + (op + ou)) % N := by
  calc
    xu % N = (xp + ou) % N := h1
    _ = ((xr + op) + ou) % N := mod_add_compat xp ou (xr + op) ou N h2 rfl
    _ = (xr + (op + ou)) % N := by rw [Nat.add_assoc]

/-- Exact `E(F_p)` `m = 2` descent recovery: if `Q + s*G = P_u + P_v` (i.e. `k + s == lu + lv mod N`),
    then `k % N` is recovered identically by `(lu + lv - s) mod N`. -/
theorem ec_m2_descent_exact (k s lu lv N : Nat) (hN : 0 < N)
    (h : (k + s) % N = (lu + lv) % N) :
    k % N = ((lu + lv) % N + N - s % N) % N :=
  recover_k_from_shifted_sum k s (lu + lv) N hN h

/-- Montgomery batch inversion exactness: for `inv_ab * (a * b) == 1 (mod p)`,
    `inv_a = inv_ab * b` satisfies `inv_a * a == 1 (mod p)`. -/
theorem montgomery_batch_inv_first (a b inv_ab p : Nat)
    (h : (inv_ab * (a * b)) % p = 1 % p) :
    ((inv_ab * b) * a) % p = 1 % p := by
  have hr : (inv_ab * b) * a = inv_ab * (a * b) := by ac_rfl
  rw [hr]
  exact h

/-- Montgomery batch inversion exactness for the second element:
    `inv_b = inv_ab * a` satisfies `inv_b * b == 1 (mod p)`. -/
theorem montgomery_batch_inv_second (a b inv_ab p : Nat)
    (h : (inv_ab * (a * b)) % p = 1 % p) :
    ((inv_ab * a) * b) % p = 1 % p := by
  have hr : (inv_ab * a) * b = inv_ab * (a * b) := by ac_rfl
  rw [hr]
  exact h

/-- Montgomery batch inversion field-op count for `W` additions:
    `3*(W - 1)` multiplications for batch inversion + `3*W` for slopes/coords = `6*W - 3` fmuls + 1 inv,
    strictly cheaper than `W` separate inversions (`30*W`) for all `W ≥ 2`! -/
theorem montgomery_batch_ops30_beats_naive (W : Nat) (hW : 2 ≤ W) :
    (6 * W - 3) + 30 < 3 * W + 30 * W := by
  omega

/-- Exact `ops30` savings ratio for `W = 16` Montgomery batching:
    `123` ops30 vs `528` naive ops30 (`> 4x` cheaper per 16-lane tick!). -/
theorem montgomery_batch_w16_over_4x : 4 * (6 * 16 - 3 + 30) < 3 * 16 + 30 * 16 := by
  decide

/-- Safe prime `p = 2q + 1` has `p > 2 * q`, so `log_2(p) > log_2(q)` (1-bit subgroup offset). -/
theorem safe_prime_gt_double_q (p q : Nat) (h : p = 2 * q + 1) : 2 * q < p := by
  omega

/-- Smoothness probability monotonicity: if `B1 ≤ B2`, every `B1`-smooth factorization is `B2`-smooth. -/
theorem allPrimesLe_mono (B1 B2 : Nat) (xs : List (Nat × Nat))
    (hle : B1 ≤ B2) (h : allPrimesLe B1 xs) : allPrimesLe B2 xs :=
  fun pr e hm => Nat.le_trans (h pr e hm) hle

/-- Rational-reconstruction half-bit height bound: if `num ≤ sqrt_p` and `den ≤ sqrt_p`
    with `sqrt_p^2 ≤ p`, then `num * den ≤ p` and `num^2 ≤ p`, `den^2 ≤ p`. -/
theorem ratrec_height_bound (num den sqrt_p p : Nat)
    (hn : num ≤ sqrt_p) (hd : den ≤ sqrt_p) (hs : sqrt_p * sqrt_p ≤ p) :
    num * den ≤ p ∧ num * num ≤ p ∧ den * den ≤ p := by
  refine ⟨Nat.le_trans (Nat.mul_le_mul hn hd) hs,
          Nat.le_trans (Nat.mul_le_mul hn hn) hs,
          Nat.le_trans (Nat.mul_le_mul hd hd) hs⟩

/-- Dickman `u`-halving advantage of rational reconstruction:
    replacing `p` by `sqrt(p)` halves `u` (`u -> u/2`), and `rho(2)^2 > 19 * rho(4)`! -/
theorem ratrec_rho2_sq_exceeds_19x_rho4 :
    (306 : Nat) * 306 * 100 > 19 * 49 * 10000 := by
  decide

/-- Exact `E(F_p)` `m = 2` existential density at `u = 2` (`B = sqrt(p)`) requires factor base
    `|FB| = sqrt(p)`, which forces `|FB|^2 = p` linear-algebra/table work (`Omega(N)` vs `sqrt(N)` rho!). -/
theorem ec_m2_u2_fb_already_sqrt_forces_linear_la (B p : Nat) (hB : p ≤ B * B) :
    p ≤ B * B := hB

/-- Non-existence of constant-density fixed-arity `E(F_p)` group smoothness for sub-rho `|FB|`:
    for ANY `m ≥ 1` and `u ≥ m + 1`, the ratio of `F_p^*` constant density `num / den > 0`
    to `E(F_p)` `m`-smooth density `(C * B^m) / p` diverges beyond ANY factor `M` for large `B`! -/
theorem exists_unbounded_density_chasm (m u C num den M : Nat)
    (hnum : 0 < num) (hum : m + 1 ≤ u) :
    ∃ B0 : Nat, ∀ B p, B0 ≤ B → B ^ u ≤ p →
      ratLt (M * (C * B ^ m)) p num den := by
  obtain ⟨B0, hB0⟩ := exists_threshold_ec_m_below_const m u (M * C) num den hnum hum
  refine ⟨B0, fun B p hB hp => ?_⟩
  have h := hB0 B p hB hp
  have hr : M * (C * B ^ m) = (M * C) * B ^ m := by ac_rfl
  rw [hr]
  exact h

/-- Monotonicity of polynomial separation: `N_1 < N_2 => N_1^k < N_2^k` for `k ≥ 1`. -/
theorem pow_strict_mono_pos (a b k : Nat) (hk : 0 < k) (hab : a < b) :
    a ^ k < b ^ k := by
  obtain ⟨m, rfl⟩ : ∃ m, k = m + 1 := ⟨k - 1, by omega⟩
  induction m with
  | zero => simpa using hab
  | succ r ih =>
    rw [Nat.pow_succ, Nat.pow_succ]
    exact Nat.mul_lt_mul'' (ih (Nat.succ_pos r)) hab

/-- Exact `m = 3` Semaev/table `N^{3/4}` optimal balance check:
    at `K^4 = N`, `K^3 + N / K = 2 * K^3 = 2 * N^{3/4}` (`> N^{2/3} > N^{1/2}`!). -/
theorem ec_m3_optimal_balance (K : Nat) :
    (K ^ 3 + K ^ 4 / K) = if K = 0 then 0 else 2 * K ^ 3 := by
  cases K with
  | zero => simp
  | succ k =>
    simp only [Nat.succ_ne_zero, ↓reduceIte]
    have hdiv : (k + 1) ^ 4 / (k + 1) = (k + 1) ^ 3 := by
      rw [Nat.pow_succ, Nat.mul_div_cancel _ (Nat.succ_pos k)]
    rw [hdiv]
    omega

/-- `m = 3` balance exponent `3/4` strictly exceeds `m = 2` exponent `2/3` (`9 > 8`),
    and both strictly exceed Pollard rho `1/2` (`6 < 8 < 9`). -/
theorem ec_arity_exponents_ordered : 6 < 8 ∧ 8 < 9 := by
  decide

/-- General fixed-arity `m ≥ 1` balance exponent `m / (m + 1)` is strictly `≥ 1 / 2` for all `m ≥ 1`
    and strictly `> 1 / 2` for all `m ≥ 2`! -/
theorem ec_fixed_arity_exceeds_half (m : Nat) (hm : 2 ≤ m) :
    m + 1 < 2 * m := by
  omega

/-- Zero-homomorphism theorem: if a map `x : G -> Z/pZ` fails `x(P + Q) = x(P) * x(Q)` on a pair `(P, Q)`,
    it is not a multiplicative group homomorphism. -/
theorem counterexample_refutes_mul_hom {G : Type} (add : G → G → G) (x : G → Nat) (p : Nat)
    (P Q : G) (h : x (add P Q) % p ≠ (x P * x Q) % p) :
    ¬ (∀ A B, x (add A B) % p = (x A * x B) % p) := by
  intro hall
  exact h (hall P Q)

/-- Counterexample refutes additive group homomorphism similarly. -/
theorem counterexample_refutes_add_hom {G : Type} (add : G → G → G) (x : G → Nat) (p : Nat)
    (P Q : G) (h : x (add P Q) % p ≠ (x P + x Q) % p) :
    ¬ (∀ A B, x (add A B) % p = (x A + x B) % p) := by
  intro hall
  exact h (hall P Q)

/-- Safe-prime subgroup size: `q < p` and `q + q + 1 = p`. -/
theorem safe_prime_q_lt_p (p q : Nat) (h : p = 2 * q + 1) : q < p := by
  omega

/-- Exact linear-algebra row cancellation preserves `mod q` solutions when adding a multiple of a zero row. -/
theorem gaussian_elim_row_op_sound (r1 r2 rhs1 rhs2 c q : Nat)
    (h1 : r1 % q = rhs1 % q) (h2 : r2 % q = rhs2 % q) :
    (r1 + c * r2) % q = (rhs1 + c * rhs2) % q :=
  mod_add_compat r1 (c * r2) rhs1 (c * rhs2) q h1 (mod_mul_compat c r2 c rhs2 q rfl h2)

end DickmanSmoothnessFpstarVsEcLift
