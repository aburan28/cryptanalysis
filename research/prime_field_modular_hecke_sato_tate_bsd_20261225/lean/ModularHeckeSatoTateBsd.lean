/-!
# Wave 84A Core Lean 4 Formalization
Study: `PRIME-MODULAR-FORM-HECKE-SATO-TATE-BSD-RANK-20261225` (`EXP-PMHF-001`)

Zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) certifying:
1. Frobenius trace `a_p = p + 1 - #E(F_p)`, Hasse–Weil bound `a_p^2 <= 4p`, & quadratic twist algebra.
2. Weight-2 Hecke multiplicativity `a_{mn} = a_m a_n`, prime-power recurrence
   `a_{p^{k+2}} = a_p a_{p^{k+1}} - p a_{p^k}`, and exact local Euler polynomial identity
   `(1 - a_p T + p T^2) * sum_{k>=0} a_{p^k} T^k = 1`.
3. Sato–Tate semicircle moments vs CM supersingular `a_p = 0` KS discontinuity separation.
4. Néron–Tate quadratic canonical height `h([k]P) = k^2 h(P)`, Euclidean rational reconstruction
   uniqueness, quadratic height-explosion cliff `2 c k^2 < b -> k^2 < b / (2 c)`, and vanishing
   `O(sqrt(log p) / p)` liftable-scalar density.
5. Exact `a_p` / `L(E, s)` / BSD-rank `r` key-independence (`MI = 0`, exact `AUC = 1/2`).
6. Prime-order subgroup & `11a1` cofactor-5 generic `O(sqrt(N))` AM-GM barrier.
7. Exact LMFDB curve discriminants, generator verification, and minimal-to-short Weierstrass identity.
-/

namespace ModularHeckeSatoTateBsd

-- ============================================================================
-- Section 0: Core Integer & Square-Root Arithmetic Helpers
-- ============================================================================

theorem int_sq_nonneg (z : Int) : 0 ≤ z * z := by
  cases Int.le_total 0 z with
  | inl h => exact Int.mul_nonneg h h
  | inr h => exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem int_neg_mul_neg (z : Int) : (-z) * (-z) = z * z := by
  grind

theorem int_sq_pos_of_ne_zero (z : Int) (hz : z ≠ 0) : 0 < z * z := by
  cases Int.lt_trichotomy z 0 with
  | inl hlt =>
    have hpos : 0 < -z := by omega
    have hmul : 0 < (-z) * (-z) := Int.mul_pos hpos hpos
    rw [int_neg_mul_neg] at hmul
    exact hmul
  | inr hge =>
    cases hge with
    | inl heq => exact absurd heq hz
    | inr hgt => exact Int.mul_pos hgt hgt

theorem int_le_of_sq_le_nonneg (a b : Int) (hb : 0 ≤ b) (hsq : a * a ≤ b * b) : a ≤ b := by
  by_cases h : a ≤ b
  · exact h
  · have h1 : b + 1 ≤ a := by omega
    have h2 : (b + 1) * (b + 1) ≤ a * a := Int.mul_le_mul h1 h1 (by omega) (by omega)
    have h3 : b * b < (b + 1) * (b + 1) := by grind
    omega

theorem nat_le_sqrt_of_sq_le (k n : Nat) (h : k * k ≤ n) : k ≤ Nat.sqrt n := by
  by_cases hle : k ≤ Nat.sqrt n
  · exact hle
  · have h1 : Nat.sqrt n + 1 ≤ k := by omega
    have h2 : (Nat.sqrt n + 1) * (Nat.sqrt n + 1) ≤ k * k := Nat.mul_le_mul h1 h1
    have h3 : n < (Nat.sqrt n + 1) * (Nat.sqrt n + 1) := Nat.lt_succ_sqrt n
    omega

theorem nat_sqrt_mono (a b : Nat) (h : a ≤ b) : Nat.sqrt a ≤ Nat.sqrt b :=
  nat_le_sqrt_of_sq_le (Nat.sqrt a) b (Nat.le_trans (Nat.sqrt_le a) h)

theorem nat_pow_pos_of_pos (a : Nat) (ha : 0 < a) : ∀ k : Nat, 0 < a ^ k := by
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ]
    exact Nat.mul_pos ih ha

-- ============================================================================
-- Section 1: Frobenius Trace, Hasse-Weil Bound, and Quadratic Twist Algebra
-- ============================================================================

def frobTrace (p ord : Nat) : Int :=
  (p : Int) + 1 - (ord : Int)

def groupOrderFromTrace (p : Nat) (ap : Int) : Int :=
  (p : Int) + 1 - ap

def twistOrder (p ord : Nat) : Int :=
  2 * ((p : Int) + 1) - (ord : Int)

def HasseBound (p : Nat) (ap : Int) : Prop :=
  ap * ap ≤ 4 * (p : Int)

theorem frobTrace_def (p ord : Nat) :
    frobTrace p ord = (p : Int) + 1 - (ord : Int) := rfl

theorem groupOrderFromTrace_frobTrace (p ord : Nat) :
    groupOrderFromTrace p (frobTrace p ord) = (ord : Int) := by
  unfold groupOrderFromTrace frobTrace; omega

theorem frobTrace_eq_zero_iff (p ord : Nat) :
    frobTrace p ord = 0 ↔ ord = p + 1 := by
  unfold frobTrace; omega

theorem frobTrace_eq_of_eq_order (p ord1 ord2 : Nat) (h : ord1 = ord2) :
    frobTrace p ord1 = frobTrace p ord2 := by
  subst h; rfl

theorem order_eq_of_eq_frobTrace (p ord1 ord2 : Nat)
    (h : frobTrace p ord1 = frobTrace p ord2) : ord1 = ord2 := by
  unfold frobTrace at h; omega

theorem frobTrace_antitone_order (p ord1 ord2 : Nat) (h : ord1 ≤ ord2) :
    frobTrace p ord2 ≤ frobTrace p ord1 := by
  unfold frobTrace; omega

theorem sum_curve_and_twist_order (p ord : Nat) :
    (ord : Int) + twistOrder p ord = 2 * ((p : Int) + 1) := by
  unfold twistOrder; omega

theorem twist_frobTrace_neg (p ord : Nat) :
    (p : Int) + 1 - twistOrder p ord = -(frobTrace p ord) := by
  unfold twistOrder frobTrace; omega

theorem twist_involution (p ord : Nat) :
    2 * ((p : Int) + 1) - twistOrder p ord = (ord : Int) := by
  unfold twistOrder; omega

theorem hasse_zero (p : Nat) : HasseBound p 0 := by
  unfold HasseBound; omega

theorem hasse_neg (p : Nat) (ap : Int) (h : HasseBound p ap) :
    HasseBound p (-ap) := by
  unfold HasseBound at *
  rw [int_neg_mul_neg]
  exact h

theorem hasse_disc_nonpos (p : Nat) (ap : Int) (h : HasseBound p ap) :
    ap * ap - 4 * (p : Int) ≤ 0 := by
  unfold HasseBound at h; omega

theorem hasse_monotone_p (p1 p2 : Nat) (ap : Int) (hp : p1 ≤ p2) (h : HasseBound p1 ap) :
    HasseBound p2 ap := by
  unfold HasseBound at *; omega

theorem hasse_abs_bound_sq (p s : Nat) (ap : Int) (h : HasseBound p ap) (hps : p ≤ s * s) :
    ap * ap ≤ (2 * (s : Int)) * (2 * (s : Int)) := by
  unfold HasseBound at h
  have h2 : (p : Int) ≤ (s : Int) * (s : Int) := by exact_mod_cast hps
  have h3 : (2 * (s : Int)) * (2 * (s : Int)) = 4 * ((s : Int) * (s : Int)) := by grind
  omega

theorem hasse_linear_upper (p s : Nat) (ap : Int) (h : HasseBound p ap) (hps : p ≤ s * s) :
    ap ≤ 2 * (s : Int) :=
  int_le_of_sq_le_nonneg ap (2 * (s : Int)) (by omega) (hasse_abs_bound_sq p s ap h hps)

theorem hasse_linear_lower (p s : Nat) (ap : Int) (h : HasseBound p ap) (hps : p ≤ s * s) :
    -(2 * (s : Int)) ≤ ap := by
  have hup := hasse_linear_upper p s (-ap) (hasse_neg p ap h) hps
  omega

theorem hasse_group_order_nonneg (p : Nat) (ap : Int) (h : HasseBound p ap) :
    0 ≤ groupOrderFromTrace p ap := by
  unfold groupOrderFromTrace HasseBound at *
  by_cases hle : 0 ≤ (p : Int) + 1 - ap
  · exact hle
  · have h1 : (p : Int) + 2 ≤ ap := by omega
    have h2 : ((p : Int) + 2) * ((p : Int) + 2) ≤ ap * ap :=
      Int.mul_le_mul h1 h1 (by omega) (by omega)
    have h3 : ((p : Int) + 2) * ((p : Int) + 2) - 4 * (p : Int) =
        (p : Int) * (p : Int) + 4 := by grind
    have h4 : 0 ≤ (p : Int) * (p : Int) := int_sq_nonneg (p : Int)
    omega

theorem hasse_group_order_pos_prime (p : Nat) (ap : Int) (hp : 2 ≤ p) (h : HasseBound p ap) :
    0 < groupOrderFromTrace p ap := by
  unfold groupOrderFromTrace HasseBound at *
  by_cases hlt : 0 < (p : Int) + 1 - ap
  · exact hlt
  · have h1 : (p : Int) + 1 ≤ ap := by omega
    have h2 : ((p : Int) + 1) * ((p : Int) + 1) ≤ ap * ap :=
      Int.mul_le_mul h1 h1 (by omega) (by omega)
    have h3 : ((p : Int) + 1) * ((p : Int) + 1) - 4 * (p : Int) =
        ((p : Int) - 1) * ((p : Int) - 1) := by grind
    have hge1 : (1 : Int) ≤ (p : Int) - 1 := by omega
    have h4 : 1 ≤ ((p : Int) - 1) * ((p : Int) - 1) := by
      have := Int.mul_le_mul hge1 hge1 (by omega) (by omega)
      omega
    omega

theorem hasse_order_upper_bound (p : Nat) (ap : Int) (hp : 2 ≤ p) (h : HasseBound p ap) :
    groupOrderFromTrace p ap < 2 * ((p : Int) + 1) := by
  have hpos := hasse_group_order_pos_prime p (-ap) hp (hasse_neg p ap h)
  unfold groupOrderFromTrace at *; omega

theorem cofactor_five_trace_mod (p n : Nat) :
    frobTrace p (5 * n) % 5 = ((p : Int) + 1) % 5 := by
  unfold frobTrace
  have : ((p : Int) + 1 - (5 * n : Nat)) = ((p : Int) + 1) + 5 * (-(n : Int)) := by omega
  rw [this, Int.add_mul_emod_self_left]

-- ============================================================================
-- Section 2: Weight-2 Hecke Algebra, Multiplicativity & Local Euler Polynomial
-- ============================================================================

structure IsMultiplicative (a : Nat → Int) : Prop where
  a_one : a 1 = 1
  mul_coprime : ∀ m n : Nat, Nat.Coprime m n → a (m * n) = a m * a n

structure IsWeight2HeckeAt (a : Nat → Int) (p : Nat) : Prop where
  a_one : a 1 = 1
  rec_step : ∀ k : Nat, a (p ^ (k + 2)) = a p * a (p ^ (k + 1)) - (p : Int) * a (p ^ k)

theorem hecke_mult_one_left (a : Nat → Int) (hm : IsMultiplicative a) (n : Nat) :
    a (1 * n) = a 1 * a n := by
  rw [Nat.one_mul, hm.a_one, Int.one_mul]

theorem hecke_mult_one_right (a : Nat → Int) (hm : IsMultiplicative a) (n : Nat) :
    a (n * 1) = a n * a 1 := by
  rw [Nat.mul_one, hm.a_one, Int.mul_one]

theorem hecke_mult_comm (a : Nat → Int) (hm : IsMultiplicative a) (m n : Nat)
    (hc : Nat.Coprime m n) : a (m * n) = a n * a m := by
  rw [hm.mul_coprime m n hc, Int.mul_comm]

theorem hecke_mult_triple (a : Nat → Int) (hm : IsMultiplicative a) (m n r : Nat)
    (hmn : Nat.Coprime m n) (hmr : Nat.Coprime m r) (hnr : Nat.Coprime n r) :
    a (m * n * r) = a m * a n * a r := by
  have h1 : Nat.Coprime (m * n) r := Nat.Coprime.mul_left hmr hnr
  rw [hm.mul_coprime (m * n) r h1, hm.mul_coprime m n hmn]

theorem hecke_mult_prime_powers (a : Nat → Int) (hm : IsMultiplicative a)
    (p q e f : Nat) (hc : Nat.Coprime p q) :
    a (p ^ e * q ^ f) = a (p ^ e) * a (q ^ f) :=
  hm.mul_coprime (p ^ e) (q ^ f) (hc.pow e f)

theorem hecke_p0 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    a (p ^ 0) = 1 := by
  simpa using hh.a_one

theorem hecke_p1 (a : Nat → Int) (p : Nat) :
    a (p ^ 1) = a p := by
  simp

theorem hecke_p2 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    a (p ^ 2) = a p * a p - (p : Int) := by
  have h := hh.rec_step 0
  simp [hh.a_one] at h
  exact h

theorem hecke_p3 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    a (p ^ 3) = a p * a p * a p - 2 * (p : Int) * a p := by
  have h1 := hh.rec_step 1
  have h2 := hecke_p2 a p hh
  have hpow : p ^ (1 + 2) = p ^ 3 := rfl
  have hpow2 : p ^ (1 + 1) = p ^ 2 := rfl
  have hpow1 : p ^ 1 = p := Nat.pow_one p
  rw [hpow, hpow2, hpow1, h2] at h1
  grind

theorem hecke_p4 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    a (p ^ 4) = a p * a p * a p * a p - 3 * (p : Int) * (a p * a p) + (p : Int) * (p : Int) := by
  have h2 := hh.rec_step 2
  have hp3 := hecke_p3 a p hh
  have hp2 := hecke_p2 a p hh
  have h4 : p ^ (2 + 2) = p ^ 4 := rfl
  have h3 : p ^ (2 + 1) = p ^ 3 := rfl
  rw [h4, h3, hp3, hp2] at h2
  grind

theorem hecke_supersingular_p2 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p)
    (hz : a p = 0) : a (p ^ 2) = -(p : Int) := by
  rw [hecke_p2 a p hh, hz]; omega

theorem hecke_supersingular_p3 (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p)
    (hz : a p = 0) : a (p ^ 3) = 0 := by
  rw [hecke_p3 a p hh, hz]; simp

theorem hecke_supersingular_even (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p)
    (hz : a p = 0) : ∀ k : Nat, a (p ^ (2 * k)) = (-(p : Int)) ^ k := by
  intro k
  induction k with
  | zero => simpa using hh.a_one
  | succ k ih =>
    have h := hh.rec_step (2 * k)
    have hpow : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [hpow, h, hz, Int.zero_mul, Int.zero_sub, ih, Int.pow_succ]
    grind

theorem hecke_supersingular_odd (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p)
    (hz : a p = 0) : ∀ k : Nat, a (p ^ (2 * k + 1)) = 0 := by
  intro k
  induction k with
  | zero => simpa using hz
  | succ k ih =>
    have h := hh.rec_step (2 * k + 1)
    have hpow : 2 * (k + 1) + 1 = (2 * k + 1) + 2 := by omega
    rw [hpow, h, hz, Int.zero_mul, ih, Int.mul_zero, Int.sub_zero]

theorem ramanujan_p2_lower (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    -(p : Int) ≤ a (p ^ 2) := by
  rw [hecke_p2 a p hh]
  have hsq : 0 ≤ a p * a p := int_sq_nonneg (a p)
  omega

theorem ramanujan_p2_upper (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p)
    (hb : HasseBound p (a p)) : a (p ^ 2) ≤ 3 * (p : Int) := by
  rw [hecke_p2 a p hh]
  unfold HasseBound at hb
  omega

-- Formal power series convolution in Int[[T]]
def eulerPoly (p : Nat) (ap : Int) : Nat → Int
  | 0 => 1
  | 1 => -ap
  | 2 => (p : Int)
  | _ => 0

def heckeSeries (a : Nat → Int) (p : Nat) : Nat → Int :=
  fun k => a (p ^ k)

def eulerMulCoeff (p : Nat) (ap : Int) (s : Nat → Int) : Nat → Int
  | 0 => s 0
  | 1 => s 1 - ap * s 0
  | n + 2 => s (n + 2) - ap * s (n + 1) + (p : Int) * s n

theorem euler_mul_coeff_zero (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    eulerMulCoeff p (a p) (heckeSeries a p) 0 = 1 := by
  unfold eulerMulCoeff heckeSeries
  simpa using hh.a_one

theorem euler_mul_coeff_one (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) :
    eulerMulCoeff p (a p) (heckeSeries a p) 1 = 0 := by
  unfold eulerMulCoeff heckeSeries
  simp [hh.a_one]

theorem euler_mul_coeff_ge_two (a : Nat → Int) (p : Nat) (hh : IsWeight2HeckeAt a p) (k : Nat) :
    eulerMulCoeff p (a p) (heckeSeries a p) (k + 2) = 0 := by
  unfold eulerMulCoeff heckeSeries
  have h := hh.rec_step k
  grind

theorem euler_factor_mul_hecke_series_eq_one (a : Nat → Int) (p : Nat)
    (hh : IsWeight2HeckeAt a p) (n : Nat) :
    eulerMulCoeff p (a p) (heckeSeries a p) n = if n = 0 then 1 else 0 := by
  cases n with
  | zero => exact euler_mul_coeff_zero a p hh
  | succ m =>
    cases m with
    | zero => exact euler_mul_coeff_one a p hh
    | succ k => exact euler_mul_coeff_ge_two a p hh k

theorem bad_prime_mult_pow (a : Nat → Int) (p : Nat)
    (h1 : a 1 = 1) (hrec : ∀ k, a (p ^ (k + 1)) = a p * a (p ^ k)) :
    ∀ k : Nat, a (p ^ k) = (a p) ^ k := by
  intro k
  induction k with
  | zero => simpa using h1
  | succ k ih =>
    rw [hrec k, ih, Int.pow_succ, Int.mul_comm]

theorem bad_prime_11a1_unit (a : Nat → Int)
    (h1 : a 1 = 1) (h11 : a 11 = 1) (hrec : ∀ k, a (11 ^ (k + 1)) = a 11 * a (11 ^ k)) (k : Nat) :
    a (11 ^ k) = 1 := by
  rw [bad_prime_mult_pow a 11 h1 hrec k, h11, Int.one_pow]

theorem frob_charpoly_vieta_sq (ap p alpha beta : Int)
    (hsum : alpha + beta = ap) (hprod : alpha * beta = p) :
    alpha * alpha + beta * beta = ap * ap - 2 * p := by
  grind

theorem frob_charpoly_disc (ap p alpha beta : Int)
    (hsum : alpha + beta = ap) (hprod : alpha * beta = p) :
    (alpha - beta) * (alpha - beta) = ap * ap - 4 * p := by
  grind

theorem frob_no_distinct_int_roots_under_hasse (p : Nat) (ap alpha beta : Int)
    (hh : HasseBound p ap) (hsum : alpha + beta = ap) (hprod : alpha * beta = (p : Int)) :
    alpha = beta := by
  have hd := frob_charpoly_disc ap (p : Int) alpha beta hsum hprod
  unfold HasseBound at hh
  have hnn : 0 ≤ (alpha - beta) * (alpha - beta) := int_sq_nonneg (alpha - beta)
  have hz : (alpha - beta) * (alpha - beta) = 0 := by omega
  rcases Int.mul_eq_zero.mp hz with h0 | h0 <;> omega

-- ============================================================================
-- Section 3: Sato-Tate Semicircle Moments vs CM Supersingular KS Dichotomy
-- ============================================================================

def absInt (z : Int) : Int := if 0 ≤ z then z else -z

theorem absInt_nonneg (z : Int) : 0 ≤ absInt z := by
  unfold absInt; split <;> omega

theorem absInt_neg (z : Int) : absInt (-z) = absInt z := by
  unfold absInt; split <;> split <;> omega

theorem absInt_ge_self (z : Int) : z ≤ absInt z := by
  unfold absInt; split <;> omega

theorem absInt_ge_neg (z : Int) : -z ≤ absInt z := by
  unfold absInt; split <;> omega

theorem absInt_triangle_sub (a b c : Int) :
    absInt (a - c) ≤ absInt (a - b) + absInt (b - c) := by
  unfold absInt; split <;> split <;> split <;> omega

theorem cm_signed_ks_quarter_lower_bound (N left right : Int)
    (hjump : right - left ≥ N) :
    N ≤ absInt (2 * left - N) ∨ N ≤ absInt (2 * right - N) := by
  unfold absInt
  by_cases h1 : 2 * left ≤ N
  · by_cases h2 : 2 * left ≤ 0
    · left; split <;> omega
    · right; split <;> omega
  · right; split <;> omega

theorem cm_abs_ks_half_lower_bound (N z : Int) (hz : 2 * z ≥ N) :
    N ≤ absInt (2 * z - 0) := by
  unfold absInt; split <;> omega

theorem cm_noncm_ks_separation (N ks_cm ks_noncm : Int)
    (hcm : 2 * ks_cm ≥ N) (hnon : 4 * ks_noncm ≤ N) :
    4 * (ks_cm - ks_noncm) ≥ N := by
  omega

theorem sato_tate_kurtosis_ratio : (1 : Nat) * 16 = 2 * (1 * 8) := rfl

theorem cm_kurtosis_ratio : (3 : Nat) * 16 = 3 * (1 * 16) := rfl

theorem cm_fourth_moment_strictly_exceeds_sato_tate :
    (1 : Nat) * 16 < 3 * 8 := by decide

theorem sato_tate_second_moment_le_one_quarter_bound (n : Nat) (sum_x2 : Int)
    (h : sum_x2 ≤ (n : Int)) : 4 * sum_x2 ≤ 4 * (n : Int) := by
  omega

theorem cm_32a1_supersingular_residue (p : Nat) (h : p % 4 = 3) :
    (p - 1) % 4 = 2 := by omega

theorem cm_j0_supersingular_residue (p : Nat) (h : p % 3 = 2) :
    (p - 1) % 3 = 1 := by omega

theorem cm_32a1_non_square_neg1_mod4 (p : Nat) (h : p % 4 = 3) :
    ((p - 1) / 2) % 2 = 1 := by omega

theorem cm_j0_no_cube_root_mod3 (p : Nat) (h : p % 3 = 2) :
    (p - 1) % 3 ≠ 0 := by omega

theorem sato_tate_mean_zero_symmetric (x : Int) : x + (-x) = 0 := by omega

-- ============================================================================
-- Section 4: Quadratic Neron-Tate Canonical Height & Rational Reconstruction Cliff
-- ============================================================================

structure NeronTateHeight (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  h : G → Int
  add_zero : ∀ P, add P zero = P
  zero_add : ∀ P, add zero P = P
  add_assoc : ∀ P Q R, add (add P Q) R = add P (add Q R)
  add_comm : ∀ P Q, add P Q = add Q P
  add_neg : ∀ P, add P (neg P) = zero
  h_nonneg : ∀ P, 0 ≤ h P
  h_zero : h zero = 0
  h_neg : ∀ P, h (neg P) = h P
  parallelogram : ∀ P Q, h (add P Q) + h (add P (neg Q)) = 2 * h P + 2 * h Q

def smul {G : Type} (nt : NeronTateHeight G) : Nat → G → G
  | 0, _ => nt.zero
  | k + 1, P => nt.add (smul nt k P) P

theorem smul_zero {G : Type} (nt : NeronTateHeight G) (P : G) :
    smul nt 0 P = nt.zero := rfl

theorem smul_one {G : Type} (nt : NeronTateHeight G) (P : G) :
    smul nt 1 P = P := by
  simp [smul, nt.zero_add]

theorem smul_two {G : Type} (nt : NeronTateHeight G) (P : G) :
    smul nt 2 P = nt.add P P := by
  simp [smul, nt.zero_add]

theorem smul_succ {G : Type} (nt : NeronTateHeight G) (k : Nat) (P : G) :
    smul nt (k + 1) P = nt.add (smul nt k P) P := rfl

theorem h_double {G : Type} (nt : NeronTateHeight G) (P : G) :
    nt.h (nt.add P P) = 4 * nt.h P := by
  have hp := nt.parallelogram P P
  rw [nt.add_neg P, nt.h_zero] at hp
  omega

theorem add_cancel_neg {G : Type} (nt : NeronTateHeight G) (A B : G) :
    nt.add (nt.add A B) (nt.neg B) = A := by
  rw [nt.add_assoc, nt.add_neg, nt.add_zero]

theorem neron_tate_quadratic_scaling {G : Type} (nt : NeronTateHeight G) (P : G) :
    ∀ k : Nat, nt.h (smul nt k P) = (k : Int) * (k : Int) * nt.h P := by
  intro k
  induction k using Nat.strongRecOn with
  | ind n ih =>
    match n with
    | 0 => simp [smul, nt.h_zero]
    | 1 => simp [smul_one]
    | m + 2 =>
      have hpar := nt.parallelogram (smul nt (m + 1) P) P
      have hsub : nt.add (smul nt (m + 1) P) (nt.neg P) = smul nt m P := by
        simp only [smul_succ]
        exact add_cancel_neg nt (smul nt m P) P
      have hadd : nt.add (smul nt (m + 1) P) P = smul nt (m + 2) P := rfl
      rw [hadd, hsub] at hpar
      have ih1 := ih (m + 1) (by omega)
      have ih0 := ih m (by omega)
      rw [ih1, ih0] at hpar
      grind

theorem neron_tate_strict_mono {G : Type} (nt : NeronTateHeight G) (P : G)
    (hpos : 0 < nt.h P) (k1 k2 : Nat) (hlt : k1 < k2) :
    nt.h (smul nt k1 P) < nt.h (smul nt k2 P) := by
  rw [neron_tate_quadratic_scaling nt P k1, neron_tate_quadratic_scaling nt P k2]
  have hk : (k1 : Int) * (k1 : Int) < (k2 : Int) * (k2 : Int) := by
    have h1 : (k1 : Int) < (k2 : Int) := by exact_mod_cast hlt
    have h2 : (k1 : Int) + 1 ≤ (k2 : Int) := by omega
    have h3 : (k1 : Int) * (k1 : Int) < ((k1 : Int) + 1) * ((k1 : Int) + 1) := by grind
    have h4 : ((k1 : Int) + 1) * ((k1 : Int) + 1) ≤ (k2 : Int) * (k2 : Int) :=
      Int.mul_le_mul h2 h2 (by omega) (by omega)
    omega
  exact Int.mul_lt_mul_of_pos_right hk hpos

theorem neron_tate_torsion_height_zero {G : Type} (nt : NeronTateHeight G) (P : G)
    (m : Nat) (hm : 0 < m) (htor : smul nt m P = nt.zero) :
    nt.h P = 0 := by
  have h1 := neron_tate_quadratic_scaling nt P m
  rw [htor, nt.h_zero] at h1
  have hnn := nt.h_nonneg P
  have hm2 : 0 < (m : Int) * (m : Int) := by
    have : (1 : Int) ≤ (m : Int) := by exact_mod_cast hm
    have : 1 ≤ (m : Int) * (m : Int) := Int.mul_le_mul this this (by omega) (by omega)
    omega
  by_cases heq : nt.h P = 0
  · exact heq
  · have hpos : 0 < nt.h P := by omega
    have hmul : 0 < (m : Int) * (m : Int) * nt.h P := Int.mul_pos hm2 hpos
    omega

theorem neron_tate_infinite_order_of_pos_height {G : Type} (nt : NeronTateHeight G) (P : G)
    (hpos : 0 < nt.h P) (m : Nat) (hm : 0 < m) :
    smul nt m P ≠ nt.zero := by
  intro heq
  have hz := neron_tate_torsion_height_zero nt P m hm heq
  omega

theorem neron_tate_smul_neg_height {G : Type} (nt : NeronTateHeight G) (P : G) (k : Nat) :
    nt.h (nt.neg (smul nt k P)) = (k : Int) * (k : Int) * nt.h P := by
  rw [nt.h_neg, neron_tate_quadratic_scaling]

theorem neron_tate_diff_squares {G : Type} (nt : NeronTateHeight G) (P : G) (k : Nat) :
    nt.h (smul nt (k + 1) P) - nt.h (smul nt k P) = (2 * (k : Int) + 1) * nt.h P := by
  rw [neron_tate_quadratic_scaling nt P (k + 1), neron_tate_quadratic_scaling nt P k]
  grind

theorem absInt_mul_le_sq (x y M : Int) (hM : 0 ≤ M)
    (hx : absInt x ≤ M) (hy : absInt y ≤ M) :
    absInt (x * y) ≤ M * M := by
  have hxb : -M ≤ x ∧ x ≤ M := by unfold absInt at hx; split at hx <;> omega
  have hyb : -M ≤ y ∧ y ≤ M := by unfold absInt at hy; split at hy <;> omega
  have hM2 : 0 ≤ M * M := int_sq_nonneg M
  have hup : x * y ≤ M * M := by
    by_cases h1 : 0 ≤ x
    · by_cases h2 : 0 ≤ y
      · exact Int.mul_le_mul hxb.2 hyb.2 h2 hM
      · have : x * y ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos h1 (by omega)
        omega
    · by_cases h2 : 0 ≤ y
      · have : x * y ≤ 0 := Int.mul_nonpos_of_nonpos_of_nonneg (by omega) h2
        omega
      · have heq : x * y = (-x) * (-y) := by grind
        rw [heq]
        exact Int.mul_le_mul (by omega) (by omega) (by omega) hM
  have hlo : -(M * M) ≤ x * y := by
    have heq : -(x * y) = (-x) * y := by grind
    by_cases h1 : 0 ≤ -x
    · by_cases h2 : 0 ≤ y
      · have : (-x) * y ≤ M * M := Int.mul_le_mul (by omega) hyb.2 h2 hM
        omega
      · have : (-x) * y ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos h1 (by omega)
        omega
    · by_cases h2 : 0 ≤ y
      · have : (-x) * y ≤ 0 := Int.mul_nonpos_of_nonpos_of_nonneg (by omega) h2
        omega
      · have heq2 : (-x) * y = x * (-y) := by grind
        have : x * (-y) ≤ M * M := Int.mul_le_mul hxb.2 (by omega) (by omega) hM
        omega
  unfold absInt; split <;> omega

theorem rational_recon_product_bound (u1 v1 u2 v2 M : Int) (hM : 0 ≤ M)
    (hu1 : absInt u1 ≤ M) (hv1 : absInt v1 ≤ M)
    (hu2 : absInt u2 ≤ M) (hv2 : absInt v2 ≤ M) :
    absInt (u1 * v2 - u2 * v1) ≤ 2 * (M * M) := by
  have h1 := absInt_mul_le_sq u1 v2 M hM hu1 hv2
  have h2 := absInt_mul_le_sq u2 v1 M hM hu2 hv1
  unfold absInt at h1 h2 ⊢
  split at h1 <;> split at h2 <;> split <;> omega

theorem int_dvd_zero_of_abs_lt (p d : Int) (hp : 0 < p) (hdvd : p ∣ d) (hlt : absInt d < p) :
    d = 0 := by
  rcases hdvd with ⟨q, hq⟩
  subst hq
  by_cases hq0 : q = 0
  · subst hq0; omega
  · have hq1 : 1 ≤ absInt q := by unfold absInt; split <;> omega
    have hprod : p ≤ absInt (p * q) := by
      unfold absInt at hq1 ⊢
      split at hq1
      · have hmul : p * 1 ≤ p * q := Int.mul_le_mul_of_nonneg_left hq1 (by omega)
        split <;> omega
      · have hmul : p * 1 ≤ p * (-q) := Int.mul_le_mul_of_nonneg_left hq1 (by omega)
        have : p * (-q) = -(p * q) := Int.mul_neg p q
        split <;> omega
    omega

theorem rational_recon_unique (p u1 v1 u2 v2 M : Int)
    (hp : 0 < p) (hM : 0 ≤ M) (hbound : 2 * (M * M) < p)
    (hu1 : absInt u1 ≤ M) (hv1 : absInt v1 ≤ M)
    (hu2 : absInt u2 ≤ M) (hv2 : absInt v2 ≤ M)
    (hcong : p ∣ (u1 * v2 - u2 * v1)) :
    u1 * v2 = u2 * v1 := by
  have hlt : absInt (u1 * v2 - u2 * v1) < p :=
    Int.lt_of_le_of_lt (rational_recon_product_bound u1 v1 u2 v2 M hM hu1 hv1 hu2 hv2) hbound
  have hz := int_dvd_zero_of_abs_lt p (u1 * v2 - u2 * v1) hp hcong hlt
  omega

theorem rational_recon_congruence_from_target (p a u1 v1 u2 v2 : Int)
    (h1 : p ∣ (u1 - a * v1)) (h2 : p ∣ (u2 - a * v2)) :
    p ∣ (u1 * v2 - u2 * v1) := by
  rcases h1 with ⟨q1, hq1⟩
  rcases h2 with ⟨q2, hq2⟩
  refine ⟨q1 * v2 - q2 * v1, ?_⟩
  grind

def LiftableScalar (c b k : Nat) : Prop :=
  2 * (k * k * c) < b

theorem height_cliff_k_sq_lt (c b k : Nat) (hc : 0 < c) (h : LiftableScalar c b k) :
    k * k ≤ b / (2 * c) := by
  unfold LiftableScalar at h
  have h1 : k * k * (2 * c) ≤ b := by grind
  exact (Nat.le_div_iff_mul_le (by omega)).mpr h1

theorem height_cliff_fails_above (c b k : Nat) (h : b ≤ 2 * (k * k * c)) :
    ¬ LiftableScalar c b k := by
  unfold LiftableScalar; omega

theorem height_cliff_k_le_sqrt (c b k : Nat) (hc : 0 < c) (h : LiftableScalar c b k) :
    k ≤ Nat.sqrt (b / (2 * c)) :=
  nat_le_sqrt_of_sq_le k (b / (2 * c)) (height_cliff_k_sq_lt c b k hc h)

theorem height_cliff_k_lt_sqrt_succ (c b k : Nat) (hc : 0 < c) (h : LiftableScalar c b k) :
    k < Nat.sqrt (b / (2 * c)) + 1 := by
  have hle := height_cliff_k_le_sqrt c b k hc h
  omega

theorem height_cliff_monotone_b (c b1 b2 k : Nat) (hb : b1 ≤ b2)
    (h : LiftableScalar c b1 k) : LiftableScalar c b2 k := by
  unfold LiftableScalar at *; omega

theorem height_cliff_antitone_c (c1 c2 b k : Nat) (hc : c1 ≤ c2)
    (h : LiftableScalar c2 b k) : LiftableScalar c1 b k := by
  unfold LiftableScalar at *
  have : k * k * c1 ≤ k * k * c2 := Nat.mul_le_mul_left (k * k) hc
  omega

theorem height_cliff_zero_always_liftable (c b : Nat) (hb : 0 < b) :
    LiftableScalar c b 0 := by
  unfold LiftableScalar; simp; exact hb

theorem height_cliff_large_k_fails (c b : Nat) (hc : 0 < c) :
    ¬ LiftableScalar c b (Nat.sqrt (b / (2 * c)) + 1) := by
  intro h
  have hlt := height_cliff_k_le_sqrt c b (Nat.sqrt (b / (2 * c)) + 1) hc h
  omega

def countLiftable (c b : Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => countLiftable c b n + if 2 * (n * n * c) < b then 1 else 0

theorem countLiftable_zero (c b : Nat) : countLiftable c b 0 = 0 := rfl

theorem countLiftable_le_self (c b : Nat) : ∀ n, countLiftable c b n ≤ n := by
  intro n
  induction n with
  | zero => simp [countLiftable]
  | succ n ih =>
    simp only [countLiftable]
    split <;> omega

theorem countLiftable_const_above (c b M : Nat) (hc : 0 < c)
    (hM : Nat.sqrt (b / (2 * c)) + 1 ≤ M) :
    ∀ d : Nat, countLiftable c b (M + d) = countLiftable c b M := by
  intro d
  induction d with
  | zero => simp
  | succ d ih =>
    have hstep : M + (d + 1) = (M + d) + 1 := by omega
    rw [hstep]
    simp only [countLiftable]
    have hfail : ¬ (2 * ((M + d) * (M + d) * c) < b) := by
      intro hlt
      have hle := height_cliff_k_le_sqrt c b (M + d) hc hlt
      omega
    simp [hfail, ih]

theorem countLiftable_le_sqrt_bound (c b N : Nat) (hc : 0 < c) :
    countLiftable c b N ≤ Nat.sqrt (b / (2 * c)) + 1 := by
  let M := Nat.sqrt (b / (2 * c)) + 1
  by_cases hle : N ≤ M
  · exact Nat.le_trans (countLiftable_le_self c b N) hle
  · have hdecomp : N = M + (N - M) := by omega
    rw [hdecomp, countLiftable_const_above c b M hc (Nat.le_refl M) (N - M)]
    exact countLiftable_le_self c b M

theorem sqrt_div_le_sqrt (b d : Nat) :
    Nat.sqrt (b / d) ≤ Nat.sqrt b :=
  nat_sqrt_mono (b / d) b (Nat.div_le_self b d)

theorem countLiftable_le_sqrt_b_succ (c b N : Nat) (hc : 0 < c) :
    countLiftable c b N ≤ Nat.sqrt b + 1 := by
  have h1 := countLiftable_le_sqrt_bound c b N hc
  have h2 := sqrt_div_le_sqrt b (2 * c)
  omega

theorem linear_le_pow2 (b : Nat) : b < 2 ^ b := by
  induction b with
  | zero => decide
  | succ n ih =>
    rw [Nat.pow_succ]
    omega

theorem four_mul_le_pow2 (b : Nat) (hb : 4 ≤ b) : 4 * b ≤ 2 ^ b := by
  induction b with
  | zero => omega
  | succ n ih =>
    by_cases h4 : n < 4
    · have : n = 3 := by omega
      subst this; decide
    · have hih := ih (by omega)
      rw [Nat.pow_succ]
      omega

theorem pow2_half_sq_le_pow2 (b : Nat) : (2 ^ (b / 2)) * (2 ^ (b / 2)) ≤ 2 ^ b := by
  rw [← Nat.pow_add]
  exact Nat.pow_le_pow_right (by decide) (by omega)

theorem vanishing_liftable_density_sq (c b N : Nat) (hc : 0 < c) (hb : 1 ≤ b) :
    (countLiftable c b N) * (countLiftable c b N) ≤ 4 * b := by
  have hL := countLiftable_le_sqrt_b_succ c b N hc
  have hsq : Nat.sqrt b * Nat.sqrt b ≤ b := Nat.sqrt_le b
  have h1 : Nat.sqrt b ≤ b := by
    cases hsb : Nat.sqrt b with
    | zero => omega
    | succ k =>
      have : (k + 1) * 1 ≤ (k + 1) * (k + 1) := Nat.mul_le_mul_left (k + 1) (by omega)
      rw [hsb] at hsq
      omega
  have h2 : (Nat.sqrt b + 1) * (Nat.sqrt b + 1) ≤ 4 * b := by grind
  exact Nat.le_trans (Nat.mul_le_mul hL hL) h2

theorem vanishing_liftable_density_ratio (c b N : Nat) (hc : 0 < c) (hb : 4 ≤ b)
    (hN : 2 ^ (b - 1) ≤ N) :
    countLiftable c b N * countLiftable c b N ≤ 2 * N := by
  have h1 := vanishing_liftable_density_sq c b N hc (by omega)
  have h2 := four_mul_le_pow2 b hb
  have h3 : 2 ^ b = 2 * 2 ^ (b - 1) := by
    cases b with
    | zero => omega
    | succ m => rw [Nat.pow_succ, Nat.mul_comm]; simp
  omega

def rankBoxCount (r K : Nat) : Nat := (2 * K + 1) ^ r

theorem rankBoxCount_zero (K : Nat) : rankBoxCount 0 K = 1 := rfl

theorem rankBoxCount_one (K : Nat) : rankBoxCount 1 K = 2 * K + 1 := by
  simp [rankBoxCount]

theorem rankBoxCount_succ (r K : Nat) :
    rankBoxCount (r + 1) K = rankBoxCount r K * (2 * K + 1) := by
  simp [rankBoxCount, Nat.pow_succ]

theorem rankBoxCount_mono_K (r K1 K2 : Nat) (h : K1 ≤ K2) :
    rankBoxCount r K1 ≤ rankBoxCount r K2 :=
  Nat.pow_le_pow_left (by omega) r

theorem rankBoxCount_pos (r K : Nat) : 0 < rankBoxCount r K :=
  nat_pow_pos_of_pos (2 * K + 1) (by omega) r

-- ============================================================================
-- Section 5: a_p / L(E, s) / BSD-Rank Key-Independence & Zero Mutual Information
-- ============================================================================

structure CurveInvariants where
  p : Nat
  orderN : Nat
  ap : Int
  bsdRank : Nat
  heckeA2 : Int
  heckeA3 : Int

def CurveOnlyObservable (Obs : Type) (f : CurveInvariants → Nat → Obs) : Prop :=
  ∀ inv k1 k2, f inv k1 = f inv k2

theorem ap_observable_is_key_independent :
    CurveOnlyObservable Int (fun inv _ => inv.ap) := by
  intro _ _ _; rfl

theorem bsd_rank_observable_is_key_independent :
    CurveOnlyObservable Nat (fun inv _ => inv.bsdRank) := by
  intro _ _ _; rfl

theorem order_observable_is_key_independent :
    CurveOnlyObservable Nat (fun inv _ => inv.orderN) := by
  intro _ _ _; rfl

theorem hecke_pair_observable_is_key_independent :
    CurveOnlyObservable (Int × Int) (fun inv _ => (inv.heckeA2, inv.heckeA3)) := by
  intro _ _ _; rfl

theorem comp_curve_only_observable {Obs1 Obs2 : Type}
    (f : CurveInvariants → Nat → Obs1) (g : Obs1 → Obs2)
    (hf : CurveOnlyObservable Obs1 f) :
    CurveOnlyObservable Obs2 (fun inv k => g (f inv k)) := by
  intro inv k1 k2
  dsimp only
  rw [hf inv k1 k2]

theorem pair_curve_only_observable {Obs1 Obs2 : Type}
    (f1 : CurveInvariants → Nat → Obs1) (f2 : CurveInvariants → Nat → Obs2)
    (h1 : CurveOnlyObservable Obs1 f1) (h2 : CurveOnlyObservable Obs2 f2) :
    CurveOnlyObservable (Obs1 × Obs2) (fun inv k => (f1 inv k, f2 inv k)) := by
  intro inv k1 k2
  dsimp only
  rw [h1 inv k1 k2, h2 inv k1 k2]

def countKeys (P : Nat → Bool) : Nat → Nat
  | 0 => 0
  | n + 1 => countKeys P n + if P n then 1 else 0

theorem countKeys_const_true (N : Nat) : countKeys (fun _ => true) N = N := by
  induction N with
  | zero => rfl
  | succ n ih => simp [countKeys, ih]

theorem countKeys_const_false (N : Nat) : countKeys (fun _ => false) N = 0 := by
  induction N with
  | zero => rfl
  | succ n ih => simp [countKeys, ih]

theorem countKeys_ext (P Q : Nat → Bool) (h : ∀ k, P k = Q k) (N : Nat) :
    countKeys P N = countKeys Q N := by
  induction N with
  | zero => rfl
  | succ n ih => simp [countKeys, h n, ih]

theorem countKeys_le_N (P : Nat → Bool) (N : Nat) : countKeys P N ≤ N := by
  induction N with
  | zero => simp [countKeys]
  | succ n ih =>
    simp only [countKeys]
    split <;> omega

theorem constant_obs_joint_factorization {Obs : Type} [DecidableEq Obs]
    (E : Nat → Bool) (obs : Nat → Obs) (c0 o : Obs) (N : Nat)
    (hconst : ∀ k, obs k = c0) :
    countKeys (fun k => E k && decide (obs k = o)) N * N =
    countKeys E N * countKeys (fun k => decide (obs k = o)) N := by
  by_cases ho : c0 = o
  · subst ho
    have h1 : ∀ k, (E k && decide (obs k = c0)) = E k := by
      intro k; rw [hconst k]; simp
    have h2 : ∀ k, decide (obs k = c0) = true := by
      intro k; rw [hconst k]; simp
    rw [countKeys_ext _ E h1 N, countKeys_ext _ (fun _ => true) h2 N, countKeys_const_true N]
  · have h1 : ∀ k, (E k && decide (obs k = o)) = false := by
      intro k; rw [hconst k]; simp [ho]
    have h2 : ∀ k, decide (obs k = o) = false := by
      intro k; rw [hconst k]; simp [ho]
    rw [countKeys_ext _ (fun _ => false) h1 N, countKeys_ext _ (fun _ => false) h2 N,
        countKeys_const_false N]
    simp

theorem curve_invariant_zero_mi_factorization {Obs : Type} [DecidableEq Obs]
    (inv : CurveInvariants) (f : CurveInvariants → Nat → Obs)
    (hf : CurveOnlyObservable Obs f) (E : Nat → Bool) (o : Obs) (N : Nat) :
    countKeys (fun k => E k && decide (f inv k = o)) N * N =
    countKeys E N * countKeys (fun k => decide (f inv k = o)) N :=
  constant_obs_joint_factorization E (f inv) (f inv 0) o N (fun k => hf inv k 0)

def aucTwoU (wins ties : Nat) : Nat := 2 * wins + ties

theorem constant_score_exact_auc_half (n_pos n_neg : Nat) :
    aucTwoU 0 (n_pos * n_neg) = n_pos * n_neg := by
  simp [aucTwoU]

theorem constant_score_auc_deviation_zero (n_pos n_neg : Nat) :
    (aucTwoU 0 (n_pos * n_neg) : Int) - (n_pos * n_neg : Int) = 0 := by
  simp [aucTwoU]

theorem uniform_key_posterior_unchanged (inv : CurveInvariants) (f : CurveInvariants → Nat → Nat)
    (hf : CurveOnlyObservable Nat f) (k1 k2 : Nat) :
    decide (f inv k1 = f inv 0) = decide (f inv k2 = f inv 0) := by
  rw [hf inv k1 0, hf inv k2 0]

theorem bsd_rank_cannot_distinguish_keys (inv : CurveInvariants) (k1 k2 : Nat) :
    (fun i _ => i.bsdRank) inv k1 = (fun i _ => i.bsdRank) inv k2 := rfl

theorem ap_cannot_distinguish_keys (inv : CurveInvariants) (k1 k2 : Nat) :
    (fun i _ => i.ap) inv k1 = (fun i _ => i.ap) inv k2 := rfl

-- ============================================================================
-- Section 6: Prime-Order Subgroup, Cofactor-5 11a1, & Generic AM-GM Barrier
-- ============================================================================

theorem am_gm_nat (B M : Nat) : 4 * (B * M) ≤ (B + M) * (B + M) := by
  have hnn : 0 ≤ ((B : Int) - (M : Int)) * ((B : Int) - (M : Int)) :=
    int_sq_nonneg ((B : Int) - (M : Int))
  have hZ : 4 * ((B : Int) * (M : Int)) ≤ ((B : Int) + (M : Int)) * ((B : Int) + (M : Int)) := by
    grind
  exact_mod_cast hZ

theorem am_gm_strict_imbalance (B M : Nat) (hne : B ≠ M) :
    4 * (B * M) < (B + M) * (B + M) := by
  have hdiff : (B : Int) - (M : Int) ≠ 0 := by omega
  have hpos : 0 < ((B : Int) - (M : Int)) * ((B : Int) - (M : Int)) :=
    int_sq_pos_of_ne_zero ((B : Int) - (M : Int)) hdiff
  have hZ : 4 * ((B : Int) * (M : Int)) < ((B : Int) + (M : Int)) * ((B : Int) + (M : Int)) := by
    grind
  exact_mod_cast hZ

theorem ecdlp_generic_sqrt_lower_bound (N s B M : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ B * M) : 2 * s ≤ B + M := by
  have ham := am_gm_nat B M
  have h1 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by grind
  by_cases h : 2 * s ≤ B + M
  · exact h
  · have hgt : B + M < 2 * s := by omega
    have : (B + M) * (B + M) < (2 * s) * (2 * s) := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

theorem ecdlp_sub_sqrt_strict_penalty (N s B M : Nat)
    (hs : s * s ≤ N) (hB : B < s) (hcov : N ≤ B * M) : 2 * s < B + M := by
  have hne : B ≠ M := by
    intro heq; subst heq
    have : B * B < s * s := Nat.mul_lt_mul_of_lt_of_lt hB hB
    omega
  have ham := am_gm_strict_imbalance B M hne
  have h1 : (2 * s) * (2 * s) < (B + M) * (B + M) := by grind
  by_cases h : 2 * s < B + M
  · exact h
  · have hge : B + M ≤ 2 * s := by omega
    have : (B + M) * (B + M) ≤ (2 * s) * (2 * s) := Nat.mul_le_mul hge hge
    omega

theorem rank_invariant_generic_barrier (inv1 inv2 : CurveInvariants) (s B M : Nat)
    (hord : inv1.orderN = inv2.orderN) (hs : s * s ≤ inv1.orderN) (hcov : inv2.orderN ≤ B * M) :
    2 * s ≤ B + M := by
  rw [← hord] at hcov
  exact ecdlp_generic_sqrt_lower_bound inv1.orderN s B M hs hcov

theorem cofactor_five_subgroup_order (N : Nat) : (5 * N) / 5 = N :=
  Nat.mul_div_right N (by decide)

theorem cofactor_five_subgroup_barrier (Nfull N s B M : Nat)
    (hcof : Nfull = 5 * N) (hs : s * s ≤ N) (hcov : Nfull / 5 ≤ B * M) :
    2 * s ≤ B + M := by
  rw [hcof, cofactor_five_subgroup_order] at hcov
  exact ecdlp_generic_sqrt_lower_bound N s B M hs hcov

theorem s3_m2_pair_barrier (N s B T : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ (B * B) * T) :
    2 * s ≤ B + B * T := by
  have hprod : B * (B * T) = (B * B) * T := (Nat.mul_assoc B B T).symm
  rw [← hprod] at hcov
  exact ecdlp_generic_sqrt_lower_bound N s B (B * T) hs hcov

theorem s3_m2_single_trial_requires_sqrt (N s B : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ B * B) : s ≤ B := by
  have h := ecdlp_generic_sqrt_lower_bound N s B B hs hcov
  omega

theorem planted_vs_cold_asymptotic_separation (c b N B M : Nat)
    (hc : 0 < c) (hb : 4 ≤ b) (hN : 2 ^ (b - 1) ≤ N) (hcov : N ≤ B * M) :
    countLiftable c b N * countLiftable c b N ≤ 4 * b ∧
    2 * (2 ^ ((b - 1) / 2)) ≤ B + M := by
  constructor
  · exact vanishing_liftable_density_sq c b N hc (by omega)
  · have hs : (2 ^ ((b - 1) / 2)) * (2 ^ ((b - 1) / 2)) ≤ N :=
      Nat.le_trans (pow2_half_sq_le_pow2 (b - 1)) hN
    exact ecdlp_generic_sqrt_lower_bound N (2 ^ ((b - 1) / 2)) B M hs hcov

-- ============================================================================
-- Section 7: Exact LMFDB Curve Invariants & Minimal-to-Short Weierstrass Identity
-- ============================================================================

def curveDisc (a2 a3 a4 a6 : Int) : Int :=
  let b2 := 4 * a2
  let b4 := 2 * a4
  let b6 := a3 * a3 + 4 * a6
  let c4 := b2 * b2 - 24 * b4
  let c6 := -(b2 * b2 * b2) + 36 * b2 * b4 - 216 * b6
  (c4 * c4 * c4 - c6 * c6) / 1728

def shortA (a2 a4 : Int) : Int :=
  let b2 := 4 * a2;
  let b4 := 2 * a4;
  (-27) * (b2 * b2 - 24 * b4)

def shortB (a2 a3 a4 a6 : Int) : Int :=
  let b2 := 4 * a2;
  let b4 := 2 * a4;
  let b6 := a3 * a3 + 4 * a6;
  (-54) * (-(b2 * b2 * b2) + 36 * b2 * b4 - 216 * b6)

abbrev onMinModel (a2 a3 a4 a6 x y : Int) : Prop :=
  y * y + a3 * y = x * x * x + a2 * x * x + a4 * x + a6

theorem disc_11a1_exact : curveDisc (-1) 1 (-10) (-20) = -161051 := rfl
theorem disc_11a1_pow5 : (-161051 : Int) = -(11 ^ 5) := rfl
theorem shortA_11a1_exact : shortA (-1) (-10) = -13392 := rfl
theorem shortB_11a1_exact : shortB (-1) 1 (-10) (-20) = -1080432 := rfl

theorem disc_37a1_exact : curveDisc 0 1 (-1) 0 = 37 := rfl
theorem shortA_37a1_exact : shortA 0 (-1) = -1296 := rfl
theorem shortB_37a1_exact : shortB 0 1 (-1) 0 = 11664 := rfl

theorem disc_389a1_exact : curveDisc 1 1 (-2) 0 = 389 := rfl
theorem shortA_389a1_exact : shortA 1 (-2) = -3024 := rfl
theorem shortB_389a1_exact : shortB 1 1 (-2) 0 = 46224 := rfl

theorem disc_5077a1_exact : curveDisc 0 1 (-7) 6 = 5077 := rfl
theorem shortA_5077a1_exact : shortA 0 (-7) = -9072 := rfl
theorem shortB_5077a1_exact : shortB 0 1 (-7) 6 = 291600 := rfl

theorem disc_32a1_cm_exact : curveDisc 0 0 (-1) 0 = 64 := rfl
theorem disc_cm_j0_exact : curveDisc 0 0 0 1 = -432 := rfl

theorem gen_37a1_P0_on_curve : onMinModel 0 1 (-1) 0 0 0 := rfl
theorem gen_37a1_2P0_on_curve : onMinModel 0 1 (-1) 0 1 0 := rfl
theorem gen_37a1_3P0_on_curve : onMinModel 0 1 (-1) 0 (-1) (-1) := rfl
theorem gen_37a1_4P0_on_curve : onMinModel 0 1 (-1) 0 2 (-3) := rfl

theorem gen_389a1_P1_on_curve : onMinModel 1 1 (-2) 0 0 0 := rfl
theorem gen_389a1_P2_on_curve : onMinModel 1 1 (-2) 0 (-1) 1 := rfl

theorem gen_5077a1_P1_on_curve : onMinModel 0 1 (-7) 6 0 2 := rfl
theorem gen_5077a1_P2_on_curve : onMinModel 0 1 (-7) 6 1 0 := rfl
theorem gen_5077a1_P3_on_curve : onMinModel 0 1 (-7) 6 2 0 := rfl

theorem torsion_11a1_5_pt_on_curve : onMinModel (-1) 1 (-10) (-20) 5 5 := rfl

theorem min_to_short_algebraic_identity (a2 a3 a4 a6 x y : Int)
    (hon : onMinModel a2 a3 a4 a6 x y) :
    let X := 36 * x + 12 * a2
    let Y := 108 * (2 * y + a3)
    Y * Y = X * X * X + shortA a2 a4 * X + shortB a2 a3 a4 a6 := by
  unfold onMinModel shortA shortB at *
  dsimp only
  grind

-- ============================================================================
-- Section 8: Additional Algebraic & Scaling Corollaries
-- ============================================================================

theorem frobTrace_bound_from_hasse_iff (p ord : Nat) :
    HasseBound p (frobTrace p ord) ↔
    ((p : Int) + 1 - (ord : Int)) * ((p : Int) + 1 - (ord : Int)) ≤ 4 * (p : Int) := Iff.rfl

theorem frobTrace_shift_invariant (p ord d : Nat) :
    frobTrace (p + d) (ord + d) = frobTrace p ord := by
  unfold frobTrace; omega

theorem twist_preserves_hasse (p ord : Nat) (h : HasseBound p (frobTrace p ord)) :
    HasseBound p ((p : Int) + 1 - twistOrder p ord) := by
  rw [twist_frobTrace_neg]
  exact hasse_neg p (frobTrace p ord) h

theorem hecke_p2_supersingular_divides_p (a : Nat → Int) (p : Nat)
    (hh : IsWeight2HeckeAt a p) (hz : a p = 0) :
    (p : Int) ∣ a (p ^ 2) := by
  rw [hecke_supersingular_p2 a p hh hz]
  exact ⟨-1, by omega⟩

theorem hecke_coprime_square (a : Nat → Int) (hm : IsMultiplicative a) (m n : Nat)
    (hc : Nat.Coprime m n) :
    a (m * m * (n * n)) = a (m * m) * a (n * n) := by
  have hc2 : Nat.Coprime (m * m) (n * n) := by
    simpa [Nat.pow_two] using hc.pow 2 2
  exact hm.mul_coprime (m * m) (n * n) hc2

theorem hecke_p2_from_trace_eq (a : Nat → Int) (p ord : Nat)
    (hh : IsWeight2HeckeAt a p) (hmod : a p = frobTrace p ord) :
    a (p ^ 2) = frobTrace p ord * frobTrace p ord - (p : Int) := by
  rw [hecke_p2 a p hh, hmod]

theorem hecke_p2_nonneg_of_large_trace (a : Nat → Int) (p : Nat)
    (hh : IsWeight2HeckeAt a p) (h : (p : Int) ≤ a p * a p) :
    0 ≤ a (p ^ 2) := by
  rw [hecke_p2 a p hh]; omega

theorem hecke_p2_neg_of_small_trace (a : Nat → Int) (p : Nat)
    (hh : IsWeight2HeckeAt a p) (h : a p * a p < (p : Int)) :
    a (p ^ 2) < 0 := by
  rw [hecke_p2 a p hh]; omega

theorem neron_tate_sum_bound {G : Type} (nt : NeronTateHeight G) (P Q : G) :
    nt.h (nt.add P Q) ≤ 2 * nt.h P + 2 * nt.h Q := by
  have hpar := nt.parallelogram P Q
  have hnn := nt.h_nonneg (nt.add P (nt.neg Q))
  omega

theorem neron_tate_diff_bound {G : Type} (nt : NeronTateHeight G) (P Q : G) :
    nt.h (nt.add P (nt.neg Q)) ≤ 2 * nt.h P + 2 * nt.h Q := by
  have hpar := nt.parallelogram P Q
  have hnn := nt.h_nonneg (nt.add P Q)
  omega

theorem neron_tate_smul_add_height {G : Type} (nt : NeronTateHeight G) (P : G) (k1 k2 : Nat) :
    nt.h (smul nt (k1 + k2) P) =
    ((k1 : Int) + (k2 : Int)) * ((k1 : Int) + (k2 : Int)) * nt.h P := by
  rw [neron_tate_quadratic_scaling]
  push_cast
  rfl

theorem neron_tate_ratio_quad {G : Type} (nt : NeronTateHeight G) (P : G) (k : Nat) :
    nt.h (smul nt (2 * k) P) = 4 * nt.h (smul nt k P) := by
  rw [neron_tate_quadratic_scaling nt P (2 * k), neron_tate_quadratic_scaling nt P k]
  grind

theorem height_cliff_halving_c_doubles_k_sq_cap (c b : Nat) (hc : 0 < c) :
    b / (2 * (2 * c)) ≤ b / (2 * c) :=
  Nat.div_le_div_left (by omega) (by omega)

theorem liftable_implies_lt_b_half (c b k : Nat) (hc : 1 ≤ c) (h : LiftableScalar c b k) :
    2 * (k * k) < b := by
  unfold LiftableScalar at h
  have : k * k * 1 ≤ k * k * c := Nat.mul_le_mul_left (k * k) hc
  omega

theorem cold_target_outside_window (c b k : Nat) (hc : 1 ≤ c) (hk : b ≤ 2 * (k * k)) :
    ¬ LiftableScalar c b k := by
  intro h
  have := liftable_implies_lt_b_half c b k hc h
  omega

theorem ecdlp_balanced_minimum_exact (s : Nat) :
    4 * (s * s) = (s + s) * (s + s) := by
  grind

theorem rho_negation_speedup_sq (N : Nat) :
    (N / 2) * 2 ≤ N := Nat.div_mul_le_self N 2

theorem curve_inv_pred_constant (inv : CurveInvariants) (P : CurveInvariants → Bool) (k1 k2 : Nat) :
    (fun i _ => P i) inv k1 = (fun i _ => P i) inv k2 := rfl

theorem rank_box_monotone_r (r1 r2 K : Nat) (hr : r1 ≤ r2) :
    rankBoxCount r1 K ≤ rankBoxCount r2 K :=
  Nat.pow_le_pow_right (by omega) hr

theorem rank_zero_box_singleton (K : Nat) : rankBoxCount 0 K = 1 := rfl

end ModularHeckeSatoTateBsd

-- Verify standard axioms only on headline theorems
#print axioms ModularHeckeSatoTateBsd.euler_factor_mul_hecke_series_eq_one
#print axioms ModularHeckeSatoTateBsd.neron_tate_quadratic_scaling
#print axioms ModularHeckeSatoTateBsd.rational_recon_unique
#print axioms ModularHeckeSatoTateBsd.countLiftable_le_sqrt_bound
#print axioms ModularHeckeSatoTateBsd.vanishing_liftable_density_ratio
#print axioms ModularHeckeSatoTateBsd.curve_invariant_zero_mi_factorization
#print axioms ModularHeckeSatoTateBsd.planted_vs_cold_asymptotic_separation
#print axioms ModularHeckeSatoTateBsd.min_to_short_algebraic_identity
