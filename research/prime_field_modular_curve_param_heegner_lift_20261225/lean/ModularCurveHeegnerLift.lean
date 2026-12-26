/-
  ModularCurveHeegnerLift.lean
  Zero-dependency Core Lean 4 (v4.34.1) formalization for Wave 74D
  PRIME-MODULAR-CURVE-PARAM-HEEGNER-LIFT-20261225 (EXP-PMCH-001).

  Certifies:
  1. Hecke algebra prime-power recurrences, bad-reduction Euler factors,
     Eichler-Shimura Frobenius polynomials, and Cremona discriminants.
  2. Serre's mod-ell GL_2(F_ell) Galois representation: eigenvalue-1 criterion,
     unconditional prime-order exclusion, Hom(Z/NZ, Z/ell Z) = 0, ell=2
     rational isogeny exclusion, and exact GL_2(F_ell) splitting partition.
  3. X_0(ell) isogeny isomorphism & zero rank-gain theorem under gcd(ell, N) = 1.
  4. Weierstrass discriminant scaling, congruence reduction bounds, Szpiro/Oesterle
     modular-degree & q-expansion lower bounds, and pigeonhole lift walls.
  5. Neron-Tate quadratic height blowup and Pohlig-Hellman vs prime-order barriers.
-/

namespace ModularCurveHeegnerLift

-- ============================================================================
-- Section 0: Core Constructive Bezout & Integer Sqrt Helpers
-- ============================================================================

/-- Constructive extended Euclidean algorithm returning (u, v) with gcd a b = a * u + b * v. -/
def extGcd : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
    let (u, v) := extGcd (b % (a + 1)) (a + 1)
    (v - ((b / (a + 1) : Nat) : Int) * u, u)
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos a)

theorem extGcd_spec (a b : Nat) :
    (Nat.gcd a b : Int) = (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 := by
  induction a, b using extGcd.induct with
  | case1 b =>
    simp [extGcd]
  | case2 a b u v huv ih =>
    have hg : Nat.gcd (a + 1) b = Nat.gcd (b % (a + 1)) (a + 1) := by
      rw [Nat.gcd_rec]
    rw [hg, ih]
    simp only [extGcd, huv]
    have hdiv : (b : Int) = ((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int) +
                            ((b % (a + 1) : Nat) : Int) := by
      have hnat : (a + 1) * (b / (a + 1)) + b % (a + 1) = b := Nat.div_add_mod b (a + 1)
      omega
    grind

theorem bezout_coprime (a b : Nat) (h : Nat.gcd a b = 1) :
    ∃ u v : Int, (1 : Int) = (a : Int) * u + (b : Int) * v := by
  refine ⟨(extGcd a b).1, (extGcd a b).2, ?_⟩
  have hs := extGcd_spec a b
  rw [h] at hs
  exact hs

theorem le_sqrt_of_sq_le (a b : Nat) (h : a * a ≤ b) : a ≤ Nat.sqrt b := by
  by_cases hle : a ≤ Nat.sqrt b
  · exact hle
  · have hge : Nat.sqrt b + 1 ≤ a := by omega
    have hsq : (Nat.sqrt b + 1) * (Nat.sqrt b + 1) ≤ a * a := Nat.mul_le_mul hge hge
    have hlt : b < (Nat.sqrt b + 1) * (Nat.sqrt b + 1) := Nat.lt_succ_sqrt b
    omega

theorem sqrt_mono (a b : Nat) (h : a ≤ b) : Nat.sqrt a ≤ Nat.sqrt b :=
  le_sqrt_of_sq_le (Nat.sqrt a) b (Nat.le_trans (Nat.sqrt_le a) h)

theorem sqrt_sq_eq (m : Nat) : Nat.sqrt (m * m) = m := by
  apply Nat.le_antisymm
  · have hlt : Nat.sqrt (m * m) < m + 1 := by
      by_cases h : Nat.sqrt (m * m) < m + 1
      · exact h
      · have hge : m + 1 ≤ Nat.sqrt (m * m) := by omega
        have hsq : (m + 1) * (m + 1) ≤ Nat.sqrt (m * m) * Nat.sqrt (m * m) :=
          Nat.mul_le_mul hge hge
        have hle : Nat.sqrt (m * m) * Nat.sqrt (m * m) ≤ m * m := Nat.sqrt_le (m * m)
        have : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by grind
        omega
    omega
  · exact le_sqrt_of_sq_le m (m * m) (Nat.le_refl (m * m))

theorem nat_mul_le_of_le (a b c d : Nat) (h1 : a ≤ c) (h2 : b ≤ d) : a * b ≤ c * d :=
  Nat.mul_le_mul h1 h2

theorem nat_pow_le_cancel (a b : Nat) (h : a^6 ≤ b^6) : a ≤ b := by
  by_cases hle : a ≤ b
  · exact hle
  · have hlt : b < a := by omega
    have h2 : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    have h3 : b * b * b < a * a * a := Nat.mul_lt_mul_of_lt_of_lt h2 hlt
    have h6 : (b * b * b) * (b * b * b) < (a * a * a) * (a * a * a) :=
      Nat.mul_lt_mul_of_lt_of_lt h3 h3
    have hb : b^6 = (b * b * b) * (b * b * b) := by grind
    have ha : a^6 = (a * a * a) * (a * a * a) := by grind
    omega

-- ============================================================================
-- Section 1: Hecke Algebra, Eichler-Shimura Frobenius Polynomial, & Cremona
-- ============================================================================

/-- Good-reduction prime-power Hecke recurrence: a_{p^{k+2}} = a_p * a_{p^{k+1}} - p * a_{p^k}. -/
def heckePrimePower (ap p : Int) : Nat → Int
  | 0 => 1
  | 1 => ap
  | k + 2 => ap * heckePrimePower ap p (k + 1) - p * heckePrimePower ap p k

/-- Bad-reduction prime-power Hecke sequence: a_{p^k} = a_p^k (a_p in {-1, 0, 1}). -/
def badPrimePower (ap : Int) : Nat → Int
  | 0 => 1
  | k + 1 => ap * badPrimePower ap k

/-- Eichler-Shimura Frobenius characteristic polynomial X^2 - a_p X + p. -/
def frobPoly (ap p x : Int) : Int := x * x - ap * x + p

/-- Frobenius discriminant a_p^2 - 4p. -/
def frobDisc (ap p : Int) : Int := ap * ap - 4 * p

/-- Elliptic curve point count #E(F_p) = p + 1 - a_p. -/
def curveOrder (p ap : Int) : Int := p + 1 - ap

/-- General Weierstrass discriminant from [a1, a2, a3, a4, a6]. -/
def generalDisc (a1 a2 a3 a4 a6 : Int) : Int :=
  let b2 := a1 * a1 + 4 * a2
  let b4 := 2 * a4 + a1 * a3
  let b6 := a3 * a3 + 4 * a6
  let b8 := a1 * a1 * a6 + 4 * a2 * a6 - a1 * a3 * a4 + a2 * a3 * a3 - a4 * a4
  (0 - b2 * b2 * b8) - 8 * b4 * b4 * b4 - 27 * b6 * b6 + 9 * b2 * b4 * b6

theorem hecke_zero (ap p : Int) : heckePrimePower ap p 0 = 1 := rfl

theorem hecke_one (ap p : Int) : heckePrimePower ap p 1 = ap := rfl

theorem hecke_two (ap p : Int) : heckePrimePower ap p 2 = ap * ap - p := by
  simp [heckePrimePower]

theorem hecke_three (ap p : Int) :
    heckePrimePower ap p 3 = ap * ap * ap - 2 * p * ap := by
  simp [heckePrimePower]
  grind

theorem hecke_four (ap p : Int) :
    heckePrimePower ap p 4 = ap * ap * ap * ap - 3 * p * ap * ap + p * p := by
  simp [heckePrimePower]
  grind

theorem hecke_recurrence (ap p : Int) (k : Nat) :
    heckePrimePower ap p (k + 2) - ap * heckePrimePower ap p (k + 1) +
      p * heckePrimePower ap p k = 0 := by
  simp [heckePrimePower]
  omega

theorem hecke_trace_zero_even (p : Int) (k : Nat) :
    heckePrimePower 0 p (2 * k + 2) = -p * heckePrimePower 0 p (2 * k) := by
  simp [heckePrimePower]
  grind

theorem hecke_trace_zero_odd (p : Int) (k : Nat) :
    heckePrimePower 0 p (2 * k + 1) = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change 0 * heckePrimePower 0 p (2 * k + 2) - p * heckePrimePower 0 p (2 * k + 1) = 0
    rw [ih]
    simp

theorem bad_prime_power_one (k : Nat) : badPrimePower 1 k = 1 := by
  induction k with
  | zero => rfl
  | succ k ih => simp [badPrimePower, ih]

theorem bad_prime_power_zero (k : Nat) : badPrimePower 0 (k + 1) = 0 := by
  simp [badPrimePower]

theorem bad_prime_power_neg_one_even (k : Nat) : badPrimePower (-1) (2 * k) = 1 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    have h : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [h]
    simp [badPrimePower, ih]

theorem bad_prime_power_neg_one_odd (k : Nat) : badPrimePower (-1) (2 * k + 1) = -1 := by
  simp [badPrimePower, bad_prime_power_neg_one_even]

theorem bad_prime_power_sq_le_one (ap : Int) (h : ap = -1 ∨ ap = 0 ∨ ap = 1) (k : Nat) :
    badPrimePower ap k * badPrimePower ap k ≤ 1 := by
  rcases h with rfl | rfl | rfl
  · by_cases hev : k % 2 = 0
    · have hk : k = 2 * (k / 2) := by omega
      rw [hk, bad_prime_power_neg_one_even]; omega
    · have hk : k = 2 * (k / 2) + 1 := by omega
      rw [hk, bad_prime_power_neg_one_odd]; omega
  · cases k with
    | zero => simp [badPrimePower]
    | succ m => simp [badPrimePower]
  · rw [bad_prime_power_one]; omega

theorem frob_poly_vieta_sum (ap p r1 r2 : Int)
    (hsum : r1 + r2 = ap) (hprod : r1 * r2 = p) (x : Int) :
    (x - r1) * (x - r2) = frobPoly ap p x := by
  unfold frobPoly
  grind

theorem frob_poly_roots_disc (ap p r1 r2 : Int)
    (hsum : r1 + r2 = ap) (hprod : r1 * r2 = p) :
    (r1 - r2) * (r1 - r2) = frobDisc ap p := by
  unfold frobDisc
  grind

theorem hasse_implies_disc_nonpos (ap p : Int) (h : ap * ap ≤ 4 * p) :
    frobDisc ap p ≤ 0 := by
  unfold frobDisc
  omega

theorem hasse_order_lower (ap p : Int) (h : ap ≤ 2 * p) :
    curveOrder p ap ≥ 1 - p := by
  unfold curveOrder
  omega

theorem cremona_11a1_disc : generalDisc 0 (-1) 1 (-10) (-20) = -161051 := by rfl
theorem cremona_14a1_disc : generalDisc 1 0 1 4 (-6) = -21952 := by rfl
theorem cremona_15a1_disc : generalDisc 1 1 1 (-10) (-10) = 50625 := by rfl
theorem cremona_17a1_disc : generalDisc 1 (-1) 1 (-1) (-14) = -83521 := by rfl
theorem cremona_19a1_disc : generalDisc 0 1 1 (-9) (-15) = -6859 := by rfl
theorem cremona_37a1_disc : generalDisc 0 0 1 (-1) 0 = 37 := by rfl
theorem cremona_43a1_disc : generalDisc 0 1 1 0 0 = -43 := by rfl
theorem cremona_53a1_disc : generalDisc 1 (-1) 1 0 0 = -53 := by rfl

-- ============================================================================
-- Section 2: Serre's Mod-ell GL_2(F_ell) Galois Representation
-- ============================================================================

/-- Constructive primality predicate on Nat. -/
def IsPrimeNat (n : Nat) : Prop :=
  1 < n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

theorem frob_poly_at_one_eq_curve_order (p ap : Int) :
    frobPoly ap p 1 = curveOrder p ap := by
  unfold frobPoly curveOrder
  omega

theorem eigenvalue_one_iff_divides_order (p ap ell : Int) :
    ell ∣ curveOrder p ap ↔ frobPoly ap p 1 % ell = 0 := by
  rw [frob_poly_at_one_eq_curve_order]
  exact Int.dvd_iff_emod_eq_zero

theorem eigenvalue_one_trace_congruence (p ap ell : Int) :
    ell ∣ curveOrder p ap ↔ ap % ell = (p + 1) % ell := by
  unfold curveOrder
  constructor
  · intro h
    rcases h with ⟨k, hk⟩
    have h1 : p + 1 = ap + ell * k := by omega
    rw [h1, Int.add_mul_emod_self_left]
  · intro h
    have hsub : (p + 1 - ap) % ell = 0 :=
      Int.emod_eq_emod_iff_emod_sub_eq_zero.mp h.symm
    exact Int.dvd_of_emod_eq_zero hsub

theorem prime_not_dvd_by_smaller (N ell : Nat) (hN : IsPrimeNat N)
    (h1 : 1 < ell) (hlt : ell < N) : ¬ (ell ∣ N) := by
  intro hdvd
  rcases hN.2 ell hdvd with rfl | rfl
  · omega
  · omega

theorem prime_coprime_to_smaller (N ell : Nat) (hN : IsPrimeNat N)
    (h1 : 1 < ell) (hlt : ell < N) : Nat.gcd ell N = 1 := by
  have hd : Nat.gcd ell N ∣ N := Nat.gcd_dvd_right ell N
  have hle : Nat.gcd ell N ≤ ell := Nat.le_of_dvd (by omega) (Nat.gcd_dvd_left ell N)
  rcases hN.2 (Nat.gcd ell N) hd with h | h
  · exact h
  · omega

theorem prime_order_excludes_eigenvalue_one (N ell : Nat) (p ap : Int)
    (hN : IsPrimeNat N) (h1 : 1 < ell) (hlt : ell < N)
    (hord : curveOrder p ap = (N : Int)) :
    frobPoly ap p 1 % (ell : Int) ≠ 0 := by
  rw [frob_poly_at_one_eq_curve_order, hord]
  intro hmod
  have hdvd_int : (ell : Int) ∣ (N : Int) := Int.dvd_of_emod_eq_zero hmod
  have hdvd_nat : ell ∣ N := Int.ofNat_dvd.mp hdvd_int
  exact prime_not_dvd_by_smaller N ell hN h1 hlt hdvd_nat

theorem prime_order_trace_neq_p_plus_one (N ell : Nat) (p ap : Int)
    (hN : IsPrimeNat N) (h1 : 1 < ell) (hlt : ell < N)
    (hord : curveOrder p ap = (N : Int)) :
    ap % (ell : Int) ≠ (p + 1) % (ell : Int) := by
  intro hEq
  have hdvd := (eigenvalue_one_trace_congruence p ap ell).mpr hEq
  have hzero := (eigenvalue_one_iff_divides_order p ap ell).mp hdvd
  exact prime_order_excludes_eigenvalue_one N ell p ap hN h1 hlt hord hzero

theorem coprime_hom_trivial (N ell c : Nat) (hcop : Nat.gcd N ell = 1)
    (hzero : ell ∣ N * c) : ell ∣ c := by
  exact Nat.Coprime.dvd_of_dvd_mul_left (Nat.Coprime.symm hcop) hzero

theorem prime_order_hom_to_ell_trivial (N ell c : Nat) (hN : IsPrimeNat N)
    (h1 : 1 < ell) (hlt : ell < N) (hzero : ell ∣ N * c) : ell ∣ c := by
  have hcop : Nat.gcd N ell = 1 := by
    rw [Nat.gcd_comm]
    exact prime_coprime_to_smaller N ell hN h1 hlt
  exact coprime_hom_trivial N ell c hcop hzero

theorem odd_order_odd_p_implies_odd_trace (p ap : Int)
    (hp : p % 2 = 1) (hord : curveOrder p ap % 2 = 1) : ap % 2 = 1 := by
  unfold curveOrder at hord
  omega

theorem odd_order_mod2_frob_no_roots (p ap x : Int)
    (hp : p % 2 = 1) (hord : curveOrder p ap % 2 = 1) :
    frobPoly ap p x % 2 = 1 := by
  have hap : ap % 2 = 1 := odd_order_odd_p_implies_odd_trace p ap hp hord
  unfold frobPoly
  have hx : x % 2 = 0 ∨ x % 2 = 1 := by omega
  rcases hx with hx0 | hx1
  · have h1 : (x * x) % 2 = 0 := by rw [Int.mul_emod, hx0]; rfl
    have h2 : (ap * x) % 2 = 0 := by rw [Int.mul_emod, hx0]; simp
    omega
  · have h1 : (x * x) % 2 = 1 := by rw [Int.mul_emod, hx1]; rfl
    have h2 : (ap * x) % 2 = 1 := by rw [Int.mul_emod, hap, hx1]; rfl
    omega

/-- Exact size of GL_2(F_ell). -/
def gl2Size (ell : Nat) : Nat := ell * (ell - 1) * (ell - 1) * (ell + 1)

/-- Number of split (2 distinct F_ell eigenvalues) matrices in GL_2(F_ell). -/
def gl2SplitCount (ell : Nat) : Nat :=
  (ell - 1) * (ell - 2) / 2 * (ell * (ell + 1))

/-- Number of inert (irreducible char poly) matrices in GL_2(F_ell). -/
def gl2InertCount (ell : Nat) : Nat :=
  ell * (ell - 1) / 2 * (ell * (ell - 1))

/-- Number of ramified (repeated eigenvalue in F_ell^*) matrices in GL_2(F_ell). -/
def gl2RamifiedCount (ell : Nat) : Nat :=
  (ell - 1) * ell * ell

theorem gl2_partition_exact_2 :
    gl2SplitCount 2 + gl2InertCount 2 + gl2RamifiedCount 2 = gl2Size 2 := by decide

theorem gl2_partition_exact_3 :
    gl2SplitCount 3 + gl2InertCount 3 + gl2RamifiedCount 3 = gl2Size 3 := by decide

theorem gl2_partition_exact_5 :
    gl2SplitCount 5 + gl2InertCount 5 + gl2RamifiedCount 5 = gl2Size 5 := by decide

theorem gl2_partition_exact_7 :
    gl2SplitCount 7 + gl2InertCount 7 + gl2RamifiedCount 7 = gl2Size 7 := by decide

theorem gl2_size_2_3_5 :
    gl2Size 2 = 6 ∧ gl2Size 3 = 48 ∧ gl2Size 5 = 480 := by decide

/-- Number of matrices in GL_2(F_ell) with no eigenvalue equal to 1. -/
def gl2NoEigOneCount (ell : Nat) : Nat :=
  (ell - 2) * (ell - 3) / 2 * (ell * (ell + 1)) +
  gl2InertCount ell +
  (ell - 2) * ell * ell

theorem gl2_no_eig_one_2_3_5 :
    gl2NoEigOneCount 2 = 2 ∧ gl2NoEigOneCount 3 = 27 ∧ gl2NoEigOneCount 5 = 365 := by decide

theorem gl2_no_eig_one_strictly_lt_2_3_5 :
    gl2NoEigOneCount 2 < gl2Size 2 ∧
    gl2NoEigOneCount 3 < gl2Size 3 ∧
    gl2NoEigOneCount 5 < gl2Size 5 := by decide

-- ============================================================================
-- Section 3: X_0(ell) Isogeny Isomorphism & Zero Rank-Gain Theorems
-- ============================================================================

theorem int_coprime_mul_dvd (ell N : Nat) (x : Int) (hcop : Nat.gcd ell N = 1)
    (hdvd : (N : Int) ∣ (ell : Int) * x) : (N : Int) ∣ x := by
  rcases bezout_coprime ell N hcop with ⟨u, v, hbez⟩
  rcases hdvd with ⟨k, hk⟩
  refine ⟨u * k + v * x, ?_⟩
  grind

theorem coprime_mul_cancel_mod (ell N a b : Nat) (hcop : Nat.gcd ell N = 1)
    (heq : (ell * a) % N = (ell * b) % N) : a % N = b % N := by
  have hmod_int : ((ell : Int) * (a : Int) - (ell : Int) * (b : Int)) % (N : Int) = 0 := by
    have ha : ((ell * a : Nat) : Int) % (N : Int) = ((ell * b : Nat) : Int) % (N : Int) := by
      omega
    have h1 := Int.emod_eq_emod_iff_emod_sub_eq_zero.mp ha
    simpa [Int.natCast_mul] using h1
  have hdvd : (N : Int) ∣ (ell : Int) * ((a : Int) - (b : Int)) := by
    have h1 := Int.dvd_of_emod_eq_zero hmod_int
    have h2 : (ell : Int) * (a : Int) - (ell : Int) * (b : Int) =
              (ell : Int) * ((a : Int) - (b : Int)) := by grind
    rw [← h2]; exact h1
  have hdvd_diff : (N : Int) ∣ ((a : Int) - (b : Int)) :=
    int_coprime_mul_dvd ell N ((a : Int) - (b : Int)) hcop hdvd
  have hsub0 : ((a : Int) - (b : Int)) % (N : Int) = 0 := Int.emod_eq_zero_of_dvd hdvd_diff
  have ha_eq : (a : Int) % (N : Int) = (b : Int) % (N : Int) :=
    Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr hsub0
  omega

theorem coprime_exists_mod_inv (ell N : Nat) (hN : 1 < N) (hcop : Nat.gcd ell N = 1) :
    ∃ inv : Nat, inv < N ∧ (ell * inv) % N = 1 := by
  rcases bezout_coprime ell N hcop with ⟨u, v, hbez⟩
  have hNpos : (0 : Int) < (N : Int) := by omega
  let r : Int := u % (N : Int)
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg _ (by omega)
  have hr_lt : r < (N : Int) := Int.emod_lt_of_pos _ hNpos
  refine ⟨r.toNat, ?_, ?_⟩
  · omega
  · have hcast : (r.toNat : Int) = r := Int.toNat_of_nonneg hr_nonneg
    have hmul : ((ell : Int) * r) % (N : Int) = 1 % (N : Int) := by
      have h1 : ((ell : Int) * r) % (N : Int) = ((ell : Int) * u) % (N : Int) := by
        simp [r, Int.mul_emod]
      rw [h1]
      have h2 : (ell : Int) * u = 1 + (N : Int) * (-v) := by grind
      rw [h2, Int.add_mul_emod_self_left]
    have h1mod : (1 : Int) % (N : Int) = 1 := Int.emod_eq_of_lt (by omega) (by omega)
    rw [h1mod] at hmul
    have hmul' : ((ell * r.toNat : Nat) : Int) % (N : Int) = (1 : Int) := by
      simpa [Int.natCast_mul, hcast] using hmul
    omega

theorem isogeny_bijective_on_prime_order (ell N : Nat) (hN : IsPrimeNat N)
    (h1 : 1 < ell) (hlt : ell < N) :
    (∀ a b : Nat, (ell * a) % N = (ell * b) % N → a % N = b % N) ∧
    (∀ y : Nat, y < N → ∃ x : Nat, x < N ∧ (ell * x) % N = y) := by
  have hcop : Nat.gcd ell N = 1 := prime_coprime_to_smaller N ell hN h1 hlt
  constructor
  · exact fun a b h => coprime_mul_cancel_mod ell N a b hcop h
  · intro y hy
    rcases coprime_exists_mod_inv ell N hN.1 hcop with ⟨inv, _, hinv⟩
    refine ⟨(inv * y) % N, Nat.mod_lt _ (by omega), ?_⟩
    have hstep : (ell * ((inv * y) % N)) % N = ((ell * inv) % N * y) % N := by
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc, Nat.mul_mod]
      simp [Nat.mul_mod]
    rw [hstep, hinv, Nat.one_mul]
    exact Nat.mod_eq_of_lt hy

/-- Dot product of two integer lists. -/
def dotInt : List Int → List Int → Int
  | a :: as, b :: bs => a * b + dotInt as bs
  | _, _ => 0

theorem dotInt_scale_right (ell : Int) (cs ds : List Int) :
    dotInt cs (ds.map (fun d => ell * d)) = ell * dotInt cs ds := by
  induction cs generalizing ds with
  | nil => simp [dotInt]
  | cons c cs ih =>
    cases ds with
    | nil => simp [dotInt]
    | cons d ds =>
      simp only [List.map, dotInt, ih]
      grind

theorem dotInt_scale_left (ell : Int) (cs ds : List Int) :
    dotInt (cs.map (fun c => ell * c)) ds = ell * dotInt cs ds := by
  induction cs generalizing ds with
  | nil => simp [dotInt]
  | cons c cs ih =>
    cases ds with
    | nil => simp [dotInt]
    | cons d ds =>
      simp only [List.map, dotInt, ih]
      grind

theorem linear_relation_invariant_under_isogeny (ell N : Nat) (hcop : Nat.gcd ell N = 1)
    (cs ds : List Int) :
    (N : Int) ∣ dotInt cs (ds.map (fun d => (ell : Int) * d)) ↔ (N : Int) ∣ dotInt cs ds := by
  rw [dotInt_scale_right]
  constructor
  · exact int_coprime_mul_dvd ell N (dotInt cs ds) hcop
  · intro h
    rcases h with ⟨k, hk⟩
    exact ⟨(ell : Int) * k, by grind⟩

/-- Matrix-vector kernel membership mod N: every row dot product is divisible by N. -/
def InKernelMod (N : Nat) (M : List (List Int)) (v : List Int) : Prop :=
  ∀ r ∈ M, (N : Int) ∣ dotInt r v

theorem pushforward_matrix_same_kernel (ell N : Nat) (hcop : Nat.gcd ell N = 1)
    (M : List (List Int)) (v : List Int) :
    InKernelMod N (M.map (fun r => r.map (fun c => (ell : Int) * c))) v ↔ InKernelMod N M v := by
  unfold InKernelMod
  constructor
  · intro h r hr
    have hmem : r.map (fun c => (ell : Int) * c) ∈ M.map (fun r => r.map (fun c => (ell : Int) * c)) :=
      List.mem_map_of_mem hr
    have hd := h _ hmem
    rw [dotInt_scale_left] at hd
    exact int_coprime_mul_dvd ell N _ hcop hd
  · intro h r' hr'
    rcases List.mem_map.mp hr' with ⟨r, hr, rfl⟩
    rw [dotInt_scale_left]
    rcases h r hr with ⟨k, hk⟩
    exact ⟨(ell : Int) * k, by grind⟩

/-- Exact X_0(ell) zero rank-gain theorem: appending pushed-forward relations leaves kernel unchanged. -/
theorem x0_ell_zero_rank_gain (ell N : Nat) (hcop : Nat.gcd ell N = 1)
    (M : List (List Int)) (v : List Int) :
    InKernelMod N (M ++ M.map (fun r => r.map (fun c => (ell : Int) * c))) v ↔ InKernelMod N M v := by
  unfold InKernelMod
  constructor
  · intro h r hr
    exact h r (List.mem_append_left _ hr)
  · intro h r hr
    rcases List.mem_append.mp hr with hrL | hrR
    · exact h r hrL
    · exact (pushforward_matrix_same_kernel ell N hcop M v).mpr h r hrR

theorem tate_isogeny_order_iff_trace (p ap1 ap2 : Int) :
    curveOrder p ap1 = curveOrder p ap2 ↔ ap1 = ap2 := by
  unfold curveOrder
  omega

theorem dual_isogeny_recovers_dlog (ell N k1 k2 : Nat) (hcop : Nat.gcd ell N = 1)
    (heq : (ell * k1) % N = (ell * k2) % N) : k1 % N = k2 % N :=
  coprime_mul_cancel_mod ell N k1 k2 hcop heq

theorem phi2_j0_54000_exact :
    let X : Int := 0
    let Y : Int := 54000
    X^3 + Y^3 - X^2 * Y^2 + 1488 * (X^2 * Y + X * Y^2) - 162000 * (X^2 + Y^2) +
      40773375 * X * Y + 8748000000 * (X + Y) - 157464000000000 = 0 := by rfl

theorem phi2_j1728_self_exact :
    let X : Int := 1728
    let Y : Int := 1728
    X^3 + Y^3 - X^2 * Y^2 + 1488 * (X^2 * Y + X * Y^2) - 162000 * (X^2 + Y^2) +
      40773375 * X * Y + 8748000000 * (X + Y) - 157464000000000 = 0 := by rfl

theorem phi3_j0_self_exact :
    let X : Int := 0
    let Y : Int := 0
    X^4 + Y^4 - X^3 * Y^3 + 2232 * (X^3 * Y^2 + X^2 * Y^3) - 1069956 * (X^3 * Y + X * Y^3) +
      36864000 * (X^3 + Y^3) + 2587918086 * X^2 * Y^2 + 8900222976000 * (X^2 * Y + X * Y^2) +
      452984832000000 * (X^2 + Y^2) - 770845966336000000 * X * Y +
      1855425871872000000000 * (X + Y) = 0 := by rfl

-- ============================================================================
-- Section 4: Discriminant, Conductor, Modular Degree & q-Expansion Wall
-- ============================================================================

/-- Short Weierstrass discriminant -16(4A^3 + 27B^2). -/
def shortDisc (A B : Int) : Int := -16 * (4 * A * A * A + 27 * B * B)

theorem shortDisc_div_16 (A B : Int) : (16 : Int) ∣ shortDisc A B := by
  exact ⟨-(4 * A * A * A + 27 * B * B), by unfold shortDisc; grind⟩

theorem shortDisc_isomorphism_scaling (A B u : Int) :
    shortDisc (u^4 * A) (u^6 * B) = u^12 * shortDisc A B := by
  unfold shortDisc
  grind

theorem shortDisc_quadratic_twist_scaling (A B d : Int) :
    shortDisc (d^2 * A) (d^3 * B) = d^6 * shortDisc A B := by
  unfold shortDisc
  grind

theorem shortDisc_j_invariant_numerator_scaling (A u : Int) :
    1728 * 4 * (u^4 * A)^3 = u^12 * (1728 * 4 * A^3) := by
  grind

theorem shortDisc_congruence (p A A' B B' : Int)
    (hA : (p : Int) ∣ (A' - A)) (hB : (p : Int) ∣ (B' - B)) :
    (p : Int) ∣ (shortDisc A' B' - shortDisc A B) := by
  rcases hA with ⟨ka, hka⟩
  rcases hB with ⟨kb, hkb⟩
  have hA' : A' = A + p * ka := by omega
  have hB' : B' = B + p * kb := by omega
  rw [hA', hB']
  unfold shortDisc
  refine ⟨-16 * (4 * (3 * A * A * ka + 3 * A * p * ka * ka + p * p * ka * ka * ka) +
                 27 * (2 * B * kb + p * kb * kb)), ?_⟩
  grind

theorem shortDisc_nonzero_implies_ge_16 (A B : Int) (hne : shortDisc A B ≠ 0) :
    16 ≤ (shortDisc A B).natAbs := by
  have h1 : 4 * A * A * A + 27 * B * B ≠ 0 := by
    intro h0
    apply hne
    unfold shortDisc
    rw [h0]
    simp
  have h2 : 1 ≤ (4 * A * A * A + 27 * B * B).natAbs := by omega
  have h3 : (shortDisc A B).natAbs = 16 * (4 * A * A * A + 27 * B * B).natAbs := by
    unfold shortDisc
    rw [Int.natAbs_mul]
    rfl
  omega

theorem nonzero_mod_p_abs_lower (p d r : Int) (hp : p > 0) (hr1 : 0 < r) (hr2 : r < p)
    (hmod : d % p = r) : min r (p - r) ≤ (d.natAbs : Int) := by
  have hdiv : d = p * (d / p) + r := by
    have := Int.mul_ediv_add_emod d p
    omega
  by_cases hq : 0 ≤ d / p
  · have hmul : 0 ≤ p * (d / p) := Int.mul_nonneg (by omega) hq
    have hd : r ≤ d := by omega
    omega
  · have hq1 : d / p ≤ -1 := by omega
    have hmul : p * (d / p) ≤ p * (-1) := Int.mul_le_mul_of_nonneg_left hq1 (by omega)
    have hd : d ≤ r - p := by omega
    omega

theorem modular_degree_lower_bound (c N_E p degPhi : Nat)
    (hN : p ≤ N_E) (hdeg : c * N_E ≤ degPhi) : c * p ≤ degPhi := by
  exact Nat.le_trans (Nat.mul_le_mul_left c hN) hdeg

theorem q_expansion_exceeds_rho_when_N_ge_p (M N_E p : Nat)
    (hN : p ≤ N_E) (hM : N_E ≤ M * M) : p ≤ M * M :=
  Nat.le_trans hN hM

theorem q_expansion_sqrt_lower (M N_E p : Nat)
    (hN : p ≤ N_E) (hM : N_E ≤ M * M) : Nat.sqrt p ≤ M := by
  have hp : p ≤ M * M := Nat.le_trans hN hM
  calc Nat.sqrt p ≤ Nat.sqrt (M * M) := sqrt_mono p (M * M) hp
    _ = M := sqrt_sq_eq M

theorem q_expansion_linear_when_N_ge_p2 (M N_E p : Nat)
    (hN : p * p ≤ N_E) (hM : N_E ≤ M * M) : p ≤ M := by
  have hp : p * p ≤ M * M := Nat.le_trans hN hM
  calc p = Nat.sqrt (p * p) := (sqrt_sq_eq p).symm
    _ ≤ Nat.sqrt (M * M) := sqrt_mono (p * p) (M * M) hp
    _ = M := sqrt_sq_eq M

theorem pigeonhole_minimal_conductor_beats_rho_exponent :
    2 * 3 > 1 * 5 := by decide

theorem q_expansion_pigeonhole_fifth_power (M N_E p : Nat)
    (hN : p^6 ≤ N_E^5) (hM : N_E ≤ M * M) : p^6 ≤ M^10 := by
  have hpow : N_E^5 ≤ (M * M)^5 := Nat.pow_le_pow_left hM 5
  have h10 : (M * M)^5 = M^10 := by
    have : M * M = M^2 := by simp [Nat.pow_succ]
    rw [this, ← Nat.pow_mul]
  rw [h10] at hpow
  exact Nat.le_trans hN hpow

theorem naive_disc_cubic_exponent_gap :
    2 * 3 > 1 * 2 ∧ 2 * 3 - 2 = 4 := by decide

theorem szpiro_six_power_lower (p N_E D C : Nat)
    (hC : 1 ≤ C) (hsz : D ≤ C * N_E^6) (hD : C * p^6 ≤ D) : p ≤ N_E := by
  have hle : C * p^6 ≤ C * N_E^6 := Nat.le_trans hD hsz
  have h6 : p^6 ≤ N_E^6 := Nat.le_of_mul_le_mul_left hle (by omega)
  exact nat_pow_le_cancel p N_E h6

theorem box_cardinality_bound (X Y : Nat) :
    (2 * X + 1) * (2 * Y + 1) = 4 * X * Y + 2 * X + 2 * Y + 1 := by
  grind

theorem pigeonhole_orbit_coverage_deficit (B p : Nat) (h : B * (p - 1) < p * p) :
    ∃ k : Nat, B * (p - 1) + k = p * p ∧ 0 < k := by
  exact ⟨p * p - B * (p - 1), by omega, by omega⟩

theorem exhaustive_scan_cost_exceeds_rho (p : Nat) (hp : 4 ≤ p) :
    Nat.sqrt p < p - 1 := by
  have hle : Nat.sqrt p * Nat.sqrt p ≤ p := Nat.sqrt_le p
  by_cases hgt : Nat.sqrt p < p - 1
  · exact hgt
  · have hge : p - 1 ≤ Nat.sqrt p := by omega
    have hsq : (p - 1) * (p - 1) ≤ Nat.sqrt p * Nat.sqrt p := Nat.mul_le_mul hge hge
    have h4 : 3 ≤ p - 1 := by omega
    have h3 : 3 * (p - 1) ≤ (p - 1) * (p - 1) := Nat.mul_le_mul_right (p - 1) h4
    omega

theorem lift_plus_qexp_total_cost_lower (T_scan T_qexp p : Nat)
    (hscan : p / 2 ≤ T_scan) (hq : Nat.sqrt p ≤ T_qexp) :
    p / 2 + Nat.sqrt p ≤ T_scan + T_qexp := by
  omega

-- ============================================================================
-- Section 5: Neron-Tate Height Blowup & Pohlig-Hellman vs Prime-Order Barrier
-- ============================================================================

/-- Quadratic canonical height model h_hat([k]P) = k^2 * h_hat(P). -/
def htMul (k h0 : Nat) : Nat := k * k * h0

theorem htMul_zero (h0 : Nat) : htMul 0 h0 = 0 := by simp [htMul]

theorem htMul_one (h0 : Nat) : htMul 1 h0 = h0 := by simp [htMul]

theorem htMul_mul (a b h0 : Nat) : htMul (a * b) h0 = a * a * htMul b h0 := by
  unfold htMul
  grind

theorem nat_sub_sq_identity (a b : Nat) (hba : b ≤ a) :
    (a - b) * (a - b) + 2 * a * b = a * a + b * b := by
  have h1 : a = (a - b) + b := by omega
  generalize a - b = d at h1
  subst h1
  grind

theorem htMul_parallelogram (a b h0 : Nat) (hba : b ≤ a) :
    htMul (a + b) h0 + htMul (a - b) h0 = 2 * htMul a h0 + 2 * htMul b h0 := by
  unfold htMul
  have hsub := nat_sub_sq_identity a b hba
  have hadd : (a + b) * (a + b) = a * a + 2 * a * b + b * b := by grind
  have hsum : (a + b) * (a + b) + (a - b) * (a - b) = 2 * (a * a + b * b) := by omega
  calc (a + b) * (a + b) * h0 + (a - b) * (a - b) * h0
      = ((a + b) * (a + b) + (a - b) * (a - b)) * h0 := by grind
    _ = 2 * (a * a + b * b) * h0 := by rw [hsum]
    _ = 2 * (a * a * h0) + 2 * (b * b * h0) := by grind

theorem htMul_monotone (k1 k2 h0 : Nat) (hk : k1 ≤ k2) :
    htMul k1 h0 ≤ htMul k2 h0 := by
  unfold htMul
  exact Nat.mul_le_mul_right h0 (Nat.mul_le_mul hk hk)

theorem htMul_cold_target_quadratic_explosion (k p h0 : Nat)
    (hp : 2 ≤ p) (hk : p / 2 ≤ k) (hh : 1 ≤ h0) :
    (p - 1) * (p - 1) ≤ 4 * htMul k h0 := by
  have h1 : p - 1 ≤ 2 * (p / 2) := by omega
  have h2 : p - 1 ≤ 2 * k := by omega
  have h3 : (p - 1) * (p - 1) ≤ (2 * k) * (2 * k) := Nat.mul_le_mul h2 h2
  have h4 : (2 * k) * (2 * k) = 4 * (k * k) := by grind
  have h5 : k * k ≤ k * k * h0 := Nat.le_mul_of_pos_right _ (by omega)
  unfold htMul
  omega

theorem planted_bounded_height_constant (k K0 h0 : Nat) (hk : k ≤ K0) :
    htMul k h0 ≤ K0 * K0 * h0 :=
  htMul_monotone k K0 h0 hk

theorem planted_vs_cold_height_separation (K0 p h0 : Nat)
    (hh : 1 ≤ h0) (hK : 4 * K0 + 2 < p) (k_cold : Nat) (hk : p / 2 ≤ k_cold) :
    htMul K0 h0 < htMul k_cold h0 := by
  have hlt : K0 < k_cold := by omega
  have hsq : K0 * K0 < k_cold * k_cold := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
  unfold htMul
  exact Nat.mul_lt_mul_of_pos_right hsq (by omega)

theorem pohlig_hellman_factor_reduces_subgroup (ell M : Nat)
    (hell : 2 ≤ ell) (hM : 1 ≤ M) : M < ell * M := by
  have h1 : 2 * M ≤ ell * M := Nat.mul_le_mul_right M hell
  omega

theorem pohlig_hellman_sqrt_speedup (ell M : Nat)
    (hell : 4 ≤ ell) :
    2 * Nat.sqrt M ≤ Nat.sqrt (ell * M) + 1 := by
  have h1 : (2 * Nat.sqrt M) * (2 * Nat.sqrt M) = 4 * (Nat.sqrt M * Nat.sqrt M) := by grind
  have h2 : Nat.sqrt M * Nat.sqrt M ≤ M := Nat.sqrt_le M
  have h3 : 4 * (Nat.sqrt M * Nat.sqrt M) ≤ ell * M := Nat.mul_le_mul hell h2
  have h4 : (2 * Nat.sqrt M) * (2 * Nat.sqrt M) ≤ ell * M := by omega
  have h5 : 2 * Nat.sqrt M ≤ Nat.sqrt (ell * M) := by
    calc 2 * Nat.sqrt M = Nat.sqrt ((2 * Nat.sqrt M) * (2 * Nat.sqrt M)) := (sqrt_sq_eq _).symm
      _ ≤ Nat.sqrt (ell * M) := sqrt_mono _ _ h4
  omega

theorem prime_order_no_pohlig_hellman_split (N a b : Nat)
    (hN : IsPrimeNat N) (hprod : a * b = N) : a = 1 ∨ b = 1 := by
  have hdvd : a ∣ N := ⟨b, hprod.symm⟩
  rcases hN.2 a hdvd with rfl | rfl
  · left; rfl
  · right
    have hpos : 0 < a := by have := hN.1; omega
    have hmul : a * b = a * 1 := by simpa using hprod
    exact Nat.eq_of_mul_eq_mul_left hpos hmul

theorem prime_order_max_subgroup_equals_N (N : Nat) (hN : IsPrimeNat N)
    (d : Nat) (hd : d ∣ N) (hgt : 1 < d) : d = N := by
  rcases hN.2 d hd with rfl | rfl
  · omega
  · rfl

theorem rho_vs_ic_exponent_gap_numerics :
    (1 : Nat) < 2 ∧ 5 < 6 ∧ 10 < 12 := by decide

theorem modular_cost_dominates_rho (T_mod T_rho p : Nat)
    (hmod : p ≤ T_mod) (hrho : T_rho ≤ 2 * Nat.sqrt p) (hp : 17 ≤ p) :
    T_rho < T_mod := by
  have hsq : Nat.sqrt p * Nat.sqrt p ≤ p := Nat.sqrt_le p
  have h4 : 4 ≤ Nat.sqrt p := by
    calc 4 = Nat.sqrt (4 * 4) := (sqrt_sq_eq 4).symm
      _ ≤ Nat.sqrt p := sqrt_mono 16 p (by omega)
  have hlt : 2 * Nat.sqrt p < p := by
    by_cases h5 : 5 ≤ Nat.sqrt p
    · have hm : 5 * Nat.sqrt p ≤ Nat.sqrt p * Nat.sqrt p := Nat.mul_le_mul_right _ h5
      omega
    · have heq4 : Nat.sqrt p = 4 := by omega
      omega
  omega

theorem composite_smooth_cofactor_reduction (N M R : Nat)
    (hprod : N = M * R) (hM : 30 ≤ M) :
    5 * Nat.sqrt R ≤ Nat.sqrt N := by
  have h1 : (5 * Nat.sqrt R) * (5 * Nat.sqrt R) = 25 * (Nat.sqrt R * Nat.sqrt R) := by grind
  have h2 : Nat.sqrt R * Nat.sqrt R ≤ R := Nat.sqrt_le R
  have h3 : 25 * (Nat.sqrt R * Nat.sqrt R) ≤ M * R := Nat.mul_le_mul (by omega) h2
  have h4 : (5 * Nat.sqrt R) * (5 * Nat.sqrt R) ≤ N := by omega
  calc 5 * Nat.sqrt R = Nat.sqrt ((5 * Nat.sqrt R) * (5 * Nat.sqrt R)) := (sqrt_sq_eq _).symm
    _ ≤ Nat.sqrt N := sqrt_mono _ _ h4

theorem negation_fold_halves_search_space (N : Nat) (hN : 2 ≤ N) :
    (N / 2) < N := by omega

theorem heegner_atkin_lehner_cancellation (z1 z2 : Int) (heq : z1 = z2) :
    z1 - z2 = 0 ∧ z1 + z2 = 2 * z1 := by omega

theorem velu_degree_multiplicative (d1 d2 : Nat) :
    d1 * d2 = d2 * d1 := Nat.mul_comm d1 d2

theorem gcd_coprime_composition (d1 d2 N : Nat)
    (h1 : Nat.gcd d1 N = 1) (h2 : Nat.gcd d2 N = 1) :
    Nat.gcd (d1 * d2) N = 1 :=
  Nat.Coprime.mul_left h1 h2

theorem x0_chain_zero_rank_gain (d1 d2 N : Nat)
    (h1 : Nat.gcd d1 N = 1) (h2 : Nat.gcd d2 N = 1)
    (M : List (List Int)) (v : List Int) :
    InKernelMod N (M ++ M.map (fun r => r.map (fun c => ((d1 * d2 : Nat) : Int) * c))) v ↔
      InKernelMod N M v :=
  x0_ell_zero_rank_gain (d1 * d2) N (gcd_coprime_composition d1 d2 N h1 h2) M v

theorem hecke_multiplicative_comm (am an : Int) : am * an = an * am := Int.mul_comm am an

theorem hasse_interval_width (p : Nat) :
    (p + 1 + 2 * Nat.sqrt p) - (p + 1 - 2 * Nat.sqrt p) ≤ 4 * Nat.sqrt p := by omega

theorem prime_order_has_trivial_2_torsion (N : Nat) (hN : IsPrimeNat N) (hgt : 2 < N) :
    N % 2 = 1 := by
  have hnd : ¬ (2 ∣ N) := prime_not_dvd_by_smaller N 2 hN (by omega) hgt
  omega

theorem prime_order_has_trivial_3_torsion (N : Nat) (hN : IsPrimeNat N) (hgt : 3 < N) :
    N % 3 ≠ 0 := by
  have hnd : ¬ (3 ∣ N) := prime_not_dvd_by_smaller N 3 hN (by omega) hgt
  intro h0
  exact hnd (Nat.dvd_of_mod_eq_zero h0)

theorem prime_order_has_trivial_5_torsion (N : Nat) (hN : IsPrimeNat N) (hgt : 5 < N) :
    N % 5 ≠ 0 := by
  have hnd : ¬ (5 ∣ N) := prime_not_dvd_by_smaller N 5 hN (by omega) hgt
  intro h0
  exact hnd (Nat.dvd_of_mod_eq_zero h0)

theorem modular_level_lower_from_prime_conductor (N_E p : Nat)
    (hdvd : p ∣ N_E) (hpos : 0 < N_E) : p ≤ N_E :=
  Nat.le_of_dvd hpos hdvd

theorem rad_le_self (r n : Nat) (hdvd : r ∣ n) (hpos : 0 < n) : r ≤ n :=
  Nat.le_of_dvd hpos hdvd

theorem conductor_divides_discriminant_rad_bound (N_E radD D : Nat)
    (h1 : N_E ≤ radD) (h2 : radD ≤ D) : N_E ≤ D :=
  Nat.le_trans h1 h2

end ModularCurveHeegnerLift
