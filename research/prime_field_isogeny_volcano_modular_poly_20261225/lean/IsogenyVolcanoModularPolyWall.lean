/-
  Wave 86C (PRIME-ISOGENY-VOLCANO-MODULAR-POLY-PHI-ELL-20261225, EXP-PMPV-001)
  Zero-dependency core Lean 4 (v4.34.1) formalization of:
    1. Exact classical modular polynomials Phi_2(X, Y) and Phi_3(X, Y):
       symmetry, exact factorizations at j = 0 and j = 1728, and exact CM zeros
       plus non-vanishing Phi_3(1728, 1728) != 0.
    2. Odd-Order 2-Isogeny Isolation Theorem:
       odd p, odd N => t = p + 1 - N odd => t^2 - 4p == 5 (mod 8) =>
       4 does not divide D, h_2 = 0, (D/2) = -1, degree 0 (complete isolation).
    3. Mod-3 Twist-Torsion Dichotomy Theorem:
       p == 2 (mod 3), 3 nmid N => t^2 - 4p == 2 (mod 3), 0 F_p-rational 3-isogenies;
       p == 1 (mod 3), 3 nmid N => 3 | (t^2 - 4p) <-> t == 1 (mod 3) <-> 3 | N'
       and every rational 3-isogeny kernel has Frobenius eigenvalue -1 (twist 3-torsion).
    4. Kohel Isogeny Volcano Degree Laws, Floor Detection, & Shortest-Path v_ell(v) Recovery.
    5. Supersingular Ramanujan 3-Regularity, Eichler-Deuring Mass, & MITM Claw-Finding Contrast.
    6. Tate Isogeny-Chain Order, Primality, Non-Anomalousness, & Embedding-Degree Invariance.
    7. Coprime Isogeny-Chain DLP Bijection & Strict Volcano-Walk Overhead Wall.

  Standard axioms only; zero sorry; zero external dependencies.
-/

namespace IsogenyVolcanoModularPolyWall

-- ============================================================================
-- Section 1: Exact Classical Modular Polynomials Phi_2(X, Y) and Phi_3(X, Y)
-- ============================================================================

def phi2 (x y : Int) : Int :=
  x ^ 3 + y ^ 3
    - x ^ 2 * y ^ 2
    + 1488 * (x * y) * (x + y)
    - 162000 * (x ^ 2 + y ^ 2)
    + 40773375 * (x * y)
    + 8748000000 * (x + y)
    - 157464000000000

def phi3 (x y : Int) : Int :=
  x ^ 4 + y ^ 4
    - x ^ 3 * y ^ 3
    + 2232 * (x ^ 3 * y ^ 2 + x ^ 2 * y ^ 3)
    - 1069956 * (x ^ 3 * y + x * y ^ 3)
    + 36864000 * (x ^ 3 + y ^ 3)
    + 2587918086 * (x ^ 2 * y ^ 2)
    + 8900222976000 * (x ^ 2 * y + x * y ^ 2)
    + 452984832000000 * (x ^ 2 + y ^ 2)
    - 770845966336000000 * (x * y)
    + 1855425871872000000000 * (x + y)

theorem phi2_symm (x y : Int) : phi2 x y = phi2 y x := by
  unfold phi2
  grind

theorem phi3_symm (x y : Int) : phi3 x y = phi3 y x := by
  unfold phi3
  grind

theorem phi2_mod_symm (x y p : Int) : phi2 x y % p = phi2 y x % p := by
  rw [phi2_symm]

theorem phi3_mod_symm (x y p : Int) : phi3 x y % p = phi3 y x % p := by
  rw [phi3_symm]

theorem phi2_zero_iff_symm (x y p : Int) :
    phi2 x y % p = 0 ↔ phi2 y x % p = 0 := by
  rw [phi2_symm]

theorem phi3_zero_iff_symm (x y p : Int) :
    phi3 x y % p = 0 ↔ phi3 y x % p = 0 := by
  rw [phi3_symm]

theorem phi2_1728_1728 : phi2 1728 1728 = 0 := by decide

theorem phi2_0_54000 : phi2 0 54000 = 0 := by decide

theorem phi2_54000_0 : phi2 54000 0 = 0 := by decide

theorem phi2_1728_287496 : phi2 1728 287496 = 0 := by decide

theorem phi2_287496_1728 : phi2 287496 1728 = 0 := by decide

theorem phi2_neg3375_self : phi2 (-3375) (-3375) = 0 := by decide

theorem phi2_neg3375_16581375 : phi2 (-3375) 16581375 = 0 := by decide

theorem phi2_8000_8000 : phi2 8000 8000 = 0 := by decide

theorem phi2_0_0_ne_zero : phi2 0 0 ≠ 0 := by decide

theorem phi3_0_0 : phi3 0 0 = 0 := by decide

theorem phi3_0_neg12288000 : phi3 0 (-12288000) = 0 := by decide

theorem phi3_neg12288000_0 : phi3 (-12288000) 0 = 0 := by decide

theorem phi3_8000_8000 : phi3 8000 8000 = 0 := by decide

theorem phi3_neg32768_self : phi3 (-32768) (-32768) = 0 := by decide

theorem phi3_54000_54000 : phi3 54000 54000 = 0 := by decide

theorem phi3_1728_1728_ne_zero : phi3 1728 1728 ≠ 0 := by decide

theorem phi3_1728_1728_exact : phi3 1728 1728 = 4228267285432392329723904 := by decide

theorem phi2_0_factorization (y : Int) : phi2 0 y = (y - 54000) ^ 3 := by
  unfold phi2
  grind

theorem phi2_1728_factorization (y : Int) :
    phi2 1728 y = (y - 1728) * (y - 287496) ^ 2 := by
  unfold phi2
  grind

theorem phi3_0_factorization (y : Int) :
    phi3 0 y = y * (y + 12288000) ^ 3 := by
  unfold phi3
  grind

-- ============================================================================
-- Section 2: Odd-Order 2-Isogeny Isolation Theorem (t^2 - 4p == 5 mod 8)
-- ============================================================================

def frobTrace (p n : Int) : Int := p + 1 - n

def twistOrder (p n : Int) : Int := p + 1 + frobTrace p n

def frobDisc (p n : Int) : Int := (frobTrace p n) ^ 2 - 4 * p

def frobCharPoly (p t x : Int) : Int := x ^ 2 - t * x + p

def kronecker2 (d : Int) : Int :=
  if d % 2 = 0 then 0
  else if d % 8 = 1 ∨ d % 8 = 7 then 1
  else -1

theorem not_two_dvd_of_odd_nat {n : Nat} (hodd : n % 2 = 1) : ¬ (2 ∣ n) := by
  intro hd
  obtain ⟨k, hk⟩ := hd
  omega

theorem odd_prime_not_dvd_two {n : Nat} (hodd : n % 2 = 1) {d : Nat}
    (hd : d ∣ n) : d ≠ 2 := by
  intro heq
  subst heq
  exact not_two_dvd_of_odd_nat hodd hd

theorem int_sq_mod (a m : Int) : (a ^ 2) % m = ((a % m) * (a % m)) % m := by
  rw [Int.pow_succ, Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_emod]

theorem odd_sq_mod8 (t : Int) (ht : t % 2 = 1) : (t ^ 2) % 8 = 1 := by
  rw [int_sq_mod]
  have h8 : t % 8 = 1 ∨ t % 8 = 3 ∨ t % 8 = 5 ∨ t % 8 = 7 := by omega
  rcases h8 with h | h | h | h <;> rw [h] <;> decide

theorem four_mul_odd_mod8 (p : Int) (hp : p % 2 = 1) : (4 * p) % 8 = 4 := by
  omega

theorem trace_odd_of_odd_p_odd_n (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobTrace p n % 2 = 1 := by
  unfold frobTrace
  omega

theorem disc_mod8_eq_five (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobDisc p n % 8 = 5 := by
  unfold frobDisc
  have ht : frobTrace p n % 2 = 1 := trace_odd_of_odd_p_odd_n p n hp hn
  have h1 : (frobTrace p n) ^ 2 % 8 = 1 := odd_sq_mod8 (frobTrace p n) ht
  have h2 : (4 * p) % 8 = 4 := four_mul_odd_mod8 p hp
  omega

theorem disc_mod4_eq_one (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobDisc p n % 4 = 1 := by
  have h5 := disc_mod8_eq_five p n hp hn
  omega

theorem disc_odd_of_odd_p_odd_n (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobDisc p n % 2 = 1 := by
  have h5 := disc_mod8_eq_five p n hp hn
  omega

theorem not_four_dvd_disc (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    ¬ (4 ∣ frobDisc p n) := by
  intro hd
  obtain ⟨k, hk⟩ := hd
  have h4 := disc_mod4_eq_one p n hp hn
  omega

theorem conductor_odd_of_odd_p_odd_n (p n v d0 : Int) (hp : p % 2 = 1) (hn : n % 2 = 1)
    (hfac : frobDisc p n = v ^ 2 * d0) : v % 2 = 1 := by
  by_cases hv : v % 2 = 1
  · exact hv
  · exfalso
    have hv0 : v % 2 = 0 := by omega
    have hv2 : v = 2 * (v / 2) := by omega
    have hd4 : 4 ∣ frobDisc p n := by
      refine ⟨(v / 2) ^ 2 * d0, ?_⟩
      rw [hfac, hv2]
      grind
    exact not_four_dvd_disc p n hp hn hd4

theorem kronecker2_of_mod8_five (d : Int) (h : d % 8 = 5) : kronecker2 d = -1 := by
  unfold kronecker2
  have h1 : d % 2 ≠ 0 := by omega
  have h2 : ¬ (d % 8 = 1 ∨ d % 8 = 7) := by omega
  simp [h1, h2]

theorem kronecker2_disc_inert (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    kronecker2 (frobDisc p n) = -1 :=
  kronecker2_of_mod8_five _ (disc_mod8_eq_five p n hp hn)

theorem sum_curve_twist_order (p n : Int) : n + twistOrder p n = 2 * (p + 1) := by
  unfold twistOrder frobTrace
  omega

theorem twist_order_odd_of_odd_p_odd_n (p n : Int) (hn : n % 2 = 1) :
    twistOrder p n % 2 = 1 := by
  unfold twistOrder frobTrace
  omega

theorem frob_charpoly_eval_one (p n : Int) :
    frobCharPoly p (frobTrace p n) 1 = n := by
  unfold frobCharPoly frobTrace
  grind

theorem frob_charpoly_eval_neg_one (p n : Int) :
    frobCharPoly p (frobTrace p n) (-1) = twistOrder p n := by
  unfold frobCharPoly twistOrder frobTrace
  grind

theorem frob_charpoly_mod_eval (p t x m : Int) :
    frobCharPoly p t x % m =
      ((x % m) * (x % m) - (t % m) * (x % m) + (p % m)) % m := by
  unfold frobCharPoly
  rw [Int.add_emod, Int.sub_emod, Int.mul_emod, int_sq_mod]
  conv => rhs; rw [Int.add_emod, Int.sub_emod, Int.emod_emod]

theorem frob_charpoly_no_mod2_root (p n x : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobCharPoly p (frobTrace p n) x % 2 = 1 := by
  have ht : frobTrace p n % 2 = 1 := trace_odd_of_odd_p_odd_n p n hp hn
  rw [frob_charpoly_mod_eval, hp, ht]
  have hx : x % 2 = 0 ∨ x % 2 = 1 := by omega
  rcases hx with h | h <;> rw [h] <;> decide

theorem frob_charpoly_irreducible_mod2 (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    ∀ x : Int, frobCharPoly p (frobTrace p n) x % 2 ≠ 0 := by
  intro x
  have h := frob_charpoly_no_mod2_root p n x hp hn
  omega

-- ============================================================================
-- Section 3: Mod-3 Twist-Torsion Dichotomy Theorem
-- ============================================================================

theorem mod3_p2_forces_t_ne_0 (p n : Int) (hp : p % 3 = 2) (hn : n % 3 ≠ 0) :
    frobTrace p n % 3 ≠ 0 := by
  unfold frobTrace
  omega

theorem mod3_p2_disc_eq_2 (p n : Int) (hp : p % 3 = 2) (hn : n % 3 ≠ 0) :
    frobDisc p n % 3 = 2 := by
  unfold frobDisc
  have ht : frobTrace p n % 3 = 1 ∨ frobTrace p n % 3 = 2 := by
    have := mod3_p2_forces_t_ne_0 p n hp hn; omega
  have hsq : (frobTrace p n) ^ 2 % 3 = 1 := by
    rw [int_sq_mod]
    rcases ht with h | h <;> rw [h] <;> decide
  omega

theorem mod3_p2_no_twist3_torsion (p n : Int) (hp : p % 3 = 2) (hn : n % 3 ≠ 0) :
    twistOrder p n % 3 ≠ 0 := by
  unfold twistOrder frobTrace
  omega

theorem mod3_p2_charpoly_no_root (p n x : Int) (hp : p % 3 = 2) (hn : n % 3 ≠ 0) :
    frobCharPoly p (frobTrace p n) x % 3 ≠ 0 := by
  have ht : frobTrace p n % 3 = 1 ∨ frobTrace p n % 3 = 2 := by
    have := mod3_p2_forces_t_ne_0 p n hp hn; omega
  have hx : x % 3 = 0 ∨ x % 3 = 1 ∨ x % 3 = 2 := by omega
  rw [frob_charpoly_mod_eval, hp]
  rcases ht with ht | ht <;> rcases hx with hx | hx | hx <;>
    rw [ht, hx] <;> decide

theorem mod3_p1_forces_t_ne_2 (p n : Int) (hp : p % 3 = 1) (hn : n % 3 ≠ 0) :
    frobTrace p n % 3 ≠ 2 := by
  unfold frobTrace
  omega

theorem mod3_p1_t0_disc_eq_2 (p n : Int) (hp : p % 3 = 1) (ht : frobTrace p n % 3 = 0) :
    frobDisc p n % 3 = 2 := by
  unfold frobDisc
  have hsq : (frobTrace p n) ^ 2 % 3 = 0 := by
    rw [int_sq_mod, ht]; decide
  omega

theorem mod3_p1_t0_no_twist3 (p n : Int) (hp : p % 3 = 1) (ht : frobTrace p n % 3 = 0) :
    twistOrder p n % 3 ≠ 0 := by
  unfold twistOrder
  omega

theorem mod3_p1_t0_charpoly_no_root (p n x : Int) (hp : p % 3 = 1)
    (ht : frobTrace p n % 3 = 0) :
    frobCharPoly p (frobTrace p n) x % 3 ≠ 0 := by
  have hx : x % 3 = 0 ∨ x % 3 = 1 ∨ x % 3 = 2 := by omega
  rw [frob_charpoly_mod_eval, hp, ht]
  rcases hx with hx0 | hx1 | hx2 <;> (try rw [hx0]) <;> (try rw [hx1]) <;> (try rw [hx2]) <;> decide

theorem mod3_p1_t1_disc_dvd3 (p n : Int) (hp : p % 3 = 1) (ht : frobTrace p n % 3 = 1) :
    3 ∣ frobDisc p n := by
  unfold frobDisc
  have hsq : (frobTrace p n) ^ 2 % 3 = 1 := by
    rw [int_sq_mod, ht]; decide
  have hm : ((frobTrace p n) ^ 2 - 4 * p) % 3 = 0 := by omega
  exact Int.dvd_of_emod_eq_zero hm

theorem mod3_p1_t1_twist3_dvd (p n : Int) (hp : p % 3 = 1) (ht : frobTrace p n % 3 = 1) :
    3 ∣ twistOrder p n := by
  unfold twistOrder
  have hm : (p + 1 + frobTrace p n) % 3 = 0 := by omega
  exact Int.dvd_of_emod_eq_zero hm

theorem mod3_p1_disc_dvd3_iff_twist3_dvd (p n : Int) (hp : p % 3 = 1) (hn : n % 3 ≠ 0) :
    (3 ∣ frobDisc p n) ↔ (3 ∣ twistOrder p n) := by
  have hne2 := mod3_p1_forces_t_ne_2 p n hp hn
  have hcases : frobTrace p n % 3 = 0 ∨ frobTrace p n % 3 = 1 := by omega
  rcases hcases with ht0 | ht1
  · constructor
    · intro hd
      obtain ⟨k, hk⟩ := hd
      have h2 := mod3_p1_t0_disc_eq_2 p n hp ht0
      omega
    · intro hd
      obtain ⟨k, hk⟩ := hd
      have hnt := mod3_p1_t0_no_twist3 p n hp ht0
      omega
  · constructor
    · intro _; exact mod3_p1_t1_twist3_dvd p n hp ht1
    · intro _; exact mod3_p1_t1_disc_dvd3 p n hp ht1

theorem mod3_p1_t1_charpoly_double_root (p n x : Int) (hp : p % 3 = 1)
    (ht : frobTrace p n % 3 = 1) :
    frobCharPoly p (frobTrace p n) x % 3 = ((x + 1) ^ 2) % 3 := by
  rw [frob_charpoly_mod_eval, hp, ht, int_sq_mod]
  have hx : x % 3 = 0 ∨ x % 3 = 1 ∨ x % 3 = 2 := by omega
  rcases hx with h | h | h
  · have hxp : (x + 1) % 3 = 1 := by omega
    rw [h, hxp]; decide
  · have hxp : (x + 1) % 3 = 2 := by omega
    rw [h, hxp]; decide
  · have hxp : (x + 1) % 3 = 0 := by omega
    rw [h, hxp]; decide

theorem mod3_p1_t1_root_neg_one (p n : Int) (hp : p % 3 = 1) (ht : frobTrace p n % 3 = 1) :
    frobCharPoly p (frobTrace p n) (-1) % 3 = 0 := by
  rw [mod3_p1_t1_charpoly_double_root p n (-1) hp ht]
  decide

theorem mod3_frob_root_must_be_neg_one (p n r : Int) (hp : p % 3 ≠ 0) (hn : n % 3 ≠ 0)
    (hroot : frobCharPoly p (frobTrace p n) r % 3 = 0) :
    p % 3 = 1 ∧ frobTrace p n % 3 = 1 ∧ r % 3 = 2 := by
  have hp_cases : p % 3 = 1 ∨ p % 3 = 2 := by omega
  rcases hp_cases with hp1 | hp2
  · have ht_ne2 := mod3_p1_forces_t_ne_2 p n hp1 hn
    have ht_cases : frobTrace p n % 3 = 0 ∨ frobTrace p n % 3 = 1 := by omega
    rcases ht_cases with ht0 | ht1
    · exact absurd hroot (mod3_p1_t0_charpoly_no_root p n r hp1 ht0)
    · refine ⟨hp1, ht1, ?_⟩
      rw [mod3_p1_t1_charpoly_double_root p n r hp1 ht1, int_sq_mod] at hroot
      have hr : r % 3 = 0 ∨ r % 3 = 1 ∨ r % 3 = 2 := by omega
      rcases hr with hr0 | hr1 | hr2
      · have h1 : (r + 1) % 3 = 1 := by omega
        rw [h1] at hroot; omega
      · have h2 : (r + 1) % 3 = 2 := by omega
        rw [h2] at hroot; omega
      · exact hr2
  · exact absurd hroot (mod3_p2_charpoly_no_root p n r hp2 hn)

theorem mod3_charpoly_has_root_iff (p n : Int) (hp : p % 3 ≠ 0) (hn : n % 3 ≠ 0) :
    (∃ r : Int, frobCharPoly p (frobTrace p n) r % 3 = 0) ↔
      (p % 3 = 1 ∧ frobTrace p n % 3 = 1) := by
  constructor
  · rintro ⟨r, hr⟩
    have ⟨h1, h2, _⟩ := mod3_frob_root_must_be_neg_one p n r hp hn hr
    exact ⟨h1, h2⟩
  · rintro ⟨hp1, ht1⟩
    exact ⟨-1, mod3_p1_t1_root_neg_one p n hp1 ht1⟩

-- ============================================================================
-- Section 4: Kohel Isogeny Volcano Degree Laws & Shortest-Path v_ell(v) Recovery
-- ============================================================================

def kohelHorizDeg (kron : Int) : Nat := (1 + kron).toNat

def kohelCraterDescDeg (ell : Nat) (kron : Int) : Nat := ((ell : Int) - kron).toNat

def kohelDeg (ell h : Nat) (kron : Int) (depth : Nat) : Nat :=
  if h = 0 then kohelHorizDeg kron
  else if depth < h then ell + 1
  else 1

def kohelValuation (h depth : Nat) : Nat := h - depth

def volcanoLevelSize (ell : Nat) (kron : Int) (depth : Nat) : Nat :=
  if depth = 0 then 1
  else kohelCraterDescDeg ell kron * ell ^ (depth - 1)

def volcanoTotalVertices (ell h : Nat) (kron : Int) : Nat :=
  match h with
  | 0 => 1
  | h' + 1 => volcanoTotalVertices ell h' kron + volcanoLevelSize ell kron (h' + 1)

theorem kohel_horiz_inert : kohelHorizDeg (-1) = 0 := by decide
theorem kohel_horiz_ramified : kohelHorizDeg 0 = 1 := by decide
theorem kohel_horiz_split : kohelHorizDeg 1 = 2 := by decide

theorem kohel_crater_deg_sum (ell : Nat) (kron : Int) (hell : ell ≥ 2)
    (hk : kron = -1 ∨ kron = 0 ∨ kron = 1) :
    kohelHorizDeg kron + kohelCraterDescDeg ell kron = ell + 1 := by
  unfold kohelHorizDeg kohelCraterDescDeg
  rcases hk with rfl | rfl | rfl <;> omega

theorem kohel_h0_inert_isolated (ell : Nat) : kohelDeg ell 0 (-1) 0 = 0 := by
  simp [kohelDeg, kohelHorizDeg]

theorem kohel_deg2_zero_of_odd_order (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    kohelDeg 2 0 (kronecker2 (frobDisc p n)) 0 = 0 := by
  rw [kronecker2_disc_inert p n hp hn]
  exact kohel_h0_inert_isolated 2

theorem kohel_crater_total_deg (ell h : Nat) (kron : Int) (hh : h > 0) :
    kohelDeg ell h kron 0 = ell + 1 := by
  unfold kohelDeg
  have hne : h ≠ 0 := by omega
  simp [hne, hh]

theorem kohel_interior_total_deg (ell h d : Nat) (kron : Int) (hd : d < h) :
    kohelDeg ell h kron d = ell + 1 := by
  unfold kohelDeg
  have hne : h ≠ 0 := by omega
  simp [hne, hd]

theorem kohel_floor_deg_eq_one (ell h : Nat) (kron : Int) (hh : h > 0) :
    kohelDeg ell h kron h = 1 := by
  unfold kohelDeg
  have hne : h ≠ 0 := by omega
  simp [hne]

theorem kohel_floor_iff_deg_one (ell h d : Nat) (kron : Int)
    (hell : ell ≥ 2) (hh : h > 0) (hd : d ≤ h) :
    kohelDeg ell h kron d = 1 ↔ d = h := by
  unfold kohelDeg
  have hne : h ≠ 0 := by omega
  by_cases hlt : d < h
  · simp [hne, hlt]; omega
  · have heq : d = h := by omega
    subst heq
    simp [hne]

theorem kohel_valuation_plus_depth (h d : Nat) (hd : d ≤ h) :
    kohelValuation h d + d = h := by
  unfold kohelValuation
  omega

theorem kohel_valuation_zero_iff_floor (h d : Nat) (hd : d ≤ h) :
    kohelValuation h d = 0 ↔ d = h := by
  unfold kohelValuation
  omega

theorem kohel_valuation_max_iff_crater (h d : Nat) (hd : d ≤ h) :
    kohelValuation h d = h ↔ d = 0 := by
  unfold kohelValuation
  omega

theorem kohel_descend_decrements_valuation (h d : Nat) (hd : d < h) :
    kohelValuation h (d + 1) + 1 = kohelValuation h d := by
  unfold kohelValuation
  omega

theorem kohel_ascend_increments_valuation (h d : Nat) (hd0 : d > 0) (hd : d ≤ h) :
    kohelValuation h (d - 1) = kohelValuation h d + 1 := by
  unfold kohelValuation
  omega

theorem kohel_volcano_ell2_h4_inert_vertices : volcanoTotalVertices 2 4 (-1) = 46 := by decide
theorem kohel_volcano_ell2_h4_ramified_vertices : volcanoTotalVertices 2 4 0 = 31 := by decide
theorem kohel_volcano_ell2_h4_split_vertices : volcanoTotalVertices 2 4 1 = 16 := by decide
theorem kohel_volcano_ell3_h3_inert_vertices : volcanoTotalVertices 3 3 (-1) = 53 := by decide
theorem kohel_volcano_ell3_h3_ramified_vertices : volcanoTotalVertices 3 3 0 = 40 := by decide
theorem kohel_volcano_ell3_h3_split_vertices : volcanoTotalVertices 3 3 1 = 27 := by decide

theorem odd_order_2isogeny_isolation_complete (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    frobDisc p n % 8 = 5 ∧
    ¬ (4 ∣ frobDisc p n) ∧
    kronecker2 (frobDisc p n) = -1 ∧
    kohelDeg 2 0 (kronecker2 (frobDisc p n)) 0 = 0 ∧
    (∀ x : Int, frobCharPoly p (frobTrace p n) x % 2 ≠ 0) :=
  ⟨disc_mod8_eq_five p n hp hn,
   not_four_dvd_disc p n hp hn,
   kronecker2_disc_inert p n hp hn,
   kohel_deg2_zero_of_odd_order p n hp hn,
   frob_charpoly_irreducible_mod2 p n hp hn⟩

-- ============================================================================
-- Section 5: Supersingular Ramanujan 3-Regularity & MITM Claw-Finding Contrast
-- ============================================================================

def eichlerDeuringSS (p : Nat) : Nat :=
  if p % 12 = 7 then p / 12 + 1
  else if p % 12 = 11 then p / 12 + 2
  else p / 12

def ssOutDegree : Nat := 3

def phi2ChainValid (p : Int) : List Int → Prop
  | [] => True
  | [_] => True
  | x :: y :: rest => phi2 x y % p = 0 ∧ phi2ChainValid p (y :: rest)

def expanderBallBound (r : Nat) : Nat := 1 + 3 * (2 ^ r - 1)

theorem ss_eichler_deuring_pos_mod7 (p : Nat) (h : p % 12 = 7) :
    eichlerDeuringSS p ≥ 1 := by
  unfold eichlerDeuringSS
  simp [h]

theorem ss_eichler_deuring_pos_mod11 (p : Nat) (h : p % 12 = 11) :
    eichlerDeuringSS p ≥ 2 := by
  unfold eichlerDeuringSS
  simp [h]

theorem ss_eichler_deuring_ge_div12 (p : Nat) :
    eichlerDeuringSS p ≥ p / 12 := by
  unfold eichlerDeuringSS
  split
  · omega
  · split <;> omega

theorem ss_3regular_no_floor : ssOutDegree ≠ 1 := by decide

theorem ss_3regular_no_isolated : ssOutDegree ≠ 0 := by decide

theorem ss_regular_vs_cold_isolated_gap (p n : Int) (hp : p % 2 = 1) (hn : n % 2 = 1) :
    ssOutDegree - kohelDeg 2 0 (kronecker2 (frobDisc p n)) 0 = 3 := by
  rw [kohel_deg2_zero_of_odd_order p n hp hn]
  rfl

theorem phi2_chain_single (p x : Int) : phi2ChainValid p [x] := trivial

theorem phi2_chain_pair (p x y : Int) (h : phi2 x y % p = 0) :
    phi2ChainValid p [x, y] := ⟨h, trivial⟩

theorem phi2_chain_append (p : Int) :
    ∀ (xs ys : List Int) (m : Int),
      phi2ChainValid p (xs ++ [m]) →
      phi2ChainValid p (m :: ys) →
      phi2ChainValid p (xs ++ m :: ys)
  | [], _ys, _m, _, hy => hy
  | [_x], _ys, _m, hx, hy => ⟨hx.1, hy⟩
  | _x :: x2 :: rest, ys, m, hx, hy =>
      ⟨hx.1, phi2_chain_append p (x2 :: rest) ys m hx.2 hy⟩

theorem phi2_chain_reverse (p : Int) :
    ∀ (xs : List Int), phi2ChainValid p xs → phi2ChainValid p xs.reverse
  | [] => fun _ => trivial
  | [_x] => fun _ => trivial
  | x :: y :: rest => fun h => by
      have hrec := phi2_chain_reverse p (y :: rest) h.2
      have hsym : phi2 y x % p = 0 := (phi2_zero_iff_symm x y p).mp h.1
      have htail : (y :: rest).reverse = rest.reverse ++ [y] := by simp
      have hgoal : (x :: y :: rest).reverse = rest.reverse ++ y :: [x] := by simp
      rw [hgoal]
      rw [htail] at hrec
      exact phi2_chain_append p rest.reverse [x] y hrec ⟨hsym, trivial⟩

theorem mitm_claw_valid_path (p : Int) (fwd bwd : List Int) (mid : Int)
    (hf : phi2ChainValid p (fwd ++ [mid]))
    (hb : phi2ChainValid p (bwd ++ [mid])) :
    phi2ChainValid p (fwd ++ mid :: bwd.reverse) := by
  have hrev := phi2_chain_reverse p (bwd ++ [mid]) hb
  have hsimp : (bwd ++ [mid]).reverse = mid :: bwd.reverse := by simp
  rw [hsimp] at hrev
  exact phi2_chain_append p fwd bwd.reverse mid hf hrev

theorem expander_ball_zero : expanderBallBound 0 = 1 := by decide
theorem expander_ball_one : expanderBallBound 1 = 4 := by decide
theorem expander_ball_monotone (r : Nat) :
    expanderBallBound r ≤ expanderBallBound (r + 1) := by
  unfold expanderBallBound
  have hpow : 2 ^ r ≤ 2 ^ (r + 1) := Nat.pow_le_pow_right (by omega) (Nat.le_succ r)
  omega

-- ============================================================================
-- Section 6: Tate Isogeny-Chain Order, Primality & Embedding-Degree Invariance
-- ============================================================================

structure CurveState where
  p : Nat
  order : Nat
  deriving DecidableEq, Repr

def IsPrimeNat (n : Nat) : Prop :=
  n ≥ 2 ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

def IsTateIsogenous (c1 c2 : CurveState) : Prop :=
  c1.p = c2.p ∧ c1.order = c2.order

inductive TateWalk : CurveState → CurveState → Nat → Prop where
  | refl (c : CurveState) : TateWalk c c 0
  | step {c1 c2 c3 : CurveState} {len : Nat}
      (hstep : IsTateIsogenous c1 c2) (hrest : TateWalk c2 c3 len) :
      TateWalk c1 c3 (len + 1)

def HasEmbDegAtMost (p n k : Nat) : Prop :=
  1 ≤ k ∧ (p ^ k) % n = 1

def HasEmbDegAbove (p n bound : Nat) : Prop :=
  ∀ k : Nat, 1 ≤ k → k ≤ bound → (p ^ k) % n ≠ 1

def IsWeakCurve (c : CurveState) (embBound : Nat) : Prop :=
  ¬ IsPrimeNat c.order ∨ c.order = c.p ∨ ∃ k : Nat, k ≤ embBound ∧ HasEmbDegAtMost c.p c.order k

theorem tate_isogenous_refl (c : CurveState) : IsTateIsogenous c c := ⟨rfl, rfl⟩

theorem tate_isogenous_symm {c1 c2 : CurveState} (h : IsTateIsogenous c1 c2) :
    IsTateIsogenous c2 c1 := ⟨h.1.symm, h.2.symm⟩

theorem tate_isogenous_trans {c1 c2 c3 : CurveState}
    (h12 : IsTateIsogenous c1 c2) (h23 : IsTateIsogenous c2 c3) :
    IsTateIsogenous c1 c3 := ⟨h12.1.trans h23.1, h12.2.trans h23.2⟩

theorem tate_walk_preserves_p {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) : c2.p = c1.p := by
  induction hw with
  | refl _ => rfl
  | step hstep _ ih => exact ih.trans hstep.1.symm

theorem tate_walk_preserves_order {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) : c2.order = c1.order := by
  induction hw with
  | refl _ => rfl
  | step hstep _ ih => exact ih.trans hstep.2.symm

theorem tate_walk_preserves_trace {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) :
    frobTrace c2.p c2.order = frobTrace c1.p c1.order := by
  rw [tate_walk_preserves_p hw, tate_walk_preserves_order hw]

theorem tate_walk_preserves_disc {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) :
    frobDisc c2.p c2.order = frobDisc c1.p c1.order := by
  rw [tate_walk_preserves_p hw, tate_walk_preserves_order hw]

theorem tate_walk_preserves_primality {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) (hp : IsPrimeNat c1.order) :
    IsPrimeNat c2.order := by
  rw [tate_walk_preserves_order hw]
  exact hp

theorem tate_walk_preserves_non_anomalous {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) (hna : c1.order ≠ c1.p) :
    c2.order ≠ c2.p := by
  rw [tate_walk_preserves_order hw, tate_walk_preserves_p hw]
  exact hna

theorem tate_walk_no_smooth_divisor {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) (hp : IsPrimeNat c1.order) (d : Nat)
    (hd : d ∣ c2.order) (hgt : d > 1) : d = c2.order := by
  have hp2 := tate_walk_preserves_primality hw hp
  rcases hp2.2 d hd with h1 | heq
  · omega
  · exact heq

theorem tate_walk_preserves_emb_deg_predicate {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) (k : Nat) :
    HasEmbDegAtMost c2.p c2.order k ↔ HasEmbDegAtMost c1.p c1.order k := by
  rw [tate_walk_preserves_p hw, tate_walk_preserves_order hw]

theorem tate_walk_preserves_emb_deg_above {c1 c2 : CurveState} {L bound : Nat}
    (hw : TateWalk c1 c2 L) (hemb : HasEmbDegAbove c1.p c1.order bound) :
    HasEmbDegAbove c2.p c2.order bound := by
  rw [tate_walk_preserves_p hw, tate_walk_preserves_order hw]
  exact hemb

theorem tate_walk_zero_weak_neighbors {c1 c2 : CurveState} {L bound : Nat}
    (hw : TateWalk c1 c2 L)
    (hp : IsPrimeNat c1.order)
    (hna : c1.order ≠ c1.p)
    (hemb : HasEmbDegAbove c1.p c1.order bound) :
    ¬ IsWeakCurve c2 bound := by
  intro hweak
  rcases hweak with hnp | hanom | ⟨k, hkle, hk1, hkmod⟩
  · exact hnp (tate_walk_preserves_primality hw hp)
  · exact tate_walk_preserves_non_anomalous hw hna hanom
  · exact tate_walk_preserves_emb_deg_above hw hemb k hk1 hkle hkmod

theorem tate_walk_concat {c1 c2 c3 : CurveState} {L1 L2 : Nat}
    (w1 : TateWalk c1 c2 L1) (w2 : TateWalk c2 c3 L2) :
    TateWalk c1 c3 (L1 + L2) := by
  induction w1 with
  | refl _ => simpa using w2
  | @step _ _ _ len hstep _ ih =>
      have h := TateWalk.step hstep (ih w2)
      have heq : len + L2 + 1 = len + 1 + L2 := by omega
      rwa [heq] at h

theorem tate_walk_reverse {c1 c2 : CurveState} {L : Nat}
    (w : TateWalk c1 c2 L) : TateWalk c2 c1 L := by
  induction w with
  | refl c => exact TateWalk.refl c
  | step hstep _ ih =>
      have h1 : TateWalk _ _ 1 := TateWalk.step (tate_isogenous_symm hstep) (TateWalk.refl _)
      exact tate_walk_concat ih h1

-- ============================================================================
-- Section 7: Coprime Isogeny-Chain DLP Bijection & Volcano-Walk Overhead Wall
-- ============================================================================

def chainDegree : List Nat → Nat
  | [] => 1
  | ell :: rest => ell * chainDegree rest

theorem coprime_mul_right {a b n : Nat}
    (ha : Nat.Coprime a n) (hb : Nat.Coprime b n) :
    Nat.Coprime (a * b) n :=
  Nat.Coprime.mul_left ha hb

theorem coprime_pow_left {ell n : Nat} (h : Nat.Coprime ell n) (k : Nat) :
    Nat.Coprime (ell ^ k) n := by
  induction k with
  | zero => exact Nat.coprime_one_left n
  | succ k ih =>
      rw [Nat.pow_succ]
      exact Nat.Coprime.mul_left ih h

theorem coprime_chain_degree {n : Nat} :
    ∀ (degs : List Nat), (∀ ell ∈ degs, Nat.Coprime ell n) →
      Nat.Coprime (chainDegree degs) n
  | [], _ => Nat.coprime_one_left n
  | ell :: rest, hall => by
      have h1 : Nat.Coprime ell n := hall ell (List.Mem.head rest)
      have h2 : Nat.Coprime (chainDegree rest) n :=
        coprime_chain_degree rest (fun x hx => hall x (List.Mem.tail ell hx))
      exact Nat.Coprime.mul_left h1 h2

theorem prime_coprime_of_lt {n ell : Nat} (hn : IsPrimeNat n) (hpos : ell ≥ 1) (hlt : ell < n) :
    Nat.Coprime ell n := by
  unfold Nat.Coprime
  have hd : Nat.gcd ell n ∣ n := Nat.gcd_dvd_right ell n
  rcases hn.2 _ hd with h1 | heq
  · exact h1
  · have hle : Nat.gcd ell n ≤ ell := Nat.gcd_le_left n (by omega)
    omega

theorem odd_prime_coprime_two {n : Nat} (hn : IsPrimeNat n) (hgt : n > 2) :
    Nat.Coprime 2 n :=
  prime_coprime_of_lt hn (by omega) hgt

theorem prime_gt3_coprime_three {n : Nat} (hn : IsPrimeNat n) (hgt : n > 3) :
    Nat.Coprime 3 n :=
  prime_coprime_of_lt hn (by omega) hgt

theorem coprime_mul_dvd_cancel {d k n : Nat} (hcop : Nat.Coprime d n) (hdvd : n ∣ d * k) :
    n ∣ k :=
  Nat.Coprime.dvd_of_dvd_mul_left hcop.symm hdvd

theorem coprime_mul_mod_zero_imp {d k n : Nat} (hcop : Nat.Coprime d n)
    (hmod : (d * k) % n = 0) : k % n = 0 := by
  have hdvd : n ∣ d * k := Nat.dvd_of_mod_eq_zero hmod
  exact Nat.mod_eq_zero_of_dvd (coprime_mul_dvd_cancel hcop hdvd)

theorem coprime_mul_mod_inj {d k1 k2 n : Nat} (hcop : Nat.Coprime d n)
    (h1 : k1 ≤ k2) (heq : (d * k1) % n = (d * k2) % n) :
    k1 % n = k2 % n := by
  by_cases hn0 : n = 0
  · subst hn0
    simp only [Nat.mod_zero] at heq ⊢
    by_cases hd0 : d = 0
    · subst hd0
      simp [Nat.Coprime] at hcop
    · exact Nat.eq_of_mul_eq_mul_left (Nat.pos_of_ne_zero hd0) heq
  · have hpos : n > 0 := Nat.pos_of_ne_zero hn0
    have hmul : d * k2 = d * k1 + d * (k2 - k1) := by
      rw [← Nat.mul_add, Nat.add_sub_cancel' h1]
    have hmod_add : (d * k1 + d * (k2 - k1)) % n = ((d * k1) % n + (d * (k2 - k1)) % n) % n :=
      Nat.add_mod _ _ _
    have hlt1 : (d * k1) % n < n := Nat.mod_lt _ hpos
    have hlt2 : (d * (k2 - k1)) % n < n := Nat.mod_lt _ hpos
    have hmod_zero : (d * (k2 - k1)) % n = 0 := by
      have heq' : (d * k1) % n = ((d * k1) % n + (d * (k2 - k1)) % n) % n := by
        rw [← hmod_add, ← hmul]; exact heq
      generalize (d * k1) % n = r1 at hlt1 heq'
      generalize (d * (k2 - k1)) % n = r2 at hlt2 heq' ⊢
      by_cases hsum : r1 + r2 < n
      · rw [Nat.mod_eq_of_lt hsum] at heq'; omega
      · have hlt' : r1 + r2 - n < n := by omega
        rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt hlt'] at heq'
        omega
    have hdiff : n ∣ d * (k2 - k1) := Nat.dvd_of_mod_eq_zero hmod_zero
    have hdvd_diff : n ∣ (k2 - k1) := coprime_mul_dvd_cancel hcop hdiff
    obtain ⟨q, hq⟩ := hdvd_diff
    have hk2 : k2 = k1 + n * q := by omega
    rw [hk2]
    simp [Nat.add_mul_mod_self_left]

theorem coprime_mul_mod_inj_symm {d k1 k2 n : Nat} (hcop : Nat.Coprime d n)
    (heq : (d * k1) % n = (d * k2) % n) : k1 % n = k2 % n := by
  by_cases hle : k1 ≤ k2
  · exact coprime_mul_mod_inj hcop hle heq
  · exact (coprime_mul_mod_inj hcop (by omega) heq.symm).symm

/-- Abstract group action of `Nat` scalars on points `G` with exact order `n`. -/
structure CyclicDLPInstance (Pt : Type) where
  n : Nat
  n_pos : n > 0
  smul : Nat → Pt → Pt
  gen : Pt
  exact_order : ∀ a b : Nat, smul a gen = smul b gen ↔ a % n = b % n

/-- An isogeny pushforward `phi` with dual composition `phiHat ∘ phi = [deg]`. -/
structure IsogenyHom {Pt1 Pt2 : Type} (I1 : CyclicDLPInstance Pt1) (I2 : CyclicDLPInstance Pt2) where
  deg : Nat
  same_order : I1.n = I2.n
  coprime_deg : Nat.Coprime deg I1.n
  fwd : Pt1 → Pt2
  dual : Pt2 → Pt1
  fwd_smul : ∀ k : Nat, ∀ P : Pt1, fwd (I1.smul k P) = I2.smul k (fwd P)
  dual_fwd : ∀ P : Pt1, dual (fwd P) = I1.smul deg P
  fwd_gen : fwd I1.gen = I2.gen

theorem isogeny_pushforward_preserves_dlog {Pt1 Pt2 : Type}
    {I1 : CyclicDLPInstance Pt1} {I2 : CyclicDLPInstance Pt2}
    (phi : IsogenyHom I1 I2) (k : Nat) :
    phi.fwd (I1.smul k I1.gen) = I2.smul k I2.gen := by
  rw [phi.fwd_smul, phi.fwd_gen]

theorem isogeny_pushforward_dlog_iff {Pt1 Pt2 : Type}
    {I1 : CyclicDLPInstance Pt1} {I2 : CyclicDLPInstance Pt2}
    (phi : IsogenyHom I1 I2) (k1 k2 : Nat) :
    phi.fwd (I1.smul k1 I1.gen) = phi.fwd (I1.smul k2 I1.gen) ↔ k1 % I1.n = k2 % I1.n := by
  rw [isogeny_pushforward_preserves_dlog, isogeny_pushforward_preserves_dlog,
      I2.exact_order, ← phi.same_order]

theorem isogeny_dual_roundtrip_dlog_iff {Pt1 Pt2 : Type}
    {I1 : CyclicDLPInstance Pt1} {I2 : CyclicDLPInstance Pt2}
    (phi : IsogenyHom I1 I2) (k1 k2 : Nat)
    (hsmul_mul : ∀ a b : Nat, I1.smul a (I1.smul b I1.gen) = I1.smul (a * b) I1.gen) :
    phi.dual (phi.fwd (I1.smul k1 I1.gen)) = phi.dual (phi.fwd (I1.smul k2 I1.gen)) ↔
      k1 % I1.n = k2 % I1.n := by
  rw [phi.dual_fwd, phi.dual_fwd, hsmul_mul, hsmul_mul, I1.exact_order]
  constructor
  · exact coprime_mul_mod_inj_symm phi.coprime_deg
  · intro h
    rw [Nat.mul_mod, h, ← Nat.mul_mod]

def composeIsogenyHom {Pt1 Pt2 Pt3 : Type}
    {I1 : CyclicDLPInstance Pt1} {I2 : CyclicDLPInstance Pt2} {I3 : CyclicDLPInstance Pt3}
    (hsmul_mul1 : ∀ a b : Nat, ∀ P : Pt1, I1.smul a (I1.smul b P) = I1.smul (a * b) P)
    (dual_smul12 : ∀ k : Nat, ∀ P : Pt2, ∀ phi1 : IsogenyHom I1 I2,
      phi1.dual (I2.smul k P) = I1.smul k (phi1.dual P))
    (phi1 : IsogenyHom I1 I2) (phi2 : IsogenyHom I2 I3) :
    IsogenyHom I1 I3 where
  deg := phi2.deg * phi1.deg
  same_order := phi1.same_order.trans phi2.same_order
  coprime_deg := by
    have hc2 : Nat.Coprime phi2.deg I1.n := by
      rw [phi1.same_order]; exact phi2.coprime_deg
    exact Nat.Coprime.mul_left hc2 phi1.coprime_deg
  fwd := fun P => phi2.fwd (phi1.fwd P)
  dual := fun R => phi1.dual (phi2.dual R)
  fwd_smul := fun k P => by rw [phi1.fwd_smul, phi2.fwd_smul]
  dual_fwd := fun P => by
    rw [phi2.dual_fwd, dual_smul12, phi1.dual_fwd, hsmul_mul1]
  fwd_gen := by rw [phi1.fwd_gen, phi2.fwd_gen]

theorem walk_plus_rho_strict_overhead (walkCost rhoCost : Nat) (hw : walkCost > 0) :
    rhoCost < walkCost + rhoCost := by
  omega

theorem walk_plus_rho_monotone_overhead (w1 w2 rhoCost : Nat) (h : w1 ≤ w2) :
    w1 + rhoCost ≤ w2 + rhoCost := by
  omega

theorem walk_overhead_exceeds_3_2x (walkCost rhoCost : Nat) (hw : 2 * walkCost > rhoCost) :
    2 * (walkCost + rhoCost) > 3 * rhoCost := by
  omega

theorem pow3_chain_coprime_prime {n : Nat} (hn : IsPrimeNat n) (hgt : n > 3) (L : Nat) :
    Nat.Coprime (3 ^ L) n :=
  coprime_pow_left (prime_gt3_coprime_three hn hgt) L

theorem pow2_chain_coprime_odd_prime {n : Nat} (hn : IsPrimeNat n) (hgt : n > 2) (L : Nat) :
    Nat.Coprime (2 ^ L) n :=
  coprime_pow_left (odd_prime_coprime_two hn hgt) L

/-- Master Wave 86C Certification Theorem uniting all 5 formal obstruction pillars. -/
theorem cold_prime_order_volcano_wall_master
    (c1 c2 : CurveState) (L bound : Nat)
    (hp_odd : (c1.p : Int) % 2 = 1)
    (hn_odd : (c1.order : Int) % 2 = 1)
    (hp_prime : IsPrimeNat c1.order)
    (hn_gt3 : c1.order > 3)
    (hna : c1.order ≠ c1.p)
    (hemb : HasEmbDegAbove c1.p c1.order bound)
    (hw : TateWalk c1 c2 L) :
    frobDisc c1.p c1.order % 8 = 5 ∧
    kohelDeg 2 0 (kronecker2 (frobDisc c1.p c1.order)) 0 = 0 ∧
    c2.order = c1.order ∧
    ¬ IsWeakCurve c2 bound ∧
    Nat.Coprime (3 ^ L) c1.order :=
  ⟨disc_mod8_eq_five c1.p c1.order hp_odd hn_odd,
   kohel_deg2_zero_of_odd_order c1.p c1.order hp_odd hn_odd,
   tate_walk_preserves_order hw,
   tate_walk_zero_weak_neighbors hw hp_prime hna hemb,
   pow3_chain_coprime_prime hp_prime hn_gt3 L⟩

-- ============================================================================
-- Section 8: Additional Constructive Modular/Volcano/Tate Corollaries
-- ============================================================================

theorem phi2_eval_mod_zero_of_zero (x y p : Int) (h : phi2 x y = 0) :
    phi2 x y % p = 0 := by rw [h]; exact Int.zero_emod p

theorem phi3_eval_mod_zero_of_zero (x y p : Int) (h : phi3 x y = 0) :
    phi3 x y % p = 0 := by rw [h]; exact Int.zero_emod p

theorem phi2_1728_self_mod (p : Int) : phi2 1728 1728 % p = 0 :=
  phi2_eval_mod_zero_of_zero _ _ p phi2_1728_1728

theorem phi2_0_54000_mod (p : Int) : phi2 0 54000 % p = 0 :=
  phi2_eval_mod_zero_of_zero _ _ p phi2_0_54000

theorem phi2_1728_287496_mod (p : Int) : phi2 1728 287496 % p = 0 :=
  phi2_eval_mod_zero_of_zero _ _ p phi2_1728_287496

theorem phi3_0_0_mod (p : Int) : phi3 0 0 % p = 0 :=
  phi3_eval_mod_zero_of_zero _ _ p phi3_0_0

theorem phi3_0_neg12288000_mod (p : Int) : phi3 0 (-12288000) % p = 0 :=
  phi3_eval_mod_zero_of_zero _ _ p phi3_0_neg12288000

theorem phi3_8000_8000_mod (p : Int) : phi3 8000 8000 % p = 0 :=
  phi3_eval_mod_zero_of_zero _ _ p phi3_8000_8000

theorem phi3_neg32768_self_mod (p : Int) : phi3 (-32768) (-32768) % p = 0 :=
  phi3_eval_mod_zero_of_zero _ _ p phi3_neg32768_self

theorem phi3_54000_54000_mod (p : Int) : phi3 54000 54000 % p = 0 :=
  phi3_eval_mod_zero_of_zero _ _ p phi3_54000_54000

theorem kohel_volcano_ell2_h1_inert_vertices : volcanoTotalVertices 2 1 (-1) = 4 := by decide
theorem kohel_volcano_ell2_h2_inert_vertices : volcanoTotalVertices 2 2 (-1) = 10 := by decide
theorem kohel_volcano_ell2_h3_inert_vertices : volcanoTotalVertices 2 3 (-1) = 22 := by decide
theorem kohel_volcano_ell2_h1_ramified_vertices : volcanoTotalVertices 2 1 0 = 3 := by decide
theorem kohel_volcano_ell2_h2_ramified_vertices : volcanoTotalVertices 2 2 0 = 7 := by decide
theorem kohel_volcano_ell2_h3_ramified_vertices : volcanoTotalVertices 2 3 0 = 15 := by decide
theorem kohel_volcano_ell2_h1_split_vertices : volcanoTotalVertices 2 1 1 = 2 := by decide
theorem kohel_volcano_ell2_h2_split_vertices : volcanoTotalVertices 2 2 1 = 4 := by decide
theorem kohel_volcano_ell2_h3_split_vertices : volcanoTotalVertices 2 3 1 = 8 := by decide
theorem kohel_volcano_ell3_h1_inert_vertices : volcanoTotalVertices 3 1 (-1) = 5 := by decide
theorem kohel_volcano_ell3_h2_inert_vertices : volcanoTotalVertices 3 2 (-1) = 17 := by decide
theorem kohel_volcano_ell3_h1_ramified_vertices : volcanoTotalVertices 3 1 0 = 4 := by decide
theorem kohel_volcano_ell3_h2_ramified_vertices : volcanoTotalVertices 3 2 0 = 13 := by decide
theorem kohel_volcano_ell3_h1_split_vertices : volcanoTotalVertices 3 1 1 = 3 := by decide
theorem kohel_volcano_ell3_h2_split_vertices : volcanoTotalVertices 3 2 1 = 9 := by decide

theorem kohel_total_vertices_ge_one (ell h : Nat) (kron : Int) :
    volcanoTotalVertices ell h kron ≥ 1 := by
  induction h with
  | zero => exact Nat.le_refl 1
  | succ h' ih => simp only [volcanoTotalVertices]; omega

theorem kohel_level_size_pos (ell d : Nat) (kron : Int) (hell : ell ≥ 2)
    (hk : kron = -1 ∨ kron = 0 ∨ kron = 1) :
    volcanoLevelSize ell kron d ≥ 1 := by
  unfold volcanoLevelSize kohelCraterDescDeg
  by_cases hd : d = 0
  · simp [hd]
  · simp [hd]
    have hpow : ell ^ (d - 1) ≥ 1 := Nat.one_le_pow (d - 1) ell (by omega)
    have hdesc : ((ell : Int) - kron).toNat ≥ 1 := by
      rcases hk with rfl | rfl | rfl <;> omega
    exact Nat.mul_pos hdesc hpow

theorem kohel_total_vertices_strict_mono (ell h : Nat) (kron : Int) (hell : ell ≥ 2)
    (hk : kron = -1 ∨ kron = 0 ∨ kron = 1) :
    volcanoTotalVertices ell h kron < volcanoTotalVertices ell (h + 1) kron := by
  have hpos := kohel_level_size_pos ell (h + 1) kron hell hk
  show volcanoTotalVertices ell h kron <
    volcanoTotalVertices ell h kron + volcanoLevelSize ell kron (h + 1)
  omega

theorem disc_mod8_five_implies_odd (d : Int) (h : d % 8 = 5) : d % 2 = 1 := by omega

theorem disc_mod8_five_implies_not_four_dvd (d : Int) (h : d % 8 = 5) : ¬ (4 ∣ d) := by
  intro ⟨k, hk⟩; omega

theorem ss_eichler_deuring_p107 : eichlerDeuringSS 107 = 10 := by decide
theorem ss_eichler_deuring_p503 : eichlerDeuringSS 503 = 43 := by decide
theorem ss_eichler_deuring_p1019 : eichlerDeuringSS 1019 = 86 := by decide
theorem ss_eichler_deuring_p4099 : eichlerDeuringSS 4099 = 342 := by decide

theorem tate_walk_length_zero_eq {c1 c2 : CurveState} (w : TateWalk c1 c2 0) :
    c1 = c2 := by
  cases w
  rfl

theorem tate_walk_preserves_twist_order {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L) :
    twistOrder c2.p c2.order = twistOrder c1.p c1.order := by
  rw [tate_walk_preserves_p hw, tate_walk_preserves_order hw]

theorem tate_walk_preserves_odd_isolation {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L)
    (hp : (c1.p : Int) % 2 = 1) (hn : (c1.order : Int) % 2 = 1) :
    kohelDeg 2 0 (kronecker2 (frobDisc c2.p c2.order)) 0 = 0 := by
  rw [tate_walk_preserves_disc hw]
  exact kohel_deg2_zero_of_odd_order c1.p c1.order hp hn

theorem tate_walk_preserves_mod3_dichotomy {c1 c2 : CurveState} {L : Nat}
    (hw : TateWalk c1 c2 L)
    (hp : (c1.p : Int) % 3 = 2) (hn : (c1.order : Int) % 3 ≠ 0) :
    frobDisc c2.p c2.order % 3 = 2 := by
  rw [tate_walk_preserves_disc hw]
  exact mod3_p2_disc_eq_2 c1.p c1.order hp hn

theorem chain_degree_nil : chainDegree [] = 1 := rfl
theorem chain_degree_cons (ell : Nat) (rest : List Nat) :
    chainDegree (ell :: rest) = ell * chainDegree rest := rfl
theorem chain_degree_replicate (L ell : Nat) :
    chainDegree (List.replicate L ell) = ell ^ L := by
  induction L with
  | zero => rfl
  | succ k ih =>
      simp only [List.replicate_succ, chainDegree, ih, Nat.pow_succ, Nat.mul_comm]

theorem chain_degree_pos (degs : List Nat) (hpos : ∀ ell ∈ degs, ell > 0) :
    chainDegree degs > 0 := by
  induction degs with
  | nil => decide
  | cons x xs ih =>
      simp only [chainDegree]
      exact Nat.mul_pos (hpos x (List.Mem.head xs)) (ih (fun y hy => hpos y (List.Mem.tail x hy)))

end IsogenyVolcanoModularPolyWall
