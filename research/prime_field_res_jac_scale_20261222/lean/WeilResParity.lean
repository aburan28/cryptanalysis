/-!
# Weil Restriction Parity Laws (RES-JAC-SCALE-N3-N5-20261222)

Zero-dependency core Lean 4 (`v4.34.1`) proofs of the exact parity laws
underlying the odd-`q` hyperelliptic vs smooth plane-quartic `Res_{F_{q^n}/F_q}(E)`
experiment.
-/

namespace WeilResParity

/-- Sum of point multiplicities over base points in `P^1(F_{q^k})`.
    Each Weierstrass point contributes `1`, and each non-Weierstrass point
    contributes `0` or `2` (an even count). -/
def sumCounts : List Nat → Nat
  | [] => 0
  | c :: rest => c + sumCounts rest

/-- Count of Weierstrass points (entries equal to `1`). -/
def countWeierstrass : List Nat → Nat
  | [] => 0
  | c :: rest => (if c = 1 then 1 else 0) + countWeierstrass rest

/-- Odd-`q` hyperelliptic point-count parity law:
    if every base point contributes `0`, `1`, or `2` rational points, then
    the total point count has the same parity as the number of rational
    Weierstrass points. -/
theorem hyperelliptic_point_count_mod_two (cs : List Nat)
    (hvalid : ∀ c ∈ cs, c = 0 ∨ c = 1 ∨ c = 2) :
    sumCounts cs % 2 = countWeierstrass cs % 2 := by
  induction cs with
  | nil => simp [sumCounts, countWeierstrass]
  | cons c rest ih =>
    have hc : c = 0 ∨ c = 1 ∨ c = 2 := hvalid c (by simp)
    have hrest : ∀ x ∈ rest, x = 0 ∨ x = 1 ∨ x = 2 :=
      fun x hx => hvalid x (by simp [hx])
    have ih' := ih hrest
    rcases hc with rfl | rfl | rfl <;>
      simp [sumCounts, countWeierstrass] <;> omega

/-- For odd `q`, `q + 1` is even. -/
theorem odd_q_succ_even (q : Nat) (hq : q % 2 = 1) : (q + 1) % 2 = 0 := by
  omega

/-- For odd `q`, any odd power `q^k` is odd. -/
theorem odd_pow_odd (q : Nat) (hq : q % 2 = 1) : ∀ k : Nat, (q ^ k) % 2 = 1
  | 0 => by simp
  | k + 1 => by
    rw [Nat.pow_succ]
    have ih := odd_pow_odd q hq k
    have hmod : (q ^ k * q) % 2 = ((q ^ k % 2) * (q % 2)) % 2 := Nat.mul_mod _ _ _
    rw [ih, hq] at hmod
    simpa using hmod

/-- For odd `q`, `a_1 = N_1 - (q + 1)` has the same parity as `N_1`. -/
theorem a1_emod_two_eq_N1 (q : Int) (N1 : Int) (hq : q % 2 = 1) :
    (N1 - (q + 1)) % 2 = N1 % 2 := by
  omega

/-- Combining point-count parity and odd `q + 1`:
    `a_1 % 2 = W_1 % 2` for every odd-`q` hyperelliptic curve. -/
theorem a1_mod_two_eq_weierstrass (q : Nat) (hq : q % 2 = 1) (cs : List Nat)
    (hvalid : ∀ c ∈ cs, c = 0 ∨ c = 1 ∨ c = 2) :
    ((sumCounts cs : Int) - ((q : Int) + 1)) % 2 = (countWeierstrass cs : Int) % 2 := by
  have hN := hyperelliptic_point_count_mod_two cs hvalid
  omega

/-- Genus-3 L-polynomial evaluated at `T = 1`:
    `L_C(1) = 1 + a_1 + a_2 + a_3 + q * a_2 + q^2 * a_1 + q^3`. -/
def genus3L1 (q a1 a2 a3 : Int) : Int :=
  1 + a1 + a2 + a3 + q * a2 + q * q * a1 + q * q * q

/-- For odd `q` and any integers `a_1, a_2, a_3`,
    `L_C(1) ≡ a_3 (mod 2)`. -/
theorem genus3_L1_mod_two_eq_a3 (q a1 a2 a3 : Int) (hq : q % 2 = 1) :
    genus3L1 q a1 a2 a3 % 2 = a3 % 2 := by
  unfold genus3L1
  have hq2 : (q * q) % 2 = 1 := by
    rw [Int.mul_emod, hq]; rfl
  have hq3 : (q * q * q) % 2 = 1 := by
    rw [Int.mul_emod, hq2, hq]; rfl
  have ha1 : ((1 + q * q) * a1) % 2 = 0 := by
    rw [Int.mul_emod]
    have : (1 + q * q) % 2 = 0 := by omega
    simp [this]
  have ha2 : ((1 + q) * a2) % 2 = 0 := by
    rw [Int.mul_emod]
    have : (1 + q) % 2 = 0 := by omega
    simp [this]
  have hre : 1 + a1 + a2 + a3 + q * a2 + q * q * a1 + q * q * q
      = (1 + q * q * q) + (1 + q * q) * a1 + (1 + q) * a2 + a3 := by
    rw [Int.add_mul, Int.one_mul, Int.add_mul, Int.one_mul]
    omega
  rw [hre]
  omega

/-- On the genus-3 Weil restriction slice `a_1 = 0`, `a_2 = 0`,
    `3 * a_3 = N_3 - (q^3 + 1)` with `t_E = -a_3`:
    `t_E ≡ N_3 (mod 2)` for every odd `q`. -/
theorem genus3_slice_tE_parity_from_N3 (q N3 a3 tE : Int)
    (hq : q % 2 = 1)
    (hnewton : 3 * a3 = N3 - (q * q * q + 1))
    (htE : tE = -a3) :
    tE % 2 = N3 % 2 := by
  have hq2 : (q * q) % 2 = 1 := by
    rw [Int.mul_emod, hq]; rfl
  have hq3 : (q * q * q) % 2 = 1 := by
    rw [Int.mul_emod, hq2, hq]; rfl
  omega

/-- On the genus-3 slice `a_1 = a_2 = 0`, `#J(C)(F_q) = L_C(1) = q^3 + 1 - t_E`,
    so `#J(C)(F_q) ≡ t_E (mod 2)` for odd `q`. -/
theorem genus3_slice_J_order_parity (q tE : Int) (hq : q % 2 = 1) :
    genus3L1 q 0 0 (-tE) % 2 = tE % 2 := by
  have h := genus3_L1_mod_two_eq_a3 q 0 0 (-tE) hq
  omega

/-- If Frobenius splits the `F_{q^3}`-rational Weierstrass points into `W_1`
    fixed points and `r_3` degree-3 orbits, then `W_3 = W_1 + 3 * r_3`, so
    `W_3 ≡ W_1 + r_3 (mod 2)`. -/
theorem weierstrass_3orbit_parity (W1 r3 : Nat) :
    (W1 + 3 * r3) % 2 = (W1 + r3) % 2 := by
  omega

/-- Newton's identity check for `n = 3` Weil restriction `L_Res(T) = 1 - t_E T^3 + q^3 T^6`:
    `s_1 = s_2 = 0` and `s_3 = -3 * t_E` yields `(a_1, a_2, a_3) = (0, 0, -t_E)`. -/
theorem weil_res_n3_newton (tE : Int) :
    let s1 : Int := 0
    let s2 : Int := 0
    let s3 : Int := -3 * tE
    let a1 := s1
    let a2 := (s2 + a1 * a1) / 2
    let a3 := (s3 + a1 * s2 + a2 * a1) / 3
    a1 = 0 ∧ a2 = 0 ∧ a3 = -tE := by
  dsimp
  omega

/-- Newton's identity check for `n = 5` Weil restriction `L_Res(T) = 1 - t_E T^5 + q^5 T^10`:
    `s_1 = s_2 = s_3 = s_4 = 0` and `s_5 = -5 * t_E` yields
    `(a_1, a_2, a_3, a_4, a_5) = (0, 0, 0, 0, -t_E)`. -/
theorem weil_res_n5_newton (tE : Int) :
    let s1 : Int := 0
    let s2 : Int := 0
    let s3 : Int := 0
    let s4 : Int := 0
    let s5 : Int := -5 * tE
    let a1 := s1
    let a2 := (s2 + a1 * s1) / 2
    let a3 := (s3 + a1 * s2 + a2 * s1) / 3
    let a4 := (s4 + a1 * s3 + a2 * s2 + a3 * s1) / 4
    let a5 := (s5 + a1 * s4 + a2 * s3 + a3 * s2 + a4 * s1) / 5
    a1 = 0 ∧ a2 = 0 ∧ a3 = 0 ∧ a4 = 0 ∧ a5 = -tE := by
  dsimp
  omega

#print axioms hyperelliptic_point_count_mod_two
#print axioms a1_mod_two_eq_weierstrass
#print axioms genus3_L1_mod_two_eq_a3
#print axioms genus3_slice_tE_parity_from_N3
#print axioms genus3_slice_J_order_parity
#print axioms weierstrass_3orbit_parity
#print axioms weil_res_n3_newton
#print axioms weil_res_n5_newton

end WeilResParity
