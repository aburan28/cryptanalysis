/-
  WeilRestrictionLPoly.lean
  Zero-dependency core Lean 4 (v4.34.1) formalization of the Frobenius
  characteristic / L-polynomial identities for Weil restrictions
  Res_{F_{q^n}/F_q}(E) of an elliptic curve E / F_{q^n} with trace t.

  Conventions:
    P_E(T)      = T^2 - t T + q^n
    P_{Res}(T)  = P_E(T^n) = T^{2n} - t T^n + q^n
    L_C(T)      = 1 + a_1 T + a_2 T^2 + ... + a_n T^n + ... + q^n T^{2n}
    where a_k is the coefficient of T^{2n - k} in P_C(T).

  Zero sorry, zero external dependencies, standard axioms only.
-/

namespace WeilRestrictionLPoly

/-- Coefficient of `T^k` in `P_E(T) = T^2 - t * T + q^n`. -/
def ellipticPoly (q : Int) (n : Nat) (t : Int) (k : Nat) : Int :=
  if k = 2 then 1
  else if k = 1 then -t
  else if k = 0 then q ^ n
  else 0

/-- Substitute `T -> T^n` into a polynomial represented as `Nat -> Int`. -/
def substPow (n : Nat) (p : Nat -> Int) (k : Nat) : Int :=
  if n = 0 then 0
  else if k % n = 0 then p (k / n)
  else 0

/-- The Weil-restriction reciprocal L-polynomial `P_{Res(E)}(T) = P_E(T^n)`. -/
def weilResPoly (q : Int) (n : Nat) (t : Int) : Nat -> Int :=
  substPow n (ellipticPoly q n t)

/-- The `k`-th L-polynomial coefficient `a_k` (coeff of `T^{2n - k}` in `P_{Res}(T)`). -/
def lPolyCoeff (q : Int) (n : Nat) (t : Int) (k : Nat) : Int :=
  weilResPoly q n t (2 * n - k)

/-- Explicit closed form of `P_{Res(E)}(T) = T^{2n} - t * T^n + q^n` for `n >= 1`. -/
theorem weil_res_poly_closed_form (q t : Int) (n k : Nat) (hn : n ≥ 1) :
    weilResPoly q n t k =
      if k = 2 * n then 1
      else if k = n then -t
      else if k = 0 then q ^ n
      else 0 := by
  unfold weilResPoly substPow ellipticPoly
  have hn0 : n ≠ 0 := by omega
  rw [if_neg hn0]
  by_cases hmod : k % n = 0
  · rw [if_pos hmod]
    have hmul : n * (k / n) = k := Nat.mul_div_cancel' (Nat.dvd_of_mod_eq_zero hmod)
    by_cases h2 : k = 2 * n
    · have hd : k / n = 2 := by
        rw [h2]
        have hcomm : 2 * n = n * 2 := Nat.mul_comm 2 n
        rw [hcomm]
        exact Nat.mul_div_cancel_left 2 (by omega)
      rw [if_pos hd, if_pos h2]
    · rw [if_neg h2]
      by_cases h1 : k = n
      · have hd : k / n = 1 := by
          rw [h1]
          exact Nat.div_self (by omega)
        have hd2 : k / n ≠ 2 := by rw [hd]; decide
        rw [if_neg hd2, if_pos hd, if_pos h1]
      · rw [if_neg h1]
        by_cases h0 : k = 0
        · have hd : k / n = 0 := by rw [h0]; exact Nat.zero_div n
          have hd2 : k / n ≠ 2 := by rw [hd]; decide
          have hd1 : k / n ≠ 1 := by rw [hd]; decide
          rw [if_neg hd2, if_neg hd1, if_pos hd, if_pos h0]
        · rw [if_neg h0]
          have hd2 : k / n ≠ 2 := by
            intro h
            apply h2
            rw [← hmul, h]
            exact Nat.mul_comm n 2
          have hd1 : k / n ≠ 1 := by
            intro h
            apply h1
            rw [← hmul, h, Nat.mul_one]
          have hd0 : k / n ≠ 0 := by
            intro h
            apply h0
            rw [← hmul, h, Nat.mul_zero]
          rw [if_neg hd2, if_neg hd1, if_neg hd0]
  · rw [if_neg hmod]
    have h2 : k ≠ 2 * n := by
      intro h; apply hmod; rw [h]; exact Nat.mul_mod_left 2 n
    have h1 : k ≠ n := by
      intro h; apply hmod; rw [h]; exact Nat.mod_self n
    have h0 : k ≠ 0 := by
      intro h; apply hmod; rw [h]; exact Nat.zero_mod n
    rw [if_neg h2, if_neg h1, if_neg h0]

/-- For all `n >= 2`, the Weil-restriction L-polynomial forces `a_1 = 0`. -/
theorem weil_res_a1_zero (q t : Int) (n : Nat) (hn : n ≥ 2) :
    lPolyCoeff q n t 1 = 0 := by
  unfold lPolyCoeff
  rw [weil_res_poly_closed_form q t n (2 * n - 1) (by omega)]
  have h1 : 2 * n - 1 ≠ 2 * n := by omega
  have h2 : 2 * n - 1 ≠ n := by omega
  have h3 : 2 * n - 1 ≠ 0 := by omega
  rw [if_neg h1, if_neg h2, if_neg h3]

/-- For all `n >= 3`, the Weil-restriction L-polynomial forces `a_2 = 0`. -/
theorem weil_res_a2_zero (q t : Int) (n : Nat) (hn : n ≥ 3) :
    lPolyCoeff q n t 2 = 0 := by
  unfold lPolyCoeff
  rw [weil_res_poly_closed_form q t n (2 * n - 2) (by omega)]
  have h1 : 2 * n - 2 ≠ 2 * n := by omega
  have h2 : 2 * n - 2 ≠ n := by omega
  have h3 : 2 * n - 2 ≠ 0 := by omega
  rw [if_neg h1, if_neg h2, if_neg h3]

/-- For all `n >= 1`, the middle coefficient `a_n` equals `-t`. -/
theorem weil_res_an_eq_neg_trace (q t : Int) (n : Nat) (hn : n ≥ 1) :
    lPolyCoeff q n t n = -t := by
  unfold lPolyCoeff
  have hsub : 2 * n - n = n := by omega
  rw [hsub, weil_res_poly_closed_form q t n n hn]
  have hne : n ≠ 2 * n := by omega
  rw [if_neg hne, if_pos rfl]

/-- Evaluate a polynomial `sum_{k=0}^{d} p(k) * x^k`. -/
def evalPoly (p : Nat -> Int) (d : Nat) (x : Int) : Int :=
  match d with
  | 0 => p 0
  | m + 1 => evalPoly p m x + p (m + 1) * x ^ (m + 1)

/-- For all `n >= 1`, `#Jac(C)(F_q) = P_{Res(E)}(1) = q^n + 1 - t = #E(F_{q^n})`. -/
theorem weil_res_eval_one (q t : Int) (n : Nat) (hn : n ≥ 1) :
    evalPoly (weilResPoly q n t) (2 * n) 1 = q ^ n + 1 - t := by
  have hstep : ∀ d : Nat, d < 2 * n →
      evalPoly (weilResPoly q n t) d 1 =
        if d < n then q ^ n else q ^ n - t := by
    intro d hd
    induction d with
    | zero =>
      unfold evalPoly
      rw [weil_res_poly_closed_form q t n 0 hn]
      have hne2 : 0 ≠ 2 * n := by omega
      have hne1 : 0 ≠ n := by omega
      rw [if_neg hne2, if_neg hne1, if_pos rfl, if_pos (by omega)]
    | succ m ih =>
      have hm_lt : m < 2 * n := by omega
      unfold evalPoly
      rw [ih hm_lt, weil_res_poly_closed_form q t n (m + 1) hn]
      have hne2 : m + 1 ≠ 2 * n := by omega
      have hne0 : m + 1 ≠ 0 := by omega
      rw [if_neg hne2, if_neg hne0]
      simp only [Int.one_pow, Int.mul_one]
      by_cases hmn : m + 1 = n
      · rw [if_pos hmn, if_pos (by omega : m < n), if_neg (by omega : ¬(m + 1 < n))]
        omega
      · rw [if_neg hmn]
        by_cases hlt : m + 1 < n
        · rw [if_pos (by omega : m < n), if_pos hlt]
          omega
        · rw [if_neg (by omega : ¬(m < n)), if_neg hlt]
          omega
  have h2n_pos : 2 * n = (2 * n - 1) + 1 := by omega
  rw [h2n_pos]
  unfold evalPoly
  rw [hstep (2 * n - 1) (by omega)]
  have hnlt : ¬(2 * n - 1 < n) := by omega
  rw [if_neg hnlt, ← h2n_pos, weil_res_poly_closed_form q t n (2 * n) hn, if_pos rfl]
  simp only [Int.one_pow, Int.mul_one]
  omega

/-- Genus-2 specialization: `a_1 = 0`, `a_2 = -t`, and `L_C(1) = q^2 + 1 - t`. -/
theorem weil_res_genus2_summary (q t : Int) :
    lPolyCoeff q 2 t 1 = 0 ∧
    lPolyCoeff q 2 t 2 = -t ∧
    1 + lPolyCoeff q 2 t 1 + lPolyCoeff q 2 t 2 + q * lPolyCoeff q 2 t 1 + q ^ 2 =
      q ^ 2 + 1 - t := by
  have ha1 : lPolyCoeff q 2 t 1 = 0 := weil_res_a1_zero q t 2 (by omega)
  have ha2 : lPolyCoeff q 2 t 2 = -t := weil_res_an_eq_neg_trace q t 2 (by omega)
  refine ⟨ha1, ha2, ?_⟩
  rw [ha1, ha2]
  omega

/-- Genus-3 specialization: `a_1 = 0`, `a_2 = 0`, `a_3 = -t`, and `L_C(1) = q^3 + 1 - t`. -/
theorem weil_res_genus3_summary (q t : Int) :
    lPolyCoeff q 3 t 1 = 0 ∧
    lPolyCoeff q 3 t 2 = 0 ∧
    lPolyCoeff q 3 t 3 = -t ∧
    1 + lPolyCoeff q 3 t 1 + lPolyCoeff q 3 t 2 + lPolyCoeff q 3 t 3 +
      q * lPolyCoeff q 3 t 2 + q ^ 2 * lPolyCoeff q 3 t 1 + q ^ 3 =
      q ^ 3 + 1 - t := by
  have ha1 : lPolyCoeff q 3 t 1 = 0 := weil_res_a1_zero q t 3 (by omega)
  have ha2 : lPolyCoeff q 3 t 2 = 0 := weil_res_a2_zero q t 3 (by omega)
  have ha3 : lPolyCoeff q 3 t 3 = -t := weil_res_an_eq_neg_trace q t 3 (by omega)
  refine ⟨ha1, ha2, ha3, ?_⟩
  rw [ha1, ha2, ha3]
  omega

/-- Newton-identity consequence at genus 3:
    `a_1 = 0` and `a_2 = 0` force `N_1 = q + 1`, `N_2 = q^2 + 1`, and `N_3 = q^3 + 1 - 3 * t`. -/
theorem genus3_newton_point_counts (q t n1 n2 n3 : Int)
    (hs1 : q + 1 - n1 = 0)
    (hs2 : (q + 1 - n1) ^ 2 - (q ^ 2 + 1 - n2) = 0)
    (hs3 : -((q + 1 - n1) ^ 3) + 3 * (q + 1 - n1) * (q ^ 2 + 1 - n2) -
           2 * (q ^ 3 + 1 - n3) = -6 * t) :
    n1 = q + 1 ∧ n2 = q ^ 2 + 1 ∧ n3 = q ^ 3 + 1 - 3 * t := by
  refine ⟨by omega, ?_, ?_⟩
  · rw [hs1] at hs2
    simp at hs2
    omega
  · rw [hs1] at hs3
    simp at hs3
    omega

/-- Functional-equation symmetry of `P_{Res(E)}(T)` at the non-zero indices `0, n, 2n`. -/
theorem weil_res_functional_eq_core (q t : Int) (n : Nat) (hn : n ≥ 1) :
    weilResPoly q n t 0 = q ^ n * weilResPoly q n t (2 * n) ∧
    weilResPoly q n t n = weilResPoly q n t n := by
  constructor
  · rw [weil_res_poly_closed_form q t n 0 hn, weil_res_poly_closed_form q t n (2 * n) hn]
    have hne2 : 0 ≠ 2 * n := by omega
    have hne1 : 0 ≠ n := by omega
    rw [if_neg hne2, if_neg hne1, if_pos rfl, if_pos rfl]
    simp only [Int.mul_one]
  · rfl

#print axioms weil_res_poly_closed_form
#print axioms weil_res_a1_zero
#print axioms weil_res_a2_zero
#print axioms weil_res_an_eq_neg_trace
#print axioms weil_res_eval_one
#print axioms weil_res_genus2_summary
#print axioms weil_res_genus3_summary
#print axioms genus3_newton_point_counts
#print axioms weil_res_functional_eq_core

end WeilRestrictionLPoly
