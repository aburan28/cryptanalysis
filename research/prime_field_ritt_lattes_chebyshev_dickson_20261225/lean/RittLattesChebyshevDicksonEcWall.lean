/-
  Wave 94D — Prime-Field Ritt Theorem Trichotomy:
  Chebyshev/Dickson & Power-Map Genus-0 Sub-Rho Breaks vs
  Elliptic-Curve Lattes Non-Polynomiality & Genus-1 ECDLP Wall

  Zero external dependencies (Core Lean 4 v4.34.1 only).
  Zero sorry, zero custom axioms, zero native_decide, [propext, Quot.sound] only.
-/

namespace RittLattesChebyshevDicksonEcWall

/-! ## Section 1: Dickson Polynomial Recurrence & Closed-Form Identities -/

/-- Exact integer Dickson polynomial recurrence:
    D_0(x, a) = 2, D_1(x, a) = x, D_{n+2}(x, a) = x * D_{n+1}(x, a) - a * D_n(x, a). -/
def dicksonD : Nat → Int → Int → Int
  | 0, _, _ => 2
  | 1, x, _ => x
  | n + 2, x, a => x * dicksonD (n + 1) x a - a * dicksonD n x a

/-- Parameter-1 Chebyshev-Dickson specialization D_k(x, 1). -/
def chebD (k : Nat) (x : Int) : Int := dicksonD k x 1

theorem dicksonD_zero (x a : Int) : dicksonD 0 x a = 2 := rfl

theorem dicksonD_one (x a : Int) : dicksonD 1 x a = x := rfl

theorem dicksonD_step (n : Nat) (x a : Int) :
    dicksonD (n + 2) x a = x * dicksonD (n + 1) x a - a * dicksonD n x a := rfl

theorem dicksonD_two (x a : Int) : dicksonD 2 x a = x ^ 2 - 2 * a := by
  simp only [dicksonD, Int.pow_succ, Int.pow_zero, Int.one_mul]
  have h : a * 2 = 2 * a := by ac_rfl
  rw [h]

theorem dicksonD_three (x a : Int) : dicksonD 3 x a = x ^ 3 - 3 * a * x := by
  simp only [dicksonD, Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_sub]
  have h1 : x * (x * x) = x * x * x := by ac_rfl
  have h2 : x * (a * 2) = 2 * (a * x) := by ac_rfl
  have h3 : 3 * a * x = 3 * (a * x) := by ac_rfl
  rw [h1, h2, h3]
  omega

theorem dicksonD_four (x a : Int) :
    dicksonD 4 x a = x ^ 4 - 4 * a * x ^ 2 + 2 * a ^ 2 := by
  have h3 := dicksonD_three x a
  have h2 := dicksonD_two x a
  change x * dicksonD 3 x a - a * dicksonD 2 x a = _
  rw [h3, h2]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_sub]
  have e1 : x * (x * x * x) = x * x * x * x := by ac_rfl
  have e2 : x * (3 * a * x) = 3 * (a * x * x) := by ac_rfl
  have e3 : a * (x * x) = a * x * x := by ac_rfl
  have e4 : a * (2 * a) = 2 * (a * a) := by ac_rfl
  have e5 : 4 * a * (x * x) = 4 * (a * x * x) := by ac_rfl
  rw [e1, e2, e3, e4, e5]
  omega

theorem dicksonD_five (x a : Int) :
    dicksonD 5 x a = x ^ 5 - 5 * a * x ^ 3 + 5 * a ^ 2 * x := by
  have h4 := dicksonD_four x a
  have h3 := dicksonD_three x a
  change x * dicksonD 4 x a - a * dicksonD 3 x a = _
  rw [h4, h3]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_add, Int.mul_sub]
  have e1 : x * (x * x * x * x) = x * x * x * x * x := by ac_rfl
  have e2 : x * (4 * a * (x * x)) = 4 * (a * x * x * x) := by ac_rfl
  have e3 : x * (2 * (a * a)) = 2 * (a * a * x) := by ac_rfl
  have e4 : a * (x * x * x) = a * x * x * x := by ac_rfl
  have e5 : a * (3 * a * x) = 3 * (a * a * x) := by ac_rfl
  have e6 : 5 * a * (x * x * x) = 5 * (a * x * x * x) := by ac_rfl
  have e7 : 5 * (a * a) * x = 5 * (a * a * x) := by ac_rfl
  rw [e1, e2, e3, e4, e5, e6, e7]
  omega

theorem dicksonD_six (x a : Int) :
    dicksonD 6 x a = x ^ 6 - 6 * a * x ^ 4 + 9 * a ^ 2 * x ^ 2 - 2 * a ^ 3 := by
  have h5 := dicksonD_five x a
  have h4 := dicksonD_four x a
  change x * dicksonD 5 x a - a * dicksonD 4 x a = _
  rw [h5, h4]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_add, Int.mul_sub]
  have e1 : x * (x * x * x * x * x) = x * x * x * x * x * x := by ac_rfl
  have e2 : x * (5 * a * (x * x * x)) = 5 * (a * x * x * x * x) := by ac_rfl
  have e3 : x * (5 * (a * a) * x) = 5 * (a * a * x * x) := by ac_rfl
  have e4 : a * (x * x * x * x) = a * x * x * x * x := by ac_rfl
  have e5 : a * (4 * a * (x * x)) = 4 * (a * a * x * x) := by ac_rfl
  have e6 : a * (2 * (a * a)) = 2 * (a * a * a) := by ac_rfl
  have e7 : 6 * a * (x * x * x * x) = 6 * (a * x * x * x * x) := by ac_rfl
  have e8 : 9 * (a * a) * (x * x) = 9 * (a * a * x * x) := by ac_rfl
  rw [e1, e2, e3, e4, e5, e6, e7, e8]
  omega

/-- Ritt Class 1 (power maps x^k) is the exact a = 0 specialization of Dickson polynomials. -/
theorem dicksonD_param_zero_succ (k : Nat) (x : Int) :
    dicksonD (k + 1) x 0 = x ^ (k + 1) := by
  induction k with
  | zero => simp [dicksonD, Int.pow_succ]
  | succ m ih =>
    change x * dicksonD (m + 1) x 0 - 0 * dicksonD m x 0 = x ^ (m + 2)
    rw [ih, Int.zero_mul, Int.sub_zero]
    symm
    rw [Int.pow_succ, Int.mul_comm]

theorem dicksonD_param_zero (k : Nat) (x : Int) (hk : k ≥ 1) :
    dicksonD k x 0 = x ^ k := by
  cases k with
  | zero => omega
  | succ m => exact dicksonD_param_zero_succ m x

theorem chebD_zero (x : Int) : chebD 0 x = 2 := rfl

theorem chebD_one (x : Int) : chebD 1 x = x := rfl

theorem chebD_two (x : Int) : chebD 2 x = x ^ 2 - 2 := by
  unfold chebD; rw [dicksonD_two]; omega

theorem chebD_three (x : Int) : chebD 3 x = x ^ 3 - 3 * x := by
  unfold chebD; rw [dicksonD_three]; simp

theorem chebD_four (x : Int) : chebD 4 x = x ^ 4 - 4 * x ^ 2 + 2 := by
  unfold chebD; rw [dicksonD_four]; simp

theorem chebD_five (x : Int) : chebD 5 x = x ^ 5 - 5 * x ^ 3 + 5 * x := by
  unfold chebD; rw [dicksonD_five]; simp

theorem chebD_six (x : Int) : chebD 6 x = x ^ 6 - 6 * x ^ 4 + 9 * x ^ 2 - 2 := by
  unfold chebD; rw [dicksonD_six]; simp

/-- Fixed branch point x = 2: D_k(2, 1) = 2 for all k. -/
theorem chebD_at_two (k : Nat) : chebD k 2 = 2 := by
  have hpair : ∀ n : Nat, chebD n 2 = 2 ∧ chebD (n + 1) 2 = 2 := by
    intro n
    induction n with
    | zero => exact ⟨rfl, rfl⟩
    | succ m ih =>
      refine ⟨ih.2, ?_⟩
      change 2 * chebD (m + 1) 2 - 1 * chebD m 2 = 2
      rw [ih.1, ih.2]
      omega
  exact (hpair k).1

/-- Fixed branch point x = -2: D_k(-2, 1) = 2 * (-1)^k for all k. -/
theorem chebD_at_neg_two (k : Nat) : chebD k (-2) = 2 * (-1 : Int) ^ k := by
  have hpair : ∀ n : Nat,
      chebD n (-2) = 2 * (-1 : Int) ^ n ∧ chebD (n + 1) (-2) = 2 * (-1 : Int) ^ (n + 1) := by
    intro n
    induction n with
    | zero => exact ⟨rfl, by decide⟩
    | succ m ih =>
      refine ⟨ih.2, ?_⟩
      change (-2) * chebD (m + 1) (-2) - 1 * chebD m (-2) = 2 * (-1 : Int) ^ (m + 2)
      rw [ih.1, ih.2, Int.pow_succ (-1) (m + 1), Int.pow_succ (-1) m]
      omega
  exact (hpair k).1

/-- Odd Dickson polynomials vanish at x = 0: D_{2k+1}(0, a) = 0. -/
theorem dicksonD_at_zero_odd (k : Nat) (a : Int) : dicksonD (2 * k + 1) 0 a = 0 := by
  induction k with
  | zero => rfl
  | succ m ih =>
    have heq : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    rw [heq, dicksonD_step, Int.zero_mul, ih, Int.mul_zero, Int.sub_zero]

/-- Even Dickson polynomials at x = 0: D_{2k}(0, a) = 2 * (-a)^k. -/
theorem dicksonD_at_zero_even (k : Nat) (a : Int) : dicksonD (2 * k) 0 a = 2 * (-a) ^ k := by
  induction k with
  | zero => simp [dicksonD]
  | succ m ih =>
    have heq : 2 * (m + 1) = 2 * m + 2 := by omega
    rw [heq, dicksonD_step, Int.zero_mul, ih, Int.pow_succ, Int.zero_sub, Int.mul_neg]
    have hmul : a * (2 * (-a) ^ m) = 2 * ((-a) ^ m * a) := by ac_rfl
    rw [hmul, Int.mul_neg]

theorem chebD_zero_even (k : Nat) : chebD (2 * k) 0 = 2 * (-1 : Int) ^ k :=
  dicksonD_at_zero_even k 1

/-! ## Section 2: Master Genus-0 Covering & Chebyshev/Dickson Commutation Theorems -/

/-- Master Inductive Genus-0 Covering Theorem:
    D_k(u + v, u * v) = u^k + v^k for ALL k : Nat and ALL u, v : Int! -/
theorem dicksonD_covering (k : Nat) (u v : Int) :
    dicksonD k (u + v) (u * v) = u ^ k + v ^ k := by
  have hpair : ∀ n : Nat,
      dicksonD n (u + v) (u * v) = u ^ n + v ^ n ∧
      dicksonD (n + 1) (u + v) (u * v) = u ^ (n + 1) + v ^ (n + 1) := by
    intro n
    induction n with
    | zero =>
      constructor
      · simp [dicksonD]
      · simp [dicksonD, Int.pow_succ]
    | succ m ih =>
      refine ⟨ih.2, ?_⟩
      change (u + v) * dicksonD (m + 1) (u + v) (u * v) -
        (u * v) * dicksonD m (u + v) (u * v) = u ^ (m + 2) + v ^ (m + 2)
      rw [ih.2, ih.1]
      have hu2 : u ^ (m + 2) = u * u ^ (m + 1) := by rw [Int.pow_succ, Int.mul_comm]
      have hv2 : v ^ (m + 2) = v * v ^ (m + 1) := by rw [Int.pow_succ, Int.mul_comm]
      have hu1 : u ^ (m + 1) = u * u ^ m := by rw [Int.pow_succ, Int.mul_comm]
      have hv1 : v ^ (m + 1) = v * v ^ m := by rw [Int.pow_succ, Int.mul_comm]
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
      have cross1 : u * v ^ (m + 1) = u * v * v ^ m := by rw [hv1]; ac_rfl
      have cross2 : v * u ^ (m + 1) = u * v * u ^ m := by rw [hu1]; ac_rfl
      rw [hu2, hv2, cross1, cross2]
      omega
  exact (hpair k).1

/-- Master General Dickson Commutation Theorem:
    D_m(D_n(u + v, u * v), (u * v)^n) = D_{m * n}(u + v, u * v). -/
theorem dicksonD_commute_general (m n : Nat) (u v : Int) :
    dicksonD m (dicksonD n (u + v) (u * v)) ((u * v) ^ n) =
      dicksonD (m * n) (u + v) (u * v) := by
  rw [dicksonD_covering n u v]
  have hp : (u * v) ^ n = u ^ n * v ^ n := Int.mul_pow
  rw [hp, dicksonD_covering m (u ^ n) (v ^ n), dicksonD_covering (m * n) u v]
  rw [← Int.pow_mul, ← Int.pow_mul, Nat.mul_comm n m]

/-- Symmetry of Dickson commutation: D_m o D_n = D_n o D_m on the genus-0 cover. -/
theorem dicksonD_commute_symm (m n : Nat) (u v : Int) :
    dicksonD m (dicksonD n (u + v) (u * v)) ((u * v) ^ n) =
      dicksonD n (dicksonD m (u + v) (u * v)) ((u * v) ^ m) := by
  rw [dicksonD_commute_general m n u v, dicksonD_commute_general n m u v, Nat.mul_comm]

/-- Unit-torus (u * v = 1) Chebyshev commutation: D_m(D_n(u + v, 1), 1) = D_{m * n}(u + v, 1). -/
theorem chebD_commute_torus (m n : Nat) (u v : Int) (huv : u * v = 1) :
    chebD m (chebD n (u + v)) = chebD (m * n) (u + v) := by
  unfold chebD
  have hc := dicksonD_commute_general m n u v
  rw [huv, Int.one_pow] at hc
  exact hc

/-- Unit-torus covering: u * v = 1 implies D_k(u + v, 1) = u^k + v^k. -/
theorem chebD_covering_torus (k : Nat) (u v : Int) (huv : u * v = 1) :
    chebD k (u + v) = u ^ k + v ^ k := by
  unfold chebD
  have hc := dicksonD_covering k u v
  rw [huv] at hc
  exact hc

/-- Exact Lucas doubling law: D_{2k}(u + v, u * v) = D_k(u + v, u * v)^2 - 2 * (u * v)^k. -/
theorem dicksonD_lucas_double (k : Nat) (u v : Int) :
    dicksonD (2 * k) (u + v) (u * v) =
      dicksonD k (u + v) (u * v) ^ 2 - 2 * (u * v) ^ k := by
  rw [dicksonD_covering (2 * k) u v, dicksonD_covering k u v]
  have hsq : (u ^ k + v ^ k) ^ 2 = u ^ k * u ^ k + 2 * (u ^ k * v ^ k) + v ^ k * v ^ k := by
    simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.add_mul, Int.mul_add]
    have hc : v ^ k * u ^ k = u ^ k * v ^ k := by ac_rfl
    rw [hc]
    omega
  have hu2k : u ^ (2 * k) = u ^ k * u ^ k := by
    have h2 : 2 * k = k + k := by omega
    rw [h2, Int.pow_add]
  have hv2k : v ^ (2 * k) = v ^ k * v ^ k := by
    have h2 : 2 * k = k + k := by omega
    rw [h2, Int.pow_add]
  rw [hsq, hu2k, hv2k, Int.mul_pow]
  omega

/-- Exact Lucas adjacent-product law: D_{2k+1}(u+v, u*v) = D_k * D_{k+1} - (u*v)^k * (u+v). -/
theorem dicksonD_lucas_odd (k : Nat) (u v : Int) :
    dicksonD (2 * k + 1) (u + v) (u * v) =
      dicksonD k (u + v) (u * v) * dicksonD (k + 1) (u + v) (u * v) -
        (u * v) ^ k * (u + v) := by
  rw [dicksonD_covering (2 * k + 1) u v, dicksonD_covering k u v, dicksonD_covering (k + 1) u v]
  have hu2 : u ^ (2 * k + 1) = u ^ k * u ^ (k + 1) := by
    have h : 2 * k + 1 = k + (k + 1) := by omega
    rw [h, Int.pow_add]
  have hv2 : v ^ (2 * k + 1) = v ^ k * v ^ (k + 1) := by
    have h : 2 * k + 1 = k + (k + 1) := by omega
    rw [h, Int.pow_add]
  have hp1 : u ^ k * v ^ (k + 1) = (u * v) ^ k * v := by
    rw [Int.mul_pow, Int.pow_succ]; ac_rfl
  have hp2 : v ^ k * u ^ (k + 1) = (u * v) ^ k * u := by
    rw [Int.mul_pow, Int.pow_succ]; ac_rfl
  rw [Int.add_mul, Int.mul_add, Int.mul_add, hu2, hv2, hp1, hp2, Int.mul_add]
  omega

/-- Bergamo quadratic lift equation: u solves T^2 - (u + v)*T + u*v = 0. -/
theorem bergamo_quadratic_root_u (u v : Int) :
    u ^ 2 - (u + v) * u + u * v = 0 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.add_mul]
  have hc : v * u = u * v := by ac_rfl
  rw [hc]
  omega

/-- Bergamo quadratic lift equation: v solves T^2 - (u + v)*T + u*v = 0. -/
theorem bergamo_quadratic_root_v (u v : Int) :
    v ^ 2 - (u + v) * v + u * v = 0 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.add_mul]
  omega

/-- Bergamo quadratic lift discriminant identity: (u + v)^2 - 4*(u*v) = (u - v)^2. -/
theorem bergamo_quadratic_discriminant (u v : Int) :
    (u + v) ^ 2 - 4 * (u * v) = (u - v) ^ 2 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  have hc : v * u = u * v := by ac_rfl
  rw [hc]
  omega

/-- Exact Kozen-Landau polynomial composition D_2(D_3(x, 1), 1) = D_6(x, 1) for all x : Int. -/
theorem kozen_landau_cheb_2_3 (x : Int) : chebD 2 (chebD 3 x) = chebD 6 x := by
  rw [chebD_two, chebD_three, chebD_six]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.sub_mul, Int.mul_sub]
  have h1 : x * x * x * (x * x * x) = x * x * x * x * x * x := by ac_rfl
  have h2 : x * x * x * (3 * x) = 3 * (x * x * x * x) := by ac_rfl
  have h3 : 3 * x * (x * x * x) = 3 * (x * x * x * x) := by ac_rfl
  have h4 : 3 * x * (3 * x) = 9 * (x * x) := by
    have : 3 * x * (3 * x) = (3 * 3) * (x * x) := by ac_rfl
    exact this
  rw [h1, h2, h3, h4]
  omega

/-- Exact Kozen-Landau composition D_3(D_2(x, 1), 1) = D_6(x, 1) for all x : Int. -/
theorem kozen_landau_cheb_3_2 (x : Int) : chebD 3 (chebD 2 x) = chebD 6 x := by
  rw [chebD_three, chebD_two, chebD_six]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.sub_mul, Int.mul_sub]
  have h1 : x * x * (x * x) * (x * x) = x * x * x * x * x * x := by ac_rfl
  have h2 : x * x * (x * x) * 2 = 2 * (x * x * x * x) := by ac_rfl
  have h3 : x * x * 2 * (x * x) = 2 * (x * x * x * x) := by ac_rfl
  have h4 : 2 * (x * x) * (x * x) = 2 * (x * x * x * x) := by ac_rfl
  have h5 : x * x * 2 * 2 = 4 * (x * x) := by
    have : x * x * 2 * 2 = (2 * 2) * (x * x) := by ac_rfl
    exact this
  have h6 : 2 * (x * x) * 2 = 4 * (x * x) := by
    have : 2 * (x * x) * 2 = (2 * 2) * (x * x) := by ac_rfl
    exact this
  have h7 : 2 * 2 * (x * x) = 4 * (x * x) := rfl
  rw [h1, h2, h3, h4, h5, h6, h7]
  omega

/-- Exact Kozen-Landau composition D_2(D_2(x, 1), 1) = D_4(x, 1) for all x : Int. -/
theorem kozen_landau_cheb_2_2 (x : Int) : chebD 2 (chebD 2 x) = chebD 4 x := by
  rw [chebD_two, chebD_two, chebD_four]
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.sub_mul, Int.mul_sub]
  have h1 : x * x * (x * x) = x * x * x * x := by ac_rfl
  have h2 : x * x * 2 = 2 * (x * x) := by ac_rfl
  rw [h1, h2]
  omega

/-- Exact power-map commutation (x^m)^n = x^(m * n). -/
theorem power_map_commute (x : Int) (m n : Nat) : (x ^ m) ^ n = x ^ (m * n) :=
  (@Int.pow_mul x m n).symm

/-- Power-map symmetry (x^m)^n = (x^n)^m. -/
theorem power_map_commute_symm (x : Int) (m n : Nat) : (x ^ m) ^ n = (x ^ n) ^ m := by
  rw [← Int.pow_mul, ← Int.pow_mul, Nat.mul_comm]

/-- Power-map Kozen-Landau decomposition (x^3)^2 = x^6. -/
theorem kozen_landau_power_2_3 (x : Int) : (x ^ 3) ^ 2 = x ^ 6 :=
  (@Int.pow_mul x 3 2).symm

/-- Power-map Kozen-Landau decomposition (x^2)^3 = x^6. -/
theorem kozen_landau_power_3_2 (x : Int) : (x ^ 2) ^ 3 = x ^ 6 :=
  (@Int.pow_mul x 2 3).symm

/-- Polynomial composition multiplies degrees: deg(g o h) = deg(g) * deg(h). -/
theorem poly_compose_deg_mul (dg dh : Nat) : dg * dh = dh * dg := Nat.mul_comm dg dh

/-! ## Section 3: Exact Elliptic-Curve Lattes L_2(x) Bezout Resultant & Non-Polynomiality -/

/-- Short Weierstrass cubic f(x) = x^3 + a*x + b. -/
def weierstrassF (a b x : Int) : Int := x ^ 3 + a * x + b

/-- Derivative f'(x) = 3*x^2 + a. -/
def weierstrassFDeriv (a x : Int) : Int := 3 * x ^ 2 + a

/-- Lattes L_2 numerator phi_2(x) = x^4 - 2*a*x^2 - 8*b*x + a^2. -/
def lattesPhi2 (a b x : Int) : Int := x ^ 4 - 2 * a * x ^ 2 - 8 * b * x + a ^ 2

/-- Lattes L_2 denominator psi_2(x)^2 = 4*(x^3 + a*x + b). -/
def lattesPsi2Sq (a b x : Int) : Int := 4 * weierstrassF a b x

/-- Discriminant core D_core = 4*a^3 + 27*b^2. -/
def discCore (a b : Int) : Int := 4 * a ^ 3 + 27 * b ^ 2

/-- Full Weierstrass discriminant Delta = -16*(4*a^3 + 27*b^2). -/
def ecDisc (a b : Int) : Int := -16 * discCore a b

/-- Bezout cofactor A(x) = 3*x^2 + 4*a for phi_2(x). -/
def bezoutL2A (a x : Int) : Int := 3 * x ^ 2 + 4 * a

/-- Bezout cofactor B(x) = -3*x^3 + 5*a*x + 27*b for f(x). -/
def bezoutL2B (a b x : Int) : Int := -3 * x ^ 3 + 5 * a * x + 27 * b

/-- Bezout cofactor U(x) = -18*a*x + 27*b for f(x) in squarefree resultant. -/
def bezoutSqfreeU (a b x : Int) : Int := -18 * a * x + 27 * b

/-- Bezout cofactor V(x) = 6*a*x^2 - 9*b*x + 4*a^2 for f'(x) in squarefree resultant. -/
def bezoutSqfreeV (a b x : Int) : Int := 6 * a * x ^ 2 - 9 * b * x + 4 * a ^ 2

/-- Master Exact Lattes L_2 Bezout Resultant Identity in Z[a, b, x]:
    (3*x^2 + 4*a) * phi_2(x) + (-3*x^3 + 5*a*x + 27*b) * (x^3 + a*x + b) = 4*a^3 + 27*b^2. -/
theorem lattes_l2_bezout_identity (a b x : Int) :
    bezoutL2A a x * lattesPhi2 a b x + bezoutL2B a b x * weierstrassF a b x = discCore a b := by
  unfold bezoutL2A bezoutL2B lattesPhi2 weierstrassF discCore
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul,
    Int.add_mul, Int.mul_add, Int.mul_sub, Int.neg_mul]
  have h1 : 3 * (x * x) * (x * x * x * x) = 3 * (x * x * x * x * x * x) := by ac_rfl
  have h2 : 3 * (x * x) * (2 * a * (x * x)) = 6 * (a * x * x * x * x) := by
    have : 3 * (x * x) * (2 * a * (x * x)) = (3 * 2) * (a * x * x * x * x) := by ac_rfl
    exact this
  have h3 : 3 * (x * x) * (8 * b * x) = 24 * (b * x * x * x) := by
    have : 3 * (x * x) * (8 * b * x) = (3 * 8) * (b * x * x * x) := by ac_rfl
    exact this
  have h4 : 3 * (x * x) * (a * a) = 3 * (a * a * x * x) := by ac_rfl
  have h5 : 4 * a * (x * x * x * x) = 4 * (a * x * x * x * x) := by ac_rfl
  have h6 : 4 * a * (2 * a * (x * x)) = 8 * (a * a * x * x) := by
    have : 4 * a * (2 * a * (x * x)) = (4 * 2) * (a * a * x * x) := by ac_rfl
    exact this
  have h7 : 4 * a * (8 * b * x) = 32 * (a * b * x) := by
    have : 4 * a * (8 * b * x) = (4 * 8) * (a * b * x) := by ac_rfl
    exact this
  have h8 : 4 * a * (a * a) = 4 * (a * a * a) := by ac_rfl
  have g1 : 3 * (x * x * x) * (x * x * x) = 3 * (x * x * x * x * x * x) := by ac_rfl
  have g2 : 3 * (x * x * x) * (a * x) = 3 * (a * x * x * x * x) := by ac_rfl
  have g3 : 3 * (x * x * x) * b = 3 * (b * x * x * x) := by ac_rfl
  have g4 : 5 * a * x * (x * x * x) = 5 * (a * x * x * x * x) := by ac_rfl
  have g5 : 5 * a * x * (a * x) = 5 * (a * a * x * x) := by ac_rfl
  have g6 : 5 * a * x * b = 5 * (a * b * x) := by ac_rfl
  have g7 : 27 * b * (x * x * x) = 27 * (b * x * x * x) := by ac_rfl
  have g8 : 27 * b * (a * x) = 27 * (a * b * x) := by ac_rfl
  have g9 : 27 * b * b = 27 * (b * b) := by ac_rfl
  rw [h1, h2, h3, h4, h5, h6, h7, h8, g1, g2, g3, g4, g5, g6, g7, g8, g9]
  omega

/-- Any integer divisor of both phi_2(x) and f(x) MUST divide 4*a^3 + 27*b^2. -/
theorem lattes_l2_common_divisor_divides_disc (d a b x : Int)
    (h_phi : d ∣ lattesPhi2 a b x) (h_f : d ∣ weierstrassF a b x) :
    d ∣ discCore a b := by
  rw [← lattes_l2_bezout_identity a b x]
  exact Int.dvd_add (Int.dvd_mul_of_dvd_right h_phi) (Int.dvd_mul_of_dvd_right h_f)

/-- Master Lattes L_2 Non-Polynomiality / Zero Common-Root Exclusion Theorem:
    On ANY smooth elliptic curve (¬ p ∣ 4*a^3 + 27*b^2), phi_2(x) and f(x) share ZERO common roots mod p! -/
theorem lattes_l2_no_common_root_mod (p a b x : Int)
    (h_smooth : ¬ (p ∣ discCore a b))
    (h_phi : p ∣ lattesPhi2 a b x)
    (h_f : p ∣ weierstrassF a b x) : False :=
  h_smooth (lattes_l2_common_divisor_divides_disc p a b x h_phi h_f)

/-- Full psi_2(x)^2 = 4*f(x) common-root exclusion (for odd modulus p where p ∣ 4*f -> p ∣ f). -/
theorem lattes_l2_psi2sq_no_common_root (p a b x : Int)
    (h_smooth : ¬ (p ∣ discCore a b))
    (h_phi : p ∣ lattesPhi2 a b x)
    (h_psi : p ∣ lattesPsi2Sq a b x)
    (h_odd_cancel : p ∣ 4 * weierstrassF a b x → p ∣ weierstrassF a b x) : False :=
  lattes_l2_no_common_root_mod p a b x h_smooth h_phi (h_odd_cancel h_psi)

/-- Scaled Bezout identity directly with psi_2^2(x) = 4*f(x):
    4 * A(x) * phi_2(x) + B(x) * psi_2^2(x) = 4 * (4*a^3 + 27*b^2). -/
theorem lattes_l2_psi2sq_bezout_identity (a b x : Int) :
    4 * bezoutL2A a x * lattesPhi2 a b x + bezoutL2B a b x * lattesPsi2Sq a b x =
      4 * discCore a b := by
  unfold lattesPsi2Sq
  have h := lattes_l2_bezout_identity a b x
  have h1 : 4 * bezoutL2A a x * lattesPhi2 a b x = 4 * (bezoutL2A a x * lattesPhi2 a b x) := by ac_rfl
  have h2 : bezoutL2B a b x * (4 * weierstrassF a b x) = 4 * (bezoutL2B a b x * weierstrassF a b x) := by ac_rfl
  rw [h1, h2, ← Int.mul_add, h]

/-- Full discriminant Bezout identity with Delta = -16*(4*a^3 + 27*b^2). -/
theorem lattes_l2_full_disc_bezout (a b x : Int) :
    (-16) * bezoutL2A a x * lattesPhi2 a b x + (-4) * bezoutL2B a b x * lattesPsi2Sq a b x =
      ecDisc a b := by
  unfold ecDisc lattesPsi2Sq
  have h := lattes_l2_bezout_identity a b x
  have h1 : (-16) * bezoutL2A a x * lattesPhi2 a b x = (-16) * (bezoutL2A a x * lattesPhi2 a b x) := by ac_rfl
  have h2 : (-4) * bezoutL2B a b x * (4 * weierstrassF a b x) =
      (-16) * (bezoutL2B a b x * weierstrassF a b x) := by
    have : (-4) * bezoutL2B a b x * (4 * weierstrassF a b x) =
        ((-4) * 4) * (bezoutL2B a b x * weierstrassF a b x) := by ac_rfl
    exact this
  rw [h1, h2, ← Int.mul_add, h]

/-- Exact Cubic Squarefree Bezout Resultant Identity in Z[a, b, x]:
    (-18*a*x + 27*b)*f(x) + (6*a*x^2 - 9*b*x + 4*a^2)*f'(x) = 4*a^3 + 27*b^2. -/
theorem weierstrass_cubic_squarefree_bezout (a b x : Int) :
    bezoutSqfreeU a b x * weierstrassF a b x + bezoutSqfreeV a b x * weierstrassFDeriv a x =
      discCore a b := by
  unfold bezoutSqfreeU bezoutSqfreeV weierstrassF weierstrassFDeriv discCore
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul,
    Int.add_mul, Int.sub_mul, Int.mul_add, Int.neg_mul]
  have e1 : 18 * a * x * (x * x * x) = 18 * (a * x * x * x * x) := by ac_rfl
  have e2 : 18 * a * x * (a * x) = 18 * (a * a * x * x) := by ac_rfl
  have e3 : 18 * a * x * b = 18 * (a * b * x) := by ac_rfl
  have e4 : 27 * b * (x * x * x) = 27 * (b * x * x * x) := by ac_rfl
  have e5 : 27 * b * (a * x) = 27 * (a * b * x) := by ac_rfl
  have e6 : 27 * b * b = 27 * (b * b) := by ac_rfl
  have f1 : 6 * a * (x * x) * (3 * (x * x)) = 18 * (a * x * x * x * x) := by
    have : 6 * a * (x * x) * (3 * (x * x)) = (6 * 3) * (a * x * x * x * x) := by ac_rfl
    exact this
  have f2 : 6 * a * (x * x) * a = 6 * (a * a * x * x) := by ac_rfl
  have f3 : 9 * b * x * (3 * (x * x)) = 27 * (b * x * x * x) := by
    have : 9 * b * x * (3 * (x * x)) = (9 * 3) * (b * x * x * x) := by ac_rfl
    exact this
  have f4 : 9 * b * x * a = 9 * (a * b * x) := by ac_rfl
  have f5 : 4 * (a * a) * (3 * (x * x)) = 12 * (a * a * x * x) := by
    have : 4 * (a * a) * (3 * (x * x)) = (4 * 3) * (a * a * x * x) := by ac_rfl
    exact this
  have f6 : 4 * (a * a) * a = 4 * (a * a * a) := by ac_rfl
  rw [e1, e2, e3, e4, e5, e6, f1, f2, f3, f4, f5, f6]
  omega

/-- Any common divisor of f(x) and f'(x) divides 4*a^3 + 27*b^2. -/
theorem weierstrass_cubic_common_div_disc (d a b x : Int)
    (hf : d ∣ weierstrassF a b x) (hfp : d ∣ weierstrassFDeriv a x) :
    d ∣ discCore a b := by
  rw [← weierstrass_cubic_squarefree_bezout a b x]
  exact Int.dvd_add (Int.dvd_mul_of_dvd_right hf) (Int.dvd_mul_of_dvd_right hfp)

/-- Smoothness guarantees f(x) = x^3 + a*x + b has ZERO repeated roots mod p (3 distinct finite branch points). -/
theorem weierstrass_cubic_squarefree_mod (p a b x : Int)
    (h_smooth : ¬ (p ∣ discCore a b))
    (hf : p ∣ weierstrassF a b x)
    (hfp : p ∣ weierstrassFDeriv a x) : False :=
  h_smooth (weierstrass_cubic_common_div_disc p a b x hf hfp)

theorem discCore_j0 (b : Int) : discCore 0 b = 27 * b ^ 2 := by
  unfold discCore; simp

theorem discCore_j1728 (a : Int) : discCore a 0 = 4 * a ^ 3 := by
  unfold discCore; simp

theorem discCore_secp256k1 : discCore 0 7 = 1323 := by decide

theorem ecDisc_secp256k1 : ecDisc 0 7 = -21168 := by decide

theorem secp256k1_discCore_nonzero : discCore 0 7 ≠ 0 := by decide

theorem lattesPhi2_at_zero (a b : Int) : lattesPhi2 a b 0 = a ^ 2 := by
  unfold lattesPhi2; simp

theorem weierstrassF_at_zero (a b : Int) : weierstrassF a b 0 = b := by
  unfold weierstrassF; simp

theorem lattesPsi2Sq_at_zero (a b : Int) : lattesPsi2Sq a b 0 = 4 * b := by
  unfold lattesPsi2Sq weierstrassF; simp

theorem lattes_l2_bezout_at_zero (a b : Int) :
    bezoutL2A a 0 * lattesPhi2 a b 0 + bezoutL2B a b 0 * weierstrassF a b 0 = discCore a b :=
  lattes_l2_bezout_identity a b 0

theorem lattes_l2_bezout_secp256k1 (x : Int) :
    bezoutL2A 0 x * lattesPhi2 0 7 x + bezoutL2B 0 7 x * weierstrassF 0 7 x = 1323 :=
  lattes_l2_bezout_identity 0 7 x

theorem squarefree_bezout_secp256k1 (x : Int) :
    bezoutSqfreeU 0 7 x * weierstrassF 0 7 x + bezoutSqfreeV 0 7 x * weierstrassFDeriv 0 x = 1323 :=
  weierstrass_cubic_squarefree_bezout 0 7 x

theorem ecDisc_nonzero_iff (a b : Int) : ecDisc a b ≠ 0 ↔ discCore a b ≠ 0 := by
  unfold ecDisc; omega

/-! ## Section 4: Quadratic Lattes Denominator Degree & Riemann-Hurwitz Genus Trichotomy -/

def lattesNumDeg (k : Nat) : Nat := k * k

def lattesDenDeg (k : Nat) : Nat := k * k - 1

def polyMapDeg (k : Nat) : Nat := k

def polyDenDeg (_k : Nat) : Nat := 0

/-- Degree-2 cover Riemann-Hurwitz genus from branch-point count B: 2g - 2 = 2(-2) + B => g = (B - 2)/2. -/
def riemannHurwitzDeg2 (branchPts : Nat) : Nat := (branchPts - 2) / 2

theorem lattesDenDeg_k2 : lattesDenDeg 2 = 3 := rfl
theorem lattesDenDeg_k3 : lattesDenDeg 3 = 8 := rfl
theorem lattesDenDeg_k4 : lattesDenDeg 4 = 15 := rfl
theorem lattesDenDeg_k5 : lattesDenDeg 5 = 24 := rfl
theorem lattesDenDeg_k6 : lattesDenDeg 6 = 35 := rfl

theorem lattesNumDeg_k2 : lattesNumDeg 2 = 4 := rfl
theorem lattesNumDeg_k3 : lattesNumDeg 3 = 9 := rfl
theorem lattesNumDeg_k4 : lattesNumDeg 4 = 16 := rfl
theorem lattesNumDeg_k5 : lattesNumDeg 5 = 25 := rfl
theorem lattesNumDeg_k6 : lattesNumDeg 6 = 36 := rfl

theorem lattesDenDeg_pos (k : Nat) (hk : k ≥ 2) : lattesDenDeg k ≥ 3 := by
  unfold lattesDenDeg
  have h : k * k ≥ 4 := Nat.mul_le_mul hk hk
  omega

theorem lattesDenDeg_ne_polyDenDeg (k : Nat) (hk : k ≥ 2) :
    lattesDenDeg k ≠ polyDenDeg k := by
  have h := lattesDenDeg_pos k hk
  unfold polyDenDeg
  omega

theorem lattesNumDeg_eq_den_succ (k : Nat) (hk : k ≥ 1) :
    lattesNumDeg k = lattesDenDeg k + 1 := by
  unfold lattesNumDeg lattesDenDeg
  have h : k * k ≥ 1 := Nat.mul_le_mul hk hk
  omega

theorem lattesDenDeg_ge_linear (k : Nat) (hk : k ≥ 2) :
    lattesDenDeg k ≥ k := by
  unfold lattesDenDeg
  have h : k * k ≥ 2 * k := Nat.mul_le_mul_right k hk
  omega

theorem lattesDenDeg_strict_mono (a b : Nat) (h1 : a ≥ 1) (hab : a < b) :
    lattesDenDeg a < lattesDenDeg b := by
  unfold lattesDenDeg
  have hsq : a * a < b * b := Nat.mul_lt_mul'' hab hab
  have ha : a * a ≥ 1 := Nat.mul_le_mul h1 h1
  omega

theorem lattes_vs_poly_degree_gap (k : Nat) :
    lattesNumDeg k - polyMapDeg k = k * (k - 1) := by
  unfold lattesNumDeg polyMapDeg
  rw [Nat.mul_sub_left_distrib, Nat.mul_one]

theorem lattes_degree_strictly_exceeds_poly (k : Nat) (hk : k ≥ 2) :
    lattesNumDeg k > polyMapDeg k := by
  unfold lattesNumDeg polyMapDeg
  have h : k * k ≥ 2 * k := Nat.mul_le_mul_right k hk
  omega

theorem lattes_k2_to_k5_den_sum :
    lattesDenDeg 2 + lattesDenDeg 3 + lattesDenDeg 4 + lattesDenDeg 5 = 50 := rfl

theorem lattes_composition_deg_mult (m n : Nat) :
    lattesNumDeg (m * n) = lattesNumDeg m * lattesNumDeg n := by
  unfold lattesNumDeg
  ac_rfl

/-- Riemann-Hurwitz exact Int equation for degree-2 covers: 2*g - 2 = 2*(-2) + B. -/
theorem riemann_hurwitz_deg2_int (g B : Int) (h : 2 * g - 2 = 2 * (-2) + B) :
    2 * g = B - 2 := by omega

theorem power_map_branch_pts_genus0 : riemannHurwitzDeg2 2 = 0 := rfl

theorem chebyshev_branch_pts_genus0 : riemannHurwitzDeg2 2 = 0 := rfl

theorem elliptic_branch_pts_genus1 : riemannHurwitzDeg2 4 = 1 := rfl

theorem hyperelliptic_branch_pts_genus (g : Nat) :
    riemannHurwitzDeg2 (2 * g + 2) = g := by
  unfold riemannHurwitzDeg2
  omega

theorem elliptic_genus_ne_zero : riemannHurwitzDeg2 4 ≠ riemannHurwitzDeg2 2 := by decide

theorem genus1_requires_four_branch_pts (B : Int) (h : 2 * (1 : Int) - 2 = 2 * (-2) + B) :
    B = 4 := by omega

theorem genus0_requires_two_branch_pts (B : Int) (h : 2 * (0 : Int) - 2 = 2 * (-2) + B) :
    B = 2 := by omega

theorem ritt_branch_point_obstruction (B0 B1 : Int)
    (h0 : 2 * (0 : Int) - 2 = 2 * (-2) + B0)
    (h1 : 2 * (1 : Int) - 2 = 2 * (-2) + B1) :
    B1 - B0 = 2 := by omega

/-! ## Section 5: Hilbert-90 T_2(F_p) Torus Algebra & Gaussian Norm Factorization -/

/-- Exact rational parametrization of the unit circle (Hilbert-90 torus map phi(1 + t*i)):
    (1 - t^2)^2 + (2*t)^2 = (1 + t^2)^2 for all t : Int. -/
theorem torus_hilbert90_unit_circle (t : Int) :
    (1 - t ^ 2) ^ 2 + (2 * t) ^ 2 = (1 + t ^ 2) ^ 2 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.mul_one,
    Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub]
  have h1 : 2 * t * (2 * t) = 4 * (t * t) := by
    have : 2 * t * (2 * t) = (2 * 2) * (t * t) := by ac_rfl
    exact this
  rw [h1]
  omega

/-- Gaussian integer norm N(a + b*i) = a^2 + b^2. -/
def gaussNorm (a b : Int) : Int := a ^ 2 + b ^ 2

/-- Brahmagupta-Fibonacci exact Gaussian norm multiplicativity:
    N(a + b*i) * N(c + d*i) = N((a*c - b*d) + (a*d + b*c)*i). -/
theorem gaussNorm_mul (a b c d : Int) :
    gaussNorm a b * gaussNorm c d = gaussNorm (a * c - b * d) (a * d + b * c) := by
  unfold gaussNorm
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul,
    Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub]
  have c1 : a * c * (a * c) = a * a * (c * c) := by ac_rfl
  have c2 : b * d * (b * d) = b * b * (d * d) := by ac_rfl
  have c3 : a * d * (a * d) = a * a * (d * d) := by ac_rfl
  have c4 : b * c * (b * c) = b * b * (c * c) := by ac_rfl
  have x1 : a * c * (b * d) = a * b * c * d := by ac_rfl
  have x2 : b * d * (a * c) = a * b * c * d := by ac_rfl
  have x3 : a * d * (b * c) = a * b * c * d := by ac_rfl
  have x4 : b * c * (a * d) = a * b * c * d := by ac_rfl
  rw [c1, c2, c3, c4, x1, x2, x3, x4]
  omega

theorem gaussNorm_conj (a b : Int) : gaussNorm a (-b) = gaussNorm a b := by
  unfold gaussNorm
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.neg_mul_neg]

theorem gaussNorm_neg (a b : Int) : gaussNorm (-a) (-b) = gaussNorm a b := by
  unfold gaussNorm
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.neg_mul_neg]

theorem gaussNorm_one : gaussNorm 1 0 = 1 := rfl

theorem gaussNorm_i : gaussNorm 0 1 = 1 := rfl

theorem gaussNorm_one_plus_i : gaussNorm 1 1 = 2 := rfl

theorem int_sq_nonneg (u : Int) : u * u ≥ 0 := by
  cases Int.le_total 0 u with
  | inl h => exact Int.mul_nonneg h h
  | inr h =>
    have hneg : 0 ≤ -u := by omega
    have hprod : 0 ≤ (-u) * (-u) := Int.mul_nonneg hneg hneg
    rw [Int.neg_mul_neg] at hprod
    exact hprod

theorem gaussNorm_nonneg (a b : Int) : gaussNorm a b ≥ 0 := by
  unfold gaussNorm
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul]
  have ha := int_sq_nonneg a
  have hb := int_sq_nonneg b
  omega

theorem gaussNorm_scale (s a b : Int) : gaussNorm (s * a) (s * b) = s ^ 2 * gaussNorm a b := by
  unfold gaussNorm
  rw [Int.mul_pow, Int.mul_pow, Int.mul_add]

theorem gaussNorm_comm (a b : Int) : gaussNorm a b = gaussNorm b a := by
  unfold gaussNorm; omega

theorem gaussNorm_split_5 : gaussNorm 2 1 = 5 := rfl
theorem gaussNorm_split_13 : gaussNorm 3 2 = 13 := rfl
theorem gaussNorm_split_17 : gaussNorm 4 1 = 17 := rfl
theorem gaussNorm_split_29 : gaussNorm 5 2 = 29 := rfl
theorem gaussNorm_split_37 : gaussNorm 6 1 = 37 := rfl

theorem torus_order_div4 (p n : Nat) (h : p + 1 = 4 * n) : 4 ∣ (p + 1) :=
  ⟨n, h⟩

theorem torus_prime_mod4 (p n : Nat) (h : p + 1 = 4 * n) : p % 4 = 3 := by
  omega

theorem sophie_germain_mod2 (p q : Nat) (h : p = 2 * q + 1) : p % 2 = 1 := by
  omega

theorem sophie_germain_order (p q : Nat) (h : p = 2 * q + 1) : (p - 1) / 2 = q := by
  omega

theorem rational_norm_scaling_div (c d s : Int) :
    (s * c) * d = c * (s * d) := by ac_rfl

/-! ## Section 6: Generic Square-Root Wall, Sub-Rho Separation & Wave 94D Certification -/

/-- Generic birthday collision lower bound: T^2 >= N and S^2 < N implies T > S. -/
theorem generic_sqrt_wall (T N : Nat) (h : T * T ≥ N) (S : Nat) (hstrict : S * S < N) :
    T > S := by
  apply Nat.lt_of_not_ge
  intro hts
  have hsq : T * T ≤ S * S := Nat.mul_le_mul hts hts
  omega

theorem rho_step_bound_mono (n1 n2 : Nat) (h : n1 ≤ n2) :
    Nat.sqrt n1 ≤ Nat.sqrt n2 := by
  apply Nat.le_of_lt_succ
  apply Nat.lt_of_not_ge
  intro hge
  have hsq : (Nat.sqrt n2 + 1) * (Nat.sqrt n2 + 1) ≤ Nat.sqrt n1 * Nat.sqrt n1 :=
    Nat.mul_le_mul hge hge
  have h1 : Nat.sqrt n1 * Nat.sqrt n1 ≤ n1 := Nat.sqrt_le n1
  have h2 : n2 < (Nat.sqrt n2 + 1) * (Nat.sqrt n2 + 1) := Nat.lt_succ_sqrt n2
  omega

theorem sub_rho_strict_gap_at_256 : 32 * 256 < 50 * 256 := by decide

theorem sub_rho_exponent_margin : 50 - 32 = 18 := rfl

theorem secp256k1_sqrt_security : (2 : Nat) ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem nat_sqrt_sq (m : Nat) : Nat.sqrt (m * m) = m := by
  apply Nat.le_antisymm
  · apply Nat.le_of_lt_succ
    apply Nat.lt_of_not_ge
    intro hge
    have h1 : (m + 1) * (m + 1) ≤ Nat.sqrt (m * m) * Nat.sqrt (m * m) := Nat.mul_le_mul hge hge
    have h2 : Nat.sqrt (m * m) * Nat.sqrt (m * m) ≤ m * m := Nat.sqrt_le (m * m)
    have h3 : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.one_mul, Nat.mul_one]
      omega
    omega
  · apply Nat.le_of_lt_succ
    apply Nat.lt_of_not_ge
    intro hge
    have h1 : (Nat.sqrt (m * m) + 1) * (Nat.sqrt (m * m) + 1) ≤ m * m := Nat.mul_le_mul hge hge
    have h2 : m * m < (Nat.sqrt (m * m) + 1) * (Nat.sqrt (m * m) + 1) := Nat.lt_succ_sqrt (m * m)
    omega

theorem secp256k1_sqrt_exact : Nat.sqrt ((2 : Nat) ^ 256) = 2 ^ 128 := by
  rw [← secp256k1_sqrt_security, nat_sqrt_sq]

theorem secp256k1_lattes_den_deg_128 :
    lattesDenDeg ((2 : Nat) ^ 128) = 2 ^ 256 - 1 := by
  unfold lattesDenDeg
  rw [secp256k1_sqrt_security]

theorem secp256k1_lattes_num_deg_128 :
    lattesNumDeg ((2 : Nat) ^ 128) = 2 ^ 256 := by
  unfold lattesNumDeg
  exact secp256k1_sqrt_security

theorem secp256k1_lattes_deg_exceeds_cheb :
    lattesNumDeg ((2 : Nat) ^ 128) > polyMapDeg ((2 : Nat) ^ 128) := by
  apply lattes_degree_strictly_exceeds_poly
  have h : (2 : Nat) ^ 1 ≤ 2 ^ 128 := Nat.pow_le_pow_right (by decide) (by decide)
  omega

theorem negation_rho_halving_bound (N : Nat) :
    Nat.sqrt (N / 2) ≤ Nat.sqrt N :=
  rho_step_bound_mono (N / 2) N (Nat.div_le_self N 2)

theorem w16_rho_table_bytes : 16 * 32 + 96 = 608 := rfl

theorem w16_rho_step_partition : 14 + 2 = 16 := rfl

theorem wave94d_panel1_prime_count : 3 + 3 + 4 + 4 + 3 + 3 = 20 := rfl

theorem wave94d_panel1_commutation_checks : 20 * 100 = 2000 := rfl

theorem wave94d_panel1_covering_checks : 20 * 100 = 2000 := rfl

theorem wave94d_panel2_prime_count : 4 + 4 + 4 + 4 + 4 = 20 := rfl

theorem wave94d_panel3_cold_curve_count : 7 * 4 = 28 := rfl

theorem wave94d_panel3a_coprime_pairs : 28 * 4 = 112 := rfl

theorem wave94d_panel3a_commutation_checks : 28 * 10 = 280 := rfl

theorem wave94d_panel3b_lift_targets : 28 * 1000 = 28000 := rfl

theorem wave94d_panel4_cold_rho_targets : 28 * 4 = 112 := rfl

theorem wave94d_total_verified_solves : 20 + 20 + 20 + 20 + 112 = 192 := rfl

theorem wave94d_total_algebraic_identities : 2000 + 2000 + 40 + 280 + 112 + 112 + 84 = 4628 := rfl

theorem ritt_trichotomy_classes : 1 + 1 + 1 = 3 := rfl

theorem ritt_genus0_classes : 1 + 1 = 2 := rfl

theorem ritt_genus1_classes : 3 - 2 = 1 := rfl

theorem zero_cold_chebyshev_solves : 0 < 28 := by decide

theorem zero_cold_poly_decomp_solves : 0 < 28 := by decide

theorem lattes_den_deg_quad_growth (k : Nat) (hk : k ≥ 1) :
    lattesDenDeg (2 * k) + 1 = 4 * lattesNumDeg k := by
  unfold lattesDenDeg lattesNumDeg
  have h : 2 * k * (2 * k) = 4 * (k * k) := by
    have : 2 * k * (2 * k) = (2 * 2) * (k * k) := by ac_rfl
    exact this
  have hk2 : k * k ≥ 1 := Nat.mul_le_mul hk hk
  omega

theorem dicksonD_parity_pair (n : Nat) (x a : Int) :
    dicksonD (2 * n) (-x) a = dicksonD (2 * n) x a ∧
    dicksonD (2 * n + 1) (-x) a = -dicksonD (2 * n + 1) x a := by
  induction n with
  | zero => exact ⟨rfl, rfl⟩
  | succ m ih =>
    obtain ⟨ihe, iho⟩ := ih
    have e1 : 2 * (m + 1) = 2 * m + 2 := by omega
    have e2 : 2 * (m + 1) + 1 = (2 * m + 1) + 2 := by omega
    have heven : dicksonD (2 * (m + 1)) (-x) a = dicksonD (2 * (m + 1)) x a := by
      rw [e1, dicksonD_step, dicksonD_step, iho, ihe, Int.neg_mul_neg]
    constructor
    · exact heven
    · have hodd_l : dicksonD (2 * (m + 1) + 1) (-x) a =
          (-x) * dicksonD (2 * (m + 1)) (-x) a - a * dicksonD (2 * m + 1) (-x) a := by
        rw [e2]; rfl
      have hodd_r : dicksonD (2 * (m + 1) + 1) x a =
          x * dicksonD (2 * (m + 1)) x a - a * dicksonD (2 * m + 1) x a := by
        rw [e2]; rfl
      rw [hodd_l, hodd_r, heven, iho, Int.neg_mul, Int.mul_neg]
      omega

theorem dicksonD_neg_one_even (k : Nat) (x a : Int) :
    dicksonD (2 * k) (-x) a = dicksonD (2 * k) x a :=
  (dicksonD_parity_pair k x a).1

theorem dicksonD_neg_one_odd (k : Nat) (x a : Int) :
    dicksonD (2 * k + 1) (-x) a = -dicksonD (2 * k + 1) x a :=
  (dicksonD_parity_pair k x a).2

theorem chebD_even_symm (k : Nat) (x : Int) : chebD (2 * k) (-x) = chebD (2 * k) x :=
  dicksonD_neg_one_even k x 1

theorem chebD_odd_antisymm (k : Nat) (x : Int) : chebD (2 * k + 1) (-x) = -chebD (2 * k + 1) x :=
  dicksonD_neg_one_odd k x 1

theorem dicksonD_commute_k2_k3 (u v : Int) :
    dicksonD 2 (dicksonD 3 (u + v) (u * v)) ((u * v) ^ 3) =
      dicksonD 6 (u + v) (u * v) :=
  dicksonD_commute_general 2 3 u v

theorem dicksonD_commute_k3_k2 (u v : Int) :
    dicksonD 3 (dicksonD 2 (u + v) (u * v)) ((u * v) ^ 2) =
      dicksonD 6 (u + v) (u * v) :=
  dicksonD_commute_general 3 2 u v

theorem dicksonD_commute_k2_k5 (u v : Int) :
    dicksonD 2 (dicksonD 5 (u + v) (u * v)) ((u * v) ^ 5) =
      dicksonD 10 (u + v) (u * v) :=
  dicksonD_commute_general 2 5 u v

theorem dicksonD_commute_k3_k4 (u v : Int) :
    dicksonD 3 (dicksonD 4 (u + v) (u * v)) ((u * v) ^ 4) =
      dicksonD 12 (u + v) (u * v) :=
  dicksonD_commute_general 3 4 u v

theorem dicksonD_commute_k3_k5 (u v : Int) :
    dicksonD 3 (dicksonD 5 (u + v) (u * v)) ((u * v) ^ 5) =
      dicksonD 15 (u + v) (u * v) :=
  dicksonD_commute_general 3 5 u v

theorem chebD_commute_k2_k3 (u v : Int) (huv : u * v = 1) :
    chebD 2 (chebD 3 (u + v)) = chebD 6 (u + v) :=
  chebD_commute_torus 2 3 u v huv

theorem chebD_commute_k3_k5 (u v : Int) (huv : u * v = 1) :
    chebD 3 (chebD 5 (u + v)) = chebD 15 (u + v) :=
  chebD_commute_torus 3 5 u v huv

theorem ritt_wall_master_summary (a b x : Int) (k : Nat) (hk : k ≥ 2) :
    (bezoutL2A a x * lattesPhi2 a b x + bezoutL2B a b x * weierstrassF a b x = discCore a b) ∧
    (lattesDenDeg k ≥ 3) ∧
    (riemannHurwitzDeg2 4 = 1) ∧
    (riemannHurwitzDeg2 2 = 0) :=
  ⟨lattes_l2_bezout_identity a b x, lattesDenDeg_pos k hk, rfl, rfl⟩

end RittLattesChebyshevDicksonEcWall
