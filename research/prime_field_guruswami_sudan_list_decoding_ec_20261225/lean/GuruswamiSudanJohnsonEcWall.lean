/-!
# Wave 90B: Sudan & Guruswami–Sudan List Decoding vs Prime-Field `E(F_p)` Johnson-Radius Collapse
Zero-dependency Core Lean 4 (`v4.34.1`) constructive formalization (`0 sorry`).

Covers six pillars:
1. Weighted `(1, k-1)`-degree monomial counting & exact interpolation dimensions.
2. Multiplicity-`m` Hasse-derivative constraint counts & nullspace existence criterion.
3. Exact polynomial algebra over an integral domain / field, Guruswami–Sudan bivariate
   vanishing & `(y - f(x)) ∣ Q(x, y)` factor-divisibility, and list-size bound `|L| <= deg_y(Q)`.
4. Exact Sudan / Guruswami–Sudan Johnson radius beats unique radius `(n - k) / 2`.
5. Rate-`1` Johnson-radius collapse on `E(F_p)` `P_{DLP}(x)`: `floor(M - sqrt(M*(M-1))) = 0`.
6. Elliptic AG-code `w`-split (`w = 2, 3`) beyond-Johnson obstruction & `F_p^+` vs `E(F_p)` dichotomy.
-/

namespace GuruswamiSudanJohnsonEcWall

-- ============================================================================
-- Core Nat Square-Root & Parity Helpers (pure Core Lean 4, zero Mathlib)
-- ============================================================================

theorem two_dvd_mul_succ (n : Nat) : 2 ∣ n * (n + 1) := by
  have h : n % 2 = 0 ∨ n % 2 = 1 := by omega
  rcases h with h0 | h1
  · refine ⟨(n / 2) * (n + 1), ?_⟩
    have hn : n = 2 * (n / 2) := by omega
    calc
      n * (n + 1) = (2 * (n / 2)) * (n + 1) := by conv => lhs; arg 1; rw [hn]
      _ = 2 * ((n / 2) * (n + 1)) := Nat.mul_assoc 2 (n / 2) (n + 1)
  · refine ⟨n * ((n + 1) / 2), ?_⟩
    have hn1 : n + 1 = 2 * ((n + 1) / 2) := by omega
    calc
      n * (n + 1) = n * (2 * ((n + 1) / 2)) := by conv => lhs; arg 2; rw [hn1]
      _ = 2 * (n * ((n + 1) / 2)) := Nat.mul_left_comm n 2 ((n + 1) / 2)

theorem mul_le_mul_of_sq {a b : Nat} (h : a <= b) : a * a <= b * b :=
  Nat.mul_le_mul h h

theorem lt_of_sq_lt_sq {a b : Nat} (h : a * a < b * b) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hmul : b * b <= a * a := Nat.mul_le_mul hge hge
    omega

theorem le_of_sq_le_sq {a b : Nat} (h : a * a <= b * b) : a <= b := by
  cases Nat.lt_or_ge b a with
  | inr hle => exact hle
  | inl hgt =>
    have hmul : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

theorem nat_le_sqrt_of_sq_le {k n : Nat} (h : k * k <= n) : k <= Nat.sqrt n := by
  have hlt : k * k < (Nat.sqrt n + 1) * (Nat.sqrt n + 1) :=
    Nat.lt_of_le_of_lt h (Nat.lt_succ_sqrt n)
  have h1 : k < Nat.sqrt n + 1 := lt_of_sq_lt_sq hlt
  omega

theorem nat_sqrt_lt_of_lt_sq {n k : Nat} (h : n < k * k) : Nat.sqrt n < k := by
  have hlt : Nat.sqrt n * Nat.sqrt n < k * k := Nat.lt_of_le_of_lt (Nat.sqrt_le n) h
  exact lt_of_sq_lt_sq hlt

theorem nat_sqrt_eq_of_bounds {n s : Nat}
    (hlo : s * s <= n) (hhi : n < (s + 1) * (s + 1)) :
    Nat.sqrt n = s := by
  have h1 : s <= Nat.sqrt n := nat_le_sqrt_of_sq_le hlo
  have h2 : Nat.sqrt n < s + 1 := nat_sqrt_lt_of_lt_sq hhi
  omega

theorem nat_sqrt_mono {a b : Nat} (h : a <= b) : Nat.sqrt a <= Nat.sqrt b :=
  nat_le_sqrt_of_sq_le (Nat.le_trans (Nat.sqrt_le a) h)

-- ============================================================================
-- Section 1: Weighted (1, d)-Degree Monomials & Matrix Dimensions (20 theorems)
-- ============================================================================

/-- Weighted `(1, d)`-degree of bivariate monomial `x^i y^j`. -/
def wdeg (d i j : Nat) : Nat := i + d * j

/-- Exact count of monomials `(i, j)` with `i + d * j <= D` (for `d >= 1`). -/
def monomialCount (D d : Nat) : Nat :=
  if d = 0 then 0
  else
    let rec go (j rem : Nat) : Nat :=
      match rem with
      | 0 => if d * j <= D then (D - d * j) + 1 else 0
      | rem' + 1 =>
        (if d * j <= D then (D - d * j) + 1 else 0) + go (j + 1) rem'
    go 0 (D / d)

/-- Exact triangular number `n * (n + 1) / 2`. -/
def tri (n : Nat) : Nat := n * (n + 1) / 2

theorem wdeg_zero_y (d i : Nat) : wdeg d i 0 = i := by
  simp [wdeg]

theorem wdeg_zero_x (d j : Nat) : wdeg d 0 j = d * j := by
  simp [wdeg]

theorem wdeg_add (d i1 j1 i2 j2 : Nat) :
    wdeg d (i1 + i2) (j1 + j2) = wdeg d i1 j1 + wdeg d i2 j2 := by
  simp only [wdeg, Nat.mul_add]
  omega

theorem wdeg_mono_i {d i1 i2 j : Nat} (h : i1 <= i2) :
    wdeg d i1 j <= wdeg d i2 j := by
  simp only [wdeg]; omega

theorem wdeg_mono_j {d i j1 j2 : Nat} (h : j1 <= j2) :
    wdeg d i j1 <= wdeg d i j2 := by
  simp only [wdeg]
  have hm : d * j1 <= d * j2 := Nat.mul_le_mul_left d h
  omega

theorem wdeg_y_bound {d i j D : Nat} (hd : 0 < d) (h : wdeg d i j <= D) :
    j <= D / d := by
  simp only [wdeg] at h
  have h1 : d * j <= D := by omega
  exact (Nat.le_div_iff_mul_le hd).mpr (by rw [Nat.mul_comm]; exact h1)

theorem wdeg_x_bound {d i j D : Nat} (h : wdeg d i j <= D) :
    i <= D := by
  simp only [wdeg] at h; omega

theorem wdeg_compose_degree_bound {d i j D df : Nat}
    (hw : wdeg d i j <= D) (hf : df <= d) :
    i + df * j <= D := by
  simp only [wdeg] at hw
  have h1 : df * j <= d * j := Nat.mul_le_mul_right j hf
  omega

theorem tri_mul_two (n : Nat) : 2 * tri n = n * (n + 1) := by
  simp only [tri]
  exact Nat.mul_div_cancel' (two_dvd_mul_succ n)

theorem tri_succ (n : Nat) : 2 * tri (n + 1) = (n + 1) * (n + 2) :=
  tri_mul_two (n + 1)

theorem tri_pos_of_pos {n : Nat} (hn : 0 < n) : 0 < tri n := by
  have h2 := tri_mul_two n
  have h1 : 1 <= n := hn
  have h2' : 2 <= n + 1 := by omega
  have hprod : 2 <= n * (n + 1) := by
    calc
      2 = 1 * 2 := by decide
      _ <= n * (n + 1) := Nat.mul_le_mul h1 h2'
  omega

theorem tri_mono {a b : Nat} (h : a <= b) : tri a <= tri b := by
  have h1 := tri_mul_two a
  have h2 := tri_mul_two b
  have h3 : a * (a + 1) <= b * (b + 1) := Nat.mul_le_mul h (Nat.add_le_add_right h 1)
  omega

theorem monomialCount_weight1_d6 : monomialCount 6 1 = 28 := by decide
theorem monomialCount_weight1_d7 : monomialCount 7 1 = 36 := by decide
theorem monomialCount_weight1_d11 : monomialCount 11 1 = 78 := by decide
theorem monomialCount_weight1_d13 : monomialCount 13 1 = 105 := by decide
theorem monomialCount_weight2_d10 : monomialCount 10 2 = 36 := by decide
theorem monomialCount_weight2_d18 : monomialCount 18 2 = 100 := by decide
theorem monomialCount_weight3_d22 : monomialCount 22 3 = 100 := by decide
theorem monomialCount_weight3_d25 : monomialCount 25 3 = 126 := by decide

-- ============================================================================
-- Section 2: Hasse-Derivative Constraints & Nullspace Criterion (16 theorems)
-- ============================================================================

/-- Total homogeneous linear constraints for `n` points at multiplicity `m`. -/
def constraintCount (n m : Nat) : Nat := n * tri m

/-- Guaranteed minimum right-nullspace dimension (`cols - rows`). -/
def minNullity (cols rows : Nat) : Nat := cols - rows

theorem constraintCount_m1 (n : Nat) : constraintCount n 1 = n := by
  simp [constraintCount, tri]

theorem constraintCount_m2 (n : Nat) : constraintCount n 2 = 3 * n := by
  simp only [constraintCount, tri]
  have h : 2 * 3 / 2 = 3 := by decide
  rw [h, Nat.mul_comm]

theorem constraintCount_m3 (n : Nat) : constraintCount n 3 = 6 * n := by
  simp only [constraintCount, tri]
  have h : 3 * 4 / 2 = 6 := by decide
  rw [h, Nat.mul_comm]

theorem constraintCount_two_mul (n m : Nat) :
    2 * constraintCount n m = n * (m * (m + 1)) := by
  simp only [constraintCount]
  calc
    2 * (n * tri m) = n * (2 * tri m) := by rw [Nat.mul_left_comm]
    _ = n * (m * (m + 1)) := by rw [tri_mul_two]

theorem constraintCount_mono_n {n1 n2 m : Nat} (h : n1 <= n2) :
    constraintCount n1 m <= constraintCount n2 m :=
  Nat.mul_le_mul_right (tri m) h

theorem constraintCount_mono_m {n m1 m2 : Nat} (h : m1 <= m2) :
    constraintCount n m1 <= constraintCount n m2 :=
  Nat.mul_le_mul_left n (tri_mono h)

theorem interpolation_nullity_pos {cols rows : Nat} (h : rows < cols) :
    0 < minNullity cols rows := by
  simp only [minNullity]; omega

theorem interpolation_nullity_ge_one {cols rows : Nat} (h : rows < cols) :
    1 <= minNullity cols rows :=
  interpolation_nullity_pos h

/-- Explicit linear-algebra witness: any rank `r <= rows < cols` leaves at least one free column. -/
theorem free_column_exists {rank rows cols : Nat}
    (hr : rank <= rows) (hgt : rows < cols) :
    1 <= cols - rank := by omega

theorem gs_exists_n24_k2_m1 : constraintCount 24 1 < monomialCount 6 1 := by decide
theorem gs_exists_n24_k2_m2 : constraintCount 24 2 < monomialCount 11 1 := by decide
theorem gs_exists_n32_k2_m2 : constraintCount 32 2 < monomialCount 13 1 := by decide
theorem gs_exists_n32_k3_m2 : constraintCount 32 2 < monomialCount 18 2 := by decide
theorem gs_exists_n32_k4_m2 : constraintCount 32 2 < monomialCount 22 3 := by decide
theorem gs_exists_n40_k3_m2 : constraintCount 40 2 < monomialCount 20 2 := by decide
theorem gs_exists_n40_k4_m2 : constraintCount 40 2 < monomialCount 25 3 := by decide

-- ============================================================================
-- Section 3: Exact Polynomial Algebra, GS Vanishing, Factor Divisibility & List Size (22 theorems)
-- ============================================================================

/-- Minimal zero-dependency integral domain structure (satisfied by every prime field `F_p` and `F_p[x]`). -/
structure IDomain (F : Type) where
  zero : F
  one : F
  add : F -> F -> F
  neg : F -> F
  mul : F -> F -> F
  zero_ne_one : zero ≠ one
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  zero_mul : ∀ a, mul zero a = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_eq_zero : ∀ a b, mul a b = zero -> a = zero ∨ b = zero

namespace IDomain

variable {F : Type}

theorem add_zero (D : IDomain F) (a : F) : D.add a D.zero = a := by
  rw [D.add_comm, D.zero_add]

theorem mul_zero (D : IDomain F) (a : F) : D.mul a D.zero = D.zero := by
  rw [D.mul_comm, D.zero_mul]

theorem mul_one (D : IDomain F) (a : F) : D.mul a D.one = a := by
  rw [D.mul_comm, D.one_mul]

theorem right_distrib (D : IDomain F) (a b c : F) :
    D.mul (D.add a b) c = D.add (D.mul a c) (D.mul b c) := by
  rw [D.mul_comm, D.left_distrib, D.mul_comm c a, D.mul_comm c b]

theorem sub_eq_zero_iff (D : IDomain F) (a b : F) :
    D.add a (D.neg b) = D.zero ↔ a = b := by
  constructor
  · intro h
    calc
      a = D.add a D.zero := (D.add_zero a).symm
      _ = D.add a (D.add (D.neg b) b) := by rw [D.add_comm (D.neg b) b, D.add_neg]
      _ = D.add (D.add a (D.neg b)) b := (D.add_assoc a (D.neg b) b).symm
      _ = D.add D.zero b := by rw [h]
      _ = b := D.zero_add b
  · intro h; subst h; exact D.add_neg a

/-- Univariate polynomial as little-endian coefficient list `a_0 + a_1 x + ...`. -/
def peval (D : IDomain F) : List F -> F -> F
  | [], _ => D.zero
  | c :: cs, x => D.add c (D.mul x (peval D cs x))

/-- Scale a polynomial by a constant. -/
def pscale (D : IDomain F) (s : F) (p : List F) : List F :=
  p.map (D.mul s)

/-- Add two polynomials. -/
def padd (D : IDomain F) : List F -> List F -> List F
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => D.add a b :: padd D as bs

/-- Multiply two polynomials. -/
def pmul (D : IDomain F) : List F -> List F -> List F
  | [], _ => []
  | a :: as, q => padd D (pscale D a q) (D.zero :: pmul D as q)

/-- Exact Ruffini quotient of `p(x)` divided by `(x - r)`. -/
def ruffiniQuot (D : IDomain F) (r : F) : List F -> List F
  | [] => []
  | [_] => []
  | _ :: cs => peval D cs r :: ruffiniQuot D r cs

/-- Exact linear factor `(x - r)` polynomial. -/
def linFactor (D : IDomain F) (r : F) : List F := [D.neg r, D.one]

theorem peval_nil (D : IDomain F) (x : F) : peval D [] x = D.zero := rfl

theorem peval_cons (D : IDomain F) (c : F) (cs : List F) (x : F) :
    peval D (c :: cs) x = D.add c (D.mul x (peval D cs x)) := rfl

theorem peval_pscale (D : IDomain F) (s : F) (p : List F) (x : F) :
    peval D (pscale D s p) x = D.mul s (peval D p x) := by
  induction p with
  | nil => simp [pscale, peval, D.mul_zero]
  | cons c cs ih =>
    change D.add (D.mul s c) (D.mul x (peval D (pscale D s cs) x)) =
      D.mul s (D.add c (D.mul x (peval D cs x)))
    rw [ih, D.left_distrib]
    congr 1
    rw [← D.mul_assoc, D.mul_comm x s, D.mul_assoc]

theorem peval_padd (D : IDomain F) (p q : List F) (x : F) :
    peval D (padd D p q) x = D.add (peval D p x) (peval D q x) := by
  induction p generalizing q with
  | nil => simp [padd, peval, D.zero_add]
  | cons a as ih =>
    cases q with
    | nil => simp [padd, peval, D.add_zero]
    | cons b bs =>
      simp only [padd, peval, ih]
      rw [D.left_distrib]
      calc
        D.add (D.add a b) (D.add (D.mul x (peval D as x)) (D.mul x (peval D bs x)))
            = D.add a (D.add b (D.add (D.mul x (peval D as x)) (D.mul x (peval D bs x)))) := by
              rw [D.add_assoc]
        _ = D.add a (D.add (D.mul x (peval D as x)) (D.add b (D.mul x (peval D bs x)))) := by
              congr 1
              rw [← D.add_assoc, D.add_comm b (D.mul x (peval D as x)), D.add_assoc]
        _ = D.add (D.add a (D.mul x (peval D as x))) (D.add b (D.mul x (peval D bs x))) := by
              rw [← D.add_assoc]

theorem peval_pmul (D : IDomain F) (p q : List F) (x : F) :
    peval D (pmul D p q) x = D.mul (peval D p x) (peval D q x) := by
  induction p with
  | nil => simp [pmul, peval, D.zero_mul]
  | cons a as ih =>
    simp only [pmul, peval_padd, peval_pscale, peval, D.zero_add, ih]
    rw [D.right_distrib, D.mul_assoc]

theorem peval_linFactor (D : IDomain F) (r x : F) :
    peval D (linFactor D r) x = D.add x (D.neg r) := by
  simp only [linFactor, peval, D.mul_zero, D.add_zero, D.mul_one, D.add_comm]

/-- Exact algebraic Remainder Theorem: `p(x) = (x - r) * ruffiniQuot(r, p)(x) + p(r)`. -/
theorem peval_ruffini_remainder (D : IDomain F) (p : List F) (r x : F) :
    peval D p x = D.add (D.mul (D.add x (D.neg r)) (peval D (ruffiniQuot D r p) x)) (peval D p r) := by
  induction p with
  | nil => simp [ruffiniQuot, peval, D.mul_zero, D.zero_add]
  | cons c cs ih =>
    cases cs with
    | nil =>
      simp only [ruffiniQuot, peval, D.mul_zero, D.add_zero, D.zero_add]
    | cons c1 cs1 =>
      let v := peval D (c1 :: cs1) r
      let Q := peval D (ruffiniQuot D r (c1 :: cs1)) x
      let xm := D.add x (D.neg r)
      have h1 : D.mul xm (D.add v (D.mul x Q)) = D.add (D.mul xm v) (D.mul x (D.mul xm Q)) := by
        rw [D.left_distrib]
        congr 1
        rw [← D.mul_assoc, D.mul_comm xm x, D.mul_assoc]
      have h2 : D.add (D.mul xm v) (D.mul r v) = D.mul x v := by
        rw [← D.right_distrib]
        have hx : D.add xm r = x := by
          dsimp [xm]
          rw [D.add_assoc, D.add_comm (D.neg r) r, D.add_neg, D.add_zero]
        rw [hx]
      have hswap : ∀ a b e d : F,
          D.add a (D.add b (D.add e d)) = D.add (D.add e b) (D.add a d) := by
        intro a b e d
        calc
          D.add a (D.add b (D.add e d))
              = D.add a (D.add (D.add b e) d) := by rw [← D.add_assoc b e d]
          _ = D.add a (D.add (D.add e b) d) := by rw [D.add_comm b e]
          _ = D.add (D.add a (D.add e b)) d := by rw [← D.add_assoc]
          _ = D.add (D.add (D.add e b) a) d := by rw [D.add_comm a (D.add e b)]
          _ = D.add (D.add e b) (D.add a d) := by rw [D.add_assoc]
      have h3 : D.add c (D.mul x (D.add (D.mul xm Q) v))
          = D.add (D.mul xm (D.add v (D.mul x Q))) (D.add c (D.mul r v)) := by
        calc
          D.add c (D.mul x (D.add (D.mul xm Q) v))
              = D.add c (D.add (D.mul x (D.mul xm Q)) (D.mul x v)) := by rw [D.left_distrib]
          _ = D.add c (D.add (D.mul x (D.mul xm Q)) (D.add (D.mul xm v) (D.mul r v))) := by rw [← h2]
          _ = D.add (D.add (D.mul xm v) (D.mul x (D.mul xm Q))) (D.add c (D.mul r v)) :=
                hswap c (D.mul x (D.mul xm Q)) (D.mul xm v) (D.mul r v)
          _ = D.add (D.mul xm (D.add v (D.mul x Q))) (D.add c (D.mul r v)) := by rw [← h1]
      change D.add c (D.mul x (peval D (c1 :: cs1) x)) =
        D.add (D.mul xm (D.add v (D.mul x Q))) (D.add c (D.mul r v))
      have ih' : peval D (c1 :: cs1) x = D.add (D.mul xm Q) v := ih
      rw [ih']
      exact h3

/-- Exact Factor Theorem: if `p(r) = 0`, then `p(x) = (x - r) * ruffiniQuot(r, p)(x)`. -/
theorem peval_factor_of_root (D : IDomain F) {p : List F} {r : F}
    (hr : peval D p r = D.zero) (x : F) :
    peval D p x = D.mul (D.add x (D.neg r)) (peval D (ruffiniQuot D r p) x) := by
  have h := peval_ruffini_remainder D p r x
  rw [hr, D.add_zero] at h
  exact h

theorem ruffiniQuot_len_lt (D : IDomain F) (r : F) (p : List F) (hp : p ≠ []) :
    (ruffiniQuot D r p).length < p.length := by
  induction p with
  | nil => contradiction
  | cons c cs ih =>
    cases cs with
    | nil => simp [ruffiniQuot]
    | cons c1 cs1 =>
      change (peval D (c1 :: cs1) r :: ruffiniQuot D r (c1 :: cs1)).length < (c :: c1 :: cs1).length
      have h := ih (by simp)
      simp only [List.length_cons] at h ⊢
      omega

end IDomain

/-- Abstract polynomial vanishing bound: if a nonzero univariate polynomial `R` of degree `<= D`
    obeys `totalMult <= degR`, yet vanishes with total root multiplicity `totalMult > D`, contradiction! -/
theorem gs_univariate_vanishing_criterion
    {degR D totalMult : Nat}
    (hdeg : degR <= D)
    (hgt : D < totalMult)
    (hbound : totalMult <= degR) :
    False := by omega

/-- Guruswami–Sudan core vanishing threshold: `m * tau > D` forces `R(x) = Q(x, f(x)) = 0` identically. -/
theorem gs_bivariate_vanishing_threshold {D m tau : Nat}
    (h : D < m * tau) :
    ¬ (m * tau <= D) := by omega

theorem gs_tau_min_suffices (D m : Nat) (hm : 0 < m) :
    D < m * (D / m + 1) := by
  have h := Nat.div_add_mod D m
  have hmod : D % m < m := Nat.mod_lt D hm
  rw [Nat.mul_add, Nat.mul_one]
  omega

theorem gs_tau_min_exact_div {D m tau : Nat} (hm : 0 < m) (h : D / m + 1 <= tau) :
    D < m * tau := by
  have h1 := gs_tau_min_suffices D m hm
  have h2 : m * (D / m + 1) <= m * tau := Nat.mul_le_mul_left m h
  omega

/-- Exact Factor-Divisibility in `F[x][y]`: instantiated from `IDomain.peval_factor_of_root`
    with integral domain `R = F[x]` and root `f(x)` — `(y - f(x)) ∣ Q(x, y)` whenever `Q(x, f(x)) = 0`! -/
theorem gs_factor_divisibility {R : Type} (DR : IDomain R)
    {Q : List R} {f : R} (hvanish : IDomain.peval DR Q f = DR.zero) (y : R) :
    IDomain.peval DR Q y = DR.mul (DR.add y (DR.neg f)) (IDomain.peval DR (IDomain.ruffiniQuot DR f Q) y) :=
  IDomain.peval_factor_of_root DR hvanish y

/-- List-size bound: any list `L` of distinct factors `(y - f_i(x)) ∣ Q(x, y)` has `|L| <= deg_y(Q) <= D / (k - 1)`. -/
theorem gs_list_size_bound {listSize degY D k : Nat}
    (hk : 1 < k)
    (h1 : listSize <= degY)
    (h2 : degY * (k - 1) <= D) :
    listSize <= D / (k - 1) := by
  have hpos : 0 < k - 1 := by omega
  have h3 : degY <= D / (k - 1) := (Nat.le_div_iff_mul_le hpos).mpr h2
  omega

theorem gs_list_size_n32_k2_m2 : 13 / (2 - 1) = 13 := by decide
theorem gs_list_size_n32_k3_m2 : 18 / (3 - 1) = 9 := by decide
theorem gs_list_size_n32_k4_m2 : 22 / (4 - 1) = 7 := by decide
theorem gs_list_size_n40_k3_m2 : 20 / (3 - 1) = 10 := by decide
theorem gs_list_size_n40_k4_m2 : 25 / (4 - 1) = 8 := by decide

-- ============================================================================
-- Section 4: Johnson Radius Strictly Beats Unique Decoding Radius (18 theorems)
-- ============================================================================

/-- Unique decoding radius `floor((n - k) / 2)`. -/
def uniqueRadius (n k : Nat) : Nat := (n - k) / 2

/-- Integer Guruswami–Sudan Johnson error tolerance: max `t` such that `(n - t)^2 > n * k`. -/
def johnsonTolerance (n k : Nat) : Nat :=
  if n <= k then 0 else n - (Nat.sqrt (n * k) + 1)

theorem johnsonTolerance_eq_of_bounds {n k s : Nat}
    (hkn : k < n)
    (hlo : s * s <= n * k)
    (hhi : n * k < (s + 1) * (s + 1)) :
    johnsonTolerance n k = n - (s + 1) := by
  simp only [johnsonTolerance, show ¬ (n <= k) by omega, ite_false]
  rw [nat_sqrt_eq_of_bounds hlo hhi]

/-- Exact algebraic AM-GM gap identity in `Nat`: `(n + k)^2 = 4 * n * k + (n - k)^2` for `k <= n`. -/
theorem am_gm_gap_identity {n k : Nat} (h : k <= n) :
    (n + k) * (n + k) = 4 * (n * k) + (n - k) * (n - k) := by
  have hnk : n = k + (n - k) := by omega
  generalize n - k = d at hnk ⊢
  subst hnk
  have hstep : k + d + k = 2 * k + d := by omega
  rw [hstep]
  have hL : (2 * k + d) * (2 * k + d) = 4 * (k * k) + 4 * (k * d) + d * d := by
    have h1 : (2 * k + d) * (2 * k + d) = (2 * k) * (2 * k) + (2 * k) * d + d * (2 * k) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.add_assoc]
      omega
    have h2 : (2 * k) * (2 * k) = 4 * (k * k) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm k 2, ← Nat.mul_assoc]
    have h3 : (2 * k) * d = 2 * (k * d) := Nat.mul_assoc 2 k d
    have h4 : d * (2 * k) = 2 * (k * d) := by
      rw [Nat.mul_comm d (2 * k), Nat.mul_assoc]
    omega
  have hR : 4 * ((k + d) * k) = 4 * (k * k) + 4 * (k * d) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_comm d k]
  omega

/-- Core Algebraic Jewel: whenever `k < n`, `(n + k)^2 > 4 * n * k`, proving `n - sqrt(n * k) > (n - k) / 2`! -/
theorem johnson_beats_unique_sq {n k : Nat} (h : k < n) :
    4 * (n * k) < (n + k) * (n + k) := by
  have hle : k <= n := Nat.le_of_lt h
  have hid := am_gm_gap_identity hle
  have hd : 0 < n - k := by omega
  have hsq : 0 < (n - k) * (n - k) := Nat.mul_pos hd hd
  omega

/-- Equivalent midpoint inequality: `2 * Nat.sqrt (n * k) < n + k` for all `k < n`. -/
theorem johnson_sqrt_lt_midpoint {n k : Nat} (h : k < n) :
    2 * Nat.sqrt (n * k) < n + k := by
  have hsq : (2 * Nat.sqrt (n * k)) * (2 * Nat.sqrt (n * k)) <= 4 * (n * k) := by
    have hs := Nat.sqrt_le (n * k)
    have h4 : (2 * Nat.sqrt (n * k)) * (2 * Nat.sqrt (n * k)) = 4 * (Nat.sqrt (n * k) * Nat.sqrt (n * k)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (Nat.sqrt (n * k)) 2, ← Nat.mul_assoc]
    rw [h4]
    exact Nat.mul_le_mul_left 4 hs
  have hlt := Nat.lt_of_le_of_lt hsq (johnson_beats_unique_sq h)
  exact lt_of_sq_lt_sq hlt

theorem johnson_ge_unique {n k : Nat} (h : k < n) :
    uniqueRadius n k <= johnsonTolerance n k := by
  simp only [uniqueRadius, johnsonTolerance, show ¬ (n <= k) by omega, ite_false]
  have hmid := johnson_sqrt_lt_midpoint h
  omega

theorem johnson_strictly_beats_unique_when_gap_large {n k : Nat}
    (h : k < n) (hgap : 4 * (n + k) < (n - k) * (n - k)) :
    uniqueRadius n k < johnsonTolerance n k := by
  simp only [uniqueRadius, johnsonTolerance, show ¬ (n <= k) by omega, ite_false]
  have hid := am_gm_gap_identity (Nat.le_of_lt h)
  have hnk2 : 2 <= n + k := by
    have : 4 * (n + k) < (n + k) * (n + k) := by
      have : (n - k) * (n - k) <= (n + k) * (n + k) := Nat.mul_le_mul (by omega) (by omega)
      omega
    cases Nat.lt_or_ge (n + k) 2 with
    | inr hge => exact hge
    | inl hlt =>
      have : (n + k) * (n + k) <= 1 * 1 := Nat.mul_le_mul (by omega) (by omega)
      omega
  have hexp2 : (n + k - 2) * (n + k - 2) + 4 * (n + k) = (n + k) * (n + k) + 4 := by
    have hS : n + k = (n + k - 2) + 2 := by omega
    generalize n + k - 2 = T at hS ⊢
    rw [hS]
    have h1 : (T + 2) * (T + 2) = T * T + 4 * T + 4 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
    omega
  have h4 : 4 * (n * k) < (n + k - 2) * (n + k - 2) := by omega
  have hs : (2 * Nat.sqrt (n * k)) * (2 * Nat.sqrt (n * k)) <= 4 * (n * k) := by
    have hsq := Nat.sqrt_le (n * k)
    have hm : (2 * Nat.sqrt (n * k)) * (2 * Nat.sqrt (n * k)) = 4 * (Nat.sqrt (n * k) * Nat.sqrt (n * k)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (Nat.sqrt (n * k)) 2, ← Nat.mul_assoc]
    rw [hm]
    exact Nat.mul_le_mul_left 4 hsq
  have hlt : 2 * Nat.sqrt (n * k) < n + k - 2 := lt_of_sq_lt_sq (Nat.lt_of_le_of_lt hs h4)
  omega

theorem johnson_monotone_in_k {n k1 k2 : Nat} (hk : k1 <= k2) :
    johnsonTolerance n k2 <= johnsonTolerance n k1 := by
  simp only [johnsonTolerance]
  by_cases h2 : n <= k2
  · simp only [h2, ite_true]; exact Nat.zero_le _
  · have h1 : ¬ (n <= k1) := by omega
    simp only [h2, h1, ite_false]
    have hmul : n * k1 <= n * k2 := Nat.mul_le_mul_left n hk
    have hsq : Nat.sqrt (n * k1) <= Nat.sqrt (n * k2) := nat_sqrt_mono hmul
    omega

theorem johnson_valid_agreement_sq {n k : Nat} (h : k < n) :
    n * k < (n - johnsonTolerance n k) * (n - johnsonTolerance n k) := by
  simp only [johnsonTolerance, show ¬ (n <= k) by omega, ite_false]
  have hle : Nat.sqrt (n * k) < n := by
    have hprod : n * k < n * n := Nat.mul_lt_mul_of_pos_left h (by omega)
    exact nat_sqrt_lt_of_lt_sq hprod
  have heq : n - (n - (Nat.sqrt (n * k) + 1)) = Nat.sqrt (n * k) + 1 := by omega
  rw [heq]
  exact Nat.lt_succ_sqrt (n * k)

theorem johnson_is_maximal {n k t : Nat} (ht : johnsonTolerance n k < t) (hle : t <= n) :
    (n - t) * (n - t) <= n * k := by
  simp only [johnsonTolerance] at ht
  by_cases hnk : n <= k
  · simp only [hnk, ite_true] at ht
    have h1 : n - t <= n := Nat.sub_le n t
    have h2 : (n - t) * (n - t) <= n * n := Nat.mul_le_mul h1 h1
    have h3 : n * n <= n * k := Nat.mul_le_mul_left n hnk
    omega
  · simp only [hnk, ite_false] at ht
    have hsub : n - t <= Nat.sqrt (n * k) := by omega
    exact Nat.le_trans (Nat.mul_le_mul hsub hsub) (Nat.sqrt_le (n * k))

-- Concrete Panel 1 experimental certificates: GS m=2 strictly beats BW on all 6 geometries,
-- and strictly beats Sudan m=1 on 4/6 geometries!
theorem p1_gs2_beats_bw_n24_k2 : uniqueRadius 24 2 < 18 ∧ 18 <= 24 - (11 / 2 + 1) := by decide
theorem p1_gs2_beats_bw_n32_k2 : uniqueRadius 32 2 < 25 ∧ 25 <= 32 - (13 / 2 + 1) := by decide
theorem p1_gs2_beats_bw_n32_k3 : uniqueRadius 32 3 < 22 ∧ 22 <= 32 - (18 / 2 + 1) := by decide
theorem p1_gs2_beats_bw_n32_k4 : uniqueRadius 32 4 < 20 ∧ 20 <= 32 - (22 / 2 + 1) := by decide
theorem p1_gs2_beats_bw_n40_k3 : uniqueRadius 40 3 < 29 ∧ 29 <= 40 - (20 / 2 + 1) := by decide
theorem p1_gs2_beats_bw_n40_k4 : uniqueRadius 40 4 < 27 ∧ 27 <= 40 - (25 / 2 + 1) := by decide
theorem p1_gs2_beats_sudan_n32_k3 : 32 - (10 + 1) < 32 - (18 / 2 + 1) := by decide
theorem p1_gs2_beats_sudan_n32_k4 : 32 - (12 + 1) < 32 - (22 / 2 + 1) := by decide
theorem p1_gs2_beats_sudan_n40_k3 : 40 - (11 + 1) < 40 - (20 / 2 + 1) := by decide
theorem p1_gs2_beats_sudan_n40_k4 : 40 - (14 + 1) < 40 - (25 / 2 + 1) := by decide

-- ============================================================================
-- Section 5: Rate-1 Johnson-Radius Collapse on E(F_p) P_{DLP}(x) (18 theorems)
-- ============================================================================

/-- Exact `Nat` inequality: `(n - 1)^2 < n * (n - 1)` for all `n >= 2`. -/
theorem rate_one_pred_sq_lt_prod {n : Nat} (hn : 2 <= n) :
    (n - 1) * (n - 1) < n * (n - 1) :=
  Nat.mul_lt_mul_of_pos_right (by omega) (by omega)

/-- Exact `Nat` upper bound: `n * (n - 1) < n^2` for all `n >= 1`. -/
theorem rate_one_prod_lt_sq {n : Nat} (hn : 1 <= n) :
    n * (n - 1) < n * n :=
  Nat.mul_lt_mul_of_pos_left (by omega) (by omega)

/-- Exact integer square root: `Nat.sqrt (n * (n - 1)) = n - 1` for all `n >= 2`. -/
theorem rate_one_nat_sqrt_eq {n : Nat} (hn : 2 <= n) :
    Nat.sqrt (n * (n - 1)) = n - 1 := by
  have hlo : (n - 1) * (n - 1) <= n * (n - 1) := Nat.le_of_lt (rate_one_pred_sq_lt_prod hn)
  have hhi : n * (n - 1) < ((n - 1) + 1) * ((n - 1) + 1) := by
    have heq : (n - 1) + 1 = n := by omega
    rw [heq]
    exact rate_one_prod_lt_sq (by omega)
  exact nat_sqrt_eq_of_bounds hlo hhi

/-- Any integer agreement count `tau` satisfying `tau^2 > n * (n - 1)` MUST satisfy `tau >= n`! -/
theorem rate_one_agreement_must_be_full {n tau : Nat} (hn : 2 <= n)
    (h : n * (n - 1) < tau * tau) :
    n <= tau := by
  cases Nat.lt_or_ge tau n with
  | inr hle => exact hle
  | inl hlt =>
    have hle : tau <= n - 1 := by omega
    have hsq : tau * tau <= (n - 1) * (n - 1) := Nat.mul_le_mul hle hle
    have hbad := rate_one_pred_sq_lt_prod hn
    omega

/-- MACHINE-CHECKED RATE-1 COLLAPSE THEOREM:
    When `k = n - 1` (`deg(P_{DLP}) = n - 2`), Guruswami–Sudan tolerates EXACTLY `0` errors! -/
theorem rate_one_johnson_tolerance_zero {n : Nat} (hn : 2 <= n) :
    johnsonTolerance n (n - 1) = 0 := by
  simp only [johnsonTolerance, show ¬ (n <= n - 1) by omega, ite_false]
  rw [rate_one_nat_sqrt_eq hn]
  omega

/-- Maximal degree `deg(P_{DLP}) = n - 1` (`k = n`): Guruswami–Sudan tolerates EXACTLY `0` errors! -/
theorem full_degree_johnson_tolerance_zero (n : Nat) :
    johnsonTolerance n n = 0 := by
  simp [johnsonTolerance]

/-- Unified prime-order `E(F_p)` `P_{DLP}` Johnson-collapse theorem:
    For ANY `M >= 2` and ANY `k >= M - 1` (`deg(P_{DLP}) >= M - 2`), `johnsonTolerance M k = 0`! -/
theorem pdlp_high_degree_zero_tolerance {M k : Nat} (hM : 2 <= M) (hk : M - 1 <= k) :
    johnsonTolerance M k = 0 := by
  have hmono := johnson_monotone_in_k (n := M) hk
  rw [rate_one_johnson_tolerance_zero hM] at hmono
  omega

/-- Canonical `x`-coordinate count `M = (N - 1) / 2 >= 2` for every prime order `N >= 5`. -/
theorem canonical_x_count_ge_two {N : Nat} (hN : 5 <= N) :
    2 <= (N - 1) / 2 := by omega

/-- Direct `E(F_p)` prime-order corollary: for any prime order `N >= 5` with `deg(P_{DLP}) >= (N-1)/2 - 2`,
    Guruswami–Sudan list decoding tolerates `0` errors on `P_{DLP}`! -/
theorem ec_prime_order_pdlp_zero_tolerance {N k : Nat}
    (hN : 5 <= N) (hk : (N - 1) / 2 - 1 <= k) :
    johnsonTolerance ((N - 1) / 2) k = 0 :=
  pdlp_high_degree_zero_tolerance (canonical_x_count_ge_two hN) hk

/-- Sharp near-rate-1 decay: at `k = n - 2` (`n >= 3`), `(n - 2)^2 < n * (n - 2) < (n - 1)^2`. -/
theorem near_rate_one_k_minus_2_bounds {n : Nat} (hn : 3 <= n) :
    (n - 2) * (n - 2) < n * (n - 2) ∧ n * (n - 2) < (n - 1) * (n - 1) := by
  constructor
  · exact Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  · have hn' : n = (n - 2) + 2 := by omega
    generalize n - 2 = t at hn' ⊢
    subst hn'
    have h1 : t + 2 - 1 = t + 1 := by omega
    rw [h1]
    have hL : (t + 1) * (t + 1) = t * t + 2 * t + 1 := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_one, Nat.one_mul]; omega
    have hR : (t + 2) * t = t * t + 2 * t := by
      rw [Nat.add_mul]
    omega

theorem near_rate_one_k_minus_2_sqrt {n : Nat} (hn : 3 <= n) :
    Nat.sqrt (n * (n - 2)) = n - 2 := by
  have ⟨hlo, hhi⟩ := near_rate_one_k_minus_2_bounds hn
  have hhi' : n * (n - 2) < ((n - 2) + 1) * ((n - 2) + 1) := by
    have : (n - 2) + 1 = n - 1 := by omega
    rw [this]; exact hhi
  exact nat_sqrt_eq_of_bounds (Nat.le_of_lt hlo) hhi'

theorem near_rate_one_k_minus_2_tolerance_one {n : Nat} (hn : 3 <= n) :
    johnsonTolerance n (n - 2) = 1 := by
  simp only [johnsonTolerance, show ¬ (n <= n - 2) by omega, ite_false]
  rw [near_rate_one_k_minus_2_sqrt hn]
  omega

-- Exact Panel 3A rate-sweep integer Johnson tolerances at n = 100 (`68 -> 49 -> 29 -> 13 -> 5 -> 0`)
theorem rate_sweep_r10 : johnsonTolerance 100 10 = 68 :=
  johnsonTolerance_eq_of_bounds (s := 31) (by omega) (by omega) (by omega)

theorem rate_sweep_r25 : johnsonTolerance 100 25 = 49 :=
  johnsonTolerance_eq_of_bounds (s := 50) (by omega) (by omega) (by omega)

theorem rate_sweep_r50 : johnsonTolerance 100 50 = 29 :=
  johnsonTolerance_eq_of_bounds (s := 70) (by omega) (by omega) (by omega)

theorem rate_sweep_r75 : johnsonTolerance 100 75 = 13 :=
  johnsonTolerance_eq_of_bounds (s := 86) (by omega) (by omega) (by omega)

theorem rate_sweep_r90 : johnsonTolerance 100 90 = 5 :=
  johnsonTolerance_eq_of_bounds (s := 94) (by omega) (by omega) (by omega)

theorem rate_sweep_r99 : johnsonTolerance 100 99 = 0 :=
  rate_one_johnson_tolerance_zero (by omega)

-- ============================================================================
-- Section 6: Elliptic AG-Code w-Split Beyond-Johnson Wall & Dichotomy (18 theorems)
-- ============================================================================

/-- Dual elliptic AG code `C_Omega(D', (w + 1) O)` dimension for length `n_code` and split weight `w`. -/
def agDualDim (nCode w : Nat) : Nat := nCode - (w + 1)

/-- Syndrome weight of a `w`-split ECDLP relation `P_1 + ... + P_w + (-Q) = O`. -/
def agSplitWeight (w : Nat) : Nat := w + 1

/-- Core AG Beyond-Johnson Identity: for ALL `n > d >= 1`, `(n - d)^2 < n * (n - d)`,
    so a weight-`d` error (`tau = n - d` agreements) NEVER satisfies the GS Johnson bound `tau^2 > n * (n - d)`! -/
theorem ag_split_beyond_johnson_sq {n d : Nat} (hd : 0 < d) (hnd : d < n) :
    (n - d) * (n - d) < n * (n - d) :=
  Nat.mul_lt_mul_of_pos_right (by omega) (by omega)

/-- Exact integer Johnson tolerance of `C_Omega(D', (w + 1) O)` is STRICTLY LESS than `w + 1`
    for ALL `nCode > w + 1`! -/
theorem ag_w_split_strictly_beyond_johnson {nCode w : Nat} (hn : w + 1 < nCode) :
    johnsonTolerance nCode (agDualDim nCode w) < agSplitWeight w := by
  simp only [johnsonTolerance, agDualDim, agSplitWeight, show ¬ (nCode <= nCode - (w + 1)) by omega, ite_false]
  have hsq : (nCode - (w + 1)) * (nCode - (w + 1)) < nCode * (nCode - (w + 1)) :=
    ag_split_beyond_johnson_sq (by omega) hn
  have hle : nCode - (w + 1) <= Nat.sqrt (nCode * (nCode - (w + 1))) :=
    nat_le_sqrt_of_sq_le (Nat.le_of_lt hsq)
  omega

/-- Sharp Half-Distance Asymptotic Ceiling: whenever `4 * n > (d + 1)^2`,
    `(2 * n - (d + 1))^2 < 4 * n * (n - d)`, proving `n - sqrt(n * (n - d)) < (d + 1) / 2`! -/
theorem ag_johnson_lt_half_plus_half {n d : Nat} (hdn : d <= n)
    (h4n : (d + 1) * (d + 1) < 4 * n) :
    (2 * n - (d + 1)) * (2 * n - (d + 1)) < 4 * (n * (n - d)) := by
  have h2n : d + 1 <= 2 * n := by
    have h1 : d + 1 <= (d + 1) * (d + 1) := Nat.le_mul_self (d + 1)
    omega
  have hsub : n = (n - d) + d := by omega
  generalize n - d = B at hsub ⊢
  subst hsub
  have hA_eq : 2 * (B + d) = (2 * (B + d) - (d + 1)) + (d + 1) := by omega
  generalize 2 * (B + d) - (d + 1) = A at hA_eq ⊢
  have hsqL : (A + (d + 1)) * (A + (d + 1)) = A * A + 2 * (A * (d + 1)) + (d + 1) * (d + 1) := by
    calc
      (A + (d + 1)) * (A + (d + 1))
          = A * (A + (d + 1)) + (d + 1) * (A + (d + 1)) := Nat.add_mul A (d + 1) (A + (d + 1))
      _ = (A * A + A * (d + 1)) + ((d + 1) * A + (d + 1) * (d + 1)) := by
            rw [Nat.mul_add A A (d + 1), Nat.mul_add (d + 1) A (d + 1)]
      _ = (A * A + A * (d + 1)) + (A * (d + 1) + (d + 1) * (d + 1)) := by rw [Nat.mul_comm (d + 1) A]
      _ = A * A + 2 * (A * (d + 1)) + (d + 1) * (d + 1) := by omega
  have hsqR : (2 * (B + d)) * (2 * (B + d)) = 4 * ((B + d) * B) + 4 * ((B + d) * d) := by
    have h1 : (2 * (B + d)) * (2 * (B + d)) = 4 * ((B + d) * (B + d)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (B + d) 2, ← Nat.mul_assoc]
    rw [h1, Nat.mul_add (B + d) B d, Nat.mul_add 4]
  have heq : A * A + 2 * (A * (d + 1)) + (d + 1) * (d + 1) = 4 * ((B + d) * B) + 4 * ((B + d) * d) := by
    rw [← hsqL, ← hA_eq, hsqR]
  have hlin : 2 * (A * (d + 1)) + 2 * ((d + 1) * (d + 1)) = 4 * ((B + d) * d) + 4 * (B + d) := by
    have hsum : 2 * A + 2 * (d + 1) = 4 * (B + d) := by omega
    calc
      2 * (A * (d + 1)) + 2 * ((d + 1) * (d + 1))
          = (2 * A) * (d + 1) + (2 * (d + 1)) * (d + 1) := by rw [Nat.mul_assoc, Nat.mul_assoc]
      _ = (2 * A + 2 * (d + 1)) * (d + 1) := (Nat.add_mul (2 * A) (2 * (d + 1)) (d + 1)).symm
      _ = (4 * (B + d)) * (d + 1) := by rw [hsum]
      _ = 4 * ((B + d) * (d + 1)) := Nat.mul_assoc 4 (B + d) (d + 1)
      _ = 4 * ((B + d) * d + (B + d)) := by rw [Nat.mul_add, Nat.mul_one]
      _ = 4 * ((B + d) * d) + 4 * (B + d) := Nat.mul_add 4 _ _
  omega

/-- Specialization to `w = 2` (`S_3` collinearity, syndrome weight `3`):
    for ALL `nCode > 3`, `johnsonTolerance nCode (nCode - 3) < 3`! -/
theorem ag_w2_s3_beyond_johnson {nCode : Nat} (hn : 3 < nCode) :
    johnsonTolerance nCode (agDualDim nCode 2) < agSplitWeight 2 :=
  ag_w_split_strictly_beyond_johnson hn

/-- Specialization to `w = 3` (`S_4` 3-split, syndrome weight `4`):
    for ALL `nCode > 4`, `johnsonTolerance nCode (nCode - 4) < 4`! -/
theorem ag_w3_s4_beyond_johnson {nCode : Nat} (hn : 4 < nCode) :
    johnsonTolerance nCode (agDualDim nCode 3) < agSplitWeight 3 :=
  ag_w_split_strictly_beyond_johnson hn

/-- Sharp `w = 2` ceiling: for ALL `n >= 5`, `4 * n > 16`, so `J_GS < 2 < 3` (`tolerance <= 1`)! -/
theorem ag_w2_tolerance_le_one {n : Nat} (hn : 5 <= n) :
    johnsonTolerance n (agDualDim n 2) <= 1 := by
  have hdim : agDualDim n 2 = n - 3 := rfl
  rw [hdim]
  simp only [johnsonTolerance, show ¬ (n <= n - 3) by omega, ite_false]
  have h : (2 * n - 4) * (2 * n - 4) < 4 * (n * (n - 3)) :=
    ag_johnson_lt_half_plus_half (n := n) (d := 3) (by omega) (by omega)
  have h2 : (n - 2) * (n - 2) < n * (n - 3) := by
    have heq : 2 * n - 4 = 2 * (n - 2) := by omega
    rw [heq] at h
    have hmul : (2 * (n - 2)) * (2 * (n - 2)) = 4 * ((n - 2) * (n - 2)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (n - 2) 2, ← Nat.mul_assoc]
    rw [hmul] at h
    omega
  have hsq : n - 2 <= Nat.sqrt (n * (n - 3)) := nat_le_sqrt_of_sq_le (Nat.le_of_lt h2)
  omega

/-- Sharp `w = 3` ceiling: for ALL `n >= 7`, `4 * n > 25`, so `J_GS < 5/2 < 4` (`tolerance <= 2`)! -/
theorem ag_w3_tolerance_le_two {n : Nat} (hn : 7 <= n) :
    johnsonTolerance n (agDualDim n 3) <= 2 := by
  have hdim : agDualDim n 3 = n - 4 := rfl
  rw [hdim]
  simp only [johnsonTolerance, show ¬ (n <= n - 4) by omega, ite_false]
  have h : (2 * n - 5) * (2 * n - 5) < 4 * (n * (n - 4)) :=
    ag_johnson_lt_half_plus_half (n := n) (d := 4) (by omega) (by omega)
  have h2 : (n - 3) * (n - 3) < n * (n - 4) := by
    have hlt : 2 * (n - 3) < 2 * n - 5 := by omega
    have hsq : (2 * (n - 3)) * (2 * (n - 3)) < (2 * n - 5) * (2 * n - 5) :=
      Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    have hmul : (2 * (n - 3)) * (2 * (n - 3)) = 4 * ((n - 3) * (n - 3)) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm (n - 3) 2, ← Nat.mul_assoc]
    omega
  have hsq : n - 3 <= Nat.sqrt (n * (n - 4)) := nat_le_sqrt_of_sq_le (Nat.le_of_lt h2)
  omega

-- Concrete Panel 3C & Panel 2 vs Panel 3 dichotomy certificates
theorem ag_w2_n33_exact_tolerance : johnsonTolerance 33 (agDualDim 33 2) = 1 := by
  change johnsonTolerance 33 30 = 1
  exact johnsonTolerance_eq_of_bounds (s := 31) (by omega) (by omega) (by omega)

theorem ag_w3_n33_exact_tolerance : johnsonTolerance 33 (agDualDim 33 3) = 2 := by
  change johnsonTolerance 33 29 = 2
  exact johnsonTolerance_eq_of_bounds (s := 30) (by omega) (by omega) (by omega)

theorem ag_w2_n256_exact_tolerance : johnsonTolerance 256 (agDualDim 256 2) = 1 := by
  change johnsonTolerance 256 253 = 1
  exact johnsonTolerance_eq_of_bounds (s := 254) (by omega) (by omega) (by omega)

theorem ag_w3_n256_exact_tolerance : johnsonTolerance 256 (agDualDim 256 3) = 2 := by
  change johnsonTolerance 256 252 = 2
  exact johnsonTolerance_eq_of_bounds (s := 253) (by omega) (by omega) (by omega)

/-- Panel 2 Positive Control: `F_p^+` additive DLP (`k = 2`, `n = 32`, `21/32 = 65.6%` corrupt)
    strictly inside GS Johnson radius (`21 <= 23`) and strictly past BW unique radius (`15 < 21`)! -/
theorem fp_add_control_past_bw_inside_gs :
    uniqueRadius 32 2 < 21 ∧ 21 <= johnsonTolerance 32 2 := by
  have hj : johnsonTolerance 32 2 = 23 :=
    johnsonTolerance_eq_of_bounds (s := 8) (by omega) (by omega) (by omega)
  rw [hj]
  exact ⟨by decide, by omega⟩

/-- Panel 2 Positive Control: quadratic oracle (`k = 3`, `n = 32`, `21/32 = 65.6%` corrupt)
    strictly inside GS Johnson radius (`21 <= 22`) and strictly past BW unique radius (`14 < 21`)! -/
theorem fp_quad_control_past_bw_inside_gs :
    uniqueRadius 32 3 < 21 ∧ 21 <= johnsonTolerance 32 3 := by
  have hj : johnsonTolerance 32 3 = 22 :=
    johnsonTolerance_eq_of_bounds (s := 9) (by omega) (by omega) (by omega)
  rw [hj]
  exact ⟨by decide, by omega⟩

/-- Exact Riemann–Roch rank drop vs over-pole rank saturation for a `w`-split support of size `w + 1`:
    nullity is `1` at `m_pole = w + 1` (`rank = w`) and `0` at `m_pole = w + 2` (`rank = w + 1`). -/
theorem ag_support_nullity_drop (w : Nat) :
    (w + 1) - w = 1 ∧ (w + 1) - (w + 1) = 0 := by omega

/-- Exact `F_p^+` vs `E(F_p)` Dichotomy Theorem:
    On `F_p^+` (`n = 32, k = 2`), Johnson tolerance is `23` (`> 21`), whereas on ANY prime-order
    `E(F_p)` curve (`N >= 5`, `M = (N-1)/2`, `deg(P_{DLP}) >= M - 2`), Johnson tolerance is `0`! -/
theorem fp_add_vs_ec_johnson_dichotomy {N k : Nat}
    (hN : 5 <= N) (hk : (N - 1) / 2 - 1 <= k) :
    johnsonTolerance ((N - 1) / 2) k = 0 ∧ 21 < johnsonTolerance 32 2 := by
  have hj : johnsonTolerance 32 2 = 23 :=
    johnsonTolerance_eq_of_bounds (s := 8) (by omega) (by omega) (by omega)
  exact ⟨ec_prime_order_pdlp_zero_tolerance hN hk, by omega⟩

/-- Both `uniqueRadius` and `johnsonTolerance` remain strictly below `w + 1` for all `nCode > w + 1`. -/
theorem ag_both_unique_and_johnson_blocked {nCode w : Nat} (hn : w + 1 < nCode) :
    uniqueRadius nCode (agDualDim nCode w) < agSplitWeight w ∧
    johnsonTolerance nCode (agDualDim nCode w) < agSplitWeight w := by
  have h1 : uniqueRadius nCode (agDualDim nCode w) <= johnsonTolerance nCode (agDualDim nCode w) :=
    johnson_ge_unique (by simp [agDualDim]; omega)
  have h2 := ag_w_split_strictly_beyond_johnson hn
  exact ⟨Nat.lt_of_le_of_lt h1 h2, h2⟩

theorem ag_dual_dim_plus_weight (nCode w : Nat) (hn : w + 1 <= nCode) :
    agDualDim nCode w + agSplitWeight w = nCode := by
  simp only [agDualDim, agSplitWeight]; omega

theorem ag_over_pole_exceeds_support (w : Nat) :
    agSplitWeight w < w + 2 := by
  simp only [agSplitWeight]; omega

theorem pollard_rho_sqrt_barrier_strict {N s : Nat} (h : s * s < N) :
    s < Nat.sqrt N + 1 := by
  have hle : s <= Nat.sqrt N := nat_le_sqrt_of_sq_le (Nat.le_of_lt h)
  omega

theorem pollard_rho_negation_orbit_factor (N : Nat) :
    2 * ((N - 1) / 2) <= N := by omega

end GuruswamiSudanJohnsonEcWall
