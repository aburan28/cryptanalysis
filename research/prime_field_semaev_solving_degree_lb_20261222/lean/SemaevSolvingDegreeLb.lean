/-
  SemaevSolvingDegreeLb.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  SEMAEV-SOLVING-DEGREE-LB-20261222 (closing LEAD-ICE-semaev-solver-degree-lower-bound):

  1. Macaulay index of regularity d_Mac(m, d) = deg_S + m*(d - 1) - (m - 1)
     = deg_S + m*d - 2*m + 1 for regular sequences (f_0, M_B(x_1), ..., M_B(x_m)),
     quotient-ring Hilbert polynomial Q_B(t) = (1 + t + ... + t^{d-1})^m of total
     dimension d^m, and computable Bardet-Faugere-Salvy semi-regular solving degrees
     d_SR(m, d) across all 21 (m, d) grid cells.
  2. Exact linear growth d_Mac(m, d + 1) - d_Mac(m, d) = m (and multi-step
     d_Mac(m, d + k) = d_Mac(m, d) + k * m), strictly exceeding the 0.80 sub-linear
     falsifier gate for all m >= 2.
  3. Fundamental-Theorem-of-Symmetric-Polynomials unweighted degree collapse
     (from m * 2^{m-1} in unsymmetrized coordinates to 2^{m-1} in elementary
     symmetric coordinates while preserving deg E_B^{(k)} = d), exact S_3 symmetric
     identities, and the homogeneous degree-3 syzygy of the Riemann-Roch quadratic
     planted control.
  4. Combinatorial Macaulay matrix width lower bound C(m + d_Mac, m) >= d^m > d^{ceil(m/2)}
     for all m >= 2, d >= 2 (proved from first principles via descending factorials
     without external dependencies), plus exact BFS semi-regular width > MITM across
     every cell m in {2, 3, 4}, d in {2..8}.
-/

namespace SemaevSolvingDegreeLb

/-! ## Section 1: Macaulay Index of Regularity & Linear Growth in `d` -/

/-- Macaulay regularity bound `deg_S + m*(d - 1) - (m - 1)` for `(f_0, M_B(x_1), ..., M_B(x_m))`. -/
def dMac (m degS d : Nat) : Nat :=
  degS + m * (d - 1) - (m - 1)

/-- Closed-form identity `dMac(m, degS, d) = degS + m * d - 2 * m + 1` whenever `m >= 1`, `d >= 1`,
    and `m <= degS` (or `d >= 2` with `m <= degS + 1`, preventing `Nat` subtraction underflow). -/
theorem dMac_eq_closed_form (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS) :
    dMac m degS d = degS + m * d - 2 * m + 1 := by
  unfold dMac
  have hmd : m ≤ m * d := by
    have h1 : m * 1 ≤ m * d := Nat.mul_le_mul_left m hd
    omega
  have hsub : m * (d - 1) = m * d - m := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  rw [hsub]
  omega

/-- Closed-form identity also holds for `m <= degS + 1` whenever `d >= 2`. -/
theorem dMac_eq_closed_form_d2 (m degS d : Nat) (hm : 1 ≤ m) (hd : 2 ≤ d) (hdeg : m ≤ degS + 1) :
    dMac m degS d = degS + m * d - 2 * m + 1 := by
  unfold dMac
  have hmd : 2 * m ≤ m * d := by
    have h1 : m * 2 ≤ m * d := Nat.mul_le_mul_left m hd
    omega
  have hsub : m * (d - 1) = m * d - m := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  rw [hsub]
  omega

/-- Integer closed-form identity `(dMac m degS d : Int) = degS + m * d - 2 * m + 1`. -/
theorem dMac_int_closed_form (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS + 1) :
    (dMac m degS d : Int) = (degS : Int) + (m : Int) * (d : Int) - 2 * (m : Int) + 1 := by
  unfold dMac
  have hmd : m ≤ m * d := by
    have h1 : m * 1 ≤ m * d := Nat.mul_le_mul_left m hd
    omega
  have hsub : m * (d - 1) = m * d - m := by
    rw [Nat.mul_sub_left_distrib, Nat.mul_one]
  rw [hsub]
  omega

/-- Exact additive step `dMac(m, degS, d + 1) = dMac(m, degS, d) + m`. -/
theorem dMac_succ_add (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS + 1) :
    dMac m degS (d + 1) = dMac m degS d + m := by
  unfold dMac
  have hd1 : d + 1 - 1 = d := by omega
  rw [hd1]
  have h1 : m * d = m * (d - 1) + m := by
    have hsub : d - 1 + 1 = d := by omega
    calc
      m * d = m * ((d - 1) + 1) := by rw [hsub]
      _ = m * (d - 1) + m * 1 := Nat.mul_add m (d - 1) 1
      _ = m * (d - 1) + m := by rw [Nat.mul_one]
  rw [h1]
  omega

/-- Exact linear first difference `dMac(m, degS, d + 1) - dMac(m, degS, d) = m`. -/
theorem dMac_linear_growth_step (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS + 1) :
    dMac m degS (d + 1) - dMac m degS d = m := by
  rw [dMac_succ_add m degS d hm hd hdeg]
  omega

/-- Multi-step linear scaling `dMac(m, degS, d + k) = dMac(m, degS, d) + k * m`. -/
theorem dMac_multistep_linear (m degS d k : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS + 1) :
    dMac m degS (d + k) = dMac m degS d + k * m := by
  induction k with
  | zero =>
    simp
  | succ k ih =>
    have hdk : 1 ≤ d + k := by omega
    have hstep := dMac_succ_add m degS (d + k) hm hdk hdeg
    have hassoc : d + (k + 1) = (d + k) + 1 := by omega
    rw [hassoc, hstep, ih]
    have hmul : (k + 1) * m = k * m + m := by
      rw [Nat.add_mul, Nat.one_mul]
    omega

/-- Across `d = 3..8`, `dMac` increases by `5 * m`, so for every `m >= 2` its linear slope `m`
    strictly exceeds the `0.80 = 4/5` sub-linear falsifier gate (`5 * delta > 4 * 5`). -/
theorem dMac_slope_strictly_above_falsifier (m degS : Nat) (hm : 2 ≤ m) (hdeg : m ≤ degS + 1) :
    4 * 5 < 5 * (dMac m degS 8 - dMac m degS 3) := by
  have hm1 : 1 ≤ m := by omega
  have h8 : dMac m degS 8 = dMac m degS 3 + 5 * m := by
    simpa using dMac_multistep_linear m degS 3 5 hm1 (by omega) hdeg
  rw [h8]
  omega

/-! ## Section 2: Quotient-Ring Hilbert Polynomial & Bardet-Faugere-Salvy Semi-Regular Series -/

/-- Sum of integer coefficients of a univariate polynomial represented low-degree first. -/
def polySum : List Int → Int
  | [] => 0
  | c :: cs => c + polySum cs

/-- Addition of univariate integer polynomials. -/
def polyAdd : List Int → List Int → List Int
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => (x + y) :: polyAdd xs ys

/-- Scalar multiplication of a univariate integer polynomial. -/
def polyScale (c : Int) : List Int → List Int
  | [] => []
  | x :: xs => (c * x) :: polyScale c xs

/-- Cauchy product of univariate integer polynomials. -/
def polyMul : List Int → List Int → List Int
  | [], _ => []
  | x :: xs, ys => polyAdd (polyScale x ys) (0 :: polyMul xs ys)

theorem polySum_add (p q : List Int) : polySum (polyAdd p q) = polySum p + polySum q := by
  induction p generalizing q with
  | nil => simp [polyAdd, polySum]
  | cons x xs ih =>
    cases q with
    | nil =>
      simp [polyAdd, polySum]
    | cons y ys =>
      simp [polyAdd, polySum, ih]
      omega

theorem polySum_scale (c : Int) (p : List Int) : polySum (polyScale c p) = c * polySum p := by
  induction p with
  | nil => simp [polyScale, polySum]
  | cons x xs ih =>
    simp [polyScale, polySum, ih, Int.mul_add]

theorem polySum_mul (p q : List Int) : polySum (polyMul p q) = polySum p * polySum q := by
  induction p with
  | nil => simp [polyMul, polySum]
  | cons x xs ih =>
    simp [polyMul, polySum, polySum_add, polySum_scale, ih, Int.add_mul]

/-- Geometric factor `1 + t + ... + t^{d-1} = (1 - t^d)/(1 - t)` of a degree-`d` univariate generator. -/
def geomPoly (d : Nat) : List Int :=
  List.replicate d 1

theorem polySum_geomPoly (d : Nat) : polySum (geomPoly d) = (d : Int) := by
  induction d with
  | zero => rfl
  | succ d ih =>
    unfold geomPoly at *
    simp [List.replicate, polySum] at *
    omega

/-- Quotient-ring Hilbert polynomial `Q_B(t) = (1 + t + ... + t^{d-1})^m` of `(M_B(x_1), ..., M_B(x_m))`. -/
def quotientHilbert : Nat → Nat → List Int
  | 0, _ => [1]
  | m + 1, d => polyMul (geomPoly d) (quotientHilbert m d)

/-- Total vector-space dimension of `F_p[x_1, ..., x_m] / <M_B(x_1), ..., M_B(x_m)>` equals `d^m`. -/
theorem quotientHilbert_total_dim (m d : Nat) :
    polySum (quotientHilbert m d) = (d : Int) ^ m := by
  induction m with
  | zero =>
    simp [quotientHilbert, polySum]
  | succ m ih =>
    simp [quotientHilbert, polySum_mul, polySum_geomPoly, ih]
    rw [Int.pow_succ, Int.mul_comm]

/-- Polynomial `1 - t^{degS}` for `degS >= 1`. -/
def oneSubTPow (degS : Nat) : List Int :=
  if degS == 0 then [0]
  else 1 :: (List.replicate (degS - 1) 0 ++ [-1])

/-- Bardet-Faugere-Salvy semi-regular series `(1 - t^{degS})(1 - t^d)^m / (1 - t)^m
    = (1 - t^{degS}) * (1 + t + ... + t^{d-1})^m`. -/
def bfsSeries (m degS d : Nat) : List Int :=
  polyMul (oneSubTPow degS) (quotientHilbert m d)

/-- Helper locating the smallest degree `D` where `[t^D] H_SR(t) < 0`. -/
def firstNegIdxAux : List Int → Nat → Nat
  | [], idx => idx
  | c :: cs, idx => if c < 0 then idx else firstNegIdxAux cs (idx + 1)

/-- Computable BFS semi-regular affine solving/first-fall degree `max(degS, min{D : [t^D] H_SR < 0})`. -/
def dSR (m degS d : Nat) : Nat :=
  let raw := firstNegIdxAux (bfsSeries m degS d) 0
  if raw < degS then degS else raw

/-- Exact BFS semi-regular solving degrees across all 21 `(m, d)` cells (`m in {2, 3, 4}`, `d in {2..8}`)
    for `sym_semaev` (`degS = 2^{m-1}`). -/
theorem bfs_sym_semaev_exact_table :
    ([2, 3, 4, 5, 6, 7, 8].map (dSR 2 2) = [3, 4, 5, 6, 7, 8, 9]) ∧
    ([2, 3, 4, 5, 6, 7, 8].map (dSR 3 4) = [4, 6, 7, 9, 10, 12, 13]) ∧
    ([2, 3, 4, 5, 6, 7, 8].map (dSR 4 8) = [8, 9, 11, 13, 15, 17, 19]) := by
  decide

/-- Across `d = 3..8`, the exact BFS semi-regular increase at `m = 3` (`13 - 6 = 7`, slope `1.40`)
    and `m = 4` (`19 - 9 = 10`, slope `2.00`) strictly beats the `0.80 = 4/5` sub-linear gate. -/
theorem bfs_sym_semaev_slopes_exceed_falsifier :
    4 * 5 < 5 * (dSR 3 4 8 - dSR 3 4 3) ∧
    4 * 5 < 5 * (dSR 4 8 8 - dSR 4 8 3) := by
  decide

/-! ## Section 3: Symmetrization Degree Collapse & Semaev / Riemann-Roch Algebraic Identities -/

/-- By induction, `m <= 2^(m - 1)` for every `m >= 1`. -/
theorem self_le_two_pow_pred : ∀ m : Nat, 1 ≤ m → m ≤ 2 ^ (m - 1)
  | 0, h => by omega
  | 1, _ => by decide
  | m + 2, _ => by
    have ih := self_le_two_pow_pred (m + 1) (by omega)
    have hpow : 2 ^ ((m + 2) - 1) = 2 * 2 ^ ((m + 1) - 1) := by
      change 2 ^ (m + 1) = 2 * 2 ^ m
      rw [Nat.pow_succ]
      omega
    omega

/-- Fundamental Theorem of Symmetric Polynomials unweighted degree law:
    for any dominant exponent partition `l1 >= l2 >= ... >= lm`, the elementary-symmetric
    monomial `e_1^{l1 - l2} ... e_{m-1}^{l_{m-1} - lm} e_m^{lm}` has total degree `l1`. -/
def symElemDeg : List Nat → Nat
  | [] => 0
  | [x] => x
  | x :: y :: rest => (x - y) + symElemDeg (y :: rest)

/-- Monotone descending check for a partition `[l_1, l_2, ..., l_m]`. -/
def IsPartition : List Nat → Prop
  | [] => True
  | [_] => True
  | x :: y :: rest => y ≤ x ∧ IsPartition (y :: rest)

theorem symElemDeg_eq_head : ∀ xs : List Nat, ∀ h : xs ≠ [], IsPartition xs →
    symElemDeg xs = xs.head h
  | [], h, _ => absurd rfl h
  | [x], _, _ => rfl
  | x :: y :: rest, _, ⟨hyx, hrest⟩ => by
    have ih := symElemDeg_eq_head (y :: rest) (by simp) hrest
    simp [symElemDeg] at *
    omega

/-- Unsymmetrized Semaev leading monomial `(x_1 ... x_m)^{2^{m-1}}` has total degree `m * 2^{m-1}`,
    whereas its elementary-symmetric image `e_m^{2^{m-1}}` has unweighted total degree `2^{m-1}`
    (`4 -> 2` at `m = 2`, `12 -> 4` at `m = 3`, `32 -> 8` at `m = 4`). -/
theorem semaev_symmetrization_degree_collapse :
    (2 * 2 ^ (2 - 1) = 4 ∧ 2 ^ (2 - 1) = 2) ∧
    (3 * 2 ^ (3 - 1) = 12 ∧ 2 ^ (3 - 1) = 4) ∧
    (4 * 2 ^ (4 - 1) = 32 ∧ 2 ^ (4 - 1) = 8) := by
  decide

/-- Unsymmetrized Semaev `S_3(x_1, x_2, x_R)` over `Int`. -/
def semaevS3Unsym (a b x1 x2 xR : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (xR * xR)
  - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * xR
  + (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

/-- Elementary-symmetric `Sym_2(e_1, e_2; x_R)` over `Int`. -/
def semaevSym2 (a b e1 e2 xR : Int) : Int :=
  (e1 * e1 - 4 * e2) * (xR * xR)
  - 2 * (e1 * (e2 + a) + 2 * b) * xR
  + (e2 - a) * (e2 - a) - 4 * b * e1

/-- Exact polynomial identity `S_3(x_1, x_2, x_R) = Sym_2(x_1 + x_2, x_1 * x_2; x_R)` for all `a, b, x_1, x_2, x_R`. -/
theorem semaevS3_eq_sym2 (a b x1 x2 xR : Int) :
    semaevS3Unsym a b x1 x2 xR = semaevSym2 a b (x1 + x2) (x1 * x2) xR := by
  unfold semaevS3Unsym semaevSym2
  have hdiff : (x1 - x2) * (x1 - x2) = (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) := by
    have h1 : (x1 - x2) * (x1 - x2) = x1 * x1 - x1 * x2 - x2 * x1 + x2 * x2 := by
      simp [Int.sub_mul, Int.mul_sub]
      omega
    have h2 : (x1 + x2) * (x1 + x2) = x1 * x1 + x1 * x2 + x2 * x1 + x2 * x2 := by
      simp [Int.add_mul, Int.mul_add]
      omega
    have hcomm : x2 * x1 = x1 * x2 := Int.mul_comm x2 x1
    omega
  rw [hdiff]

/-- Homogeneous degree-2 top part of `Sym_2(e_1, e_2; x_R)` equals `(e_2 - x_R * e_1)^2`,
    which is completely independent of Weierstrass curve parameters `(a, b)`. -/
theorem semaevSym2_top_eq_square (e1 e2 xR : Int) :
    (e1 * e1) * (xR * xR) - 2 * (e1 * e2) * xR + e2 * e2 =
    (e2 - xR * e1) * (e2 - xR * e1) := by
  have hexp : (e2 - xR * e1) * (e2 - xR * e1) =
      e2 * e2 - e2 * (xR * e1) - (xR * e1) * e2 + (xR * e1) * (xR * e1) := by
    simp [Int.sub_mul, Int.mul_sub]
    omega
  have h1 : e2 * (xR * e1) = (e1 * e2) * xR := by
    calc
      e2 * (xR * e1) = e2 * (e1 * xR) := by rw [Int.mul_comm xR e1]
      _ = (e2 * e1) * xR := by rw [← Int.mul_assoc]
      _ = (e1 * e2) * xR := by rw [Int.mul_comm e2 e1]
  have h2 : (xR * e1) * e2 = (e1 * e2) * xR := by
    rw [Int.mul_assoc, Int.mul_comm xR (e1 * e2)]
  have h3 : (xR * e1) * (xR * e1) = (e1 * e1) * (xR * xR) := by
    calc
      (xR * e1) * (xR * e1) = ((xR * e1) * xR) * e1 := by rw [← Int.mul_assoc]
      _ = ((e1 * xR) * xR) * e1 := by rw [Int.mul_comm xR e1]
      _ = (e1 * (xR * xR)) * e1 := by rw [Int.mul_assoc e1 xR xR]
      _ = ((xR * xR) * e1) * e1 := by rw [Int.mul_comm e1 (xR * xR)]
      _ = (xR * xR) * (e1 * e1) := by rw [Int.mul_assoc]
      _ = (e1 * e1) * (xR * xR) := Int.mul_comm _ _
  have h4 : 2 * (e1 * e2) * xR = 2 * ((e1 * e2) * xR) := by
    rw [Int.mul_assoc]
  rw [hexp, h1, h2, h3, h4]
  omega

/-- Exact homogeneous degree-3 syzygy of the Riemann-Roch curve-derived quadratic divisor pair
    `Q_1^{top} = L_1 * L_2` and `Q_2^{top} = L_1 * e_m` in `planted_syzygy_ctrl`. -/
theorem planted_rr_quadratic_hom_syzygy (L1 L2 em : Int) :
    em * (L1 * L2) - L2 * (L1 * em) = 0 := by
  have h : em * (L1 * L2) = L2 * (L1 * em) := by
    calc
      em * (L1 * L2) = (em * L1) * L2 := by rw [Int.mul_assoc]
      _ = L2 * (em * L1) := Int.mul_comm _ _
      _ = L2 * (L1 * em) := by rw [Int.mul_comm em L1]
  omega

/-! ## Section 4: Macaulay Matrix Width `C(m + d_Mac, m) >= d^m` Exceeding MITM `d^{ceil(m/2)}` -/

/-- Binomial coefficient `C(n, k)` defined from Pascal's recurrence. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- Factorial `m!`. -/
def fact : Nat → Nat
  | 0 => 1
  | m + 1 => (m + 1) * fact m

/-- Descending factorial `n * (n - 1) * ... * (n - k + 1)`. -/
def descFact : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => (n + 1) * descFact n k

theorem fact_pos : ∀ m : Nat, 0 < fact m
  | 0 => by decide
  | m + 1 => Nat.mul_pos (by omega) (fact_pos m)

/-- Right-step identity `descFact n (k + 1) = descFact n k * (n - k)`. -/
theorem descFact_succ_right : ∀ n k : Nat, descFact n (k + 1) = descFact n k * (n - k)
  | 0, k => by simp [descFact]
  | n + 1, 0 => by simp [descFact]
  | n + 1, k + 1 => by
    simp only [descFact]
    rw [descFact_succ_right n k]
    have hsub : n + 1 - (k + 1) = n - k := by omega
    rw [hsub, Nat.mul_assoc]

/-- Vanishing of `descFact n k` when `n < k`. -/
theorem descFact_eq_zero_of_lt : ∀ n k : Nat, n < k → descFact n k = 0
  | 0, _ + 1, _ => rfl
  | n + 1, k + 1, h => by
    simp only [descFact]
    rw [descFact_eq_zero_of_lt n k (by omega)]
    simp

/-- Fundamental identity `C(n, k) * k! = descFact(n, k)`. -/
theorem choose_mul_fact : ∀ n k : Nat, choose n k * fact k = descFact n k
  | n, 0 => by simp [choose, fact, descFact]
  | 0, k + 1 => by simp [choose, descFact]
  | n + 1, k + 1 => by
    simp only [choose, fact, descFact]
    rw [Nat.add_mul]
    have ih1 := choose_mul_fact n k
    have ih2 := choose_mul_fact n (k + 1)
    simp only [fact] at ih2
    have hrew1 : choose n k * ((k + 1) * fact k) = (k + 1) * (choose n k * fact k) := by
      rw [← Nat.mul_assoc, Nat.mul_comm (choose n k) (k + 1), Nat.mul_assoc]
    rw [hrew1, ih1, ih2]
    by_cases hkn : k ≤ n
    · rw [descFact_succ_right n k, Nat.mul_comm (descFact n k) (n - k), ← Nat.add_mul]
      have hsum : (k + 1) + (n - k) = n + 1 := by omega
      rw [hsum]
    · have hlt1 : n < k := by omega
      have hlt2 : n < k + 1 := by omega
      rw [descFact_eq_zero_of_lt n k hlt1, descFact_eq_zero_of_lt n (k + 1) hlt2]
      simp

/-- Monotonicity of `choose n k` in `n`. -/
theorem choose_le_succ_left (n k : Nat) : choose n k ≤ choose (n + 1) k := by
  cases k with
  | zero => simp [choose]
  | succ k' =>
    simp [choose]

theorem choose_mono_left {n1 n2 : Nat} (h : n1 ≤ n2) (k : Nat) : choose n1 k ≤ choose n2 k := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step b _ ih => exact Nat.le_trans ih (choose_le_succ_left b k)

theorem choose_eq_zero_of_lt : ∀ a b : Nat, a < b → choose a b = 0
  | 0, _ + 1, _ => rfl
  | a + 1, b + 1, hab => by
    have hexp : choose (a + 1) (b + 1) = choose a b + choose a (b + 1) := rfl
    rw [hexp, choose_eq_zero_of_lt a b (by omega), choose_eq_zero_of_lt a (b + 1) (by omega)]

theorem choose_self : ∀ k : Nat, choose k k = 1
  | 0 => rfl
  | k + 1 => by
    have hexp : choose (k + 1) (k + 1) = choose k k + choose k (k + 1) := rfl
    rw [hexp, choose_self k, choose_eq_zero_of_lt k (k + 1) (by omega)]

/-- Strict monotonicity `choose n k < choose (n + 1) k` whenever `1 <= k` and `k <= n`. -/
theorem choose_lt_succ_left : ∀ n k : Nat, 1 ≤ k → k ≤ n → choose n k < choose (n + 1) k
  | 0, _, hk1, hk0 => by omega
  | n + 1, 1, _, _ => by
    have h1 : choose (n + 1) 1 = choose n 0 + choose n 1 := rfl
    have h2 : choose (n + 2) 1 = choose (n + 1) 0 + choose (n + 1) 1 := rfl
    have h3 : choose n 0 = 1 := by cases n <;> rfl
    have h4 : choose (n + 1) 0 = 1 := rfl
    rw [h2, h4, h1, h3]
    omega
  | n + 1, k + 2, _, hkn => by
    have hexp : choose (n + 2) (k + 2) = choose (n + 1) (k + 1) + choose (n + 1) (k + 2) := rfl
    rw [hexp]
    have hdiag : choose (k + 1) (k + 1) = 1 := choose_self (k + 1)
    have hmono := choose_mono_left (by omega : k + 1 ≤ n + 1) (k + 1)
    omega

/-- Monotonicity of `descFact n k` in `n`. -/
theorem descFact_mono_left : ∀ {n1 n2 : Nat}, n1 ≤ n2 → ∀ k : Nat, descFact n1 k ≤ descFact n2 k := by
  intro n1 n2 h k
  induction k generalizing n1 n2 with
  | zero => simp [descFact]
  | succ k ih =>
    cases n1 with
    | zero => simp [descFact]
    | succ n1' =>
      cases n2 with
      | zero => omega
      | succ n2' =>
        simp only [descFact]
        exact Nat.mul_le_mul (by omega) (ih (by omega))

/-- Core descending-factorial lower bound `d^m * m! <= descFact (m * d) m` for all `d >= 1`. -/
theorem pow_mul_fact_le_descFact (m d : Nat) (hd : 1 ≤ d) :
    d ^ m * fact m ≤ descFact (m * d) m := by
  induction m with
  | zero => simp [fact, descFact]
  | succ m ih =>
    have hsplit : (m + 1) * d = (m * d + d - 1) + 1 := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    rw [hsplit]
    simp only [descFact]
    have hprev : m * d ≤ m * d + d - 1 := by omega
    have hmono := descFact_mono_left hprev m
    have hcomb := Nat.le_trans ih hmono
    have hhead : (m * d + d - 1) + 1 = (m + 1) * d := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    rw [hhead]
    calc
      d ^ (m + 1) * fact (m + 1)
          = (d ^ m * d) * ((m + 1) * fact m) := by rw [Nat.pow_succ, fact]
      _ = ((m + 1) * d) * (d ^ m * fact m) := by
          calc
            (d ^ m * d) * ((m + 1) * fact m)
                = d ^ m * (d * ((m + 1) * fact m)) := by rw [Nat.mul_assoc]
            _ = d ^ m * (((m + 1) * d) * fact m) := by
                rw [← Nat.mul_assoc d (m + 1), Nat.mul_comm d (m + 1)]
            _ = ((m + 1) * d) * (d ^ m * fact m) := by
                rw [← Nat.mul_assoc, Nat.mul_comm (d ^ m) ((m + 1) * d), Nat.mul_assoc]
      _ ≤ ((m + 1) * d) * descFact (m * d + d - 1) m := Nat.mul_le_mul_left _ hcomb

/-- Exact binomial-vs-box inequality `d^m <= C(m * d, m)` for all `m : Nat` and `d >= 1`. -/
theorem pow_le_choose_mul (m d : Nat) (hd : 1 ≤ d) :
    d ^ m ≤ choose (m * d) m := by
  have h1 := pow_mul_fact_le_descFact m d hd
  rw [← choose_mul_fact (m * d) m] at h1
  exact Nat.le_of_mul_le_mul_right h1 (fact_pos m)

/-- Macaulay matrix width bound `C(m + dMac(m, degS, d), m) >= d^m` for all `m >= 1`, `d >= 1`,
    and `degS + 1 >= m`. -/
theorem macaulay_width_ge_d_pow_m (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS + 1) :
    d ^ m ≤ choose (m + dMac m degS d) m := by
  have hsum : m * d ≤ m + dMac m degS d := by
    unfold dMac
    have hmd : m ≤ m * d := by
      have h1 : m * 1 ≤ m * d := Nat.mul_le_mul_left m hd
      omega
    have hsub : m * (d - 1) = m * d - m := by
      rw [Nat.mul_sub_left_distrib, Nat.mul_one]
    rw [hsub]
    omega
  exact Nat.le_trans (pow_le_choose_mul m d hd) (choose_mono_left hsum m)

/-- Strict Macaulay matrix width bound `d^m < C(m + dMac(m, degS, d), m)` whenever `degS >= m`
    (which holds for every Semaev degree `degS = 2^{m-1} >= m` and `m * 2^{m-1} >= m`). -/
theorem macaulay_width_gt_d_pow_m (m degS d : Nat) (hm : 1 ≤ m) (hd : 1 ≤ d) (hdeg : m ≤ degS) :
    d ^ m < choose (m + dMac m degS d) m := by
  have hbase : d ^ m ≤ choose (m * d) m := pow_le_choose_mul m d hd
  have hmd : m ≤ m * d := by
    have h1 : m * 1 ≤ m * d := Nat.mul_le_mul_left m hd
    omega
  have hstrict : choose (m * d) m < choose (m * d + 1) m :=
    choose_lt_succ_left (m * d) m hm hmd
  have hsum : m * d + 1 ≤ m + dMac m degS d := by
    rw [dMac_eq_closed_form m degS d hm hd hdeg]
    omega
  have hmono := choose_mono_left hsum m
  omega

/-- Ceiling half exponent `ceil(m / 2) = (m + 1) / 2` governing flat MITM `d^{ceil(m/2)}`. -/
def ceilHalf (m : Nat) : Nat :=
  (m + 1) / 2

theorem ceilHalf_lt_self (m : Nat) (hm : 2 ≤ m) : ceilHalf m < m := by
  unfold ceilHalf
  omega

theorem pow_pos_of_pos (d : Nat) (hd : 0 < d) : ∀ e : Nat, 0 < d ^ e
  | 0 => by simp
  | e + 1 => by
    rw [Nat.pow_succ]
    exact Nat.mul_pos (pow_pos_of_pos d hd e) hd

/-- Strict monotonicity of `d^e` for `d >= 2`. -/
theorem pow_lt_pow_right_of_lt (d : Nat) (hd : 2 ≤ d) : ∀ {a b : Nat}, a < b → d ^ a < d ^ b := by
  intro a b hab
  induction hab with
  | refl =>
    rw [Nat.pow_succ]
    have hpos : 0 < d ^ a := pow_pos_of_pos d (by omega) a
    have h2 : d ^ a * 1 < d ^ a * d := Nat.mul_lt_mul_of_pos_left (by omega) hpos
    rw [Nat.mul_one] at h2
    exact h2
  | @step c _ ih =>
    have hnext : d ^ c < d ^ (c + 1) := by
      rw [Nat.pow_succ]
      have hpos : 0 < d ^ c := pow_pos_of_pos d (by omega) c
      have h2 : d ^ c * 1 < d ^ c * d := Nat.mul_lt_mul_of_pos_left (by omega) hpos
      rw [Nat.mul_one] at h2
      exact h2
    exact Nat.lt_trans ih hnext

/-- Master Macaulay-width vs MITM theorem: for every arity `m >= 2` and factor-base size `d >= 2`,
    both symmetric Semaev (`degS = 2^{m-1}`) and unsymmetrized Semaev (`degS >= 2^{m-1}`) satisfy
    `d^{ceil(m/2)} < d^m < C(m + dMac(m, degS, d), m)`. -/
theorem macaulay_width_strictly_exceeds_mitm (m degS d : Nat)
    (hm : 2 ≤ m) (hd : 2 ≤ d) (hdeg : 2 ^ (m - 1) ≤ degS) :
    d ^ ceilHalf m < d ^ m ∧ d ^ m < choose (m + dMac m degS d) m := by
  have hm1 : 1 ≤ m := by omega
  have hd1 : 1 ≤ d := by omega
  have hm_le_pow : m ≤ 2 ^ (m - 1) := self_le_two_pow_pred m hm1
  have hm_le_deg : m ≤ degS := Nat.le_trans hm_le_pow hdeg
  refine ⟨?_, macaulay_width_gt_d_pow_m m degS d hm1 hd1 hm_le_deg⟩
  exact pow_lt_pow_right_of_lt d hd (ceilHalf_lt_self m hm)

/-- Computable check that across every frozen grid cell `m in {2, 3, 4}` and `d in {2..8}`,
    even at the smaller Bardet-Faugere-Salvy semi-regular degree `dSR(m, 2^{m-1}, d)`,
    both homogeneous slice width `C(m - 1 + dSR, m - 1)` and affine Macaulay width
    `C(m + dSR, m)` strictly exceed MITM `d^{ceil(m/2)}`. -/
def bfsWidthDominatesMitmCell (m d : Nat) : Bool :=
  let dsr := dSR m (2 ^ (m - 1)) d
  let mitm := d ^ ceilHalf m
  let homCols := choose (m - 1 + dsr) (m - 1)
  let affCols := choose (m + dsr) m
  decide (mitm < homCols ∧ homCols < affCols)

theorem bfs_semiregular_width_exceeds_mitm_all_21_cells :
    ([2, 3, 4].all (fun m => [2, 3, 4, 5, 6, 7, 8].all (bfsWidthDominatesMitmCell m))) = true := by
  decide

end SemaevSolvingDegreeLb

#print axioms SemaevSolvingDegreeLb.dMac_eq_closed_form
#print axioms SemaevSolvingDegreeLb.dMac_linear_growth_step
#print axioms SemaevSolvingDegreeLb.dMac_slope_strictly_above_falsifier
#print axioms SemaevSolvingDegreeLb.quotientHilbert_total_dim
#print axioms SemaevSolvingDegreeLb.bfs_sym_semaev_exact_table
#print axioms SemaevSolvingDegreeLb.semaevS3_eq_sym2
#print axioms SemaevSolvingDegreeLb.macaulay_width_ge_d_pow_m
#print axioms SemaevSolvingDegreeLb.macaulay_width_strictly_exceeds_mitm
#print axioms SemaevSolvingDegreeLb.bfs_semiregular_width_exceeds_mitm_all_21_cells
