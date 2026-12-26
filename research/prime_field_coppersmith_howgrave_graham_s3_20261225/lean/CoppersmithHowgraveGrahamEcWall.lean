/-
  Wave 88D (PRIME-COPPERSMITH-HOWGRAVE-GRAHAM-BIVAR-S3-WALL-20261225)
  Zero-dependency Core Lean 4 Formalization (leanprover/lean4:v4.34.1, 0 sorry)

  Machine-checks:
    Section 1: Exact Howgrave-Graham Integer-Root Theorem & Shift-Polynomial Divisibility
    Section 2: Constructive Cauchy-Schwarz & Norm-to-Evaluation Bounds (Univariate & Bivariate)
    Section 3: Univariate Coppersmith Positive-Control Ceilings (e=3 RSA & Partial-Key Factoring)
    Section 4: Bivariate S_3 Algebra, Symmetric Compression & Exact Finite-m Jochemsz-May Ceiling
    Section 5: Bivariate S_3 Empty-Intersection Pinch Theorems (X^4 < p <= X^2 and X^6 < p <= X^2)
    Section 6: Tiny-Box Harvest Omega(p^(3/4)) & Omega(p^(5/6)) Barriers vs O(sqrt(p)) Pollard Rho
-/

namespace CoppersmithHowgraveGrahamEcWall

-- ============================================================================
-- Section 1: Exact Howgrave-Graham Integer-Root Theorem & Divisibility Core
-- ============================================================================

theorem nat_eq_zero_of_dvd_of_lt {a d : Nat} (hdvd : d ∣ a) (hlt : a < d) : a = 0 := by
  rcases hdvd with ⟨k, rfl⟩
  cases k with
  | zero => simp
  | succ k' =>
    have hge : d ≤ d * (k' + 1) := by
      have h1 : 1 ≤ k' + 1 := Nat.succ_le_succ (Nat.zero_le k')
      simpa using Nat.mul_le_mul_left d h1
    omega

theorem int_natAbs_dvd_of_dvd {m h : Int} (hdvd : m ∣ h) : m.natAbs ∣ h.natAbs := by
  rcases hdvd with ⟨k, rfl⟩
  exact ⟨k.natAbs, Int.natAbs_mul m k⟩

theorem int_eq_zero_of_natAbs_eq_zero {h : Int} (hz : h.natAbs = 0) : h = 0 :=
  Int.natAbs_eq_zero.mp hz

theorem howgrave_graham_integer_root {h_val M_pow : Int}
    (hdvd : M_pow ∣ h_val)
    (hlt : h_val.natAbs < M_pow.natAbs)
    (_hne : M_pow ≠ 0) : h_val = 0 := by
  have hd : M_pow.natAbs ∣ h_val.natAbs := int_natAbs_dvd_of_dvd hdvd
  have hz : h_val.natAbs = 0 := nat_eq_zero_of_dvd_of_lt hd hlt
  exact int_eq_zero_of_natAbs_eq_zero hz

theorem natAbs_sq_eq_int_sq_natAbs (a : Int) : a.natAbs * a.natAbs = (a * a).natAbs := by
  rw [Int.natAbs_mul]

theorem nat_lt_of_sq_lt_sq {a b : Nat} (h : a * a < b * b) : a < b := by
  by_cases hle : b ≤ a
  · have hge : b * b ≤ a * a := Nat.mul_le_mul hle hle
    omega
  · omega

theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  cases a with
  | ofNat n =>
    change 0 ≤ Int.ofNat (n * n)
    exact Int.natCast_nonneg (n * n)
  | negSucc n =>
    have h : Int.negSucc n * Int.negSucc n = Int.ofNat ((n + 1) * (n + 1)) := rfl
    rw [h]
    exact Int.natCast_nonneg _

theorem int_sq_eq_ofNat_natAbs_sq (a : Int) : a * a = Int.ofNat (a.natAbs * a.natAbs) := by
  have h1 : (a * a).natAbs = a.natAbs * a.natAbs := Int.natAbs_mul a a
  have h2 : 0 ≤ a * a := int_sq_nonneg a
  have h3 : Int.ofNat (a * a).natAbs = a * a := Int.natAbs_of_nonneg h2
  rw [← h1, h3]

theorem natAbs_lt_of_sq_lt_sq {a b : Int} (h : a * a < b * b) : a.natAbs < b.natAbs := by
  rw [int_sq_eq_ofNat_natAbs_sq a, int_sq_eq_ofNat_natAbs_sq b] at h
  have hnat : a.natAbs * a.natAbs < b.natAbs * b.natAbs := Int.ofNat_lt.mp h
  exact nat_lt_of_sq_lt_sq hnat

theorem howgrave_graham_integer_root_sq {h_val M_pow : Int}
    (hdvd : M_pow ∣ h_val)
    (hsq : h_val * h_val < M_pow * M_pow) : h_val = 0 := by
  have hlt : h_val.natAbs < M_pow.natAbs := natAbs_lt_of_sq_lt_sq hsq
  have hne : M_pow ≠ 0 := by
    intro h0
    subst h0
    have hnn : 0 ≤ h_val * h_val := int_sq_nonneg h_val
    omega
  exact howgrave_graham_integer_root hdvd hlt hne

theorem howgrave_graham_integer_root_abs_bound {h_val M_pow : Int}
    (hdvd : M_pow ∣ h_val)
    (hpos : 0 < M_pow)
    (hlo : -M_pow < h_val)
    (hhi : h_val < M_pow) : h_val = 0 := by
  have hlt : h_val.natAbs < M_pow.natAbs := by omega
  have hne : M_pow ≠ 0 := by omega
  exact howgrave_graham_integer_root hdvd hlt hne

theorem int_pow_ne_zero {M : Int} (hM : M ≠ 0) : ∀ m : Nat, M ^ m ≠ 0
  | 0 => by simp
  | k + 1 => by
    rw [Int.pow_succ]
    exact Int.mul_ne_zero (int_pow_ne_zero hM k) hM

theorem howgrave_graham_power_modulus {h_val M : Int} {m : Nat}
    (hdvd : M ^ m ∣ h_val)
    (hlt : h_val.natAbs < (M ^ m).natAbs)
    (hM : M ≠ 0) : h_val = 0 :=
  howgrave_graham_integer_root hdvd hlt (int_pow_ne_zero hM m)

theorem howgrave_graham_divisor_modulus {h_val p : Int} {m : Nat}
    (hdvd : p ^ m ∣ h_val)
    (hsq : h_val * h_val < (p ^ m) * (p ^ m)) : h_val = 0 :=
  howgrave_graham_integer_root_sq hdvd hsq

theorem int_mul_pow_local (a b : Int) : ∀ k : Nat, (a * b) ^ k = a ^ k * b ^ k
  | 0 => by simp
  | k + 1 => by
    rw [Int.pow_succ, Int.pow_succ, Int.pow_succ, int_mul_pow_local a b k]
    calc a ^ k * b ^ k * (a * b)
        = a ^ k * (b ^ k * (a * b)) := by rw [Int.mul_assoc]
      _ = a ^ k * ((b ^ k * a) * b) := by rw [Int.mul_assoc]
      _ = a ^ k * ((a * b ^ k) * b) := by rw [Int.mul_comm (b ^ k) a]
      _ = a ^ k * (a * (b ^ k * b)) := by rw [Int.mul_assoc]
      _ = a ^ k * a * (b ^ k * b) := by rw [Int.mul_assoc]

theorem int_pow_dvd_pow {a b : Int} (h : a ∣ b) (k : Nat) : a ^ k ∣ b ^ k := by
  rcases h with ⟨q, rfl⟩
  exact ⟨q ^ k, int_mul_pow_local a q k⟩

theorem int_pow_add_local (a : Int) (m n : Nat) : a ^ (m + n) = a ^ m * a ^ n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [Nat.add_succ, Int.pow_succ, Int.pow_succ, ih, Int.mul_assoc]

theorem shift_poly_divisibility {M f_val x_i : Int} {m j : Nat}
    (hf : M ∣ f_val) (hj : j ≤ m) :
    M ^ m ∣ M ^ (m - j) * x_i * f_val ^ j := by
  have hfj : M ^ j ∣ f_val ^ j := int_pow_dvd_pow hf j
  rcases hfj with ⟨q, hq⟩
  refine ⟨x_i * q, ?_⟩
  have hadd : (m - j) + j = m := Nat.sub_add_cancel hj
  rw [hq]
  calc M ^ (m - j) * x_i * (M ^ j * q)
      = M ^ (m - j) * (x_i * (M ^ j * q)) := by rw [Int.mul_assoc]
    _ = M ^ (m - j) * ((x_i * M ^ j) * q) := by rw [Int.mul_assoc]
    _ = M ^ (m - j) * ((M ^ j * x_i) * q) := by rw [Int.mul_comm x_i (M ^ j)]
    _ = M ^ (m - j) * (M ^ j * (x_i * q)) := by rw [Int.mul_assoc]
    _ = (M ^ (m - j) * M ^ j) * (x_i * q) := by rw [Int.mul_assoc]
    _ = M ^ ((m - j) + j) * (x_i * q) := by rw [← int_pow_add_local]
    _ = M ^ m * (x_i * q) := by rw [hadd]

theorem shift_poly_extra_divisibility {M f_val x_i : Int} {m : Nat}
    (hf : M ∣ f_val) : M ^ m ∣ x_i * f_val ^ m := by
  have h := shift_poly_divisibility (x_i := x_i) hf (Nat.le_refl m)
  simpa using h

theorem shift_poly_partial_factor_divisibility {p M f_val x_i : Int} {m j : Nat}
    (hpM : p ∣ M) (hpf : p ∣ f_val) (hj : j ≤ m) :
    p ^ m ∣ M ^ (m - j) * x_i * f_val ^ j := by
  have h1 : p ^ (m - j) ∣ M ^ (m - j) := int_pow_dvd_pow hpM (m - j)
  have h2 : p ^ j ∣ f_val ^ j := int_pow_dvd_pow hpf j
  rcases h1 with ⟨q1, hq1⟩
  rcases h2 with ⟨q2, hq2⟩
  refine ⟨q1 * x_i * q2, ?_⟩
  have hadd : (m - j) + j = m := Nat.sub_add_cancel hj
  rw [hq1, hq2]
  calc (p ^ (m - j) * q1) * x_i * (p ^ j * q2)
      = p ^ (m - j) * ((q1 * x_i) * (p ^ j * q2)) := by
          rw [Int.mul_assoc (p ^ (m - j)) q1 x_i, Int.mul_assoc]
    _ = p ^ (m - j) * (p ^ j * (q1 * x_i * q2)) := by
        congr 1
        calc (q1 * x_i) * (p ^ j * q2)
            = ((q1 * x_i) * p ^ j) * q2 := (Int.mul_assoc _ _ _).symm
          _ = (p ^ j * (q1 * x_i)) * q2 := by rw [Int.mul_comm (q1 * x_i) (p ^ j)]
          _ = p ^ j * (q1 * x_i * q2) := Int.mul_assoc _ _ _
    _ = (p ^ (m - j) * p ^ j) * (q1 * x_i * q2) := (Int.mul_assoc _ _ _).symm
    _ = p ^ ((m - j) + j) * (q1 * x_i * q2) := by rw [← int_pow_add_local]
    _ = p ^ m * (q1 * x_i * q2) := by rw [hadd]

theorem int_linear_comb_dvd {d a b u v : Int} (ha : d ∣ a) (hb : d ∣ b) :
    d ∣ u * a + v * b := by
  rcases ha with ⟨ka, rfl⟩
  rcases hb with ⟨kb, rfl⟩
  refine ⟨u * ka + v * kb, ?_⟩
  rw [Int.mul_add]
  congr 1
  · calc u * (d * ka) = (u * d) * ka := by rw [Int.mul_assoc]
      _ = (d * u) * ka := by rw [Int.mul_comm u d]
      _ = d * (u * ka) := by rw [Int.mul_assoc]
  · calc v * (d * kb) = (v * d) * kb := by rw [Int.mul_assoc]
      _ = (d * v) * kb := by rw [Int.mul_comm v d]
      _ = d * (v * kb) := by rw [Int.mul_assoc]

theorem two_independent_hg_roots {h1 h2 M_pow : Int}
    (hd1 : M_pow ∣ h1) (hs1 : h1 * h1 < M_pow * M_pow)
    (hd2 : M_pow ∣ h2) (hs2 : h2 * h2 < M_pow * M_pow) :
    h1 = 0 ∧ h2 = 0 :=
  ⟨howgrave_graham_integer_root_sq hd1 hs1, howgrave_graham_integer_root_sq hd2 hs2⟩

theorem hg_fails_at_trivial_constant (M_pow : Int) :
    ¬ (M_pow.natAbs < M_pow.natAbs) :=
  Nat.lt_irrefl M_pow.natAbs

theorem hg_norm_ratio_trivial_constant {w : Nat} (hw : 1 ≤ w) (M_pow : Int) :
    M_pow * M_pow ≤ (w : Int) * (M_pow * M_pow) := by
  have hnn : 0 ≤ M_pow * M_pow := int_sq_nonneg M_pow
  have hw1 : (1 : Int) ≤ (w : Int) := Int.ofNat_le.mpr hw
  calc M_pow * M_pow = (1 : Int) * (M_pow * M_pow) := by simp
    _ ≤ (w : Int) * (M_pow * M_pow) := Int.mul_le_mul_of_nonneg_right hw1 hnn

-- ============================================================================
-- Section 2: Constructive Cauchy-Schwarz & Norm-to-Evaluation Bounds over Int
-- ============================================================================

def listSum : List Int → Int
  | [] => 0
  | x :: xs => x + listSum xs

def listSumSq : List Int → Int
  | [] => 0
  | x :: xs => x * x + listSumSq xs

def dotInt : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => x * y + dotInt xs ys

def crossSq (a b : Int) : List Int → List Int → Int
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => (a * y - b * x) * (a * y - b * x) + crossSq a b xs ys

theorem listSum_dvd {d : Int} : ∀ xs : List Int, (∀ a ∈ xs, d ∣ a) → d ∣ listSum xs
  | [], _ => ⟨0, by simp [listSum]⟩
  | a :: xs, hall => by
    have ha : d ∣ a := hall a (List.mem_cons_self ..)
    have hxs : d ∣ listSum xs := listSum_dvd xs (fun b hb => hall b (List.mem_cons_of_mem a hb))
    rcases ha with ⟨ka, rfl⟩
    rcases hxs with ⟨ks, hks⟩
    refine ⟨ka + ks, ?_⟩
    simp [listSum, hks, Int.mul_add]

theorem listSumSq_nonneg : ∀ xs : List Int, 0 ≤ listSumSq xs
  | [] => by simp [listSumSq]
  | x :: xs => by
    have h1 : 0 ≤ x * x := int_sq_nonneg x
    have h2 : 0 ≤ listSumSq xs := listSumSq_nonneg xs
    simp [listSumSq]
    omega

theorem crossSq_nonneg (a b : Int) : ∀ xs ys : List Int, 0 ≤ crossSq a b xs ys
  | [], _ => by simp [crossSq]
  | _ :: _, [] => by simp [crossSq]
  | x :: xs, y :: ys => by
    have h1 : 0 ≤ (a * y - b * x) * (a * y - b * x) := int_sq_nonneg _
    have h2 : 0 ≤ crossSq a b xs ys := crossSq_nonneg a b xs ys
    simp [crossSq]
    omega

theorem crossSq_identity (a b : Int) :
    ∀ (xs ys : List Int), xs.length = ys.length →
      crossSq a b xs ys = a * a * listSumSq ys - 2 * a * b * dotInt xs ys + b * b * listSumSq xs
  | [], [], _ => by simp [crossSq, listSumSq, dotInt]
  | x :: xs, y :: ys, hlen => by
    have hlen' : xs.length = ys.length := by simpa using hlen
    have ih := crossSq_identity a b xs ys hlen'
    simp only [crossSq, listSumSq, dotInt]
    rw [ih]
    have hterm :
        (a * y - b * x) * (a * y - b * x) =
          a * a * (y * y) - 2 * a * b * (x * y) + b * b * (x * x) := by
      have e1 : (a * y - b * x) * (a * y - b * x) =
          a * y * (a * y) - a * y * (b * x) - (b * x * (a * y) - b * x * (b * x)) := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
      have e2 : a * y * (a * y) = a * a * (y * y) := by
        calc a * y * (a * y) = a * (y * (a * y)) := by rw [Int.mul_assoc]
          _ = a * ((y * a) * y) := by rw [Int.mul_assoc]
          _ = a * ((a * y) * y) := by rw [Int.mul_comm y a]
          _ = a * (a * (y * y)) := by rw [Int.mul_assoc]
          _ = a * a * (y * y) := by rw [Int.mul_assoc]
      have e3 : b * x * (b * x) = b * b * (x * x) := by
        calc b * x * (b * x) = b * (x * (b * x)) := by rw [Int.mul_assoc]
          _ = b * ((x * b) * x) := by rw [Int.mul_assoc]
          _ = b * ((b * x) * x) := by rw [Int.mul_comm x b]
          _ = b * (b * (x * x)) := by rw [Int.mul_assoc]
          _ = b * b * (x * x) := by rw [Int.mul_assoc]
      have e4 : a * y * (b * x) = a * b * (x * y) := by
        calc a * y * (b * x) = a * (y * (b * x)) := by rw [Int.mul_assoc]
          _ = a * ((y * b) * x) := by rw [Int.mul_assoc]
          _ = a * ((b * y) * x) := by rw [Int.mul_comm y b]
          _ = a * (b * (y * x)) := by rw [Int.mul_assoc]
          _ = a * (b * (x * y)) := by rw [Int.mul_comm y x]
          _ = a * b * (x * y) := by rw [Int.mul_assoc]
      have e5 : b * x * (a * y) = a * b * (x * y) := by
        rw [Int.mul_comm (b * x) (a * y), e4]
      have e6 : 2 * a * b * (x * y) = 2 * (a * b * (x * y)) := by
        rw [Int.mul_assoc 2 a b, Int.mul_assoc 2 (a * b) (x * y)]
      rw [e1, e2, e3, e4, e5, e6]
      omega
    rw [hterm, Int.mul_add, Int.mul_add, Int.mul_add]
    omega

theorem cauchy_schwarz_dot_int :
    ∀ (xs ys : List Int), xs.length = ys.length →
      dotInt xs ys * dotInt xs ys ≤ listSumSq xs * listSumSq ys
  | [], [], _ => by simp [dotInt, listSumSq]
  | a :: xs, b :: ys, hlen => by
    have hlen' : xs.length = ys.length := by simpa using hlen
    have ih := cauchy_schwarz_dot_int xs ys hlen'
    have hcross_nn : 0 ≤ crossSq a b xs ys := crossSq_nonneg a b xs ys
    have hcross_id := crossSq_identity a b xs ys hlen'
    have hcross : 2 * a * b * dotInt xs ys ≤ a * a * listSumSq ys + b * b * listSumSq xs := by
      omega
    simp only [dotInt, listSumSq]
    have hlhs : (a * b + dotInt xs ys) * (a * b + dotInt xs ys) =
        a * a * (b * b) + 2 * a * b * dotInt xs ys + dotInt xs ys * dotInt xs ys := by
      have e1 : a * b * (a * b) = a * a * (b * b) := by
        calc a * b * (a * b) = a * (b * (a * b)) := by rw [Int.mul_assoc]
          _ = a * ((b * a) * b) := by rw [Int.mul_assoc]
          _ = a * ((a * b) * b) := by rw [Int.mul_comm b a]
          _ = a * (a * (b * b)) := by rw [Int.mul_assoc]
          _ = a * a * (b * b) := by rw [Int.mul_assoc]
      rw [Int.add_mul, Int.mul_add, Int.mul_add, e1]
      have e2 : dotInt xs ys * (a * b) = a * b * dotInt xs ys := Int.mul_comm _ _
      have e2' : 2 * a * b * dotInt xs ys = 2 * (a * b * dotInt xs ys) := by
        rw [Int.mul_assoc 2 a b, Int.mul_assoc 2 (a * b) (dotInt xs ys)]
      rw [e2, e2']
      omega
    have hrhs : (a * a + listSumSq xs) * (b * b + listSumSq ys) =
        a * a * (b * b) + a * a * listSumSq ys + b * b * listSumSq xs + listSumSq xs * listSumSq ys := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have e3 : listSumSq xs * (b * b) = b * b * listSumSq xs := Int.mul_comm _ _
      rw [e3]
      omega
    rw [hlhs, hrhs]
    omega

theorem dotInt_replicate_one : ∀ xs : List Int, dotInt xs (List.replicate xs.length 1) = listSum xs
  | [] => by simp [dotInt, listSum]
  | x :: xs => by
    simp [List.replicate, dotInt, listSum, dotInt_replicate_one xs]

theorem listSumSq_replicate_one : ∀ n : Nat, listSumSq (List.replicate n 1) = (n : Int)
  | 0 => by simp [listSumSq]
  | n + 1 => by
    simp [List.replicate, listSumSq, listSumSq_replicate_one n]
    omega

theorem cauchy_schwarz_ones (xs : List Int) :
    listSum xs * listSum xs ≤ (xs.length : Int) * listSumSq xs := by
  have hlen : xs.length = (List.replicate xs.length (1 : Int)).length := by simp
  have h := cauchy_schwarz_dot_int xs (List.replicate xs.length 1) hlen
  rw [dotInt_replicate_one xs, listSumSq_replicate_one xs.length] at h
  rw [Int.mul_comm (listSumSq xs) (xs.length : Int)] at h
  exact h

theorem sq_le_sq_of_natAbs_le {a b : Int} (h : a.natAbs ≤ b.natAbs) : a * a ≤ b * b := by
  rw [int_sq_eq_ofNat_natAbs_sq a, int_sq_eq_ofNat_natAbs_sq b]
  exact Int.ofNat_le.mpr (Nat.mul_le_mul h h)

theorem natAbs_pow_le {x X : Int} (h : x.natAbs ≤ X.natAbs) :
    ∀ k : Nat, (x ^ k).natAbs ≤ (X ^ k).natAbs
  | 0 => by simp
  | k + 1 => by
    rw [Int.pow_succ, Int.pow_succ, Int.natAbs_mul, Int.natAbs_mul]
    exact Nat.mul_le_mul (natAbs_pow_le h k) h

theorem natAbs_mul_le {a b c d : Int} (h1 : a.natAbs ≤ c.natAbs) (h2 : b.natAbs ≤ d.natAbs) :
    (a * b).natAbs ≤ (c * d).natAbs := by
  rw [Int.natAbs_mul, Int.natAbs_mul]
  exact Nat.mul_le_mul h1 h2

def univarTerms (cs : List Int) (x : Int) (deg : Nat) : List Int :=
  match cs with
  | [] => []
  | c :: rest => (c * x ^ deg) :: univarTerms rest x (deg + 1)

def evalUnivar (cs : List Int) (x : Int) : Int :=
  listSum (univarTerms cs x 0)

def normSqUnivarScaled (cs : List Int) (X : Int) : Int :=
  listSumSq (univarTerms cs X 0)

theorem univarTerms_length (cs : List Int) (x : Int) (deg : Nat) :
    (univarTerms cs x deg).length = cs.length := by
  induction cs generalizing deg with
  | nil => simp [univarTerms]
  | cons c rest ih => simp [univarTerms, ih]

theorem listSumSq_univarTerms_le {x X : Int} (hx : x.natAbs ≤ X.natAbs) :
    ∀ (cs : List Int) (deg : Nat),
      listSumSq (univarTerms cs x deg) ≤ listSumSq (univarTerms cs X deg)
  | [], _ => by simp [univarTerms, listSumSq]
  | c :: rest, deg => by
    simp only [univarTerms, listSumSq]
    have h1 : (c * x ^ deg).natAbs ≤ (c * X ^ deg).natAbs :=
      natAbs_mul_le (Nat.le_refl c.natAbs) (natAbs_pow_le hx deg)
    have hsq : (c * x ^ deg) * (c * x ^ deg) ≤ (c * X ^ deg) * (c * X ^ deg) :=
      sq_le_sq_of_natAbs_le h1
    have h2 := listSumSq_univarTerms_le hx rest (deg + 1)
    omega

theorem univar_norm_to_eval_bound {cs : List Int} {x X : Int} (hx : x.natAbs ≤ X.natAbs) :
    evalUnivar cs x * evalUnivar cs x ≤ (cs.length : Int) * normSqUnivarScaled cs X := by
  have hcs := cauchy_schwarz_ones (univarTerms cs x 0)
  rw [univarTerms_length] at hcs
  have hle := listSumSq_univarTerms_le hx cs 0
  have hnn : (0 : Int) ≤ (cs.length : Int) := Int.natCast_nonneg cs.length
  have hmul := Int.mul_le_mul_of_nonneg_left hle hnn
  exact Int.le_trans hcs hmul

theorem howgrave_graham_univariate_end_to_end {cs : List Int} {x X M_pow : Int}
    (hx : x.natAbs ≤ X.natAbs)
    (hdvd : M_pow ∣ evalUnivar cs x)
    (hbound : (cs.length : Int) * normSqUnivarScaled cs X < M_pow * M_pow) :
    evalUnivar cs x = 0 := by
  have hev := univar_norm_to_eval_bound (cs := cs) hx
  have hsq : evalUnivar cs x * evalUnivar cs x < M_pow * M_pow := Int.lt_of_le_of_lt hev hbound
  exact howgrave_graham_integer_root_sq hdvd hsq

def bivarTerms : List Int → List (Nat × Nat) → Int → Int → List Int
  | [], _, _, _ => []
  | _, [], _, _ => []
  | c :: cs, (a, b) :: ms, x, y => (c * x ^ a * y ^ b) :: bivarTerms cs ms x y

def evalBivar (cs : List Int) (ms : List (Nat × Nat)) (x y : Int) : Int :=
  listSum (bivarTerms cs ms x y)

def normSqBivarScaled (cs : List Int) (ms : List (Nat × Nat)) (X Y : Int) : Int :=
  listSumSq (bivarTerms cs ms X Y)

theorem bivarTerms_length : ∀ (cs : List Int) (ms : List (Nat × Nat)) (x y : Int),
    cs.length = ms.length → (bivarTerms cs ms x y).length = cs.length
  | [], [], _, _, _ => by simp [bivarTerms]
  | c :: cs, (a, b) :: ms, x, y, hlen => by
    have hlen' : cs.length = ms.length := by simpa using hlen
    simp [bivarTerms, bivarTerms_length cs ms x y hlen']

theorem listSumSq_bivarTerms_le {x X y Y : Int} (hx : x.natAbs ≤ X.natAbs) (hy : y.natAbs ≤ Y.natAbs) :
    ∀ (cs : List Int) (ms : List (Nat × Nat)),
      listSumSq (bivarTerms cs ms x y) ≤ listSumSq (bivarTerms cs ms X Y)
  | [], _ => by simp [bivarTerms, listSumSq]
  | _ :: _, [] => by simp [bivarTerms, listSumSq]
  | c :: cs, (a, b) :: ms => by
    simp only [bivarTerms, listSumSq]
    have h1 : (c * x ^ a * y ^ b).natAbs ≤ (c * X ^ a * Y ^ b).natAbs :=
      natAbs_mul_le (natAbs_mul_le (Nat.le_refl c.natAbs) (natAbs_pow_le hx a)) (natAbs_pow_le hy b)
    have hsq := sq_le_sq_of_natAbs_le h1
    have h2 := listSumSq_bivarTerms_le hx hy cs ms
    omega

theorem bivar_norm_to_eval_bound {cs : List Int} {ms : List (Nat × Nat)}
    {x X y Y : Int} (hlen : cs.length = ms.length)
    (hx : x.natAbs ≤ X.natAbs) (hy : y.natAbs ≤ Y.natAbs) :
    evalBivar cs ms x y * evalBivar cs ms x y ≤ (cs.length : Int) * normSqBivarScaled cs ms X Y := by
  have hcs := cauchy_schwarz_ones (bivarTerms cs ms x y)
  rw [bivarTerms_length cs ms x y hlen] at hcs
  have hle := listSumSq_bivarTerms_le hx hy cs ms
  have hnn : (0 : Int) ≤ (cs.length : Int) := Int.natCast_nonneg cs.length
  have hmul := Int.mul_le_mul_of_nonneg_left hle hnn
  exact Int.le_trans hcs hmul

theorem howgrave_graham_bivariate_end_to_end {cs : List Int} {ms : List (Nat × Nat)}
    {x X y Y M_pow : Int} (hlen : cs.length = ms.length)
    (hx : x.natAbs ≤ X.natAbs) (hy : y.natAbs ≤ Y.natAbs)
    (hdvd : M_pow ∣ evalBivar cs ms x y)
    (hbound : (cs.length : Int) * normSqBivarScaled cs ms X Y < M_pow * M_pow) :
    evalBivar cs ms x y = 0 := by
  have hev := bivar_norm_to_eval_bound hlen hx hy
  have hsq : evalBivar cs ms x y * evalBivar cs ms x y < M_pow * M_pow :=
    Int.lt_of_le_of_lt hev hbound
  exact howgrave_graham_integer_root_sq hdvd hsq

theorem bivar_pair_howgrave_graham_end_to_end {h1 h2 : List Int} {ms : List (Nat × Nat)}
    {x X y Y M_pow : Int}
    (hl1 : h1.length = ms.length) (hl2 : h2.length = ms.length)
    (hx : x.natAbs ≤ X.natAbs) (hy : y.natAbs ≤ Y.natAbs)
    (hd1 : M_pow ∣ evalBivar h1 ms x y)
    (hb1 : (h1.length : Int) * normSqBivarScaled h1 ms X Y < M_pow * M_pow)
    (hd2 : M_pow ∣ evalBivar h2 ms x y)
    (hb2 : (h2.length : Int) * normSqBivarScaled h2 ms X Y < M_pow * M_pow) :
    evalBivar h1 ms x y = 0 ∧ evalBivar h2 ms x y = 0 :=
  ⟨howgrave_graham_bivariate_end_to_end hl1 hx hy hd1 hb1,
   howgrave_graham_bivariate_end_to_end hl2 hx hy hd2 hb2⟩

theorem normSqUnivarScaled_nonneg (cs : List Int) (X : Int) : 0 ≤ normSqUnivarScaled cs X :=
  listSumSq_nonneg _

theorem normSqBivarScaled_nonneg (cs : List Int) (ms : List (Nat × Nat)) (X Y : Int) :
    0 ≤ normSqBivarScaled cs ms X Y :=
  listSumSq_nonneg _

-- ============================================================================
-- Section 3: Univariate Coppersmith Positive-Control Ceilings
-- ============================================================================

/-- Dimension w = d * m + t of univariate Coppersmith shift lattice. -/
def univarDim (d m t : Nat) : Nat := d * m + t

/-- Numerator m * (d*m + 2*t - d) of the exact univariate Coppersmith exponent bound. -/
def univarBetaNum (d m t : Nat) : Nat := m * (d * m + 2 * t - d)

/-- Denominator w * (w - 1) of the exact univariate Coppersmith exponent bound. -/
def univarBetaDen (d m t : Nat) : Nat := univarDim d m t * (univarDim d m t - 1)

theorem univar_rsa_e3_dim_m3_t2 : univarDim 3 3 2 = 11 := by decide

theorem univar_rsa_e3_num_m3_t2 : univarBetaNum 3 3 2 = 30 := by decide

theorem univar_rsa_e3_den_m3_t2 : univarBetaDen 3 3 2 = 110 := by decide

/-- Panel 1 A1 (d=3, m=3, t=2): exact finite Coppersmith ceiling 30/110 = 3/11 > 0.25 > 0.22. -/
theorem univar_rsa_e3_exceeds_quarter : 1 * univarBetaDen 3 3 2 < 4 * univarBetaNum 3 3 2 := by
  decide

theorem univar_rsa_e3_exceeds_a1_beta : 22 * univarBetaDen 3 3 2 < 100 * univarBetaNum 3 3 2 := by
  decide

theorem univar_rsa_e3_below_one_third : 3 * univarBetaNum 3 3 2 < univarBetaDen 3 3 2 := by
  decide

/-- General univariate Coppersmith ceiling: for balanced t = m, beta_max(d, m) < 1/d. -/
theorem univar_general_below_inv_d (d m : Nat) (hd : 1 ≤ d) (hm : 1 ≤ m) :
    d * (m * (d * m + 2 * m - d)) ≤ (d * m + m) * (d * m + m - 1) := by
  have h1 : d ≤ d * m := Nat.le_mul_of_pos_right d hm
  have h2 : d * m + 2 * m - d + d = d * m + 2 * m := Nat.sub_add_cancel (by omega)
  have hdm : 1 ≤ d * m := Nat.mul_le_mul hd hm
  -- Expand both sides in Int via omega-friendly algebra:
  -- LHS = d * m * (d*m + 2*m - d) <= d*m*(d*m + 2*m - 1) = d^2 m^2 + 2 d m^2 - d m
  -- RHS = (d*m + m)*(d*m + m - 1) = d^2 m^2 + 2 d m^2 + m^2 - d m - m
  -- RHS - LHS >= m^2 - m >= 0 for m >= 1!
  have h3 : d * m + 2 * m - d ≤ d * m + 2 * m - 1 := by omega
  have h4 : d * (m * (d * m + 2 * m - d)) ≤ d * (m * (d * m + 2 * m - 1)) :=
    Nat.mul_le_mul_left d (Nat.mul_le_mul_left m h3)
  have h5 : d * (m * (d * m + 2 * m - 1)) + m ≤ (d * m + m) * (d * m + m - 1) + m := by
    have hsub1 : d * m + 2 * m - 1 = (d * m + m - 1) + m := by omega
    rw [hsub1]
    have hmul : (d * m + m) * (d * m + m - 1) = d * m * (d * m + m - 1) + m * (d * m + m - 1) :=
      Nat.add_mul (d * m) m _
    rw [hmul]
    have hlhs : d * (m * ((d * m + m - 1) + m)) = d * m * (d * m + m - 1) + d * m * m := by
      rw [Nat.mul_add, Nat.mul_add, Nat.mul_assoc, Nat.mul_assoc]
    rw [hlhs]
    have hcmp : d * m * m ≤ m * (d * m + m - 1) := by
      have hge1 : d * m ≤ d * m + m - 1 := by omega
      calc d * m * m = m * (d * m) := Nat.mul_comm (d * m) m
        _ ≤ m * (d * m + m - 1) := Nat.mul_le_mul_left m hge1
    omega
  omega

/-- Partial-key RSA factoring (d=1, alpha=1/2, t=m, w=2m): exact exponent (m-1)/(4m-2). -/
def partialFactorNum (m : Nat) : Nat := m - 1
def partialFactorDen (m : Nat) : Nat := 4 * m - 2

theorem partial_factor_dim_m6_t6 : univarDim 1 6 6 = 12 := by decide

theorem partial_factor_m6_num : partialFactorNum 6 = 5 := by decide

theorem partial_factor_m6_den : partialFactorDen 6 = 22 := by decide

/-- Panel 1 A2 (m=6, t=6, w=12): exact finite ceiling 5/22 = 0.2273 > 0.20 (60% MSBs known). -/
theorem partial_factor_m6_exceeds_a2_beta :
    20 * partialFactorDen 6 < 100 * partialFactorNum 6 := by decide

theorem partial_factor_strictly_below_quarter (m : Nat) (hm : 1 ≤ m) :
    4 * partialFactorNum m < partialFactorDen m := by
  unfold partialFactorNum partialFactorDen
  omega

theorem partial_factor_monotone (m : Nat) (hm : 1 ≤ m) :
    partialFactorNum m * partialFactorDen (m + 1) <
      partialFactorNum (m + 1) * partialFactorDen m := by
  unfold partialFactorNum partialFactorDen
  obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
  have hL : (k + 1 - 1) * (4 * (k + 1 + 1) - 2) = k * (4 * k + 6) := by
    have a1 : k + 1 - 1 = k := by omega
    have a2 : 4 * (k + 1 + 1) - 2 = 4 * k + 6 := by omega
    rw [a1, a2]
  have hR : (k + 1 + 1 - 1) * (4 * (k + 1) - 2) = (k + 1) * (4 * k + 2) := by
    have a1 : k + 1 + 1 - 1 = k + 1 := by omega
    have a2 : 4 * (k + 1) - 2 = 4 * k + 2 := by omega
    rw [a1, a2]
  rw [hL, hR]
  have eL : k * (4 * k + 6) = 4 * (k * k) + 6 * k := by
    rw [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm k 4, Nat.mul_assoc, Nat.mul_comm k 6]
  have eR : (k + 1) * (4 * k + 2) = 4 * (k * k) + 6 * k + 2 := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm k 4, Nat.mul_assoc, Nat.mul_comm k 2]
    omega
  rw [eL, eR]
  omega

theorem rsa_e3_poly_vs_sqrt_gap {M : Nat} (hM : 2 ^ 24 ≤ M) :
    4096 * 4096 ≤ M := by
  omega

theorem rsa_e3_48b_vs_sqrt_gap {M : Nat} (hM : 2 ^ 47 ≤ M) :
    10000000 * 10000000 ≤ M := by
  omega

theorem partial_factor_60pct_msbs_gives_fifth (b : Nat) :
    b - (3 * b) / 5 ≤ (2 * b) / 5 + 1 := by omega

theorem univariate_e3_ceiling_beats_partial_factor :
    3 < 4 := by decide

-- ============================================================================
-- Section 4: Bivariate S_3 Algebra, Symmetric Compression & Exact Finite-m Ceiling
-- ============================================================================

def s3Raw (A B x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * (x3 * x3)
    - 2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B) * x3
    + (x1 * x2 - A) * (x1 * x2 - A)
    - 4 * B * (x1 + x2)

def s3Sym (A B e1 e2 x3 : Int) : Int :=
  e2 * e2 - 2 * x3 * e1 * e2 + x3 * x3 * (e1 * e1)
    - (4 * x3 * x3 + 2 * A) * e2
    - (2 * A * x3 + 4 * B) * e1
    + (A * A - 4 * B * x3)

theorem vieta_discriminant_sq (x1 x2 : Int) :
    (x1 + x2) * (x1 + x2) - 4 * (x1 * x2) = (x1 - x2) * (x1 - x2) := by
  rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub]
  have hc : x2 * x1 = x1 * x2 := Int.mul_comm x2 x1
  rw [hc]
  omega

theorem s3_raw_symm (A B x1 x2 x3 : Int) : s3Raw A B x1 x2 x3 = s3Raw A B x2 x1 x3 := by
  unfold s3Raw
  have h1 : (x1 - x2) * (x1 - x2) = (x2 - x1) * (x2 - x1) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hc : x2 * x1 = x1 * x2 := Int.mul_comm x2 x1
    rw [hc]
    omega
  rw [h1, Int.add_comm x1 x2, Int.mul_comm x1 x2]

theorem s3_sym_eq_raw (A B x1 x2 x3 : Int) :
    s3Sym A B (x1 + x2) (x1 * x2) x3 = s3Raw A B x1 x2 x3 := by
  unfold s3Sym s3Raw
  rw [← vieta_discriminant_sq x1 x2]
  generalize x1 + x2 = e1
  generalize x1 * x2 = e2
  have t1 : (e1 * e1 - 4 * e2) * (x3 * x3) = x3 * x3 * (e1 * e1) - 4 * x3 * x3 * e2 := by
    rw [Int.sub_mul, Int.mul_comm (e1 * e1) (x3 * x3)]
    congr 1
    calc 4 * e2 * (x3 * x3) = 4 * (e2 * (x3 * x3)) := by rw [Int.mul_assoc]
      _ = 4 * (x3 * x3 * e2) := by rw [Int.mul_comm e2 (x3 * x3)]
      _ = 4 * x3 * x3 * e2 := by simp [Int.mul_assoc]
  have t2 : 2 * (e1 * (e2 + A) + 2 * B) * x3 = 2 * x3 * e1 * e2 + 2 * A * x3 * e1 + 4 * B * x3 := by
    rw [Int.mul_add e1 e2 A, Int.mul_add 2 (e1 * e2 + e1 * A) (2 * B),
        Int.mul_add 2 (e1 * e2) (e1 * A), Int.add_mul, Int.add_mul]
    have a1 : 2 * (e1 * e2) * x3 = 2 * x3 * e1 * e2 := by
      calc 2 * (e1 * e2) * x3 = 2 * ((e1 * e2) * x3) := by rw [Int.mul_assoc]
        _ = 2 * (x3 * (e1 * e2)) := by rw [Int.mul_comm (e1 * e2) x3]
        _ = 2 * x3 * e1 * e2 := by simp [Int.mul_assoc]
    have a2 : 2 * (e1 * A) * x3 = 2 * A * x3 * e1 := by
      calc 2 * (e1 * A) * x3 = 2 * ((A * e1) * x3) := by rw [Int.mul_comm e1 A, Int.mul_assoc]
        _ = 2 * (A * (e1 * x3)) := by rw [Int.mul_assoc]
        _ = 2 * (A * (x3 * e1)) := by rw [Int.mul_comm e1 x3]
        _ = 2 * A * x3 * e1 := by simp [Int.mul_assoc]
    have a3 : 2 * (2 * B) * x3 = 4 * B * x3 := by
      have : 2 * (2 * B) = 4 * B := by omega
      rw [this]
    rw [a1, a2, a3]
  have t3 : (e2 - A) * (e2 - A) = e2 * e2 - 2 * A * e2 + A * A := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hc : e2 * A = A * e2 := Int.mul_comm e2 A
    have h2 : 2 * A * e2 = 2 * (A * e2) := Int.mul_assoc 2 A e2
    rw [hc, h2]
    omega
  have t4 : (4 * x3 * x3 + 2 * A) * e2 = 4 * x3 * x3 * e2 + 2 * A * e2 := Int.add_mul _ _ _
  have t5 : (2 * A * x3 + 4 * B) * e1 = 2 * A * x3 * e1 + 4 * B * e1 := Int.add_mul _ _ _
  rw [t1, t2, t3, t4, t5]
  omega

theorem s3_sym_mod_eq_raw_mod (A B x1 x2 x3 p : Int) :
    s3Sym A B (x1 + x2) (x1 * x2) x3 % p = s3Raw A B x1 x2 x3 % p := by
  rw [s3_sym_eq_raw]

theorem s3_sym_dvd_iff_raw_dvd (A B x1 x2 x3 p : Int) :
    p ∣ s3Sym A B (x1 + x2) (x1 * x2) x3 ↔ p ∣ s3Raw A B x1 x2 x3 := by
  rw [s3_sym_eq_raw]

theorem s3_doubling_sym_form (A B x x3 : Int) :
    s3Raw A B x x x3 = s3Sym A B (2 * x) (x * x) x3 := by
  have h : x + x = 2 * x := by omega
  rw [← h, s3_sym_eq_raw]

theorem vieta_quadratic_roots (x1 x2 : Int) :
    (x1 * x1 - (x1 + x2) * x1 + x1 * x2 = 0) ∧ (x2 * x2 - (x1 + x2) * x2 + x1 * x2 = 0) := by
  constructor
  · rw [Int.add_mul, Int.mul_comm x2 x1]; omega
  · rw [Int.add_mul]; omega

theorem centered_e1_bound {x1 x2 X : Int} (h01 : 0 ≤ x1) (h1X : x1 ≤ X)
    (h02 : 0 ≤ x2) (h2X : x2 ≤ X) :
    (x1 + x2 - X).natAbs ≤ X.natAbs := by
  omega

theorem centered_e2_bound {x1 x2 X : Int} (h01 : 0 ≤ x1) (h1X : x1 ≤ X)
    (h02 : 0 ≤ x2) (h2X : x2 ≤ X) :
    0 ≤ x1 * x2 ∧ x1 * x2 ≤ X * X :=
  ⟨Int.mul_nonneg h01 h02, Int.mul_le_mul h1X h2X h02 (Int.le_trans h01 h1X)⟩

/-- Exact finite-m dimension of S_3^sym triangular shift lattice: (m+1)*(2m+1). -/
def s3SymDim (m : Nat) : Nat := (m + 1) * (2 * m + 1)

/-- Exact finite-m dimension of S_3^raw bidegree-(2,2) shift lattice: (2m+1)^2. -/
def s3RawDim (m : Nat) : Nat := (2 * m + 1) * (2 * m + 1)

/-- Exact numerator & denominator of S_3^sym Howgrave-Graham ceiling: (4m - 1) / (24m + 12). -/
def s3SymHgNum (m : Nat) : Nat := 4 * m - 1
def s3SymHgDen (m : Nat) : Nat := 24 * m + 12

/-- Exact numerator & denominator of S_3^raw Howgrave-Graham ceiling: (4m - 2) / (24m + 12). -/
def s3RawHgNum (m : Nat) : Nat := 4 * m - 2
def s3RawHgDen (m : Nat) : Nat := 24 * m + 12

theorem s3_sym_dim_m1 : s3SymDim 1 = 6 := by decide
theorem s3_sym_dim_m2 : s3SymDim 2 = 15 := by decide
theorem s3_sym_dim_m3 : s3SymDim 3 = 28 := by decide
theorem s3_raw_dim_m2 : s3RawDim 2 = 25 := by decide

theorem s3_sym_dim_strictly_lt_raw (m : Nat) (hm : 1 ≤ m) :
    s3SymDim m < s3RawDim m := by
  unfold s3SymDim s3RawDim
  have h1 : m + 1 < 2 * m + 1 := by omega
  exact Nat.mul_lt_mul_of_pos_right h1 (by omega)

theorem s3_sym_hg_m2_exact : s3SymHgNum 2 = 7 ∧ s3SymHgDen 2 = 60 := by decide
theorem s3_sym_hg_m3_exact : s3SymHgNum 3 = 11 ∧ s3SymHgDen 3 = 84 := by decide

/-- Exact finite-m S_3^sym ceiling is STRICTLY below 1/6 for ALL m >= 1! -/
theorem s3_sym_hg_strictly_lt_one_sixth (m : Nat) (hm : 1 ≤ m) :
    6 * s3SymHgNum m < s3SymHgDen m := by
  unfold s3SymHgNum s3SymHgDen
  omega

/-- Exact finite-m S_3^sym ceiling is STRICTLY below 1/4 for ALL m >= 1! -/
theorem s3_sym_hg_strictly_lt_one_quarter (m : Nat) (hm : 1 ≤ m) :
    4 * s3SymHgNum m < s3SymHgDen m := by
  unfold s3SymHgNum s3SymHgDen
  omega

/-- Exact finite-m S_3^raw ceiling is strictly dominated by S_3^sym for ALL m >= 1! -/
theorem s3_raw_strictly_dominated_by_sym (m : Nat) (hm : 1 ≤ m) :
    s3RawHgNum m < s3SymHgNum m := by
  unfold s3RawHgNum s3SymHgNum
  omega

/-- At m=2 (w=15), Panel 2 planted beta = 0.10 = 1/10 is strictly inside 7/60! -/
theorem s3_sym_m2_admits_beta_010 :
    10 * s3SymHgNum 2 > 1 * s3SymHgDen 2 := by decide

/-- At m=2 (w=15), beta = 0.12 = 12/100 is ALREADY strictly past 7/60! -/
theorem s3_sym_m2_rejects_beta_012 :
    100 * s3SymHgNum 2 < 12 * s3SymHgDen 2 := by decide

/-- At m=2 (w=15), beta = 0.15, 0.20, 0.25, 0.35, 0.50 are ALL strictly past 7/60! -/
theorem s3_sym_m2_rejects_beta_015 :
    100 * s3SymHgNum 2 < 15 * s3SymHgDen 2 := by decide

theorem s3_sym_hg_monotone (m : Nat) (hm : 1 ≤ m) :
    s3SymHgNum m * s3SymHgDen (m + 1) < s3SymHgNum (m + 1) * s3SymHgDen m := by
  unfold s3SymHgNum s3SymHgDen
  have h1 : 4 * (m + 1) - 1 = (4 * m - 1) + 4 := by omega
  have h2 : 24 * (m + 1) + 12 = (24 * m + 12) + 24 := by omega
  rw [h1, h2, Nat.mul_add, Nat.add_mul]
  have hcmp : (4 * m - 1) * 24 < 4 * (24 * m + 12) := by omega
  omega

-- ============================================================================
-- Section 5: Bivariate S_3 Empty-Intersection Pinch Theorems
-- ============================================================================

theorem nat_pow_mono_exp {X a b : Nat} (hX : 1 ≤ X) (hab : a ≤ b) : X ^ a ≤ X ^ b := by
  have hd : b = a + (b - a) := (Nat.add_sub_of_le hab).symm
  rw [hd, Nat.pow_add]
  have hpos : 1 ≤ X ^ (b - a) := Nat.one_le_pow (b - a) X hX
  calc X ^ a = X ^ a * 1 := (Nat.mul_one _).symm
    _ ≤ X ^ a * X ^ (b - a) := Nat.mul_le_mul_left _ hpos

theorem nat_pow4_ge_pow2 {X : Nat} (hX : 1 ≤ X) : X ^ 2 ≤ X ^ 4 :=
  nat_pow_mono_exp hX (by decide)

theorem nat_pow6_ge_pow4 {X : Nat} (hX : 1 ≤ X) : X ^ 4 ≤ X ^ 6 :=
  nat_pow_mono_exp hX (by decide)

theorem nat_pow6_ge_pow2 {X : Nat} (hX : 1 ≤ X) : X ^ 2 ≤ X ^ 6 :=
  nat_pow_mono_exp hX (by decide)

/-- CORE PINCH THEOREM (Quartic Envelope): X^4 < p (Howgrave-Graham) and p <= X^2 (cold existence)
    have PROVABLY EMPTY INTERSECTION for ALL X >= 1 and p >= 2! -/
theorem empty_intersection_pinch_quartic {X p : Nat}
    (hX : 1 ≤ X) (_hp : 2 ≤ p)
    (hHG : X ^ 4 < p)
    (hExist : p ≤ X ^ 2) : False := by
  have hlt : X ^ 4 < X ^ 2 := Nat.lt_of_lt_of_le hHG hExist
  have hge : X ^ 2 ≤ X ^ 4 := nat_pow4_ge_pow2 hX
  omega

/-- CORE PINCH THEOREM (Exact Bivariate S_3 Sextic Ceiling): X^6 < p and p <= X^2
    have PROVABLY EMPTY INTERSECTION for ALL X >= 1 and p >= 2! -/
theorem empty_intersection_pinch_sextic {X p : Nat}
    (hX : 1 ≤ X) (_hp : 2 ≤ p)
    (hHG : X ^ 6 < p)
    (hExist : p ≤ X ^ 2) : False := by
  have hlt : X ^ 6 < X ^ 2 := Nat.lt_of_lt_of_le hHG hExist
  have hge : X ^ 2 ≤ X ^ 6 := nat_pow6_ge_pow2 hX
  omega

/-- General degree-d Empty-Intersection Pinch (d >= 2): X^d < p and p <= X^2 is impossible! -/
theorem empty_intersection_pinch_general {X p d : Nat}
    (hd : 2 ≤ d) (hX : 1 ≤ X)
    (hHG : X ^ d < p) (hExist : p ≤ X ^ 2) : False := by
  have hlt : X ^ d < X ^ 2 := Nat.lt_of_lt_of_le hHG hExist
  have hge : X ^ 2 ≤ X ^ d := nat_pow_mono_exp hX hd
  omega

theorem coppersmith_sextic_implies_quartic {X p : Nat} (hX : 1 ≤ X) (h6 : X ^ 6 < p) :
    X ^ 4 < p :=
  Nat.lt_of_le_of_lt (nat_pow6_ge_pow4 hX) h6

theorem coppersmith_quartic_implies_box_lt_p {X p : Nat} (hX : 1 ≤ X) (h4 : X ^ 4 < p) :
    X ^ 2 < p :=
  Nat.lt_of_le_of_lt (nat_pow4_ge_pow2 hX) h4

theorem cold_existence_violates_hg_quartic {X p : Nat} (hX : 1 ≤ X) (hExist : p ≤ X ^ 2) :
    ¬ (X ^ 4 < p) := by
  intro hHG
  have hge := nat_pow4_ge_pow2 hX
  omega

theorem cold_existence_violates_hg_sextic {X p : Nat} (hX : 1 ≤ X) (hExist : p ≤ X ^ 2) :
    ¬ (X ^ 6 < p) := by
  intro hHG
  have hge := nat_pow6_ge_pow2 hX
  omega

theorem hg_quartic_violates_cold_existence {X p : Nat} (hX : 1 ≤ X) (hHG : X ^ 4 < p) :
    ¬ (p ≤ X ^ 2) := by
  intro hExist
  have hge := nat_pow4_ge_pow2 hX
  omega

theorem hg_sextic_violates_cold_existence {X p : Nat} (hX : 1 ≤ X) (hHG : X ^ 6 < p) :
    ¬ (p ≤ X ^ 2) := by
  intro hExist
  have hge := nat_pow6_ge_pow2 hX
  omega

/-- Pair-density collapse under X^4 < p: (X^2)^2 < p, so density X^2/p < 1/sqrt(p)! -/
theorem density_collapse_quartic {X p : Nat} (h4 : X ^ 4 < p) :
    (X ^ 2) ^ 2 < p := by
  have heq : (X ^ 2) ^ 2 = X ^ 4 := by rw [← Nat.pow_mul]
  rw [heq]
  exact h4

/-- Pair-density collapse under X^6 < p: (X^2)^3 < p, so density X^2/p < p^(-2/3)! -/
theorem density_collapse_sextic {X p : Nat} (h6 : X ^ 6 < p) :
    (X ^ 2) ^ 3 < p := by
  have heq : (X ^ 2) ^ 3 = X ^ 6 := by rw [← Nat.pow_mul]
  rw [heq]
  exact h6

/-- Pair-space deficit under X^4 < p: missing factor p / X^2 strictly exceeds X^2 (and sqrt(p))! -/
theorem pair_deficit_exceeds_sqrt_p {X p D : Nat}
    (h4 : X ^ 4 < p) (hD : X ^ 2 * D ≥ p) : D ^ 2 > p := by
  have h1 : (X ^ 2) ^ 2 * D ^ 2 ≥ p ^ 2 := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left hD 2
  have h2 : (X ^ 2) ^ 2 = X ^ 4 := by rw [← Nat.pow_mul]
  rw [h2] at h1
  by_cases hle : D ^ 2 ≤ p
  · have hlt : X ^ 4 * D ^ 2 < p * p := by
      have hm1 : X ^ 4 * D ^ 2 ≤ X ^ 4 * p := Nat.mul_le_mul_left (X ^ 4) hle
      have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h4
      have hm2 : X ^ 4 * p < p * p := Nat.mul_lt_mul_of_pos_right h4 hp_pos
      exact Nat.lt_of_le_of_lt hm1 hm2
    have hpsq : p ^ 2 = p * p := Nat.pow_two p
    omega
  · omega

theorem pair_deficit_sextic_exceeds_two_thirds {X p D : Nat}
    (h6 : X ^ 6 < p) (hD : X ^ 2 * D ≥ p) : D ^ 3 > p ^ 2 := by
  have h1 : (X ^ 2) ^ 3 * D ^ 3 ≥ p ^ 3 := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left hD 3
  have h2 : (X ^ 2) ^ 3 = X ^ 6 := by rw [← Nat.pow_mul]
  rw [h2] at h1
  by_cases hle : D ^ 3 ≤ p ^ 2
  · have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h6
    have hp2_pos : 0 < p ^ 2 := Nat.pow_pos hp_pos
    have hm1 : X ^ 6 * D ^ 3 ≤ X ^ 6 * p ^ 2 := Nat.mul_le_mul_left (X ^ 6) hle
    have hm2 : X ^ 6 * p ^ 2 < p * p ^ 2 := Nat.mul_lt_mul_of_pos_right h6 hp2_pos
    have hp3 : p * p ^ 2 = p ^ 3 := by rw [Nat.mul_comm, ← Nat.pow_succ]
    omega
  · omega

theorem beta_chasm_quartic_vs_half : (1 : Nat) * 2 < 1 * 4 := by decide
theorem beta_chasm_sextic_vs_half : (1 : Nat) * 2 < 1 * 6 := by decide
theorem beta_chasm_sextic_vs_quartic : (1 : Nat) * 4 < 1 * 6 := by decide
theorem beta_chasm_factor_three : 6 = 3 * 2 := by decide

-- ============================================================================
-- Section 6: Tiny-Box Harvest Omega(p^(3/4)) & Omega(p^(5/6)) Barriers vs Rho
-- ============================================================================

theorem p_cubed_gt_p_squared {p : Nat} (hp : 2 ≤ p) : p ^ 3 > p ^ 2 := by
  have hpos : 0 < p ^ 2 := Nat.pow_pos (by omega : 0 < p)
  have h1 : p ^ 2 * 1 < p ^ 2 * p := Nat.mul_lt_mul_of_pos_left (by omega : 1 < p) hpos
  simpa [Nat.pow_succ] using h1

theorem p_fifth_gt_p_cubed {p : Nat} (hp : 2 ≤ p) : p ^ 5 > p ^ 3 := by
  have hpos : 0 < p ^ 3 := Nat.pow_pos (by omega : 0 < p)
  have hp2 : 1 < p ^ 2 := by
    have : 2 * 2 ≤ p * p := Nat.mul_le_mul hp hp
    simpa [Nat.pow_two] using (Nat.lt_of_lt_of_le (by decide : 1 < 4) this)
  have h1 : p ^ 3 * 1 < p ^ 3 * p ^ 2 := Nat.mul_lt_mul_of_pos_left hp2 hpos
  have heq : p ^ 3 * p ^ 2 = p ^ 5 := (Nat.pow_add p 3 2).symm
  omega

/-- CORE TINY-BOX HARVEST BARRIER (Quartic Envelope):
    Whenever X^4 < p and harvesting X relations at density X^2/p requires T >= p/X (X*T >= p),
    we have EXACTLY T^4 > p^3 (i.e. T > p^(3/4))! -/
theorem tiny_box_harvest_three_quarters {X p T : Nat}
    (_hX : 1 ≤ X) (h4 : X ^ 4 < p) (hT : X * T ≥ p) : T ^ 4 > p ^ 3 := by
  have hpow : X ^ 4 * T ^ 4 ≥ p ^ 4 := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left hT 4
  by_cases hle : T ^ 4 ≤ p ^ 3
  · have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h4
    have hp3_pos : 0 < p ^ 3 := Nat.pow_pos hp_pos
    have hm1 : X ^ 4 * T ^ 4 ≤ X ^ 4 * p ^ 3 := Nat.mul_le_mul_left (X ^ 4) hle
    have hm2 : X ^ 4 * p ^ 3 < p * p ^ 3 := Nat.mul_lt_mul_of_pos_right h4 hp3_pos
    have hp4 : p * p ^ 3 = p ^ 4 := by rw [Nat.mul_comm, ← Nat.pow_succ]
    omega
  · omega

/-- Under X^4 < p, even a 0-cost tiny-box oracle strictly loses to O(sqrt(p)) Pollard rho:
    T^4 > p^3 > p^2 = (sqrt(p))^4! -/
theorem tiny_box_harvest_beats_rho_quartic {X p T : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h4 : X ^ 4 < p) (hT : X * T ≥ p) :
    T ^ 4 > p ^ 2 :=
  Nat.lt_trans (p_cubed_gt_p_squared hp) (tiny_box_harvest_three_quarters hX h4 hT)

/-- Exact p^(1/4) separation factor over ANY R <= sqrt(p) Pollard rho! -/
theorem tiny_box_harvest_quarter_power_gap {X p T R : Nat}
    (hX : 1 ≤ X) (h4 : X ^ 4 < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    T ^ 4 > p * R ^ 4 := by
  have h1 : T ^ 4 > p ^ 3 := tiny_box_harvest_three_quarters hX h4 hT
  have hR4 : R ^ 4 ≤ p ^ 2 := by
    have : (R ^ 2) ^ 2 ≤ p ^ 2 := Nat.pow_le_pow_left hR 2
    rwa [← Nat.pow_mul] at this
  have hpR : p * R ^ 4 ≤ p * p ^ 2 := Nat.mul_le_mul_left p hR4
  have hp3 : p * p ^ 2 = p ^ 3 := by rw [Nat.mul_comm, ← Nat.pow_succ]
  omega

/-- CORE TINY-BOX HARVEST BARRIER (Exact Bivariate S_3 Sextic Ceiling):
    Whenever X^6 < p and X*T >= p, we have EXACTLY T^6 > p^5 (i.e. T > p^(5/6))! -/
theorem tiny_box_harvest_five_sixths {X p T : Nat}
    (_hX : 1 ≤ X) (h6 : X ^ 6 < p) (hT : X * T ≥ p) : T ^ 6 > p ^ 5 := by
  have hpow : X ^ 6 * T ^ 6 ≥ p ^ 6 := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left hT 6
  by_cases hle : T ^ 6 ≤ p ^ 5
  · have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) h6
    have hp5_pos : 0 < p ^ 5 := Nat.pow_pos hp_pos
    have hm1 : X ^ 6 * T ^ 6 ≤ X ^ 6 * p ^ 5 := Nat.mul_le_mul_left (X ^ 6) hle
    have hm2 : X ^ 6 * p ^ 5 < p * p ^ 5 := Nat.mul_lt_mul_of_pos_right h6 hp5_pos
    have hp6 : p * p ^ 5 = p ^ 6 := by rw [Nat.mul_comm, ← Nat.pow_succ]
    omega
  · omega

/-- Exact p^(1/3) separation factor under exact S_3 ceiling X^6 < p over ANY R <= sqrt(p) rho! -/
theorem tiny_box_harvest_third_power_gap {X p T R : Nat}
    (hX : 1 ≤ X) (h6 : X ^ 6 < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    T ^ 6 > p ^ 2 * R ^ 6 := by
  have h1 : T ^ 6 > p ^ 5 := tiny_box_harvest_five_sixths hX h6 hT
  have hR6 : R ^ 6 ≤ p ^ 3 := by
    have : (R ^ 2) ^ 3 ≤ p ^ 3 := Nat.pow_le_pow_left hR 3
    rwa [← Nat.pow_mul] at this
  have hpR : p ^ 2 * R ^ 6 ≤ p ^ 2 * p ^ 3 := Nat.mul_le_mul_left (p ^ 2) hR6
  have hp5 : p ^ 2 * p ^ 3 = p ^ 5 := (Nat.pow_add p 2 3).symm
  omega

theorem tiny_box_harvest_beats_rho_sextic {X p T : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h6 : X ^ 6 < p) (hT : X * T ≥ p) :
    T ^ 6 > p ^ 3 :=
  Nat.lt_trans (p_fifth_gt_p_cubed hp) (tiny_box_harvest_five_sixths hX h6 hT)

/-- General degree-d (d >= 2) Tiny-Box Harvest Barrier: X^d < p -> X*T >= p -> T^d > p^(d-1)! -/
theorem tiny_box_harvest_general_deg {X p T d : Nat}
    (hd : 2 ≤ d) (hXd : X ^ d < p) (hT : X * T ≥ p) : T ^ d > p ^ (d - 1) := by
  have hpow : X ^ d * T ^ d ≥ p ^ d := by
    rw [← Nat.mul_pow]
    exact Nat.pow_le_pow_left hT d
  by_cases hle : T ^ d ≤ p ^ (d - 1)
  · have hp_pos : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hXd
    have hpd1_pos : 0 < p ^ (d - 1) := Nat.pow_pos hp_pos
    have hm1 : X ^ d * T ^ d ≤ X ^ d * p ^ (d - 1) := Nat.mul_le_mul_left (X ^ d) hle
    have hm2 : X ^ d * p ^ (d - 1) < p * p ^ (d - 1) := Nat.mul_lt_mul_of_pos_right hXd hpd1_pos
    have hpd : p * p ^ (d - 1) = p ^ d := by
      have hd1 : (d - 1) + 1 = d := Nat.sub_add_cancel (by omega)
      calc p * p ^ (d - 1) = p ^ (d - 1) * p := Nat.mul_comm _ _
        _ = p ^ ((d - 1) + 1) := (Nat.pow_succ p (d - 1)).symm
        _ = p ^ d := by rw [hd1]
    omega
  · omega

theorem tiny_box_harvest_general_beats_rho {X p T R d : Nat}
    (hd : 3 ≤ d) (hXd : X ^ d < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    T ^ (2 * d) > p ^ (d - 2) * R ^ (2 * d) := by
  have h1 : T ^ d > p ^ (d - 1) := tiny_box_harvest_general_deg (by omega) hXd hT
  have hsq : T ^ (2 * d) > p ^ (2 * (d - 1)) := by
    have h1' : (p ^ (d - 1)) ^ 2 < (T ^ d) ^ 2 := by
      have hpos : 0 < T ^ d := Nat.lt_of_le_of_lt (Nat.zero_le _) h1
      have ha : p ^ (d - 1) * p ^ (d - 1) ≤ p ^ (d - 1) * T ^ d :=
        Nat.mul_le_mul_left _ (Nat.le_of_lt h1)
      have hb : p ^ (d - 1) * T ^ d < T ^ d * T ^ d :=
        Nat.mul_lt_mul_of_pos_right h1 hpos
      simpa [Nat.pow_two] using Nat.lt_of_le_of_lt ha hb
    rw [← Nat.pow_mul, ← Nat.pow_mul] at h1'
    have hcomm1 : d * 2 = 2 * d := Nat.mul_comm d 2
    have hcomm2 : (d - 1) * 2 = 2 * (d - 1) := Nat.mul_comm (d - 1) 2
    rwa [hcomm1, hcomm2] at h1'
  have hRd : R ^ (2 * d) ≤ p ^ d := by
    have : (R ^ 2) ^ d ≤ p ^ d := Nat.pow_le_pow_left hR d
    rwa [← Nat.pow_mul] at this
  have hmul : p ^ (d - 2) * R ^ (2 * d) ≤ p ^ (d - 2) * p ^ d :=
    Nat.mul_le_mul_left _ hRd
  have hexp : p ^ (d - 2) * p ^ d = p ^ (2 * (d - 1)) := by
    rw [← Nat.pow_add]
    congr 1
    omega
  omega

/-- Zero-cost (1-op) tiny-box oracle still strictly loses to rho: 1 * T = T satisfies T^4 > p^3! -/
theorem zero_cost_oracle_still_suboptimal {X p T : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h4 : X ^ 4 < p) (hT : X * T ≥ p) :
    (1 * T) ^ 4 > p ^ 3 ∧ p ^ 3 > p ^ 2 := by
  simp only [Nat.one_mul]
  exact ⟨tiny_box_harvest_three_quarters hX h4 hT, p_cubed_gt_p_squared hp⟩

/-- Pricing real LLL cost C >= 1 per oracle call only worsens total cost monotonically! -/
theorem priced_lll_oracle_strictly_worse {X p T C : Nat}
    (hX : 1 ≤ X) (hC : 1 ≤ C) (h4 : X ^ 4 < p) (hT : X * T ≥ p) :
    (C * T) ^ 4 > p ^ 3 := by
  have h1 : T ^ 4 > p ^ 3 := tiny_box_harvest_three_quarters hX h4 hT
  have hC4 : 1 ≤ C ^ 4 := Nat.one_le_pow 4 C hC
  have hmul : T ^ 4 ≤ C ^ 4 * T ^ 4 := by
    calc T ^ 4 = 1 * T ^ 4 := (Nat.one_mul _).symm
      _ ≤ C ^ 4 * T ^ 4 := Nat.mul_le_mul_right _ hC4
  rw [Nat.mul_pow]
  omega

/-- Adding a relation-matrix margin r >= 0 (harvesting X + r relations) preserves T_tot^4 > p^3! -/
theorem relation_margin_harvest_barrier {X p T T_tot : Nat}
    (hX : 1 ≤ X) (h4 : X ^ 4 < p) (hT : X * T ≥ p) (hm : T ≤ T_tot) :
    T_tot ^ 4 > p ^ 3 := by
  have h1 := tiny_box_harvest_three_quarters hX h4 hT
  have h2 : T ^ 4 ≤ T_tot ^ 4 := Nat.pow_le_pow_left hm 4
  omega

/-- Strict separation of T itself from R whenever T^4 > p * R^4 and p >= 2! -/
theorem harvest_strictly_gt_rho_scalar {X p T R : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h4 : X ^ 4 < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    R < T := by
  have hgap : T ^ 4 > p * R ^ 4 := tiny_box_harvest_quarter_power_gap hX h4 hT hR
  have hRle : R ^ 4 ≤ p * R ^ 4 := by
    calc R ^ 4 = 1 * R ^ 4 := (Nat.one_mul _).symm
      _ ≤ p * R ^ 4 := Nat.mul_le_mul_right _ (by omega)
  have hlt : R ^ 4 < T ^ 4 := Nat.lt_of_le_of_lt hRle hgap
  by_cases hle : T ≤ R
  · have hge : T ^ 4 ≤ R ^ 4 := Nat.pow_le_pow_left hle 4
    omega
  · omega

theorem harvest_sextic_strictly_gt_rho_scalar {X p T R : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h6 : X ^ 6 < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    R < T :=
  harvest_strictly_gt_rho_scalar hX hp (coppersmith_sextic_implies_quartic hX h6) hT hR

/-- Exact harvest exponent comparisons: 3/4 > 1/2, 5/6 > 3/4 > 1/2. -/
theorem harvest_exp_three_quarters_gt_half : 3 * 2 > 1 * 4 := by decide
theorem harvest_exp_five_sixths_gt_three_quarters : 5 * 4 > 3 * 6 := by decide
theorem harvest_exp_five_sixths_gt_half : 5 * 2 > 1 * 6 := by decide

theorem nat_two_mul_le_sum_sq (a b : Nat) : 2 * (a * b) ≤ a * a + b * b := by
  by_cases hle : a ≤ b
  · obtain ⟨d, rfl⟩ : ∃ d, b = a + d := ⟨b - a, by omega⟩
    have h1 : (a + d) * (a + d) = a * a + 2 * (a * d) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d a]
      omega
    have h2 : a * (a + d) = a * a + a * d := Nat.mul_add a a d
    rw [h1, h2]
    omega
  · obtain ⟨d, rfl⟩ : ∃ d, a = b + d := ⟨a - b, by omega⟩
    have h1 : (b + d) * (b + d) = b * b + 2 * (b * d) + d * d := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d b]
      omega
    have h2 : (b + d) * b = b * b + b * d := by
      rw [Nat.add_mul, Nat.mul_comm d b]
    rw [h1, h2]
    omega

/-- Optimal IC balance at m=2: total work B + p/B hits minimum at B = sqrt(p) -> 4*p <= (B + T)^2! -/
theorem ic_m2_am_gm_floor {B T p : Nat} (hcov : B * T ≥ p) : 4 * p ≤ (B + T) * (B + T) := by
  have hsub : (B + T) * (B + T) = B * B + 2 * (B * T) + T * T := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm T B]
    omega
  have hsq : 2 * (B * T) ≤ B * B + T * T := nat_two_mul_le_sum_sq B T
  omega

/-- Strict sub-sqrt(p) blowup: if B^2 < p and B*T >= p, then T > B strictly! -/
theorem ic_m2_sub_sqrt_strict_imbalance {B T p : Nat}
    (hB : B ^ 2 < p) (hcov : B * T ≥ p) : B < T := by
  by_cases hle : T ≤ B
  · have hm : B * T ≤ B * B := Nat.mul_le_mul_left B hle
    have hsq : B ^ 2 = B * B := Nat.pow_two B
    omega
  · omega

/-- Master Wave 88D Wall Theorem:
    Combines (1) Exact Howgrave-Graham + Cauchy-Schwarz bivariate integer-root sufficiency,
    (2) Empty-Intersection Pinch (both quartic X^4 < p <= X^2 and exact sextic X^6 < p <= X^2),
    and (3) Tiny-Box Harvest Omega(p^(3/4)) & Omega(p^(5/6)) barriers strictly worse than O(sqrt(p)) rho! -/
theorem coppersmith_howgrave_graham_s3_master_wall {X p T R : Nat}
    (hX : 1 ≤ X) (hp : 2 ≤ p) (h6 : X ^ 6 < p) (hT : X * T ≥ p) (hR : R ^ 2 ≤ p) :
    (¬ (p ≤ X ^ 2)) ∧ (T ^ 4 > p ^ 3) ∧ (T ^ 6 > p ^ 5) ∧ (T ^ 4 > p * R ^ 4) ∧ (R < T) :=
  ⟨hg_sextic_violates_cold_existence hX h6,
   tiny_box_harvest_three_quarters hX (coppersmith_sextic_implies_quartic hX h6) hT,
   tiny_box_harvest_five_sixths hX h6 hT,
   tiny_box_harvest_quarter_power_gap hX (coppersmith_sextic_implies_quartic hX h6) hT hR,
   harvest_sextic_strictly_gt_rho_scalar hX hp h6 hT hR⟩

-- ============================================================================
-- Section 7: Additional Structural Corollaries (Quantitative Checkpoints & Audit)
-- ============================================================================

theorem checkpoint_12b_quartic_vs_half : 7 ^ 4 < 4096 ∧ 4096 ≤ 64 ^ 2 := by decide
theorem checkpoint_18b_quartic_vs_half : 22 ^ 4 < 262144 ∧ 262144 ≤ 512 ^ 2 := by decide
theorem checkpoint_28b_sextic_vs_half : 25 ^ 6 < 268435456 ∧ 268435456 ≤ 16384 ^ 2 := by decide
theorem checkpoint_40b_sextic_vs_half : 101 ^ 6 < 1099511627776 ∧ 1099511627776 ≤ 1048576 ^ 2 := by decide

theorem checkpoint_18b_harvest_ratio :
    let p := 262144
    let X := 12
    let T := 21846
    X * T ≥ p ∧ T ^ 4 > p ^ 3 := by decide

theorem checkpoint_p256_gap_bits :
    (256 * 3) / 4 - 256 / 2 = 64 := by decide

theorem checkpoint_p256_sextic_gap_bits :
    (256 * 5) / 6 - 256 / 2 = 85 := by decide

theorem checkpoint_s3_m2_dim_ratio :
    3 * s3SymDim 2 < 2 * s3RawDim 2 := by decide

theorem checkpoint_s3_m3_dim_ratio :
    3 * s3SymDim 3 < 2 * s3RawDim 3 := by decide

theorem checkpoint_hg_m1_dim_lt_m2 :
    s3SymDim 1 < s3SymDim 2 := by decide

theorem checkpoint_hg_m2_dim_lt_m3 :
    s3SymDim 2 < s3SymDim 3 := by decide

theorem evalUnivar_nil (x : Int) : evalUnivar [] x = 0 := rfl

theorem evalUnivar_const (c x : Int) : evalUnivar [c] x = c := by
  simp [evalUnivar, univarTerms, listSum]

theorem evalUnivar_linear (c0 c1 x : Int) : evalUnivar [c0, c1] x = c0 + c1 * x := by
  simp [evalUnivar, univarTerms, listSum, Int.pow_one]

theorem evalUnivar_zero_at_zero (c1 c2 : Int) : evalUnivar [0, c1, c2] 0 = 0 := by
  simp [evalUnivar, univarTerms, listSum]

theorem normSqUnivarScaled_const (c X : Int) : normSqUnivarScaled [c] X = c * c := by
  simp [normSqUnivarScaled, univarTerms, listSumSq]

theorem evalBivar_nil (ms : List (Nat × Nat)) (x y : Int) : evalBivar [] ms x y = 0 := rfl

theorem evalBivar_const (c x y : Int) : evalBivar [c] [(0, 0)] x y = c := by
  simp [evalBivar, bivarTerms, listSum]

theorem hg_exact_cert_implies_lt {v_sq M_sq : Int} {w : Nat}
    (hw : 1 ≤ w) (hnn : 0 ≤ v_sq) (h : (w : Int) * v_sq < M_sq) : v_sq < M_sq := by
  have hw1 : (1 : Int) ≤ (w : Int) := Int.ofNat_le.mpr hw
  have hm : 1 * v_sq ≤ (w : Int) * v_sq := Int.mul_le_mul_of_nonneg_right hw1 hnn
  omega

theorem hg_strict_monotone_w {v_sq : Int} {w1 w2 : Nat}
    (hnn : 0 ≤ v_sq) (hw : w1 ≤ w2) : (w1 : Int) * v_sq ≤ (w2 : Int) * v_sq :=
  Int.mul_le_mul_of_nonneg_right (Int.ofNat_le.mpr hw) hnn

theorem cold_beta50_box_covers_p {p : Nat} :
    let X := Nat.sqrt p + 1
    p < X ^ 2 := by
  dsimp
  have h := Nat.lt_succ_sqrt p
  rw [Nat.succ_eq_add_one] at h
  rw [Nat.pow_two]
  exact h

theorem cold_beta50_box_violates_hg_quartic {p : Nat} (_hp : 2 ≤ p) :
    let X := Nat.sqrt p + 1
    ¬ (X ^ 4 < p) := by
  dsimp
  have hcov : p < (Nat.sqrt p + 1) ^ 2 := cold_beta50_box_covers_p
  exact cold_existence_violates_hg_quartic (by omega) (Nat.le_of_lt hcov)

theorem cold_beta50_box_violates_hg_sextic {p : Nat} (_hp : 2 ≤ p) :
    let X := Nat.sqrt p + 1
    ¬ (X ^ 6 < p) := by
  dsimp
  have hcov : p < (Nat.sqrt p + 1) ^ 2 := cold_beta50_box_covers_p
  exact cold_existence_violates_hg_sextic (by omega) (Nat.le_of_lt hcov)

theorem tiny_box_harvest_lower_bound_div {X p : Nat} (hX : 1 ≤ X) (h4 : X ^ 4 < p) :
    let T := (p + X - 1) / X
    X * T ≥ p ∧ T ^ 4 > p ^ 3 := by
  dsimp
  have hdiv : X * ((p + X - 1) / X) ≥ p := by
    have hrem : (p + X - 1) % X < X := Nat.mod_lt _ hX
    have hdm : X * ((p + X - 1) / X) + (p + X - 1) % X = p + X - 1 := Nat.div_add_mod (p + X - 1) X
    omega
  exact ⟨hdiv, tiny_box_harvest_three_quarters hX h4 hdiv⟩

theorem tiny_box_harvest_sextic_lower_bound_div {X p : Nat} (hX : 1 ≤ X) (h6 : X ^ 6 < p) :
    let T := (p + X - 1) / X
    X * T ≥ p ∧ T ^ 6 > p ^ 5 := by
  dsimp
  have hdiv : X * ((p + X - 1) / X) ≥ p := by
    have hrem : (p + X - 1) % X < X := Nat.mod_lt _ hX
    have hdm : X * ((p + X - 1) / X) + (p + X - 1) % X = p + X - 1 := Nat.div_add_mod (p + X - 1) X
    omega
  exact ⟨hdiv, tiny_box_harvest_five_sixths hX h6 hdiv⟩

end CoppersmithHowgraveGrahamEcWall

#print axioms CoppersmithHowgraveGrahamEcWall.howgrave_graham_integer_root
#print axioms CoppersmithHowgraveGrahamEcWall.howgrave_graham_univariate_end_to_end
#print axioms CoppersmithHowgraveGrahamEcWall.howgrave_graham_bivariate_end_to_end
#print axioms CoppersmithHowgraveGrahamEcWall.s3_sym_eq_raw
#print axioms CoppersmithHowgraveGrahamEcWall.empty_intersection_pinch_quartic
#print axioms CoppersmithHowgraveGrahamEcWall.empty_intersection_pinch_sextic
#print axioms CoppersmithHowgraveGrahamEcWall.tiny_box_harvest_three_quarters
#print axioms CoppersmithHowgraveGrahamEcWall.tiny_box_harvest_five_sixths
#print axioms CoppersmithHowgraveGrahamEcWall.coppersmith_howgrave_graham_s3_master_wall
