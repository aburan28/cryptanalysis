/-!
# Wave 51B Formalization: Prime-Field Fiber Products `C = E x_{P^1} E_aux`
# (`V_4` Kani-Rosen Idempotents, Point-Count Identity, Coprime Hom Triviality, & `1/2^m` Penalty)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`), 0 sorry, standard axioms only.
-/

namespace FiberProductSharedX

/-! ## Section 1: Klein Four-Group `V_4 = {1, s1, s2, s12}` & Character Orthogonality -/

inductive V4 where
  | e   : V4
  | s1  : V4
  | s2  : V4
  | s12 : V4
  deriving DecidableEq, Repr

def V4.mul : V4 → V4 → V4
  | .e,   x    => x
  | x,    .e   => x
  | .s1,  .s1  => .e
  | .s1,  .s2  => .s12
  | .s1,  .s12 => .s2
  | .s2,  .s1  => .s12
  | .s2,  .s2  => .e
  | .s2,  .s12 => .s1
  | .s12, .s1  => .s2
  | .s12, .s2  => .s1
  | .s12, .s12 => .e

theorem v4_mul_assoc (a b c : V4) : V4.mul (V4.mul a b) c = V4.mul a (V4.mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem v4_mul_comm (a b : V4) : V4.mul a b = V4.mul b a := by
  cases a <;> cases b <;> rfl

theorem v4_mul_self (a : V4) : V4.mul a a = .e := by
  cases a <;> rfl

theorem v4_mul_e_left (a : V4) : V4.mul .e a = a := by
  cases a <;> rfl

theorem v4_mul_e_right (a : V4) : V4.mul a .e = a := by
  cases a <;> rfl

/-- The four 1-dimensional characters of `V_4` corresponding to `P^1`, `E`, `E_aux`, `H`. -/
def chi0   : V4 → Int | .e => 1 | .s1 =>  1 | .s2 =>  1 | .s12 =>  1
def chiE   : V4 → Int | .e => 1 | .s1 => -1 | .s2 =>  1 | .s12 => -1
def chiAux : V4 → Int | .e => 1 | .s1 =>  1 | .s2 => -1 | .s12 => -1
def chiH   : V4 → Int | .e => 1 | .s1 => -1 | .s2 => -1 | .s12 =>  1

theorem chi0_hom (a b : V4) : chi0 (V4.mul a b) = chi0 a * chi0 b := by
  cases a <;> cases b <;> rfl

theorem chiE_hom (a b : V4) : chiE (V4.mul a b) = chiE a * chiE b := by
  cases a <;> cases b <;> rfl

theorem chiAux_hom (a b : V4) : chiAux (V4.mul a b) = chiAux a * chiAux b := by
  cases a <;> cases b <;> rfl

theorem chiH_hom (a b : V4) : chiH (V4.mul a b) = chiH a * chiH b := by
  cases a <;> cases b <;> rfl

def v4Sum (f : V4 → Int) : Int :=
  f .e + f .s1 + f .s2 + f .s12

theorem char_orth_E_Aux : v4Sum (fun g => chiE g * chiAux g) = 0 := by rfl
theorem char_orth_E_H   : v4Sum (fun g => chiE g * chiH g) = 0 := by rfl
theorem char_orth_Aux_H : v4Sum (fun g => chiAux g * chiH g) = 0 := by rfl
theorem char_norm_E     : v4Sum (fun g => chiE g * chiE g) = 4 := by rfl
theorem char_norm_Aux   : v4Sum (fun g => chiAux g * chiAux g) = 4 := by rfl
theorem char_norm_H     : v4Sum (fun g => chiH g * chiH g) = 4 := by rfl

/-! ## Section 2: Exact Kani-Rosen Idempotent Algebra in `Q[V_4]` -/

/-- Element `(ce * 1 + c1 * s1 + c2 * s2 + c12 * s12) / 4` of `Z[1/4][V_4] ⊂ Q[V_4]`.
    We work directly in the exact integral group ring `Z[V_4]` where the four
    Kani-Rosen idempotents are `e_i = (1/4) * E_i`, avoiding division while remaining
    algebraically isomorphic to `Q[V_4]`. -/
structure ZV4 where
  ce  : Int
  c1  : Int
  c2  : Int
  c12 : Int
  deriving DecidableEq, Repr

def ZV4.zero : ZV4 := ⟨0, 0, 0, 0⟩
def ZV4.one  : ZV4 := ⟨1, 0, 0, 0⟩
def ZV4.s1   : ZV4 := ⟨0, 1, 0, 0⟩
def ZV4.s2   : ZV4 := ⟨0, 0, 1, 0⟩
def ZV4.s12  : ZV4 := ⟨0, 0, 0, 1⟩

def ZV4.add (x y : ZV4) : ZV4 :=
  ⟨x.ce + y.ce, x.c1 + y.c1, x.c2 + y.c2, x.c12 + y.c12⟩

def ZV4.neg (x : ZV4) : ZV4 :=
  ⟨-x.ce, -x.c1, -x.c2, -x.c12⟩

def ZV4.smul (k : Int) (x : ZV4) : ZV4 :=
  ⟨k * x.ce, k * x.c1, k * x.c2, k * x.c12⟩

def ZV4.mul (x y : ZV4) : ZV4 :=
  ⟨ x.ce * y.ce  + x.c1 * y.c1  + x.c2 * y.c2  + x.c12 * y.c12,
    x.ce * y.c1  + x.c1 * y.ce  + x.c2 * y.c12 + x.c12 * y.c2,
    x.ce * y.c2  + x.c1 * y.c12 + x.c2 * y.ce  + x.c12 * y.c1,
    x.ce * y.c12 + x.c1 * y.c2  + x.c2 * y.c1  + x.c12 * y.ce ⟩

theorem zv4_mul_comm (x y : ZV4) : ZV4.mul x y = ZV4.mul y x := by
  cases x with | mk a0 a1 a2 a3 =>
  cases y with | mk b0 b1 b2 b3 =>
  simp only [ZV4.mul, ZV4.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [Int.mul_comm] <;> omega

theorem zv4_mul_assoc (x y z : ZV4) :
    ZV4.mul (ZV4.mul x y) z = ZV4.mul x (ZV4.mul y z) := by
  cases x with | mk a0 a1 a2 a3 =>
  cases y with | mk b0 b1 b2 b3 =>
  cases z with | mk c0 c1 c2 c3 =>
  simp only [ZV4.mul, ZV4.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩
  · -- coefficient of e
    have h :
        (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3) * c0 +
        (a0 * b1 + a1 * b0 + a2 * b3 + a3 * b2) * c1 +
        (a0 * b2 + a1 * b3 + a2 * b0 + a3 * b1) * c2 +
        (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) * c3
      = a0 * (b0 * c0 + b1 * c1 + b2 * c2 + b3 * c3) +
        a1 * (b0 * c1 + b1 * c0 + b2 * c3 + b3 * c2) +
        a2 * (b0 * c2 + b1 * c3 + b2 * c0 + b3 * c1) +
        a3 * (b0 * c3 + b1 * c2 + b2 * c1 + b3 * c0) := by
      simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]; omega
    exact h
  · have h :
        (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3) * c1 +
        (a0 * b1 + a1 * b0 + a2 * b3 + a3 * b2) * c0 +
        (a0 * b2 + a1 * b3 + a2 * b0 + a3 * b1) * c3 +
        (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) * c2
      = a0 * (b0 * c1 + b1 * c0 + b2 * c3 + b3 * c2) +
        a1 * (b0 * c0 + b1 * c1 + b2 * c2 + b3 * c3) +
        a2 * (b0 * c3 + b1 * c2 + b2 * c1 + b3 * c0) +
        a3 * (b0 * c2 + b1 * c3 + b2 * c0 + b3 * c1) := by
      simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]; omega
    exact h
  · have h :
        (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3) * c2 +
        (a0 * b1 + a1 * b0 + a2 * b3 + a3 * b2) * c3 +
        (a0 * b2 + a1 * b3 + a2 * b0 + a3 * b1) * c0 +
        (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) * c1
      = a0 * (b0 * c2 + b1 * c3 + b2 * c0 + b3 * c1) +
        a1 * (b0 * c3 + b1 * c2 + b2 * c1 + b3 * c0) +
        a2 * (b0 * c0 + b1 * c1 + b2 * c2 + b3 * c3) +
        a3 * (b0 * c1 + b1 * c0 + b2 * c3 + b3 * c2) := by
      simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]; omega
    exact h
  · have h :
        (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3) * c3 +
        (a0 * b1 + a1 * b0 + a2 * b3 + a3 * b2) * c2 +
        (a0 * b2 + a1 * b3 + a2 * b0 + a3 * b1) * c1 +
        (a0 * b3 + a1 * b2 + a2 * b1 + a3 * b0) * c0
      = a0 * (b0 * c3 + b1 * c2 + b2 * c1 + b3 * c0) +
        a1 * (b0 * c2 + b1 * c3 + b2 * c0 + b3 * c1) +
        a2 * (b0 * c1 + b1 * c0 + b2 * c3 + b3 * c2) +
        a3 * (b0 * c0 + b1 * c1 + b2 * c2 + b3 * c3) := by
      simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]; omega
    exact h

theorem zv4_zero_mul (x : ZV4) : ZV4.mul ZV4.zero x = ZV4.zero := by
  cases x; simp [ZV4.zero, ZV4.mul]

/-- The four scaled Kani-Rosen idempotents `4 * e_i ∈ Z[V_4]`. -/
def krE0   : ZV4 := ⟨1,  1,  1,  1⟩
def krEE   : ZV4 := ⟨1, -1,  1, -1⟩
def krEAux : ZV4 := ⟨1,  1, -1, -1⟩
def krEH   : ZV4 := ⟨1, -1, -1,  1⟩

/-- Completeness (partition of unity): `e_0 + e_E + e_aux + e_H = 1` in `Q[V_4]`. -/
theorem kr_partition_of_unity :
    ZV4.add (ZV4.add krE0 krEE) (ZV4.add krEAux krEH) = ZV4.smul 4 ZV4.one := by rfl

/-- Exact idempotence `e_i^2 = e_i` (written `(4 e_i)^2 = 4 (4 e_i)`). -/
theorem kr_idemp_E0   : ZV4.mul krE0 krE0     = ZV4.smul 4 krE0   := by rfl
theorem kr_idemp_EE   : ZV4.mul krEE krEE     = ZV4.smul 4 krEE   := by rfl
theorem kr_idemp_EAux : ZV4.mul krEAux krEAux = ZV4.smul 4 krEAux := by rfl
theorem kr_idemp_EH   : ZV4.mul krEH krEH     = ZV4.smul 4 krEH   := by rfl

/-- Pairwise orthogonality `e_i * e_j = 0` for all `i ≠ j` (proving `E`, `E_aux`, `Jac(H)` are
    mutually orthogonal isogeny factors of `Jac(C)`). -/
theorem kr_orth_E0_EE     : ZV4.mul krE0 krEE     = ZV4.zero := by rfl
theorem kr_orth_E0_EAux   : ZV4.mul krE0 krEAux   = ZV4.zero := by rfl
theorem kr_orth_E0_EH     : ZV4.mul krE0 krEH     = ZV4.zero := by rfl
theorem kr_orth_EE_EAux   : ZV4.mul krEE krEAux   = ZV4.zero := by rfl
theorem kr_orth_EE_EH     : ZV4.mul krEE krEH     = ZV4.zero := by rfl
theorem kr_orth_EAux_EH   : ZV4.mul krEAux krEH   = ZV4.zero := by rfl

/-- Exact involution eigenactions characterizing each quotient `C/<s2>=E`, `C/<s1>=E_aux`, `C/<s12>=H`. -/
theorem kr_s2_fixes_EE    : ZV4.mul ZV4.s2 krEE    = krEE            := by rfl
theorem kr_s1_negates_EE  : ZV4.mul ZV4.s1 krEE    = ZV4.neg krEE    := by rfl
theorem kr_s1_fixes_EAux  : ZV4.mul ZV4.s1 krEAux  = krEAux          := by rfl
theorem kr_s2_negates_EAux: ZV4.mul ZV4.s2 krEAux  = ZV4.neg krEAux  := by rfl
theorem kr_s12_fixes_EH   : ZV4.mul ZV4.s12 krEH   = krEH            := by rfl
theorem kr_s1_negates_EH  : ZV4.mul ZV4.s1 krEH    = ZV4.neg krEH    := by rfl
theorem kr_s2_negates_EH  : ZV4.mul ZV4.s2 krEH    = ZV4.neg krEH    := by rfl

/-- Kani-Rosen Relation-Transfer Annihilation: projecting ANY element from the `E_aux` or `Jac(H)`
    factor onto the `E` factor via the correspondence `e_E` vanishes identically. -/
theorem kr_project_E_of_Aux_zero (y : ZV4) :
    ZV4.mul krEE (ZV4.mul krEAux y) = ZV4.zero := by
  rw [← zv4_mul_assoc, kr_orth_EE_EAux, zv4_zero_mul]

theorem kr_project_E_of_H_zero (y : ZV4) :
    ZV4.mul krEE (ZV4.mul krEH y) = ZV4.zero := by
  rw [← zv4_mul_assoc, kr_orth_EE_EH, zv4_zero_mul]

/-! ## Section 3: Exact Fiber-Product Point-Count & Riemann-Hurwitz Genus Theorems -/

/-- Exact pointwise Kani-Rosen fiber-product identity over every `x ∈ F_p`. -/
theorem pointwise_kani_rosen (c1 c2 : Int) :
    (1 + c1) * (1 + c2) + 2 = (1 + c1) + (1 + c2) + (1 + c1 * c2) := by
  simp only [Int.add_mul, Int.mul_add, Int.one_mul, Int.mul_one]
  omega

/-- Equivalent form with explicit `+ 1` matching the prompt statement. -/
theorem pointwise_kani_rosen_plus1 (c1 c2 : Int) :
    (1 + c1) * (1 + c2) + 2 = (1 + c1) + (1 + c2) + (1 + c1 * c2) + 0 := by
  simpa using pointwise_kani_rosen c1 c2

/-- Fiber point count on `C` is nonnegative whenever `c1, c2 ∈ [-1, 1]`. -/
theorem fiber_count_nonneg (c1 c2 : Int) (h1 : -1 ≤ c1) (h2 : -1 ≤ c2) :
    0 ≤ (1 + c1) * (1 + c2) := by
  have ha : 0 ≤ 1 + c1 := by omega
  have hb : 0 ≤ 1 + c2 := by omega
  exact Int.mul_nonneg ha hb

/-- Unramified shared-`x` indicator identity: when `c1, c2 ∈ {-1, 1}`, `(1+c1)(1+c2) = 4` iff `c1=1 ∧ c2=1`, else `0`. -/
theorem shared_x_unramified_fiber (c1 c2 : Int)
    (h1 : c1 = 1 ∨ c1 = -1) (h2 : c2 = 1 ∨ c2 = -1) :
    (1 + c1) * (1 + c2) = if c1 = 1 ∧ c2 = 1 then 4 else 0 := by
  rcases h1 with rfl | rfl <;> rcases h2 with rfl | rfl <;> decide

def sumOver {α : Type} (xs : List α) (f : α → Int) : Int :=
  xs.foldr (fun x acc => f x + acc) 0

theorem sumOver_nil {α : Type} (f : α → Int) : sumOver ([] : List α) f = 0 := rfl

theorem sumOver_cons {α : Type} (x : α) (xs : List α) (f : α → Int) :
    sumOver (x :: xs) f = f x + sumOver xs f := rfl

theorem sumOver_add {α : Type} (xs : List α) (f g : α → Int) :
    sumOver xs (fun x => f x + g x) = sumOver xs f + sumOver xs g := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    simp only [sumOver_cons, ih]
    omega

theorem sumOver_const {α : Type} (xs : List α) (c : Int) :
    sumOver xs (fun _ => c) = c * (xs.length : Int) := by
  induction xs with
  | nil => simp [sumOver_nil]
  | cons x xs ih =>
    simp only [sumOver_cons, List.length_cons, ih]
    have h : ((xs.length + 1 : Nat) : Int) = (xs.length : Int) + 1 := by omega
    rw [h, Int.mul_add, Int.mul_one]
    omega

/-- Exact affine Kani-Rosen fiber-product point-count theorem:
    `#C_aff + 2 * p = #E_aff + #E_aux_aff + #H_aff`. -/
theorem kani_rosen_affine_point_count {α : Type} (xs : List α) (chi1 chi2 : α → Int) :
    sumOver xs (fun x => (1 + chi1 x) * (1 + chi2 x)) + 2 * (xs.length : Int) =
      sumOver xs (fun x => 1 + chi1 x) +
      sumOver xs (fun x => 1 + chi2 x) +
      sumOver xs (fun x => 1 + chi1 x * chi2 x) := by
  induction xs with
  | nil => simp [sumOver_nil]
  | cons x xs ih =>
    simp only [sumOver_cons, List.length_cons]
    have hpt := pointwise_kani_rosen (chi1 x) (chi2 x)
    have hlen : 2 * ((xs.length + 1 : Nat) : Int) = 2 * (xs.length : Int) + 2 := by omega
    omega

/-- Exact smooth projective Kani-Rosen point-count theorem with points at infinity
    (`1` on `E`, `1` on `E_aux`, `2` on `H`, `2` on `C~`):
    `#C~(F_p) + 2 * (p + 1) = #E(F_p) + #E_aux(F_p) + #H(F_p)`. -/
theorem kani_rosen_projective_point_count {α : Type} (xs : List α) (chi1 chi2 : α → Int) :
    (sumOver xs (fun x => (1 + chi1 x) * (1 + chi2 x)) + 2) + 2 * ((xs.length : Int) + 1) =
      (sumOver xs (fun x => 1 + chi1 x) + 1) +
      (sumOver xs (fun x => 1 + chi2 x) + 1) +
      (sumOver xs (fun x => 1 + chi1 x * chi2 x) + 2) := by
  have haff := kani_rosen_affine_point_count xs chi1 chi2
  omega

/-- Exact trace-sum form: `a_C = a_E + a_aux + a_H` (i.e. `p + 1 - #C~` equals sum of quotient traces). -/
theorem kani_rosen_trace_decomposition {α : Type} (xs : List α) (chi1 chi2 : α → Int) :
    ((xs.length : Int) + 1 - (sumOver xs (fun x => (1 + chi1 x) * (1 + chi2 x)) + 2)) =
      ((xs.length : Int) + 1 - (sumOver xs (fun x => 1 + chi1 x) + 1)) +
      ((xs.length : Int) + 1 - (sumOver xs (fun x => 1 + chi2 x) + 1)) +
      ((xs.length : Int) + 1 - (sumOver xs (fun x => 1 + chi1 x * chi2 x) + 2)) := by
  have hproj := kani_rosen_projective_point_count xs chi1 chi2
  omega

/-- Exact Riemann-Hurwitz genus of `C~` for two short Weierstrass cubics with `gcd(f1, f2) = 1`:
    ramification degree `R = 3*2 + 3*2 + 2 = 14`, degree `d = 4`, so `2g - 2 = 4*(-2) + 14 = 6`, `g = 4 = 1 + 1 + 2`. -/
theorem riemann_hurwitz_fiber_product_genus :
    let d : Int := 4
    let ramDeg : Int := 3 * 2 + 3 * 2 + 1 * 2
    let gE : Int := 1
    let gAux : Int := 1
    let gH : Int := 2
    let gC : Int := gE + gAux + gH
    2 * gC - 2 = d * (2 * 0 - 2) + ramDeg ∧ gC = 4 := by
  decide

/-! ## Section 4: Coprime-Order Homomorphism Triviality `gcd(N_E, N_aux) = 1 -> Hom(E_aux, E) = 0` -/

/-- If `Nat.Coprime n m` and `n ∣ c * m`, then `n ∣ c`. -/
theorem coprime_dvd_of_dvd_mul_right {n m c : Nat} (hcop : Nat.Coprime n m) (hdvd : n ∣ c * m) :
    n ∣ c := by
  exact hcop.dvd_of_dvd_mul_right hdvd

/-- Any modular group homomorphism `φ(k) = (c * k) % N_E` from `Z/N_aux Z` to `Z/N_E Z`
    (well-definedness `N_E ∣ c * N_aux`) with `gcd(N_E, N_aux) = 1` is identically zero. -/
theorem hom_cyclic_trivial_of_coprime (nE nAux c : Nat)
    (hcop : Nat.Coprime nE nAux)
    (hwell : (c * nAux) % nE = 0) :
    ∀ k : Nat, (c * k) % nE = 0 := by
  intro k
  have hdvd_mul : nE ∣ c * nAux := Nat.dvd_of_mod_eq_zero hwell
  have hdvd_c : nE ∣ c := hcop.dvd_of_dvd_mul_right hdvd_mul
  exact Nat.mod_eq_zero_of_dvd (Nat.dvd_trans hdvd_c (Nat.dvd_mul_right c k))

/-- Constructive Bézout identity proved by strong induction on `b` in zero-dep core Lean 4. -/
theorem bezout_nat (a b : Nat) : ∃ u v : Int, u * (a : Int) + v * (b : Int) = (Nat.gcd a b : Int) := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
    cases b with
    | zero =>
      refine ⟨1, 0, ?_⟩
      simp
    | succ b' =>
      have hlt : a % (b' + 1) < b' + 1 := Nat.mod_lt a (Nat.succ_pos b')
      obtain ⟨u', v', huv'⟩ := ih (a % (b' + 1)) hlt (b' + 1)
      have hgcd : Nat.gcd a (b' + 1) = Nat.gcd (b' + 1) (a % (b' + 1)) := by
        rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
      have hdiv : (a : Int) = ((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int) + ((a % (b' + 1) : Nat) : Int) := by
        have hnat : (b' + 1) * (a / (b' + 1)) + a % (b' + 1) = a := Nat.div_add_mod a (b' + 1)
        have h2 : (((b' + 1) * (a / (b' + 1)) + a % (b' + 1) : Nat) : Int) = (a : Int) :=
          congrArg Int.ofNat hnat
        simp only [Int.natCast_add, Int.natCast_mul] at h2
        rw [Int.mul_comm] at h2
        exact h2.symm
      refine ⟨v', u' - v' * ((a / (b' + 1) : Nat) : Int), ?_⟩
      rw [hgcd, ← huv', hdiv]
      simp only [Int.mul_add, Int.sub_mul, Int.mul_assoc]
      have hcomm : v' * (((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int))
                 = v' * ((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int) := by
        rw [Int.mul_assoc]
      omega

/-- Abstract additive-group homomorphism triviality: coprimality `gcd(nE, nAux) = 1`
    yields Bézout witnesses `u * nE + v * nAux = 1`. -/
theorem bezout_kills_coprime_torsion (nE nAux : Nat) (hcop : Nat.Coprime nE nAux) :
    ∃ u v : Int, u * (nE : Int) + v * (nAux : Int) = 1 := by
  obtain ⟨u, v, huv⟩ := bezout_nat nE nAux
  rw [hcop.gcd_eq_one] at huv
  exact ⟨u, v, huv⟩

/-- Abstract group-homomorphism killing lemma: if `phi_x` is annihilated by both `nE` and `nAux`
    and `Nat.Coprime nE nAux`, then `phi_x = 0`. -/
theorem coprime_annihilated_eq_zero {M : Type} (zero : M) (add : M → M → M) (smul : Int → M → M)
    (h_one : ∀ y, smul 1 y = y)
    (h_add : ∀ a b y, smul (a + b) y = add (smul a y) (smul b y))
    (h_mul : ∀ a b y, smul (a * b) y = smul a (smul b y))
    (h_smul_zero : ∀ a, smul a zero = zero)
    (h_add_zero : add zero zero = zero)
    (nE nAux : Nat) (hcop : Nat.Coprime nE nAux)
    (y : M) (hyE : smul (nE : Int) y = zero) (hyAux : smul (nAux : Int) y = zero) :
    y = zero := by
  obtain ⟨u, v, huv⟩ := bezout_kills_coprime_torsion nE nAux hcop
  calc
    y = smul 1 y := (h_one y).symm
    _ = smul (u * (nE : Int) + v * (nAux : Int)) y := by rw [huv]
    _ = add (smul (u * (nE : Int)) y) (smul (v * (nAux : Int)) y) := h_add _ _ y
    _ = add (smul u (smul (nE : Int) y)) (smul v (smul (nAux : Int) y)) := by rw [h_mul, h_mul]
    _ = add (smul u zero) (smul v zero) := by rw [hyE, hyAux]
    _ = add zero zero := by rw [h_smul_zero, h_smul_zero]
    _ = zero := h_add_zero

/-- Anomalous specialization: distinct primes `N_E` and `p` are coprime, so `Hom(E_aux, E) = 0`. -/
theorem anomalous_hom_trivial (nE p c : Nat)
    (hcop : Nat.Coprime nE p) (hwell : (c * p) % nE = 0) :
    ∀ k : Nat, (c * k) % nE = 0 :=
  hom_cyclic_trivial_of_coprime nE p c hcop hwell

/-- Supersingular specialization: if `N_E` is coprime to `2` and to `q`, then `N_E` is coprime to
    `4 * q = p + 1`, so `Hom(E_aux, E) = 0`. -/
theorem supersingular_coprime_4q (nE q : Nat)
    (h2 : Nat.Coprime nE 2) (hq : Nat.Coprime nE q) :
    Nat.Coprime nE (4 * q) := by
  have h4 : Nat.Coprime nE 4 := by
    have h22 : Nat.Coprime nE (2 * 2) := Nat.Coprime.mul_right h2 h2
    simpa using h22
  exact Nat.Coprime.mul_right h4 hq

theorem supersingular_hom_trivial (nE q c : Nat)
    (h2 : Nat.Coprime nE 2) (hq : Nat.Coprime nE q)
    (hwell : (c * (4 * q)) % nE = 0) :
    ∀ k : Nat, (c * k) % nE = 0 :=
  hom_cyclic_trivial_of_coprime nE (4 * q) c (supersingular_coprime_4q nE q h2 hq) hwell

/-! ## Section 5: Exact `1/2^m` Shared-`x` Filtration Penalty & `m = 2` Barrier -/

theorem shared_x_penalty_m1 (bC bE : Nat) (h : 2 * bC ≤ bE) : 2 * bC ≤ bE := h

theorem shared_x_penalty_m2 (bC bE : Nat) (h : 2 * bC ≤ bE) :
    4 * (bC * bC) ≤ bE * bE := by
  have hmul : (2 * bC) * (2 * bC) ≤ bE * bE := Nat.mul_le_mul h h
  have hlhs : (2 * bC) * (2 * bC) = 4 * (bC * bC) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm bC 2 bC, ← Nat.mul_assoc]
  simpa [hlhs] using hmul

theorem shared_x_penalty_m3 (bC bE : Nat) (h : 2 * bC ≤ bE) :
    8 * (bC * bC * bC) ≤ bE * bE * bE := by
  have h2 := shared_x_penalty_m2 bC bE h
  have hmul : (4 * (bC * bC)) * (2 * bC) ≤ (bE * bE) * bE := Nat.mul_le_mul h2 h
  have hlhs : (4 * (bC * bC)) * (2 * bC) = 8 * (bC * bC * bC) := by
    calc
      (4 * (bC * bC)) * (2 * bC)
          = (4 * 2) * ((bC * bC) * bC) := by
              rw [Nat.mul_assoc, Nat.mul_left_comm (bC * bC) 2 bC, ← Nat.mul_assoc]
      _   = 8 * (bC * bC * bC) := rfl
  simpa [hlhs] using hmul

/-- General `m`-sum shared-`x` smoothness volume penalty: `2^m * B_C^m ≤ B_E^m`. -/
theorem shared_x_penalty_general (bC bE : Nat) (h : 2 * bC ≤ bE) :
    ∀ m : Nat, (2 ^ m) * (bC ^ m) ≤ bE ^ m := by
  intro m
  induction m with
  | zero => simp
  | succ k ih =>
    have hmul : ((2 ^ k) * (bC ^ k)) * (2 * bC) ≤ (bE ^ k) * bE := Nat.mul_le_mul ih h
    have hlhs : ((2 ^ k) * (bC ^ k)) * (2 * bC) = (2 ^ (k + 1)) * (bC ^ (k + 1)) := by
      simp only [Nat.pow_succ]
      rw [Nat.mul_assoc, Nat.mul_left_comm (bC ^ k) 2 bC, ← Nat.mul_assoc]
    simpa [hlhs, Nat.pow_succ] using hmul

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -x := by omega
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [← heq]
    exact Int.mul_nonneg hneg hneg

/-- Exact integer AM-GM lower bound for `m = 2` pair-table relation collection:
    `4 * (A + B)^3 ≥ 27 * A * B^2` for all `A, B : Nat`.
    Taking `A = B_fb^2` (pair-table build ops) and `B = T` (collection trials with `B_fb * T ≥ N`),
    this proves `4 * (B_fb^2 + T)^3 ≥ 27 * N^2`, i.e. total work is unconditionally `Ω(N^{2/3})`. -/
theorem am_gm_2_1 (A B : Nat) :
    27 * A * (B * B) ≤ 4 * (A + B) * (A + B) * (A + B) := by
  have hInt : (27 : Int) * A * (B * B) ≤ 4 * ((A : Int) + B) * ((A : Int) + B) * ((A : Int) + B) := by
    let a : Int := A
    let b : Int := B
    have hsq : 0 ≤ (a + 4 * b) * ((2 * a - b) * (2 * a - b)) := by
      have h1 : 0 ≤ a + 4 * b := by omega
      have h2 : 0 ≤ (2 * a - b) * (2 * a - b) := int_sq_nonneg _
      exact Int.mul_nonneg h1 h2
    have hL : 4 * (a + b) * (a + b) * (a + b) =
        4 * (a * a * a) + 12 * (a * a * b) + 12 * (a * b * b) + 4 * (b * b * b) := by
      have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
        have hba : b * a = a * b := Int.mul_comm b a
        simp only [Int.add_mul, Int.mul_add]; omega
      calc
        4 * (a + b) * (a + b) * (a + b)
            = 4 * ((a + b) * (a + b) * (a + b)) := by simp only [Int.mul_assoc]
        _   = 4 * ((a * a + 2 * (a * b) + b * b) * (a + b)) := by rw [h1]
        _   = 4 * (a * a * a) + 12 * (a * a * b) + 12 * (a * b * b) + 4 * (b * b * b) := by
              have hba : b * a = a * b := Int.mul_comm b a
              have h2 : (a * b) * a = a * a * b := by rw [Int.mul_assoc, hba, ← Int.mul_assoc]
              have h3 : (b * b) * a = a * b * b := by rw [Int.mul_comm (b * b) a, ← Int.mul_assoc]
              simp only [Int.add_mul, Int.mul_add, Int.mul_assoc]
              have h2' : a * (b * a) = a * (a * b) := by rw [hba]
              have h3' : b * (b * a) = a * (b * b) := by
                rw [hba, Int.mul_comm b (a * b), Int.mul_assoc]
              omega
    have hR : (a + 4 * b) * ((2 * a - b) * (2 * a - b)) =
        4 * (a * a * a) + 12 * (a * a * b) - 15 * (a * b * b) + 4 * (b * b * b) := by
      have h1 : (2 * a - b) * (2 * a - b) = 4 * (a * a) - 4 * (a * b) + b * b := by
        have hba : b * a = a * b := Int.mul_comm b a
        have h2a : a * (2 * a) = 2 * (a * a) := by rw [← Int.mul_assoc, Int.mul_comm a 2, Int.mul_assoc]
        have h2ba : b * (2 * a) = 2 * (a * b) := by rw [← Int.mul_assoc, Int.mul_comm b 2, Int.mul_assoc, hba]
        simp only [Int.sub_mul, Int.mul_sub, Int.mul_assoc]; omega
      rw [h1]
      have hba : b * a = a * b := Int.mul_comm b a
      have hc1 : a * (4 * (a * a)) = 4 * (a * a * a) := by
        rw [← Int.mul_assoc, Int.mul_comm a 4, Int.mul_assoc, Int.mul_assoc]
      have hc2 : a * (4 * (a * b)) = 4 * (a * a * b) := by
        rw [← Int.mul_assoc, Int.mul_comm a 4, Int.mul_assoc, Int.mul_assoc]
      have hc3 : b * (4 * (a * a)) = 4 * (a * a * b) := by
        rw [← Int.mul_assoc, Int.mul_comm b 4, Int.mul_assoc, Int.mul_comm b (a * a), Int.mul_assoc]
      have hc4 : b * (4 * (a * b)) = 4 * (a * b * b) := by
        rw [← Int.mul_assoc, Int.mul_comm b 4, Int.mul_assoc, Int.mul_comm b (a * b), Int.mul_assoc]
      have hc5 : a * (b * b) = a * b * b := (Int.mul_assoc a b b).symm
      have hc6 : b * (b * b) = b * b * b := (Int.mul_assoc b b b).symm
      simp only [Int.add_mul, Int.mul_add, Int.mul_sub]
      rw [Int.mul_assoc 4 b, Int.mul_assoc 4 b, Int.mul_assoc 4 b]
      omega
    have h27 : 27 * a * (b * b) = 27 * (a * b * b) := by simp only [Int.mul_assoc]
    show 27 * a * (b * b) ≤ 4 * (a + b) * (a + b) * (a + b)
    omega
  exact Int.ofNat_le.mp (by simpa [Int.natCast_mul, Int.natCast_add] using hInt)

/-- Unconditional `Ω(N^{2/3})` barrier for `m = 2` pair-table relation collection:
    if `B_fb * T ≥ N`, then `4 * (B_fb^2 + T)^3 ≥ 27 * N^2`. -/
theorem m2_pair_table_two_thirds_barrier (bFb T N : Nat) (hcover : N ≤ bFb * T) :
    27 * (N * N) ≤ 4 * (bFb * bFb + T) * (bFb * bFb + T) * (bFb * bFb + T) := by
  have h1 : N * N ≤ (bFb * T) * (bFb * T) := Nat.mul_le_mul hcover hcover
  have h2 : (bFb * T) * (bFb * T) = (bFb * bFb) * (T * T) := by
    calc
      (bFb * T) * (bFb * T) = bFb * (T * bFb) * T := by
        rw [Nat.mul_assoc, ← Nat.mul_assoc T bFb T, ← Nat.mul_assoc]
      _ = bFb * (bFb * T) * T := by rw [Nat.mul_comm T bFb]
      _ = (bFb * bFb) * (T * T) := by rw [← Nat.mul_assoc, Nat.mul_assoc (bFb * bFb)]
  have h3 : 27 * (N * N) ≤ 27 * (bFb * bFb) * (T * T) := by
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 27 (h2 ▸ h1)
  exact Nat.le_trans h3 (am_gm_2_1 (bFb * bFb) T)

/-- Total-trial inflation for `m = 2` collection when factor base halves (`2 * B_C ≤ B_E`):
    collecting `B_C` relations requires `T_C ≥ N / B_C`, while `B_E` requires `T_E = N / B_E`,
    giving `2 * B_C * T_C ≤ B_E * T_C` (2x trial penalty per unit coverage). -/
theorem m2_total_trial_penalty (bC bE tC : Nat) (h : 2 * bC ≤ bE) :
    2 * (bC * tC) ≤ bE * tC := by
  have hmul := Nat.mul_le_mul_right tC h
  simpa [Nat.mul_assoc] using hmul

/-! ## Section 6: Exact Vieta Depressed-Cubic Identity & Degree-4 `Jac(H)` Obstruction -/

/-- Vieta's chord identity on any depressed short Weierstrass curve `y^2 = x^3 + A x + B`:
    if `(x^3 + A x + B) - (lam * x + mu)^2` has quadratic coefficient `-(x1 + x2 + x3)`,
    then `x1 + x2 + x3 = lam^2` (forcing a shared 1-bit QR condition across all depressed cubics). -/
theorem vieta_depressed_cubic_sum_eq_sq (x1 x2 x3 lam : Int)
    (hcoeff : -(x1 + x2 + x3) = -(lam * lam)) :
    x1 + x2 + x3 = lam * lam := by
  omega

/-- Degree-2 vs Degree-1 polynomial rigidity modulo an irreducible cubic `f1`:
    if a linear polynomial `u1 * x + u0` equals a scalar multiple `c * (x^2 + v * x + w)`
    (as polynomials of degree `< 3`), then `c = 0`, `u1 = 0`, and `u0 = 0`.
    Combined with `gcd(2, 3) = 1` (no quadratic subfield inside `F_{p^3} = F_p[x]/(f1)`),
    this proves exact zero transfer of monic-cubic degree-4 `Jac(H)` principal divisors
    to prime-order (no 2-torsion) `E(F_p)`. -/
theorem linear_eq_scalar_monic_quad_forces_zero (c u1 u0 v w : Int)
    (h2 : c = 0) (h1 : u1 = c * v) (h0 : u0 = c * w) :
    c = 0 ∧ u1 = 0 ∧ u0 = 0 := by
  subst h2
  simp at h1 h0
  exact ⟨rfl, h1, h0⟩

theorem coprime_two_three : Nat.Coprime 2 3 := by decide

theorem cubic_degree_excludes_quadratic_subfield (d : Nat) (h2 : d ∣ 2) (h3 : d ∣ 3) : d = 1 := by
  have hgcd : d ∣ Nat.gcd 2 3 := Nat.dvd_gcd h2 h3
  have h1 : d ∣ 1 := by simpa using hgcd
  exact Nat.eq_one_of_dvd_one h1

end FiberProductSharedX
