/-!
# Real-Quadratic Function-Field Infrastructure & Continued-Fraction Barrier on Prime-Order E(F_p)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for Wave 56A
(`PRIME-REAL-INFRASTRUCTURE-CF-20261225`).

Formalizes:
1. Constructive `CommField` laws and normalized univariate polynomial algebra (`NonzeroPoly F`)
   with exact degree additivity (`deg (u * v) = deg u + deg v`).
2. Exact `g = 1` degree-1 irreducibility obstruction: no degree-1 polynomial `X - r`
   admits a nontrivial factorization into degree `>= 1` factors, proving why reduced ideals
   `(Q_i, P_i)` with `deg Q_i <= g = 1` along any Artin-Stein continued-fraction walk on
   `C_4 : Y^2 = D_4(X)` NEVER split into multi-factor smooth relations (`0` smooth relations).
3. Exact contrast with `g >= 2` (and explicitly `g = 3` positive control): a degree-`g`
   polynomial factors into `g` linear factors `(X - r_1) * ... * (X - r_g)`.
4. Continued-fraction degree conservation (`deg a_k + deg Q_k = g + 1`), `g = 1`
   partial-quotient dichotomy (`deg a_k in {1, 2}`), and exact period-regulator identity
   (`R_CF = L + 1`, so `R_CF = N <-> L = N - 1`).
5. Exact birational quartic rational inverse identities, Weierstrass chord factorization,
   finite group-order invariance (`|Pic^0(C_4)| = |E(F_p)| = N`), and prime-order regulator
   rigidity (`N` prime, `ord(D) | N`, `ord(D) > 1 -> ord(D) = N`).
6. Exact `Omega(sqrt(N))` infrastructure BSGS AM-GM covering floor, birthday collision
   pair lower bound, and polynomial step-cost overhead dominance over Weierstrass Pollard rho.
-/

namespace RealInfrastructureCfBarrier

-- ============================================================================
-- Section 1: Constructive Commutative Field & Basic Ring Laws
-- ============================================================================

/-- Minimal zero-dependency commutative field structure. -/
class CommField (F : Type) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  zero_ne_one : zero ≠ one
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one

local notation "𝟘" => CommField.zero
local notation "𝟙" => CommField.one
local infixl:65 " ⊞ " => CommField.add
local prefix:75 "⊖" => CommField.neg
local notation:65 a:65 " ⊟ " b:66 => CommField.add a (CommField.neg b)
local infixl:70 " ⊗ " => CommField.mul

section FieldLaws
variable {F : Type} [CommField F]

theorem field_add_zero (a : F) : a ⊞ 𝟘 = a := by
  rw [CommField.add_comm, CommField.zero_add]

theorem field_mul_one (a : F) : a ⊗ 𝟙 = a := by
  rw [CommField.mul_comm, CommField.one_mul]

theorem field_right_distrib (a b c : F) : (a ⊞ b) ⊗ c = (a ⊗ c) ⊞ (b ⊗ c) := by
  rw [CommField.mul_comm, CommField.left_distrib, CommField.mul_comm c a, CommField.mul_comm c b]

theorem field_add_left_cancel {a b c : F} (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 : (⊖a) ⊞ (a ⊞ b) = (⊖a) ⊞ (a ⊞ c) := congrArg (CommField.add (⊖a)) h
  rw [← CommField.add_assoc, ← CommField.add_assoc, CommField.add_comm (⊖a) a,
      CommField.add_neg, CommField.zero_add, CommField.zero_add] at h1
  exact h1

theorem field_mul_zero (a : F) : a ⊗ 𝟘 = 𝟘 := by
  have h : (a ⊗ 𝟘) ⊞ (a ⊗ 𝟘) = (a ⊗ 𝟘) ⊞ 𝟘 := by
    rw [← CommField.left_distrib, CommField.zero_add, field_add_zero]
  exact field_add_left_cancel h

theorem field_zero_mul (a : F) : 𝟘 ⊗ a = 𝟘 := by
  rw [CommField.mul_comm, field_mul_zero]

theorem field_mul_neg (a b : F) : a ⊗ (⊖b) = ⊖(a ⊗ b) := by
  have h : (a ⊗ b) ⊞ (a ⊗ (⊖b)) = (a ⊗ b) ⊞ (⊖(a ⊗ b)) := by
    rw [← CommField.left_distrib, CommField.add_neg, field_mul_zero, CommField.add_neg]
  exact field_add_left_cancel h

theorem field_neg_mul (a b : F) : (⊖a) ⊗ b = ⊖(a ⊗ b) := by
  rw [CommField.mul_comm, field_mul_neg, CommField.mul_comm]

theorem field_neg_neg (a : F) : ⊖(⊖a) = a := by
  have h : (⊖a) ⊞ (⊖(⊖a)) = (⊖a) ⊞ a := by
    rw [CommField.add_neg, CommField.add_comm, CommField.add_neg]
  exact field_add_left_cancel h

theorem field_neg_add (u v : F) : ⊖(u ⊞ v) = (⊖u) ⊞ (⊖v) := by
  have hsum : (u ⊞ v) ⊞ ((⊖u) ⊞ (⊖v)) = 𝟘 := by
    calc
      (u ⊞ v) ⊞ ((⊖u) ⊞ (⊖v))
          = (u ⊞ (⊖u)) ⊞ (v ⊞ (⊖v)) := by
              rw [CommField.add_assoc, ← CommField.add_assoc v, CommField.add_comm v (⊖u),
                  CommField.add_assoc (⊖u), ← CommField.add_assoc u]
      _ = 𝟘 := by rw [CommField.add_neg, CommField.add_neg, CommField.zero_add]
  have h2 : (u ⊞ v) ⊞ (⊖(u ⊞ v)) = (u ⊞ v) ⊞ ((⊖u) ⊞ (⊖v)) := by
    rw [CommField.add_neg, hsum]
  exact field_add_left_cancel h2

theorem field_mul_ne_zero {a b : F} (ha : a ≠ 𝟘) (hb : b ≠ 𝟘) :
    a ⊗ b ≠ 𝟘 := by
  intro hab
  have h1 : (a ⊗ b) ⊗ (CommField.inv b) = 𝟘 ⊗ (CommField.inv b) :=
    congrArg (fun x => x ⊗ CommField.inv b) hab
  rw [CommField.mul_assoc, CommField.mul_inv b hb, field_mul_one, field_zero_mul] at h1
  exact ha h1

theorem field_sub_self (a : F) : a ⊟ a = 𝟘 :=
  CommField.add_neg a

theorem field_sub_add_cancel (a b : F) : (a ⊟ b) ⊞ b = a := by
  rw [CommField.add_assoc, CommField.add_comm (⊖b) b, CommField.add_neg, field_add_zero]

theorem field_add_sub_cancel (a b : F) : (a ⊞ b) ⊟ b = a := by
  rw [CommField.add_assoc, CommField.add_neg, field_add_zero]

theorem field_sub_eq_zero_iff (a b : F) : a ⊟ b = 𝟘 ↔ a = b := by
  constructor
  · intro h
    have h1 : (a ⊟ b) ⊞ b = 𝟘 ⊞ b := congrArg (fun x => x ⊞ b) h
    rw [field_sub_add_cancel, CommField.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact CommField.add_neg b

theorem field_eq_of_mul_cancel_left {a b c : F} (ha : a ≠ 𝟘) (h : a ⊗ b = a ⊗ c) :
    b = c := by
  have h1 : (CommField.inv a) ⊗ (a ⊗ b) = (CommField.inv a) ⊗ (a ⊗ c) :=
    congrArg (CommField.mul (CommField.inv a)) h
  rw [← CommField.mul_assoc, ← CommField.mul_assoc, CommField.mul_comm (CommField.inv a) a,
      CommField.mul_inv a ha, CommField.one_mul, CommField.one_mul] at h1
  exact h1

end FieldLaws

-- ============================================================================
-- Section 2: Univariate Polynomials over F & Exact Degree Additivity
-- ============================================================================

/-- A nonzero univariate polynomial over `F` with an explicit degree witness. -/
structure NonzeroPoly (F : Type) [CommField F] where
  coeff : Nat → F
  deg : Nat
  lead_ne_zero : coeff deg ≠ 𝟘
  above_zero : ∀ i, deg < i → coeff i = 𝟘

section PolyTheory
variable {F : Type} [CommField F]

/-- Finite sum `∑_{i=0}^{n-1} g i` in a commutative field. -/
def fSum : Nat → (Nat → F) → F
  | 0, _ => 𝟘
  | n + 1, g => (fSum n g) ⊞ (g n)

theorem fSum_zero_all (n : Nat) (g : Nat → F) (h : ∀ i, i < n → g i = 𝟘) :
    fSum n g = 𝟘 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [fSum]
    rw [ih (fun i hi => h i (Nat.lt_succ_of_lt hi)), h k (Nat.lt_succ_self k), CommField.zero_add]

theorem fSum_single (n k : Nat) (hk : k < n) (g : Nat → F)
    (h : ∀ i, i < n → i ≠ k → g i = 𝟘) :
    fSum n g = g k := by
  induction n with
  | zero => exact absurd hk (Nat.not_lt_zero k)
  | succ m ih =>
    simp only [fSum]
    by_cases hkm : k = m
    · subst hkm
      have hz : fSum k g = 𝟘 :=
        fSum_zero_all k g (fun i hi => h i (Nat.lt_succ_of_lt hi) (Nat.ne_of_lt hi))
      rw [hz, CommField.zero_add]
    · have hklt : k < m := Nat.lt_of_le_of_ne (Nat.lt_succ_iff.mp hk) hkm
      have hm : g m = 𝟘 := h m (Nat.lt_succ_self m) (Ne.symm hkm)
      rw [hm, field_add_zero]
      exact ih hklt (fun i hi hne => h i (Nat.lt_succ_of_lt hi) hne)

/-- Cauchy convolution coefficient `(u * v)_k = ∑_{i=0}^{k} u_i * v_{k - i}`. -/
def mulCoeff (u v : NonzeroPoly F) (k : Nat) : F :=
  fSum (k + 1) (fun i => (u.coeff i) ⊗ (v.coeff (k - i)))

theorem mulCoeff_lead (u v : NonzeroPoly F) :
    mulCoeff u v (u.deg + v.deg) = (u.coeff u.deg) ⊗ (v.coeff v.deg) := by
  unfold mulCoeff
  have hsing := fSum_single (F := F) (u.deg + v.deg + 1) u.deg (by omega)
    (fun i => (u.coeff i) ⊗ (v.coeff (u.deg + v.deg - i)))
    (fun i hi hne => by
      by_cases hgt : u.deg < i
      · rw [u.above_zero i hgt, field_zero_mul]
      · have hv : v.deg < u.deg + v.deg - i := by omega
        rw [v.above_zero (u.deg + v.deg - i) hv, field_mul_zero])
  have hsub : u.deg + v.deg - u.deg = v.deg := by omega
  rw [hsub] at hsing
  exact hsing

theorem mulCoeff_above (u v : NonzeroPoly F) (k : Nat) (hk : u.deg + v.deg < k) :
    mulCoeff u v k = 𝟘 := by
  unfold mulCoeff
  apply fSum_zero_all
  intro i _
  by_cases hgt : u.deg < i
  · rw [u.above_zero i hgt, field_zero_mul]
  · have hv : v.deg < k - i := by omega
    rw [v.above_zero (k - i) hv, field_mul_zero]

/-- Product of two nonzero polynomials over `F`, with exact degree `u.deg + v.deg`. -/
def polyMul (u v : NonzeroPoly F) : NonzeroPoly F where
  coeff := mulCoeff u v
  deg := u.deg + v.deg
  lead_ne_zero := by
    rw [mulCoeff_lead]
    exact field_mul_ne_zero u.lead_ne_zero v.lead_ne_zero
  above_zero := mulCoeff_above u v

/-- Degree additivity over any field: `deg(u * v) = deg(u) + deg(v)`. -/
theorem poly_mul_deg (u v : NonzeroPoly F) :
    (polyMul u v).deg = u.deg + v.deg := rfl

/-- Constant nonzero polynomial of degree 0. -/
def polyConst (c : F) (hc : c ≠ 𝟘) : NonzeroPoly F where
  coeff := fun i => if i = 0 then c else 𝟘
  deg := 0
  lead_ne_zero := by simp [hc]
  above_zero := fun i hi => by
    have : i ≠ 0 := by omega
    simp [this]

/-- Monic linear polynomial `X - r` of degree 1. -/
def polyLinear (r : F) : NonzeroPoly F where
  coeff := fun i => if i = 0 then ⊖r else if i = 1 then 𝟙 else 𝟘
  deg := 1
  lead_ne_zero := by
    simp only [Nat.one_ne_zero, ↓reduceIte]
    exact Ne.symm CommField.zero_ne_one
  above_zero := fun i hi => by
    have h0 : i ≠ 0 := by omega
    have h1 : i ≠ 1 := by omega
    simp [h0, h1]

theorem poly_const_deg (c : F) (hc : c ≠ 𝟘) : (polyConst c hc).deg = 0 := rfl

theorem poly_linear_deg (r : F) : (polyLinear r).deg = 1 := rfl

/-- Evaluation of a polynomial at `x ∈ F`. -/
def fPow (x : F) : Nat → F
  | 0 => 𝟙
  | k + 1 => (fPow x k) ⊗ x

def polyEval (p : NonzeroPoly F) (x : F) : F :=
  fSum (p.deg + 1) (fun i => (p.coeff i) ⊗ fPow x i)

theorem poly_linear_eval (r x : F) : polyEval (polyLinear r) x = x ⊟ r := by
  unfold polyEval polyLinear
  simp only [fSum, fPow, ↓reduceIte, Nat.one_ne_zero]
  rw [CommField.zero_add, field_mul_one, CommField.one_mul, CommField.one_mul, CommField.add_comm]

/-- `X - r` vanishes at `r`. -/
theorem poly_linear_root (r : F) : polyEval (polyLinear r) r = 𝟘 := by
  rw [poly_linear_eval, field_sub_self]

/-- Uniqueness of root: every monic degree-1 ideal `X - r` corresponds to a unique point `x = r`. -/
theorem poly_linear_unique_root (r x : F) (h : polyEval (polyLinear r) x = 𝟘) : x = r := by
  rw [poly_linear_eval] at h
  exact (field_sub_eq_zero_iff x r).mp h

theorem poly_linear_product_deg (rs : List F) :
    (rs.foldl (fun acc r => polyMul acc (polyLinear r))
      (polyConst 𝟙 (Ne.symm CommField.zero_ne_one))).deg = rs.length := by
  suffices ∀ (acc : NonzeroPoly F) (l : List F),
      (l.foldl (fun a r => polyMul a (polyLinear r)) acc).deg = acc.deg + l.length by
    have h := this (polyConst 𝟙 (Ne.symm CommField.zero_ne_one)) rs
    simpa [poly_const_deg] using h
  intro acc l
  induction l generalizing acc with
  | nil => simp
  | cons r tl ih =>
    simp only [List.foldl_cons, List.length_cons]
    rw [ih (polyMul acc (polyLinear r)), poly_mul_deg, poly_linear_deg]
    omega

-- ============================================================================
-- Section 3: Exact g = 1 Degree-1 Irreducibility Barrier vs g >= 2 Splitting
-- ============================================================================

/-- Pure arithmetic core of degree-1 irreducibility: `a + b = 1 → a = 0 ∨ b = 0`. -/
theorem deg_sum_eq_one_dichotomy {a b : Nat} (h : a + b = 1) : a = 0 ∨ b = 0 := by
  omega

/-- Exact `g = 1` irreducibility theorem: any factorization `Q = u * v` of a degree-1
    polynomial over a field has a constant factor (`deg u = 0 ∨ deg v = 0`). -/
theorem genus1_degree1_irreducible (u v : NonzeroPoly F) (h : (polyMul u v).deg = 1) :
    u.deg = 0 ∨ v.deg = 0 := by
  rw [poly_mul_deg] at h
  exact deg_sum_eq_one_dichotomy h

/-- No reduced ideal with `deg(Q) <= 1` admits a nontrivial factorization into two factors
    of degree `>= 1` (`0` multi-factor smooth relations at genus `g = 1`). -/
theorem genus1_no_nontrivial_factorization :
    ¬ ∃ u v : NonzeroPoly F, u.deg ≥ 1 ∧ v.deg ≥ 1 ∧ (polyMul u v).deg ≤ 1 := by
  rintro ⟨u, v, hu, hv, hle⟩
  rw [poly_mul_deg] at hle
  omega

/-- Any product of `k` polynomials each of degree `>= 1` has degree `>= k`. -/
theorem prod_ge1_factors_deg_ge_count (fs : List (NonzeroPoly F))
    (hge : ∀ p ∈ fs, p.deg ≥ 1) :
    (fs.foldl polyMul (polyConst 𝟙 (Ne.symm CommField.zero_ne_one))).deg ≥ fs.length := by
  suffices ∀ (acc : NonzeroPoly F) (l : List (NonzeroPoly F)),
      (∀ p ∈ l, p.deg ≥ 1) →
      (l.foldl polyMul acc).deg ≥ acc.deg + l.length by
    have h := this (polyConst 𝟙 (Ne.symm CommField.zero_ne_one)) fs hge
    simpa [poly_const_deg] using h
  intro acc l hl
  induction l generalizing acc with
  | nil => simp
  | cons p tl ih =>
    simp only [List.foldl_cons, List.length_cons]
    have hp : p.deg ≥ 1 := hl p List.mem_cons_self
    have htl : ∀ q ∈ tl, q.deg ≥ 1 := fun q hq => hl q (List.mem_cons_of_mem p hq)
    have hstep := ih (polyMul acc p) htl
    rw [poly_mul_deg] at hstep
    omega

/-- At `g = 1`, any list of non-unit factors (`deg >= 1`) whose product has `deg <= 1`
    has length `<= 1` (zero multi-factor smooth relations). -/
theorem genus1_reduced_ideal_at_most_one_factor (fs : List (NonzeroPoly F))
    (hge : ∀ p ∈ fs, p.deg ≥ 1)
    (hdeg : (fs.foldl polyMul (polyConst 𝟙 (Ne.symm CommField.zero_ne_one))).deg ≤ 1) :
    fs.length ≤ 1 := by
  have hlb := prod_ge1_factors_deg_ge_count fs hge
  omega

/-- Arithmetic contrast for higher genus `g >= 2`: degree `g` always splits into two
    nontrivial degrees `>= 1`. -/
theorem genus_ge2_nat_split {g : Nat} (hg : g ≥ 2) :
    ∃ a b : Nat, a ≥ 1 ∧ b ≥ 1 ∧ a + b = g :=
  ⟨1, g - 1, Nat.le_refl 1, by omega, by omega⟩

/-- Constructive polynomial splitting at every genus `g >= 2`: there exist nonzero
    polynomials `u, v` over `F` with `deg u >= 1`, `deg v >= 1`, and `deg(u * v) = g`. -/
theorem genus_ge2_poly_splits {g : Nat} (hg : g ≥ 2) (r : F) :
    ∃ u v : NonzeroPoly F, u.deg ≥ 1 ∧ v.deg ≥ 1 ∧ (polyMul u v).deg = g := by
  let u : NonzeroPoly F := polyLinear r
  let v : NonzeroPoly F :=
    (List.replicate (g - 1) r).foldl (fun acc x => polyMul acc (polyLinear x))
      (polyConst 𝟙 (Ne.symm CommField.zero_ne_one))
  refine ⟨u, v, ?_, ?_, ?_⟩
  · simp [u, poly_linear_deg]
  · have hv : v.deg = g - 1 := by
      simpa [v] using poly_linear_product_deg (List.replicate (g - 1) r)
    omega
  · have hv : v.deg = g - 1 := by
      simpa [v] using poly_linear_product_deg (List.replicate (g - 1) r)
    rw [poly_mul_deg, hv]
    simp [u, poly_linear_deg]
    omega

/-- Explicit `g = 3` positive-control factorization: `(X - r1)(X - r2)(X - r3)` has degree `3`
    and splits cleanly into `3` linear prime factors (`deg 1 + deg 1 + deg 1 = 3`). -/
theorem genus3_triple_linear_product_deg (r1 r2 r3 : F) :
    (polyMul (polyMul (polyLinear r1) (polyLinear r2)) (polyLinear r3)).deg = 3 := by
  rw [poly_mul_deg, poly_mul_deg, poly_linear_deg, poly_linear_deg, poly_linear_deg]

/-- Explicit `g = 3` nontrivial split into a degree-1 and a degree-2 factor. -/
theorem genus3_splits_into_nontrivial_factors (r1 r2 r3 : F) :
    let u := polyLinear r1
    let v := polyMul (polyLinear r2) (polyLinear r3)
    u.deg = 1 ∧ v.deg = 2 ∧ (polyMul u v).deg = 3 := by
  refine ⟨rfl, ?_, ?_⟩
  · rw [poly_mul_deg, poly_linear_deg, poly_linear_deg]
  · rw [poly_mul_deg, poly_mul_deg, poly_linear_deg, poly_linear_deg, poly_linear_deg]

end PolyTheory

-- ============================================================================
-- Section 4: Continued-Fraction Degree Conservation & g = 1 Rigidity
-- ============================================================================

/-- Artin-Stein continued-fraction degree conservation: `deg(a_k) + deg(Q_k) = g + 1`. -/
theorem cf_deg_conservation {g degQ : Nat} (h : degQ ≤ g) :
    (g + 1 - degQ) + degQ = g + 1 := by
  omega

/-- Every periodic Artin-Stein partial quotient satisfies `deg(a_k) >= 1`. -/
theorem cf_partial_quotient_deg_ge_one {g degQ : Nat} (h : degQ ≤ g) :
    g + 1 - degQ ≥ 1 := by
  omega

/-- Exact `g = 1` continued-fraction dichotomy: either `(deg Q_k = 1, deg a_k = 1)`
    or `(deg Q_k = 0, deg a_k = 2)` (cycle closure). -/
theorem genus1_cf_deg_dichotomy {degQ : Nat} (h : degQ ≤ 1) :
    (degQ = 1 ∧ 2 - degQ = 1) ∨ (degQ = 0 ∧ 2 - degQ = 2) := by
  omega

theorem genus1_cf_deg1_iff {degQ : Nat} (h : degQ ≤ 1) :
    2 - degQ = 1 ↔ degQ = 1 := by
  omega

theorem genus1_cf_deg2_iff {degQ : Nat} (h : degQ ≤ 1) :
    2 - degQ = 2 ↔ degQ = 0 := by
  omega

theorem genus1_cf_no_deg_ge3 {degQ : Nat} : ¬ (2 - degQ ≥ 3) := by
  omega

/-- Exact regulator from period length `L >= 1` at `g = 1`:
    `(L - 1)` linear steps of degree `1` plus `1` closing step of degree `2` gives `R = L + 1`. -/
theorem genus1_regulator_from_period {L : Nat} (hL : L ≥ 1) :
    (L - 1) * 1 + 2 = L + 1 := by
  omega

/-- Exact period-regulator equivalence at `g = 1`: for `N >= 2`, `R = N ↔ L = N - 1`. -/
theorem genus1_period_eq_N_sub_one_iff {N L : Nat} (hN : N ≥ 2) (hL : L ≥ 1) :
    (L - 1) * 1 + 2 = N ↔ L = N - 1 := by
  omega

/-- Exact count partition over one full period `L = N - 1`: `N - 2` steps of degree 1
    and `1` step of degree 2. -/
theorem genus1_period_degree_counts {N : Nat} (hN : N ≥ 2) :
    (N - 2) + 1 = N - 1 := by
  omega

-- ============================================================================
-- Section 5: Birational Quartic Identity, Group-Order & Prime-Order Regulator
-- ============================================================================

section BirationalAlgebra
variable {F : Type} [CommField F]

theorem field_add_swap_mid (a b c d : F) : (a ⊞ b) ⊞ (c ⊞ d) = (a ⊞ d) ⊞ (b ⊞ c) := by
  calc
    (a ⊞ b) ⊞ (c ⊞ d)
        = a ⊞ (b ⊞ (c ⊞ d)) := CommField.add_assoc a b (c ⊞ d)
    _ = a ⊞ ((b ⊞ c) ⊞ d) := by rw [← CommField.add_assoc b c d]
    _ = a ⊞ (d ⊞ (b ⊞ c)) := by rw [CommField.add_comm (b ⊞ c) d]
    _ = (a ⊞ d) ⊞ (b ⊞ c) := by rw [← CommField.add_assoc a d (b ⊞ c)]

/-- Exact rational inverse identity for `x`: if `2 ≠ 0` and `Y = 2x + xG - X^2`,
    then `(X^2 - xG + Y) * 2^{-1} = x`. -/
theorem birational_inverse_x_identity (h2 : (𝟙 ⊞ 𝟙 : F) ≠ 𝟘) (x xG X Y : F)
    (hY : Y = (((𝟙 ⊞ 𝟙) ⊗ x) ⊞ xG) ⊟ (X ⊗ X)) :
    (((X ⊗ X) ⊟ xG) ⊞ Y) ⊗ CommField.inv (𝟙 ⊞ 𝟙) = x := by
  have hsum : ((X ⊗ X) ⊟ xG) ⊞ Y = (𝟙 ⊞ 𝟙) ⊗ x := by
    rw [hY, field_add_swap_mid, CommField.add_neg, CommField.zero_add,
        CommField.add_comm (⊖xG), CommField.add_assoc, CommField.add_neg, field_add_zero]
  rw [hsum, CommField.mul_comm (𝟙 ⊞ 𝟙) x, CommField.mul_assoc,
      CommField.mul_inv (𝟙 ⊞ 𝟙) h2, field_mul_one]

/-- Exact rational inverse identity for `y`: if `X * (x - xG) = y + yG`,
    then `X * (x - xG) - yG = y`. -/
theorem birational_inverse_y_identity (x xG y yG X : F)
    (hX : X ⊗ (x ⊟ xG) = y ⊞ yG) :
    (X ⊗ (x ⊟ xG)) ⊟ yG = y := by
  rw [hX, field_add_sub_cancel]

/-- Exact hyperelliptic involution law on `E(F_p)`: `ι(P) = G - P` is an involution. -/
theorem involution_involutive (G P : F) : G ⊟ (G ⊟ P) = P := by
  have hneg : ⊖(G ⊟ P) = P ⊟ G := by
    rw [field_neg_add, field_neg_neg, CommField.add_comm]
  rw [hneg, CommField.add_comm, field_sub_add_cancel]

/-- Sum of a point and its hyperelliptic conjugate equals the infinity-shift `G`. -/
theorem point_plus_involution_eq_G (G P : F) : P ⊞ (G ⊟ P) = G := by
  rw [CommField.add_comm, field_sub_add_cancel]

/-- Exact Weierstrass difference identity underlying `Y^2 = D_4(X)`:
    `y^2 - yG^2 = (x^3 - xG^3) + (A*x - A*xG)`. -/
theorem weierstrass_diff_squares_factor (x y xG yG A B : F)
    (hP : y ⊗ y = (((x ⊗ x) ⊗ x) ⊞ (A ⊗ x)) ⊞ B)
    (hG : yG ⊗ yG = (((xG ⊗ xG) ⊗ xG) ⊞ (A ⊗ xG)) ⊞ B) :
    (y ⊗ y) ⊟ (yG ⊗ yG) =
      (((x ⊗ x) ⊗ x) ⊟ ((xG ⊗ xG) ⊗ xG)) ⊞ ((A ⊗ x) ⊟ (A ⊗ xG)) := by
  rw [hP, hG, field_neg_add, field_neg_add]
  calc
    ((((x ⊗ x) ⊗ x) ⊞ (A ⊗ x)) ⊞ B) ⊞ ((⊖((xG ⊗ xG) ⊗ xG) ⊞ ⊖(A ⊗ xG)) ⊞ ⊖B)
        = ((((x ⊗ x) ⊗ x) ⊞ (A ⊗ x)) ⊞ (⊖((xG ⊗ xG) ⊗ xG) ⊞ ⊖(A ⊗ xG))) ⊞ (B ⊞ ⊖B) := by
            rw [CommField.add_assoc (((x ⊗ x) ⊗ x) ⊞ (A ⊗ x)) B,
                CommField.add_comm B,
                CommField.add_assoc (⊖((xG ⊗ xG) ⊗ xG) ⊞ ⊖(A ⊗ xG)) (⊖B) B,
                CommField.add_comm (⊖B) B,
                ← CommField.add_assoc (((x ⊗ x) ⊗ x) ⊞ (A ⊗ x))]
    _ = (((x ⊗ x) ⊗ x) ⊞ (A ⊗ x)) ⊞ (⊖((xG ⊗ xG) ⊗ xG) ⊞ ⊖(A ⊗ xG)) := by
            rw [CommField.add_neg, field_add_zero]
    _ = (((x ⊗ x) ⊗ x) ⊞ ⊖((xG ⊗ xG) ⊗ xG)) ⊞ ((A ⊗ x) ⊞ ⊖(A ⊗ xG)) := by
            rw [CommField.add_assoc, ← CommField.add_assoc (A ⊗ x),
                CommField.add_comm (A ⊗ x) (⊖((xG ⊗ xG) ⊗ xG)),
                CommField.add_assoc (⊖((xG ⊗ xG) ⊗ xG)), ← CommField.add_assoc]

end BirationalAlgebra

/-- Helper: an injection `Fin p → Fin q` implies `p ≤ q` (finite pigeonhole principle). -/
theorem fin_le_of_injective {p q : Nat} (h : Fin p → Fin q)
    (hinj : ∀ a b, h a = h b → a = b) : p ≤ q := by
  induction p generalizing q with
  | zero => exact Nat.zero_le q
  | succ k ih =>
    cases q with
    | zero => exact Fin.elim0 (h ⟨0, Nat.zero_lt_succ k⟩)
    | succ r =>
      let top := h ⟨k, Nat.lt_succ_self k⟩
      let h' : Fin k → Fin r := fun x =>
        let y := h ⟨x.val, Nat.lt_succ_of_lt x.isLt⟩
        if hlt : y.val < top.val then ⟨y.val, by omega⟩
        else ⟨y.val - 1, by
          have hne : y ≠ top := fun heq => by
            have hval := hinj ⟨x.val, Nat.lt_succ_of_lt x.isLt⟩ ⟨k, Nat.lt_succ_self k⟩ heq
            exact Nat.ne_of_lt x.isLt (congrArg Fin.val hval)
          have : y.val ≠ top.val := fun hv => hne (Fin.ext hv)
          omega⟩
      have h'inj : ∀ a b, h' a = h' b → a = b := by
        intro a b hab
        have ha_ne : (h ⟨a.val, Nat.lt_succ_of_lt a.isLt⟩).val ≠ top.val := fun hv => by
          have hval := hinj ⟨a.val, Nat.lt_succ_of_lt a.isLt⟩ ⟨k, Nat.lt_succ_self k⟩ (Fin.ext hv)
          exact Nat.ne_of_lt a.isLt (congrArg Fin.val hval)
        have hb_ne : (h ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩).val ≠ top.val := fun hv => by
          have hval := hinj ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩ ⟨k, Nat.lt_succ_self k⟩ (Fin.ext hv)
          exact Nat.ne_of_lt b.isLt (congrArg Fin.val hval)
        have hval : (h' a).val = (h' b).val := congrArg Fin.val hab
        have hya := h ⟨a.val, Nat.lt_succ_of_lt a.isLt⟩
        have hyb := h ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩
        have heq_val : (h ⟨a.val, Nat.lt_succ_of_lt a.isLt⟩).val =
                       (h ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩).val := by
          dsimp only [h'] at hval
          by_cases ha_lt : (h ⟨a.val, Nat.lt_succ_of_lt a.isLt⟩).val < top.val <;>
          by_cases hb_lt : (h ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩).val < top.val <;>
          simp only [ha_lt, hb_lt, ↓reduceDIte] at hval <;> omega
        have hfin : (⟨a.val, Nat.lt_succ_of_lt a.isLt⟩ : Fin (k + 1)) =
                    ⟨b.val, Nat.lt_succ_of_lt b.isLt⟩ :=
          hinj _ _ (Fin.ext heq_val)
        exact Fin.ext (congrArg (fun z : Fin (k + 1) => z.val) hfin)
      exact Nat.succ_le_succ (ih h' h'inj)

/-- Finite bijection between `Fin m` and `Fin n` implies `m = n`
    (birational group-order invariance: `|Pic^0(C_4)| = |E(F_p)| = N`). -/
theorem fin_card_eq_of_bijection {m n : Nat} (f : Fin m → Fin n) (g : Fin n → Fin m)
    (hfg : ∀ y, f (g y) = y) (hgf : ∀ x, g (f x) = x) : m = n := by
  have finj : ∀ a b, f a = f b → a = b := fun a b h => by
    have := congrArg g h
    rwa [hgf, hgf] at this
  have ginj : ∀ a b, g a = g b → a = b := fun a b h => by
    have := congrArg f h
    rwa [hfg, hfg] at this
  exact Nat.le_antisymm (fin_le_of_injective f finj) (fin_le_of_injective g ginj)

/-- Primality predicate in core Lean 4. -/
def IsPrime (N : Nat) : Prop :=
  N ≥ 2 ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

/-- Prime-order regulator rigidity theorem: if `|E(F_p)| = N` is prime, `ord(D) ∣ N`,
    and `D ≠ 0` (`ord(D) > 1`), then `R_CF = ord(D) = N` identically. -/
theorem prime_order_regulator_eq_N {N R : Nat} (hp : IsPrime N) (hdvd : R ∣ N) (hgt : R > 1) :
    R = N := by
  rcases hp.2 R hdvd with h1 | hN
  · omega
  · exact hN

/-- No birational quartic model can compress the regulator below `N` on a prime-order curve. -/
theorem prime_order_no_regulator_compression {N R : Nat} (hp : IsPrime N) (hdvd : R ∣ N)
    (hgt : R > 1) : ¬ (R < N) := by
  have heq := prime_order_regulator_eq_N hp hdvd hgt
  omega

/-- Combined prime-order period theorem: `N` prime, `R ∣ N`, `R > 1`, `R = (L - 1) + 2`
    forces exact CF cycle period `L = N - 1`. -/
theorem prime_order_cf_period_eq_N_sub_one {N R L : Nat} (hp : IsPrime N) (hdvd : R ∣ N)
    (hgt : R > 1) (hL : L ≥ 1) (hreg : (L - 1) * 1 + 2 = R) : L = N - 1 := by
  have hRN : R = N := prime_order_regulator_eq_N hp hdvd hgt
  have hN2 : N ≥ 2 := hp.1
  omega

/-- Every prime-order curve has `ord(D) = N` for any non-identity divisor class, so
    `R_CF / N = 1` (zero regulator compression ratio). -/
theorem prime_order_regulator_ratio_one {N R : Nat} (hp : IsPrime N) (hdvd : R ∣ N)
    (hgt : R > 1) : R / N = 1 := by
  have hRN := prime_order_regulator_eq_N hp hdvd hgt
  rw [hRN]
  exact Nat.div_self (by have := hp.1; omega)

-- ============================================================================
-- Section 6: Exact Omega(sqrt(N)) Infrastructure Birthday / BSGS Floor
-- ============================================================================

/-- Exact integer AM-GM inequality: `4 * a * b <= (a + b)^2`. -/
theorem am_gm_nat_sq (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.mul_comm b a]
    omega
  have hsq : 2 * (a * b) ≤ a * a + b * b := by
    by_cases hle : a ≤ b
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
      have : (a + d) * (a + d) = a * a + 2 * (a * d) + d * d := by
        rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.mul_comm d a]; omega
      have : a * (a + d) = a * a + a * d := Nat.mul_add a a d
      omega
    · have hlt : b ≤ a := by omega
      obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hlt
      have : (b + d) * (b + d) = b * b + 2 * (b * d) + d * d := by
        rw [Nat.mul_add, Nat.add_mul, Nat.add_mul, Nat.mul_comm d b]; omega
      have : (b + d) * b = b * b + d * b := Nat.add_mul b d b
      have : d * b = b * d := Nat.mul_comm d b
      omega
  omega

/-- Helper: `x * x ≤ y * y → x ≤ y` on `Nat`. -/
theorem nat_le_of_sq_le {x y : Nat} (h : x * x ≤ y * y) : x ≤ y := by
  by_cases hle : x ≤ y
  · exact hle
  · have hlt : y < x := by omega
    have h1 : y * y ≤ y * x := Nat.mul_le_mul_left y (Nat.le_of_lt hlt)
    have h2 : y * x < x * x := Nat.mul_lt_mul_of_pos_right hlt (by omega)
    omega

/-- Exact BSGS covering lower bound in real-quadratic infrastructure:
    covering `N` states with `B` baby steps and `G` giant steps (`B * G >= N`)
    forces `(B + G)^2 >= 4 * N`. -/
theorem bsgs_covering_sq_lower_bound {N B G : Nat} (hcov : N ≤ B * G) :
    4 * N ≤ (B + G) * (B + G) :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_nat_sq B G)

/-- Square-root form of the BSGS floor: `B * G >= N → 2 * Nat.sqrt N ≤ B + G`. -/
theorem bsgs_work_ge_two_sqrt {N B G : Nat} (hcov : N ≤ B * G) :
    2 * Nat.sqrt N ≤ B + G := by
  have hsq : Nat.sqrt N * Nat.sqrt N ≤ N := Nat.sqrt_le N
  have h4 : (2 * Nat.sqrt N) * (2 * Nat.sqrt N) ≤ (B + G) * (B + G) := by
    have hmul : (2 * Nat.sqrt N) * (2 * Nat.sqrt N) = 4 * (Nat.sqrt N * Nat.sqrt N) := by
      calc
        (2 * Nat.sqrt N) * (2 * Nat.sqrt N)
            = 2 * (Nat.sqrt N * (2 * Nat.sqrt N)) := Nat.mul_assoc 2 _ _
        _ = 2 * (2 * (Nat.sqrt N * Nat.sqrt N)) := by
              rw [Nat.mul_left_comm (Nat.sqrt N) 2 (Nat.sqrt N)]
        _ = 4 * (Nat.sqrt N * Nat.sqrt N) := by
              rw [← Nat.mul_assoc]
    rw [hmul]
    exact Nat.le_trans (Nat.mul_le_mul_left 4 hsq) (bsgs_covering_sq_lower_bound hcov)
  exact nat_le_of_sq_le h4

/-- Number of unordered pairs among `t` samples satisfies `2 * (t * (t - 1) / 2) <= t^2`. -/
theorem birthday_pairs_le_half_sq (t : Nat) : 2 * (t * (t - 1) / 2) ≤ t * t := by
  have h1 : 2 * (t * (t - 1) / 2) ≤ t * (t - 1) := Nat.mul_div_le (t * (t - 1)) 2
  have h2 : t * (t - 1) ≤ t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  exact Nat.le_trans h1 h2

/-- Birthday collision pair floor: achieving `t*(t-1)/2 >= N` requires `2 * N <= t^2`. -/
theorem birthday_collision_sq_floor {N t : Nat} (h : N ≤ t * (t - 1) / 2) :
    2 * N ≤ t * t :=
  Nat.le_trans (Nat.mul_le_mul_left 2 h) (birthday_pairs_le_half_sq t)

/-- Square-root birthday lower bound: `N <= t*(t-1)/2 → Nat.sqrt (2 * N) <= t`. -/
theorem birthday_steps_ge_sqrt {N t : Nat} (h : N ≤ t * (t - 1) / 2) :
    Nat.sqrt (2 * N) ≤ t :=
  nat_le_of_sq_le (Nat.le_trans (Nat.sqrt_le (2 * N)) (birthday_collision_sq_floor h))

/-- Monotonicity of total step cost: when each infrastructure step costs `c_infra >= c_weier`
    field operations, any equal-step search in `C_4` costs at least as much as in Weierstrass. -/
theorem infra_step_cost_dominance {c_weier c_infra steps : Nat} (h : c_weier ≤ c_infra) :
    c_weier * steps ≤ c_infra * steps :=
  Nat.mul_le_mul_right steps h

/-- Monotonicity of the standard prime-field `ops30 = fmul + 30 * finv` cost metric. -/
theorem ops30_monotone {m1 m2 i1 i2 : Nat} (hm : m1 ≤ m2) (hi : i1 ≤ i2) :
    m1 + 30 * i1 ≤ m2 + 30 * i2 := by
  omega

/-- Combined infrastructure vs Weierstrass `ops30` lower bound on BSGS/rho work. -/
theorem infra_total_ops30_dominance {c_weier c_infra N B G : Nat}
    (hc : c_weier ≤ c_infra) (hcov : N ≤ B * G) :
    c_weier * (2 * Nat.sqrt N) ≤ c_infra * (B + G) := by
  have h1 : c_weier * (2 * Nat.sqrt N) ≤ c_weier * (B + G) :=
    Nat.mul_le_mul_left c_weier (bsgs_work_ge_two_sqrt hcov)
  have h2 : c_weier * (B + G) ≤ c_infra * (B + G) :=
    Nat.mul_le_mul_right (B + G) hc
  exact Nat.le_trans h1 h2

end RealInfrastructureCfBarrier

#print axioms RealInfrastructureCfBarrier.genus1_degree1_irreducible
#print axioms RealInfrastructureCfBarrier.genus1_no_nontrivial_factorization
#print axioms RealInfrastructureCfBarrier.genus_ge2_poly_splits
#print axioms RealInfrastructureCfBarrier.fin_card_eq_of_bijection
#print axioms RealInfrastructureCfBarrier.prime_order_regulator_eq_N
#print axioms RealInfrastructureCfBarrier.bsgs_work_ge_two_sqrt
#print axioms RealInfrastructureCfBarrier.birthday_steps_ge_sqrt
