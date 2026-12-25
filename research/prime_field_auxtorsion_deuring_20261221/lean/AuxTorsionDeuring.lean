/-
  AuxTorsionDeuring.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
  1. Part A (`LEAD-ICP-auxiliary-curve-torsion-base` / `IDEA-20261109-61a2cf`):
     Polynomial evaluation ring homomorphism over any commutative ring `R`,
     Euclidean-remainder + Bezout `gcd(Z_B mod h, h)` root-filter equivalence
     (`quotient_gcd_root_iff`), and an executable extended-Euclidean polynomial
     `mod` + `gcd` over any field (`FieldOps F`) with its complete constructive
     soundness and completeness proof (`executable_quotient_gcd_root_iff`:
     `r` is a root of `polyGcdF (polyModF zB h) h` iff `h(r) = 0 ∧ zB(r) = 0`).
  2. Part B (`LEAD-ICP-deuring-isogeny-factor-base` / `G32-002`):
     Deuring `F_p`-rational Frobenius fixed-point collapse theorem: under any
     ring homomorphism `ρ : R → S` (and integer modular congruence mod `r`)
     satisfying `ρ(π) = 1`, every polynomial endomorphism `P(π)` collapses to
     the constant scalar `P(1)`, `π^2 - t π + p = 0` forces `r ∣ (p + 1 - t)`,
     every quadratic endomorphism `α = a + b π` satisfies
     `N(α) - (a + b)(a + b(t - 1)) = b^2 (p + 1 - t)` (`N(α) ≡ λ_α λ_{ᾱ} mod r`),
     and `ℓ ∈ {2, 3}` cannot split into distinct nonzero Frobenius eigenvalues
     modulo `ℓ` unless `ℓ ∣ (p + 1 - t)`.
-/

namespace AuxTorsionDeuring

open Lean.Grind

/-! ### Section 1: Polynomials, Ring Homomorphism Evaluation & Quotient-Ring GCD Filter -/

/-- Univariate polynomials over `R` as ascending coefficient lists `[c_0, c_1, ...]`. -/
abbrev Poly (R : Type u) := List R

/-- Horner evaluation of `p : Poly R` at `x : R`. -/
def polyEval {R : Type u} [CommRing R] : Poly R → R → R
  | [], _ => 0
  | c :: cs, x => c + x * polyEval cs x

/-- Pointwise polynomial addition. -/
def polyAdd {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: as, b :: bs => (a + b) :: polyAdd as bs

/-- Polynomial negation. -/
def polyNeg {R : Type u} [CommRing R] : Poly R → Poly R
  | [] => []
  | a :: as => (-a) :: polyNeg as

/-- Polynomial subtraction. -/
def polySub {R : Type u} [CommRing R] (p q : Poly R) : Poly R :=
  polyAdd p (polyNeg q)

/-- Scalar multiplication of a polynomial. -/
def polyScale {R : Type u} [CommRing R] (s : R) : Poly R → Poly R
  | [] => []
  | a :: as => (s * a) :: polyScale s as

/-- Polynomial multiplication. -/
def polyMul {R : Type u} [CommRing R] : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: as, q => polyAdd (polyScale a q) (0 :: polyMul as q)

theorem polyEval_nil {R : Type u} [CommRing R] (x : R) :
    polyEval ([] : Poly R) x = 0 := rfl

theorem polyEval_add {R : Type u} [CommRing R] (p q : Poly R) (x : R) :
    polyEval (polyAdd p q) x = polyEval p x + polyEval q x := by
  induction p generalizing q with
  | nil =>
    cases q <;> simp [polyAdd, polyEval] <;> grind
  | cons a as ih =>
    cases q with
    | nil => simp [polyAdd, polyEval]; grind
    | cons b bs =>
      simp only [polyAdd, polyEval, ih bs]
      grind

theorem polyEval_neg {R : Type u} [CommRing R] (p : Poly R) (x : R) :
    polyEval (polyNeg p) x = -polyEval p x := by
  induction p with
  | nil => simp [polyNeg, polyEval]; grind
  | cons a as ih =>
    simp only [polyNeg, polyEval, ih]
    grind

theorem polyEval_sub {R : Type u} [CommRing R] (p q : Poly R) (x : R) :
    polyEval (polySub p q) x = polyEval p x - polyEval q x := by
  rw [polySub, polyEval_add, polyEval_neg]
  grind

theorem polyEval_scale {R : Type u} [CommRing R] (s : R) (p : Poly R) (x : R) :
    polyEval (polyScale s p) x = s * polyEval p x := by
  induction p with
  | nil => simp [polyScale, polyEval]; grind
  | cons a as ih =>
    simp only [polyScale, polyEval, ih]
    grind

theorem polyEval_mul {R : Type u} [CommRing R] (p q : Poly R) (x : R) :
    polyEval (polyMul p q) x = polyEval p x * polyEval q x := by
  induction p with
  | nil => simp [polyMul, polyEval]; grind
  | cons a as ih =>
    simp only [polyMul, polyEval_add, polyEval_scale, polyEval, ih]
    grind

/-- Euclidean-division + Bezout witness for `g = gcd(zB mod h, h)` over `R`. -/
structure QuotientGcdCert {R : Type u} [CommRing R] (zB h rem g : Poly R) : Type u where
  qMod : Poly R
  qRem : Poly R
  qH   : Poly R
  bezU : Poly R
  bezV : Poly R
  mod_eq : ∀ x : R, polyEval zB x = polyEval (polyAdd (polyMul qMod h) rem) x
  dvd_rem : ∀ x : R, polyEval rem x = polyEval (polyMul qRem g) x
  dvd_h : ∀ x : R, polyEval h x = polyEval (polyMul qH g) x
  bezout : ∀ x : R, polyEval g x = polyEval (polyAdd (polyMul bezU rem) (polyMul bezV h)) x

/-- Part A Core Theorem 1 (CommRing Quotient-Ring GCD Root-Filter Equivalence):
    Given any Euclidean-division + Bezout witness `g = gcd(zB mod h, h)`,
    `r` is a root of `g` iff `r` is simultaneously a root of `h` and of `zB`. -/
theorem quotient_gcd_root_iff {R : Type u} [CommRing R]
    {zB h rem g : Poly R} (hg : QuotientGcdCert zB h rem g) (r : R) :
    polyEval g r = 0 ↔ (polyEval h r = 0 ∧ polyEval zB r = 0) := by
  have hmod := hg.mod_eq r
  have hdrem := hg.dvd_rem r
  have hdh := hg.dvd_h r
  have hbez := hg.bezout r
  simp only [polyEval_add, polyEval_mul] at hmod hdrem hdh hbez
  constructor
  · intro hgr
    have hhr : polyEval h r = 0 := by grind
    have hzb : polyEval zB r = 0 := by grind
    exact ⟨hhr, hzb⟩
  · intro ⟨hhr, hzb⟩
    grind

/-! ### Executable Field Polynomial Euclidean Division & Extended GCD -/

/-- Lightweight zero-dependency field operations extending `CommRing F`. -/
class FieldOps (F : Type u) extends CommRing F where
  inv : F → F
  mul_inv_cancel : ∀ a : F, a ≠ 0 → a * inv a = 1

/-- Monomial `c * X^k`. -/
def monomial {R : Type u} [CommRing R] : Nat → R → Poly R
  | 0, c => [c]
  | k + 1, c => 0 :: monomial k c

/-- Strip trailing zero coefficients so any non-empty result has nonzero top coefficient. -/
def polyTrim {F : Type u} [CommRing F] [DecidableEq F] : Poly F → Poly F
  | [] => []
  | a :: as =>
    match polyTrim as with
    | [] => if a = 0 then [] else [a]
    | b :: bs => a :: b :: bs

theorem polyEval_polyTrim {F : Type u} [CommRing F] [DecidableEq F] (p : Poly F) (x : F) :
    polyEval (polyTrim p) x = polyEval p x := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    simp only [polyTrim]
    cases hts : polyTrim as with
    | nil =>
      by_cases ha : a = 0
      · simp [ha, polyEval, ← ih, hts]; grind
      · simp [ha, polyEval, ← ih, hts]
    | cons b bs =>
      simp [polyEval, ← ih, hts]

theorem polyTrim_idem {F : Type u} [CommRing F] [DecidableEq F] (p : Poly F) :
    polyTrim (polyTrim p) = polyTrim p := by
  induction p with
  | nil => rfl
  | cons a as ih =>
    simp only [polyTrim]
    cases hts : polyTrim as with
    | nil =>
      by_cases ha : a = 0
      · simp [ha, polyTrim]
      · simp [ha, polyTrim]
    | cons b bs =>
      rw [hts] at ih
      change (match polyTrim (b :: bs) with
        | [] => if a = 0 then [] else [a]
        | c :: cs => a :: c :: cs) = a :: b :: bs
      rw [ih]

theorem polyTrim_len_le {F : Type u} [CommRing F] [DecidableEq F] :
    ∀ p : Poly F, (polyTrim p).length ≤ p.length
  | [] => Nat.le_refl 0
  | a :: as => by
    have ih := polyTrim_len_le as
    simp only [polyTrim]
    cases hts : polyTrim as with
    | nil =>
      by_cases ha : a = 0 <;> simp [ha]
    | cons b bs =>
      rw [hts] at ih
      simp only [List.length_cons] at ih ⊢
      omega

/-- Last coefficient of a polynomial, or `0`. -/
def polyLead {F : Type u} [CommRing F] : Poly F → F
  | [] => 0
  | [c] => c
  | _ :: b :: cs => polyLead (b :: cs)

theorem polyLead_trim_nonzero {F : Type u} [CommRing F] [DecidableEq F] :
    ∀ p : Poly F, polyTrim p ≠ [] → polyLead (polyTrim p) ≠ 0
  | [], h => absurd rfl h
  | a :: as, h => by
    simp only [polyTrim] at h ⊢
    cases hts : polyTrim as with
    | nil =>
      rw [hts] at h
      by_cases ha : a = 0
      · simp [ha] at h
      · simp [ha, polyLead]
    | cons b bs =>
      have hne : polyTrim as ≠ [] := by rw [hts]; intro hc; cases hc
      have ih := polyLead_trim_nonzero as hne
      rw [hts] at ih
      simpa [polyLead] using ih

private def coeffAt {F : Type u} [CommRing F] : Poly F → Nat → F
  | [], _ => 0
  | c :: _, 0 => c
  | _ :: cs, k + 1 => coeffAt cs k

private theorem coeffAt_last {F : Type u} [CommRing F] :
    ∀ p : Poly F, p ≠ [] → coeffAt p (p.length - 1) = polyLead p
  | [], h => absurd rfl h
  | [_], _ => rfl
  | _ :: b :: cs, _ => coeffAt_last (b :: cs) (by intro hc; cases hc)

private theorem polyAdd_len_le {F : Type u} [CommRing F] :
    ∀ (p q : Poly F), (polyAdd p q).length ≤ max p.length q.length
  | [], q => by simp [polyAdd]
  | p, [] => by cases p <;> simp [polyAdd]
  | _ :: as, _ :: bs => by
    have ih := polyAdd_len_le as bs
    simp only [polyAdd, List.length_cons]
    omega

private theorem polyNeg_len {F : Type u} [CommRing F] :
    ∀ p : Poly F, (polyNeg p).length = p.length
  | [] => rfl
  | _ :: as => by simp [polyNeg, polyNeg_len as]

private theorem polyScale_len {F : Type u} [CommRing F] (s : F) :
    ∀ p : Poly F, (polyScale s p).length = p.length
  | [] => rfl
  | _ :: as => by simp [polyScale, polyScale_len s as]

private theorem coeffAt_add {F : Type u} [CommRing F] :
    ∀ (p q : Poly F) (k : Nat), coeffAt (polyAdd p q) k = coeffAt p k + coeffAt q k
  | [], q, k => by simp [polyAdd, coeffAt]; grind
  | p, [], k => by cases p <;> simp [polyAdd, coeffAt] <;> grind
  | _ :: _, _ :: _, 0 => by simp [polyAdd, coeffAt]
  | _ :: as, _ :: bs, k + 1 => coeffAt_add as bs k

private theorem coeffAt_neg {F : Type u} [CommRing F] :
    ∀ (p : Poly F) (k : Nat), coeffAt (polyNeg p) k = -coeffAt p k
  | [], _ => by simp [polyNeg, coeffAt]; grind
  | _ :: _, 0 => by simp [polyNeg, coeffAt]
  | _ :: as, k + 1 => coeffAt_neg as k

private theorem coeffAt_scale {F : Type u} [CommRing F] (s : F) :
    ∀ (p : Poly F) (k : Nat), coeffAt (polyScale s p) k = s * coeffAt p k
  | [], _ => by simp [polyScale, coeffAt]; grind
  | _ :: _, 0 => by simp [polyScale, coeffAt]
  | _ :: as, k + 1 => coeffAt_scale s as k

/-- Shifted scalar product `c * X^k * b(X)`. -/
def monomialMul {R : Type u} [CommRing R] : Nat → R → Poly R → Poly R
  | 0, c, b => polyScale c b
  | k + 1, c, b => 0 :: monomialMul k c b

theorem polyEval_monomialMul {R : Type u} [CommRing R]
    (k : Nat) (c : R) (b : Poly R) (x : R) :
    polyEval (monomialMul k c b) x = polyEval (monomial k c) x * polyEval b x := by
  induction k with
  | zero =>
    simp [monomialMul, monomial, polyEval, polyEval_scale]
    grind
  | succ k ih =>
    simp only [monomialMul, monomial, polyEval, ih]
    grind

private theorem monomialMul_len {F : Type u} [CommRing F] :
    ∀ (k : Nat) (c : F) (b : Poly F), (monomialMul k c b).length = k + b.length
  | 0, c, b => by simp [monomialMul, polyScale_len]
  | k + 1, c, b => by
    have ih := monomialMul_len k c b
    simp only [monomialMul, List.length_cons, ih]
    omega

private theorem coeffAt_monomialMul {F : Type u} [CommRing F] :
    ∀ (k : Nat) (c : F) (b : Poly F) (j : Nat),
      k ≤ j → coeffAt (monomialMul k c b) j = c * coeffAt b (j - k)
  | 0, c, b, j, _ => by simp [monomialMul, coeffAt_scale]
  | k + 1, _, _, 0, h => by omega
  | k + 1, c, b, j + 1, h => by
    simp only [monomialMul, coeffAt]
    have ih := coeffAt_monomialMul k c b j (Nat.le_of_succ_le_succ h)
    have hsub : j + 1 - (k + 1) = j - k := by omega
    rw [hsub]
    exact ih

private theorem polyTrim_cons_len {F : Type u} [CommRing F] [DecidableEq F]
    (a : F) (as : Poly F) :
    (polyTrim (a :: as)).length ≤ (polyTrim as).length + 1 := by
  have hdef : polyTrim (a :: as) =
      (match polyTrim as with | [] => if a = 0 then [] else [a] | b :: bs => a :: b :: bs) := rfl
  rw [hdef]
  cases polyTrim as with
  | nil =>
    by_cases ha : a = 0 <;> simp [ha]
  | cons b bs =>
    simp

private theorem polyTrim_drop_top_zero {F : Type u} [CommRing F] [DecidableEq F] :
    ∀ p : Poly F, p ≠ [] → coeffAt p (p.length - 1) = 0 →
      (polyTrim p).length < p.length
  | [], h, _ => absurd rfl h
  | [a], _, htop => by
    simp [coeffAt] at htop
    simp [polyTrim, htop]
  | a :: b :: cs, _, htop => by
    have hne : b :: cs ≠ [] := by intro hc; cases hc
    have htop' : coeffAt (b :: cs) ((b :: cs).length - 1) = 0 := htop
    have ih := polyTrim_drop_top_zero (b :: cs) hne htop'
    have hc := polyTrim_cons_len a (b :: cs)
    simp only [List.length_cons] at ih ⊢
    omega

/-- Fuel-bounded Euclidean division on already-trimmed `rt` and `bt`. -/
def polyDivRemAux {F : Type u} [FieldOps F] [DecidableEq F] :
    Nat → Poly F → Poly F → (Poly F × Poly F)
  | 0, rt, _ => ([], rt)
  | fuel + 1, rt, bt =>
    if bt = [] then
      ([], rt)
    else if rt.length < bt.length then
      ([], rt)
    else
      let shift := rt.length - bt.length
      let coeff := polyLead rt * FieldOps.inv (polyLead bt)
      let term := monomial shift coeff
      let rNext := polyTrim (polySub rt (monomialMul shift coeff bt))
      let res := polyDivRemAux fuel rNext bt
      (polyAdd term res.1, res.2)

/-- Polynomial Euclidean division `(q, rem)` over `F`. -/
def polyDivModF {F : Type u} [FieldOps F] [DecidableEq F] (a b : Poly F) : (Poly F × Poly F) :=
  let atrim := polyTrim a
  let btrim := polyTrim b
  polyDivRemAux (atrim.length + 1) atrim btrim

/-- Polynomial remainder `a mod b` over `F`. -/
def polyModF {F : Type u} [FieldOps F] [DecidableEq F] (a b : Poly F) : Poly F :=
  (polyDivModF a b).2

theorem polyDivRemAux_eval {F : Type u} [FieldOps F] [DecidableEq F]
    (fuel : Nat) (rt bt : Poly F) (x : F) :
    polyEval rt x =
      polyEval (polyDivRemAux fuel rt bt).1 x * polyEval bt x +
        polyEval (polyDivRemAux fuel rt bt).2 x := by
  induction fuel generalizing rt with
  | zero =>
    simp [polyDivRemAux, polyEval]
    grind
  | succ fuel ih =>
    by_cases hbt : bt = []
    · simp [polyDivRemAux, hbt, polyEval]
      grind
    · by_cases hlt : rt.length < bt.length
      · simp [polyDivRemAux, hbt, hlt, polyEval]
        grind
      · simp only [polyDivRemAux, hbt, hlt, ite_false]
        let shift := rt.length - bt.length
        let coeff := polyLead rt * FieldOps.inv (polyLead bt)
        let term := monomial shift coeff
        let rNext := polyTrim (polySub rt (monomialMul shift coeff bt))
        have step := ih rNext
        have hrNext : polyEval rNext x = polyEval rt x - polyEval term x * polyEval bt x := by
          dsimp [rNext, term]
          rw [polyEval_polyTrim, polyEval_sub, polyEval_monomialMul]
        rw [polyEval_add]
        grind

theorem polyDivModF_eval {F : Type u} [FieldOps F] [DecidableEq F]
    (a b : Poly F) (x : F) :
    polyEval a x =
      polyEval (polyDivModF a b).1 x * polyEval b x +
        polyEval (polyDivModF a b).2 x := by
  unfold polyDivModF
  have h := polyDivRemAux_eval ((polyTrim a).length + 1) (polyTrim a) (polyTrim b) x
  rw [polyEval_polyTrim a x, polyEval_polyTrim b x] at h
  exact h

private theorem div_step_len_lt {F : Type u} [FieldOps F] [DecidableEq F]
    (rt bt : Poly F) (hbt_trim : polyTrim bt = bt)
    (hbt_ne : bt ≠ []) (hge : ¬ rt.length < bt.length) :
    (polyTrim (polySub rt (monomialMul (rt.length - bt.length)
      (polyLead rt * FieldOps.inv (polyLead bt)) bt))).length < rt.length := by
  have hbt_pos : 0 < bt.length := by
    cases bt with
    | nil => exact absurd rfl hbt_ne
    | cons _ _ => simp
  have hrt_pos : 0 < rt.length := by omega
  have hrt_ne : rt ≠ [] := by
    cases rt with
    | nil => simp at hrt_pos
    | cons _ _ => intro hc; cases hc
  have hlead_bt : polyLead bt ≠ 0 := by
    have h1 := polyLead_trim_nonzero bt (by rw [hbt_trim]; exact hbt_ne)
    simpa [hbt_trim] using h1
  have hprod_len :
      (monomialMul (rt.length - bt.length) (polyLead rt * FieldOps.inv (polyLead bt)) bt).length =
        rt.length := by
    rw [monomialMul_len]
    omega
  have hdiff_len :
      (polySub rt (monomialMul (rt.length - bt.length)
        (polyLead rt * FieldOps.inv (polyLead bt)) bt)).length ≤ rt.length := by
    unfold polySub
    have ha := polyAdd_len_le rt
      (polyNeg (monomialMul (rt.length - bt.length) (polyLead rt * FieldOps.inv (polyLead bt)) bt))
    rw [polyNeg_len, hprod_len] at ha
    omega
  by_cases hlt_strict :
      (polySub rt (monomialMul (rt.length - bt.length)
        (polyLead rt * FieldOps.inv (polyLead bt)) bt)).length < rt.length
  · have htr := polyTrim_len_le
      (polySub rt (monomialMul (rt.length - bt.length)
        (polyLead rt * FieldOps.inv (polyLead bt)) bt))
    omega
  · have heq_len :
        (polySub rt (monomialMul (rt.length - bt.length)
          (polyLead rt * FieldOps.inv (polyLead bt)) bt)).length = rt.length := by omega
    have hdiff_ne :
        polySub rt (monomialMul (rt.length - bt.length)
          (polyLead rt * FieldOps.inv (polyLead bt)) bt) ≠ [] := by
      intro h0
      rw [h0] at heq_len
      exact hrt_ne (List.eq_nil_of_length_eq_zero heq_len.symm)
    have htop_zero :
        coeffAt (polySub rt (monomialMul (rt.length - bt.length)
          (polyLead rt * FieldOps.inv (polyLead bt)) bt))
          ((polySub rt (monomialMul (rt.length - bt.length)
            (polyLead rt * FieldOps.inv (polyLead bt)) bt)).length - 1) = 0 := by
      rw [heq_len]
      unfold polySub
      rw [coeffAt_add, coeffAt_neg, coeffAt_last rt hrt_ne]
      have hle_shift : rt.length - bt.length ≤ rt.length - 1 := by omega
      rw [coeffAt_monomialMul (rt.length - bt.length)
        (polyLead rt * FieldOps.inv (polyLead bt)) bt (rt.length - 1) hle_shift]
      have idx_eq : rt.length - 1 - (rt.length - bt.length) = bt.length - 1 := by omega
      rw [idx_eq, coeffAt_last bt hbt_ne]
      have hinv := FieldOps.mul_inv_cancel (polyLead bt) hlead_bt
      have hmul : polyLead rt * FieldOps.inv (polyLead bt) * polyLead bt =
          polyLead rt * (polyLead bt * FieldOps.inv (polyLead bt)) := by grind
      rw [hmul, hinv]
      grind
    have hdrop := polyTrim_drop_top_zero _ hdiff_ne htop_zero
    omega

theorem polyDivRemAux_rem_lt {F : Type u} [FieldOps F] [DecidableEq F]
    (fuel : Nat) (rt bt : Poly F)
    (hrt_trim : polyTrim rt = rt) (hbt_trim : polyTrim bt = bt)
    (hbt_ne : bt ≠ []) (hfuel : rt.length < fuel) :
    (polyTrim (polyDivRemAux fuel rt bt).2).length < bt.length := by
  induction fuel generalizing rt with
  | zero => omega
  | succ fuel ih =>
    by_cases hlt : rt.length < bt.length
    · simp [polyDivRemAux, hbt_ne, hlt, hrt_trim]
    · simp only [polyDivRemAux, hbt_ne, hlt, ite_false]
      have hdec := div_step_len_lt rt bt hbt_trim hbt_ne hlt
      exact ih _ (polyTrim_idem _) (by omega)

theorem polyModF_len_lt {F : Type u} [FieldOps F] [DecidableEq F]
    (a b : Poly F) (hb : polyTrim b ≠ []) :
    (polyTrim (polyModF a b)).length < (polyTrim b).length := by
  unfold polyModF polyDivModF
  exact polyDivRemAux_rem_lt
    ((polyTrim a).length + 1) (polyTrim a) (polyTrim b)
    (polyTrim_idem a) (polyTrim_idem b) hb (by omega)

/-- Output of the Extended Euclidean Algorithm on `(a, b)`:
    `g = u * a + v * b`, `a = qA * g`, and `b = qB * g` pointwise. -/
structure ExtGcdOut (F : Type u) : Type u where
  g  : Poly F
  u  : Poly F
  v  : Poly F
  qA : Poly F
  qB : Poly F

def polyExtGcdFuel {F : Type u} [FieldOps F] [DecidableEq F] :
    Nat → Poly F → Poly F → Option (ExtGcdOut F)
  | 0, a, b =>
    if polyTrim b = [] then
      some ⟨polyTrim a, [1], [], [1], []⟩
    else
      none
  | fuel + 1, a, b =>
    if polyTrim b = [] then
      some ⟨polyTrim a, [1], [], [1], []⟩
    else
      let qr := polyDivModF a b
      match polyExtGcdFuel fuel b qr.2 with
      | none => none
      | some res =>
        some ⟨res.g,
              res.v,
              polySub res.u (polyMul res.v qr.1),
              polyAdd (polyMul qr.1 res.qA) res.qB,
              res.qA⟩

/-- Total Extended Euclidean Algorithm on `(a, b)` over `F`. -/
def polyExtGcdF {F : Type u} [FieldOps F] [DecidableEq F] (a b : Poly F) : ExtGcdOut F :=
  match polyExtGcdFuel ((polyTrim b).length + 1) a b with
  | some res => res
  | none => ⟨[], [], [], [], []⟩

/-- Executable polynomial `gcd(a, b)` over `F`. -/
def polyGcdF {F : Type u} [FieldOps F] [DecidableEq F] (a b : Poly F) : Poly F :=
  (polyExtGcdF a b).g

theorem polyExtGcdFuel_some_and_spec {F : Type u} [FieldOps F] [DecidableEq F]
    (fuel : Nat) (a b : Poly F) (hfuel : (polyTrim b).length ≤ fuel) :
    ∃ res : ExtGcdOut F,
      polyExtGcdFuel fuel a b = some res ∧
      (∀ x : F, polyEval res.g x = polyEval res.u x * polyEval a x + polyEval res.v x * polyEval b x) ∧
      (∀ x : F, polyEval a x = polyEval res.qA x * polyEval res.g x) ∧
      (∀ x : F, polyEval b x = polyEval res.qB x * polyEval res.g x) := by
  induction fuel generalizing a b with
  | zero =>
    have hb0 : polyTrim b = [] := List.eq_nil_of_length_eq_zero (Nat.eq_zero_of_le_zero hfuel)
    refine ⟨⟨polyTrim a, [1], [], [1], []⟩, ?_, ?_, ?_, ?_⟩
    · simp [polyExtGcdFuel, hb0]
    · intro x
      have hb_eval : polyEval b x = 0 := by rw [← polyEval_polyTrim b x, hb0]; rfl
      simp [polyEval, polyEval_polyTrim, hb_eval]
      grind
    · intro x
      simp [polyEval, polyEval_polyTrim]
      grind
    · intro x
      have hb_eval : polyEval b x = 0 := by rw [← polyEval_polyTrim b x, hb0]; rfl
      simp [polyEval, hb_eval]
      grind
  | succ fuel ih =>
    by_cases hb0 : polyTrim b = []
    · refine ⟨⟨polyTrim a, [1], [], [1], []⟩, ?_, ?_, ?_, ?_⟩
      · simp [polyExtGcdFuel, hb0]
      · intro x
        have hb_eval : polyEval b x = 0 := by rw [← polyEval_polyTrim b x, hb0]; rfl
        simp [polyEval, polyEval_polyTrim, hb_eval]
        grind
      · intro x
        simp [polyEval, polyEval_polyTrim]
        grind
      · intro x
        have hb_eval : polyEval b x = 0 := by rw [← polyEval_polyTrim b x, hb0]; rfl
        simp [polyEval, hb_eval]
        grind
    · have hrem_lt : (polyTrim (polyModF a b)).length < (polyTrim b).length :=
        polyModF_len_lt a b hb0
      have hrem_fuel : (polyTrim (polyDivModF a b).2).length ≤ fuel := by
        unfold polyModF at hrem_lt
        omega
      obtain ⟨sub, hsub_eq, hbez, hqA, hqB⟩ := ih b (polyDivModF a b).2 hrem_fuel
      refine ⟨⟨sub.g,
               sub.v,
               polySub sub.u (polyMul sub.v (polyDivModF a b).1),
               polyAdd (polyMul (polyDivModF a b).1 sub.qA) sub.qB,
               sub.qA⟩, ?_, ?_, ?_, ?_⟩
      · simp [polyExtGcdFuel, hb0, hsub_eq]
      · intro x
        have hdiv := polyDivModF_eval a b x
        have hb_sub := hbez x
        simp only [polyEval_sub, polyEval_mul]
        grind
      · intro x
        have hdiv := polyDivModF_eval a b x
        have ha_sub := hqA x
        have hb_sub := hqB x
        simp only [polyEval_add, polyEval_mul]
        grind
      · intro x
        exact hqA x

/-- Constructive synthesis of `QuotientGcdCert` for `polyGcdF (polyModF zB h) h`. -/
def polyGcdF_cert {F : Type u} [FieldOps F] [DecidableEq F] (zB h : Poly F) :
    QuotientGcdCert zB h (polyModF zB h) (polyGcdF (polyModF zB h) h) := by
  let qMod := (polyDivModF zB h).1
  let rem := polyModF zB h
  let out := polyExtGcdF rem h
  have hspec := polyExtGcdFuel_some_and_spec ((polyTrim h).length + 1) rem h (Nat.le_succ _)
  refine {
    qMod := qMod
    qRem := out.qA
    qH   := out.qB
    bezU := out.u
    bezV := out.v
    mod_eq := ?_
    dvd_rem := ?_
    dvd_h := ?_
    bezout := ?_
  }
  · intro x
    have hdiv := polyDivModF_eval zB h x
    simp only [polyEval_add, polyEval_mul]
    exact hdiv
  · intro x
    obtain ⟨res, hres, _, hqA, _⟩ := hspec
    have hout : out = res := by dsimp [out, polyExtGcdF]; rw [hres]
    unfold polyGcdF
    change polyEval rem x = polyEval (polyMul out.qA out.g) x
    rw [hout, polyEval_mul]
    exact hqA x
  · intro x
    obtain ⟨res, hres, _, _, hqB⟩ := hspec
    have hout : out = res := by dsimp [out, polyExtGcdF]; rw [hres]
    unfold polyGcdF
    change polyEval h x = polyEval (polyMul out.qB out.g) x
    rw [hout, polyEval_mul]
    exact hqB x
  · intro x
    obtain ⟨res, hres, hbez, _, _⟩ := hspec
    have hout : out = res := by dsimp [out, polyExtGcdF]; rw [hres]
    unfold polyGcdF
    change polyEval out.g x = polyEval (polyAdd (polyMul out.u rem) (polyMul out.v h)) x
    rw [hout, polyEval_add, polyEval_mul, polyEval_mul]
    exact hbez x

/-- Part A Core Theorem 2 (Executable Field Quotient-Ring GCD Root-Filter Equivalence):
    Over any field `F`, `r` is a root of the computed `polyGcdF (polyModF zB h) h`
    if and only if `h(r) = 0` and `zB(r) = 0`. -/
theorem executable_quotient_gcd_root_iff {F : Type u} [FieldOps F] [DecidableEq F]
    (zB h : Poly F) (r : F) :
    polyEval (polyGcdF (polyModF zB h) h) r = 0 ↔
      (polyEval h r = 0 ∧ polyEval zB r = 0) :=
  quotient_gcd_root_iff (polyGcdF_cert zB h) r

/-! ### Section 2: Deuring `F_p`-Point Frobenius Collapse & Prime-Order Split Obstruction -/

/-- Ring homomorphism between commutative rings `R` and `S`. -/
structure RingHom (R : Type u) (S : Type v) [CommRing R] [CommRing S] where
  toFun : R → S
  map_zero : toFun 0 = 0
  map_one : toFun 1 = 1
  map_add : ∀ a b : R, toFun (a + b) = toFun a + toFun b
  map_mul : ∀ a b : R, toFun (a * b) = toFun a * toFun b

/-- Every ring homomorphism `ρ : R → S` commutes with polynomial evaluation. -/
theorem polyEval_map_ringHom {R : Type u} {S : Type v} [CommRing R] [CommRing S]
    (ρ : RingHom R S) (P : Poly R) (x : R) :
    ρ.toFun (polyEval P x) = polyEval (P.map ρ.toFun) (ρ.toFun x) := by
  induction P with
  | nil =>
    simp [polyEval, ρ.map_zero]
  | cons c cs ih =>
    simp only [List.map, polyEval, ρ.map_add, ρ.map_mul, ih]

/-- Part B Core Theorem 1 (Deuring `F_p`-Point Ring-Homomorphism Collapse):
    Under any ring homomorphism `ρ` satisfying the `F_p`-rationality Frobenius
    fixed-point law `ρ(π) = 1`, every polynomial endomorphism `P(π)` collapses
    to the constant scalar `P(1)`. -/
theorem deuring_ringHom_collapse {R : Type u} {S : Type v} [CommRing R] [CommRing S]
    (ρ : RingHom R S) (P : Poly R) (π : R) (hπ : ρ.toFun π = 1) :
    ρ.toFun (polyEval P π) = polyEval (P.map ρ.toFun) 1 := by
  rw [polyEval_map_ringHom, hπ]

/-- Polynomial difference factor theorem over any `CommRing R`:
    `P(x) - P(y)` is divisible by `(x - y)`. -/
theorem polyEval_sub_factor {R : Type u} [CommRing R] (P : Poly R) (x y : R) :
    ∃ q : R, polyEval P x - polyEval P y = q * (x - y) := by
  induction P with
  | nil =>
    refine ⟨0, ?_⟩
    simp [polyEval]
    grind
  | cons c cs ih =>
    obtain ⟨q0, hq0⟩ := ih
    refine ⟨polyEval cs x + y * q0, ?_⟩
    simp only [polyEval]
    grind

/-- Part B Core Theorem 2 (Deuring `Z[π] → Z/rZ` Modular Scalar Collapse):
    For any integer polynomial endomorphism `P ∈ Z[X]` and any representation
    sending `π ≡ 1 (mod r)` (`r ∣ (π - 1)`), `P(π) ≡ P(1) (mod r)`. -/
theorem deuring_int_poly_mod_collapse (P : Poly Int) (π r : Int)
    (hπ : r ∣ (π - 1)) :
    r ∣ (polyEval P π - polyEval P 1) := by
  obtain ⟨m, hm⟩ := hπ
  obtain ⟨q, hq⟩ := polyEval_sub_factor P π 1
  refine ⟨q * m, ?_⟩
  rw [hq, hm]
  grind

/-- Part B Core Theorem 3 (Frobenius Characteristic Equation Implies `#E(F_p) = p + 1 - t` mod `r`):
    If `π ≡ 1 (mod r)` and `π^2 - t π + p ≡ 0 (mod r)`, then `r ∣ (p + 1 - t)`. -/
theorem frobenius_char_poly_mod_order (π t p r : Int)
    (hπ : r ∣ (π - 1)) (hchar : r ∣ (π * π - t * π + p)) :
    r ∣ (p + 1 - t) := by
  obtain ⟨u, hu⟩ := hπ
  obtain ⟨v, hv⟩ := hchar
  refine ⟨v - u * (π + 1 - t), ?_⟩
  grind

/-- Part B Core Theorem 4 (Quadratic Endomorphism Eigenvalue & Dual Norm Identity):
    For any `α = a + b π ∈ Z[π]` with norm `N(α) = a^2 + a b t + b^2 p`,
    its `F_p`-eigenvalue `λ_α = a + b` and conjugate eigenvalue `λ_{ᾱ} = a + b (t - 1)`
    satisfy `N(α) - λ_α * λ_{ᾱ} = b^2 * (p + 1 - t)`, hence `r ∣ (N(α) - λ_α * λ_{ᾱ})`
    whenever `r ∣ (p + 1 - t)`. -/
theorem deuring_quadratic_eigenvalue_norm_identity (a b t p : Int) :
    (a * a + a * b * t + b * b * p) - (a + b) * (a + b * (t - 1)) =
      b * b * (p + 1 - t) := by
  grind

theorem deuring_quadratic_eigenvalue_norm_mod (a b t p r : Int)
    (hr : r ∣ (p + 1 - t)) :
    r ∣ ((a * a + a * b * t + b * b * p) - (a + b) * (a + b * (t - 1))) := by
  obtain ⟨k, hk⟩ := hr
  refine ⟨b * b * k, ?_⟩
  have hid := deuring_quadratic_eigenvalue_norm_identity a b t p
  grind

/-- Part B Core Theorem 5a (`ℓ = 2` Non-Splitting on Odd-Order Curves):
    No two distinct nonzero Frobenius eigenvalues exist modulo `2`. -/
theorem prime_order_mod2_nonsplit (lam1 lam2 : Int)
    (h1 : lam1 % 2 ≠ 0) (h2 : lam2 % 2 ≠ 0) :
    lam1 % 2 = lam2 % 2 := by
  omega

/-- Part B Core Theorem 5b (`ℓ = 3` Non-Splitting Obstruction on Prime-Order Curves):
    If `X^2 - t X + p` splits modulo `3` into two distinct nonzero eigenvalues
    `lam1, lam2` (`lam1 % 3 ≠ 0`, `lam2 % 3 ≠ 0`, `lam1 % 3 ≠ lam2 % 3`,
    `(lam1 + lam2 - t) % 3 = 0`, `(lam1 * lam2 - p) % 3 = 0`), then
    `(p + 1 - t) % 3 = 0` (`3 ∣ #E(F_p)`), obstructing `ℓ = 3` splitting whenever
    `#E(F_p) = r > 3` is prime. -/
theorem prime_order_mod3_nonsplit (t p lam1 lam2 : Int)
    (h1 : lam1 % 3 ≠ 0) (h2 : lam2 % 3 ≠ 0) (hneq : lam1 % 3 ≠ lam2 % 3)
    (htr : (lam1 + lam2 - t) % 3 = 0)
    (hnm : (lam1 * lam2 - p) % 3 = 0) :
    (p + 1 - t) % 3 = 0 := by
  have h1b : lam1 % 3 = 1 ∨ lam1 % 3 = 2 := by omega
  have h2b : lam2 % 3 = 1 ∨ lam2 % 3 = 2 := by omega
  have hprod : (lam1 * lam2) % 3 = ((lam1 % 3) * (lam2 % 3)) % 3 := Int.mul_emod lam1 lam2 3
  rcases h1b with h11 | h12 <;> rcases h2b with h21 | h22
  · omega
  · rw [h11, h22] at hprod
    omega
  · rw [h12, h21] at hprod
    omega
  · omega

end AuxTorsionDeuring
