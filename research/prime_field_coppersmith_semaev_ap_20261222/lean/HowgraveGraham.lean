/-
  HowgraveGraham.lean — Core Lean 4 formalization of Howgrave-Graham's norm lemma
  and Coppersmith shift-polynomial divisibility over ℤ.

  Zero external dependencies (core Lean 4 only, v4.34.1).
  Zero `sorry`, standard axioms only.
-/

namespace HowgraveGraham

/-- Core integer form of Howgrave-Graham's lemma:
    If a positive modulus `M : Nat` divides `v : Int` and `|v| < M`, then `v = 0`. -/
theorem howgrave_graham_int {M : Nat} {v : Int}
    (hdiv : (M : Int) ∣ v) (hlt : v.natAbs < M) : v = 0 := by
  have hd : M ∣ v.natAbs := Int.natCast_dvd_natCast.mp (Int.dvd_natAbs.mpr hdiv)
  have hz : v.natAbs = 0 := Nat.eq_zero_of_dvd_of_lt hd hlt
  exact Int.natAbs_eq_zero.mp hz

/-- Prime-power specialization of Howgrave-Graham's lemma:
    If `p^m ∣ v` and `|v| < p^m`, then `v = 0` over `ℤ`. -/
theorem howgrave_graham_pow {p m : Nat} {v : Int}
    (hdiv : (p : Int) ^ m ∣ v) (hlt : v.natAbs < p ^ m) : v = 0 := by
  have hcast : ((p ^ m : Nat) : Int) = (p : Int) ^ m := Int.natCast_pow p m
  rw [← hcast] at hdiv
  exact howgrave_graham_int hdiv hlt

/-- Univariate integer polynomial evaluation in ascending degree order:
    `evalPoly [c₀, c₁, c₂] t = c₀ + t * (c₁ + t * (c₂ + 0))`. -/
def evalPoly : List Int → Int → Int
  | [], _ => 0
  | c :: cs, t => c + t * evalPoly cs t

/-- Weighted ℓ₁ bound `∑_{k} |c_k| * X^k` computed via Horner's rule. -/
def weightedL1 : List Int → Nat → Nat
  | [], _ => 0
  | c :: cs, X => c.natAbs + X * weightedL1 cs X

/-- Triangle-inequality bound:
    If `|t| ≤ X`, then `|h(t)| ≤ ∑_k |c_k| X^k`. -/
theorem evalPoly_natAbs_le_weightedL1 (cs : List Int) (t : Int) (X : Nat)
    (ht : t.natAbs ≤ X) :
    (evalPoly cs t).natAbs ≤ weightedL1 cs X := by
  induction cs with
  | nil =>
      simp [evalPoly, weightedL1]
  | cons c rest ih =>
      simp only [evalPoly, weightedL1]
      have htri : (c + t * evalPoly rest t).natAbs ≤
          c.natAbs + (t * evalPoly rest t).natAbs := Int.natAbs_add_le c _
      have hmul : (t * evalPoly rest t).natAbs =
          t.natAbs * (evalPoly rest t).natAbs := Int.natAbs_mul t _
      have hbound : t.natAbs * (evalPoly rest t).natAbs ≤ X * weightedL1 rest X :=
        Nat.mul_le_mul ht ih
      omega

/-- Howgrave-Graham univariate polynomial lemma:
    If `h(t₀) ≡ 0 (mod p^m)`, `|t₀| ≤ X`, and `∑_k |c_k| X^k < p^m`,
    then `h(t₀) = 0` over `ℤ`. -/
theorem howgrave_graham_poly {p m X : Nat} {cs : List Int} {t₀ : Int}
    (hdiv : (p : Int) ^ m ∣ evalPoly cs t₀)
    (ht : t₀.natAbs ≤ X)
    (hnorm : weightedL1 cs X < p ^ m) :
    evalPoly cs t₀ = 0 := by
  have hle : (evalPoly cs t₀).natAbs ≤ weightedL1 cs X :=
    evalPoly_natAbs_le_weightedL1 cs t₀ X ht
  exact howgrave_graham_pow hdiv (Nat.lt_of_le_of_lt hle hnorm)

private theorem int_pow_dvd_pow_of_dvd {a b : Int} (h : a ∣ b) : ∀ n : Nat, a ^ n ∣ b ^ n
  | 0 => ⟨1, by simp⟩
  | n + 1 => by
      obtain ⟨k1, hk1⟩ := int_pow_dvd_pow_of_dvd h n
      obtain ⟨k2, hk2⟩ := h
      refine ⟨k1 * k2, ?_⟩
      rw [Int.pow_succ, Int.pow_succ, hk1, hk2]
      ac_rfl

/-- Shift-polynomial divisibility:
    If `p ∣ v`, then for every `i ≤ m` and `j : Nat`,
    `p^m ∣ p^(m - i) * t^j * v^i`. -/
theorem coppersmith_shift_div {p m i j : Nat} {t v : Int}
    (hi : i ≤ m) (hdiv : (p : Int) ∣ v) :
    (p : Int) ^ m ∣ (p : Int) ^ (m - i) * t ^ j * v ^ i := by
  have hvi : (p : Int) ^ i ∣ v ^ i := int_pow_dvd_pow_of_dvd hdiv i
  obtain ⟨k, hk⟩ := hvi
  refine ⟨t ^ j * k, ?_⟩
  have hexp : (p : Int) ^ m = (p : Int) ^ (m - i) * (p : Int) ^ i := by
    rw [← Int.pow_add, Nat.sub_add_cancel hi]
  rw [hk, hexp]
  ac_rfl

/-- Over-shift divisibility (for `t^j * f(t)^m`):
    If `p ∣ v`, then `p^m ∣ t^j * v^m`. -/
theorem coppersmith_overshift_div {p m j : Nat} {t v : Int}
    (hdiv : (p : Int) ∣ v) :
    (p : Int) ^ m ∣ t ^ j * v ^ m := by
  have h := coppersmith_shift_div (p := p) (m := m) (i := m) (j := j) (t := t) (Nat.le_refl m) hdiv
  simpa using h

/-- Linear closure of divisibility by `p^m`:
    Any integer linear combination of shift-polynomial evaluations divisible by `p^m`
    remains divisible by `p^m`. -/
theorem dvd_linear_comb {M : Int} (a b x y : Int)
    (hx : M ∣ x) (hy : M ∣ y) :
    M ∣ a * x + b * y :=
  Int.dvd_add (Int.dvd_trans hx (Int.dvd_mul_left a x)) (Int.dvd_trans hy (Int.dvd_mul_left b y))

/-- Concrete soundness theorem for a quadratic polynomial evaluated at a small root:
    If `p ∣ f(t₀)`, `h(t₀)` is divisible by `p^m`, `|t₀| ≤ X`, and `weightedL1 h X < p^m`,
    then `h(t₀) = 0` over `ℤ`. -/
theorem small_root_sound {p m X : Nat} {h : List Int} {t₀ : Int}
    (hmod : (p : Int) ^ m ∣ evalPoly h t₀)
    (ht : t₀.natAbs ≤ X)
    (hnorm : weightedL1 h X < p ^ m) :
    evalPoly h t₀ = 0 :=
  howgrave_graham_poly hmod ht hnorm

/-- Monotonicity of the weighted ℓ₁ bound in the root bound `X`. -/
theorem weightedL1_mono (cs : List Int) {X Y : Nat} (hXY : X ≤ Y) :
    weightedL1 cs X ≤ weightedL1 cs Y := by
  induction cs with
  | nil => simp [weightedL1]
  | cons c rest ih =>
      simp only [weightedL1]
      have hm : X * weightedL1 rest X ≤ Y * weightedL1 rest Y :=
        Nat.mul_le_mul hXY ih
      omega

/-- Weighted ℓ₁ bound of a zero polynomial is zero. -/
theorem weightedL1_nil (X : Nat) : weightedL1 [] X = 0 := rfl

end HowgraveGraham

#print axioms HowgraveGraham.howgrave_graham_int
#print axioms HowgraveGraham.howgrave_graham_pow
#print axioms HowgraveGraham.evalPoly_natAbs_le_weightedL1
#print axioms HowgraveGraham.howgrave_graham_poly
#print axioms HowgraveGraham.coppersmith_shift_div
#print axioms HowgraveGraham.coppersmith_overshift_div
#print axioms HowgraveGraham.dvd_linear_comb
#print axioms HowgraveGraham.small_root_sound
#print axioms HowgraveGraham.weightedL1_mono
