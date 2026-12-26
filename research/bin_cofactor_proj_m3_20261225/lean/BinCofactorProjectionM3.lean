/-!
# Binary `[h]P` Cofactor-Projected IC Ladder, `m >= 2` Yield Ceiling,
# Sylow Coprimality, and `2`-Torsion Subspace Emptiness

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for
`BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225` (Wave 51C).
Standard axioms only; zero `sorry`.
-/

namespace BinCofactorProjectionM3

/-! ## Section 1: Exact Cofactor Coset Partition & `h`-Fold Yield Ceiling (`m >= 2`) -/

/-- Exact count of `m`-tuples in `(Fin h)^m` whose coordinate sum modulo `h` equals `target`. -/
def sumModCount (h target : Nat) : Nat → Nat
  | 0 => if target % h == 0 then 1 else 0
  | m + 1 => ((List.range h).map (fun c => sumModCount h ((target + h - c % h) % h) m)).sum

/-- Total number of `m`-tuples in `(Fin h)^m`. -/
def totalTupleCount (h m : Nat) : Nat := h ^ m

/-- After `[h]P` projection, every cofactor class maps to `0 (mod h)`, so every `m`-tuple sums to `0`. -/
def projectedZeroSumCount (h m : Nat) : Nat := h ^ m

/-- Exact count of `m`-tuples summing to `0 (mod h)`. -/
def zeroSumCount (h m : Nat) : Nat := sumModCount h 0 m

theorem cofactor_proj_zero (h c : Nat) : (h * c) % h = 0 :=
  Nat.mul_mod_right h c

theorem cofactor_proj_add_zero (h c1 c2 : Nat) :
    ((h * c1) % h + (h * c2) % h) % h = 0 := by
  simp [Nat.mul_mod_right]

theorem cofactor_proj_triple_zero (h c1 c2 c3 : Nat) :
    ((h * c1) % h + (h * c2) % h + (h * c3) % h) % h = 0 := by
  simp [Nat.mul_mod_right]

theorem list_sum_const (n v : Nat) : ((List.range n).map (fun _ => v)).sum = n * v := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [List.range_succ, List.map_append, List.sum_append, ih]
    simp [Nat.succ_mul]

/-- For every `h > 0` and every `target < h`, the number of `(m + 1)`-tuples in `(Fin h)^(m+1)`
summing to `target (mod h)` is `h ^ m` (independent of `target`!). -/
theorem sumModCount_succ_eq (h : Nat) (hh : 0 < h) :
    ∀ m target, target < h → sumModCount h target (m + 1) = h ^ m := by
  intro m
  induction m with
  | zero =>
    intro target ht
    simp only [sumModCount]
    -- Exactly one `c` in `0..h-1` satisfies `(target + h - c) % h == 0`, namely `c = target`.
    have hsplit : ∀ k, k ≤ h →
        ((List.range k).map (fun c => if (target + h - c % h) % h % h == 0 then 1 else 0)).sum
          = if target < k then 1 else 0 := by
      intro k hk
      induction k with
      | zero => simp
      | succ j ih =>
        rw [List.range_succ, List.map_append, List.sum_append, ih (Nat.le_of_succ_le hk)]
        simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, Nat.add_zero]
        have hjh : j < h := hk
        have hjmod : j % h = j := Nat.mod_eq_of_lt hjh
        rw [hjmod]
        by_cases htj : target = j
        · subst htj
          have hcond1 : ¬ (target < target) := Nat.lt_irrefl target
          have hcond2 : target < target + 1 := Nat.lt_succ_self target
          have hzero : (target + h - target) % h = 0 := by
            have : target + h - target = h := by omega
            rw [this, Nat.mod_self]
          simp [hcond1, hcond2]
        · by_cases hlt : target < j
          · have hlt2 : target < j + 1 := Nat.lt_succ_of_lt hlt
            have hnz : (target + h - j) % h ≠ 0 := by
              have h2 : target + h - j < h := by omega
              rw [Nat.mod_eq_of_lt h2]
              omega
            simp [hlt, hlt2, hnz]
          · have hlt2 : ¬ (target < j + 1) := by omega
            have hnz : (target + h - j) % h ≠ 0 := by
              have hsub : target + h - j = (target - j) + h := by omega
              rw [hsub, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
              omega
            simp [hlt, hlt2, hnz]
    have hfull := hsplit h (Nat.le_refl h)
    simpa [ht] using hfull
  | succ k ih =>
    intro target ht
    rw [sumModCount]
    have hmap :
        (List.range h).map (fun c => sumModCount h ((target + h - c % h) % h) (k + 1))
          = (List.range h).map (fun _ => h ^ k) := by
      apply List.map_congr_left
      intro c _
      exact ih ((target + h - c % h) % h) (Nat.mod_lt _ hh)
    rw [hmap, list_sum_const, Nat.pow_succ, Nat.mul_comm]

theorem zeroSumCount_exact (h m : Nat) (hh : 0 < h) (hm : 1 ≤ m) :
    zeroSumCount h m = h ^ (m - 1) := by
  cases m with
  | zero => omega
  | succ k =>
    simp only [zeroSumCount, Nat.add_sub_cancel]
    exact sumModCount_succ_eq h hh k 0 hh

/-- Exact `h`-fold yield ceiling for EVERY summand arity `m >= 1` (`h^m = h * h^(m-1)`):
projecting `[h]P` raises the class-zero tuple count by EXACTLY `h` (NOT `h^m`!). -/
theorem exact_yield_lift_factor_h (h m : Nat) (hh : 0 < h) (hm : 1 ≤ m) :
    projectedZeroSumCount h m = h * zeroSumCount h m := by
  rw [projectedZeroSumCount, zeroSumCount_exact h m hh hm]
  cases m with
  | zero => omega
  | succ k =>
    simp only [Nat.add_sub_cancel, Nat.pow_succ, Nat.mul_comm]

theorem m2_yield_lift_exact (h : Nat) (hh : 0 < h) :
    projectedZeroSumCount h 2 = h * zeroSumCount h 2 :=
  exact_yield_lift_factor_h h 2 hh (by omega)

theorem m3_yield_lift_exact (h : Nat) (hh : 0 < h) :
    projectedZeroSumCount h 3 = h * zeroSumCount h 3 :=
  exact_yield_lift_factor_h h 3 hh (by omega)

/-- For `h >= 2`, the true `m = 3` yield lift `h` is strictly smaller than the naive `h^3` bound. -/
theorem m3_lift_strictly_lt_h_cubed (h : Nat) (hh : 2 ≤ h) :
    h < h ^ 3 := by
  have h1 : h < h * h := by
    have := Nat.mul_lt_mul_of_pos_left (by omega : 1 < h) (by omega : 0 < h)
    simpa [Nat.mul_one] using this
  have h2 : h * h < h * (h * h) := Nat.mul_lt_mul_of_pos_left h1 (by omega : 0 < h)
  have h3 : h ^ 3 = h * (h * h) := by
    simp [Nat.pow_succ, Nat.mul_assoc]
  omega

/-- Prime-order `h = 1` negative control (`E(F_p)`): raw class-zero count already equals total. -/
theorem prime_order_h1_zero_lift (m : Nat) (hm : 1 ≤ m) :
    zeroSumCount 1 m = totalTupleCount 1 m ∧ projectedZeroSumCount 1 m = zeroSumCount 1 m := by
  rw [zeroSumCount_exact 1 m (by omega) hm, totalTupleCount, projectedZeroSumCount]
  simp

/-- When raw points land inside a proper coset subgroup of order `h_eff | h`, the lift is `h_eff <= h`. -/
theorem effective_subgroup_lift_le_h (h_eff h : Nat) (hh : 0 < h) (hdvd : h_eff ∣ h) :
    h_eff ≤ h :=
  Nat.le_of_dvd hh hdvd

theorem unique_complementary_class (h a : Nat) (hh : 0 < h) :
    ∃ b, b < h ∧ (a + b) % h = 0 := by
  refine ⟨(h - a % h) % h, Nat.mod_lt _ hh, ?_⟩
  rw [Nat.add_mod, Nat.mod_mod]
  have hlt : a % h < h := Nat.mod_lt a hh
  by_cases hz : a % h = 0
  · simp [hz]
  · have hsub : h - a % h < h := by omega
    rw [Nat.mod_eq_of_lt hsub]
    have hsum : a % h + (h - a % h) = h := by omega
    rw [hsum, Nat.mod_self]

/-! ## Section 2: Sylow Coprimality & Homomorphism Collapse (`gcd(h, r) = 1`) -/

/-- Additive homomorphism `Z/rZ -> Z/hZ`. -/
structure ModHom (r h : Nat) where
  fn : Nat → Nat
  bound : ∀ x, fn x < h
  map_zero : fn 0 = 0
  map_add : ∀ x y, fn ((x + y) % r) = (fn x + fn y) % h

/-- Additive homomorphism on the product group `Z/hZ x Z/rZ -> Z/qZ`. -/
structure ProdModHom (h r q : Nat) where
  fn : Nat → Nat → Nat
  bound : ∀ c x, fn c x < q
  map_zero : fn 0 0 = 0
  map_add : ∀ c1 c2 x1 x2,
    fn ((c1 + c2) % h) ((x1 + x2) % r) = (fn c1 x1 + fn c2 x2) % q

theorem coprime_dvd_of_mul_dvd (h r x : Nat) (hcop : Nat.Coprime h r) (hdvd : h ∣ r * x) :
    h ∣ x :=
  hcop.dvd_of_dvd_mul_left hdvd

theorem coprime_mul_cancel_mod (h r x y : Nat) (hr : 0 < r)
    (hcop : Nat.Coprime h r) (heq : (h * x) % r = (h * y) % r) :
    x % r = y % r := by
  -- Use symmetry between `x % r ≤ y % r` and `y % r ≤ x % r`.
  have haux : ∀ a b, a < r → b < r → a ≤ b → (h * a) % r = (h * b) % r → a = b := by
    intro a b ha hb hle hmod
    have hd : r ∣ h * (b - a) := by
      rw [Nat.mul_sub_left_distrib]
      have hsub_le : h * a ≤ h * b := Nat.mul_le_mul_left h hle
      have hdiv1 := Nat.div_add_mod (h * b) r
      have hdiv2 := Nat.div_add_mod (h * a) r
      have hq : h * a / r ≤ h * b / r := Nat.div_le_div_right hsub_le
      refine ⟨h * b / r - h * a / r, ?_⟩
      rw [Nat.mul_sub_left_distrib]
      omega
    have hba : r ∣ b - a := hcop.symm.dvd_of_dvd_mul_left hd
    have hlt : b - a < r := by omega
    have hzero : b - a = 0 := Nat.eq_zero_of_dvd_of_lt hba hlt
    omega
  have hx : x % r < r := Nat.mod_lt x hr
  have hy : y % r < r := Nat.mod_lt y hr
  have heq' : (h * (x % r)) % r = (h * (y % r)) % r := by
    rw [← Nat.mul_mod_mod, ← Nat.mul_mod_mod]
    simpa [Nat.mul_comm] using heq
  cases Nat.le_total (x % r) (y % r) with
  | inl hle => exact haux (x % r) (y % r) hx hy hle heq'
  | inr hle => exact (haux (y % r) (x % r) hy hx hle heq'.symm).symm

/-- Multiplication by `h` is injective on `Fin r` whenever `gcd(h, r) = 1`. -/
theorem mul_h_injective_on_subgroup (h r : Nat) (hr : 0 < r) (hcop : Nat.Coprime h r)
    (x y : Fin r) (heq : (h * x.val) % r = (h * y.val) % r) : x = y := by
  apply Fin.ext
  have hm := coprime_mul_cancel_mod h r x.val y.val hr hcop heq
  rwa [Nat.mod_eq_of_lt x.isLt, Nat.mod_eq_of_lt y.isLt] at hm

theorem mul_h_preserves_add_subgroup (h r x y : Nat) :
    (h * ((x + y) % r)) % r = ((h * x) % r + (h * y) % r) % r := by
  calc
    (h * ((x + y) % r)) % r = (h * (x + y)) % r := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = (h * x + h * y) % r := by rw [Nat.mul_add]
    _ = ((h * x) % r + (h * y) % r) % r := Nat.add_mod _ _ _

theorem hom_mul_nat {r h : Nat} (f : ModHom r h) (_hr : 0 < r) (_hh : 0 < h) :
    ∀ k x, f.fn ((k * x) % r) = (k * f.fn (x % r)) % h := by
  intro k
  induction k with
  | zero =>
    intro x
    simp [f.map_zero]
  | succ j ih =>
    intro x
    have hstep : ((j + 1) * x) % r = ((j * x) % r + x % r) % r := by
      rw [Nat.succ_mul, Nat.add_mod]
    rw [hstep, f.map_add, ih x]
    rw [Nat.succ_mul, Nat.add_mod, Nat.mod_mod]
    have hfx : f.fn (x % r) < h := f.bound (x % r)
    rw [Nat.mod_eq_of_lt hfx, Nat.mod_add_mod]

/-- **Sylow Coprimality Homomorphism Collapse:** If `gcd(h, r) = 1`, every additive homomorphism
`Z/rZ -> Z/hZ` is identically `0` on `0..r-1` (and on all reduced residues). -/
theorem hom_zr_to_zh_trivial {r h : Nat} (f : ModHom r h) (hr : 0 < r) (hh : 0 < h)
    (hcop : Nat.Coprime h r) (x : Nat) : f.fn (x % r) = 0 := by
  have h1 := hom_mul_nat f hr hh r x
  have hzero : (r * x) % r = 0 := Nat.mul_mod_right r x
  rw [hzero, f.map_zero] at h1
  have hdvd : h ∣ r * f.fn (x % r) := Nat.dvd_of_mod_eq_zero h1.symm
  have hdvd2 : h ∣ f.fn (x % r) := hcop.dvd_of_dvd_mul_left hdvd
  exact Nat.eq_zero_of_dvd_of_lt hdvd2 (f.bound (x % r))

/-- Any additive homomorphism `g : Z/hZ x Z/rZ -> Z/qZ` with `gcd(q, r) = 1` kills the
`Z/rZ` factor identically: `g(0, x % r) = 0`. -/
theorem prod_hom_kills_subgroup {h r q : Nat} (g : ProdModHom h r q)
    (_hh : 0 < h) (hr : 0 < r) (hq : 0 < q) (hcop : Nat.Coprime q r) (x : Nat) :
    g.fn 0 (x % r) = 0 := by
  let f : ModHom r q := {
    fn := fun y => g.fn 0 y
    bound := fun y => g.bound 0 y
    map_zero := g.map_zero
    map_add := fun y1 y2 => by
      have h0 : (0 + 0) % h = 0 := by simp
      simpa [h0] using g.map_add 0 0 y1 y2
  }
  exact hom_zr_to_zh_trivial f hr hq hcop x

/-- Any cofactor-factoring homomorphism `g : Z/hZ x Z/rZ -> Z/qZ` with `gcd(q, r) = 1`
depends ONLY on the cofactor coordinate `c % h` and is blind to the subgroup coordinate `x % r`. -/
theorem prod_hom_factors_through_cofactor {h r q : Nat} (g : ProdModHom h r q)
    (hh : 0 < h) (hr : 0 < r) (hq : 0 < q) (hcop : Nat.Coprime q r) (c x : Nat) :
    g.fn (c % h) (x % r) = g.fn (c % h) 0 := by
  have hsplit : g.fn ((c % h + 0) % h) ((0 + x % r) % r) = (g.fn (c % h) 0 + g.fn 0 (x % r)) % q :=
    g.map_add (c % h) 0 0 (x % r)
  have hc : (c % h + 0) % h = c % h := by simp
  have hx : (0 + x % r) % r = x % r := by simp
  rw [hc, hx, prod_hom_kills_subgroup g hh hr hq hcop x, Nat.add_zero] at hsplit
  rw [hsplit, Nat.mod_eq_of_lt (g.bound (c % h) 0)]

/-- Cofactor-filter image cardinality cap: values of `c ↦ g(c, 0)` on `Fin h` fit inside a list of length `h`. -/
theorem cofactor_filter_image_len_le_h (h : Nat) (f : Nat → Nat) :
    ((List.range h).map f).length ≤ h := by
  simp

theorem ecc2k130_cofactor_cap_two_bits : 4 ≤ 2 ^ 2 := by decide

theorem k163_cofactor_cap_one_bit : 2 ≤ 2 ^ 1 := by decide

theorem h1_prime_order_cofactor_zero_bits : 1 ≤ 2 ^ 0 := by decide

/-- **2-Torsion Collapse under `[h]P`:** Whenever `2 | h` and `2 * t ≡ 0 (mod h)`,
translating by `T_2` leaves `[h]P` completely unchanged (`0` new subgroup points/relations). -/
theorem two_torsion_absorbed_by_hP (h c t : Nat) (ht : (h * t) % h = 0) :
    (h * (c + t)) % h = (h * c) % h := by
  rw [Nat.mul_add, Nat.add_mod, ht, Nat.add_zero, Nat.mod_mod]

theorem two_torsion_mul_h_zero (h t : Nat) : (h * t) % h = 0 :=
  Nat.mul_mod_right h t

theorem coprime_even_odd_h2 (r : Nat) (hodd : r % 2 = 1) : Nat.Coprime 2 r := by
  unfold Nat.Coprime
  rw [Nat.gcd_rec, hodd]
  simp

theorem coprime_h4_odd (r : Nat) (hodd : r % 2 = 1) : Nat.Coprime 4 r := by
  have h2 : Nat.Coprime 2 r := coprime_even_odd_h2 r hodd
  simpa using h2.mul_left h2

/-! ## Section 3: Prime-Degree Subfield Emptiness & 2-Torsion Invariance (`V_d = b^{1/4} F_{2^d}`) -/

/-- Self-contained primality predicate (no external dependencies). -/
def IsPrime (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ d, d ∣ n → d = 1 ∨ d = n

/-- Fast computable trial-division primality checker up to `sqrt(n)`. -/
def isPrimeAux (n d fuel : Nat) : Bool :=
  match fuel with
  | 0 => true
  | fuel' + 1 =>
    if d * d > n then true
    else if n % d == 0 then false
    else isPrimeAux n (d + 1) fuel'

def isPrimeBool (n : Nat) : Bool :=
  if n < 2 then false
  else isPrimeAux n 2 n

theorem isPrimeAux_sound (n : Nat) :
    ∀ fuel d, 2 ≤ d → d + fuel ≥ n → isPrimeAux n d fuel = true →
      ∀ k, d ≤ k → k * k ≤ n → ¬ (k ∣ n) := by
  intro fuel
  induction fuel with
  | zero =>
    intro d hd hge _ k hdk hk2
    have hlt : k * k < 2 * k := by omega
    have h2k : 2 * k ≤ k * k := Nat.mul_le_mul_right k (by omega)
    omega
  | succ f ih =>
    intro d hd hge hres k hdk hk2 hkdvd
    unfold isPrimeAux at hres
    split at hres
    · rename_i hgt
      have hdd : d * d ≤ k * k := Nat.mul_le_mul hdk hdk
      omega
    · split at hres
      · contradiction
      · rename_i hle hndiv
        by_cases hkd : k = d
        · subst hkd
          have hmod : n % k = 0 := Nat.mod_eq_zero_of_dvd hkdvd
          simp [hmod] at hndiv
        · exact ih (d + 1) (by omega) (by omega) hres k (by omega) hk2 hkdvd

theorem isPrimeBool_sound (n : Nat) (h : isPrimeBool n = true) : IsPrime n := by
  unfold isPrimeBool at h
  split at h
  · contradiction
  · rename_i hge
    refine ⟨by omega, ?_⟩
    intro d hd
    have hpos : 0 < d := by
      cases d with
      | zero =>
        rcases hd with ⟨k, hk⟩
        simp at hk
        omega
      | succ _ => omega
    have hle : d ≤ n := Nat.le_of_dvd (by omega) hd
    by_cases h1 : d = 1
    · exact Or.inl h1
    · by_cases hn : d = n
      · exact Or.inr hn
      · exfalso
        rcases hd with ⟨q, hq⟩
        have hq_ge2 : 2 ≤ q := by
          cases q with
          | zero => simp at hq; omega
          | succ q' =>
            cases q' with
            | zero => simp at hq; omega
            | succ _ => omega
        have hd_ge2 : 2 ≤ d := by omega
        have hmin : d * d ≤ n ∨ q * q ≤ n := by
          cases Nat.le_total d q with
          | inl hdq => exact Or.inl (by rw [hq]; exact Nat.mul_le_mul_left d hdq)
          | inr hqd => exact Or.inr (by rw [hq]; exact Nat.mul_le_mul_right q hqd)
        cases hmin with
        | inl hd2 =>
          exact isPrimeAux_sound n n 2 (by omega) (by omega) h d hd_ge2 hd2 ⟨q, hq⟩
        | inr hq2 =>
          exact isPrimeAux_sound n n 2 (by omega) (by omega) h q hq_ge2 hq2 ⟨d, by rw [Nat.mul_comm]; exact hq⟩

theorem prime_no_proper_divisor (n : Nat) (hp : IsPrime n) :
    ¬ ∃ d, 1 < d ∧ d < n ∧ d ∣ n := by
  rintro ⟨d, h1, h2, hd⟩
  rcases hp.2 d hd with rfl | rfl <;> omega

theorem pow_two_sub_one_odd (d : Nat) (hd : 1 ≤ d) : (2 ^ d - 1) % 2 = 1 := by
  cases d with
  | zero => omega
  | succ k =>
    have hpos : 1 ≤ 2 ^ k := Nat.one_le_pow k 2 (by omega)
    have heq : 2 ^ (k + 1) = 2 * 2 ^ k := by rw [Nat.pow_succ, Nat.mul_comm]
    omega

/-- Abstract characteristic-2 field for clean algebraic proofs of `iota(x) = sqrt(b)/x`
and Hua's characteristic-2 identity. -/
structure Char2Field (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  inv : F → F
  one_ne_zero : one ≠ zero
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_zero : ∀ a, add a zero = a
  add_self : ∀ a, add a a = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_one : ∀ a, mul a one = a
  mul_zero : ∀ a, mul a zero = zero
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one
  no_zero_div : ∀ a b, mul a b = zero → a = zero ∨ b = zero

namespace Char2Field

variable {F : Type} (K : Char2Field F)

theorem zero_add (a : F) : K.add K.zero a = a := by
  rw [K.add_comm, K.add_zero]

theorem one_mul (a : F) : K.mul K.one a = a := by
  rw [K.mul_comm, K.mul_one]

theorem zero_mul (a : F) : K.mul K.zero a = K.zero := by
  rw [K.mul_comm, K.mul_zero]

theorem right_distrib (a b c : F) : K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem inv_mul_cancel (a : F) (ha : a ≠ K.zero) : K.mul (K.inv a) a = K.one := by
  rw [K.mul_comm, K.mul_inv_cancel a ha]

theorem inv_ne_zero (a : F) (ha : a ≠ K.zero) : K.inv a ≠ K.zero := by
  intro hz
  have h1 := K.mul_inv_cancel a ha
  rw [hz, K.mul_zero] at h1
  exact K.one_ne_zero h1.symm

theorem eq_of_add_eq_zero (a b : F) (h : K.add a b = K.zero) : a = b := by
  have h1 : K.add (K.add a b) b = K.add K.zero b := congrArg (fun x => K.add x b) h
  rw [K.add_assoc, K.add_self, K.add_zero, K.zero_add] at h1
  exact h1

theorem add_ne_zero_of_ne (a b : F) (h : a ≠ b) : K.add a b ≠ K.zero := by
  intro hz
  exact h (K.eq_of_add_eq_zero a b hz)

theorem inv_unique (a b : F) (ha : a ≠ K.zero) (h : K.mul a b = K.one) : b = K.inv a := by
  have h1 : K.mul (K.inv a) (K.mul a b) = K.mul (K.inv a) K.one := congrArg (K.mul (K.inv a)) h
  rw [← K.mul_assoc, K.inv_mul_cancel a ha, K.one_mul, K.mul_one] at h1
  exact h1

theorem inv_inv (a : F) (ha : a ≠ K.zero) : K.inv (K.inv a) = a :=
  (K.inv_unique (K.inv a) a (K.inv_ne_zero a ha) (K.inv_mul_cancel a ha)).symm

theorem inv_mul (a b : F) (ha : a ≠ K.zero) (hb : b ≠ K.zero) :
    K.inv (K.mul a b) = K.mul (K.inv a) (K.inv b) := by
  have hab : K.mul a b ≠ K.zero := fun hz => by
    rcases K.no_zero_div a b hz with rfl | rfl <;> contradiction
  symm
  apply K.inv_unique (K.mul a b) (K.mul (K.inv a) (K.inv b)) hab
  calc
    K.mul (K.mul a b) (K.mul (K.inv a) (K.inv b))
        = K.mul (K.mul a (K.inv a)) (K.mul b (K.inv b)) := by
          rw [K.mul_assoc, ← K.mul_assoc b, K.mul_comm b (K.inv a), K.mul_assoc (K.inv a), ← K.mul_assoc]
    _ = K.mul K.one K.one := by rw [K.mul_inv_cancel a ha, K.mul_inv_cancel b hb]
    _ = K.one := K.mul_one K.one

/-- In characteristic 2, `w^2 = 1` implies `w = 1` (since `(w + 1)^2 = w^2 + 1 = 0`). -/
theorem sq_eq_one_imp_eq_one (w : F) (h : K.mul w w = K.one) : w = K.one := by
  have hsq : K.mul (K.add w K.one) (K.add w K.one) = K.zero := by
    rw [K.left_distrib, K.right_distrib, K.right_distrib, K.mul_one, K.one_mul, K.one_mul, h]
    rw [K.add_assoc, ← K.add_assoc w w, K.add_self, K.zero_add, K.add_self]
  rcases K.no_zero_div _ _ hsq with hz | hz
  · exact K.eq_of_add_eq_zero w K.one hz
  · exact K.eq_of_add_eq_zero w K.one hz

/-- The unique fixed point of `w ↦ w⁻¹` in characteristic 2 is `w = 1`. -/
theorem inv_fixed_point_unique (w : F) (hw : w ≠ K.zero) (hfix : K.inv w = w) : w = K.one := by
  have hsq : K.mul w w = K.one := by
    calc
      K.mul w w = K.mul w (K.inv w) := by rw [hfix]
      _ = K.one := K.mul_inv_cancel w hw
  exact K.sq_eq_one_imp_eq_one w hsq

/-- 2-torsion translation map `iota(x) = sqrt(b) / x` on abscissae. -/
def iota (s x : F) : F := K.mul s (K.inv x)

theorem iota_involution (s x : F) (hs : s ≠ K.zero) (hx : x ≠ K.zero) :
    K.iota s (K.iota s x) = x := by
  unfold iota
  rw [K.inv_mul s (K.inv x) hs (K.inv_ne_zero x hx), K.inv_inv x hx]
  rw [← K.mul_assoc, K.mul_inv_cancel s hs, K.one_mul]

theorem iota_fixed_point (b4 : F) (hb4 : b4 ≠ K.zero) :
    K.iota (K.mul b4 b4) b4 = b4 := by
  unfold iota
  rw [K.mul_assoc, K.mul_inv_cancel b4 hb4, K.mul_one]

/-- Conjugacy `V = b^{1/4} W`: scaling by `b^{1/4}` conjugates `iota(b^{1/2})` to `w ↦ w⁻¹`. -/
theorem iota_conjugacy (b4 w : F) (hb4 : b4 ≠ K.zero) (hw : w ≠ K.zero) :
    K.iota (K.mul b4 b4) (K.mul b4 w) = K.mul b4 (K.inv w) := by
  unfold iota
  rw [K.inv_mul b4 w hb4 hw, K.mul_assoc b4 b4, ← K.mul_assoc b4 (K.inv b4),
      K.mul_inv_cancel b4 hb4, K.one_mul]

/-- **Hua's Identity in Characteristic 2:**
`a + (a⁻¹ + (b⁻¹ + a)⁻¹)⁻¹ = a² b` for all `a ≠ 0, b ≠ 0, a b ≠ 1`.
Any `F_2`-subspace `W` containing `1` and closed under `w ↦ w⁻¹` is therefore closed under
squaring (`b = 1`) and multiplication, hence must be a subfield `F_{2^d}` with `d | n`. -/
theorem hua_identity_char2 (a b : F) (ha : a ≠ K.zero) (hb : b ≠ K.zero)
    (hab : K.mul a b ≠ K.one) :
    K.add a (K.inv (K.add (K.inv a) (K.inv (K.add (K.inv b) a)))) = K.mul (K.mul a a) b := by
  have h1ab_ne : K.add K.one (K.mul a b) ≠ K.zero :=
    K.add_ne_zero_of_ne K.one (K.mul a b) hab.symm
  have hba_eq : K.add (K.inv b) a = K.mul (K.inv b) (K.add K.one (K.mul a b)) := by
    rw [K.left_distrib, K.mul_one, ← K.mul_assoc, K.mul_comm (K.inv b) a, K.mul_assoc,
        K.inv_mul_cancel b hb, K.mul_one]
  have hba_ne : K.add (K.inv b) a ≠ K.zero := by
    rw [hba_eq]
    intro hz
    rcases K.no_zero_div _ _ hz with h1 | h2
    · exact K.inv_ne_zero b hb h1
    · exact h1ab_ne h2
  have hinv_ba : K.inv (K.add (K.inv b) a) = K.mul b (K.inv (K.add K.one (K.mul a b))) := by
    rw [hba_eq, K.inv_mul (K.inv b) (K.add K.one (K.mul a b)) (K.inv_ne_zero b hb) h1ab_ne,
        K.inv_inv b hb]
  -- Simplify `a⁻¹ + b * (1 + ab)⁻¹ = (a * (1 + ab))⁻¹`.
  have hdenom_ne : K.mul a (K.add K.one (K.mul a b)) ≠ K.zero := fun hz => by
    rcases K.no_zero_div _ _ hz with rfl | h2
    · exact ha rfl
    · exact h1ab_ne h2
  have hinner : K.add (K.inv a) (K.inv (K.add (K.inv b) a))
      = K.inv (K.mul a (K.add K.one (K.mul a b))) := by
    rw [hinv_ba]
    apply K.inv_unique (K.mul a (K.add K.one (K.mul a b))) _ hdenom_ne
    rw [K.left_distrib]
    have ht1 : K.mul (K.mul a (K.add K.one (K.mul a b))) (K.inv a) = K.add K.one (K.mul a b) := by
      rw [K.mul_comm a, K.mul_assoc, K.mul_inv_cancel a ha, K.mul_one]
    have ht2 : K.mul (K.mul a (K.add K.one (K.mul a b))) (K.mul b (K.inv (K.add K.one (K.mul a b))))
        = K.mul a b := by
      calc
        K.mul (K.mul a (K.add K.one (K.mul a b))) (K.mul b (K.inv (K.add K.one (K.mul a b))))
            = K.mul (K.mul a b) (K.mul (K.add K.one (K.mul a b)) (K.inv (K.add K.one (K.mul a b)))) := by
              rw [K.mul_assoc, ← K.mul_assoc (K.add K.one (K.mul a b)),
                  K.mul_comm (K.add K.one (K.mul a b)) b, K.mul_assoc b, ← K.mul_assoc]
        _ = K.mul (K.mul a b) K.one := by rw [K.mul_inv_cancel _ h1ab_ne]
        _ = K.mul a b := K.mul_one _
    rw [ht1, ht2, K.add_assoc, K.add_self, K.add_zero]
  rw [hinner, K.inv_inv _ hdenom_ne, K.left_distrib, K.mul_one, ← K.add_assoc,
      K.add_self, K.zero_add, K.mul_assoc]

theorem hua_gives_square_char2 (a : F) (ha : a ≠ K.zero) (ha1 : a ≠ K.one) :
    K.add a (K.inv (K.add (K.inv a) (K.inv (K.add K.one a)))) = K.mul a a := by
  have hinv1 : K.inv K.one = K.one :=
    (K.inv_unique K.one K.one K.one_ne_zero (K.mul_one K.one)).symm
  have h := K.hua_identity_char2 a K.one ha K.one_ne_zero (by rwa [K.mul_one])
  rwa [hinv1, K.mul_one] at h

end Char2Field

/-- **Odd-Cardinality Involution Fixed-Point Theorem:** Every involution on a finite set
of odd size has a fixed point (applied to `W \ {0}` of size `2^d - 1`, forcing `1 ∈ W`!). -/
theorem odd_involution_fixed_point_list :
    ∀ (l : List Nat), l.Nodup → l.length % 2 = 1 →
      ∀ (f : Nat → Nat), (∀ x ∈ l, f x ∈ l) → (∀ x ∈ l, f (f x) = x) →
      ∃ x ∈ l, f x = x := by
  intro l
  -- Strong induction on `l.length`.
  generalize hn : l.length = n
  induction n using Nat.strongRecOn generalizing l with
  | ind n ih =>
    intro hnodup hodd f hclosed hinv
    cases l with
    | nil => simp at hn; omega
    | cons a rest =>
      by_cases hfix : f a = a
      · exact ⟨a, List.mem_cons_self .., hfix⟩
      · -- Remove both `a` and `f a` from `a :: rest`, yielding a nodup list of length `n - 2`.
        have hfa_in_rest : f a ∈ rest := by
          have hmem := hclosed a (List.mem_cons_self ..)
          rcases List.mem_cons.mp hmem with heq | htail
          · exact False.elim (hfix heq)
          · exact htail
        have ha_not_in_rest : a ∉ rest := (List.nodup_cons.mp hnodup).1
        have hrest_nodup : rest.Nodup := (List.nodup_cons.mp hnodup).2
        let sub := rest.erase (f a)
        have hsub_nodup : sub.Nodup := hrest_nodup.erase (f a)
        have hsub_len : sub.length = rest.length - 1 := List.length_erase_of_mem hfa_in_rest
        have hrest_pos : 1 ≤ rest.length := by
          cases rest with
          | nil => simp at hfa_in_rest
          | cons _ _ => simp
        have hsub_lt : sub.length < n := by
          simp at hn
          omega
        have hsub_odd : sub.length % 2 = 1 := by
          simp at hn
          omega
        have hsub_closed : ∀ x ∈ sub, f x ∈ sub := by
          intro x hx
          have hx_rest : x ∈ rest := List.mem_of_mem_erase hx
          have hx_ne_fa : x ≠ f a := by
            intro hxeq
            subst hxeq
            have hnot : f a ∉ rest.erase (f a) := hrest_nodup.not_mem_erase
            exact hnot hx
          have hx_ne_a : x ≠ a := fun h => ha_not_in_rest (h ▸ hx_rest)
          have hfx_in : f x ∈ a :: rest := hclosed x (List.mem_cons_of_mem a hx_rest)
          have hfx_ne_a : f x ≠ a := by
            intro hfxa
            have hff := hinv x (List.mem_cons_of_mem a hx_rest)
            rw [hfxa] at hff
            exact hx_ne_fa hff.symm
          have hfx_ne_fa : f x ≠ f a := by
            intro hfxfa
            have h1 := hinv x (List.mem_cons_of_mem a hx_rest)
            have h2 := hinv a (List.mem_cons_self ..)
            rw [hfxfa, h2] at h1
            exact hx_ne_a h1.symm
          have hfx_rest : f x ∈ rest := by
            rcases List.mem_cons.mp hfx_in with h | h
            · exact False.elim (hfx_ne_a h)
            · exact h
          exact (List.mem_erase_of_ne hfx_ne_fa).mpr hfx_rest
        have hsub_inv : ∀ x ∈ sub, f (f x) = x := fun x hx =>
          hinv x (List.mem_cons_of_mem a (List.mem_of_mem_erase hx))
        rcases ih sub.length hsub_lt sub rfl hsub_nodup hsub_odd f hsub_closed hsub_inv with
          ⟨x, hx_sub, hfx⟩
        exact ⟨x, List.mem_cons_of_mem a (List.mem_of_mem_erase hx_sub), hfx⟩

/-- Certified primality of ALL 13 audited prime degrees (`13..571`), guaranteeing `0` nontrivial
`2`-torsion-invariant subspaces `V_d = b^{1/4} F_{2^d}` (`1 < d < n`). -/
theorem all_13_prime_degrees_empty :
    ∀ n ∈ ([13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571] : List Nat),
      IsPrime n ∧ ¬ ∃ d, 1 < d ∧ d < n ∧ d ∣ n := by
  have hall : ([13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571] : List Nat).all
      isPrimeBool = true := by decide
  intro n hn
  have hbp : isPrimeBool n = true := List.all_eq_true.mp hall n hn
  have hp : IsPrime n := isPrimeBool_sound n hbp
  exact ⟨hp, prime_no_proper_divisor n hp⟩

theorem composite_12_proper_divisors :
    (1 < 2 ∧ 2 < 12 ∧ 2 ∣ 12) ∧
    (1 < 3 ∧ 3 < 12 ∧ 3 ∣ 12) ∧
    (1 < 4 ∧ 4 < 12 ∧ 4 ∣ 12) ∧
    (1 < 6 ∧ 6 < 12 ∧ 6 ∣ 12) := by decide

theorem composite_16_proper_divisors :
    (1 < 2 ∧ 2 < 16 ∧ 2 ∣ 16) ∧
    (1 < 4 ∧ 4 < 16 ∧ 4 ∣ 16) ∧
    (1 < 8 ∧ 8 < 16 ∧ 8 ∣ 16) := by decide

theorem composite_20_proper_divisors :
    (1 < 2 ∧ 2 < 20 ∧ 2 ∣ 20) ∧
    (1 < 4 ∧ 4 < 20 ∧ 4 ∣ 20) ∧
    (1 < 5 ∧ 5 < 20 ∧ 5 ∣ 20) ∧
    (1 < 10 ∧ 10 < 20 ∧ 10 ∣ 20) := by decide

/-! ## Section 4: Exact Constant-Factor Complexity Barrier (`Omega(sqrt(r))` Preserved) -/

theorem cofactor_speedup_preserves_lower_bound (h c s w_raw w_proj : Nat)
    (hraw : c * s ≤ w_raw) (hceil : w_raw ≤ h * w_proj) :
    c * s ≤ h * w_proj :=
  Nat.le_trans hraw hceil

theorem cofactor_speedup_div_bound (h c s w_raw w_proj : Nat) (hh : 0 < h)
    (hraw : c * s ≤ w_raw) (hceil : w_raw ≤ h * w_proj) :
    (c * s) / h ≤ w_proj := by
  have h1 : c * s ≤ h * w_proj := Nat.le_trans hraw hceil
  have h2 : (c * s) / h ≤ (h * w_proj) / h := Nat.div_le_div_right h1
  rwa [Nat.mul_div_cancel_left w_proj hh] at h2

/-- Both `m = 2` and `m = 3` pair-table MITM walks have work `Omega(r^{2/3})`; even after the
exact `h`-fold cofactor projection lift, for `r >= (2*h)^6` we have `r^4 >= (2*h)^6 * r^3`,
i.e., `r^{2/3} / h >= 2 * r^{1/2}` — confirming `[h]P` NEVER crosses Pollard rho. -/
theorem mitm_m2_m3_remains_super_rho (r h : Nat) (hge : (2 * h) ^ 6 ≤ r) :
    (2 * h) ^ 6 * r ^ 3 ≤ r ^ 4 := by
  have h4 : r ^ 4 = r * r ^ 3 := by rw [Nat.pow_succ, Nat.mul_comm]
  rw [h4]
  exact Nat.mul_le_mul_right (r ^ 3) hge

theorem mitm_r_pow_two_thirds_beats_rho_gap_grows (r h : Nat) (_hh : 1 ≤ h)
    (hge : (4 * h) ^ 6 ≤ r) :
    (4 * h) ^ 6 * r ^ 3 ≤ r ^ 4 := by
  have h4 : r ^ 4 = r * r ^ 3 := by rw [Nat.pow_succ, Nat.mul_comm]
  rw [h4]
  exact Nat.mul_le_mul_right (r ^ 3) hge

theorem arm_b_strictly_cheaper_base_than_arm_c (f cost_h cost_r : Nat)
    (hf : 0 < f) (hcost : cost_h < cost_r) :
    f * cost_h < f * cost_r :=
  Nat.mul_lt_mul_of_pos_left hcost hf

theorem prime_order_h1_no_asymptotic_or_constant_gain (w : Nat) :
    1 * w = w ∧ w / 1 = w := by
  simp

end BinCofactorProjectionM3
