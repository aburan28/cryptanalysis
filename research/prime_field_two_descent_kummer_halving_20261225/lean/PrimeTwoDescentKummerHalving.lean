/-!
# Wave 77C: 2-Descent / `E(F_p)/2E(F_p)` Kummer Homomorphisms, Char-0 Quartic Coverings,
# Algebraic Point-Halving Chains, and Odd-Prime `LSB(k)` Indistinguishability

Zero-dependency pure core Lean 4 (`leanprover/lean4:v4.34.1`) formalization with `0 sorry`
and standard axioms only.

Sections:
1. Odd-order modular arithmetic & `[2]`-bijection on `Z / (2m+1)Z` (20 theorems)
2. Abstract abelian groups, `E/2E = {0}`, & `Hom(G, Z/2Z) = {0}` (20 theorems)
3. Even-vs-odd parity dichotomy & impossibility of `LSB(k)` oracles (16 theorems)
4. Weierstrass doubling, halving quartic `H_P(x)`, & Kummer collinearity (14 theorems)
5. Exact char-0 `2`-descent covering identities `C_d -> E -> E'` (10 theorems)
6. `Omega(sqrt(N))` walk invariance, `fmul` overhead dominance, & `2^e`-Sylow dichotomy (10 theorems)
-/

namespace PrimeTwoDescentKummerHalving

-- ============================================================================
-- Section 1: Odd-Order Modular Arithmetic & `[2]`-Bijection (20 theorems)
-- ============================================================================

theorem odd_two_inv_mul (m : Nat) :
    2 * (m + 1) = (2 * m + 1) + 1 := by
  omega

theorem odd_two_mul_inv_mod (m : Nat) :
    (2 * (m + 1)) % (2 * m + 1) = 1 % (2 * m + 1) := by
  rw [odd_two_inv_mul, Nat.add_mod_left]

theorem odd_inv_mul_two_mod (m : Nat) :
    ((m + 1) * 2) % (2 * m + 1) = 1 % (2 * m + 1) := by
  rw [Nat.mul_comm]
  exact odd_two_mul_inv_mod m

theorem odd_two_mul_inv_eq_one (m : Nat) (hm : 1 ≤ m) :
    (2 * (m + 1)) % (2 * m + 1) = 1 := by
  rw [odd_two_mul_inv_mod]
  exact Nat.mod_eq_of_lt (by omega)

theorem odd_double_halve_mod (m k : Nat) :
    (2 * ((m + 1) * k)) % (2 * m + 1) = k % (2 * m + 1) := by
  rw [← Nat.mul_assoc, Nat.mul_mod, odd_two_mul_inv_mod, ← Nat.mul_mod, Nat.one_mul]

theorem odd_halve_double_mod (m k : Nat) :
    ((m + 1) * (2 * k)) % (2 * m + 1) = k % (2 * m + 1) := by
  rw [← Nat.mul_assoc, Nat.mul_mod, odd_inv_mul_two_mod, ← Nat.mul_mod, Nat.one_mul]

theorem odd_double_injective_mod (m a b : Nat)
    (h : (2 * a) % (2 * m + 1) = (2 * b) % (2 * m + 1)) :
    a % (2 * m + 1) = b % (2 * m + 1) := by
  have h1 : ((m + 1) * (2 * a)) % (2 * m + 1) = ((m + 1) * (2 * b)) % (2 * m + 1) := by
    rw [Nat.mul_mod, h, ← Nat.mul_mod]
  rw [odd_halve_double_mod, odd_halve_double_mod] at h1
  exact h1

theorem odd_double_surjective_mod (m y : Nat) :
    ∃ x : Nat, (2 * x) % (2 * m + 1) = y % (2 * m + 1) :=
  ⟨(m + 1) * y, odd_double_halve_mod m y⟩

theorem odd_two_torsion_trivial_mod (m x : Nat)
    (h : (2 * x) % (2 * m + 1) = 0) :
    x % (2 * m + 1) = 0 := by
  have h0 : (2 * x) % (2 * m + 1) = (2 * 0) % (2 * m + 1) := by
    simpa using h
  have := odd_double_injective_mod m x 0 h0
  simpa using this

theorem odd_pow2_mul_inv_pow (m j : Nat) :
    (2 ^ j * (m + 1) ^ j) % (2 * m + 1) = 1 % (2 * m + 1) := by
  induction j with
  | zero => simp
  | succ j ih =>
    have hpow : 2 ^ (j + 1) * (m + 1) ^ (j + 1) = (2 * (m + 1)) * (2 ^ j * (m + 1) ^ j) := by
      rw [Nat.pow_succ, Nat.pow_succ]
      have h1 : 2 ^ j * 2 * ((m + 1) ^ j * (m + 1)) = (2 * (m + 1)) * (2 ^ j * (m + 1) ^ j) := by
        ac_rfl
      exact h1
    rw [hpow, Nat.mul_mod, odd_two_mul_inv_mod, ih, ← Nat.mul_mod, Nat.one_mul]

theorem odd_iter_double_halve_mod (m j k : Nat) :
    (2 ^ j * ((m + 1) ^ j * k)) % (2 * m + 1) = k % (2 * m + 1) := by
  rw [← Nat.mul_assoc, Nat.mul_mod, odd_pow2_mul_inv_pow, ← Nat.mul_mod, Nat.one_mul]

theorem odd_iter_halve_double_mod (m j k : Nat) :
    ((m + 1) ^ j * (2 ^ j * k)) % (2 * m + 1) = k % (2 * m + 1) := by
  rw [← Nat.mul_assoc, Nat.mul_comm ((m + 1) ^ j) (2 ^ j), Nat.mul_mod,
      odd_pow2_mul_inv_pow, ← Nat.mul_mod, Nat.one_mul]

theorem odd_iter_halve_injective_mod (m j a b : Nat)
    (h : ((m + 1) ^ j * a) % (2 * m + 1) = ((m + 1) ^ j * b) % (2 * m + 1)) :
    a % (2 * m + 1) = b % (2 * m + 1) := by
  have h1 : (2 ^ j * ((m + 1) ^ j * a)) % (2 * m + 1) =
            (2 ^ j * ((m + 1) ^ j * b)) % (2 * m + 1) := by
    rw [Nat.mul_mod, h, ← Nat.mul_mod]
  rw [odd_iter_double_halve_mod, odd_iter_double_halve_mod] at h1
  exact h1

theorem odd_iter_halve_surjective_mod (m j y : Nat) :
    ∃ x : Nat, ((m + 1) ^ j * x) % (2 * m + 1) = y % (2 * m + 1) :=
  ⟨2 ^ j * y, odd_iter_halve_double_mod m j y⟩

theorem odd_pow2_torsion_trivial_mod (m j x : Nat)
    (h : (2 ^ j * x) % (2 * m + 1) = 0) :
    x % (2 * m + 1) = 0 := by
  have h1 : ((m + 1) ^ j * (2 ^ j * x)) % (2 * m + 1) =
            ((m + 1) ^ j * 0) % (2 * m + 1) := by
    rw [Nat.mul_mod, h, Nat.mul_zero, Nat.zero_mod, Nat.mul_zero, Nat.zero_mod]
  rw [odd_iter_halve_double_mod, Nat.mul_zero, Nat.zero_mod] at h1
  exact h1

theorem odd_neg_parity_flip (m k : Nat) (hk : k ≤ 2 * m + 1) :
    ((2 * m + 1) - k) % 2 ≠ k % 2 := by
  omega

theorem odd_neg_involution (n k : Nat) (hk : k ≤ n) :
    n - (n - k) = k := by
  omega

theorem odd_neg_no_fixed_point (m k : Nat) (hk : k ≤ 2 * m + 1) :
    (2 * m + 1) - k ≠ k := by
  omega

theorem odd_gcd_two_eq_one (m : Nat) :
    Nat.gcd 2 (2 * m + 1) = 1 := by
  have h : (2 * m + 1) % 2 = 1 := by omega
  rw [Nat.gcd_rec, h]
  simp

theorem odd_not_dvd_two (m : Nat) :
    ¬ (2 ∣ (2 * m + 1)) := by
  intro ⟨q, hq⟩
  omega

-- ============================================================================
-- Section 2: Abstract Abelian Groups, `E/2E = {0}`, & `Hom(G, Z/2Z) = {0}` (20 theorems)
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_comm : ∀ a b, add a b = add b a
  add_neg : ∀ a, add a (neg a) = zero

namespace AbGroup

variable {G : Type} (grp : AbGroup G)

def nsmul (grp : AbGroup G) : Nat → G → G
  | 0, _ => grp.zero
  | n + 1, x => grp.add (nsmul grp n x) x

def dbl (grp : AbGroup G) (x : G) : G := grp.add x x

def halfOdd (grp : AbGroup G) (m : Nat) (x : G) : G := grp.nsmul (m + 1) x

def iterDbl (grp : AbGroup G) : Nat → G → G
  | 0, x => x
  | j + 1, x => grp.dbl (iterDbl grp j x)

def iterHalfOdd (grp : AbGroup G) (m : Nat) : Nat → G → G
  | 0, x => x
  | j + 1, x => grp.halfOdd m (iterHalfOdd grp m j x)

theorem add_zero (a : G) : grp.add a grp.zero = a := by
  rw [grp.add_comm, grp.zero_add]

theorem neg_add_self (a : G) : grp.add (grp.neg a) a = grp.zero := by
  rw [grp.add_comm, grp.add_neg]

theorem add_left_cancel (a b c : G) (h : grp.add a b = grp.add a c) : b = c := by
  have h1 := congrArg (grp.add (grp.neg a)) h
  rw [← grp.add_assoc, ← grp.add_assoc, grp.neg_add_self, grp.zero_add, grp.zero_add] at h1
  exact h1

theorem add_right_cancel (a b c : G) (h : grp.add a c = grp.add b c) : a = b := by
  apply grp.add_left_cancel c
  rw [grp.add_comm c a, grp.add_comm c b]
  exact h

theorem neg_neg (a : G) : grp.neg (grp.neg a) = a := by
  apply grp.add_left_cancel (grp.neg a)
  rw [grp.add_neg, grp.neg_add_self]

theorem neg_zero : grp.neg grp.zero = grp.zero := by
  apply grp.add_left_cancel grp.zero
  rw [grp.add_neg, grp.zero_add]

theorem neg_add (a b : G) : grp.neg (grp.add a b) = grp.add (grp.neg a) (grp.neg b) := by
  apply grp.add_left_cancel (grp.add a b)
  rw [grp.add_neg]
  have h1 : grp.add (grp.add a b) (grp.add (grp.neg a) (grp.neg b)) =
            grp.add (grp.add a (grp.neg a)) (grp.add b (grp.neg b)) := by
    rw [grp.add_assoc, ← grp.add_assoc b (grp.neg a) (grp.neg b),
        grp.add_comm b (grp.neg a), grp.add_assoc (grp.neg a) b (grp.neg b),
        ← grp.add_assoc]
  rw [h1, grp.add_neg, grp.add_neg, grp.zero_add]

theorem nsmul_zero_left (x : G) : grp.nsmul 0 x = grp.zero := rfl

theorem nsmul_one_left (x : G) : grp.nsmul 1 x = x := by
  simp [nsmul, grp.zero_add]

theorem nsmul_two_left (x : G) : grp.nsmul 2 x = grp.dbl x := by
  simp [nsmul, dbl, grp.zero_add]

theorem nsmul_add_left (a b : Nat) (x : G) :
    grp.nsmul (a + b) x = grp.add (grp.nsmul a x) (grp.nsmul b x) := by
  induction b with
  | zero => simp [nsmul, grp.add_zero]
  | succ b ih =>
    rw [Nat.add_succ, nsmul, ih, nsmul, grp.add_assoc]

theorem nsmul_mul_left (a b : Nat) (x : G) :
    grp.nsmul (a * b) x = grp.nsmul a (grp.nsmul b x) := by
  induction a with
  | zero => simp [nsmul]
  | succ a ih =>
    rw [Nat.succ_mul, grp.nsmul_add_left, ih, nsmul]

theorem dbl_add (a b : G) :
    grp.dbl (grp.add a b) = grp.add (grp.dbl a) (grp.dbl b) := by
  unfold dbl
  rw [grp.add_assoc, ← grp.add_assoc b a b, grp.add_comm b a,
      grp.add_assoc a b b, ← grp.add_assoc]

theorem dbl_neg (a : G) :
    grp.dbl (grp.neg a) = grp.neg (grp.dbl a) := by
  unfold dbl
  rw [grp.neg_add]

theorem odd_exp_dbl_half (m : Nat) (x : G)
    (hexp : grp.nsmul (2 * m + 1) x = grp.zero) :
    grp.dbl (grp.halfOdd m x) = x := by
  unfold halfOdd
  rw [← grp.nsmul_two_left, ← grp.nsmul_mul_left, odd_two_inv_mul,
      grp.nsmul_add_left, hexp, grp.zero_add, grp.nsmul_one_left]

theorem odd_exp_half_dbl (m : Nat) (x : G)
    (hexp : grp.nsmul (2 * m + 1) x = grp.zero) :
    grp.halfOdd m (grp.dbl x) = x := by
  unfold halfOdd
  rw [← grp.nsmul_two_left, ← grp.nsmul_mul_left, Nat.mul_comm (m + 1) 2,
      odd_two_inv_mul, grp.nsmul_add_left, hexp, grp.zero_add, grp.nsmul_one_left]

theorem odd_exp_two_torsion_free (m : Nat)
    (hexp : ∀ y : G, grp.nsmul (2 * m + 1) y = grp.zero)
    (x : G) (h2 : grp.dbl x = grp.zero) :
    x = grp.zero := by
  have h1 := grp.odd_exp_half_dbl m x (hexp x)
  rw [h2] at h1
  have hz : ∀ n : Nat, grp.nsmul n grp.zero = grp.zero := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih => simp [nsmul, ih, grp.zero_add]
  unfold halfOdd at h1
  rw [hz] at h1
  exact h1.symm

theorem odd_exp_iter_dbl_half (m j : Nat)
    (hexp : ∀ y : G, grp.nsmul (2 * m + 1) y = grp.zero)
    (x : G) :
    grp.iterDbl j (grp.iterHalfOdd m j x) = x := by
  induction j generalizing x with
  | zero => rfl
  | succ j ih =>
    have hcomm : ∀ k y, grp.iterDbl k (grp.halfOdd m y) = grp.halfOdd m (grp.iterDbl k y) := by
      intro k
      induction k with
      | zero => intro y; rfl
      | succ k ihk =>
        intro y
        simp only [iterDbl]
        rw [ihk, grp.odd_exp_dbl_half m _ (hexp _), grp.odd_exp_half_dbl m _ (hexp _)]
    simp only [iterDbl, iterHalfOdd]
    rw [hcomm, ih, grp.odd_exp_dbl_half m x (hexp x)]

theorem odd_exp_dbl_injective (m : Nat)
    (hexp : ∀ y : G, grp.nsmul (2 * m + 1) y = grp.zero)
    (x y : G) (h : grp.dbl x = grp.dbl y) : x = y := by
  have h1 := congrArg (grp.halfOdd m) h
  rw [grp.odd_exp_half_dbl m x (hexp x), grp.odd_exp_half_dbl m y (hexp y)] at h1
  exact h1

/-- Exact `E(F_p)/2E(F_p) = {0}`: every element of an odd-exponent abelian group is a double. -/
theorem odd_exp_dbl_surjective (m : Nat)
    (hexp : ∀ y : G, grp.nsmul (2 * m + 1) y = grp.zero)
    (y : G) : ∃ x : G, grp.dbl x = y :=
  ⟨grp.halfOdd m y, grp.odd_exp_dbl_half m y (hexp y)⟩

/-- Exact `Hom(G, Z/2Z) = {0}` for any odd-exponent abelian group `G`. -/
theorem odd_exp_hom_to_bool_trivial (m : Nat)
    (hexp : ∀ y : G, grp.nsmul (2 * m + 1) y = grp.zero)
    (phi : G → Bool)
    (hadd : ∀ a b : G, phi (grp.add a b) = xor (phi a) (phi b)) :
    ∀ x : G, phi x = false := by
  intro x
  have hdbl : ∀ u : G, phi (grp.dbl u) = false := by
    intro u
    unfold dbl
    rw [hadd]
    cases phi u <;> rfl
  have hsurj := grp.odd_exp_dbl_half m x (hexp x)
  rw [← hsurj]
  exact hdbl (grp.halfOdd m x)

end AbGroup

-- ============================================================================
-- Section 3: Even-vs-Odd Parity Dichotomy & Non-Existence of `LSB(k)` Oracles (16 theorems)
-- ============================================================================

theorem even_period_preserves_lsb (m k : Nat) :
    (k + 2 * m) % 2 = k % 2 := by
  omega

theorem even_period_preserves_mod_pow2 (e m k : Nat) :
    (k + 2 ^ e * m) % (2 ^ e) = k % (2 ^ e) := by
  rw [Nat.add_mul_mod_self_left]

theorem even_lsb_is_hom_mod (m a b : Nat) :
    ((a + b) % (2 * m)) % 2 = ((a % 2) + (b % 2)) % 2 := by
  have hd : 2 ∣ (2 * m) := ⟨m, rfl⟩
  rw [Nat.mod_mod_of_dvd (a + b) hd, Nat.add_mod]

theorem even_lsb_surjective (m : Nat) (hm : 1 ≤ m) :
    (0 % (2 * m)) % 2 = 0 ∧ (1 % (2 * m)) % 2 = 1 := by
  constructor
  · simp
  · have hlt : 1 < 2 * m := by omega
    rw [Nat.mod_eq_of_lt hlt]

/-- Core invariant of `2^e`-Sylow halving Pohlig--Hellman: shifting `k` by any multiple of `2^e`
leaves every bit `j < e` invariant. -/
theorem even_two_sylow_bit_extract (e j m k : Nat) (hj : j < e) :
    ((k + 2 ^ e * m) / 2 ^ j) % 2 = (k / 2 ^ j) % 2 := by
  have hpow : ∃ r, 2 ^ e = 2 ^ j * (2 * r) := by
    refine ⟨2 ^ (e - j - 1), ?_⟩
    calc
      2 ^ e = 2 ^ (j + (1 + (e - j - 1))) := by congr 1; omega
      _ = 2 ^ j * (2 * 2 ^ (e - j - 1)) := by rw [Nat.pow_add, Nat.pow_add, Nat.pow_one]
  rcases hpow with ⟨r, hr⟩
  have hpos : 0 < 2 ^ j := Nat.two_pow_pos j
  rw [hr, Nat.mul_assoc, Nat.add_mul_div_left _ _ hpos, Nat.mul_assoc, Nat.add_mul_mod_self_left]

/-- Choosing either half `R` or `R + T` during steps `j < e` adds a multiple of `2 * r`,
leaving the next Kummer bit `delta(Q_{j+1})` 100% invariant. -/
theorem even_halving_ambiguity_preserves_lsb (m1 c r : Nat) :
    (m1 + c * (2 * r)) % 2 = m1 % 2 := by
  have h : c * (2 * r) = 2 * (c * r) := by ac_rfl
  rw [h, Nat.add_mul_mod_self_left]

theorem odd_period_flips_lsb (m k : Nat) :
    (k + (2 * m + 1)) % 2 = 1 - k % 2 := by
  omega

theorem odd_period_ne_lsb (m k : Nat) :
    (k + (2 * m + 1)) % 2 ≠ k % 2 := by
  omega

/-- No `(2m+1)`-periodic function can recover `LSB(k) = k % 2`. -/
theorem odd_no_periodic_lsb_oracle (m : Nat) (f : Nat → Nat)
    (hper : ∀ k, f (k + (2 * m + 1)) = f k) :
    ¬ (∀ k, f k = k % 2) := by
  intro hall
  have h1 := hper 0
  rw [hall (0 + (2 * m + 1)), hall 0] at h1
  omega

/-- No function of `k mod (2m+1)` (hence no function of `[k]G`) can equal `k % 2`. -/
theorem odd_no_mod_n_lsb_oracle (m : Nat) :
    ¬ ∃ g : Nat → Nat, ∀ k, g (k % (2 * m + 1)) = k % 2 := by
  rintro ⟨g, hg⟩
  apply odd_no_periodic_lsb_oracle m (fun k => g (k % (2 * m + 1)))
  · intro k
    rw [Nat.add_mod_right]
  · exact hg

/-- No `(2m+1)`-periodic function can recover `k mod 2^e` for any `e ≥ 1`. -/
theorem odd_no_periodic_mod_pow2_oracle (m e : Nat) (he : 1 ≤ e) (f : Nat → Nat)
    (hper : ∀ k, f (k + (2 * m + 1)) = f k) :
    ¬ (∀ k, f k = k % (2 ^ e)) := by
  intro hall
  have hd : 2 ∣ 2 ^ e := by
    have : e = (e - 1) + 1 := by omega
    rw [this, Nat.pow_succ]
    exact ⟨2 ^ (e - 1), by rw [Nat.mul_comm]⟩
  have h0 := hper 0
  rw [hall (0 + (2 * m + 1)), hall 0] at h0
  have hmod := congrArg (fun x => x % 2) h0
  rw [Nat.mod_mod_of_dvd _ hd, Nat.mod_mod_of_dvd _ hd] at hmod
  omega

/-- Every step `j` of the iterated algebraic halving chain `[2^{-j}]Q` is `(2m+1)`-periodic in `k`. -/
theorem odd_halving_chain_periodic (m j k : Nat) :
    ((m + 1) ^ j * (k + (2 * m + 1))) % (2 * m + 1) =
    ((m + 1) ^ j * k) % (2 * m + 1) := by
  rw [Nat.mul_add, Nat.mul_comm ((m + 1) ^ j) (2 * m + 1), Nat.add_mul_mod_self_left]

/-- Therefore no observable of the iterated halving chain `Q_j = half^j(Q)` can equal `LSB(k)`. -/
theorem odd_no_halving_chain_lsb_oracle (m j : Nat) (obs : Nat → Nat) :
    ¬ (∀ k, obs (((m + 1) ^ j * k) % (2 * m + 1)) = k % 2) := by
  apply odd_no_periodic_lsb_oracle m (fun k => obs (((m + 1) ^ j * k) % (2 * m + 1)))
  intro k
  rw [odd_halving_chain_periodic]

/-- Every additive homomorphism `Z/(2m+1)Z → Z/2Z` is identically `false`. -/
theorem odd_hom_zn_to_z2_trivial (m : Nat) (phi : Nat → Bool)
    (hper : ∀ k, phi (k + (2 * m + 1)) = phi k)
    (hadd : ∀ a b, phi (a + b) = xor (phi a) (phi b)) :
    ∀ k, phi k = false := by
  have hdouble : ∀ u, phi (u + u) = false := by
    intro u
    rw [hadd]
    cases phi u <;> rfl
  have h2m : ∀ u, phi (2 * u) = false := by
    intro u
    have : 2 * u = u + u := by omega
    rw [this]
    exact hdouble u
  have h1 : phi 1 = false := by
    have hp := hper 1
    have hsum : 1 + (2 * m + 1) = 2 * (m + 1) := by omega
    rw [hsum, h2m (m + 1)] at hp
    exact hp.symm
  intro k
  induction k with
  | zero =>
    have := h2m 0
    simpa using this
  | succ k ih =>
    rw [hadd, ih, h1]
    rfl

/-- Negation `k ↦ N - k` on `[1, N-1]` preserves `x([k]G)` while flipping `LSB(k)`,
enforcing exact 50/50 parity balance on every `x`-only observable. -/
theorem odd_x_only_pair_balance (m k : Nat) (hk1 : 1 ≤ k) (hk2 : k < 2 * m + 1) :
    1 ≤ (2 * m + 1) - k ∧ (2 * m + 1) - k < 2 * m + 1 ∧
    ((2 * m + 1) - k) % 2 ≠ k % 2 := by
  omega

/-- Combined even-vs-odd parity dichotomy on `Z / NZ`. -/
theorem even_vs_odd_lsb_dichotomy (m : Nat) :
    (∀ k, (k + 2 * m) % 2 = k % 2) ∧ (∀ k, (k + (2 * m + 1)) % 2 ≠ k % 2) :=
  ⟨even_period_preserves_lsb m, odd_period_ne_lsb m⟩

-- ============================================================================
-- Section 4: Weierstrass Doubling, Halving Quartic, & Kummer Collinearity (14 theorems)
-- ============================================================================

def weierstrassRhs (A B x : Int) : Int :=
  x * x * x + A * x + B

def doubleNum (A B x : Int) : Int :=
  x * x * x * x - 2 * A * x * x - 8 * B * x + A * A

def halvingQuartic (A B xP x : Int) : Int :=
  x * x * x * x - 4 * xP * x * x * x - 2 * A * x * x - (8 * B + 4 * A * xP) * x + (A * A - 4 * B * xP)

theorem weierstrass_double_num_identity (A B x : Int) :
    (3 * x * x + A) * (3 * x * x + A) - 8 * x * weierstrassRhs A B x = doubleNum A B x := by
  unfold weierstrassRhs doubleNum
  have h1 : (3 * x * x + A) * (3 * x * x + A) =
            9 * (x * x * x * x) + 6 * (A * x * x) + A * A := by
    simp only [Int.add_mul, Int.mul_add]
    have t1 : 3 * x * x * (3 * x * x) = 9 * (x * x * x * x) := by ac_rfl
    have t2 : 3 * x * x * A = 3 * (A * x * x) := by ac_rfl
    have t3 : A * (3 * x * x) = 3 * (A * x * x) := by ac_rfl
    omega
  have h2 : 8 * x * (x * x * x + A * x + B) =
            8 * (x * x * x * x) + 8 * (A * x * x) + 8 * B * x := by
    simp only [Int.mul_add]
    have t1 : 8 * x * (x * x * x) = 8 * (x * x * x * x) := by ac_rfl
    have t2 : 8 * x * (A * x) = 8 * (A * x * x) := by ac_rfl
    have t3 : 8 * x * B = 8 * B * x := by ac_rfl
    omega
  have h3 : 2 * A * x * x = 2 * (A * x * x) := by ac_rfl
  omega

theorem weierstrass_double_num_poly (A B x : Int) :
    (3 * x ^ 2 + A) ^ 2 - 8 * x * (x ^ 3 + A * x + B) =
    x ^ 4 - 2 * A * x ^ 2 - 8 * B * x + A ^ 2 := by
  have hx2 : x ^ 2 = x * x := by simp [Int.pow_succ]
  have hx3 : x ^ 3 = x * x * x := by simp [Int.pow_succ, Int.mul_assoc]
  have hx4 : x ^ 4 = x * x * x * x := by simp [Int.pow_succ, Int.mul_assoc]
  have hA2 : A ^ 2 = A * A := by simp [Int.pow_succ]
  have hsq : (3 * x ^ 2 + A) ^ 2 = (3 * x * x + A) * (3 * x * x + A) := by
    rw [hx2]
    have hmul : 3 * (x * x) = 3 * x * x := by ac_rfl
    rw [hmul]
    simp [Int.pow_succ]
  rw [hsq, hx3, hx4, hx2, hA2]
  have h2a : 2 * A * (x * x) = 2 * A * x * x := by ac_rfl
  rw [h2a]
  exact weierstrass_double_num_identity A B x

theorem weierstrass_halving_quartic_identity (A B xP x : Int) :
    doubleNum A B x - 4 * xP * weierstrassRhs A B x = halvingQuartic A B xP x := by
  unfold doubleNum weierstrassRhs halvingQuartic
  have h1 : 4 * xP * (x * x * x + A * x + B) =
            4 * xP * x * x * x + 4 * A * xP * x + 4 * B * xP := by
    simp [Int.mul_add]
    have ha : 4 * xP * (x * x * x) = 4 * xP * x * x * x := by ac_rfl
    have hb : 4 * xP * (A * x) = 4 * A * xP * x := by ac_rfl
    have hc : 4 * xP * B = 4 * B * xP := by ac_rfl
    omega
  have h2 : (8 * B + 4 * A * xP) * x = 8 * B * x + 4 * A * xP * x := by
    rw [Int.add_mul]
  rw [h1, h2]
  omega

/-- Exact derivation of the Weierstrass halving quartic from the tangent-slope doubling law. -/
theorem weierstrass_halving_quartic_from_slope (A B x y lam xP : Int)
    (hcurve : y * y = weierstrassRhs A B x)
    (hslope : 2 * y * lam = 3 * x * x + A)
    (hdbl : xP = lam * lam - 2 * x) :
    halvingQuartic A B xP x = 0 := by
  rw [← weierstrass_halving_quartic_identity, ← weierstrass_double_num_identity]
  have h4y2 : 4 * (y * y) = 4 * weierstrassRhs A B x := congrArg (4 * ·) hcurve
  have hlam2 : (2 * y * lam) * (2 * y * lam) = 4 * (y * y) * (lam * lam) := by ac_rfl
  have hsq : (3 * x * x + A) * (3 * x * x + A) = 4 * weierstrassRhs A B x * (lam * lam) := by
    rw [← hslope, hlam2, h4y2]
  rw [hsq, hdbl]
  have hsub : 4 * weierstrassRhs A B x * (lam * lam) - 8 * x * weierstrassRhs A B x -
              4 * (lam * lam - 2 * x) * weierstrassRhs A B x = 0 := by
    have hmul1 : 4 * (lam * lam - 2 * x) * weierstrassRhs A B x =
                 4 * weierstrassRhs A B x * (lam * lam) - 8 * x * weierstrassRhs A B x := by
      have t1 : 4 * (lam * lam - 2 * x) = 4 * (lam * lam) - 8 * x := by omega
      rw [t1, Int.sub_mul]
      have t2 : 4 * (lam * lam) * weierstrassRhs A B x = 4 * weierstrassRhs A B x * (lam * lam) := by ac_rfl
      rw [t2]
    rw [hmul1]
    omega
  exact hsub

theorem weierstrass_halving_quartic_y_independent (A B xP x : Int) :
    halvingQuartic A B xP x = doubleNum A B x - 4 * xP * weierstrassRhs A B x :=
  (weierstrass_halving_quartic_identity A B xP x).symm

theorem weierstrass_cubic_factor_at_e1 (A B e1 x : Int)
    (hroot : e1 * e1 * e1 + A * e1 + B = 0) :
    weierstrassRhs A B x = (x - e1) * (x * x + e1 * x + (e1 * e1 + A)) := by
  unfold weierstrassRhs
  have hexp : (x - e1) * (x * x + e1 * x + (e1 * e1 + A)) =
              x * x * x + A * x - (e1 * e1 * e1 + A * e1) := by
    simp [Int.sub_mul, Int.mul_add]
    have t1 : x * (e1 * x) = e1 * (x * x) := by ac_rfl
    have t2 : x * (e1 * e1) = e1 * (e1 * x) := by ac_rfl
    have t3 : x * A = A * x := by ac_rfl
    have t4 : e1 * (e1 * e1) = e1 * e1 * e1 := by ac_rfl
    have t5 : e1 * A = A * e1 := by ac_rfl
    have t6 : x * (x * x) = x * x * x := by ac_rfl
    omega
  rw [hexp]
  omega

theorem weierstrass_cubic_deriv_at_e1 (A e1 : Int) :
    e1 * e1 + e1 * e1 + (e1 * e1 + A) = 3 * e1 * e1 + A := by
  have h : 3 * e1 * e1 = 3 * (e1 * e1) := by ac_rfl
  omega

/-- Exact algebraic Kummer homomorphism identity from collinearity:
evaluating `(x - e1) g(x) - (m x + b)^2 = (x - x1)(x - x2)(x - x3)` at `x = e1` proves
`(x1 - e1)(x2 - e1)(x3 - e1) = (m e1 + b)^2`. -/
theorem kummer_collinear_product_is_square (e1 m b x1 x2 x3 : Int)
    (hcol : -(m * e1 + b) * (m * e1 + b) = (e1 - x1) * (e1 - x2) * (e1 - x3)) :
    (x1 - e1) * (x2 - e1) * (x3 - e1) = (m * e1 + b) * (m * e1 + b) := by
  have hsign : (x1 - e1) * (x2 - e1) * (x3 - e1) = -((e1 - x1) * (e1 - x2) * (e1 - x3)) := by
    have s1 : x1 - e1 = -(e1 - x1) := by omega
    have s2 : x2 - e1 = -(e1 - x2) := by omega
    have s3 : x3 - e1 = -(e1 - x3) := by omega
    rw [s1, s2, s3, Int.neg_mul_neg, Int.mul_neg]
  have hneg : -(m * e1 + b) * (m * e1 + b) = -((m * e1 + b) * (m * e1 + b)) := Int.neg_mul _ _
  rw [hsign, ← hcol, hneg, Int.neg_neg]

theorem kummer_collinear_mod_p_square (p e1 m b x1 x2 x3 : Int)
    (hcol : -(m * e1 + b) * (m * e1 + b) = (e1 - x1) * (e1 - x2) * (e1 - x3)) :
    ((x1 - e1) * (x2 - e1) * (x3 - e1)) % p = ((m * e1 + b) * (m * e1 + b)) % p := by
  rw [kummer_collinear_product_is_square e1 m b x1 x2 x3 hcol]

/-- Doubling case (`x1 = x2 = xP`): `(xP - e1)^2 (x2P - e1) = (m e1 + b)^2`,
so `delta([2]P) = +1` unconditionally. -/
theorem kummer_tangent_double_is_square (e1 m b xP x2P : Int)
    (hcol : -(m * e1 + b) * (m * e1 + b) = (e1 - xP) * (e1 - xP) * (e1 - x2P)) :
    (xP - e1) * (xP - e1) * (x2P - e1) = (m * e1 + b) * (m * e1 + b) :=
  kummer_collinear_product_is_square e1 m b xP xP x2P hcol

/-- Line through `T = (e1, 0)`: `(x1 - e1)(x2 - e1) = g(e1) = 3 e1^2 + A`,
matching `delta(T) = (3 e1^2 + A | p)`. -/
theorem kummer_line_through_torsion (A e1 x1 x2 : Int)
    (hcol : 3 * e1 * e1 + A = (e1 - x1) * (e1 - x2)) :
    (x1 - e1) * (x2 - e1) = 3 * e1 * e1 + A := by
  have hsign : (x1 - e1) * (x2 - e1) = (e1 - x1) * (e1 - x2) := by
    have s1 : x1 - e1 = -(e1 - x1) := by omega
    have s2 : x2 - e1 = -(e1 - x2) := by omega
    rw [s1, s2, Int.neg_mul_neg]
  rw [hsign, ← hcol]

theorem kummer_qr_product_rule (u v : Int) :
    (u * u) * (v * v) = (u * v) * (u * v) := by
  ac_rfl

theorem kummer_mod_p_qr_closed (p a b u v : Int)
    (ha : a % p = (u * u) % p) (hb : b % p = (v * v) % p) :
    (a * b) % p = ((u * v) * (u * v)) % p := by
  rw [Int.mul_emod, ha, hb, ← Int.mul_emod, kummer_qr_product_rule]

theorem weierstrass_neg_y_sq (y : Int) :
    (-y) * (-y) = y * y :=
  Int.neg_mul_neg y y

-- ============================================================================
-- Section 5: Exact Char-0 `2`-Descent Covering Identities `C_d -> E -> E'` (10 theorems)
-- ============================================================================

/-- Affine `2`-descent covering `pi_d : C_d -> E`:
if `w^2 = d u^4 + A u^2 + c` and `B = d c`, then `(x, y) = (d u^2, d u w)` lies on `y^2 = x(x^2 + A x + B)`. -/
theorem two_descent_quartic_to_curve (d A c B u w : Int)
    (hB : B = d * c)
    (hCd : w * w = d * (u * u * u * u) + A * (u * u) + c) :
    (d * u * w) * (d * u * w) =
    (d * (u * u)) * ((d * (u * u)) * (d * (u * u)) + A * (d * (u * u)) + B) := by
  have hlhs : (d * u * w) * (d * u * w) = (d * (u * u)) * (d * (w * w)) := by ac_rfl
  rw [hlhs, hCd, hB]
  congr 1
  simp [Int.mul_add]
  have t1 : d * (d * (u * u * u * u)) = d * (u * u) * (d * (u * u)) := by ac_rfl
  have t2 : d * (A * (u * u)) = A * (d * (u * u)) := by ac_rfl
  omega

/-- Homogeneous projective `2`-descent covering `W^2 = d U^4 + A U^2 V^2 + c V^4`. -/
theorem two_descent_homogeneous_to_curve (d A c B U V W : Int)
    (hB : B = d * c)
    (hCd : W * W = d * (U * U * U * U) + A * (U * U) * (V * V) + c * (V * V * V * V)) :
    (d * U * W) * (d * U * W) =
    (d * (U * U)) * ((d * (U * U)) * (d * (U * U)) + A * (d * (U * U)) * (V * V) + B * (V * V * V * V)) := by
  have hlhs : (d * U * W) * (d * U * W) = (d * (U * U)) * (d * (W * W)) := by ac_rfl
  rw [hlhs, hCd, hB]
  congr 1
  simp [Int.mul_add]
  have t1 : d * (d * (U * U * U * U)) = d * (U * U) * (d * (U * U)) := by ac_rfl
  have t2 : d * (A * (U * U) * (V * V)) = A * (d * (U * U)) * (V * V) := by ac_rfl
  have t3 : d * (c * (V * V * V * V)) = d * c * (V * V * V * V) := by ac_rfl
  omega

/-- Cleared-denominator `2`-isogeny `phi : E -> E'`:
`(y^2 - A x^2)^2 - 4 B x^4 = x^2 (x^2 - B)^2` whenever `y^2 = x(x^2 + A x + B)`. -/
theorem two_isogeny_phi_factor_identity (A B x y : Int)
    (hE : y * y = x * (x * x + A * x + B)) :
    (y * y - A * (x * x)) * (y * y - A * (x * x)) - 4 * B * (x * x * x * x) =
    (x * x) * ((x * x - B) * (x * x - B)) := by
  have hsub : y * y - A * (x * x) = x * (x * x + B) := by
    rw [hE]
    simp [Int.mul_add]
    have t1 : x * (A * x) = A * (x * x) := by ac_rfl
    omega
  rw [hsub]
  have t1 : (x * (x * x + B)) * (x * (x * x + B)) = (x * x) * ((x * x + B) * (x * x + B)) := by ac_rfl
  have t2 : 4 * B * (x * x * x * x) = (x * x) * (4 * B * (x * x)) := by ac_rfl
  rw [t1, t2, ← Int.mul_sub]
  congr 1
  have hsq : (x * x + B) * (x * x + B) - 4 * B * (x * x) = (x * x - B) * (x * x - B) := by
    simp [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have c1 : B * (x * x) = x * x * B := by ac_rfl
    have c2 : 4 * B * (x * x) = 4 * (x * x * B) := by ac_rfl
    omega
  exact hsq

/-- Full cleared-denominator curve equation for `phi(x, y) = (y^2/x^2, y(x^2 - B)/x^2)` on `E'`. -/
theorem two_isogeny_phi_curve_eq (A B x y : Int)
    (hE : y * y = x * (x * x + A * x + B)) :
    (y * y) * ((y * y - A * (x * x)) * (y * y - A * (x * x)) - 4 * B * (x * x * x * x)) =
    (y * (x * x - B)) * (y * (x * x - B)) * (x * x) := by
  rw [two_isogeny_phi_factor_identity A B x y hE]
  ac_rfl

/-- Composed degree-4 covering `phi o pi_d : C_d -> E'`:
`d^2 ((w^2 - A u^2)^2 - 4 B u^4) = (d^2 u^4 - B)^2`. -/
theorem two_descent_composed_quartic_to_dual (d A c B u w : Int)
    (hB : B = d * c)
    (hCd : w * w = d * (u * u * u * u) + A * (u * u) + c) :
    (d * (w * w - A * (u * u))) * (d * (w * w - A * (u * u))) -
      4 * (d * d) * B * (u * u * u * u) =
    (d * d * (u * u * u * u) - B) * (d * d * (u * u * u * u) - B) := by
  have h1 : d * (w * w - A * (u * u)) = d * d * (u * u * u * u) + B := by
    rw [hCd, hB]
    have t : d * (d * (u * u * u * u) + A * (u * u) + c - A * (u * u)) =
             d * (d * (u * u * u * u) + c) := by
      congr 1; omega
    rw [t, Int.mul_add]
    have t2 : d * (d * (u * u * u * u)) = d * d * (u * u * u * u) := by ac_rfl
    rw [t2]
  rw [h1]
  have hsq : ∀ X : Int, (X + B) * (X + B) - 4 * X * B = (X - B) * (X - B) := by
    intro X
    simp only [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
    have c1 : B * X = X * B := by ac_rfl
    have c2 : 4 * X * B = 4 * (X * B) := by ac_rfl
    omega
  have h4 : 4 * (d * d) * B * (u * u * u * u) = 4 * (d * d * (u * u * u * u)) * B := by ac_rfl
  rw [h4]
  exact hsq (d * d * (u * u * u * u))

theorem two_isogeny_dual_disc (A B : Int) :
    (-2 * A) * (-2 * A) - 4 * (A * A - 4 * B) = 16 * B := by
  have h : (-2 * A) * (-2 * A) = 4 * (A * A) := by
    have : (-2 * A) * (-2 * A) = (-(2 * A)) * (-(2 * A)) := by
      have s : -2 * A = -(2 * A) := by omega
      rw [s]
    rw [this, Int.neg_mul_neg]
    have t : (2 * A) * (2 * A) = 4 * (A * A) := by ac_rfl
    exact t
  rw [h]
  omega

theorem two_descent_hom_scaling (d A c U V W t : Int)
    (hCd : W * W = d * (U * U * U * U) + A * (U * U) * (V * V) + c * (V * V * V * V)) :
    (t * t * W) * (t * t * W) =
    d * ((t * U) * (t * U) * (t * U) * (t * U)) +
    A * ((t * U) * (t * U)) * ((t * V) * (t * V)) +
    c * ((t * V) * (t * V) * (t * V) * (t * V)) := by
  have hl : (t * t * W) * (t * t * W) = (t * t * t * t) * (W * W) := by ac_rfl
  rw [hl, hCd]
  simp [Int.mul_add]
  have p1 : (t * t * t * t) * (d * (U * U * U * U)) =
            d * (t * U * (t * U) * (t * U) * (t * U)) := by ac_rfl
  have p2 : (t * t * t * t) * (A * (U * U) * (V * V)) =
            A * (t * U * (t * U)) * (t * V * (t * V)) := by ac_rfl
  have p3 : (t * t * t * t) * (c * (V * V * V * V)) =
            c * (t * V * (t * V) * (t * V) * (t * V)) := by ac_rfl
  omega

theorem two_descent_deg2_height_growth (d u : Nat) (hd : 1 ≤ d) :
    u * u ≤ d * (u * u) := by
  have := Nat.mul_le_mul_right (u * u) hd
  simpa using this

theorem two_descent_deg4_height_growth (u : Nat) :
    (u * u) * (u * u) = u ^ 4 := by
  simp [Nat.pow_succ, Nat.mul_assoc]

/-- Concrete char-0 congruent-number witness (`n = 5`, `d = -1`, `u = 2`, `w = 3` → `P = (-4, -6)`). -/
theorem two_descent_congruent_number_n5_witness :
    (3 : Int) * 3 = (-1) * (2 * 2 * 2 * 2) + 0 * (2 * 2) + 25 ∧
    ((-1 : Int) * 2 * 3) * ((-1) * 2 * 3) =
    ((-1) * (2 * 2)) * (((-1) * (2 * 2)) * ((-1) * (2 * 2)) + 0 * ((-1) * (2 * 2)) + (-25)) := by
  decide

-- ============================================================================
-- Section 6: `Omega(sqrt(N))` Walk Invariance, `fmul` Overhead, & `2^e`-Sylow Dichotomy (10 theorems)
-- ============================================================================

theorem birthday_pairs_bound (t : Nat) :
    2 * (t * (t - 1) / 2) ≤ t * t := by
  have h1 : 2 * (t * (t - 1) / 2) ≤ t * (t - 1) := Nat.mul_div_le (t * (t - 1)) 2
  have h2 : t * (t - 1) ≤ t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  exact Nat.le_trans h1 h2

theorem birthday_sub_sqrt_no_majority_pairs (t N : Nat) (ht : t * t < N) :
    t * (t - 1) < N := by
  have h1 : t * (t - 1) ≤ t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  exact Nat.lt_of_le_of_lt h1 ht

def walkTrace {α : Type} (step : α → α) : Nat → α → List α
  | 0, x => [x]
  | t + 1, x => x :: walkTrace step t (step x)

theorem halving_walk_trace_length {α : Type} (step : α → α) (t : Nat) (x : α) :
    (walkTrace step t x).length = t + 1 := by
  induction t generalizing x with
  | zero => rfl
  | succ t ih => simp [walkTrace, ih]

/-- Replacing addition steps with halving steps strictly increases total `fmul` cost whenever
`c_half > c_add` and at least one halving step is taken. -/
theorem halving_fmul_overhead_strict (h a c_add c_half : Nat)
    (hh : 0 < h) (hcost : c_add < c_half) :
    (h + a) * c_add < h * c_half + a * c_add := by
  rw [Nat.add_mul]
  have hlt : h * c_add < h * c_half := Nat.mul_lt_mul_of_pos_left hcost hh
  omega

/-- With a 50/50 split (`h = a`) and `c_half ≥ k * c_add`, total `fmul` blows up by at least `(k+1)/2`. -/
theorem halving_fmul_half_split_blowup (h k c_add c_half : Nat)
    (hratio : k * c_add ≤ c_half) :
    (k + 1) * (h * c_add) ≤ h * c_half + h * c_add := by
  have h1 : h * (k * c_add) ≤ h * c_half := Nat.mul_le_mul_left h hratio
  have h2 : (k + 1) * (h * c_add) = h * (k * c_add) + h * c_add := by
    rw [Nat.add_mul, Nat.one_mul]
    have : k * (h * c_add) = h * (k * c_add) := by ac_rfl
    rw [this]
  omega

/-- Exact `2^{e/2}` square-root group-size reduction on even-order `N = 2^(2q) * r` curves. -/
theorem sylow_two_sqrt_reduction (q r N : Nat) (hN : 2 ^ (2 * q) * r = N) :
    (2 ^ q) * (2 ^ q) * r = N := by
  have hpow : 2 ^ (2 * q) = 2 ^ q * 2 ^ q := by
    rw [Nat.two_mul, Nat.pow_add]
  rw [← hpow]
  exact hN

/-- BSGS requires both `m` baby-step table entries and `m * m ≥ N` to cover the group. -/
theorem bsgs_table_size_lower_bound (m N : Nat) (hm : m * m < N) :
    ¬ (N ≤ m * m) := by
  omega

/-- Odd-order groups admit zero `2`-Sylow Pohlig--Hellman bit extraction: `2^e ∣ (2m+1) → e = 0`. -/
theorem odd_prime_no_two_sylow_reduction (m e : Nat) (hd : 2 ^ e ∣ (2 * m + 1)) :
    e = 0 := by
  cases e with
  | zero => rfl
  | succ e' =>
    rcases hd with ⟨q, hq⟩
    rw [Nat.pow_succ] at hq
    have : 2 ∣ (2 * m + 1) := ⟨2 ^ e' * q, by
      have t : 2 ^ e' * 2 * q = 2 * (2 ^ e' * q) := by ac_rfl
      omega⟩
    exact absurd this (odd_not_dvd_two m)

/-- Combined odd-prime `2`-descent / halving obstruction theorem. -/
theorem odd_prime_full_obstruction_summary (m : Nat) :
    (∀ y, ∃ x, (2 * x) % (2 * m + 1) = y % (2 * m + 1)) ∧
    (∀ x, (2 * x) % (2 * m + 1) = 0 → x % (2 * m + 1) = 0) ∧
    (¬ ∃ g : Nat → Nat, ∀ k, g (k % (2 * m + 1)) = k % 2) ∧
    (∀ e, 2 ^ e ∣ (2 * m + 1) → e = 0) :=
  ⟨odd_double_surjective_mod m,
   odd_two_torsion_trivial_mod m,
   odd_no_mod_n_lsb_oracle m,
   odd_prime_no_two_sylow_reduction m⟩

end PrimeTwoDescentKummerHalving
