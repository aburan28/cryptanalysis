/-
  MlLearnabilityBeamAudit.lean

  Zero-dependency core Lean 4 formalization (leanprover/lean4:v4.34.1) resolving
  LEAD-EXO-ml-learned-models (EXP-ECDLP-9f7772, IDEA-20260806-94676a, H-ECDLP-77fa7c):
    Part I   : Exact Latent-Linearization-Is-DLP Theorem & Affine Reduction (IDEA-20260806-94676a)
    Part II  : Integer, Vector, Rational, and Coprime Finite-Field Homomorphism Collapse
               (+ Cofactor-2 Positive-Control Existence)
    Part III : Beam-Plus-Fallback Cost Lower Bounds (Cold & Amortized, Concrete EXP-ECDLP-9f7772 Bounds)
    Part IV  : Preprocessing Advice Frontier Arithmetic & Balanced Permutation-Null Chance Symmetry
    Part V   : Master Obstruction Theorem
-/

namespace MlLearnabilityBeamAudit

/-! ## Part I: Exact Latent-Linearization-Is-DLP Theorem (`IDEA-20260806-94676a`) -/

/-- Primality predicate in core Lean 4 (zero external dependencies). -/
def IsPrime (N : Nat) : Prop :=
  1 < N ∧ ∀ d, d ∣ N → d = 1 ∨ d = N

/-- Additive homomorphism from `Z/NZ` to `Z/NZ` represented on `Nat`. -/
structure AddHomMod (N : Nat) (phi : Nat → Nat) : Prop where
  range_lt : ∀ x, phi x < N
  periodic : ∀ x, phi (x % N) = phi x
  map_add  : ∀ a b, phi ((a + b) % N) = (phi a + phi b) % N

/-- Theorem 1: Any prime `N` is strictly positive. -/
theorem prime_pos {N : Nat} (hN : IsPrime N) : 0 < N := by
  have h1 : 1 < N := hN.1
  omega

/-- Theorem 2: Any `0 < c < N` with prime `N` is coprime to `N`. -/
theorem coprime_of_prime_lt {N c : Nat} (hN : IsPrime N) (hc0 : 0 < c) (hcN : c < N) :
    Nat.Coprime c N := by
  unfold Nat.Coprime
  have hd : Nat.gcd c N ∣ N := Nat.gcd_dvd_right c N
  have hdc : Nat.gcd c N ∣ c := Nat.gcd_dvd_left c N
  rcases hN.2 (Nat.gcd c N) hd with h1 | hEq
  · exact h1
  · exfalso
    have hle : N ≤ c := hEq ▸ Nat.le_of_dvd hc0 hdc
    omega

/-- Theorem 3 (Bézout Identity): For any `a b : Nat`, there exist integers `x y : Int`
    such that `(Nat.gcd a b : Int) = a * x + b * y`. -/
theorem nat_gcd_bezout (a b : Nat) :
    ∃ x y : Int, (Nat.gcd a b : Int) = (a : Int) * x + (b : Int) * y := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
    by_cases hb : b = 0
    · subst hb
      refine ⟨1, 0, ?_⟩
      simp
    · have hpos : 0 < b := Nat.pos_of_ne_zero hb
      have hlt : a % b < b := Nat.mod_lt a hpos
      rcases ih (a % b) hlt b with ⟨x', y', hxy⟩
      have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
        rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
      have hdiv : (a : Int) = (b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int) := by
        have h := Nat.div_add_mod a b
        omega
      refine ⟨y', x' - y' * ((a / b : Nat) : Int), ?_⟩
      rw [hgcd, hxy]
      have hrem : ((a % b : Nat) : Int) = (a : Int) - (b : Int) * ((a / b : Nat) : Int) := by omega
      rw [hrem, Int.sub_mul, Int.mul_sub]
      have hcomm : (b : Int) * (y' * ((a / b : Nat) : Int)) = (b : Int) * ((a / b : Nat) : Int) * y' := by
        ac_rfl
      omega

/-- Theorem 4: Modular multiplicative inverse exists in `Z/NZ` whenever `Nat.Coprime c N` and `1 < N`. -/
theorem exists_mul_inv_of_coprime {N c : Nat} (hN : 1 < N) (hcop : Nat.Coprime c N) :
    ∃ inv, inv < N ∧ (c * inv) % N = 1 := by
  rcases nat_gcd_bezout c N with ⟨x, y, hbez⟩
  rw [hcop] at hbez
  have hNpos : (0 : Int) < (N : Int) := by omega
  let invInt : Int := x % (N : Int)
  have hinv_nonneg : 0 ≤ invInt := Int.emod_nonneg x (by omega)
  have hinv_lt : invInt < (N : Int) := Int.emod_lt_of_pos x hNpos
  let inv : Nat := invInt.toNat
  have hinv_cast : (inv : Int) = invInt := Int.toNat_of_nonneg hinv_nonneg
  refine ⟨inv, by omega, ?_⟩
  have hmod : ((c : Int) * invInt) % (N : Int) = 1 % (N : Int) := by
    have h1 : ((c : Int) * x) % (N : Int) = ((c : Int) * invInt) % (N : Int) := by
      simp only [invInt, Int.mul_emod, Int.emod_emod]
    rw [← h1]
    have h2 : (c : Int) * x = 1 + (N : Int) * (-y) := by
      have : (N : Int) * (-y) = -((N : Int) * y) := Int.mul_neg _ _
      omega
    rw [h2, Int.add_mul_emod_self_left]
  have h1mod : (1 : Int) % (N : Int) = 1 := Int.emod_eq_of_lt (by omega) (by omega)
  rw [h1mod, ← hinv_cast] at hmod
  have hcast : (((c * inv) % N : Nat) : Int) = ((c : Int) * (inv : Int)) % (N : Int) := by
    simp [Int.natCast_mul, Int.natCast_emod]
  rw [← hcast] at hmod
  exact Int.ofNat.inj hmod

/-- Theorem 5: Every prime modulus admits a multiplicative inverse for every `0 < c < N`. -/
theorem prime_has_mul_inv {N c : Nat} (hN : IsPrime N) (hc0 : 0 < c) (hcN : c < N) :
    ∃ inv, inv < N ∧ (c * inv) % N = 1 :=
  exists_mul_inv_of_coprime hN.1 (coprime_of_prime_lt hN hc0 hcN)

/-- Theorem 6: Every additive homomorphism `Z/NZ -> Z/NZ` maps `0` to `0`. -/
theorem add_hom_mod_zero {N : Nat} {phi : Nat → Nat} (h : AddHomMod N phi) :
    phi 0 = 0 := by
  have h0 := h.map_add 0 0
  simp only [Nat.add_zero, Nat.zero_mod] at h0
  have hlt : phi 0 < N := h.range_lt 0
  by_cases hlt2 : phi 0 + phi 0 < N
  · rw [Nat.mod_eq_of_lt hlt2] at h0; omega
  · have hle : N ≤ phi 0 + phi 0 := Nat.le_of_not_lt hlt2
    rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt (by omega)] at h0
    omega

/-- Theorem 7: Every additive homomorphism `Z/NZ -> Z/NZ` is linear in `phi 1`: `phi k = (k * phi 1) % N`. -/
theorem add_hom_mod_linear {N : Nat} {phi : Nat → Nat} (h : AddHomMod N phi) :
    ∀ k, phi k = (k * phi 1) % N := by
  intro k
  induction k with
  | zero =>
    simp [add_hom_mod_zero h]
  | succ k ih =>
    have hstep := h.map_add k 1
    rw [h.periodic (k + 1)] at hstep
    rw [hstep, ih]
    rw [Nat.add_mul, Nat.one_mul]
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

/-- Theorem 8: If `phi : Z/NZ -> Z/NZ` is non-zero, then `phi 1 ≠ 0`. -/
theorem add_hom_mod_nonzero_one {N : Nat} {phi : Nat → Nat} (h : AddHomMod N phi)
    (hnz : ∃ x, phi x ≠ 0) : phi 1 ≠ 0 := by
  intro h1
  rcases hnz with ⟨x, hx⟩
  have hlin := add_hom_mod_linear h x
  rw [h1, Nat.mul_zero, Nat.zero_mod] at hlin
  exact hx hlin

/-- Theorem 9 (Exact Latent-Linearization-Is-DLP):
    If `N` is prime and `phi : Z/NZ -> Z/NZ` is a non-zero additive homomorphism,
    then `phi 1 ≠ 0` and there exists `inv < N` (namely `(phi 1)^{-1} mod N`) such that
    for EVERY `x < N`, `x = (phi x * inv) % N` — i.e., `phi` IS the discrete logarithm! -/
theorem exact_latent_linearization_is_dlp {N : Nat} {phi : Nat → Nat}
    (hN : IsPrime N) (h : AddHomMod N phi) (hnz : ∃ x, phi x ≠ 0) :
    phi 1 ≠ 0 ∧ ∃ inv, inv < N ∧ (phi 1 * inv) % N = 1 ∧ ∀ x, x < N → x = (phi x * inv) % N := by
  have h1nz : phi 1 ≠ 0 := add_hom_mod_nonzero_one h hnz
  have h1pos : 0 < phi 1 := Nat.pos_of_ne_zero h1nz
  have h1lt : phi 1 < N := h.range_lt 1
  rcases prime_has_mul_inv hN h1pos h1lt with ⟨inv, hinv_lt, hinv_eq⟩
  refine ⟨h1nz, inv, hinv_lt, hinv_eq, ?_⟩
  intro x hx
  rw [add_hom_mod_linear h x]
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_assoc]
  rw [Nat.mul_mod, hinv_eq, Nat.mul_one, Nat.mod_mod, Nat.mod_eq_of_lt hx]

/-- Theorem 10: Any non-zero additive homomorphism `Z/NZ -> Z/NZ` for prime `N` is injective mod `N`. -/
theorem exact_latent_linearization_injective {N : Nat} {phi : Nat → Nat}
    (hN : IsPrime N) (h : AddHomMod N phi) (hnz : ∃ x, phi x ≠ 0) :
    ∀ x y, x < N → y < N → phi x = phi y → x = y := by
  rcases exact_latent_linearization_is_dlp hN h hnz with ⟨_, inv, _, _, hrec⟩
  intro x y hx hy hxy
  rw [hrec x hx, hrec y hy, hxy]

/-- Theorem 11: Character trichotomy — every `AddHomMod N phi` on prime `N` is either identically zero or injective. -/
theorem add_hom_prime_trichotomy {N : Nat} {phi : Nat → Nat} (hN : IsPrime N) (h : AddHomMod N phi) :
    (∀ x, phi x = 0) ∨ (∀ x y, x < N → y < N → phi x = phi y → x = y) := by
  by_cases hzero : ∀ x, phi x = 0
  · exact Or.inl hzero
  · refine Or.inr ?_
    have hnz : ∃ x, phi x ≠ 0 := Classical.not_forall.mp hzero
    exact exact_latent_linearization_injective hN h hnz

/-- Theorem 12 (Affine Latent-Linearization-Is-DLP):
    An affine additive map `psi : Z/NZ -> Z/NZ` satisfying `psi((a+b)%N) = (psi a + psi b + (N - psi 0)) % N`
    with non-constant image (`∃ x, psi x ≠ psi 0`) reduces directly to exact DLP recovery. -/
theorem exact_affine_linearization_is_dlp {N : Nat} {psi : Nat → Nat}
    (hN : IsPrime N)
    (hrange : ∀ x, psi x < N)
    (hper : ∀ x, psi (x % N) = psi x)
    (haff : ∀ a b, psi ((a + b) % N) = (psi a + psi b + (N - psi 0)) % N)
    (hnc : ∃ x, psi x ≠ psi 0) :
    ∃ inv, inv < N ∧ ∀ x, x < N → x = (((psi x + (N - psi 0)) % N) * inv) % N := by
  let phi : Nat → Nat := fun x => (psi x + (N - psi 0)) % N
  have hpos : 0 < N := prime_pos hN
  have hphi : AddHomMod N phi := {
    range_lt := fun x => Nat.mod_lt _ hpos
    periodic := fun x => by simp only [phi, hper]
    map_add := fun a b => by
      simp only [phi, haff]
      have h0 : psi 0 < N := hrange 0
      calc
        ((psi a + psi b + (N - psi 0)) % N + (N - psi 0)) % N
            = (psi a + psi b + (N - psi 0) + (N - psi 0)) % N := by
                rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
        _   = ((psi a + (N - psi 0)) + (psi b + (N - psi 0))) % N := by
                congr 1; omega
        _   = ((psi a + (N - psi 0)) % N + (psi b + (N - psi 0)) % N) % N := by
                rw [Nat.add_mod]
  }
  have hnz : ∃ x, phi x ≠ 0 := by
    rcases hnc with ⟨x, hx⟩
    refine ⟨x, ?_⟩
    intro h0
    have hlt_x : psi x < N := hrange x
    have hlt_0 : psi 0 < N := hrange 0
    have hmod : (psi x + (N - psi 0)) % N = 0 := h0
    by_cases hle : psi 0 ≤ psi x
    · have h1 : psi x + (N - psi 0) = N + (psi x - psi 0) := by omega
      rw [h1, Nat.add_mod_left, Nat.mod_eq_of_lt (by omega)] at hmod
      omega
    · have hlt2 : psi x + (N - psi 0) < N := by omega
      rw [Nat.mod_eq_of_lt hlt2] at hmod
      omega
  rcases exact_latent_linearization_is_dlp hN hphi hnz with ⟨_, inv, hinv_lt, _, hrec⟩
  exact ⟨inv, hinv_lt, hrec⟩

/-! ## Part II: Integer, Vector, Rational, and Coprime Finite-Field Homomorphism Collapse -/

/-- Periodic additive map from `Z/NZ` into `Int`. -/
structure AddHomInt (N : Nat) (phi : Nat → Int) : Prop where
  periodic : ∀ x, phi (x + N) = phi x
  map_add  : ∀ a b, phi (a + b) = phi a + phi b

/-- Theorem 13: Every additive map `Z/NZ -> Int` maps `0` to `0`. -/
theorem hom_zmod_to_int_zero {N : Nat} {phi : Nat → Int} (h : AddHomInt N phi) :
    phi 0 = 0 := by
  have h0 := h.map_add 0 0
  simp only [Nat.add_zero] at h0
  omega

/-- Theorem 14: Every additive map `Z/NZ -> Int` satisfies `phi k = k * phi 1`. -/
theorem hom_zmod_to_int_mul {N : Nat} {phi : Nat → Int} (h : AddHomInt N phi) :
    ∀ k : Nat, phi k = (k : Int) * phi 1 := by
  intro k
  induction k with
  | zero =>
    simpa using hom_zmod_to_int_zero h
  | succ k ih =>
    rw [h.map_add k 1, ih]
    have hcast : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
    rw [hcast, Int.add_mul, Int.one_mul]

/-- Theorem 15 (Integer Homomorphism Collapse):
    Every additive homomorphism `Z/NZ -> Z` (`N > 0`) is identically `0`. -/
theorem hom_zmod_to_int_trivial {N : Nat} {phi : Nat → Int} (hN : 0 < N) (h : AddHomInt N phi) :
    ∀ x, phi x = 0 := by
  have hN0 : phi N = 0 := by
    have hp := h.periodic 0
    simp only [Nat.zero_add] at hp
    rw [hp, hom_zmod_to_int_zero h]
  have hmul := hom_zmod_to_int_mul h N
  rw [hN0] at hmul
  have h1 : phi 1 = 0 := by
    have hNe : (N : Int) ≠ 0 := by omega
    rcases Int.mul_eq_zero.mp hmul.symm with hNz | hphi1
    · exact absurd hNz hNe
    · exact hphi1
  intro x
  rw [hom_zmod_to_int_mul h x, h1, Int.mul_zero]

/-- Theorem 16 (Vector Integer Homomorphism Collapse):
    Every additive embedding `Z/NZ -> Z^d` (`N > 0`) is identically `0` in every coordinate. -/
theorem hom_zmod_to_int_vec_trivial {N d : Nat} {phi : Nat → Fin d → Int} (hN : 0 < N)
    (hper : ∀ x i, phi (x + N) i = phi x i)
    (hadd : ∀ a b i, phi (a + b) i = phi a i + phi b i) :
    ∀ x i, phi x i = 0 := by
  intro x i
  have hi : AddHomInt N (fun t => phi t i) := {
    periodic := fun t => hper t i
    map_add := fun a b => hadd a b i
  }
  exact hom_zmod_to_int_trivial hN hi x

/-- Exact zero-dependency rational number representation `num / den` (`den > 0`). -/
structure RatQ where
  num : Int
  den : Nat
  den_pos : 0 < den

def RatQ.equiv (r1 r2 : RatQ) : Prop :=
  r1.num * (r2.den : Int) = r2.num * (r1.den : Int)

def RatQ.add (r1 r2 : RatQ) : RatQ :=
  { num := r1.num * (r2.den : Int) + r2.num * (r1.den : Int)
    den := r1.den * r2.den
    den_pos := Nat.mul_pos r1.den_pos r2.den_pos }

def RatQ.zero : RatQ := { num := 0, den := 1, den_pos := by omega }

def RatQ.natMul (k : Nat) (r : RatQ) : RatQ :=
  { num := (k : Int) * r.num, den := r.den, den_pos := r.den_pos }

/-- Theorem 17: `RatQ.equiv` is reflexive. -/
theorem ratq_equiv_refl (r : RatQ) : RatQ.equiv r r := rfl

/-- Theorem 18: `RatQ.equiv` is symmetric. -/
theorem ratq_equiv_symm {a b : RatQ} (h : RatQ.equiv a b) : RatQ.equiv b a := h.symm

/-- Theorem 19: `RatQ.equiv` is transitive. -/
theorem ratq_equiv_trans {a b c : RatQ} (hab : RatQ.equiv a b) (hbc : RatQ.equiv b c) :
    RatQ.equiv a c := by
  unfold RatQ.equiv at *
  have hbpos : (b.den : Int) ≠ 0 := by have := b.den_pos; omega
  have h1 : a.num * (c.den : Int) * (b.den : Int) = c.num * (a.den : Int) * (b.den : Int) := by
    calc
      a.num * (c.den : Int) * (b.den : Int)
          = (a.num * (b.den : Int)) * (c.den : Int) := by ac_rfl
      _   = (b.num * (a.den : Int)) * (c.den : Int) := by rw [hab]
      _   = (b.num * (c.den : Int)) * (a.den : Int) := by ac_rfl
      _   = (c.num * (b.den : Int)) * (a.den : Int) := by rw [hbc]
      _   = c.num * (a.den : Int) * (b.den : Int) := by ac_rfl
  exact Int.eq_of_mul_eq_mul_right hbpos h1

/-- Theorem 20: `RatQ.equiv` respects addition. -/
theorem ratq_add_congr {a1 a2 b1 b2 : RatQ} (ha : RatQ.equiv a1 a2) (hb : RatQ.equiv b1 b2) :
    RatQ.equiv (RatQ.add a1 b1) (RatQ.add a2 b2) := by
  unfold RatQ.equiv RatQ.add at *
  push_cast
  have h1 : a1.num * (b1.den : Int) * ((a2.den : Int) * (b2.den : Int))
          = a2.num * (b2.den : Int) * ((a1.den : Int) * (b1.den : Int)) := by
    calc
      a1.num * (b1.den : Int) * ((a2.den : Int) * (b2.den : Int))
          = (a1.num * (a2.den : Int)) * ((b1.den : Int) * (b2.den : Int)) := by ac_rfl
      _   = (a2.num * (a1.den : Int)) * ((b1.den : Int) * (b2.den : Int)) := by rw [ha]
      _   = a2.num * (b2.den : Int) * ((a1.den : Int) * (b1.den : Int)) := by ac_rfl
  have h2 : b1.num * (a1.den : Int) * ((a2.den : Int) * (b2.den : Int))
          = b2.num * (a2.den : Int) * ((a1.den : Int) * (b1.den : Int)) := by
    calc
      b1.num * (a1.den : Int) * ((a2.den : Int) * (b2.den : Int))
          = (b1.num * (b2.den : Int)) * ((a1.den : Int) * (a2.den : Int)) := by ac_rfl
      _   = (b2.num * (b1.den : Int)) * ((a1.den : Int) * (a2.den : Int)) := by rw [hb]
      _   = b2.num * (a2.den : Int) * ((a1.den : Int) * (b1.den : Int)) := by ac_rfl
  calc
    (a1.num * (b1.den : Int) + b1.num * (a1.den : Int)) * ((a2.den : Int) * (b2.den : Int))
        = a1.num * (b1.den : Int) * ((a2.den : Int) * (b2.den : Int))
          + b1.num * (a1.den : Int) * ((a2.den : Int) * (b2.den : Int)) := Int.add_mul _ _ _
    _   = a2.num * (b2.den : Int) * ((a1.den : Int) * (b1.den : Int))
          + b2.num * (a2.den : Int) * ((a1.den : Int) * (b1.den : Int)) := by rw [h1, h2]
    _   = (a2.num * (b2.den : Int) + b2.num * (a2.den : Int)) * ((a1.den : Int) * (b1.den : Int)) :=
          (Int.add_mul _ _ _).symm

/-- Theorem 21: `RatQ.equiv r RatQ.zero` iff `r.num = 0`. -/
theorem ratq_equiv_zero_iff (r : RatQ) : RatQ.equiv r RatQ.zero ↔ r.num = 0 := by
  unfold RatQ.equiv RatQ.zero
  simp

/-- Additive homomorphism from `Z/NZ` into exact rationals `RatQ`. -/
structure AddHomRatQ (N : Nat) (phi : Nat → RatQ) : Prop where
  periodic : ∀ x, RatQ.equiv (phi (x + N)) (phi x)
  map_add  : ∀ a b, RatQ.equiv (phi (a + b)) (RatQ.add (phi a) (phi b))

/-- Theorem 22: Every additive homomorphism `Z/NZ -> Q` maps `0` to `0`. -/
theorem hom_zmod_to_rat_zero {N : Nat} {phi : Nat → RatQ} (h : AddHomRatQ N phi) :
    (phi 0).num = 0 := by
  have h0 := h.map_add 0 0
  unfold RatQ.equiv RatQ.add at h0
  simp only [Nat.add_zero] at h0
  push_cast at h0
  have hd : ((phi 0).den : Int) ≠ 0 := by have := (phi 0).den_pos; omega
  have hexpand : ((phi 0).num * ((phi 0).den : Int) + (phi 0).num * ((phi 0).den : Int)) * ((phi 0).den : Int) =
      (phi 0).num * ((phi 0).den : Int) * ((phi 0).den : Int) +
      (phi 0).num * ((phi 0).den : Int) * ((phi 0).den : Int) := Int.add_mul _ _ _
  have hassoc : (phi 0).num * (((phi 0).den : Int) * ((phi 0).den : Int)) =
      (phi 0).num * ((phi 0).den : Int) * ((phi 0).den : Int) := by ac_rfl
  rw [hassoc, hexpand] at h0
  have hz : (phi 0).num * ((phi 0).den : Int) * ((phi 0).den : Int) = 0 := by omega
  rcases Int.mul_eq_zero.mp hz with h1 | h2
  · rcases Int.mul_eq_zero.mp h1 with hnum | hden
    · exact hnum
    · exact absurd hden hd
  · exact absurd h2 hd

/-- Theorem 23: Every additive homomorphism `Z/NZ -> Q` satisfies `phi k ≈ k * phi 1`. -/
theorem hom_zmod_to_rat_mul {N : Nat} {phi : Nat → RatQ} (h : AddHomRatQ N phi) :
    ∀ k : Nat, RatQ.equiv (phi k) (RatQ.natMul k (phi 1)) := by
  intro k
  induction k with
  | zero =>
    unfold RatQ.equiv RatQ.natMul
    simp [hom_zmod_to_rat_zero h]
  | succ k ih =>
    have hstep := h.map_add k 1
    have hcomb := ratq_add_congr ih (ratq_equiv_refl (phi 1))
    have htr := ratq_equiv_trans hstep hcomb
    refine ratq_equiv_trans htr ?_
    unfold RatQ.equiv RatQ.add RatQ.natMul
    push_cast
    have hrhs : (((k : Int) + 1) * (phi 1).num) * (((phi 1).den : Int) * ((phi 1).den : Int)) =
        ((k : Int) * (phi 1).num * ((phi 1).den : Int) + (phi 1).num * ((phi 1).den : Int)) * ((phi 1).den : Int) := by
      rw [Int.add_mul, Int.one_mul, Int.add_mul, Int.add_mul]
      have h1 : (k : Int) * (phi 1).num * (((phi 1).den : Int) * ((phi 1).den : Int)) =
          (k : Int) * (phi 1).num * ((phi 1).den : Int) * ((phi 1).den : Int) := by ac_rfl
      have h2 : (phi 1).num * (((phi 1).den : Int) * ((phi 1).den : Int)) =
          (phi 1).num * ((phi 1).den : Int) * ((phi 1).den : Int) := by ac_rfl
      rw [h1, h2]
    exact hrhs.symm

/-- Theorem 24 (Rational Homomorphism Collapse):
    Every additive homomorphism `Z/NZ -> Q` (`N > 0`) is identically `0` —
    no non-trivial exact additive embedding into `Q` (or `R^d` over `Q`) exists without `mod N` wraparound! -/
theorem hom_zmod_to_rat_trivial {N : Nat} {phi : Nat → RatQ} (hN : 0 < N) (h : AddHomRatQ N phi) :
    ∀ x, RatQ.equiv (phi x) RatQ.zero := by
  have hN0 : RatQ.equiv (phi N) RatQ.zero := by
    have hp := h.periodic 0
    simp only [Nat.zero_add] at hp
    have hz : RatQ.equiv (phi 0) RatQ.zero := (ratq_equiv_zero_iff (phi 0)).mpr (hom_zmod_to_rat_zero h)
    exact ratq_equiv_trans hp hz
  have hmul := hom_zmod_to_rat_mul h N
  have hNmul0 : RatQ.equiv (RatQ.natMul N (phi 1)) RatQ.zero :=
    ratq_equiv_trans (ratq_equiv_symm hmul) hN0
  have hnum0 : (N : Int) * (phi 1).num = 0 := (ratq_equiv_zero_iff _).mp hNmul0
  have h1num : (phi 1).num = 0 := by
    have hNe : (N : Int) ≠ 0 := by omega
    rcases Int.mul_eq_zero.mp hnum0 with hNz | h1z
    · exact absurd hNz hNe
    · exact h1z
  intro x
  have hx := hom_zmod_to_rat_mul h x
  have hxz : RatQ.equiv (RatQ.natMul x (phi 1)) RatQ.zero := by
    rw [ratq_equiv_zero_iff]
    simp [RatQ.natMul, h1num]
  exact ratq_equiv_trans hx hxz

/-- Theorem 25 (Vector Rational Homomorphism Collapse):
    Every additive embedding `Z/NZ -> Q^d` (`N > 0`) is identically `0` in every coordinate. -/
theorem hom_zmod_to_rat_vec_trivial {N d : Nat} {phi : Nat → Fin d → RatQ} (hN : 0 < N)
    (hper : ∀ x i, RatQ.equiv (phi (x + N) i) (phi x i))
    (hadd : ∀ a b i, RatQ.equiv (phi (a + b) i) (RatQ.add (phi a i) (phi b i))) :
    ∀ x i, RatQ.equiv (phi x i) RatQ.zero := by
  intro x i
  have hi : AddHomRatQ N (fun t => phi t i) := {
    periodic := fun t => hper t i
    map_add := fun a b => hadd a b i
  }
  exact hom_zmod_to_rat_trivial hN hi x

/-- Additive homomorphism from `Z/NZ` into `Z/MZ`. -/
structure AddHomCross (N M : Nat) (phi : Nat → Nat) : Prop where
  periodic : ∀ x, phi (x + N) % M = phi x % M
  map_add  : ∀ a b, phi (a + b) % M = (phi a + phi b) % M

/-- Theorem 26: `AddHomCross N M phi` maps `0` to `0 mod M`. -/
theorem hom_cross_zero {N M : Nat} {phi : Nat → Nat} (hM : 0 < M) (h : AddHomCross N M phi) :
    phi 0 % M = 0 := by
  have h0 := h.map_add 0 0
  simp only [Nat.add_zero] at h0
  have hlt : phi 0 % M < M := Nat.mod_lt _ hM
  have h2 : (phi 0 + phi 0) % M = (phi 0 % M + phi 0 % M) % M := Nat.add_mod _ _ _
  rw [h2] at h0
  generalize hr : phi 0 % M = r at h0 hlt
  by_cases hlt2 : r + r < M
  · rw [Nat.mod_eq_of_lt hlt2] at h0; omega
  · have hle : M ≤ r + r := Nat.le_of_not_lt hlt2
    rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt (by omega)] at h0
    omega

/-- Theorem 27: `AddHomCross N M phi` satisfies `phi k % M = (k * phi 1) % M`. -/
theorem hom_cross_linear {N M : Nat} {phi : Nat → Nat} (hM : 0 < M) (h : AddHomCross N M phi) :
    ∀ k, phi k % M = (k * phi 1) % M := by
  intro k
  induction k with
  | zero =>
    simp [hom_cross_zero hM h]
  | succ k ih =>
    rw [h.map_add k 1, Nat.add_mod, ih, ← Nat.add_mod]
    rw [Nat.add_mul, Nat.one_mul]

/-- Theorem 28 (Coprime Finite-Field Homomorphism Collapse):
    Whenever `Nat.Coprime N M` (`M > 0`), every additive homomorphism `Z/NZ -> Z/MZ` is identically `0`. -/
theorem hom_zmod_coprime_trivial {N M : Nat} {phi : Nat → Nat}
    (hM : 0 < M) (hcop : Nat.Coprime N M) (h : AddHomCross N M phi) :
    ∀ x, phi x % M = 0 := by
  have hN0 : (N * phi 1) % M = 0 := by
    have hp := h.periodic 0
    simp only [Nat.zero_add] at hp
    rw [hom_cross_linear hM h N, hom_cross_zero hM h] at hp
    exact hp
  have hdvd : M ∣ N * phi 1 := Nat.dvd_of_mod_eq_zero hN0
  have hcop_sym : Nat.Coprime M N := hcop.symm
  have hM_dvd_phi1 : M ∣ phi 1 := hcop_sym.dvd_of_dvd_mul_left hdvd
  have h1z : phi 1 % M = 0 := Nat.mod_eq_zero_of_dvd hM_dvd_phi1
  intro x
  rw [hom_cross_linear hM h x, Nat.mul_mod, h1z, Nat.mul_zero, Nat.zero_mod]

/-- Theorem 29 (Prime-Order No Small-Modulus Homomorphism):
    For prime `N` and `1 < M < N` (e.g., `M = 2` for `LSB(k)` or `M = 7` for `x_mod_7`),
    every additive homomorphism `Z/NZ -> Z/MZ` is identically `0`. -/
theorem hom_prime_to_smaller_mod_trivial {N M : Nat} {phi : Nat → Nat}
    (hN : IsPrime N) (hM1 : 1 < M) (hMN : M < N) (h : AddHomCross N M phi) :
    ∀ x, phi x % M = 0 := by
  have hcop : Nat.Coprime N M := (coprime_of_prime_lt hN (by omega) hMN).symm
  exact hom_zmod_coprime_trivial (by omega) hcop h

/-- Theorem 30 (Cofactor-2 Positive Control Existence):
    By contrast, whenever `2 ∣ N`, there EXISTS a non-trivial additive homomorphism `Z/NZ -> Z/2Z`
    (`x ↦ x % 2`, realized on `y^2 = x^3 + ax` by the Legendre 2-descent map `(x([k]P)|p)`),
    explaining why the cofactor-2 control achieves ~100% accuracy while prime-order curves stay at chance. -/
theorem cofactor_two_hom_exists {N : Nat} (h2 : 2 ∣ N) :
    ∃ phi : Nat → Nat, AddHomCross N 2 phi ∧ phi 1 % 2 = 1 := by
  refine ⟨fun x => x % 2, ?_, by decide⟩
  rcases h2 with ⟨m, rfl⟩
  exact {
    periodic := fun x => by
      rw [Nat.mod_mod, Nat.mod_mod, Nat.add_mul_mod_self_left]
    map_add := fun a b => by
      rw [Nat.mod_mod, Nat.add_mod]
  }

/-! ## Part III: Beam-Plus-Fallback Cost Lower Bounds (`EXP-ECDLP-9f7772`) -/

/-- Exact count of elements in `Fin N` hit by a finite candidate list `L` of length at most `B`. -/
def listHitCount (N : Nat) (L : List Nat) : Nat :=
  (List.range N).countP (fun x => L.contains x)

/-- Theorem 31: Counting a disjunction of predicates is bounded by the sum of individual counts. -/
theorem countP_or_le {α : Type} (p q : α → Bool) (xs : List α) :
    xs.countP (fun x => p x || q x) ≤ xs.countP p + xs.countP q := by
  induction xs with
  | nil => simp
  | cons a tl ih =>
    simp only [List.countP_cons]
    cases p a <;> cases q a <;> simp <;> omega

/-- Theorem 32: In `List.range N`, a single target `y` appears at most once. -/
theorem countP_beq_range_le_one (N y : Nat) :
    (List.range N).countP (fun x => x == y) ≤ 1 := by
  induction N with
  | zero => simp
  | succ k ih =>
    rw [List.range_succ, List.countP_append, List.countP_cons, List.countP_nil]
    by_cases h : k = y
    · subst h
      have hzero : (List.range k).countP (fun x => x == k) = 0 := by
        rw [List.countP_eq_zero]
        intro x hx
        have hlt : x < k := List.mem_range.mp hx
        simp [Nat.ne_of_lt hlt]
      simp [hzero]
    · have hne : (k == y) = false := beq_false_of_ne h
      simp [hne, ih]

/-- Theorem 33 (Beam Query-Count Hit Ceiling):
    Any beam search checking at most `L.length` distinct candidates against `N` uniform targets
    achieves at most `L.length` hits (`p_beam = hits / N ≤ B / N`). -/
theorem beam_query_hit_count_le_len (N : Nat) (L : List Nat) :
    listHitCount N L ≤ L.length := by
  unfold listHitCount
  induction L with
  | nil => simp
  | cons y ys ih =>
    have hstep : (List.range N).countP (fun x => (y :: ys).contains x) =
        (List.range N).countP (fun x => (x == y) || ys.contains x) := by
      congr 1
      funext x
      rw [List.contains_cons]
    rw [hstep]
    have h1 := countP_or_le (fun x => x == y) (fun x => ys.contains x) (List.range N)
    have h2 := countP_beq_range_le_one N y
    simp only [List.length_cons]
    omega

/-- Theorem 34 (Beam-Plus-Fallback Strict Cost Lower Bound — Cold Single-Target):
    If a beam phase spends `T_train + T_beam > 0` with hits `H ≤ B ≤ N` (so `p_beam = H / N ≤ B / N`)
    and falls back to cold Pollard rho of cost `T_rho`, then the exact `N`-scaled expected total cost
    `N * (T_train + T_beam) + (N - H) * T_rho` STRICTLY EXCEEDS cold rho cost `N * T_rho`
    whenever `(T_train + T_beam) * N > B * T_rho`. -/
theorem beam_plus_fallback_strictly_worse_cold
    (N B H T_train T_beam T_rho : Nat)
    (hH_le_B : H ≤ B)
    (hH_le_N : H ≤ N)
    (hoverhead : B * T_rho < (T_train + T_beam) * N) :
    N * T_rho < (T_train + T_beam) * N + (N - H) * T_rho := by
  have h1 : H * T_rho ≤ B * T_rho := Nat.mul_le_mul_right T_rho hH_le_B
  have h2 : H * T_rho + (N - H) * T_rho = N * T_rho := by
    rw [← Nat.add_mul, Nat.add_sub_of_le hH_le_N]
  omega

/-- Theorem 35 (Beam-Plus-Fallback Strict Cost Lower Bound — Amortized Across `m` Targets):
    When `T_train` is amortized across `m > 0` targets on the same curve, exact `(m * N)`-scaled
    expected cost strictly exceeds cold rho `m * N * T_rho` whenever
    `m * B * T_rho < T_train * N + m * T_beam * N`. -/
theorem beam_plus_fallback_strictly_worse_amortized
    (N m B H T_train T_beam T_rho : Nat)
    (hH_le_B : H ≤ B)
    (hH_le_N : H ≤ N)
    (hoverhead : m * B * T_rho < T_train * N + m * T_beam * N) :
    m * N * T_rho < T_train * N + m * T_beam * N + m * (N - H) * T_rho := by
  have h1 : m * H * T_rho ≤ m * B * T_rho := by
    have hm : m * H ≤ m * B := Nat.mul_le_mul_left m hH_le_B
    exact Nat.mul_le_mul_right T_rho hm
  have h2 : m * H * T_rho + m * (N - H) * T_rho = m * N * T_rho := by
    rw [← Nat.add_mul, ← Nat.mul_add, Nat.add_sub_of_le hH_le_N]
  omega

/-- Theorem 36 (Zero-Training Beam Strict Loss):
    Even with `T_train = 0`, beam search plus fallback strictly loses to cold rho whenever
    `T_beam * N > B * T_rho` (i.e., per-query beam cost exceeds `T_rho / N`). -/
theorem beam_without_training_still_loses
    (N B H T_beam T_rho : Nat)
    (hH_le_B : H ≤ B)
    (hH_le_N : H ≤ N)
    (hoverhead : B * T_rho < T_beam * N) :
    N * T_rho < T_beam * N + (N - H) * T_rho := by
  simpa using beam_plus_fallback_strictly_worse_cold N B H 0 T_beam T_rho hH_le_B hH_le_N (by simpa using hoverhead)

/-- Theorem 37 (Concrete `EXP-ECDLP-9f7772` 12b..18b Overhead Margin):
    Across all four `EXP-ECDLP-9f7772` rungs (`12b, 14b, 16b, 18b`) with `m = 16` amortized targets,
    `T_train = 2048` samples, `B = 16 * b` candidate probes, and `T_rho ≤ 2 * sqrt(N)`,
    the strict loss inequality `m * B * T_rho < T_train * N` holds by massive margins even before counting `T_beam`. -/
theorem exp_9f7772_concrete_amortized_loss_margins :
    (16 * (16 * 12) * 128 < 2048 * 2048) ∧
    (16 * (16 * 14) * 256 < 2048 * 8192) ∧
    (16 * (16 * 16) * 512 < 2048 * 32768) ∧
    (16 * (16 * 18) * 1024 < 2048 * 131072) := by
  decide

/-! ## Part IV: Preprocessing Advice Frontier & Permutation-Null Symmetry (`IDEA-20260806-94676a`) -/

/-- Theorem 38 (Preprocessing Frontier Monotonicity):
    If `S * T^2 ≥ N` and `S * T_min^2 < N`, then `T_min < T`. -/
theorem preprocessing_frontier_time_lower_bound (S T T_min N : Nat)
    (hbound : N ≤ S * (T * T))
    (hcrit : S * (T_min * T_min) < N) :
    T_min < T := by
  rcases Nat.lt_or_ge T_min T with hlt | hge
  · exact hlt
  · exfalso
    have hsq : T * T ≤ T_min * T_min := Nat.mul_le_mul hge hge
    have hmul : S * (T * T) ≤ S * (T_min * T_min) := Nat.mul_le_mul_left S hsq
    omega

/-- Theorem 39 (`IDEA-20260806-94676a` 256-bit 10^9-Parameter Budget Instantiation):
    At `N = 2^256` and `S = 2^35` advice bits (~10^9 FP32 parameters), any generic algorithm
    satisfying `S * T^2 ≥ N` requires `T > 2^110` online steps (buying at most ~18 bits over `2^128` rho). -/
theorem idea_94676a_256bit_budget_bound (T : Nat)
    (hbound : 2 ^ 256 ≤ (2 ^ 35) * (T * T)) :
    2 ^ 110 < T := by
  apply preprocessing_frontier_time_lower_bound (2 ^ 35) T (2 ^ 110) (2 ^ 256) hbound
  have hpow : (2 ^ 35) * ((2 ^ 110) * (2 ^ 110)) = 2 ^ 255 := by
    rw [← Nat.pow_add, ← Nat.pow_add]
  rw [hpow]
  exact Nat.pow_lt_pow_right (by omega) (by omega)

/-- Theorem 40 (Balanced Permutation-Null Exact 50% Chance Symmetry):
    For any binary predictor `pred : List Bool` and any label vector `y : List Bool` of equal length `n`,
    the combined accuracy count on `y` and its bit-complement `y.map (! ·)` equals `n` exactly
    (so average accuracy over random label flips is identically `1/2`). -/
theorem binary_predictor_complement_symmetry (pred y : List Bool) (hlen : pred.length = y.length) :
    (pred.zip y).countP (fun p => p.1 == p.2) +
    (pred.zip (y.map (! ·))).countP (fun p => p.1 == p.2) = pred.length := by
  induction pred generalizing y with
  | nil =>
    cases y with
    | nil => simp
    | cons _ _ => simp at hlen
  | cons a as ih =>
    cases y with
    | nil => simp at hlen
    | cons b bs =>
      simp only [List.length_cons] at hlen
      have hsub := ih bs (by omega)
      simp only [List.map_cons, List.zip_cons_cons, List.countP_cons, List.length_cons]
      cases a <;> cases b <;> simp <;> omega

/-! ## Part V: Master Obstruction Theorem (`LEAD-EXO-ml-learned-models`) -/

/-- Theorem 41 (Master Obstruction for `LEAD-EXO-ml-learned-models`):
    Bundles the three formal barriers on any prime-order elliptic curve group `Z/NZ` (`N` prime):
    (1) Exact Latent-Linearization-Is-DLP (`x = phi(x) * phi(1)^{-1} mod N`),
    (2) Exact Rational/Integer & Small-Modulus Homomorphism Collapse (`Hom(Z/NZ, Q) = 0`, `Hom(Z/NZ, Z/MZ) = 0` for `1 < M < N`),
    (3) Strict Beam-Plus-Fallback Cost Lower Bound (`N * T_rho < (T_train + T_beam) * N + (N - H) * T_rho`). -/
theorem master_ml_learnability_obstruction
    {N M : Nat} (hN : IsPrime N) (hM1 : 1 < M) (hMN : M < N)
    {phi_mod : Nat → Nat} (hmod : AddHomMod N phi_mod) (hnz : ∃ x, phi_mod x ≠ 0)
    {phi_rat : Nat → RatQ} (hrat : AddHomRatQ N phi_rat)
    {phi_cross : Nat → Nat} (hcross : AddHomCross N M phi_cross)
    {B H T_train T_beam T_rho : Nat}
    (hH_le_B : H ≤ B) (hH_le_N : H ≤ N)
    (hoverhead : B * T_rho < (T_train + T_beam) * N) :
    (∃ inv, inv < N ∧ ∀ x, x < N → x = (phi_mod x * inv) % N) ∧
    (∀ x, RatQ.equiv (phi_rat x) RatQ.zero) ∧
    (∀ x, phi_cross x % M = 0) ∧
    (N * T_rho < (T_train + T_beam) * N + (N - H) * T_rho) := by
  rcases exact_latent_linearization_is_dlp hN hmod hnz with ⟨_, inv, hinv_lt, _, hrec⟩
  exact ⟨
    ⟨inv, hinv_lt, hrec⟩,
    hom_zmod_to_rat_trivial (prime_pos hN) hrat,
    hom_prime_to_smaller_mod_trivial hN hM1 hMN hcross,
    beam_plus_fallback_strictly_worse_cold N B H T_train T_beam T_rho hH_le_B hH_le_N hoverhead
  ⟩

#print axioms exact_latent_linearization_is_dlp
#print axioms hom_zmod_to_int_trivial
#print axioms hom_zmod_to_rat_trivial
#print axioms hom_prime_to_smaller_mod_trivial
#print axioms beam_plus_fallback_strictly_worse_cold
#print axioms master_ml_learnability_obstruction

end MlLearnabilityBeamAudit
