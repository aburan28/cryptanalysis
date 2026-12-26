/-!
# Wave 68D: Prime-Field Schoof–Elkies `ell`-Torsion Asymmetry Formalization

Zero-dependency core Lean 4 (`v4.34.1`, `0 sorry`, standard axioms only) formalizing:
1. Constructive extended Euclidean algorithm, modular inverses, and coprime cancellation.
2. The **Hom-Vanishing Theorem**: `gcd(N, ell) = 1 =>` every group homomorphism
   `f : Z/NZ -> Z/ell Z` is identically zero (`Hom(Z/NZ, Z/ell Z) = 0`), contrasted with
   the canonical surjective Pohlig–Hellman homomorphism when `ell | N`.
3. The **`k + N` Residue Non-Invariance & Full-Residue Realization Theorems**:
   when `gcd(N, ell) = 1` and `ell > 1`, `(k + N) % N = k % N` while `(k + N) % ell != k % ell`,
   and EVERY residue `r < ell` is realized by `k + m * N` representing the exact same
   group element `[k]G`, proving no function of `[k]G` can compute `k % ell`.
4. **Unique `ell`-Division Preimage Rigidity**: `[ell]` is a bijection on `Z/NZ` with a
   unique preimage for every element when `gcd(N, ell) = 1` (annihilating the composite
   `ell`-divisibility detector), whereas when `ell | N`, preimages exist iff `y % ell = 0`
   with `ell` distinct preimages.
5. **Elkies Discriminant Splitting Criterion**: `lam^2 - t*lam + p == 0 (mod ell)` has
   roots modulo odd `ell` iff `t^2 - 4p` is a quadratic residue modulo `ell`, with two
   distinct eigenvalues when `t^2 - 4p != 0 (mod ell)` and zero roots in the Atkin case.
6. **Hasse Bound & Schoof CRT Trace Reconstruction Theorem**: `prod ell > 4 * sqrt(p)`
   (concretely `2 * 3 * 5 * 7 * 11 * 13 = 30030` covering all `p < 2^25`) uniquely
   determines `t_E` in `[-2*sqrt(p), 2*sqrt(p)]` and hence `#E(F_p) = p + 1 - t_E`,
   while leaking zero information about `k mod ell` on prime-order `E(F_p)`.
-/

namespace SchoofElkiesTorsionAsymmetry

-- ===========================================================================
-- SECTION 0: Core Modular Reduction Helpers
-- ===========================================================================

theorem mul_mod_left_red (a b m : Nat) : ((a % m) * b) % m = (a * b) % m := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem mul_mod_right_red (a b m : Nat) : (a * (b % m)) % m = (a * b) % m := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem add_mod_left_red (a b m : Nat) : ((a % m) + b) % m = (a + b) % m := by
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

theorem add_mod_right_red (a b m : Nat) : (a + (b % m)) % m = (a + b) % m := by
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]

theorem mod_mod_of_dvd (a ell N : Nat) (h : ell ∣ N) : (a % N) % ell = a % ell := by
  rcases h with ⟨q, rfl⟩
  have hdiv : ell * (q * (a / (ell * q))) + a % (ell * q) = a := by
    rw [← Nat.mul_assoc]
    exact Nat.div_add_mod a (ell * q)
  have hmod : (ell * (q * (a / (ell * q))) + a % (ell * q)) % ell = (a % (ell * q)) % ell :=
    Nat.mul_add_mod _ _ _
  rw [hdiv] at hmod
  exact hmod.symm

theorem add_mod_cancel_left (k a b ell : Nat) (h : (k + a) % ell = (k + b) % ell) :
    a % ell = b % ell := by
  by_cases h0 : ell = 0
  · subst h0
    simp only [Nat.mod_zero] at h ⊢
    exact Nat.add_left_cancel h
  · have hpos : 0 < ell := Nat.pos_of_ne_zero h0
    let c := ell - k % ell
    have hck : (c + k) % ell = 0 := by
      have hklt : k % ell < ell := Nat.mod_lt k hpos
      rw [← add_mod_right_red c k ell]
      have hsum : c + k % ell = ell := by omega
      rw [hsum, Nat.mod_self]
    have step : ∀ x, (c + (k + x)) % ell = x % ell := by
      intro x
      rw [← Nat.add_assoc, ← add_mod_left_red (c + k) x ell, hck, Nat.zero_add]
    calc
      a % ell = (c + (k + a)) % ell := (step a).symm
      _ = (c + ((k + a) % ell)) % ell := (add_mod_right_red c (k + a) ell).symm
      _ = (c + ((k + b) % ell)) % ell := by rw [h]
      _ = (c + (k + b)) % ell := add_mod_right_red c (k + b) ell
      _ = b % ell := step b

def ExistsUnique (P : Nat → Prop) : Prop :=
  ∃ x, P x ∧ ∀ y, P y → y = x

def IsPrime (n : Nat) : Prop :=
  1 < n ∧ ∀ d, d ∣ n → d = 1 ∨ d = n

-- ===========================================================================
-- SECTION 1: Constructive Extended GCD, Modular Inverse & Coprime Cancellation
-- ===========================================================================

def egcd (a b : Nat) : Int × Int :=
  match b with
  | 0 => (1, 0)
  | b' + 1 =>
    let p := egcd (b' + 1) (a % (b' + 1))
    (p.2, p.1 - (a / (b' + 1) : Int) * p.2)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos b')

theorem egcd_spec (a b : Nat) :
    (a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2 = (Nat.gcd a b : Int) := by
  match b with
  | 0 =>
    unfold egcd
    simp [Nat.gcd_zero_right]
  | b' + 1 =>
    unfold egcd
    have ih := egcd_spec (b' + 1) (a % (b' + 1))
    have hgcd : Nat.gcd a (b' + 1) = Nat.gcd (b' + 1) (a % (b' + 1)) := by
      rw [Nat.gcd_comm a (b' + 1), Nat.gcd_rec (b' + 1) a, Nat.gcd_comm]
    have hdiv_nat : (b' + 1) * (a / (b' + 1)) + a % (b' + 1) = a := Nat.div_add_mod a (b' + 1)
    have hdiv : (((b' + 1) * (a / (b' + 1)) + a % (b' + 1) : Nat) : Int) = (a : Int) :=
      congrArg Int.ofNat hdiv_nat
    simp only [Int.natCast_add, Int.natCast_mul] at hdiv
    have hq_cast : ((a / (b' + 1) : Nat) : Int) = (a : Int) / ((b' + 1 : Nat) : Int) :=
      (Int.natCast_ediv a (b' + 1)).symm
    have hmod_eq : (a : Int) - ((b' + 1 : Nat) : Int) * ((a : Int) / ((b' + 1 : Nat) : Int)) =
        ((a % (b' + 1) : Nat) : Int) := by
      rw [← hq_cast]; omega
    let p := egcd (b' + 1) (a % (b' + 1))
    have hstep :
        (a : Int) * p.2 + ((b' + 1 : Nat) : Int) * (p.1 - (a : Int) / ((b' + 1 : Nat) : Int) * p.2)
        = ((b' + 1 : Nat) : Int) * p.1 +
          ((a : Int) - ((b' + 1 : Nat) : Int) * ((a : Int) / ((b' + 1 : Nat) : Int))) * p.2 := by
      rw [Int.mul_sub, Int.sub_mul]
      have hc : ((b' + 1 : Nat) : Int) * ((a : Int) / ((b' + 1 : Nat) : Int) * p.2) =
          ((b' + 1 : Nat) : Int) * ((a : Int) / ((b' + 1 : Nat) : Int)) * p.2 :=
        (Int.mul_assoc _ _ _).symm
      omega
    show (a : Int) * p.2 + ((b' + 1 : Nat) : Int) * (p.1 - (a : Int) / ((b' + 1 : Nat) : Int) * p.2)
        = (Nat.gcd a (b' + 1) : Int)
    rw [hstep, hmod_eq, hgcd]
    exact ih
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos b')

theorem bezout_coprime (a m : Nat) (h : Nat.gcd a m = 1) :
    ∃ x y : Int, (a : Int) * x + (m : Int) * y = 1 := by
  refine ⟨(egcd a m).1, (egcd a m).2, ?_⟩
  rw [egcd_spec, h]
  rfl

def invMod (a m : Nat) : Nat :=
  if m = 0 then 0
  else ((((egcd a m).1 % (m : Int)) + (m : Int)) % (m : Int)).toNat

theorem invMod_lt (a m : Nat) (hm : 0 < m) : invMod a m < m := by
  unfold invMod
  have hne : m ≠ 0 := Nat.ne_of_gt hm
  simp only [hne, ↓reduceIte]
  have hmInt : (0 : Int) < (m : Int) := by omega
  have hnonneg : 0 ≤ (((egcd a m).1 % (m : Int)) + (m : Int)) % (m : Int) :=
    Int.emod_nonneg _ (Int.ne_of_gt hmInt)
  have hlt : (((egcd a m).1 % (m : Int)) + (m : Int)) % (m : Int) < (m : Int) :=
    Int.emod_lt_of_pos _ hmInt
  omega

theorem int_ofNat_invMod_mod (a m : Nat) (hm : 0 < m) :
    ((invMod a m : Nat) : Int) % (m : Int) = (egcd a m).1 % (m : Int) := by
  unfold invMod
  have hne : m ≠ 0 := Nat.ne_of_gt hm
  simp only [hne, ↓reduceIte]
  have hmInt : (0 : Int) < (m : Int) := by omega
  have hnonneg : 0 ≤ (((egcd a m).1 % (m : Int)) + (m : Int)) % (m : Int) :=
    Int.emod_nonneg _ (Int.ne_of_gt hmInt)
  rw [Int.toNat_of_nonneg hnonneg, Int.emod_emod,
      Int.add_emod, Int.emod_emod, Int.emod_self, Int.add_zero, Int.emod_emod]

theorem mul_invMod_eq_one (a m : Nat) (hm : 1 < m) (hcop : Nat.gcd a m = 1) :
    (a * invMod a m) % m = 1 := by
  have hm0 : 0 < m := by omega
  have hspec := egcd_spec a m
  rw [hcop] at hspec
  have h1 : ((a : Int) * (egcd a m).1) % (m : Int) = (1 : Int) % (m : Int) := by
    have heq : (a : Int) * (egcd a m).1 = 1 - (m : Int) * (egcd a m).2 := by omega
    rw [heq]
    have hsub : (1 - (m : Int) * (egcd a m).2) % (m : Int) =
        (1 + (-(egcd a m).2) * (m : Int)) % (m : Int) := by
      congr 1
      rw [Int.neg_mul, Int.mul_comm]
      omega
    rw [hsub, Int.add_mul_emod_self_right]
  have h2 : ((a : Int) * ((invMod a m : Nat) : Int)) % (m : Int) = (1 : Int) % (m : Int) := by
    rw [Int.mul_emod, int_ofNat_invMod_mod a m hm0, ← Int.mul_emod, h1]
  have h3 : ((a * invMod a m : Nat) : Int) % (m : Int) = (1 : Int) := by
    rw [Int.natCast_mul, h2]
    exact Int.emod_eq_of_lt (by omega) (by omega)
  have h4 : (((a * invMod a m) % m : Nat) : Int) = (1 : Int) := by
    rw [Int.natCast_emod]
    exact h3
  omega

theorem invMod_mul_eq_one (a m : Nat) (hm : 1 < m) (hcop : Nat.gcd a m = 1) :
    (invMod a m * a) % m = 1 := by
  rw [Nat.mul_comm]
  exact mul_invMod_eq_one a m hm hcop

theorem coprime_dvd_of_dvd_mul (a m x : Nat) (hcop : Nat.gcd a m = 1) (hdvd : m ∣ a * x) :
    m ∣ x := by
  rcases hdvd with ⟨k, hk⟩
  rcases bezout_coprime a m hcop with ⟨u, v, huv⟩
  have hax : (a : Int) * (x : Int) = (m : Int) * (k : Int) := by
    have : ((a * x : Nat) : Int) = ((m * k : Nat) : Int) := congrArg Int.ofNat hk
    simpa [Int.natCast_mul] using this
  have hmul : (x : Int) = (m : Int) * ((k : Int) * u + (x : Int) * v) := by
    have ht1 : (a : Int) * u * (x : Int) = (a : Int) * (x : Int) * u := by
      rw [Int.mul_assoc, Int.mul_comm u (x : Int), ← Int.mul_assoc]
    have ht2 : (m : Int) * v * (x : Int) = (m : Int) * ((x : Int) * v) := by
      rw [Int.mul_assoc, Int.mul_comm v (x : Int)]
    calc
      (x : Int) = ((a : Int) * u + (m : Int) * v) * (x : Int) := by rw [huv, Int.one_mul]
      _ = (a : Int) * u * (x : Int) + (m : Int) * v * (x : Int) := Int.add_mul _ _ _
      _ = (a : Int) * (x : Int) * u + (m : Int) * ((x : Int) * v) := by rw [ht1, ht2]
      _ = (m : Int) * (k : Int) * u + (m : Int) * ((x : Int) * v) := by rw [hax]
      _ = (m : Int) * ((k : Int) * u + (x : Int) * v) := by rw [Int.mul_add, Int.mul_assoc]
  have hint : (m : Int) ∣ (x : Int) := ⟨(k : Int) * u + (x : Int) * v, hmul⟩
  exact Int.ofNat_dvd.mp hint

theorem coprime_mod_mul_zero (a m x : Nat) (hcop : Nat.gcd a m = 1) (hz : (a * x) % m = 0) :
    x % m = 0 := by
  have hdvd : m ∣ a * x := Nat.dvd_of_mod_eq_zero hz
  exact Nat.mod_eq_zero_of_dvd (coprime_dvd_of_dvd_mul a m x hcop hdvd)

theorem coprime_mul_cancel_mod (a m x y : Nat) (hcop : Nat.gcd a m = 1)
    (heq : (a * x) % m = (a * y) % m) : x % m = y % m := by
  by_cases hm : m ≤ 1
  · cases m with
    | zero =>
      simp only [Nat.mod_zero] at heq ⊢
      have ha : a = 1 := by simpa [Nat.gcd_zero_right] using hcop
      subst ha
      simpa using heq
    | succ m' =>
      have : m' = 0 := by omega
      subst this
      simp [Nat.mod_one]
  · have hm1 : 1 < m := by omega
    have hinv := invMod_mul_eq_one a m hm1 hcop
    calc
      x % m = (1 * x) % m := by rw [Nat.one_mul]
      _ = (((invMod a m * a) % m) * x) % m := by rw [hinv]
      _ = ((invMod a m * a) * x) % m := mul_mod_left_red _ x m
      _ = (invMod a m * (a * x)) % m := by rw [Nat.mul_assoc]
      _ = (invMod a m * ((a * x) % m)) % m := (mul_mod_right_red _ _ m).symm
      _ = (invMod a m * ((a * y) % m)) % m := by rw [heq]
      _ = (invMod a m * (a * y)) % m := mul_mod_right_red _ _ m
      _ = ((invMod a m * a) * y) % m := by rw [← Nat.mul_assoc]
      _ = (((invMod a m * a) % m) * y) % m := (mul_mod_left_red _ y m).symm
      _ = (1 * y) % m := by rw [hinv]
      _ = y % m := by rw [Nat.one_mul]

theorem coprime_symm (a b : Nat) (h : Nat.gcd a b = 1) : Nat.gcd b a = 1 := by
  rwa [Nat.gcd_comm]

theorem coprime_not_dvd (N ell : Nat) (hell : 1 < ell) (hcop : Nat.gcd N ell = 1) :
    ¬ (ell ∣ N) := by
  intro hdvd
  have h1 : ell ∣ Nat.gcd N ell := Nat.dvd_gcd hdvd (Nat.dvd_refl ell)
  rw [hcop] at h1
  have hle : ell ≤ 1 := Nat.le_of_dvd (by omega) h1
  omega

theorem coprime_mod_ne_zero (N ell : Nat) (hell : 1 < ell) (hcop : Nat.gcd N ell = 1) :
    N % ell ≠ 0 := by
  intro h0
  exact coprime_not_dvd N ell hell hcop (Nat.dvd_of_mod_eq_zero h0)

theorem coprime_mul_of_coprime (a b m : Nat)
    (ha : Nat.gcd a m = 1) (hb : Nat.gcd b m = 1) : Nat.gcd (a * b) m = 1 := by
  have hd : Nat.gcd (a * b) m ∣ 1 := by
    have h1 : Nat.gcd (a * b) m ∣ a * b := Nat.gcd_dvd_left _ _
    have h2 : Nat.gcd (a * b) m ∣ m := Nat.gcd_dvd_right _ _
    have hca : Nat.gcd a (Nat.gcd (a * b) m) = 1 := by
      have hg : Nat.gcd a (Nat.gcd (a * b) m) ∣ Nat.gcd a m :=
        Nat.dvd_gcd (Nat.gcd_dvd_left _ _) (Nat.dvd_trans (Nat.gcd_dvd_right _ _) h2)
      rw [ha] at hg
      exact Nat.eq_one_of_dvd_one hg
    have hgb : Nat.gcd (a * b) m ∣ b := coprime_dvd_of_dvd_mul a (Nat.gcd (a * b) m) b hca h1
    have hgm : Nat.gcd (a * b) m ∣ Nat.gcd b m := Nat.dvd_gcd hgb h2
    rwa [hb] at hgm
  exact Nat.eq_one_of_dvd_one hd

theorem coprime_dvd_mul_of_coprime (m1 m2 x : Nat) (hcop : Nat.gcd m1 m2 = 1)
    (h1 : m1 ∣ x) (h2 : m2 ∣ x) : m1 * m2 ∣ x := by
  rcases h1 with ⟨q, rfl⟩
  have hq : m2 ∣ q := coprime_dvd_of_dvd_mul m1 m2 q hcop h2
  rcases hq with ⟨r, rfl⟩
  exact ⟨r, by rw [Nat.mul_assoc]⟩

theorem int_coprime_dvd_mul (m1 m2 : Nat) (z : Int) (hcop : Nat.gcd m1 m2 = 1)
    (h1 : (m1 : Int) ∣ z) (h2 : (m2 : Int) ∣ z) : ((m1 * m2 : Nat) : Int) ∣ z := by
  have h1n : m1 ∣ z.natAbs := Int.ofNat_dvd_left.mp h1
  have h2n : m2 ∣ z.natAbs := Int.ofNat_dvd_left.mp h2
  have hmn : m1 * m2 ∣ z.natAbs := coprime_dvd_mul_of_coprime m1 m2 z.natAbs hcop h1n h2n
  exact Int.ofNat_dvd_left.mpr hmn

-- ===========================================================================
-- SECTION 2: The Hom-Vanishing Theorem (Hom(Z/NZ, Z/ell Z) = 0)
-- ===========================================================================

/-- Additive group homomorphism from `Z/NZ` to `Z/MZ`, represented on `Nat`
    respecting congruence modulo `N` in the domain and modulo `M` in the codomain. -/
structure AddGroupHomMod (N M : Nat) where
  fn : Nat → Nat
  map_mod : ∀ a, fn (a % N) % M = fn a % M
  map_add : ∀ a b, fn ((a + b) % N) % M = (fn a + fn b) % M

theorem hom_map_add_raw {N M : Nat} (f : AddGroupHomMod N M) (a b : Nat) :
    f.fn (a + b) % M = (f.fn a + f.fn b) % M := by
  rw [← f.map_mod (a + b), f.map_add]

theorem hom_map_zero {N M : Nat} (f : AddGroupHomMod N M) (hM : 0 < M) :
    f.fn 0 % M = 0 := by
  have h := hom_map_add_raw f 0 0
  simp only [Nat.add_zero] at h
  have hlt : f.fn 0 % M < M := Nat.mod_lt _ hM
  have h2 : (f.fn 0 % M + f.fn 0 % M) % M = f.fn 0 % M := by
    rw [← Nat.add_mod, ← h]
  by_cases hz : f.fn 0 % M = 0
  · exact hz
  · by_cases hltM : f.fn 0 % M + f.fn 0 % M < M
    · rw [Nat.mod_eq_of_lt hltM] at h2
      omega
    · have hge : M ≤ f.fn 0 % M + f.fn 0 % M := by omega
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)] at h2
      omega

theorem hom_map_mul {N M : Nat} (f : AddGroupHomMod N M) (hM : 0 < M) (k x : Nat) :
    f.fn (k * x) % M = (k * f.fn x) % M := by
  induction k with
  | zero =>
    simp only [Nat.zero_mul, Nat.zero_mod]
    exact hom_map_zero f hM
  | succ k ih =>
    rw [Nat.succ_mul, hom_map_add_raw, Nat.add_mod, ih, ← Nat.add_mod, ← Nat.succ_mul]

theorem hom_map_mul_mod {N M : Nat} (f : AddGroupHomMod N M) (hM : 0 < M) (k x : Nat) :
    f.fn ((k * x) % N) % M = (k * f.fn x) % M := by
  rw [f.map_mod, hom_map_mul f hM k x]

theorem hom_N_mul_eq_zero {N M : Nat} (f : AddGroupHomMod N M) (hM : 0 < M) (x : Nat) :
    (N * f.fn x) % M = 0 := by
  have h := hom_map_mul_mod f hM N x
  rw [Nat.mul_mod_right, hom_map_zero f hM] at h
  exact h.symm

/-- **Main Theorem 1 (Hom-Vanishing Theorem):**
    When `gcd(N, ell) = 1` (e.g., prime-order `E(F_p)` with `ell != N`),
    EVERY group homomorphism `f : Z/NZ -> Z/ell Z` is identically zero. -/
theorem hom_vanishing_coprime {N ell : Nat} (hell : 0 < ell) (hcop : Nat.gcd N ell = 1)
    (f : AddGroupHomMod N ell) (x : Nat) : f.fn x % ell = 0 := by
  have hzero := hom_N_mul_eq_zero f hell x
  exact coprime_mod_mul_zero N ell (f.fn x) hcop hzero

theorem hom_unique_zero {N ell : Nat} (hell : 0 < ell) (hcop : Nat.gcd N ell = 1)
    (f g : AddGroupHomMod N ell) (x : Nat) : f.fn x % ell = g.fn x % ell := by
  rw [hom_vanishing_coprime hell hcop f x, hom_vanishing_coprime hell hcop g x]

theorem hom_image_constant_coprime {N ell : Nat} (hell : 0 < ell) (hcop : Nat.gcd N ell = 1)
    (f : AddGroupHomMod N ell) (x y : Nat) : f.fn x % ell = f.fn y % ell := by
  rw [hom_vanishing_coprime hell hcop f x, hom_vanishing_coprime hell hcop f y]

theorem hom_cannot_distinguish_coprime {N ell : Nat} (hell : 1 < ell) (hcop : Nat.gcd N ell = 1)
    (f : AddGroupHomMod N ell) : ¬ (∃ x, f.fn x % ell = 1) := by
  rintro ⟨x, hx⟩
  rw [hom_vanishing_coprime (by omega) hcop f x] at hx
  omega

theorem hom_trivial_on_generator_coprime {N ell : Nat} (hell : 0 < ell) (hcop : Nat.gcd N ell = 1)
    (f : AddGroupHomMod N ell) : f.fn 1 % ell = 0 :=
  hom_vanishing_coprime hell hcop f 1

/-- Positive Control: When `ell | N` (composite-order Pohlig–Hellman regime),
    the canonical projection `x |-> x % ell` IS a well-defined group homomorphism `Z/NZ -> Z/ell Z`. -/
def pohligHellmanHom (N ell : Nat) (hdvd : ell ∣ N) : AddGroupHomMod N ell where
  fn := fun a => a % ell
  map_mod := fun a => by
    rw [Nat.mod_mod, Nat.mod_mod]
    exact mod_mod_of_dvd a ell N hdvd
  map_add := fun a b => by
    rw [Nat.mod_mod, mod_mod_of_dvd (a + b) ell N hdvd, Nat.add_mod]

theorem pohligHellmanHom_eval {N ell : Nat} (hdvd : ell ∣ N) (k : Nat) :
    (pohligHellmanHom N ell hdvd).fn k = k % ell := rfl

theorem pohligHellmanHom_surjective {N ell : Nat} (hdvd : ell ∣ N) (r : Nat) (hr : r < ell) :
    (pohligHellmanHom N ell hdvd).fn r = r := Nat.mod_eq_of_lt hr

theorem pohligHellmanHom_nontrivial {N ell : Nat} (hell : 1 < ell) (hdvd : ell ∣ N) :
    (pohligHellmanHom N ell hdvd).fn 1 % ell = 1 := by
  simp [pohligHellmanHom, Nat.mod_eq_of_lt hell]

theorem hom_dichotomy_nontrivial_iff {N ell : Nat} (hell : 1 < ell) :
    (ell ∣ N) → ∃ f : AddGroupHomMod N ell, f.fn 1 % ell ≠ 0 := by
  intro hdvd
  refine ⟨pohligHellmanHom N ell hdvd, ?_⟩
  rw [pohligHellmanHom_nontrivial hell hdvd]
  omega

theorem hom_zero_on_prime_order {N ell : Nat} (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) (f : AddGroupHomMod N ell) :
    ∀ k, f.fn k % ell = 0 :=
  fun k => hom_vanishing_coprime (by omega) hcop f k

-- ===========================================================================
-- SECTION 3: The `k + N` Residue Non-Invariance & Full-Residue Realization
-- ===========================================================================

theorem k_plus_N_same_group_elem (k N : Nat) : (k + N) % N = k % N :=
  Nat.add_mod_right k N

theorem k_plus_mN_same_group_elem (k m N : Nat) : (k + m * N) % N = k % N := by
  rw [Nat.add_mul_mod_self_right]

/-- **Main Theorem 2 (`k + N` Residue Non-Invariance Theorem):**
    When `gcd(N, ell) = 1` and `ell > 1`, shifting the discrete logarithm by the group
    order `N` leaves the group element `[k + N]G = [k]G` completely invariant while
    STRICTLY CHANGING `k mod ell`. -/
theorem k_plus_N_residue_non_invariance (k N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) : (k + N) % ell ≠ k % ell := by
  intro heq
  have hN0 : N % ell ≠ 0 := coprime_mod_ne_zero N ell hell hcop
  have hk : k % ell < ell := Nat.mod_lt k (by omega)
  have hN : N % ell < ell := Nat.mod_lt N (by omega)
  rw [Nat.add_mod] at heq
  by_cases hlt : k % ell + N % ell < ell
  · rw [Nat.mod_eq_of_lt hlt] at heq
    omega
  · have hge : ell ≤ k % ell + N % ell := by omega
    rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)] at heq
    omega

/-- **Main Theorem 3 (Full-Residue Realization by the Same Group Element):**
    When `gcd(N, ell) = 1` and `ell > 1`, for ANY `k` and ANY target residue `r < ell`,
    there exists `m < ell` such that `k' = k + m * N` represents the EXACT SAME group
    element (`k' % N = k % N`) while attaining `k' % ell = r`. -/
theorem all_ell_residues_realized_by_same_point (k N ell r : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) (hr : r < ell) :
    ∃ m, m < ell ∧ (k + m * N) % N = k % N ∧ (k + m * N) % ell = r := by
  let delta := (r + ell - k % ell) % ell
  let m := (delta * invMod N ell) % ell
  refine ⟨m, Nat.mod_lt _ (by omega), k_plus_mN_same_group_elem k m N, ?_⟩
  have hinv : (invMod N ell * N) % ell = 1 := invMod_mul_eq_one N ell hell hcop
  have hmN : (m * N) % ell = delta % ell := by
    calc
      (m * N) % ell = (((delta * invMod N ell) % ell) * N) % ell := rfl
      _ = ((delta * invMod N ell) * N) % ell := mul_mod_left_red _ N ell
      _ = (delta * (invMod N ell * N)) % ell := by rw [Nat.mul_assoc]
      _ = (delta * ((invMod N ell * N) % ell)) % ell := (mul_mod_right_red delta _ ell).symm
      _ = (delta * 1) % ell := by rw [hinv]
      _ = delta % ell := by rw [Nat.mul_one]
  have hk_lt : k % ell < ell := Nat.mod_lt k (by omega)
  calc
    (k + m * N) % ell = (k % ell + (m * N) % ell) % ell := Nat.add_mod k (m * N) ell
    _ = (k % ell + delta % ell) % ell := by rw [hmN]
    _ = (k % ell + delta) % ell := add_mod_right_red (k % ell) delta ell
    _ = (k % ell + (r + ell - k % ell) % ell) % ell := rfl
    _ = (k % ell + (r + ell - k % ell)) % ell := add_mod_right_red (k % ell) _ ell
    _ = (r + ell) % ell := by
      have : k % ell + (r + ell - k % ell) = r + ell := by omega
      rw [this]
    _ = r % ell := Nat.add_mod_right r ell
    _ = r := Nat.mod_eq_of_lt hr

theorem zero_residue_always_realized (k N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ∃ m, m < ell ∧ (k + m * N) % N = k % N ∧ (k + m * N) % ell = 0 :=
  all_ell_residues_realized_by_same_point k N ell 0 hell hcop (by omega)

theorem nonzero_residue_always_realized (k N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ∃ m, m < ell ∧ (k + m * N) % N = k % N ∧ (k + m * N) % ell = 1 :=
  all_ell_residues_realized_by_same_point k N ell 1 hell hcop hell

/-- **Main Theorem 4 (No Group-Element Function Computes `k mod ell`):**
    No function `F : Nat -> Nat` respecting `mod N` (i.e., well-defined on `E(F_p)`)
    can equal `k % ell` for all `k` when `gcd(N, ell) = 1` and `ell > 1`. -/
theorem no_group_function_computes_mod_ell (N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ¬ (∃ F : Nat → Nat, (∀ a b, a % N = b % N → F a = F b) ∧ (∀ k, F k = k % ell)) := by
  rintro ⟨F, hinv, hmod⟩
  have hsame : F (0 + N) = F 0 := hinv (0 + N) 0 (k_plus_N_same_group_elem 0 N)
  rw [hmod (0 + N), hmod 0] at hsame
  exact k_plus_N_residue_non_invariance 0 N ell hell hcop hsame

theorem no_group_function_detects_zero_mod_ell (N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ¬ (∃ D : Nat → Bool, (∀ a b, a % N = b % N → D a = D b) ∧ (∀ k, D k = decide (k % ell = 0))) := by
  rintro ⟨D, hinv, hdet⟩
  have hsame : D (0 + N) = D 0 := hinv (0 + N) 0 (k_plus_N_same_group_elem 0 N)
  rw [hdet (0 + N), hdet 0] at hsame
  have hne : N % ell ≠ 0 := coprime_mod_ne_zero N ell hell hcop
  simp [hne] at hsame

theorem pohlig_hellman_mod_ell_well_defined (N ell : Nat) (hdvd : ell ∣ N) :
    ∀ a b, a % N = b % N → a % ell = b % ell := by
  intro a b hab
  rw [← mod_mod_of_dvd a ell N hdvd, ← mod_mod_of_dvd b ell N hdvd, hab]

theorem pohlig_hellman_zero_detector_well_defined (N ell : Nat) (hdvd : ell ∣ N) :
    ∃ D : Nat → Bool, (∀ a b, a % N = b % N → D a = D b) ∧ (∀ k, D k = decide (k % ell = 0)) := by
  refine ⟨fun k => decide (k % ell = 0), ?_, fun _ => rfl⟩
  intro a b hab
  dsimp only
  rw [pohlig_hellman_mod_ell_well_defined N ell hdvd a b hab]

theorem group_mod_ell_well_defined_iff_dvd (N ell : Nat) :
    (∀ a b, a % N = b % N → a % ell = b % ell) ↔ (ell ∣ N) := by
  constructor
  · intro h
    have h0 := h N 0 (by simp)
    simp at h0
    exact Nat.dvd_of_mod_eq_zero h0
  · exact pohlig_hellman_mod_ell_well_defined N ell

theorem k_plus_mN_distinct_residues (k N ell m1 m2 : Nat) (hcop : Nat.gcd N ell = 1)
    (hm1 : m1 < ell) (hm2 : m2 < ell)
    (heq : (k + m1 * N) % ell = (k + m2 * N) % ell) : m1 = m2 := by
  have hcancel : (m1 * N) % ell = (m2 * N) % ell := add_mod_cancel_left k (m1 * N) (m2 * N) ell heq
  have hmul : (N * m1) % ell = (N * m2) % ell := by simpa [Nat.mul_comm] using hcancel
  have hm := coprime_mul_cancel_mod N ell m1 m2 hcop hmul
  rwa [Nat.mod_eq_of_lt hm1, Nat.mod_eq_of_lt hm2] at hm

-- ===========================================================================
-- SECTION 4: Unique `ell`-Division Preimage Rigidity on `Z/NZ`
-- ===========================================================================

def mulByEll (N ell x : Nat) : Nat := (ell * x) % N

theorem mulByEll_lt (N ell x : Nat) (hN : 0 < N) : mulByEll N ell x < N :=
  Nat.mod_lt _ hN

theorem mulByEll_injective (N ell : Nat) (hcop : Nat.gcd ell N = 1)
    {x y : Nat} (hx : x < N) (hy : y < N) (heq : mulByEll N ell x = mulByEll N ell y) :
    x = y := by
  have hm := coprime_mul_cancel_mod ell N x y hcop heq
  rwa [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy] at hm

theorem mulByEll_inv_right (N ell y : Nat) (hN : 1 < N) (hcop : Nat.gcd ell N = 1) (hy : y < N) :
    mulByEll N ell (mulByEll N (invMod ell N) y) = y := by
  unfold mulByEll
  calc
    (ell * ((invMod ell N * y) % N)) % N
      = (ell * (invMod ell N * y)) % N := mul_mod_right_red ell _ N
    _ = ((ell * invMod ell N) * y) % N := by rw [Nat.mul_assoc]
    _ = (((ell * invMod ell N) % N) * y) % N := (mul_mod_left_red _ y N).symm
    _ = (1 * y) % N := by rw [mul_invMod_eq_one ell N hN hcop]
    _ = y := by rw [Nat.one_mul, Nat.mod_eq_of_lt hy]

theorem mulByEll_inv_left (N ell x : Nat) (hN : 1 < N) (hcop : Nat.gcd ell N = 1) (hx : x < N) :
    mulByEll N (invMod ell N) (mulByEll N ell x) = x := by
  unfold mulByEll
  calc
    (invMod ell N * ((ell * x) % N)) % N
      = (invMod ell N * (ell * x)) % N := mul_mod_right_red _ _ N
    _ = ((invMod ell N * ell) * x) % N := by rw [Nat.mul_assoc]
    _ = (((invMod ell N * ell) % N) * x) % N := (mul_mod_left_red _ x N).symm
    _ = (1 * x) % N := by rw [invMod_mul_eq_one ell N hN hcop]
    _ = x := by rw [Nat.one_mul, Nat.mod_eq_of_lt hx]

theorem mulByEll_surjective (N ell y : Nat) (hN : 1 < N) (hcop : Nat.gcd ell N = 1) (hy : y < N) :
    ∃ x, x < N ∧ mulByEll N ell x = y :=
  ⟨mulByEll N (invMod ell N) y, mulByEll_lt N (invMod ell N) y (by omega),
   mulByEll_inv_right N ell y hN hcop hy⟩

/-- **Main Theorem 5 (Unique `ell`-Division Preimage Rigidity):**
    On a prime-order group (`gcd(ell, N) = 1`), EVERY element `y < N` has a UNIQUE
    `ell`-division preimage `x = (ell^{-1} mod N) * y mod N`, regardless of `y mod ell`. -/
theorem mulByEll_unique_preimage (N ell y : Nat) (hN : 1 < N) (hcop : Nat.gcd ell N = 1)
    (hy : y < N) :
    ExistsUnique (fun x => x < N ∧ mulByEll N ell x = y) := by
  refine ⟨mulByEll N (invMod ell N) y,
    ⟨mulByEll_lt N (invMod ell N) y (by omega), mulByEll_inv_right N ell y hN hcop hy⟩, ?_⟩
  rintro x ⟨hx, hxe⟩
  have h1 : mulByEll N ell x = mulByEll N ell (mulByEll N (invMod ell N) y) := by
    rw [hxe, mulByEll_inv_right N ell y hN hcop hy]
  exact mulByEll_injective N ell hcop hx (mulByEll_lt N (invMod ell N) y (by omega)) h1

theorem mulByEll_kernel_trivial_coprime (N ell x : Nat) (hN : 0 < N) (hcop : Nat.gcd ell N = 1)
    (hx : x < N) (hker : mulByEll N ell x = 0) : x = 0 := by
  have h0 : mulByEll N ell 0 = 0 := by simp [mulByEll]
  exact mulByEll_injective N ell hcop hx hN (hker.trans h0.symm)

def ExistsPreimage (N ell y : Nat) : Prop :=
  ∃ x, x < N ∧ mulByEll N ell x = y

theorem detector_collapses_on_prime_order (N ell y : Nat) (hN : 1 < N)
    (hcop : Nat.gcd ell N = 1) (hy : y < N) :
    ExistsPreimage N ell y ↔ True := by
  constructor
  · intro _; trivial
  · intro _; exact mulByEll_surjective N ell y hN hcop hy

/-- Composite-order contrast: when `ell | N`, an `ell`-division preimage exists
    IFF `y % ell = 0` (`100%` exact `k == 0 mod ell` detector!). -/
theorem composite_detector_iff_zero_mod_ell (N ell y : Nat) (_hell : 0 < ell)
    (hdvd : ell ∣ N) (hy : y < N) :
    ExistsPreimage N ell y ↔ y % ell = 0 := by
  constructor
  · rintro ⟨x, _, hxe⟩
    rw [← hxe]
    unfold mulByEll
    rw [mod_mod_of_dvd (ell * x) ell N hdvd, Nat.mul_mod_right]
  · intro hy0
    rcases hdvd with ⟨q, rfl⟩
    refine ⟨y / ell, ?_, ?_⟩
    · have hdiv_le : y / ell ≤ y := Nat.div_le_self y ell
      omega
    · unfold mulByEll
      have hmul : ell * (y / ell) = y := by
        have := Nat.div_add_mod y ell
        omega
      rw [hmul, Nat.mod_eq_of_lt hy]

theorem composite_no_preimage_when_nonzero_mod_ell (N ell y : Nat) (hell : 0 < ell)
    (hdvd : ell ∣ N) (hy : y < N) (hnz : y % ell ≠ 0) :
    ¬ ExistsPreimage N ell y := by
  rw [composite_detector_iff_zero_mod_ell N ell y hell hdvd hy]
  exact hnz

theorem composite_ell_distinct_preimages (N ell x0 j : Nat) (hell : 0 < ell)
    (hdvd : ell ∣ N) (hx0 : x0 < N / ell) (hj : j < ell) :
    x0 + j * (N / ell) < N ∧ mulByEll N ell (x0 + j * (N / ell)) = mulByEll N ell x0 := by
  rcases hdvd with ⟨q, rfl⟩
  have hq : ell * q / ell = q := Nat.mul_div_cancel_left q hell
  rw [hq] at hx0 ⊢
  constructor
  · have h1 : j * q + q = (j + 1) * q := by rw [Nat.succ_mul]
    have h2 : (j + 1) * q ≤ ell * q := Nat.mul_le_mul_right q (by omega)
    omega
  · unfold mulByEll
    have hmul : ell * (x0 + j * q) = ell * x0 + j * (ell * q) := by
      rw [Nat.mul_add]
      have : ell * (j * q) = j * (ell * q) := by
        rw [← Nat.mul_assoc, Nat.mul_comm ell j, Nat.mul_assoc]
      rw [this]
    rw [hmul, Nat.add_mul_mod_self_right]

theorem composite_preimages_pairwise_distinct (q x0 j1 j2 : Nat) (hq : 0 < q)
    (heq : x0 + j1 * q = x0 + j2 * q) : j1 = j2 := by
  have h1 : j1 * q = j2 * q := Nat.add_left_cancel heq
  exact Nat.eq_of_mul_eq_mul_right hq h1

-- ===========================================================================
-- SECTION 5: Elkies Discriminant Splitting Criterion (Frobenius on E[ell])
-- ===========================================================================

def frobCharPoly (t p lam : Int) : Int := lam * lam - t * lam + p
def frobDisc (t p : Int) : Int := t * t - 4 * p

theorem int_two_mul_sq (u : Int) : (2 * u) * (2 * u) = 4 * (u * u) := by
  calc
    (2 * u) * (2 * u) = 2 * (u * (2 * u)) := Int.mul_assoc 2 u (2 * u)
    _ = 2 * ((2 * u) * u) := by rw [Int.mul_comm u (2 * u)]
    _ = 2 * (2 * (u * u)) := by rw [Int.mul_assoc 2 u u]
    _ = (2 * 2) * (u * u) := (Int.mul_assoc 2 2 (u * u)).symm
    _ = 4 * (u * u) := rfl

theorem int_diff_sq (a b : Int) : a * a - b * b = (a - b) * (a + b) := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
  omega

theorem completing_the_square (t p lam : Int) :
    4 * frobCharPoly t p lam = (2 * lam - t) * (2 * lam - t) - frobDisc t p := by
  unfold frobCharPoly frobDisc
  have h1 : (2 * lam - t) * (2 * lam - t) = 4 * (lam * lam) - 4 * (t * lam) + t * t := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, int_two_mul_sq lam]
    have hb : 2 * lam * t = 2 * (t * lam) := by rw [Int.mul_assoc, Int.mul_comm lam t]
    have hc : t * (2 * lam) = 2 * (t * lam) := by
      rw [← Int.mul_assoc, Int.mul_comm t 2, Int.mul_assoc]
    omega
  rw [h1, Int.mul_add, Int.mul_sub]
  omega

/-- Forward Elkies Criterion: If Frobenius has an eigenvalue `lam mod ell`, then
    `t^2 - 4p` is a quadratic residue modulo `ell` (witnessed by `s = 2*lam - t`). -/
theorem elkies_root_implies_disc_qr (ell : Nat) (t p lam : Int)
    (hroot : (ell : Int) ∣ frobCharPoly t p lam) :
    ∃ s : Int, (ell : Int) ∣ (s * s - frobDisc t p) := by
  refine ⟨2 * lam - t, ?_⟩
  rw [← completing_the_square t p lam]
  exact Int.dvd_mul_of_dvd_right hroot

/-- Atkin Non-Splitting Theorem: If `t^2 - 4p` is NOT a square modulo `ell`, then
    `lam^2 - t*lam + p` has NO root modulo `ell` (no `F_p`-rational eigenfactor). -/
theorem atkin_nonresidue_no_eigenvalue (ell : Nat) (t p : Int)
    (hnr : ∀ s : Int, ¬ ((ell : Int) ∣ (s * s - frobDisc t p))) :
    ∀ lam : Int, ¬ ((ell : Int) ∣ frobCharPoly t p lam) := by
  intro lam hroot
  rcases elkies_root_implies_disc_qr ell t p lam hroot with ⟨s, hs⟩
  exact hnr s hs

theorem odd_coprime_two (ell : Nat) (hodd : ell % 2 = 1) : Nat.gcd 2 ell = 1 := by
  rw [Nat.gcd_rec, hodd, Nat.gcd_one_left]

theorem odd_two_inv_spec (ell : Nat) (hodd : ell % 2 = 1) :
    (ell : Int) ∣ (2 * ((ell / 2 + 1 : Nat) : Int) - 1) := by
  refine ⟨1, ?_⟩
  omega

/-- Converse Elkies Criterion: For odd `ell`, if `s^2 == t^2 - 4p (mod ell)`, then
    `lam1 = inv2 * (t + s)` and `lam2 = inv2 * (t - s)` are BOTH roots of the
    Frobenius characteristic polynomial `lam^2 - t*lam + p == 0 (mod ell)`. -/
theorem elkies_disc_qr_implies_roots (ell : Nat) (hodd : ell % 2 = 1) (t p s : Int)
    (hqr : (ell : Int) ∣ (s * s - frobDisc t p)) :
    let inv2 : Int := ((ell / 2 + 1 : Nat) : Int)
    let lam1 : Int := inv2 * (t + s)
    let lam2 : Int := inv2 * (t - s)
    (ell : Int) ∣ frobCharPoly t p lam1 ∧ (ell : Int) ∣ frobCharPoly t p lam2 := by
  have h2 : (ell : Int) ∣ (2 * ((ell / 2 + 1 : Nat) : Int) - 1) := odd_two_inv_spec ell hodd
  have hcop4 : Nat.gcd 4 ell = 1 := by
    have h2c := odd_coprime_two ell hodd
    have : 4 = 2 * 2 := rfl
    rw [this]
    exact coprime_mul_of_coprime 2 2 ell h2c h2c
  have helper : ∀ u : Int, (ell : Int) ∣ (u * u - frobDisc t p) →
      (ell : Int) ∣ frobCharPoly t p (((ell / 2 + 1 : Nat) : Int) * (t + u)) := by
    intro u hu
    let inv2 : Int := ((ell / 2 + 1 : Nat) : Int)
    let lam : Int := inv2 * (t + u)
    have h2lam : (ell : Int) ∣ (2 * lam - (t + u)) := by
      have heq : 2 * lam - (t + u) = (2 * inv2 - 1) * (t + u) := by
        show 2 * (inv2 * (t + u)) - (t + u) = (2 * inv2 - 1) * (t + u)
        rw [Int.sub_mul, Int.one_mul, Int.mul_assoc]
      rw [heq]
      exact Int.dvd_mul_of_dvd_left h2
    have hdiff : (ell : Int) ∣ ((2 * lam - t) - u) := by
      have : (2 * lam - t) - u = 2 * lam - (t + u) := by omega
      rw [this]
      exact h2lam
    have hsq : (ell : Int) ∣ ((2 * lam - t) * (2 * lam - t) - u * u) := by
      rw [int_diff_sq (2 * lam - t) u]
      exact Int.dvd_mul_of_dvd_left hdiff
    have h4 : (ell : Int) ∣ 4 * frobCharPoly t p lam := by
      rw [completing_the_square t p lam]
      have hsum : (2 * lam - t) * (2 * lam - t) - frobDisc t p =
          ((2 * lam - t) * (2 * lam - t) - u * u) + (u * u - frobDisc t p) := by omega
      rw [hsum]
      exact Int.dvd_add hsq hu
    have h4n : ell ∣ 4 * (frobCharPoly t p lam).natAbs := by
      have := Int.ofNat_dvd_left.mp h4
      simpa [Int.natAbs_mul] using this
    exact Int.ofNat_dvd_left.mpr (coprime_dvd_of_dvd_mul 4 ell _ hcop4 h4n)
  constructor
  · exact helper s hqr
  · have hneg : (ell : Int) ∣ ((-s) * (-s) - frobDisc t p) := by
      simpa [Int.neg_mul_neg] using hqr
    have := helper (-s) hneg
    have hts : t + -s = t - s := by omega
    simpa [hts] using this

/-- **Main Theorem 6 (Exact Bidirectional Elkies–Atkin Discriminant Criterion):**
    For any odd modulus `ell`, `lam^2 - t*lam + p == 0 (mod ell)` has a solution iff
    `t^2 - 4p` is a quadratic residue modulo `ell`. -/
theorem elkies_iff_disc_qr (ell : Nat) (hodd : ell % 2 = 1) (t p : Int) :
    (∃ lam : Int, (ell : Int) ∣ frobCharPoly t p lam) ↔
    (∃ s : Int, (ell : Int) ∣ (s * s - frobDisc t p)) := by
  constructor
  · rintro ⟨lam, hlam⟩
    exact elkies_root_implies_disc_qr ell t p lam hlam
  · rintro ⟨s, hs⟩
    exact ⟨((ell / 2 + 1 : Nat) : Int) * (t + s),
      (elkies_disc_qr_implies_roots ell hodd t p s hs).1⟩

theorem elkies_eigenvalues_sum_trace (ell : Nat) (hodd : ell % 2 = 1) (t s : Int) :
    let inv2 : Int := ((ell / 2 + 1 : Nat) : Int)
    (ell : Int) ∣ (inv2 * (t + s) + inv2 * (t - s) - t) := by
  intro inv2
  have h2 := odd_two_inv_spec ell hodd
  have heq : inv2 * (t + s) + inv2 * (t - s) - t = (2 * inv2 - 1) * t := by
    rw [Int.mul_add, Int.mul_sub, Int.sub_mul, Int.one_mul]
    have : 2 * inv2 * t = inv2 * t + inv2 * t := by
      have h2i : 2 * inv2 = inv2 + inv2 := by omega
      rw [h2i, Int.add_mul]
    omega
  rw [heq]
  exact Int.dvd_mul_of_dvd_left h2

theorem elkies_eigenvalues_prod_p (ell : Nat) (hodd : ell % 2 = 1) (t p s : Int)
    (hqr : (ell : Int) ∣ (s * s - frobDisc t p)) :
    let inv2 : Int := ((ell / 2 + 1 : Nat) : Int)
    (ell : Int) ∣ (inv2 * (t + s) * (inv2 * (t - s)) - p) := by
  intro inv2
  have h2 := odd_two_inv_spec ell hodd
  have hcop4 : Nat.gcd 4 ell = 1 := by
    have h2c := odd_coprime_two ell hodd
    exact coprime_mul_of_coprime 2 2 ell h2c h2c
  have h4i : (ell : Int) ∣ (4 * (inv2 * inv2) - 1) := by
    have heq : 4 * (inv2 * inv2) - 1 = (2 * inv2 - 1) * (2 * inv2 + 1) := by
      rw [← int_two_mul_sq inv2]
      simpa using int_diff_sq (2 * inv2) 1
    rw [heq]
    exact Int.dvd_mul_of_dvd_left h2
  have hts : (t + s) * (t - s) = t * t - s * s := by
    rw [Int.mul_comm (t + s) (t - s)]
    exact (int_diff_sq t s).symm
  have h4p : (ell : Int) ∣ ((t * t - s * s) - 4 * p) := by
    have heq : (t * t - s * s) - 4 * p = -(s * s - frobDisc t p) := by
      unfold frobDisc; omega
    rw [heq]
    exact Int.dvd_neg.mpr hqr
  have hprod : 4 * (inv2 * (t + s) * (inv2 * (t - s)) - p) =
      (4 * (inv2 * inv2) - 1) * (t * t - s * s) + ((t * t - s * s) - 4 * p) := by
    have hmul : inv2 * (t + s) * (inv2 * (t - s)) = (inv2 * inv2) * ((t + s) * (t - s)) := by
      rw [Int.mul_assoc, ← Int.mul_assoc (t + s) inv2 (t - s),
          Int.mul_comm (t + s) inv2, Int.mul_assoc inv2 (t + s) (t - s), ← Int.mul_assoc]
    rw [hmul, hts, Int.mul_sub, Int.sub_mul, Int.one_mul, ← Int.mul_assoc 4 (inv2 * inv2)]
    omega
  have h4d : (ell : Int) ∣ 4 * (inv2 * (t + s) * (inv2 * (t - s)) - p) := by
    rw [hprod]
    exact Int.dvd_add (Int.dvd_mul_of_dvd_left h4i) h4p
  have h4n : ell ∣ 4 * (inv2 * (t + s) * (inv2 * (t - s)) - p).natAbs := by
    have := Int.ofNat_dvd_left.mp h4d
    simpa [Int.natAbs_mul] using this
  exact Int.ofNat_dvd_left.mpr (coprime_dvd_of_dvd_mul 4 ell _ hcop4 h4n)

theorem elkies_eigenvalues_distinct (ell : Nat) (hodd : ell % 2 = 1) (t s : Int)
    (hs : ¬ ((ell : Int) ∣ s)) :
    let inv2 : Int := ((ell / 2 + 1 : Nat) : Int)
    ¬ ((ell : Int) ∣ (inv2 * (t + s) - inv2 * (t - s))) := by
  intro inv2 hdiff
  have h2 := odd_two_inv_spec ell hodd
  have heq : inv2 * (t + s) - inv2 * (t - s) = (2 * inv2 - 1) * s + s := by
    rw [Int.mul_add, Int.mul_sub, Int.sub_mul, Int.one_mul]
    have : 2 * inv2 * s = inv2 * s + inv2 * s := by
      have h2i : 2 * inv2 = inv2 + inv2 := by omega
      rw [h2i, Int.add_mul]
    omega
  rw [heq] at hdiff
  have hleft : (ell : Int) ∣ (2 * inv2 - 1) * s := Int.dvd_mul_of_dvd_left h2
  have hsub : (ell : Int) ∣ (((2 * inv2 - 1) * s + s) - (2 * inv2 - 1) * s) :=
    Int.dvd_sub hdiff hleft
  have hs' : ((2 * inv2 - 1) * s + s) - (2 * inv2 - 1) * s = s := by omega
  rw [hs'] at hsub
  exact hs hsub

theorem elkies_ramified_double_root (ell : Nat) (hodd : ell % 2 = 1) (t p : Int)
    (hdisc0 : (ell : Int) ∣ frobDisc t p) :
    (ell : Int) ∣ frobCharPoly t p (((ell / 2 + 1 : Nat) : Int) * t) := by
  have h0 : (ell : Int) ∣ (0 * 0 - frobDisc t p) := by
    simpa using Int.dvd_neg.mpr hdisc0
  have h1 := (elkies_disc_qr_implies_roots ell hodd t p 0 h0).1
  simpa [Int.add_zero] using h1

theorem elkies_vieta_trace_from_roots (ell : Nat) (t p lam1 lam2 : Int)
    (h1 : (ell : Int) ∣ frobCharPoly t p lam1)
    (h2 : (ell : Int) ∣ frobCharPoly t p lam2) :
    (ell : Int) ∣ ((lam1 - lam2) * (lam1 + lam2 - t)) := by
  have hsub : (ell : Int) ∣ (frobCharPoly t p lam1 - frobCharPoly t p lam2) :=
    Int.dvd_sub h1 h2
  have hid : frobCharPoly t p lam1 - frobCharPoly t p lam2 =
      (lam1 - lam2) * (lam1 + lam2 - t) := by
    unfold frobCharPoly
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_add, Int.mul_add, Int.mul_comm lam2 lam1,
        Int.mul_comm lam1 t, Int.mul_comm lam2 t]
    omega
  rwa [hid] at hsub

theorem elkies_trace_determined_by_eigenvalue (ell : Nat) (t p lam : Int)
    (hroot : (ell : Int) ∣ frobCharPoly t p lam) :
    (ell : Int) ∣ (lam * lam + p - t * lam) := by
  have : lam * lam + p - t * lam = frobCharPoly t p lam := by unfold frobCharPoly; omega
  rwa [this]

theorem elkies_eigenfactor_degree (ell : Nat) (hodd : ell % 2 = 1) :
    2 * ((ell - 1) / 2) = ell - 1 := by
  omega

theorem divpoly_degree_odd_prime (ell : Nat) (hodd : ell % 2 = 1) :
    2 * ((ell * ell - 1) / 2) = ell * ell - 1 := by
  have hsq : (ell * ell) % 2 = 1 := by
    rw [Nat.mul_mod, hodd]
  omega

theorem divpoly_contains_two_elkies_factors (ell : Nat) (hgt : 3 ≤ ell) (hodd : ell % 2 = 1) :
    2 * ((ell - 1) / 2) ≤ (ell * ell - 1) / 2 := by
  have h1 : 2 * ell ≤ ell * ell := by
    calc 2 * ell ≤ 3 * ell := Nat.mul_le_mul_right ell (by omega)
      _ ≤ ell * ell := Nat.mul_le_mul_right ell hgt
  omega

-- ===========================================================================
-- SECTION 6: Hasse Bound & Schoof CRT Trace Reconstruction Theorem
-- ===========================================================================

def listProd : List Nat → Nat
  | [] => 1
  | m :: ms => m * listProd ms

def PairwiseCoprime : List Nat → Prop
  | [] => True
  | m :: ms => (∀ x ∈ ms, Nat.gcd m x = 1) ∧ PairwiseCoprime ms

theorem coprime_listProd (m : Nat) :
    ∀ ms : List Nat, (∀ x ∈ ms, Nat.gcd m x = 1) → Nat.gcd m (listProd ms) = 1
  | [], _ => Nat.gcd_one_right m
  | x :: xs, hall => by
    have hx : Nat.gcd m x = 1 := hall x (List.mem_cons_self ..)
    have hxs : Nat.gcd m (listProd xs) = 1 :=
      coprime_listProd m xs (fun y hy => hall y (List.mem_cons_of_mem x hy))
    rw [listProd, Nat.gcd_comm]
    exact coprime_mul_of_coprime x (listProd xs) m (coprime_symm m x hx) (coprime_symm m _ hxs)

theorem crt_list_dvd (z : Int) :
    ∀ ms : List Nat, PairwiseCoprime ms →
      (∀ m ∈ ms, (m : Int) ∣ z) → (listProd ms : Int) ∣ z
  | [], _, _ => by simp [listProd]
  | m :: ms, ⟨hcop_head, hcop_tail⟩, hall => by
    have hm : (m : Int) ∣ z := hall m (List.mem_cons_self ..)
    have hms : (listProd ms : Int) ∣ z :=
      crt_list_dvd z ms hcop_tail (fun y hy => hall y (List.mem_cons_of_mem m hy))
    have hcop : Nat.gcd m (listProd ms) = 1 := coprime_listProd m ms hcop_head
    rw [listProd]
    exact int_coprime_dvd_mul m (listProd ms) z hcop hm hms

theorem crt_list_unique (t1 t2 : Int) (ms : List Nat) (hpc : PairwiseCoprime ms)
    (hcong : ∀ m ∈ ms, (m : Int) ∣ (t1 - t2)) :
    (listProd ms : Int) ∣ (t1 - t2) :=
  crt_list_dvd (t1 - t2) ms hpc hcong

/-- **Main Theorem 7 (Schoof CRT Trace Uniqueness Theorem):**
    If two traces `t1, t2` satisfy the Hasse bound `-B <= t1, t2 <= B` and agree modulo
    `M > 2 * B` (i.e., `M > 4 * sqrt(p)`), then `t1 = t2` identically! -/
theorem bounded_trace_unique_of_dvd (t1 t2 B M : Int)
    (h1lo : -B ≤ t1) (h1hi : t1 ≤ B)
    (h2lo : -B ≤ t2) (h2hi : t2 ≤ B)
    (hM : 2 * B < M)
    (hdvd : M ∣ (t1 - t2)) : t1 = t2 := by
  rcases hdvd with ⟨k, hk⟩
  have hk0 : k = 0 := by
    by_cases hp : 1 ≤ k
    · have : M * 1 ≤ M * k := Int.mul_le_mul_of_nonneg_left hp (by omega)
      omega
    · by_cases hn : k ≤ -1
      · have : M * k ≤ M * (-1) := Int.mul_le_mul_of_nonneg_left hn (by omega)
        omega
      · omega
  subst hk0
  omega

theorem schoof_crt_trace_unique (t1 t2 B : Int) (ms : List Nat)
    (hpc : PairwiseCoprime ms)
    (h1lo : -B ≤ t1) (h1hi : t1 ≤ B)
    (h2lo : -B ≤ t2) (h2hi : t2 ≤ B)
    (hM : 2 * B < (listProd ms : Int))
    (hcong : ∀ m ∈ ms, (m : Int) ∣ (t1 - t2)) : t1 = t2 :=
  bounded_trace_unique_of_dvd t1 t2 B (listProd ms) h1lo h1hi h2lo h2hi hM
    (crt_list_unique t1 t2 ms hpc hcong)

theorem schoof_group_order_unique (p t1 t2 B : Int) (ms : List Nat)
    (hpc : PairwiseCoprime ms)
    (h1lo : -B ≤ t1) (h1hi : t1 ≤ B)
    (h2lo : -B ≤ t2) (h2hi : t2 ≤ B)
    (hM : 2 * B < (listProd ms : Int))
    (hcong : ∀ m ∈ ms, (m : Int) ∣ (t1 - t2)) :
    p + 1 - t1 = p + 1 - t2 := by
  rw [schoof_crt_trace_unique t1 t2 B ms hpc h1lo h1hi h2lo h2hi hM hcong]

def schoofPrimes : List Nat := [2, 3, 5, 7, 11, 13]

theorem schoofPrimes_prod : listProd schoofPrimes = 30030 := rfl

theorem schoofPrimes_pairwise_coprime : PairwiseCoprime schoofPrimes := by
  simp only [schoofPrimes, PairwiseCoprime, List.mem_cons, List.not_mem_nil, or_false]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, trivial⟩
  · intro x hx; rcases hx with rfl | rfl | rfl | rfl | rfl <;> decide
  · intro x hx; rcases hx with rfl | rfl | rfl | rfl <;> decide
  · intro x hx; rcases hx with rfl | rfl | rfl <;> decide
  · intro x hx; rcases hx with rfl | rfl <;> decide
  · intro x hx; rcases hx with rfl; decide
  · intro x hx; cases hx

theorem schoofPrimes_covers_20bit_hasse : 4 * 1024 < listProd schoofPrimes := by
  rw [schoofPrimes_prod]; decide

theorem schoofPrimes_covers_25bit_hasse : 4 * 5793 < listProd schoofPrimes := by
  rw [schoofPrimes_prod]; decide

theorem hasse_bound_25bit_sq : 2 ^ 25 < 5793 * 5793 := by decide

theorem schoofPrimes_unique_for_25bit (t1 t2 : Int)
    (h1lo : -11586 ≤ t1) (h1hi : t1 ≤ 11586)
    (h2lo : -11586 ≤ t2) (h2hi : t2 ≤ 11586)
    (hcong : ∀ m ∈ schoofPrimes, (m : Int) ∣ (t1 - t2)) : t1 = t2 :=
  schoof_crt_trace_unique t1 t2 11586 schoofPrimes schoofPrimes_pairwise_coprime
    h1lo h1hi h2lo h2hi (by rw [schoofPrimes_prod]; omega) hcong

-- ===========================================================================
-- SECTION 7: The Combined Schoof–Elkies Torsion Asymmetry Synthesis
-- ===========================================================================

theorem trace_mod_ell_from_order (p N t : Int) (hord : N = p + 1 - t) :
    t = p + 1 - N := by omega

theorem order_mod_ell_from_trace (p N t : Int) (ell : Nat) (hord : N = p + 1 - t) :
    (ell : Int) ∣ (N - (p + 1 - t)) := by
  rw [hord]; simp

theorem prime_order_coprime_schoof_primes (N : Nat)
    (h2 : Nat.gcd N 2 = 1) (h3 : Nat.gcd N 3 = 1) (h5 : Nat.gcd N 5 = 1)
    (h7 : Nat.gcd N 7 = 1) (h11 : Nat.gcd N 11 = 1) (h13 : Nat.gcd N 13 = 1) :
    Nat.gcd N (listProd schoofPrimes) = 1 := by
  apply coprime_listProd
  intro x hx
  simp only [schoofPrimes, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl | rfl | rfl | rfl | rfl <;> assumption

theorem composite_15015_divides_all_odd_primes :
    ∀ ell ∈ ([3, 5, 7, 11, 13] : List Nat), ell ∣ 15015 := by
  intro ell hell
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hell
  rcases hell with rfl | rfl | rfl | rfl | rfl <;> decide

theorem composite_15015_pohlig_hellman_all (N : Nat) (h15 : 15015 ∣ N) :
    ∀ ell ∈ ([3, 5, 7, 11, 13] : List Nat),
      ∃ f : AddGroupHomMod N ell, f.fn 1 % ell = 1 := by
  intro ell hell
  have hdvd : ell ∣ N := Nat.dvd_trans (composite_15015_divides_all_odd_primes ell hell) h15
  have hgt : 1 < ell := by
    simp only [List.mem_cons, List.not_mem_nil, or_false] at hell
    rcases hell with rfl | rfl | rfl | rfl | rfl <;> omega
  exact ⟨pohligHellmanHom N ell hdvd, pohligHellmanHom_nontrivial hgt hdvd⟩

/-- **Main Synthesis Theorem (Schoof–Elkies Prime-Order Torsion Asymmetry):**
    For any prime-order curve of order `N` coprime to every prime `ell in {2,3,5,7,11,13}`
    (and `N > 1`), the exact same prime set simultaneously satisfies:
    1. Schoof CRT uniquely determines `t_E` in `[-11586, 11586]` (all `p < 2^25`),
    2. For every `ell in schoofPrimes`, `Hom(Z/NZ, Z/ell Z) = 0`,
    3. For every `ell in schoofPrimes`, no `mod N`-invariant function computes `k mod ell`,
    4. For every `ell in schoofPrimes`, every `y < N` has a unique `ell`-division preimage. -/
theorem schoof_elkies_torsion_asymmetry_synthesis (N : Nat) (hN : 1 < N)
    (hcop_all : ∀ ell ∈ schoofPrimes, Nat.gcd N ell = 1) :
    (∀ t1 t2 : Int, -11586 ≤ t1 → t1 ≤ 11586 → -11586 ≤ t2 → t2 ≤ 11586 →
      (∀ m ∈ schoofPrimes, (m : Int) ∣ (t1 - t2)) → t1 = t2)
    ∧ (∀ ell ∈ schoofPrimes, ∀ f : AddGroupHomMod N ell, ∀ x, f.fn x % ell = 0)
    ∧ (∀ ell ∈ schoofPrimes, ¬ ∃ F : Nat → Nat,
        (∀ a b, a % N = b % N → F a = F b) ∧ (∀ k, F k = k % ell))
    ∧ (∀ ell ∈ schoofPrimes, ∀ y, y < N →
        ExistsUnique (fun x => x < N ∧ mulByEll N ell x = y)) := by
  have hell_gt : ∀ ell ∈ schoofPrimes, 1 < ell := by
    intro ell hell
    simp only [schoofPrimes, List.mem_cons, List.not_mem_nil, or_false] at hell
    rcases hell with rfl | rfl | rfl | rfl | rfl | rfl <;> omega
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro t1 t2 h1l h1h h2l h2h hcong
    exact schoofPrimes_unique_for_25bit t1 t2 h1l h1h h2l h2h hcong
  · intro ell hell f x
    exact hom_vanishing_coprime (by have := hell_gt ell hell; omega) (hcop_all ell hell) f x
  · intro ell hell
    exact no_group_function_computes_mod_ell N ell (hell_gt ell hell) (hcop_all ell hell)
  · intro ell hell y hy
    exact mulByEll_unique_preimage N ell y hN (coprime_symm N ell (hcop_all ell hell)) hy

-- ===========================================================================
-- SECTION 8: Additional Algebraic Invariants & Structural Corollaries
-- ===========================================================================

theorem coprime_order_div_inv_involutive (N ell : Nat) (hN : 1 < N)
    (hcop : Nat.gcd ell N = 1) :
    Nat.gcd (invMod ell N) N = 1 := by
  have h1 := mul_invMod_eq_one ell N hN hcop
  have hdiv : Nat.gcd (invMod ell N) N ∣ (ell * invMod ell N) % N := by
    have hd1 : Nat.gcd (invMod ell N) N ∣ ell * invMod ell N :=
      Nat.dvd_mul_left_of_dvd (Nat.gcd_dvd_left _ _) ell
    have hd2 : Nat.gcd (invMod ell N) N ∣ N := Nat.gcd_dvd_right _ _
    have hrem := (Nat.div_add_mod (ell * invMod ell N) N).symm
    have hdq : Nat.gcd (invMod ell N) N ∣ N * ((ell * invMod ell N) / N) :=
      Nat.dvd_mul_right_of_dvd hd2 _
    exact (Nat.dvd_add_right hdq).mp (hrem ▸ hd1)
  rw [h1] at hdiv
  exact Nat.eq_one_of_dvd_one hdiv

theorem hom_kernel_is_full_group_coprime {N ell : Nat} (hell : 0 < ell)
    (hcop : Nat.gcd N ell = 1) (f : AddGroupHomMod N ell) :
    ∀ x, x < N → f.fn x % ell = 0 :=
  fun x _ => hom_vanishing_coprime hell hcop f x

theorem hom_preserves_scalar_zero {N M : Nat} (f : AddGroupHomMod N M) (hM : 0 < M) :
    f.fn N % M = 0 := by
  rw [← f.map_mod N, Nat.mod_self]
  exact hom_map_zero f hM

theorem hom_composition_vanishes_coprime {N K ell : Nat} (hell : 0 < ell)
    (hcop : Nat.gcd N ell = 1) (f : AddGroupHomMod N K) (g : AddGroupHomMod K ell) :
    ∀ x, g.fn (f.fn x) % ell = 0 := by
  let fg : AddGroupHomMod N ell := {
    fn := fun x => g.fn (f.fn x)
    map_mod := fun a => by
      rw [← g.map_mod (f.fn (a % N)), f.map_mod, g.map_mod]
    map_add := fun a b => by
      rw [← g.map_mod (f.fn ((a + b) % N)), f.map_add, g.map_add]
  }
  exact fun x => hom_vanishing_coprime hell hcop fg x

theorem shift_preserves_mod_N_all (k m N : Nat) :
    (k + m * N) % N = k % N := k_plus_mN_same_group_elem k m N

theorem residue_orbit_hits_all_classes (k N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ∀ r, r < ell → ∃ k', k' % N = k % N ∧ k' % ell = r := by
  intro r hr
  rcases all_ell_residues_realized_by_same_point k N ell r hell hcop hr with ⟨m, _, hN, hE⟩
  exact ⟨k + m * N, hN, hE⟩

theorem residue_ambiguity_cardinality (k N ell : Nat) (hell : 1 < ell)
    (hcop : Nat.gcd N ell = 1) :
    ∃ k0 k1, k0 % N = k % N ∧ k1 % N = k % N ∧ k0 % ell ≠ k1 % ell := by
  rcases zero_residue_always_realized k N ell hell hcop with ⟨m0, _, h0N, h0E⟩
  rcases nonzero_residue_always_realized k N ell hell hcop with ⟨m1, _, h1N, h1E⟩
  exact ⟨k + m0 * N, k + m1 * N, h0N, h1N, by omega⟩

theorem mulByEll_preserves_zero (N ell : Nat) : mulByEll N ell 0 = 0 := by
  simp [mulByEll]

theorem mulByEll_nonzero_of_nonzero_coprime (N ell x : Nat) (hN : 0 < N)
    (hcop : Nat.gcd ell N = 1) (hx : x < N) (hnz : x ≠ 0) :
    mulByEll N ell x ≠ 0 := by
  intro h0
  exact hnz (mulByEll_kernel_trivial_coprime N ell x hN hcop hx h0)

theorem mulByEll_distributes_add (N ell a b : Nat) :
    mulByEll N ell ((a + b) % N) = (mulByEll N ell a + mulByEll N ell b) % N := by
  unfold mulByEll
  calc
    (ell * ((a + b) % N)) % N = (ell * (a + b)) % N := mul_mod_right_red ell _ N
    _ = (ell * a + ell * b) % N := by rw [Nat.mul_add]
    _ = ((ell * a) % N + (ell * b) % N) % N := Nat.add_mod _ _ _

theorem mulByEll_iter_compose (N ell1 ell2 x : Nat) :
    mulByEll N ell1 (mulByEll N ell2 x) = mulByEll N (ell1 * ell2) x := by
  unfold mulByEll
  rw [mul_mod_right_red, Nat.mul_assoc]

theorem mulByEll_comm (N ell1 ell2 x : Nat) :
    mulByEll N ell1 (mulByEll N ell2 x) = mulByEll N ell2 (mulByEll N ell1 x) := by
  rw [mulByEll_iter_compose, mulByEll_iter_compose, Nat.mul_comm ell1 ell2]

theorem frobCharPoly_scale_shift (t p lam : Int) :
    frobCharPoly (-t) p (-lam) = frobCharPoly t p lam := by
  unfold frobCharPoly
  rw [Int.neg_mul_neg, Int.neg_mul_neg]

theorem frobDisc_twist_invariant (t p : Int) :
    frobDisc (-t) p = frobDisc t p := by
  unfold frobDisc
  rw [Int.neg_mul_neg]

theorem elkies_splitting_twist_invariant (ell : Nat) (hodd : ell % 2 = 1) (t p : Int) :
    (∃ lam : Int, (ell : Int) ∣ frobCharPoly t p lam) ↔
    (∃ lam : Int, (ell : Int) ∣ frobCharPoly (-t) p lam) := by
  rw [elkies_iff_disc_qr ell hodd t p, elkies_iff_disc_qr ell hodd (-t) p,
      frobDisc_twist_invariant]

theorem hasse_interval_width_eq_two_B (B : Int) :
    B - (-B) = 2 * B := by omega

theorem crt_two_moduli_unique (t1 t2 B : Int) (m1 m2 : Nat)
    (hcop : Nat.gcd m1 m2 = 1)
    (h1l : -B ≤ t1) (h1h : t1 ≤ B) (h2l : -B ≤ t2) (h2h : t2 ≤ B)
    (hM : 2 * B < ((m1 * m2 : Nat) : Int))
    (hm1 : (m1 : Int) ∣ (t1 - t2)) (hm2 : (m2 : Int) ∣ (t1 - t2)) :
    t1 = t2 :=
  bounded_trace_unique_of_dvd t1 t2 B ((m1 * m2 : Nat) : Int) h1l h1h h2l h2h hM
    (int_coprime_dvd_mul m1 m2 (t1 - t2) hcop hm1 hm2)

theorem schoof_crt_order_positive (p t : Int) (ht : t ≤ p) : 1 ≤ p + 1 - t := by omega

theorem prime_coprime_of_ne (N ell : Nat) (hprime : IsPrime ell) (hN : IsPrime N)
    (hne : N ≠ ell) : Nat.gcd N ell = 1 := by
  have hd : Nat.gcd N ell ∣ N := Nat.gcd_dvd_left N ell
  have he : Nat.gcd N ell ∣ ell := Nat.gcd_dvd_right N ell
  rcases hN.2 _ hd with h1 | hself
  · exact h1
  · rw [hself] at he
    rcases hprime.2 _ he with hN1 | hNeq
    · have := hN.1; omega
    · exact absurd hNeq hne

def noDivisorIn (n : Nat) : Nat → Bool
  | 0 => true
  | 1 => true
  | d + 1 => (n % (d + 1) != 0) && noDivisorIn n d

theorem noDivisorIn_spec (n k : Nat) (h : noDivisorIn n k = true) :
    ∀ d, 1 < d → d ≤ k → ¬ (d ∣ n) := by
  induction k with
  | zero => intro d h1 h2; omega
  | succ k ih =>
    cases k with
    | zero => intro d h1 h2; omega
    | succ k' =>
      simp only [noDivisorIn, Bool.and_eq_true, bne_iff_ne, ne_eq] at h
      intro d h1 h2 hdvd
      by_cases heq : d = k' + 2
      · subst heq
        exact h.1 (Nat.mod_eq_zero_of_dvd hdvd)
      · exact ih h.2 d h1 (by omega) hdvd

theorem isPrime_of_noDivisorIn (n : Nat) (h1 : 1 < n) (h : noDivisorIn n (n - 1) = true) :
    IsPrime n := by
  refine ⟨h1, fun d hd => ?_⟩
  have hle : d ≤ n := Nat.le_of_dvd (by omega) hd
  have hne0 : d ≠ 0 := by rintro rfl; rcases hd with ⟨k, hk⟩; simp at hk; omega
  by_cases hd1 : d = 1
  · left; exact hd1
  · by_cases hdn : d = n
    · right; exact hdn
    · exfalso; exact noDivisorIn_spec n (n - 1) h d (by omega) (by omega) hd

theorem isPrime_2 : IsPrime 2 := isPrime_of_noDivisorIn 2 (by omega) (by decide)
theorem isPrime_3 : IsPrime 3 := isPrime_of_noDivisorIn 3 (by omega) (by decide)
theorem isPrime_5 : IsPrime 5 := isPrime_of_noDivisorIn 5 (by omega) (by decide)
theorem isPrime_7 : IsPrime 7 := isPrime_of_noDivisorIn 7 (by omega) (by decide)
theorem isPrime_11 : IsPrime 11 := isPrime_of_noDivisorIn 11 (by omega) (by decide)
theorem isPrime_13 : IsPrime 13 := isPrime_of_noDivisorIn 13 (by omega) (by decide)

theorem prime_order_gt_13_coprime_schoof (N : Nat) (hN : IsPrime N) (hgt : 13 < N) :
    ∀ ell ∈ schoofPrimes, Nat.gcd N ell = 1 := by
  intro ell hell
  simp only [schoofPrimes, List.mem_cons, List.not_mem_nil, or_false] at hell
  rcases hell with rfl | rfl | rfl | rfl | rfl | rfl
  · exact prime_coprime_of_ne N 2 isPrime_2 hN (by omega)
  · exact prime_coprime_of_ne N 3 isPrime_3 hN (by omega)
  · exact prime_coprime_of_ne N 5 isPrime_5 hN (by omega)
  · exact prime_coprime_of_ne N 7 isPrime_7 hN (by omega)
  · exact prime_coprime_of_ne N 11 isPrime_11 hN (by omega)
  · exact prime_coprime_of_ne N 13 isPrime_13 hN (by omega)

theorem composite_vs_prime_detector_separation (Nc Np ell : Nat)
    (hell : 1 < ell) (hNp : 1 < Np)
    (hdvd : ell ∣ Nc) (hcop : Nat.gcd ell Np = 1)
    (h1c : 1 < Nc) :
    ¬ ExistsPreimage Nc ell 1 ∧ ExistsPreimage Np ell 1 := by
  constructor
  · exact composite_no_preimage_when_nonzero_mod_ell Nc ell 1 (by omega) hdvd h1c
      (by rw [Nat.mod_eq_of_lt hell]; omega)
  · exact mulByEll_surjective Np ell 1 hNp hcop hNp

#print axioms hom_vanishing_coprime
#print axioms k_plus_N_residue_non_invariance
#print axioms all_ell_residues_realized_by_same_point
#print axioms no_group_function_computes_mod_ell
#print axioms mulByEll_unique_preimage
#print axioms elkies_iff_disc_qr
#print axioms schoof_crt_trace_unique
#print axioms schoof_elkies_torsion_asymmetry_synthesis

end SchoofElkiesTorsionAsymmetry
