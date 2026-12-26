/-
  MonskyWashnitzerColemanHecke.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  MONSKY-WASHNITZER-COLEMAN-HECKE-20261225:

  Section 1 (12 theorems): Coleman p-Adic Torsion-Annihilation & Split-Lift Noise Separation
    - Coprime prime-power arithmetic (`Nat.Coprime N (p^r)`), cancellation, and annihilation of
      every additive homomorphism `I : ZMod N -> ZMod (p^r)` (`I x = 0` for all `x`).
    - Split-lift perturbation separation: on `ZMod N x ZMod (p^r)` (`S_tilde = S_hat + D`),
      `I(x, d) = I_fg(d)` depends solely on the formal-group lift noise `d` and is invariant
      under changing the hidden discrete logarithm `x`.
    - Positive-control contrasts: non-torsion `Int -> ZMod (p^r)` scalar recovery, anomalous
      `N = p` injectivity (Smart-Satoh-Araki-Semaev), and Monsky-Washnitzer Frobenius
      eigenspace annihilation `(1 - alpha) * v = 0 -> v = 0` when `Nat.Coprime (1 - alpha) p`.

  Section 2 (10 theorems): Monsky-Washnitzer 2x2 Cayley-Hamilton & Unit-Root Factorization
    - Exact 2x2 matrix algebra over `Int` and `ZMod M`: associativity, trace commutativity,
      determinant multiplicativity, and exact Cayley-Hamilton `M^2 - (tr M) * M + (det M) * I = 0`.
    - Characteristic polynomial factorization `(X - alpha)(X - beta) = X^2 - t_E X + p`,
      unit-root uniqueness `alpha ≡ t_E (mod p)`, and exact anomalous unit roots
      `1 - p (mod p^2)` and `1 - p - p^2 (mod p^3)`.

  Section 3 (10 theorems): Modular Curve X_0(ell) Symmetry & Hecke Correspondence T_ell Linearity
    - Dual-isogeny composition `hat_phi(phi([x]P)) = [ell * x mod N] P` and finite sums of
      endomorphisms `sum_{i=1}^k [d_i] = [(sum d_i) mod N]`.
    - Exact Hecke trace formula `T_ell([x]P) = [((ell + 1) * ell) * x mod N] P` (`T_2 = [6]`,
      `T_3 = [12]`, `T_5 = [30]`), preservation of linearity (no nonlinear `[x^2]P` generation),
      coprime bijectivity (zero factor-base compression), and walk-overhead lower bound.
    - Exact classical modular polynomial symmetry `Phi_2(X, Y) = Phi_2(Y, X)` and
      `Phi_3(X, Y) = Phi_3(Y, X)`, plus exact CM root verifications (`j = 0, 1728, 54000, -12288000`).
-/

namespace MonskyWashnitzerColemanHecke

/-! ## Section 1: Coleman Torsion-Annihilation & Lift-Noise Separation -/

/-- Canonical finite cyclic module `Z / M Z` represented as `Fin M`. -/
abbrev ZMod (M : Nat) := Fin M

def zmodZero (M : Nat) (hM : 1 ≤ M) : ZMod M :=
  ⟨0, hM⟩

def zmodAdd {M : Nat} (a b : ZMod M) : ZMod M :=
  ⟨(a.val + b.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def zmodMulNat {M : Nat} (c : Nat) (a : ZMod M) : ZMod M :=
  ⟨(c * a.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

/-- Additive homomorphism between finite cyclic groups `ZMod N -> ZMod M`. -/
structure ZModAddHom (N M : Nat) (hN : 1 ≤ N) (hM : 1 ≤ M) where
  fn : ZMod N → ZMod M
  map_zero : fn (zmodZero N hN) = zmodZero M hM
  map_add : ∀ x y : ZMod N, fn (zmodAdd x y) = zmodAdd (fn x) (fn y)

/-- Theorem 1: If `Nat.Coprime N p`, then `Nat.Coprime N (p ^ r)` for every exponent `r`. -/
theorem coprime_pow_right {N p : Nat} (h : Nat.Coprime N p) :
    ∀ r : Nat, Nat.Coprime N (p ^ r)
  | 0 => by simp [Nat.Coprime]
  | r + 1 => by
    rw [Nat.pow_succ]
    exact Nat.Coprime.mul_right (coprime_pow_right h r) h

/-- Theorem 2: Equal remainders modulo `M` imply `M` divides the non-negative difference `a - b`. -/
theorem dvd_sub_of_mod_eq {a b M : Nat} (hba : b ≤ a) (hmod : a % M = b % M) :
    M ∣ (a - b) := by
  have ha : M * (a / M) + a % M = a := Nat.div_add_mod a M
  have hb : M * (b / M) + b % M = b := Nat.div_add_mod b M
  refine ⟨a / M - b / M, ?_⟩
  rw [Nat.mul_sub_left_distrib]
  omega

/-- Theorem 3: Cancellation of multiplication by `N` modulo `M` whenever `Nat.Coprime N M`. -/
theorem mul_mod_cancel_of_coprime {N M a b : Nat}
    (hcop : Nat.Coprime N M) (hmod : (N * a) % M = (N * b) % M) :
    a % M = b % M := by
  by_cases hle : b ≤ a
  · have hmul_le : N * b ≤ N * a := Nat.mul_le_mul_left N hle
    have hdvd : M ∣ (N * a - N * b) := dvd_sub_of_mod_eq hmul_le hmod
    rw [← Nat.mul_sub_left_distrib] at hdvd
    have hdvd_sub : M ∣ (a - b) := hcop.symm.dvd_of_dvd_mul_left hdvd
    rcases hdvd_sub with ⟨q, hq⟩
    have ha_eq : a = b + M * q := by omega
    rw [ha_eq, Nat.add_mul_mod_self_left]
  · have hlt : a ≤ b := by omega
    have hmul_le : N * a ≤ N * b := Nat.mul_le_mul_left N hlt
    have hdvd : M ∣ (N * b - N * a) := dvd_sub_of_mod_eq hmul_le hmod.symm
    rw [← Nat.mul_sub_left_distrib] at hdvd
    have hdvd_sub : M ∣ (b - a) := hcop.symm.dvd_of_dvd_mul_left hdvd
    rcases hdvd_sub with ⟨q, hq⟩
    have hb_eq : b = a + M * q := by omega
    rw [hb_eq, Nat.add_mul_mod_self_left]

/-- Theorem 4: On `ZMod M` with `Nat.Coprime N M`, `(N * a.val) % M = 0 ↔ a.val = 0`. -/
theorem zmod_mulN_eq_zero_iff {N M : Nat} (hcop : Nat.Coprime N M) (a : ZMod M) :
    (N * a.val) % M = 0 ↔ a.val = 0 := by
  constructor
  · intro hz
    have h0 : (N * a.val) % M = (N * 0) % M := by simpa using hz
    have hc : a.val % M = 0 % M := mul_mod_cancel_of_coprime hcop h0
    rw [Nat.mod_eq_of_lt a.isLt] at hc
    simpa using hc
  · intro ha0
    simp [ha0]

/-- Theorem 5: Every additive map `I : ZMod N -> ZMod M` commutes with natural scalar multiplication. -/
theorem add_hom_smul {N M : Nat} {hN : 1 ≤ N} {hM : 1 ≤ M}
    (I : ZModAddHom N M hN hM) (x : ZMod N) :
    ∀ k : Nat, I.fn (zmodMulNat k x) = zmodMulNat k (I.fn x)
  | 0 => by
    have h0 : zmodMulNat 0 x = zmodZero N hN := by
      apply Fin.ext
      simp [zmodMulNat, zmodZero]
    have h1 : zmodMulNat 0 (I.fn x) = zmodZero M hM := by
      apply Fin.ext
      simp [zmodMulNat, zmodZero]
    rw [h0, h1, I.map_zero]
  | k + 1 => by
    have hstepN : zmodMulNat (k + 1) x = zmodAdd (zmodMulNat k x) x := by
      apply Fin.ext
      simp [zmodMulNat, zmodAdd, Nat.add_mul, Nat.add_mod]
    have hstepM : zmodMulNat (k + 1) (I.fn x) = zmodAdd (zmodMulNat k (I.fn x)) (I.fn x) := by
      apply Fin.ext
      simp [zmodMulNat, zmodAdd, Nat.add_mul, Nat.add_mod]
    rw [hstepN, I.map_add, add_hom_smul I x k, ← hstepM]

/-- Theorem 6: Every additive map `I : ZMod N -> ZMod M` satisfies `N * I(x) = 0` in `ZMod M`. -/
theorem add_hom_annihilated_by_N {N M : Nat} {hN : 1 ≤ N} {hM : 1 ≤ M}
    (I : ZModAddHom N M hN hM) (x : ZMod N) :
    zmodMulNat N (I.fn x) = zmodZero M hM := by
  have hNx : zmodMulNat N x = zmodZero N hN := by
    apply Fin.ext
    simp [zmodMulNat, zmodZero]
  rw [← add_hom_smul I x N, hNx, I.map_zero]

/-- Theorem 7 (Coleman Torsion-Annihilation Theorem):
    Every additive map `I : ZMod N -> ZMod (p ^ r)` vanishes identically (`I(x) = 0`)
    whenever `Nat.Coprime N p` and `1 ≤ p`. -/
theorem coleman_torsion_annihilation {N p r : Nat}
    (hN : 1 ≤ N) (hp : 1 ≤ p) (hcop : Nat.Coprime N p)
    (I : ZModAddHom N (p ^ r) hN (Nat.one_le_pow r p hp)) :
    ∀ x : ZMod N, I.fn x = zmodZero (p ^ r) (Nat.one_le_pow r p hp) := by
  intro x
  have hcop_pow : Nat.Coprime N (p ^ r) := coprime_pow_right hcop r
  have hann : zmodMulNat N (I.fn x) = zmodZero (p ^ r) (Nat.one_le_pow r p hp) :=
    add_hom_annihilated_by_N I x
  have hval : (N * (I.fn x).val) % (p ^ r) = 0 := congrArg Fin.val hann
  have hz : (I.fn x).val = 0 := (zmod_mulN_eq_zero_iff hcop_pow (I.fn x)).mp hval
  exact Fin.ext hz

/-- Theorem 8 (Coleman Split-Lift Formal-Group Noise Separation):
    For any split `p`-adic lift `S_tilde = (x, d)` in `(ZMod N) × (ZMod (p ^ r))` where `x` is the
    canonical `N`-torsion component and `d` is the arbitrary formal-group perturbation `D = S_tilde - S_hat`,
    any additive Coleman integral `I(x, d) = I_tor(x) + I_fg(d)` equals `I_fg(d)` identically. -/
theorem coleman_lift_noise_separation {N p r : Nat}
    (hN : 1 ≤ N) (hp : 1 ≤ p) (hcop : Nat.Coprime N p)
    (I_tor : ZModAddHom N (p ^ r) hN (Nat.one_le_pow r p hp))
    (I_fg : ZMod (p ^ r) → ZMod (p ^ r))
    (x : ZMod N) (d : ZMod (p ^ r)) :
    zmodAdd (I_tor.fn x) (I_fg d) = I_fg d := by
  rw [coleman_torsion_annihilation hN hp hcop I_tor x]
  apply Fin.ext
  simp [zmodAdd, zmodZero, Nat.mod_eq_of_lt (I_fg d).isLt]

/-- Theorem 9 (Hidden-Scalar Invariance of Non-Canonical Coleman Integrals):
    Changing the hidden discrete logarithm `x1 -> x2` while holding the formal-group lift noise `d`
    fixed leaves `I(x, d)` strictly unchanged. -/
theorem coleman_lift_noise_scalar_invariance {N p r : Nat}
    (hN : 1 ≤ N) (hp : 1 ≤ p) (hcop : Nat.Coprime N p)
    (I_tor : ZModAddHom N (p ^ r) hN (Nat.one_le_pow r p hp))
    (I_fg : ZMod (p ^ r) → ZMod (p ^ r))
    (x1 x2 : ZMod N) (d : ZMod (p ^ r)) :
    zmodAdd (I_tor.fn x1) (I_fg d) = zmodAdd (I_tor.fn x2) (I_fg d) := by
  rw [coleman_lift_noise_separation hN hp hcop I_tor I_fg x1 d,
      coleman_lift_noise_separation hN hp hcop I_tor I_fg x2 d]

/-- Theorem 10 (Non-Torsion `E(Q)` Positive Control):
    For an infinite-order rational point with unit Coleman integral slope `c` (`Nat.Coprime c p`),
    the linear map `k ↦ (k * c) % p` is additive and recovers `k mod p` injectively. -/
theorem coleman_non_torsion_recovery {p c k1 k2 : Nat}
    (hcop : Nat.Coprime c p)
    (heq : (k1 * c) % p = (k2 * c) % p) :
    k1 % p = k2 % p := by
  rw [Nat.mul_comm k1 c, Nat.mul_comm k2 c] at heq
  exact mul_mod_cancel_of_coprime hcop heq

/-- Theorem 11 (Anomalous `#E(F_p) = p` Positive Control / Smart-Satoh-Araki-Semaev):
    When `N = p`, multiplication by a unit slope `c` (`Nat.Coprime c p`) on `ZMod p`
    is injective, enabling exact 1-query scalar recovery. -/
theorem coleman_anomalous_recovery {p c : Nat} (hcop : Nat.Coprime c p)
    (x1 x2 : ZMod p) (heq : zmodMulNat c x1 = zmodMulNat c x2) :
    x1 = x2 := by
  have hval : (c * x1.val) % p = (c * x2.val) % p := congrArg Fin.val heq
  have hm : x1.val % p = x2.val % p := mul_mod_cancel_of_coprime hcop hval
  rw [Nat.mod_eq_of_lt x1.isLt, Nat.mod_eq_of_lt x2.isLt] at hm
  exact Fin.ext hm

/-- Theorem 12 (Cohomological Frobenius Eigenspace Annihilation):
    If `1 - alpha` is coprime to `p` (i.e., `t_E ≢ 1 (mod p)`, non-anomalous ordinary curve),
    then any `v : ZMod (p ^ r)` fixed by Frobenius (`((1 - alpha) * v) % p^r = 0`) must vanish. -/
theorem coleman_frobenius_eigenspace_annihilation {p r oneMinusAlpha : Nat}
    (hcop : Nat.Coprime oneMinusAlpha p) (v : ZMod (p ^ r))
    (hfix : (oneMinusAlpha * v.val) % (p ^ r) = 0) :
    v.val = 0 := by
  have hcop_pow : Nat.Coprime oneMinusAlpha (p ^ r) := coprime_pow_right hcop r
  exact (zmod_mulN_eq_zero_iff hcop_pow v).mp hfix

/-! ## Section 2: Monsky-Washnitzer 2×2 Cayley-Hamilton & Unit-Root Factorization -/

/-- Exact 2×2 matrix over `Int` representing the Monsky-Washnitzer Frobenius action on `H^1_{MW}`. -/
@[ext]
structure Mat2 where
  a : Int
  b : Int
  c : Int
  d : Int

def mat2Zero : Mat2 := ⟨0, 0, 0, 0⟩
def mat2Id : Mat2 := ⟨1, 0, 0, 1⟩

def mat2Add (A B : Mat2) : Mat2 :=
  ⟨A.a + B.a, A.b + B.b, A.c + B.c, A.d + B.d⟩

def mat2Sub (A B : Mat2) : Mat2 :=
  ⟨A.a - B.a, A.b - B.b, A.c - B.c, A.d - B.d⟩

def mat2Scale (s : Int) (A : Mat2) : Mat2 :=
  ⟨s * A.a, s * A.b, s * A.c, s * A.d⟩

def mat2Mul (A B : Mat2) : Mat2 :=
  ⟨A.a * B.a + A.b * B.c, A.a * B.b + A.b * B.d,
   A.c * B.a + A.d * B.c, A.c * B.b + A.d * B.d⟩

def mat2Tr (A : Mat2) : Int := A.a + A.d
def mat2Det (A : Mat2) : Int := A.a * A.d - A.b * A.c

def mat2Mod (A : Mat2) (m : Int) : Mat2 :=
  ⟨A.a % m, A.b % m, A.c % m, A.d % m⟩

/-- Theorem 13: Associativity of 2×2 matrix multiplication. -/
theorem mat2_mul_assoc (A B C : Mat2) :
    mat2Mul (mat2Mul A B) C = mat2Mul A (mat2Mul B C) := by
  rcases A with ⟨a1, b1, c1, d1⟩
  rcases B with ⟨a2, b2, c2, d2⟩
  rcases C with ⟨a3, b3, c3, d3⟩
  ext <;> simp [mat2Mul] <;> grind

/-- Theorem 14: Cyclic invariance of trace `tr(A * B) = tr(B * A)`. -/
theorem mat2_tr_mul_comm (A B : Mat2) :
    mat2Tr (mat2Mul A B) = mat2Tr (mat2Mul B A) := by
  rcases A with ⟨a1, b1, c1, d1⟩
  rcases B with ⟨a2, b2, c2, d2⟩
  simp [mat2Tr, mat2Mul]
  grind

/-- Theorem 15: Multiplicativity of determinant `det(A * B) = det(A) * det(B)`. -/
theorem mat2_det_mul (A B : Mat2) :
    mat2Det (mat2Mul A B) = mat2Det A * mat2Det B := by
  rcases A with ⟨a1, b1, c1, d1⟩
  rcases B with ⟨a2, b2, c2, d2⟩
  simp [mat2Det, mat2Mul]
  grind

/-- Theorem 16 (Monsky-Washnitzer 2×2 Cayley-Hamilton Theorem):
    Every 2×2 matrix `M` over `Int` satisfies `M^2 - (tr M) * M + (det M) * I = 0`. -/
theorem mat2_cayley_hamilton (M : Mat2) :
    mat2Add (mat2Sub (mat2Mul M M) (mat2Scale (mat2Tr M) M)) (mat2Scale (mat2Det M) mat2Id) =
      mat2Zero := by
  rcases M with ⟨a, b, c, d⟩
  ext <;> simp [mat2Add, mat2Sub, mat2Mul, mat2Scale, mat2Tr, mat2Det, mat2Id, mat2Zero] <;> grind

/-- Theorem 17 (Modular Cayley-Hamilton over `Z / m Z`):
    For every modulus `m` (in particular `p^2, p^3`), `M^2 - (tr M) * M + (det M) * I ≡ 0 (mod m)`. -/
theorem mat2_cayley_hamilton_mod (M : Mat2) (m : Int) :
    mat2Mod (mat2Add (mat2Sub (mat2Mul M M) (mat2Scale (mat2Tr M) M)) (mat2Scale (mat2Det M) mat2Id)) m =
      mat2Zero := by
  rw [mat2_cayley_hamilton M]
  ext <;> simp [mat2Mod, mat2Zero]

/-- Theorem 18 (Unit-Root Characteristic Polynomial Factorization):
    If `alpha + beta = t_E` and `alpha * beta = p`, then `(X - alpha)(X - beta) = X^2 - t_E * X + p`. -/
theorem mw_charpoly_factorization (alpha beta t_E p X : Int)
    (hsum : alpha + beta = t_E) (hprod : alpha * beta = p) :
    (X - alpha) * (X - beta) = X * X - t_E * X + p := by
  grind

/-- Theorem 19 (Eigenvalue Root Identity):
    If `alpha + beta = t_E` and `alpha * beta = p`, then `alpha^2 - t_E * alpha + p = 0`. -/
theorem mw_unit_root_satisfies_charpoly (alpha beta t_E p : Int)
    (hsum : alpha + beta = t_E) (hprod : alpha * beta = p) :
    alpha * alpha - t_E * alpha + p = 0 := by
  have h := mw_charpoly_factorization alpha beta t_E p alpha hsum hprod
  grind

/-- Theorem 20 (Unit-Root Congruence Modulo `p`):
    If `alpha^2 - t_E * alpha + p ≡ 0 (mod p)` and `Nat.Coprime alpha p`, then `alpha ≡ t_E (mod p)`. -/
theorem mw_unit_root_mod_p {alpha t_E p : Nat}
    (hcop : Nat.Coprime alpha p)
    (hroot : (alpha * alpha + p) % p = (t_E * alpha) % p) :
    alpha % p = t_E % p := by
  have h1 : (alpha * alpha) % p = (alpha * t_E) % p := by
    have hp0 : (alpha * alpha + p) % p = (alpha * alpha) % p := Nat.add_mod_right _ _
    rw [hp0] at hroot
    simpa [Nat.mul_comm] using hroot
  exact mul_mod_cancel_of_coprime hcop h1

/-- Theorem 21 (Anomalous Unit Root mod `p^2`):
    For an anomalous curve (`t_E = 1`), `alpha = 1 - p` satisfies `alpha^2 - alpha + p = p^2`,
    hence `alpha^2 - alpha + p ≡ 0 (mod p^2)`. -/
theorem mw_anomalous_unit_root_mod_p2 (p : Int) :
    ((1 - p) * (1 - p) - (1 - p) + p) % (p * p) = 0 := by
  have h : (1 - p) * (1 - p) - (1 - p) + p = p * p := by grind
  rw [h, Int.emod_self]

/-- Theorem 22 (Anomalous Unit Root mod `p^3`):
    For an anomalous curve (`t_E = 1`), `alpha = 1 - p - p^2` satisfies
    `alpha^2 - alpha + p = p^3 * (2 + p)`, hence `alpha^2 - alpha + p ≡ 0 (mod p^3)`. -/
theorem mw_anomalous_unit_root_mod_p3 (p : Int) :
    ((1 - p - p * p) * (1 - p - p * p) - (1 - p - p * p) + p) % (p * p * p) = 0 := by
  have h : (1 - p - p * p) * (1 - p - p * p) - (1 - p - p * p) + p = (p * p * p) * (2 + p) := by
    grind
  rw [h, Int.mul_emod_right]

/-! ## Section 3: Modular Curve `X_0(ell)` Symmetry & Hecke Correspondence `T_ell` Linearity -/

/-- Sum of `k` scalar endomorphisms `[d_i]` applied to `x : ZMod N`. -/
def sumEndomorphisms {N : Nat} (hN : 1 ≤ N) : List Nat → ZMod N → ZMod N
  | [], _ => zmodZero N hN
  | d :: ds, x => zmodAdd (zmodMulNat d x) (sumEndomorphisms hN ds x)

/-- Sum of a list of natural numbers. -/
def listSum : List Nat → Nat
  | [] => 0
  | d :: ds => d + listSum ds

/-- Theorem 23 (Dual-Isogeny Composition Linearity):
    On `E[N] ≅ ZMod N`, composing `hat_phi ∘ phi = [ell]` with `[x] P` yields `[ell * x mod N] P`. -/
theorem dual_isogeny_composition_linear {N : Nat} (ell x : Nat) (P : ZMod N) :
    zmodMulNat ell (zmodMulNat x P) = zmodMulNat (ell * x) P := by
  apply Fin.ext
  simp [zmodMulNat, Nat.mul_mod, Nat.mul_assoc]

/-- Theorem 24 (Hecke Sum of Endomorphisms Linearity Theorem):
    Every finite sum of `k` endomorphisms `sum_{i=1}^k [d_i] x` on `ZMod N` acts identically
    as a single scalar multiplication `[(sum_{i=1}^k d_i) mod N] x`. -/
theorem hecke_sum_endomorphisms_linear {N : Nat} (hN : 1 ≤ N) (ds : List Nat) (x : ZMod N) :
    sumEndomorphisms hN ds x = zmodMulNat (listSum ds) x := by
  induction ds with
  | nil =>
    apply Fin.ext
    simp [sumEndomorphisms, listSum, zmodZero, zmodMulNat]
  | cons d ds ih =>
    simp [sumEndomorphisms, listSum, ih]
    apply Fin.ext
    simp [zmodAdd, zmodMulNat, Nat.add_mul, Nat.add_mod]

/-- Theorem 25 (Exact Hecke Trace Formula `T_ell = [(ell + 1) * ell]`):
    Summing `ell + 1` degree-`ell` dual compositions `hat_phi_i(phi_i(x)) = [ell] x` acts as
    scalar multiplication by `(ell + 1) * ell` on `ZMod N`. -/
theorem hecke_T_ell_scalar_formula {N : Nat} (hN : 1 ≤ N) (ell : Nat) (x : ZMod N) :
    sumEndomorphisms hN (List.replicate (ell + 1) ell) x = zmodMulNat ((ell + 1) * ell) x := by
  rw [hecke_sum_endomorphisms_linear]
  have hrep : ∀ k : Nat, listSum (List.replicate k ell) = k * ell := by
    intro k
    induction k with
    | zero => simp [listSum]
    | succ k ih =>
      simp [List.replicate_succ, listSum, ih, Nat.succ_mul]
      omega
  rw [hrep (ell + 1)]

/-- Theorem 26 (Concrete Hecke Trace Scalars for `ell ∈ {2, 3, 5}`):
    `T_2 = [6]`, `T_3 = [12]`, and `T_5 = [30]`. -/
theorem hecke_T_ell_concrete_values :
    (2 + 1) * 2 = 6 ∧ (3 + 1) * 3 = 12 ∧ (5 + 1) * 5 = 30 := by
  decide

/-- Theorem 27 (Strict Additivity / No Nonlinear Relation Generation):
    Every Hecke endomorphism sum `sumEndomorphisms ds` is strictly additive on `ZMod N`. -/
theorem hecke_preserves_additivity {N : Nat} (hN : 1 ≤ N) (ds : List Nat) (x y : ZMod N) :
    sumEndomorphisms hN ds (zmodAdd x y) =
      zmodAdd (sumEndomorphisms hN ds x) (sumEndomorphisms hN ds y) := by
  rw [hecke_sum_endomorphisms_linear, hecke_sum_endomorphisms_linear, hecke_sum_endomorphisms_linear]
  apply Fin.ext
  change (listSum ds * ((x.val + y.val) % N)) % N =
    ((listSum ds * x.val) % N + (listSum ds * y.val) % N) % N
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_add, Nat.add_mod]

/-- Theorem 28 (Hecke Coprime Bijectivity / Zero Factor-Base Compression):
    Whenever `Nat.Coprime ((ell + 1) * ell) N`, the Hecke trace `T_ell` is injective on `ZMod N`
    (zero kernel collapse and zero subgroup compression). -/
theorem hecke_T_ell_coprime_injective {N ell : Nat} (hN : 1 ≤ N)
    (hcop : Nat.Coprime ((ell + 1) * ell) N) (x y : ZMod N)
    (heq : sumEndomorphisms hN (List.replicate (ell + 1) ell) x =
           sumEndomorphisms hN (List.replicate (ell + 1) ell) y) :
    x = y := by
  rw [hecke_T_ell_scalar_formula, hecke_T_ell_scalar_formula] at heq
  have hval : (((ell + 1) * ell) * x.val) % N = (((ell + 1) * ell) * y.val) % N :=
    congrArg Fin.val heq
  have hm : x.val % N = y.val % N := mul_mod_cancel_of_coprime hcop hval
  rw [Nat.mod_eq_of_lt x.isLt, Nat.mod_eq_of_lt y.isLt] at hm
  exact Fin.ext hm

/-- Theorem 29 (Hecke-Augmented Walk Work Overhead Lower Bound):
    If a Hecke-correspondence walk executes `S ≥ 1` steps at per-step cost `c_hecke > c_rho`
    plus discovery cost `c_setup`, its total work strictly exceeds direct Pollard rho work `S * c_rho`. -/
theorem hecke_walk_overhead_lower_bound {S c_rho c_hecke c_setup : Nat}
    (hS : 1 ≤ S) (hcost : c_rho < c_hecke) :
    S * c_rho < c_setup + S * c_hecke := by
  have hmul : S * c_rho < S * c_hecke := Nat.mul_lt_mul_of_pos_left hcost (by omega)
  omega

/-- Exact classical modular polynomial `Phi_2(X, Y)` over `Int`. -/
def phi2 (X Y : Int) : Int :=
  X ^ 3 + Y ^ 3
    - X ^ 2 * Y ^ 2
    + 1488 * (X ^ 2 * Y + X * Y ^ 2)
    - 162000 * (X ^ 2 + Y ^ 2)
    + 40773375 * X * Y
    + 8748000000 * (X + Y)
    - 157464000000000

/-- Exact classical modular polynomial `Phi_3(X, Y)` over `Int`. -/
def phi3 (X Y : Int) : Int :=
  X ^ 4 + Y ^ 4
    - X ^ 3 * Y ^ 3
    + 2232 * (X ^ 3 * Y ^ 2 + X ^ 2 * Y ^ 3)
    - 1069956 * (X ^ 3 * Y + X * Y ^ 3)
    + 36864000 * (X ^ 3 + Y ^ 3)
    + 2587918086 * X ^ 2 * Y ^ 2
    + 8900222976000 * (X ^ 2 * Y + X * Y ^ 2)
    + 452984832000000 * (X ^ 2 + Y ^ 2)
    - 770845966336000000 * X * Y
    + 1855425871872000000000 * (X + Y)

/-- Theorem 30 (Exact `Phi_2` Symmetry): `Phi_2(X, Y) = Phi_2(Y, X)` for all integers `X, Y`. -/
theorem phi2_symmetric (X Y : Int) : phi2 X Y = phi2 Y X := by
  simp only [phi2]
  grind

/-- Theorem 31 (Exact `Phi_3` Symmetry): `Phi_3(X, Y) = Phi_3(Y, X)` for all integers `X, Y`. -/
theorem phi3_symmetric (X Y : Int) : phi3 X Y = phi3 Y X := by
  simp only [phi3]
  grind

/-- Theorem 32 (Exact Classical CM Modular-Polynomial Roots):
    `Phi_2(1728, 1728) = 0`, `Phi_2(0, 54000) = 0`, `Phi_3(0, 0) = 0`, `Phi_3(0, -12288000) = 0`. -/
theorem phi2_phi3_exact_cm_roots :
    phi2 1728 1728 = 0 ∧ phi2 0 54000 = 0 ∧ phi3 0 0 = 0 ∧ phi3 0 (-12288000) = 0 := by
  decide

end MonskyWashnitzerColemanHecke
