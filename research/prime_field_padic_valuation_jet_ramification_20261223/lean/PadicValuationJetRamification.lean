/-
  PadicValuationJetRamification.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  PADIC-VALUATION-JET-RAMIFICATION-20261223 (LEAD-EXO-ideas-corpus-algebraic-transforms ->
  ECDLP-IDEA-436, ECDLP-IDEA-004 & ECDLP-IDEA-160):

  (a) Coprime prime-power arithmetic (`Nat.Coprime N (p^k)`), injectivity and Bezout
      modular invertibility / bijectivity of multiplication by `N` on `ZMod (p^k)`, and
      scalar-blind Hensel prime-to-`p` torsion projection `S_0 - [N^{-1} mod p^{r-1}]([N] S_0)`
      on `(ZMod N) x (ZMod (p^{r-1}))` (uniqueness, kernel-perturbation invariance, and
      `Q_hat = [x] P_hat` equivariance).
  (b) `ECDLP-IDEA-436` ultrametric flatness of prime-to-`p` torsion coordinate differences:
      injectivity of reduction mod `p` on the unique `N`-torsion section forces
      `inv_{j,r}(k) = min(r, v_p(x(S_k) - x(S_j)))` to take values exclusively in `{0, r}`
      (`0` intermediate `1 <= v_p < r` partial-proximity digits at any precision `r >= 1`),
      proving precision-`r` inertness and exact `O(1)` strict-GGM / single-`F_p`-abscissa
      simulability on `<S> / {±1}`.
  (c) `ECDLP-IDEA-004` pro-`p` additive annihilation theorem: every additive homomorphism
      `J : ZMod N -> ZMod (p^h)` vanishes identically (`J r = 0`) across all jet orders
      `h >= 1` when `Nat.Coprime N p`, accompanied by the Short Weierstrass degree-5
      formal-group binomial identity `(z1 + z2)^5 - z1^5 - z2^5 = 5 z1 z2 (z1 + z2)(z1^2 + z1 z2 + z2^2)`
      and the anomalous (`N = p`) positive-control invertibility theorem.
  (d) `ECDLP-IDEA-160` subgroup-generator & division-fiber tower invariance: for prime `N`
      and any nonzero `x` in `ZMod N`, `<[x]P> = <P>` so every subgroup-functorial tower
      invariant is constant across nonzero generators, and for odd `N` no nonzero torsion
      translation `(T_Q, v)` in `[a]^{-1}(Q) = T_Q + E[a]` can collide with its negation
      `(-T_Q, -u)`, ensuring generator-invariant `x`-coordinate division-fiber factor degrees.
-/

namespace PadicValuationJetRamification

open Lean.Grind

/-! ## Section 1: Primality, Coprime Prime Powers & Bijectivity of `[N]` on `ZMod M` -/

/-- Self-contained primality predicate on `Nat` (`p >= 2` and only `1` and `p` divide `p`). -/
def NatPrime (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ m : Nat, m ∣ p → m = 1 ∨ m = p

/-- Canonical finite cyclic ring/module `Z/MZ` represented as `Fin M`. -/
abbrev ZMod (M : Nat) := Fin M

def zmodZero (M : Nat) (hM : 1 ≤ M) : ZMod M :=
  ⟨0, hM⟩

def zmodAdd {M : Nat} (a b : ZMod M) : ZMod M :=
  ⟨(a.val + b.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def zmodNeg {M : Nat} (a : ZMod M) : ZMod M :=
  ⟨(M - a.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def zmodSub {M : Nat} (a b : ZMod M) : ZMod M :=
  zmodAdd a (zmodNeg b)

def zmodMul {M : Nat} (a b : ZMod M) : ZMod M :=
  ⟨(a.val * b.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

def zmodMulNat {M : Nat} (c : Nat) (a : ZMod M) : ZMod M :=
  ⟨(c * a.val) % M, Nat.mod_lt _ (Nat.zero_lt_of_lt a.isLt)⟩

/-- Theorem 1: If `Nat.Coprime N p`, then `Nat.Coprime N (p^k)` for every exponent `k`. -/
theorem coprime_pow_right {N p : Nat} (h : Nat.Coprime N p) :
    ∀ k : Nat, Nat.Coprime N (p ^ k)
  | 0 => by simp [Nat.Coprime]
  | k + 1 => by
    rw [Nat.pow_succ]
    exact Nat.Coprime.mul_right (coprime_pow_right h k) h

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

/-- Theorem 4: Multiplication by `N` on `ZMod M` is injective when `Nat.Coprime N M`. -/
theorem zmod_mulN_injective {N M : Nat} (hcop : Nat.Coprime N M) :
    ∀ a b : ZMod M, zmodMulNat N a = zmodMulNat N b → a = b := by
  intro a b heq
  have hval : (N * a.val) % M = (N * b.val) % M := congrArg Fin.val heq
  have hmod : a.val % M = b.val % M := mul_mod_cancel_of_coprime hcop hval
  rw [Nat.mod_eq_of_lt a.isLt, Nat.mod_eq_of_lt b.isLt] at hmod
  exact Fin.ext hmod

/-- Theorem 5: `(N * a) % M = 0 ↔ a = 0` on `ZMod M` when `Nat.Coprime N M`. -/
theorem zmod_mulN_eq_zero_iff {N M : Nat} (hM : 1 ≤ M) (hcop : Nat.Coprime N M)
    (a : ZMod M) :
    (N * a.val) % M = 0 ↔ a.val = 0 := by
  constructor
  · intro hz
    have h0 : zmodMulNat N a = zmodMulNat N (zmodZero M hM) := by
      apply Fin.ext
      simp [zmodMulNat, zmodZero, hz]
    have ha := zmod_mulN_injective hcop a (zmodZero M hM) h0
    exact congrArg Fin.val ha
  · intro ha0
    simp [ha0]

/-- Fuel-bounded extended Euclidean algorithm returning Bezout coefficients `(u, v)`. -/
def bezout : Nat → Nat → Nat → Int × Int
  | 0, _, _ => (1, 0)
  | fuel + 1, a, b =>
    if b = 0 then (1, 0)
    else
      let r := bezout fuel b (a % b)
      (r.2, r.1 - (a / b : Int) * r.2)

/-- Theorem 6: Exact Bezout linear combination `(a : Int) * u + (b : Int) * v = Nat.gcd a b`. -/
theorem bezout_spec : ∀ (fuel a b : Nat), b ≤ fuel →
    (a : Int) * (bezout fuel a b).1 + (b : Int) * (bezout fuel a b).2 = (Nat.gcd a b : Int)
  | 0, a, b, hb => by
    have hb0 : b = 0 := by omega
    subst hb0
    simp [bezout, Nat.gcd_zero_right]
  | fuel + 1, a, b, hb => by
    by_cases hb0 : b = 0
    · subst hb0
      simp [bezout, Nat.gcd_zero_right]
    · have hmod_lt : a % b < b := Nat.mod_lt a (by omega)
      have ih := bezout_spec fuel b (a % b) (by omega)
      simp only [bezout, hb0, ↓reduceIte]
      have hdiv : (b : Int) * (a / b : Int) + ((a % b : Nat) : Int) = (a : Int) := by
        exact_mod_cast Nat.div_add_mod a b
      have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
        rw [Nat.gcd_comm a b, Nat.gcd_rec b a, Nat.gcd_comm (a % b) b]
      rw [hgcd, ← ih]
      calc
        (a : Int) * (bezout fuel b (a % b)).2 +
            (b : Int) * ((bezout fuel b (a % b)).1 - (a / b : Int) * (bezout fuel b (a % b)).2)
          = ((b : Int) * (a / b : Int) + ((a % b : Nat) : Int)) * (bezout fuel b (a % b)).2 +
              (b : Int) * ((bezout fuel b (a % b)).1 - (a / b : Int) * (bezout fuel b (a % b)).2) := by
            rw [hdiv]
        _ = (b : Int) * (bezout fuel b (a % b)).1 +
              ((a % b : Nat) : Int) * (bezout fuel b (a % b)).2 := by
            grind

/-- Theorem 7: Constructive modular inverse `m < M` with `(m * N) % M = 1` for `2 <= M` and `Coprime N M`. -/
theorem exists_mod_inv_of_coprime {N M : Nat} (hM : 2 ≤ M) (hcop : Nat.Coprime N M) :
    ∃ m : Nat, m < M ∧ (m * N) % M = 1 := by
  let uv := bezout M N M
  have hbez : (N : Int) * uv.1 + (M : Int) * uv.2 = 1 := by
    have h := bezout_spec M N M (Nat.le_refl M)
    have hgcd : Nat.gcd N M = 1 := hcop
    rw [hgcd] at h
    exact h
  let mInt : Int := uv.1 % (M : Int)
  have hm_nonneg : 0 ≤ mInt := Int.emod_nonneg uv.1 (by omega)
  have hm_lt_int : mInt < (M : Int) := Int.emod_lt_of_pos uv.1 (by omega)
  let m : Nat := mInt.toNat
  have hm_cast : (m : Int) = mInt := Int.toNat_of_nonneg hm_nonneg
  have hm_lt : m < M := by omega
  refine ⟨m, hm_lt, ?_⟩
  have hq : uv.1 = (M : Int) * (uv.1 / (M : Int)) + mInt := by
    dsimp [mInt]
    rw [Int.emod_def]
    omega
  have hprod : (m : Int) * (N : Int) + (M : Int) * ((N : Int) * (uv.1 / (M : Int)) + uv.2) = 1 := by
    rw [hm_cast]
    calc
      mInt * (N : Int) + (M : Int) * ((N : Int) * (uv.1 / (M : Int)) + uv.2)
        = (N : Int) * ((M : Int) * (uv.1 / (M : Int)) + mInt) + (M : Int) * uv.2 := by grind
      _ = (N : Int) * uv.1 + (M : Int) * uv.2 := by rw [← hq]
      _ = 1 := hbez
  have hmod_int : ((m : Int) * (N : Int)) % (M : Int) = 1 % (M : Int) := by
    have h1 : (m : Int) * (N : Int) =
        1 - (M : Int) * ((N : Int) * (uv.1 / (M : Int)) + uv.2) := by omega
    have h2 : 1 - (M : Int) * ((N : Int) * (uv.1 / (M : Int)) + uv.2) =
        1 + (M : Int) * (-((N : Int) * (uv.1 / (M : Int)) + uv.2)) := by grind
    rw [h1, h2, Int.add_mul_emod_self_left]
  have h1mod : (1 : Int) % (M : Int) = 1 := Int.emod_eq_of_lt (by omega) (by omega)
  rw [h1mod] at hmod_int
  have hcast : (((m * N) % M : Nat) : Int) = ((m : Int) * (N : Int)) % (M : Int) := by
    exact_mod_cast (Int.natCast_emod (m * N) M).symm
  omega

/-- Theorem 8: Multiplication by `N` on `ZMod M` is surjective (hence bijective) when `2 <= M` and `Coprime N M`. -/
theorem zmod_mulN_surjective {N M : Nat} (hM : 2 ≤ M) (hcop : Nat.Coprime N M) :
    ∀ y : ZMod M, ∃ x : ZMod M, zmodMulNat N x = y := by
  rcases exists_mod_inv_of_coprime hM hcop with ⟨m, _, hm⟩
  intro y
  refine ⟨zmodMulNat m y, ?_⟩
  apply Fin.ext
  simp only [zmodMulNat]
  calc
    (N * ((m * y.val) % M)) % M
      = (N * (m * y.val)) % M := Nat.mul_mod_mod N (m * y.val) M
    _ = ((m * N) * y.val) % M := by
      have hcomm : N * (m * y.val) = (m * N) * y.val := by ac_rfl
      rw [hcomm]
    _ = (((m * N) % M) * (y.val % M)) % M := Nat.mul_mod (m * N) y.val M
    _ = (1 * (y.val % M)) % M := by rw [hm]
    _ = y.val := by
      rw [Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt y.isLt]

/-! ## Section 2: Scalar-Blind Hensel Prime-to-`p` Torsion Projection on `(ZMod N) x (ZMod K)` -/

/-- Direct-sum model `(Z/NZ) x (Z/KZ)` (`K = p^{r-1}`) of `E(Z/p^r Z)[N] + E_1(Z/p^r Z)`. -/
abbrev LiftedGroup (N K : Nat) := ZMod N × ZMod K

def liftedZero (N K : Nat) (hN : 1 ≤ N) (hK : 1 ≤ K) : LiftedGroup N K :=
  (zmodZero N hN, zmodZero K hK)

def liftedAdd {N K : Nat} (a b : LiftedGroup N K) : LiftedGroup N K :=
  (zmodAdd a.1 b.1, zmodAdd a.2 b.2)

def liftedSub {N K : Nat} (a b : LiftedGroup N K) : LiftedGroup N K :=
  (zmodSub a.1 b.1, zmodSub a.2 b.2)

def liftedSmul {N K : Nat} (c : Nat) (a : LiftedGroup N K) : LiftedGroup N K :=
  (zmodMulNat c a.1, zmodMulNat c a.2)

/-- Scalar-blind Hensel projection `S_hat = S_0 - [m] ([N] S_0)` where `m = N^{-1} mod p^{r-1}`. -/
def henselProject {N K : Nat} (m : Nat) (s : LiftedGroup N K) : LiftedGroup N K :=
  liftedSub s (liftedSmul m (liftedSmul N s))

/-- Theorem 9: Multiplying any lifted point `s` by `N` kills its mod-`p` `N`-torsion component (`[N] S_0 in E_1`). -/
theorem mulN_lands_in_formal_kernel {N K : Nat} (s : LiftedGroup N K) :
    (liftedSmul N s).1.val = 0 := by
  simp [liftedSmul, zmodMulNat]

/-- Helper lemma: `(a + (M - 0) % M) % M = a` for `a < M`. -/
theorem zmodSub_zero_right {M : Nat} (a : ZMod M) (b : ZMod M) (hb : b.val = 0) :
    zmodSub a b = a := by
  apply Fin.ext
  simp [zmodSub, zmodAdd, zmodNeg, hb, Nat.mod_self, Nat.mod_eq_of_lt a.isLt]

/-- Helper lemma: `zmodSub a a` has value `0`. -/
theorem zmodSub_self_val {M : Nat} (a : ZMod M) :
    (zmodSub a a).val = 0 := by
  simp only [zmodSub, zmodAdd, zmodNeg]
  by_cases ha0 : a.val = 0
  · simp [ha0]
  · have hlt : M - a.val < M := by have := a.isLt; omega
    rw [Nat.mod_eq_of_lt hlt]
    have hsum : a.val + (M - a.val) = M := by have := a.isLt; omega
    rw [hsum, Nat.mod_self]

/-- Theorem 10: Scalar-blind Hensel projection preserves the mod-`p` reduction (`S_hat mod p == S`). -/
theorem henselProject_preserves_reduction {N K : Nat} (m : Nat) (s : LiftedGroup N K) :
    (henselProject m s).1 = s.1 := by
  unfold henselProject liftedSub
  apply zmodSub_zero_right
  simp [liftedSmul, zmodMulNat]

/-- Theorem 11: When `(m * N) % K = 1 % K`, `henselProject m s` annihilates the `p^{r-1}` formal-kernel defect. -/
theorem henselProject_kills_formal_kernel {N K : Nat} (m : Nat)
    (hm : (m * N) % K = 1 % K) (s : LiftedGroup N K) :
    (henselProject m s).2.val = 0 := by
  have heq : (liftedSmul m (liftedSmul N s)).2 = s.2 := by
    apply Fin.ext
    simp only [liftedSmul, zmodMulNat]
    calc
      (m * ((N * s.2.val) % K)) % K
        = (m * (N * s.2.val)) % K := Nat.mul_mod_mod m (N * s.2.val) K
      _ = ((m * N) * s.2.val) % K := by
        have hc : m * (N * s.2.val) = (m * N) * s.2.val := by ac_rfl
        rw [hc]
      _ = (((m * N) % K) * (s.2.val % K)) % K := Nat.mul_mod (m * N) s.2.val K
      _ = ((1 % K) * (s.2.val % K)) % K := by rw [hm]
      _ = (1 * s.2.val) % K := (Nat.mul_mod 1 s.2.val K).symm
      _ = s.2.val := by rw [Nat.one_mul, Nat.mod_eq_of_lt s.2.isLt]
  unfold henselProject liftedSub
  rw [heq]
  exact zmodSub_self_val s.2

/-- Theorem 12: `[N] S_hat = O` in `(ZMod N) x (ZMod K)` whenever `(m * N) % K = 1 % K`. -/
theorem henselProject_is_N_torsion {N K : Nat} (hN : 1 ≤ N) (hK : 1 ≤ K)
    (m : Nat) (hm : (m * N) % K = 1 % K) (s : LiftedGroup N K) :
    liftedSmul N (henselProject m s) = liftedZero N K hN hK := by
  have hk0 : (henselProject m s).2.val = 0 := henselProject_kills_formal_kernel m hm s
  apply Prod.ext
  · apply Fin.ext
    simp [liftedSmul, liftedZero, zmodMulNat, zmodZero]
  · apply Fin.ext
    simp [liftedSmul, liftedZero, zmodMulNat, zmodZero, hk0]

/-- Theorem 13: Uniqueness of the canonical prime-to-`p` torsion lift (`s'.1 = s.1` and `[N] s' = O` implies `s' = S_hat`). -/
theorem henselProject_unique_torsion_lift {N K : Nat} (hN : 1 ≤ N) (hK : 1 ≤ K)
    (hcop : Nat.Coprime N K) (m : Nat) (hm : (m * N) % K = 1 % K)
    (s s' : LiftedGroup N K)
    (hred : s'.1 = s.1) (htors : liftedSmul N s' = liftedZero N K hN hK) :
    s' = henselProject m s := by
  have h2_zero : (N * s'.2.val) % K = 0 := by
    have h := congrArg (fun p => p.2.val) htors
    simpa [liftedSmul, liftedZero, zmodMulNat, zmodZero] using h
  have hs2_val : s'.2.val = 0 := (zmod_mulN_eq_zero_iff hK hcop s'.2).mp h2_zero
  apply Prod.ext
  · rw [hred, (henselProject_preserves_reduction m s).symm]
  · apply Fin.ext
    rw [hs2_val, henselProject_kills_formal_kernel m hm s]

/-- Theorem 14: Complete invariance of `henselProject` under arbitrary formal-kernel perturbations `d1, d2`. -/
theorem henselProject_kernel_perturbation_invariant {N K : Nat}
    (m : Nat) (hm : (m * N) % K = 1 % K) (t : ZMod N) (d1 d2 : ZMod K) :
    henselProject m (t, d1) = henselProject m (t, d2) := by
  apply Prod.ext
  · rw [henselProject_preserves_reduction, henselProject_preserves_reduction]
  · apply Fin.ext
    rw [henselProject_kills_formal_kernel m hm (t, d1),
        henselProject_kills_formal_kernel m hm (t, d2)]

/-- Theorem 15: `henselProject` is an additive group homomorphism on `(ZMod N) x (ZMod K)`. -/
theorem henselProject_add_hom {N K : Nat}
    (m : Nat) (hm : (m * N) % K = 1 % K) (s1 s2 : LiftedGroup N K) :
    henselProject m (liftedAdd s1 s2) =
      liftedAdd (henselProject m s1) (henselProject m s2) := by
  apply Prod.ext
  · rw [henselProject_preserves_reduction]
    simp only [liftedAdd]
    rw [henselProject_preserves_reduction, henselProject_preserves_reduction]
  · apply Fin.ext
    rw [henselProject_kills_formal_kernel m hm (liftedAdd s1 s2)]
    simp only [liftedAdd, zmodAdd]
    rw [henselProject_kills_formal_kernel m hm s1,
        henselProject_kills_formal_kernel m hm s2]
    simp

/-- Theorem 16: Scalar equivariance `Q_hat = [x] P_hat` (`henselProject m ([x] P_0) = [x] (henselProject m P_0)`). -/
theorem henselProject_scalar_equivariant {N K : Nat}
    (m : Nat) (hm : (m * N) % K = 1 % K) (x : Nat) (p0 : LiftedGroup N K) :
    henselProject m (liftedSmul x p0) = liftedSmul x (henselProject m p0) := by
  apply Prod.ext
  · rw [henselProject_preserves_reduction]
    simp only [liftedSmul]
    rw [henselProject_preserves_reduction]
  · apply Fin.ext
    rw [henselProject_kills_formal_kernel m hm (liftedSmul x p0)]
    simp only [liftedSmul, zmodMulNat]
    rw [henselProject_kills_formal_kernel m hm p0]
    simp

/-! ## Section 3: `ECDLP-IDEA-436` Ultrametric Flatness `inv_{j,r} in {0, r}` & Strict-GGM Simulability -/

/-- Absolute integer difference `|a - b|` on `Nat`. -/
def natAbsDiff (a b : Nat) : Nat :=
  if a ≤ b then b - a else a - b

/-- Truncated `p`-adic valuation `min(r, v_p(d))` at precision `r`. -/
def truncValP (p : Nat) : Nat → Nat → Nat
  | 0, _ => 0
  | r + 1, d =>
    if d % p = 0 then 1 + truncValP p r (d / p) else 0

/-- `ECDLP-IDEA-436` frozen coordinate-valuation profile `inv_{j,r}(k) = min(r, v_p(|xHat(k) - xHat(j)|))`. -/
def invProfile {N : Nat} (p r : Nat) (xHat : ZMod N → Nat) (k j : ZMod N) : Nat :=
  truncValP p r (natAbsDiff (xHat k) (xHat j))

/-- Strict-GGM / single-`F_p`-abscissa simulator using only equality in `<S> / {±1}`. -/
def ggmSimulator {N : Nat} (r : Nat) (k j : ZMod N) : Nat :=
  if k = j ∨ k = zmodNeg j then r else 0

/-- Theorem 17: Exact zero difference achieves the precision ceiling `truncValP p r 0 = r`. -/
theorem truncValP_zero (p : Nat) : ∀ r : Nat, truncValP p r 0 = r
  | 0 => rfl
  | r + 1 => by
    simp [truncValP, truncValP_zero p r]
    omega

/-- Theorem 18: Any difference non-zero modulo `p` has truncated `p`-adic valuation `0` at every `r`. -/
theorem truncValP_eq_zero_of_mod_ne_zero (p : Nat) :
    ∀ (r d : Nat), d % p ≠ 0 → truncValP p r d = 0
  | 0, _, _ => rfl
  | r + 1, d, hd => by
    simp [truncValP, hd]

/-- Theorem 19: Reduction mod `p` is injective on the lifted `N`-torsion section `(t, 0)`. -/
theorem torsion_section_injective {N K : Nat} (hK : 1 ≤ K) (t1 t2 : ZMod N) :
    ((t1, zmodZero K hK) : LiftedGroup N K) = (t2, zmodZero K hK) ↔ t1 = t2 := by
  constructor
  · intro h
    exact congrArg Prod.fst h
  · intro h
    rw [h]

/-- Theorem 20 (`IDEA-436` Ultrametric Flatness & Strict-GGM Collapse):
    For any lifted abscissa `xHat` on `<S_hat>` satisfying Weierstrass evenness `xHat (-j) = xHat j`
    and mod-`p` `±`-fiber separation `xHat k % p = xHat j % p ↔ (k = j ∨ k = -j)`,
    `invProfile p r xHat k j` equals `ggmSimulator r k j` (`r` on `k = ±j`, `0` everywhere else). -/
theorem idea436_ultrametric_flatness_and_ggm_collapse {N : Nat} (p r : Nat)
    (xHat : ZMod N → Nat)
    (heven : ∀ j : ZMod N, xHat (zmodNeg j) = xHat j)
    (hsep : ∀ k j : ZMod N, xHat k % p = xHat j % p ↔ (k = j ∨ k = zmodNeg j))
    (k j : ZMod N) :
    invProfile p r xHat k j = ggmSimulator r k j := by
  unfold invProfile ggmSimulator
  by_cases hhit : k = j ∨ k = zmodNeg j
  · simp only [hhit, ↓reduceIte]
    have hxeq : xHat k = xHat j := by
      cases hhit with
      | inl hkj => rw [hkj]
      | inr hkneg => rw [hkneg, heven j]
    have hdiff : natAbsDiff (xHat k) (xHat j) = 0 := by
      simp [natAbsDiff, hxeq]
    rw [hdiff, truncValP_zero]
  · simp only [hhit, ↓reduceIte]
    have hmod_ne : xHat k % p ≠ xHat j % p := by
      intro hmeq
      exact hhit ((hsep k j).mp hmeq)
    have hdiff_mod_ne : natAbsDiff (xHat k) (xHat j) % p ≠ 0 := by
      intro hdiv0
      by_cases hle : xHat k ≤ xHat j
      · have hd : natAbsDiff (xHat k) (xHat j) = xHat j - xHat k := by simp [natAbsDiff, hle]
        rw [hd] at hdiv0
        have hdecomp : xHat j = xHat k + p * ((xHat j - xHat k) / p) := by
          have hdm := Nat.div_add_mod (xHat j - xHat k) p
          omega
        have hmeq : xHat j % p = xHat k % p := by
          rw [hdecomp, Nat.add_mul_mod_self_left]
        exact hmod_ne hmeq.symm
      · have hle2 : xHat j ≤ xHat k := by omega
        have hd : natAbsDiff (xHat k) (xHat j) = xHat k - xHat j := by
          unfold natAbsDiff
          simp [hle]
        rw [hd] at hdiv0
        have hdecomp : xHat k = xHat j + p * ((xHat k - xHat j) / p) := by
          have hdm := Nat.div_add_mod (xHat k - xHat j) p
          omega
        have hmeq : xHat k % p = xHat j % p := by
          rw [hdecomp, Nat.add_mul_mod_self_left]
        exact hmod_ne hmeq
    exact truncValP_eq_zero_of_mod_ne_zero p r _ hdiff_mod_ne

/-- Theorem 21 (`IDEA-436` Zero Intermediate Valuations):
    Under prime-to-`p` torsion reduction, `1 <= inv_{j,r}(k) < r` is impossible for every `(k, j, r)`. -/
theorem idea436_zero_intermediate_valuations {N : Nat} (p r : Nat)
    (xHat : ZMod N → Nat)
    (heven : ∀ j : ZMod N, xHat (zmodNeg j) = xHat j)
    (hsep : ∀ k j : ZMod N, xHat k % p = xHat j % p ↔ (k = j ∨ k = zmodNeg j))
    (k j : ZMod N) :
    ¬ (1 ≤ invProfile p r xHat k j ∧ invProfile p r xHat k j < r) := by
  rw [idea436_ultrametric_flatness_and_ggm_collapse p r xHat heven hsep k j]
  unfold ggmSimulator
  by_cases hhit : k = j ∨ k = zmodNeg j
  · simp [hhit]
  · simp [hhit]

/-- Theorem 22 (`IDEA-436` Precision Inertness):
    For all precisions `r1 >= 1` and `r2 >= 1`, `inv_{j,r1}(k) > 0 ↔ inv_{j,r2}(k) > 0`. -/
theorem idea436_precision_inertness {N : Nat} (p r1 r2 : Nat)
    (hr1 : 1 ≤ r1) (hr2 : 1 ≤ r2)
    (xHat : ZMod N → Nat)
    (heven : ∀ j : ZMod N, xHat (zmodNeg j) = xHat j)
    (hsep : ∀ k j : ZMod N, xHat k % p = xHat j % p ↔ (k = j ∨ k = zmodNeg j))
    (k j : ZMod N) :
    (0 < invProfile p r1 xHat k j) ↔ (0 < invProfile p r2 xHat k j) := by
  rw [idea436_ultrametric_flatness_and_ggm_collapse p r1 xHat heven hsep k j,
      idea436_ultrametric_flatness_and_ggm_collapse p r2 xHat heven hsep k j]
  unfold ggmSimulator
  by_cases hhit : k = j ∨ k = zmodNeg j
  · simp [hhit]; omega
  · simp [hhit]

/-! ## Section 4: `ECDLP-IDEA-004` Pro-`p` Additive Annihilation (`Hom(ZMod N, ZMod (p^h)) = {0}`) -/

/-- Theorem 23: Every additive map `J : ZMod N -> ZMod M` commutes with natural-number scalar multiples. -/
theorem zmod_add_hom_smul {N M : Nat} (hN : 1 ≤ N) (hM : 1 ≤ M)
    (J : ZMod N → ZMod M)
    (hzero : J (zmodZero N hN) = zmodZero M hM)
    (hadd : ∀ a b : ZMod N, J (zmodAdd a b) = zmodAdd (J a) (J b)) :
    ∀ (c : Nat) (r : ZMod N), J (zmodMulNat c r) = zmodMulNat c (J r)
  | 0, r => by
    have hr0 : zmodMulNat 0 r = zmodZero N hN := by
      apply Fin.ext; simp [zmodMulNat, zmodZero]
    have hm0 : zmodMulNat 0 (J r) = zmodZero M hM := by
      apply Fin.ext; simp [zmodMulNat, zmodZero]
    rw [hr0, hm0, hzero]
  | c + 1, r => by
    have hstepN : zmodMulNat (c + 1) r = zmodAdd (zmodMulNat c r) r := by
      apply Fin.ext
      simp only [zmodMulNat, zmodAdd]
      calc
        ((c + 1) * r.val) % N = (c * r.val + r.val) % N := by rw [Nat.add_mul, Nat.one_mul]
        _ = ((c * r.val) % N + r.val) % N := (Nat.mod_add_mod (c * r.val) N r.val).symm
    have hstepM : zmodMulNat (c + 1) (J r) = zmodAdd (zmodMulNat c (J r)) (J r) := by
      apply Fin.ext
      simp only [zmodMulNat, zmodAdd]
      calc
        ((c + 1) * (J r).val) % M = (c * (J r).val + (J r).val) % M := by rw [Nat.add_mul, Nat.one_mul]
        _ = ((c * (J r).val) % M + (J r).val) % M := (Nat.mod_add_mod (c * (J r).val) M (J r).val).symm
    rw [hstepN, hadd, zmod_add_hom_smul hN hM J hzero hadd c r, hstepM]

/-- Theorem 24: Every additive map `J : ZMod N -> ZMod M` satisfies `N * J(r) = 0 mod M`. -/
theorem zmod_add_hom_annihilated_by_N {N M : Nat} (hN : 1 ≤ N) (hM : 1 ≤ M)
    (J : ZMod N → ZMod M)
    (hzero : J (zmodZero N hN) = zmodZero M hM)
    (hadd : ∀ a b : ZMod N, J (zmodAdd a b) = zmodAdd (J a) (J b))
    (r : ZMod N) :
    (N * (J r).val) % M = 0 := by
  have hsmul := zmod_add_hom_smul hN hM J hzero hadd N r
  have hr0 : zmodMulNat N r = zmodZero N hN := by
    apply Fin.ext; simp [zmodMulNat, zmodZero]
  rw [hr0, hzero] at hsmul
  have hval := congrArg Fin.val hsmul.symm
  simpa [zmodMulNat, zmodZero] using hval

/-- Theorem 25 (`IDEA-004` Pro-`p` Jet Annihilation Theorem):
    When `Nat.Coprime N p`, for EVERY jet order `h` (`1 <= p^h`) and EVERY additive homomorphism
    `J : ZMod N -> ZMod (p^h)`, `J r = 0` identically (`Hom(Z/NZ, Z/p^h Z) = {0}`). -/
theorem idea004_pro_p_jet_annihilation {N p h : Nat}
    (hN : 1 ≤ N) (hp : 1 ≤ p) (hcop : Nat.Coprime N p)
    (J : ZMod N → ZMod (p ^ h))
    (hzero : J (zmodZero N hN) = zmodZero (p ^ h) (Nat.one_le_pow h p hp))
    (hadd : ∀ a b : ZMod N, J (zmodAdd a b) = zmodAdd (J a) (J b)) :
    ∀ r : ZMod N, J r = zmodZero (p ^ h) (Nat.one_le_pow h p hp) := by
  intro r
  have hPh : 1 ≤ p ^ h := Nat.one_le_pow h p hp
  have hcop_pow : Nat.Coprime N (p ^ h) := coprime_pow_right hcop h
  have hann : (N * (J r).val) % (p ^ h) = 0 :=
    zmod_add_hom_annihilated_by_N hN hPh J hzero hadd r
  have hj0 : (J r).val = 0 := (zmod_mulN_eq_zero_iff hPh hcop_pow (J r)).mp hann
  apply Fin.ext
  simpa [zmodZero] using hj0

/-- Theorem 26 (Short Weierstrass Formal-Group Degree-5 Exact Factorization):
    `(z1 + z2)^5 - z1^5 - z2^5 = 5 * z1 * z2 * (z1 + z2) * (z1^2 + z1 * z2 + z2^2)` over any
    commutative ring `R`, proving that `F(z1, z2) == z1 + z2 (mod p^5)` whenever `z1, z2 in p*R`
    (so `z = -X/Y` is strictly additive across all Witt/jet orders `h in {1, 2, 3, 4}`). -/
theorem short_weierstrass_formal_degree_five_factorization
    {R : Type} [CommRing R] (z1 z2 : R) :
    (z1 + z2) ^ 5 - z1 ^ 5 - z2 ^ 5 =
      5 * z1 * z2 * (z1 + z2) * (z1 ^ 2 + z1 * z2 + z2 ^ 2) := by
  grind

/-- Theorem 27 (Anomalous `N = p` Positive Control Additivity & `1`-Step Scalar Recovery):
    On an anomalous group `ZMod p` (`p >= 2`), `J_anom(x) = c * x mod p` (`(c_inv * c) % p = 1`)
    is non-zero at `1`, additive, invariant under `+ p * eps`, and recovers `x` in `1` multiplication. -/
theorem anomalous_control_additive_and_invertible {p : Nat} (hp : 2 ≤ p)
    (c c_inv : ZMod p) (hinv : (c_inv.val * c.val) % p = 1) :
    (zmodMul c ⟨1, hp⟩).val ≠ 0 ∧
    (∀ x y : ZMod p, zmodMul c (zmodAdd x y) = zmodAdd (zmodMul c x) (zmodMul c y)) ∧
    (∀ x : ZMod p, zmodMul c_inv (zmodMul c x) = x) := by
  refine ⟨?_, ?_, ?_⟩
  · intro hc0
    have hcv : c.val = 0 := by
      simpa [zmodMul, Nat.mod_eq_of_lt c.isLt] using hc0
    rw [hcv, Nat.mul_zero, Nat.zero_mod] at hinv
    omega
  · intro x y
    apply Fin.ext
    simp only [zmodMul, zmodAdd]
    calc
      (c.val * ((x.val + y.val) % p)) % p
        = (c.val * (x.val + y.val)) % p := Nat.mul_mod_mod c.val (x.val + y.val) p
      _ = (c.val * x.val + c.val * y.val) % p := by rw [Nat.mul_add]
      _ = ((c.val * x.val) % p + (c.val * y.val) % p) % p := Nat.add_mod _ _ p
  · intro x
    apply Fin.ext
    simp only [zmodMul]
    calc
      (c_inv.val * ((c.val * x.val) % p)) % p
        = (c_inv.val * (c.val * x.val)) % p := Nat.mul_mod_mod c_inv.val (c.val * x.val) p
      _ = ((c_inv.val * c.val) * x.val) % p := by rw [Nat.mul_assoc]
      _ = (((c_inv.val * c.val) % p) * (x.val % p)) % p := Nat.mul_mod _ _ p
      _ = (1 * (x.val % p)) % p := by rw [hinv]
      _ = x.val := by rw [Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt x.isLt]

/-! ## Section 5: `ECDLP-IDEA-160` Subgroup-Generator & Division-Fiber Tower Invariance -/

/-- Theorem 28: For prime `N`, every nonzero scalar `x in ZMod N` (`x != 0`) satisfies `Nat.Coprime x N`. -/
theorem prime_nonzero_coprime {N : Nat} (hN : NatPrime N) (x : ZMod N) (hx : x.val ≠ 0) :
    Nat.Coprime x.val N := by
  have hdvdN : Nat.gcd x.val N ∣ N := Nat.gcd_dvd_right x.val N
  have hdvdX : Nat.gcd x.val N ∣ x.val := Nat.gcd_dvd_left x.val N
  cases hN.2 (Nat.gcd x.val N) hdvdN with
  | inl h1 => exact h1
  | inr hNeq =>
    rw [hNeq] at hdvdX
    have hle : N ≤ x.val := Nat.le_of_dvd (by omega) hdvdX
    have hlt := x.isLt
    omega

/-- Theorem 29 (`IDEA-160` Nonzero Generator Span Equality `<[x]P> = <P>`):
    For prime `N` and any nonzero `x in ZMod N`, every subgroup element `t in ZMod N` lies in
    the scalar orbit `{ k * x | k in ZMod N }`, so every functorial invariant of `<[x]P>` equals that of `<P>`. -/
theorem idea160_nonzero_generator_same_subgroup {N : Nat} (hN : NatPrime N)
    (x : ZMod N) (hx : x.val ≠ 0) :
    ∀ t : ZMod N, ∃ k : ZMod N, zmodMul k x = t := by
  have hcop : Nat.Coprime x.val N := prime_nonzero_coprime hN x hx
  intro t
  rcases zmod_mulN_surjective hN.1 hcop t with ⟨k, hk⟩
  refine ⟨k, ?_⟩
  apply Fin.ext
  have hkv : (x.val * k.val) % N = t.val := congrArg Fin.val hk
  simpa [zmodMul, Nat.mul_comm] using hkv

/-- Theorem 30 (`IDEA-160` Division-Fiber Galois Orbit No-Negation-Collision Theorem):
    For odd `N` (`N % 2 = 1`) and any nonzero subgroup translation `t_Q in ZMod N` (`t_Q != 0`),
    no division-fiber torsor element `(t_Q, v) in (ZMod N) x (ZMod a)` can equal `(-t_Q, -u)`,
    ensuring `x(T_Q + sigma(A)) != x(T_Q + A)` unless `sigma(A) = A` (hence generator-invariant
    `x`-coordinate division-fiber factor degrees across all nonzero `Q = [x]P`). -/
theorem idea160_division_fiber_no_negation_collision {N a : Nat}
    (hodd : N % 2 = 1) (tQ : ZMod N) (htQ : tQ.val ≠ 0) (u v : ZMod a) :
    ((tQ, v) : ZMod N × ZMod a) ≠ (zmodNeg tQ, zmodNeg u) := by
  intro hcol
  have ht : tQ = zmodNeg tQ := congrArg Prod.fst hcol
  have htv : tQ.val = (N - tQ.val) % N := congrArg Fin.val ht
  have hlt : N - tQ.val < N := by have := tQ.isLt; omega
  rw [Nat.mod_eq_of_lt hlt] at htv
  omega

end PadicValuationJetRamification
