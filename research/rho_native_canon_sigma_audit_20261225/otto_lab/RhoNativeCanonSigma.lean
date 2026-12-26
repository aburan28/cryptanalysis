/-
  RhoNativeCanonSigma.lean
  Zero-dependency core Lean 4 formalization for EXP-RHO-NATIVE-CANON-SIGMA-001
  Resolving LEAD-RHO-native-step-cost (EXP-CERTBIN-b4d29c, IDEA-20261015-2d8e5a)
  and LEAD-RHO-ecc2k130-iteration-function.

  Covers:
  1. Cyclic shift / Frobenius rotation algebra on `Fin n`
  2. Constructive rotation invariance of Hamming weight and circular autocorrelation
     `A_d(x) = sum_i x_i x_{(i+d) mod n}` (IDEA-20261015-2d8e5a)
  3. Exact `< -1, tau >`-equivariance of Bailey sigma walk, SIGMA_SIGN=2 signed walk,
     rotation-invariant autocorrelation walk, and v3 phase-shifted table walk
  4. DP-only canonicalization orbit-collision completeness (no per-step canon needed)
  5. Exact ECC2K-130 automorphism-orbit size `|<-1, tau>| = 2 * 131 = 262` and
     `Omega(sqrt(r))` constant-factor preservation
  6. Exact DP-amortization inequalities (`c_step + c_canon / D -> c_step`) and
     Montgomery W-batched inversion multiplication-count identity
  7. Branch-free conditional-select equivalence for prime-field `Fp64` arithmetic
-/

namespace RhoNativeCanonSigma

/-! ## Section 1: Cyclic Shift Algebra on `Fin n` -/

/-- Cyclic shift on `Fin n` by `k` positions modulo `n`. -/
def shiftIdx {n : Nat} (i : Fin n) (k : Nat) : Fin n :=
  ⟨(i.val + k) % n, Nat.mod_lt _ (Nat.lt_of_le_of_lt (Nat.zero_le _) i.isLt)⟩

/-- Cyclic rotation of a bit-vector `v : Fin n → Bool` by `k` positions. -/
def rotVec {n : Nat} (v : Fin n → Bool) (k : Nat) : Fin n → Bool :=
  fun i => v (shiftIdx i k)

theorem shiftIdx_zero {n : Nat} (i : Fin n) : shiftIdx i 0 = i := by
  apply Fin.ext
  simp [shiftIdx, Nat.mod_eq_of_lt i.isLt]

theorem shiftIdx_add {n : Nat} (i : Fin n) (j k : Nat) :
    shiftIdx (shiftIdx i j) k = shiftIdx i (j + k) := by
  apply Fin.ext
  change ((i.val + j) % n + k) % n = (i.val + (j + k)) % n
  rw [Nat.mod_add_mod, Nat.add_assoc]

theorem shiftIdx_mod {n : Nat} (i : Fin n) (k : Nat) :
    shiftIdx i (k % n) = shiftIdx i k := by
  apply Fin.ext
  simp [shiftIdx, Nat.add_mod]

theorem shiftIdx_period {n : Nat} (i : Fin n) : shiftIdx i n = i := by
  apply Fin.ext
  simp [shiftIdx, Nat.add_mod_right, Nat.mod_eq_of_lt i.isLt]

theorem rotVec_zero {n : Nat} (v : Fin n → Bool) : rotVec v 0 = v := by
  funext i
  simp [rotVec, shiftIdx_zero]

theorem rotVec_add {n : Nat} (v : Fin n → Bool) (j k : Nat) :
    rotVec (rotVec v j) k = rotVec v (k + j) := by
  funext i
  simp [rotVec, shiftIdx_add]

theorem rotVec_period {n : Nat} (v : Fin n → Bool) : rotVec v n = v := by
  funext i
  simp [rotVec, shiftIdx_period]

theorem rotVec_comm {n : Nat} (v : Fin n → Bool) (j k : Nat) :
    rotVec (rotVec v j) k = rotVec (rotVec v k) j := by
  rw [rotVec_add, rotVec_add, Nat.add_comm]

/-! ## Section 2: Rotation Invariance of Sums, Hamming Weight & Circular Autocorrelation -/

/-- Sum of `f(i)` for `i = 0 .. m - 1` when `m ≤ n`. -/
def sumPrefix {n : Nat} (f : Fin n → Nat) : (m : Nat) → m ≤ n → Nat
  | 0, _ => 0
  | m + 1, h => sumPrefix f m (Nat.le_of_succ_le h) + f ⟨m, h⟩

/-- Total sum over `Fin n`. -/
def sumFin {n : Nat} (f : Fin n → Nat) : Nat :=
  sumPrefix f n (Nat.le_refl n)

theorem sumPrefix_congr {n : Nat} (f g : Fin n → Nat) (hfg : ∀ i, f i = g i) :
    ∀ (m : Nat) (hm : m ≤ n), sumPrefix f m hm = sumPrefix g m hm
  | 0, _ => rfl
  | m + 1, hm => by
      simp [sumPrefix, sumPrefix_congr f g hfg m (Nat.le_of_succ_le hm), hfg]

theorem sumFin_congr {n : Nat} (f g : Fin n → Nat) (hfg : ∀ i, f i = g i) :
    sumFin f = sumFin g :=
  sumPrefix_congr f g hfg n (Nat.le_refl n)

/-- Shifting every index by `+1` on `0 .. m - 1` (for `m < n`) shifts the prefix sum
    by removing `f 0` and adding `f m`. -/
theorem sumPrefix_shift1_aux {n : Nat} (f : Fin n → Nat) :
    ∀ (m : Nat) (hm : m < n),
      f ⟨0, Nat.lt_of_le_of_lt (Nat.zero_le m) hm⟩ +
        sumPrefix (fun i => f (shiftIdx i 1)) m (Nat.le_of_lt hm) =
      sumPrefix f m (Nat.le_of_lt hm) + f ⟨m, hm⟩
  | 0, hm => by
      simp [sumPrefix]
  | m + 1, hm => by
      have hm_lt : m < n := Nat.lt_of_succ_lt hm
      have ih := sumPrefix_shift1_aux f m hm_lt
      have hshift : shiftIdx ⟨m, hm_lt⟩ 1 = ⟨m + 1, hm⟩ := by
        apply Fin.ext
        simp [shiftIdx, Nat.mod_eq_of_lt hm]
      simp only [sumPrefix, hshift]
      omega

/-- Exact cyclic shift invariance of `sumFin` by `+1`. -/
theorem sumFin_shift1 {n : Nat} (f : Fin n → Nat) :
    sumFin (fun i => f (shiftIdx i 1)) = sumFin f := by
  cases n with
  | zero => rfl
  | succ m =>
      have hm_lt : m < m + 1 := Nat.lt_succ_self m
      have haux := sumPrefix_shift1_aux f m hm_lt
      have hwrap : shiftIdx ⟨m, hm_lt⟩ 1 = ⟨0, Nat.zero_lt_succ m⟩ := by
        apply Fin.ext
        simp [shiftIdx, Nat.mod_self]
      change sumPrefix (fun i => f (shiftIdx i 1)) m (Nat.le_of_lt hm_lt) +
          f (shiftIdx ⟨m, hm_lt⟩ 1) =
        sumPrefix f m (Nat.le_of_lt hm_lt) + f ⟨m, hm_lt⟩
      rw [hwrap]
      omega

/-- Exact cyclic shift invariance of `sumFin` by any `k : Nat`. -/
theorem sumFin_shift {n : Nat} (f : Fin n → Nat) (k : Nat) :
    sumFin (fun i => f (shiftIdx i k)) = sumFin f := by
  induction k with
  | zero =>
      apply sumFin_congr
      intro i
      rw [shiftIdx_zero]
  | succ k ih =>
      have hstep :
          sumFin (fun i => f (shiftIdx i (k + 1))) =
          sumFin (fun i => (fun j => f (shiftIdx j k)) (shiftIdx i 1)) := by
        apply sumFin_congr
        intro i
        show f (shiftIdx i (k + 1)) = f (shiftIdx (shiftIdx i 1) k)
        rw [shiftIdx_add, Nat.add_comm 1 k]
      rw [hstep]
      have h1 := sumFin_shift1 (fun j => f (shiftIdx j k))
      rw [h1, ih]

/-- Indicator `Bool → Nat`. -/
def b2n (b : Bool) : Nat := if b then 1 else 0

/-- Normal-basis Hamming weight `HW(v) = sum_i v_i`. -/
def hammingWeight {n : Nat} (v : Fin n → Bool) : Nat :=
  sumFin (fun i => b2n (v i))

/-- Circular lag-`d` autocorrelation `A_d(v) = sum_i v_i * v_{(i+d) mod n}` (IDEA-20261015-2d8e5a). -/
def circAutocorr {n : Nat} (v : Fin n → Bool) (d : Nat) : Nat :=
  sumFin (fun i => b2n (v i && v (shiftIdx i d)))

/-- Exact rotation invariance of Hamming weight under any Frobenius power `k`. -/
theorem hammingWeight_rot {n : Nat} (v : Fin n → Bool) (k : Nat) :
    hammingWeight (rotVec v k) = hammingWeight v := by
  exact sumFin_shift (fun i => b2n (v i)) k

/-- Exact rotation invariance of lag-`d` circular autocorrelation under any Frobenius power `k`. -/
theorem circAutocorr_rot {n : Nat} (v : Fin n → Bool) (d k : Nat) :
    circAutocorr (rotVec v k) d = circAutocorr v d := by
  have h1 :
      circAutocorr (rotVec v k) d =
      sumFin (fun i => (fun j => b2n (v j && v (shiftIdx j d))) (shiftIdx i k)) := by
    apply sumFin_congr
    intro i
    simp [rotVec, shiftIdx_add, Nat.add_comm k d]
  rw [h1]
  exact sumFin_shift (fun j => b2n (v j && v (shiftIdx j d))) k

/-- Any key function factored through `(HW, A_1, A_2, A_3)` is exactly rotation-invariant. -/
def polyKeyOf {n : Nat} {α : Type} (mix : Nat → Nat → Nat → Nat → α) (v : Fin n → Bool) : α :=
  mix (hammingWeight v) (circAutocorr v 1) (circAutocorr v 2) (circAutocorr v 3)

theorem polyKeyOf_rot {n : Nat} {α : Type} (mix : Nat → Nat → Nat → Nat → α)
    (v : Fin n → Bool) (k : Nat) :
    polyKeyOf mix (rotVec v k) = polyKeyOf mix v := by
  simp [polyKeyOf, hammingWeight_rot, circAutocorr_rot]

theorem hammingWeight_le_n {n : Nat} (v : Fin n → Bool) : hammingWeight v ≤ n := by
  suffices ∀ (m : Nat) (hm : m ≤ n), sumPrefix (fun i => b2n (v i)) m hm ≤ m from
    this n (Nat.le_refl n)
  intro m hm
  induction m with
  | zero => exact Nat.le_refl 0
  | succ m ih =>
      have h1 := ih (Nat.le_of_succ_le hm)
      have h2 : b2n (v ⟨m, hm⟩) ≤ 1 := by
        cases v ⟨m, hm⟩ <;> simp [b2n]
      simp only [sumPrefix]
      omega

theorem circAutocorr_le_hammingWeight {n : Nat} (v : Fin n → Bool) (d : Nat) :
    circAutocorr v d ≤ hammingWeight v := by
  suffices ∀ (m : Nat) (hm : m ≤ n),
      sumPrefix (fun i => b2n (v i && v (shiftIdx i d))) m hm ≤
      sumPrefix (fun i => b2n (v i)) m hm from
    this n (Nat.le_refl n)
  intro m hm
  induction m with
  | zero => exact Nat.le_refl 0
  | succ m ih =>
      have h1 := ih (Nat.le_of_succ_le hm)
      have h2 : b2n (v ⟨m, hm⟩ && v (shiftIdx ⟨m, hm⟩ d)) ≤ b2n (v ⟨m, hm⟩) := by
        cases v ⟨m, hm⟩ <;> cases v (shiftIdx ⟨m, hm⟩ d) <;> simp [b2n]
      simp only [sumPrefix]
      omega

theorem circAutocorr_zero {n : Nat} (v : Fin n → Bool) :
    circAutocorr v 0 = hammingWeight v := by
  apply sumFin_congr
  intro i
  rw [shiftIdx_zero]
  cases v i <;> rfl

/-! ## Section 3: Abstract Koblitz Group with Frobenius Automorphism & Equivariant Walks -/

/-- An abelian group equipped with a Frobenius automorphism `tau` of period `n`. -/
structure KoblitzGroup (G : Type) (n : Nat) where
  add : G → G → G
  neg : G → G
  tau : G → G
  add_neg : ∀ x y, neg (add x y) = add (neg x) (neg y)
  neg_neg : ∀ x, neg (neg x) = x
  tau_add : ∀ x y, tau (add x y) = add (tau x) (tau y)
  tau_neg : ∀ x, tau (neg x) = neg (tau x)
  tau_period : ∀ x, Nat.repeat tau n x = x

/-- Signed action `(-1)^s · P`. -/
def signAct {G : Type} {n : Nat} (K : KoblitzGroup G n) (s : Bool) (P : G) : G :=
  if s then K.neg P else P

theorem signAct_false {G : Type} {n : Nat} (K : KoblitzGroup G n) (P : G) :
    signAct K false P = P := rfl

theorem signAct_true {G : Type} {n : Nat} (K : KoblitzGroup G n) (P : G) :
    signAct K true P = K.neg P := rfl

theorem signAct_neg {G : Type} {n : Nat} (K : KoblitzGroup G n) (s : Bool) (P : G) :
    signAct K s (K.neg P) = K.neg (signAct K s P) := by
  cases s <;> simp [signAct]

theorem signAct_flip {G : Type} {n : Nat} (K : KoblitzGroup G n) (s : Bool) (P : G) :
    signAct K (!s) P = K.neg (signAct K s P) := by
  cases s <;> simp [signAct, K.neg_neg]

theorem tau_repeat_add {G : Type} {n : Nat} (K : KoblitzGroup G n) (j : Nat) (x y : G) :
    Nat.repeat K.tau j (K.add x y) = K.add (Nat.repeat K.tau j x) (Nat.repeat K.tau j y) := by
  induction j with
  | zero => rfl
  | succ j ih => simp [Nat.repeat, ih, K.tau_add]

theorem tau_repeat_neg {G : Type} {n : Nat} (K : KoblitzGroup G n) (j : Nat) (x : G) :
    Nat.repeat K.tau j (K.neg x) = K.neg (Nat.repeat K.tau j x) := by
  induction j with
  | zero => rfl
  | succ j ih => simp [Nat.repeat, ih, K.tau_neg]

theorem tau_repeat_comm_tau {G : Type} {n : Nat} (K : KoblitzGroup G n) (j : Nat) (x : G) :
    Nat.repeat K.tau j (K.tau x) = K.tau (Nat.repeat K.tau j x) := by
  induction j with
  | zero => rfl
  | succ j ih => simp [Nat.repeat, ih]

theorem tau_signAct {G : Type} {n : Nat} (K : KoblitzGroup G n) (s : Bool) (P : G) :
    K.tau (signAct K s P) = signAct K s (K.tau P) := by
  cases s <;> simp [signAct, K.tau_neg]

/-- Bailey sigma step: `f_sigma(P) = P + tau^{j(P)}(P)`. -/
def baileySigmaStep {G : Type} {n : Nat} (K : KoblitzGroup G n) (jFn : G → Nat) (P : G) : G :=
  K.add P (Nat.repeat K.tau (jFn P) P)

/-- Theorem (Bailey Sigma Frobenius Equivariance): if `j(tau P) = j(P)`, then
    `f_sigma(tau P) = tau(f_sigma(P))`. -/
theorem baileySigma_tau_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (jFn : G → Nat) (hj : ∀ P, jFn (K.tau P) = jFn P) (P : G) :
    baileySigmaStep K jFn (K.tau P) = K.tau (baileySigmaStep K jFn P) := by
  simp only [baileySigmaStep, hj, tau_repeat_comm_tau, K.tau_add]

/-- Theorem (Bailey Sigma Negation Equivariance): if `j(-P) = j(P)`, then
    `f_sigma(-P) = -(f_sigma(P))`. -/
theorem baileySigma_neg_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (jFn : G → Nat) (hj : ∀ P, jFn (K.neg P) = jFn P) (P : G) :
    baileySigmaStep K jFn (K.neg P) = K.neg (baileySigmaStep K jFn P) := by
  simp only [baileySigmaStep, hj, tau_repeat_neg, K.add_neg]

/-- Class-signed sigma / rotation-invariant autocorrelation step:
    `f(P) = P + (-1)^{eps(P)} tau^{j(P)}(P)`. -/
def signedSigmaStep {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (jFn : G → Nat) (epsFn : G → Bool) (P : G) : G :=
  K.add P (signAct K (epsFn P) (Nat.repeat K.tau (jFn P) P))

theorem signedSigma_tau_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (jFn : G → Nat) (epsFn : G → Bool)
    (hj : ∀ P, jFn (K.tau P) = jFn P)
    (heps : ∀ P, epsFn (K.tau P) = epsFn P) (P : G) :
    signedSigmaStep K jFn epsFn (K.tau P) = K.tau (signedSigmaStep K jFn epsFn P) := by
  simp only [signedSigmaStep, hj, heps, tau_repeat_comm_tau, tau_signAct, K.tau_add]

theorem signedSigma_neg_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (jFn : G → Nat) (epsFn : G → Bool)
    (hj : ∀ P, jFn (K.neg P) = jFn P)
    (heps : ∀ P, epsFn (K.neg P) = epsFn P) (P : G) :
    signedSigmaStep K jFn epsFn (K.neg P) = K.neg (signedSigmaStep K jFn epsFn P) := by
  simp only [signedSigmaStep, hj, heps, tau_repeat_neg, signAct_neg, K.add_neg]

/-- v3 equivariant Frobenius table walk step: `f_v3(P) = P + (-1)^{eps(P)} tau^{k(P)}(T_{h(P)})`. -/
def v3TableStep {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (hFn : G → Nat) (kFn : G → Nat) (epsFn : G → Bool) (table : Nat → G) (P : G) : G :=
  K.add P (signAct K (epsFn P) (Nat.repeat K.tau (kFn P) (table (hFn P))))

theorem tau_repeat_mod_period {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (k : Nat) (x : G) :
    Nat.repeat K.tau (k % n) x = Nat.repeat K.tau k x := by
  have hdiv : k = n * (k / n) + k % n := (Nat.div_add_mod k n).symm
  have hmul : ∀ q y, Nat.repeat K.tau (n * q) y = y := by
    intro q
    induction q with
    | zero => intro y; rfl
    | succ q ih =>
        intro y
        have hsum : n * (q + 1) = n * q + n := Nat.mul_succ n q
        rw [hsum]
        have hsplit : ∀ a b z, Nat.repeat K.tau (a + b) z =
            Nat.repeat K.tau a (Nat.repeat K.tau b z) := by
          intro a b z
          induction a with
          | zero => simp [Nat.repeat]
          | succ a iha =>
              rw [Nat.succ_add]
              simp [Nat.repeat, iha]
        rw [hsplit, K.tau_period, ih]
  have hsplit : ∀ a b z, Nat.repeat K.tau (a + b) z =
      Nat.repeat K.tau a (Nat.repeat K.tau b z) := by
    intro a b z
    induction a with
    | zero => simp [Nat.repeat]
    | succ a iha =>
        rw [Nat.succ_add]
        simp [Nat.repeat, iha]
  have hr : Nat.repeat K.tau k x = Nat.repeat K.tau (n * (k / n) + k % n) x := by
    rw [← hdiv]
  rw [hr, hsplit, hmul]

/-- Theorem (v3 Table Walk Frobenius Equivariance): if `h` and `eps` are `tau`-invariant
    and `k(tau P) = (k(P) + 1) % n`, then `f_v3(tau P) = tau(f_v3(P))`. -/
theorem v3Table_tau_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (hFn kFn : G → Nat) (epsFn : G → Bool) (table : Nat → G)
    (hh : ∀ P, hFn (K.tau P) = hFn P)
    (hk : ∀ P, kFn (K.tau P) = (kFn P + 1) % n)
    (heps : ∀ P, epsFn (K.tau P) = epsFn P) (P : G) :
    v3TableStep K hFn kFn epsFn table (K.tau P) =
    K.tau (v3TableStep K hFn kFn epsFn table P) := by
  simp only [v3TableStep, hh, hk, heps]
  rw [tau_repeat_mod_period K (kFn P + 1)]
  change K.add (K.tau P) (signAct K (epsFn P) (K.tau (Nat.repeat K.tau (kFn P) (table (hFn P))))) =
    K.tau (K.add P (signAct K (epsFn P) (Nat.repeat K.tau (kFn P) (table (hFn P)))))
  rw [← tau_signAct, ← K.tau_add]

/-- Theorem (v3 Table Walk Negation Equivariance): if `h` and `k` are negation-invariant
    and `eps(-P) = !(eps P)`, then `f_v3(-P) = -(f_v3(P))`. -/
theorem v3Table_neg_equivariant {G : Type} {n : Nat} (K : KoblitzGroup G n)
    (hFn kFn : G → Nat) (epsFn : G → Bool) (table : Nat → G)
    (hh : ∀ P, hFn (K.neg P) = hFn P)
    (hk : ∀ P, kFn (K.neg P) = kFn P)
    (heps : ∀ P, epsFn (K.neg P) = !(epsFn P)) (P : G) :
    v3TableStep K hFn kFn epsFn table (K.neg P) =
    K.neg (v3TableStep K hFn kFn epsFn table P) := by
  simp only [v3TableStep, hh, hk, heps, signAct_flip, K.add_neg]

/-! ## Section 4: Orbit Equivalence & DP-Only Collision Completeness -/

/-- Two points lie in the same `< -1, tau >`-orbit iff `Q = (-1)^s tau^k(P)`. -/
def SameOrbit {G : Type} {n : Nat} (K : KoblitzGroup G n) (P Q : G) : Prop :=
  ∃ (s : Bool) (k : Nat), Q = signAct K s (Nat.repeat K.tau k P)

theorem sameOrbit_refl {G : Type} {n : Nat} (K : KoblitzGroup G n) (P : G) :
    SameOrbit K P P :=
  ⟨false, 0, rfl⟩

/-- Any `< -1, tau >`-equivariant map commutes with `tau^k`. -/
theorem equivariant_tau_repeat {G : Type} {n : Nat} (K : KoblitzGroup G n) (f : G → G)
    (htau : ∀ P, f (K.tau P) = K.tau (f P)) (k : Nat) (P : G) :
    f (Nat.repeat K.tau k P) = Nat.repeat K.tau k (f P) := by
  induction k with
  | zero => rfl
  | succ k ih => simp [Nat.repeat, ih, htau]

/-- Any `< -1, tau >`-equivariant map commutes with `(-1)^s tau^k`. -/
theorem equivariant_orbit_action {G : Type} {n : Nat} (K : KoblitzGroup G n) (f : G → G)
    (htau : ∀ P, f (K.tau P) = K.tau (f P))
    (hneg : ∀ P, f (K.neg P) = K.neg (f P))
    (s : Bool) (k : Nat) (P : G) :
    f (signAct K s (Nat.repeat K.tau k P)) = signAct K s (Nat.repeat K.tau k (f P)) := by
  cases s with
  | false => exact equivariant_tau_repeat K f htau k P
  | true =>
      change f (K.neg (Nat.repeat K.tau k P)) = K.neg (Nat.repeat K.tau k (f P))
      rw [hneg, equivariant_tau_repeat K f htau k P]

/-- Multi-step orbit preservation: `t` iterates of an equivariant walk preserve `< -1, tau >`-orbits. -/
theorem equivariant_iter_action {G : Type} {n : Nat} (K : KoblitzGroup G n) (f : G → G)
    (htau : ∀ P, f (K.tau P) = K.tau (f P))
    (hneg : ∀ P, f (K.neg P) = K.neg (f P))
    (t : Nat) (s : Bool) (k : Nat) (P : G) :
    Nat.repeat f t (signAct K s (Nat.repeat K.tau k P)) =
    signAct K s (Nat.repeat K.tau k (Nat.repeat f t P)) := by
  induction t with
  | zero => rfl
  | succ t ih =>
      simp only [Nat.repeat]
      rw [ih, equivariant_orbit_action K f htau hneg s k]

/-- Theorem (DP-Only Canonicalization Orbit-Collision Completeness):
    If `P_1` and `P_2` enter the same `< -1, tau >`-orbit, then under ANY equivariant walk `f`
    with an orbit-invariant DP predicate `isDP` and orbit-invariant canonicalizer `canon`,
    both trails remain in the same orbit for ALL steps `t`, fire `isDP` on the EXACT SAME step `t`,
    and emit the EXACT SAME canonical DP record without any per-step canonicalization. -/
theorem dp_only_collision_completeness {G : Type} {n : Nat} {α : Type}
    (K : KoblitzGroup G n) (f : G → G) (isDP : G → Bool) (canon : G → α)
    (htau : ∀ P, f (K.tau P) = K.tau (f P))
    (hneg : ∀ P, f (K.neg P) = K.neg (f P))
    (hdp_tau : ∀ P, isDP (K.tau P) = isDP P)
    (hdp_neg : ∀ P, isDP (K.neg P) = isDP P)
    (hcan_tau : ∀ P, canon (K.tau P) = canon P)
    (hcan_neg : ∀ P, canon (K.neg P) = canon P)
    (P1 P2 : G) (horb : SameOrbit K P1 P2) (t : Nat) :
    SameOrbit K (Nat.repeat f t P1) (Nat.repeat f t P2) ∧
    isDP (Nat.repeat f t P2) = isDP (Nat.repeat f t P1) ∧
    canon (Nat.repeat f t P2) = canon (Nat.repeat f t P1) := by
  rcases horb with ⟨s, k, rfl⟩
  have hiter := equivariant_iter_action K f htau hneg t s k P1
  have hdp_k : ∀ m Q, isDP (Nat.repeat K.tau m Q) = isDP Q := by
    intro m Q
    induction m with
    | zero => rfl
    | succ m ih => simp [Nat.repeat, hdp_tau, ih]
  have hcan_k : ∀ m Q, canon (Nat.repeat K.tau m Q) = canon Q := by
    intro m Q
    induction m with
    | zero => rfl
    | succ m ih => simp [Nat.repeat, hcan_tau, ih]
  refine ⟨⟨s, k, hiter⟩, ?_, ?_⟩
  · rw [hiter]
    cases s <;> simp [signAct, hdp_neg, hdp_k]
  · rw [hiter]
    cases s <;> simp [signAct, hcan_neg, hcan_k]

/-! ## Section 5: ECC2K-130 Automorphism-Orbit Size & `Omega(sqrt(r))` Constant-Factor Bound -/

/-- Exact orbit size `|<-1, tau>| = 2 * n` on a Koblitz curve over `F_{2^n}`. -/
def koblitzOrbitSize (n : Nat) : Nat := 2 * n

theorem ecc2k130_orbit_size : koblitzOrbitSize 131 = 262 := rfl
theorem koblitz_n23_orbit_size : koblitzOrbitSize 23 = 46 := rfl
theorem koblitz_n29_orbit_size : koblitzOrbitSize 29 = 58 := rfl
theorem koblitz_n37_orbit_size : koblitzOrbitSize 37 = 74 := rfl
theorem koblitz_n43_orbit_size : koblitzOrbitSize 43 = 86 := rfl

/-- The square-root speedup factor `sqrt(262)` is bounded strictly between `16` and `17`
    (constant factor only, leaving ECDLP strictly `Omega(sqrt(r))`). -/
theorem ecc2k130_sqrt_orbit_bounds :
    16 * 16 < koblitzOrbitSize 131 ∧ koblitzOrbitSize 131 < 17 * 17 := by
  decide

/-- Quotienting a search space of size `r` by an orbit of fixed size `O = 2n`
    scales the squared birthday work by exactly `1 / (2n)`, preserving `Omega(sqrt(r))`:
    if `T^2 * (2n) ≥ r`, then `(17 * T)^2 ≥ r` for `ECC2K-130`. -/
theorem ecc2k130_preserves_omega_sqrt (T r : Nat)
    (hwork : T * T * koblitzOrbitSize 131 ≥ r) :
    (17 * T) * (17 * T) ≥ r := by
  have h262 : koblitzOrbitSize 131 ≤ 17 * 17 := by decide
  have h1 : T * T * koblitzOrbitSize 131 ≤ T * T * (17 * 17) :=
    Nat.mul_le_mul_left (T * T) h262
  have h2 : T * T * (17 * 17) = (17 * T) * (17 * T) := by
    calc
      T * T * (17 * 17) = T * (T * (17 * 17)) := Nat.mul_assoc T T (17 * 17)
      _ = T * ((T * 17) * 17) := by rw [Nat.mul_assoc T 17 17]
      _ = T * ((17 * T) * 17) := by rw [Nat.mul_comm T 17]
      _ = (T * (17 * T)) * 17 := (Nat.mul_assoc T (17 * T) 17).symm
      _ = 17 * (T * (17 * T)) := Nat.mul_comm _ 17
      _ = (17 * T) * (17 * T) := (Nat.mul_assoc 17 T (17 * T)).symm
  omega

/-! ## Section 6: DP Amortization & Montgomery Batch-Inversion Cost Identities -/

/-- Total cost of `D` steps under per-step canonicalization vs DP-only canonicalization
    (one canonicalization every `D` steps). -/
def costPerStepCanonBlock (cStep cCanon D : Nat) : Nat := D * (cStep + cCanon)
def costDpOnlyBlock (cStep cCanon D : Nat) : Nat := D * cStep + cCanon

/-- Exact savings of DP-only canonicalization over a block of `D` steps: `(D - 1) * cCanon`. -/
theorem dp_only_block_savings (cStep cCanon D : Nat) (hD : 1 ≤ D) :
    costPerStepCanonBlock cStep cCanon D =
    costDpOnlyBlock cStep cCanon D + (D - 1) * cCanon := by
  unfold costPerStepCanonBlock costDpOnlyBlock
  have h1 : D * (cStep + cCanon) = D * cStep + D * cCanon := Nat.mul_add D cStep cCanon
  have h2 : D * cCanon = cCanon + (D - 1) * cCanon := by
    calc
      D * cCanon = (1 + (D - 1)) * cCanon := by
        have hD1 : D = 1 + (D - 1) := by omega
        rw [← hD1]
      _ = 1 * cCanon + (D - 1) * cCanon := Nat.add_mul 1 (D - 1) cCanon
      _ = cCanon + (D - 1) * cCanon := by rw [Nat.one_mul]
  omega

/-- Strict dominance: for any `D ≥ 2` and `cCanon ≥ 1`, DP-only is strictly cheaper than per-step. -/
theorem dp_only_strictly_cheaper (cStep cCanon D : Nat) (hD : 2 ≤ D) (hc : 1 ≤ cCanon) :
    costDpOnlyBlock cStep cCanon D < costPerStepCanonBlock cStep cCanon D := by
  rw [dp_only_block_savings cStep cCanon D (by omega)]
  have hpos : 0 < (D - 1) * cCanon := Nat.mul_pos (by omega) hc
  omega

/-- Exact asymptotic amortization (`c_canon / D -> 0` as `D -> ∞`):
    for every inverse precision `M ≥ 1`, choosing `D ≥ M * cCanon` makes the amortized
    canonicalization overhead per step `≤ 1 / M` (i.e. `M * cCanon ≤ D`). -/
theorem dp_amortization_limit (cCanon M : Nat) :
    ∃ D0 : Nat, ∀ D : Nat, D0 ≤ D → M * cCanon ≤ D :=
  ⟨M * cCanon, fun _ h => h⟩

/-- Concrete ECC2K-130 DP rate `D = 2^16 = 65536`: even if `cCanon = 20` fmul-equivalents,
    amortized overhead is `< 1 / 3000` fmul per step. -/
theorem ecc2k130_dp16_overhead_negligible :
    3000 * 20 < 2 ^ 16 := by
  decide

/-- Montgomery simultaneous inversion across `W` lanes costs `3*(W-1) + invCost` multiplications
    vs `W * invCost` unbatched. -/
def montBatchInvMulCost (W invCost : Nat) : Nat := 3 * (W - 1) + invCost
def unbatchedInvMulCost (W invCost : Nat) : Nat := W * invCost

/-- For `invCost ≥ 4` (Itoh–Tsujii on `F_{2^131}` has `invCost = 8`), batching `W ≥ 2` lanes
    is strictly cheaper than unbatched inversion. -/
theorem mont_batch_strictly_cheaper (W invCost : Nat) (hW : 2 ≤ W) (hi : 4 ≤ invCost) :
    montBatchInvMulCost W invCost < unbatchedInvMulCost W invCost := by
  unfold montBatchInvMulCost unbatchedInvMulCost
  have h2 : W * invCost = (W - 1) * invCost + invCost := by
    calc
      W * invCost = ((W - 1) + 1) * invCost := by
        have h1 : W = (W - 1) + 1 := by omega
        rw [← h1]
      _ = (W - 1) * invCost + 1 * invCost := Nat.add_mul (W - 1) 1 invCost
      _ = (W - 1) * invCost + invCost := by rw [Nat.one_mul]
  have h3 : 3 * (W - 1) < (W - 1) * invCost := by
    have h4 : (W - 1) * 3 < (W - 1) * invCost :=
      Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    rw [Nat.mul_comm] at h4
    exact h4
  omega

/-- Concrete `W = 64`, `invCost = 8` (`ECC2K-130`): total batch cost is `197` muls for `64` lanes
    (`+ 2*64 = 128` point-add muls = `325` muls total, vs `64 * 10 = 640` unbatched). -/
theorem ecc2k130_w64_mul_budget :
    montBatchInvMulCost 64 8 = 197 ∧
    montBatchInvMulCost 64 8 + 2 * 64 = 325 ∧
    325 < 64 * 10 := by
  decide

/-! ## Section 7: Prime-Field `Fp64` Branch-Free Conditional-Select Equivalence -/

/-- Branch-free conditional select modeled over `Nat`. -/
def cselect (cond : Bool) (a b : Nat) : Nat :=
  match cond with
  | true => a
  | false => b

theorem cselect_true (a b : Nat) : cselect true a b = a := rfl
theorem cselect_false (a b : Nat) : cselect false a b = b := rfl

/-- Branching vs branch-free modular addition on `[0, p)`. -/
def fpAddBranching (p a b : Nat) : Nat :=
  if a + b ≥ p then a + b - p else a + b

def fpAddBranchFree (p a b : Nat) : Nat :=
  cselect (decide (a + b ≥ p)) (a + b - p) (a + b)

theorem fpAdd_branchfree_eq_branching (p a b : Nat) :
    fpAddBranchFree p a b = fpAddBranching p a b := by
  unfold fpAddBranchFree fpAddBranching cselect
  by_cases h : a + b ≥ p <;> simp [h]

/-- Branching vs branch-free modular subtraction on `[0, p)`. -/
def fpSubBranching (p a b : Nat) : Nat :=
  if a ≥ b then a - b else a + p - b

def fpSubBranchFree (p a b : Nat) : Nat :=
  cselect (decide (a ≥ b)) (a - b) (a + p - b)

theorem fpSub_branchfree_eq_branching (p a b : Nat) :
    fpSubBranchFree p a b = fpSubBranching p a b := by
  unfold fpSubBranchFree fpSubBranching cselect
  by_cases h : a ≥ b <;> simp [h]

/-- Branching vs branch-free negation-class `y` canonicalization `min(y, p - y)`. -/
def negCanonBranching (p y : Nat) : Nat :=
  if 2 * y > p then p - y else y

def negCanonBranchFree (p y : Nat) : Nat :=
  cselect (decide (2 * y > p)) (p - y) y

theorem negCanon_branchfree_eq_branching (p y : Nat) :
    negCanonBranchFree p y = negCanonBranching p y := by
  unfold negCanonBranchFree negCanonBranching cselect
  by_cases h : 2 * y > p <;> simp [h]

/-- Equal step functions generate identical walk trajectories at every step `t`,
    preserving collision steps and `Omega(sqrt(N))` identically. -/
theorem identical_step_preserves_trajectory {α : Type} (f g : α → α)
    (hfg : ∀ x, f x = g x) (t : Nat) (x : α) :
    Nat.repeat f t x = Nat.repeat g t x := by
  induction t with
  | zero => rfl
  | succ t ih => simp [Nat.repeat, ih, hfg]

end RhoNativeCanonSigma
