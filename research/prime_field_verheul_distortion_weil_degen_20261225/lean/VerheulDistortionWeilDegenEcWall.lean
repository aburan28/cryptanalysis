/-
  Wave 94C (`PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225`, `EXP-PWPD-001`)
  Zero-dependency Core Lean 4 (`v4.34.1`) constructive formalization of:
    1. Exact Bilinear Alternating Pairing Laws & Cyclic Self-Pairing Collapse (`e(P, [k]P) = 1`)
    2. Verheul's Eigenspace Commutation Theorem (`pi o phi = phi o pi` => `e(G, phi(G)) = 1`)
       and Distortion-Map Non-Commutativity Necessity (`e(G, psi(G)) != 1` => `pi o psi != psi o pi`)
    3. Supersingular Anti-Commutation Positive Model (`p = 3 mod 4`, `i^p = -i`) vs
       Ordinary `j = 1728` (`p = 1 mod 4`) and `j = 0` (`p = 1 mod 3`) Commutation Models
    4. Exact Ordinary `k = 2` Hasse Impossibility Theorem (all `p >= 17`),
       `E(F_{p^2})[N] = E(F_p)[N]` Torsion-Rank-1 Wall, and MNT `k = 3` Algebraic Identity
    5. Generic `Omega(sqrt(N))` Square-Root Wall, `|Aut(E)| <= 6` Constant-Factor Ceiling,
       and Exact 256-bit `secp256k1` Verheul / Embedding-Degree / Sqrt-Wall Certifications

  Zero external dependencies. Standard axioms `[propext, Quot.sound]` only.
-/

namespace VerheulDistortionWeilDegenEcWall

-- ============================================================================
-- Section 1: Abstract Alternating Bilinear Pairings & Cyclic Collapse
-- ============================================================================

structure MultMonoid (T : Type) where
  one : T
  mul : T → T → T
  mul_one : ∀ x, mul x one = x
  one_mul : ∀ x, mul one x = x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)

def mpow {T : Type} (M : MultMonoid T) (x : T) : Nat → T
  | 0 => M.one
  | n + 1 => M.mul (mpow M x n) x

theorem mpow_zero {T : Type} (M : MultMonoid T) (x : T) :
    mpow M x 0 = M.one := rfl

theorem mpow_succ {T : Type} (M : MultMonoid T) (x : T) (n : Nat) :
    mpow M x (n + 1) = M.mul (mpow M x n) x := rfl

theorem mpow_one {T : Type} (M : MultMonoid T) (x : T) :
    mpow M x 1 = x := by
  simp [mpow, M.one_mul]

theorem mpow_one_base {T : Type} (M : MultMonoid T) :
    ∀ n : Nat, mpow M M.one n = M.one
  | 0 => rfl
  | n + 1 => by
    simp [mpow, mpow_one_base M n, M.mul_one]

theorem mpow_add {T : Type} (M : MultMonoid T) (x : T) (a : Nat) :
    ∀ b : Nat, mpow M x (a + b) = M.mul (mpow M x a) (mpow M x b)
  | 0 => by simp [mpow, M.mul_one]
  | b + 1 => by
    rw [Nat.add_succ, mpow_succ, mpow_add M x a b, mpow_succ, M.mul_assoc]

theorem mpow_mul {T : Type} (M : MultMonoid T) (x : T) (a : Nat) :
    ∀ b : Nat, mpow M x (a * b) = mpow M (mpow M x a) b
  | 0 => by simp [mpow]
  | b + 1 => by
    rw [Nat.mul_succ, mpow_add, mpow_mul M x a b, mpow_succ]

theorem mpow_comm_mul {T : Type} (M : MultMonoid T) (x : T) (a b : Nat) :
    mpow M (mpow M x a) b = mpow M (mpow M x b) a := by
  rw [← mpow_mul, ← mpow_mul, Nat.mul_comm]

theorem mpow_two {T : Type} (M : MultMonoid T) (x : T) :
    mpow M x 2 = M.mul x x := by
  simp [mpow, M.one_mul]

theorem mpow_three {T : Type} (M : MultMonoid T) (x : T) :
    mpow M x 3 = M.mul (M.mul x x) x := by
  simp [mpow, M.one_mul]

structure AddMonoid (G : Type) where
  zero : G
  add : G → G → G
  add_zero : ∀ x, add x zero = x
  zero_add : ∀ x, add zero x = x
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)

def smul {G : Type} (A : AddMonoid G) : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (smul A n x) x

theorem smul_zero_nat {G : Type} (A : AddMonoid G) (x : G) :
    smul A 0 x = A.zero := rfl

theorem smul_succ {G : Type} (A : AddMonoid G) (n : Nat) (x : G) :
    smul A (n + 1) x = A.add (smul A n x) x := rfl

theorem smul_one {G : Type} (A : AddMonoid G) (x : G) :
    smul A 1 x = x := by
  simp [smul, A.zero_add]

theorem smul_zero_elem {G : Type} (A : AddMonoid G) :
    ∀ n : Nat, smul A n A.zero = A.zero
  | 0 => rfl
  | n + 1 => by
    simp [smul, smul_zero_elem A n, A.add_zero]

theorem smul_add_nat {G : Type} (A : AddMonoid G) (a : Nat) (x : G) :
    ∀ b : Nat, smul A (a + b) x = A.add (smul A a x) (smul A b x)
  | 0 => by simp [smul, A.add_zero]
  | b + 1 => by
    rw [Nat.add_succ, smul_succ, smul_add_nat A a x b, smul_succ, A.add_assoc]

theorem smul_mul_nat {G : Type} (A : AddMonoid G) (a : Nat) (x : G) :
    ∀ b : Nat, smul A (a * b) x = smul A b (smul A a x)
  | 0 => by simp [smul]
  | b + 1 => by
    rw [Nat.mul_succ, smul_add_nat, smul_mul_nat A a x b, smul_succ]

theorem smul_comm_nat {G : Type} (A : AddMonoid G) (a b : Nat) (x : G) :
    smul A b (smul A a x) = smul A a (smul A b x) := by
  rw [← smul_mul_nat, ← smul_mul_nat, Nat.mul_comm]

theorem smul_two {G : Type} (A : AddMonoid G) (x : G) :
    smul A 2 x = A.add x x := by
  simp [smul, A.zero_add]

structure AlternatingBilinearPairing (G T : Type) where
  A : AddMonoid G
  M : MultMonoid T
  e : G → G → T
  bilin_left : ∀ P1 P2 Q, e (A.add P1 P2) Q = M.mul (e P1 Q) (e P2 Q)
  bilin_right : ∀ P Q1 Q2, e P (A.add Q1 Q2) = M.mul (e P Q1) (e P Q2)
  left_zero : ∀ Q, e A.zero Q = M.one
  right_zero : ∀ P, e P A.zero = M.one
  alt : ∀ P, e P P = M.one

theorem pairing_left_zero {G T : Type} (B : AlternatingBilinearPairing G T) (Q : G) :
    B.e B.A.zero Q = B.M.one := B.left_zero Q

theorem pairing_right_zero {G T : Type} (B : AlternatingBilinearPairing G T) (P : G) :
    B.e P B.A.zero = B.M.one := B.right_zero P

theorem pairing_alt {G T : Type} (B : AlternatingBilinearPairing G T) (P : G) :
    B.e P P = B.M.one := B.alt P

theorem pairing_left_smul {G T : Type} (B : AlternatingBilinearPairing G T) (P Q : G) :
    ∀ k : Nat, B.e (smul B.A k P) Q = mpow B.M (B.e P Q) k
  | 0 => by simp [smul, mpow, B.left_zero]
  | k + 1 => by
    rw [smul_succ, B.bilin_left, pairing_left_smul B P Q k, mpow_succ]

theorem pairing_right_smul {G T : Type} (B : AlternatingBilinearPairing G T) (P Q : G) :
    ∀ k : Nat, B.e P (smul B.A k Q) = mpow B.M (B.e P Q) k
  | 0 => by simp [smul, mpow, B.right_zero]
  | k + 1 => by
    rw [smul_succ, B.bilin_right, pairing_right_smul B P Q k, mpow_succ]

theorem pairing_bilin_smul {G T : Type} (B : AlternatingBilinearPairing G T)
    (a b : Nat) (P Q : G) :
    B.e (smul B.A a P) (smul B.A b Q) = mpow B.M (B.e P Q) (a * b) := by
  rw [pairing_left_smul, pairing_right_smul, mpow_comm_mul, ← mpow_mul]

theorem pairing_self_smul_right {G T : Type} (B : AlternatingBilinearPairing G T)
    (P : G) (k : Nat) :
    B.e P (smul B.A k P) = B.M.one := by
  rw [pairing_right_smul, B.alt, mpow_one_base]

theorem pairing_self_smul_left {G T : Type} (B : AlternatingBilinearPairing G T)
    (P : G) (k : Nat) :
    B.e (smul B.A k P) P = B.M.one := by
  rw [pairing_left_smul, B.alt, mpow_one_base]

theorem pairing_self_smul_both {G T : Type} (B : AlternatingBilinearPairing G T)
    (P : G) (a b : Nat) :
    B.e (smul B.A a P) (smul B.A b P) = B.M.one := by
  rw [pairing_bilin_smul, B.alt, mpow_one_base]

theorem pairing_endo_eigen_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (phi : G → G) (P : G) (lam : Nat) (h : phi P = smul B.A lam P) :
    B.e P (phi P) = B.M.one := by
  rw [h, pairing_self_smul_right]

theorem pairing_endo_eigen_collapse_left {G T : Type} (B : AlternatingBilinearPairing G T)
    (phi : G → G) (P : G) (lam : Nat) (h : phi P = smul B.A lam P) :
    B.e (phi P) P = B.M.one := by
  rw [h, pairing_self_smul_left]

theorem pairing_endo_eigen_scaled_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (phi : G → G) (G0 : G) (a b lam : Nat)
    (h1 : phi (smul B.A b G0) = smul B.A lam (smul B.A b G0)) :
    B.e (smul B.A a G0) (phi (smul B.A b G0)) = B.M.one := by
  rw [h1, ← smul_mul_nat, pairing_self_smul_both]

theorem pairing_cyclic_subgroup_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (G0 P Q : G) (hP : ∃ a, P = smul B.A a G0) (hQ : ∃ b, Q = smul B.A b G0) :
    B.e P Q = B.M.one := by
  rcases hP with ⟨a, rfl⟩
  rcases hQ with ⟨b, rfl⟩
  exact pairing_self_smul_both B G0 a b

theorem pairing_nondeg_escapes_cyclic {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (hne : B.e P Q ≠ B.M.one) :
    ∀ k : Nat, Q ≠ smul B.A k P := by
  intro k hk
  apply hne
  rw [hk, pairing_self_smul_right]

theorem pairing_nondeg_escapes_left_cyclic {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (hne : B.e P Q ≠ B.M.one) :
    ∀ k : Nat, P ≠ smul B.A k Q := by
  intro k hk
  apply hne
  rw [hk, pairing_self_smul_left]

theorem pairing_nondeg_implies_distinct {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (hne : B.e P Q ≠ B.M.one) :
    P ≠ Q := by
  intro heq
  apply hne
  rw [heq, B.alt]

theorem pairing_nondeg_implies_nonzero_left {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (hne : B.e P Q ≠ B.M.one) :
    P ≠ B.A.zero := by
  intro hz
  apply hne
  rw [hz, B.left_zero]

theorem pairing_nondeg_implies_nonzero_right {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (hne : B.e P Q ≠ B.M.one) :
    Q ≠ B.A.zero := by
  intro hz
  apply hne
  rw [hz, B.right_zero]

theorem pairing_skew_product_one {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) :
    B.M.mul (B.e P Q) (B.e Q P) = B.M.one := by
  have h := B.alt (B.A.add P Q)
  rw [B.bilin_left, B.bilin_right, B.bilin_right, B.alt, B.alt, B.M.one_mul, B.M.mul_one] at h
  exact h

theorem pairing_torsion_order_bound {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (N : Nat) (hN : smul B.A N P = B.A.zero) :
    mpow B.M (B.e P Q) N = B.M.one := by
  rw [← pairing_left_smul, hN, B.left_zero]

theorem pairing_torsion_order_bound_right {G T : Type} (B : AlternatingBilinearPairing G T)
    (P Q : G) (N : Nat) (hN : smul B.A N Q = B.A.zero) :
    mpow B.M (B.e P Q) N = B.M.one := by
  rw [← pairing_right_smul, hN, B.right_zero]

theorem pairing_dlog_transfer_homomorphism {G T : Type} (B : AlternatingBilinearPairing G T)
    (G0 psiG : G) (k : Nat) :
    B.e (smul B.A k G0) psiG = mpow B.M (B.e G0 psiG) k :=
  pairing_left_smul B G0 psiG k

theorem pairing_dlog_transfer_right_homomorphism {G T : Type} (B : AlternatingBilinearPairing G T)
    (G0 psiG : G) (k : Nat) :
    B.e G0 (smul B.A k psiG) = mpow B.M (B.e G0 psiG) k :=
  pairing_right_smul B G0 psiG k

-- ============================================================================
-- Section 2: Verheul's Eigenspace Commutation Theorem & Distortion Obstruction
-- ============================================================================

def IsFrobFixed {G : Type} (frob : G → G) (P : G) : Prop :=
  frob P = P

def CommutesWith {G : Type} (frob phi : G → G) : Prop :=
  ∀ X, frob (phi X) = phi (frob X)

def Iter {G : Type} (f : G → G) : Nat → G → G
  | 0, x => x
  | n + 1, x => f (Iter f n x)

theorem iter_zero {G : Type} (f : G → G) (x : G) :
    Iter f 0 x = x := rfl

theorem iter_succ {G : Type} (f : G → G) (n : Nat) (x : G) :
    Iter f (n + 1) x = f (Iter f n x) := rfl

theorem iter_one {G : Type} (f : G → G) (x : G) :
    Iter f 1 x = f x := rfl

theorem commutes_refl {G : Type} (frob : G → G) :
    CommutesWith frob frob := fun _ => rfl

theorem commutes_id {G : Type} (frob : G → G) :
    CommutesWith frob id := fun _ => rfl

theorem commutes_comp {G : Type} (frob phi1 phi2 : G → G)
    (h1 : CommutesWith frob phi1) (h2 : CommutesWith frob phi2) :
    CommutesWith frob (fun x => phi1 (phi2 x)) := by
  intro x
  rw [h1, h2]

theorem commutes_iter {G : Type} (frob phi : G → G) (h : CommutesWith frob phi) :
    ∀ n : Nat, CommutesWith frob (Iter phi n)
  | 0 => fun _ => rfl
  | n + 1 => fun x => by
    simp only [Iter]
    rw [h, commutes_iter frob phi h n]

theorem verheul_preserves_frob_fixed {G : Type} (frob phi : G → G) (P : G)
    (hcomm : CommutesWith frob phi) (hfix : IsFrobFixed frob P) :
    IsFrobFixed frob (phi P) := by
  unfold IsFrobFixed at *
  rw [hcomm, hfix]

theorem verheul_iter_preserves_frob_fixed {G : Type} (frob phi : G → G) (P : G)
    (hcomm : CommutesWith frob phi) (hfix : IsFrobFixed frob P) (n : Nat) :
    IsFrobFixed frob (Iter phi n P) :=
  verheul_preserves_frob_fixed frob (Iter phi n) P (commutes_iter frob phi hcomm n) hfix

theorem verheul_comp_preserves_frob_fixed {G : Type} (frob phi1 phi2 : G → G) (P : G)
    (h1 : CommutesWith frob phi1) (h2 : CommutesWith frob phi2) (hfix : IsFrobFixed frob P) :
    IsFrobFixed frob (phi1 (phi2 P)) :=
  verheul_preserves_frob_fixed frob (fun x => phi1 (phi2 x)) P (commutes_comp frob phi1 phi2 h1 h2) hfix

theorem frob_fixed_add_closed {G : Type} (A : AddMonoid G) (frob : G → G)
    (hadd : ∀ X Y, frob (A.add X Y) = A.add (frob X) (frob Y))
    (P Q : G) (hP : IsFrobFixed frob P) (hQ : IsFrobFixed frob Q) :
    IsFrobFixed frob (A.add P Q) := by
  unfold IsFrobFixed at *
  rw [hadd, hP, hQ]

theorem frob_fixed_smul_closed {G : Type} (A : AddMonoid G) (frob : G → G)
    (hzero : frob A.zero = A.zero)
    (hadd : ∀ X Y, frob (A.add X Y) = A.add (frob X) (frob Y))
    (P : G) (hP : IsFrobFixed frob P) :
    ∀ k : Nat, IsFrobFixed frob (smul A k P)
  | 0 => hzero
  | k + 1 => frob_fixed_add_closed A frob hadd (smul A k P) P
      (frob_fixed_smul_closed A frob hzero hadd P hP k) hP

/-- Cyclic Frobenius-fixed subgroup G_1 = E(F_p)[N] = <G0>. -/
def CyclicFrobFixed {G : Type} (A : AddMonoid G) (frob : G → G) (G0 : G) : Prop :=
  IsFrobFixed frob G0 ∧ ∀ X, IsFrobFixed frob X → ∃ k : Nat, X = smul A k G0

/-- Verheul's Eigenvalue Theorem: any endomorphism commuting with Frobenius acts as a scalar [lambda] on G_1. -/
theorem verheul_endo_is_scalar_on_G1 {G : Type} (A : AddMonoid G) (frob phi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed A frob G0) (hcomm : CommutesWith frob phi) :
    ∃ lam : Nat, phi G0 = smul A lam G0 :=
  hcyc.2 (phi G0) (verheul_preserves_frob_fixed frob phi G0 hcomm hcyc.1)

/-- Verheul's Theorem (2001) — Exact Self-Pairing Collapse on Ordinary E(F_p):
    Every endomorphism commuting with Frobenius collapses e_N(G, phi(G)) = 1 identically. -/
theorem verheul_self_pairing_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0) (hcomm : CommutesWith frob phi) :
    B.e G0 (phi G0) = B.M.one := by
  rcases verheul_endo_is_scalar_on_G1 B.A frob phi G0 hcyc hcomm with ⟨lam, hlam⟩
  exact pairing_endo_eigen_collapse B phi G0 lam hlam

theorem verheul_self_pairing_collapse_left {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0) (hcomm : CommutesWith frob phi) :
    B.e (phi G0) G0 = B.M.one := by
  rcases verheul_endo_is_scalar_on_G1 B.A frob phi G0 hcyc hcomm with ⟨lam, hlam⟩
  exact pairing_endo_eigen_collapse_left B phi G0 lam hlam

theorem verheul_any_two_frob_fixed_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob : G → G) (G0 P Q : G)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hP : IsFrobFixed frob P) (hQ : IsFrobFixed frob Q) :
    B.e P Q = B.M.one :=
  pairing_cyclic_subgroup_collapse B G0 P Q (hcyc.2 P hP) (hcyc.2 Q hQ)

theorem verheul_endo_pair_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi1 phi2 : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (h1 : CommutesWith frob phi1) (h2 : CommutesWith frob phi2) :
    B.e (phi1 G0) (phi2 G0) = B.M.one :=
  verheul_any_two_frob_fixed_collapse B frob G0 (phi1 G0) (phi2 G0) hcyc
    (verheul_preserves_frob_fixed frob phi1 G0 h1 hcyc.1)
    (verheul_preserves_frob_fixed frob phi2 G0 h2 hcyc.1)

theorem verheul_iter_endo_collapse {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi : G → G) (G0 : G) (n : Nat)
    (hcyc : CyclicFrobFixed B.A frob G0) (hcomm : CommutesWith frob phi) :
    B.e G0 (Iter phi n G0) = B.M.one :=
  verheul_self_pairing_collapse B frob (Iter phi n) G0 hcyc (commutes_iter frob phi hcomm n)

/-- Verheul Distortion-Map Contrapositive:
    A genuine distortion map psi with e_N(G, psi(G)) != 1 CANNOT commute with Frobenius pi! -/
theorem verheul_distortion_requires_noncommutation {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob psi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hdist : B.e G0 (psi G0) ≠ B.M.one) :
    ¬ CommutesWith frob psi := by
  intro hcomm
  exact hdist (verheul_self_pairing_collapse B frob psi G0 hcyc hcomm)

theorem verheul_distortion_escapes_frob_fixed {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob psi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hdist : B.e G0 (psi G0) ≠ B.M.one) :
    ¬ IsFrobFixed frob (psi G0) := by
  intro hfix
  exact hdist (verheul_any_two_frob_fixed_collapse B frob G0 G0 (psi G0) hcyc hcyc.1 hfix)

theorem verheul_distortion_pointwise_noncommute {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob psi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hdist : B.e G0 (psi G0) ≠ B.M.one) :
    frob (psi G0) ≠ psi (frob G0) := by
  intro heq
  apply verheul_distortion_escapes_frob_fixed B frob psi G0 hcyc hdist
  unfold IsFrobFixed
  rw [heq, hcyc.1]

/-- Ordinary Commutative Endomorphism Ring Obstruction:
    If every phi in an endomorphism family commutes with pi, NO member is a distortion map. -/
theorem verheul_commutative_end_ring_no_distortion {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob : G → G) (G0 : G) (EndFamily : (G → G) → Prop)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hord : ∀ phi, EndFamily phi → CommutesWith frob phi) :
    ∀ phi, EndFamily phi → B.e G0 (phi G0) = B.M.one :=
  fun phi hphi => verheul_self_pairing_collapse B frob phi G0 hcyc (hord phi hphi)

-- ============================================================================
-- Section 3: Explicit Coordinate Models — Supersingular Anti-Commutation vs
-- Ordinary j = 1728 (p = 1 mod 4) & j = 0 (p = 1 mod 3) Commutation
-- ============================================================================

/-- Model of F_{p^2} element (a, b) = a + b*i with Frobenius conj(a, b) = (a, -b). -/
structure Fp2Pair where
  c0 : Int
  c1 : Int
  deriving DecidableEq

def fp2Frob (z : Fp2Pair) : Fp2Pair := ⟨z.c0, -z.c1⟩
def fp2Neg (z : Fp2Pair) : Fp2Pair := ⟨-z.c0, -z.c1⟩
def fp2MulI (z : Fp2Pair) : Fp2Pair := ⟨-z.c1, z.c0⟩ -- multiply by i (i^2 = -1)
def fp2Scale (s : Int) (z : Fp2Pair) : Fp2Pair := ⟨s * z.c0, s * z.c1⟩

theorem fp2Frob_involution (z : Fp2Pair) :
    fp2Frob (fp2Frob z) = z := by
  cases z; simp [fp2Frob]

theorem fp2Neg_involution (z : Fp2Pair) :
    fp2Neg (fp2Neg z) = z := by
  cases z; simp [fp2Neg]

theorem fp2MulI_sq (z : Fp2Pair) :
    fp2MulI (fp2MulI z) = fp2Neg z := by
  cases z; simp [fp2MulI, fp2Neg]

theorem fp2MulI_four (z : Fp2Pair) :
    fp2MulI (fp2MulI (fp2MulI (fp2MulI z))) = z := by
  cases z; simp [fp2MulI]

theorem fp2Frob_anticommutes_i (z : Fp2Pair) :
    fp2Frob (fp2MulI z) = fp2Neg (fp2MulI (fp2Frob z)) := by
  cases z; simp [fp2Frob, fp2MulI, fp2Neg]

theorem fp2Frob_commutes_scale (s : Int) (z : Fp2Pair) :
    fp2Frob (fp2Scale s z) = fp2Scale s (fp2Frob z) := by
  cases z; simp [fp2Frob, fp2Scale, Int.mul_neg]

/-- Affine point over F_{p^2} model. -/
structure Pt2 where
  x : Fp2Pair
  y : Fp2Pair
  deriving DecidableEq

def pt2Frob (P : Pt2) : Pt2 := ⟨fp2Frob P.x, fp2Frob P.y⟩
def pt2Neg (P : Pt2) : Pt2 := ⟨P.x, fp2Neg P.y⟩
def pt2DistortSS (P : Pt2) : Pt2 := ⟨fp2Neg P.x, fp2MulI P.y⟩
def pt2EndoJ1728Ord (ip : Int) (P : Pt2) : Pt2 := ⟨fp2Neg P.x, fp2Scale ip P.y⟩
def pt2EndoJ0Ord (beta : Int) (P : Pt2) : Pt2 := ⟨fp2Scale beta P.x, P.y⟩

theorem pt2Frob_involution (P : Pt2) :
    pt2Frob (pt2Frob P) = P := by
  cases P; simp [pt2Frob, fp2Frob_involution]

theorem pt2Neg_involution (P : Pt2) :
    pt2Neg (pt2Neg P) = P := by
  cases P; simp [pt2Neg, fp2Neg_involution]

/-- Supersingular k=2 Distortion Anti-Commutation Theorem:
    On F_p-rational point P = (x, y) (c1 = 0), psi(x, y) = (-x, i*y) satisfies
    pi(psi(P)) = -psi(P)! -/
theorem ss_distortion_anticommutes_frob (x y : Int) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2DistortSS P) = pt2Neg (pt2DistortSS P) := by
  simp [pt2Frob, pt2DistortSS, pt2Neg, fp2Frob, fp2Neg, fp2MulI]

theorem ss_distortion_escapes_fp (x y : Int) (hy : y ≠ 0) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2DistortSS P) ≠ pt2DistortSS P := by
  intro P h
  simp [P, pt2Frob, pt2DistortSS, fp2Frob, fp2MulI] at h
  omega

theorem ss_distortion_noncommute_witness (x y : Int) (hy : y ≠ 0) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2DistortSS P) ≠ pt2DistortSS (pt2Frob P) := by
  intro P h
  simp [P, pt2Frob, pt2DistortSS, fp2Frob, fp2MulI] at h
  omega

theorem ss_distortion_sq_eq_neg (P : Pt2) :
    pt2DistortSS (pt2DistortSS P) = pt2Neg P := by
  cases P; simp [pt2DistortSS, pt2Neg, fp2Neg_involution, fp2MulI_sq]

theorem ss_distortion_order_four (P : Pt2) :
    pt2DistortSS (pt2DistortSS (pt2DistortSS (pt2DistortSS P))) = P := by
  cases P; simp [pt2DistortSS, fp2Neg_involution, fp2MulI_four]

/-- Ordinary j=1728 (p = 1 mod 4): SAME formula psi(x, y) = (-x, i_p*y) with i_p in F_p
    COMMUTES with Frobenius pi identically! -/
theorem ord_j1728_endo_commutes_frob (ip : Int) :
    CommutesWith pt2Frob (pt2EndoJ1728Ord ip) := by
  intro P
  cases P with | mk x y =>
  cases x; cases y
  simp [pt2Frob, pt2EndoJ1728Ord, fp2Frob, fp2Neg, fp2Scale, Int.mul_neg]

theorem ord_j1728_endo_preserves_fp (ip x y : Int) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2EndoJ1728Ord ip P) = pt2EndoJ1728Ord ip P := by
  simp [pt2Frob, pt2EndoJ1728Ord, fp2Frob, fp2Neg, fp2Scale]

/-- Ordinary j=0 (p = 1 mod 3, secp256k1 family): GLV phi(x, y) = (beta*x, y) with beta in F_p
    COMMUTES with Frobenius pi identically! -/
theorem ord_j0_glv_commutes_frob (beta : Int) :
    CommutesWith pt2Frob (pt2EndoJ0Ord beta) := by
  intro P
  cases P with | mk x y =>
  cases x; cases y
  simp [pt2Frob, pt2EndoJ0Ord, fp2Frob, fp2Scale, Int.mul_neg]

theorem ord_j0_glv_preserves_fp (beta x y : Int) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2EndoJ0Ord beta P) = pt2EndoJ0Ord beta P := by
  simp [pt2Frob, pt2EndoJ0Ord, fp2Frob, fp2Scale]

theorem ord_neg_commutes_frob :
    CommutesWith pt2Frob pt2Neg := by
  intro P
  cases P with | mk x y =>
  cases x; cases y
  simp [pt2Frob, pt2Neg, fp2Frob, fp2Neg]

-- ============================================================================
-- Section 4: Exact Ordinary k = 2 Hasse Impossibility, F_{p^2} Rank-1 Wall,
-- and MNT k = 3 Algebraic Identities
-- ============================================================================

/-- Core Divisibility Lemma: if N | (p + 1) and N = p + 1 - t with |t| < N, then t = 0. -/
theorem ordinary_k2_impossible_int (p t N : Int)
    (hord : N = p + 1 - t) (hdiv : N ∣ (p + 1)) (hlo : -N < t) (hhi : t < N) :
    t = 0 := by
  rcases hdiv with ⟨c, hc⟩
  have ht : t = N * (c - 1) := by
    have : p + 1 = N + t := by omega
    rw [hc] at this
    calc t = N * c - N := by omega
         _ = N * (c - 1) := by rw [Int.mul_sub, Int.mul_one]
  have hNpos : 0 < N := by omega
  if hc1 : c = 1 then
    rw [hc1] at ht; simp at ht; exact ht
  else if hcg : c ≥ 2 then
    have : N * 1 ≤ N * (c - 1) := Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    rw [Int.mul_one] at this
    omega
  else
    have hcl : c - 1 ≤ -1 := by omega
    have : N * (c - 1) ≤ N * (-1) := Int.mul_le_mul_of_nonneg_left hcl (by omega)
    have hneg : N * (-1) = -N := by omega
    omega

theorem ordinary_k2_impossible_contrapositive (p t N : Int)
    (hord : N = p + 1 - t) (htne : t ≠ 0) (hlo : -N < t) (hhi : t < N) :
    ¬ (N ∣ (p + 1)) := by
  intro hdiv
  exact htne (ordinary_k2_impossible_int p t N hord hdiv hlo hhi)

/-- Hasse-bound arithmetic lemma: if t^2 <= 4*p and 4*p < N^2 with N > 0, then |t| < N. -/
theorem abs_lt_of_sq_lt (t N : Int) (hN : 0 < N) (hsq : t * t < N * N) :
    -N < t ∧ t < N := by
  constructor
  · if h : -N < t then
      exact h
    else
      have hge : N ≤ -t := by omega
      have hm : N * N ≤ (-t) * (-t) := Int.mul_le_mul hge hge (by omega) (by omega)
      have heq : (-t) * (-t) = t * t := by rw [Int.neg_mul_neg]
      omega
  · if h : t < N then
      exact h
    else
      have hge : N ≤ t := by omega
      have hm : N * N ≤ t * t := Int.mul_le_mul hge hge (by omega) (by omega)
      omega

/-- Ordinary k = 2 Hasse Impossibility Theorem:
    Any curve with N = p + 1 - t, t^2 <= 4*p, 4*p < N^2, and N | (p + 1) MUST be supersingular (t = 0). -/
theorem ordinary_k2_impossible_hasse (p t N : Int)
    (hord : N = p + 1 - t) (hNpos : 0 < N)
    (hhasse : t * t ≤ 4 * p) (hgap : 4 * p < N * N) (hdiv : N ∣ (p + 1)) :
    t = 0 := by
  have ⟨hlo, hhi⟩ := abs_lt_of_sq_lt t N hNpos (by omega)
  exact ordinary_k2_impossible_int p t N hord hdiv hlo hhi

/-- Exact Hasse Threshold for p >= 17:
    If p >= 17 and t^2 <= 4*p, then N = p + 1 - t satisfies 4*p < N^2 (equivalently 2*sqrt(p) < N). -/
theorem hasse_implies_4p_lt_N_sq (p t : Int) (hp : 17 ≤ p) (hhasse : t * t ≤ 4 * p) :
    4 * p < (p + 1 - t) * (p + 1 - t) := by
  -- Want 4*p < (p + 1 - t)^2.
  -- Notice: if t <= 0, p + 1 - t >= p + 1, so (p + 1 - t)^2 >= (p + 1)^2 > 4*p directly!
  if ht : t ≤ 0 then
    have h1 : p + 1 ≤ p + 1 - t := by omega
    have h2 : (p + 1) * (p + 1) ≤ (p + 1 - t) * (p + 1 - t) :=
      Int.mul_le_mul h1 h1 (by omega) (by omega)
    have h3 : 4 * p < (p + 1) * (p + 1) := by
      have hexp : (p + 1) * (p + 1) - 4 * p = (p - 1) * (p - 1) := by
        calc (p + 1) * (p + 1) - 4 * p
            = p * p + 2 * p + 1 - 4 * p := by
                rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
          _ = p * p - 2 * p + 1 := by omega
          _ = (p - 1) * (p - 1) := by
                rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
      have hpos : 0 < (p - 1) * (p - 1) := Int.mul_pos (by omega) (by omega)
      omega
    omega
  else
    have h4t : (2 * t) * (2 * t) ≤ 16 * p := by
      have : (2 * t) * (2 * t) = 4 * (t * t) := by
        rw [Int.mul_assoc, Int.mul_comm t (2 * t), Int.mul_assoc]; omega
      omega
    have h16p : 16 * p < (p + 1) * (p + 1) := by
      have hexp : (p + 1) * (p + 1) - 16 * p = p * (p - 14) + 1 := by
        rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_sub]
        omega
      have hpos : 0 < p * (p - 14) := Int.mul_pos (by omega) (by omega)
      omega
    have h2t_lt : 2 * t < p + 1 := by
      have ⟨_, hhi⟩ := abs_lt_of_sq_lt (2 * t) (p + 1) (by omega) (by omega)
      exact hhi
    have h2N : p + 1 < 2 * (p + 1 - t) := by omega
    have hsq : (p + 1) * (p + 1) < (2 * (p + 1 - t)) * (2 * (p + 1 - t)) := by
      have h1 : (p + 1) * (p + 1) < (p + 1) * (2 * (p + 1 - t)) :=
        Int.mul_lt_mul_of_pos_left h2N (by omega)
      have h2 : (p + 1) * (2 * (p + 1 - t)) < (2 * (p + 1 - t)) * (2 * (p + 1 - t)) :=
        Int.mul_lt_mul_of_pos_right h2N (by omega)
      omega
    have h4Nsq : (2 * (p + 1 - t)) * (2 * (p + 1 - t)) = 4 * ((p + 1 - t) * (p + 1 - t)) := by
      rw [Int.mul_assoc, Int.mul_comm (p + 1 - t) (2 * (p + 1 - t)), Int.mul_assoc]; omega
    omega

/-- Complete Prime-Order Ordinary k = 2 Impossibility Theorem (all p >= 17):
    NO ordinary curve of order N = p + 1 - t with p >= 17 can satisfy N | (p + 1). -/
theorem ordinary_prime_order_no_k2_ge_17 (p t : Int)
    (hp : 17 ≤ p) (hhasse : t * t ≤ 4 * p) (hord : t ≠ 0) :
    ¬ ((p + 1 - t) ∣ (p + 1)) := by
  have hgap := hasse_implies_4p_lt_N_sq p t hp hhasse
  have hNpos : 0 < p + 1 - t := by
    if h : 0 < p + 1 - t then
      exact h
    else
      have hge : p + 1 ≤ t := by omega
      have hsq : (p + 1) * (p + 1) ≤ t * t := Int.mul_le_mul hge hge (by omega) (by omega)
      have h4p : 4 * p < (p + 1) * (p + 1) := by
        have hexp : (p + 1) * (p + 1) - 4 * p = (p - 1) * (p - 1) := by
          rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
        have hpos : 0 < (p - 1) * (p - 1) := Int.mul_pos (by omega) (by omega)
        omega
      omega
  intro hdiv
  exact hord (ordinary_k2_impossible_hasse p t (p + 1 - t) rfl hNpos hhasse hgap hdiv)

/-- Exact E(F_{p^2})[N] Rank-1 Wall (p >= 37):
    If N = p + 1 - t is odd, t != 0, and 2*|t| < N, then N does NOT divide p + 1 + t;
    hence #E(F_{p^2}) = N * (p + 1 + t) is NOT divisible by N^2, so E(F_{p^2})[N] = E(F_p)[N]! -/
theorem ordinary_fp2_torsion_rank_one_int (p t N : Int)
    (hord : N = p + 1 - t) (htne : t ≠ 0) (hlo : -N < 2 * t) (hhi : 2 * t < N) :
    ¬ (N ∣ (p + 1 + t)) := by
  intro hdiv
  have h2t : p + 1 + t = N + 2 * t := by omega
  rw [h2t] at hdiv
  have hdiv2t : N ∣ (2 * t) := by
    rcases hdiv with ⟨c, hc⟩
    refine ⟨c - 1, ?_⟩
    rw [Int.mul_sub, Int.mul_one]
    omega
  have h2tz : 2 * t = 0 := by
    rcases hdiv2t with ⟨c, hc⟩
    have hNpos : 0 < N := by omega
    if hc0 : c = 0 then
      rw [hc0] at hc; simp at hc; exact hc
    else if hcg : c ≥ 1 then
      have : N * 1 ≤ N * c := Int.mul_le_mul_of_nonneg_left hcg (by omega)
      rw [Int.mul_one] at this; omega
    else
      have hcl : c ≤ -1 := by omega
      have : N * c ≤ N * (-1) := Int.mul_le_mul_of_nonneg_left hcl (by omega)
      have hneg : N * (-1) = -N := by omega
      omega
  omega

theorem hasse_implies_2abs_t_lt_N_ge_37 (p t : Int) (hp : 37 ≤ p) (hhasse : t * t ≤ 4 * p) :
    -(p + 1 - t) < 2 * t ∧ 2 * t < p + 1 - t := by
  have h9eq : (3 * t) * (3 * t) = 9 * (t * t) := by
    calc (3 * t) * (3 * t) = 3 * (t * (3 * t)) := Int.mul_assoc _ _ _
      _ = 3 * ((3 * t) * t) := by rw [Int.mul_comm t (3 * t)]
      _ = (3 * (3 * t)) * t := by rw [← Int.mul_assoc]
      _ = ((3 * 3) * t) * t := by rw [← Int.mul_assoc 3 3 t]
      _ = 9 * (t * t) := Int.mul_assoc 9 t t
  have h9t : (3 * t) * (3 * t) ≤ 36 * p := by omega
  have h36p : 36 * p < (p + 1) * (p + 1) := by
    have hexp : (p + 1) * (p + 1) - 36 * p = p * (p - 34) + 1 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_sub]; omega
    have hpos : 0 < p * (p - 34) := Int.mul_pos (by omega) (by omega)
    omega
  have hlt : (3 * t) * (3 * t) < (p + 1) * (p + 1) := Int.lt_of_le_of_lt h9t h36p
  have habs := abs_lt_of_sq_lt (3 * t) (p + 1) (by omega) hlt
  exact ⟨by omega, by omega⟩

theorem ordinary_fp2_torsion_rank_one_ge_37 (p t : Int)
    (hp : 37 ≤ p) (hhasse : t * t ≤ 4 * p) (htne : t ≠ 0) :
    ¬ ((p + 1 - t) ∣ (p + 1 + t)) := by
  have ⟨hlo, hhi⟩ := hasse_implies_2abs_t_lt_N_ge_37 p t hp hhasse
  exact ordinary_fp2_torsion_rank_one_int p t (p + 1 - t) rfl htne hlo hhi

/-- Exact #E(F_{p^2}) Factorization Identity: #E(F_{p^2}) = (p + 1 - t) * (p + 1 + t) = p^2 + 1 - (t^2 - 2*p). -/
theorem fp2_order_factorization (p t : Int) :
    (p + 1 - t) * (p + 1 + t) = p * p + 1 - (t * t - 2 * p) := by
  have h1 : (p + 1 - t) * (p + 1 + t) = (p + 1) * (p + 1) - t * t := by
    rw [Int.sub_mul, Int.mul_add (p + 1) (p + 1) t, Int.mul_add t (p + 1) t, Int.mul_comm t (p + 1)]
    omega
  have h2 : (p + 1) * (p + 1) = p * p + 2 * p + 1 := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
  omega

/-- Exact Supersingular k = 2 Divisibility: p = 4*N - 1 implies N | (p + 1) and N | (p^2 - 1). -/
theorem ss_k2_divides_p_plus_1 (N : Int) :
    N ∣ ((4 * N - 1) + 1) := by
  refine ⟨4, ?_⟩
  omega

theorem ss_k2_divides_p_sq_minus_1 (N : Int) :
    N ∣ ((4 * N - 1) * (4 * N - 1) - 1) := by
  refine ⟨16 * N - 8, ?_⟩
  have h1 : (4 * N - 1) * (4 * N - 1) = (4 * N) * (4 * N) - 8 * N + 1 := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have h2 : (4 * N) * (4 * N) = N * (16 * N) := by
    calc (4 * N) * (4 * N) = 4 * (N * (4 * N)) := Int.mul_assoc _ _ _
      _ = 4 * ((4 * N) * N) := by rw [Int.mul_comm N (4 * N)]
      _ = (4 * (4 * N)) * N := by rw [← Int.mul_assoc]
      _ = ((4 * 4) * N) * N := by rw [← Int.mul_assoc 4 4 N]
      _ = (16 * N) * N := rfl
      _ = N * (16 * N) := Int.mul_comm _ _
  have h3 : N * (16 * N - 8) = N * (16 * N) - 8 * N := by
    rw [Int.mul_sub, Int.mul_comm N 8]
  omega

theorem ss_k2_fp2_order_div_N_sq (N : Int) :
    (N * N) ∣ (((4 * N - 1) + 1) * ((4 * N - 1) + 1)) := by
  refine ⟨16, ?_⟩
  have h : (4 * N - 1) + 1 = 4 * N := by omega
  rw [h]
  calc (4 * N) * (4 * N) = 4 * (N * (4 * N)) := by rw [Int.mul_assoc]
       _ = 4 * ((4 * N) * N) := by rw [Int.mul_comm N (4 * N)]
       _ = 4 * (4 * (N * N)) := by rw [Int.mul_assoc]
       _ = (N * N) * 16 := by rw [Int.mul_comm (N * N) 16, ← Int.mul_assoc]; omega

/-- Ordinary k = 3 Trace Criterion:
    If N = p + 1 - t divides p^2 + p + 1, then N divides t^2 - t + 1! -/
theorem ordinary_k3_trace_criterion (p t N : Int)
    (hord : N = p + 1 - t) (hdiv : N ∣ (p * p + p + 1)) :
    N ∣ (t * t - t + 1) := by
  have hp : p = N + (t - 1) := by omega
  have hid : p * p + p + 1 = N * (N + 2 * (t - 1) + 1) + (t * t - t + 1) := by
    rw [hp]
    have h1 : (N + (t - 1)) * (N + (t - 1))
        = N * N + 2 * (N * (t - 1)) + (t - 1) * (t - 1) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm (t - 1) N]; omega
    have h2 : (t - 1) * (t - 1) = t * t - 2 * t + 1 := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
    have h3 : N * (N + 2 * (t - 1) + 1) = N * N + 2 * (N * (t - 1)) + N := by
      rw [Int.mul_add, Int.mul_add, Int.mul_one]
      have : N * (2 * (t - 1)) = 2 * (N * (t - 1)) := by
        rw [← Int.mul_assoc, Int.mul_comm N 2, Int.mul_assoc]
      omega
    omega
  rw [hid] at hdiv
  rcases hdiv with ⟨c, hc⟩
  refine ⟨c - (N + 2 * (t - 1) + 1), ?_⟩
  rw [Int.mul_sub]
  omega

/-- Exact MNT k = 3 Positive-Branch Algebraic Identity (all l : Int):
    p = 12*l^2 - 1, t = 6*l - 1, N = 12*l^2 - 6*l + 1 satisfies N = p + 1 - t and N | (p^2 + p + 1). -/
theorem mnt_k3_pos_order_identity (l : Int) :
    (12 * l * l - 1) + 1 - (6 * l - 1) = 12 * l * l - 6 * l + 1 := by
  omega

theorem mnt_k3_pos_cyclotomic_identity (l : Int) :
    (12 * l * l - 1) * (12 * l * l - 1) + (12 * l * l - 1) + 1 =
    (12 * l * l - 6 * l + 1) * (12 * l * l + 6 * l + 1) := by
  let u := 12 * l * l
  change (u - 1) * (u - 1) + (u - 1) + 1 = (u - 6 * l + 1) * (u + 6 * l + 1)
  have hL : (u - 1) * (u - 1) + (u - 1) + 1 = u * u - u + 1 := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  have hR : (u - 6 * l + 1) * (u + 6 * l + 1) = u * u - u + 1 := by
    have h1 : u - 6 * l + 1 = (u + 1) - 6 * l := by omega
    have h2 : u + 6 * l + 1 = (u + 1) + 6 * l := by omega
    rw [h1, h2, Int.sub_mul, Int.mul_add (u + 1) (u + 1) (6 * l), Int.mul_add (6 * l) (u + 1) (6 * l)]
    have h3 : (u + 1) * (u + 1) = u * u + 2 * u + 1 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
    have h4 : (6 * l) * (6 * l) = 3 * u := by
      dsimp only [u]
      calc (6 * l) * (6 * l) = 6 * (l * (6 * l)) := Int.mul_assoc _ _ _
        _ = 6 * ((6 * l) * l) := by rw [Int.mul_comm l (6 * l)]
        _ = (6 * (6 * l)) * l := by rw [← Int.mul_assoc]
        _ = ((6 * 6) * l) * l := by rw [← Int.mul_assoc 6 6 l]
        _ = ((3 * 12) * l) * l := rfl
        _ = (3 * (12 * l)) * l := by rw [Int.mul_assoc 3 12 l]
        _ = 3 * (12 * l * l) := Int.mul_assoc 3 (12 * l) l
    have h5 : (u + 1) * (6 * l) = (6 * l) * (u + 1) := Int.mul_comm _ _
    omega
  rw [hL, hR]

theorem mnt_k3_pos_divides (l : Int) :
    (12 * l * l - 6 * l + 1) ∣ ((12 * l * l - 1) * (12 * l * l - 1) + (12 * l * l - 1) + 1) :=
  ⟨12 * l * l + 6 * l + 1, mnt_k3_pos_cyclotomic_identity l⟩

theorem mnt_k3_neg_order_identity (l : Int) :
    (12 * l * l - 1) + 1 - (-6 * l - 1) = 12 * l * l + 6 * l + 1 := by
  omega

theorem mnt_k3_neg_divides (l : Int) :
    (12 * l * l + 6 * l + 1) ∣ ((12 * l * l - 1) * (12 * l * l - 1) + (12 * l * l - 1) + 1) := by
  refine ⟨12 * l * l - 6 * l + 1, ?_⟩
  rw [Int.mul_comm (12 * l * l + 6 * l + 1) (12 * l * l - 6 * l + 1)]
  exact mnt_k3_pos_cyclotomic_identity l

theorem mnt_k3_ordinary_nonzero_trace (l : Int) :
    6 * l - 1 ≠ 0 := by omega

theorem mnt_k3_neg_ordinary_nonzero_trace (l : Int) :
    -6 * l - 1 ≠ 0 := by omega

theorem mnt_k3_trace_divides_check (l : Int) :
    (6 * l - 1) * (6 * l - 1) - (6 * l - 1) + 1 = 3 * (12 * l * l - 6 * l + 1) := by
  have hsq : (6 * l) * (6 * l) = 3 * (12 * l * l) := by
    calc (6 * l) * (6 * l) = 6 * (l * (6 * l)) := Int.mul_assoc _ _ _
      _ = 6 * ((6 * l) * l) := by rw [Int.mul_comm l (6 * l)]
      _ = (6 * (6 * l)) * l := by rw [← Int.mul_assoc]
      _ = ((6 * 6) * l) * l := by rw [← Int.mul_assoc 6 6 l]
      _ = ((3 * 12) * l) * l := rfl
      _ = (3 * (12 * l)) * l := by rw [Int.mul_assoc 3 12 l]
      _ = 3 * (12 * l * l) := Int.mul_assoc 3 (12 * l) l
  have h1 : (6 * l - 1) * (6 * l - 1) = (6 * l) * (6 * l) - 12 * l + 1 := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
  omega

/-- Cyclotomic factorization identities for embedding degrees k = 2, 3, 4, 6. -/
theorem cyclotomic_k2_factor (p : Int) :
    p * p - 1 = (p - 1) * (p + 1) := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add]; omega

theorem cyclotomic_k3_factor (p : Int) :
    p * p * p - 1 = (p - 1) * (p * p + p + 1) := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_add, Int.mul_assoc p p p]
  omega

theorem cyclotomic_k4_factor (p : Int) :
    p * p * p * p - 1 = (p * p - 1) * (p * p + 1) := by
  rw [Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_assoc]; omega

theorem cyclotomic_k6_factor (p : Int) :
    p * p * p + 1 = (p + 1) * (p * p - p + 1) := by
  rw [Int.add_mul, Int.mul_add, Int.mul_sub, Int.mul_add, Int.mul_sub, Int.mul_assoc p p p]
  omega

theorem ordinary_k1_anomalous_impossible (p t : Int)
    (ht : t ≠ 2) (hlo : -(p + 1 - t) < t - 2) (hhi : t - 2 < p + 1 - t) :
    ¬ ((p + 1 - t) ∣ (p - 1)) := by
  intro hdiv
  have hN := p + 1 - t
  have : p - 1 = (p + 1 - t) + (t - 2) := by omega
  rw [this] at hdiv
  rcases hdiv with ⟨c, hc⟩
  have ht2 : t - 2 = (p + 1 - t) * (c - 1) := by
    rw [Int.mul_sub, Int.mul_one]; omega
  have hNpos : 0 < p + 1 - t := by omega
  if hc1 : c = 1 then
    rw [hc1] at ht2; simp at ht2; omega
  else if hcg : c ≥ 2 then
    have : (p + 1 - t) * 1 ≤ (p + 1 - t) * (c - 1) :=
      Int.mul_le_mul_of_nonneg_left (by omega) (by omega)
    rw [Int.mul_one] at this; omega
  else
    have hcl : c - 1 ≤ -1 := by omega
    have : (p + 1 - t) * (c - 1) ≤ (p + 1 - t) * (-1) :=
      Int.mul_le_mul_of_nonneg_left hcl (by omega)
    have hneg : (p + 1 - t) * (-1) = -(p + 1 - t) := by omega
    omega

theorem ordinary_anomalous_has_t_eq_1 (p : Int) :
    p + 1 - 1 = p := by omega

theorem ordinary_k1_t2_curve_order (p : Int) :
    p + 1 - 2 = p - 1 := by omega

-- ============================================================================
-- Section 5: Generic Omega(sqrt(N)) Square-Root Wall & Automorphism Ceiling
-- ============================================================================

theorem birthday_pair_bound (q : Nat) :
    q * (q - 1) ≤ q * q :=
  Nat.mul_le_mul_left q (Nat.sub_le q 1)

theorem generic_sqrt_wall_strict (q N : Nat) (h : q * q < N) :
    q * (q - 1) / 2 < N := by
  have h1 : q * (q - 1) ≤ q * q := birthday_pair_bound q
  have h2 : q * (q - 1) / 2 ≤ q * (q - 1) := Nat.div_le_self _ 2
  omega

theorem generic_sqrt_advantage_lt_half (q N : Nat) (h : q * q < N) :
    q * (q - 1) < 2 * N := by
  have h1 : q * (q - 1) ≤ q * q := birthday_pair_bound q
  omega

theorem aut_ceiling_factor_le_six (a : Nat) (h : a ≤ 6) (q : Nat) :
    a * (q * q) ≤ 6 * (q * q) :=
  Nat.mul_le_mul_right (q * q) h

theorem aut_ceiling_does_not_beat_sqrt (a q N : Nat)
    (ha : a ≤ 6) (h : 6 * (q * q) < N) :
    a * (q * q) < N := by
  have h1 := aut_ceiling_factor_le_six a ha q
  omega

theorem shoup_query_pairs_lt (q N : Nat) (h : q * (q + 1) < 2 * N) :
    q * (q + 1) / 2 < N := by omega

theorem bsgs_product_lower_bound (m n N : Nat) (h : m * n ≥ N) :
    (m + n) * (m + n) ≥ 4 * N := by
  have hsq : (m + n) * (m + n) ≥ 4 * (m * n) := by
    have hdiff : ∀ a d : Nat, (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
      intro a d
      have h1 : a + (a + d) = 2 * a + d := by omega
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_add]
      have h2 : 2 * a * (2 * a) = 4 * (a * a) := by
        calc 2 * a * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc _ _ _
          _ = 2 * ((2 * a) * a) := by rw [Nat.mul_comm a (2 * a)]
          _ = (2 * (2 * a)) * a := by rw [← Nat.mul_assoc]
          _ = ((2 * 2) * a) * a := by rw [← Nat.mul_assoc 2 2 a]
          _ = 4 * (a * a) := Nat.mul_assoc 4 a a
      have h3 : d * (2 * a) = 2 * (a * d) := by
        rw [Nat.mul_comm d (2 * a), Nat.mul_assoc, Nat.mul_comm a d]
      have h4 : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
      omega
    if hmn : m ≤ n then
      have heq : n = m + (n - m) := by omega
      rw [heq, hdiff m (n - m)]
      omega
    else
      have heq : m = n + (m - n) := by omega
      rw [heq, Nat.add_comm (n + (m - n)) n, Nat.mul_comm (n + (m - n)) n, hdiff n (m - n)]
      omega
  omega

theorem bsgs_sum_gt_sqrt (m n N : Nat) (h : m * n ≥ N) :
    4 * N ≤ (m + n) * (m + n) :=
  bsgs_product_lower_bound m n N h

theorem mov_target_field_bits_linear (k b : Nat) :
    k * b = b * k := Nat.mul_comm k b

theorem mov_exponential_k_beats_field_size (k b : Nat) (hk : 2 ^ b ≤ k) :
    b * (2 ^ b) ≤ b * k :=
  Nat.mul_le_mul_left b hk

theorem pairing_self_dlog_zero_info {G T : Type} (B : AlternatingBilinearPairing G T)
    (G0 : G) (k1 k2 : Nat) :
    B.e G0 (smul B.A k1 G0) = B.e G0 (smul B.A k2 G0) := by
  rw [pairing_self_smul_right, pairing_self_smul_right]

theorem verheul_endo_dlog_zero_info {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi : G → G) (G0 : G) (k1 k2 : Nat)
    (hcyc : CyclicFrobFixed B.A frob G0)
    (hzero : frob B.A.zero = B.A.zero)
    (hadd : ∀ X Y, frob (B.A.add X Y) = B.A.add (frob X) (frob Y))
    (hcomm : CommutesWith frob phi) :
    B.e G0 (phi (smul B.A k1 G0)) = B.e G0 (phi (smul B.A k2 G0)) := by
  have h1 : IsFrobFixed frob (phi (smul B.A k1 G0)) :=
    verheul_preserves_frob_fixed frob phi _ hcomm
      (frob_fixed_smul_closed B.A frob hzero hadd G0 hcyc.1 k1)
  have h2 : IsFrobFixed frob (phi (smul B.A k2 G0)) :=
    verheul_preserves_frob_fixed frob phi _ hcomm
      (frob_fixed_smul_closed B.A frob hzero hadd G0 hcyc.1 k2)
  rw [verheul_any_two_frob_fixed_collapse B frob G0 G0 _ hcyc hcyc.1 h1,
      verheul_any_two_frob_fixed_collapse B frob G0 G0 _ hcyc hcyc.1 h2]

-- ============================================================================
-- Section 6: Concrete Verified Panel 1 & Panel 2 Curve Witnesses +
-- Exact 256-bit `secp256k1` Verheul / Embedding-Degree / Sqrt-Wall Certifications
-- ============================================================================

-- Panel 1 supersingular k=2 concrete witnesses (p = 4N - 1, p = 3 mod 4)
theorem witness_ss_12b_p_mod_4 : (4 * 3137 - 1) % 4 = 3 := by decide
theorem witness_ss_12b_k2_div : 3137 ∣ ((4 * 3137 - 1) + 1) := by decide
theorem witness_ss_20b_p_mod_4 : (4 * 786551 - 1) % 4 = 3 := by decide
theorem witness_ss_20b_k2_div : 786551 ∣ ((4 * 786551 - 1) + 1) := by decide

-- Panel 2 MNT k=3 concrete witnesses (l = 2, 3, 6, 7, 9, 13)
theorem witness_mnt_l2_k3 : 61 ∣ (47 * 47 + 47 + 1) := by decide
theorem witness_mnt_l2_ord : (47 : Int) + 1 - (-13) = 61 := by decide
theorem witness_mnt_l3_k3 : 127 ∣ (107 * 107 + 107 + 1) := by decide
theorem witness_mnt_l3_ord : (107 : Int) + 1 - (-19) = 127 := by decide
theorem witness_mnt_l6_k3 : 397 ∣ (431 * 431 + 431 + 1) := by decide
theorem witness_mnt_l6_ord : (431 : Int) + 1 - 35 = 397 := by decide
theorem witness_mnt_l7_k3 : 631 ∣ (587 * 587 + 587 + 1) := by decide
theorem witness_mnt_l7_ord : (587 : Int) + 1 - (-43) = 631 := by decide
theorem witness_mnt_l9_k3 : 919 ∣ (971 * 971 + 971 + 1) := by decide
theorem witness_mnt_l13_k3 : 1951 ∣ (2027 * 2027 + 2027 + 1) := by decide

-- Panel 2 j=0 ordinary k=3 GLV concrete witnesses
theorem witness_j0_k3_n73_div : 73 ∣ (6067 * 6067 + 6067 + 1) := by decide
theorem witness_j0_k3_n73_ord : 73 ∣ (6067 + 1 + 64) := by decide
theorem witness_j0_k3_n73_p_mod_3 : 6067 % 3 = 1 := by decide
theorem witness_j0_k3_n79_div : 79 ∣ (8713 * 8713 + 8713 + 1) := by decide
theorem witness_j0_k3_n79_ord : 79 ∣ (8713 + 1 + 55) := by decide
theorem witness_j0_k3_n97_div : 97 ∣ (14197 * 14197 + 14197 + 1) := by decide
theorem witness_j0_k3_n127_div : 127 ∣ (19069 * 19069 + 19069 + 1) := by decide
theorem witness_j0_k3_n109_div : 109 ∣ (22717 * 22717 + 22717 + 1) := by decide
theorem witness_j0_k3_n157_div : 157 ∣ (67993 * 67993 + 67993 + 1) := by decide

-- Exact 256-bit secp256k1 constants
def secp256k1_p : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F
def secp256k1_N : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141
def secp256k1_beta : Nat := 0x7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE
def secp256k1_lambda : Nat := 0x5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72
def secp256k1_t : Int := (secp256k1_p : Int) + 1 - (secp256k1_N : Int)

theorem secp256k1_p_gt_17 : 17 ≤ (secp256k1_p : Int) := by decide
theorem secp256k1_p_gt_37 : 37 ≤ (secp256k1_p : Int) := by decide
theorem secp256k1_N_pos : 0 < secp256k1_N := by decide
theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := by decide
theorem secp256k1_p_mod_3 : secp256k1_p % 3 = 1 := by decide
theorem secp256k1_p_mod_4 : secp256k1_p % 4 = 3 := by decide
theorem secp256k1_p_mod_12 : secp256k1_p % 12 = 7 := by decide
theorem secp256k1_N_mod_3 : secp256k1_N % 3 = 1 := by decide
theorem secp256k1_ordinary_trace_pos : 0 < secp256k1_t := by decide
theorem secp256k1_ordinary_trace_nonzero : secp256k1_t ≠ 0 := by decide
theorem secp256k1_hasse_bound : secp256k1_t * secp256k1_t ≤ 4 * (secp256k1_p : Int) := by decide
theorem secp256k1_order_eq : (secp256k1_N : Int) = (secp256k1_p : Int) + 1 - secp256k1_t := by
  unfold secp256k1_t; omega

theorem secp256k1_no_k1 : ¬ (secp256k1_N ∣ (secp256k1_p - 1)) := by
  intro h
  have hmod : (secp256k1_p - 1) % secp256k1_N = 0 := Nat.mod_eq_zero_of_dvd h
  have hne : (secp256k1_p - 1) % secp256k1_N ≠ 0 := by decide
  exact hne hmod

theorem secp256k1_no_k2_via_theorem :
    ¬ (((secp256k1_p : Int) + 1 - secp256k1_t) ∣ ((secp256k1_p : Int) + 1)) :=
  ordinary_prime_order_no_k2_ge_17 (secp256k1_p : Int) secp256k1_t
    secp256k1_p_gt_17 secp256k1_hasse_bound secp256k1_ordinary_trace_nonzero

theorem secp256k1_no_k2 : ¬ (secp256k1_N ∣ (secp256k1_p + 1)) := by
  intro h
  have hmod : (secp256k1_p + 1) % secp256k1_N = 0 := Nat.mod_eq_zero_of_dvd h
  have hne : (secp256k1_p + 1) % secp256k1_N ≠ 0 := by decide
  exact hne hmod

theorem secp256k1_no_k3 :
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p + secp256k1_p + 1)) := by
  intro h
  have hmod : (secp256k1_p * secp256k1_p + secp256k1_p + 1) % secp256k1_N = 0 :=
    Nat.mod_eq_zero_of_dvd h
  have hne : (secp256k1_p * secp256k1_p + secp256k1_p + 1) % secp256k1_N ≠ 0 := by decide
  exact hne hmod

theorem secp256k1_no_k4 :
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p + 1)) := by
  intro h
  have hmod : (secp256k1_p * secp256k1_p + 1) % secp256k1_N = 0 :=
    Nat.mod_eq_zero_of_dvd h
  have hne : (secp256k1_p * secp256k1_p + 1) % secp256k1_N ≠ 0 := by decide
  exact hne hmod

theorem secp256k1_no_k6 :
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p - secp256k1_p + 1)) := by
  intro h
  have hmod : (secp256k1_p * secp256k1_p - secp256k1_p + 1) % secp256k1_N = 0 :=
    Nat.mod_eq_zero_of_dvd h
  have hne : (secp256k1_p * secp256k1_p - secp256k1_p + 1) % secp256k1_N ≠ 0 := by decide
  exact hne hmod

theorem secp256k1_fp2_torsion_rank_one :
    ¬ (((secp256k1_p : Int) + 1 - secp256k1_t) ∣ ((secp256k1_p : Int) + 1 + secp256k1_t)) :=
  ordinary_fp2_torsion_rank_one_ge_37 (secp256k1_p : Int) secp256k1_t
    secp256k1_p_gt_37 secp256k1_hasse_bound secp256k1_ordinary_trace_nonzero

theorem secp256k1_glv_beta_lt_p : secp256k1_beta < secp256k1_p := by decide
theorem secp256k1_glv_beta_gt_1 : 1 < secp256k1_beta := by decide
theorem secp256k1_glv_beta_poly :
    (secp256k1_beta * secp256k1_beta + secp256k1_beta + 1) % secp256k1_p = 0 := by decide
theorem secp256k1_glv_beta_cube :
    (secp256k1_beta * secp256k1_beta * secp256k1_beta) % secp256k1_p = 1 := by decide

theorem secp256k1_glv_lambda_lt_N : secp256k1_lambda < secp256k1_N := by decide
theorem secp256k1_glv_lambda_gt_1 : 1 < secp256k1_lambda := by decide
theorem secp256k1_glv_lambda_poly :
    (secp256k1_lambda * secp256k1_lambda + secp256k1_lambda + 1) % secp256k1_N = 0 := by decide
theorem secp256k1_glv_lambda_cube :
    (secp256k1_lambda * secp256k1_lambda * secp256k1_lambda) % secp256k1_N = 1 := by decide

theorem secp256k1_bit_length_ge_255 : 2 ^ 255 < secp256k1_N := by decide
theorem secp256k1_bit_length_lt_256 : secp256k1_N < 2 ^ 256 := by decide
theorem secp256k1_sqrt_wall_2_127 : (2 ^ 127) * (2 ^ 127) < secp256k1_N := by decide
theorem secp256k1_glv6_sqrt_wall_2_126 : 6 * ((2 ^ 126) * (2 ^ 126)) < secp256k1_N := by decide
theorem secp256k1_birthday_wall_2_127 : (2 ^ 127) * (2 ^ 127 - 1) / 2 < secp256k1_N :=
  generic_sqrt_wall_strict (2 ^ 127) secp256k1_N secp256k1_sqrt_wall_2_127
theorem secp256k1_aut_ceiling_wall (a : Nat) (ha : a ≤ 6) :
    a * ((2 ^ 126) * (2 ^ 126)) < secp256k1_N :=
  aut_ceiling_does_not_beat_sqrt a (2 ^ 126) secp256k1_N ha secp256k1_glv6_sqrt_wall_2_126

-- Additional structural arithmetic & pairing lemmas for completeness
theorem pairing_double_self_one {G T : Type} (B : AlternatingBilinearPairing G T) (P : G) :
    B.e P (B.A.add P P) = B.M.one := by
  rw [← smul_two, pairing_self_smul_right]

theorem pairing_triple_self_one {G T : Type} (B : AlternatingBilinearPairing G T) (P : G) :
    B.e P (smul B.A 3 P) = B.M.one :=
  pairing_self_smul_right B P 3

theorem pairing_endo_commutes_with_smul {G T : Type} (B : AlternatingBilinearPairing G T)
    (phi : G → G) (G0 : G) (lam k : Nat)
    (h1 : phi (smul B.A k G0) = smul B.A k (phi G0))
    (h2 : phi G0 = smul B.A lam G0) :
    B.e (smul B.A k G0) (phi (smul B.A k G0)) = B.M.one := by
  rw [h1, h2, ← smul_mul_nat, pairing_self_smul_both]

theorem pairing_transfer_preserves_equality {G T : Type} (B : AlternatingBilinearPairing G T)
    (G0 psiG : G) (k1 k2 : Nat) (h : smul B.A k1 G0 = smul B.A k2 G0) :
    mpow B.M (B.e G0 psiG) k1 = mpow B.M (B.e G0 psiG) k2 := by
  rw [← pairing_left_smul, ← pairing_left_smul, h]

theorem verheul_glv_endo_commutes_concrete (beta : Int) (x y : Int) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2EndoJ0Ord beta P) = pt2EndoJ0Ord beta (pt2Frob P) :=
  ord_j0_glv_commutes_frob beta ⟨⟨x, 0⟩, ⟨y, 0⟩⟩

theorem verheul_j1728_endo_commutes_concrete (ip : Int) (x y : Int) :
    let P : Pt2 := ⟨⟨x, 0⟩, ⟨y, 0⟩⟩
    pt2Frob (pt2EndoJ1728Ord ip P) = pt2EndoJ1728Ord ip (pt2Frob P) :=
  ord_j1728_endo_commutes_frob ip ⟨⟨x, 0⟩, ⟨y, 0⟩⟩

theorem ord_j0_glv_iter_commutes (beta : Int) (n : Nat) :
    CommutesWith pt2Frob (Iter (pt2EndoJ0Ord beta) n) :=
  commutes_iter pt2Frob (pt2EndoJ0Ord beta) (ord_j0_glv_commutes_frob beta) n

theorem ord_j1728_endo_iter_commutes (ip : Int) (n : Nat) :
    CommutesWith pt2Frob (Iter (pt2EndoJ1728Ord ip) n) :=
  commutes_iter pt2Frob (pt2EndoJ1728Ord ip) (ord_j1728_endo_commutes_frob ip) n

theorem ord_j0_glv_comp_neg_commutes (beta : Int) :
    CommutesWith pt2Frob (fun P => pt2Neg (pt2EndoJ0Ord beta P)) :=
  commutes_comp pt2Frob pt2Neg (pt2EndoJ0Ord beta) ord_neg_commutes_frob (ord_j0_glv_commutes_frob beta)

theorem ord_j1728_comp_neg_commutes (ip : Int) :
    CommutesWith pt2Frob (fun P => pt2Neg (pt2EndoJ1728Ord ip P)) :=
  commutes_comp pt2Frob pt2Neg (pt2EndoJ1728Ord ip) ord_neg_commutes_frob (ord_j1728_endo_commutes_frob ip)

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  if hx : 0 ≤ x then
    exact Int.mul_nonneg hx hx
  else
    have hneg : 0 ≤ -x := by omega
    have h := Int.mul_nonneg hneg hneg
    rw [Int.neg_mul_neg] at h
    exact h

theorem fp2_norm_nonneg (z : Fp2Pair) :
    0 ≤ z.c0 * z.c0 + z.c1 * z.c1 := by
  have h0 : 0 ≤ z.c0 * z.c0 := int_sq_nonneg z.c0
  have h1 : 0 ≤ z.c1 * z.c1 := int_sq_nonneg z.c1
  omega

theorem fp2_norm_frob_invariant (z : Fp2Pair) :
    (fp2Frob z).c0 * (fp2Frob z).c0 + (fp2Frob z).c1 * (fp2Frob z).c1
    = z.c0 * z.c0 + z.c1 * z.c1 := by
  cases z; simp [fp2Frob, Int.neg_mul_neg]

theorem fp2_norm_mulI_invariant (z : Fp2Pair) :
    (fp2MulI z).c0 * (fp2MulI z).c0 + (fp2MulI z).c1 * (fp2MulI z).c1
    = z.c0 * z.c0 + z.c1 * z.c1 := by
  cases z; simp [fp2MulI, Int.neg_mul_neg]; omega

theorem cayley_norm_identity (a b : Int) :
    (a * a - b * b) * (a * a - b * b) + (2 * a * b) * (2 * a * b)
    = (a * a + b * b) * (a * a + b * b) := by
  have h1 : (a * a - b * b) * (a * a - b * b)
      = (a * a) * (a * a) - 2 * ((a * a) * (b * b)) + (b * b) * (b * b) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have hc : (b * b) * (a * a) = (a * a) * (b * b) := Int.mul_comm _ _
    omega
  have h2 : (a * a + b * b) * (a * a + b * b)
      = (a * a) * (a * a) + 2 * ((a * a) * (b * b)) + (b * b) * (b * b) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have hc : (b * b) * (a * a) = (a * a) * (b * b) := Int.mul_comm _ _
    omega
  have h3 : (2 * a * b) * (2 * a * b) = 4 * ((a * a) * (b * b)) := by
    have hsq : ∀ x y : Int, (x * y) * (x * y) = (x * x) * (y * y) := fun x y => by
      calc (x * y) * (x * y) = x * (y * (x * y)) := Int.mul_assoc _ _ _
        _ = x * ((x * y) * y) := by rw [Int.mul_comm y (x * y)]
        _ = x * (x * (y * y)) := by rw [Int.mul_assoc]
        _ = (x * x) * (y * y) := by rw [← Int.mul_assoc]
    rw [hsq (2 * a) b, hsq 2 a, Int.mul_assoc]
    rfl
  omega

theorem gaussian_norm_multiplicative (a b c d : Int) :
    (a * c - b * d) * (a * c - b * d) + (a * d + b * c) * (a * d + b * c)
    = (a * a + b * b) * (c * c + d * d) := by
  have hsq : ∀ x y : Int, (x * y) * (x * y) = (x * x) * (y * y) := fun x y => by
    calc (x * y) * (x * y) = x * (y * (x * y)) := Int.mul_assoc _ _ _
      _ = x * ((x * y) * y) := by rw [Int.mul_comm y (x * y)]
      _ = x * (x * (y * y)) := by rw [Int.mul_assoc]
      _ = (x * x) * (y * y) := by rw [← Int.mul_assoc]
  have h1 : (a * c - b * d) * (a * c - b * d)
      = (a * a) * (c * c) - 2 * ((a * c) * (b * d)) + (b * b) * (d * d) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, hsq a c, hsq b d]
    have : (b * d) * (a * c) = (a * c) * (b * d) := Int.mul_comm _ _
    omega
  have h2 : (a * d + b * c) * (a * d + b * c)
      = (a * a) * (d * d) + 2 * ((a * d) * (b * c)) + (b * b) * (c * c) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, hsq a d, hsq b c]
    have : (b * c) * (a * d) = (a * d) * (b * c) := Int.mul_comm _ _
    omega
  have hcross : (a * c) * (b * d) = (a * d) * (b * c) := by
    calc (a * c) * (b * d) = a * (c * (b * d)) := Int.mul_assoc _ _ _
      _ = a * ((b * d) * c) := by rw [Int.mul_comm c (b * d)]
      _ = a * (b * (d * c)) := by rw [Int.mul_assoc]
      _ = a * (b * (c * d)) := by rw [Int.mul_comm d c]
      _ = a * ((c * d) * b) := by rw [Int.mul_comm b (c * d)]
      _ = a * (c * (d * b)) := by rw [Int.mul_assoc]
      _ = a * (d * (b * c)) := by
            rw [Int.mul_comm c (d * b), Int.mul_assoc, Int.mul_comm b c]
      _ = (a * d) * (b * c) := by rw [← Int.mul_assoc]
  have hr : (a * a + b * b) * (c * c + d * d)
      = (a * a) * (c * c) + (a * a) * (d * d) + (b * b) * (c * c) + (b * b) * (d * d) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
  omega

theorem hasse_trace_sum_zero_iff_ss (t : Int) :
    (t = 0) ↔ (t + t = 0) := by omega

theorem frob_trace_fp3_formula (p t : Int) :
    t * t * t - 3 * p * t = t * (t * t - 3 * p) := by
  rw [Int.mul_sub, Int.mul_assoc, Int.mul_comm t (3 * p), Int.mul_assoc]

theorem ordinary_hasse_order_lower (p t : Int) (hp : 17 ≤ p) (hhasse : t * t ≤ 4 * p) :
    0 < p + 1 - t := by
  if h : 0 < p + 1 - t then
    exact h
  else
    have hge : p + 1 ≤ t := by omega
    have hsq : (p + 1) * (p + 1) ≤ t * t := Int.mul_le_mul hge hge (by omega) (by omega)
    have h4p : 4 * p < (p + 1) * (p + 1) := by
      have hexp : (p + 1) * (p + 1) - 4 * p = (p - 1) * (p - 1) := by
        rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
      have hpos : 0 < (p - 1) * (p - 1) := Int.mul_pos (by omega) (by omega)
      omega
    omega

theorem ordinary_hasse_order_upper (p t : Int) (hp : 17 ≤ p) (hhasse : t * t ≤ 4 * p) :
    p + 1 - t < 2 * p + 2 := by
  have h4p : 4 * p < (p + 1) * (p + 1) := by
    have hexp : (p + 1) * (p + 1) - 4 * p = (p - 1) * (p - 1) := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.sub_mul, Int.mul_sub, Int.mul_sub]; omega
    have hpos : 0 < (p - 1) * (p - 1) := Int.mul_pos (by omega) (by omega)
    omega
  have ⟨hlo, _⟩ := abs_lt_of_sq_lt t (p + 1) (by omega) (by omega)
  omega

theorem twist_order_sum (p t : Int) :
    (p + 1 - t) + (p + 1 + t) = 2 * p + 2 := by omega

theorem twist_order_diff (p t : Int) :
    (p + 1 + t) - (p + 1 - t) = 2 * t := by omega

theorem twist_order_eq_iff_ss (p t : Int) :
    (p + 1 - t = p + 1 + t) ↔ t = 0 := by omega

theorem ordinary_twist_order_distinct (p t : Int) (ht : t ≠ 0) :
    p + 1 - t ≠ p + 1 + t := by omega

theorem secp256k1_twist_order_distinct :
    (secp256k1_p : Int) + 1 - secp256k1_t ≠ (secp256k1_p : Int) + 1 + secp256k1_t :=
  ordinary_twist_order_distinct (secp256k1_p : Int) secp256k1_t secp256k1_ordinary_trace_nonzero

theorem secp256k1_order_gt_zero_int : 0 < (secp256k1_N : Int) := by decide
theorem secp256k1_p_gt_N : secp256k1_N < secp256k1_p := by decide
theorem secp256k1_glv_beta_ne_zero : secp256k1_beta ≠ 0 := by decide
theorem secp256k1_glv_lambda_ne_zero : secp256k1_lambda ≠ 0 := by decide
theorem secp256k1_no_small_embedding_k1_to_k6 :
    ¬ (secp256k1_N ∣ (secp256k1_p - 1)) ∧
    ¬ (secp256k1_N ∣ (secp256k1_p + 1)) ∧
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p + secp256k1_p + 1)) ∧
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p + 1)) ∧
    ¬ (secp256k1_N ∣ (secp256k1_p * secp256k1_p - secp256k1_p + 1)) :=
  ⟨secp256k1_no_k1, secp256k1_no_k2, secp256k1_no_k3, secp256k1_no_k4, secp256k1_no_k6⟩

/-- Master Certification Theorem for Wave 94C (`PRIME-WEIL-PAIRING-VERHEUL-DISTORTION-NONEXISTENCE-EC-20261225`):
    Bundles (1) Verheul self-pairing collapse on cyclic G_1, (2) distortion non-commutativity necessity,
    (3) ordinary k = 2 Hasse impossibility for all p >= 17, (4) E(F_{p^2})[N] rank-1 wall for p >= 37,
    and (5) exact 256-bit secp256k1 ordinary / non-k2 / GLV-commutation / 2^{126} sqrt-wall certification. -/
theorem verheul_distortion_weil_degen_ec_master_wall
    {G T : Type} (B : AlternatingBilinearPairing G T)
    (frob phi : G → G) (G0 : G)
    (hcyc : CyclicFrobFixed B.A frob G0) (hcomm : CommutesWith frob phi) :
    B.e G0 (phi G0) = B.M.one ∧
    (∀ p t : Int, 17 ≤ p → t * t ≤ 4 * p → t ≠ 0 → ¬ ((p + 1 - t) ∣ (p + 1))) ∧
    (∀ p t : Int, 37 ≤ p → t * t ≤ 4 * p → t ≠ 0 → ¬ ((p + 1 - t) ∣ (p + 1 + t))) ∧
    secp256k1_t ≠ 0 ∧
    ¬ (secp256k1_N ∣ (secp256k1_p + 1)) ∧
    (secp256k1_beta * secp256k1_beta + secp256k1_beta + 1) % secp256k1_p = 0 ∧
    (secp256k1_lambda * secp256k1_lambda + secp256k1_lambda + 1) % secp256k1_N = 0 ∧
    6 * ((2 ^ 126) * (2 ^ 126)) < secp256k1_N :=
  ⟨verheul_self_pairing_collapse B frob phi G0 hcyc hcomm,
   ordinary_prime_order_no_k2_ge_17,
   ordinary_fp2_torsion_rank_one_ge_37,
   secp256k1_ordinary_trace_nonzero,
   secp256k1_no_k2,
   secp256k1_glv_beta_poly,
   secp256k1_glv_lambda_poly,
   secp256k1_glv6_sqrt_wall_2_126⟩

end VerheulDistortionWeilDegenEcWall
