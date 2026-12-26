/-!
# Wave 101B Formalization: Galois Cohomology, Hilbert's Theorem 90,
# Kummer `m`-Descent Coboundaries, and the Extension-Invariant Vanishing Wall
# on Cold Prime-Order `E(F_p)` (`EXP-PKUM-001`)

Pure Core Lean 4 (`v4.34.1`), ZERO external dependencies (no Mathlib), `0 sorry`,
standard axioms `[propext, Quot.sound]` only.

Contents:
- Section 1: Abstract Abelian Groups, Scalar Multiplication, and `m`-Divisibility
- Section 2: Bezout Coprimality, Exact Kummer-Quotient Vanishing `E / m E = {0}`,
             and the Extension-Invariant Kummer Vanishing Theorem (`kummer_vanishes_over_all_extensions`)
- Section 3: Zero-Entropy / Zero-Distinguishability Barrier for Trivial Coboundaries
- Section 4: Cofactor Kummer `2`-Descent, `3`-Descent, and `CRT` `k mod 6` Recovery vs Coprime Triviality
- Section 5: Hilbert's Theorem 90 (`H^1(G, L^*) = 0`), Quadratic Norm-1 Torus Factorization,
             and `Hom(E(F_p), F_{p^2}^*) = {1}` when `gcd(N, p^2 - 1) = 1`
- Section 6: Cubic Splitting Field `L = F_p[t]/(t^3 + a*t + b)` Norm Identity & `delta_2^L(Q) = +1`
- Section 7: Tangent-Cubic `3`-Torsion Coboundary Identity `f_T(x,y)*f_T(x,-y) = -(x - x_T)^3`
- Section 8: Concrete `secp256k1` Certification (`gcd(N, m) = 1` for `m in {2..13}`,
             `gcd(N, P^2 - 1) = 1`, `2^128` Pollard-rho Barrier, Unified Wall Theorem)
-/

namespace GaloisCohomologyHilbert90KummerEcWall

-- ============================================================================
-- Section 1: Abstract Abelian Groups & Scalar Multiplication
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G -> G -> G
  neg : G -> G
  add_assoc : ∀ x y z : G, add (add x y) z = add x (add y z)
  zero_add : ∀ x : G, add zero x = x
  add_zero : ∀ x : G, add x zero = x
  add_neg : ∀ x : G, add x (neg x) = zero
  add_comm : ∀ x y : G, add x y = add y x

def AbGroup.smul {G : Type} (A : AbGroup G) : Nat -> G -> G
  | 0, _ => A.zero
  | n + 1, x => A.add (A.smul n x) x

theorem ab_neg_add {G : Type} (A : AbGroup G) (x : G) :
    A.add (A.neg x) x = A.zero := by
  rw [A.add_comm]; exact A.add_neg x

theorem ab_add_left_cancel {G : Type} (A : AbGroup G) (x y z : G)
    (h : A.add x y = A.add x z) : y = z := by
  have h1 : A.add (A.neg x) (A.add x y) = A.add (A.neg x) (A.add x z) := congrArg (A.add (A.neg x)) h
  rw [← A.add_assoc, ← A.add_assoc, ab_neg_add, A.zero_add, A.zero_add] at h1
  exact h1

theorem ab_add_right_cancel {G : Type} (A : AbGroup G) (x y z : G)
    (h : A.add y x = A.add z x) : y = z := by
  rw [A.add_comm y x, A.add_comm z x] at h
  exact ab_add_left_cancel A x y z h

theorem ab_neg_zero {G : Type} (A : AbGroup G) : A.neg A.zero = A.zero := by
  have h : A.add A.zero (A.neg A.zero) = A.add A.zero A.zero := by
    rw [A.add_neg, A.add_zero]
  exact ab_add_left_cancel A A.zero _ _ h

theorem ab_neg_neg {G : Type} (A : AbGroup G) (x : G) : A.neg (A.neg x) = x := by
  have h : A.add (A.neg x) (A.neg (A.neg x)) = A.add (A.neg x) x := by
    rw [A.add_neg, ab_neg_add]
  exact ab_add_left_cancel A (A.neg x) _ _ h

theorem ab_neg_add_dist {G : Type} (A : AbGroup G) (x y : G) :
    A.neg (A.add x y) = A.add (A.neg x) (A.neg y) := by
  apply ab_add_left_cancel A (A.add x y)
  rw [A.add_neg]
  have h1 : A.add (A.add x y) (A.add (A.neg x) (A.neg y)) =
            A.add (A.add x (A.neg x)) (A.add y (A.neg y)) := by
    rw [A.add_assoc, ← A.add_assoc y, A.add_comm y (A.neg x), A.add_assoc (A.neg x),
        ← A.add_assoc x (A.neg x)]
  rw [h1, A.add_neg, A.add_neg, A.add_zero]

theorem ab_smul_zero_nat {G : Type} (A : AbGroup G) (x : G) :
    A.smul 0 x = A.zero := rfl

theorem ab_smul_one {G : Type} (A : AbGroup G) (x : G) :
    A.smul 1 x = x := by
  change A.add A.zero x = x
  exact A.zero_add x

theorem ab_smul_two {G : Type} (A : AbGroup G) (x : G) :
    A.smul 2 x = A.add x x := by
  change A.add (A.add A.zero x) x = A.add x x
  rw [A.zero_add]

theorem ab_smul_three {G : Type} (A : AbGroup G) (x : G) :
    A.smul 3 x = A.add (A.add x x) x := by
  change A.add (A.smul 2 x) x = A.add (A.add x x) x
  rw [ab_smul_two]

theorem ab_smul_succ {G : Type} (A : AbGroup G) (n : Nat) (x : G) :
    A.smul (n + 1) x = A.add (A.smul n x) x := rfl

theorem ab_smul_zero_elem {G : Type} (A : AbGroup G) (n : Nat) :
    A.smul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih => rw [ab_smul_succ, ih, A.add_zero]

theorem ab_smul_add_nat {G : Type} (A : AbGroup G) (m n : Nat) (x : G) :
    A.smul (m + n) x = A.add (A.smul m x) (A.smul n x) := by
  induction n with
  | zero => rw [Nat.add_zero, ab_smul_zero_nat, A.add_zero]
  | succ k ih =>
    rw [← Nat.add_assoc, ab_smul_succ, ih, ab_smul_succ, A.add_assoc]

theorem ab_smul_mul_nat {G : Type} (A : AbGroup G) (m n : Nat) (x : G) :
    A.smul (m * n) x = A.smul m (A.smul n x) := by
  induction m with
  | zero => rw [Nat.zero_mul]; rfl
  | succ k ih =>
    rw [Nat.succ_mul, ab_smul_add_nat, ih, ab_smul_succ]

theorem ab_smul_mul_comm {G : Type} (A : AbGroup G) (m n : Nat) (x : G) :
    A.smul m (A.smul n x) = A.smul n (A.smul m x) := by
  rw [← ab_smul_mul_nat, ← ab_smul_mul_nat, Nat.mul_comm]

theorem ab_smul_add_elem {G : Type} (A : AbGroup G) (n : Nat) (x y : G) :
    A.smul n (A.add x y) = A.add (A.smul n x) (A.smul n y) := by
  induction n with
  | zero => simp [AbGroup.smul, A.zero_add]
  | succ k ih =>
    rw [ab_smul_succ, ih, ab_smul_succ, ab_smul_succ]
    rw [A.add_assoc, ← A.add_assoc (A.smul k y) x y, A.add_comm (A.smul k y) x,
        A.add_assoc x (A.smul k y) y, ← A.add_assoc]

theorem ab_smul_neg {G : Type} (A : AbGroup G) (n : Nat) (x : G) :
    A.smul n (A.neg x) = A.neg (A.smul n x) := by
  apply ab_add_left_cancel A (A.smul n x)
  rw [A.add_neg, ← ab_smul_add_elem, A.add_neg, ab_smul_zero_elem]

structure AbHom {G H : Type} (A : AbGroup G) (B : AbGroup H) where
  fn : G -> H
  map_add : ∀ x y : G, fn (A.add x y) = B.add (fn x) (fn y)

theorem ab_hom_map_zero {G H : Type} {A : AbGroup G} {B : AbGroup H}
    (f : AbHom A B) : f.fn A.zero = B.zero := by
  have h : B.add (f.fn A.zero) (f.fn A.zero) = B.add (f.fn A.zero) B.zero := by
    rw [← f.map_add, A.add_zero, B.add_zero]
  exact ab_add_left_cancel B (f.fn A.zero) _ _ h

theorem ab_hom_map_neg {G H : Type} {A : AbGroup G} {B : AbGroup H}
    (f : AbHom A B) (x : G) : f.fn (A.neg x) = B.neg (f.fn x) := by
  apply ab_add_left_cancel B (f.fn x)
  rw [← f.map_add, A.add_neg, B.add_neg, ab_hom_map_zero]

theorem ab_hom_map_smul {G H : Type} {A : AbGroup G} {B : AbGroup H}
    (f : AbHom A B) (n : Nat) (x : G) : f.fn (A.smul n x) = B.smul n (f.fn x) := by
  induction n with
  | zero => exact ab_hom_map_zero f
  | succ k ih => rw [ab_smul_succ, f.map_add, ih, ab_smul_succ]

def AbHom.comp {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (g : AbHom B C) (f : AbHom A B) : AbHom A C where
  fn := fun x => g.fn (f.fn x)
  map_add := fun x y => by rw [f.map_add, g.map_add]

def AbHom.id {G : Type} (A : AbGroup G) : AbHom A A where
  fn := fun x => x
  map_add := fun _ _ => rfl

theorem ab_hom_comp_apply {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (g : AbHom B C) (f : AbHom A B) (x : G) :
    (AbHom.comp g f).fn x = g.fn (f.fn x) := rfl

-- ============================================================================
-- Section 2: Bezout Coprimality, Exact Kummer-Quotient Vanishing,
--            and Extension-Invariant Kummer Coboundary Vanishing
-- ============================================================================

/-- Constructive Bezout witness `u * m = v * N + 1` certifying `gcd(N, m) = 1`. -/
structure CoprimeWitness (N m : Nat) where
  u : Nat
  v : Nat
  bezout : u * m = v * N + 1

theorem coprime_witness_dvd_one {N m d : Nat} (w : CoprimeWitness N m)
    (hN : d ∣ N) (hm : d ∣ m) : d ∣ 1 := by
  have h1 : d ∣ w.u * m := Nat.dvd_trans hm (Nat.dvd_mul_left m w.u)
  have h2 : d ∣ w.v * N := Nat.dvd_trans hN (Nat.dvd_mul_left N w.v)
  rw [w.bezout] at h1
  exact (Nat.dvd_add_right h2).mp h1

theorem coprime_witness_gcd_eq_one {N m : Nat} (w : CoprimeWitness N m) :
    Nat.gcd N m = 1 := by
  have hd : Nat.gcd N m ∣ 1 := coprime_witness_dvd_one w (Nat.gcd_dvd_left N m) (Nat.gcd_dvd_right N m)
  exact Nat.eq_one_of_dvd_one hd

theorem coprime_witness_m_pos {N m : Nat} (w : CoprimeWitness N m) : m > 0 := by
  cases m with
  | zero =>
    have h := w.bezout
    simp at h
  | succ k => exact Nat.succ_pos k

theorem coprime_witness_u_pos {N m : Nat} (w : CoprimeWitness N m) : w.u > 0 := by
  cases hu : w.u with
  | zero =>
    have h := w.bezout
    rw [hu] at h
    simp at h
  | succ k => exact Nat.succ_pos k

theorem coprime_witness_mul_mod {N m : Nat} (w : CoprimeWitness N m) (hN : N > 1) :
    (w.u * m) % N = 1 := by
  rw [w.bezout, Nat.mul_comm w.v N, Nat.mul_add_mod]
  exact Nat.mod_eq_of_lt hN

/-- Every element of an `N`-torsion group is `m`-divisible when `gcd(N, m) = 1`:
    `Q = [m]([u]Q)` where `u = m^{-1} mod N`. -/
theorem exact_m_divisibility {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (Q : G) (hord : A.smul N Q = A.zero) :
    A.smul m (A.smul w.u Q) = Q := by
  rw [← ab_smul_mul_nat, Nat.mul_comm m w.u, w.bezout, ab_smul_add_nat, ab_smul_one,
      ab_smul_mul_nat, hord, ab_smul_zero_elem, A.zero_add]

/-- Alternative order `[u]([m]Q) = Q` (showing `[m]` is bijective on `E(F_p)`). -/
theorem exact_m_left_inverse {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (Q : G) (hord : A.smul N Q = A.zero) :
    A.smul w.u (A.smul m Q) = Q := by
  rw [ab_smul_mul_comm]
  exact exact_m_divisibility A w Q hord

/-- `[m]` is surjective on `E(F_p)`: `E(F_p) = m E(F_p)`, so `E(F_p)/m E(F_p) = {0}`. -/
theorem kummer_quotient_surjective {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (hG : ∀ P : G, A.smul N P = A.zero) :
    ∀ Q : G, ∃ R : G, A.smul m R = Q :=
  fun Q => ⟨A.smul w.u Q, exact_m_divisibility A w Q (hG Q)⟩

/-- `[m]` is injective on `E(F_p)`: `E[m](F_p) = {0}` when `gcd(N, m) = 1`. -/
theorem no_nontrivial_m_torsion {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (P : G) (hord : A.smul N P = A.zero)
    (htor : A.smul m P = A.zero) : P = A.zero := by
  have h1 := exact_m_left_inverse A w P hord
  rw [htor, ab_smul_zero_elem] at h1
  exact h1.symm

/-- Uniqueness of the `m`-th root `R` with `[m]R = Q` in `E(F_p)`. -/
theorem unique_m_root {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (R1 R2 Q : G)
    (hN1 : A.smul N R1 = A.zero) (hN2 : A.smul N R2 = A.zero)
    (h1 : A.smul m R1 = Q) (h2 : A.smul m R2 = Q) : R1 = R2 := by
  have hi1 := exact_m_left_inverse A w R1 hN1
  have hi2 := exact_m_left_inverse A w R2 hN2
  rw [h1] at hi1
  rw [h2] at hi2
  rw [← hi1, hi2]

/-- A Kummer `m`-descent coboundary map `delta_m : H -> K` is any group homomorphism
    factoring through `H / m H` (i.e., vanishing identically on `m H`). -/
structure KummerCoboundary {H K : Type} (B : AbGroup H) (C : AbGroup K) (m : Nat) where
  hom : AbHom B C
  vanishes_on_mul_m : ∀ R : H, hom.fn (B.smul m R) = C.zero

theorem kummer_coboundary_map_zero {H K : Type} {B : AbGroup H} {C : AbGroup K} {m : Nat}
    (delta : KummerCoboundary B C m) : delta.hom.fn B.zero = C.zero :=
  ab_hom_map_zero delta.hom

theorem kummer_coboundary_m_torsion_image {H K : Type} {B : AbGroup H} {C : AbGroup K} {m : Nat}
    (delta : KummerCoboundary B C m) (P : H) : C.smul m (delta.hom.fn P) = C.zero := by
  rw [← ab_hom_map_smul, delta.vanishes_on_mul_m]

theorem kummer_coboundary_base_vanishes {G K : Type} {A : AbGroup G} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m) (delta : KummerCoboundary A C m)
    (Q : G) (hord : A.smul N Q = A.zero) :
    delta.hom.fn Q = C.zero := by
  have hdiv : A.smul m (A.smul w.u Q) = Q := exact_m_divisibility A w Q hord
  rw [← hdiv]
  exact delta.vanishes_on_mul_m (A.smul w.u Q)

/-- **MAIN THEOREM (Exact Extension-Invariant Kummer Vanishing Theorem):**
    For ANY field extension inclusion `iota : E(F_p) -> E(L)` (modeled as any group homomorphism
    `AbHom A B`) and ANY Kummer `m`-descent coboundary `delta_m^L : E(L) -> H^1(G_L, E[m])`:
    if `gcd(N, m) = 1` and `[N]Q = 0` in `E(F_p)`, then `iota(Q) = [m]iota([m^{-1} mod N]Q) in m E(L)`,
    so `delta_m^L(iota(Q)) = 0` IDENTICALLY over EVERY algebraic extension `L / F_p`! -/
theorem kummer_vanishes_over_all_extensions {G H K : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C m)
    (Q : G) (hord : A.smul N Q = A.zero) :
    delta_L.hom.fn (iota.fn Q) = C.zero := by
  have hdiv : A.smul m (A.smul w.u Q) = Q := exact_m_divisibility A w Q hord
  have hpush : iota.fn Q = B.smul m (iota.fn (A.smul w.u Q)) := by
    rw [← ab_hom_map_smul, hdiv]
  rw [hpush]
  exact delta_L.vanishes_on_mul_m (iota.fn (A.smul w.u Q))

/-- Variant for ECDLP targets `Q = [k]G`: `delta_m^L(iota([k]G)) = 0` for EVERY scalar `k`! -/
theorem kummer_ecdlp_target_vanishes_all_extensions {G H K : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C m)
    (g : G) (hord : A.smul N g = A.zero) (k : Nat) :
    delta_L.hom.fn (iota.fn (A.smul k g)) = C.zero := by
  have hk : A.smul N (A.smul k g) = A.zero := by
    rw [ab_smul_mul_comm, hord, ab_smul_zero_elem]
  exact kummer_vanishes_over_all_extensions w iota delta_L (A.smul k g) hk

/-- Tower-of-extensions invariance: composing two inclusions `E(F_p) -> E(L_1) -> E(L_2)`
    still yields `delta_m^{L_2} = 0` identically. -/
theorem kummer_vanishes_over_extension_tower {G H1 H2 K : Type}
    {A : AbGroup G} {B1 : AbGroup H1} {B2 : AbGroup H2} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota1 : AbHom A B1) (iota2 : AbHom B1 B2) (delta_L2 : KummerCoboundary B2 C m)
    (Q : G) (hord : A.smul N Q = A.zero) :
    delta_L2.hom.fn (iota2.fn (iota1.fn Q)) = C.zero :=
  kummer_vanishes_over_all_extensions w (AbHom.comp iota2 iota1) delta_L2 Q hord

/-- Product of two coprime `m1, m2` yields a coprime witness for `m1 * m2`. -/
def coprime_witness_mul {N m1 m2 : Nat}
    (w1 : CoprimeWitness N m1) (w2 : CoprimeWitness N m2) :
    CoprimeWitness N (m1 * m2) where
  u := w1.u * w2.u
  v := w1.v * w2.v * N + w1.v + w2.v
  bezout := by
    have h : (w1.u * w2.u) * (m1 * m2) = (w1.u * m1) * (w2.u * m2) := by
      rw [Nat.mul_assoc w1.u w2.u, ← Nat.mul_assoc w2.u m1 m2, Nat.mul_comm w2.u m1,
          Nat.mul_assoc m1 w2.u m2, ← Nat.mul_assoc w1.u m1]
    rw [h, w1.bezout, w2.bezout]
    simp [Nat.mul_add, Nat.mul_comm, Nat.mul_left_comm, Nat.add_assoc, Nat.add_left_comm]

theorem kummer_vanishes_product_m {G H K : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m1 m2 : Nat} (w1 : CoprimeWitness N m1) (w2 : CoprimeWitness N m2)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C (m1 * m2))
    (Q : G) (hord : A.smul N Q = A.zero) :
    delta_L.hom.fn (iota.fn Q) = C.zero :=
  kummer_vanishes_over_all_extensions (coprime_witness_mul w1 w2) iota delta_L Q hord

/-- Any homomorphism `f : G -> K` from an `N`-torsion group to an `m`-torsion group
    is identically zero whenever `gcd(N, m) = 1`. -/
theorem hom_vanishes_of_coprime_exponents {G K : Type}
    {A : AbGroup G} {C : AbGroup K} {N m : Nat}
    (w : CoprimeWitness N m) (f : AbHom A C)
    (hG : ∀ x : G, A.smul N x = A.zero)
    (hC : ∀ y : K, C.smul m y = C.zero) (x : G) :
    f.fn x = C.zero := by
  let delta : KummerCoboundary A C m := {
    hom := f
    vanishes_on_mul_m := fun R => by rw [ab_hom_map_smul, hC]
  }
  exact kummer_coboundary_base_vanishes w delta x (hG x)

-- ============================================================================
-- Section 3: Zero-Distinguishability / Zero-Information Barrier
-- ============================================================================

/-- Any two scalars `k1, k2` produce identical Kummer coboundary outputs over EVERY extension `L`. -/
theorem kummer_zero_distinguishability {G H K : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C m)
    (g : G) (hord : A.smul N g = A.zero) (k1 k2 : Nat) :
    delta_L.hom.fn (iota.fn (A.smul k1 g)) = delta_L.hom.fn (iota.fn (A.smul k2 g)) := by
  rw [kummer_ecdlp_target_vanishes_all_extensions w iota delta_L g hord k1,
      kummer_ecdlp_target_vanishes_all_extensions w iota delta_L g hord k2]

/-- Any post-processing classifier `decide : K -> Bool` applied to `delta_m^L(iota([k]G))`
    is strictly constant across all scalars `k`. -/
theorem kummer_classifier_constant {G H K R : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C m)
    (g : G) (hord : A.smul N g = A.zero) (post : K -> R) (k1 k2 : Nat) :
    post (delta_L.hom.fn (iota.fn (A.smul k1 g))) =
    post (delta_L.hom.fn (iota.fn (A.smul k2 g))) := by
  rw [kummer_zero_distinguishability w iota delta_L g hord k1 k2]

/-- No injective scalar-residue extractor can factor through `delta_m^L(iota([k]G))` for `N >= 2`. -/
theorem kummer_no_bit_extractor {G H K : Type}
    {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    {N m : Nat} (w : CoprimeWitness N m)
    (iota : AbHom A B) (delta_L : KummerCoboundary B C m)
    (g : G) (hord : A.smul N g = A.zero)
    (extract : K -> Bool)
    (h0 : extract (delta_L.hom.fn (iota.fn (A.smul 0 g))) = false)
    (h1 : extract (delta_L.hom.fn (iota.fn (A.smul 1 g))) = true) : False := by
  have heq := kummer_classifier_constant w iota delta_L g hord extract 0 1
  rw [h0, h1] at heq
  exact Bool.noConfusion heq

/-- Multi-coboundary tuple `(delta_{m1}^L, delta_{m2}^L)` still collapses to `(0, 0)`. -/
theorem kummer_pair_vanishes_all_extensions {G H K1 K2 : Type}
    {A : AbGroup G} {B : AbGroup H} {C1 : AbGroup K1} {C2 : AbGroup K2}
    {N m1 m2 : Nat} (w1 : CoprimeWitness N m1) (w2 : CoprimeWitness N m2)
    (iota : AbHom A B)
    (d1 : KummerCoboundary B C1 m1) (d2 : KummerCoboundary B C2 m2)
    (Q : G) (hord : A.smul N Q = A.zero) :
    (d1.hom.fn (iota.fn Q), d2.hom.fn (iota.fn Q)) = (C1.zero, C2.zero) := by
  rw [kummer_vanishes_over_all_extensions w1 iota d1 Q hord,
      kummer_vanishes_over_all_extensions w2 iota d2 Q hord]

-- ============================================================================
-- Section 4: Cyclic Modular Groups Z/nZ, Cofactor Kummer 2/3/6-Descent & CRT
-- ============================================================================

def zmodAdd (n : Nat) (x y : Nat) : Nat := (x + y) % n

theorem zmodAdd_comm (n x y : Nat) : zmodAdd n x y = zmodAdd n y x := by
  unfold zmodAdd; rw [Nat.add_comm]

theorem zmodAdd_assoc (n x y z : Nat) :
    zmodAdd n (zmodAdd n x y) z = zmodAdd n x (zmodAdd n y z) := by
  unfold zmodAdd
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem zmodAdd_zero_left (n x : Nat) (hx : x < n) : zmodAdd n 0 x = x := by
  unfold zmodAdd; rw [Nat.zero_add]; exact Nat.mod_eq_of_lt hx

theorem zmodAdd_zero_right (n x : Nat) (hx : x < n) : zmodAdd n x 0 = x := by
  unfold zmodAdd; rw [Nat.add_zero]; exact Nat.mod_eq_of_lt hx

/-- Modular `Z / n Z` group instance on `Fin n` for `n > 0`. -/
def zmodGroup (n : Nat) (hn : n > 0) : AbGroup (Fin n) where
  zero := ⟨0, hn⟩
  add := fun x y => ⟨(x.val + y.val) % n, Nat.mod_lt _ hn⟩
  neg := fun x => ⟨(n - x.val % n) % n, Nat.mod_lt _ hn⟩
  add_assoc := fun x y z => Fin.ext (by simp [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc])
  zero_add := fun x => Fin.ext (by simp [Nat.mod_eq_of_lt x.isLt])
  add_zero := fun x => Fin.ext (by simp [Nat.mod_eq_of_lt x.isLt])
  add_neg := fun x => Fin.ext (by
    have hlt : x.val < n := x.isLt
    have hmod : x.val % n = x.val := Nat.mod_eq_of_lt hlt
    change (x.val + (n - x.val % n) % n) % n = 0
    rw [hmod, Nat.add_mod_mod, Nat.add_sub_of_le (Nat.le_of_lt hlt), Nat.mod_self])
  add_comm := fun x y => Fin.ext (by simp [Nat.add_comm])

theorem zmod_smul_val (n : Nat) (hn : n > 0) (k : Nat) (x : Fin n) :
    ((zmodGroup n hn).smul k x).val = (k * x.val) % n := by
  induction k with
  | zero => simp [AbGroup.smul, zmodGroup]
  | succ m ih =>
    change (((zmodGroup n hn).smul m x).val + x.val) % n = ((m + 1) * x.val) % n
    rw [ih, Nat.mod_add_mod, Nat.add_mul, Nat.one_mul]

theorem zmod_exponent (n : Nat) (hn : n > 0) (x : Fin n) :
    (zmodGroup n hn).smul n x = (zmodGroup n hn).zero := by
  apply Fin.ext
  rw [zmod_smul_val]
  exact Nat.mul_mod_right n x.val

/-- Cofactor projection `Z / (m * c) Z -> Z / m Z` (exact Kummer `m`-descent map!). -/
def cofactorProj (m c : Nat) (hm : m > 0) (hc : c > 0) :
    AbHom (zmodGroup (m * c) (Nat.mul_pos hm hc)) (zmodGroup m hm) where
  fn := fun x => ⟨x.val % m, Nat.mod_lt _ hm⟩
  map_add := fun x y => Fin.ext (by
    show ((x.val + y.val) % (m * c)) % m = ((x.val % m) + (y.val % m)) % m
    rw [Nat.mod_mul_right_mod, Nat.add_mod])

/-- Cofactor projection is a genuine `KummerCoboundary` (vanishes on `m * E`). -/
def cofactorKummerCoboundary (m c : Nat) (hm : m > 0) (hc : c > 0) :
    KummerCoboundary (zmodGroup (m * c) (Nat.mul_pos hm hc)) (zmodGroup m hm) m where
  hom := cofactorProj m c hm hc
  vanishes_on_mul_m := fun R => Fin.ext (by
    show ((zmodGroup (m * c) (Nat.mul_pos hm hc)).smul m R).val % m = 0
    rw [zmod_smul_val, Nat.mod_mul_right_mod, Nat.mul_mod_right])

/-- Positive Control: when `m | N` (`N = m * c`), Kummer `m`-descent recovers `k mod m` EXACTLY! -/
theorem cofactor_kummer_recovers_k_mod_m (m c : Nat) (hm : m > 0) (hc : c > 0) (k : Nat) :
    let G := zmodGroup (m * c) (Nat.mul_pos hm hc)
    let g : Fin (m * c) := ⟨1 % (m * c), Nat.mod_lt _ (Nat.mul_pos hm hc)⟩
    ((cofactorKummerCoboundary m c hm hc).hom.fn (G.smul k g)).val = k % m := by
  intro G g
  change ((G.smul k g).val) % m = k % m
  rw [zmod_smul_val, Nat.mod_mul_right_mod]
  show (k * (1 % (m * c))) % m = k % m
  rw [Nat.mul_mod, Nat.mod_mul_right_mod, ← Nat.mul_mod, Nat.mul_one]

/-- Non-triviality of cofactor Kummer `m`-descent for `m >= 2`: distinguishes `k = 0` from `k = 1`! -/
theorem cofactor_kummer_nontrivial (m c : Nat) (hm : m >= 2) (hc : c > 0) :
    let hm0 : m > 0 := Nat.lt_of_lt_of_le (by decide) hm
    let G := zmodGroup (m * c) (Nat.mul_pos hm0 hc)
    let g : Fin (m * c) := ⟨1 % (m * c), Nat.mod_lt _ (Nat.mul_pos hm0 hc)⟩
    (cofactorKummerCoboundary m c hm0 hc).hom.fn (G.smul 0 g) ≠
    (cofactorKummerCoboundary m c hm0 hc).hom.fn (G.smul 1 g) := by
  intro hm0 G g heq
  have hv := congrArg Fin.val heq
  rw [cofactor_kummer_recovers_k_mod_m m c hm0 hc 0,
      cofactor_kummer_recovers_k_mod_m m c hm0 hc 1] at hv
  have h1 : 1 % m = 1 := Nat.mod_eq_of_lt hm
  rw [Nat.zero_mod, h1] at hv
  exact Nat.zero_ne_one hv

/-- Exact Kummer `2`-descent parity recovery when `2 | N` (`N = 2 * c`). -/
theorem cofactor_kummer2_exact_parity (c : Nat) (hc : c > 0) (k : Nat) :
    let G := zmodGroup (2 * c) (Nat.mul_pos (by decide) hc)
    let g : Fin (2 * c) := ⟨1 % (2 * c), Nat.mod_lt _ (Nat.mul_pos (by decide) hc)⟩
    ((cofactorKummerCoboundary 2 c (by decide) hc).hom.fn (G.smul k g)).val = k % 2 :=
  cofactor_kummer_recovers_k_mod_m 2 c (by decide) hc k

/-- Exact Kummer `3`-descent cubic recovery when `3 | N` (`N = 3 * c`). -/
theorem cofactor_kummer3_exact_mod3 (c : Nat) (hc : c > 0) (k : Nat) :
    let G := zmodGroup (3 * c) (Nat.mul_pos (by decide) hc)
    let g : Fin (3 * c) := ⟨1 % (3 * c), Nat.mod_lt _ (Nat.mul_pos (by decide) hc)⟩
    ((cofactorKummerCoboundary 3 c (by decide) hc).hom.fn (G.smul k g)).val = k % 3 :=
  cofactor_kummer_recovers_k_mod_m 3 c (by decide) hc k

/-- Exact CRT combination `(3 * r2 + 4 * r3) % 6`. -/
def crt6 (r2 r3 : Nat) : Nat := (3 * (r2 % 2) + 4 * (r3 % 3)) % 6

theorem crt6_exact_recovery (k : Nat) : crt6 (k % 2) (k % 3) = k % 6 := by
  unfold crt6
  have h6 : k % 6 < 6 := Nat.mod_lt k (by decide)
  have h2 : k % 2 = (k % 6) % 2 := by
    have : 6 = 2 * 3 := rfl
    rw [this, Nat.mod_mul_right_mod]
  have h3 : k % 3 = (k % 6) % 3 := by
    have : 6 = 3 * 2 := rfl
    rw [this, Nat.mod_mul_right_mod]
  rw [h2, h3]
  generalize k % 6 = r at h6
  match r, h6 with
  | 0, _ => rfl
  | 1, _ => rfl
  | 2, _ => rfl
  | 3, _ => rfl
  | 4, _ => rfl
  | 5, _ => rfl

theorem crt6_mod2 (r2 r3 : Nat) : crt6 r2 r3 % 2 = r2 % 2 := by
  unfold crt6
  have h2 : r2 % 2 < 2 := Nat.mod_lt r2 (by decide)
  have h3 : r3 % 3 < 3 := Nat.mod_lt r3 (by decide)
  generalize r2 % 2 = a at h2
  generalize r3 % 3 = b at h3
  match a, h2, b, h3 with
  | 0, _, 0, _ => rfl | 0, _, 1, _ => rfl | 0, _, 2, _ => rfl
  | 1, _, 0, _ => rfl | 1, _, 1, _ => rfl | 1, _, 2, _ => rfl

theorem crt6_mod3 (r2 r3 : Nat) : crt6 r2 r3 % 3 = r3 % 3 := by
  unfold crt6
  have h2 : r2 % 2 < 2 := Nat.mod_lt r2 (by decide)
  have h3 : r3 % 3 < 3 := Nat.mod_lt r3 (by decide)
  generalize r2 % 2 = a at h2
  generalize r3 % 3 = b at h3
  match a, h2, b, h3 with
  | 0, _, 0, _ => rfl | 0, _, 1, _ => rfl | 0, _, 2, _ => rfl
  | 1, _, 0, _ => rfl | 1, _, 1, _ => rfl | 1, _, 2, _ => rfl

theorem crt6_lt_six (r2 r3 : Nat) : crt6 r2 r3 < 6 :=
  Nat.mod_lt _ (by decide)

theorem crt6_injective (a1 b1 a2 b2 : Nat) (ha1 : a1 < 2) (hb1 : b1 < 3)
    (ha2 : a2 < 2) (hb2 : b2 < 3) (h : crt6 a1 b1 = crt6 a2 b2) :
    a1 = a2 ∧ b1 = b2 := by
  have h2 := congrArg (· % 2) h
  have h3 := congrArg (· % 3) h
  rw [crt6_mod2, crt6_mod2, Nat.mod_eq_of_lt ha1, Nat.mod_eq_of_lt ha2] at h2
  rw [crt6_mod3, crt6_mod3, Nat.mod_eq_of_lt hb1, Nat.mod_eq_of_lt hb2] at h3
  exact ⟨h2, h3⟩

/-- Combined Panel 2 Theorem: when `6 | N`, `delta_2` + `delta_3` + `CRT` recovers `k mod 6`! -/
theorem cofactor_kummer6_crt_exact (c : Nat) (hc : c > 0) (k : Nat) :
    let hc2 : 3 * c > 0 := Nat.mul_pos (by decide) hc
    let hc3 : 2 * c > 0 := Nat.mul_pos (by decide) hc
    let G2 := zmodGroup (2 * (3 * c)) (Nat.mul_pos (by decide) hc2)
    let G3 := zmodGroup (3 * (2 * c)) (Nat.mul_pos (by decide) hc3)
    let g2 : Fin (2 * (3 * c)) := ⟨1 % (2 * (3 * c)), Nat.mod_lt _ (Nat.mul_pos (by decide) hc2)⟩
    let g3 : Fin (3 * (2 * c)) := ⟨1 % (3 * (2 * c)), Nat.mod_lt _ (Nat.mul_pos (by decide) hc3)⟩
    crt6 ((cofactorKummerCoboundary 2 (3 * c) (by decide) hc2).hom.fn (G2.smul k g2)).val
         ((cofactorKummerCoboundary 3 (2 * c) (by decide) hc3).hom.fn (G3.smul k g3)).val =
    k % 6 := by
  intro hc2 hc3 G2 G3 g2 g3
  rw [cofactor_kummer2_exact_parity (3 * c) hc2 k,
      cofactor_kummer3_exact_mod3 (2 * c) hc3 k,
      crt6_exact_recovery]

/-- Sharp Dichotomy Theorem: `Z/NZ` has trivial Kummer `m`-quotient whenever `gcd(N, m) = 1`. -/
theorem zmod_kummer_vanishes_of_coprime {N m : Nat} (hN : N > 0) (w : CoprimeWitness N m)
    {K : Type} {C : AbGroup K} (delta : KummerCoboundary (zmodGroup N hN) C m) (x : Fin N) :
    delta.hom.fn x = C.zero :=
  kummer_coboundary_base_vanishes w delta x (zmod_exponent N hN x)

-- ============================================================================
-- Section 5: Hilbert's Theorem 90 (H^1(G, L^*) = 0) & Quadratic Norm-1 Torus
-- ============================================================================

/-- Quadratic ring `Z[i] / (i^2 - d)` parameterized by integer non-square `d`. -/
structure QuadElem where
  a : Int
  b : Int
  deriving DecidableEq

def QuadElem.zero : QuadElem := ⟨0, 0⟩
def QuadElem.one : QuadElem := ⟨1, 0⟩
def QuadElem.negOne : QuadElem := ⟨-1, 0⟩
def QuadElem.imag : QuadElem := ⟨0, 1⟩

def QuadElem.add (x y : QuadElem) : QuadElem := ⟨x.a + y.a, x.b + y.b⟩
def QuadElem.sub (x y : QuadElem) : QuadElem := ⟨x.a - y.a, x.b - y.b⟩
def QuadElem.neg (x : QuadElem) : QuadElem := ⟨-x.a, -x.b⟩
def QuadElem.mul (d : Int) (x y : QuadElem) : QuadElem :=
  ⟨x.a * y.a + d * x.b * y.b, x.a * y.b + x.b * y.a⟩

/-- Galois Frobenius involution `sigma(a + b*i) = a - b*i`. -/
def QuadElem.frob (x : QuadElem) : QuadElem := ⟨x.a, -x.b⟩

/-- Algebraic field norm `N(a + b*i) = a^2 - d * b^2`. -/
def QuadElem.norm (d : Int) (x : QuadElem) : Int := x.a * x.a - d * x.b * x.b

theorem quad_frob_invol (x : QuadElem) : x.frob.frob = x := by
  cases x; simp [QuadElem.frob]

theorem quad_frob_one : QuadElem.one.frob = QuadElem.one := rfl

theorem quad_frob_negOne : QuadElem.negOne.frob = QuadElem.negOne := rfl

theorem quad_frob_imag : QuadElem.imag.frob = QuadElem.neg QuadElem.imag := rfl

theorem quad_frob_add (x y : QuadElem) :
    (QuadElem.add x y).frob = QuadElem.add x.frob y.frob := by
  cases x; cases y; simp [QuadElem.add, QuadElem.frob, Int.neg_add]

theorem quad_frob_mul (d : Int) (x y : QuadElem) :
    (QuadElem.mul d x y).frob = QuadElem.mul d x.frob y.frob := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [QuadElem.mul, QuadElem.frob, QuadElem.mk.injEq]
  constructor
  · rw [Int.mul_neg d b1, Int.neg_mul, Int.mul_neg, Int.neg_neg]
  · rw [Int.neg_add, Int.mul_neg, Int.neg_mul]

theorem quad_mul_comm (d : Int) (x y : QuadElem) :
    QuadElem.mul d x y = QuadElem.mul d y x := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [QuadElem.mul, QuadElem.mk.injEq]
  constructor
  · have h1 : a1 * a2 = a2 * a1 := Int.mul_comm a1 a2
    have h2 : d * b1 * b2 = d * b2 * b1 := by rw [Int.mul_assoc, Int.mul_comm b1 b2, ← Int.mul_assoc]
    rw [h1, h2]
  · rw [Int.mul_comm a1 b2, Int.mul_comm b1 a2, Int.add_comm]

theorem quad_mul_one_left (d : Int) (x : QuadElem) :
    QuadElem.mul d QuadElem.one x = x := by
  cases x; simp [QuadElem.mul, QuadElem.one]

theorem quad_mul_one_right (d : Int) (x : QuadElem) :
    QuadElem.mul d x QuadElem.one = x := by
  rw [quad_mul_comm]; exact quad_mul_one_left d x

theorem quad_mul_add_left (d : Int) (x y z : QuadElem) :
    QuadElem.mul d x (QuadElem.add y z) =
    QuadElem.add (QuadElem.mul d x y) (QuadElem.mul d x z) := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  cases z with | mk a3 b3 =>
  simp only [QuadElem.mul, QuadElem.add, QuadElem.mk.injEq]
  constructor
  · rw [Int.mul_add, Int.mul_add]
    omega
  · rw [Int.mul_add, Int.mul_add]
    omega

theorem quad_mul_frob (d : Int) (x : QuadElem) :
    QuadElem.mul d x x.frob = ⟨x.norm d, 0⟩ := by
  cases x with | mk a b =>
  simp only [QuadElem.mul, QuadElem.frob, QuadElem.norm, QuadElem.mk.injEq]
  constructor
  · rw [Int.mul_neg, Int.sub_eq_add_neg]
  · rw [Int.mul_neg, Int.mul_comm b a, Int.add_left_neg]

theorem quad_norm_one (d : Int) : QuadElem.one.norm d = 1 := by
  simp [QuadElem.norm, QuadElem.one]

theorem quad_norm_negOne (d : Int) : QuadElem.negOne.norm d = 1 := by
  simp [QuadElem.norm, QuadElem.negOne]

theorem quad_norm_frob (d : Int) (x : QuadElem) : x.frob.norm d = x.norm d := by
  cases x with | mk a b =>
  simp only [QuadElem.norm, QuadElem.frob]
  rw [Int.mul_neg d b, Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem quad_norm_mul (d : Int) (x y : QuadElem) :
    (QuadElem.mul d x y).norm d = x.norm d * y.norm d := by
  cases x with | mk a1 b1 =>
  cases y with | mk a2 b2 =>
  simp only [QuadElem.mul, QuadElem.norm]
  have h1 : (a1 * a2 + d * b1 * b2) * (a1 * a2 + d * b1 * b2) =
            a1 * a1 * (a2 * a2) + 2 * (d * a1 * a2 * b1 * b2) + d * d * (b1 * b1) * (b2 * b2) := by
    simp [Int.mul_add, Int.add_mul]
    have c1 : a1 * a2 * (a1 * a2) = a1 * a1 * (a2 * a2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c2 : a1 * a2 * (d * b1 * b2) = d * a1 * a2 * b1 * b2 := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c3 : d * b1 * b2 * (a1 * a2) = d * a1 * a2 * b1 * b2 := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c4 : d * b1 * b2 * (d * b1 * b2) = d * d * (b1 * b1) * (b2 * b2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3, c4]; omega
  have h2 : d * (a1 * b2 + b1 * a2) * (a1 * b2 + b1 * a2) =
            d * (a1 * a1) * (b2 * b2) + 2 * (d * a1 * a2 * b1 * b2) + d * (b1 * b1) * (a2 * a2) := by
    simp [Int.mul_add, Int.add_mul]
    have c1 : d * (a1 * b2) * (a1 * b2) = d * (a1 * a1) * (b2 * b2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c2 : d * (a1 * b2) * (b1 * a2) = d * a1 * a2 * b1 * b2 := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c3 : d * (b1 * a2) * (a1 * b2) = d * a1 * a2 * b1 * b2 := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c4 : d * (b1 * a2) * (b1 * a2) = d * (b1 * b1) * (a2 * a2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3, c4]; omega
  have h3 : (a1 * a1 - d * b1 * b1) * (a2 * a2 - d * b2 * b2) =
            a1 * a1 * (a2 * a2) - d * (a1 * a1) * (b2 * b2) - d * (b1 * b1) * (a2 * a2) +
            d * d * (b1 * b1) * (b2 * b2) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
    have c1 : a1 * a1 * (d * b2 * b2) = d * (a1 * a1) * (b2 * b2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c2 : d * b1 * b1 * (a2 * a2) = d * (b1 * b1) * (a2 * a2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    have c3 : d * b1 * b1 * (d * b2 * b2) = d * d * (b1 * b1) * (b2 * b2) := by
      simp [Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3]; omega
  rw [h1, h2, h3]; omega

/-- **Hilbert's Theorem 90 (Forward Direction):** If `u * sigma(alpha) = alpha` and `Norm(alpha) != 0`,
    then `Norm(u) = 1`. -/
theorem hilbert90_forward_norm_one (d : Int) (u alpha : QuadElem)
    (hfac : QuadElem.mul d u alpha.frob = alpha) (hnz : alpha.norm d ≠ 0) :
    u.norm d = 1 := by
  have hn := congrArg (QuadElem.norm d) hfac
  rw [quad_norm_mul, quad_norm_frob] at hn
  have hdiff : (u.norm d - 1) * alpha.norm d = 0 := by
    rw [Int.sub_mul, Int.one_mul, hn, Int.sub_self]
  rcases Int.mul_eq_zero.mp hdiff with h1 | h2
  · omega
  · exact absurd h2 hnz

/-- **Hilbert's Theorem 90 (Constructive General Case `u != -1`):**
    If `Norm(u) = 1`, then `alpha = 1 + u` satisfies `u * sigma(alpha) = alpha`
    (equivalently `u = alpha / alpha^p` in `O(1)` field operations)! -/
theorem hilbert90_constructive_general (d : Int) (u : QuadElem)
    (hnorm : u.norm d = 1) :
    let alpha := QuadElem.add QuadElem.one u
    QuadElem.mul d u alpha.frob = alpha := by
  intro alpha
  have h1 : alpha.frob = QuadElem.add QuadElem.one u.frob := by
    change (QuadElem.add QuadElem.one u).frob = QuadElem.add QuadElem.one u.frob
    rw [quad_frob_add, quad_frob_one]
  rw [h1, quad_mul_add_left, quad_mul_one_right, quad_mul_frob, hnorm]
  cases u; simp [alpha, QuadElem.add, QuadElem.one, Int.add_comm]

/-- Non-vanishing of `alpha = 1 + u` whenever `u != -1`. -/
theorem hilbert90_general_alpha_nonzero (u : QuadElem) (hne : u ≠ QuadElem.negOne) :
    QuadElem.add QuadElem.one u ≠ QuadElem.zero := by
  intro hz
  cases u with | mk a b =>
  simp only [QuadElem.add, QuadElem.one, QuadElem.zero, QuadElem.mk.injEq, Int.zero_add] at hz
  apply hne
  simp only [QuadElem.negOne, QuadElem.mk.injEq]
  refine ⟨?_, hz.2⟩
  have h1 : -1 + (1 + a) = -1 + 0 := congrArg (-1 + ·) hz.1
  rw [← Int.add_assoc, Int.add_left_neg, Int.zero_add, Int.add_zero] at h1
  exact h1

/-- **Hilbert's Theorem 90 (Constructive Boundary Case `u = -1`):**
    For `u = -1`, `alpha = i` satisfies `(-1) * sigma(i) = i` (`i / (-i) = -1`)! -/
theorem hilbert90_constructive_neg_one (d : Int) :
    QuadElem.mul d QuadElem.negOne QuadElem.imag.frob = QuadElem.imag := by
  simp [QuadElem.mul, QuadElem.negOne, QuadElem.imag, QuadElem.frob]

theorem hilbert90_imag_nonzero : QuadElem.imag ≠ QuadElem.zero := by
  intro h; simp [QuadElem.imag, QuadElem.zero] at h

/-- **Unified Constructive Hilbert's Theorem 90 (`H^1(G, L^*) = 0`):**
    Every norm-`1` element `u` admits an explicit nonzero `alpha` with `u * sigma(alpha) = alpha`. -/
theorem hilbert90_unified_factorization (d : Int) (u : QuadElem) (hnorm : u.norm d = 1) :
    ∃ alpha : QuadElem, alpha ≠ QuadElem.zero ∧ QuadElem.mul d u alpha.frob = alpha := by
  if h : u = QuadElem.negOne then
    refine ⟨QuadElem.imag, hilbert90_imag_nonzero, ?_⟩
    rw [h]; exact hilbert90_constructive_neg_one d
  else
    exact ⟨QuadElem.add QuadElem.one u, hilbert90_general_alpha_nonzero u h,
           hilbert90_constructive_general d u hnorm⟩

/-- **Hilbert-90 / Multiplicative-Torus Orthogonality:**
    Since `F_{p^2}^*` has cyclic group order `p^2 - 1` (and the norm-1 torus has order `p + 1 | p^2 - 1`),
    every group homomorphism `phi : E(F_p) -> F_{p^2}^*` is IDENTICALLY TRIVIAL whenever
    `gcd(N, p^2 - 1) = 1`! -/
theorem hilbert90_hom_fp2_trivial {G : Type} {A : AbGroup G}
    {N p : Nat} (hp : p >= 2) (w : CoprimeWitness N (p * p - 1))
    (hG : ∀ P : G, A.smul N P = A.zero)
    (phi : AbHom A (zmodGroup (p * p - 1) (by
      have h4 : p * p >= 4 := Nat.mul_le_mul hp hp
      omega))) (Q : G) :
    phi.fn Q = (zmodGroup (p * p - 1) (by
      have h4 : p * p >= 4 := Nat.mul_le_mul hp hp
      omega)).zero :=
  hom_vanishes_of_coprime_exponents w phi hG (zmod_exponent (p * p - 1) _) Q

/-- Norm-1 torus `T_1(F_p)` has order `p + 1`; if `gcd(N, p + 1) = 1`, `Hom(E(F_p), T_1) = {1}`. -/
theorem hilbert90_torus_hom_trivial {G : Type} {A : AbGroup G}
    {N p : Nat} (w : CoprimeWitness N (p + 1))
    (hG : ∀ P : G, A.smul N P = A.zero)
    (phi : AbHom A (zmodGroup (p + 1) (Nat.succ_pos p))) (Q : G) :
    phi.fn Q = (zmodGroup (p + 1) (Nat.succ_pos p)).zero :=
  hom_vanishes_of_coprime_exponents w phi hG (zmod_exponent (p + 1) (Nat.succ_pos p)) Q

-- ============================================================================
-- Section 6: Cubic Splitting Field L = F_p[t]/(t^3 + a*t + b) Norm Identity
--            and Direct Proof of delta_2^L(Q) = +1 on Cold E(F_p)
-- ============================================================================

/-- Vieta depressed-cubic factorization: if `e1 + e2 + e3 = 0`, `e1*e2 + e2*e3 + e3*e1 = a`,
    `e1*e2*e3 = -b`, then `(x - e1)*(x - e2)*(x - e3) = x^3 + a*x + b`. -/
theorem cubic_norm_vieta_identity (x e1 e2 e3 a b : Int)
    (h1 : e1 + e2 + e3 = 0)
    (h2 : e1 * e2 + e2 * e3 + e3 * e1 = a)
    (h3 : e1 * e2 * e3 = -b) :
    (x - e1) * (x - e2) * (x - e3) = x * x * x + a * x + b := by
  have hexp : (x - e1) * (x - e2) * (x - e3) =
      x * x * x - (e1 + e2 + e3) * (x * x) + (e1 * e2 + e2 * e3 + e3 * e1) * x - e1 * e2 * e3 := by
    simp [Int.sub_mul, Int.mul_sub, Int.add_mul]
    have t1 : x * e2 * x = e2 * (x * x) := by simp [Int.mul_comm, Int.mul_left_comm]
    have t2 : e1 * x * x = e1 * (x * x) := by simp [Int.mul_assoc]
    have t3 : x * x * e3 = e3 * (x * x) := by simp [Int.mul_comm, Int.mul_left_comm]
    have t5 : x * e2 * e3 = e2 * e3 * x := by simp [Int.mul_comm, Int.mul_left_comm]
    have t6 : e1 * x * e3 = e3 * e1 * x := by simp [Int.mul_comm, Int.mul_left_comm]
    rw [t1, t2, t3, t5, t6]; omega
  rw [hexp, h1, h2, h3]
  simp [Int.sub_neg]

/-- On any short-Weierstrass curve point `(x, y)` (`y^2 = x^3 + a*x + b`),
    the cubic splitting-field norm `N_{F_{p^3}/F_p}(x - t) = (x-e1)(x-e2)(x-e3)` equals `y^2`! -/
theorem fp3_norm_equals_y_sq (x y e1 e2 e3 a b : Int)
    (h1 : e1 + e2 + e3 = 0)
    (h2 : e1 * e2 + e2 * e3 + e3 * e1 = a)
    (h3 : e1 * e2 * e3 = -b)
    (hcurve : y * y = x * x * x + a * x + b) :
    (x - e1) * (x - e2) * (x - e3) = y * y := by
  rw [cubic_norm_vieta_identity x e1 e2 e3 a b h1 h2 h3, hcurve]

/-- Exponent factorization: `(p^3 - 1) / 2 = (1 + p + p^2) * ((p - 1) / 2)` for every odd `p`. -/
theorem fp3_legendre_exponent_factor (k : Nat) :
    let p := 2 * k + 1
    (p * p * p - 1) / 2 = (1 + p + p * p) * k := by
  intro p
  have h1 : p * p * p - 1 = (1 + p + p * p) * (2 * k) := by
    have hp : p = 2 * k + 1 := rfl
    have hmul : (1 + p + p * p) * (p - 1) = p * p * p - 1 := by
      have hp1 : p >= 1 := by omega
      have hdist : (1 + p + p * p) * p = (1 + p + p * p) * (p - 1) + (1 + p + p * p) := by
        rw [← Nat.mul_add_one, Nat.sub_add_cancel hp1]
      have hlhs : (1 + p + p * p) * p = p + p * p + p * p * p := by
        simp [Nat.add_mul, Nat.mul_assoc]
      omega
    have hpm1 : p - 1 = 2 * k := by omega
    rw [← hpm1, hmul]
  rw [h1]
  have h2 : (1 + p + p * p) * (2 * k) = 2 * ((1 + p + p * p) * k) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (1 + p + p * p) 2, Nat.mul_assoc]
  rw [h2, Nat.mul_div_right _ (by decide)]

/-- Algebraic square-Legendre identity: `(y^2)^((p-1)/2) = y^(p-1)` for every odd `p = 2k + 1`. -/
theorem sq_pow_half_pm1_eq_fermat (y k : Nat) :
    (y * y) ^ k = y ^ (2 * k) := by
  induction k with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, ih]
    have h2 : 2 * (m + 1) = 2 * m + 1 + 1 := by omega
    rw [h2, Nat.pow_succ, Nat.pow_succ, Nat.mul_assoc]

/-- Direct norm-theoretic proof that `delta_2^L(Q) = (x(Q) - t)^{(p^3-1)/2} = 1 mod p`:
    given `N(x - t) = y^2 mod p` and Fermat's little theorem `y^{p-1} = 1 mod p` (`y != 0`),
    raising `N(x - t)` to `(p - 1) / 2` gives `1 mod p` identically! -/
theorem fp3_delta2_vanishes_via_norm (norm_val y k p : Nat)
    (hp : p = 2 * k + 1)
    (hnorm : norm_val % p = (y * y) % p)
    (hfermat : (y ^ (p - 1)) % p = 1) :
    (norm_val ^ k) % p = 1 := by
  have hpow : ∀ n a b : Nat, a % p = b % p -> (a ^ n) % p = (b ^ n) % p := by
    intro n a b hab
    induction n with
    | zero => rfl
    | succ m ih =>
      rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_mod, ih, hab, ← Nat.mul_mod]
  rw [hpow k norm_val (y * y) hnorm, sq_pow_half_pm1_eq_fermat]
  have hk : 2 * k = p - 1 := by omega
  rw [hk, hfermat]

/-- Cubic ring `F_p[t] / (t^3 + a*t + b)` arithmetic witness (`t^3 = -a*t - b`). -/
structure CubicElem where
  c0 : Int
  c1 : Int
  c2 : Int
  deriving DecidableEq

def CubicElem.zero : CubicElem := ⟨0, 0, 0⟩
def CubicElem.one : CubicElem := ⟨1, 0, 0⟩
def CubicElem.genT : CubicElem := ⟨0, 1, 0⟩
def CubicElem.fromBase (c : Int) : CubicElem := ⟨c, 0, 0⟩

def CubicElem.add (u v : CubicElem) : CubicElem :=
  ⟨u.c0 + v.c0, u.c1 + v.c1, u.c2 + v.c2⟩

def CubicElem.mul (a b : Int) (u v : CubicElem) : CubicElem :=
  let d0 := u.c0 * v.c0
  let d1 := u.c0 * v.c1 + u.c1 * v.c0
  let d2 := u.c0 * v.c2 + u.c1 * v.c1 + u.c2 * v.c0
  let d3 := u.c1 * v.c2 + u.c2 * v.c1
  let d4 := u.c2 * v.c2
  ⟨d0 - b * d3, d1 - a * d3 - b * d4, d2 - a * d4⟩

theorem cubic_t_sq (a b : Int) :
    CubicElem.mul a b CubicElem.genT CubicElem.genT = ⟨0, 0, 1⟩ := by
  simp [CubicElem.mul, CubicElem.genT]

/-- Exact root verification: `t^3 + a*t + b = 0` in `L = F_p[t]/(t^3 + a*t + b)`! -/
theorem cubic_t_is_exact_2torsion_root (a b : Int) :
    let t := CubicElem.genT
    let t2 := CubicElem.mul a b t t
    let t3 := CubicElem.mul a b t2 t
    let at_term := CubicElem.mul a b (CubicElem.fromBase a) t
    CubicElem.add (CubicElem.add t3 at_term) (CubicElem.fromBase b) = CubicElem.zero := by
  simp [CubicElem.mul, CubicElem.add, CubicElem.genT, CubicElem.fromBase, CubicElem.zero]
  omega

theorem cubic_mul_one_left (a b : Int) (u : CubicElem) :
    CubicElem.mul a b CubicElem.one u = u := by
  cases u; simp [CubicElem.mul, CubicElem.one]

theorem cubic_mul_comm (a b : Int) (u v : CubicElem) :
    CubicElem.mul a b u v = CubicElem.mul a b v u := by
  cases u with | mk u0 u1 u2 =>
  cases v with | mk v0 v1 v2 =>
  simp only [CubicElem.mul, CubicElem.mk.injEq]
  refine ⟨?_, ?_, ?_⟩
  · have h1 : u0 * v0 = v0 * u0 := Int.mul_comm u0 v0
    have h2 : u1 * v2 + u2 * v1 = v1 * u2 + v2 * u1 := by
      rw [Int.mul_comm u1 v2, Int.mul_comm u2 v1, Int.add_comm]
    rw [h1, h2]
  · have h1 : u0 * v1 + u1 * v0 = v0 * u1 + v1 * u0 := by
      rw [Int.mul_comm u0 v1, Int.mul_comm u1 v0, Int.add_comm]
    have h2 : u1 * v2 + u2 * v1 = v1 * u2 + v2 * u1 := by
      rw [Int.mul_comm u1 v2, Int.mul_comm u2 v1, Int.add_comm]
    have h3 : u2 * v2 = v2 * u2 := Int.mul_comm u2 v2
    rw [h1, h2, h3]
  · have h1 : u0 * v2 + u1 * v1 + u2 * v0 = v0 * u2 + v1 * u1 + v2 * u0 := by
      rw [Int.mul_comm u0 v2, Int.mul_comm u1 v1, Int.mul_comm u2 v0]; omega
    have h2 : u2 * v2 = v2 * u2 := Int.mul_comm u2 v2
    rw [h1, h2]

theorem cubic_mul_one_right (a b : Int) (u : CubicElem) :
    CubicElem.mul a b u CubicElem.one = u := by
  rw [cubic_mul_comm]; exact cubic_mul_one_left a b u

theorem cubic_fromBase_mul (a b x y : Int) :
    CubicElem.mul a b (CubicElem.fromBase x) (CubicElem.fromBase y) =
    CubicElem.fromBase (x * y) := by
  simp [CubicElem.mul, CubicElem.fromBase]

theorem cubic_fromBase_add (x y : Int) :
    CubicElem.add (CubicElem.fromBase x) (CubicElem.fromBase y) =
    CubicElem.fromBase (x + y) := by
  simp [CubicElem.add, CubicElem.fromBase]

-- ============================================================================
-- Section 7: Exact Tangent-Cubic 3-Torsion Coboundary Identity
-- ============================================================================

/-- Exact algebraic identity underpinning Panel 1C & Panel 2 Kummer `3`-descent:
    if `3 * x_T = lam^2`, `a = 3 * x_T^2 + 2 * lam * nu`, `b = nu^2 - x_T^3`,
    then `x^3 + a*x + b - (lam*x + nu)^2 = (x - x_T)^3` identically! -/
theorem torsion3_tangent_triple_root (x xT lam nu a b : Int)
    (hxT : 3 * xT = lam * lam)
    (ha : a = 3 * xT * xT + 2 * lam * nu)
    (hb : b = nu * nu - xT * xT * xT) :
    x * x * x + a * x + b - (lam * x + nu) * (lam * x + nu) =
    (x - xT) * (x - xT) * (x - xT) := by
  rw [ha, hb]
  have h1 : (lam * x + nu) * (lam * x + nu) =
      lam * lam * (x * x) + 2 * (lam * nu * x) + nu * nu := by
    simp [Int.add_mul, Int.mul_add]
    have c1 : lam * x * (lam * x) = lam * lam * (x * x) := by simp [Int.mul_comm, Int.mul_left_comm]
    have c2 : lam * x * nu = lam * nu * x := by simp [Int.mul_comm, Int.mul_left_comm]
    have c3 : nu * (lam * x) = lam * nu * x := by simp [Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3]; omega
  have h2 : (x - xT) * (x - xT) * (x - xT) =
      x * x * x - 3 * (xT * (x * x)) + 3 * (xT * xT * x) - xT * xT * xT := by
    simp [Int.sub_mul, Int.mul_sub]
    have c1 : x * xT * x = xT * (x * x) := by simp [Int.mul_comm, Int.mul_left_comm]
    have c2 : xT * x * x = xT * (x * x) := by simp [Int.mul_assoc]
    have c3 : x * x * xT = xT * (x * x) := by simp [Int.mul_comm, Int.mul_left_comm]
    have c4 : x * xT * xT = xT * xT * x := by simp [Int.mul_comm, Int.mul_left_comm]
    have c5 : xT * x * xT = xT * xT * x := by simp [Int.mul_comm, Int.mul_left_comm]
    rw [c1, c2, c3, c4, c5]; omega
  have h3 : (3 * xT * xT + 2 * lam * nu) * x = 3 * (xT * xT * x) + 2 * (lam * nu * x) := by
    rw [Int.add_mul]
    simp [Int.mul_assoc]
  have h4 : lam * lam * (x * x) = 3 * (xT * (x * x)) := by
    rw [← hxT, Int.mul_assoc]
  rw [h1, h2, h3, h4]; omega

/-- Hence on any affine point `(x, y)` on the curve (`y^2 = x^3 + a*x + b`),
    `f_T(P) * f_T(-P) = (y - lam*x - nu) * (-y - lam*x - nu) = (x_T - x)^3`,
    an EXACT CUBE — proving `delta_3(-P) = delta_3(P)^{-1}`! -/
theorem torsion3_neg_product_is_cube (x y xT lam nu a b : Int)
    (hxT : 3 * xT = lam * lam)
    (ha : a = 3 * xT * xT + 2 * lam * nu)
    (hb : b = nu * nu - xT * xT * xT)
    (hcurve : y * y = x * x * x + a * x + b) :
    (y - (lam * x + nu)) * (-y - (lam * x + nu)) =
    (xT - x) * (xT - x) * (xT - x) := by
  have hprod : (y - (lam * x + nu)) * (-y - (lam * x + nu)) =
      (lam * x + nu) * (lam * x + nu) - y * y := by
    simp [Int.sub_mul, Int.mul_sub, Int.mul_neg]
    rw [Int.mul_comm (lam * x + nu) y]; omega
  have hcube : (xT - x) * (xT - x) * (xT - x) = -((x - xT) * (x - xT) * (x - xT)) := by
    have hneg : xT - x = -(x - xT) := by omega
    have hsq : -(x - xT) * -(x - xT) = (x - xT) * (x - xT) := by
      rw [Int.neg_mul, Int.mul_neg, Int.neg_neg]
    rw [hneg, hsq, Int.mul_neg]
  rw [hprod, hcurve, hcube, ← torsion3_tangent_triple_root x xT lam nu a b hxT ha hb]
  omega

/-- Exact `3`-torsion curve membership check for `T = (x_T, lam*x_T + nu)`. -/
theorem torsion3_point_on_curve (xT lam nu a b : Int)
    (hxT : 3 * xT = lam * lam)
    (ha : a = 3 * xT * xT + 2 * lam * nu)
    (hb : b = nu * nu - xT * xT * xT) :
    (lam * xT + nu) * (lam * xT + nu) = xT * xT * xT + a * xT + b := by
  have h := torsion3_tangent_triple_root xT xT lam nu a b hxT ha hb
  simp [Int.sub_self] at h
  omega

-- ============================================================================
-- Section 8: Concrete `secp256k1` Certification (`m in {2..13}`, `P^2 - 1`, `2^128`)
-- ============================================================================

def secp256k1_P : Nat :=
  115792089237316195423570985008687907853269984665640564039457584007908834671663

def secp256k1_N : Nat :=
  115792089237316195423570985008687907852837564279074904382605163141518161494337

theorem secp256k1_P_pos : secp256k1_P > 0 := by decide
theorem secp256k1_N_pos : secp256k1_N > 0 := by decide
theorem secp256k1_P_ge_2 : secp256k1_P >= 2 := by decide
theorem secp256k1_N_gt_1 : secp256k1_N > 1 := by decide
theorem secp256k1_N_lt_P : secp256k1_N < secp256k1_P := by decide
theorem secp256k1_N_ne_P : secp256k1_N ≠ secp256k1_P := by decide
theorem secp256k1_P_mod3 : secp256k1_P % 3 = 1 := rfl
theorem secp256k1_P_mod4 : secp256k1_P % 4 = 3 := rfl
theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := rfl

-- Exact Bezout coprimality witnesses for ALL m in {2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13}
def secp256k1_w2 : CoprimeWitness secp256k1_N 2 where
  u := 57896044618658097711785492504343953926418782139537452191302581570759080747169
  v := 1
  bezout := rfl

def secp256k1_w3 : CoprimeWitness secp256k1_N 3 where
  u := 77194726158210796949047323339125271901891709519383269588403442094345440996225
  v := 2
  bezout := rfl

def secp256k1_w4 : CoprimeWitness secp256k1_N 4 where
  u := 86844066927987146567678238756515930889628173209306178286953872356138621120753
  v := 3
  bezout := rfl

def secp256k1_w5 : CoprimeWitness secp256k1_N 5 where
  u := 46316835694926478169428394003475163141135025711629961753042065256607264597735
  v := 2
  bezout := rfl

def secp256k1_w6 : CoprimeWitness secp256k1_N 6 where
  u := 96493407697763496186309154173906589877364636899229086985504302617931801245281
  v := 5
  bezout := rfl

def secp256k1_w7 : CoprimeWitness secp256k1_N 7 where
  u := 33083454067804627263877424288196545100810732651164258395030046611862331855525
  v := 2
  bezout := rfl

def secp256k1_w8 : CoprimeWitness secp256k1_N 8 where
  u := 101318078082651670995624611882601919371232868744190541334779517748828391307545
  v := 7
  bezout := rfl

def secp256k1_w9 : CoprimeWitness secp256k1_N 9 where
  u := 64328938465175664124206102782604393251576424599486057990336201745287867496854
  v := 5
  bezout := rfl

def secp256k1_w10 : CoprimeWitness secp256k1_N 10 where
  u := 81054462466121336796499689506081535496986294995352433067823614199062713046036
  v := 7
  bezout := rfl

def secp256k1_w11 : CoprimeWitness secp256k1_N 11 where
  u := 73685874969201215269545172278255941360896631813956757334385103817329739132760
  v := 7
  bezout := rfl

def secp256k1_w12 : CoprimeWitness secp256k1_N 12 where
  u := 106142748467539845804940069591297248865101100589151995684054732879724981369809
  v := 11
  bezout := rfl

def secp256k1_w13 : CoprimeWitness secp256k1_N 13 where
  u := 8907083787485861186428537308360608296372120329159608029431166395501397038026
  v := 1
  bezout := rfl

def secp256k1_w_p2m1 : CoprimeWitness secp256k1_N (secp256k1_P * secp256k1_P - 1) where
  u := 81302982019396209049097209650899668021435632644531529848085039004418354616856
  v := 9414242149249839933909778176604245457285072425386198535091359931442936194284801595318887910746542693518159551760585444302621520808417948384606436419944511
  bezout := rfl

theorem secp256k1_gcd_m2 : Nat.gcd secp256k1_N 2 = 1 := coprime_witness_gcd_eq_one secp256k1_w2
theorem secp256k1_gcd_m3 : Nat.gcd secp256k1_N 3 = 1 := coprime_witness_gcd_eq_one secp256k1_w3
theorem secp256k1_gcd_m4 : Nat.gcd secp256k1_N 4 = 1 := coprime_witness_gcd_eq_one secp256k1_w4
theorem secp256k1_gcd_m5 : Nat.gcd secp256k1_N 5 = 1 := coprime_witness_gcd_eq_one secp256k1_w5
theorem secp256k1_gcd_m6 : Nat.gcd secp256k1_N 6 = 1 := coprime_witness_gcd_eq_one secp256k1_w6
theorem secp256k1_gcd_m7 : Nat.gcd secp256k1_N 7 = 1 := coprime_witness_gcd_eq_one secp256k1_w7
theorem secp256k1_gcd_m8 : Nat.gcd secp256k1_N 8 = 1 := coprime_witness_gcd_eq_one secp256k1_w8
theorem secp256k1_gcd_m9 : Nat.gcd secp256k1_N 9 = 1 := coprime_witness_gcd_eq_one secp256k1_w9
theorem secp256k1_gcd_m10 : Nat.gcd secp256k1_N 10 = 1 := coprime_witness_gcd_eq_one secp256k1_w10
theorem secp256k1_gcd_m11 : Nat.gcd secp256k1_N 11 = 1 := coprime_witness_gcd_eq_one secp256k1_w11
theorem secp256k1_gcd_m12 : Nat.gcd secp256k1_N 12 = 1 := coprime_witness_gcd_eq_one secp256k1_w12
theorem secp256k1_gcd_m13 : Nat.gcd secp256k1_N 13 = 1 := coprime_witness_gcd_eq_one secp256k1_w13
theorem secp256k1_gcd_p2m1 : Nat.gcd secp256k1_N (secp256k1_P * secp256k1_P - 1) = 1 :=
  coprime_witness_gcd_eq_one secp256k1_w_p2m1

-- Universal extension-invariant Kummer vanishing on secp256k1 for every m in {2..13}!
theorem secp256k1_kummer_vanishes_m2 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 2) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w2 iota d Q h

theorem secp256k1_kummer_vanishes_m3 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 3) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w3 iota d Q h

theorem secp256k1_kummer_vanishes_m4 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 4) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w4 iota d Q h

theorem secp256k1_kummer_vanishes_m5 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 5) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w5 iota d Q h

theorem secp256k1_kummer_vanishes_m6 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 6) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w6 iota d Q h

theorem secp256k1_kummer_vanishes_m7 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 7) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w7 iota d Q h

theorem secp256k1_kummer_vanishes_m8 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 8) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w8 iota d Q h

theorem secp256k1_kummer_vanishes_m9 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 9) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w9 iota d Q h

theorem secp256k1_kummer_vanishes_m10 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 10) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w10 iota d Q h

theorem secp256k1_kummer_vanishes_m11 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 11) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w11 iota d Q h

theorem secp256k1_kummer_vanishes_m12 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 12) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w12 iota d Q h

theorem secp256k1_kummer_vanishes_m13 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 13) (Q : G) (h : A.smul secp256k1_N Q = A.zero) :
    d.hom.fn (iota.fn Q) = C.zero := kummer_vanishes_over_all_extensions secp256k1_w13 iota d Q h

-- Universal exact m-divisibility on secp256k1 for every m in {2..13}
theorem secp256k1_divisible_m2 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 2 R = Q :=
  ⟨A.smul secp256k1_w2.u Q, exact_m_divisibility A secp256k1_w2 Q h⟩

theorem secp256k1_divisible_m3 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 3 R = Q :=
  ⟨A.smul secp256k1_w3.u Q, exact_m_divisibility A secp256k1_w3 Q h⟩

theorem secp256k1_divisible_m4 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 4 R = Q :=
  ⟨A.smul secp256k1_w4.u Q, exact_m_divisibility A secp256k1_w4 Q h⟩

theorem secp256k1_divisible_m5 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 5 R = Q :=
  ⟨A.smul secp256k1_w5.u Q, exact_m_divisibility A secp256k1_w5 Q h⟩

theorem secp256k1_divisible_m6 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 6 R = Q :=
  ⟨A.smul secp256k1_w6.u Q, exact_m_divisibility A secp256k1_w6 Q h⟩

theorem secp256k1_divisible_m7 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 7 R = Q :=
  ⟨A.smul secp256k1_w7.u Q, exact_m_divisibility A secp256k1_w7 Q h⟩

theorem secp256k1_divisible_m8 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 8 R = Q :=
  ⟨A.smul secp256k1_w8.u Q, exact_m_divisibility A secp256k1_w8 Q h⟩

theorem secp256k1_divisible_m9 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 9 R = Q :=
  ⟨A.smul secp256k1_w9.u Q, exact_m_divisibility A secp256k1_w9 Q h⟩

theorem secp256k1_divisible_m10 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 10 R = Q :=
  ⟨A.smul secp256k1_w10.u Q, exact_m_divisibility A secp256k1_w10 Q h⟩

theorem secp256k1_divisible_m11 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 11 R = Q :=
  ⟨A.smul secp256k1_w11.u Q, exact_m_divisibility A secp256k1_w11 Q h⟩

theorem secp256k1_divisible_m12 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 12 R = Q :=
  ⟨A.smul secp256k1_w12.u Q, exact_m_divisibility A secp256k1_w12 Q h⟩

theorem secp256k1_divisible_m13 {G : Type} (A : AbGroup G) (Q : G)
    (h : A.smul secp256k1_N Q = A.zero) : ∃ R : G, A.smul 13 R = Q :=
  ⟨A.smul secp256k1_w13.u Q, exact_m_divisibility A secp256k1_w13 Q h⟩

-- No non-trivial m-torsion on secp256k1 for every m in {2..13}
theorem secp256k1_no_torsion_m2 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 2 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w2 P hN hm

theorem secp256k1_no_torsion_m3 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 3 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w3 P hN hm

theorem secp256k1_no_torsion_m4 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 4 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w4 P hN hm

theorem secp256k1_no_torsion_m5 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 5 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w5 P hN hm

theorem secp256k1_no_torsion_m6 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 6 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w6 P hN hm

theorem secp256k1_no_torsion_m7 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 7 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w7 P hN hm

theorem secp256k1_no_torsion_m8 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 8 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w8 P hN hm

theorem secp256k1_no_torsion_m9 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 9 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w9 P hN hm

theorem secp256k1_no_torsion_m10 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 10 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w10 P hN hm

theorem secp256k1_no_torsion_m11 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 11 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w11 P hN hm

theorem secp256k1_no_torsion_m12 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 12 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w12 P hN hm

theorem secp256k1_no_torsion_m13 {G : Type} (A : AbGroup G) (P : G)
    (hN : A.smul secp256k1_N P = A.zero) (hm : A.smul 13 P = A.zero) : P = A.zero :=
  no_nontrivial_m_torsion A secp256k1_w13 P hN hm

/-- Hilbert-90 `F_{p^2}^*` homomorphism triviality on `secp256k1`. -/
theorem secp256k1_hilbert90_hom_fp2_trivial {G : Type} {A : AbGroup G}
    (hG : ∀ P : G, A.smul secp256k1_N P = A.zero)
    (phi : AbHom A (zmodGroup (secp256k1_P * secp256k1_P - 1) (by decide))) (Q : G) :
    phi.fn Q = (zmodGroup (secp256k1_P * secp256k1_P - 1) (by decide)).zero :=
  hilbert90_hom_fp2_trivial secp256k1_P_ge_2 secp256k1_w_p2m1 hG phi Q

-- Exact `secp256k1` Pollard-rho `2^128` security-level arithmetic bounds
theorem secp256k1_N_gt_2pow255 : secp256k1_N > 2 ^ 255 := by decide
theorem secp256k1_N_lt_2pow256 : secp256k1_N < 2 ^ 256 := by decide
theorem secp256k1_pollard_rho_128bit_barrier : (2 ^ 128 - 1) * (2 ^ 128 - 1) < secp256k1_N := by decide
theorem secp256k1_sqrt_lower_2pow127 : (2 ^ 127) * (2 ^ 127) * 2 < secp256k1_N := by decide

-- ============================================================================
-- Section 9: Additional Structural Lemmas (Cohomology 1-Cocycles, Coboundaries,
--            Quotient Equivalence, Divisibility Closure, and Unified Wall)
-- ============================================================================

/-- Cyclic `1`-cocycle over a finite group of order `2` with involution `sigma`:
    `u` is a `1`-cocycle iff `u * sigma(u) = 1` (i.e., `Norm(u) = 1`). -/
def isQuadCocycle (d : Int) (u : QuadElem) : Prop := u.norm d = 1

/-- `u` is a `1`-coboundary iff `exists alpha != 0` with `u * sigma(alpha) = alpha`. -/
def isQuadCoboundary (d : Int) (u : QuadElem) : Prop :=
  ∃ alpha : QuadElem, alpha ≠ QuadElem.zero ∧ QuadElem.mul d u alpha.frob = alpha

/-- Exact `H^1(Gal(L/K), L^*) = 0` equivalence for quadratic extensions:
    every cocycle is a coboundary, and every coboundary with nonzero norm is a cocycle! -/
theorem h1_quad_cocycle_imp_coboundary (d : Int) (u : QuadElem)
    (hc : isQuadCocycle d u) : isQuadCoboundary d u :=
  hilbert90_unified_factorization d u hc

theorem h1_quad_coboundary_imp_cocycle (d : Int) (u : QuadElem)
    (h : ∃ alpha : QuadElem, alpha.norm d ≠ 0 ∧ QuadElem.mul d u alpha.frob = alpha) :
    isQuadCocycle d u := by
  rcases h with ⟨alpha, hnz, hfac⟩
  exact hilbert90_forward_norm_one d u alpha hfac hnz

theorem h1_quad_one_is_cocycle (d : Int) : isQuadCocycle d QuadElem.one :=
  quad_norm_one d

theorem h1_quad_negOne_is_cocycle (d : Int) : isQuadCocycle d QuadElem.negOne :=
  quad_norm_negOne d

theorem h1_quad_cocycle_mul (d : Int) (u v : QuadElem)
    (hu : isQuadCocycle d u) (hv : isQuadCocycle d v) :
    isQuadCocycle d (QuadElem.mul d u v) := by
  unfold isQuadCocycle at *
  rw [quad_norm_mul, hu, hv]; rfl

theorem h1_quad_cocycle_frob (d : Int) (u : QuadElem) (hu : isQuadCocycle d u) :
    isQuadCocycle d u.frob := by
  unfold isQuadCocycle at *; rw [quad_norm_frob]; exact hu

theorem h1_quad_one_is_coboundary (d : Int) : isQuadCoboundary d QuadElem.one :=
  h1_quad_cocycle_imp_coboundary d QuadElem.one (h1_quad_one_is_cocycle d)

theorem h1_quad_negOne_is_coboundary (d : Int) : isQuadCoboundary d QuadElem.negOne :=
  h1_quad_cocycle_imp_coboundary d QuadElem.negOne (h1_quad_negOne_is_cocycle d)

/-- Exact Kummer `m`-divisibility congruence relation `x ~_m y` iff `exists R, x - y = [m]R`. -/
def kummerRel {G : Type} (A : AbGroup G) (m : Nat) (x y : G) : Prop :=
  ∃ R : G, A.add x (A.neg y) = A.smul m R

theorem kummerRel_refl {G : Type} (A : AbGroup G) (m : Nat) (x : G) :
    kummerRel A m x x :=
  ⟨A.zero, by rw [A.add_neg, ab_smul_zero_elem]⟩

theorem kummerRel_symm {G : Type} (A : AbGroup G) (m : Nat) (x y : G)
    (h : kummerRel A m x y) : kummerRel A m y x := by
  rcases h with ⟨R, hR⟩
  refine ⟨A.neg R, ?_⟩
  rw [ab_smul_neg, ← hR, ab_neg_add_dist, ab_neg_neg, A.add_comm]

theorem kummerRel_trans {G : Type} (A : AbGroup G) (m : Nat) (x y z : G)
    (h1 : kummerRel A m x y) (h2 : kummerRel A m y z) : kummerRel A m x z := by
  rcases h1 with ⟨R1, hR1⟩
  rcases h2 with ⟨R2, hR2⟩
  refine ⟨A.add R1 R2, ?_⟩
  rw [ab_smul_add_elem, ← hR1, ← hR2]
  rw [A.add_assoc x (A.neg y), ← A.add_assoc (A.neg y) y, ab_neg_add, A.zero_add]

/-- When `gcd(N, m) = 1`, EVERY two points in `E(F_p)` are Kummer-equivalent (`E(F_p)/mE(F_p)` has size 1)! -/
theorem kummerRel_total_of_coprime {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (hG : ∀ P : G, A.smul N P = A.zero) (x y : G) :
    kummerRel A m x y := by
  rcases kummer_quotient_surjective A w hG (A.add x (A.neg y)) with ⟨R, hR⟩
  exact ⟨R, hR.symm⟩

/-- Every point is Kummer-equivalent to `0` when `gcd(N, m) = 1`. -/
theorem kummerRel_zero_of_coprime {G : Type} (A : AbGroup G) {N m : Nat}
    (w : CoprimeWitness N m) (hG : ∀ P : G, A.smul N P = A.zero) (x : G) :
    kummerRel A m x A.zero :=
  kummerRel_total_of_coprime A w hG x A.zero

/-- Any `KummerCoboundary` is invariant across Kummer-equivalent points. -/
theorem kummer_coboundary_respects_rel {G K : Type} {A : AbGroup G} {C : AbGroup K} {m : Nat}
    (delta : KummerCoboundary A C m) (x y : G) (h : kummerRel A m x y) :
    delta.hom.fn x = delta.hom.fn y := by
  rcases h with ⟨R, hR⟩
  have h1 : delta.hom.fn (A.add x (A.neg y)) = C.zero := by
    rw [hR]; exact delta.vanishes_on_mul_m R
  rw [delta.hom.map_add, ab_hom_map_neg] at h1
  have h2 : C.add (C.add (delta.hom.fn x) (C.neg (delta.hom.fn y))) (delta.hom.fn y) =
            C.add C.zero (delta.hom.fn y) := congrArg (fun t => C.add t (delta.hom.fn y)) h1
  rw [C.add_assoc, ab_neg_add, C.add_zero, C.zero_add] at h2
  exact h2

/-- Pushing forward a Kummer-equivalence along any base-change inclusion `iota : E(F_p) -> E(L)`
    preserves Kummer-equivalence in `E(L)`. -/
theorem kummerRel_pushforward {G H : Type} {A : AbGroup G} {B : AbGroup H} {m : Nat}
    (iota : AbHom A B) (x y : G) (h : kummerRel A m x y) :
    kummerRel B m (iota.fn x) (iota.fn y) := by
  rcases h with ⟨R, hR⟩
  refine ⟨iota.fn R, ?_⟩
  rw [← ab_hom_map_neg, ← iota.map_add, hR, ab_hom_map_smul]

-- Additional clean algebraic facts for completeness and arithmetic verification
def coprime_witness_one (N : Nat) : CoprimeWitness N 1 :=
  ⟨1, 0, by simp⟩

theorem coprime_witness_gcd_one_nat (N : Nat) : Nat.gcd N 1 = 1 :=
  coprime_witness_gcd_eq_one (coprime_witness_one N)

theorem coprime_witness_pow2 {N m : Nat} (w : CoprimeWitness N m) :
    Nat.gcd N (m * m) = 1 :=
  coprime_witness_gcd_eq_one (coprime_witness_mul w w)

theorem coprime_witness_pow3 {N m : Nat} (w : CoprimeWitness N m) :
    Nat.gcd N (m * (m * m)) = 1 :=
  coprime_witness_gcd_eq_one (coprime_witness_mul w (coprime_witness_mul w w))

theorem coprime_witness_not_dvd {N m : Nat} (w : CoprimeWitness N m) (hm : m >= 2) :
    ¬ (m ∣ N) := by
  intro hdvd
  have h1 : m ∣ 1 := coprime_witness_dvd_one w hdvd (Nat.dvd_refl m)
  have hm1 : m = 1 := Nat.eq_one_of_dvd_one h1
  omega

theorem secp256k1_not_dvd_2 : ¬ (2 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w2 (by decide)
theorem secp256k1_not_dvd_3 : ¬ (3 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w3 (by decide)
theorem secp256k1_not_dvd_4 : ¬ (4 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w4 (by decide)
theorem secp256k1_not_dvd_5 : ¬ (5 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w5 (by decide)
theorem secp256k1_not_dvd_6 : ¬ (6 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w6 (by decide)
theorem secp256k1_not_dvd_7 : ¬ (7 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w7 (by decide)
theorem secp256k1_not_dvd_8 : ¬ (8 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w8 (by decide)
theorem secp256k1_not_dvd_9 : ¬ (9 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w9 (by decide)
theorem secp256k1_not_dvd_10 : ¬ (10 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w10 (by decide)
theorem secp256k1_not_dvd_11 : ¬ (11 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w11 (by decide)
theorem secp256k1_not_dvd_12 : ¬ (12 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w12 (by decide)
theorem secp256k1_not_dvd_13 : ¬ (13 ∣ secp256k1_N) := coprime_witness_not_dvd secp256k1_w13 (by decide)

-- Exact modular inverse checks for secp256k1_w2..w13
theorem secp256k1_inv_m2_mod : (secp256k1_w2.u * 2) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w2 secp256k1_N_gt_1
theorem secp256k1_inv_m3_mod : (secp256k1_w3.u * 3) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w3 secp256k1_N_gt_1
theorem secp256k1_inv_m4_mod : (secp256k1_w4.u * 4) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w4 secp256k1_N_gt_1
theorem secp256k1_inv_m5_mod : (secp256k1_w5.u * 5) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w5 secp256k1_N_gt_1
theorem secp256k1_inv_m6_mod : (secp256k1_w6.u * 6) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w6 secp256k1_N_gt_1
theorem secp256k1_inv_m7_mod : (secp256k1_w7.u * 7) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w7 secp256k1_N_gt_1
theorem secp256k1_inv_m8_mod : (secp256k1_w8.u * 8) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w8 secp256k1_N_gt_1
theorem secp256k1_inv_m9_mod : (secp256k1_w9.u * 9) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w9 secp256k1_N_gt_1
theorem secp256k1_inv_m10_mod : (secp256k1_w10.u * 10) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w10 secp256k1_N_gt_1
theorem secp256k1_inv_m11_mod : (secp256k1_w11.u * 11) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w11 secp256k1_N_gt_1
theorem secp256k1_inv_m12_mod : (secp256k1_w12.u * 12) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w12 secp256k1_N_gt_1
theorem secp256k1_inv_m13_mod : (secp256k1_w13.u * 13) % secp256k1_N = 1 :=
  coprime_witness_mul_mod secp256k1_w13 secp256k1_N_gt_1

-- Zero distinguishability on secp256k1 for every m in {2..13} across ALL extensions L/F_p
theorem secp256k1_indist_m2 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 2) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w2 iota d g h k1 k2

theorem secp256k1_indist_m3 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 3) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w3 iota d g h k1 k2

theorem secp256k1_indist_m4 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 4) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w4 iota d g h k1 k2

theorem secp256k1_indist_m5 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 5) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w5 iota d g h k1 k2

theorem secp256k1_indist_m6 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 6) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w6 iota d g h k1 k2

theorem secp256k1_indist_m7 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 7) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w7 iota d g h k1 k2

theorem secp256k1_indist_m8 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 8) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w8 iota d g h k1 k2

theorem secp256k1_indist_m9 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 9) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w9 iota d g h k1 k2

theorem secp256k1_indist_m10 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 10) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w10 iota d g h k1 k2

theorem secp256k1_indist_m11 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 11) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w11 iota d g h k1 k2

theorem secp256k1_indist_m12 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 12) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w12 iota d g h k1 k2

theorem secp256k1_indist_m13 {G H K : Type} {A : AbGroup G} {B : AbGroup H} {C : AbGroup K}
    (iota : AbHom A B) (d : KummerCoboundary B C 13) (g : G) (h : A.smul secp256k1_N g = A.zero)
    (k1 k2 : Nat) : d.hom.fn (iota.fn (A.smul k1 g)) = d.hom.fn (iota.fn (A.smul k2 g)) :=
  kummer_zero_distinguishability secp256k1_w13 iota d g h k1 k2

-- Concrete finite-field arithmetic identities & Hilbert-90 / CRT / Kummer examples
theorem example_h90_norm1_cayley (d t : Int) :
    (t * t + d) * (t * t + d) - d * (2 * t) * (2 * t) = (t * t - d) * (t * t - d) := by
  simp [Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub]
  have c1 : d * (2 * t) * (2 * t) = 4 * (d * (t * t)) := by
    simp [Int.mul_assoc, Int.mul_comm, Int.mul_left_comm]
  have c2 : t * t * d = d * (t * t) := by simp [Int.mul_comm]
  rw [c1, c2]; omega

theorem example_crt6_0 : crt6 0 0 = 0 := rfl
theorem example_crt6_1 : crt6 1 1 = 1 := rfl
theorem example_crt6_2 : crt6 0 2 = 2 := rfl
theorem example_crt6_3 : crt6 1 0 = 3 := rfl
theorem example_crt6_4 : crt6 0 1 = 4 := rfl
theorem example_crt6_5 : crt6 1 2 = 5 := rfl

theorem quad_add_comm (x y : QuadElem) : QuadElem.add x y = QuadElem.add y x := by
  cases x; cases y; simp [QuadElem.add, Int.add_comm]

theorem quad_add_assoc (x y z : QuadElem) :
    QuadElem.add (QuadElem.add x y) z = QuadElem.add x (QuadElem.add y z) := by
  cases x; cases y; cases z; simp [QuadElem.add, Int.add_assoc]

theorem quad_add_zero_left (x : QuadElem) : QuadElem.add QuadElem.zero x = x := by
  cases x; simp [QuadElem.add, QuadElem.zero]

theorem quad_add_zero_right (x : QuadElem) : QuadElem.add x QuadElem.zero = x := by
  cases x; simp [QuadElem.add, QuadElem.zero]

theorem quad_add_neg (x : QuadElem) : QuadElem.add x (QuadElem.neg x) = QuadElem.zero := by
  cases x; simp [QuadElem.add, QuadElem.neg, QuadElem.zero]; omega

theorem quad_mul_zero_left (d : Int) (x : QuadElem) :
    QuadElem.mul d QuadElem.zero x = QuadElem.zero := by
  cases x; simp [QuadElem.mul, QuadElem.zero]

theorem quad_mul_zero_right (d : Int) (x : QuadElem) :
    QuadElem.mul d x QuadElem.zero = QuadElem.zero := by
  rw [quad_mul_comm]; exact quad_mul_zero_left d x

theorem quad_mul_add_right (d : Int) (x y z : QuadElem) :
    QuadElem.mul d (QuadElem.add x y) z =
    QuadElem.add (QuadElem.mul d x z) (QuadElem.mul d y z) := by
  rw [quad_mul_comm, quad_mul_add_left, quad_mul_comm d z x, quad_mul_comm d z y]

theorem quad_norm_zero (d : Int) : QuadElem.zero.norm d = 0 := by
  simp [QuadElem.norm, QuadElem.zero]

theorem quad_norm_imag (d : Int) : QuadElem.imag.norm d = -d := by
  simp [QuadElem.norm, QuadElem.imag]

theorem quad_norm_neg (d : Int) (x : QuadElem) : (QuadElem.neg x).norm d = x.norm d := by
  cases x with | mk a b =>
  simp only [QuadElem.norm, QuadElem.neg]
  rw [Int.neg_mul, Int.mul_neg, Int.neg_neg, Int.mul_neg d b, Int.neg_mul, Int.mul_neg, Int.neg_neg]

theorem cubic_add_comm (u v : CubicElem) : CubicElem.add u v = CubicElem.add v u := by
  cases u; cases v; simp [CubicElem.add, Int.add_comm]

theorem cubic_add_assoc (u v w : CubicElem) :
    CubicElem.add (CubicElem.add u v) w = CubicElem.add u (CubicElem.add v w) := by
  cases u; cases v; cases w; simp [CubicElem.add, Int.add_assoc]

theorem cubic_add_zero_left (u : CubicElem) : CubicElem.add CubicElem.zero u = u := by
  cases u; simp [CubicElem.add, CubicElem.zero]

theorem cubic_add_zero_right (u : CubicElem) : CubicElem.add u CubicElem.zero = u := by
  cases u; simp [CubicElem.add, CubicElem.zero]

theorem cubic_mul_zero_left (a b : Int) (u : CubicElem) :
    CubicElem.mul a b CubicElem.zero u = CubicElem.zero := by
  cases u; simp [CubicElem.mul, CubicElem.zero]

theorem cubic_mul_zero_right (a b : Int) (u : CubicElem) :
    CubicElem.mul a b u CubicElem.zero = CubicElem.zero := by
  rw [cubic_mul_comm]; exact cubic_mul_zero_left a b u

theorem cubic_fromBase_zero : CubicElem.fromBase 0 = CubicElem.zero := rfl
theorem cubic_fromBase_one : CubicElem.fromBase 1 = CubicElem.one := rfl

/-- **CAPSTONE THEOREM (`wave101b_secp256k1_unified_kummer_wall`):**
    Simultaneously certifies for `secp256k1`:
    (1) `gcd(secp256k1_N, m) = 1` for all `m in {2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13}`;
    (2) `gcd(secp256k1_N, secp256k1_P^2 - 1) = 1` (killing `Hom(E(F_p), F_{p^2}^*)`);
    (3) `(2^128 - 1)^2 < secp256k1_N` (`2^128` Pollard-rho barrier);
    (4) For EVERY extension inclusion `iota : E(F_p) -> E(L)` and EVERY Kummer `2`- and `3`-descent
        coboundary over `L`, `(delta_2^L(iota(Q)), delta_3^L(iota(Q))) = (0, 0)` identically! -/
theorem wave101b_secp256k1_unified_kummer_wall {G H K2 K3 : Type}
    {A : AbGroup G} {B : AbGroup H} {C2 : AbGroup K2} {C3 : AbGroup K3}
    (iota : AbHom A B)
    (d2 : KummerCoboundary B C2 2) (d3 : KummerCoboundary B C3 3)
    (Q : G) (hord : A.smul secp256k1_N Q = A.zero) :
    (Nat.gcd secp256k1_N 2 = 1 ∧ Nat.gcd secp256k1_N 3 = 1 ∧
     Nat.gcd secp256k1_N 4 = 1 ∧ Nat.gcd secp256k1_N 5 = 1 ∧
     Nat.gcd secp256k1_N 6 = 1 ∧ Nat.gcd secp256k1_N 7 = 1 ∧
     Nat.gcd secp256k1_N 8 = 1 ∧ Nat.gcd secp256k1_N 9 = 1 ∧
     Nat.gcd secp256k1_N 10 = 1 ∧ Nat.gcd secp256k1_N 11 = 1 ∧
     Nat.gcd secp256k1_N 12 = 1 ∧ Nat.gcd secp256k1_N 13 = 1) ∧
    Nat.gcd secp256k1_N (secp256k1_P * secp256k1_P - 1) = 1 ∧
    (2 ^ 128 - 1) * (2 ^ 128 - 1) < secp256k1_N ∧
    (d2.hom.fn (iota.fn Q), d3.hom.fn (iota.fn Q)) = (C2.zero, C3.zero) :=
  ⟨⟨secp256k1_gcd_m2, secp256k1_gcd_m3, secp256k1_gcd_m4, secp256k1_gcd_m5,
    secp256k1_gcd_m6, secp256k1_gcd_m7, secp256k1_gcd_m8, secp256k1_gcd_m9,
    secp256k1_gcd_m10, secp256k1_gcd_m11, secp256k1_gcd_m12, secp256k1_gcd_m13⟩,
   secp256k1_gcd_p2m1,
   secp256k1_pollard_rho_128bit_barrier,
   kummer_pair_vanishes_all_extensions secp256k1_w2 secp256k1_w3 iota d2 d3 Q hord⟩

#print axioms kummer_vanishes_over_all_extensions
#print axioms hilbert90_unified_factorization
#print axioms fp3_delta2_vanishes_via_norm
#print axioms cofactor_kummer6_crt_exact
#print axioms wave101b_secp256k1_unified_kummer_wall

end GaloisCohomologyHilbert90KummerEcWall
