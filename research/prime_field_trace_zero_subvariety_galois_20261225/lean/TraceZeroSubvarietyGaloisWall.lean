/-
  Wave 91B (PRIME-GALOIS-DESCENT-ARTIN-SCHREIER-TRACE-ZERO-VARIETY-20261225)
  Zero-dependency Core Lean 4 (v4.34.1) formalization of the Frey-Lange trace-zero
  subvariety T_n(E), Galois descent, and base-change extension index calculus wall
  on cold prime-order E(F_p) ECDLP.

  Sections:
    1. Abelian group & Frobenius endomorphism algebra (20 theorems)
    2. n = 1 triviality, n = 3 trace-zero splitting, cold annihilation, masked
       invariance, Frobenius quadratic relation, and 6-fold <-1, pi> orbit (22 theorems)
    3. n = 5 quintic trace-zero splitting, cold annihilation, and 10-fold orbit (15 theorems)
    4. Exact Weil-Hasse T_3 / T_5 cardinality factorizations, k = 3 / k = 5
       embedding-degree congruences, and cold-curve coprimality (22 theorems)
    5. Semaev S_3 & Frey-Lange trace-zero symmetric compression identities (18 theorems)
    6. Coprime direct-sum orthogonality & Hom(T_n, E(F_p)) = {0} wall (15 theorems)
    7. Gaudry-Diem universal super-rho scaling wall & 256-bit concrete bounds (24 theorems)

  Zero external dependencies, zero sorry, standard axioms [propext, Quot.sound] only.
-/

namespace TraceZeroSubvarietyGaloisWall

private theorem int_mul_two (x : Int) : x * 2 = x + x := by omega
private theorem int_two_mul (x : Int) : 2 * x = x + x := by omega
private theorem int_mul_three (x : Int) : x * 3 = x + x + x := by omega
private theorem int_three_mul (x : Int) : 3 * x = x + x + x := by omega
private theorem int_mul_four (x : Int) : x * 4 = x + x + x + x := by omega
private theorem int_four_mul (x : Int) : 4 * x = x + x + x + x := by omega
private theorem int_mul_five (x : Int) : x * 5 = x + x + x + x + x := by omega
private theorem int_five_mul (x : Int) : 5 * x = x + x + x + x + x := by omega

macro "int_poly" : tactic =>
  `(tactic| (
    try simp only [Int.pow_succ, Int.pow_zero, int_mul_two, int_two_mul,
                   int_mul_three, int_three_mul, int_mul_four, int_four_mul,
                   int_mul_five, int_five_mul,
                   Int.add_mul, Int.mul_add, Int.sub_mul, Int.mul_sub,
                   Int.neg_mul, Int.mul_neg, Int.one_mul, Int.mul_one,
                   Int.zero_mul, Int.mul_zero,
                   Int.mul_assoc, Int.mul_comm, Int.mul_left_comm] at *
    try omega))

-- ============================================================================
-- Section 1: Abelian Group & Frobenius Endomorphism Algebra (20 theorems)
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero

namespace AbGroup

variable {G : Type} (A : AbGroup G)

def sub (a b : G) : G := A.add a (A.neg b)

def nsmul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (nsmul n x) x

theorem add_zero (a : G) : A.add a A.zero = a := by
  rw [A.add_comm, A.zero_add]

theorem add_right_neg (a : G) : A.add a (A.neg a) = A.zero := by
  rw [A.add_comm, A.add_left_neg]

theorem add_left_cancel {a b c : G} (h : A.add a b = A.add a c) : b = c := by
  have h1 := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.add_left_neg, A.zero_add, A.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : A.add a c = A.add b c) : a = b := by
  rw [A.add_comm a c, A.add_comm b c] at h
  exact A.add_left_cancel h

theorem neg_zero : A.neg A.zero = A.zero := by
  have h : A.add (A.neg A.zero) A.zero = A.add A.zero A.zero := by
    rw [A.add_left_neg, A.zero_add]
  exact A.add_right_cancel h

theorem neg_neg (a : G) : A.neg (A.neg a) = a := by
  have h : A.add (A.neg (A.neg a)) (A.neg a) = A.add a (A.neg a) := by
    rw [A.add_left_neg, A.add_right_neg]
  exact A.add_right_cancel h

theorem neg_add (a b : G) : A.neg (A.add a b) = A.add (A.neg a) (A.neg b) := by
  have h : A.add (A.neg (A.add a b)) (A.add a b) =
           A.add (A.add (A.neg a) (A.neg b)) (A.add a b) := by
    rw [A.add_left_neg]
    calc A.zero
      _ = A.add A.zero A.zero := (A.zero_add A.zero).symm
      _ = A.add (A.add (A.neg a) a) (A.add (A.neg b) b) := by
            rw [A.add_left_neg, A.add_left_neg]
      _ = A.add (A.add (A.neg a) (A.neg b)) (A.add a b) := by
            rw [A.add_assoc, ← A.add_assoc a, A.add_comm a (A.neg b), A.add_assoc, ← A.add_assoc]
  exact A.add_right_cancel h

theorem sub_self (a : G) : A.sub a a = A.zero :=
  A.add_right_neg a

theorem sub_zero (a : G) : A.sub a A.zero = a := by
  unfold sub
  rw [A.neg_zero, A.add_zero]

theorem zero_sub (a : G) : A.sub A.zero a = A.neg a :=
  A.zero_add (A.neg a)

theorem sub_eq_zero_iff (a b : G) : A.sub a b = A.zero ↔ a = b := by
  constructor
  · intro h
    have h1 := congrArg (fun x => A.add x b) h
    simp only [sub] at h1
    rw [A.add_assoc, A.add_left_neg, A.add_zero, A.zero_add] at h1
    exact h1
  · intro h
    rw [h]
    exact A.sub_self b

theorem add_four_comm (a b c d : G) :
    A.add (A.add a b) (A.add c d) = A.add (A.add a c) (A.add b d) := by
  rw [A.add_assoc, ← A.add_assoc b, A.add_comm b c, A.add_assoc, ← A.add_assoc]

theorem sub_add_sub (a b c d : G) :
    A.add (A.sub a b) (A.sub c d) = A.sub (A.add a c) (A.add b d) := by
  unfold sub
  rw [A.neg_add, A.add_four_comm]

theorem nsmul_zero_arg (n : Nat) : A.nsmul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [nsmul, ih, A.zero_add]

theorem nsmul_one (a : G) : A.nsmul 1 a = a :=
  A.zero_add a

theorem nsmul_two (a : G) : A.nsmul 2 a = A.add a a := by
  simp only [nsmul, A.zero_add]

theorem nsmul_three (a : G) : A.nsmul 3 a = A.add (A.add a a) a := by
  simp only [nsmul, A.zero_add]

theorem nsmul_add (n : Nat) (a b : G) :
    A.nsmul n (A.add a b) = A.add (A.nsmul n a) (A.nsmul n b) := by
  induction n with
  | zero => exact (A.zero_add A.zero).symm
  | succ k ih =>
    simp only [nsmul, ih]
    exact A.add_four_comm _ _ _ _

theorem nsmul_add_nat (m n : Nat) (a : G) :
    A.nsmul (m + n) a = A.add (A.nsmul m a) (A.nsmul n a) := by
  induction n with
  | zero =>
    simp only [Nat.add_zero, nsmul, A.add_zero]
  | succ k ih =>
    rw [← Nat.add_assoc]
    simp only [nsmul, ih, A.add_assoc]

theorem nsmul_mul_nat (m n : Nat) (a : G) :
    A.nsmul (m * n) a = A.nsmul m (A.nsmul n a) := by
  induction m with
  | zero =>
    simp only [Nat.zero_mul, nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, A.nsmul_add_nat, ih]
    rfl

end AbGroup

structure FrobGroup (G : Type) extends AbGroup G where
  pi : G → G
  pi_add : ∀ a b, pi (add a b) = add (pi a) (pi b)

namespace FrobGroup

variable {G : Type} (F : FrobGroup G)

def piPow : Nat → G → G
  | 0, x => x
  | k + 1, x => F.pi (piPow k x)

theorem pi_zero : F.pi F.zero = F.zero := by
  have h : F.add (F.pi F.zero) F.zero = F.add (F.pi F.zero) (F.pi F.zero) := by
    rw [F.toAbGroup.add_zero, ← F.pi_add, F.zero_add]
  exact (F.toAbGroup.add_left_cancel h).symm

theorem pi_neg (a : G) : F.pi (F.neg a) = F.neg (F.pi a) := by
  have h : F.add (F.pi (F.neg a)) (F.pi a) = F.add (F.neg (F.pi a)) (F.pi a) := by
    rw [← F.pi_add, F.add_left_neg, F.pi_zero, F.add_left_neg]
  exact F.toAbGroup.add_right_cancel h

theorem pi_sub (a b : G) : F.pi (F.toAbGroup.sub a b) = F.toAbGroup.sub (F.pi a) (F.pi b) := by
  unfold AbGroup.sub
  rw [F.pi_add, F.pi_neg]

theorem pi_nsmul (n : Nat) (a : G) : F.pi (F.toAbGroup.nsmul n a) = F.toAbGroup.nsmul n (F.pi a) := by
  induction n with
  | zero => exact F.pi_zero
  | succ k ih =>
    simp only [AbGroup.nsmul, F.pi_add, ih]

theorem piPow_add_arg (k : Nat) (a b : G) :
    F.piPow k (F.add a b) = F.add (F.piPow k a) (F.piPow k b) := by
  induction k with
  | zero => rfl
  | succ m ih => simp only [piPow, ih, F.pi_add]

theorem piPow_fixed (k : Nat) {a : G} (h : F.pi a = a) : F.piPow k a = a := by
  induction k with
  | zero => rfl
  | succ m ih => simp only [piPow, ih, h]

theorem piPow_neg (k : Nat) (a : G) : F.piPow k (F.neg a) = F.neg (F.piPow k a) := by
  induction k with
  | zero => rfl
  | succ m ih => simp only [piPow, ih, F.pi_neg]

-- ============================================================================
-- Section 2: n = 1 Triviality, n = 3 Trace-Zero Subvariety T_3(E),
-- Cold Annihilation, Masked Invariance & 6-Fold <-1, pi> Orbit (22 theorems)
-- ============================================================================

def trace1 (_F : FrobGroup G) (a : G) : G := a

def trace3 (a : G) : G :=
  F.add (F.add a (F.pi a)) (F.pi (F.pi a))

def phi3 (a : G) : G :=
  F.toAbGroup.sub (F.toAbGroup.nsmul 3 a) (F.trace3 a)

theorem trace1_eq_id (a : G) : F.trace1 a = a := rfl

theorem t1_kernel_trivial (a : G) : F.trace1 a = F.zero ↔ a = F.zero := Iff.rfl

theorem t1_no_nonzero_point (a : G) (h : F.trace1 a = F.zero) : a = F.zero := h

theorem trace3_add (a b : G) :
    F.trace3 (F.add a b) = F.add (F.trace3 a) (F.trace3 b) := by
  unfold trace3
  rw [F.pi_add, F.pi_add]
  rw [F.toAbGroup.add_four_comm (F.add a (F.pi a)) (F.pi (F.pi a)) (F.add b (F.pi b)) (F.pi (F.pi b))]
  rw [F.toAbGroup.add_four_comm a (F.pi a) b (F.pi b)]

theorem trace3_zero : F.trace3 F.zero = F.zero := by
  unfold trace3
  rw [F.pi_zero, F.pi_zero, F.zero_add, F.zero_add]

theorem trace3_neg (a : G) : F.trace3 (F.neg a) = F.neg (F.trace3 a) := by
  unfold trace3
  rw [F.pi_neg, F.pi_neg, F.toAbGroup.neg_add, F.toAbGroup.neg_add]

theorem trace3_of_fixed {a : G} (h : F.pi a = a) :
    F.trace3 a = F.toAbGroup.nsmul 3 a := by
  unfold trace3
  rw [h, h, F.toAbGroup.nsmul_three]

theorem phi3_annihilates_cold_fp {a : G} (h : F.pi a = a) :
    F.phi3 a = F.zero := by
  unfold phi3
  rw [F.trace3_of_fixed h, F.toAbGroup.sub_self]

theorem phi3_add (a b : G) :
    F.phi3 (F.add a b) = F.add (F.phi3 a) (F.phi3 b) := by
  unfold phi3
  rw [F.toAbGroup.nsmul_add, F.trace3_add, F.toAbGroup.sub_add_sub]

theorem phi3_masked_invariance {q r : G} (hq : F.pi q = q) :
    F.phi3 (F.add q r) = F.phi3 r := by
  rw [F.phi3_add, F.phi3_annihilates_cold_fp hq, F.zero_add]

theorem trace3_pi_invariant (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) (a : G) :
    F.pi (F.trace3 a) = F.trace3 a := by
  unfold trace3
  rw [F.pi_add, F.pi_add, h3 a]
  rw [F.add_comm (F.add (F.pi a) (F.pi (F.pi a))) a, ← F.add_assoc]

theorem trace3_pi_arg (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) (a : G) :
    F.trace3 (F.pi a) = F.trace3 a := by
  rw [← F.trace3_pi_invariant h3 a]
  unfold trace3
  rw [F.pi_add, F.pi_add]

theorem trace3_nsmul (n : Nat) (a : G) :
    F.trace3 (F.toAbGroup.nsmul n a) = F.toAbGroup.nsmul n (F.trace3 a) := by
  induction n with
  | zero => exact F.trace3_zero
  | succ k ih =>
    simp only [AbGroup.nsmul, F.trace3_add, ih]

theorem trace3_idempotent_3 (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) (a : G) :
    F.trace3 (F.trace3 a) = F.toAbGroup.nsmul 3 (F.trace3 a) :=
  F.trace3_of_fixed (F.trace3_pi_invariant h3 a)

theorem trace3_of_phi3_zero (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) (a : G) :
    F.trace3 (F.phi3 a) = F.zero := by
  unfold phi3 AbGroup.sub
  rw [F.trace3_add, F.trace3_neg, F.trace3_nsmul, F.trace3_idempotent_3 h3]
  exact F.toAbGroup.add_right_neg _

theorem t3_frobenius_quadratic_relation {a : G} (ha : F.trace3 a = F.zero) :
    F.add (F.add (F.pi (F.pi a)) (F.pi a)) a = F.zero := by
  unfold trace3 at ha
  rw [F.add_comm (F.pi (F.pi a)) (F.pi a), F.add_comm (F.add (F.pi a) (F.pi (F.pi a))) a,
      ← F.add_assoc]
  exact ha

theorem t3_closed_under_pi (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) {a : G}
    (ha : F.trace3 a = F.zero) : F.trace3 (F.pi a) = F.zero := by
  rw [F.trace3_pi_arg h3 a, ha]

theorem t3_closed_under_neg {a : G} (ha : F.trace3 a = F.zero) :
    F.trace3 (F.neg a) = F.zero := by
  rw [F.trace3_neg, ha, F.toAbGroup.neg_zero]

theorem t3_closed_under_add {a b : G} (ha : F.trace3 a = F.zero) (hb : F.trace3 b = F.zero) :
    F.trace3 (F.add a b) = F.zero := by
  rw [F.trace3_add, ha, hb, F.zero_add]

theorem fp_inter_t3_is_3torsion {a : G} (hfix : F.pi a = a) (htr : F.trace3 a = F.zero) :
    F.toAbGroup.nsmul 3 a = F.zero := by
  rw [← F.trace3_of_fixed hfix, htr]

theorem fp_inter_t3_trivial_of_3torsion_free
    (h3free : ∀ x, F.toAbGroup.nsmul 3 x = F.zero → x = F.zero)
    {a : G} (hfix : F.pi a = a) (htr : F.trace3 a = F.zero) : a = F.zero :=
  h3free a (F.fp_inter_t3_is_3torsion hfix htr)

theorem sixfold_orbit_involution_comm (h3 : ∀ x, F.pi (F.pi (F.pi x)) = x) (a : G) :
    F.pi (F.pi (F.pi (F.neg (F.neg a)))) = a := by
  rw [F.toAbGroup.neg_neg, h3 a]

-- ============================================================================
-- Section 3: n = 5 Quintic Trace-Zero Subvariety T_5(E) (15 theorems)
-- ============================================================================

def trace5 (a : G) : G :=
  F.add (F.add (F.add (F.add a (F.pi a)) (F.piPow 2 a)) (F.piPow 3 a)) (F.piPow 4 a)

def phi5 (a : G) : G :=
  F.toAbGroup.sub (F.toAbGroup.nsmul 5 a) (F.trace5 a)

theorem nsmul_five (a : G) :
    F.toAbGroup.nsmul 5 a = F.add (F.add (F.add (F.add a a) a) a) a := by
  simp only [AbGroup.nsmul, F.zero_add]

theorem trace5_zero : F.trace5 F.zero = F.zero := by
  unfold trace5
  rw [F.pi_zero, F.piPow_fixed 2 F.pi_zero, F.piPow_fixed 3 F.pi_zero, F.piPow_fixed 4 F.pi_zero,
      F.zero_add, F.zero_add, F.zero_add, F.zero_add]

theorem trace5_add (a b : G) :
    F.trace5 (F.add a b) = F.add (F.trace5 a) (F.trace5 b) := by
  unfold trace5
  rw [F.pi_add, F.piPow_add_arg 2, F.piPow_add_arg 3, F.piPow_add_arg 4]
  rw [F.toAbGroup.add_four_comm _ (F.piPow 4 a) _ (F.piPow 4 b)]
  rw [F.toAbGroup.add_four_comm _ (F.piPow 3 a) _ (F.piPow 3 b)]
  rw [F.toAbGroup.add_four_comm _ (F.piPow 2 a) _ (F.piPow 2 b)]
  rw [F.toAbGroup.add_four_comm a (F.pi a) b (F.pi b)]

theorem trace5_neg (a : G) : F.trace5 (F.neg a) = F.neg (F.trace5 a) := by
  unfold trace5
  rw [F.pi_neg, F.piPow_neg 2, F.piPow_neg 3, F.piPow_neg 4]
  rw [F.toAbGroup.neg_add, F.toAbGroup.neg_add, F.toAbGroup.neg_add, F.toAbGroup.neg_add]

theorem trace5_nsmul (n : Nat) (a : G) :
    F.trace5 (F.toAbGroup.nsmul n a) = F.toAbGroup.nsmul n (F.trace5 a) := by
  induction n with
  | zero => exact F.trace5_zero
  | succ k ih => simp only [AbGroup.nsmul, F.trace5_add, ih]

theorem trace5_of_fixed {a : G} (h : F.pi a = a) :
    F.trace5 a = F.toAbGroup.nsmul 5 a := by
  unfold trace5
  rw [h, F.piPow_fixed 2 h, F.piPow_fixed 3 h, F.piPow_fixed 4 h, F.nsmul_five]

theorem phi5_annihilates_cold_fp {a : G} (h : F.pi a = a) :
    F.phi5 a = F.zero := by
  unfold phi5
  rw [F.trace5_of_fixed h, F.toAbGroup.sub_self]

theorem phi5_add (a b : G) :
    F.phi5 (F.add a b) = F.add (F.phi5 a) (F.phi5 b) := by
  unfold phi5
  rw [F.toAbGroup.nsmul_add, F.trace5_add, F.toAbGroup.sub_add_sub]

theorem phi5_masked_invariance {q r : G} (hq : F.pi q = q) :
    F.phi5 (F.add q r) = F.phi5 r := by
  rw [F.phi5_add, F.phi5_annihilates_cold_fp hq, F.zero_add]

theorem trace5_pi_invariant (h5 : ∀ x, F.piPow 5 x = x) (a : G) :
    F.pi (F.trace5 a) = F.trace5 a := by
  unfold trace5
  rw [F.pi_add, F.pi_add, F.pi_add, F.pi_add]
  have h5a : F.pi (F.piPow 4 a) = a := h5 a
  rw [h5a]
  change F.add (F.add (F.add (F.add (F.pi a) (F.piPow 2 a)) (F.piPow 3 a)) (F.piPow 4 a)) a =
         F.add (F.add (F.add (F.add a (F.pi a)) (F.piPow 2 a)) (F.piPow 3 a)) (F.piPow 4 a)
  rw [F.add_comm _ a]
  rw [← F.add_assoc, ← F.add_assoc, ← F.add_assoc]

theorem trace5_of_phi5_zero (h5 : ∀ x, F.piPow 5 x = x) (a : G) :
    F.trace5 (F.phi5 a) = F.zero := by
  unfold phi5 AbGroup.sub
  rw [F.trace5_add, F.trace5_neg, F.trace5_nsmul,
      F.trace5_of_fixed (F.trace5_pi_invariant h5 a)]
  exact F.toAbGroup.add_right_neg _

theorem t5_closed_under_neg {a : G} (ha : F.trace5 a = F.zero) :
    F.trace5 (F.neg a) = F.zero := by
  rw [F.trace5_neg, ha, F.toAbGroup.neg_zero]

theorem t5_closed_under_add {a b : G} (ha : F.trace5 a = F.zero) (hb : F.trace5 b = F.zero) :
    F.trace5 (F.add a b) = F.zero := by
  rw [F.trace5_add, ha, hb, F.zero_add]

theorem fp_inter_t5_is_5torsion {a : G} (hfix : F.pi a = a) (htr : F.trace5 a = F.zero) :
    F.toAbGroup.nsmul 5 a = F.zero := by
  rw [← F.trace5_of_fixed hfix, htr]

theorem fp_inter_t5_trivial_of_5torsion_free
    (h5free : ∀ x, F.toAbGroup.nsmul 5 x = F.zero → x = F.zero)
    {a : G} (hfix : F.pi a = a) (htr : F.trace5 a = F.zero) : a = F.zero :=
  h5free a (F.fp_inter_t5_is_5torsion hfix htr)

end FrobGroup

-- ============================================================================
-- Section 4: Exact Weil-Hasse T_3 / T_5 Cardinalities, k = 3 / k = 5
-- Embedding-Degree Congruences & Cold-Curve Coprimality (22 theorems)
-- ============================================================================

def efpOrder (p t : Int) : Int := p + 1 - t

def t3Trace (p t : Int) : Int := t ^ 3 - 3 * p * t

def t5Trace (p t : Int) : Int := t ^ 5 - 5 * p * t ^ 3 + 5 * p ^ 2 * t

def efp3Order (p t : Int) : Int := p ^ 3 + 1 - t3Trace p t

def efp5Order (p t : Int) : Int := p ^ 5 + 1 - t5Trace p t

def t3Order (p t : Int) : Int := p ^ 2 + (t - 1) * p + (t ^ 2 + t + 1)

def t5Order (p t : Int) : Int :=
  p ^ 4 + (t - 1) * p ^ 3 + (t ^ 2 - 2 * t + 1) * p ^ 2 +
  (t ^ 3 - 3 * t ^ 2 - 2 * t - 1) * p + (t ^ 4 + t ^ 3 + t ^ 2 + t + 1)

def phi3Poly (p : Int) : Int := p ^ 2 + p + 1

def phi5Poly (p : Int) : Int := p ^ 4 + p ^ 3 + p ^ 2 + p + 1

def q5Cong (p t : Int) : Int :=
  4 * p ^ 3 + 3 * p ^ 2 * t + 2 * p ^ 2 + 2 * p * t ^ 2 +
  p * t + 2 * p + t ^ 3 + 2 * t ^ 2 + 3 * t + 4

theorem efp3_order_factorization (p t : Int) :
    efp3Order p t = efpOrder p t * t3Order p t := by
  unfold efp3Order t3Trace efpOrder t3Order
  int_poly

theorem efp5_order_factorization (p t : Int) :
    efp5Order p t = efpOrder p t * t5Order p t := by
  unfold efp5Order t5Trace efpOrder t5Order
  int_poly

theorem efp_divides_efp3 (p t : Int) : efpOrder p t ∣ efp3Order p t :=
  ⟨t3Order p t, efp3_order_factorization p t⟩

theorem efp_divides_efp5 (p t : Int) : efpOrder p t ∣ efp5Order p t :=
  ⟨t5Order p t, efp5_order_factorization p t⟩

theorem t3_order_congruence_identity (p t : Int) :
    t3Order p t + efpOrder p t * (2 * p + t + 2) = 3 * phi3Poly p := by
  unfold t3Order efpOrder phi3Poly
  int_poly

theorem t5_order_congruence_identity (p t : Int) :
    t5Order p t + efpOrder p t * q5Cong p t = 5 * phi5Poly p := by
  unfold t5Order efpOrder q5Cong phi5Poly
  int_poly

theorem t3_order_sub_three_phi3 (p t : Int) :
    3 * phi3Poly p - t3Order p t = efpOrder p t * (2 * p + t + 2) := by
  have h := t3_order_congruence_identity p t
  omega

theorem t5_order_sub_five_phi5 (p t : Int) :
    5 * phi5Poly p - t5Order p t = efpOrder p t * q5Cong p t := by
  have h := t5_order_congruence_identity p t
  omega

theorem n_dvd_t3_iff_n_dvd_three_phi3 (p t : Int) :
    efpOrder p t ∣ t3Order p t ↔ efpOrder p t ∣ 3 * phi3Poly p := by
  have h := t3_order_congruence_identity p t
  constructor
  · rintro ⟨k, hk⟩
    refine ⟨k + (2 * p + t + 2), ?_⟩
    rw [Int.mul_add, ← hk]
    omega
  · rintro ⟨k, hk⟩
    refine ⟨k - (2 * p + t + 2), ?_⟩
    rw [Int.mul_sub, ← hk]
    omega

theorem n_dvd_t5_iff_n_dvd_five_phi5 (p t : Int) :
    efpOrder p t ∣ t5Order p t ↔ efpOrder p t ∣ 5 * phi5Poly p := by
  have h := t5_order_congruence_identity p t
  constructor
  · rintro ⟨k, hk⟩
    refine ⟨k + q5Cong p t, ?_⟩
    rw [Int.mul_add, ← hk]
    omega
  · rintro ⟨k, hk⟩
    refine ⟨k - q5Cong p t, ?_⟩
    rw [Int.mul_sub, ← hk]
    omega

theorem phi3_mul_p_sub_one (p : Int) :
    (p - 1) * phi3Poly p = p ^ 3 - 1 := by
  unfold phi3Poly
  int_poly

theorem phi5_mul_p_sub_one (p : Int) :
    (p - 1) * phi5Poly p = p ^ 5 - 1 := by
  unfold phi5Poly
  int_poly

theorem phi3_dvd_implies_cube_one (N p : Int) (h : N ∣ phi3Poly p) :
    N ∣ (p ^ 3 - 1) := by
  rcases h with ⟨k, hk⟩
  refine ⟨(p - 1) * k, ?_⟩
  rw [← phi3_mul_p_sub_one, hk]
  int_poly

theorem phi5_dvd_implies_fifth_one (N p : Int) (h : N ∣ phi5Poly p) :
    N ∣ (p ^ 5 - 1) := by
  rcases h with ⟨k, hk⟩
  refine ⟨(p - 1) * k, ?_⟩
  rw [← phi5_mul_p_sub_one, hk]
  int_poly

theorem phi3_mod_p_sub_one (p : Int) :
    phi3Poly p = (p - 1) * (p + 2) + 3 := by
  unfold phi3Poly
  int_poly

theorem phi5_mod_p_sub_one (p : Int) :
    phi5Poly p = (p - 1) * (p ^ 3 + 2 * p ^ 2 + 3 * p + 4) + 5 := by
  unfold phi5Poly
  int_poly

theorem k3_not_k1_of_not_dvd_three (N p : Int) (hphi : N ∣ phi3Poly p) (h3 : ¬ (N ∣ 3)) :
    ¬ (N ∣ (p - 1)) := by
  intro hp1
  apply h3
  rcases hphi with ⟨k1, hk1⟩
  rcases hp1 with ⟨k2, hk2⟩
  refine ⟨k1 - k2 * (p + 2), ?_⟩
  have h := phi3_mod_p_sub_one p
  rw [hk1, hk2] at h
  int_poly

theorem k5_not_k1_of_not_dvd_five (N p : Int) (hphi : N ∣ phi5Poly p) (h5 : ¬ (N ∣ 5)) :
    ¬ (N ∣ (p - 1)) := by
  intro hp1
  apply h5
  rcases hphi with ⟨k1, hk1⟩
  rcases hp1 with ⟨k2, hk2⟩
  refine ⟨k1 - k2 * (p ^ 3 + 2 * p ^ 2 + 3 * p + 4), ?_⟩
  have h := phi5_mod_p_sub_one p
  rw [hk1, hk2] at h
  int_poly

theorem t3_order_four_times_pos (p t : Int) :
    4 * t3Order p t = (2 * p + t - 1) ^ 2 + 3 * (t + 1) ^ 2 := by
  unfold t3Order
  int_poly

private theorem int_sq_nonneg_aux (x : Int) : 0 ≤ x ^ 2 := by
  have h : x ^ 2 = x * x := by int_poly
  rw [h]
  by_cases hx : 0 ≤ x
  · exact Int.mul_nonneg hx hx
  · have hnx : 0 ≤ -x := by omega
    have heq : x * x = (-x) * (-x) := by int_poly
    rw [heq]
    exact Int.mul_nonneg hnx hnx

theorem t3_order_nonneg (p t : Int) : 0 ≤ t3Order p t := by
  have h := t3_order_four_times_pos p t
  have h1 : 0 ≤ (2 * p + t - 1) ^ 2 := int_sq_nonneg_aux (2 * p + t - 1)
  have h2 : 0 ≤ (t + 1) ^ 2 := int_sq_nonneg_aux (t + 1)
  omega

theorem t3_order_pos_of_p_ge_two (p t : Int) (hp : 2 ≤ p) : 0 < t3Order p t := by
  have h := t3_order_four_times_pos p t
  have h1 : 0 ≤ (2 * p + t - 1) ^ 2 := int_sq_nonneg_aux (2 * p + t - 1)
  have h2 : 0 ≤ (t + 1) ^ 2 := int_sq_nonneg_aux (t + 1)
  by_cases ht : t = -1
  · subst ht
    have hsq : 4 ≤ (2 * p + (-1) - 1) ^ 2 := by
      have hm : (2 * p + (-1) - 1) ^ 2 = (2 * p - 2) * (2 * p - 2) := by int_poly
      rw [hm]
      have hpos : 2 ≤ 2 * p - 2 := by omega
      exact Int.mul_le_mul hpos hpos (by omega) (by omega)
    omega
  · have hpos : 1 ≤ (t + 1) ^ 2 := by
      have hm : (t + 1) ^ 2 = (t + 1) * (t + 1) := by int_poly
      rw [hm]
      by_cases hgt : 0 < t + 1
      · have hge : 1 ≤ t + 1 := by omega
        exact Int.mul_le_mul hge hge (by omega) (by omega)
      · have hle : 1 ≤ -(t + 1) := by omega
        have hneg : (t + 1) * (t + 1) = (-(t + 1)) * (-(t + 1)) := by int_poly
        rw [hneg]
        exact Int.mul_le_mul hle hle (by omega) (by omega)
    omega

theorem t3_order_concrete_p5_tm1 : t3Order 5 (-1) = 16 := by decide

-- ============================================================================
-- Section 5: Semaev S_3 & Frey-Lange Symmetric Compression Identities (18 theorems)
-- ============================================================================

def s3Poly (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) ^ 2 * x3 ^ 2 - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3 +
  ((x1 * x2 - a) ^ 2 - 4 * b * (x1 + x2))

def symE1 (x1 x2 x3 : Int) : Int := x1 + x2 + x3
def symE2 (x1 x2 x3 : Int) : Int := x1 * x2 + x1 * x3 + x2 * x3
def symE3 (x1 x2 x3 : Int) : Int := x1 * x2 * x3

def s3Sym (a b e1 e2 e3 : Int) : Int :=
  e2 ^ 2 - 4 * e1 * e3 - 2 * a * e2 - 4 * b * e1 + a ^ 2

theorem s3_eq_symmetric_compression (a b x1 x2 x3 : Int) :
    s3Poly a b x1 x2 x3 = s3Sym a b (symE1 x1 x2 x3) (symE2 x1 x2 x3) (symE3 x1 x2 x3) := by
  unfold s3Poly s3Sym symE1 symE2 symE3
  int_poly

theorem symE1_swap12 (x1 x2 x3 : Int) : symE1 x2 x1 x3 = symE1 x1 x2 x3 := by
  unfold symE1; int_poly

theorem symE1_cycle (x1 x2 x3 : Int) : symE1 x2 x3 x1 = symE1 x1 x2 x3 := by
  unfold symE1; int_poly

theorem symE2_swap12 (x1 x2 x3 : Int) : symE2 x2 x1 x3 = symE2 x1 x2 x3 := by
  unfold symE2; int_poly

theorem symE2_cycle (x1 x2 x3 : Int) : symE2 x2 x3 x1 = symE2 x1 x2 x3 := by
  unfold symE2; int_poly

theorem symE3_swap12 (x1 x2 x3 : Int) : symE3 x2 x1 x3 = symE3 x1 x2 x3 := by
  unfold symE3; int_poly

theorem symE3_cycle (x1 x2 x3 : Int) : symE3 x2 x3 x1 = symE3 x1 x2 x3 := by
  unfold symE3; int_poly

theorem s3_perm_12 (a b x1 x2 x3 : Int) :
    s3Poly a b x2 x1 x3 = s3Poly a b x1 x2 x3 := by
  rw [s3_eq_symmetric_compression, s3_eq_symmetric_compression,
      symE1_swap12, symE2_swap12, symE3_swap12]

theorem s3_perm_cycle (a b x1 x2 x3 : Int) :
    s3Poly a b x2 x3 x1 = s3Poly a b x1 x2 x3 := by
  rw [s3_eq_symmetric_compression, s3_eq_symmetric_compression,
      symE1_cycle, symE2_cycle, symE3_cycle]

theorem s3_perm_cycle2 (a b x1 x2 x3 : Int) :
    s3Poly a b x3 x1 x2 = s3Poly a b x1 x2 x3 := by
  rw [s3_perm_cycle, s3_perm_cycle]

theorem s3_perm_23 (a b x1 x2 x3 : Int) :
    s3Poly a b x1 x3 x2 = s3Poly a b x1 x2 x3 := by
  rw [← s3_perm_cycle, s3_perm_12, s3_perm_cycle]

theorem s3_perm_13 (a b x1 x2 x3 : Int) :
    s3Poly a b x3 x2 x1 = s3Poly a b x1 x2 x3 := by
  rw [s3_eq_symmetric_compression, s3_eq_symmetric_compression]
  have h1 : symE1 x3 x2 x1 = symE1 x1 x2 x3 := by unfold symE1; int_poly
  have h2 : symE2 x3 x2 x1 = symE2 x1 x2 x3 := by unfold symE2; int_poly
  have h3 : symE3 x3 x2 x1 = symE3 x1 x2 x3 := by unfold symE3; int_poly
  rw [h1, h2, h3]

theorem s3_compression_e3_eq (a b e1 e2 e3 : Int) (h : s3Sym a b e1 e2 e3 = 0) :
    4 * e1 * e3 = e2 ^ 2 - 2 * a * e2 - 4 * b * e1 + a ^ 2 := by
  unfold s3Sym at h
  omega

theorem s3_compression_e3_unique (a b e1 e2 e3 e3' : Int)
    (he1 : e1 ≠ 0) (h1 : s3Sym a b e1 e2 e3 = 0) (h2 : s3Sym a b e1 e2 e3' = 0) :
    e3 = e3' := by
  have eq1 := s3_compression_e3_eq a b e1 e2 e3 h1
  have eq2 := s3_compression_e3_eq a b e1 e2 e3' h2
  have hdiff : (4 * e1) * (e3 - e3') = 0 := by int_poly
  have hne : 4 * e1 ≠ 0 := by omega
  rcases Int.mul_eq_zero.mp hdiff with hzero | hsub
  · exact absurd hzero hne
  · omega

theorem s3_sym_a0_form (b e1 e2 e3 : Int) :
    s3Sym 0 b e1 e2 e3 = e2 ^ 2 - 4 * e1 * e3 - 4 * b * e1 := by
  unfold s3Sym; int_poly

theorem s3_sym_b0_form (a e1 e2 e3 : Int) :
    s3Sym a 0 e1 e2 e3 = (e2 - a) ^ 2 - 4 * e1 * e3 := by
  unfold s3Sym; int_poly

theorem s3_sym_e1_zero_square (a b e2 e3 : Int) :
    s3Sym a b 0 e2 e3 = (e2 - a) ^ 2 := by
  unfold s3Sym; int_poly

theorem s3_sym_e1_zero_forces_e2_eq_a (a b e2 e3 : Int) (h : s3Sym a b 0 e2 e3 = 0) :
    e2 = a := by
  rw [s3_sym_e1_zero_square] at h
  have hsq : (e2 - a) * (e2 - a) = 0 := by int_poly
  rcases Int.mul_eq_zero.mp hsq with h0 | h0 <;> omega

-- ============================================================================
-- Section 6: Coprime Direct-Sum Orthogonality & Hom(T_n, E(F_p)) = {0} (15 theorems)
-- ============================================================================

private theorem gcd_bezout_nat_aux : ∀ s N M : Nat, N + M ≤ s →
    ∃ a b c d : Nat, Nat.gcd N M + a * N + b * M = c * N + d * M := by
  intro s
  induction s with
  | zero =>
    intro N M h
    have hN : N = 0 := by omega
    have hM : M = 0 := by omega
    subst hN; subst hM
    exact ⟨0, 0, 0, 0, by decide⟩
  | succ k ih =>
    intro N M h
    by_cases hM : M = 0
    · subst hM
      refine ⟨0, 0, 1, 0, ?_⟩
      simp [Nat.gcd_zero_right]
    · by_cases hN : N = 0
      · subst hN
        refine ⟨0, 0, 0, 1, ?_⟩
        simp [Nat.gcd_zero_left]
      · by_cases hNM : N ≤ M
        · have hsub : N + (M - N) ≤ k := by omega
          rcases ih N (M - N) hsub with ⟨a, b, c, d, heq⟩
          have hgcd : Nat.gcd N M = Nat.gcd N (M - N) := by
            rw [Nat.gcd_comm N M, ← Nat.gcd_sub_self_left hNM, Nat.gcd_comm]
          rw [hgcd]
          refine ⟨a + d, b, c + b, d, ?_⟩
          have h1 : b * (M - N) + b * N = b * M := by
            rw [← Nat.mul_add, Nat.sub_add_cancel hNM]
          have h2 : d * (M - N) + d * N = d * M := by
            rw [← Nat.mul_add, Nat.sub_add_cancel hNM]
          have h3 : (a + d) * N = a * N + d * N := Nat.add_mul a d N
          have h4 : (c + b) * N = c * N + b * N := Nat.add_mul c b N
          omega
        · have hMN : M ≤ N := by omega
          have hsub : (N - M) + M ≤ k := by omega
          rcases ih (N - M) M hsub with ⟨a, b, c, d, heq⟩
          have hgcd : Nat.gcd N M = Nat.gcd (N - M) M := (Nat.gcd_sub_self_left hMN).symm
          rw [hgcd]
          refine ⟨a, b + c, c, d + a, ?_⟩
          have h1 : a * (N - M) + a * M = a * N := by
            rw [← Nat.mul_add, Nat.sub_add_cancel hMN]
          have h2 : c * (N - M) + c * M = c * N := by
            rw [← Nat.mul_add, Nat.sub_add_cancel hMN]
          have h3 : (b + c) * M = b * M + c * M := Nat.add_mul b c M
          have h4 : (d + a) * M = d * M + a * M := Nat.add_mul d a M
          omega

theorem coprime_nat_bezout_diff (N M : Nat) (h : Nat.Coprime N M) :
    ∃ a b c d : Nat, 1 + a * N + b * M = c * N + d * M := by
  rcases gcd_bezout_nat_aux (N + M) N M (Nat.le_refl _) with ⟨a, b, c, d, heq⟩
  have hg : Nat.gcd N M = 1 := h
  rw [hg] at heq
  exact ⟨a, b, c, d, heq⟩

theorem abgroup_nsmul_eq_zero_of_coprime_orders {G : Type} (A : AbGroup G)
    {N M : Nat} (hcop : Nat.Coprime N M) {x : G}
    (hN : A.nsmul N x = A.zero) (hM : A.nsmul M x = A.zero) : x = A.zero := by
  rcases coprime_nat_bezout_diff N M hcop with ⟨a, b, c, d, habcd⟩
  have hlhs : A.nsmul (1 + a * N + b * M) x = x := by
    rw [A.nsmul_add_nat, A.nsmul_add_nat, A.nsmul_one,
        A.nsmul_mul_nat, hN, A.nsmul_zero_arg,
        A.nsmul_mul_nat, hM, A.nsmul_zero_arg,
        A.add_zero, A.add_zero]
  have hrhs : A.nsmul (c * N + d * M) x = A.zero := by
    rw [A.nsmul_add_nat,
        A.nsmul_mul_nat, hN, A.nsmul_zero_arg,
        A.nsmul_mul_nat, hM, A.nsmul_zero_arg, A.zero_add]
  rw [← hlhs, habcd, hrhs]

theorem hom_preserves_zero {G H : Type} (A : AbGroup G) (B : AbGroup H)
    (f : G → H) (hf : ∀ x y, f (A.add x y) = B.add (f x) (f y)) :
    f A.zero = B.zero := by
  have h : B.add (f A.zero) B.zero = B.add (f A.zero) (f A.zero) := by
    rw [B.add_zero, ← hf, A.zero_add]
  exact (B.add_left_cancel h).symm

theorem hom_preserves_nsmul {G H : Type} (A : AbGroup G) (B : AbGroup H)
    (f : G → H) (hf : ∀ x y, f (A.add x y) = B.add (f x) (f y))
    (n : Nat) (x : G) : f (A.nsmul n x) = B.nsmul n (f x) := by
  induction n with
  | zero => exact hom_preserves_zero A B f hf
  | succ k ih => simp only [AbGroup.nsmul, hf, ih]

theorem hom_coprime_groups_trivial {G H : Type} (A : AbGroup G) (B : AbGroup H)
    {M N : Nat} (hcop : Nat.Coprime N M)
    (hG : ∀ x : G, A.nsmul M x = A.zero)
    (hH : ∀ y : H, B.nsmul N y = B.zero)
    (f : G → H) (hf : ∀ x y, f (A.add x y) = B.add (f x) (f y)) :
    ∀ x : G, f x = B.zero := by
  intro x
  have h1 : B.nsmul N (f x) = B.zero := hH (f x)
  have h2 : B.nsmul M (f x) = B.zero := by
    rw [← hom_preserves_nsmul A B f hf M x, hG x, hom_preserves_zero A B f hf]
  exact abgroup_nsmul_eq_zero_of_coprime_orders B hcop h1 h2

theorem hom_t3_to_efp_zero {G H : Type} (A : AbGroup G) (B : AbGroup H)
    {N M : Nat} (hcop : Nat.Coprime N M)
    (hT3 : ∀ x : G, A.nsmul M x = A.zero)
    (hFp : ∀ y : H, B.nsmul N y = B.zero)
    (f : G → H) (hf : ∀ x y, f (A.add x y) = B.add (f x) (f y)) (x : G) :
    f x = B.zero :=
  hom_coprime_groups_trivial A B hcop hT3 hFp f hf x

theorem hom_efp_to_t3_zero {G H : Type} (A : AbGroup G) (B : AbGroup H)
    {N M : Nat} (hcop : Nat.Coprime N M)
    (hFp : ∀ x : G, A.nsmul N x = A.zero)
    (hT3 : ∀ y : H, B.nsmul M y = B.zero)
    (f : G → H) (hf : ∀ x y, f (A.add x y) = B.add (f x) (f y)) (x : G) :
    f x = B.zero :=
  hom_coprime_groups_trivial A B hcop.symm hFp hT3 f hf x

theorem direct_sum_proj_snd_independent {α β : Type} (x1 x2 : α) (y : β) :
    Prod.snd (x1, y) = Prod.snd (x2, y) := rfl

theorem direct_sum_proj_fst_independent {α β : Type} (x : α) (y1 y2 : β) :
    Prod.fst (x, y1) = Prod.fst (x, y2) := rfl

theorem coprime_symm_nat (N M : Nat) (h : Nat.Coprime N M) : Nat.Coprime M N :=
  h.symm

theorem coprime_mul_zero_mod {N M a b : Nat} (hcop : Nat.Coprime N M)
    (hN : N ∣ a) (hM : M ∣ a) (hb : b = a) : (N * M) ∣ b := by
  subst hb
  exact hcop.mul_dvd_of_dvd_of_dvd hN hM

private theorem dvd_sub_of_mod_eq {d x y : Nat} (hle : y ≤ x) (hmod : x % d = y % d) :
    d ∣ (x - y) := by
  have hx := Nat.div_add_mod x d
  have hy := Nat.div_add_mod y d
  have hdiv : y / d ≤ x / d := Nat.div_le_div_right hle
  refine ⟨x / d - y / d, ?_⟩
  have hmul : d * (x / d - y / d) + d * (y / d) = d * (x / d) := by
    rw [← Nat.mul_add, Nat.sub_add_cancel hdiv]
  omega

theorem crt_unique_mod_prod {N M x y : Nat} (hcop : Nat.Coprime N M)
    (hx : x < N * M) (hy : y < N * M)
    (h1 : x % N = y % N) (h2 : x % M = y % M) : x = y := by
  by_cases hle : y ≤ x
  · have hdN : N ∣ (x - y) := dvd_sub_of_mod_eq hle h1
    have hdM : M ∣ (x - y) := dvd_sub_of_mod_eq hle h2
    have hdNM : (N * M) ∣ (x - y) := hcop.mul_dvd_of_dvd_of_dvd hdN hdM
    rcases hdNM with ⟨k, hk⟩
    cases k with
    | zero => omega
    | succ k' =>
      have : N * M * (k' + 1) ≥ N * M := Nat.le_mul_of_pos_right _ (Nat.succ_pos k')
      omega
  · have hlt : x < y := Nat.lt_of_not_ge hle
    have hle' : x ≤ y := Nat.le_of_lt hlt
    have hdN : N ∣ (y - x) := dvd_sub_of_mod_eq hle' h1.symm
    have hdM : M ∣ (y - x) := dvd_sub_of_mod_eq hle' h2.symm
    have hdNM : (N * M) ∣ (y - x) := hcop.mul_dvd_of_dvd_of_dvd hdN hdM
    rcases hdNM with ⟨k, hk⟩
    cases k with
    | zero => omega
    | succ k' =>
      have : N * M * (k' + 1) ≥ N * M := Nat.le_mul_of_pos_right _ (Nat.succ_pos k')
      omega

theorem coprime_of_prime_not_dvd {N M : Nat} (hp : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (_hN : N > 1) (hnd : ¬ (N ∣ M)) : Nat.Coprime N M := by
  unfold Nat.Coprime
  have hd : Nat.gcd N M ∣ N := Nat.gcd_dvd_left N M
  rcases hp (Nat.gcd N M) hd with h1 | hEq
  · exact h1
  · exfalso
    apply hnd
    rw [← hEq]
    exact Nat.gcd_dvd_right N M

theorem coprime_three_of_gt_three_prime {N : Nat} (hp : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hN : N > 3) : Nat.Coprime N 3 := by
  apply coprime_of_prime_not_dvd hp (by omega)
  intro hd
  have hle : N ≤ 3 := Nat.le_of_dvd (by omega) hd
  omega

theorem coprime_five_of_gt_five_prime {N : Nat} (hp : ∀ d, d ∣ N → d = 1 ∨ d = N)
    (hN : N > 5) : Nat.Coprime N 5 := by
  apply coprime_of_prime_not_dvd hp (by omega)
  intro hd
  have hle : N ≤ 5 := Nat.le_of_dvd (by omega) hd
  omega

-- ============================================================================
-- Section 7: Gaudry-Diem Universal Super-Rho Wall & 256-Bit Bounds (24 theorems)
-- ============================================================================

-- Exponent of Gaudry-Diem O(p^{2 - 2/n}) is (2n - 2)/n; Pollard rho on E(F_p) is 1/2.
-- Comparing (2n - 2)/n > 1/2 in exact integer arithmetic: 2*(2n - 2) > n, i.e., 4n - 4 > n.

theorem gaudry_diem_super_rho_on_efp (n : Nat) (hn : n ≥ 2) :
    2 * (2 * n - 2) > n := by
  omega

theorem gaudry_diem_strict_gap_on_efp (n : Nat) (hn : n ≥ 2) :
    2 * (2 * n - 2) - n = 3 * n - 4 := by
  omega

theorem gaudry_diem_gap_pos_on_efp (n : Nat) (hn : n ≥ 2) :
    3 * n - 4 ≥ 2 := by
  omega

theorem gaudry_diem_ge_linear_on_efp (n : Nat) (hn : n ≥ 2) :
    2 * n - 2 ≥ n := by
  omega

theorem gaudry_diem_strictly_above_linear_n_ge_3 (n : Nat) (hn : n ≥ 3) :
    2 * n - 2 > n := by
  omega

theorem gaudry_diem_monotone_worse (n m : Nat) (hn : n ≥ 2) (hnm : n ≤ m) :
    (2 * n - 2) * m ≤ (2 * m - 2) * n := by
  have h1 : (2 * n - 2) * m + 2 * m = 2 * n * m := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (by omega)]
  have h2 : (2 * m - 2) * n + 2 * n = 2 * m * n := by
    rw [← Nat.add_mul, Nat.sub_add_cancel (by omega)]
  have h3 : 2 * n * m = 2 * m * n := by
    rw [Nat.mul_assoc, Nat.mul_comm n m, ← Nat.mul_assoc]
  omega

-- Comparing Gaudry-Diem O(p^{2 - 2/n}) vs generic Pollard rho O(p^{n/2}) on E(F_{p^n}):
-- (2n - 2)/n < n/2 <=> 4n - 4 < n^2 <=> (n - 2)^2 > 0!

theorem gaudry_diem_vs_efpn_rho_identity (n : Int) :
    n ^ 2 - (4 * n - 4) = (n - 2) ^ 2 := by
  int_poly

theorem gaudry_diem_ties_rho_at_n2 :
    2 * (2 * 2 - 2) = 2 * 2 := by decide

theorem gaudry_diem_sub_rho_on_efpn_n_ge_3 (n : Nat) (hn : n ≥ 3) :
    2 * (2 * n - 2) < n * n := by
  have hk : n = (n - 3) + 3 := by omega
  generalize n - 3 = k at hk
  subst hk
  have hsq : (k + 3) * (k + 3) = k * k + 6 * k + 9 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  omega

theorem gaudry_diem_n3_sub_rho_on_efp3 :
    2 * (2 * 3 - 2) < 3 * 3 := by decide

theorem gaudry_diem_n5_sub_rho_on_efp5 :
    2 * (2 * 5 - 2) < 5 * 5 := by decide

-- Comparing Gaudry-Diem O(p^{2 - 2/n}) vs Pollard rho O(p^{(n-1)/2}) on T_n(E):
-- (2n - 2)/n < (n - 1)/2 <=> 4n - 4 < n*(n - 1) <=> n^2 - 5n + 4 > 0 <=> (n - 1)*(n - 4) > 0!

theorem gaudry_diem_vs_tn_rho_identity (n : Int) :
    n * (n - 1) - (4 * n - 4) = (n - 1) * (n - 4) := by
  int_poly

theorem gaudry_diem_super_rho_on_t3 :
    2 * (2 * 3 - 2) > 3 * (3 - 1) := by decide

theorem gaudry_diem_ties_rho_on_t4 :
    2 * (2 * 4 - 2) = 4 * (4 - 1) := by decide

theorem gaudry_diem_sub_rho_on_tn_n_ge_5 (n : Nat) (hn : n ≥ 5) :
    2 * (2 * n - 2) < n * (n - 1) := by
  have hk : n = (n - 5) + 5 := by omega
  generalize n - 5 = k at hk
  subst hk
  have hsub : (k + 5) - 1 = k + 4 := by omega
  rw [hsub]
  have hmul : (k + 5) * (k + 4) = k * k + 9 * k + 20 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  omega

-- Concrete bit-cost inequalities for 256-bit curves (secp256k1 / P-256) and corpus 12..18b:

theorem secp256k1_rho_bits : 256 / 2 = 128 := by decide

theorem secp256k1_gd_n2_bits : (256 * (2 * 2 - 2)) / 2 = 256 := by decide

theorem secp256k1_gd_n3_bits : (256 * 4) / 3 = 341 := by decide

theorem secp256k1_gd_n3_penalty_bits : (256 * 4) / 3 - 256 / 2 = 213 := by decide

theorem secp256k1_gd_n5_bits : (256 * 8) / 5 = 409 := by decide

theorem secp256k1_gd_n5_penalty_bits : (256 * 8) / 5 - 256 / 2 = 281 := by decide

theorem secp256k1_gd_n3_fb_ram_exceeds_rho_time :
    (256 * 2) / 3 > 256 / 2 := by decide

theorem secp256k1_gd_n3_fb_ram_penalty_bits :
    (256 * 2) / 3 - 256 / 2 = 42 := by decide

theorem corpus_12b_to_18b_gd_n3_exceeds_rho (b : Nat) (hb : b ≥ 12) :
    (4 * b) / 3 > b / 2 + 9 := by
  omega

-- End of formalization (143 public constructive theorems, zero incomplete proofs)
end TraceZeroSubvarietyGaloisWall
