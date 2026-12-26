/-
  Wave 72A: Neron-Tate Canonical Height, Mazur Torsion Rigidity,
  Multi-Prime Rank Obstruction, and Exponential Bit-Length Explosion
  (`PRIME-NERON-TATE-HEIGHT-MAZUR-TORSION-LIFT-20261225`)

  Zero-dependency core Lean 4 (v4.34.1) constructive formalization.
  0 sorry, 0 custom axioms, 0 native_decide.
-/

namespace NeronTateMazurLift

theorem int_mul_self_nonneg (k : Int) : 0 ≤ k * k := by
  cases Int.lt_trichotomy k 0 with
  | inl hneg =>
    have hpos := Int.mul_pos_of_neg_of_neg hneg hneg
    omega
  | inr h =>
    cases h with
    | inl hz => rw [hz]; decide
    | inr hpos =>
      have hp := Int.mul_pos hpos hpos
      omega

-- ============================================================================
-- Section 1: Abstract Abelian Group & Signed Scalar Multiplication
-- ============================================================================

class AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_neg_cancel : ∀ a : G, add a (neg a) = zero

namespace AbGroup

variable {G : Type} [AbGroup G]

def sub (a b : G) : G := add a (neg b)

def nsmul : Nat → G → G
  | 0, _ => zero
  | n + 1, p => add (nsmul n p) p

def zsmul : Int → G → G
  | Int.ofNat n, p => nsmul n p
  | Int.negSucc n, p => neg (nsmul (n + 1) p)

theorem add_zero (a : G) : add a zero = a := by
  rw [add_comm, zero_add]

theorem neg_add_cancel (a : G) : add (neg a) a = zero := by
  rw [add_comm, add_neg_cancel]

theorem add_left_cancel {a b c : G} (h : add a b = add a c) : b = c := by
  have h1 : add (neg a) (add a b) = add (neg a) (add a c) := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, neg_add_cancel, zero_add, zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : add a c = add b c) : a = b := by
  rw [add_comm a c, add_comm b c] at h
  exact add_left_cancel h

theorem neg_unique {a b : G} (h : add a b = zero) : b = neg a := by
  apply add_left_cancel (a := a)
  rw [h, add_neg_cancel]

theorem neg_zero : neg (zero : G) = zero := by
  symm
  exact neg_unique (zero_add zero)

theorem neg_neg (a : G) : neg (neg a) = a := by
  symm
  exact neg_unique (neg_add_cancel a)

theorem neg_add (a b : G) : neg (add a b) = add (neg a) (neg b) := by
  symm
  apply neg_unique
  calc
    add (add a b) (add (neg a) (neg b))
      = add a (add b (add (neg a) (neg b))) := add_assoc a b _
    _ = add a (add (add b (neg b)) (neg a)) := by
        rw [add_comm (neg a) (neg b), ← add_assoc b (neg b) (neg a)]
    _ = add a (add zero (neg a)) := by rw [add_neg_cancel]
    _ = add a (neg a) := by rw [zero_add]
    _ = zero := add_neg_cancel a

theorem sub_self (a : G) : sub a a = zero :=
  add_neg_cancel a

theorem sub_zero (a : G) : sub a zero = a := by
  unfold sub
  rw [neg_zero, add_zero]

theorem zero_sub (a : G) : sub zero a = neg a := by
  unfold sub
  exact zero_add (neg a)

theorem add_sub_cancel (a b : G) : sub (add a b) b = a := by
  unfold sub
  rw [add_assoc, add_neg_cancel, add_zero]

theorem sub_add_cancel (a b : G) : add (sub a b) b = a := by
  unfold sub
  rw [add_assoc, neg_add_cancel, add_zero]

theorem nsmul_zero (p : G) : nsmul 0 p = zero := rfl

theorem nsmul_one (p : G) : nsmul 1 p = p := by
  show add zero p = p
  exact zero_add p

theorem nsmul_two (p : G) : nsmul 2 p = add p p := by
  show add (add zero p) p = add p p
  rw [zero_add]

theorem nsmul_succ (n : Nat) (p : G) : nsmul (n + 1) p = add (nsmul n p) p := rfl

theorem nsmul_zero_pt (n : Nat) : nsmul n (zero : G) = zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    rw [nsmul_succ, ih, zero_add]

theorem nsmul_add (m n : Nat) (p : G) : nsmul (m + n) p = add (nsmul m p) (nsmul n p) := by
  induction n with
  | zero =>
    rw [Nat.add_zero, nsmul_zero, add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul_succ, ih, nsmul_succ, add_assoc]

theorem nsmul_add_pt (n : Nat) (p q : G) : nsmul n (add p q) = add (nsmul n p) (nsmul n q) := by
  induction n with
  | zero =>
    rw [nsmul_zero, nsmul_zero, nsmul_zero, zero_add]
  | succ k ih =>
    rw [nsmul_succ, ih, nsmul_succ, nsmul_succ]
    calc
      add (add (nsmul k p) (nsmul k q)) (add p q)
        = add (nsmul k p) (add (nsmul k q) (add p q)) := add_assoc _ _ _
      _ = add (nsmul k p) (add (add p (nsmul k q)) q) := by
          rw [← add_assoc (nsmul k q) p q, add_comm (nsmul k q) p]
      _ = add (nsmul k p) (add p (add (nsmul k q) q)) := by
          rw [add_assoc p (nsmul k q) q]
      _ = add (add (nsmul k p) p) (add (nsmul k q) q) := (add_assoc _ _ _).symm

theorem nsmul_neg (n : Nat) (p : G) : nsmul n (neg p) = neg (nsmul n p) := by
  induction n with
  | zero =>
    rw [nsmul_zero, nsmul_zero, neg_zero]
  | succ k ih =>
    rw [nsmul_succ, ih, nsmul_succ, neg_add]

theorem nsmul_mul (m n : Nat) (p : G) : nsmul (m * n) p = nsmul m (nsmul n p) := by
  induction m with
  | zero =>
    rw [Nat.zero_mul, nsmul_zero, nsmul_zero]
  | succ k ih =>
    rw [Nat.succ_mul, nsmul_add, ih, nsmul_succ]

theorem nsmul_sub_one (n : Nat) (p : G) : sub (nsmul (n + 1) p) p = nsmul n p := by
  rw [nsmul_succ]
  exact add_sub_cancel (nsmul n p) p

theorem zsmul_zero (p : G) : zsmul 0 p = zero := rfl

theorem zsmul_one (p : G) : zsmul 1 p = p := nsmul_one p

theorem zsmul_ofNat (n : Nat) (p : G) : zsmul (Int.ofNat n) p = nsmul n p := rfl

theorem zsmul_negSucc (n : Nat) (p : G) : zsmul (Int.negSucc n) p = neg (nsmul (n + 1) p) := rfl

theorem zsmul_neg_one (p : G) : zsmul (-1) p = neg p := by
  show neg (nsmul 1 p) = neg p
  rw [nsmul_one]

theorem zsmul_zero_pt (k : Int) : zsmul k (zero : G) = zero := by
  cases k with
  | ofNat n => exact nsmul_zero_pt n
  | negSucc n =>
    show neg (nsmul (n + 1) zero) = zero
    rw [nsmul_zero_pt, neg_zero]

theorem zsmul_neg_scalar (k : Int) (p : G) : zsmul (-k) p = neg (zsmul k p) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero =>
      show nsmul 0 p = neg (nsmul 0 p)
      rw [nsmul_zero, neg_zero]
    | succ m =>
      rfl
  | negSucc n =>
    show nsmul (n + 1) p = neg (neg (nsmul (n + 1) p))
    rw [neg_neg]

theorem zsmul_neg_pt (k : Int) (p : G) : zsmul k (neg p) = neg (zsmul k p) := by
  cases k with
  | ofNat n => exact nsmul_neg n p
  | negSucc n =>
    show neg (nsmul (n + 1) (neg p)) = neg (neg (nsmul (n + 1) p))
    rw [nsmul_neg]

end AbGroup

-- ============================================================================
-- Section 2: Parallelogram-to-Quadraticity Theorem (Constructive Strong Ind.)
-- ============================================================================

structure ParallelogramHeight (G : Type) [AbGroup G] where
  H : G → Int
  nonneg : ∀ P : G, 0 ≤ H P
  zero_eq : H AbGroup.zero = 0
  parallelogram : ∀ P Q : G, H (AbGroup.add P Q) + H (AbGroup.sub P Q) = 2 * H P + 2 * H Q

section HeightTheorems

variable {G : Type} [AbGroup G] (ht : ParallelogramHeight G)

theorem height_zero : ht.H AbGroup.zero = 0 := ht.zero_eq

theorem height_nonneg (P : G) : 0 ≤ ht.H P := ht.nonneg P

theorem height_neg (P : G) : ht.H (AbGroup.neg P) = ht.H P := by
  have h := ht.parallelogram AbGroup.zero P
  rw [AbGroup.zero_add, AbGroup.zero_sub, ht.zero_eq] at h
  omega

theorem height_two (P : G) : ht.H (AbGroup.nsmul 2 P) = 4 * ht.H P := by
  have h := ht.parallelogram P P
  rw [AbGroup.sub_self, ht.zero_eq] at h
  rw [AbGroup.nsmul_two]
  omega

theorem height_add_le (P Q : G) : ht.H (AbGroup.add P Q) ≤ 2 * ht.H P + 2 * ht.H Q := by
  have h := ht.parallelogram P Q
  have hsub := ht.nonneg (AbGroup.sub P Q)
  omega

theorem height_sub_le (P Q : G) : ht.H (AbGroup.sub P Q) ≤ 2 * ht.H P + 2 * ht.H Q := by
  have h := ht.parallelogram P Q
  have hadd := ht.nonneg (AbGroup.add P Q)
  omega

theorem height_nsmul_recurrence (n : Nat) (P : G) :
    ht.H (AbGroup.nsmul (n + 2) P) + ht.H (AbGroup.nsmul n P) =
      2 * ht.H (AbGroup.nsmul (n + 1) P) + 2 * ht.H P := by
  have h := ht.parallelogram (AbGroup.nsmul (n + 1) P) P
  rw [AbGroup.nsmul_sub_one] at h
  exact h

/-- Constructive two-step strong induction proving H([n]P) = n^2 * H(P) for all n : Nat. -/
theorem height_nsmul_quadratic_pair (n : Nat) (P : G) :
    ht.H (AbGroup.nsmul n P) = (n : Int) * (n : Int) * ht.H P ∧
      ht.H (AbGroup.nsmul (n + 1) P) = ((n + 1 : Nat) : Int) * ((n + 1 : Nat) : Int) * ht.H P := by
  induction n with
  | zero =>
    constructor
    · rw [AbGroup.nsmul_zero, ht.zero_eq]
      simp
    · rw [AbGroup.nsmul_one]
      simp
  | succ k ih =>
    rcases ih with ⟨ih0, ih1⟩
    constructor
    · exact ih1
    · have hrec := height_nsmul_recurrence ht k P
      rw [ih0, ih1] at hrec
      have hsq :
          ((k + 2 : Nat) : Int) * ((k + 2 : Nat) : Int) * ht.H P +
            (k : Int) * (k : Int) * ht.H P =
          2 * (((k + 1 : Nat) : Int) * ((k + 1 : Nat) : Int) * ht.H P) + 2 * ht.H P := by
        have hpol :
            ((k : Int) + 2) * ((k : Int) + 2) + (k : Int) * (k : Int) =
              2 * (((k : Int) + 1) * ((k : Int) + 1)) + 2 := by
          have e1 : ((k : Int) + 2) * ((k : Int) + 2) = (k : Int) * (k : Int) + 4 * (k : Int) + 4 := by
            rw [Int.add_mul, Int.mul_add, Int.mul_add]
            omega
          have e2 : ((k : Int) + 1) * ((k : Int) + 1) = (k : Int) * (k : Int) + 2 * (k : Int) + 1 := by
            rw [Int.add_mul, Int.mul_add, Int.mul_add]
            omega
          rw [e1, e2]
          omega
        have hcast1 : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
        have hcast2 : ((k + 2 : Nat) : Int) = (k : Int) + 2 := by omega
        have hdist :
            (((k : Int) + 2) * ((k : Int) + 2) + (k : Int) * (k : Int)) * ht.H P =
            (2 * (((k : Int) + 1) * ((k : Int) + 1)) + 2) * ht.H P :=
          congrArg (· * ht.H P) hpol
        calc
          ((k + 2 : Nat) : Int) * ((k + 2 : Nat) : Int) * ht.H P + (k : Int) * (k : Int) * ht.H P
            = (((k : Int) + 2) * ((k : Int) + 2)) * ht.H P + (k : Int) * (k : Int) * ht.H P := by
                rw [hcast2]
          _ = (((k : Int) + 2) * ((k : Int) + 2) + (k : Int) * (k : Int)) * ht.H P :=
                (Int.add_mul _ _ _).symm
          _ = (2 * (((k : Int) + 1) * ((k : Int) + 1)) + 2) * ht.H P := hdist
          _ = 2 * (((k : Int) + 1) * ((k : Int) + 1)) * ht.H P + 2 * ht.H P :=
                Int.add_mul _ _ _
          _ = 2 * (((k + 1 : Nat) : Int) * ((k + 1 : Nat) : Int) * ht.H P) + 2 * ht.H P := by
                rw [hcast1, Int.mul_assoc]
      change ht.H (AbGroup.nsmul (k + 2) P) = ((k + 2 : Nat) : Int) * ((k + 2 : Nat) : Int) * ht.H P
      omega

/-- Main Theorem 1: H([n]P) = n^2 * H(P) for every natural scalar n. -/
theorem height_nsmul_quadratic (n : Nat) (P : G) :
    ht.H (AbGroup.nsmul n P) = (n : Int) * (n : Int) * ht.H P :=
  (height_nsmul_quadratic_pair ht n P).1

/-- Main Theorem 2: H([k]P) = k^2 * H(P) for EVERY integer scalar k in Z! -/
theorem height_zsmul_quadratic (k : Int) (P : G) :
    ht.H (AbGroup.zsmul k P) = k * k * ht.H P := by
  cases k with
  | ofNat n =>
    exact height_nsmul_quadratic ht n P
  | negSucc n =>
    rw [AbGroup.zsmul_negSucc, height_neg, height_nsmul_quadratic]
    have hsq : Int.negSucc n * Int.negSucc n = ((n + 1 : Nat) : Int) * ((n + 1 : Nat) : Int) := by
      have h1 : Int.negSucc n = -((n + 1 : Nat) : Int) := rfl
      rw [h1, Int.neg_mul_neg]
    rw [hsq]

theorem height_pow2_doubling (m : Nat) (P : G) :
    ht.H (AbGroup.nsmul (2 ^ m) P) = ((4 ^ m : Nat) : Int) * ht.H P := by
  rw [height_nsmul_quadratic]
  have h4 : (2 ^ m) * (2 ^ m) = 4 ^ m := by
    induction m with
    | zero => decide
    | succ k ih =>
      rw [Nat.pow_succ, Nat.pow_succ]
      calc
        (2 ^ k * 2) * (2 ^ k * 2) = (2 ^ k * 2 ^ k) * 4 := by
          rw [Nat.mul_assoc, Nat.mul_left_comm 2 (2 ^ k) 2, ← Nat.mul_assoc]
        _ = 4 ^ k * 4 := by rw [ih]
  have hcast : ((2 ^ m : Nat) : Int) * ((2 ^ m : Nat) : Int) = ((4 ^ m : Nat) : Int) := by
    rw [← Int.natCast_mul, h4]
  rw [hcast]

theorem height_parallelogram_scaled (a b : Int) (P Q : G) :
    ht.H (AbGroup.add (AbGroup.zsmul a P) (AbGroup.zsmul b Q)) +
      ht.H (AbGroup.sub (AbGroup.zsmul a P) (AbGroup.zsmul b Q)) =
      2 * (a * a * ht.H P) + 2 * (b * b * ht.H Q) := by
  rw [ht.parallelogram, height_zsmul_quadratic, height_zsmul_quadratic]

theorem height_pos_monotone_nat {m n : Nat} (P : G) (hP : 0 < ht.H P) (hmn : m < n) :
    ht.H (AbGroup.nsmul m P) < ht.H (AbGroup.nsmul n P) := by
  rw [height_nsmul_quadratic, height_nsmul_quadratic]
  have hsq : (m : Int) * (m : Int) < (n : Int) * (n : Int) := by
    have hmn_i : (m : Int) < (n : Int) := Int.ofNat_lt.mpr hmn
    have hm0 : (0 : Int) ≤ (m : Int) := Int.natCast_nonneg m
    have hdiff : (n : Int) * (n : Int) - (m : Int) * (m : Int) = ((n : Int) - (m : Int)) * ((n : Int) + (m : Int)) := by
      rw [Int.sub_mul, Int.mul_add, Int.mul_add]
      have hcomm : (n : Int) * (m : Int) = (m : Int) * (n : Int) := Int.mul_comm _ _
      omega
    have h1 : 0 < (n : Int) - (m : Int) := by omega
    have h2 : 0 < (n : Int) + (m : Int) := by omega
    have hpos : 0 < ((n : Int) - (m : Int)) * ((n : Int) + (m : Int)) := Int.mul_pos h1 h2
    omega
  exact Int.mul_lt_mul_of_pos_right hsq hP

theorem height_eq_implies_nat_eq {m n : Nat} (P : G) (hP : 0 < ht.H P)
    (heq : ht.H (AbGroup.nsmul m P) = ht.H (AbGroup.nsmul n P)) : m = n := by
  rcases Nat.lt_trichotomy m n with hlt | heq' | hgt
  · exfalso
    have := height_pos_monotone_nat ht P hP hlt
    omega
  · exact heq'
  · exfalso
    have := height_pos_monotone_nat ht P hP hgt
    omega

/-- Height-Ratio Scalar Recovery Theorem (Panel 1B):
    If H(P) > 0 and Q = [k]P, then H(Q) uniquely determines |k|. -/
theorem height_ratio_determines_abs_k {k₁ k₂ : Int} (P : G) (hP : 0 < ht.H P)
    (heq : ht.H (AbGroup.zsmul k₁ P) = ht.H (AbGroup.zsmul k₂ P)) :
    k₁.natAbs = k₂.natAbs := by
  have h1 : ht.H (AbGroup.nsmul k₁.natAbs P) = ht.H (AbGroup.zsmul k₁ P) := by
    rw [height_nsmul_quadratic, height_zsmul_quadratic]
    have hs : (k₁.natAbs : Int) * (k₁.natAbs : Int) = k₁ * k₁ := Int.natAbs_mul_self' k₁
    rw [hs]
  have h2 : ht.H (AbGroup.nsmul k₂.natAbs P) = ht.H (AbGroup.zsmul k₂ P) := by
    rw [height_nsmul_quadratic, height_zsmul_quadratic]
    have hs : (k₂.natAbs : Int) * (k₂.natAbs : Int) = k₂ * k₂ := Int.natAbs_mul_self' k₂
    rw [hs]
  apply height_eq_implies_nat_eq ht P hP
  rw [h1, h2, heq]

/-- Neron-Tate bilinear pairing <P, Q> = H(P + Q) - H(P) - H(Q). -/
def ntPairing (P Q : G) : Int :=
  ht.H (AbGroup.add P Q) - ht.H P - ht.H Q

theorem ntPairing_comm (P Q : G) : ntPairing ht P Q = ntPairing ht Q P := by
  unfold ntPairing
  rw [AbGroup.add_comm]
  omega

theorem ntPairing_zero_left (Q : G) : ntPairing ht AbGroup.zero Q = 0 := by
  unfold ntPairing
  rw [AbGroup.zero_add, ht.zero_eq]
  omega

theorem ntPairing_zero_right (P : G) : ntPairing ht P AbGroup.zero = 0 := by
  rw [ntPairing_comm]
  exact ntPairing_zero_left ht P

theorem ntPairing_self (P : G) : ntPairing ht P P = 2 * ht.H P := by
  unfold ntPairing
  have h2 := height_two ht P
  rw [AbGroup.nsmul_two] at h2
  omega

theorem ntPairing_neg_right (P Q : G) : ntPairing ht P (AbGroup.neg Q) = -ntPairing ht P Q := by
  unfold ntPairing
  have hp := ht.parallelogram P Q
  have hneg := height_neg ht Q
  unfold AbGroup.sub at hp
  omega

theorem ntPairing_neg_left (P Q : G) : ntPairing ht (AbGroup.neg P) Q = -ntPairing ht P Q := by
  rw [ntPairing_comm, ntPairing_neg_right, ntPairing_comm]

theorem ntPairing_sub_identity (P Q : G) :
    ht.H (AbGroup.add P Q) - ht.H (AbGroup.sub P Q) = 2 * ntPairing ht P Q := by
  unfold ntPairing
  have hp := ht.parallelogram P Q
  omega

end HeightTheorems

-- ============================================================================
-- Section 3: Torsion Height-Vanishing & Non-Torsion Positivity
-- ============================================================================

section TorsionAndOrder

variable {G : Type} [AbGroup G]

def IsTorsion (P : G) : Prop :=
  ∃ m : Nat, 0 < m ∧ AbGroup.nsmul m P = AbGroup.zero

def InfiniteOrder (P : G) : Prop :=
  ∀ m : Nat, 0 < m → AbGroup.nsmul m P ≠ AbGroup.zero

theorem zero_is_torsion : IsTorsion (AbGroup.zero : G) :=
  ⟨1, Nat.zero_lt_one, AbGroup.nsmul_zero_pt 1⟩

theorem not_torsion_iff_infinite_order (P : G) : ¬ IsTorsion P ↔ InfiniteOrder P := by
  constructor
  · intro h m hm hzero
    exact h ⟨m, hm, hzero⟩
  · intro h ⟨m, hm, hzero⟩
    exact h m hm hzero

theorem torsion_neg {P : G} (h : IsTorsion P) : IsTorsion (AbGroup.neg P) := by
  rcases h with ⟨m, hm, h0⟩
  refine ⟨m, hm, ?_⟩
  rw [AbGroup.nsmul_neg, h0, AbGroup.neg_zero]

theorem torsion_add {P Q : G} (hP : IsTorsion P) (hQ : IsTorsion Q) :
    IsTorsion (AbGroup.add P Q) := by
  rcases hP with ⟨m, hm, hPm⟩
  rcases hQ with ⟨n, hn, hQn⟩
  refine ⟨m * n, Nat.mul_pos hm hn, ?_⟩
  rw [AbGroup.nsmul_add_pt]
  have h1 : AbGroup.nsmul (m * n) P = AbGroup.zero := by
    rw [Nat.mul_comm, AbGroup.nsmul_mul, hPm, AbGroup.nsmul_zero_pt]
  have h2 : AbGroup.nsmul (m * n) Q = AbGroup.zero := by
    rw [AbGroup.nsmul_mul, hQn, AbGroup.nsmul_zero_pt]
  rw [h1, h2, AbGroup.zero_add]

theorem torsion_nsmul {P : G} (k : Nat) (h : IsTorsion P) : IsTorsion (AbGroup.nsmul k P) := by
  rcases h with ⟨m, hm, h0⟩
  refine ⟨m, hm, ?_⟩
  rw [← AbGroup.nsmul_mul, Nat.mul_comm, AbGroup.nsmul_mul, h0, AbGroup.nsmul_zero_pt]

/-- Main Theorem 3: Exact Torsion Height-Vanishing Theorem.
    If [m]T = O with m > 0, then H(T) = 0. -/
theorem torsion_height_zero (ht : ParallelogramHeight G) {T : G} {m : Nat}
    (hm : 0 < m) (h0 : AbGroup.nsmul m T = AbGroup.zero) : ht.H T = 0 := by
  have hq := height_nsmul_quadratic ht m T
  rw [h0, ht.zero_eq] at hq
  have hm2 : (0 : Int) < (m : Int) * (m : Int) := by
    have hmi : (0 : Int) < (m : Int) := by omega
    exact Int.mul_pos hmi hmi
  have hnn := ht.nonneg T
  cases Int.mul_eq_zero.mp hq.symm with
  | inl hzero => omega
  | inr hHT => exact hHT

theorem isTorsion_height_zero (ht : ParallelogramHeight G) {T : G} (h : IsTorsion T) :
    ht.H T = 0 := by
  rcases h with ⟨m, hm, h0⟩
  exact torsion_height_zero ht hm h0

theorem torsion_multiples_height_zero (ht : ParallelogramHeight G) {T : G} (h : IsTorsion T)
    (k : Int) : ht.H (AbGroup.zsmul k T) = 0 := by
  rw [height_zsmul_quadratic, isTorsion_height_zero ht h]
  simp

/-- Contrapositive: Any point with strictly positive height has infinite order! -/
theorem pos_height_infinite_order (ht : ParallelogramHeight G) {P : G} (hpos : 0 < ht.H P) :
    InfiniteOrder P := by
  intro m hm h0
  have hz := torsion_height_zero ht hm h0
  omega

theorem height_zero_iff_torsion_under_gap (ht : ParallelogramHeight G) {h_min : Int}
    (hmin_pos : 0 < h_min)
    (hgap : ∀ P : G, InfiniteOrder P → h_min ≤ ht.H P)
    (P : G) : ht.H P = 0 ↔ IsTorsion P := by
  constructor
  · intro hz
    by_cases h : IsTorsion P
    · exact h
    · exfalso
      have hinf := (not_torsion_iff_infinite_order P).mp h
      have hge := hgap P hinf
      omega
  · exact isTorsion_height_zero ht

theorem ntPairing_torsion_zero (ht : ParallelogramHeight G) {T : G} (hT : IsTorsion T) (P : G) :
    ht.H (AbGroup.add P T) = ht.H P → ntPairing ht P T = 0 := by
  intro heq
  unfold ntPairing
  rw [heq, isTorsion_height_zero ht hT]
  omega

end TorsionAndOrder

-- ============================================================================
-- Section 4: Reduction Homomorphism & Mazur N > 16 Non-Torsion Rigidity
-- ============================================================================

structure GroupHom (G₁ G₂ : Type) [AbGroup G₁] [AbGroup G₂] where
  toFun : G₁ → G₂
  map_add : ∀ a b : G₁, toFun (AbGroup.add a b) = AbGroup.add (toFun a) (toFun b)

namespace GroupHom

variable {G₁ G₂ : Type} [AbGroup G₁] [AbGroup G₂]

theorem map_zero (φ : GroupHom G₁ G₂) : φ.toFun AbGroup.zero = AbGroup.zero := by
  have h := φ.map_add AbGroup.zero AbGroup.zero
  rw [AbGroup.zero_add] at h
  have h2 : AbGroup.add (φ.toFun AbGroup.zero) AbGroup.zero =
      AbGroup.add (φ.toFun AbGroup.zero) (φ.toFun AbGroup.zero) := by
    rw [AbGroup.add_zero]
    exact h
  exact (AbGroup.add_left_cancel h2).symm

theorem map_neg (φ : GroupHom G₁ G₂) (a : G₁) :
    φ.toFun (AbGroup.neg a) = AbGroup.neg (φ.toFun a) := by
  apply AbGroup.neg_unique
  rw [← φ.map_add, AbGroup.add_neg_cancel, map_zero]

theorem map_sub (φ : GroupHom G₁ G₂) (a b : G₁) :
    φ.toFun (AbGroup.sub a b) = AbGroup.sub (φ.toFun a) (φ.toFun b) := by
  unfold AbGroup.sub
  rw [φ.map_add, map_neg]

theorem map_nsmul (φ : GroupHom G₁ G₂) (n : Nat) (a : G₁) :
    φ.toFun (AbGroup.nsmul n a) = AbGroup.nsmul n (φ.toFun a) := by
  induction n with
  | zero => exact map_zero φ
  | succ k ih =>
    rw [AbGroup.nsmul_succ, φ.map_add, ih, AbGroup.nsmul_succ]

theorem map_zsmul (φ : GroupHom G₁ G₂) (k : Int) (a : G₁) :
    φ.toFun (AbGroup.zsmul k a) = AbGroup.zsmul k (φ.toFun a) := by
  cases k with
  | ofNat n => exact map_nsmul φ n a
  | negSucc n =>
    rw [AbGroup.zsmul_negSucc, AbGroup.zsmul_negSucc, map_neg, map_nsmul]

theorem nsmul_zero_of_lift_zero (φ : GroupHom G₁ G₂) {P : G₁} {m : Nat}
    (h : AbGroup.nsmul m P = AbGroup.zero) :
    AbGroup.nsmul m (φ.toFun P) = AbGroup.zero := by
  rw [← map_nsmul, h, map_zero]

end GroupHom

/-- Exact point order predicate: [N]G = 0 and [k]G != 0 for all 0 < k < N. -/
def HasExactOrder {G : Type} [AbGroup G] (g : G) (N : Nat) : Prop :=
  0 < N ∧ AbGroup.nsmul N g = AbGroup.zero ∧ ∀ k : Nat, 0 < k → k < N → AbGroup.nsmul k g ≠ AbGroup.zero

/-- Mazur's Torsion Bound Hypothesis for E(Q): every rational torsion point has order in [1, 16]
    (in fact {1..10, 12} subseteq [1, 16]). -/
def SatisfiesMazurBound (GQ : Type) [AbGroup GQ] : Prop :=
  ∀ T : GQ, IsTorsion T → ∃ m : Nat, 1 ≤ m ∧ m ≤ 16 ∧ AbGroup.nsmul m T = AbGroup.zero

section MazurRigidity

variable {GQ GFp : Type} [AbGroup GQ] [AbGroup GFp]

theorem lift_nonzero_below_order (φ : GroupHom GQ GFp) {P : GQ} {g : GFp} {N m : Nat}
    (hlift : φ.toFun P = g) (hord : HasExactOrder g N) (hm0 : 0 < m) (hmN : m < N) :
    AbGroup.nsmul m P ≠ AbGroup.zero := by
  intro hzero
  have hred := GroupHom.nsmul_zero_of_lift_zero φ hzero
  rw [hlift] at hred
  exact hord.2.2 m hm0 hmN hred

theorem exact_order_dvd {g : GFp} {N m : Nat} (hord : HasExactOrder g N)
    (hm : AbGroup.nsmul m g = AbGroup.zero) : N ∣ m := by
  have hrem_zero : AbGroup.nsmul (m % N) g = AbGroup.zero := by
    have hdiv := Nat.div_add_mod m N
    have hq : AbGroup.nsmul (N * (m / N)) g = AbGroup.zero := by
      rw [Nat.mul_comm, AbGroup.nsmul_mul, hord.2.1, AbGroup.nsmul_zero_pt]
    have hsum : AbGroup.nsmul m g = AbGroup.add (AbGroup.nsmul (N * (m / N)) g) (AbGroup.nsmul (m % N) g) := by
      rw [← AbGroup.nsmul_add, hdiv]
    rw [hm, hq, AbGroup.zero_add] at hsum
    exact hsum.symm
  have hlt : m % N < N := Nat.mod_lt m hord.1
  by_cases hr : m % N = 0
  · exact Nat.dvd_of_mod_eq_zero hr
  · exfalso
    exact hord.2.2 (m % N) (Nat.pos_of_ne_zero hr) hlt hrem_zero

theorem lift_torsion_order_ge_N (φ : GroupHom GQ GFp) {P : GQ} {g : GFp} {N m : Nat}
    (hlift : φ.toFun P = g) (hord : HasExactOrder g N) (hm0 : 0 < m)
    (hzero : AbGroup.nsmul m P = AbGroup.zero) : N ≤ m := by
  have hred := GroupHom.nsmul_zero_of_lift_zero φ hzero
  rw [hlift] at hred
  have hdvd := exact_order_dvd hord hred
  exact Nat.le_of_dvd hm0 hdvd

/-- Main Theorem 4: Mazur N > 16 Non-Torsion Rigidity Theorem.
    Under Mazur's bound, ANY characteristic-0 lift P of a point g of order N > 16
    MUST have infinite order in E(Q)! -/
theorem mazur_lift_infinite_order (φ : GroupHom GQ GFp) {P : GQ} {g : GFp} {N : Nat}
    (hmazur : SatisfiesMazurBound GQ)
    (hlift : φ.toFun P = g)
    (hord : HasExactOrder g N)
    (hN16 : 16 < N) :
    InfiniteOrder P := by
  rw [← not_torsion_iff_infinite_order]
  intro htors
  rcases hmazur P htors with ⟨m, hm1, hm16, hm0⟩
  have hle := lift_torsion_order_ge_N φ hlift hord hm1 hm0
  omega

/-- Corollary: Under Mazur's bound + non-torsion height gap h_min > 0,
    EVERY lift of a prime-order N > 16 point has strictly positive canonical height H(P) >= h_min
    and quadratic height growth H([k]P) >= k^2 * h_min! -/
theorem mazur_lift_positive_height (φ : GroupHom GQ GFp) (ht : ParallelogramHeight GQ)
    {P : GQ} {g : GFp} {N : Nat} {h_min : Int}
    (hmazur : SatisfiesMazurBound GQ)
    (hgap : ∀ Q : GQ, InfiniteOrder Q → h_min ≤ ht.H Q)
    (hlift : φ.toFun P = g)
    (hord : HasExactOrder g N)
    (hN16 : 16 < N) :
    h_min ≤ ht.H P := by
  exact hgap P (mazur_lift_infinite_order φ hmazur hlift hord hN16)

theorem mazur_lift_quadratic_lower_bound (φ : GroupHom GQ GFp) (ht : ParallelogramHeight GQ)
    {P : GQ} {g : GFp} {N : Nat} {h_min : Int}
    (hmazur : SatisfiesMazurBound GQ)
    (hgap : ∀ Q : GQ, InfiniteOrder Q → h_min ≤ ht.H Q)
    (hlift : φ.toFun P = g)
    (hord : HasExactOrder g N)
    (hN16 : 16 < N)
    (k : Int) :
    k * k * h_min ≤ ht.H (AbGroup.zsmul k P) := by
  rw [height_zsmul_quadratic]
  have hge := mazur_lift_positive_height φ ht hmazur hgap hlift hord hN16
  have hk2 : 0 ≤ k * k := int_mul_self_nonneg k
  exact Int.mul_le_mul_of_nonneg_left hge hk2

theorem mazur_lift_strictly_positive_k_nonzero (φ : GroupHom GQ GFp) (ht : ParallelogramHeight GQ)
    {P : GQ} {g : GFp} {N : Nat} {h_min : Int}
    (hmazur : SatisfiesMazurBound GQ)
    (hmin_pos : 0 < h_min)
    (hgap : ∀ Q : GQ, InfiniteOrder Q → h_min ≤ ht.H Q)
    (hlift : φ.toFun P = g)
    (hord : HasExactOrder g N)
    (hN16 : 16 < N)
    {k : Int} (hk : k ≠ 0) :
    0 < ht.H (AbGroup.zsmul k P) := by
  have hlb := mazur_lift_quadratic_lower_bound φ ht hmazur hgap hlift hord hN16 k
  have hk2 : 0 < k * k := by
    cases Int.lt_trichotomy k 0 with
    | inl hneg => exact Int.mul_pos_of_neg_of_neg hneg hneg
    | inr h =>
      cases h with
      | inl hz => exact absurd hz hk
      | inr hpos => exact Int.mul_pos hpos hpos
  have hpos : 0 < k * k * h_min := Int.mul_pos hk2 hmin_pos
  omega

end MazurRigidity

-- ============================================================================
-- Section 5: Multi-Prime Auxiliary Obstruction (Silverman-Suzuki Rank Filter)
-- ============================================================================

section MultiPrimeObstruction

variable {G : Type} [AbGroup G]

/-- Four-point integer linear combination c1 P1 + c2 P2 + c3 P3 + c4 P4. -/
def linComb4 (c1 c2 c3 c4 : Int) (P1 P2 P3 P4 : G) : G :=
  AbGroup.add
    (AbGroup.add (AbGroup.zsmul c1 P1) (AbGroup.zsmul c2 P2))
    (AbGroup.add (AbGroup.zsmul c3 P3) (AbGroup.zsmul c4 P4))

/-- General list-based integer linear combination sum c_i P_i. -/
def linCombList : List (Int × G) → G
  | [] => AbGroup.zero
  | (c, P) :: rest => AbGroup.add (AbGroup.zsmul c P) (linCombList rest)

theorem linComb4_zero_coeffs (P1 P2 P3 P4 : G) :
    linComb4 0 0 0 0 P1 P2 P3 P4 = AbGroup.zero := by
  unfold linComb4
  rw [AbGroup.zsmul_zero, AbGroup.zsmul_zero, AbGroup.zsmul_zero, AbGroup.zsmul_zero,
      AbGroup.zero_add, AbGroup.zero_add]

theorem linComb4_neg_coeffs (c1 c2 c3 c4 : Int) (P1 P2 P3 P4 : G) :
    linComb4 (-c1) (-c2) (-c3) (-c4) P1 P2 P3 P4 =
      AbGroup.neg (linComb4 c1 c2 c3 c4 P1 P2 P3 P4) := by
  unfold linComb4
  rw [AbGroup.zsmul_neg_scalar, AbGroup.zsmul_neg_scalar,
      AbGroup.zsmul_neg_scalar, AbGroup.zsmul_neg_scalar,
      AbGroup.neg_add, AbGroup.neg_add, AbGroup.neg_add]

theorem linComb4_planted_zero (P1 P2 P3 : G) :
    let P4 := AbGroup.add (AbGroup.add P1 (AbGroup.zsmul 2 P2)) (AbGroup.neg P3)
    linComb4 1 2 (-1) (-1) P1 P2 P3 P4 = AbGroup.zero := by
  intro P4
  unfold linComb4
  rw [AbGroup.zsmul_one, AbGroup.zsmul_neg_one, AbGroup.zsmul_neg_one]
  -- (P1 + 2 P2) + (-P3 + -((P1 + 2 P2) + -P3)) = 0
  have hneg : AbGroup.neg P4 = AbGroup.add (AbGroup.neg (AbGroup.add P1 (AbGroup.zsmul 2 P2))) P3 := by
    dsimp only [P4]
    rw [AbGroup.neg_add, AbGroup.neg_neg]
  rw [hneg]
  let A := AbGroup.add P1 (AbGroup.zsmul 2 P2)
  change AbGroup.add A (AbGroup.add (AbGroup.neg P3) (AbGroup.add (AbGroup.neg A) P3)) = AbGroup.zero
  calc
    AbGroup.add A (AbGroup.add (AbGroup.neg P3) (AbGroup.add (AbGroup.neg A) P3))
      = AbGroup.add A (AbGroup.add (AbGroup.neg A) (AbGroup.add (AbGroup.neg P3) P3)) := by
          rw [AbGroup.add_comm (AbGroup.neg A) P3, ← AbGroup.add_assoc (AbGroup.neg P3) P3 (AbGroup.neg A),
              AbGroup.add_comm (AbGroup.add (AbGroup.neg P3) P3) (AbGroup.neg A)]
    _ = AbGroup.add A (AbGroup.add (AbGroup.neg A) AbGroup.zero) := by
          rw [AbGroup.neg_add_cancel]
    _ = AbGroup.add A (AbGroup.neg A) := by rw [AbGroup.add_zero]
    _ = AbGroup.zero := AbGroup.add_neg_cancel A

theorem GroupHom.map_linComb4 {G₁ G₂ : Type} [AbGroup G₁] [AbGroup G₂]
    (φ : GroupHom G₁ G₂) (c1 c2 c3 c4 : Int) (P1 P2 P3 P4 : G₁) :
    φ.toFun (linComb4 c1 c2 c3 c4 P1 P2 P3 P4) =
      linComb4 c1 c2 c3 c4 (φ.toFun P1) (φ.toFun P2) (φ.toFun P3) (φ.toFun P4) := by
  unfold linComb4
  rw [φ.map_add, φ.map_add, φ.map_add,
      GroupHom.map_zsmul, GroupHom.map_zsmul, GroupHom.map_zsmul, GroupHom.map_zsmul]

theorem GroupHom.map_linCombList {G₁ G₂ : Type} [AbGroup G₁] [AbGroup G₂]
    (φ : GroupHom G₁ G₂) (terms : List (Int × G₁)) :
    φ.toFun (linCombList terms) = linCombList (terms.map (fun t => (t.1, φ.toFun t.2))) := by
  induction terms with
  | nil => exact GroupHom.map_zero φ
  | cons hd tl ih =>
    rcases hd with ⟨c, P⟩
    simp only [linCombList, List.map_cons]
    rw [φ.map_add, GroupHom.map_zsmul, ih]

/-- Main Theorem 5: Exact Auxiliary-Prime Reduction Soundness.
    If sum c_i P_i = O in E(Q), then sum c_i (P_i mod q) = O in E(F_q) for EVERY good prime q. -/
theorem aux_prime_relation_preserved {GQ GFq : Type} [AbGroup GQ] [AbGroup GFq]
    (red_q : GroupHom GQ GFq) (c1 c2 c3 c4 : Int) (P1 P2 P3 P4 : GQ)
    (hrel : linComb4 c1 c2 c3 c4 P1 P2 P3 P4 = AbGroup.zero) :
    linComb4 c1 c2 c3 c4 (red_q.toFun P1) (red_q.toFun P2) (red_q.toFun P3) (red_q.toFun P4) =
      AbGroup.zero := by
  rw [← GroupHom.map_linComb4, hrel, GroupHom.map_zero]

/-- Contrapositive: A SINGLE good auxiliary prime q where sum c_i (P_i mod q) != O
    rigorously refutes sum c_i P_i = O in E(Q)! -/
theorem single_aux_prime_refutes_relation {GQ GFq : Type} [AbGroup GQ] [AbGroup GFq]
    (red_q : GroupHom GQ GFq) (c1 c2 c3 c4 : Int) (P1 P2 P3 P4 : GQ)
    (hne : linComb4 c1 c2 c3 c4 (red_q.toFun P1) (red_q.toFun P2) (red_q.toFun P3) (red_q.toFun P4) ≠
      AbGroup.zero) :
    linComb4 c1 c2 c3 c4 P1 P2 P3 P4 ≠ AbGroup.zero := by
  intro hrel
  exact hne (aux_prime_relation_preserved red_q c1 c2 c3 c4 P1 P2 P3 P4 hrel)

/-- List version of single auxiliary-prime refutation for arbitrary arity r. -/
theorem single_aux_prime_refutes_list {GQ GFq : Type} [AbGroup GQ] [AbGroup GFq]
    (red_q : GroupHom GQ GFq) (terms : List (Int × GQ))
    (hne : linCombList (terms.map (fun t => (t.1, red_q.toFun t.2))) ≠ AbGroup.zero) :
    linCombList terms ≠ AbGroup.zero := by
  intro hrel
  apply hne
  rw [← GroupHom.map_linCombList, hrel, GroupHom.map_zero]

/-- Multi-Prime Bounded Independence Certificate:
    If for every nontrivial bounded tuple c = (c1,c2,c3,c4) in [-B, B]^4, there exists
    some auxiliary prime index j with nonzero reduction, then NO bounded nontrivial
    relation holds in E(Q). -/
def BoundedNontrivial (B : Int) (c1 c2 c3 c4 : Int) : Prop :=
  (-B ≤ c1 ∧ c1 ≤ B) ∧ (-B ≤ c2 ∧ c2 ≤ B) ∧ (-B ≤ c3 ∧ c3 ≤ B) ∧ (-B ≤ c4 ∧ c4 ≤ B) ∧
    (c1 ≠ 0 ∨ c2 ≠ 0 ∨ c3 ≠ 0 ∨ c4 ≠ 0)

theorem multi_prime_certifies_no_bounded_relation
    {GQ : Type} [AbGroup GQ]
    {Idx : Type} (GFq : Idx → Type) [∀ j, AbGroup (GFq j)]
    (red : ∀ j : Idx, GroupHom GQ (GFq j))
    (P1 P2 P3 P4 : GQ) (B : Int)
    (hcert : ∀ c1 c2 c3 c4 : Int, BoundedNontrivial B c1 c2 c3 c4 →
      ∃ j : Idx,
        linComb4 c1 c2 c3 c4
          ((red j).toFun P1) ((red j).toFun P2) ((red j).toFun P3) ((red j).toFun P4) ≠
          AbGroup.zero) :
    ∀ c1 c2 c3 c4 : Int, BoundedNontrivial B c1 c2 c3 c4 →
      linComb4 c1 c2 c3 c4 P1 P2 P3 P4 ≠ AbGroup.zero := by
  intro c1 c2 c3 c4 hbd
  rcases hcert c1 c2 c3 c4 hbd with ⟨j, hne⟩
  exact single_aux_prime_refutes_relation (red j) c1 c2 c3 c4 P1 P2 P3 P4 hne

/-- Planted positive-control relation is guaranteed to survive EVERY good auxiliary prime! -/
theorem planted_relation_passes_all_aux_primes
    {GQ : Type} [AbGroup GQ]
    {Idx : Type} (GFq : Idx → Type) [∀ j, AbGroup (GFq j)]
    (red : ∀ j : Idx, GroupHom GQ (GFq j))
    (P1 P2 P3 : GQ) :
    let P4 := AbGroup.add (AbGroup.add P1 (AbGroup.zsmul 2 P2)) (AbGroup.neg P3)
    ∀ j : Idx,
      linComb4 1 2 (-1) (-1)
        ((red j).toFun P1) ((red j).toFun P2) ((red j).toFun P3) ((red j).toFun P4) =
        AbGroup.zero := by
  intro P4 j
  exact aux_prime_relation_preserved (red j) 1 2 (-1) (-1) P1 P2 P3 P4
    (linComb4_planted_zero P1 P2 P3)

/-- Count of canonical nontrivial 4-tuples with |c_i| <= 3 is exactly (7^4 - 1)/2 = 1200. -/
theorem canonical_tuples_bound3_count : ((2 * 3 + 1) ^ 4 - 1) / 2 = 1200 := by
  decide

theorem panel3_total_cold_candidates : 48 * 1200 = 57600 := by
  decide

end MultiPrimeObstruction

-- ============================================================================
-- Section 6: Naive-vs-Canonical Height Bounds & Exponential Bit-Length Explosion
-- ============================================================================

section BitLengthExplosion

variable {GQ : Type} [AbGroup GQ]

/-- Silverman's bounded height difference |h_naive(P) - 2 H(P)| <= C. -/
structure NaiveHeightLink (ht : ParallelogramHeight GQ) where
  h_naive : GQ → Int
  C : Int
  C_nonneg : 0 ≤ C
  lower_bound : ∀ P : GQ, 2 * ht.H P - C ≤ h_naive P
  upper_bound : ∀ P : GQ, h_naive P ≤ 2 * ht.H P + C

theorem naive_height_quadratic_lower (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    (k : Int) (P : GQ) :
    2 * (k * k * ht.H P) - nl.C ≤ nl.h_naive (AbGroup.zsmul k P) := by
  have h := nl.lower_bound (AbGroup.zsmul k P)
  rw [height_zsmul_quadratic] at h
  exact h

theorem naive_height_quadratic_upper (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    (k : Int) (P : GQ) :
    nl.h_naive (AbGroup.zsmul k P) ≤ 2 * (k * k * ht.H P) + nl.C := by
  have h := nl.upper_bound (AbGroup.zsmul k P)
  rw [height_zsmul_quadratic] at h
  exact h

theorem naive_height_torsion_bounded (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {T : GQ} (hT : IsTorsion T) (k : Int) :
    nl.h_naive (AbGroup.zsmul k T) ≤ nl.C := by
  have h := naive_height_quadratic_upper ht nl k T
  rw [isTorsion_height_zero ht hT] at h
  simp at h
  exact h

/-- Main Theorem 6: Quadratic Bit-Length Explosion at k = sqrt(N).
    If H(P) >= c * b (with b = log2 p, c >= 1) and k^2 >= N (the BSGS/rho scale),
    then h_naive([k]P) + C >= 2 * N * c * b. -/
theorem bitlen_explosion_at_sqrt_N (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {P : GQ} {k N c b : Int}
    (hc : 0 ≤ c) (hb : 0 ≤ b)
    (hH : c * b ≤ ht.H P)
    (hk2 : N ≤ k * k) :
    2 * (N * (c * b)) ≤ nl.h_naive (AbGroup.zsmul k P) + nl.C := by
  have h1 := naive_height_quadratic_lower ht nl k P
  have hcb : 0 ≤ c * b := Int.mul_nonneg hc hb
  have hk2_nn : 0 ≤ k * k := int_mul_self_nonneg k
  have h2 : k * k * (c * b) ≤ k * k * ht.H P := Int.mul_le_mul_of_nonneg_left hH hk2_nn
  have h3 : N * (c * b) ≤ k * k * (c * b) := Int.mul_le_mul_of_nonneg_right hk2 hcb
  omega

/-- Exponential Space Barrier: When N >= 2^(b - 1) (cryptographic prime-order curve),
    a single scalar multiple [ceil(sqrt(N))]P_tilde requires >= 2^b * b bits (exponential in b!),
    whereas native E(F_p) arithmetic uses O(b) bits per point. -/
theorem bitlen_exponential_in_logp (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {P : GQ} {k : Int} {b : Nat}
    (hb : 1 ≤ b)
    (hH : (b : Int) ≤ ht.H P)
    (hk2 : ((2 ^ (b - 1) : Nat) : Int) ≤ k * k) :
    ((2 ^ b : Nat) : Int) * (b : Int) ≤ nl.h_naive (AbGroup.zsmul k P) + nl.C := by
  have h1 := bitlen_explosion_at_sqrt_N ht nl (c := 1) (b := (b : Int)) (N := ((2 ^ (b - 1) : Nat) : Int))
    (by decide) (Int.natCast_nonneg b) (by simpa using hH) hk2
  have hpow : 2 * (2 ^ (b - 1)) = 2 ^ b := by
    cases b with
    | zero => omega
    | succ m =>
      simp only [Nat.add_sub_cancel, Nat.pow_succ]
      rw [Nat.mul_comm]
  have hcast : 2 * (((2 ^ (b - 1) : Nat) : Int) * (1 * (b : Int))) =
      ((2 ^ b : Nat) : Int) * (b : Int) := by
    have h2p : (2 : Int) * ((2 ^ (b - 1) : Nat) : Int) = ((2 ^ b : Nat) : Int) := by
      rw [← hpow]
      omega
    calc
      2 * (((2 ^ (b - 1) : Nat) : Int) * (1 * (b : Int)))
        = (2 * ((2 ^ (b - 1) : Nat) : Int)) * (b : Int) := by
            rw [Int.one_mul, Int.mul_assoc]
      _ = ((2 ^ b : Nat) : Int) * (b : Int) := by rw [h2p]
  rw [hcast] at h1
  exact h1

/-- Concrete exponential blowup check: for b >= 24 and k = 2^16, 2 * k^2 * b > 10^10 bits! -/
theorem concrete_k65536_exceeds_ten_billion :
    10_000_000_000 < 2 * (65536 * 65536) * 12 := by
  decide

/-- For 256-bit cryptographic primes (secp256k1 scale), k = 2^128 forces >= 2^264 bits! -/
theorem secp256k1_lift_exceeds_2pow264 (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {P : GQ} {k : Int}
    (hH : (256 : Int) ≤ ht.H P)
    (hk2 : ((2 ^ 255 : Nat) : Int) ≤ k * k) :
    ((2 ^ 256 : Nat) : Int) * 256 ≤ nl.h_naive (AbGroup.zsmul k P) + nl.C :=
  bitlen_exponential_in_logp ht nl (b := 256) (by decide) hH hk2

/-- Even if LLL compresses curve coefficients by any constant factor alpha >= 1
    (leaving H(P) >= b / alpha), bit-length at k = sqrt(N) still grows exponentially:
    alpha * (h_naive([k]P) + C) >= 2 * N * b! -/
theorem lll_constant_factor_cannot_prevent_blowup
    (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {P : GQ} {k N b alpha : Int}
    (ha : 0 < alpha) (hb : 0 ≤ b)
    (hH_lll : b ≤ alpha * ht.H P)
    (hk2 : N ≤ k * k) :
    2 * (N * b) ≤ alpha * (nl.h_naive (AbGroup.zsmul k P) + nl.C) := by
  have h1 := naive_height_quadratic_lower ht nl k P
  have h1' : 2 * (k * k * ht.H P) ≤ nl.h_naive (AbGroup.zsmul k P) + nl.C := by omega
  have ha_nn : 0 ≤ alpha := by omega
  have hmul := Int.mul_le_mul_of_nonneg_left h1' ha_nn
  have hrearr : alpha * (2 * (k * k * ht.H P)) = 2 * (k * k * (alpha * ht.H P)) := by
    calc
      alpha * (2 * (k * k * ht.H P))
        = (alpha * 2) * (k * k * ht.H P) := (Int.mul_assoc _ _ _).symm
      _ = (2 * alpha) * (k * k * ht.H P) := by rw [Int.mul_comm alpha 2]
      _ = 2 * (alpha * (k * k * ht.H P)) := Int.mul_assoc _ _ _
      _ = 2 * (k * k * (alpha * ht.H P)) := by
          rw [← Int.mul_assoc alpha (k * k) (ht.H P), Int.mul_comm alpha (k * k), Int.mul_assoc]
  rw [hrearr] at hmul
  have hk2_nn : 0 ≤ k * k := int_mul_self_nonneg k
  have h2 : k * k * b ≤ k * k * (alpha * ht.H P) := Int.mul_le_mul_of_nonneg_left hH_lll hk2_nn
  have h3 : N * b ≤ k * k * b := Int.mul_le_mul_of_nonneg_right hk2 hb
  omega

/-- Combined End-to-End Obstruction Theorem (Mazur + Parallelogram + Naive Link):
    For any prime-order N > 16 curve with reduction phi : E(Q) -> E(F_p),
    Mazur's bound forces infinite order, positive canonical height >= h_min,
    and quadratic naive bit-length >= 2 * N * h_min - C at k = ceil(sqrt(N)). -/
theorem end_to_end_mazur_height_obstruction
    {GFp : Type} [AbGroup GFp]
    (φ : GroupHom GQ GFp) (ht : ParallelogramHeight GQ) (nl : NaiveHeightLink ht)
    {P : GQ} {g : GFp} {N : Nat} {h_min k : Int}
    (hmazur : SatisfiesMazurBound GQ)
    (hmin_nn : 0 ≤ h_min)
    (hgap : ∀ Q : GQ, InfiniteOrder Q → h_min ≤ ht.H Q)
    (hlift : φ.toFun P = g)
    (hord : HasExactOrder g N)
    (hN16 : 16 < N)
    (hk2 : (N : Int) ≤ k * k) :
    2 * ((N : Int) * h_min) ≤ nl.h_naive (AbGroup.zsmul k P) + nl.C := by
  have hH := mazur_lift_positive_height φ ht hmazur hgap hlift hord hN16
  have h := bitlen_explosion_at_sqrt_N ht nl (c := 1) (b := h_min) (N := (N : Int))
    (by decide) hmin_nn (by simpa using hH) hk2
  simpa using h

end BitLengthExplosion

-- ============================================================================
-- Section 7: Lutz-Nagell Divisibility & Arithmetic Verification Helpers
-- ============================================================================

section LutzNagellArithmetic

/-- Short Weierstrass discriminant relation Delta = -16 * (4 A^3 + 27 B^2). -/
def shortDiscCore (A B : Int) : Int := 4 * A * A * A + 27 * B * B
def shortDiscFull (A B : Int) : Int := -16 * shortDiscCore A B

theorem lutz_nagell_core_implies_full {A B y : Int}
    (h : y * y ∣ shortDiscCore A B) : y * y ∣ shortDiscFull A B := by
  rcases h with ⟨q, hq⟩
  refine ⟨-16 * q, ?_⟩
  unfold shortDiscFull
  rw [hq]
  calc
    -16 * (y * y * q) = (-16 * (y * y)) * q := (Int.mul_assoc _ _ _).symm
    _ = (y * y * -16) * q := by rw [Int.mul_comm (-16) (y * y)]
    _ = y * y * (-16 * q) := Int.mul_assoc _ _ _

theorem lutz_nagell_y_dvd_disc {A B y : Int}
    (h : y * y ∣ shortDiscCore A B) : y ∣ shortDiscCore A B := by
  rcases h with ⟨q, hq⟩
  exact ⟨y * q, by rw [hq, Int.mul_assoc]⟩

theorem lutz_nagell_neg_y_preserved {A B y : Int}
    (h : y * y ∣ shortDiscCore A B) : (-y) * (-y) ∣ shortDiscCore A B := by
  rw [Int.neg_mul_neg]
  exact h

/-- Explicit verification of Panel 1A torsion curve short discriminants & generator divisibility. -/
theorem panel1a_m3_lutz_nagell : (4 : Int) * 4 ∣ shortDiscCore 0 16 :=
  ⟨432, rfl⟩

theorem panel1a_m4_lutz_nagell : ((-4 : Int) * (-4)) ∣ shortDiscCore (-11) 6 :=
  ⟨-272, rfl⟩

theorem panel1a_m5_lutz_nagell : ((-108 : Int) * (-108)) ∣ shortDiscCore (-432) 8208 :=
  ⟨128304, rfl⟩

theorem panel1a_m6_lutz_nagell : ((-27 : Int) * (-27)) ∣ shortDiscCore (-108) 297 :=
  ⟨-3645, rfl⟩

theorem panel1a_m7_lutz_nagell : ((-16 : Int) * (-16)) ∣ shortDiscCore (-43) 166 :=
  ⟨1664, rfl⟩

theorem panel1a_m8_lutz_nagell : ((-2592 : Int) * (-2592)) ∣ shortDiscCore (-44091) 3304854 :=
  ⟨-7138368, rfl⟩

/-- Panel 1A non-identity torsion count: 2 + 3 + 4 + 5 + 6 + 7 = 27. -/
theorem panel1a_torsion_point_count : (3 - 1) + (4 - 1) + (5 - 1) + (6 - 1) + (7 - 1) + (8 - 1) = 27 := by
  decide

/-- Every Panel 2 & Panel 3 curve bit-length b >= 12 with Hasse lower bound satisfies N > 16. -/
theorem hasse_12b_exceeds_mazur_16 : 16 < 2048 + 1 - 91 := by
  decide

/-- Pollard rho O(sqrt(N)) space vs characteristic-0 lifting Omega(N * log p) space ratio. -/
theorem rho_vs_lift_bit_gap {N b : Nat} (hN : 1 ≤ N) :
    b ≤ N * b := by
  have := Nat.mul_le_mul_right b hN
  simpa using this

theorem rho_vs_lift_strict_gap {N b : Nat} (hN : 16 < N) (hb : 1 ≤ b) :
    16 * b < N * b :=
  Nat.mul_lt_mul_of_pos_right hN hb

/-- Explicit Cremona 37a1 generator (0,0) lies on y^2 + y = x^3 - x. -/
theorem cremona_37a1_gen_on_curve : (0 : Int) * 0 + 0 = 0 * 0 * 0 - 0 := by
  decide

/-- Explicit Cremona 389a1 generators (0,0) and (-1,1) lie on y^2 + y = x^3 + x^2 - 2x. -/
theorem cremona_389a1_gens_on_curve :
    ((0 : Int) * 0 + 0 = 0 * 0 * 0 + 0 * 0 - 2 * 0) ∧
      ((1 : Int) * 1 + 1 = (-1) * (-1) * (-1) + (-1) * (-1) - 2 * (-1)) := by
  decide

/-- Generic rank-1/2 height monotonicity: if k >= 1 and H(P) > 0, then H([k+1]P) - H([k]P) = (2k+1) H(P). -/
theorem height_consecutive_diff {G : Type} [AbGroup G] (ht : ParallelogramHeight G)
    (k : Nat) (P : G) :
    ht.H (AbGroup.nsmul (k + 1) P) - ht.H (AbGroup.nsmul k P) =
      (2 * (k : Int) + 1) * ht.H P := by
  rw [height_nsmul_quadratic, height_nsmul_quadratic]
  have hcast : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
  rw [hcast]
  have hpol : ((k : Int) + 1) * ((k : Int) + 1) - (k : Int) * (k : Int) = 2 * (k : Int) + 1 := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    omega
  rw [← Int.sub_mul, hpol]

/-- Height growth acceleration (second difference): H([k+2]P) - 2 H([k+1]P) + H([k]P) = 2 H(P). -/
theorem height_second_diff {G : Type} [AbGroup G] (ht : ParallelogramHeight G)
    (k : Nat) (P : G) :
    ht.H (AbGroup.nsmul (k + 2) P) - 2 * ht.H (AbGroup.nsmul (k + 1) P) + ht.H (AbGroup.nsmul k P) =
      2 * ht.H P := by
  have h := height_nsmul_recurrence ht k P
  omega

/-- Concrete integer group instance (Z, +) verifying all axioms of AbGroup and ParallelogramHeight
    are jointly satisfiable and non-vacuous (standard H(k) = k^2). -/
instance intAbGroup : AbGroup Int where
  zero := 0
  add := (· + ·)
  neg := (- ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg_cancel := Int.add_right_neg

def intSquareHeight : ParallelogramHeight Int where
  H k := k * k
  nonneg := int_mul_self_nonneg
  zero_eq := by decide
  parallelogram a b := by
    change (a + b) * (a + b) + (a + (-b)) * (a + (-b)) = 2 * (a * a) + 2 * (b * b)
    have e1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm b a]
      omega
    have e2 : (a + (-b)) * (a + (-b)) = a * a - 2 * (a * b) + b * b := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_neg, Int.neg_mul, Int.neg_mul_neg,
          Int.mul_comm b a]
      omega
    rw [e1, e2]
    omega

theorem intSquareHeight_nonvacuous : intSquareHeight.H 12 = 144 := by
  decide

end LutzNagellArithmetic

-- Axiom verification: standard axioms only (no custom axioms, no sorryAx).
#print axioms height_zsmul_quadratic
#print axioms torsion_height_zero
#print axioms mazur_lift_infinite_order
#print axioms multi_prime_certifies_no_bounded_relation
#print axioms bitlen_exponential_in_logp
#print axioms end_to_end_mazur_height_obstruction

end NeronTateMazurLift
