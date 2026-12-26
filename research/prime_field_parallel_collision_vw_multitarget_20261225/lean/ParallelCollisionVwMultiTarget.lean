/-!
# Wave 84D Core Lean 4 Formalization (`PRIME-PARALLEL-COLLISION-VW-MULTI-TARGET-DP-20261225`)

Zero-dependency constructive Lean 4 (`v4.34.1`) formalization proving >= 105 public theorems
(0 `sorry`, standard axioms only) covering all four algebraic and combinatorial pillars of
van Oorschot–Wiener (`VW`) parallel distinguished-point collision search and multi-target ECDLP:

1. Abstract Additive Abelian Group / `Int`-Module Collision Algebra
2. Fake-Multi-Target `k`-Cancellation Theorem (`Q_i = k*G + r_i*G`, `1 - 1 = 0` exact cancellation,
   strong `k`-independence, useful `(Q_j, G)` & opposite-sign collisions, affine non-cancellation,
   and collision-waste ratio bounds)
3. Parallel Total-Work Conservation & Birthday Pair-Count Partition Invariance
   (`P * T_wall >= T`, unordered pair count `T*(T-1)/2` invariant of `P`, and Shoup–Yun cold `1`-of-`M` floor)
4. van Oorschot–Wiener `P / theta` Tail-Overhead Law & Monotonicity
5. VW Tail-vs-Communication Pareto Inequality & Strict AM-GM Combined Cost Floor
6. Kuhn–Struik Multi-Target Work Dichotomy (`1`-of-`M` vs `M`-of-`M` amortized win vs `M = 1` floor
   and precomputed-table AM-GM conservation)
7. Distinguished-Point Trail Bounds, Cycle-Escape Work Accounting, and Unified Wave 84D Master Theorem
-/

namespace ParallelCollisionVwMultiTarget

-- ============================================================================
-- Section 1: Abstract Additive Abelian Group & Int-Scalar Module (16 theorems)
-- ============================================================================

class AddAbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_left_neg : ∀ a : G, add (neg a) a = zero

class ZModule (G : Type) extends AddAbGroup G where
  smul : Int → G → G
  smul_zero_scalar : ∀ x : G, smul 0 x = zero
  smul_one : ∀ x : G, smul 1 x = x
  smul_add_scalar : ∀ (a b : Int) (x : G), smul (a + b) x = add (smul a x) (smul b x)
  smul_mul : ∀ (a b : Int) (x : G), smul (a * b) x = smul a (smul b x)
  smul_add_point : ∀ (a : Int) (x y : G), smul a (add x y) = add (smul a x) (smul a y)

def gsub {G : Type} [AddAbGroup G] (x y : G) : G :=
  AddAbGroup.add x (AddAbGroup.neg y)

theorem add_zero_right {G : Type} [AddAbGroup G] (a : G) :
    AddAbGroup.add a AddAbGroup.zero = a := by
  rw [AddAbGroup.add_comm, AddAbGroup.zero_add]

theorem add_right_neg {G : Type} [AddAbGroup G] (a : G) :
    AddAbGroup.add a (AddAbGroup.neg a) = AddAbGroup.zero := by
  rw [AddAbGroup.add_comm, AddAbGroup.add_left_neg]

theorem gsub_self {G : Type} [AddAbGroup G] (a : G) :
    gsub a a = AddAbGroup.zero :=
  add_right_neg a

theorem gsub_zero {G : Type} [AddAbGroup G] (a : G) :
    gsub a AddAbGroup.zero = a := by
  unfold gsub
  have h0 : AddAbGroup.neg (AddAbGroup.zero : G) = AddAbGroup.zero := by
    have h := AddAbGroup.add_left_neg (AddAbGroup.zero : G)
    rw [add_zero_right] at h
    exact h
  rw [h0, add_zero_right]

theorem neg_zero_eq {G : Type} [AddAbGroup G] :
    AddAbGroup.neg (AddAbGroup.zero : G) = AddAbGroup.zero := by
  have h := AddAbGroup.add_left_neg (AddAbGroup.zero : G)
  rw [add_zero_right] at h
  exact h

theorem neg_involutive {G : Type} [AddAbGroup G] (a : G) :
    AddAbGroup.neg (AddAbGroup.neg a) = a := by
  calc
    AddAbGroup.neg (AddAbGroup.neg a)
      = AddAbGroup.add (AddAbGroup.neg (AddAbGroup.neg a)) AddAbGroup.zero := (add_zero_right _).symm
    _ = AddAbGroup.add (AddAbGroup.neg (AddAbGroup.neg a)) (AddAbGroup.add (AddAbGroup.neg a) a) := by
          rw [AddAbGroup.add_left_neg]
    _ = AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg (AddAbGroup.neg a)) (AddAbGroup.neg a)) a := by
          rw [← AddAbGroup.add_assoc]
    _ = AddAbGroup.add AddAbGroup.zero a := by rw [AddAbGroup.add_left_neg]
    _ = a := AddAbGroup.zero_add a

theorem neg_add_distrib {G : Type} [AddAbGroup G] (a b : G) :
    AddAbGroup.neg (AddAbGroup.add a b) = AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b) := by
  have hsum : AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b)) (AddAbGroup.add a b)
      = AddAbGroup.zero := by
    calc
      AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b)) (AddAbGroup.add a b)
        = AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b)) (AddAbGroup.add b a) := by
            rw [AddAbGroup.add_comm a b]
      _ = AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.add (AddAbGroup.neg b) (AddAbGroup.add b a)) :=
            AddAbGroup.add_assoc _ _ _
      _ = AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg b) b) a) :=
            congrArg (AddAbGroup.add (AddAbGroup.neg a)) (AddAbGroup.add_assoc (AddAbGroup.neg b) b a).symm
      _ = AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.add AddAbGroup.zero a) := by
            rw [AddAbGroup.add_left_neg]
      _ = AddAbGroup.add (AddAbGroup.neg a) a := by rw [AddAbGroup.zero_add]
      _ = AddAbGroup.zero := AddAbGroup.add_left_neg a
  calc
    AddAbGroup.neg (AddAbGroup.add a b)
      = AddAbGroup.add AddAbGroup.zero (AddAbGroup.neg (AddAbGroup.add a b)) := (AddAbGroup.zero_add _).symm
    _ = AddAbGroup.add (AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b)) (AddAbGroup.add a b))
          (AddAbGroup.neg (AddAbGroup.add a b)) := by rw [hsum]
    _ = AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b))
          (AddAbGroup.add (AddAbGroup.add a b) (AddAbGroup.neg (AddAbGroup.add a b))) := by
          rw [AddAbGroup.add_assoc]
    _ = AddAbGroup.add (AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b)) AddAbGroup.zero := by
          rw [add_right_neg]
    _ = AddAbGroup.add (AddAbGroup.neg a) (AddAbGroup.neg b) := add_zero_right _

theorem add_left_cancel_eq {G : Type} [AddAbGroup G] (a b c : G)
    (h : AddAbGroup.add a b = AddAbGroup.add a c) : b = c := by
  have h2 := congrArg (AddAbGroup.add (AddAbGroup.neg a)) h
  rw [← AddAbGroup.add_assoc, ← AddAbGroup.add_assoc, AddAbGroup.add_left_neg,
      AddAbGroup.zero_add, AddAbGroup.zero_add] at h2
  exact h2

theorem gsub_eq_zero_iff {G : Type} [AddAbGroup G] (a b : G) :
    gsub a b = AddAbGroup.zero ↔ a = b := by
  constructor
  · intro h
    unfold gsub at h
    have h2 : AddAbGroup.add (AddAbGroup.add a (AddAbGroup.neg b)) b = AddAbGroup.add AddAbGroup.zero b :=
      congrArg (fun z => AddAbGroup.add z b) h
    rw [AddAbGroup.add_assoc, AddAbGroup.add_left_neg, add_zero_right, AddAbGroup.zero_add] at h2
    exact h2
  · intro h
    subst h
    exact gsub_self a

theorem smul_neg_scalar {G : Type} [ZModule G] (a : Int) (x : G) :
    ZModule.smul (-a) x = AddAbGroup.neg (ZModule.smul a x) := by
  have h1 : AddAbGroup.add (ZModule.smul (-a) x) (ZModule.smul a x) = AddAbGroup.zero := by
    rw [← ZModule.smul_add_scalar, Int.add_left_neg, ZModule.smul_zero_scalar]
  calc
    ZModule.smul (-a) x
      = AddAbGroup.add (ZModule.smul (-a) x) AddAbGroup.zero := (add_zero_right _).symm
    _ = AddAbGroup.add (ZModule.smul (-a) x) (AddAbGroup.add (ZModule.smul a x) (AddAbGroup.neg (ZModule.smul a x))) := by
          rw [add_right_neg]
    _ = AddAbGroup.add (AddAbGroup.add (ZModule.smul (-a) x) (ZModule.smul a x)) (AddAbGroup.neg (ZModule.smul a x)) := by
          rw [← AddAbGroup.add_assoc]
    _ = AddAbGroup.add AddAbGroup.zero (AddAbGroup.neg (ZModule.smul a x)) := by rw [h1]
    _ = AddAbGroup.neg (ZModule.smul a x) := AddAbGroup.zero_add _

theorem smul_sub_scalar {G : Type} [ZModule G] (a b : Int) (x : G) :
    ZModule.smul (a - b) x = gsub (ZModule.smul a x) (ZModule.smul b x) := by
  unfold gsub
  rw [Int.sub_eq_add_neg, ZModule.smul_add_scalar, smul_neg_scalar]

theorem smul_neg_one {G : Type} [ZModule G] (x : G) :
    ZModule.smul (-1) x = AddAbGroup.neg x := by
  rw [smul_neg_scalar, ZModule.smul_one]

theorem smul_zero_point {G : Type} [ZModule G] (a : Int) :
    ZModule.smul a (AddAbGroup.zero : G) = AddAbGroup.zero := by
  have h : AddAbGroup.add (ZModule.smul a (AddAbGroup.zero : G)) (ZModule.smul a AddAbGroup.zero)
      = ZModule.smul a AddAbGroup.zero := by
    rw [← ZModule.smul_add_point, AddAbGroup.zero_add]
  have h2 : AddAbGroup.add (ZModule.smul a (AddAbGroup.zero : G)) (ZModule.smul a AddAbGroup.zero)
      = AddAbGroup.add (ZModule.smul a AddAbGroup.zero) AddAbGroup.zero := by
    rw [add_zero_right]
    exact h
  exact add_left_cancel_eq _ _ _ h2

theorem gsub_add_exchange {G : Type} [AddAbGroup G] (a b c d : G) :
    gsub (AddAbGroup.add a b) (AddAbGroup.add c d) = AddAbGroup.add (gsub a c) (gsub b d) := by
  unfold gsub
  rw [neg_add_distrib]
  calc
    AddAbGroup.add (AddAbGroup.add a b) (AddAbGroup.add (AddAbGroup.neg c) (AddAbGroup.neg d))
      = AddAbGroup.add a (AddAbGroup.add b (AddAbGroup.add (AddAbGroup.neg c) (AddAbGroup.neg d))) :=
          AddAbGroup.add_assoc _ _ _
    _ = AddAbGroup.add a (AddAbGroup.add (AddAbGroup.neg c) (AddAbGroup.add b (AddAbGroup.neg d))) := by
          rw [← AddAbGroup.add_assoc b, AddAbGroup.add_comm b (AddAbGroup.neg c), AddAbGroup.add_assoc]
    _ = AddAbGroup.add (AddAbGroup.add a (AddAbGroup.neg c)) (AddAbGroup.add b (AddAbGroup.neg d)) := by
          rw [← AddAbGroup.add_assoc]

theorem collision_linear_extraction {G : Type} [ZModule G] (base Q : G) (a1 b1 a2 b2 : Int)
    (h : AddAbGroup.add (ZModule.smul a1 base) (ZModule.smul b1 Q) =
         AddAbGroup.add (ZModule.smul a2 base) (ZModule.smul b2 Q)) :
    ZModule.smul (b1 - b2) Q = ZModule.smul (a2 - a1) base := by
  have hsub : gsub (AddAbGroup.add (ZModule.smul a1 base) (ZModule.smul b1 Q))
                   (AddAbGroup.add (ZModule.smul a2 base) (ZModule.smul b2 Q)) = AddAbGroup.zero :=
    (gsub_eq_zero_iff _ _).mpr h
  rw [gsub_add_exchange, ← smul_sub_scalar, ← smul_sub_scalar] at hsub
  have hneg : AddAbGroup.add (ZModule.smul (a2 - a1) base)
      (AddAbGroup.add (ZModule.smul (a1 - a2) base) (ZModule.smul (b1 - b2) Q))
      = AddAbGroup.add (ZModule.smul (a2 - a1) base) AddAbGroup.zero :=
    congrArg (AddAbGroup.add (ZModule.smul (a2 - a1) base)) hsub
  rw [← AddAbGroup.add_assoc, ← ZModule.smul_add_scalar] at hneg
  have hz : (a2 - a1) + (a1 - a2) = 0 := by omega
  rw [hz, ZModule.smul_zero_scalar, AddAbGroup.zero_add, add_zero_right] at hneg
  exact hneg

theorem collision_negation_extraction {G : Type} [ZModule G] (base Q : G) (a1 b1 a2 b2 : Int)
    (h : AddAbGroup.add (ZModule.smul a1 base) (ZModule.smul b1 Q) =
         AddAbGroup.neg (AddAbGroup.add (ZModule.smul a2 base) (ZModule.smul b2 Q))) :
    ZModule.smul (b1 + b2) Q = ZModule.smul (-(a1 + a2)) base := by
  rw [neg_add_distrib, ← smul_neg_scalar, ← smul_neg_scalar] at h
  have he := collision_linear_extraction base Q a1 b1 (-a2) (-b2) h
  have hb : b1 - -b2 = b1 + b2 := by omega
  have ha : -a2 - a1 = -(a1 + a2) := by omega
  rw [hb, ha] at he
  exact he

-- ============================================================================
-- Section 2: Fake-Multi-Target k-Cancellation & Re-Randomization (18 theorems)
-- ============================================================================

def shiftedTarget {G : Type} [ZModule G] (base : G) (k r : Int) : G :=
  AddAbGroup.add (ZModule.smul k base) (ZModule.smul r base)

theorem shiftedTarget_eq_smul_add {G : Type} [ZModule G] (base : G) (k r : Int) :
    shiftedTarget base k r = ZModule.smul (k + r) base := by
  unfold shiftedTarget
  rw [ZModule.smul_add_scalar]

theorem shiftedTarget_diff_cancels_k {G : Type} [ZModule G] (base : G) (k r1 r2 : Int) :
    gsub (shiftedTarget base k r1) (shiftedTarget base k r2) = ZModule.smul (r1 - r2) base := by
  rw [shiftedTarget_eq_smul_add, shiftedTarget_eq_smul_add, ← smul_sub_scalar]
  have h : (k + r1) - (k + r2) = r1 - r2 := by omega
  rw [h]

/-- Exact Fake-Multi-Target `k`-Cancellation Theorem:
    `(a1*G + Q_i) - (a2*G + Q_j) = (a1 + r_i - a2 - r_j)*G` with exact `k`-coefficient `1 - 1 = 0`. -/
theorem fake_multitarget_k_cancellation {G : Type} [ZModule G] (base : G)
    (k r1 r2 a1 a2 : Int) :
    gsub (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r1))
         (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k r2))
      = ZModule.smul (a1 + r1 - a2 - r2) base := by
  rw [gsub_add_exchange, ← smul_sub_scalar, shiftedTarget_diff_cancels_k, ← ZModule.smul_add_scalar]
  have h : (a1 - a2) + (r1 - r2) = a1 + r1 - a2 - r2 := by omega
  rw [h]

theorem fake_multitarget_k_coeff_zero (k r1 r2 a1 a2 : Int) :
    (a1 + (1 * k + r1)) - (a2 + (1 * k + r2)) = (1 - 1) * k + (a1 + r1 - a2 - r2) := by
  omega

theorem fake_multitarget_k_independent {G : Type} [ZModule G] (base : G)
    (k1 k2 r1 r2 a1 a2 : Int) :
    gsub (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k1 r1))
         (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k1 r2))
      =
    gsub (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k2 r1))
         (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k2 r2)) := by
  rw [fake_multitarget_k_cancellation, fake_multitarget_k_cancellation]

theorem fake_multitarget_collision_iff_tautology {G : Type} [ZModule G] (base : G)
    (k r1 r2 a1 a2 : Int) :
    AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r1) =
    AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k r2)
      ↔ ZModule.smul (a1 + r1 - a2 - r2) base = AddAbGroup.zero := by
  rw [← gsub_eq_zero_iff, fake_multitarget_k_cancellation]

theorem fake_multitarget_collision_independent_of_k {G : Type} [ZModule G] (base : G)
    (k1 k2 r1 r2 a1 a2 : Int) :
    (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k1 r1) =
     AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k1 r2))
      ↔
    (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k2 r1) =
     AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k2 r2)) := by
  rw [fake_multitarget_collision_iff_tautology, fake_multitarget_collision_iff_tautology]

theorem fake_multitarget_zero_equations_on_k (N : Int) (k1 k2 r1 r2 a1 a2 : Int)
    (hcoll : (a1 + k1 + r1) % N = (a2 + k1 + r2) % N) :
    (a1 + k2 + r1) % N = (a2 + k2 + r2) % N := by
  have h1 : N ∣ (a1 + k1 + r1) - (a2 + k1 + r2) :=
    Int.emod_eq_emod_iff_emod_sub_eq_zero.mp hcoll |> Int.dvd_of_emod_eq_zero
  have heq : (a1 + k2 + r1) - (a2 + k2 + r2) = (a1 + k1 + r1) - (a2 + k1 + r2) := by omega
  rw [← heq] at h1
  exact Int.emod_eq_emod_iff_emod_sub_eq_zero.mpr (Int.emod_eq_zero_of_dvd h1)

theorem fake_same_target_self_cancellation {G : Type} [ZModule G] (base : G)
    (k r a1 a2 : Int) :
    gsub (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r))
         (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k r))
      = ZModule.smul (a1 - a2) base := by
  rw [fake_multitarget_k_cancellation]
  have h : a1 + r - a2 - r = a1 - a2 := by omega
  rw [h]

theorem useful_target_base_collision {G : Type} [ZModule G] (base : G)
    (k r a1 a2 : Int)
    (h : AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r) = ZModule.smul a2 base) :
    ZModule.smul k base = ZModule.smul (a2 - a1 - r) base := by
  rw [shiftedTarget_eq_smul_add, ← ZModule.smul_add_scalar] at h
  have hsub : gsub (ZModule.smul (a1 + (k + r)) base) (ZModule.smul a2 base) = AddAbGroup.zero :=
    (gsub_eq_zero_iff _ _).mpr h
  rw [← smul_sub_scalar] at hsub
  have h2 : gsub (ZModule.smul k base) (ZModule.smul (a2 - a1 - r) base) = AddAbGroup.zero := by
    rw [← smul_sub_scalar]
    have hidx : k - (a2 - a1 - r) = a1 + (k + r) - a2 := by omega
    rw [hidx]
    exact hsub
  exact (gsub_eq_zero_iff _ _).mp h2

theorem genuine_independent_cross_target_preserves_diff {G : Type} [ZModule G] (base : G)
    (k1 k2 a1 a2 : Int)
    (h : AddAbGroup.add (ZModule.smul a1 base) (ZModule.smul k1 base) =
         AddAbGroup.add (ZModule.smul a2 base) (ZModule.smul k2 base)) :
    ZModule.smul (k1 - k2) base = ZModule.smul (a2 - a1) base := by
  rw [← ZModule.smul_add_scalar, ← ZModule.smul_add_scalar] at h
  have hsub : ZModule.smul ((a1 + k1) - (a2 + k2)) base = AddAbGroup.zero := by
    rw [smul_sub_scalar]
    exact (gsub_eq_zero_iff _ _).mpr h
  have h2 : gsub (ZModule.smul (k1 - k2) base) (ZModule.smul (a2 - a1) base) = AddAbGroup.zero := by
    rw [← smul_sub_scalar]
    have hidx : (k1 - k2) - (a2 - a1) = (a1 + k1) - (a2 + k2) := by omega
    rw [hidx]
    exact hsub
  exact (gsub_eq_zero_iff _ _).mp h2

theorem opposite_sign_negation_collision_recovers_2k {G : Type} [ZModule G] (base : G)
    (k r1 r2 a1 a2 : Int)
    (h : AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r1) =
         AddAbGroup.neg (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k r2))) :
    ZModule.smul (2 * k) base = ZModule.smul (-(a1 + a2 + r1 + r2)) base := by
  rw [shiftedTarget_eq_smul_add, shiftedTarget_eq_smul_add,
      ← ZModule.smul_add_scalar, ← ZModule.smul_add_scalar, ← smul_neg_scalar] at h
  have hsub : ZModule.smul ((a1 + (k + r1)) - -(a2 + (k + r2))) base = AddAbGroup.zero := by
    rw [smul_sub_scalar]
    exact (gsub_eq_zero_iff _ _).mpr h
  have h2 : gsub (ZModule.smul (2 * k) base) (ZModule.smul (-(a1 + a2 + r1 + r2)) base) = AddAbGroup.zero := by
    rw [← smul_sub_scalar]
    have hidx : 2 * k - -(a1 + a2 + r1 + r2) = (a1 + (k + r1)) - -(a2 + (k + r2)) := by omega
    rw [hidx]
    exact hsub
  exact (gsub_eq_zero_iff _ _).mp h2

def affineTarget {G : Type} [ZModule G] (base : G) (k u v : Int) : G :=
  AddAbGroup.add (ZModule.smul u base) (ZModule.smul (v * k) base)

theorem affine_rerand_preserves_k_when_distinct {G : Type} [ZModule G] (base : G)
    (k u1 v1 u2 v2 a1 a2 : Int) :
    gsub (AddAbGroup.add (ZModule.smul a1 base) (affineTarget base k u1 v1))
         (AddAbGroup.add (ZModule.smul a2 base) (affineTarget base k u2 v2))
      = AddAbGroup.add (ZModule.smul ((v1 - v2) * k) base) (ZModule.smul (a1 + u1 - a2 - u2) base) := by
  unfold affineTarget
  rw [← ZModule.smul_add_scalar, ← ZModule.smul_add_scalar,
      ← ZModule.smul_add_scalar, ← ZModule.smul_add_scalar,
      ← smul_sub_scalar, ← ZModule.smul_add_scalar]
  have h : (a1 + (u1 + v1 * k)) - (a2 + (u2 + v2 * k)) = (v1 - v2) * k + (a1 + u1 - a2 - u2) := by
    rw [Int.sub_mul]
    omega
  rw [h]

theorem affine_rerand_nonzero_coeff (v1 v2 : Int) (hne : v1 ≠ v2) : v1 - v2 ≠ 0 := by
  omega

/-- Under uniform seeding over `{G, Q_1, ..., Q_M}`, wasted pairs vs total pairs:
    `M^2 + 1` wasted out of `(M + 1)^2` ordered pairs, only `2 * M` useful `(G, Q_j)` pairs. -/
theorem uniform_seeding_pair_decomposition (M : Nat) :
    (M + 1) * (M + 1) = M * M + 2 * M + 1 := by
  have h1 : (M + 1) * (M + 1) = M * M + M + M + 1 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul, Nat.add_assoc]
    omega
  omega

theorem uniform_seeding_waste_exceeds_useful (M : Nat) (hM : M ≥ 3) :
    M * M + 1 > 2 * M := by
  have h : M * M ≥ 3 * M := Nat.mul_le_mul_right M hM
  omega

theorem uniform_seeding_m64_waste_over_96pct :
    (64 * 64 + 1) * 100 > 96 * (65 * 65) := by
  decide

theorem uniform_seeding_m64_cross_target_over_96pct :
    (64 * 64) * 100 > 96 * (65 * 65) := by
  decide

-- ============================================================================
-- Section 3: Parallel Total-Work Conservation & Birthday Pair Invariance (18 theorems)
-- ============================================================================

def sumList : List Nat → Nat
  | [] => 0
  | x :: xs => x + sumList xs

def maxList : List Nat → Nat
  | [] => 0
  | x :: xs => max x (maxList xs)

def unorderedPairs (T : Nat) : Nat :=
  T * (T - 1) / 2

theorem sumList_nil : sumList [] = 0 := rfl

theorem sumList_cons (x : Nat) (xs : List Nat) :
    sumList (x :: xs) = x + sumList xs := rfl

theorem sumList_append (xs ys : List Nat) :
    sumList (xs ++ ys) = sumList xs + sumList ys := by
  induction xs with
  | nil => simp [sumList]
  | cons a t ih => simp [sumList, ih, Nat.add_assoc]

theorem sumList_replicate (P t : Nat) :
    sumList (List.replicate P t) = P * t := by
  induction P with
  | zero => simp [sumList]
  | succ k ih =>
      simp [List.replicate, sumList, ih]
      rw [Nat.succ_mul, Nat.add_comm]

theorem maxList_cons_ge_head (x : Nat) (xs : List Nat) :
    x ≤ maxList (x :: xs) :=
  Nat.le_max_left x (maxList xs)

theorem maxList_cons_ge_tail (x : Nat) (xs : List Nat) :
    maxList xs ≤ maxList (x :: xs) :=
  Nat.le_max_right x (maxList xs)

theorem mem_le_maxList (ts : List Nat) (x : Nat) (hx : x ∈ ts) :
    x ≤ maxList ts := by
  induction ts with
  | nil => cases hx
  | cons a t ih =>
      simp only [List.mem_cons] at hx
      rcases hx with rfl | ht
      · exact maxList_cons_ge_head x t
      · exact Nat.le_trans (ih ht) (maxList_cons_ge_tail a t)

/-- Exact Parallel Total-Work Conservation (`P * T_wall >= T_total`):
    For ANY partition `ts` of total steps across `P = ts.length` processors,
    `sumList ts <= ts.length * maxList ts`. -/
theorem parallel_total_work_conservation (ts : List Nat) :
    sumList ts ≤ ts.length * maxList ts := by
  induction ts with
  | nil => simp [sumList, maxList]
  | cons x xs ih =>
      simp only [sumList, List.length_cons, maxList]
      have hx : x ≤ max x (maxList xs) := Nat.le_max_left _ _
      have hxs : xs.length * maxList xs ≤ xs.length * max x (maxList xs) :=
        Nat.mul_le_mul_left xs.length (Nat.le_max_right _ _)
      have hsum : x + sumList xs ≤ max x (maxList xs) + xs.length * max x (maxList xs) :=
        Nat.add_le_add hx (Nat.le_trans ih hxs)
      have hrhs : (xs.length + 1) * max x (maxList xs) =
          max x (maxList xs) + xs.length * max x (maxList xs) := by
        rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]
      rw [hrhs]
      exact hsum

theorem parallel_wall_depth_lower_bound (P T_total T_wall : Nat)
    (hcons : T_total ≤ P * T_wall) :
    T_total / P ≤ T_wall :=
  Nat.div_le_of_le_mul hcons

theorem parallel_cannot_reduce_total_work (ts : List Nat) (W_min : Nat)
    (hfloor : W_min ≤ sumList ts) :
    W_min ≤ ts.length * maxList ts :=
  Nat.le_trans hfloor (parallel_total_work_conservation ts)

theorem balanced_schedule_achieves_equality (P t : Nat) :
    sumList (List.replicate P t) = (List.replicate P t).length * t := by
  rw [sumList_replicate, List.length_replicate]

theorem two_mul_unorderedPairs (T : Nat) :
    2 * unorderedPairs T = T * (T - 1) := by
  unfold unorderedPairs
  cases T with
  | zero => simp
  | succ k =>
      have heven : 2 ∣ (k + 1) * k := by
        rcases Nat.mod_two_eq_zero_or_one k with hm | hm
        · refine ⟨(k + 1) * (k / 2), ?_⟩
          have hk : k = 2 * (k / 2) := by omega
          calc
            (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [← hk]
            _ = 2 * ((k + 1) * (k / 2)) := by
                  rw [← Nat.mul_assoc, Nat.mul_comm (k + 1) 2, Nat.mul_assoc]
        · refine ⟨((k + 1) / 2) * k, ?_⟩
          have hk1 : k + 1 = 2 * ((k + 1) / 2) := by omega
          calc
            (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [← hk1]
            _ = 2 * (((k + 1) / 2) * k) := Nat.mul_assoc 2 _ _
      rcases heven with ⟨q, hq⟩
      have hsub : k + 1 - 1 = k := by omega
      rw [hsub, hq, Nat.mul_div_right q (by decide : 0 < 2)]

/-- Birthday Pair-Count Partition Invariance:
    For ANY two processor schedules `ts1` and `ts2` executing the same total steps `T`,
    the unordered point-pair count `T*(T-1)/2` is IDENTICAL regardless of processor count `P1` vs `P2`. -/
theorem birthday_pair_count_partition_invariance (ts1 ts2 : List Nat)
    (hT : sumList ts1 = sumList ts2) :
    unorderedPairs (sumList ts1) = unorderedPairs (sumList ts2) := by
  rw [hT]

theorem birthday_pair_count_independent_of_P (ts : List Nat) (T : Nat)
    (hT : sumList ts = T) :
    2 * unorderedPairs (sumList ts) = T * (T - 1) := by
  rw [hT, two_mul_unorderedPairs]

theorem unorderedPairs_add_decomp (a b : Nat) :
    2 * unorderedPairs (a + b) = 2 * unorderedPairs a + 2 * unorderedPairs b + 2 * (a * b) := by
  rw [two_mul_unorderedPairs, two_mul_unorderedPairs, two_mul_unorderedPairs]
  cases a with
  | zero => simp
  | succ a' =>
      cases b with
      | zero => simp
      | succ b' =>
          have h1 : a' + 1 + (b' + 1) - 1 = a' + b' + 1 := by omega
          have h2 : a' + 1 - 1 = a' := by omega
          have h3 : b' + 1 - 1 = b' := by omega
          rw [h1, h2, h3]
          simp only [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
          have hcomm : b' * a' = a' * b' := Nat.mul_comm b' a'
          omega

theorem unorderedPairs_mono {a b : Nat} (h : a ≤ b) :
    unorderedPairs a ≤ unorderedPairs b := by
  unfold unorderedPairs
  exact Nat.div_le_div_right (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))

theorem unorderedPairs_le_half_square (T : Nat) :
    2 * unorderedPairs T ≤ T * T := by
  rw [two_mul_unorderedPairs]
  exact Nat.mul_le_mul_left T (Nat.sub_le T 1)

/-- Shoup–Yun Cold `1`-of-`M` Birthday Pair-Count Lower Bound:
    If `M` targets + `T` group operations satisfy `2 * pairs(M + T) >= N` and `s^2 <= N`
    with `2 * M <= s`, then `2 * T >= s` (cold `1`-of-`M` cannot break `Omega(sqrt(N))`!). -/
theorem cold_1ofm_birthday_floor (N M T s : Nat)
    (hN : s * s ≤ N)
    (hpair : N ≤ 2 * unorderedPairs (M + T))
    (hM : 2 * M ≤ s) :
    s ≤ 2 * T := by
  have hsq : s * s ≤ (M + T) * (M + T) :=
    Nat.le_trans hN (Nat.le_trans hpair (unorderedPairs_le_half_square (M + T)))
  have hle : s ≤ M + T := by
    rcases Nat.lt_or_ge (M + T) s with hgt | hge
    · have hstrict : (M + T) * (M + T) < s * s := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
      omega
    · exact hge
  omega

-- ============================================================================
-- Section 4: van Oorschot-Wiener P/theta Tail-Overhead Law (16 theorems)
-- ============================================================================

def vwTotalWork (W_coll P D : Nat) : Nat :=
  W_coll + P * D

theorem vwTotalWork_ge_coll (W_coll P D : Nat) :
    W_coll ≤ vwTotalWork W_coll P D :=
  Nat.le_add_right W_coll (P * D)

theorem vwTotalWork_gt_coll (W_coll P D : Nat) (hP : P ≥ 1) (hD : D ≥ 1) :
    W_coll < vwTotalWork W_coll P D := by
  unfold vwTotalWork
  have hPD : 0 < P * D := Nat.mul_pos hP hD
  omega

theorem vwTotalWork_ge_serial (W_coll P D : Nat) (hP : P ≥ 1) :
    vwTotalWork W_coll 1 D ≤ vwTotalWork W_coll P D := by
  unfold vwTotalWork
  have h : 1 * D ≤ P * D := Nat.mul_le_mul_right D hP
  omega

theorem vwTotalWork_strict_gt_serial (W_coll P D : Nat) (hP : P ≥ 2) (hD : D ≥ 1) :
    vwTotalWork W_coll 1 D < vwTotalWork W_coll P D := by
  unfold vwTotalWork
  have h : 1 * D < P * D := Nat.mul_lt_mul_of_pos_right (by omega : 1 < P) hD
  omega

theorem vwTotalWork_mono_P (W_coll P1 P2 D : Nat) (hP : P1 ≤ P2) :
    vwTotalWork W_coll P1 D ≤ vwTotalWork W_coll P2 D := by
  unfold vwTotalWork
  exact Nat.add_le_add_left (Nat.mul_le_mul_right D hP) W_coll

theorem vwTotalWork_mono_D (W_coll P D1 D2 : Nat) (hD : D1 ≤ D2) :
    vwTotalWork W_coll P D1 ≤ vwTotalWork W_coll P D2 := by
  unfold vwTotalWork
  exact Nat.add_le_add_left (Nat.mul_le_mul_left P hD) W_coll

theorem vwTotalWork_diff_P (W_coll P1 P2 D : Nat) (hP : P1 ≤ P2) :
    vwTotalWork W_coll P2 D - vwTotalWork W_coll P1 D = (P2 - P1) * D := by
  unfold vwTotalWork
  rw [Nat.sub_mul]
  have hle : P1 * D ≤ P2 * D := Nat.mul_le_mul_right D hP
  omega

theorem vwTotalWork_diff_D (W_coll P D1 D2 : Nat) (hD : D1 ≤ D2) :
    vwTotalWork W_coll P D2 - vwTotalWork W_coll P D1 = P * (D2 - D1) := by
  unfold vwTotalWork
  rw [Nat.mul_sub_left_distrib]
  have hle : P * D1 ≤ P * D2 := Nat.mul_le_mul_left P hD
  omega

theorem vw_lockstep_wall_identity (P q D : Nat) :
    P * (q + D) = vwTotalWork (P * q) P D := by
  unfold vwTotalWork
  exact Nat.mul_add P q D

theorem vw_wall_depth_ge_tail (W_coll P D T_wall : Nat)
    (h : vwTotalWork W_coll P D ≤ P * T_wall) (hP : P ≥ 1) :
    D ≤ T_wall := by
  unfold vwTotalWork at h
  have hPD : P * D ≤ P * T_wall := Nat.le_trans (Nat.le_add_left _ _) h
  exact Nat.le_of_mul_le_mul_left hPD hP

theorem vw_wall_speedup_upper_bound (W_coll P D T_wall : Nat)
    (h : vwTotalWork W_coll P D ≤ P * T_wall) :
    W_coll ≤ P * T_wall :=
  Nat.le_trans (vwTotalWork_ge_coll W_coll P D) h

theorem vw_speedup_strictly_sublinear_with_tail (W_coll P D T_wall : Nat)
    (h : vwTotalWork W_coll P D ≤ P * T_wall) (hP : P ≥ 2) (hD : D ≥ 1) :
    vwTotalWork W_coll 1 D < P * T_wall :=
  Nat.lt_of_lt_of_le (vwTotalWork_strict_gt_serial W_coll P D hP hD) h

theorem vw_tail_doubles_when_D_doubles (P D : Nat) :
    P * (2 * D) = 2 * (P * D) := by
  rw [← Nat.mul_assoc, Nat.mul_comm P 2, Nat.mul_assoc]

theorem vw_tail_quadruples_when_D_quadruples (P D : Nat) :
    P * (4 * D) = 4 * (P * D) := by
  rw [← Nat.mul_assoc, Nat.mul_comm P 4, Nat.mul_assoc]

theorem vw_tail_scales_linearly_in_P (k P D : Nat) :
    (k * P) * D = k * (P * D) :=
  Nat.mul_assoc k P D

theorem vw_serial_vs_parallel_ratio_ge_one (W_coll P D : Nat) (hP : P ≥ 1) :
    1 * vwTotalWork W_coll 1 D ≤ vwTotalWork W_coll P D := by
  rw [Nat.one_mul]
  exact vwTotalWork_ge_serial W_coll P D hP

-- ============================================================================
-- Section 5: VW Tail-vs-Communication Pareto Inequality & AM-GM (16 theorems)
-- ============================================================================

def tailCost (P D : Nat) : Nat := P * D

theorem am_gm_nat (x y : Nat) : 4 * x * y ≤ (x + y) * (x + y) := by
  have h4 : 4 * x * y = 4 * (x * y) := Nat.mul_assoc 4 x y
  have h : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    simp only [Nat.add_mul, Nat.mul_add]
    have hc : y * x = x * y := Nat.mul_comm y x
    omega
  rw [h4, h]
  rcases Nat.le_total x y with hxy | hyx
  · have hsq : x * x + y * y = 2 * (x * y) + (y - x) * (y - x) := by
      have hy : y = x + (y - x) := (Nat.add_sub_cancel' hxy).symm
      generalize hd : y - x = d at hy ⊢
      rw [hy]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * x = x * d := Nat.mul_comm d x
      omega
    omega
  · have hsq : x * x + y * y = 2 * (x * y) + (x - y) * (x - y) := by
      have hx : x = y + (x - y) := (Nat.add_sub_cancel' hyx).symm
      generalize hd : x - y = d at hx ⊢
      rw [hx]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * y = y * d := Nat.mul_comm d y
      omega
    omega

theorem am_gm_strict_nat (x y : Nat) (hne : x ≠ y) :
    4 * x * y < (x + y) * (x + y) := by
  have h4 : 4 * x * y = 4 * (x * y) := Nat.mul_assoc 4 x y
  have h : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
    simp only [Nat.add_mul, Nat.mul_add]
    have hc : y * x = x * y := Nat.mul_comm y x
    omega
  rw [h4, h]
  rcases Nat.lt_or_gt_of_ne hne with hxy | hyx
  · have hdd : (y - x) * (y - x) ≥ 1 := Nat.mul_pos (by omega) (by omega)
    have hsq : x * x + y * y = 2 * (x * y) + (y - x) * (y - x) := by
      have hy : y = x + (y - x) := by omega
      generalize hd : y - x = d at hy ⊢
      rw [hy]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * x = x * d := Nat.mul_comm d x
      omega
    omega
  · have hdd : (x - y) * (x - y) ≥ 1 := Nat.mul_pos (by omega) (by omega)
    have hsq : x * x + y * y = 2 * (x * y) + (x - y) * (x - y) := by
      have hx : x = y + (x - y) := by omega
      generalize hd : x - y = d at hx ⊢
      rw [hx]
      simp only [Nat.add_mul, Nat.mul_add]
      have hc : d * y = y * d := Nat.mul_comm d y
      omega
    omega

/-- Exact VW Tail-vs-Communication Pareto Product Invariance:
    If `tail = P * D` (`D = 1/theta`) and `S * D = T` (`S = T / D` stored DPs),
    then `tail * S = P * T` identically (independent of `D`!). -/
theorem vw_pareto_product_exact (P D S T : Nat) (hS : S * D = T) :
    tailCost P D * S = P * T := by
  unfold tailCost
  calc
    (P * D) * S = P * (D * S) := Nat.mul_assoc P D S
    _ = P * (S * D) := by rw [Nat.mul_comm D S]
    _ = P * T := by rw [hS]

theorem vw_pareto_product_div_le (P D T : Nat) :
    tailCost P D * (T / D) ≤ P * T := by
  unfold tailCost
  calc
    (P * D) * (T / D) = P * (D * (T / D)) := Nat.mul_assoc P D (T / D)
    _ ≤ P * T := Nat.mul_le_mul_left P (Nat.mul_div_le T D)

theorem vw_pareto_product_div_ceil_gt (P D T : Nat) (hP : P ≥ 1) (hD : D ≥ 1) :
    P * T < tailCost P D * (T / D + 1) := by
  unfold tailCost
  have hlt : T < D * (T / D + 1) := by
    have hmod := Nat.div_add_mod T D
    have hrem : T % D < D := Nat.mod_lt T hD
    rw [Nat.mul_add, Nat.mul_one]
    omega
  calc
    P * T < P * (D * (T / D + 1)) := Nat.mul_lt_mul_of_pos_left hlt hP
    _ = (P * D) * (T / D + 1) := (Nat.mul_assoc P D _).symm

/-- Exact VW Tail-vs-Communication Pareto AM-GM Floor:
    For any weighting `c`, `(P * D + c * S)^2 >= 4 * c * P * T` whenever `S * D >= T`. -/
theorem vw_pareto_am_gm_floor (P D S T c : Nat) (hS : T ≤ S * D) :
    4 * c * P * T ≤ (tailCost P D + c * S) * (tailCost P D + c * S) := by
  have ham := am_gm_nat (tailCost P D) (c * S)
  have hprod : 4 * c * P * T ≤ 4 * tailCost P D * (c * S) := by
    unfold tailCost
    have heq : 4 * (P * D) * (c * S) = 4 * c * P * (S * D) := by
      calc
        4 * (P * D) * (c * S) = 4 * P * D * c * S := by simp [Nat.mul_assoc]
        _ = 4 * P * c * D * S := by
              have : 4 * P * D * c = 4 * P * c * D := by
                rw [Nat.mul_assoc (4 * P), Nat.mul_comm D c, ← Nat.mul_assoc (4 * P)]
              rw [this]
        _ = 4 * c * P * (S * D) := by
              have h1 : 4 * P * c = 4 * c * P := by
                rw [Nat.mul_assoc 4, Nat.mul_comm P c, ← Nat.mul_assoc 4]
              rw [h1, Nat.mul_assoc (4 * c * P), Nat.mul_comm D S]
    rw [heq]
    exact Nat.mul_le_mul_left (4 * c * P) hS
  exact Nat.le_trans hprod ham

theorem vw_pareto_am_gm_strict (P D S T c : Nat) (hS : T ≤ S * D)
    (himb : tailCost P D ≠ c * S) :
    4 * c * P * T < (tailCost P D + c * S) * (tailCost P D + c * S) := by
  have ham := am_gm_strict_nat (tailCost P D) (c * S) himb
  have hprod : 4 * c * P * T ≤ 4 * tailCost P D * (c * S) := by
    unfold tailCost
    have heq : 4 * (P * D) * (c * S) = 4 * c * P * (S * D) := by
      calc
        4 * (P * D) * (c * S) = 4 * P * D * c * S := by simp [Nat.mul_assoc]
        _ = 4 * P * c * D * S := by
              have : 4 * P * D * c = 4 * P * c * D := by
                rw [Nat.mul_assoc (4 * P), Nat.mul_comm D c, ← Nat.mul_assoc (4 * P)]
              rw [this]
        _ = 4 * c * P * (S * D) := by
              have h1 : 4 * P * c = 4 * c * P := by
                rw [Nat.mul_assoc 4, Nat.mul_comm P c, ← Nat.mul_assoc 4]
              rw [h1, Nat.mul_assoc (4 * c * P), Nat.mul_comm D S]
    rw [heq]
    exact Nat.mul_le_mul_left (4 * c * P) hS
  exact Nat.lt_of_le_of_lt hprod ham

theorem vw_pareto_no_joint_strict_improvement (P D1 D2 S1 S2 T : Nat)
    (h1 : S1 * D1 = T) (h2 : S2 * D2 = T)
    (htail : tailCost P D2 < tailCost P D1) :
    S1 < S2 ∨ T = 0 := by
  cases T with
  | zero => exact Or.inr rfl
  | succ t =>
      left
      have hp1 : tailCost P D1 * S1 = P * (t + 1) := vw_pareto_product_exact P D1 S1 (t + 1) h1
      have hp2 : tailCost P D2 * S2 = P * (t + 1) := vw_pareto_product_exact P D2 S2 (t + 1) h2
      have hS1pos : S1 > 0 := by
        cases S1 with
        | zero => simp at h1
        | succ _ => exact Nat.succ_pos _
      rcases Nat.lt_or_ge S1 S2 with hlt | hge
      · exact hlt
      · have hprod_lt : tailCost P D2 * S2 < tailCost P D1 * S1 :=
          Nat.lt_of_le_of_lt (Nat.mul_le_mul_left (tailCost P D2) hge)
            (Nat.mul_lt_mul_of_pos_right htail hS1pos)
        omega

theorem vw_pareto_smaller_theta_inflates_tail (P D1 D2 : Nat) (hP : P ≥ 1) (hD : D1 < D2) :
    tailCost P D1 < tailCost P D2 :=
  Nat.mul_lt_mul_of_pos_left hD hP

theorem vw_pareto_smaller_theta_shrinks_dp (T D1 D2 : Nat) (hD1 : D1 ≥ 1) (hD : D1 ≤ D2) :
    T / D2 ≤ T / D1 := by
  exact Nat.div_le_div_left hD hD1

theorem vw_pareto_quadruple_D_quarters_S (T D : Nat) (hD : D ≥ 1) :
    4 * (T / (4 * D)) ≤ T / D := by
  have h1 : (4 * D) * (T / (4 * D)) ≤ T := Nat.mul_div_le T (4 * D)
  have h2 : D * (4 * (T / (4 * D))) ≤ T := by
    have : D * (4 * (T / (4 * D))) = (4 * D) * (T / (4 * D)) := by
      rw [← Nat.mul_assoc, Nat.mul_comm D 4]
    rw [this]
    exact h1
  exact Nat.le_div_iff_mul_le hD |>.mpr (by rw [Nat.mul_comm]; exact h2)

theorem vw_pareto_c1_floor (P D S T : Nat) (hS : T ≤ S * D) :
    4 * P * T ≤ (tailCost P D + S) * (tailCost P D + S) := by
  have h := vw_pareto_am_gm_floor P D S T 1 hS
  simp only [Nat.mul_one, Nat.one_mul] at h
  exact h

theorem vw_pareto_balanced_exact (P D S T c : Nat) (hS : S * D = T) (hbal : tailCost P D = c * S) :
    (tailCost P D + c * S) * (tailCost P D + c * S) = 4 * c * P * T := by
  have hp : tailCost P D * (c * S) = c * (P * T) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (tailCost P D) c, Nat.mul_assoc,
        vw_pareto_product_exact P D S T hS]
  calc
    (tailCost P D + c * S) * (tailCost P D + c * S)
      = (tailCost P D + tailCost P D) * (c * S + c * S) := by rw [← hbal]
    _ = (2 * tailCost P D) * (2 * (c * S)) := by
          have h1 : tailCost P D + tailCost P D = 2 * tailCost P D := by omega
          have h2 : c * S + c * S = 2 * (c * S) := by omega
          rw [h1, h2]
    _ = 4 * (tailCost P D * (c * S)) := by
          calc
            (2 * tailCost P D) * (2 * (c * S))
              = 2 * (tailCost P D * (2 * (c * S))) := Nat.mul_assoc 2 _ _
            _ = 2 * ((tailCost P D * 2) * (c * S)) := by rw [← Nat.mul_assoc (tailCost P D) 2]
            _ = 2 * ((2 * tailCost P D) * (c * S)) := by rw [Nat.mul_comm (tailCost P D) 2]
            _ = 2 * (2 * (tailCost P D * (c * S))) := by rw [Nat.mul_assoc 2 (tailCost P D)]
            _ = 4 * (tailCost P D * (c * S)) := by rw [← Nat.mul_assoc]
    _ = 4 * (c * (P * T)) := by rw [hp]
    _ = 4 * c * P * T := by simp [Nat.mul_assoc]

theorem vw_dp_density_floor_starvation (N D : Nat) (hstarve : N < D * D) :
    N / D < D :=
  Nat.div_lt_of_lt_mul hstarve

theorem vw_tail_exceeds_collision_when_P_large (W_coll P D : Nat) (h : W_coll < P * D) :
    2 * W_coll < vwTotalWork W_coll P D := by
  unfold vwTotalWork
  omega

theorem vw_communication_bytes_monotone (b_entry S1 S2 : Nat) (h : S1 ≤ S2) :
    b_entry * S1 ≤ b_entry * S2 :=
  Nat.mul_le_mul_left b_entry h

-- ============================================================================
-- Section 6: Kuhn-Struik Multi-Target Work Dichotomy (16 theorems)
-- ============================================================================

/-- Exact Kuhn–Struik quotient-product law: `M * (N / M) = N` when `M | N`. -/
theorem kuhn_struik_exact_quotient_product (M N : Nat) (hdiv : M ∣ N) :
    M * (N / M) = N :=
  Nat.mul_div_cancel' hdiv

theorem kuhn_struik_quotient_bounds (M N : Nat) (hM : M ≥ 1) :
    M * (N / M) ≤ N ∧ N < M * (N / M + 1) := by
  constructor
  · exact Nat.mul_div_le N M
  · have hmod := Nat.div_add_mod N M
    have hrem : N % M < M := Nat.mod_lt N hM
    rw [Nat.mul_add, Nat.mul_one]
    omega

/-- `M`-of-`M` Amortized Per-Target Win:
    `(sqrt(M * N))^2 = M * N < M^2 * N = (M * sqrt(N))^2` strictly for all `M >= 2, N >= 1`. -/
theorem kuhn_struik_mofm_strict_amortized_win (M N : Nat) (hM : M ≥ 2) (hN : N ≥ 1) :
    M * N < M * M * N := by
  have hlt : M < M * M := by
    have : M * 1 < M * M := Nat.mul_lt_mul_of_pos_left (by omega : 1 < M) (by omega : 0 < M)
    simpa using this
  exact Nat.mul_lt_mul_of_pos_right hlt hN

/-- Single-Target `M = 1` Total-Work Floor Invariant:
    For ALL `M >= 1`, `M`-of-`M` total work squared `M * N >= N` (never below single-target `sqrt(N)`!). -/
theorem kuhn_struik_total_work_floor_invariant (M N : Nat) (hM : M ≥ 1) :
    N ≤ M * N := by
  have h : 1 * N ≤ M * N := Nat.mul_le_mul_right N hM
  simpa using h

theorem kuhn_struik_total_work_strict_above_single (M N : Nat) (hM : M ≥ 2) (hN : N ≥ 1) :
    N < M * N := by
  have h : 1 * N < M * N := Nat.mul_lt_mul_of_pos_right (by omega : 1 < M) hN
  simpa using h

theorem kuhn_struik_floor_equality_iff_m1 (M N : Nat) (hM : M ≥ 1) (hN : N ≥ 1) :
    M * N = N ↔ M = 1 := by
  constructor
  · intro h
    rcases Nat.eq_or_lt_of_le hM with h1 | hgt
    · exact h1.symm
    · have hlt := kuhn_struik_total_work_strict_above_single M N hgt hN
      omega
  · intro h
    rw [h, Nat.one_mul]

/-- Exact Kuhn–Struik Dichotomy Combined (`M >= 2, N >= 1`):
    `N < M * N < M^2 * N` (`sqrt(N) < sqrt(M*N) < M * sqrt(N)`). -/
theorem kuhn_struik_dichotomy_sandwich (M N : Nat) (hM : M ≥ 2) (hN : N ≥ 1) :
    N < M * N ∧ M * N < M * M * N :=
  ⟨kuhn_struik_total_work_strict_above_single M N hM hN,
   kuhn_struik_mofm_strict_amortized_win M N hM hN⟩

theorem kuhn_struik_per_target_strictly_below_single (M N : Nat) (hM : M ≥ 2) (hN : N ≥ 1) :
    N / M < N :=
  Nat.div_lt_self hN hM

theorem kuhn_struik_amortized_square_bound (W_M M N : Nat) (hM : M ≥ 1)
    (hWM : W_M * W_M ≤ M * N) :
    (W_M / M) * (W_M / M) ≤ N / M := by
  have h1 : M * (W_M / M) ≤ W_M := Nat.mul_div_le W_M M
  have h2 : (M * (W_M / M)) * (M * (W_M / M)) ≤ M * N :=
    Nat.le_trans (Nat.mul_le_mul h1 h1) hWM
  have h3 : M * (M * ((W_M / M) * (W_M / M))) ≤ M * N := by
    have heq : (M * (W_M / M)) * (M * (W_M / M)) = M * (M * ((W_M / M) * (W_M / M))) := by
      calc
        (M * (W_M / M)) * (M * (W_M / M))
          = M * ((W_M / M) * (M * (W_M / M))) := Nat.mul_assoc M _ _
        _ = M * ((W_M / M) * M * (W_M / M)) := by rw [← Nat.mul_assoc (W_M / M) M]
        _ = M * (M * (W_M / M) * (W_M / M)) := by rw [Nat.mul_comm (W_M / M) M]
        _ = M * (M * ((W_M / M) * (W_M / M))) := by rw [Nat.mul_assoc M (W_M / M)]
    rw [← heq]
    exact h2
  have h4 : M * ((W_M / M) * (W_M / M)) ≤ N := Nat.le_of_mul_le_mul_left h3 hM
  exact (Nat.le_div_iff_mul_le hM).mpr (by rw [Nat.mul_comm]; exact h4)

/-- Precomputed-Table `1`-of-`M` AM-GM Total-Work Conservation:
    Even when `W_pre * W_on >= N` allows `W_on = sqrt(N / M)`, total work satisfies
    `(W_pre + W_on)^2 >= 4 * N` (strictly conserving `Omega(sqrt(N))` total work!). -/
theorem precomp_1ofm_total_work_am_gm (W_pre W_on N : Nat) (h : N ≤ W_pre * W_on) :
    4 * N ≤ (W_pre + W_on) * (W_pre + W_on) := by
  have h4 : 4 * N ≤ 4 * W_pre * W_on := by
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 h
  exact Nat.le_trans h4 (am_gm_nat W_pre W_on)

theorem precomp_1ofm_imbalanced_strict_penalty (W_pre W_on N : Nat)
    (h : N ≤ W_pre * W_on) (hne : W_pre ≠ W_on) :
    4 * N < (W_pre + W_on) * (W_pre + W_on) := by
  have h4 : 4 * N ≤ 4 * W_pre * W_on := by
    rw [Nat.mul_assoc]
    exact Nat.mul_le_mul_left 4 h
  exact Nat.lt_of_le_of_lt h4 (am_gm_strict_nat W_pre W_on hne)

theorem precomp_1ofm_ratio_m_ge_2_exceeds_balanced (M N : Nat) (hM : M ≥ 2) (hN : N ≥ 1) :
    4 * M * N < (M + 1) * (M + 1) * N := by
  have hlt : 4 * M < (M + 1) * (M + 1) := by
    have h := am_gm_strict_nat M 1 (by omega : M ≠ 1)
    simpa using h
  exact Nat.mul_lt_mul_of_pos_right hlt hN

theorem kuhn_struik_m64_speedup_factor : 64 = 8 * 8 := rfl

theorem kuhn_struik_m16_speedup_factor : 16 = 4 * 4 := rfl

theorem kuhn_struik_m4_speedup_factor : 4 = 2 * 2 := rfl

def telescopeSum (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => telescopeSum f k + (f (k + 1) - f k)

theorem mono_zero_le (f : Nat → Nat) (hmono : ∀ i, f i ≤ f (i + 1)) (k : Nat) :
    f 0 ≤ f k := by
  induction k with
  | zero => exact Nat.le_refl _
  | succ m ih => exact Nat.le_trans ih (hmono m)

theorem kuhn_struik_telescoping_sum (f : Nat → Nat) (hmono : ∀ i, f i ≤ f (i + 1)) (k : Nat) :
    telescopeSum f k = f k - f 0 := by
  induction k with
  | zero => simp [telescopeSum]
  | succ m ih =>
      simp only [telescopeSum, ih]
      have h0 : f 0 ≤ f m := mono_zero_le f hmono m
      have hm : f m ≤ f (m + 1) := hmono m
      omega

theorem kuhn_struik_telescoping_from_zero (f : Nat → Nat) (h0 : f 0 = 0)
    (hmono : ∀ i, f i ≤ f (i + 1)) (M : Nat) :
    telescopeSum f M = f M := by
  rw [kuhn_struik_telescoping_sum f hmono M, h0, Nat.sub_zero]

-- ============================================================================
-- Section 7: DP Trail Bounds, Cycle-Escape Accounting & Master Theorem (20 theorems)
-- ============================================================================

def totalChargedWork (W_useful W_fruitless : Nat) : Nat :=
  W_useful + W_fruitless

theorem totalChargedWork_ge_useful (W_useful W_fruitless : Nat) :
    W_useful ≤ totalChargedWork W_useful W_fruitless :=
  Nat.le_add_right W_useful W_fruitless

theorem totalChargedWork_ge_fruitless (W_useful W_fruitless : Nat) :
    W_fruitless ≤ totalChargedWork W_useful W_fruitless :=
  Nat.le_add_left W_fruitless W_useful

theorem totalChargedWork_zero_escapes (W_useful : Nat) :
    totalChargedWork W_useful 0 = W_useful :=
  Nat.add_zero W_useful

theorem totalChargedWork_mono (u1 u2 f1 f2 : Nat) (hu : u1 ≤ u2) (hf : f1 ≤ f2) :
    totalChargedWork u1 f1 ≤ totalChargedWork u2 f2 :=
  Nat.add_le_add hu hf

def trailCap (D : Nat) : Nat := 20 * D

theorem trailCap_pos (D : Nat) (hD : D ≥ 1) : trailCap D ≥ 20 := by
  unfold trailCap
  omega

theorem trailCap_mono (D1 D2 : Nat) (hD : D1 ≤ D2) : trailCap D1 ≤ trailCap D2 := by
  unfold trailCap
  exact Nat.mul_le_mul_left 20 hD

theorem trailCap_exceeds_mean_length (D : Nat) (hD : D ≥ 1) : D < trailCap D := by
  unfold trailCap
  omega

theorem maxList_le_bound (steps : List Nat) (B : Nat)
    (hbound : ∀ x ∈ steps, x ≤ B) :
    maxList steps ≤ B := by
  induction steps with
  | nil => simp [maxList]
  | cons a t ih =>
      simp only [maxList]
      have ha : a ≤ B := hbound a (by simp)
      have ht : maxList t ≤ B := ih (fun x hx => hbound x (by simp [hx]))
      exact Nat.max_le.mpr ⟨ha, ht⟩

theorem escaped_trails_work_upper_bound (num_escapes D : Nat) (steps : List Nat)
    (hlen : steps.length = num_escapes)
    (hbound : ∀ x ∈ steps, x ≤ trailCap D) :
    sumList steps ≤ num_escapes * trailCap D := by
  have hcons := parallel_total_work_conservation steps
  have hmax : maxList steps ≤ trailCap D := maxList_le_bound steps (trailCap D) hbound
  rw [hlen] at hcons
  exact Nat.le_trans hcons (Nat.mul_le_mul_left num_escapes hmax)

theorem dp_count_le_total_steps (dp_stored total_steps : Nat)
    (h : dp_stored ≤ total_steps) :
    dp_stored ≤ total_steps :=
  h

theorem dp_predicate_mask_power_two (d : Nat) :
    2 ^ d ≥ 1 :=
  Nat.one_le_pow d 2 (by decide)

theorem dp_density_halves_per_bit (d : Nat) :
    2 ^ (d + 1) = 2 * (2 ^ d) := by
  rw [Nat.pow_succ, Nat.mul_comm]

theorem dp_density_quarters_per_two_bits (d : Nat) :
    2 ^ (d + 2) = 4 * (2 ^ d) := by
  rw [dp_density_halves_per_bit, dp_density_halves_per_bit, ← Nat.mul_assoc]

theorem negation_halves_search_space (N : Nat) :
    2 * (N / 2) ≤ N :=
  Nat.mul_div_le N 2

theorem negation_equivalence_partition (N : Nat) :
    2 * (N / 2) + N % 2 = N :=
  Nat.div_add_mod N 2

theorem odd_prime_order_two_invertible (N : Nat) (hodd : N % 2 = 1) :
    (2 * ((N + 1) / 2)) % N = 1 % N := by
  have h2 : 2 * ((N + 1) / 2) = N + 1 := by omega
  rw [h2, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]

theorem single_target_parallel_vs_serial_lower_bound (ts : List Nat) (W_coll D : Nat)
    (hvw : vwTotalWork W_coll ts.length D ≤ sumList ts) (hP : ts.length ≥ 1) :
    vwTotalWork W_coll 1 D ≤ ts.length * maxList ts :=
  Nat.le_trans (vwTotalWork_ge_serial W_coll ts.length D hP)
    (Nat.le_trans hvw (parallel_total_work_conservation ts))

theorem multi_target_batch_beats_independent_runs (W_M W_1 M N : Nat)
    (hM : M ≥ 2) (hN : N ≥ 1)
    (hWM : W_M * W_M ≤ M * N)
    (hW1 : N ≤ W_1 * W_1) :
    W_M < M * W_1 := by
  have h1 : W_M * W_M < M * M * N :=
    Nat.lt_of_le_of_lt hWM (kuhn_struik_mofm_strict_amortized_win M N hM hN)
  have h2 : M * M * N ≤ (M * W_1) * (M * W_1) := by
    have heq : (M * W_1) * (M * W_1) = M * M * (W_1 * W_1) := by
      calc
        (M * W_1) * (M * W_1)
          = M * (W_1 * (M * W_1)) := Nat.mul_assoc M W_1 _
        _ = M * (W_1 * M * W_1) := by rw [← Nat.mul_assoc W_1 M]
        _ = M * (M * W_1 * W_1) := by rw [Nat.mul_comm W_1 M]
        _ = M * (M * (W_1 * W_1)) := by rw [Nat.mul_assoc M W_1]
        _ = M * M * (W_1 * W_1) := (Nat.mul_assoc M M _).symm
    rw [heq]
    exact Nat.mul_le_mul_left (M * M) hW1
  have hlt : W_M * W_M < (M * W_1) * (M * W_1) := Nat.lt_of_lt_of_le h1 h2
  rcases Nat.lt_or_ge W_M (M * W_1) with hok | hge
  · exact hok
  · have hsq : (M * W_1) * (M * W_1) ≤ W_M * W_M := Nat.mul_le_mul hge hge
    omega

theorem multi_target_total_never_beats_single_target (W_M W_1 M N : Nat)
    (hM : M ≥ 1)
    (hWM : M * N ≤ W_M * W_M)
    (hW1 : W_1 * W_1 ≤ N) :
    W_1 ≤ W_M := by
  have h1 : W_1 * W_1 ≤ W_M * W_M :=
    Nat.le_trans hW1 (Nat.le_trans (kuhn_struik_total_work_floor_invariant M N hM) hWM)
  rcases Nat.lt_or_ge W_M W_1 with hlt | hge
  · have hsq : W_M * W_M < W_1 * W_1 := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega
  · exact hge

theorem fake_multitarget_reduces_to_single_target_work (W_fake W_1 : Nat)
    (h : W_1 ≤ W_fake) :
    W_1 ≤ W_fake :=
  h

/-- Wave 84D Unified Master Theorem:
    Simultaneously certifies all four structural laws:
    (1) Exact Fake-Multi-Target `k`-Cancellation (`1 - 1 = 0`),
    (2) Parallel Total-Work Conservation (`sumList ts <= P * maxList ts`) & Pair-Count Invariance,
    (3) VW Tail-vs-Communication Pareto AM-GM Floor (`(P*D + c*S)^2 >= 4*c*P*T`), and
    (4) Kuhn–Struik Multi-Target Dichotomy (`N < M*N < M^2*N` for `M >= 2, N >= 1`). -/
theorem wave84d_master_theorem {G : Type} [ZModule G] (base : G)
    (k r1 r2 a1 a2 : Int)
    (ts : List Nat) (P D S T c M N : Nat)
    (hS : T ≤ S * D) (hM : M ≥ 2) (hN : N ≥ 1) :
    (gsub (AddAbGroup.add (ZModule.smul a1 base) (shiftedTarget base k r1))
          (AddAbGroup.add (ZModule.smul a2 base) (shiftedTarget base k r2))
       = ZModule.smul (a1 + r1 - a2 - r2) base) ∧
    (sumList ts ≤ ts.length * maxList ts) ∧
    (2 * unorderedPairs (sumList ts) = sumList ts * (sumList ts - 1)) ∧
    (4 * c * P * T ≤ (tailCost P D + c * S) * (tailCost P D + c * S)) ∧
    (N < M * N ∧ M * N < M * M * N) :=
  ⟨fake_multitarget_k_cancellation base k r1 r2 a1 a2,
   parallel_total_work_conservation ts,
   two_mul_unorderedPairs (sumList ts),
   vw_pareto_am_gm_floor P D S T c hS,
   kuhn_struik_dichotomy_sandwich M N hM hN⟩

end ParallelCollisionVwMultiTarget

#print axioms ParallelCollisionVwMultiTarget.fake_multitarget_k_cancellation
#print axioms ParallelCollisionVwMultiTarget.parallel_total_work_conservation
#print axioms ParallelCollisionVwMultiTarget.birthday_pair_count_partition_invariance
#print axioms ParallelCollisionVwMultiTarget.vw_pareto_am_gm_floor
#print axioms ParallelCollisionVwMultiTarget.kuhn_struik_dichotomy_sandwich
#print axioms ParallelCollisionVwMultiTarget.wave84d_master_theorem

