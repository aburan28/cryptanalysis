/-
  VeluChainTower.lean
  Experiment: B5-A5-VELU-V64-AND-CHAINED-XDBL-20261221
  Zero-dependency core Lean 4 formalization (`leanprover/lean4:v4.34.1`, no Mathlib, 0 sorry):
    (a) Shifted Velu 2-isogeny step `x' * x = x^2 + A * x + B` degree-doubling recursion:
        both formal degree recurrence (`deg(P_{k+1}) = 2 * deg(P_k)`, `deg(P_6) = 64`) and
        explicit univariate polynomial homogenization `(U_k(u), Z_k(u))` proving `P_k(u) = U_k(u) - c * Z_k(u)`
        is monic of exact degree `2^k` (`64` at `k = 6`).
    (b) Exact algebraic zero-set equivalence over any commutative field `F` between the `k`-step
        auxiliary chain equations `u_{j+1} * u_j - (u_j^2 + A_j * u_j + B_j) = 0` (`j = 0..k-1`, `u_k = c_k`)
        and the eliminated univariate kernel polynomial `P_k(u_0) = 0` whenever intermediate denominators
        are nonzero (`Z_k(u_0) != 0`), together with automatic non-vanishing `u_j != 0` whenever `B_j != 0`.
    (c) Distinguished-point (DP) bit-weight `w` invariance of the per-step collision-to-relation ratio:
        `(1 / 2^w)` cancels identically between walk DP sampling rate `1 / 2^w` and batch/segment
        amortization `2^w` for all `w : Nat`.
-/

namespace VeluChainTower

/-! ## Section 1: Shifted Velu 2-Isogeny Degree-Doubling Recursion (Formal & Explicit Polynomials) -/

/-- Formal degree of the eliminated univariate polynomial after `k` shifted 2-isogeny steps. -/
def veluElimDeg : Nat → Nat
  | 0 => 1
  | k + 1 => 2 * veluElimDeg k

theorem veluElimDeg_succ (k : Nat) : veluElimDeg (k + 1) = 2 * veluElimDeg k := rfl

theorem veluElimDeg_eq_pow2 : ∀ k : Nat, veluElimDeg k = 2 ^ k
  | 0 => rfl
  | k + 1 => by
      rw [veluElimDeg_succ, veluElimDeg_eq_pow2 k, Nat.pow_succ, Nat.mul_comm]

theorem veluElimDeg_pos (k : Nat) : 0 < veluElimDeg k := by
  induction k with
  | zero => decide
  | succ k ih =>
      rw [veluElimDeg_succ]
      omega

theorem veluElimDeg_three : veluElimDeg 3 = 8 := rfl
theorem veluElimDeg_four  : veluElimDeg 4 = 16 := rfl
theorem veluElimDeg_five  : veluElimDeg 5 = 32 := rfl
theorem veluElimDeg_six   : veluElimDeg 6 = 64 := rfl

/-- Explicit univariate polynomials over `Int` stored as ascending coefficient lists `[a_0, a_1, ..., a_d]`. -/
abbrev PolyZ := List Int

def polyAdd : PolyZ → PolyZ → PolyZ
  | [], qs => qs
  | ps, [] => ps
  | p :: ps, q :: qs => (p + q) :: polyAdd ps qs

def polyScale (c : Int) : PolyZ → PolyZ
  | [] => []
  | p :: ps => (c * p) :: polyScale c ps

def polyMul : PolyZ → PolyZ → PolyZ
  | [], _ => []
  | p :: ps, qs => polyAdd (polyScale p qs) (0 :: polyMul ps qs)

/-- Polynomial degree (`length - 1` for non-empty normalized coefficient lists). -/
def polyDeg (p : PolyZ) : Nat := p.length - 1

theorem polyAdd_length_eq_left : ∀ (p q : PolyZ), q.length < p.length → (polyAdd p q).length = p.length
  | [], _, h => absurd h (Nat.not_lt_zero _)
  | _ :: _, [], _ => rfl
  | _ :: ps, _ :: qs, h => by
      simp only [polyAdd, List.length_cons] at h ⊢
      rw [polyAdd_length_eq_left ps qs (Nat.lt_of_succ_lt_succ h)]

theorem polyAdd_length_eq_right : ∀ (p q : PolyZ), p.length < q.length → (polyAdd p q).length = q.length
  | [], _ :: _, _ => rfl
  | _, [], h => absurd h (Nat.not_lt_zero _)
  | _ :: ps, _ :: qs, h => by
      simp only [polyAdd, List.length_cons] at h ⊢
      rw [polyAdd_length_eq_right ps qs (Nat.lt_of_succ_lt_succ h)]

theorem polyAdd_length_le : ∀ (p q : PolyZ) (n : Nat),
    p.length ≤ n → q.length ≤ n → (polyAdd p q).length ≤ n
  | [], _, _, _, hq => hq
  | _ :: _, [], _, hp, _ => hp
  | _ :: _, _ :: _, 0, hp, _ => absurd hp (Nat.not_succ_le_zero _)
  | _ :: ps, _ :: qs, n + 1, hp, hq => by
      simp only [polyAdd, List.length_cons] at hp hq ⊢
      exact Nat.succ_le_succ
        (polyAdd_length_le ps qs n (Nat.le_of_succ_le_succ hp) (Nat.le_of_succ_le_succ hq))

theorem polyScale_length (c : Int) : ∀ (p : PolyZ), (polyScale c p).length = p.length
  | [] => rfl
  | _ :: ps => by simp [polyScale, polyScale_length c ps]

theorem polyScale_one : ∀ (p : PolyZ), polyScale 1 p = p
  | [] => rfl
  | _ :: xs => by simp [polyScale, Int.one_mul, polyScale_one xs]

theorem polyAdd_getLast_of_gt : ∀ (p q : PolyZ),
    q.length < p.length → (polyAdd p q).getLast? = p.getLast?
  | [], _, h => absurd h (Nat.not_lt_zero _)
  | _ :: _, [], _ => rfl
  | _ :: ps, _ :: qs, h => by
      simp only [polyAdd, List.length_cons] at h ⊢
      have hlt : qs.length < ps.length := Nat.lt_of_succ_lt_succ h
      have hlen : (polyAdd ps qs).length = ps.length := polyAdd_length_eq_left ps qs hlt
      have hne : polyAdd ps qs ≠ [] := by
        intro heq
        rw [heq] at hlen
        simp at hlen
        omega
      have hpne : ps ≠ [] := by
        intro heq
        rw [heq] at hlt
        exact Nat.not_lt_zero _ hlt
      rw [List.getLast?_cons_of_ne_nil hne, List.getLast?_cons_of_ne_nil hpne]
      exact polyAdd_getLast_of_gt ps qs hlt

theorem polyAdd_getLast_of_gt_right : ∀ (p q : PolyZ),
    p.length < q.length → (polyAdd p q).getLast? = q.getLast?
  | [], _ :: _, _ => rfl
  | _, [], h => absurd h (Nat.not_lt_zero _)
  | _ :: ps, _ :: qs, h => by
      simp only [polyAdd, List.length_cons] at h ⊢
      have hlt : ps.length < qs.length := Nat.lt_of_succ_lt_succ h
      have hlen : (polyAdd ps qs).length = qs.length := polyAdd_length_eq_right ps qs hlt
      have hne : polyAdd ps qs ≠ [] := by
        intro heq
        rw [heq] at hlen
        simp at hlen
        omega
      have hqne : qs ≠ [] := by
        intro heq
        rw [heq] at hlt
        exact Nat.not_lt_zero _ hlt
      rw [List.getLast?_cons_of_ne_nil hne, List.getLast?_cons_of_ne_nil hqne]
      exact polyAdd_getLast_of_gt_right ps qs hlt

/-- Multiplying two monic polynomials preserves monicity and adds degrees (`length = len1 + len2 - 1`). -/
theorem polyMul_monic : ∀ (p q : PolyZ),
    0 < p.length → p.getLast? = some 1 →
    0 < q.length → q.getLast? = some 1 →
    (polyMul p q).length = p.length + q.length - 1 ∧ (polyMul p q).getLast? = some 1
  | [], _, hp, _, _, _ => absurd hp (Nat.lt_irrefl 0)
  | [a], q, _, hlast_p, hq_pos, hlast_q => by
      simp at hlast_p
      subst hlast_p
      have hmul : polyMul [1] q = polyAdd (polyScale 1 q) [0] := rfl
      rw [hmul, polyScale_one]
      cases q with
      | nil => exact absurd hq_pos (Nat.lt_irrefl 0)
      | cons q0 qs =>
          cases qs with
          | nil =>
              simp at hlast_q
              subst hlast_q
              decide
          | cons q1 qs1 =>
              have hlt : ([0] : PolyZ).length < (q0 :: q1 :: qs1).length := by simp
              refine ⟨?_, ?_⟩
              · rw [polyAdd_length_eq_left _ _ hlt]; simp
              · rw [polyAdd_getLast_of_gt _ _ hlt]; exact hlast_q
  | a :: b :: ps, q, _, hlast_p, hq_pos, hlast_q => by
      have hp_tail_pos : 0 < (b :: ps).length := by simp
      have hp_tail_last : (b :: ps).getLast? = some 1 := by
        rw [List.getLast?_cons_of_ne_nil (by simp)] at hlast_p
        exact hlast_p
      obtain ⟨ih_len, ih_last⟩ := polyMul_monic (b :: ps) q hp_tail_pos hp_tail_last hq_pos hlast_q
      have hstep : polyMul (a :: b :: ps) q = polyAdd (polyScale a q) (0 :: polyMul (b :: ps) q) := rfl
      rw [hstep]
      have hlt : (polyScale a q).length < (0 :: polyMul (b :: ps) q).length := by
        rw [polyScale_length]
        simp only [List.length_cons] at ih_len ⊢
        omega
      refine ⟨?_, ?_⟩
      · rw [polyAdd_length_eq_right _ _ hlt]
        simp only [List.length_cons] at ih_len ⊢
        omega
      · rw [polyAdd_getLast_of_gt_right _ _ hlt]
        have hne : polyMul (b :: ps) q ≠ [] := by
          intro heq
          rw [heq] at ih_len
          simp at ih_len
          omega
        rw [List.getLast?_cons_of_ne_nil hne]
        exact ih_last

/-- Projective homogenized Velu step `(U, Z) -> (U^2 + A*U*Z + B*Z^2, U*Z)` for `u' * u = u^2 + A*u + B`. -/
def veluHomStepPoly (A B : Int) (UZ : PolyZ × PolyZ) : PolyZ × PolyZ :=
  let U := UZ.1
  let Z := UZ.2
  let U2 := polyMul U U
  let UZ_prod := polyMul U Z
  let Z2 := polyMul Z Z
  let U_next := polyAdd U2 (polyAdd (polyScale A UZ_prod) (polyScale B Z2))
  (U_next, UZ_prod)

def veluHomTowerPoly : List (Int × Int) → PolyZ × PolyZ
  | [] => ([0, 1], [1])
  | (A, B) :: rest => veluHomStepPoly A B (veluHomTowerPoly rest)

/-- Eliminated univariate polynomial `P_k(u) = U_k(u) - c_k * Z_k(u)` after `k = steps.length` steps. -/
def veluElimPolyZ (steps : List (Int × Int)) (c_k : Int) : PolyZ :=
  let UZ := veluHomTowerPoly steps
  polyAdd UZ.1 (polyScale (-c_k) UZ.2)

/-- Single-step degree-doubling invariant:
    if `U` is monic of degree `d` (`length = d + 1`) and `Z` is monic of degree `d - 1` (`length = d`),
    then `U_next` is monic of degree `2 * d` (`length = 2 * d + 1`) and `Z_next` is monic of degree `2 * d - 1` (`length = 2 * d`). -/
theorem veluHomStepPoly_degree_double (A B : Int) (d : Nat) (hd : 0 < d) (U Z : PolyZ)
    (hU_len : U.length = d + 1) (hU_monic : U.getLast? = some 1)
    (hZ_len : Z.length = d) (hZ_monic : Z.getLast? = some 1) :
    let next := veluHomStepPoly A B (U, Z)
    next.1.length = 2 * d + 1 ∧ next.1.getLast? = some 1 ∧
    next.2.length = 2 * d ∧ next.2.getLast? = some 1 := by
  dsimp [veluHomStepPoly]
  have hU_pos : 0 < U.length := by omega
  have hZ_pos : 0 < Z.length := by omega
  obtain ⟨hU2_len, hU2_last⟩ := polyMul_monic U U hU_pos hU_monic hU_pos hU_monic
  obtain ⟨hUZ_len, hUZ_last⟩ := polyMul_monic U Z hU_pos hU_monic hZ_pos hZ_monic
  obtain ⟨hZ2_len, _⟩ := polyMul_monic Z Z hZ_pos hZ_monic hZ_pos hZ_monic
  have htail_len : (polyAdd (polyScale A (polyMul U Z)) (polyScale B (polyMul Z Z))).length ≤ 2 * d := by
    apply polyAdd_length_le
    · rw [polyScale_length]; omega
    · rw [polyScale_length]; omega
  have hU2_exact : (polyMul U U).length = 2 * d + 1 := by omega
  have hUZ_exact : (polyMul U Z).length = 2 * d := by omega
  have hlt : (polyAdd (polyScale A (polyMul U Z)) (polyScale B (polyMul Z Z))).length < (polyMul U U).length := by
    omega
  refine ⟨?_, ?_, hUZ_exact, hUZ_last⟩
  · rw [polyAdd_length_eq_left _ _ hlt, hU2_exact]
  · rw [polyAdd_getLast_of_gt _ _ hlt]; exact hU2_last

theorem veluHomTowerPoly_invariant : ∀ (steps : List (Int × Int)),
    let UZ := veluHomTowerPoly steps
    let d := veluElimDeg steps.length
    UZ.1.length = d + 1 ∧ UZ.1.getLast? = some 1 ∧
    UZ.2.length = d ∧ UZ.2.getLast? = some 1
  | [] => by decide
  | (A, B) :: rest => by
      dsimp [veluHomTowerPoly]
      obtain ⟨h1, h2, h3, h4⟩ := veluHomTowerPoly_invariant rest
      have hd_pos : 0 < veluElimDeg rest.length := veluElimDeg_pos rest.length
      exact veluHomStepPoly_degree_double A B (veluElimDeg rest.length) hd_pos _ _ h1 h2 h3 h4

/-- Main Theorem (a1): For any `k`-step shifted Velu tower, the eliminated univariate polynomial
    `P_k(u) = veluElimPolyZ steps c_k` is monic of exact degree `veluElimDeg k = 2^k`. -/
theorem veluElimPolyZ_deg (steps : List (Int × Int)) (c_k : Int) :
    polyDeg (veluElimPolyZ steps c_k) = veluElimDeg steps.length ∧
    (veluElimPolyZ steps c_k).getLast? = some 1 := by
  dsimp [veluElimPolyZ, polyDeg]
  obtain ⟨hU_len, hU_last, hZ_len, _⟩ := veluHomTowerPoly_invariant steps
  have hlt : (polyScale (-c_k) (veluHomTowerPoly steps).2).length < (veluHomTowerPoly steps).1.length := by
    rw [polyScale_length]; omega
  refine ⟨?_, ?_⟩
  · rw [polyAdd_length_eq_left _ _ hlt]; omega
  · rw [polyAdd_getLast_of_gt _ _ hlt]; exact hU_last

/-- Main Theorem (a2): One additional shifted Velu step doubles the eliminated univariate polynomial degree:
    `deg(P_{k+1}) = 2 * deg(P_k)`. -/
theorem veluElimPolyZ_deg_double (A B : Int) (steps : List (Int × Int)) (c_next c_prev : Int) :
    polyDeg (veluElimPolyZ ((A, B) :: steps) c_next) = 2 * polyDeg (veluElimPolyZ steps c_prev) := by
  rw [(veluElimPolyZ_deg ((A, B) :: steps) c_next).1, (veluElimPolyZ_deg steps c_prev).1]
  rfl

/-- Main Theorem (a3): Every 6-step shifted Velu 2-isogeny tower has exact eliminated polynomial degree 64. -/
theorem veluElimPolyZ_deg_six (s1 s2 s3 s4 s5 s6 : Int × Int) (c6 : Int) :
    polyDeg (veluElimPolyZ [s1, s2, s3, s4, s5, s6] c6) = 64 := by
  rw [(veluElimPolyZ_deg [s1, s2, s3, s4, s5, s6] c6).1]
  rfl


/-! ## Section 2: Exact Algebraic Zero-Set Equivalence Over Any Commutative Field -/

/-- Self-contained commutative field interface in zero-dependency core Lean 4. -/
structure CommField (F : Type) where
  zero : F
  one : F
  add : F → F → F
  mul : F → F → F
  neg : F → F
  inv : F → F
  zero_ne_one : zero ≠ one
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  mul_inv_cancel : ∀ a, a ≠ zero → mul a (inv a) = one
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)

namespace CommField

def sub {F : Type} (K : CommField F) (a b : F) : F := K.add a (K.neg b)

theorem add_zero {F : Type} (K : CommField F) (a : F) : K.add a K.zero = a := by
  rw [K.add_comm, K.zero_add]

theorem add_right_neg {F : Type} (K : CommField F) (a : F) : K.add a (K.neg a) = K.zero := by
  rw [K.add_comm, K.add_left_neg]

theorem sub_eq_zero_iff {F : Type} (K : CommField F) (a b : F) : sub K a b = K.zero ↔ a = b := by
  constructor
  · intro h
    dsimp [sub] at h
    have h1 : K.add (K.add a (K.neg b)) b = K.add K.zero b := congrArg (fun x => K.add x b) h
    rw [K.add_assoc, K.add_left_neg, add_zero K, K.zero_add] at h1
    exact h1
  · intro h
    subst h
    exact add_right_neg K a

theorem mul_zero {F : Type} (K : CommField F) (a : F) : K.mul a K.zero = K.zero := by
  have h1 : K.mul a (K.add K.zero K.zero) = K.add (K.mul a K.zero) (K.mul a K.zero) :=
    K.left_distrib a K.zero K.zero
  rw [K.zero_add] at h1
  have h2 : K.add (K.mul a K.zero) (K.neg (K.mul a K.zero)) =
      K.add (K.add (K.mul a K.zero) (K.mul a K.zero)) (K.neg (K.mul a K.zero)) :=
    congrArg (fun x => K.add x (K.neg (K.mul a K.zero))) h1
  rw [add_right_neg K, K.add_assoc, add_right_neg K, add_zero K] at h2
  exact h2.symm

theorem zero_mul {F : Type} (K : CommField F) (a : F) : K.mul K.zero a = K.zero := by
  rw [K.mul_comm, mul_zero K]

theorem mul_one {F : Type} (K : CommField F) (a : F) : K.mul a K.one = a := by
  rw [K.mul_comm, K.one_mul]

theorem right_distrib {F : Type} (K : CommField F) (a b c : F) :
    K.mul (K.add a b) c = K.add (K.mul a c) (K.mul b c) := by
  rw [K.mul_comm, K.left_distrib, K.mul_comm c a, K.mul_comm c b]

theorem mul_ne_zero {F : Type} (K : CommField F) {a b : F} (ha : a ≠ K.zero) (hb : b ≠ K.zero) :
    K.mul a b ≠ K.zero := by
  intro hab
  have h1 : K.mul (K.mul a b) (K.inv b) = K.mul K.zero (K.inv b) :=
    congrArg (fun x => K.mul x (K.inv b)) hab
  rw [K.mul_assoc a b (K.inv b), K.mul_inv_cancel b hb, mul_one K, zero_mul K] at h1
  exact ha h1

theorem mul_right_cancel {F : Type} (K : CommField F) {x y c : F} (hc : c ≠ K.zero)
    (h : K.mul x c = K.mul y c) : x = y := by
  have h1 : K.mul (K.mul x c) (K.inv c) = K.mul (K.mul y c) (K.inv c) :=
    congrArg (fun w => K.mul w (K.inv c)) h
  rw [K.mul_assoc x c (K.inv c), K.mul_assoc y c (K.inv c), K.mul_inv_cancel c hc,
      mul_one K, mul_one K] at h1
  exact h1

theorem div_eq_iff {F : Type} (K : CommField F) {a b c : F} (hb : b ≠ K.zero) :
    K.mul a (K.inv b) = c ↔ a = K.mul c b := by
  constructor
  · intro h
    have h1 : K.mul (K.mul a (K.inv b)) b = K.mul c b := congrArg (fun x => K.mul x b) h
    rw [K.mul_assoc, K.mul_comm (K.inv b) b, K.mul_inv_cancel b hb, mul_one K] at h1
    exact h1
  · intro h
    subst h
    rw [K.mul_assoc, K.mul_inv_cancel b hb, mul_one K]

/-- One quadratic shifted Velu 2-isogeny step equation:
    `u_next * u - (u^2 + A * u + B) = 0`. -/
def VeluStepEq {F : Type} (K : CommField F) (A B u u_next : F) : Prop :=
  sub K (K.mul u_next u) (K.add (K.add (K.mul u u) (K.mul A u)) B) = K.zero

/-- Automatic denominator non-vanishing: whenever `B != 0`, NO solution in `F` to the quadratic
    step equation `u_next * u - (u^2 + A * u + B) = 0` can have `u = 0`. -/
theorem veluStep_denom_nonzero {F : Type} (K : CommField F) {A B u u_next : F} (hB : B ≠ K.zero)
    (heq : VeluStepEq K A B u u_next) : u ≠ K.zero := by
  intro hu
  rw [VeluStepEq, sub_eq_zero_iff K] at heq
  rw [hu, mul_zero K, mul_zero K, mul_zero K, K.zero_add, K.zero_add] at heq
  exact hB heq.symm

/-- Inductive `k`-step auxiliary chain ideal relation starting at `u_0`, stepping through
    `(A_0, B_0) :: ... :: (A_{k-1}, B_{k-1})`, and terminating at `c_k`, with nonzero intermediate denominators. -/
def VeluAuxChain {F : Type} (K : CommField F) : List (F × F) → F → F → Prop
  | [], c_k, u_0 => u_0 = c_k
  | (A, B) :: rest, c_k, u_0 =>
      u_0 ≠ K.zero ∧ ∃ u_1 : F, VeluStepEq K A B u_0 u_1 ∧ VeluAuxChain K rest c_k u_1

/-- Same `k`-step auxiliary chain ideal WITHOUT assuming `u_j != 0` up front (proved equivalent when `B_j != 0`). -/
def VeluAuxChainRaw {F : Type} (K : CommField F) : List (F × F) → F → F → Prop
  | [], c_k, u_0 => u_0 = c_k
  | (A, B) :: rest, c_k, u_0 =>
      ∃ u_1 : F, VeluStepEq K A B u_0 u_1 ∧ VeluAuxChainRaw K rest c_k u_1

def AllBNonzero {F : Type} (K : CommField F) : List (F × F) → Prop
  | [] => True
  | (_, B) :: rest => B ≠ K.zero ∧ AllBNonzero K rest

/-- Theorem (b0): When `B_j != 0` for all `j`, the raw auxiliary polynomial ideal automatically enforces
    nonzero denominators `u_j != 0` at every intermediate step. -/
theorem veluAuxChainRaw_iff_veluAuxChain {F : Type} (K : CommField F) :
    ∀ (steps : List (F × F)) (c_k u_0 : F),
      AllBNonzero K steps → (VeluAuxChainRaw K steps c_k u_0 ↔ VeluAuxChain K steps c_k u_0)
  | [], _, _, _ => Iff.rfl
  | (A, B) :: rest, c_k, u_0, ⟨hB, hrest⟩ => by
      dsimp [VeluAuxChainRaw, VeluAuxChain]
      constructor
      · rintro ⟨u_1, hstep, hraw⟩
        refine ⟨veluStep_denom_nonzero K hB hstep, u_1, hstep, ?_⟩
        exact (veluAuxChainRaw_iff_veluAuxChain K rest c_k u_1 hrest).mp hraw
      · rintro ⟨_, u_1, hstep, hchain⟩
        refine ⟨u_1, hstep, ?_⟩
        exact (veluAuxChainRaw_iff_veluAuxChain K rest c_k u_1 hrest).mpr hchain

/-- Forward projective homogenized polynomial evaluator `(U_j, Z_j)` over `K`:
    starts at `(U_0, Z_0) = (u_0, 1)` and iterates
    `U_{j+1} = U_j^2 + A_j * U_j * Z_j + B_j * Z_j^2`, `Z_{j+1} = U_j * Z_j`. -/
def evalHomChain {F : Type} (K : CommField F) : List (F × F) → F → F → F × F
  | [], U, Z => (U, Z)
  | (A, B) :: rest, U, Z =>
      let U2 := K.mul U U
      let UZ := K.mul U Z
      let Z2 := K.mul Z Z
      let U_next := K.add (K.add U2 (K.mul A UZ)) (K.mul B Z2)
      let Z_next := UZ
      evalHomChain K rest U_next Z_next

/-- Eliminated univariate kernel polynomial value `P_k(u_0) = U_k(u_0, 1) - c_k * Z_k(u_0, 1)`. -/
def evalElimKernelPoly {F : Type} (K : CommField F) (steps : List (F × F)) (c_k u_0 : F) : F :=
  let UZ := evalHomChain K steps u_0 K.one
  sub K UZ.1 (K.mul c_k UZ.2)

/-- Eliminated denominator polynomial value `Z_k(u_0, 1)` (product of intermediate numerator factors). -/
def evalElimDenomPoly {F : Type} (K : CommField F) (steps : List (F × F)) (u_0 : F) : F :=
  (evalHomChain K steps u_0 K.one).2

/-- Key scaling lemma: projective homogenization `(U, Z)` satisfies the exact single-step Velu relation. -/
theorem step_hom_ratio {F : Type} (K : CommField F) {A B U Z : F} (hU : U ≠ K.zero) (hZ : Z ≠ K.zero) :
    let u := K.mul U (K.inv Z)
    let U_next := K.add (K.add (K.mul U U) (K.mul A (K.mul U Z))) (K.mul B (K.mul Z Z))
    let Z_next := K.mul U Z
    let u_next := K.mul U_next (K.inv Z_next)
    Z_next ≠ K.zero ∧ VeluStepEq K A B u u_next := by
  intro u U_next Z_next u_next
  have hZ_next : Z_next ≠ K.zero := mul_ne_zero K hU hZ
  refine ⟨hZ_next, ?_⟩
  rw [VeluStepEq, sub_eq_zero_iff K]
  have hZZ : K.mul Z Z ≠ K.zero := mul_ne_zero K hZ hZ
  have hLHS : K.mul (K.mul u_next u) (K.mul Z Z) = U_next := by
    dsimp [u_next, u]
    have h1 : K.mul (K.mul U (K.inv Z)) (K.mul Z Z) = K.mul U Z := by
      rw [K.mul_assoc U (K.inv Z) (K.mul Z Z)]
      rw [← K.mul_assoc (K.inv Z) Z Z]
      rw [K.mul_comm (K.inv Z) Z, K.mul_inv_cancel Z hZ, K.one_mul]
    rw [K.mul_assoc u_next (K.mul U (K.inv Z)) (K.mul Z Z), h1]
    dsimp [u_next, Z_next]
    rw [K.mul_assoc U_next (K.inv (K.mul U Z)) (K.mul U Z)]
    rw [K.mul_comm (K.inv (K.mul U Z)) (K.mul U Z)]
    rw [K.mul_inv_cancel (K.mul U Z) hZ_next, mul_one K]
  have hRHS : K.mul (K.add (K.add (K.mul u u) (K.mul A u)) B) (K.mul Z Z) = U_next := by
    rw [right_distrib K, right_distrib K]
    have h_uZ : K.mul u Z = U := by
      dsimp [u]
      rw [K.mul_assoc, K.mul_comm (K.inv Z) Z, K.mul_inv_cancel Z hZ, mul_one K]
    have h_uuZZ : K.mul (K.mul u u) (K.mul Z Z) = K.mul U U := by
      rw [← K.mul_assoc (K.mul u u) Z Z]
      rw [K.mul_assoc u u Z, h_uZ]
      rw [K.mul_comm u U, K.mul_assoc U u Z, h_uZ]
    have h_AuZZ : K.mul (K.mul A u) (K.mul Z Z) = K.mul A (K.mul U Z) := by
      rw [← K.mul_assoc (K.mul A u) Z Z]
      rw [K.mul_assoc A u Z, h_uZ]
      rw [K.mul_assoc A U Z]
    rw [h_uuZZ, h_AuZZ]
  have heq_scaled : K.mul (K.mul u_next u) (K.mul Z Z) =
      K.mul (K.add (K.add (K.mul u u) (K.mul A u)) B) (K.mul Z Z) := by
    rw [hLHS, hRHS]
  exact mul_right_cancel K hZZ heq_scaled

/-- Converse single-step lemma: any `u_next` satisfying `VeluStepEq K A B u u_next` with `u = U * Z^{-1}` (`U, Z != 0`)
    equals `U_next * Z_next^{-1}`. -/
theorem step_eq_unique_ratio {F : Type} (K : CommField F) {A B U Z u_next : F}
    (hU : U ≠ K.zero) (hZ : Z ≠ K.zero)
    (heq : VeluStepEq K A B (K.mul U (K.inv Z)) u_next) :
    let U_next := K.add (K.add (K.mul U U) (K.mul A (K.mul U Z))) (K.mul B (K.mul Z Z))
    let Z_next := K.mul U Z
    u_next = K.mul U_next (K.inv Z_next) := by
  intro U_next Z_next
  obtain ⟨_, hcanon⟩ := step_hom_ratio K (A := A) (B := B) hU hZ
  rw [VeluStepEq, sub_eq_zero_iff K] at heq hcanon
  have hu_ne : K.mul U (K.inv Z) ≠ K.zero := by
    intro h0
    have h1 : K.mul (K.mul U (K.inv Z)) Z = K.mul K.zero Z := congrArg (fun x => K.mul x Z) h0
    rw [K.mul_assoc, K.mul_comm (K.inv Z) Z, K.mul_inv_cancel Z hZ, mul_one K, zero_mul K] at h1
    exact hU h1
  have hboth : K.mul u_next (K.mul U (K.inv Z)) =
      K.mul (K.mul U_next (K.inv Z_next)) (K.mul U (K.inv Z)) := by
    rw [heq, hcanon]
  exact mul_right_cancel K hu_ne hboth

/-- If `U = 0` on a non-empty tower, `evalHomChain` yields final denominator `Z_final = 0`. -/
theorem evalHomChain_zero_denom {F : Type} (K : CommField F) :
    ∀ (steps : List (F × F)) (Z : F),
      steps ≠ [] → (evalHomChain K steps K.zero Z).2 = K.zero
  | [], _, h => absurd rfl h
  | (_, _) :: rest, Z, _ => by
      dsimp [evalHomChain]
      have hZ0 : ∀ (s : List (F × F)) (U' : F), (evalHomChain K s U' K.zero).2 = K.zero := by
        intro s
        induction s with
        | nil => intro _; rfl
        | cons _ tl ih =>
            intro U'
            dsimp [evalHomChain]
            rw [mul_zero K U']
            exact ih _
      have hz : K.mul K.zero Z = K.zero := zero_mul K Z
      rw [hz]
      exact hZ0 rest _

/-- Generalized inductive equivalence from arbitrary projective state `(U, Z)` with `Z != 0`:
    whenever `(evalHomChain K steps U Z).2 != 0`, `U_final - c_k * Z_final = 0` holds iff
    `VeluAuxChain K steps c_k (U * Z^{-1})` holds. -/
theorem evalHomChain_equiv {F : Type} (K : CommField F) :
    ∀ (steps : List (F × F)) (c_k U Z : F),
      Z ≠ K.zero →
      ((evalHomChain K steps U Z).2 ≠ K.zero →
        (sub K (evalHomChain K steps U Z).1 (K.mul c_k (evalHomChain K steps U Z).2) = K.zero ↔
         VeluAuxChain K steps c_k (K.mul U (K.inv Z))))
  | [], c_k, U, Z, hZ => by
      intro _
      dsimp [evalHomChain, VeluAuxChain]
      rw [sub_eq_zero_iff K]
      exact (div_eq_iff K hZ).symm
  | (A, B) :: rest, c_k, U, Z, hZ => by
      intro hZ_final
      have hU : U ≠ K.zero := by
        intro hU0
        have hz0 := evalHomChain_zero_denom K ((A, B) :: rest) Z (by simp)
        rw [hU0] at hZ_final
        exact hZ_final hz0
      let U_next := K.add (K.add (K.mul U U) (K.mul A (K.mul U Z))) (K.mul B (K.mul Z Z))
      let Z_next := K.mul U Z
      have hZ_final' : (evalHomChain K rest U_next Z_next).2 ≠ K.zero := hZ_final
      obtain ⟨hZ_next, hstep_canon⟩ := step_hom_ratio K (A := A) (B := B) hU hZ
      have ih := evalHomChain_equiv K rest c_k U_next Z_next hZ_next hZ_final'
      have hu0_ne : K.mul U (K.inv Z) ≠ K.zero := by
        intro h0
        have h1 : K.mul (K.mul U (K.inv Z)) Z = K.mul K.zero Z := congrArg (fun x => K.mul x Z) h0
        rw [K.mul_assoc, K.mul_comm (K.inv Z) Z, K.mul_inv_cancel Z hZ, mul_one K, zero_mul K] at h1
        exact hU h1
      dsimp [evalHomChain, VeluAuxChain]
      constructor
      · intro hpoly
        refine ⟨hu0_ne, K.mul U_next (K.inv Z_next), hstep_canon, ?_⟩
        exact ih.mp hpoly
      · rintro ⟨_, u_1, hstep1, hchain1⟩
        have hu1_eq : u_1 = K.mul U_next (K.inv Z_next) :=
          step_eq_unique_ratio K hU hZ hstep1
        rw [hu1_eq] at hchain1
        exact ih.mpr hchain1

/-- Main Theorem (b): Exact algebraic zero-set equivalence between the `k`-step auxiliary chain ideal
    and the eliminated univariate kernel polynomial `P_k(u_0) = 0` whenever intermediate denominators
    are nonzero (`Z_k(u_0) != 0`). -/
theorem velu_chain_zero_set_iff_elim_poly {F : Type} (K : CommField F)
    (steps : List (F × F)) (c_k u_0 : F)
    (hDenom : evalElimDenomPoly K steps u_0 ≠ K.zero) :
    evalElimKernelPoly K steps c_k u_0 = K.zero ↔ VeluAuxChain K steps c_k u_0 := by
  have h1_ne : K.one ≠ K.zero := fun h => K.zero_ne_one h.symm
  have hinv1 : K.inv K.one = K.one := by
    have hm := K.mul_inv_cancel K.one h1_ne
    rw [K.one_mul] at hm
    exact hm
  have hmain := evalHomChain_equiv K steps c_k u_0 K.one h1_ne hDenom
  rw [hinv1, mul_one K] at hmain
  exact hmain

/-- Corollary (b'): When `B_j != 0` for all `j` and `Z_k(u_0) != 0`, `P_k(u_0) = 0` is equivalent to
    the raw unguarded polynomial ideal `VeluAuxChainRaw K steps c_k u_0`. -/
theorem velu_raw_ideal_iff_elim_poly {F : Type} (K : CommField F)
    (steps : List (F × F)) (c_k u_0 : F)
    (hB : AllBNonzero K steps) (hDenom : evalElimDenomPoly K steps u_0 ≠ K.zero) :
    evalElimKernelPoly K steps c_k u_0 = K.zero ↔ VeluAuxChainRaw K steps c_k u_0 := by
  rw [velu_chain_zero_set_iff_elim_poly K steps c_k u_0 hDenom]
  exact (veluAuxChainRaw_iff_veluAuxChain K steps c_k u_0 hB).symm

end CommField


/-! ## Section 3: Distinguished-Point Bit-Weight `w` Cancellation & Ratio Invariance -/

/-- Exact positive-denominator nonnegative fraction `(num, den)`. -/
structure PosRat where
  num : Nat
  den : Nat
  den_pos : 0 < den

/-- Cross-multiplied rational equality `a / b == c / d` (`a * d = c * b`). -/
def PosRat.Eqv (x y : PosRat) : Prop :=
  x.num * y.den = y.num * x.den

def PosRat.mul (x y : PosRat) : PosRat where
  num := x.num * y.num
  den := x.den * y.den
  den_pos := Nat.mul_pos x.den_pos y.den_pos

theorem pow2_pos : ∀ w : Nat, 0 < 2 ^ w
  | 0 => by decide
  | w + 1 => by
      rw [Nat.pow_succ]
      have ih := pow2_pos w
      omega

/-- Distinguished-point walk sampling rate `1 / 2^w`. -/
def dpSamplingRate (w : Nat) : PosRat where
  num := 1
  den := 2 ^ w
  den_pos := pow2_pos w

/-- Batch/segment amortization factor `2^w / 1` (expected walk steps per DP segment). -/
def dpBatchAmortization (w : Nat) : PosRat where
  num := 2 ^ w
  den := 1
  den_pos := by decide

/-- Theorem (c1): The product of the DP walk sampling rate `(1 / 2^w)` and batch/segment
    amortization `(2^w / 1)` equals `1` (`(1, 1)`) for every bit-weight `w : Nat`. -/
theorem dp_sampling_times_batch_eq_one (w : Nat) :
    PosRat.Eqv (PosRat.mul (dpSamplingRate w) (dpBatchAmortization w)) ⟨1, 1, by decide⟩ := by
  dsimp [PosRat.Eqv, PosRat.mul, dpSamplingRate, dpBatchAmortization]
  simp [Nat.one_mul, Nat.mul_one]

/-- Per-step effective rate when an underlying per-candidate probability `baseRate` is gated
    at DP rate `1 / 2^w` over amortized DP segments of length `2^w`. -/
def dpEffectiveStepRate (w : Nat) (baseRate : PosRat) : PosRat :=
  PosRat.mul (PosRat.mul (dpSamplingRate w) (dpBatchAmortization w)) baseRate

/-- Ratio `(x / y)` of two positive-numerator/denominator rates `x` and `y` (when `y.num > 0`). -/
def PosRat.divPos (x y : PosRat) (hy : 0 < y.num) : PosRat where
  num := x.num * y.den
  den := x.den * y.num
  den_pos := Nat.mul_pos x.den_pos hy

/-- Theorem (c2): Exact DP weight invariance of the per-step collision-to-relation ratio:
    for ANY two DP bit-weights `w1, w2 : Nat` (including `w = 0`), the ratio of effective per-step
    collision rate to effective per-step relation rate is identical because `(1 / 2^w)` cancels! -/
theorem dp_collision_to_relation_ratio_invariant
    (w1 w2 : Nat) (collisionRate relationRate : PosRat) (hRelPos : 0 < relationRate.num) :
    have hEffPos : ∀ w, 0 < (dpEffectiveStepRate w relationRate).num := by
      intro w
      dsimp [dpEffectiveStepRate, PosRat.mul, dpSamplingRate, dpBatchAmortization]
      rw [Nat.one_mul]
      exact Nat.mul_pos (pow2_pos w) hRelPos
    PosRat.Eqv
      (PosRat.divPos (dpEffectiveStepRate w1 collisionRate) (dpEffectiveStepRate w1 relationRate) (hEffPos w1))
      (PosRat.divPos (dpEffectiveStepRate w2 collisionRate) (dpEffectiveStepRate w2 relationRate) (hEffPos w2)) := by
  dsimp [PosRat.Eqv, PosRat.divPos, dpEffectiveStepRate, PosRat.mul, dpSamplingRate, dpBatchAmortization]
  simp only [Nat.one_mul, Nat.mul_one]
  have hcomm : ∀ (p1 p2 cn cd rn rd : Nat),
      (p1 * cn * (p1 * rd)) * (p2 * cd * (p2 * rn)) =
      (p2 * cn * (p2 * rd)) * (p1 * cd * (p1 * rn)) := by
    intro p1 p2 cn cd rn rd
    calc (p1 * cn * (p1 * rd)) * (p2 * cd * (p2 * rn))
      _ = (p1 * p1) * (p2 * p2) * (cn * rd * (cd * rn)) := by
            simp only [Nat.mul_left_comm, Nat.mul_comm]
      _ = (p2 * cn * (p2 * rd)) * (p1 * cd * (p1 * rn)) := by
            simp only [Nat.mul_left_comm, Nat.mul_comm]
  exact hcomm (2 ^ w1) (2 ^ w2) collisionRate.num collisionRate.den relationRate.num relationRate.den

/-- Theorem (c3): Even under naive DP thinning (where only `1 / 2^w` of walk steps trigger an oracle probe,
    stretching required walk steps to `probes_needed * 2^w`), the total number of oracle probes
    `(probes_needed * 2^w) / 2^w` equals `probes_needed`, strictly invariant of `w`. -/
theorem dp_thinned_probe_count_invariant (probes_needed w : Nat) :
    (probes_needed * 2 ^ w) / (2 ^ w) = probes_needed :=
  Nat.mul_div_cancel probes_needed (pow2_pos w)

end VeluChainTower
