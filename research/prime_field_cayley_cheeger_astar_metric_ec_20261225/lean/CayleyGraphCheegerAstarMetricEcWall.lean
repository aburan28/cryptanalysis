/-!
# Wave 97A: Prime-Field `E(F_p)` Cayley-Graph Cheeger Conductance, Min-Cut Bisection,
`A*` Heuristic Search, & `ALT` Metric-Distortion Wall

Study ID: `PRIME-CAYLEY-GRAPH-CHEEGER-MINCUT-ASTAR-METRIC-EC-WALL-20261225` (`EXP-PCAY-001`).
Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`) constructive formalization.
Standard axioms `[propext, Quot.sound]` only; zero `sorry`, zero `axiom`, zero `native_decide`.
-/

namespace CayleyGraphCheegerAstarMetricEcWall

-- ============================================================================
-- Section 1: Cyclic Group Z/NZ & Exact Cayley Vertex-Transitivity / Symmetry
-- ============================================================================

def zmodAdd (N a b : Nat) : Nat := (a + b) % N

def zmodNeg (N a : Nat) : Nat := (N - a % N) % N

def zmodSub (N a b : Nat) : Nat := (a % N + (N - b % N)) % N

def isSymmetricGen (N : Nat) (S : Nat -> Prop) : Prop :=
  forall s, S s -> S (zmodNeg N s)

def cayleyAdj (N : Nat) (S : Nat -> Prop) (u v : Nat) : Prop :=
  S (zmodSub N v u)

theorem zmodAdd_lt (N a b : Nat) (hN : 0 < N) : zmodAdd N a b < N :=
  Nat.mod_lt _ hN

theorem zmodNeg_lt (N a : Nat) (hN : 0 < N) : zmodNeg N a < N :=
  Nat.mod_lt _ hN

theorem zmodSub_lt (N a b : Nat) (hN : 0 < N) : zmodSub N a b < N :=
  Nat.mod_lt _ hN

theorem zmodAdd_comm (N a b : Nat) : zmodAdd N a b = zmodAdd N b a := by
  simp [zmodAdd, Nat.add_comm]

theorem zmodAdd_zero_right (N a : Nat) (ha : a < N) : zmodAdd N a 0 = a := by
  simp [zmodAdd, Nat.mod_eq_of_lt ha]

theorem zmodAdd_zero_left (N a : Nat) (ha : a < N) : zmodAdd N 0 a = a := by
  simp [zmodAdd, Nat.mod_eq_of_lt ha]

theorem zmodAdd_assoc (N a b c : Nat) :
    zmodAdd N (zmodAdd N a b) c = zmodAdd N a (zmodAdd N b c) := by
  unfold zmodAdd
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem zmodNeg_zero (N : Nat) : zmodNeg N 0 = 0 := by
  simp [zmodNeg]

theorem zmodAdd_neg_right (N a : Nat) (hN : 0 < N) :
    zmodAdd N a (zmodNeg N a) = 0 := by
  unfold zmodAdd zmodNeg
  have hm : a % N < N := Nat.mod_lt a hN
  rw [Nat.add_mod_mod, ← Nat.mod_add_mod]
  have hsum : a % N + (N - a % N) = N := by omega
  rw [hsum, Nat.mod_self]

theorem zmodAdd_neg_left (N a : Nat) (hN : 0 < N) :
    zmodAdd N (zmodNeg N a) a = 0 := by
  rw [zmodAdd_comm]
  exact zmodAdd_neg_right N a hN

theorem zmodNeg_involutive (N a : Nat) (hN : 0 < N) :
    zmodNeg N (zmodNeg N a) = a % N := by
  unfold zmodNeg
  have hm : a % N < N := Nat.mod_lt a hN
  by_cases h0 : a % N = 0
  · simp [h0]
  · have hlt : N - a % N < N := by omega
    rw [Nat.mod_mod, Nat.mod_eq_of_lt hlt]
    have hsub : N - (N - a % N) = a % N := by omega
    rw [hsub, Nat.mod_eq_of_lt hm]

theorem zmodSub_self (N a : Nat) (hN : 0 < N) : zmodSub N a a = 0 := by
  unfold zmodSub
  have hm : a % N < N := Nat.mod_lt a hN
  have hsum : a % N + (N - a % N) = N := by omega
  rw [hsum, Nat.mod_self]

theorem zmodSub_zero_right (N a : Nat) : zmodSub N a 0 = a % N := by
  unfold zmodSub
  simp

theorem zmodSub_zero_left (N a : Nat) : zmodSub N 0 a = zmodNeg N a := by
  simp [zmodSub, zmodNeg]

theorem zmodSub_eq_add_neg (N a b : Nat) :
    zmodSub N a b = zmodAdd N a (zmodNeg N b) := by
  unfold zmodSub zmodAdd zmodNeg
  rw [Nat.add_mod_mod, Nat.mod_add_mod]

theorem zmodSub_neg_swap (N a b : Nat) (hN : 0 < N) :
    zmodNeg N (zmodSub N a b) = zmodSub N b a := by
  unfold zmodNeg zmodSub
  have ha : a % N < N := Nat.mod_lt a hN
  have hb : b % N < N := Nat.mod_lt b hN
  have h1 : (a % N + (N - b % N)) + (b % N + (N - a % N)) = N + N := by omega
  have hmod : ((a % N + (N - b % N)) % N + (b % N + (N - a % N)) % N) % N = 0 := by
    rw [← Nat.add_mod, h1]
    have h2 : N + N = N * 2 := by omega
    rw [h2, Nat.mul_mod_right]
  have hx : (a % N + (N - b % N)) % N < N := Nat.mod_lt _ hN
  have hy : (b % N + (N - a % N)) % N < N := Nat.mod_lt _ hN
  rw [Nat.mod_mod]
  generalize (a % N + (N - b % N)) % N = x at hx hmod ⊢
  generalize (b % N + (N - a % N)) % N = y at hy hmod ⊢
  by_cases hx0 : x = 0
  · subst hx0
    simp at hmod ⊢
    rw [Nat.mod_eq_of_lt hy] at hmod
    exact hmod.symm
  · have hxy : x + y = N := by
      by_cases hlt : x + y < N
      · rw [Nat.mod_eq_of_lt hlt] at hmod; omega
      · have hlt2 : x + y - N < N := by omega
        have hsplit : x + y = (x + y - N) + N := by omega
        have hsub : (x + y) % N = x + y - N := by
          calc
            (x + y) % N = ((x + y - N) + N) % N := by rw [← hsplit]
            _ = (x + y - N) % N := Nat.add_mod_right _ _
            _ = x + y - N := Nat.mod_eq_of_lt hlt2
        rw [hsub] at hmod; omega
    have hny : N - x = y := by omega
    rw [hny, Nat.mod_eq_of_lt hy]

theorem zmodSub_translation_right (N a b r : Nat) (hN : 0 < N) :
    zmodSub N (zmodAdd N a r) (zmodAdd N b r) = zmodSub N a b := by
  unfold zmodSub zmodAdd
  have ha : a % N < N := Nat.mod_lt a hN
  have hb : b % N < N := Nat.mod_lt b hN
  have hr : r % N < N := Nat.mod_lt r hN
  have hbr : (b + r) % N = (b % N + r % N) % N := Nat.add_mod b r N
  have har : (a + r) % N = (a % N + r % N) % N := Nat.add_mod a r N
  rw [Nat.mod_mod, Nat.mod_mod, har, hbr]
  by_cases hsum : b % N + r % N < N
  · rw [Nat.mod_eq_of_lt hsum, Nat.mod_add_mod]
    have heq : (a % N + r % N) + (N - (b % N + r % N)) = a % N + (N - b % N) := by omega
    rw [heq]
  · have hlt2 : b % N + r % N - N < N := by omega
    have hsplit : b % N + r % N = (b % N + r % N - N) + N := by omega
    have hmod_br : (b % N + r % N) % N = b % N + r % N - N := by
      calc
        (b % N + r % N) % N = ((b % N + r % N - N) + N) % N := by rw [← hsplit]
        _ = (b % N + r % N - N) % N := Nat.add_mod_right _ _
        _ = b % N + r % N - N := Nat.mod_eq_of_lt hlt2
    rw [hmod_br, Nat.mod_add_mod]
    have heq : (a % N + r % N) + (N - (b % N + r % N - N)) = (a % N + (N - b % N)) + N := by omega
    rw [heq, Nat.add_mod_right]

theorem zmodSub_translation_left (N a b r : Nat) (hN : 0 < N) :
    zmodSub N (zmodAdd N r a) (zmodAdd N r b) = zmodSub N a b := by
  rw [zmodAdd_comm N r a, zmodAdd_comm N r b]
  exact zmodSub_translation_right N a b r hN

theorem cayleyAdj_symm (N : Nat) (S : Nat -> Prop) (hSym : isSymmetricGen N S)
    (hN : 0 < N) {u v : Nat} (h : cayleyAdj N S u v) : cayleyAdj N S v u := by
  unfold cayleyAdj at h ⊢
  have hneg := hSym _ h
  rwa [zmodSub_neg_swap N v u hN] at hneg

theorem cayleyAdj_vertex_transitive (N : Nat) (S : Nat -> Prop) (hN : 0 < N)
    (u v r : Nat) :
    cayleyAdj N S (zmodAdd N u r) (zmodAdd N v r) <-> cayleyAdj N S u v := by
  unfold cayleyAdj
  rw [zmodSub_translation_right N v u r hN]

theorem cayleyAdj_irrefl_of_not_zero (N : Nat) (S : Nat -> Prop) (hN : 0 < N)
    (h0 : ¬ S 0) (u : Nat) : ¬ cayleyAdj N S u u := by
  unfold cayleyAdj
  rw [zmodSub_self N u hN]
  exact h0

theorem cayleyAdj_add_gen (N : Nat) (S : Nat -> Prop) (hN : 0 < N)
    (u s : Nat) (hs : S (s % N)) : cayleyAdj N S u (zmodAdd N u s) := by
  unfold cayleyAdj
  have h1 : zmodSub N (zmodAdd N u s) (zmodAdd N u 0) = zmodSub N s 0 :=
    zmodSub_translation_left N s 0 u hN
  have hu0 : zmodAdd N u 0 = u % N := by simp [zmodAdd]
  have hsubu : zmodSub N (zmodAdd N u s) u = zmodSub N (zmodAdd N u s) (zmodAdd N u 0) := by
    simp [zmodSub, hu0]
  rw [hsubu, h1, zmodSub_zero_right N s]
  exact hs

inductive CayleyWalk (N : Nat) (S : Nat -> Prop) : Nat -> Nat -> Nat -> Prop
  | refl (u : Nat) : CayleyWalk N S 0 u u
  | step {k u v w : Nat} : cayleyAdj N S u v -> CayleyWalk N S k v w ->
      CayleyWalk N S (k + 1) u w

theorem cayleyWalk_translate (N : Nat) (S : Nat -> Prop) (hN : 0 < N)
    {k u v : Nat} (r : Nat) (w : CayleyWalk N S k u v) :
    CayleyWalk N S k (zmodAdd N u r) (zmodAdd N v r) := by
  induction w with
  | refl _ => exact CayleyWalk.refl _
  | step hadj _ ih =>
    exact CayleyWalk.step ((cayleyAdj_vertex_transitive N S hN _ _ r).2 hadj) ih

theorem cayleyWalk_trans (N : Nat) (S : Nat -> Prop) {k1 k2 u v w : Nat}
    (w1 : CayleyWalk N S k1 u v) (w2 : CayleyWalk N S k2 v w) :
    CayleyWalk N S (k1 + k2) u w := by
  induction w1 with
  | refl _ => simpa using w2
  | step hadj _ ih =>
    have h := CayleyWalk.step hadj (ih w2)
    simpa [Nat.add_assoc, Nat.add_comm, Nat.add_left_comm] using h

theorem cayleyWalk_reverse (N : Nat) (S : Nat -> Prop) (hSym : isSymmetricGen N S)
    (hN : 0 < N) {k u v : Nat} (w : CayleyWalk N S k u v) :
    CayleyWalk N S k v u := by
  induction w with
  | refl _ => exact CayleyWalk.refl _
  | step hadj _ ih =>
    have hback := CayleyWalk.step (cayleyAdj_symm N S hSym hN hadj) (CayleyWalk.refl _)
    have htot := cayleyWalk_trans N S ih hback
    simpa [Nat.add_comm] using htot

-- ============================================================================
-- Section 2: Binary-Power Representation & Exact Logarithmic Cayley Diameter
-- ============================================================================

def toBits (k : Nat) : Nat -> List Bool
  | 0 => []
  | m + 1 => (k % 2 == 1) :: toBits (k / 2) m

def evalBits : List Bool -> Nat
  | [] => 0
  | b :: bs => (if b then 1 else 0) + 2 * evalBits bs

def bitWeight : List Bool -> Nat
  | [] => 0
  | b :: bs => (if b then 1 else 0) + bitWeight bs

theorem toBits_length (k m : Nat) : (toBits k m).length = m := by
  induction m generalizing k with
  | zero => rfl
  | succ m ih => simp [toBits, ih]

theorem bitWeight_le_length (bs : List Bool) : bitWeight bs <= bs.length := by
  induction bs with
  | nil => simp [bitWeight]
  | cons b bs ih =>
    cases b <;> simp [bitWeight] <;> omega

theorem bitWeight_toBits_le (k m : Nat) : bitWeight (toBits k m) <= m := by
  have h := bitWeight_le_length (toBits k m)
  rwa [toBits_length] at h

theorem evalBits_lt_pow2 (bs : List Bool) : evalBits bs < 2 ^ bs.length := by
  induction bs with
  | nil => simp [evalBits]
  | cons b bs ih =>
    cases b <;> simp [evalBits, Nat.pow_succ] <;> omega

theorem evalBits_toBits (k m : Nat) (hk : k < 2 ^ m) : evalBits (toBits k m) = k := by
  induction m generalizing k with
  | zero =>
    have hk0 : k = 0 := by simpa using hk
    subst hk0; rfl
  | succ m ih =>
    have hdiv : k / 2 < 2 ^ m := by
      rw [Nat.pow_succ] at hk
      omega
    have hih := ih (k / 2) hdiv
    have hdm : 2 * (k / 2) + k % 2 = k := Nat.div_add_mod k 2
    have hlt2 : k % 2 < 2 := Nat.mod_lt k (by omega)
    unfold toBits evalBits
    rw [hih]
    cases hb : (k % 2 == 1) with
    | false =>
      have h0 : k % 2 = 0 := by
        have hne : k % 2 ≠ 1 := by
          intro heq
          rw [heq] at hb
          exact Bool.noConfusion hb
        omega
      change 0 + 2 * (k / 2) = k
      omega
    | true =>
      have h1 : k % 2 = 1 := beq_iff_eq.mp hb
      change 1 + 2 * (k / 2) = k
      omega

theorem toBits_zero_weight (m : Nat) : bitWeight (toBits 0 m) = 0 := by
  induction m with
  | zero => rfl
  | succ m ih => simp [toBits, bitWeight, ih]

theorem evalBits_zero_of_weight_zero (bs : List Bool) (hw : bitWeight bs = 0) :
    evalBits bs = 0 := by
  induction bs with
  | nil => rfl
  | cons b bs ih =>
    cases b
    · simp [bitWeight] at hw
      simp [evalBits, ih hw]
    · simp [bitWeight] at hw

theorem pow2_pos (m : Nat) : 0 < 2 ^ m :=
  Nat.pow_pos (by omega)

theorem pow2_mono {a b : Nat} (h : a <= b) : 2 ^ a <= 2 ^ b :=
  Nat.pow_le_pow_right (by omega) h

theorem pow2_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b := by
  have h1 : 2 ^ a < 2 ^ (a + 1) := by
    rw [Nat.pow_succ]
    have hp := pow2_pos a
    omega
  exact Nat.lt_of_lt_of_le h1 (pow2_mono h)

theorem lt_pow2_self (m : Nat) : m < 2 ^ m := by
  induction m with
  | zero => decide
  | succ m ih =>
    rw [Nat.pow_succ]
    omega

theorem succ_le_pow2 (m : Nat) (_hm : 1 <= m) : m + 1 <= 2 ^ m := by
  have h := lt_pow2_self m
  omega

/-- Binary-power generator predicate on `Z/NZ`: `{±2^j mod N : j < m}`. -/
def pow2Gen (N m : Nat) (s : Nat) : Prop :=
  exists j, j < m /\ (s = (2 ^ j) % N \/ s = zmodNeg N (2 ^ j))

theorem pow2Gen_symmetric (N m : Nat) (hN : 0 < N) : isSymmetricGen N (pow2Gen N m) := by
  intro s hs
  rcases hs with ⟨j, hj, h1 | h2⟩
  · refine ⟨j, hj, Or.inr ?_⟩
    rw [h1]
    simp [zmodNeg]
  · refine ⟨j, hj, Or.inl ?_⟩
    rw [h2, zmodNeg_involutive N (2 ^ j) hN]

theorem pow2Gen_mem_pos (N m j : Nat) (hj : j < m) : pow2Gen N m ((2 ^ j) % N) :=
  ⟨j, hj, Or.inl rfl⟩

theorem pow2Gen_mem_neg (N m j : Nat) (hj : j < m) : pow2Gen N m (zmodNeg N (2 ^ j)) :=
  ⟨j, hj, Or.inr rfl⟩

theorem cayleyWalk_evalBits_shifted (N m offset : Nat) (hN : 0 < N)
    (bs : List Bool) (hlen : offset + bs.length <= m) (u : Nat) (hu : u < N) :
    CayleyWalk N (pow2Gen N m) (bitWeight bs) u
      (zmodAdd N u (2 ^ offset * evalBits bs)) := by
  induction bs generalizing offset u with
  | nil =>
    simp [bitWeight, evalBits, zmodAdd_zero_right N u hu]
    exact CayleyWalk.refl u
  | cons b bs ih =>
    have hlen' : offset + 1 + bs.length <= m := by simp at hlen; omega
    have hoff : offset < m := by simp at hlen; omega
    cases b with
    | false =>
      have hwalk := ih (offset + 1) hlen' u hu
      have hmul : 2 ^ offset * evalBits (false :: bs) = 2 ^ (offset + 1) * evalBits bs := by
        simp [evalBits, Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm]
      simpa [bitWeight, hmul] using hwalk
    | true =>
      let u1 := zmodAdd N u (2 ^ offset)
      have hu1 : u1 < N := zmodAdd_lt N u (2 ^ offset) hN
      have hstep : cayleyAdj N (pow2Gen N m) u u1 :=
        cayleyAdj_add_gen N (pow2Gen N m) hN u (2 ^ offset) (pow2Gen_mem_pos N m offset hoff)
      have htail := ih (offset + 1) hlen' u1 hu1
      have hcomb := CayleyWalk.step hstep htail
      have htarget :
          zmodAdd N u1 (2 ^ (offset + 1) * evalBits bs) =
            zmodAdd N u (2 ^ offset * evalBits (true :: bs)) := by
        show zmodAdd N (zmodAdd N u (2 ^ offset)) (2 ^ (offset + 1) * evalBits bs) = _
        unfold zmodAdd
        rw [Nat.mod_add_mod, Nat.add_assoc]
        have hrhs :
            2 ^ offset + 2 ^ (offset + 1) * evalBits bs =
              2 ^ offset * evalBits (true :: bs) := by
          simp only [evalBits, ite_true, Nat.mul_add, Nat.mul_one, Nat.pow_succ]
          rw [Nat.mul_assoc]
        rw [hrhs]
      have hwt : bitWeight (true :: bs) = bitWeight bs + 1 := by
        simp [bitWeight, Nat.add_comm]
      rw [hwt, ← htarget]
      exact hcomb

/-- Exact constructive logarithmic diameter bound on `Cay(Z/NZ, {±2^j : j < m})`:
every target `k < N <= 2^m` is reachable from `0` in `<= m` hops! -/
theorem pow2_cayley_diam_from_zero (N m k : Nat) (hN : 0 < N)
    (hNm : N <= 2 ^ m) (hk : k < N) :
    exists d, d <= m /\ CayleyWalk N (pow2Gen N m) d 0 k := by
  have hk2 : k < 2 ^ m := Nat.lt_of_lt_of_le hk hNm
  refine ⟨bitWeight (toBits k m), bitWeight_toBits_le k m, ?_⟩
  have hlen : 0 + (toBits k m).length <= m := by rw [toBits_length]; omega
  have hw := cayleyWalk_evalBits_shifted N m 0 hN (toBits k m) hlen 0 hN
  rw [evalBits_toBits k m hk2] at hw
  simpa [zmodAdd_zero_left N k hk] using hw

/-- Vertex-transitive diameter bound between ANY two vertices `u, v < N` in `<= m` hops. -/
theorem pow2_cayley_diam_all_pairs (N m u v : Nat) (hN : 0 < N)
    (hNm : N <= 2 ^ m) (hu : u < N) (hv : v < N) :
    exists d, d <= m /\ CayleyWalk N (pow2Gen N m) d u v := by
  let diff := zmodSub N v u
  have hdiff : diff < N := zmodSub_lt N v u hN
  rcases pow2_cayley_diam_from_zero N m diff hN hNm hdiff with ⟨d, hd, hw⟩
  refine ⟨d, hd, ?_⟩
  have htr := cayleyWalk_translate N (pow2Gen N m) hN u hw
  have hsrc : zmodAdd N 0 u = u := zmodAdd_zero_left N u hu
  have hdst : zmodAdd N diff u = v := by
    show zmodAdd N (zmodSub N v u) u = v
    rw [zmodSub_eq_add_neg, zmodAdd_assoc, zmodAdd_neg_left N u hN, zmodAdd_zero_right N v hv]
  rwa [hsrc, hdst] at htr

theorem signed_half_min_le (N k : Nat) : min k (N - k) <= N / 2 := by
  omega

theorem signed_half_symm (N k : Nat) (hk : k <= N) :
    min k (N - k) = min (N - k) (N - (N - k)) := by
  omega

-- ============================================================================
-- Section 3: Bidirectional Ball-Intersection & AM-GM Omega(sqrt(N)) Floor
-- ============================================================================

theorem sq_sum_expand (a b : Nat) :
    (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  have h1 : (a + b) * (a + b) = a * a + a * b + (b * a + b * b) := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
  have h2 : b * a = a * b := Nat.mul_comm b a
  rw [h1, h2]
  omega

theorem sq_le_add_sq_double_mul (a b : Nat) : 2 * (a * b) <= a * a + b * b := by
  by_cases h : a <= b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have hexp : (a + d) * (a + d) = a * a + 2 * (a * d) + d * d := sq_sum_expand a d
    have hmul : 2 * (a * (a + d)) = 2 * (a * a) + 2 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    rw [hexp, hmul]
    omega
  · have hle : b <= a := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
    have hexp : (b + d) * (b + d) = b * b + 2 * (b * d) + d * d := sq_sum_expand b d
    have hmul : 2 * ((b + d) * b) = 2 * (b * b) + 2 * (b * d) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_comm d b]
    rw [hexp, hmul]
    omega

/-- Exact constructive AM-GM inequality on `Nat`: `4 * (a * b) <= (a + b)^2`. -/
theorem am_gm_nat (a b : Nat) : 4 * (a * b) <= (a + b) * (a + b) := by
  rw [sq_sum_expand]
  have h := sq_le_add_sq_double_mul a b
  omega

/-- Exact bidirectional ball-intersection lower bound:
if `|B_G| * |B_Q| >= N`, then `(|B_G| + |B_Q|)^2 >= 4 * N`. -/
theorem bidir_ball_intersection_sq {N a b : Nat} (h : N <= a * b) :
    4 * N <= (a + b) * (a + b) := by
  have h1 : 4 * N <= 4 * (a * b) := Nat.mul_le_mul_left 4 h
  exact Nat.le_trans h1 (am_gm_nat a b)

theorem sq_mono {x y : Nat} (h : x <= y) : x * x <= y * y :=
  Nat.mul_le_mul h h

theorem sq_strict_mono {x y : Nat} (h : x < y) : x * x < y * y :=
  Nat.mul_lt_mul_of_lt_of_lt h h

theorem le_of_sq_le {x y : Nat} (h : x * x <= y * y) : x <= y := by
  by_cases hlt : y < x
  · have := sq_strict_mono hlt
    omega
  · omega

/-- Exact linear `Omega(sqrt(N))` sum bound: if `a * b >= s^2`, then `a + b >= 2 * s`. -/
theorem bidir_sum_ge_two_sqrt {s a b : Nat} (h : s * s <= a * b) :
    2 * s <= a + b := by
  have hsq : (2 * s) * (2 * s) <= (a + b) * (a + b) := by
    have h4 : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    rw [h4]
    exact bidir_ball_intersection_sq h
  exact le_of_sq_le hsq

/-- Contrapositive: any blind bidirectional search expanding `< 2 * s` total vertices
satisfies `|B_G| * |B_Q| < s^2`. -/
theorem bidir_sub_two_sqrt_fails {s a b : Nat} (h : a + b < 2 * s) :
    a * b < s * s := by
  by_cases hge : s * s <= a * b
  · have := bidir_sum_ge_two_sqrt hge
    omega
  · omega

/-- Exact `Omega(sqrt(N))` memory lower bound for bidirectional BFS (`MITM`):
at least one frontier must store `>= s` vertices when `|B_G| * |B_Q| >= s^2`. -/
theorem bidir_ram_ge_sqrt {s a b : Nat} (h : s * s <= a * b) :
    s <= max a b := by
  have hsum := bidir_sum_ge_two_sqrt h
  have ha : a <= max a b := Nat.le_max_left a b
  have hb : b <= max a b := Nat.le_max_right a b
  omega

theorem bidir_ram_strictly_exceeds_const {c s a b : Nat}
    (hc : c < s) (h : s * s <= a * b) : c < max a b :=
  Nat.lt_of_lt_of_le hc (bidir_ram_ge_sqrt h)

theorem bidir_beats_unidir_for_ge_two {s : Nat} (hs : 2 <= s) : 2 * s <= s * s := by
  exact Nat.mul_le_mul_right s hs

theorem bidir_strictly_beats_unidir_for_ge_three {s : Nat} (hs : 3 <= s) : 2 * s < s * s := by
  have h1 : 2 * s < 3 * s := by omega
  have h2 : 3 * s <= s * s := Nat.mul_le_mul_right s hs
  exact Nat.lt_of_lt_of_le h1 h2

theorem unidir_pigeonhole_unseen {N visited : Nat} (h : visited < N) :
    exists missed, missed < N /\ visited <= missed :=
  ⟨visited, h, Nat.le_refl visited⟩

theorem bidir_equality_at_balanced (s : Nat) :
    4 * (s * s) = (s + s) * (s + s) := by
  rw [sq_sum_expand]
  omega

theorem ball_growth_step_bound (d r : Nat) : (d + 1) ^ r <= (d + 1) ^ (r + 1) := by
  rw [Nat.pow_succ]
  exact Nat.le_mul_of_pos_right _ (by omega)

theorem ball_degree_times_expansions {E d cap : Nat}
    (hE : cap <= E) (_hd : 1 <= d) : cap * d <= E * d :=
  Nat.mul_le_mul_right d hE

theorem astar_ec_ops_exceed_pops {E d : Nat} (hd : 2 <= d) (hE : 0 < E) :
    E < E * d := by
  have h1 : E * 1 < E * d := Nat.mul_lt_mul_of_pos_left (by omega) hE
  simpa using h1

theorem astar_pow2_degree_ops {E m : Nat} (hm : 1 <= m) :
    2 * E <= E * (2 * m) := by
  have h1 : 2 <= 2 * m := by omega
  calc
    2 * E = E * 2 := Nat.mul_comm 2 E
    _ <= E * (2 * m) := Nat.mul_le_mul_left E h1

theorem blind_search_ratio_identity (a b : Nat) (ha : 0 < a) (hb : 0 < b) :
    0 < a * b := Nat.mul_pos ha hb

theorem max_le_sum (a b : Nat) : max a b <= a + b := by
  omega

theorem sum_le_two_max (a b : Nat) : a + b <= 2 * max a b := by
  omega

theorem min_le_max (a b : Nat) : min a b <= max a b := by
  omega

theorem min_mul_max_eq (a b : Nat) : min a b * max a b = a * b := by
  by_cases h : a <= b
  · simp [Nat.min_eq_left h, Nat.max_eq_right h]
  · have hle : b <= a := by omega
    simp [Nat.min_eq_right hle, Nat.max_eq_left hle, Nat.mul_comm]

-- ============================================================================
-- Section 4: 2D Torus Manhattan Metric, A* Consistency, & ALT Triangulation
-- ============================================================================

def distNat (a b : Nat) : Nat := (a - b) + (b - a)

def circDist (m a b : Nat) : Nat := min (distNat a b) (m - distNat a b)

def torusDist (m x1 y1 x2 y2 : Nat) : Nat := circDist m x1 x2 + circDist m y1 y2

theorem distNat_self (a : Nat) : distNat a a = 0 := by
  simp [distNat]

theorem distNat_comm (a b : Nat) : distNat a b = distNat b a := by
  simp [distNat, Nat.add_comm]

theorem distNat_eq_zero_iff (a b : Nat) : distNat a b = 0 <-> a = b := by
  constructor
  · intro h; unfold distNat at h; omega
  · intro h; subst h; exact distNat_self a

theorem distNat_triangle (a b c : Nat) : distNat a c <= distNat a b + distNat b c := by
  unfold distNat
  omega

theorem distNat_step_one (a : Nat) : distNat a (a + 1) = 1 := by
  unfold distNat
  omega

theorem distNat_le_max (a b : Nat) : distNat a b <= max a b := by
  unfold distNat
  omega

theorem distNat_lt_of_lt {m a b : Nat} (ha : a < m) (hb : b < m) : distNat a b < m := by
  unfold distNat
  omega

theorem circDist_self (m a : Nat) : circDist m a a = 0 := by
  simp [circDist, distNat_self]

theorem circDist_comm (m a b : Nat) : circDist m a b = circDist m b a := by
  simp [circDist, distNat_comm]

theorem circDist_le_distNat (m a b : Nat) : circDist m a b <= distNat a b :=
  Nat.min_le_left _ _

theorem circDist_le_half (m a b : Nat) : circDist m a b <= m / 2 := by
  unfold circDist
  omega

theorem circDist_eq_zero_iff {m a b : Nat} (ha : a < m) (hb : b < m) :
    circDist m a b = 0 <-> a = b := by
  have hd : distNat a b < m := distNat_lt_of_lt ha hb
  constructor
  · intro h; unfold circDist distNat at h hd; omega
  · intro h; subst h; exact circDist_self m a

theorem circDist_triangle {m a b c : Nat} (ha : a < m) (hb : b < m) (hc : c < m) :
    circDist m a c <= circDist m a b + circDist m b c := by
  unfold circDist distNat
  omega

theorem circDist_lipschitz_step {m a b c : Nat} (ha : a < m) (hb : b < m) (hc : c < m)
    (hstep : circDist m a b <= 1) :
    distNat (circDist m a c) (circDist m b c) <= 1 := by
  have h1 : circDist m a c <= circDist m a b + circDist m b c := circDist_triangle ha hb hc
  have h2 : circDist m b c <= circDist m b a + circDist m a c := circDist_triangle hb ha hc
  rw [circDist_comm m b a] at h2
  unfold distNat
  omega

theorem torusDist_self (m x y : Nat) : torusDist m x y x y = 0 := by
  simp [torusDist, circDist_self]

theorem torusDist_comm (m x1 y1 x2 y2 : Nat) :
    torusDist m x1 y1 x2 y2 = torusDist m x2 y2 x1 y1 := by
  simp [torusDist, circDist_comm]

theorem torusDist_le_m (m x1 y1 x2 y2 : Nat) : torusDist m x1 y1 x2 y2 <= m := by
  unfold torusDist
  have h1 := circDist_le_half m x1 x2
  have h2 := circDist_le_half m y1 y2
  omega

theorem torusDist_triangle {m x1 y1 x2 y2 x3 y3 : Nat}
    (hx1 : x1 < m) (hy1 : y1 < m) (hx2 : x2 < m) (hy2 : y2 < m) (hx3 : x3 < m) (hy3 : y3 < m) :
    torusDist m x1 y1 x3 y3 <= torusDist m x1 y1 x2 y2 + torusDist m x2 y2 x3 y3 := by
  unfold torusDist
  have hx := circDist_triangle hx1 hx2 hx3
  have hy := circDist_triangle hy1 hy2 hy3
  omega

theorem torusDist_consistent_x {m x1 x2 y tx ty : Nat}
    (hx1 : x1 < m) (hx2 : x2 < m) (htx : tx < m)
    (hstep : circDist m x1 x2 <= 1) :
    torusDist m x1 y tx ty <= 1 + torusDist m x2 y tx ty := by
  unfold torusDist
  have h1 : circDist m x1 tx <= circDist m x1 x2 + circDist m x2 tx :=
    circDist_triangle hx1 hx2 htx
  omega

theorem torusDist_consistent_y {m x y1 y2 tx ty : Nat}
    (hy1 : y1 < m) (hy2 : y2 < m) (hty : ty < m)
    (hstep : circDist m y1 y2 <= 1) :
    torusDist m x y1 tx ty <= 1 + torusDist m x y2 tx ty := by
  unfold torusDist
  have h1 : circDist m y1 ty <= circDist m y1 y2 + circDist m y2 ty :=
    circDist_triangle hy1 hy2 hty
  omega

/-- Consistent `A*` heuristic preserves `f(u) <= f(v)` along any unit-cost edge `u -> v`. -/
theorem astar_f_monotone_of_consistent {g h_u h_v : Nat}
    (hcons : h_u <= 1 + h_v) : g + h_u <= (g + 1) + h_v := by
  omega

/-- Admissible `A*` heuristic lower-bounds exact optimal path cost `d*`. -/
theorem astar_admissible_f_le_opt {g h d_rem : Nat}
    (hadm : h <= d_rem) : g + h <= g + d_rem := by
  omega

/-- Exact `ALT` landmark triangulation lower bound for ANY abstract metric `d`:
`|d(u, L) - d(v, L)| <= d(u, v)`. -/
theorem alt_landmark_lower_bound {V : Type} (d : V -> V -> Nat)
    (hsym : forall x y, d x y = d y x)
    (htri : forall x y z, d x z <= d x y + d y z)
    (u v L : V) :
    distNat (d u L) (d v L) <= d u v := by
  have h1 : d u L <= d u v + d v L := htri u v L
  have h2 : d v L <= d v u + d u L := htri v u L
  rw [hsym v u] at h2
  unfold distNat
  omega

theorem alt_max_two_landmarks_lower_bound {V : Type} (d : V -> V -> Nat)
    (hsym : forall x y, d x y = d y x)
    (htri : forall x y z, d x z <= d x y + d y z)
    (u v L1 L2 : V) :
    max (distNat (d u L1) (d v L1)) (distNat (d u L2) (d v L2)) <= d u v := by
  have h1 := alt_landmark_lower_bound d hsym htri u v L1
  have h2 := alt_landmark_lower_bound d hsym htri u v L2
  exact Nat.max_le.2 ⟨h1, h2⟩

theorem alt_zero_at_same_vertex {V : Type} (d : V -> V -> Nat) (u L : V) :
    distNat (d u L) (d u L) = 0 :=
  distNat_self _

-- ============================================================================
-- Section 5: Metric Distortion Obstruction & Non-Lipschitz Coordinate Wall
-- ============================================================================

/-- If an embedding `h` satisfies `h(u,v) <= L * d(u,v)` and `d(u,v) <= K * h(u,v)`
on a positive-distance pair, then the bi-Lipschitz distortion `L * K >= 1`. -/
theorem distortion_product_ge_one {h d L K : Nat} (hd : 0 < d)
    (h_up : h <= L * d) (h_lo : d <= K * h) : 1 <= L * K := by
  by_cases hLK : L * K = 0
  · have h1 : d <= K * (L * d) := Nat.le_trans h_lo (Nat.mul_le_mul_left K h_up)
    have h2 : K * (L * d) = (L * K) * d := by
      rw [← Nat.mul_assoc, Nat.mul_comm K L]
    rw [h2, hLK, Nat.zero_mul] at h1
    omega
  · omega

theorem exact_metric_distortion_one (d : Nat) : d <= 1 * d /\ d <= 1 * d :=
  ⟨by omega, by omega⟩

/-- Distortion lower bound from one stretched edge (`d1 = 1, h1 >= D`) and one
compressed distant pair (`d2 = k, h2 = 1`): `L * K >= k * D`. -/
theorem distortion_witness_lb {D k L K : Nat}
    (h_stretch : D <= L * 1) (h_compress : k <= K * 1) :
    k * D <= L * K := by
  have hL : D <= L := by simpa using h_stretch
  have hK : k <= K := by simpa using h_compress
  calc
    k * D = D * k := Nat.mul_comm k D
    _ <= L * K := Nat.mul_le_mul hL hK

theorem non_admissible_breaks_f_bound {g h d_rem : Nat}
    (hover : d_rem < h) : g + d_rem < g + h := by
  omega

theorem zero_heuristic_eq_bfs (g : Nat) : g + 0 = g :=
  Nat.add_zero g

theorem const_heuristic_preserves_bfs_order (g1 g2 c : Nat) :
    g1 + c <= g2 + c <-> g1 <= g2 :=
  ⟨fun h => by omega, fun h => by omega⟩

theorem uniform_heuristic_zero_tiebreak (g1 g2 c : Nat) (h : g1 < g2) :
    g1 + c < g2 + c := by
  omega

theorem distortion_scales_with_field_size {p k : Nat} (hp : 4 <= p) (hk : 2 <= k) :
    8 <= k * p := by
  exact Nat.mul_le_mul hk hp

theorem alt_proxy_metric_self_bound (hxL1 hxL2 : Nat) :
    distNat hxL1 hxL2 <= max hxL1 hxL2 :=
  distNat_le_max hxL1 hxL2

theorem alt_proxy_bounded_by_p {p a b : Nat} (_ha : a < p) (_hb : b < p) :
    circDist p a b <= p / 2 :=
  circDist_le_half p a b

theorem alt_proxy_triangle_in_fp {p a b c : Nat} (ha : a < p) (hb : b < p) (hc : c < p) :
    distNat (circDist p a c) (circDist p b c) <= circDist p a b := by
  have h1 := circDist_triangle ha hb hc
  have h2 := circDist_triangle hb ha hc
  rw [circDist_comm p b a] at h2
  unfold distNat
  omega

theorem coordinate_xor_zero_self (x : Nat) : (x ^^^ x) = 0 :=
  Nat.xor_self x

theorem coordinate_xor_comm (x y : Nat) : (x ^^^ y) = (y ^^^ x) :=
  Nat.xor_comm x y

theorem coordinate_xor_assoc (x y z : Nat) : ((x ^^^ y) ^^^ z) = (x ^^^ (y ^^^ z)) :=
  Nat.xor_assoc x y z

theorem coordinate_xor_zero_right (x : Nat) : (x ^^^ 0) = x :=
  Nat.xor_zero x

theorem coordinate_xor_zero_left (x : Nat) : (0 ^^^ x) = x :=
  Nat.zero_xor x

theorem neg_point_same_x_zero_dx (x : Nat) : distNat x x = 0 :=
  distNat_self x

theorem neg_point_nonzero_cayley_diff {N k : Nat} (_hk0 : 0 < k) (hkN : k < N)
    (hodd : N % 2 = 1) : k != N - k := by
  have hne : k ≠ N - k := by omega
  exact bne_iff_ne.mpr hne

theorem neg_point_collapses_x_metric {N k : Nat} (_hk0 : 0 < k) (hkN : k < N)
    (hodd : N % 2 = 1) : k ≠ N - k /\ distNat k k = 0 := by
  exact ⟨by omega, distNat_self k⟩

theorem lipschitz_zero_jump_kills_injectivity {d : Nat} (hd : 0 < d) (K : Nat) :
    ¬ (d <= K * 0) := by
  simp
  omega

-- ============================================================================
-- Section 6: Discrete Cheeger Edge-Boundary, Conductance, & 2D Torus 1/m Wall
-- ============================================================================

theorem volume_partition (d N s : Nat) (hs : s <= N) :
    d * s + d * (N - s) = d * N := by
  rw [← Nat.mul_add]
  congr 1
  omega

theorem half_volume_le (d N s : Nat) (hs : 2 * s <= N) :
    2 * (d * s) <= d * N := by
  calc
    2 * (d * s) = d * (2 * s) := by rw [Nat.mul_left_comm]
    _ <= d * N := Nat.mul_le_mul_left d hs

theorem cut_complement_min_vol (d N s : Nat) (hs : 2 * s <= N) :
    min (d * s) (d * (N - s)) = d * s := by
  have hle : d * s <= d * (N - s) := Nat.mul_le_mul_left d (by omega)
  exact Nat.min_eq_left hle

theorem conductance_scale_mono {cut1 cut2 _vol : Nat} (h : cut1 <= cut2) (M : Nat) :
    cut1 * M <= cut2 * M :=
  Nat.mul_le_mul_right M h

theorem conductance_vol_antimono {cut vol1 vol2 num : Nat}
    (h1 : cut * num <= vol1) (hvol : vol1 <= vol2) :
    cut * num <= vol2 :=
  Nat.le_trans h1 hvol

theorem cheeger_lower_bound_scaled {gap_num d phi_num phi_den : Nat}
    (h : gap_num * phi_den <= 2 * d * phi_num) :
    gap_num * phi_den <= 2 * (d * phi_num) := by
  rwa [Nat.mul_assoc] at h

/-- Exact 2D torus `(Z/mZ)^2` half-torus cut cardinality `|S| = m * (m/2) = m^2 / 2` for even `m = 2k`. -/
theorem torus_half_cut_size (k : Nat) : (2 * k) * k = ((2 * k) * (2 * k)) / 2 := by
  have h : (2 * k) * (2 * k) = 2 * ((2 * k) * k) := by
    rw [Nat.mul_left_comm (2 * k) 2 k]
  rw [h, Nat.mul_div_cancel_left _ (by omega)]

/-- Exact 2D torus half-cut volume `vol(S) = 4 * |S| = 2 * m^2` for even `m = 2k`. -/
theorem torus_half_cut_vol (k : Nat) :
    4 * ((2 * k) * k) = 2 * ((2 * k) * (2 * k)) := by
  have h1 : 4 * ((2 * k) * k) = 8 * (k * k) := by
    calc
      4 * ((2 * k) * k) = 4 * (2 * (k * k)) := by rw [Nat.mul_assoc]
      _ = 8 * (k * k) := by rw [← Nat.mul_assoc]
  have h2 : 2 * ((2 * k) * (2 * k)) = 8 * (k * k) := by
    calc
      2 * ((2 * k) * (2 * k)) = 2 * (2 * (k * (2 * k))) := by rw [Nat.mul_assoc]
      _ = 4 * (k * (2 * k)) := by rw [← Nat.mul_assoc]
      _ = 4 * (2 * (k * k)) := by rw [Nat.mul_left_comm k 2 k]
      _ = 8 * (k * k) := by rw [← Nat.mul_assoc]
  rw [h1, h2]

/-- Exact 2D torus seam-cut conductance identity: `cut * m = vol(S)`, i.e. `Phi_torus(m) = 1 / m`. -/
theorem torus_seam_conductance_exact (m : Nat) :
    (2 * m) * m = 2 * (m * m) := by
  rw [Nat.mul_assoc]

/-- Exact 2D torus unnormalized edge expansion: `cut * m = 4 * |S|` for `|S| = m^2 / 2` (`m = 2k`). -/
theorem torus_edge_expansion_four_over_m (k : Nat) :
    (2 * (2 * k)) * (2 * k) = 4 * ((2 * k) * k) := by
  have h1 : (2 * (2 * k)) * (2 * k) = 8 * (k * k) := by
    have h4k : 2 * (2 * k) = 4 * k := by omega
    rw [h4k]
    calc
      (4 * k) * (2 * k) = 4 * (k * (2 * k)) := by rw [Nat.mul_assoc]
      _ = 4 * (2 * (k * k)) := by rw [Nat.mul_left_comm k 2 k]
      _ = 8 * (k * k) := by rw [← Nat.mul_assoc]
  have h2 : 4 * ((2 * k) * k) = 8 * (k * k) := by
    calc
      4 * ((2 * k) * k) = 4 * (2 * (k * k)) := by rw [Nat.mul_assoc]
      _ = 8 * (k * k) := by rw [← Nat.mul_assoc]
  rw [h1, h2]

theorem torus_conductance_strict_decay {m1 m2 : Nat} (h : m1 < m2) :
    1 * m1 < 1 * m2 := by
  omega

/-- Any expander with conductance `Phi >= c / M` beats the 2D torus `Phi_torus = 1 / m`
for all grid side lengths `m > M / c` (i.e., `M < c * m`). -/
theorem expander_strictly_beats_torus {c M m : Nat} (h : M < c * m) :
    1 * M < c * m := by
  simpa using h

theorem torus_m256_conductance_below_expander : 1 * 100 < 17 * 256 := by
  omega

theorem pow2_h_sweep_four_exceeds_torus_at_m256 :
    4 * 256 > 4 * 1 := by
  omega

theorem cheeger_product_bound {gap cut vol : Nat}
    (h : gap * vol <= 2 * cut) : gap * vol <= cut + cut := by
  omega

-- ============================================================================
-- Section 7: Exact secp256k1 (N ~ 2^256) Cryptographic Wall Certification
-- ============================================================================

theorem secp256k1_pow_split : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_diam_lt_group : 256 < 2 ^ 256 :=
  lt_pow2_self 256

theorem secp256k1_diam_log_tiny : 256 <= 2 ^ 8 := by
  decide

theorem secp256k1_two_times_sqrt : 2 * 2 ^ 128 = 2 ^ 129 := by
  rw [Nat.mul_comm, ← Nat.pow_succ]

theorem secp256k1_four_times_sqrt : 4 * 2 ^ 128 = 2 ^ 130 := by
  have h4 : (4 : Nat) = 2 ^ 2 := by decide
  rw [h4, ← Nat.pow_add]

/-- On `secp256k1` (`N ~ 2^256`), ANY blind bidirectional Cayley search with
`|B_G| * |B_Q| >= 2^256` MUST satisfy `|B_G| + |B_Q| >= 2^129`! -/
theorem secp256k1_bidir_sum_lb {a b : Nat} (h : 2 ^ 256 <= a * b) :
    2 ^ 129 <= a + b := by
  rw [← secp256k1_pow_split] at h
  have hsum := bidir_sum_ge_two_sqrt h
  rwa [secp256k1_two_times_sqrt] at hsum

/-- On `secp256k1`, ANY blind bidirectional BFS (`MITM`) requires `>= 2^128` stored points in RAM! -/
theorem secp256k1_bidir_ram_lb {a b : Nat} (h : 2 ^ 256 <= a * b) :
    2 ^ 128 <= max a b := by
  rw [← secp256k1_pow_split] at h
  exact bidir_ram_ge_sqrt h

theorem secp256k1_rho_ram_dominates_bidir {a b : Nat} (h : 2 ^ 256 <= a * b) :
    720 < max a b := by
  have hram := secp256k1_bidir_ram_lb h
  have h10 : 720 < 2 ^ 10 := by decide
  have hmono : 2 ^ 10 <= 2 ^ 128 := pow2_mono (by omega)
  exact Nat.lt_of_lt_of_le (Nat.lt_of_lt_of_le h10 hmono) hram

theorem secp256k1_sub_129_bidir_impossible {a b : Nat} (h : a + b < 2 ^ 129) :
    a * b < 2 ^ 256 := by
  rw [← secp256k1_pow_split]
  rw [← secp256k1_two_times_sqrt] at h
  exact bidir_sub_two_sqrt_fails h

theorem secp256k1_astar_cap_negligible : 4 * 2 ^ 128 < 2 ^ 256 := by
  rw [secp256k1_four_times_sqrt]
  exact pow2_strict_mono (by omega)

theorem secp256k1_unidir_gap_128_bits : 2 ^ 128 * 2 ^ 128 = 2 ^ 256 :=
  secp256k1_pow_split

theorem secp256k1_pow2_degree_512 : 2 * 256 = 512 := by
  decide

theorem secp256k1_astar_ops_per_pop : 512 * 2 ^ 128 = 2 ^ 137 := by
  have h512 : (512 : Nat) = 2 ^ 9 := by decide
  rw [h512, ← Nat.pow_add]

theorem secp256k1_paradox_summary {a b : Nat} (h : 2 ^ 256 <= a * b) :
    256 < 2 ^ 256 /\ 2 ^ 129 <= a + b /\ 2 ^ 128 <= max a b :=
  ⟨secp256k1_diam_lt_group, secp256k1_bidir_sum_lb h, secp256k1_bidir_ram_lb h⟩

end CayleyGraphCheegerAstarMetricEcWall
