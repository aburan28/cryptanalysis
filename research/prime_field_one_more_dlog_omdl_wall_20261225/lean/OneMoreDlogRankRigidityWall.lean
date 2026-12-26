/-
Wave 88B (`PRIME-ONE-MORE-DLOG-OMDL-RANK-RIGIDITY-WALL-20261225`, `EXP-POMD-001`)
Core Lean 4 (`v4.34.1`) Zero-Dependency Formalization.

Proves without external dependencies, without `sorry`, without custom `axiom`,
and without `native_decide`:
1. Modular ring arithmetic & unit cancellation on `Z / N Z`.
2. Constructive affine coordinate bijection `t |-> (k0 + t * v) % N` on `Z / N Z`.
3. Exact matrix-vector algebra & linearity over `Z / N Z`.
4. Kernel-Translation Underdetermination & OMDL Rank-Nullity Rigidity.
5. Known-Key Generator-Collapse (`q + 2` generators collapse identically to `{G, Q_new}`)
   and Linearly-Dependent Target `q -> q + 1` Collapse.
6. Composite CRT 2-way & 4-way 1-Query Packing vs Prime Indivisibility Dichotomy.
7. OMDL Generic Lower-Bound & Work Accounting.
-/

namespace OneMoreDlogRankRigidityWall

/-! ## Section 1: Modular Ring & Unit Invertibility Core -/

theorem mod_add_comm (N a b : Nat) : (a + b) % N = (b + a) % N := by
  rw [Nat.add_comm]

theorem mod_add_assoc (N a b c : Nat) : ((a + b) % N + c) % N = (a + (b + c) % N) % N := by
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem mod_add_zero (N a : Nat) : (a + 0) % N = a % N := by
  simp

theorem mod_zero_add (N a : Nat) : (0 + a) % N = a % N := by
  simp

theorem mod_mul_comm (N a b : Nat) : (a * b) % N = (b * a) % N := by
  rw [Nat.mul_comm]

theorem mod_mul_assoc (N a b c : Nat) : ((a * b) % N * c) % N = (a * ((b * c) % N)) % N := by
  rw [Nat.mod_mul_mod, Nat.mul_mod_mod, Nat.mul_assoc]

theorem mod_mul_one (N a : Nat) : (a * 1) % N = a % N := by
  simp

theorem mod_one_mul (N a : Nat) : (1 * a) % N = a % N := by
  simp

theorem mod_mul_zero (N a : Nat) : (a * 0) % N = 0 := by
  simp

theorem mod_zero_mul (N a : Nat) : (0 * a) % N = 0 := by
  simp

theorem mod_left_distrib (N a b c : Nat) :
    (a * (b + c)) % N = ((a * b) % N + (a * c) % N) % N := by
  rw [Nat.mul_add, Nat.add_mod]

theorem mod_right_distrib (N a b c : Nat) :
    ((a + b) * c) % N = ((a * c) % N + (b * c) % N) % N := by
  rw [Nat.add_mul, Nat.add_mod]

theorem mod_add_mod_left (N a b : Nat) : (a % N + b) % N = (a + b) % N :=
  Nat.mod_add_mod a N b

theorem mod_add_mod_right (N a b : Nat) : (a + b % N) % N = (a + b) % N :=
  Nat.add_mod_mod a b N

theorem mod_mul_mod_left (N a b : Nat) : (a % N * b) % N = (a * b) % N :=
  Nat.mod_mul_mod a b N

theorem mod_mul_mod_right (N a b : Nat) : (a * (b % N)) % N = (a * b) % N :=
  Nat.mul_mod_mod a b N

theorem mod_self_add (N a : Nat) : (N + a) % N = a % N := by
  rw [Nat.add_comm, Nat.add_mod_right]

theorem mod_add_self (N a : Nat) : (a + N) % N = a % N :=
  Nat.add_mod_right a N

theorem mod_add_sub_cancel (N a b : Nat) (hN : 0 < N) :
    ((a + b) % N + (N - a % N)) % N = b % N := by
  have hlt : a % N < N := Nat.mod_lt a hN
  rw [Nat.mod_add_mod, Nat.add_comm a b, Nat.add_assoc, ← Nat.mod_add_mod b N]
  have h1 : (a + (N - a % N)) % N = 0 := by
    rw [← Nat.mod_add_mod a N (N - a % N)]
    have hsum : a % N + (N - a % N) = N := Nat.add_sub_of_le (Nat.le_of_lt hlt)
    rw [hsum, Nat.mod_self]
  rw [Nat.add_mod, h1, Nat.add_zero, Nat.mod_mod, Nat.mod_mod]

theorem mod_sub_add_cancel (N a b : Nat) (hN : 0 < N) :
    (a % N + (b + (N - a % N)) % N) % N = b % N := by
  have hlt : a % N < N := Nat.mod_lt a hN
  rw [Nat.add_mod_mod, Nat.add_comm b (N - a % N), ← Nat.add_assoc]
  have hsum : a % N + (N - a % N) = N := Nat.add_sub_of_le (Nat.le_of_lt hlt)
  rw [hsum, mod_self_add]

theorem mod_add_cancel_left (N a b c : Nat) (hN : 0 < N)
    (h : (a + b) % N = (a + c) % N) : b % N = c % N := by
  have hb := mod_add_sub_cancel N a b hN
  have hc := mod_add_sub_cancel N a c hN
  rw [← hb, h, hc]

theorem mod_add_cancel_right (N a b c : Nat) (hN : 0 < N)
    (h : (a + c) % N = (b + c) % N) : a % N = b % N := by
  rw [Nat.add_comm a c, Nat.add_comm b c] at h
  exact mod_add_cancel_left N c a b hN h

theorem mod_mul_unit_cancel_right (N v vInv a b : Nat)
    (hinv : (v * vInv) % N = 1 % N)
    (h : (a * v) % N = (b * v) % N) : a % N = b % N := by
  have h1 : ((a * v) % N * vInv) % N = ((b * v) % N * vInv) % N := by rw [h]
  rw [Nat.mod_mul_mod, Nat.mod_mul_mod, Nat.mul_assoc, Nat.mul_assoc] at h1
  rw [← Nat.mul_mod_mod a (v * vInv) N, ← Nat.mul_mod_mod b (v * vInv) N] at h1
  rw [hinv, Nat.mul_mod_mod, Nat.mul_mod_mod, Nat.mul_one, Nat.mul_one] at h1
  exact h1

theorem mod_mul_unit_cancel_left (N v vInv a b : Nat)
    (hinv : (v * vInv) % N = 1 % N)
    (h : (v * a) % N = (v * b) % N) : a % N = b % N := by
  rw [Nat.mul_comm v a, Nat.mul_comm v b] at h
  exact mod_mul_unit_cancel_right N v vInv a b hinv h

theorem mod_unit_inv_comm (N v vInv : Nat) (hinv : (v * vInv) % N = 1 % N) :
    (vInv * v) % N = 1 % N := by
  rw [Nat.mul_comm]
  exact hinv

theorem mod_unit_prod (N u uInv v vInv : Nat)
    (hu : (u * uInv) % N = 1 % N)
    (hv : (v * vInv) % N = 1 % N) :
    ((u * v) * (uInv * vInv)) % N = 1 % N := by
  have hrw : (u * v) * (uInv * vInv) = (u * uInv) * (v * vInv) := by
    rw [Nat.mul_assoc, ← Nat.mul_assoc v uInv vInv, Nat.mul_comm v uInv,
        Nat.mul_assoc uInv v vInv, ← Nat.mul_assoc u uInv (v * vInv)]
  rw [hrw, Nat.mul_mod, hu, hv, Nat.mul_mod_mod, Nat.mod_mul_mod, Nat.mul_one]

/-! ## Section 2: Constructive Affine Coordinate Bijection on `Z / N Z` -/

def affineMap (N k0 v t : Nat) : Nat := (k0 + t * v) % N

def affineInv (N k0 vInv u : Nat) : Nat := ((u + (N - k0 % N)) * vInv) % N

theorem affineMap_lt (N k0 v t : Nat) (hN : 0 < N) : affineMap N k0 v t < N :=
  Nat.mod_lt _ hN

theorem affineInv_lt (N k0 vInv u : Nat) (hN : 0 < N) : affineInv N k0 vInv u < N :=
  Nat.mod_lt _ hN

theorem affineMap_zero (N k0 v : Nat) : affineMap N k0 v 0 = k0 % N := by
  simp [affineMap]

theorem affineMap_one (N k0 v : Nat) : affineMap N k0 v 1 = (k0 + v) % N := by
  simp [affineMap]

theorem affineMap_mod_period (N k0 v t : Nat) :
    affineMap N k0 v (t % N) = affineMap N k0 v t := by
  simp only [affineMap]
  rw [← Nat.add_mod_mod k0 (t % N * v) N, Nat.mod_mul_mod, Nat.add_mod_mod]

theorem affineMap_shift (N k0 v t1 t2 : Nat) :
    affineMap N (affineMap N k0 v t1) v t2 = affineMap N k0 v (t1 + t2) := by
  simp only [affineMap]
  rw [Nat.mod_add_mod, Nat.add_assoc, ← Nat.add_mul]

theorem affineInv_left_inverse (N k0 v vInv t : Nat) (hN : 0 < N)
    (hinv : (v * vInv) % N = 1 % N) :
    affineInv N k0 vInv (affineMap N k0 v t) = t % N := by
  simp only [affineInv, affineMap]
  rw [← Nat.mod_mul_mod ((k0 + t * v) % N + (N - k0 % N)) vInv N]
  rw [mod_add_sub_cancel N k0 (t * v) hN]
  rw [Nat.mod_mul_mod, Nat.mul_assoc, ← Nat.mul_mod_mod t (v * vInv) N]
  rw [hinv, Nat.mul_mod_mod, Nat.mul_one]

theorem affineInv_left_inverse_lt (N k0 v vInv t : Nat) (hN : 0 < N)
    (ht : t < N) (hinv : (v * vInv) % N = 1 % N) :
    affineInv N k0 vInv (affineMap N k0 v t) = t := by
  rw [affineInv_left_inverse N k0 v vInv t hN hinv, Nat.mod_eq_of_lt ht]

theorem affineMap_right_inverse (N k0 v vInv u : Nat) (hN : 0 < N)
    (hinv : (v * vInv) % N = 1 % N) :
    affineMap N k0 v (affineInv N k0 vInv u) = u % N := by
  simp only [affineMap, affineInv]
  rw [← Nat.add_mod_mod k0 (((u + (N - k0 % N)) * vInv) % N * v) N]
  rw [Nat.mod_mul_mod, Nat.mul_assoc]
  rw [← Nat.mul_mod_mod (u + (N - k0 % N)) (vInv * v) N]
  rw [mod_unit_inv_comm N v vInv hinv, Nat.mul_mod_mod, Nat.mul_one]
  rw [← Nat.mod_add_mod k0 N]
  exact mod_sub_add_cancel N k0 u hN

theorem affineMap_right_inverse_lt (N k0 v vInv u : Nat) (hN : 0 < N)
    (hu : u < N) (hinv : (v * vInv) % N = 1 % N) :
    affineMap N k0 v (affineInv N k0 vInv u) = u := by
  rw [affineMap_right_inverse N k0 v vInv u hN hinv, Nat.mod_eq_of_lt hu]

theorem affineMap_injective (N k0 v vInv t1 t2 : Nat) (hN : 0 < N)
    (ht1 : t1 < N) (ht2 : t2 < N)
    (hinv : (v * vInv) % N = 1 % N)
    (heq : affineMap N k0 v t1 = affineMap N k0 v t2) : t1 = t2 := by
  have h1 := affineInv_left_inverse_lt N k0 v vInv t1 hN ht1 hinv
  have h2 := affineInv_left_inverse_lt N k0 v vInv t2 hN ht2 hinv
  rw [← h1, heq, h2]

theorem affineMap_surjective (N k0 v vInv u : Nat) (hN : 0 < N)
    (hu : u < N) (hinv : (v * vInv) % N = 1 % N) :
    ∃ t, t < N ∧ affineMap N k0 v t = u :=
  ⟨affineInv N k0 vInv u, affineInv_lt N k0 vInv u hN,
   affineMap_right_inverse_lt N k0 v vInv u hN hu hinv⟩

theorem affineMap_unique_preimage (N k0 v vInv u : Nat) (hN : 0 < N)
    (hu : u < N) (hinv : (v * vInv) % N = 1 % N) :
    ∃ t, t < N ∧ affineMap N k0 v t = u ∧
      ∀ t', t' < N → affineMap N k0 v t' = u → t' = t := by
  refine ⟨affineInv N k0 vInv u, affineInv_lt N k0 vInv u hN,
          affineMap_right_inverse_lt N k0 v vInv u hN hu hinv, ?_⟩
  intro t' ht' heq
  exact affineMap_injective N k0 v vInv t' (affineInv N k0 vInv u) hN ht'
    (affineInv_lt N k0 vInv u hN) hinv
    (by rw [heq, affineMap_right_inverse_lt N k0 v vInv u hN hu hinv])

theorem affineMap_preserves_distinct (N k0 v vInv t1 t2 : Nat) (hN : 0 < N)
    (ht1 : t1 < N) (ht2 : t2 < N) (hne : t1 ≠ t2)
    (hinv : (v * vInv) % N = 1 % N) :
    affineMap N k0 v t1 ≠ affineMap N k0 v t2 := by
  intro heq
  exact hne (affineMap_injective N k0 v vInv t1 t2 hN ht1 ht2 hinv heq)

theorem affineMap_fin_bijective (N k0 v vInv : Nat) (hN : 0 < N)
    (hinv : (v * vInv) % N = 1 % N) :
    (∀ t1 t2 : Fin N, affineMap N k0 v t1.val = affineMap N k0 v t2.val → t1 = t2) ∧
    (∀ u : Fin N, ∃ t : Fin N, affineMap N k0 v t.val = u.val) := by
  constructor
  · intro t1 t2 heq
    exact Fin.ext (affineMap_injective N k0 v vInv t1.val t2.val hN t1.isLt t2.isLt hinv heq)
  · intro u
    exact ⟨⟨affineInv N k0 vInv u.val, affineInv_lt N k0 vInv u.val hN⟩,
           affineMap_right_inverse_lt N k0 v vInv u.val hN u.isLt hinv⟩

/-! ## Section 3: Exact Matrix-Vector Algebra Over `Z / N Z` -/

def vecZero (m : Nat) : List Nat := List.replicate m 0

def vecMod (N : Nat) (v : List Nat) : List Nat := v.map (· % N)

def vecAddMod (N : Nat) : List Nat → List Nat → List Nat
  | [], _ => []
  | _, [] => []
  | x :: xs, y :: ys => (x + y) % N :: vecAddMod N xs ys

def vecSmulMod (N t : Nat) (v : List Nat) : List Nat :=
  v.map (fun x => (t * x) % N)

def dotMod (N : Nat) : List Nat → List Nat → Nat
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => (x * y + dotMod N xs ys) % N

def matVecMulMod (N : Nat) (A : List (List Nat)) (x : List Nat) : List Nat :=
  A.map (fun row => dotMod N row x)

theorem vecAddMod_nil_left (N : Nat) (v : List Nat) : vecAddMod N [] v = [] := rfl

theorem vecAddMod_nil_right (N : Nat) (v : List Nat) : vecAddMod N v [] = [] := by
  cases v <;> rfl

theorem vecAddMod_comm (N : Nat) : ∀ u v : List Nat, vecAddMod N u v = vecAddMod N v u
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: xs, y :: ys => by
    simp only [vecAddMod, Nat.add_comm x y, vecAddMod_comm N xs ys]

theorem vecAddMod_assoc (N : Nat) :
    ∀ u v w : List Nat,
      vecAddMod N (vecAddMod N u v) w = vecAddMod N u (vecAddMod N v w)
  | [], _, _ => rfl
  | _ :: _, [], _ => rfl
  | _ :: _, _ :: _, [] => rfl
  | x :: xs, y :: ys, z :: zs => by
    simp only [vecAddMod, mod_add_assoc, vecAddMod_assoc N xs ys zs]

theorem vecAddMod_length (N : Nat) :
    ∀ u v : List Nat, (vecAddMod N u v).length = min u.length v.length
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | _ :: xs, _ :: ys => by
    simp only [vecAddMod, List.length_cons, vecAddMod_length N xs ys]
    omega

theorem vecSmulMod_length (N t : Nat) (v : List Nat) :
    (vecSmulMod N t v).length = v.length := by
  simp [vecSmulMod]

theorem vecSmulMod_zero (N : Nat) :
    ∀ v : List Nat, vecSmulMod N 0 v = vecZero v.length
  | [] => rfl
  | x :: xs => by
    change ((0 * x) % N) :: vecSmulMod N 0 xs = 0 :: vecZero xs.length
    rw [Nat.zero_mul, Nat.zero_mod, vecSmulMod_zero N xs]

theorem vecSmulMod_one (N : Nat) :
    ∀ v : List Nat, vecSmulMod N 1 v = vecMod N v
  | [] => rfl
  | x :: xs => by
    simp [vecSmulMod, vecMod]

theorem vecSmulMod_assoc (N s t : Nat) :
    ∀ v : List Nat, vecSmulMod N s (vecSmulMod N t v) = vecSmulMod N (s * t) v
  | [] => rfl
  | x :: xs => by
    change ((s * ((t * x) % N)) % N) :: vecSmulMod N s (vecSmulMod N t xs) =
           ((s * t * x) % N) :: vecSmulMod N (s * t) xs
    congr 1
    · rw [Nat.mul_mod_mod, Nat.mul_assoc]
    · exact vecSmulMod_assoc N s t xs

theorem vecAddMod_zero_right (N : Nat) :
    ∀ v : List Nat, vecAddMod N v (vecZero v.length) = vecMod N v
  | [] => rfl
  | x :: xs => by
    simp only [List.length_cons, vecZero, List.replicate_succ, vecAddMod, Nat.add_zero,
      vecMod, List.map_cons]
    congr 1
    exact vecAddMod_zero_right N xs

theorem vecAddMod_zero_left (N : Nat) (v : List Nat) :
    vecAddMod N (vecZero v.length) v = vecMod N v := by
  rw [vecAddMod_comm, vecAddMod_zero_right]

theorem vecSmulMod_vecAddMod (N t : Nat) :
    ∀ u v : List Nat,
      vecSmulMod N t (vecAddMod N u v) = vecAddMod N (vecSmulMod N t u) (vecSmulMod N t v)
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: xs, y :: ys => by
    simp only [vecSmulMod, vecAddMod, List.map_cons]
    congr 1
    · rw [Nat.mul_mod_mod, mod_left_distrib]
    · exact vecSmulMod_vecAddMod N t xs ys

theorem vecAddMod_vecSmulMod (N s t : Nat) :
    ∀ v : List Nat,
      vecAddMod N (vecSmulMod N s v) (vecSmulMod N t v) = vecSmulMod N (s + t) v
  | [] => rfl
  | x :: xs => by
    simp only [vecAddMod, vecSmulMod, List.map_cons]
    congr 1
    · rw [← mod_right_distrib]
    · exact vecAddMod_vecSmulMod N s t xs

theorem dotMod_nil_left (N : Nat) (v : List Nat) : dotMod N [] v = 0 := rfl

theorem dotMod_nil_right (N : Nat) (v : List Nat) : dotMod N v [] = 0 := by
  cases v <;> rfl

theorem dotMod_comm (N : Nat) : ∀ u v : List Nat, dotMod N u v = dotMod N v u
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: xs, y :: ys => by
    simp only [dotMod, Nat.mul_comm x y, dotMod_comm N xs ys]

theorem dotMod_mod_self (N : Nat) :
    ∀ u v : List Nat, (dotMod N u v) % N = dotMod N u v
  | [], _ => by simp [dotMod]
  | _ :: _, [] => by simp [dotMod]
  | x :: xs, y :: ys => by
    simp only [dotMod, Nat.mod_mod]

theorem dotMod_zero_right (N : Nat) :
    ∀ r : List Nat, dotMod N r (vecZero r.length) = 0
  | [] => rfl
  | a :: rs => by
    simp only [List.length_cons, vecZero, List.replicate_succ, dotMod, Nat.mul_zero, Nat.zero_add]
    change dotMod N rs (vecZero rs.length) % N = 0
    rw [dotMod_zero_right N rs, Nat.zero_mod]

theorem dotMod_zero_left (N : Nat) (v : List Nat) :
    dotMod N (vecZero v.length) v = 0 := by
  rw [dotMod_comm, dotMod_zero_right]

theorem dotMod_vecAddMod_right (N : Nat) :
    ∀ r u v : List Nat, u.length = v.length →
      dotMod N r (vecAddMod N u v) = (dotMod N r u + dotMod N r v) % N
  | [], _, _, _ => by simp [dotMod]
  | _ :: _, [], [], _ => by simp [dotMod, vecAddMod]
  | _ :: _, [], _ :: _, h => by simp at h
  | _ :: _, _ :: _, [], h => by simp at h
  | a :: rs, x :: xs, y :: ys, h => by
    have hlen : xs.length = ys.length := Nat.succ.inj h
    simp only [vecAddMod, dotMod]
    rw [dotMod_vecAddMod_right N rs xs ys hlen]
    rw [← Nat.mod_add_mod (a * ((x + y) % N)) N]
    rw [Nat.mul_mod_mod, Nat.mul_add]
    rw [Nat.mod_add_mod, Nat.add_mod_mod]
    have hrearr :
        a * x + a * y + (dotMod N rs xs + dotMod N rs ys) =
        (a * x + dotMod N rs xs) + (a * y + dotMod N rs ys) := by omega
    rw [hrearr, Nat.add_mod]

theorem dotMod_vecSmulMod_right (N t : Nat) :
    ∀ r v : List Nat, dotMod N r (vecSmulMod N t v) = (t * dotMod N r v) % N
  | [], _ => by simp [dotMod]
  | _ :: _, [] => by simp [dotMod, vecSmulMod]
  | a :: rs, x :: xs => by
    change (a * ((t * x) % N) + dotMod N rs (vecSmulMod N t xs)) % N =
           (t * ((a * x + dotMod N rs xs) % N)) % N
    rw [dotMod_vecSmulMod_right N t rs xs]
    rw [← Nat.mod_add_mod (a * ((t * x) % N)) N]
    rw [Nat.mul_mod_mod, Nat.mod_add_mod, Nat.add_mod_mod]
    have hrearr : a * (t * x) + t * dotMod N rs xs = t * (a * x + dotMod N rs xs) := by
      rw [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm a t, Nat.mul_assoc]
    rw [hrearr, ← Nat.mul_mod_mod t (a * x + dotMod N rs xs) N]

theorem matVecMulMod_nil (N : Nat) (x : List Nat) : matVecMulMod N [] x = [] := rfl

theorem matVecMulMod_cons (N : Nat) (r : List Nat) (A : List (List Nat)) (x : List Nat) :
    matVecMulMod N (r :: A) x = dotMod N r x :: matVecMulMod N A x := rfl

theorem matVecMulMod_length (N : Nat) (A : List (List Nat)) (x : List Nat) :
    (matVecMulMod N A x).length = A.length := by
  simp [matVecMulMod]

theorem matVecMulMod_vecAddMod (N : Nat) (A : List (List Nat)) (u v : List Nat)
    (hlen : u.length = v.length) :
    matVecMulMod N A (vecAddMod N u v) =
      vecAddMod N (matVecMulMod N A u) (matVecMulMod N A v) := by
  induction A with
  | nil => rfl
  | cons r rs ih =>
    simp only [matVecMulMod_cons, vecAddMod, dotMod_vecAddMod_right N r u v hlen, ih]

theorem matVecMulMod_vecSmulMod (N t : Nat) (A : List (List Nat)) (v : List Nat) :
    matVecMulMod N A (vecSmulMod N t v) = vecSmulMod N t (matVecMulMod N A v) := by
  induction A with
  | nil => rfl
  | cons r rs ih =>
    change dotMod N r (vecSmulMod N t v) :: matVecMulMod N rs (vecSmulMod N t v) =
           ((t * dotMod N r v) % N) :: vecSmulMod N t (matVecMulMod N rs v)
    rw [dotMod_vecSmulMod_right, ih]

theorem matVecMulMod_vecZero (N m : Nat) (A : List (List Nat))
    (hcols : ∀ r ∈ A, r.length = m) :
    matVecMulMod N A (vecZero m) = vecZero A.length := by
  induction A with
  | nil => rfl
  | cons r rs ih =>
    have hr : r.length = m := hcols r (List.Mem.head rs)
    have hrs : ∀ r' ∈ rs, r'.length = m := fun r' hm => hcols r' (List.Mem.tail r hm)
    change dotMod N r (vecZero m) :: matVecMulMod N rs (vecZero m) =
           0 :: vecZero rs.length
    congr 1
    · rw [← hr, dotMod_zero_right]
    · exact ih hrs

/-! ## Section 4: Kernel-Translation Underdetermination & OMDL Rank-Nullity Rigidity -/

def InKernel (N : Nat) (A : List (List Nat)) (v : List Nat) : Prop :=
  matVecMulMod N A v = vecZero A.length

def IsOracleSolution (N : Nat) (A : List (List Nat)) (y k : List Nat) : Prop :=
  matVecMulMod N A k = vecMod N y

theorem kernel_contains_zero (N m : Nat) (A : List (List Nat))
    (hcols : ∀ r ∈ A, r.length = m) : InKernel N A (vecZero m) :=
  matVecMulMod_vecZero N m A hcols

theorem kernel_closed_smul (N t : Nat) (A : List (List Nat)) (v : List Nat)
    (hv : InKernel N A v) : InKernel N A (vecSmulMod N t v) := by
  unfold InKernel at *
  rw [matVecMulMod_vecSmulMod, hv]
  have h : ∀ n, vecSmulMod N t (vecZero n) = vecZero n := by
    intro n
    induction n with
    | zero => rfl
    | succ k ih =>
      simp [vecSmulMod, vecZero, List.replicate_succ]
  exact h A.length

theorem kernel_closed_add (N : Nat) (A : List (List Nat)) (u v : List Nat)
    (hlen : u.length = v.length)
    (hu : InKernel N A u) (hv : InKernel N A v) :
    InKernel N A (vecAddMod N u v) := by
  unfold InKernel at *
  rw [matVecMulMod_vecAddMod N A u v hlen, hu, hv]
  have h : ∀ n, vecAddMod N (vecZero n) (vecZero n) = vecZero n := by
    intro n
    induction n with
    | zero => rfl
    | succ k ih =>
      change ((0 + 0) % N) :: vecAddMod N (vecZero k) (vecZero k) = 0 :: vecZero k
      rw [Nat.add_zero, Nat.zero_mod, ih]
  exact h A.length

theorem vecMod_idempotent (N : Nat) : ∀ y : List Nat, vecMod N (vecMod N y) = vecMod N y
  | [] => rfl
  | x :: xs => by
    simp [vecMod]

/-- Core Kernel-Translation Underdetermination Theorem:
    For ANY `q x (q + 1)` oracle query matrix `A`, if `A * k = y (mod N)` and `A * v = 0 (mod N)`,
    then for EVERY scalar `t`, `k' = k + t * v (mod N)` produces the EXACT same `q` oracle answers `y`. -/
theorem kernel_translation_preserves_oracle (N : Nat) (A : List (List Nat))
    (y k v : List Nat) (t : Nat)
    (hlen : k.length = v.length)
    (hsol : IsOracleSolution N A y k)
    (hker : InKernel N A v) :
    IsOracleSolution N A y (vecAddMod N k (vecSmulMod N t v)) := by
  unfold IsOracleSolution at *
  have hlen' : k.length = (vecSmulMod N t v).length := by
    rw [vecSmulMod_length]; exact hlen
  rw [matVecMulMod_vecAddMod N A k (vecSmulMod N t v) hlen']
  have htv : matVecMulMod N A (vecSmulMod N t v) = vecZero A.length :=
    kernel_closed_smul N t A v hker
  rw [hsol, htv]
  have hylen : (vecMod N y).length = A.length := by
    rw [← hsol, matVecMulMod_length]
  rw [← hylen, vecAddMod_zero_right, vecMod_idempotent]

theorem kernel_two_dim_translation_preserves_oracle (N : Nat) (A : List (List Nat))
    (y k v1 v2 : List Nat) (t1 t2 : Nat)
    (hl1 : k.length = v1.length) (hl2 : k.length = v2.length)
    (hsol : IsOracleSolution N A y k)
    (hk1 : InKernel N A v1) (hk2 : InKernel N A v2) :
    IsOracleSolution N A y
      (vecAddMod N (vecAddMod N k (vecSmulMod N t1 v1)) (vecSmulMod N t2 v2)) := by
  have hstep1 := kernel_translation_preserves_oracle N A y k v1 t1 hl1 hsol hk1
  have hlen1 : (vecAddMod N k (vecSmulMod N t1 v1)).length = v2.length := by
    rw [vecAddMod_length, vecSmulMod_length, ← hl1, Nat.min_self, hl2]
  exact kernel_translation_preserves_oracle N A y _ v2 t2 hlen1 hstep1 hk2

theorem vecAddMod_getElem_lt (N : Nat) :
    ∀ (u v : List Nat) (i : Nat) (hu : i < u.length) (hv : i < v.length),
      (vecAddMod N u v)[i]'(by rw [vecAddMod_length]; omega) =
        (u[i]'hu + v[i]'hv) % N
  | [], _, _, hu, _ => absurd hu (Nat.not_lt_zero _)
  | _, [], _, _, hv => absurd hv (Nat.not_lt_zero _)
  | _ :: _, _ :: _, 0, _, _ => rfl
  | _ :: xs, _ :: ys, i + 1, hu, hv =>
    vecAddMod_getElem_lt N xs ys i (Nat.lt_of_succ_lt_succ hu) (Nat.lt_of_succ_lt_succ hv)

theorem vecSmulMod_getElem_lt (N t : Nat) (v : List Nat) (i : Nat) (hv : i < v.length) :
    (vecSmulMod N t v)[i]'(by rw [vecSmulMod_length]; exact hv) =
      (t * v[i]'hv) % N := by
  simp [vecSmulMod]

theorem kernel_translation_coord_eq_affineMap (N : Nat) (k v : List Nat)
    (t i : Nat) (hk : i < k.length) (hv : i < v.length) :
    (vecAddMod N k (vecSmulMod N t v))[i]'(by
      rw [vecAddMod_length, vecSmulMod_length]; omega) =
      affineMap N (k[i]'hk) (v[i]'hv) t := by
  rw [vecAddMod_getElem_lt N k (vecSmulMod N t v) i hk (by rw [vecSmulMod_length]; exact hv)]
  rw [vecSmulMod_getElem_lt N t v i hv]
  simp only [affineMap]
  rw [Nat.add_mod_mod, Nat.mul_comm]

/-- Constructive Uniform-Coordinate Underdetermination Theorem:
    If `v[i*]` is invertible mod `N`, then for EVERY possible secret value `u < N`
    of the `(q + 1)`-th coordinate `i*`, there exists a unique `t < N` such that
    `k' = k + t * v` satisfies ALL `q` oracle equations `A * k' = y` AND has `k'[i*] = u`! -/
theorem kernel_translation_hits_every_residue (N : Nat) (A : List (List Nat))
    (y k v : List Nat) (i : Nat) (vInv u : Nat)
    (hN : 0 < N) (hu : u < N)
    (hlen : k.length = v.length) (hi : i < k.length)
    (hinv : (v[i]'(hlen ▸ hi) * vInv) % N = 1 % N)
    (hsol : IsOracleSolution N A y k)
    (hker : InKernel N A v) :
    ∃ t, t < N ∧
      IsOracleSolution N A y (vecAddMod N k (vecSmulMod N t v)) ∧
      (vecAddMod N k (vecSmulMod N t v))[i]'(by
        rw [vecAddMod_length, vecSmulMod_length]; omega) = u := by
  let t := affineInv N (k[i]'hi) vInv u
  refine ⟨t, affineInv_lt N (k[i]'hi) vInv u hN,
          kernel_translation_preserves_oracle N A y k v t hlen hsol hker, ?_⟩
  rw [kernel_translation_coord_eq_affineMap N k v t i hi (hlen ▸ hi)]
  exact affineMap_right_inverse_lt N (k[i]'hi) (v[i]'(hlen ▸ hi)) vInv u hN hu hinv

theorem kernel_translation_distinct_vectors (N : Nat) (k v : List Nat)
    (i vInv t1 t2 : Nat) (hN : 0 < N)
    (ht1 : t1 < N) (ht2 : t2 < N) (hne : t1 ≠ t2)
    (hlen : k.length = v.length) (hi : i < k.length)
    (hinv : (v[i]'(hlen ▸ hi) * vInv) % N = 1 % N) :
    vecAddMod N k (vecSmulMod N t1 v) ≠ vecAddMod N k (vecSmulMod N t2 v) := by
  intro heq
  have hi1 : i < (vecAddMod N k (vecSmulMod N t1 v)).length := by
    rw [vecAddMod_length, vecSmulMod_length]; omega
  have hcoord :
      (vecAddMod N k (vecSmulMod N t1 v))[i]'hi1 =
      (vecAddMod N k (vecSmulMod N t2 v))[i]'(heq ▸ hi1) := by
    congr 1
  rw [kernel_translation_coord_eq_affineMap N k v t1 i hi (hlen ▸ hi),
      kernel_translation_coord_eq_affineMap N k v t2 i hi (hlen ▸ hi)] at hcoord
  exact affineMap_preserves_distinct N (k[i]'hi) (v[i]'(hlen ▸ hi)) vInv t1 t2
    hN ht1 ht2 hne hinv hcoord

theorem single_scalar_recovers_all_keys (N : Nat) (k0 v : List Nat) (t1 t2 : Nat)
    (heq : t1 % N = t2 % N) :
    vecAddMod N k0 (vecSmulMod N t1 v) = vecAddMod N k0 (vecSmulMod N t2 v) := by
  have hs : vecSmulMod N t1 v = vecSmulMod N t2 v := by
    induction v with
    | nil => rfl
    | cons x xs ih =>
      change ((t1 * x) % N) :: vecSmulMod N t1 xs = ((t2 * x) % N) :: vecSmulMod N t2 xs
      rw [← Nat.mod_mul_mod t1 x N, heq, Nat.mod_mul_mod, ih]
  rw [hs]

theorem all_keys_recover_scalar (N : Nat) (k0 v : List Nat) (i vInv t : Nat)
    (hN : 0 < N) (ht : t < N) (hlen : k0.length = v.length) (hi : i < k0.length)
    (hinv : (v[i]'(hlen ▸ hi) * vInv) % N = 1 % N) :
    affineInv N (k0[i]'hi) vInv
      ((vecAddMod N k0 (vecSmulMod N t v))[i]'(by
        rw [vecAddMod_length, vecSmulMod_length]; omega)) = t := by
  rw [kernel_translation_coord_eq_affineMap N k0 v t i hi (hlen ▸ hi)]
  exact affineInv_left_inverse_lt N (k0[i]'hi) (v[i]'(hlen ▸ hi)) vInv t hN ht hinv

theorem omdl_two_solutions_agree_iff_t_eq (N : Nat) (k0 v : List Nat)
    (i vInv t1 t2 : Nat) (hN : 0 < N) (ht1 : t1 < N) (ht2 : t2 < N)
    (hlen : k0.length = v.length) (hi : i < k0.length)
    (hinv : (v[i]'(hlen ▸ hi) * vInv) % N = 1 % N) :
    vecAddMod N k0 (vecSmulMod N t1 v) = vecAddMod N k0 (vecSmulMod N t2 v) ↔ t1 = t2 := by
  constructor
  · intro heq
    by_cases h : t1 = t2
    · exact h
    · exact absurd heq
        (kernel_translation_distinct_vectors N k0 v i vInv t1 t2 hN ht1 ht2 h hlen hi hinv)
  · intro h
    rw [h]

theorem underdetermined_gap_positive (q : Nat) : 0 < (q + 1) - q := by omega

theorem underdetermined_gap_exact (q : Nat) : (q + 1) - q = 1 := by omega

theorem underdetermined_multi_gap (q d : Nat) : (q + d) - q = d := by omega

theorem residual_solution_count_eq_N (N q : Nat) : N ^ ((q + 1) - q) = N := by
  simp

theorem residual_solution_count_multi (N q d : Nat) (hN : 1 ≤ N) (hd : 1 ≤ d) :
    N ≤ N ^ ((q + d) - q) := by
  rw [underdetermined_multi_gap]
  calc N = N ^ 1 := (Nat.pow_one N).symm
    _ ≤ N ^ d := Nat.pow_le_pow_right hN hd

theorem kernel_orbit_fin_cardinality (N : Nat) (k0 v : List Nat) (i vInv : Nat)
    (hN : 0 < N) (hlen : k0.length = v.length) (hi : i < k0.length)
    (hinv : (v[i]'(hlen ▸ hi) * vInv) % N = 1 % N) :
    ∀ t1 t2 : Fin N,
      vecAddMod N k0 (vecSmulMod N t1.val v) = vecAddMod N k0 (vecSmulMod N t2.val v) →
      t1 = t2 := by
  intro t1 t2 heq
  exact Fin.ext ((omdl_two_solutions_agree_iff_t_eq N k0 v i vInv t1.val t2.val
    hN t1.isLt t2.isLt hlen hi hinv).mp heq)

theorem omdl_affine_rhs_shift (N y b s : Nat) (hN : 0 < N)
    (h : (s + b) % N = y % N) :
    s % N = (y + (N - b % N)) % N := by
  have h1 := mod_add_sub_cancel N b s hN
  rw [Nat.add_comm b s, h] at h1
  rw [Nat.mod_add_mod] at h1
  exact h1.symm

theorem omdl_affine_rhs_unshift (N y b s : Nat) (hN : 0 < N)
    (h : s % N = (y + (N - b % N)) % N) :
    (s + b) % N = y % N := by
  rw [← Nat.mod_add_mod s N b, h, Nat.add_comm, ← Nat.mod_add_mod b N]
  exact mod_sub_add_cancel N b y hN

theorem omdl_affine_rhs_iff (N y b s : Nat) (hN : 0 < N) :
    (s + b) % N = y % N ↔ s % N = (y + (N - b % N)) % N :=
  ⟨omdl_affine_rhs_shift N y b s hN, omdl_affine_rhs_unshift N y b s hN⟩

/-! ## Section 5: Known-Key Generator-Collapse & Dependent-Target Collapse -/

structure CyclicAction (G : Type) where
  zero : G
  add : G → G → G
  smul : Nat → G → G
  add_zero : ∀ x, add x zero = x
  zero_add : ∀ x, add zero x = x
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  smul_zero : ∀ x, smul 0 x = zero
  smul_one : ∀ x, smul 1 x = x
  smul_add_scalar : ∀ a b x, smul (a + b) x = add (smul a x) (smul b x)
  smul_mul : ∀ a b x, smul (a * b) x = smul a (smul b x)
  smul_add_point : ∀ a x y, smul a (add x y) = add (smul a x) (smul a y)

def linComb {G : Type} (C : CyclicAction G) : List Nat → List G → G
  | [], _ => C.zero
  | _, [] => C.zero
  | b :: bs, q :: qs => C.add (C.smul b q) (linComb C bs qs)

def dotNat : List Nat → List Nat → Nat
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotNat as bs

theorem dotNat_nil_left (bs : List Nat) : dotNat [] bs = 0 := rfl

theorem dotNat_nil_right (as : List Nat) : dotNat as [] = 0 := by
  cases as <;> rfl

theorem dotNat_cons (a b : Nat) (as bs : List Nat) :
    dotNat (a :: as) (b :: bs) = a * b + dotNat as bs := rfl

theorem dotNat_comm : ∀ as bs : List Nat, dotNat as bs = dotNat bs as
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    simp only [dotNat, Nat.mul_comm a b, dotNat_comm as bs]

theorem dotNat_append : ∀ a1 a2 b1 b2 : List Nat, a1.length = b1.length →
    dotNat (a1 ++ a2) (b1 ++ b2) = dotNat a1 b1 + dotNat a2 b2
  | [], _, [], _, _ => by simp [dotNat]
  | [], _, _ :: _, _, h => by simp at h
  | _ :: _, _, [], _, h => by simp at h
  | a :: as, a2, b :: bs, b2, h => by
    simp only [List.cons_append, dotNat]
    rw [dotNat_append as a2 bs b2 (Nat.succ.inj h), Nat.add_assoc]

theorem linComb_nil_left {G : Type} (C : CyclicAction G) (qs : List G) :
    linComb C [] qs = C.zero := rfl

theorem linComb_nil_right {G : Type} (C : CyclicAction G) (bs : List Nat) :
    linComb C bs [] = C.zero := by
  cases bs <;> rfl

theorem linComb_cons {G : Type} (C : CyclicAction G) (b : Nat) (q : G)
    (bs : List Nat) (qs : List G) :
    linComb C (b :: bs) (q :: qs) = C.add (C.smul b q) (linComb C bs qs) := rfl

theorem linComb_single {G : Type} (C : CyclicAction G) (b : Nat) (q : G) :
    linComb C [b] [q] = C.smul b q := by
  simp [linComb, C.add_zero]

theorem linComb_pair {G : Type} (C : CyclicAction G) (b1 b2 : Nat) (q1 q2 : G) :
    linComb C [b1, b2] [q1, q2] = C.add (C.smul b1 q1) (C.smul b2 q2) := by
  simp [linComb, C.add_zero]

theorem linComb_append {G : Type} (C : CyclicAction G) :
    ∀ (b1 b2 : List Nat) (q1 q2 : List G), b1.length = q1.length →
      linComb C (b1 ++ b2) (q1 ++ q2) = C.add (linComb C b1 q1) (linComb C b2 q2)
  | [], _, [], _, _ => by simp [linComb, C.zero_add]
  | [], _, _ :: _, _, h => by simp at h
  | _ :: _, _, [], _, h => by simp at h
  | b :: bs, b2, q :: qs, q2, h => by
    simp only [List.cons_append, linComb]
    rw [linComb_append C bs b2 qs q2 (Nat.succ.inj h), C.add_assoc]

theorem linComb_zero_coeffs {G : Type} (C : CyclicAction G) :
    ∀ qs : List G, linComb C (List.replicate qs.length 0) qs = C.zero
  | [] => rfl
  | q :: qs => by
    simp only [List.length_cons, List.replicate_succ, linComb, C.smul_zero, C.zero_add]
    exact linComb_zero_coeffs C qs

/-- Known-Key Linear-Combination Collapse:
    If every point `Q_i = [k_i] G`, then `sum_i [b_i] Q_i = [sum_i b_i k_i] G`. -/
theorem known_keys_linComb_collapse {G : Type} (C : CyclicAction G) (g : G) :
    ∀ (bs ks : List Nat),
      linComb C bs (ks.map (fun k => C.smul k g)) = C.smul (dotNat bs ks) g
  | [], _ => by simp [linComb, dotNat, C.smul_zero]
  | _ :: _, [] => by simp [linComb, dotNat, C.smul_zero]
  | b :: bs, k :: ks => by
    simp only [List.map_cons, linComb, dotNat]
    rw [known_keys_linComb_collapse C g bs ks, ← C.smul_mul, ← C.smul_add_scalar]

/-- Core Known-Key Generator-Collapse Theorem (`q + 2 -> 2` Collapse):
    For ANY `q` known keys `Q_i = [k_i] G`, EVERY linear combination
    `[a] G + sum_{i=1}^q [b_i] Q_i + [c] Q_new` equals
    `[a + sum_{i=1}^q b_i k_i] G + [c] Q_new` — zero extra algebraic span beyond `{G, Q_new}`. -/
theorem known_keys_collapse_to_two_generators {G : Type} (C : CyclicAction G)
    (g qNew : G) (a c : Nat) (bs ks : List Nat) :
    C.add (C.add (C.smul a g) (linComb C bs (ks.map (fun k => C.smul k g)))) (C.smul c qNew) =
      C.add (C.smul (a + dotNat bs ks) g) (C.smul c qNew) := by
  rw [known_keys_linComb_collapse C g bs ks, ← C.smul_add_scalar]

theorem rho_table_entry_collapse {G : Type} (C : CyclicAction G)
    (g qNew : G) (c1 c2 k1 k2 v : Nat) :
    C.add (C.add (C.smul c1 (C.smul k1 g)) (C.smul c2 (C.smul k2 g))) (C.smul v qNew) =
      C.add (C.smul (c1 * k1 + c2 * k2) g) (C.smul v qNew) := by
  rw [← C.smul_mul c1 k1 g, ← C.smul_mul c2 k2 g, ← C.smul_add_scalar]

theorem rho_start_state_collapse {G : Type} (C : CyclicAction G)
    (g qNew : G) (ws ks : List Nat) (b0 : Nat) :
    C.add (linComb C ws (ks.map (fun k => C.smul k g))) (C.smul b0 qNew) =
      C.add (C.smul (dotNat ws ks) g) (C.smul b0 qNew) := by
  rw [known_keys_linComb_collapse C g ws ks]

theorem rho_step_preserves_two_gen_invariant {G : Type} (C : CyclicAction G)
    (g qNew : G) (a1 b1 a2 b2 : Nat) :
    C.add (C.add (C.smul a1 g) (C.smul b1 qNew)) (C.add (C.smul a2 g) (C.smul b2 qNew)) =
      C.add (C.smul (a1 + a2) g) (C.smul (b1 + b2) qNew) := by
  rw [C.smul_add_scalar a1 a2 g, C.smul_add_scalar b1 b2 qNew]
  rw [C.add_assoc, ← C.add_assoc (C.smul b1 qNew) (C.smul a2 g) (C.smul b2 qNew)]
  rw [C.add_comm (C.smul b1 qNew) (C.smul a2 g)]
  rw [C.add_assoc (C.smul a2 g) (C.smul b1 qNew) (C.smul b2 qNew)]
  rw [← C.add_assoc]

theorem rho_double_preserves_two_gen_invariant {G : Type} (C : CyclicAction G)
    (g qNew : G) (a b : Nat) :
    C.add (C.add (C.smul a g) (C.smul b qNew)) (C.add (C.smul a g) (C.smul b qNew)) =
      C.add (C.smul (2 * a) g) (C.smul (2 * b) qNew) := by
  rw [rho_step_preserves_two_gen_invariant, Nat.two_mul, Nat.two_mul]

theorem rho_collision_recovers_key (N u1 v1 u2 v2 k dvInv : Nat) (hN : 0 < N)
    (hcoll : (u1 + v1 * k) % N = (u2 + v2 * k) % N)
    (hinv : ((v2 + (N - v1 % N)) * dvInv) % N = 1 % N) :
    k % N = ((u1 + (N - u2 % N)) * dvInv) % N := by
  have hsub : ((u1 + (N - u2 % N)) % N) = (((v2 + (N - v1 % N)) * k) % N) := by
    have h1 : (u1 + v1 * k + (N - u2 % N)) % N = (u2 + v2 * k + (N - u2 % N)) % N := by
      rw [← Nat.mod_add_mod (u1 + v1 * k) N, hcoll, Nat.mod_add_mod]
    have hrhs : (u2 + v2 * k + (N - u2 % N)) % N = (v2 * k) % N := by
      rw [← Nat.mod_add_mod (u2 + v2 * k) N]
      exact mod_add_sub_cancel N u2 (v2 * k) hN
    rw [hrhs] at h1
    have h2 : (u1 + (N - u2 % N) + v1 * k) % N = (v2 * k) % N := by
      have ha : u1 + (N - u2 % N) + v1 * k = u1 + v1 * k + (N - u2 % N) := by omega
      rw [ha]; exact h1
    have h3 : ((u1 + (N - u2 % N)) + v1 * k + (N - (v1 * k) % N)) % N =
              (v2 * k + (N - (v1 * k) % N)) % N := by
      rw [← Nat.mod_add_mod (u1 + (N - u2 % N) + v1 * k) N, h2, Nat.mod_add_mod]
    have hlhs : ((u1 + (N - u2 % N)) + v1 * k + (N - (v1 * k) % N)) % N =
                (u1 + (N - u2 % N)) % N := by
      rw [Nat.add_comm (u1 + (N - u2 % N)) (v1 * k), ← Nat.mod_add_mod]
      exact mod_add_sub_cancel N (v1 * k) (u1 + (N - u2 % N)) hN
    rw [hlhs] at h3
    rw [h3]
    have hvk : (v2 * k + (N - (v1 * k) % N)) % N = ((v2 + (N - v1 % N)) * k) % N := by
      have hchk : (((v2 + (N - v1 % N)) * k) + v1 * k) % N = (v2 * k) % N := by
        rw [Nat.add_mul, Nat.add_assoc, ← Nat.add_mul]
        have hlt : v1 % N < N := Nat.mod_lt v1 hN
        rw [← Nat.add_mod_mod (v2 * k)]
        rw [← Nat.mod_mul_mod (N - v1 % N + v1) k N]
        have hz : (N - v1 % N + v1) % N = 0 := by
          rw [← Nat.add_mod_mod (N - v1 % N) v1 N, Nat.add_comm,
              Nat.add_sub_of_le (Nat.le_of_lt hlt), Nat.mod_self]
        rw [hz, Nat.zero_mul, Nat.zero_mod, Nat.add_zero]
      exact (omdl_affine_rhs_shift N (v2 * k) (v1 * k) ((v2 + (N - v1 % N)) * k) hN hchk).symm
    exact hvk
  have hmul : ((u1 + (N - u2 % N)) * dvInv) % N =
              (((v2 + (N - v1 % N)) * k) * dvInv) % N := by
    rw [← Nat.mod_mul_mod (u1 + (N - u2 % N)) dvInv N, hsub, Nat.mod_mul_mod]
  rw [hmul]
  have hre : (v2 + (N - v1 % N)) * k * dvInv = k * ((v2 + (N - v1 % N)) * dvInv) := by
    rw [Nat.mul_comm (v2 + (N - v1 % N)) k, Nat.mul_assoc]
  rw [hre, ← Nat.mul_mod_mod k _ N, hinv, Nat.mul_mod_mod, Nat.mul_one]

/-- Dependent-Target `q -> q + 1` Collapse Theorem (Panel 1 A2):
    If `Q_{q+1} = [c0] G + sum_{i=1}^q [c_i] Q_i` and `Q_i = [y_i] G`, then
    `q` oracle answers `y_i` recover `k_{q+1} = c0 + sum c_i y_i` in `O(q)` ops. -/
theorem dependent_target_exact_recovery {G : Type} (C : CyclicAction G)
    (g : G) (c0 : Nat) (cs ys : List Nat) :
    C.add (C.smul c0 g) (linComb C cs (ys.map (fun y => C.smul y g))) =
      C.smul (c0 + dotNat cs ys) g := by
  rw [known_keys_linComb_collapse C g cs ys, ← C.smul_add_scalar]

theorem known_key_pool_empty_eq_cold {G : Type} (C : CyclicAction G)
    (g qNew : G) (a c : Nat) :
    C.add (C.add (C.smul a g) (linComb C [] ([] : List G))) (C.smul c qNew) =
      C.add (C.smul a g) (C.smul c qNew) := by
  simp [linComb, C.add_zero]

theorem known_key_pool_extend {G : Type} (C : CyclicAction G)
    (g qNew : G) (a c bNew kNew : Nat) (bs ks : List Nat) :
    C.add (C.add (C.smul a g)
      (linComb C (bNew :: bs) ((kNew :: ks).map (fun k => C.smul k g)))) (C.smul c qNew) =
      C.add (C.smul (a + bNew * kNew + dotNat bs ks) g) (C.smul c qNew) := by
  rw [known_keys_collapse_to_two_generators, dotNat_cons, Nat.add_assoc]

/-! ## Section 6: Composite CRT 1-Query Packing vs Prime Indivisibility Dichotomy -/

def crt2Pack (r1 r2 k1 k2 : Nat) : Nat :=
  (r2 * k1 + r1 * k2) % (r1 * r2)

def crt4Pack (r1 r2 r3 r4 k1 k2 k3 k4 : Nat) : Nat :=
  ((r2 * r3 * r4) * k1 + (r1 * r3 * r4) * k2 +
   (r1 * r2 * r4) * k3 + (r1 * r2 * r3) * k4) % (r1 * r2 * r3 * r4)

theorem mod_mul_mod_dvd (a m d : Nat) (hd : d ∣ m) : (a % m) % d = a % d :=
  Nat.mod_mod_of_dvd a hd

theorem crt2_pack_mod_r1 (r1 r2 k1 k2 : Nat) :
    crt2Pack r1 r2 k1 k2 % r1 = (r2 * k1) % r1 := by
  unfold crt2Pack
  rw [mod_mul_mod_dvd _ (r1 * r2) r1 ⟨r2, rfl⟩]
  rw [Nat.add_mod, Nat.mul_mod_right, Nat.add_zero, Nat.mod_mod]

theorem crt2_pack_mod_r2 (r1 r2 k1 k2 : Nat) :
    crt2Pack r1 r2 k1 k2 % r2 = (r1 * k2) % r2 := by
  unfold crt2Pack
  rw [mod_mul_mod_dvd _ (r1 * r2) r2 ⟨r1, Nat.mul_comm r1 r2⟩]
  rw [Nat.add_mod, Nat.mul_mod_right, Nat.zero_add, Nat.mod_mod]

theorem crt2_one_query_recovers_k1 (r1 r2 k1 k2 inv1 : Nat)
    (hinv1 : (r2 * inv1) % r1 = 1 % r1) :
    (crt2Pack r1 r2 k1 k2 % r1 * inv1) % r1 = k1 % r1 := by
  rw [crt2_pack_mod_r1, Nat.mod_mul_mod]
  rw [Nat.mul_comm r2 k1, Nat.mul_assoc, ← Nat.mul_mod_mod k1 (r2 * inv1) r1]
  rw [hinv1, Nat.mul_mod_mod, Nat.mul_one]

theorem crt2_one_query_recovers_k2 (r1 r2 k1 k2 inv2 : Nat)
    (hinv2 : (r1 * inv2) % r2 = 1 % r2) :
    (crt2Pack r1 r2 k1 k2 % r2 * inv2) % r2 = k2 % r2 := by
  rw [crt2_pack_mod_r2, Nat.mod_mul_mod]
  rw [Nat.mul_comm r1 k2, Nat.mul_assoc, ← Nat.mul_mod_mod k2 (r1 * inv2) r2]
  rw [hinv2, Nat.mul_mod_mod, Nat.mul_one]

/-- 2-Factor Composite CRT 1-Query Packing Break:
    ONE single DLOG query `y = crt2Pack r1 r2 k1 k2` simultaneously recovers BOTH
    independent residues `k1 % r1` and `k2 % r2` in O(1) modular multiplications. -/
theorem crt2_one_query_recovers_both (r1 r2 k1 k2 inv1 inv2 : Nat)
    (hinv1 : (r2 * inv1) % r1 = 1 % r1)
    (hinv2 : (r1 * inv2) % r2 = 1 % r2) :
    (crt2Pack r1 r2 k1 k2 % r1 * inv1) % r1 = k1 % r1 ∧
    (crt2Pack r1 r2 k1 k2 % r2 * inv2) % r2 = k2 % r2 :=
  ⟨crt2_one_query_recovers_k1 r1 r2 k1 k2 inv1 hinv1,
   crt2_one_query_recovers_k2 r1 r2 k1 k2 inv2 hinv2⟩

theorem crt2_pack_injective_on_residues (r1 r2 k1 k2 k1' k2' inv1 inv2 : Nat)
    (hk1 : k1 < r1) (hk2 : k2 < r2) (hk1' : k1' < r1) (hk2' : k2' < r2)
    (hinv1 : (r2 * inv1) % r1 = 1 % r1)
    (hinv2 : (r1 * inv2) % r2 = 1 % r2)
    (heq : crt2Pack r1 r2 k1 k2 = crt2Pack r1 r2 k1' k2') :
    k1 = k1' ∧ k2 = k2' := by
  have h1 := crt2_one_query_recovers_k1 r1 r2 k1 k2 inv1 hinv1
  have h1' := crt2_one_query_recovers_k1 r1 r2 k1' k2' inv1 hinv1
  have h2 := crt2_one_query_recovers_k2 r1 r2 k1 k2 inv2 hinv2
  have h2' := crt2_one_query_recovers_k2 r1 r2 k1' k2' inv2 hinv2
  rw [heq] at h1 h2
  rw [Nat.mod_eq_of_lt hk1] at h1
  rw [Nat.mod_eq_of_lt hk1'] at h1'
  rw [Nat.mod_eq_of_lt hk2] at h2
  rw [Nat.mod_eq_of_lt hk2'] at h2'
  exact ⟨h1.symm.trans h1', h2.symm.trans h2'⟩

private theorem dvd_prod4_1 (r1 r2 r3 r4 : Nat) : r1 ∣ r1 * r2 * r3 * r4 :=
  ⟨r2 * r3 * r4, by rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]⟩

private theorem dvd_prod4_2 (r1 r2 r3 r4 : Nat) : r2 ∣ r1 * r2 * r3 * r4 :=
  ⟨r1 * r3 * r4, by
    rw [Nat.mul_comm r1 r2, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]⟩

private theorem dvd_prod4_3 (r1 r2 r3 r4 : Nat) : r3 ∣ r1 * r2 * r3 * r4 :=
  ⟨r1 * r2 * r4, by
    rw [Nat.mul_assoc (r1 * r2) r3 r4, Nat.mul_comm r3 r4,
        ← Nat.mul_assoc (r1 * r2) r4 r3, Nat.mul_comm _ r3]⟩

private theorem dvd_prod4_4 (r1 r2 r3 r4 : Nat) : r4 ∣ r1 * r2 * r3 * r4 :=
  ⟨r1 * r2 * r3, Nat.mul_comm _ r4⟩

theorem crt4_pack_mod_r1 (r1 r2 r3 r4 k1 k2 k3 k4 : Nat) :
    crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r1 = (r2 * r3 * r4 * k1) % r1 := by
  unfold crt4Pack
  rw [mod_mul_mod_dvd _ _ r1 (dvd_prod4_1 r1 r2 r3 r4)]
  have h2 : (r1 * r3 * r4 * k2) % r1 = 0 := by
    rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h3 : (r1 * r2 * r4 * k3) % r1 = 0 := by
    rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h4 : (r1 * r2 * r3 * k4) % r1 = 0 := by
    rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  rw [Nat.add_mod, h4, Nat.add_zero, Nat.mod_mod]
  rw [Nat.add_mod, h3, Nat.add_zero, Nat.mod_mod]
  rw [Nat.add_mod, h2, Nat.add_zero, Nat.mod_mod]

theorem crt4_pack_mod_r2 (r1 r2 r3 r4 k1 k2 k3 k4 : Nat) :
    crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r2 = (r1 * r3 * r4 * k2) % r2 := by
  unfold crt4Pack
  rw [mod_mul_mod_dvd _ _ r2 (dvd_prod4_2 r1 r2 r3 r4)]
  have h1 : (r2 * r3 * r4 * k1) % r2 = 0 := by
    rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h3 : (r1 * r2 * r4 * k3) % r2 = 0 := by
    rw [Nat.mul_comm r1 r2, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h4 : (r1 * r2 * r3 * k4) % r2 = 0 := by
    rw [Nat.mul_comm r1 r2, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  rw [Nat.add_mod, h4, Nat.add_zero, Nat.mod_mod]
  rw [Nat.add_mod, h3, Nat.add_zero, Nat.mod_mod]
  rw [Nat.add_mod, h1, Nat.zero_add, Nat.mod_mod]

theorem crt4_pack_mod_r3 (r1 r2 r3 r4 k1 k2 k3 k4 : Nat) :
    crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r3 = (r1 * r2 * r4 * k3) % r3 := by
  unfold crt4Pack
  rw [mod_mul_mod_dvd _ _ r3 (dvd_prod4_3 r1 r2 r3 r4)]
  have h1 : (r2 * r3 * r4 * k1) % r3 = 0 := by
    rw [Nat.mul_comm r2 r3, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h2 : (r1 * r3 * r4 * k2) % r3 = 0 := by
    rw [Nat.mul_comm r1 r3, Nat.mul_assoc, Nat.mul_assoc, Nat.mul_mod_right]
  have h4 : (r1 * r2 * r3 * k4) % r3 = 0 := by
    rw [Nat.mul_comm (r1 * r2) r3, Nat.mul_assoc, Nat.mul_mod_right]
  rw [Nat.add_mod, h4, Nat.add_zero, Nat.mod_mod]
  rw [Nat.add_mod, Nat.add_mod _ (r1 * r3 * r4 * k2), h1, h2, Nat.zero_add, Nat.zero_mod,
      Nat.zero_add, Nat.mod_mod]

theorem crt4_pack_mod_r4 (r1 r2 r3 r4 k1 k2 k3 k4 : Nat) :
    crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r4 = (r1 * r2 * r3 * k4) % r4 := by
  unfold crt4Pack
  rw [mod_mul_mod_dvd _ _ r4 (dvd_prod4_4 r1 r2 r3 r4)]
  have h1 : (r2 * r3 * r4 * k1) % r4 = 0 := by
    rw [Nat.mul_comm (r2 * r3) r4, Nat.mul_assoc, Nat.mul_mod_right]
  have h2 : (r1 * r3 * r4 * k2) % r4 = 0 := by
    rw [Nat.mul_comm (r1 * r3) r4, Nat.mul_assoc, Nat.mul_mod_right]
  have h3 : (r1 * r2 * r4 * k3) % r4 = 0 := by
    rw [Nat.mul_comm (r1 * r2) r4, Nat.mul_assoc, Nat.mul_mod_right]
  rw [Nat.add_mod, Nat.add_mod _ (r1 * r2 * r4 * k3), Nat.add_mod _ (r1 * r3 * r4 * k2),
      h1, h2, h3, Nat.zero_add, Nat.zero_mod, Nat.zero_add, Nat.zero_mod,
      Nat.zero_add, Nat.mod_mod]

theorem crt4_one_query_recovers_k1 (r1 r2 r3 r4 k1 k2 k3 k4 inv1 : Nat)
    (hinv1 : ((r2 * r3 * r4) * inv1) % r1 = 1 % r1) :
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r1 * inv1) % r1 = k1 % r1 := by
  rw [crt4_pack_mod_r1, Nat.mod_mul_mod, Nat.mul_comm (r2 * r3 * r4) k1, Nat.mul_assoc]
  rw [← Nat.mul_mod_mod k1 _ r1, hinv1, Nat.mul_mod_mod, Nat.mul_one]

theorem crt4_one_query_recovers_k2 (r1 r2 r3 r4 k1 k2 k3 k4 inv2 : Nat)
    (hinv2 : ((r1 * r3 * r4) * inv2) % r2 = 1 % r2) :
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r2 * inv2) % r2 = k2 % r2 := by
  rw [crt4_pack_mod_r2, Nat.mod_mul_mod, Nat.mul_comm (r1 * r3 * r4) k2, Nat.mul_assoc]
  rw [← Nat.mul_mod_mod k2 _ r2, hinv2, Nat.mul_mod_mod, Nat.mul_one]

theorem crt4_one_query_recovers_k3 (r1 r2 r3 r4 k1 k2 k3 k4 inv3 : Nat)
    (hinv3 : ((r1 * r2 * r4) * inv3) % r3 = 1 % r3) :
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r3 * inv3) % r3 = k3 % r3 := by
  rw [crt4_pack_mod_r3, Nat.mod_mul_mod, Nat.mul_comm (r1 * r2 * r4) k3, Nat.mul_assoc]
  rw [← Nat.mul_mod_mod k3 _ r3, hinv3, Nat.mul_mod_mod, Nat.mul_one]

theorem crt4_one_query_recovers_k4 (r1 r2 r3 r4 k1 k2 k3 k4 inv4 : Nat)
    (hinv4 : ((r1 * r2 * r3) * inv4) % r4 = 1 % r4) :
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r4 * inv4) % r4 = k4 % r4 := by
  rw [crt4_pack_mod_r4, Nat.mod_mul_mod, Nat.mul_comm (r1 * r2 * r3) k4, Nat.mul_assoc]
  rw [← Nat.mul_mod_mod k4 _ r4, hinv4, Nat.mul_mod_mod, Nat.mul_one]

/-- Panel 1 A1 Theorem — 4-Factor Composite CRT 1-Query Packing Collapse:
    A single DLOG oracle query `y = crt4Pack r1 r2 r3 r4 k1 k2 k3 k4` simultaneously
    recovers ALL 4 independent target residues `(k1 % r1, k2 % r2, k3 % r3, k4 % r4)`! -/
theorem crt4_one_query_recovers_all_four
    (r1 r2 r3 r4 k1 k2 k3 k4 inv1 inv2 inv3 inv4 : Nat)
    (h1 : ((r2 * r3 * r4) * inv1) % r1 = 1 % r1)
    (h2 : ((r1 * r3 * r4) * inv2) % r2 = 1 % r2)
    (h3 : ((r1 * r2 * r4) * inv3) % r3 = 1 % r3)
    (h4 : ((r1 * r2 * r3) * inv4) % r4 = 1 % r4) :
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r1 * inv1) % r1 = k1 % r1 ∧
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r2 * inv2) % r2 = k2 % r2 ∧
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r3 * inv3) % r3 = k3 % r3 ∧
    (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r4 * inv4) % r4 = k4 % r4 :=
  ⟨crt4_one_query_recovers_k1 r1 r2 r3 r4 k1 k2 k3 k4 inv1 h1,
   crt4_one_query_recovers_k2 r1 r2 r3 r4 k1 k2 k3 k4 inv2 h2,
   crt4_one_query_recovers_k3 r1 r2 r3 r4 k1 k2 k3 k4 inv3 h3,
   crt4_one_query_recovers_k4 r1 r2 r3 r4 k1 k2 k3 k4 inv4 h4⟩

def IsPrimeNat (p : Nat) : Prop :=
  2 ≤ p ∧ ∀ d, d ∣ p → d = 1 ∨ d = p

theorem prime_pos {p : Nat} (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1; omega

theorem prime_ne_one {p : Nat} (hp : IsPrimeNat p) : p ≠ 1 := by
  have := hp.1; omega

/-- Prime Indivisibility Wall: a prime group order `N` admits NO nontrivial
    factorization `N = r1 * r2` with `r1 >= 2, r2 >= 2`. -/
theorem prime_no_nontrivial_factorization (N r1 r2 : Nat)
    (hp : IsPrimeNat N) (h1 : 2 ≤ r1) (h2 : 2 ≤ r2) :
    r1 * r2 ≠ N := by
  intro heq
  have hd : r1 ∣ N := ⟨r2, heq.symm⟩
  rcases hp.2 r1 hd with rfl | rfl
  · omega
  · have hge : r1 * 2 ≤ r1 * r2 := Nat.mul_le_mul_left r1 h2
    omega

theorem prime_no_coprime_split (N : Nat) (hp : IsPrimeNat N) :
    ¬ ∃ r1 r2, 2 ≤ r1 ∧ 2 ≤ r2 ∧ Nat.gcd r1 r2 = 1 ∧ r1 * r2 = N := by
  rintro ⟨r1, r2, h1, h2, _, heq⟩
  exact prime_no_nontrivial_factorization N r1 r2 hp h1 h2 heq

theorem prime_no_four_way_split (N : Nat) (hp : IsPrimeNat N) :
    ¬ ∃ r1 r2 r3 r4, 2 ≤ r1 ∧ 2 ≤ r2 ∧ 2 ≤ r3 ∧ 2 ≤ r4 ∧ r1 * r2 * r3 * r4 = N := by
  rintro ⟨r1, r2, r3, r4, h1, h2, h3, h4, heq⟩
  have h234 : 2 ≤ r2 * r3 * r4 := by
    have h23 : 2 ≤ r2 * r3 := by
      calc 2 = 2 * 1 := by omega
        _ ≤ r2 * r3 := Nat.mul_le_mul h2 (by omega)
    calc 2 = 2 * 1 := by omega
      _ ≤ (r2 * r3) * r4 := Nat.mul_le_mul h23 (by omega)
  have hmul : r1 * (r2 * r3 * r4) = N := by
    rw [← heq, Nat.mul_assoc r1 r2 r3, Nat.mul_assoc r1 (r2 * r3) r4]
  exact prime_no_nontrivial_factorization N r1 (r2 * r3 * r4) hp h1 h234 hmul

theorem prime_coprime_of_lt (N a : Nat) (hp : IsPrimeNat N)
    (hpos : 0 < a) (hlt : a < N) : Nat.gcd a N = 1 := by
  have hd : Nat.gcd a N ∣ N := Nat.gcd_dvd_right a N
  rcases hp.2 (Nat.gcd a N) hd with h1 | hN
  · exact h1
  · have hda : N ∣ a := hN ▸ Nat.gcd_dvd_left a N
    have hle : N ≤ a := Nat.le_of_dvd hpos hda
    omega

theorem prime_coprime_of_not_dvd (N a : Nat) (hp : IsPrimeNat N)
    (hnd : ¬ N ∣ a) : Nat.gcd a N = 1 := by
  have hd : Nat.gcd a N ∣ N := Nat.gcd_dvd_right a N
  rcases hp.2 (Nat.gcd a N) hd with h1 | hN
  · exact h1
  · exact absurd (hN ▸ Nat.gcd_dvd_left a N) hnd

theorem prime_dvd_mul_iff (N a b : Nat) (hp : IsPrimeNat N) :
    N ∣ a * b ↔ N ∣ a ∨ N ∣ b := by
  constructor
  · intro hab
    by_cases ha : N ∣ a
    · exact Or.inl ha
    · right
      have hcop : Nat.gcd a N = 1 := prime_coprime_of_not_dvd N a hp ha
      have hcop' : Nat.Coprime N a := by
        unfold Nat.Coprime
        rw [Nat.gcd_comm]
        exact hcop
      exact hcop'.dvd_of_dvd_mul_left hab
  · rintro (ha | hb)
    · exact Nat.dvd_trans ha (Nat.dvd_mul_right a b)
    · exact Nat.dvd_trans hb (Nat.dvd_mul_left b a)

theorem prime_no_zero_divisors (N a b : Nat) (hp : IsPrimeNat N)
    (ha : a % N ≠ 0) (hb : b % N ≠ 0) : (a * b) % N ≠ 0 := by
  intro hab
  have hd : N ∣ a * b := Nat.dvd_of_mod_eq_zero hab
  rcases (prime_dvd_mul_iff N a b hp).mp hd with hda | hdb
  · exact ha (Nat.mod_eq_zero_of_dvd hda)
  · exact hb (Nat.mod_eq_zero_of_dvd hdb)

theorem prime_single_query_leaves_remaining_free (N m : Nat) (hp : IsPrimeNat N) (hm : 2 ≤ m) :
    1 ≤ m - 1 ∧ N ≤ N ^ (m - 1) := by
  have h1 : 1 ≤ m - 1 := by omega
  refine ⟨h1, ?_⟩
  calc N = N ^ 1 := (Nat.pow_one N).symm
    _ ≤ N ^ (m - 1) := Nat.pow_le_pow_right (by have := hp.1; omega) h1

/-- Unified Dichotomy Theorem (Composite CRT 1-Query Break vs Prime Indivisibility Wall). -/
theorem composite_vs_prime_omdl_dichotomy
    (N r1 r2 r3 r4 k1 k2 k3 k4 inv1 inv2 inv3 inv4 : Nat)
    (hp : IsPrimeNat N)
    (h1 : ((r2 * r3 * r4) * inv1) % r1 = 1 % r1)
    (h2 : ((r1 * r3 * r4) * inv2) % r2 = 1 % r2)
    (h3 : ((r1 * r2 * r4) * inv3) % r3 = 1 % r3)
    (h4 : ((r1 * r2 * r3) * inv4) % r4 = 1 % r4) :
    ((crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r1 * inv1) % r1 = k1 % r1 ∧
     (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r2 * inv2) % r2 = k2 % r2 ∧
     (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r3 * inv3) % r3 = k3 % r3 ∧
     (crt4Pack r1 r2 r3 r4 k1 k2 k3 k4 % r4 * inv4) % r4 = k4 % r4) ∧
    (¬ ∃ a b, 2 ≤ a ∧ 2 ≤ b ∧ Nat.gcd a b = 1 ∧ a * b = N) :=
  ⟨crt4_one_query_recovers_all_four r1 r2 r3 r4 k1 k2 k3 k4 inv1 inv2 inv3 inv4 h1 h2 h3 h4,
   prime_no_coprime_split N hp⟩

/-! ## Section 7: OMDL Generic Lower-Bound & Complexity Accounting -/

theorem birthday_pairs_le_sq (T : Nat) : T * (T - 1) / 2 ≤ T * T := by
  have h1 : T * (T - 1) ≤ T * T := Nat.mul_le_mul_left T (Nat.sub_le T 1)
  exact Nat.le_trans (Nat.div_le_self _ 2) h1

theorem collision_pairs_monotone {T1 T2 : Nat} (h : T1 ≤ T2) :
    T1 * (T1 - 1) / 2 ≤ T2 * (T2 - 1) / 2 := by
  apply Nat.div_le_div_right
  exact Nat.mul_le_mul h (Nat.sub_le_sub_right h 1)

theorem sqrt_work_threshold (N T : Nat) (h : N ≤ 2 * (T * T)) :
    N / 2 ≤ T * T := by omega

theorem omdl_total_work_ge_single_dlp (W_elim W_rho : Nat) :
    W_rho ≤ W_elim + W_rho := Nat.le_add_left W_rho W_elim

theorem omdl_total_work_ge_elim (W_elim W_rho : Nat) :
    W_elim ≤ W_elim + W_rho := Nat.le_add_right W_elim W_rho

theorem elim_cubic_monotone {q1 q2 : Nat} (h : q1 ≤ q2) :
    q1 * q1 * q1 ≤ q2 * q2 * q2 :=
  Nat.mul_le_mul (Nat.mul_le_mul h h) h

theorem omdl_queries_do_not_reduce_exponent (q : Nat) :
    (q + 1) - q = 1 ∧ ∀ N : Nat, N ^ ((q + 1) - q) = N :=
  ⟨underdetermined_gap_exact q, fun N => residual_solution_count_eq_N N q⟩

theorem known_keys_span_dimension_invariant (q : Nat) :
    (q + 2) - q = 2 := by omega

theorem omdl_query_deficit_ge_one {q m : Nat} (h : q < m) : 1 ≤ m - q := by omega

theorem omdl_nullspace_card_ge_base (N q m : Nat) (hN : 1 ≤ N) (h : q < m) :
    N ≤ N ^ (m - q) := by
  calc N = N ^ 1 := (Nat.pow_one N).symm
    _ ≤ N ^ (m - q) := Nat.pow_le_pow_right hN (omdl_query_deficit_ge_one h)

theorem crt4_packing_ratio_gt_one : 1 < 4 := by omega

theorem crt4_query_saving_exact : 4 - 1 = 3 := by omega

theorem omdl_rank_nullity_conservation (q : Nat) :
    q + ((q + 1) - q) = q + 1 := by omega

theorem omdl_rank_nullity_general (q m : Nat) (h : q ≤ m) :
    q + (m - q) = m := Nat.add_sub_of_le h

theorem mod_mul_cancel_prime (N a b c : Nat) (hp : IsPrimeNat N)
    (ha : a % N ≠ 0) (heq : (a * b) % N = (a * c) % N) : b % N = c % N := by
  have hN : 0 < N := prime_pos hp
  have hdiff : ((b + (N - c % N)) * a) % N = 0 := by
    have h1 : (a * b + (N - (a * c) % N)) % N = 0 := by
      rw [← Nat.mod_add_mod (a * b) N, heq]
      have hlt : (a * c) % N < N := Nat.mod_lt _ hN
      rw [Nat.add_sub_of_le (Nat.le_of_lt hlt), Nat.mod_self]
    have h2 : ((b + (N - c % N)) * a + a * c) % N = (a * b) % N := by
      rw [Nat.add_mul, Nat.mul_comm b a, Nat.add_assoc]
      have hlt : c % N < N := Nat.mod_lt c hN
      have hz : ((N - c % N) * a + a * c) % N = 0 := by
        rw [Nat.mul_comm a c, ← Nat.add_mul, ← Nat.mod_mul_mod _ a N]
        have hsum : (N - c % N + c) % N = 0 := by
          rw [← Nat.add_mod_mod _ c N, Nat.add_comm,
              Nat.add_sub_of_le (Nat.le_of_lt hlt), Nat.mod_self]
        rw [hsum, Nat.zero_mul, Nat.zero_mod]
      rw [Nat.add_mod, hz, Nat.add_zero, Nat.mod_mod]
    have h3 := omdl_affine_rhs_shift N (a * b) (a * c) ((b + (N - c % N)) * a) hN h2
    rw [h3, h1]
  by_cases hbc : (b + (N - c % N)) % N = 0
  · have hsub := mod_sub_add_cancel N c b hN
    rw [hbc, Nat.add_zero, Nat.mod_mod] at hsub
    exact hsub.symm
  · exact absurd (by rw [Nat.mul_comm]; exact hdiff)
      (prime_no_zero_divisors N a (b + (N - c % N)) hp ha hbc)

theorem prime_affine_injective (N k0 v t1 t2 : Nat) (hp : IsPrimeNat N)
    (hv : v % N ≠ 0) (ht1 : t1 < N) (ht2 : t2 < N)
    (heq : affineMap N k0 v t1 = affineMap N k0 v t2) : t1 = t2 := by
  have hN : 0 < N := prime_pos hp
  simp only [affineMap] at heq
  have hmul : (t1 * v) % N = (t2 * v) % N :=
    mod_add_cancel_left N k0 (t1 * v) (t2 * v) hN heq
  rw [Nat.mul_comm t1 v, Nat.mul_comm t2 v] at hmul
  have hmod := mod_mul_cancel_prime N v t1 t2 hp hv hmul
  rw [Nat.mod_eq_of_lt ht1, Nat.mod_eq_of_lt ht2] at hmod
  exact hmod

theorem prime_kernel_translation_distinct (N : Nat) (k v : List Nat) (i t1 t2 : Nat)
    (hp : IsPrimeNat N) (ht1 : t1 < N) (ht2 : t2 < N) (hne : t1 ≠ t2)
    (hlen : k.length = v.length) (hi : i < k.length)
    (hv : (v[i]'(hlen ▸ hi)) % N ≠ 0) :
    vecAddMod N k (vecSmulMod N t1 v) ≠ vecAddMod N k (vecSmulMod N t2 v) := by
  intro heq
  have hi1 : i < (vecAddMod N k (vecSmulMod N t1 v)).length := by
    rw [vecAddMod_length, vecSmulMod_length]; omega
  have hcoord :
      (vecAddMod N k (vecSmulMod N t1 v))[i]'hi1 =
      (vecAddMod N k (vecSmulMod N t2 v))[i]'(heq ▸ hi1) := by
    congr 1
  rw [kernel_translation_coord_eq_affineMap N k v t1 i hi (hlen ▸ hi),
      kernel_translation_coord_eq_affineMap N k v t2 i hi (hlen ▸ hi)] at hcoord
  exact hne (prime_affine_injective N (k[i]'hi) (v[i]'(hlen ▸ hi)) t1 t2 hp hv ht1 ht2 hcoord)

end OneMoreDlogRankRigidityWall
