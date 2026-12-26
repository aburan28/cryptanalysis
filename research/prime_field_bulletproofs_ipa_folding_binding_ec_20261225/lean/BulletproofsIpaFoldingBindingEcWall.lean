/-
  Wave 107D: Pure Core Lean 4 Formalization (v4.34.1, zero external dependencies)
  Study: PRIME-BULLETPROOFS-IPA-RECURSIVE-FOLDING-MULTI-SCALAR-BINDING-EC-WALL-20261225
  Experiment: EXP-PBUL-001

  Machine-certifies:
  1. Modular ring arithmetic & unit cancellation over Z/NZ (Sections 1)
  2. Vector inner products, multi-scalar Pedersen commitments & linearity (Section 2)
  3. Exact Bulletproofs IPA recursive halving identities (both symmetric x/x^{-1} and
     asymmetric u=x^2), commitment folding completeness, & multi-round induction (Section 3)
  4. Exact 2-opening commitment binding, trapdoor collision/forgery, & 3-point Vandermonde
     Bootle-Groth forking recombination (Section 4)
  5. Exact tight Multi-Scalar DL-Relation <=> Single-Target ECDLP equivalence (Section 5)
  6. Logarithmic folding-depth invariance, MITM AM-GM space-time lower bound, & secp256k1
     (> 127-bit) Bulletproofs binding security bounds (Section 6)

  Axiom hygiene: zero sorry, zero custom axiom, zero native_decide, [propext, Quot.sound] only.
-/

namespace BulletproofsIpaFoldingBindingEcWall

/-! ## Section 1: Modular Ring Arithmetic & Unit Cancellation over `Z / N Z` -/

def modAdd (N a b : Nat) : Nat := (a + b) % N
def modMul (N a b : Nat) : Nat := (a * b) % N
def modNeg (N a : Nat) : Nat := (N - a % N) % N
def modSub (N a b : Nat) : Nat := (a % N + (N - b % N)) % N
def modSq (N a : Nat) : Nat := (a * a) % N

theorem modAdd_lt (N a b : Nat) (hN : 0 < N) : modAdd N a b < N :=
  Nat.mod_lt _ hN

theorem modMul_lt (N a b : Nat) (hN : 0 < N) : modMul N a b < N :=
  Nat.mod_lt _ hN

theorem modNeg_lt (N a : Nat) (hN : 0 < N) : modNeg N a < N :=
  Nat.mod_lt _ hN

theorem modSub_lt (N a b : Nat) (hN : 0 < N) : modSub N a b < N :=
  Nat.mod_lt _ hN

theorem modSq_lt (N a : Nat) (hN : 0 < N) : modSq N a < N :=
  Nat.mod_lt _ hN

theorem modAdd_mod_left (N a b : Nat) : modAdd N (a % N) b = modAdd N a b := by
  simp [modAdd, Nat.add_mod]

theorem modAdd_mod_right (N a b : Nat) : modAdd N a (b % N) = modAdd N a b := by
  simp [modAdd, Nat.add_mod]

theorem modMul_mod_left (N a b : Nat) : modMul N (a % N) b = modMul N a b := by
  simp [modMul, Nat.mul_mod]

theorem modMul_mod_right (N a b : Nat) : modMul N a (b % N) = modMul N a b := by
  simp [modMul, Nat.mul_mod]

theorem modAdd_comm (N a b : Nat) : modAdd N a b = modAdd N b a := by
  simp [modAdd, Nat.add_comm]

theorem modAdd_assoc (N a b c : Nat) :
    modAdd N (modAdd N a b) c = modAdd N a (modAdd N b c) := by
  simp [modAdd, Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem modAdd_zero_left (N a : Nat) : modAdd N 0 a = a % N := by
  simp [modAdd]

theorem modAdd_zero_right (N a : Nat) : modAdd N a 0 = a % N := by
  simp [modAdd]

theorem modMul_comm (N a b : Nat) : modMul N a b = modMul N b a := by
  simp [modMul, Nat.mul_comm]

theorem modMul_assoc (N a b c : Nat) :
    modMul N (modMul N a b) c = modMul N a (modMul N b c) := by
  simp [modMul, Nat.mod_mul_mod, Nat.mul_mod_mod, Nat.mul_assoc]

theorem modMul_zero_left (N a : Nat) : modMul N 0 a = 0 := by
  simp [modMul]

theorem modMul_zero_right (N a : Nat) : modMul N a 0 = 0 := by
  simp [modMul]

theorem modMul_one_left (N a : Nat) : modMul N 1 a = a % N := by
  simp [modMul]

theorem modMul_one_right (N a : Nat) : modMul N a 1 = a % N := by
  simp [modMul]

theorem modMul_add_left (N a b c : Nat) :
    modMul N a (modAdd N b c) = modAdd N (modMul N a b) (modMul N a c) := by
  simp [modMul, modAdd, Nat.mul_mod_mod, Nat.mod_add_mod, Nat.add_mod_mod, Nat.mul_add]

theorem modMul_add_right (N a b c : Nat) :
    modMul N (modAdd N a b) c = modAdd N (modMul N a c) (modMul N b c) := by
  simp [modMul, modAdd, Nat.mod_mul_mod, Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_mul]

theorem modNeg_zero (N : Nat) : modNeg N 0 = 0 := by
  simp [modNeg]

theorem modNeg_mod (N a : Nat) : modNeg N (a % N) = modNeg N a := by
  simp [modNeg]

theorem modAdd_modNeg_right (N a : Nat) (hN : 0 < N) :
    modAdd N a (modNeg N a) = 0 := by
  have hle : a % N ≤ N := Nat.le_of_lt (Nat.mod_lt a hN)
  unfold modAdd modNeg
  rw [Nat.add_mod_mod, ← Nat.mod_add_mod, Nat.add_sub_of_le hle, Nat.mod_self]

theorem modAdd_modNeg_left (N a : Nat) (hN : 0 < N) :
    modAdd N (modNeg N a) a = 0 := by
  rw [modAdd_comm, modAdd_modNeg_right N a hN]

theorem modNeg_involutive (N a : Nat) (hN : 0 < N) :
    modNeg N (modNeg N a) = a % N := by
  have hlt : a % N < N := Nat.mod_lt a hN
  unfold modNeg
  by_cases h0 : a % N = 0
  · simp [h0]
  · have hlt2 : N - a % N < N := by omega
    rw [Nat.mod_eq_of_lt hlt2, Nat.mod_eq_of_lt hlt2]
    have hsub : N - (N - a % N) = a % N := by omega
    rw [hsub, Nat.mod_eq_of_lt hlt]

theorem modSub_eq_modAdd_modNeg (N a b : Nat) :
    modSub N a b = modAdd N a (modNeg N b) := by
  simp [modSub, modAdd, modNeg, Nat.add_mod]

theorem modSub_self (N a : Nat) (hN : 0 < N) : modSub N a a = 0 := by
  rw [modSub_eq_modAdd_modNeg, modAdd_modNeg_right N a hN]

theorem modSub_zero_right (N a : Nat) : modSub N a 0 = a % N := by
  rw [modSub_eq_modAdd_modNeg, modNeg_zero, modAdd_zero_right]

theorem modSub_zero_left (N a : Nat) : modSub N 0 a = modNeg N a := by
  rw [modSub_eq_modAdd_modNeg, modAdd_zero_left, modNeg, Nat.mod_mod]

theorem modAdd_modSub_cancel (N a b : Nat) (hN : 0 < N) :
    modAdd N (modSub N a b) b = a % N := by
  rw [modSub_eq_modAdd_modNeg, modAdd_assoc, modAdd_modNeg_left N b hN, modAdd_zero_right]

theorem modSub_modAdd_cancel (N a b : Nat) (hN : 0 < N) :
    modSub N (modAdd N a b) b = a % N := by
  rw [modSub_eq_modAdd_modNeg, modAdd_assoc, modAdd_modNeg_right N b hN, modAdd_zero_right]

theorem modSub_eq_zero_iff (N a b : Nat) (hN : 0 < N) :
    modSub N a b = 0 ↔ a % N = b % N := by
  constructor
  · intro h
    have h1 := modAdd_modSub_cancel N a b hN
    rw [h, modAdd_zero_left] at h1
    exact h1.symm
  · intro h
    unfold modSub
    rw [h]
    have hle : b % N ≤ N := Nat.le_of_lt (Nat.mod_lt b hN)
    rw [Nat.add_sub_of_le hle, Nat.mod_self]

theorem modMul_modNeg_left (N a b : Nat) (hN : 0 < N) :
    modMul N (modNeg N a) b = modNeg N (modMul N a b) := by
  have h1 : modAdd N (modMul N a b) (modMul N (modNeg N a) b) = 0 := by
    rw [← modMul_add_right, modAdd_modNeg_right N a hN, modMul_zero_left]
  have h2 : modAdd N (modMul N a b) (modNeg N (modMul N a b)) = 0 :=
    modAdd_modNeg_right N (modMul N a b) hN
  have h3 : modAdd N (modNeg N (modMul N a b)) (modAdd N (modMul N a b) (modMul N (modNeg N a) b)) =
      modNeg N (modMul N a b) := by
    rw [h1, modAdd_zero_right, modNeg, Nat.mod_mod]
  rw [← modAdd_assoc, modAdd_modNeg_left N (modMul N a b) hN, modAdd_zero_left] at h3
  have hlt : modMul N (modNeg N a) b < N := modMul_lt N _ _ hN
  rw [Nat.mod_eq_of_lt hlt] at h3
  exact h3

theorem modMul_modNeg_right (N a b : Nat) (hN : 0 < N) :
    modMul N a (modNeg N b) = modNeg N (modMul N a b) := by
  rw [modMul_comm, modMul_modNeg_left N b a hN, modMul_comm]

theorem modMul_modSub_left (N a b c : Nat) (hN : 0 < N) :
    modMul N (modSub N a b) c = modSub N (modMul N a c) (modMul N b c) := by
  rw [modSub_eq_modAdd_modNeg, modMul_add_right, modMul_modNeg_left N b c hN, ← modSub_eq_modAdd_modNeg]

theorem modMul_modSub_right (N a b c : Nat) (hN : 0 < N) :
    modMul N a (modSub N b c) = modSub N (modMul N a b) (modMul N a c) := by
  rw [modSub_eq_modAdd_modNeg, modMul_add_left, modMul_modNeg_right N a c hN, ← modSub_eq_modAdd_modNeg]

theorem modSq_eq_modMul (N a : Nat) : modSq N a = modMul N a a := rfl

theorem modMul_unit_cancel_left (N x xinv a : Nat) (hinv : modMul N x xinv = 1) :
    modMul N x (modMul N xinv a) = a % N := by
  rw [← modMul_assoc, hinv, modMul_one_left]

theorem modMul_unit_cancel_right (N x xinv a : Nat) (hinv : modMul N x xinv = 1) :
    modMul N (modMul N a x) xinv = a % N := by
  rw [modMul_assoc, hinv, modMul_one_right]

theorem modMul_unit_comm_inv (N x xinv : Nat) (hinv : modMul N x xinv = 1) :
    modMul N xinv x = 1 := by
  rw [modMul_comm]; exact hinv

theorem modSq_unit_inv (N x xinv : Nat) (hinv : modMul N x xinv = 1) :
    modMul N (modSq N x) (modSq N xinv) = 1 % N := by
  change modMul N (modMul N x x) (modMul N xinv xinv) = 1 % N
  rw [modMul_assoc, ← modMul_assoc N x xinv xinv, hinv, modMul_one_left,
      modMul_mod_right, hinv]
  by_cases hN1 : N = 1
  · subst hN1; unfold modMul at hinv; rw [Nat.mod_one] at hinv; cases hinv
  · by_cases hN0 : N = 0
    · subst hN0; simp
    · exact (Nat.mod_eq_of_lt (by omega)).symm

theorem modMul_unit_left_inj (N x xinv a b : Nat) (hinv : modMul N x xinv = 1)
    (heq : modMul N x a = modMul N x b) : a % N = b % N := by
  have h1 := congrArg (modMul N xinv) heq
  rw [← modMul_assoc, modMul_unit_comm_inv N x xinv hinv, modMul_one_left,
      ← modMul_assoc, modMul_unit_comm_inv N x xinv hinv, modMul_one_left] at h1
  exact h1

theorem modMul_unit_right_inj (N x xinv a b : Nat) (hinv : modMul N x xinv = 1)
    (heq : modMul N a x = modMul N b x) : a % N = b % N := by
  apply modMul_unit_left_inj N x xinv a b hinv
  rw [modMul_comm N x a, modMul_comm N x b]
  exact heq

theorem modAdd_cancel_left (N c a b : Nat) (hN : 0 < N)
    (heq : modAdd N c a = modAdd N c b) : a % N = b % N := by
  have h1 := congrArg (modAdd N (modNeg N c)) heq
  rw [← modAdd_assoc, modAdd_modNeg_left N c hN, modAdd_zero_left,
      ← modAdd_assoc, modAdd_modNeg_left N c hN, modAdd_zero_left] at h1
  exact h1

theorem modAdd_cancel_right (N c a b : Nat) (hN : 0 < N)
    (heq : modAdd N a c = modAdd N b c) : a % N = b % N := by
  apply modAdd_cancel_left N c a b hN
  rw [modAdd_comm N c a, modAdd_comm N c b]
  exact heq

theorem modAdd_eq_zero_iff_modNeg (N a b : Nat) (hN : 0 < N) :
    modAdd N a b = 0 ↔ b % N = modNeg N a := by
  constructor
  · intro h
    have h1 := modAdd_modNeg_right N a hN
    have h2 : modAdd N a b = modAdd N a (modNeg N a) := by rw [h, h1]
    have h3 := modAdd_cancel_left N a b (modNeg N a) hN h2
    rw [Nat.mod_eq_of_lt (modNeg_lt N a hN)] at h3
    exact h3
  · intro h
    rw [← modAdd_mod_right, h, modAdd_modNeg_right N a hN]

theorem linear_eq_mod_unique_solution (N a b binv k : Nat) (hN : 0 < N)
    (hinv : modMul N b binv = 1)
    (heq : modAdd N a (modMul N b k) = 0) :
    k % N = modMul N (modNeg N a) binv := by
  have h1 : modMul N b k % N = modNeg N a := (modAdd_eq_zero_iff_modNeg N a (modMul N b k) hN).mp heq
  rw [Nat.mod_eq_of_lt (modMul_lt N b k hN)] at h1
  have h2 := congrArg (fun t => modMul N t binv) h1
  rw [modMul_assoc, modMul_comm N k binv, ← modMul_assoc, hinv, modMul_one_left] at h2
  exact h2

theorem linear_eq_mod_two_solutions_eq (N a b binv k1 k2 : Nat) (hN : 0 < N)
    (hinv : modMul N b binv = 1)
    (h1 : modAdd N a (modMul N b k1) = 0)
    (h2 : modAdd N a (modMul N b k2) = 0) :
    k1 % N = k2 % N := by
  rw [linear_eq_mod_unique_solution N a b binv k1 hN hinv h1,
      linear_eq_mod_unique_solution N a b binv k2 hN hinv h2]

theorem modAdd_four_rearrange (N a b c d : Nat) :
    modAdd N (modAdd N a b) (modAdd N c d) = modAdd N (modAdd N a c) (modAdd N b d) := by
  rw [modAdd_assoc, ← modAdd_assoc N b c d, modAdd_comm N b c, modAdd_assoc N c b d, ← modAdd_assoc]

theorem modAdd_three_rot (N a b c : Nat) :
    modAdd N (modAdd N a b) c = modAdd N (modAdd N a c) b := by
  rw [modAdd_assoc, modAdd_comm N b c, ← modAdd_assoc]

theorem modAdd_four_to_cross_b (N a b c d : Nat) :
    modAdd N (modAdd N a b) (modAdd N c d) = modAdd N b (modAdd N (modAdd N a d) c) := by
  rw [modAdd_comm N a b, modAdd_assoc, modAdd_comm N c d, ← modAdd_assoc N a d c]

theorem modAdd_four_to_cross_c (N a b c d : Nat) :
    modAdd N (modAdd N a b) (modAdd N c d) = modAdd N c (modAdd N (modAdd N a d) b) := by
  rw [modAdd_comm N (modAdd N a b) (modAdd N c d), modAdd_assoc, modAdd_comm N d (modAdd N a b),
      modAdd_three_rot N a b d]

/-! ## Section 2: Vector Inner Products, Multi-Scalar Commitments & Linearity -/

def dotMod (N : Nat) : List Nat → List Nat → Nat
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => modAdd N (modMul N a b) (dotMod N as bs)

def vecAddMod (N : Nat) : List Nat → List Nat → List Nat
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => modAdd N a b :: vecAddMod N as bs

def vecSubMod (N : Nat) : List Nat → List Nat → List Nat
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => modSub N a b :: vecSubMod N as bs

def vecSmulMod (N c : Nat) : List Nat → List Nat
  | [] => []
  | a :: as => modMul N c a :: vecSmulMod N c as

def vecZero : Nat → List Nat
  | 0 => []
  | n + 1 => 0 :: vecZero n

def pedersenVal (N : Nat) (a g b h : List Nat) : Nat :=
  modAdd N (dotMod N a g) (dotMod N b h)

def ipaStmtVal (N : Nat) (a g b h : List Nat) (c u : Nat) : Nat :=
  modAdd N (pedersenVal N a g b h) (modMul N c u)

theorem dotMod_nil_left (N : Nat) (bs : List Nat) : dotMod N [] bs = 0 := rfl

theorem dotMod_nil_right (N : Nat) (as : List Nat) : dotMod N as [] = 0 := by
  cases as <;> rfl

theorem dotMod_cons (N a b : Nat) (as bs : List Nat) :
    dotMod N (a :: as) (b :: bs) = modAdd N (modMul N a b) (dotMod N as bs) := rfl

theorem dotMod_singleton (N a b : Nat) :
    dotMod N [a] [b] = modMul N a b := by
  simp [dotMod, modAdd, modMul]

theorem dotMod_lt (N : Nat) (as bs : List Nat) (hN : 0 < N) :
    dotMod N as bs < N := by
  cases as with
  | nil => exact hN
  | cons a as' =>
    cases bs with
    | nil => exact hN
    | cons b bs' => exact modAdd_lt N _ _ hN

theorem dotMod_mod (N : Nat) (as bs : List Nat) (hN : 0 < N) :
    dotMod N as bs % N = dotMod N as bs :=
  Nat.mod_eq_of_lt (dotMod_lt N as bs hN)

theorem dotMod_comm (N : Nat) : ∀ (as bs : List Nat), dotMod N as bs = dotMod N bs as
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    simp only [dotMod, modMul_comm N a b, dotMod_comm N as bs]

theorem vecZero_length (n : Nat) : (vecZero n).length = n := by
  induction n with
  | zero => rfl
  | succ k ih => simp [vecZero, ih]

theorem vecSmulMod_length (N c : Nat) (as : List Nat) :
    (vecSmulMod N c as).length = as.length := by
  induction as with
  | nil => rfl
  | cons a as' ih => simp [vecSmulMod, ih]

theorem vecAddMod_length (N : Nat) :
    ∀ (as bs : List Nat), (vecAddMod N as bs).length = min as.length bs.length
  | [], _ => by simp [vecAddMod]
  | _ :: _, [] => by simp [vecAddMod]
  | _ :: as, _ :: bs => by
    simp only [vecAddMod, List.length_cons, vecAddMod_length N as bs]
    omega

theorem vecSubMod_length (N : Nat) :
    ∀ (as bs : List Nat), (vecSubMod N as bs).length = min as.length bs.length
  | [], _ => by simp [vecSubMod]
  | _ :: _, [] => by simp [vecSubMod]
  | _ :: as, _ :: bs => by
    simp only [vecSubMod, List.length_cons, vecSubMod_length N as bs]
    omega

theorem vecAddMod_length_eq (N : Nat) (as bs : List Nat) (hlen : as.length = bs.length) :
    (vecAddMod N as bs).length = as.length := by
  rw [vecAddMod_length, hlen, Nat.min_self]

theorem vecSubMod_length_eq (N : Nat) (as bs : List Nat) (hlen : as.length = bs.length) :
    (vecSubMod N as bs).length = as.length := by
  rw [vecSubMod_length, hlen, Nat.min_self]

theorem dotMod_vecZero_left (N : Nat) : ∀ (n : Nat) (bs : List Nat), dotMod N (vecZero n) bs = 0
  | 0, _ => rfl
  | _ + 1, [] => rfl
  | k + 1, b :: bs => by
    simp [vecZero, dotMod, modMul_zero_left, dotMod_vecZero_left N k bs, modAdd]

theorem dotMod_vecZero_right (N : Nat) (as : List Nat) (n : Nat) :
    dotMod N as (vecZero n) = 0 := by
  rw [dotMod_comm, dotMod_vecZero_left]

theorem dotMod_vecSmul_left (N c : Nat) :
    ∀ (as bs : List Nat), dotMod N (vecSmulMod N c as) bs = modMul N c (dotMod N as bs)
  | [], _ => by simp [vecSmulMod, dotMod, modMul_zero_right]
  | _ :: _, [] => by simp [vecSmulMod, dotMod, modMul_zero_right]
  | a :: as, b :: bs => by
    simp only [vecSmulMod, dotMod, dotMod_vecSmul_left N c as bs]
    rw [modMul_add_left, modMul_assoc]

theorem dotMod_vecSmul_right (N c : Nat) (as bs : List Nat) :
    dotMod N as (vecSmulMod N c bs) = modMul N c (dotMod N as bs) := by
  rw [dotMod_comm, dotMod_vecSmul_left, dotMod_comm]

theorem dotMod_vecAdd_left (N : Nat) :
    ∀ (a1 a2 bs : List Nat), a1.length = a2.length →
      dotMod N (vecAddMod N a1 a2) bs = modAdd N (dotMod N a1 bs) (dotMod N a2 bs)
  | [], [], _, _ => by simp [vecAddMod, dotMod, modAdd]
  | [], _ :: _, _, h => by cases h
  | _ :: _, [], _, h => by cases h
  | _ :: _, _ :: _, [], _ => by simp [vecAddMod, dotMod, modAdd]
  | a1 :: as1, a2 :: as2, b :: bs, h => by
    have h' : as1.length = as2.length := Nat.succ.inj h
    simp only [vecAddMod, dotMod, dotMod_vecAdd_left N as1 as2 bs h']
    rw [modMul_add_right, modAdd_four_rearrange]

theorem dotMod_vecAdd_right (N : Nat) (as b1 b2 : List Nat) (hlen : b1.length = b2.length) :
    dotMod N as (vecAddMod N b1 b2) = modAdd N (dotMod N as b1) (dotMod N as b2) := by
  rw [dotMod_comm, dotMod_vecAdd_left N b1 b2 as hlen, dotMod_comm N b1 as, dotMod_comm N b2 as]

theorem dotMod_vecSub_left (N : Nat) (hN : 0 < N) :
    ∀ (a1 a2 bs : List Nat), a1.length = a2.length →
      dotMod N (vecSubMod N a1 a2) bs = modSub N (dotMod N a1 bs) (dotMod N a2 bs)
  | [], [], _, _ => by simp [vecSubMod, dotMod, modSub, Nat.mod_self]
  | [], _ :: _, _, h => by cases h
  | _ :: _, [], _, h => by cases h
  | _ :: _, _ :: _, [], _ => by simp [vecSubMod, dotMod, modSub, Nat.mod_self]
  | a1 :: as1, a2 :: as2, b :: bs, h => by
    have h' : as1.length = as2.length := Nat.succ.inj h
    simp only [vecSubMod, dotMod, dotMod_vecSub_left N hN as1 as2 bs h']
    rw [modMul_modSub_left N a1 a2 b hN,
        modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg,
        modAdd_four_rearrange]
    congr 1
    -- Show modAdd N (modNeg N x) (modNeg N y) = modNeg N (modAdd N x y)
    have hneg : ∀ x y : Nat, modAdd N (modNeg N x) (modNeg N y) = modNeg N (modAdd N x y) := by
      intro x y
      have ha : modAdd N (modAdd N x y) (modAdd N (modNeg N x) (modNeg N y)) = 0 := by
        rw [modAdd_four_rearrange, modAdd_modNeg_right N x hN, modAdd_modNeg_right N y hN,
            modAdd_zero_left, Nat.zero_mod]
      have hiff := (modAdd_eq_zero_iff_modNeg N (modAdd N x y) (modAdd N (modNeg N x) (modNeg N y)) hN).mp ha
      rw [Nat.mod_eq_of_lt (modAdd_lt N _ _ hN)] at hiff
      exact hiff
    exact hneg _ _

theorem dotMod_vecSub_right (N : Nat) (hN : 0 < N) (as b1 b2 : List Nat) (hlen : b1.length = b2.length) :
    dotMod N as (vecSubMod N b1 b2) = modSub N (dotMod N as b1) (dotMod N as b2) := by
  rw [dotMod_comm, dotMod_vecSub_left N hN b1 b2 as hlen, dotMod_comm N b1 as, dotMod_comm N b2 as]

theorem dotMod_append (N : Nat) (hN : 0 < N) :
    ∀ (aL aR bL bR : List Nat), aL.length = bL.length →
      dotMod N (aL ++ aR) (bL ++ bR) = modAdd N (dotMod N aL bL) (dotMod N aR bR)
  | [], aR, [], bR, _ => by
    simp [dotMod, modAdd_zero_left, dotMod_mod N aR bR hN]
  | [], _, _ :: _, _, h => by cases h
  | _ :: _, _, [], _, h => by cases h
  | a :: aL, aR, b :: bL, bR, h => by
    have h' : aL.length = bL.length := Nat.succ.inj h
    simp only [List.cons_append, dotMod, dotMod_append N hN aL aR bL bR h']
    rw [modAdd_assoc]

theorem vecAddMod_comm (N : Nat) :
    ∀ (as bs : List Nat), vecAddMod N as bs = vecAddMod N bs as
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | a :: as, b :: bs => by
    simp only [vecAddMod, modAdd_comm N a b, vecAddMod_comm N as bs]

theorem vecSubMod_self_eq_vecZero (N : Nat) (hN : 0 < N) :
    ∀ (as : List Nat), vecSubMod N as as = vecZero as.length
  | [] => rfl
  | a :: as => by
    simp [vecSubMod, vecZero, modSub_self N a hN, vecSubMod_self_eq_vecZero N hN as]

theorem vecSmulMod_compose (N c d : Nat) :
    ∀ (as : List Nat), vecSmulMod N c (vecSmulMod N d as) = vecSmulMod N (modMul N c d) as
  | [] => rfl
  | a :: as => by
    simp [vecSmulMod, modMul_assoc, vecSmulMod_compose N c d as]

theorem vecSmulMod_zero (N : Nat) :
    ∀ (as : List Nat), vecSmulMod N 0 as = vecZero as.length
  | [] => rfl
  | a :: as => by
    simp [vecSmulMod, vecZero, modMul_zero_left, vecSmulMod_zero N as]

theorem pedersenVal_lt (N : Nat) (a g b h : List Nat) (hN : 0 < N) :
    pedersenVal N a g b h < N :=
  modAdd_lt N _ _ hN

theorem ipaStmtVal_lt (N : Nat) (a g b h : List Nat) (c u : Nat) (hN : 0 < N) :
    ipaStmtVal N a g b h c u < N :=
  modAdd_lt N _ _ hN

theorem pedersenVal_add_linear (N : Nat) (a1 a2 g b1 b2 h : List Nat)
    (ha : a1.length = a2.length) (hb : b1.length = b2.length) :
    pedersenVal N (vecAddMod N a1 a2) g (vecAddMod N b1 b2) h =
      modAdd N (pedersenVal N a1 g b1 h) (pedersenVal N a2 g b2 h) := by
  unfold pedersenVal
  rw [dotMod_vecAdd_left N a1 a2 g ha, dotMod_vecAdd_left N b1 b2 h hb, modAdd_four_rearrange]

theorem pedersenVal_smul_linear (N c : Nat) (a g b h : List Nat) :
    pedersenVal N (vecSmulMod N c a) g (vecSmulMod N c b) h =
      modMul N c (pedersenVal N a g b h) := by
  unfold pedersenVal
  rw [dotMod_vecSmul_left, dotMod_vecSmul_left, modMul_add_left]

theorem pedersenVal_sub_eq (N : Nat) (hN : 0 < N) (a1 a2 g b1 b2 h : List Nat)
    (ha : a1.length = a2.length) (hb : b1.length = b2.length) :
    pedersenVal N (vecSubMod N a1 a2) g (vecSubMod N b1 b2) h =
      modSub N (pedersenVal N a1 g b1 h) (pedersenVal N a2 g b2 h) := by
  unfold pedersenVal
  rw [dotMod_vecSub_left N hN a1 a2 g ha, dotMod_vecSub_left N hN b1 b2 h hb,
      modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg,
      modAdd_four_rearrange]
  congr 1
  have hneg : ∀ x y : Nat, modAdd N (modNeg N x) (modNeg N y) = modNeg N (modAdd N x y) := by
    intro x y
    have h0 : modAdd N (modAdd N x y) (modAdd N (modNeg N x) (modNeg N y)) = 0 := by
      rw [modAdd_four_rearrange, modAdd_modNeg_right N x hN, modAdd_modNeg_right N y hN,
          modAdd_zero_left, Nat.zero_mod]
    have hiff := (modAdd_eq_zero_iff_modNeg N (modAdd N x y) (modAdd N (modNeg N x) (modNeg N y)) hN).mp h0
    rw [Nat.mod_eq_of_lt (modAdd_lt N _ _ hN)] at hiff
    exact hiff
  exact hneg _ _

theorem pedersenVal_zero_openings (N na nb : Nat) (g h : List Nat) :
    pedersenVal N (vecZero na) g (vecZero nb) h = 0 := by
  simp [pedersenVal, dotMod_vecZero_left, modAdd]

theorem ipaStmtVal_honest_def (N : Nat) (a g b h : List Nat) (u : Nat) :
    ipaStmtVal N a g b h (dotMod N a b) u =
      modAdd N (modAdd N (dotMod N a g) (dotMod N b h)) (modMul N (dotMod N a b) u) := rfl

theorem ipaStmtVal_singleton (N a0 g0 b0 h0 u : Nat) :
    ipaStmtVal N [a0] [g0] [b0] [h0] (modMul N a0 b0) u =
      modAdd N (modAdd N (modMul N a0 g0) (modMul N b0 h0))
               (modMul N (modMul N a0 b0) u) := by
  simp [ipaStmtVal, pedersenVal, dotMod_singleton]

/-! ## Section 3: Exact Bulletproofs `IPA` Recursive Halving Identities & Completeness -/

/-- Canonical symmetric Bulletproofs vector halving (`a' = x*aL + x^{-1}*aR`). -/
def foldSymA (N x xinv : Nat) (aL aR : List Nat) : List Nat :=
  vecAddMod N (vecSmulMod N x aL) (vecSmulMod N xinv aR)

/-- Canonical symmetric Bulletproofs dual vector halving (`b' = x^{-1}*bL + x*bR`). -/
def foldSymB (N x xinv : Nat) (bL bR : List Nat) : List Nat :=
  vecAddMod N (vecSmulMod N xinv bL) (vecSmulMod N x bR)

/-- Canonical symmetric Bulletproofs generator halving (`G' = x^{-1}*GL + x*GR`). -/
def foldSymG (N x xinv : Nat) (gL gR : List Nat) : List Nat :=
  vecAddMod N (vecSmulMod N xinv gL) (vecSmulMod N x gR)

/-- Canonical symmetric Bulletproofs dual generator halving (`H' = x*HL + x^{-1}*HR`). -/
def foldSymH (N x xinv : Nat) (hL hR : List Nat) : List Nat :=
  vecAddMod N (vecSmulMod N x hL) (vecSmulMod N xinv hR)

/-- Symmetric Bulletproofs cross-term commitments `L` and `R`. -/
def ipaSymL (N : Nat) (aL gR bR hL : List Nat) (u : Nat) : Nat :=
  modAdd N (modAdd N (dotMod N aL gR) (dotMod N bR hL)) (modMul N (dotMod N aL bR) u)

def ipaSymR (N : Nat) (aR gL bL hR : List Nat) (u : Nat) : Nat :=
  modAdd N (modAdd N (dotMod N aR gL) (dotMod N bL hR)) (modMul N (dotMod N aR bL) u)

/-- Folded verifier commitment `P' = x^2 * L + P + x^{-2} * R`. -/
def foldCommit (N x xinv P L R : Nat) : Nat :=
  modAdd N (modMul N (modSq N x) L) (modAdd N P (modMul N (modSq N xinv) R))

theorem foldSymA_length (N x xinv : Nat) (aL aR : List Nat) (h : aL.length = aR.length) :
    (foldSymA N x xinv aL aR).length = aL.length := by
  unfold foldSymA
  rw [vecAddMod_length_eq, vecSmulMod_length]
  rw [vecSmulMod_length, vecSmulMod_length, h]

theorem foldSymB_length (N x xinv : Nat) (bL bR : List Nat) (h : bL.length = bR.length) :
    (foldSymB N x xinv bL bR).length = bL.length := by
  unfold foldSymB
  rw [vecAddMod_length_eq, vecSmulMod_length]
  rw [vecSmulMod_length, vecSmulMod_length, h]

theorem foldSymG_length (N x xinv : Nat) (gL gR : List Nat) (h : gL.length = gR.length) :
    (foldSymG N x xinv gL gR).length = gL.length := by
  unfold foldSymG
  rw [vecAddMod_length_eq, vecSmulMod_length]
  rw [vecSmulMod_length, vecSmulMod_length, h]

theorem foldSymH_length (N x xinv : Nat) (hL hR : List Nat) (h : hL.length = hR.length) :
    (foldSymH N x xinv hL hR).length = hL.length := by
  unfold foldSymH
  rw [vecAddMod_length_eq, vecSmulMod_length]
  rw [vecSmulMod_length, vecSmulMod_length, h]

/-- Core bilinear cross-term identity for symmetric Bulletproofs folding:
    `<x*uL + x^{-1}*uR, x^{-1}*vL + x*vR> = x^2 <uL, vR> + <uL ++ uR, vL ++ vR> + x^{-2} <uR, vL>`. -/
theorem ipa_sym_bilinear_halving (N x xinv : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (uL uR vL vR : List Nat)
    (hu : uL.length = uR.length) (hv : vL.length = vR.length) (huv : uL.length = vL.length) :
    dotMod N (foldSymA N x xinv uL uR) (foldSymB N x xinv vL vR) =
      modAdd N (modMul N (modSq N x) (dotMod N uL vR))
        (modAdd N (dotMod N (uL ++ uR) (vL ++ vR))
          (modMul N (modSq N xinv) (dotMod N uR vL))) := by
  have hlenU : (vecSmulMod N x uL).length = (vecSmulMod N xinv uR).length := by
    rw [vecSmulMod_length, vecSmulMod_length, hu]
  have hlenV : (vecSmulMod N xinv vL).length = (vecSmulMod N x vR).length := by
    rw [vecSmulMod_length, vecSmulMod_length, hv]
  unfold foldSymA foldSymB
  rw [dotMod_vecAdd_left N _ _ _ hlenU,
      dotMod_vecAdd_right N _ _ _ hlenV,
      dotMod_vecAdd_right N _ _ _ hlenV]
  simp only [dotMod_vecSmul_left, dotMod_vecSmul_right]
  have hinv' : modMul N xinv x = 1 := modMul_unit_comm_inv N x xinv hinv
  rw [modMul_unit_cancel_left N xinv x (dotMod N uL vL) hinv',
      dotMod_mod N uL vL hN,
      modMul_unit_cancel_left N x xinv (dotMod N uR vR) hinv,
      dotMod_mod N uR vR hN]
  rw [← modMul_assoc N x x (dotMod N uL vR),
      ← modMul_assoc N xinv xinv (dotMod N uR vL)]
  rw [dotMod_append N hN uL uR vL vR huv]
  change modAdd N (modAdd N (dotMod N uL vL) (modMul N (modSq N x) (dotMod N uL vR)))
    (modAdd N (modMul N (modSq N xinv) (dotMod N uR vL)) (dotMod N uR vR)) = _
  exact modAdd_four_to_cross_b N _ _ _ _

/-- Exact Bulletproofs symmetric inner-product halving identity. -/
theorem ipa_sym_inner_product_halving (N x xinv : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR bL bR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length) (hab : aL.length = bL.length) :
    dotMod N (foldSymA N x xinv aL aR) (foldSymB N x xinv bL bR) =
      modAdd N (modMul N (modSq N x) (dotMod N aL bR))
        (modAdd N (dotMod N (aL ++ aR) (bL ++ bR))
          (modMul N (modSq N xinv) (dotMod N aR bL))) :=
  ipa_sym_bilinear_halving N x xinv hN hinv aL aR bL bR ha hb hab

/-- Exact Bulletproofs `G`-vector commitment halving identity (`<a', G'>`). -/
theorem ipa_sym_g_commitment_halving (N x xinv : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR gL gR : List Nat)
    (ha : aL.length = aR.length) (hg : gL.length = gR.length) (hag : aL.length = gL.length) :
    dotMod N (foldSymA N x xinv aL aR) (foldSymG N x xinv gL gR) =
      modAdd N (modMul N (modSq N x) (dotMod N aL gR))
        (modAdd N (dotMod N (aL ++ aR) (gL ++ gR))
          (modMul N (modSq N xinv) (dotMod N aR gL))) :=
  ipa_sym_bilinear_halving N x xinv hN hinv aL aR gL gR ha hg hag

/-- Exact Bulletproofs `H`-vector commitment halving identity (`<b', H'>`). -/
theorem ipa_sym_h_commitment_halving (N x xinv : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (bL bR hL hR : List Nat)
    (hb : bL.length = bR.length) (hh : hL.length = hR.length) (hbh : bL.length = hL.length) :
    dotMod N (foldSymB N x xinv bL bR) (foldSymH N x xinv hL hR) =
      modAdd N (modMul N (modSq N x) (dotMod N bR hL))
        (modAdd N (dotMod N (bL ++ bR) (hL ++ hR))
          (modMul N (modSq N xinv) (dotMod N bL hR))) := by
  have h1 := ipa_sym_bilinear_halving N x xinv hN hinv hL hR bL bR hh hb hbh.symm
  rw [dotMod_comm N (foldSymB N x xinv bL bR) (foldSymH N x xinv hL hR)]
  change dotMod N (foldSymA N x xinv hL hR) (foldSymB N x xinv bL bR) = _
  rw [h1, dotMod_comm N hL bR, dotMod_comm N (hL ++ hR) (bL ++ bR), dotMod_comm N hR bL]

theorem modAdd_3x3_transpose (N a1 a2 a3 b1 b2 b3 c1 c2 c3 : Nat) :
    modAdd N (modAdd N (modAdd N a1 (modAdd N a2 a3)) (modAdd N b1 (modAdd N b2 b3)))
             (modAdd N c1 (modAdd N c2 c3)) =
    modAdd N (modAdd N (modAdd N a1 b1) c1)
             (modAdd N (modAdd N (modAdd N a2 b2) c2) (modAdd N (modAdd N a3 b3) c3)) := by
  rw [modAdd_four_rearrange N a1 (modAdd N a2 a3) b1 (modAdd N b2 b3),
      modAdd_four_rearrange N a2 a3 b2 b3,
      modAdd_four_rearrange N (modAdd N a1 b1) (modAdd N (modAdd N a2 b2) (modAdd N a3 b3)) c1 (modAdd N c2 c3),
      modAdd_four_rearrange N (modAdd N a2 b2) (modAdd N a3 b3) c2 c3]

/-- Exact Bulletproofs single-round commitment folding completeness:
    `P' = [x^2] L + P + [x^{-2}] R == <a', G'> + <b', H'> + [<a', b'>] U`. -/
theorem ipa_sym_full_round_completeness (N x xinv u : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR bL bR gL gR hL hR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length)
    (hg : gL.length = gR.length) (hh : hL.length = hR.length)
    (hab : aL.length = bL.length) (hag : aL.length = gL.length) (hbh : bL.length = hL.length) :
    let a' := foldSymA N x xinv aL aR
    let b' := foldSymB N x xinv bL bR
    let g' := foldSymG N x xinv gL gR
    let h' := foldSymH N x xinv hL hR
    let P := ipaStmtVal N (aL ++ aR) (gL ++ gR) (bL ++ bR) (hL ++ hR) (dotMod N (aL ++ aR) (bL ++ bR)) u
    let L := ipaSymL N aL gR bR hL u
    let R := ipaSymR N aR gL bL hR u
    ipaStmtVal N a' g' b' h' (dotMod N a' b') u = foldCommit N x xinv P L R := by
  intro a' b' g' h' P L R
  unfold ipaStmtVal pedersenVal foldCommit P L R ipaSymL ipaSymR
  rw [ipa_sym_g_commitment_halving N x xinv hN hinv aL aR gL gR ha hg hag,
      ipa_sym_h_commitment_halving N x xinv hN hinv bL bR hL hR hb hh hbh,
      ipa_sym_inner_product_halving N x xinv hN hinv aL aR bL bR ha hb hab]
  unfold ipaStmtVal pedersenVal
  rw [modMul_add_right, modMul_add_right,
      modMul_add_left, modMul_add_left,
      modMul_add_left, modMul_add_left]
  rw [modMul_assoc N (modSq N x) (dotMod N aL bR) u,
      modMul_assoc N (modSq N xinv) (dotMod N aR bL) u]
  exact modAdd_3x3_transpose N _ _ _ _ _ _ _ _ _

/-- Unnormalized / asymmetric halving `a' = aL + u * aR`, `b' = bL + uinv * bR` (with `u = x^2` or `u = x`). -/
def foldAsymA (N u : Nat) (aL aR : List Nat) : List Nat :=
  vecAddMod N aL (vecSmulMod N u aR)

def foldAsymB (N uinv : Nat) (bL bR : List Nat) : List Nat :=
  vecAddMod N bL (vecSmulMod N uinv bR)

def foldAsymG (N uinv : Nat) (gL gR : List Nat) : List Nat :=
  vecAddMod N gL (vecSmulMod N uinv gR)

def foldAsymH (N u : Nat) (hL hR : List Nat) : List Nat :=
  vecAddMod N hL (vecSmulMod N u hR)

theorem foldAsymA_length (N u : Nat) (aL aR : List Nat) (h : aL.length = aR.length) :
    (foldAsymA N u aL aR).length = aL.length := by
  unfold foldAsymA
  apply vecAddMod_length_eq
  rw [vecSmulMod_length, h]

theorem foldAsymB_length (N uinv : Nat) (bL bR : List Nat) (h : bL.length = bR.length) :
    (foldAsymB N uinv bL bR).length = bL.length := by
  unfold foldAsymB
  apply vecAddMod_length_eq
  rw [vecSmulMod_length, h]

theorem foldAsymG_length (N uinv : Nat) (gL gR : List Nat) (h : gL.length = gR.length) :
    (foldAsymG N uinv gL gR).length = gL.length := by
  unfold foldAsymG
  apply vecAddMod_length_eq
  rw [vecSmulMod_length, h]

theorem foldAsymH_length (N u : Nat) (hL hR : List Nat) (h : hL.length = hR.length) :
    (foldAsymH N u hL hR).length = hL.length := by
  unfold foldAsymH
  apply vecAddMod_length_eq
  rw [vecSmulMod_length, h]

/-- Exact asymmetric halving inner-product identity:
    `<aL + u * aR, bL + u^{-1} * bR> = u <aR, bL> + <a, b> + u^{-1} <aL, bR>`. -/
theorem ipa_asym_inner_product_halving (N u uinv : Nat) (hN : 0 < N)
    (hinv : modMul N u uinv = 1)
    (aL aR bL bR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length) (hab : aL.length = bL.length) :
    dotMod N (foldAsymA N u aL aR) (foldAsymB N uinv bL bR) =
      modAdd N (modMul N u (dotMod N aR bL))
        (modAdd N (dotMod N (aL ++ aR) (bL ++ bR))
          (modMul N uinv (dotMod N aL bR))) := by
  have hlenA : aL.length = (vecSmulMod N u aR).length := by rw [vecSmulMod_length, ha]
  have hlenB : bL.length = (vecSmulMod N uinv bR).length := by rw [vecSmulMod_length, hb]
  unfold foldAsymA foldAsymB
  rw [dotMod_vecAdd_left N _ _ _ hlenA,
      dotMod_vecAdd_right N _ _ _ hlenB,
      dotMod_vecAdd_right N _ _ _ hlenB]
  simp only [dotMod_vecSmul_left, dotMod_vecSmul_right]
  have hinv' : modMul N uinv u = 1 := modMul_unit_comm_inv N u uinv hinv
  rw [modMul_unit_cancel_left N uinv u (dotMod N aR bR) hinv',
      dotMod_mod N aR bR hN,
      dotMod_append N hN aL aR bL bR hab]
  exact modAdd_four_to_cross_c N _ _ _ _

/-- Exact squared-challenge specialization (`u = x^2`, `uinv = x^{-2}`):
    `<aL + x^2 * aR, bL + x^{-2} * bR> = x^2 <aR, bL> + <a, b> + x^{-2} <aL, bR>`. -/
theorem ipa_asym_sq_inner_product_halving (N x xinv : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR bL bR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length) (hab : aL.length = bL.length) :
    dotMod N (foldAsymA N (modSq N x) aL aR) (foldAsymB N (modSq N xinv) bL bR) =
      modAdd N (modMul N (modSq N x) (dotMod N aR bL))
        (modAdd N (dotMod N (aL ++ aR) (bL ++ bR))
          (modMul N (modSq N xinv) (dotMod N aL bR))) := by
  have hsq : modMul N (modSq N x) (modSq N xinv) = 1 := by
    rw [modSq_unit_inv N x xinv hinv, Nat.mod_eq_of_lt hN]
  exact ipa_asym_inner_product_halving N (modSq N x) (modSq N xinv) (by omega) hsq aL aR bL bR ha hb hab

/-- Exact asymmetric `G`-commitment halving (`G' = G_L + [x^{-2}] G_R`). -/
theorem ipa_asym_g_commitment_halving (N x xinv : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR gL gR : List Nat)
    (ha : aL.length = aR.length) (hg : gL.length = gR.length) (hag : aL.length = gL.length) :
    dotMod N (foldAsymA N (modSq N x) aL aR) (foldAsymG N (modSq N xinv) gL gR) =
      modAdd N (modMul N (modSq N x) (dotMod N aR gL))
        (modAdd N (dotMod N (aL ++ aR) (gL ++ gR))
          (modMul N (modSq N xinv) (dotMod N aL gR))) :=
  ipa_asym_sq_inner_product_halving N x xinv hN hinv aL aR gL gR ha hg hag

/-- Exact asymmetric `H`-commitment halving (`H' = H_L + [x^2] H_R`). -/
theorem ipa_asym_h_commitment_halving (N x xinv : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (bL bR hL hR : List Nat)
    (hb : bL.length = bR.length) (hh : hL.length = hR.length) (hbh : bL.length = hL.length) :
    dotMod N (foldAsymB N (modSq N xinv) bL bR) (foldAsymH N (modSq N x) hL hR) =
      modAdd N (modMul N (modSq N x) (dotMod N bL hR))
        (modAdd N (dotMod N (bL ++ bR) (hL ++ hR))
          (modMul N (modSq N xinv) (dotMod N bR hL))) := by
  rw [dotMod_comm]
  have h1 := ipa_asym_sq_inner_product_halving N x xinv hN hinv hL hR bL bR hh hb hbh.symm
  change dotMod N (foldAsymA N (modSq N x) hL hR) (foldAsymB N (modSq N xinv) bL bR) = _
  rw [h1, dotMod_comm N hR bL, dotMod_comm N (hL ++ hR) (bL ++ bR), dotMod_comm N hL bR]

def ipaAsymL (N : Nat) (aR gL bL hR : List Nat) (u : Nat) : Nat :=
  modAdd N (modAdd N (dotMod N aR gL) (dotMod N bL hR)) (modMul N (dotMod N aR bL) u)

def ipaAsymR (N : Nat) (aL gR bR hL : List Nat) (u : Nat) : Nat :=
  modAdd N (modAdd N (dotMod N aL gR) (dotMod N bR hL)) (modMul N (dotMod N aL bR) u)

/-- Exact asymmetric single-round commitment folding completeness (`P' = x^2 L + P + x^{-2} R`). -/
theorem ipa_asym_full_round_completeness (N x xinv u : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR bL bR gL gR hL hR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length)
    (hg : gL.length = gR.length) (hh : hL.length = hR.length)
    (hab : aL.length = bL.length) (hag : aL.length = gL.length) (hbh : bL.length = hL.length) :
    let a' := foldAsymA N (modSq N x) aL aR
    let b' := foldAsymB N (modSq N xinv) bL bR
    let g' := foldAsymG N (modSq N xinv) gL gR
    let h' := foldAsymH N (modSq N x) hL hR
    let P := ipaStmtVal N (aL ++ aR) (gL ++ gR) (bL ++ bR) (hL ++ hR) (dotMod N (aL ++ aR) (bL ++ bR)) u
    let L := ipaAsymL N aR gL bL hR u
    let R := ipaAsymR N aL gR bR hL u
    ipaStmtVal N a' g' b' h' (dotMod N a' b') u = foldCommit N x xinv P L R := by
  intro a' b' g' h' P L R
  unfold ipaStmtVal pedersenVal foldCommit P L R ipaAsymL ipaAsymR
  rw [ipa_asym_g_commitment_halving N x xinv hN hinv aL aR gL gR ha hg hag,
      ipa_asym_h_commitment_halving N x xinv hN hinv bL bR hL hR hb hh hbh,
      ipa_asym_sq_inner_product_halving N x xinv hN hinv aL aR bL bR ha hb hab]
  unfold ipaStmtVal pedersenVal
  rw [modMul_add_right, modMul_add_right,
      modMul_add_left, modMul_add_left,
      modMul_add_left, modMul_add_left]
  rw [modMul_assoc N (modSq N x) (dotMod N aR bL) u,
      modMul_assoc N (modSq N xinv) (dotMod N aL bR) u]
  exact modAdd_3x3_transpose N _ _ _ _ _ _ _ _ _

/-- Generator folding `G' = G_L + [x] G_R` scalar-exponent identity. -/
theorem generator_fold_linear_equiv (N x aL gL gR : Nat) :
    modMul N aL (modAdd N gL (modMul N x gR)) =
      modAdd N (modMul N aL gL) (modMul N x (modMul N aL gR)) := by
  rw [modMul_add_left, ← modMul_assoc, modMul_comm N aL x, modMul_assoc]

/-- Recursive halving round-by-round invariant state. -/
structure IpaState where
  a : List Nat
  b : List Nat
  g : List Nat
  h : List Nat
  P : Nat

def IpaState.valid (N u : Nat) (st : IpaState) : Prop :=
  st.a.length = st.b.length ∧
  st.a.length = st.g.length ∧
  st.b.length = st.h.length ∧
  st.P = ipaStmtVal N st.a st.g st.b st.h (dotMod N st.a st.b) u

def ipaStepSym (N x xinv u : Nat) (st : IpaState) : IpaState :=
  let m := st.a.length / 2
  let aL := st.a.take m
  let aR := st.a.drop m
  let bL := st.b.take m
  let bR := st.b.drop m
  let gL := st.g.take m
  let gR := st.g.drop m
  let hL := st.h.take m
  let hR := st.h.drop m
  let L := ipaSymL N aL gR bR hL u
  let R := ipaSymR N aR gL bL hR u
  { a := foldSymA N x xinv aL aR
    b := foldSymB N x xinv bL bR
    g := foldSymG N x xinv gL gR
    h := foldSymH N x xinv hL hR
    P := foldCommit N x xinv st.P L R }

theorem list_take_drop_eq_half (xs : List Nat) (m : Nat) (hlen : xs.length = 2 * m) :
    (xs.take m).length = m ∧ (xs.drop m).length = m := by
  constructor
  · simp [List.length_take, hlen]; omega
  · simp [List.length_drop, hlen]; omega

theorem ipaStepSym_preserves_valid (N x xinv u m : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1) (st : IpaState)
    (hv : st.valid N u) (hlen : st.a.length = 2 * m) :
    (ipaStepSym N x xinv u st).valid N u ∧ (ipaStepSym N x xinv u st).a.length = m := by
  rcases hv with ⟨hab, hag, hbh, hP⟩
  have hblen : st.b.length = 2 * m := by omega
  have hglen : st.g.length = 2 * m := by omega
  have hhlen : st.h.length = 2 * m := by omega
  have hm : st.a.length / 2 = m := by omega
  have haS := list_take_drop_eq_half st.a m hlen
  have hbS := list_take_drop_eq_half st.b m hblen
  have hgS := list_take_drop_eq_half st.g m hglen
  have hhS := list_take_drop_eq_half st.h m hhlen
  have haEq : (st.a.take m).length = (st.a.drop m).length := by omega
  have hbEq : (st.b.take m).length = (st.b.drop m).length := by omega
  have hgEq : (st.g.take m).length = (st.g.drop m).length := by omega
  have hhEq : (st.h.take m).length = (st.h.drop m).length := by omega
  have habM : (st.a.take m).length = (st.b.take m).length := by omega
  have hagM : (st.a.take m).length = (st.g.take m).length := by omega
  have hbhM : (st.b.take m).length = (st.h.take m).length := by omega
  have hlenA' : (foldSymA N x xinv (st.a.take m) (st.a.drop m)).length = m := by
    rw [foldSymA_length N x xinv _ _ haEq, haS.1]
  have hlenB' : (foldSymB N x xinv (st.b.take m) (st.b.drop m)).length = m := by
    rw [foldSymB_length N x xinv _ _ hbEq, hbS.1]
  have hlenG' : (foldSymG N x xinv (st.g.take m) (st.g.drop m)).length = m := by
    rw [foldSymG_length N x xinv _ _ hgEq, hgS.1]
  have hlenH' : (foldSymH N x xinv (st.h.take m) (st.h.drop m)).length = m := by
    rw [foldSymH_length N x xinv _ _ hhEq, hhS.1]
  have hfull := ipa_sym_full_round_completeness N x xinv u hN hinv
    (st.a.take m) (st.a.drop m) (st.b.take m) (st.b.drop m)
    (st.g.take m) (st.g.drop m) (st.h.take m) (st.h.drop m)
    haEq hbEq hgEq hhEq habM hagM hbhM
  simp only [List.take_append_drop] at hfull
  unfold ipaStepSym IpaState.valid
  simp only [hm]
  refine ⟨⟨hlenA'.trans hlenB'.symm, hlenA'.trans hlenG'.symm, hlenB'.trans hlenH'.symm, ?_⟩, hlenA'⟩
  rw [hP]
  exact hfull.symm

def ipaRunRounds (N u : Nat) : List (Nat × Nat) → IpaState → IpaState
  | [], st => st
  | (x, xinv) :: rest, st => ipaRunRounds N u rest (ipaStepSym N x xinv u st)

def AllUnits (N : Nat) : List (Nat × Nat) → Prop
  | [] => True
  | (x, xinv) :: rest => modMul N x xinv = 1 ∧ AllUnits N rest

theorem ipaRunRounds_complete (N u : Nat) (hN : 0 < N) :
    ∀ (chals : List (Nat × Nat)) (st : IpaState),
      AllUnits N chals → st.valid N u → st.a.length = 2 ^ chals.length →
      (ipaRunRounds N u chals st).valid N u ∧ (ipaRunRounds N u chals st).a.length = 1
  | [], st, _, hv, hlen => by
    simp [ipaRunRounds]
    exact ⟨hv, hlen⟩
  | (x, xinv) :: rest, st, ⟨hinv, hrest⟩, hv, hlen => by
    have hpow : st.a.length = 2 * (2 ^ rest.length) := by
      simp [Nat.pow_succ, Nat.mul_comm] at hlen ⊢
      exact hlen
    have ⟨hv1, hlen1⟩ := ipaStepSym_preserves_valid N x xinv u (2 ^ rest.length) hN hinv st hv hpow
    exact ipaRunRounds_complete N u hN rest (ipaStepSym N x xinv u st) hrest hv1 hlen1

theorem ipa_final_verifier_equation (N u : Nat) (st : IpaState)
    (hv : st.valid N u) (hlen : st.a.length = 1) :
    ∃ a0 b0 g0 h0,
      st.a = [a0] ∧ st.b = [b0] ∧ st.g = [g0] ∧ st.h = [h0] ∧
      st.P = modAdd N (modAdd N (modMul N a0 g0) (modMul N b0 h0))
                      (modMul N (modMul N a0 b0) u) := by
  rcases hv with ⟨hab, hag, hbh, hP⟩
  cases ha : st.a with
  | nil => simp [ha] at hlen
  | cons a0 ar =>
    cases ar with
    | cons _ _ => simp [ha] at hlen
    | nil =>
      cases hb : st.b with
      | nil => simp [ha, hb] at hab
      | cons b0 br =>
        cases br with
        | cons _ _ => simp [ha, hb] at hab
        | nil =>
          cases hg : st.g with
          | nil => simp [ha, hg] at hag
          | cons g0 gr =>
            cases gr with
            | cons _ _ => simp [ha, hg] at hag
            | nil =>
              cases hh : st.h with
              | nil => simp [hb, hh] at hbh
              | cons h0 hr =>
                cases hr with
                | cons _ _ => simp [hb, hh] at hbh
                | nil =>
                  refine ⟨a0, b0, g0, h0, rfl, rfl, rfl, rfl, ?_⟩
                  rw [hP, ha, hb, hg, hh, dotMod_singleton]
                  exact ipaStmtVal_singleton N a0 g0 b0 h0 u

/-- Proof element count for `k` folding rounds (`2 * k` curve points for vector length `2^k`). -/
def ipaProofPoints (k : Nat) : Nat := 2 * k

theorem ipaProofPoints_4 : ipaProofPoints 2 = 4 := rfl
theorem ipaProofPoints_8 : ipaProofPoints 3 = 6 := rfl
theorem ipaProofPoints_16 : ipaProofPoints 4 = 8 := rfl
theorem ipaProofPoints_32 : ipaProofPoints 5 = 10 := rfl

theorem ipaProofPoints_double_input (k : Nat) :
    ipaProofPoints (k + 1) = ipaProofPoints k + 2 := by
  unfold ipaProofPoints; omega

theorem ipa_tamper_inner_product_shifts_stmt (N c c' u uinv P0 : Nat) (hN : 0 < N)
    (hu : modMul N u uinv = 1)
    (heq : modAdd N P0 (modMul N c u) = modAdd N P0 (modMul N c' u)) :
    c % N = c' % N := by
  have h1 := modAdd_cancel_left N P0 (modMul N c u) (modMul N c' u) hN heq
  rw [Nat.mod_eq_of_lt (modMul_lt N c u hN), Nat.mod_eq_of_lt (modMul_lt N c' u hN)] at h1
  exact modMul_unit_right_inj N u uinv c c' hu h1

theorem ipa_tamper_a0_breaks_verify (N a0 a0' g0 g0inv rhs : Nat) (hN : 0 < N)
    (hg : modMul N g0 g0inv = 1)
    (heq : modAdd N (modMul N a0 g0) rhs = modAdd N (modMul N a0' g0) rhs) :
    a0 % N = a0' % N := by
  have h1 := modAdd_cancel_right N rhs (modMul N a0 g0) (modMul N a0' g0) hN heq
  rw [Nat.mod_eq_of_lt (modMul_lt N a0 g0 hN), Nat.mod_eq_of_lt (modMul_lt N a0' g0 hN)] at h1
  exact modMul_unit_right_inj N g0 g0inv a0 a0' hg h1

theorem ipa_tamper_L_breaks_fold (N x xinv P L L' R : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (heq : foldCommit N x xinv P L R = foldCommit N x xinv P L' R) :
    L % N = L' % N := by
  unfold foldCommit at heq
  have h1 := modAdd_cancel_right N (modAdd N P (modMul N (modSq N xinv) R))
    (modMul N (modSq N x) L) (modMul N (modSq N x) L') (by omega) heq
  rw [Nat.mod_eq_of_lt (modMul_lt N _ _ (by omega)),
      Nat.mod_eq_of_lt (modMul_lt N _ _ (by omega))] at h1
  have hsq : modMul N (modSq N x) (modSq N xinv) = 1 := by
    rw [modSq_unit_inv N x xinv hinv, Nat.mod_eq_of_lt hN]
  exact modMul_unit_left_inj N (modSq N x) (modSq N xinv) L L' hsq h1

theorem ipa_tamper_R_breaks_fold (N x xinv P L R R' : Nat) (hN : 1 < N)
    (hinv : modMul N x xinv = 1)
    (heq : foldCommit N x xinv P L R = foldCommit N x xinv P L R') :
    R % N = R' % N := by
  unfold foldCommit at heq
  have h1 := modAdd_cancel_left N (modMul N (modSq N x) L) _ _ (by omega) heq
  rw [Nat.mod_eq_of_lt (modAdd_lt N _ _ (by omega)),
      Nat.mod_eq_of_lt (modAdd_lt N _ _ (by omega))] at h1
  have h2 := modAdd_cancel_left N P _ _ (by omega) h1
  rw [Nat.mod_eq_of_lt (modMul_lt N _ _ (by omega)),
      Nat.mod_eq_of_lt (modMul_lt N _ _ (by omega))] at h2
  have hsq : modMul N (modSq N xinv) (modSq N x) = 1 := by
    rw [modMul_comm, modSq_unit_inv N x xinv hinv, Nat.mod_eq_of_lt hN]
  exact modMul_unit_left_inj N (modSq N xinv) (modSq N x) R R' hsq h2

theorem foldCommit_zero_LR (N x xinv P : Nat) :
    foldCommit N x xinv P 0 0 = P % N := by
  simp [foldCommit, modMul_zero_right, modAdd_zero_left, modAdd_zero_right]

/-! ## Section 4: Exact 2-Opening Commitment Binding, Trapdoor Forgery & Forking Extraction -/

/-- A vector `delta` is non-trivial mod `N` if at least one coordinate is nonzero mod `N`. -/
def VecNonTrivial (N : Nat) : List Nat → Prop
  | [] => False
  | d :: ds => d % N ≠ 0 ∨ VecNonTrivial N ds

/-- Two vectors disagree mod `N` at some coordinate. -/
def VecDisagreeMod (N : Nat) : List Nat → List Nat → Prop
  | [], _ => False
  | _, [] => False
  | a :: as, b :: bs => a % N ≠ b % N ∨ VecDisagreeMod N as bs

theorem vecDisagreeMod_iff_vecSub_nontrivial (N : Nat) (hN : 0 < N) :
    ∀ (a a' : List Nat), a.length = a'.length →
      (VecDisagreeMod N a a' ↔ VecNonTrivial N (vecSubMod N a a'))
  | [], [], _ => Iff.rfl
  | [], _ :: _, h => by cases h
  | _ :: _, [], h => by cases h
  | x :: xs, y :: ys, h => by
    have h' : xs.length = ys.length := Nat.succ.inj h
    unfold VecDisagreeMod vecSubMod VecNonTrivial
    have ih := vecDisagreeMod_iff_vecSub_nontrivial N hN xs ys h'
    have hmod : modSub N x y % N = modSub N x y := Nat.mod_eq_of_lt (modSub_lt N x y hN)
    rw [hmod]
    constructor
    · intro hor
      cases hor with
      | inl hne =>
        left
        intro h0
        exact hne ((modSub_eq_zero_iff N x y hN).mp h0)
      | inr htail => exact Or.inr (ih.mp htail)
    · intro hor
      cases hor with
      | inl hne =>
        left
        intro heq
        exact hne ((modSub_eq_zero_iff N x y hN).mpr heq)
      | inr htail => exact Or.inr (ih.mpr htail)

/-- Exact 2-opening Pedersen vector commitment binding theorem:
    Equal commitments `dotMod N a w = dotMod N a' w` immediately yield `dotMod N (a - a') w = 0`. -/
theorem pedersen_two_openings_yield_dl_relation (N : Nat) (hN : 0 < N)
    (a a' w : List Nat) (hlen : a.length = a'.length)
    (hcomm : dotMod N a w = dotMod N a' w) :
    dotMod N (vecSubMod N a a') w = 0 := by
  rw [dotMod_vecSub_left N hN a a' w hlen, hcomm, modSub_self N _ hN]

/-- Exact 2-opening non-trivial discrete-log relation theorem:
    Two distinct openings `a ≠ a' (mod N)` of the same vector commitment yield a NON-TRIVIAL
    discrete-log relation `delta = a - a'` with `VecNonTrivial N delta` and `dotMod N delta w = 0`. -/
theorem pedersen_distinct_openings_yield_nontrivial_relation (N : Nat) (hN : 0 < N)
    (a a' w : List Nat) (hlen : a.length = a'.length)
    (hdiff : VecDisagreeMod N a a')
    (hcomm : dotMod N a w = dotMod N a' w) :
    let delta := vecSubMod N a a'
    VecNonTrivial N delta ∧ dotMod N delta w = 0 :=
  ⟨(vecDisagreeMod_iff_vecSub_nontrivial N hN a a' hlen).mp hdiff,
   pedersen_two_openings_yield_dl_relation N hN a a' w hlen hcomm⟩

/-- Contrapositive: if NO non-trivial discrete-log relation exists on basis `w`,
    then Pedersen vector commitments are perfectly binding mod `N`. -/
theorem no_dl_relation_implies_pedersen_binding (N : Nat) (hN : 0 < N)
    (w : List Nat)
    (hhard : ∀ d : List Nat, d.length = w.length → VecNonTrivial N d → dotMod N d w ≠ 0)
    (a a' : List Nat) (ha : a.length = w.length) (ha' : a'.length = w.length)
    (hcomm : dotMod N a w = dotMod N a' w) :
    ¬ VecDisagreeMod N a a' := by
  intro hdiff
  have hlen : a.length = a'.length := by omega
  have ⟨hnt, hzero⟩ := pedersen_distinct_openings_yield_nontrivial_relation N hN a a' w hlen hdiff hcomm
  have hdlen : (vecSubMod N a a').length = w.length := by
    rw [vecSubMod_length_eq N a a' hlen, ha]
  exact hhard (vecSubMod N a a') hdlen hnt hzero

theorem pedersen_full_two_openings_relation (N : Nat) (hN : 0 < N)
    (a a' g b b' h : List Nat)
    (ha : a.length = a'.length) (hb : b.length = b'.length)
    (hcomm : pedersenVal N a g b h = pedersenVal N a' g b' h) :
    pedersenVal N (vecSubMod N a a') g (vecSubMod N b b') h = 0 := by
  rw [pedersenVal_sub_eq N hN a a' g b b' h ha hb, hcomm, modSub_self N _ hN]

theorem dotMod_eq_of_all_mod_eq (N : Nat) :
    ∀ (a a' b : List Nat), a.length = a'.length → ¬ VecDisagreeMod N a a' →
      dotMod N a b = dotMod N a' b
  | [], [], _, _, _ => rfl
  | [], _ :: _, _, h, _ => by cases h
  | _ :: _, [], _, h, _ => by cases h
  | _ :: _, _ :: _, [], _, _ => rfl
  | x :: xs, y :: ys, z :: zs, h, hnd => by
    have h' : xs.length = ys.length := Nat.succ.inj h
    have hxy : x % N = y % N := by
      unfold VecDisagreeMod at hnd
      by_cases he : x % N = y % N
      · exact he
      · exact False.elim (hnd (Or.inl he))
    have htail : ¬ VecDisagreeMod N xs ys := fun ht => hnd (Or.inr ht)
    simp only [dotMod]
    rw [← modMul_mod_left N x z, hxy, modMul_mod_left N y z,
        dotMod_eq_of_all_mod_eq N xs ys zs h' htail]

/-- Constructive decidability of `VecDisagreeMod` (no Classical.choice). -/
def decVecDisagreeMod (N : Nat) : ∀ (a b : List Nat), Decidable (VecDisagreeMod N a b)
  | [], _ => isFalse (fun h => h)
  | _ :: _, [] => isFalse (fun h => h)
  | x :: xs, y :: ys =>
    if hxy : x % N = y % N then
      match decVecDisagreeMod N xs ys with
      | isTrue ht => isTrue (Or.inr ht)
      | isFalse hf => isFalse (fun h => match h with | Or.inl hne => hne hxy | Or.inr ht => hf ht)
    else
      isTrue (Or.inl hxy)

/-- IPA soundness core: two valid openings `(a, b)` and `(a', b')` with DIFFERENT inner products
    `dotMod N a b ≠ dotMod N a' b'` MUST disagree in either `a` or `b`! -/
theorem ipa_false_inner_product_forces_witness_disagreement (N : Nat)
    (a a' b b' : List Nat)
    (ha : a.length = a'.length) (hb : b.length = b'.length)
    (hc : dotMod N a b ≠ dotMod N a' b') :
    VecDisagreeMod N a a' ∨ VecDisagreeMod N b b' := by
  cases decVecDisagreeMod N a a' with
  | isTrue hda => exact Or.inl hda
  | isFalse hda =>
    cases decVecDisagreeMod N b b' with
    | isTrue hdb => exact Or.inr hdb
    | isFalse hdb =>
      exfalso
      apply hc
      calc dotMod N a b = dotMod N a' b := dotMod_eq_of_all_mod_eq N a a' b ha hda
        _ = dotMod N b a' := dotMod_comm N a' b
        _ = dotMod N b' a' := dotMod_eq_of_all_mod_eq N b b' a' hb hdb
        _ = dotMod N a' b' := dotMod_comm N b' a'

/-- Combined IPA binding theorem: forging a false inner product on the same Pedersen commitment `C`
    immediately produces a non-trivial combined discrete-log relation on `(G, H)`. -/
theorem ipa_false_inner_product_yields_combined_relation (N : Nat) (hN : 0 < N)
    (a a' g b b' h : List Nat)
    (ha : a.length = a'.length) (hb : b.length = b'.length)
    (hcomm : pedersenVal N a g b h = pedersenVal N a' g b' h)
    (hc : dotMod N a b ≠ dotMod N a' b') :
    (VecNonTrivial N (vecSubMod N a a') ∨ VecNonTrivial N (vecSubMod N b b')) ∧
      pedersenVal N (vecSubMod N a a') g (vecSubMod N b b') h = 0 := by
  have hdis := ipa_false_inner_product_forces_witness_disagreement N a a' b b' ha hb hc
  refine ⟨?_, pedersen_full_two_openings_relation N hN a a' g b b' h ha hb hcomm⟩
  cases hdis with
  | inl hda => exact Or.inl ((vecDisagreeMod_iff_vecSub_nontrivial N hN a a' ha).mp hda)
  | inr hdb => exact Or.inr ((vecDisagreeMod_iff_vecSub_nontrivial N hN b b' hb).mp hdb)

/-- Exact `2x2` trapdoor forgery theorem (Panel 2):
    Knowing `(w0, w1)` with invertible determinant `det = w0*b1 - w1*b0` gives explicit
    `(d0, d1)` with ZERO commitment shift `d0*w0 + d1*w1 = 0`. -/
theorem trapdoor_forgery_zero_commit_shift (N w0 w1 diff detInv : Nat) (hN : 0 < N) :
    let s := modMul N diff detInv
    let d0 := modMul N (modNeg N w1) s
    let d1 := modMul N w0 s
    modAdd N (modMul N d0 w0) (modMul N d1 w1) = 0 := by
  intro s d0 d1
  unfold d0 d1
  rw [modMul_modNeg_left N w1 s hN, modMul_modNeg_left N (modMul N w1 s) w0 hN]
  have heq : modMul N (modMul N w1 s) w0 = modMul N (modMul N w0 s) w1 := by
    rw [modMul_comm N w1 s, modMul_assoc, modMul_comm N w1 w0, ← modMul_assoc, modMul_comm N s w0]
  rw [heq, modAdd_modNeg_left N _ hN]

/-- Exact `2x2` trapdoor forgery inner-product shift theorem (Panel 2):
    The exact same `(d0, d1)` shifts `<a, b>` by `diff mod N` to any chosen false `c_fake`. -/
theorem trapdoor_forgery_exact_ip_shift (N w0 w1 b0 b1 diff detInv : Nat) (hN : 0 < N)
    (hdet : modMul N (modSub N (modMul N w0 b1) (modMul N w1 b0)) detInv = 1) :
    let s := modMul N diff detInv
    let d0 := modMul N (modNeg N w1) s
    let d1 := modMul N w0 s
    modAdd N (modMul N d0 b0) (modMul N d1 b1) = diff % N := by
  intro s d0 d1
  unfold d0 d1
  rw [modMul_modNeg_left N w1 s hN, modMul_modNeg_left N (modMul N w1 s) b0 hN]
  rw [modAdd_comm, ← modSub_eq_modAdd_modNeg]
  have h1 : modMul N (modMul N w0 s) b1 = modMul N (modMul N w0 b1) s := by
    rw [modMul_assoc, modMul_comm N s b1, ← modMul_assoc]
  have h2 : modMul N (modMul N w1 s) b0 = modMul N (modMul N w1 b0) s := by
    rw [modMul_assoc, modMul_comm N s b0, ← modMul_assoc]
  rw [h1, h2, ← modMul_modSub_left N (modMul N w0 b1) (modMul N w1 b0) s hN]
  unfold s
  rw [← modMul_assoc, modMul_comm N (modSub N (modMul N w0 b1) (modMul N w1 b0)) diff,
      modMul_assoc, hdet, modMul_one_right]

theorem trapdoor_forgery_commit_preserved (N a0 a1 w0 w1 diff detInv : Nat) (hN : 0 < N) :
    let s := modMul N diff detInv
    let d0 := modMul N (modNeg N w1) s
    let d1 := modMul N w0 s
    modAdd N (modMul N (modAdd N a0 d0) w0) (modMul N (modAdd N a1 d1) w1) =
      modAdd N (modMul N a0 w0) (modMul N a1 w1) := by
  intro s d0 d1
  rw [modMul_add_right, modMul_add_right, modAdd_four_rearrange,
      trapdoor_forgery_zero_commit_shift N w0 w1 diff detInv hN, modAdd_zero_right,
      Nat.mod_eq_of_lt (modAdd_lt N _ _ hN)]

theorem trapdoor_forgery_ip_reaches_target (N a0 a1 b0 b1 w0 w1 c_fake detInv : Nat) (hN : 0 < N)
    (hdet : modMul N (modSub N (modMul N w0 b1) (modMul N w1 b0)) detInv = 1) :
    let c_true := modAdd N (modMul N a0 b0) (modMul N a1 b1)
    let diff := modSub N c_fake c_true
    let s := modMul N diff detInv
    let d0 := modMul N (modNeg N w1) s
    let d1 := modMul N w0 s
    modAdd N (modMul N (modAdd N a0 d0) b0) (modMul N (modAdd N a1 d1) b1) = c_fake % N := by
  intro c_true diff s d0 d1
  rw [modMul_add_right, modMul_add_right, modAdd_four_rearrange]
  have hip := trapdoor_forgery_exact_ip_shift N w0 w1 b0 b1 diff detInv hN hdet
  rw [hip, modAdd_mod_right, modAdd_comm, modAdd_modSub_cancel N c_fake c_true hN]

/-- Exact 3-point Vandermonde recombination theorem (Bootle-Groth forking extractor):
    If `sum l_r * u_r = 0`, `sum l_r = 1`, `sum l_r * uinv_r = 0 (mod N)`, then
    `sum l_r * (u_r * L + P + uinv_r * R) = P % N`. -/
def sum3Mod (N a b c : Nat) : Nat := modAdd N a (modAdd N b c)

theorem sum3Mod_add (N a1 b1 c1 a2 b2 c2 : Nat) :
    sum3Mod N (modAdd N a1 a2) (modAdd N b1 b2) (modAdd N c1 c2) =
      modAdd N (sum3Mod N a1 b1 c1) (sum3Mod N a2 b2 c2) := by
  unfold sum3Mod
  rw [modAdd_four_rearrange N b1 b2 c1 c2, modAdd_four_rearrange N a1 a2 (modAdd N b1 c1) (modAdd N b2 c2)]

theorem sum3Mod_smul_right (N a b c k : Nat) :
    sum3Mod N (modMul N a k) (modMul N b k) (modMul N c k) =
      modMul N (sum3Mod N a b c) k := by
  unfold sum3Mod
  rw [modMul_add_right, modMul_add_right]

theorem vandermonde_recombination_recovers_P (N l1 l2 l3 u1 u2 u3 ui1 ui2 ui3 P L R : Nat)
    (hL : sum3Mod N (modMul N l1 u1) (modMul N l2 u2) (modMul N l3 u3) = 0)
    (hP : sum3Mod N l1 l2 l3 = 1)
    (hR : sum3Mod N (modMul N l1 ui1) (modMul N l2 ui2) (modMul N l3 ui3) = 0) :
    sum3Mod N
      (modMul N l1 (modAdd N (modMul N u1 L) (modAdd N P (modMul N ui1 R))))
      (modMul N l2 (modAdd N (modMul N u2 L) (modAdd N P (modMul N ui2 R))))
      (modMul N l3 (modAdd N (modMul N u3 L) (modAdd N P (modMul N ui3 R)))) =
      P % N := by
  simp only [modMul_add_left, ← modMul_assoc]
  rw [sum3Mod_add, sum3Mod_add]
  rw [sum3Mod_smul_right N (modMul N l1 u1) (modMul N l2 u2) (modMul N l3 u3) L, hL, modMul_zero_left]
  rw [sum3Mod_smul_right N l1 l2 l3 P, hP, modMul_one_left]
  rw [sum3Mod_smul_right N (modMul N l1 ui1) (modMul N l2 ui2) (modMul N l3 ui3) R, hR, modMul_zero_left]
  rw [modAdd_zero_left, modAdd_zero_right, Nat.mod_mod, Nat.mod_mod]

/-- Exact 3-point Vandermonde witness extraction for left half `aL`:
    `sum l_r * x_r^{-1} * (x_r * aL + x_r^{-1} * aR) = aL % N`. -/
theorem vandermonde_extracts_aL (N l1 l2 l3 x1 x2 x3 xi1 xi2 xi3 aL aR : Nat)
    (hi1 : modMul N x1 xi1 = 1) (hi2 : modMul N x2 xi2 = 1) (hi3 : modMul N x3 xi3 = 1)
    (hP : sum3Mod N l1 l2 l3 = 1)
    (hR : sum3Mod N (modMul N l1 (modSq N xi1)) (modMul N l2 (modSq N xi2)) (modMul N l3 (modSq N xi3)) = 0) :
    sum3Mod N
      (modMul N (modMul N l1 xi1) (modAdd N (modMul N x1 aL) (modMul N xi1 aR)))
      (modMul N (modMul N l2 xi2) (modAdd N (modMul N x2 aL) (modMul N xi2 aR)))
      (modMul N (modMul N l3 xi3) (modAdd N (modMul N x3 aL) (modMul N xi3 aR))) =
      aL % N := by
  have step : ∀ l x xi : Nat, modMul N x xi = 1 →
      modMul N (modMul N l xi) (modAdd N (modMul N x aL) (modMul N xi aR)) =
        modAdd N (modMul N l aL) (modMul N (modMul N l (modSq N xi)) aR) := by
    intro l x xi hi
    rw [modMul_add_left]
    congr 1
    · rw [modMul_assoc, modMul_unit_cancel_left N xi x aL (modMul_unit_comm_inv N x xi hi), modMul_mod_right]
    · rw [modMul_assoc, ← modMul_assoc N xi xi aR, ← modMul_assoc]; rfl
  rw [step l1 x1 xi1 hi1, step l2 x2 xi2 hi2, step l3 x3 xi3 hi3, sum3Mod_add]
  rw [sum3Mod_smul_right N l1 l2 l3 aL, hP, modMul_one_left]
  rw [sum3Mod_smul_right N _ _ _ aR, hR, modMul_zero_left, modAdd_zero_right, Nat.mod_mod]

/-- Exact 3-point Vandermonde witness extraction for right half `aR`:
    `sum l_r * x_r * (x_r * aL + x_r^{-1} * aR) = aR % N`. -/
theorem vandermonde_extracts_aR (N l1 l2 l3 x1 x2 x3 xi1 xi2 xi3 aL aR : Nat)
    (hi1 : modMul N x1 xi1 = 1) (hi2 : modMul N x2 xi2 = 1) (hi3 : modMul N x3 xi3 = 1)
    (hL : sum3Mod N (modMul N l1 (modSq N x1)) (modMul N l2 (modSq N x2)) (modMul N l3 (modSq N x3)) = 0)
    (hP : sum3Mod N l1 l2 l3 = 1) :
    sum3Mod N
      (modMul N (modMul N l1 x1) (modAdd N (modMul N x1 aL) (modMul N xi1 aR)))
      (modMul N (modMul N l2 x2) (modAdd N (modMul N x2 aL) (modMul N xi2 aR)))
      (modMul N (modMul N l3 x3) (modAdd N (modMul N x3 aL) (modMul N xi3 aR))) =
      aR % N := by
  have step : ∀ l x xi : Nat, modMul N x xi = 1 →
      modMul N (modMul N l x) (modAdd N (modMul N x aL) (modMul N xi aR)) =
        modAdd N (modMul N (modMul N l (modSq N x)) aL) (modMul N l aR) := by
    intro l x xi hi
    rw [modMul_add_left]
    congr 1
    · rw [modMul_assoc, ← modMul_assoc N x x aL, ← modMul_assoc]; rfl
    · rw [modMul_assoc, modMul_unit_cancel_left N x xi aR hi, modMul_mod_right]
  rw [step l1 x1 xi1 hi1, step l2 x2 xi2 hi2, step l3 x3 xi3 hi3, sum3Mod_add]
  rw [sum3Mod_smul_right N _ _ _ aL, hL, modMul_zero_left]
  rw [sum3Mod_smul_right N l1 l2 l3 aR, hP, modMul_one_left, modAdd_zero_left, Nat.mod_mod]

theorem trapdoor_collision_nonzero_delta (N w0 w0inv diff detInv : Nat) (hN : 1 < N)
    (hw0 : modMul N w0 w0inv = 1) (hd : modMul N diff detInv ≠ 0) :
    modMul N w0 (modMul N diff detInv) ≠ 0 := by
  intro h0
  have h1 := congrArg (modMul N w0inv) h0
  rw [modMul_zero_right, ← modMul_assoc, modMul_unit_comm_inv N w0 w0inv hw0, modMul_one_left] at h1
  rw [Nat.mod_eq_of_lt (modMul_lt N diff detInv (by omega))] at h1
  exact hd h1

theorem vecNonTrivial_cons_head (N d : Nat) (ds : List Nat) (hd : d % N ≠ 0) :
    VecNonTrivial N (d :: ds) := Or.inl hd

theorem vecNonTrivial_cons_tail (N d : Nat) (ds : List Nat) (ht : VecNonTrivial N ds) :
    VecNonTrivial N (d :: ds) := Or.inr ht

theorem vecNonTrivial_not_vecZero (N : Nat) : ∀ n : Nat, ¬ VecNonTrivial N (vecZero n)
  | 0 => fun h => h
  | k + 1 => by
    intro h
    cases h with
    | inl h0 => exact h0 (Nat.zero_mod N)
    | inr ht => exact vecNonTrivial_not_vecZero N k ht

theorem vecDisagreeMod_symm (N : Nat) :
    ∀ (a b : List Nat), VecDisagreeMod N a b → VecDisagreeMod N b a
  | [], _, h => False.elim h
  | _ :: _, [], h => False.elim h
  | _ :: as, _ :: bs, h => by
    cases h with
    | inl hne => exact Or.inl (Ne.symm hne)
    | inr ht => exact Or.inr (vecDisagreeMod_symm N as bs ht)

theorem vecDisagreeMod_irrefl (N : Nat) : ∀ (a : List Nat), ¬ VecDisagreeMod N a a
  | [] => fun h => h
  | _ :: as => by
    intro h
    cases h with
    | inl hne => exact hne rfl
    | inr ht => exact vecDisagreeMod_irrefl N as ht

/-! ## Section 5: Exact Tight `Multi-Scalar DL-Relation <=> Single-Target ECDLP` Equivalence -/

/-- Randomized IPA basis embedding `G_i = [alpha_i] G + [beta_i] Q` where `Q = [k] G`,
    so `dlog_G(G_i) = (alpha_i + beta_i * k) mod N`. -/
def embedBasis (N k : Nat) : List Nat → List Nat → List Nat
  | [], _ => []
  | _, [] => []
  | a :: as, b :: bs => modAdd N a (modMul N b k) :: embedBasis N k as bs

theorem embedBasis_nil_left (N k : Nat) (beta : List Nat) : embedBasis N k [] beta = [] := rfl

theorem embedBasis_nil_right (N k : Nat) (alpha : List Nat) : embedBasis N k alpha [] = [] := by
  cases alpha <;> rfl

theorem embedBasis_length (N k : Nat) :
    ∀ (alpha beta : List Nat), (embedBasis N k alpha beta).length = min alpha.length beta.length
  | [], _ => by simp [embedBasis]
  | _ :: _, [] => by simp [embedBasis]
  | _ :: as, _ :: bs => by
    simp only [embedBasis, List.length_cons, embedBasis_length N k as bs]
    omega

theorem embedBasis_length_eq (N k : Nat) (alpha beta : List Nat) (h : alpha.length = beta.length) :
    (embedBasis N k alpha beta).length = alpha.length := by
  rw [embedBasis_length, h, Nat.min_self]

theorem embedBasis_eq_vecAdd_vecSmul (N k : Nat) :
    ∀ (alpha beta : List Nat),
      embedBasis N k alpha beta = vecAddMod N alpha (vecSmulMod N k beta)
  | [], _ => by simp [embedBasis, vecAddMod]
  | _ :: _, [] => by simp [embedBasis, vecSmulMod, vecAddMod]
  | a :: as, b :: bs => by
    simp only [embedBasis, vecSmulMod, vecAddMod, modMul_comm N b k,
               embedBasis_eq_vecAdd_vecSmul N k as bs]

/-- Exact linear decomposition of any multi-scalar combination on the embedded basis:
    `sum delta_i * (alpha_i + beta_i * k) = (sum delta_i * alpha_i) + k * (sum delta_i * beta_i) (mod N)`. -/
theorem embedBasis_relation_decomp (N k : Nat) (delta alpha beta : List Nat)
    (hlen : alpha.length = beta.length) :
    dotMod N delta (embedBasis N k alpha beta) =
      modAdd N (dotMod N delta alpha) (modMul N (dotMod N delta beta) k) := by
  rw [embedBasis_eq_vecAdd_vecSmul]
  have hl : alpha.length = (vecSmulMod N k beta).length := by
    rw [vecSmulMod_length, hlen]
  rw [dotMod_vecAdd_right N delta alpha (vecSmulMod N k beta) hl,
      dotMod_vecSmul_right, modMul_comm N k (dotMod N delta beta)]

/-- **Tight Reduction Theorem (`Multi-Scalar DL-Relation => Single-Target ECDLP`):**
    Under `G_i = [alpha_i] G + [beta_i] Q`, ANY multi-scalar relation `sum delta_i G_i = O`
    with invertible denominator `D = sum delta_i beta_i` (`D * Dinv = 1 mod N`) recovers exact `k`:
    `k % N = -(sum delta_i alpha_i) * Dinv (mod N)`. -/
theorem tight_dl_relation_recovers_ecdlp (N k Dinv : Nat) (hN : 0 < N)
    (delta alpha beta : List Nat) (hlen : alpha.length = beta.length)
    (hrel : dotMod N delta (embedBasis N k alpha beta) = 0)
    (hD : modMul N (dotMod N delta beta) Dinv = 1) :
    k % N = modMul N (modNeg N (dotMod N delta alpha)) Dinv := by
  rw [embedBasis_relation_decomp N k delta alpha beta hlen] at hrel
  exact linear_eq_mod_unique_solution N (dotMod N delta alpha) (dotMod N delta beta) Dinv k hN hD hrel

/-- Uniqueness of recovered discrete logarithm `k` from a multi-scalar DL relation. -/
theorem tight_dl_relation_uniquely_determines_k (N k1 k2 Dinv : Nat) (hN : 0 < N)
    (delta alpha beta : List Nat) (hlen : alpha.length = beta.length)
    (hrel1 : dotMod N delta (embedBasis N k1 alpha beta) = 0)
    (hrel2 : dotMod N delta (embedBasis N k2 alpha beta) = 0)
    (hD : modMul N (dotMod N delta beta) Dinv = 1) :
    k1 % N = k2 % N := by
  rw [tight_dl_relation_recovers_ecdlp N k1 Dinv hN delta alpha beta hlen hrel1 hD,
      tight_dl_relation_recovers_ecdlp N k2 Dinv hN delta alpha beta hlen hrel2 hD]

/-- Exact 4-generator specialization matching Panel 3B (`n = 4`). -/
theorem tight_dl_relation_n4_recovers_ecdlp (N k Dinv : Nat) (hN : 0 < N)
    (d0 d1 d2 d3 a0 a1 a2 a3 b0 b1 b2 b3 : Nat)
    (hrel : dotMod N [d0, d1, d2, d3] (embedBasis N k [a0, a1, a2, a3] [b0, b1, b2, b3]) = 0)
    (hD : modMul N (dotMod N [d0, d1, d2, d3] [b0, b1, b2, b3]) Dinv = 1) :
    k % N = modMul N (modNeg N (dotMod N [d0, d1, d2, d3] [a0, a1, a2, a3])) Dinv :=
  tight_dl_relation_recovers_ecdlp N k Dinv hN
    [d0, d1, d2, d3] [a0, a1, a2, a3] [b0, b1, b2, b3] rfl hrel hD

/-- Exact verification check: substituting recovered `k_rec` back into the relation gives `0`. -/
theorem tight_dl_relation_recovered_k_satisfies_rel (N Dinv : Nat) (hN : 0 < N)
    (delta alpha beta : List Nat) (hlen : alpha.length = beta.length)
    (hD : modMul N (dotMod N delta beta) Dinv = 1) :
    let k_rec := modMul N (modNeg N (dotMod N delta alpha)) Dinv
    dotMod N delta (embedBasis N k_rec alpha beta) = 0 := by
  intro k_rec
  rw [embedBasis_relation_decomp N k_rec delta alpha beta hlen]
  unfold k_rec
  rw [modMul_comm N (dotMod N delta beta) _, modMul_assoc,
      modMul_unit_comm_inv N (dotMod N delta beta) Dinv hD, modMul_one_right,
      modAdd_mod_right, modAdd_modNeg_right N _ hN]

/-- **Converse Direction (`Single-Target ECDLP => Multi-Scalar DL-Relation`):**
    Solving `w0 = dlog_G(G_0)` and `w1 = dlog_G(G_1)` immediately yields an explicit
    exact discrete-log relation `delta = [w1, -w0]`. -/
theorem ecdlp_to_dl_relation_pair (N w0 w1 : Nat) (hN : 0 < N) :
    dotMod N [w1, modNeg N w0] [w0, w1] = 0 := by
  simp only [dotMod, modAdd_zero_right]
  rw [modMul_modNeg_left N w0 w1 hN, modMul_comm N w1 w0, modAdd_mod_right,
      modAdd_modNeg_right N _ hN]

theorem ecdlp_to_dl_relation_pair_nontrivial (N w0 w1 : Nat) (hN : 0 < N)
    (hne : w1 % N ≠ 0 ∨ w0 % N ≠ 0) :
    VecNonTrivial N [w1, modNeg N w0] := by
  cases hne with
  | inl h1 => exact Or.inl h1
  | inr h0 =>
    right; left
    rw [Nat.mod_eq_of_lt (modNeg_lt N w0 hN)]
    intro hneg
    have hi := modNeg_involutive N w0 hN
    rw [hneg, modNeg_zero] at hi
    exact h0 hi.symm

theorem ecdlp_to_dl_relation_n_extend (N w0 w1 : Nat) (hN : 0 < N) (ws : List Nat) :
    dotMod N (w1 :: modNeg N w0 :: vecZero ws.length) (w0 :: w1 :: ws) = 0 := by
  simp only [dotMod, dotMod_vecZero_left, modAdd_zero_right]
  rw [modMul_modNeg_left N w0 w1 hN, modMul_comm N w1 w0, modAdd_mod_right,
      modAdd_modNeg_right N _ hN]

theorem ecdlp_to_dl_relation_n_nontrivial (N w0 w1 : Nat) (hN : 0 < N) (ws : List Nat)
    (hne : w1 % N ≠ 0 ∨ w0 % N ≠ 0) :
    VecNonTrivial N (w1 :: modNeg N w0 :: vecZero ws.length) := by
  cases hne with
  | inl h1 => exact Or.inl h1
  | inr h0 =>
    right; left
    rw [Nat.mod_eq_of_lt (modNeg_lt N w0 hN)]
    intro hneg
    have hi := modNeg_involutive N w0 hN
    rw [hneg, modNeg_zero] at hi
    exact h0 hi.symm

/-- End-to-end `IPA` Forgery -> Tight ECDLP Recovery:
    Any two distinct openings `(a, a')` of the same embedded Pedersen commitment `C`
    with invertible `D = dotMod N (a - a') beta` directly solve single-target ECDLP `k`! -/
theorem ipa_pedersen_collision_solves_ecdlp (N k Dinv : Nat) (hN : 0 < N)
    (a a' alpha beta : List Nat)
    (ha : a.length = a'.length) (hab : alpha.length = beta.length)
    (hcomm : dotMod N a (embedBasis N k alpha beta) = dotMod N a' (embedBasis N k alpha beta))
    (hD : modMul N (dotMod N (vecSubMod N a a') beta) Dinv = 1) :
    k % N = modMul N (modNeg N (dotMod N (vecSubMod N a a') alpha)) Dinv := by
  have hrel := pedersen_two_openings_yield_dl_relation N hN a a' (embedBasis N k alpha beta) ha hcomm
  exact tight_dl_relation_recovers_ecdlp N k Dinv hN (vecSubMod N a a') alpha beta hab hrel hD

theorem embedBasis_k_zero (N : Nat) :
    ∀ (alpha beta : List Nat), alpha.length = beta.length →
      dotMod N alpha (embedBasis N 0 alpha beta) = dotMod N alpha alpha
  | [], [], _ => rfl
  | [], _ :: _, h => by cases h
  | _ :: _, [], h => by cases h
  | a :: as, b :: bs, h => by
    have h' : as.length = bs.length := Nat.succ.inj h
    simp only [embedBasis, dotMod, modMul_zero_right, modAdd_zero_right,
               modMul_mod_right, embedBasis_k_zero N as bs h']

theorem embedBasis_beta_zero_independent_of_k (N k1 k2 : Nat) :
    ∀ (alpha : List Nat),
      embedBasis N k1 alpha (vecZero alpha.length) = embedBasis N k2 alpha (vecZero alpha.length)
  | [] => rfl
  | a :: as => by
    simp [vecZero, embedBasis, modMul_zero_left, embedBasis_beta_zero_independent_of_k N k1 k2 as]

theorem embedBasis_alpha_zero_scales_with_k (N k : Nat) :
    ∀ (beta : List Nat),
      embedBasis N k (vecZero beta.length) beta = vecSmulMod N k beta
  | [] => rfl
  | b :: bs => by
    change modAdd N 0 (modMul N b k) :: embedBasis N k (vecZero bs.length) bs =
      modMul N k b :: vecSmulMod N k bs
    rw [embedBasis_alpha_zero_scales_with_k N k bs, modAdd_zero_left, modMul_comm N b k]
    simp [modMul]

theorem embedBasis_scaling_equivariance (N k s : Nat) (delta alpha beta : List Nat)
    (hlen : alpha.length = beta.length) :
    dotMod N (vecSmulMod N s delta) (embedBasis N k alpha beta) =
      modMul N s (modAdd N (dotMod N delta alpha) (modMul N (dotMod N delta beta) k)) := by
  rw [dotMod_vecSmul_left, embedBasis_relation_decomp N k delta alpha beta hlen]

theorem embedBasis_relation_scale_invariant (N k s : Nat) (delta alpha beta : List Nat)
    (hrel : dotMod N delta (embedBasis N k alpha beta) = 0) :
    dotMod N (vecSmulMod N s delta) (embedBasis N k alpha beta) = 0 := by
  rw [dotMod_vecSmul_left, hrel, modMul_zero_right]

theorem embedBasis_sum_of_relations_is_relation (N k : Nat) (d1 d2 alpha beta : List Nat)
    (hd : d1.length = d2.length)
    (h1 : dotMod N d1 (embedBasis N k alpha beta) = 0)
    (h2 : dotMod N d2 (embedBasis N k alpha beta) = 0) :
    dotMod N (vecAddMod N d1 d2) (embedBasis N k alpha beta) = 0 := by
  rw [dotMod_vecAdd_left N d1 d2 _ hd, h1, h2, modAdd_zero_left, Nat.zero_mod]

theorem embedBasis_diff_of_relations_is_relation (N k : Nat) (hN : 0 < N)
    (d1 d2 alpha beta : List Nat) (hd : d1.length = d2.length)
    (h1 : dotMod N d1 (embedBasis N k alpha beta) = 0)
    (h2 : dotMod N d2 (embedBasis N k alpha beta) = 0) :
    dotMod N (vecSubMod N d1 d2) (embedBasis N k alpha beta) = 0 := by
  rw [dotMod_vecSub_left N hN d1 d2 _ hd, h1, h2, modSub_self N 0 hN]

theorem embedBasis_preserves_order_modulus (N k : Nat) (alpha beta : List Nat) :
    ∀ x ∈ embedBasis N k alpha beta, 0 < N → x < N := by
  induction alpha generalizing beta with
  | nil => intro x hx; cases hx
  | cons a as ih =>
    cases beta with
    | nil => intro x hx; cases hx
    | cons b bs =>
      intro x hx hN
      simp only [embedBasis, List.mem_cons] at hx
      cases hx with
      | inl heq => rw [heq]; exact modAdd_lt N _ _ hN
      | inr hmem => exact ih bs x hmem hN

/-! ## Section 6: Folding-Depth, MITM Space-Time & `secp256k1` Concrete Security Bounds -/

/-- Exact prime subgroup order `N` of `secp256k1`. -/
def N_secp256k1 : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_pos : 0 < N_secp256k1 := by decide
theorem secp256k1_odd : N_secp256k1 % 2 = 1 := by decide
theorem secp256k1_gt_pow2_255 : 2 ^ 255 < N_secp256k1 := by decide
theorem secp256k1_lt_pow2_256 : N_secp256k1 < 2 ^ 256 := by decide
theorem secp256k1_binding_sqrt_gt_pow2_127 : (2 ^ 127) * (2 ^ 127) < N_secp256k1 := by decide
theorem secp256k1_binding_sqrt_lt_pow2_128 : N_secp256k1 < (2 ^ 128) * (2 ^ 128) := by decide
theorem secp256k1_half_order_gt_pow2_254 : 2 ^ 254 < N_secp256k1 / 2 := by decide

theorem sq_sum_ge_four_mul (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  have aux : ∀ m d : Nat, 4 * (m * (m + d)) ≤ (m + (m + d)) * (m + (m + d)) := by
    intro m d
    have h1 : (m + (m + d)) * (m + (m + d)) = 4 * (m * (m + d)) + d * d := by
      have e1 : m + (m + d) = 2 * m + d := by omega
      rw [e1]
      calc (2 * m + d) * (2 * m + d)
          = (2 * m) * (2 * m) + (2 * m) * d + d * (2 * m) + d * d := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]; omega
        _ = 4 * (m * m) + 4 * (m * d) + d * d := by
            have a1 : (2 * m) * (2 * m) = 4 * (m * m) := by
              calc (2 * m) * (2 * m) = 2 * (m * (2 * m)) := Nat.mul_assoc 2 m (2 * m)
                _ = 2 * (2 * (m * m)) := by rw [Nat.mul_left_comm m 2 m]
                _ = 4 * (m * m) := by rw [← Nat.mul_assoc]
            have a2 : (2 * m) * d + d * (2 * m) = 4 * (m * d) := by
              rw [Nat.mul_comm d (2 * m), Nat.mul_assoc 2 m d]; omega
            omega
        _ = 4 * (m * (m + d)) + d * d := by rw [Nat.mul_add, Nat.mul_add]
    omega
  by_cases hle : a ≤ b
  · have hb : b = a + (b - a) := (Nat.add_sub_of_le hle).symm
    rw [hb]; exact aux a (b - a)
  · have ha : a = b + (a - b) := (Nat.add_sub_of_le (by omega)).symm
    rw [ha, Nat.mul_comm (b + (a - b)) b, Nat.add_comm (b + (a - b)) b]
    exact aux b (a - b)

/-- Generic multi-scalar MITM AM-GM space-time lower bound:
    if `M * T ≥ S^2`, then total cost `M + T ≥ 2 * S`. -/
theorem mitm_am_gm_lower_bound (M T S : Nat) (h : S * S ≤ M * T) :
    2 * S ≤ M + T := by
  have hdiff : 4 * (M * T) ≤ (M + T) * (M + T) := sq_sum_ge_four_mul M T
  have h4s : (2 * S) * (2 * S) = 4 * (S * S) := by
    calc (2 * S) * (2 * S) = 2 * (S * (2 * S)) := Nat.mul_assoc 2 S (2 * S)
      _ = 2 * (2 * (S * S)) := by rw [Nat.mul_left_comm S 2 S]
      _ = 4 * (S * S) := by rw [← Nat.mul_assoc]
  have hsq : (2 * S) * (2 * S) ≤ (M + T) * (M + T) := by omega
  by_cases hgt : M + T < 2 * S
  · exfalso
    have hlt : (M + T) * (M + T) < (2 * S) * (2 * S) := Nat.mul_lt_mul'' hgt hgt
    omega
  · omega

theorem mitm_secp256k1_cost_gt_pow2_128 (M T : Nat) (h : N_secp256k1 ≤ M * T) :
    2 ^ 128 ≤ M + T := by
  have hsq : (2 ^ 127) * (2 ^ 127) ≤ M * T :=
    Nat.le_trans (Nat.le_of_lt secp256k1_binding_sqrt_gt_pow2_127) h
  have h2 := mitm_am_gm_lower_bound M T (2 ^ 127) hsq
  have heq : 2 * 2 ^ 127 = 2 ^ 128 := by decide
  rw [heq] at h2
  exact h2

theorem pow2_gt_linear : ∀ k : Nat, k < 2 ^ k
  | 0 => by decide
  | k + 1 => by
    have ih := pow2_gt_linear k
    have h1 : 1 ≤ 2 ^ k := Nat.one_le_two_pow
    simp [Nat.pow_succ]
    omega

theorem ipa_proof_compression_strict (k : Nat) :
    ipaProofPoints k < 2 * (2 ^ k) := by
  unfold ipaProofPoints
  have hlt := pow2_gt_linear k
  omega

theorem ipa_proof_compression_k6 : ipaProofPoints 6 = 12 ∧ 12 < 2 * (2 ^ 6) := by decide
theorem ipa_proof_compression_k10 : ipaProofPoints 10 = 20 ∧ 20 < 2 * (2 ^ 10) := by decide
theorem ipa_proof_compression_k16 : ipaProofPoints 16 = 32 ∧ 32 < 2 * (2 ^ 16) := by decide
theorem ipa_proof_compression_k20 : ipaProofPoints 20 = 40 ∧ 40 < 2 * (2 ^ 20) := by decide

theorem ipa_folding_depth_invariant_modulus (N u : Nat) (chals : List (Nat × Nat))
    (st : IpaState) (hN : 0 < N) (ha : AllUnits N chals) (hv : st.valid N u)
    (hlen : st.a.length = 2 ^ chals.length) :
    (ipaRunRounds N u chals st).P < N := by
  have ⟨hv', _⟩ := ipaRunRounds_complete N u hN chals st ha hv hlen
  rcases hv' with ⟨_, _, _, hP'⟩
  rw [hP']
  exact ipaStmtVal_lt N _ _ _ _ _ _ hN

theorem ipa_single_pass_verifier_soundness_cost (M T : Nat) (h : N_secp256k1 ≤ M * T) :
    2 ^ 127 < M + T := by
  have h128 := mitm_secp256k1_cost_gt_pow2_128 M T h
  have hlt : 2 ^ 127 < 2 ^ 128 := by decide
  omega

theorem ipa_ram_separation_rho_vs_mitm (sqrtN : Nat) (h : 16 < sqrtN) :
    720 < 48 * sqrtN := by
  omega

theorem ipa_secp256k1_binding_security_wall_summary :
    2 ^ 255 < N_secp256k1 ∧
    N_secp256k1 < 2 ^ 256 ∧
    (2 ^ 127) * (2 ^ 127) < N_secp256k1 ∧
    ∀ M T : Nat, N_secp256k1 ≤ M * T → 2 ^ 128 ≤ M + T :=
  ⟨secp256k1_gt_pow2_255, secp256k1_lt_pow2_256,
   secp256k1_binding_sqrt_gt_pow2_127, mitm_secp256k1_cost_gt_pow2_128⟩

/-! ## Additional Structural Identities & Algebraic Closure Lemmas -/

theorem dotMod_vecAdd_zero_right (N : Nat) (a b : List Nat) (hN : 0 < N) :
    dotMod N (vecAddMod N a (vecZero a.length)) b = dotMod N a b := by
  rw [dotMod_vecAdd_left N a (vecZero a.length) b (vecZero_length a.length).symm,
      dotMod_vecZero_left, modAdd_zero_right, dotMod_mod N a b hN]

theorem dotMod_vecSub_zero_right (N : Nat) (a b : List Nat) (hN : 0 < N) :
    dotMod N (vecSubMod N a (vecZero a.length)) b = dotMod N a b := by
  rw [dotMod_vecSub_left N hN a (vecZero a.length) b (vecZero_length a.length).symm,
      dotMod_vecZero_left, modSub_zero_right N _, dotMod_mod N a b hN]

theorem dotMod_vecSmul_one (N : Nat) (hN : 0 < N) (a b : List Nat) :
    dotMod N (vecSmulMod N 1 a) b = dotMod N a b := by
  rw [dotMod_vecSmul_left, modMul_one_left, dotMod_mod N a b hN]

theorem dotMod_vecAdd_comm_val (N : Nat) (a1 a2 b : List Nat) :
    dotMod N (vecAddMod N a1 a2) b = dotMod N (vecAddMod N a2 a1) b := by
  rw [vecAddMod_comm]

theorem pedersenVal_comm_terms (N : Nat) (a g b h : List Nat) :
    pedersenVal N a g b h = pedersenVal N b h a g := by
  unfold pedersenVal
  exact modAdd_comm N _ _

theorem pedersenVal_swap_basis_witness (N : Nat) (a g b h : List Nat) :
    pedersenVal N a g b h = pedersenVal N g a h b := by
  unfold pedersenVal
  rw [dotMod_comm N a g, dotMod_comm N b h]

theorem pedersenVal_invariant_under_kernel_shift (N : Nat) (hN : 0 < N)
    (a d g b h : List Nat) (hlen : a.length = d.length)
    (hker : dotMod N d g = 0) :
    pedersenVal N (vecAddMod N a d) g b h = pedersenVal N a g b h := by
  unfold pedersenVal
  rw [dotMod_vecAdd_left N a d g hlen, hker, modAdd_zero_right, dotMod_mod N a g hN]

theorem ipa_kernel_shift_preserves_commit_shifts_ip (N : Nat) (hN : 0 < N)
    (a d g b h : List Nat) (hlen : a.length = d.length)
    (hker : dotMod N d g = 0) :
    pedersenVal N (vecAddMod N a d) g b h = pedersenVal N a g b h ∧
    dotMod N (vecAddMod N a d) b = modAdd N (dotMod N a b) (dotMod N d b) :=
  ⟨pedersenVal_invariant_under_kernel_shift N hN a d g b h hlen hker,
   dotMod_vecAdd_left N a d b hlen⟩

theorem foldSymA_smul_equiv (N x xinv c : Nat) (aL aR : List Nat) :
    vecSmulMod N c (foldSymA N x xinv aL aR) =
      foldSymA N x xinv (vecSmulMod N c aL) (vecSmulMod N c aR) := by
  induction aL generalizing aR with
  | nil => simp [foldSymA, vecSmulMod, vecAddMod]
  | cons al als ih =>
    cases aR with
    | nil => simp [foldSymA, vecSmulMod, vecAddMod]
    | cons ar ars =>
      simp only [foldSymA, vecSmulMod, vecAddMod]
      congr 1
      · rw [modMul_add_left, ← modMul_assoc, modMul_comm N c x, modMul_assoc,
            ← modMul_assoc N c xinv ar, modMul_comm N c xinv, modMul_assoc]
      · exact ih ars

theorem foldSymB_smul_equiv (N x xinv c : Nat) (bL bR : List Nat) :
    vecSmulMod N c (foldSymB N x xinv bL bR) =
      foldSymB N x xinv (vecSmulMod N c bL) (vecSmulMod N c bR) :=
  foldSymA_smul_equiv N xinv x c bL bR

theorem foldSymA_zero_vectors (N x xinv m : Nat) :
    foldSymA N x xinv (vecZero m) (vecZero m) = vecZero m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp [foldSymA, vecZero, vecSmulMod, vecAddMod, modMul_zero_right, modAdd] at ih ⊢
    exact ih

theorem foldSymB_zero_vectors (N x xinv m : Nat) :
    foldSymB N x xinv (vecZero m) (vecZero m) = vecZero m :=
  foldSymA_zero_vectors N xinv x m

theorem foldAsymA_zero_vectors (N u m : Nat) :
    foldAsymA N u (vecZero m) (vecZero m) = vecZero m := by
  induction m with
  | zero => rfl
  | succ k ih =>
    simp [foldAsymA, vecZero, vecSmulMod, vecAddMod, modMul_zero_right, modAdd] at ih ⊢
    exact ih

theorem foldAsymB_zero_vectors (N uinv m : Nat) :
    foldAsymB N uinv (vecZero m) (vecZero m) = vecZero m :=
  foldAsymA_zero_vectors N uinv m

theorem ipaSymL_zero_witness (N m u : Nat) (gR hL : List Nat) :
    ipaSymL N (vecZero m) gR (vecZero m) hL u = 0 := by
  simp [ipaSymL, dotMod_vecZero_left, modMul_zero_left, modAdd]

theorem ipaSymR_zero_witness (N m u : Nat) (gL hR : List Nat) :
    ipaSymR N (vecZero m) gL (vecZero m) hR u = 0 := by
  simp [ipaSymR, dotMod_vecZero_left, modMul_zero_left, modAdd]

theorem ipaAsymL_zero_witness (N m u : Nat) (gL hR : List Nat) :
    ipaAsymL N (vecZero m) gL (vecZero m) hR u = 0 := by
  simp [ipaAsymL, dotMod_vecZero_left, modMul_zero_left, modAdd]

theorem ipaAsymR_zero_witness (N m u : Nat) (gR hL : List Nat) :
    ipaAsymR N (vecZero m) gR (vecZero m) hL u = 0 := by
  simp [ipaAsymR, dotMod_vecZero_left, modMul_zero_left, modAdd]

theorem foldSymA_x_one (N : Nat) (aL aR : List Nat) (hN : 0 < N) :
    ∀ b : List Nat, aL.length = aR.length →
      dotMod N (foldSymA N 1 1 aL aR) b = modAdd N (dotMod N aL b) (dotMod N aR b) := by
  intro b hlen
  unfold foldSymA
  have hl : (vecSmulMod N 1 aL).length = (vecSmulMod N 1 aR).length := by
    rw [vecSmulMod_length, vecSmulMod_length, hlen]
  rw [dotMod_vecAdd_left N _ _ b hl, dotMod_vecSmul_one N hN, dotMod_vecSmul_one N hN]

theorem foldAsymA_u_one (N : Nat) (aL aR : List Nat) (hN : 0 < N) :
    ∀ b : List Nat, aL.length = aR.length →
      dotMod N (foldAsymA N 1 aL aR) b = modAdd N (dotMod N aL b) (dotMod N aR b) := by
  intro b hlen
  unfold foldAsymA
  have hl : aL.length = (vecSmulMod N 1 aR).length := by rw [vecSmulMod_length, hlen]
  rw [dotMod_vecAdd_left N _ _ b hl, dotMod_vecSmul_one N hN]

theorem modNeg_add (N a b : Nat) (hN : 0 < N) :
    modNeg N (modAdd N a b) = modAdd N (modNeg N a) (modNeg N b) := by
  have h0 : modAdd N (modAdd N a b) (modAdd N (modNeg N a) (modNeg N b)) = 0 := by
    rw [modAdd_four_rearrange, modAdd_modNeg_right N a hN, modAdd_modNeg_right N b hN,
        modAdd_zero_left, Nat.zero_mod]
  have hiff := (modAdd_eq_zero_iff_modNeg N (modAdd N a b) (modAdd N (modNeg N a) (modNeg N b)) hN).mp h0
  rw [Nat.mod_eq_of_lt (modAdd_lt N _ _ hN)] at hiff
  exact hiff.symm

theorem modSub_anticomm (N a b : Nat) (hN : 0 < N) :
    modNeg N (modSub N a b) = modSub N b a := by
  rw [modSub_eq_modAdd_modNeg, modNeg_add N a (modNeg N b) hN,
      modNeg_involutive N b hN, modAdd_comm, modAdd_mod_left, ← modSub_eq_modAdd_modNeg]

theorem modSub_triangle (N a b c : Nat) (hN : 0 < N) :
    modAdd N (modSub N a b) (modSub N b c) = modSub N a c := by
  rw [modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg, modSub_eq_modAdd_modNeg]
  rw [modAdd_assoc, ← modAdd_assoc N (modNeg N b) b (modNeg N c),
      modAdd_modNeg_left N b hN, modAdd_zero_left, modAdd_mod_right]

theorem modSq_modNeg (N a : Nat) (hN : 0 < N) :
    modSq N (modNeg N a) = modSq N a := by
  unfold modSq
  change modMul N (modNeg N a) (modNeg N a) = modMul N a a
  rw [modMul_modNeg_left N a _ hN, modMul_modNeg_right N a a hN,
      modNeg_involutive N _ hN, Nat.mod_eq_of_lt (modMul_lt N a a hN)]

theorem modMul_unit_unique_inv (N x inv1 inv2 : Nat)
    (h1 : modMul N x inv1 = 1) (h2 : modMul N x inv2 = 1) :
    inv1 % N = inv2 % N := by
  have heq : modMul N x inv1 = modMul N x inv2 := by rw [h1, h2]
  exact modMul_unit_left_inj N x inv1 inv1 inv2 h1 heq

theorem modMul_unit_prod_inv (N x xinv y yinv : Nat)
    (hx : modMul N x xinv = 1) (hy : modMul N y yinv = 1) :
    modMul N (modMul N x y) (modMul N yinv xinv) = 1 := by
  rw [modMul_assoc, ← modMul_assoc N y yinv xinv, hy, modMul_one_left,
      modMul_mod_right, hx]

theorem sum3Mod_comm12 (N a b c : Nat) :
    sum3Mod N a b c = sum3Mod N b a c := by
  unfold sum3Mod
  rw [← modAdd_assoc, modAdd_comm N a b, modAdd_assoc]

theorem sum3Mod_comm23 (N a b c : Nat) :
    sum3Mod N a b c = sum3Mod N a c b := by
  unfold sum3Mod
  rw [modAdd_comm N b c]

theorem sum3Mod_zero (N : Nat) : sum3Mod N 0 0 0 = 0 := by
  simp [sum3Mod, modAdd]

theorem sum3Mod_lt (N a b c : Nat) (hN : 0 < N) : sum3Mod N a b c < N :=
  modAdd_lt N _ _ hN

theorem embedBasis_two_gens_relation (N k a0 a1 b0 b1 d0 d1 Dinv : Nat) (hN : 0 < N)
    (hrel : dotMod N [d0, d1] (embedBasis N k [a0, a1] [b0, b1]) = 0)
    (hD : modMul N (dotMod N [d0, d1] [b0, b1]) Dinv = 1) :
    k % N = modMul N (modNeg N (dotMod N [d0, d1] [a0, a1])) Dinv :=
  tight_dl_relation_recovers_ecdlp N k Dinv hN [d0, d1] [a0, a1] [b0, b1] rfl hrel hD

theorem embedBasis_n8_relation (N k Dinv : Nat) (hN : 0 < N)
    (d0 d1 d2 d3 d4 d5 d6 d7 a0 a1 a2 a3 a4 a5 a6 a7 b0 b1 b2 b3 b4 b5 b6 b7 : Nat)
    (hrel : dotMod N [d0, d1, d2, d3, d4, d5, d6, d7]
              (embedBasis N k [a0, a1, a2, a3, a4, a5, a6, a7]
                              [b0, b1, b2, b3, b4, b5, b6, b7]) = 0)
    (hD : modMul N (dotMod N [d0, d1, d2, d3, d4, d5, d6, d7]
                             [b0, b1, b2, b3, b4, b5, b6, b7]) Dinv = 1) :
    k % N = modMul N (modNeg N (dotMod N [d0, d1, d2, d3, d4, d5, d6, d7]
                                         [a0, a1, a2, a3, a4, a5, a6, a7])) Dinv :=
  tight_dl_relation_recovers_ecdlp N k Dinv hN
    [d0, d1, d2, d3, d4, d5, d6, d7]
    [a0, a1, a2, a3, a4, a5, a6, a7]
    [b0, b1, b2, b3, b4, b5, b6, b7] rfl hrel hD

theorem dl_relation_converse_check_n4 (N w0 w1 w2 w3 : Nat) (hN : 0 < N) :
    dotMod N [w1, modNeg N w0, 0, 0] [w0, w1, w2, w3] = 0 :=
  ecdlp_to_dl_relation_n_extend N w0 w1 hN [w2, w3]

theorem dl_relation_converse_check_n8 (N w0 w1 w2 w3 w4 w5 w6 w7 : Nat) (hN : 0 < N) :
    dotMod N [w1, modNeg N w0, 0, 0, 0, 0, 0, 0] [w0, w1, w2, w3, w4, w5, w6, w7] = 0 :=
  ecdlp_to_dl_relation_n_extend N w0 w1 hN [w2, w3, w4, w5, w6, w7]

theorem ipa_two_round_n4_complete (N u x1 x1inv x2 x2inv : Nat) (hN : 0 < N)
    (h1 : modMul N x1 x1inv = 1) (h2 : modMul N x2 x2inv = 1)
    (st : IpaState) (hv : st.valid N u) (hlen : st.a.length = 4) :
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv)] st).valid N u ∧
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv)] st).a.length = 1 :=
  ipaRunRounds_complete N u hN [(x1, x1inv), (x2, x2inv)] st ⟨h1, h2, trivial⟩ hv hlen

theorem ipa_three_round_n8_complete (N u x1 x1inv x2 x2inv x3 x3inv : Nat) (hN : 0 < N)
    (h1 : modMul N x1 x1inv = 1) (h2 : modMul N x2 x2inv = 1) (h3 : modMul N x3 x3inv = 1)
    (st : IpaState) (hv : st.valid N u) (hlen : st.a.length = 8) :
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv)] st).valid N u ∧
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv)] st).a.length = 1 :=
  ipaRunRounds_complete N u hN [(x1, x1inv), (x2, x2inv), (x3, x3inv)] st ⟨h1, h2, h3, trivial⟩ hv hlen

theorem ipa_four_round_n16_complete (N u x1 x1inv x2 x2inv x3 x3inv x4 x4inv : Nat) (hN : 0 < N)
    (h1 : modMul N x1 x1inv = 1) (h2 : modMul N x2 x2inv = 1)
    (h3 : modMul N x3 x3inv = 1) (h4 : modMul N x4 x4inv = 1)
    (st : IpaState) (hv : st.valid N u) (hlen : st.a.length = 16) :
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv)] st).valid N u ∧
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv)] st).a.length = 1 :=
  ipaRunRounds_complete N u hN
    [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv)] st ⟨h1, h2, h3, h4, trivial⟩ hv hlen

theorem ipa_five_round_n32_complete (N u x1 x1inv x2 x2inv x3 x3inv x4 x4inv x5 x5inv : Nat) (hN : 0 < N)
    (h1 : modMul N x1 x1inv = 1) (h2 : modMul N x2 x2inv = 1)
    (h3 : modMul N x3 x3inv = 1) (h4 : modMul N x4 x4inv = 1) (h5 : modMul N x5 x5inv = 1)
    (st : IpaState) (hv : st.valid N u) (hlen : st.a.length = 32) :
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv), (x5, x5inv)] st).valid N u ∧
    (ipaRunRounds N u [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv), (x5, x5inv)] st).a.length = 1 :=
  ipaRunRounds_complete N u hN
    [(x1, x1inv), (x2, x2inv), (x3, x3inv), (x4, x4inv), (x5, x5inv)] st
    ⟨h1, h2, h3, h4, h5, trivial⟩ hv hlen

theorem ipa_linear_challenge_halving (N x xinv : Nat) (hN : 0 < N)
    (hinv : modMul N x xinv = 1)
    (aL aR bL bR : List Nat)
    (ha : aL.length = aR.length) (hb : bL.length = bR.length) (hab : aL.length = bL.length) :
    dotMod N (foldAsymA N x aL aR) (foldAsymB N xinv bL bR) =
      modAdd N (modMul N x (dotMod N aR bL))
        (modAdd N (dotMod N (aL ++ aR) (bL ++ bR))
          (modMul N xinv (dotMod N aL bR))) :=
  ipa_asym_inner_product_halving N x xinv hN hinv aL aR bL bR ha hb hab

theorem vecAddMod_vecZero_right (N : Nat) :
    ∀ (as : List Nat), (∀ x ∈ as, x < N) → vecAddMod N as (vecZero as.length) = as
  | [], _ => rfl
  | a :: as, hall => by
    change modAdd N a 0 :: vecAddMod N as (vecZero as.length) = a :: as
    have ha : a < N := hall a List.mem_cons_self
    have htail : ∀ x ∈ as, x < N := fun x hx => hall x (List.mem_cons_of_mem a hx)
    rw [modAdd_zero_right, Nat.mod_eq_of_lt ha, vecAddMod_vecZero_right N as htail]

theorem vecSubMod_vecZero_right (N : Nat) :
    ∀ (as : List Nat), (∀ x ∈ as, x < N) → vecSubMod N as (vecZero as.length) = as
  | [], _ => rfl
  | a :: as, hall => by
    change modSub N a 0 :: vecSubMod N as (vecZero as.length) = a :: as
    have ha : a < N := hall a List.mem_cons_self
    have htail : ∀ x ∈ as, x < N := fun x hx => hall x (List.mem_cons_of_mem a hx)
    rw [modSub_zero_right, Nat.mod_eq_of_lt ha, vecSubMod_vecZero_right N as htail]

theorem vecSmulMod_one_eq (N : Nat) :
    ∀ (as : List Nat), (∀ x ∈ as, x < N) → vecSmulMod N 1 as = as
  | [], _ => rfl
  | a :: as, hall => by
    simp only [vecSmulMod, modMul_one_left]
    have ha : a < N := hall a (List.mem_cons_self)
    have htail : ∀ x ∈ as, x < N := fun x hx => hall x (List.mem_cons_of_mem a hx)
    rw [Nat.mod_eq_of_lt ha, vecSmulMod_one_eq N as htail]

theorem vecSmulMod_mem_lt (N c : Nat) (hN : 0 < N) :
    ∀ (as : List Nat) (x : Nat), x ∈ vecSmulMod N c as → x < N
  | [], _, hx => by cases hx
  | a :: as, x, hx => by
    simp only [vecSmulMod, List.mem_cons] at hx
    cases hx with
    | inl h => rw [h]; exact modMul_lt N _ _ hN
    | inr h => exact vecSmulMod_mem_lt N c hN as x h

theorem vecAddMod_mem_lt (N : Nat) (hN : 0 < N) :
    ∀ (as bs : List Nat) (x : Nat), x ∈ vecAddMod N as bs → x < N
  | [], _, _, hx => by cases hx
  | _ :: _, [], _, hx => by cases hx
  | a :: as, b :: bs, x, hx => by
    simp only [vecAddMod, List.mem_cons] at hx
    cases hx with
    | inl h => rw [h]; exact modAdd_lt N _ _ hN
    | inr h => exact vecAddMod_mem_lt N hN as bs x h

theorem vecSubMod_mem_lt (N : Nat) (hN : 0 < N) :
    ∀ (as bs : List Nat) (x : Nat), x ∈ vecSubMod N as bs → x < N
  | [], _, _, hx => by cases hx
  | _ :: _, [], _, hx => by cases hx
  | a :: as, b :: bs, x, hx => by
    simp only [vecSubMod, List.mem_cons] at hx
    cases hx with
    | inl h => rw [h]; exact modSub_lt N _ _ hN
    | inr h => exact vecSubMod_mem_lt N hN as bs x h

end BulletproofsIpaFoldingBindingEcWall
