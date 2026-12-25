/-
  MobiusTower.lean — Core Lean 4 (zero external dependencies)
  Formalizes:
    1. Mobius conjugation bijectivity when ad - bc is invertible.
    2. Depth-t squaring chain equivalence to u^(2^t) = 1 and witness uniqueness.
    3. Equivalence between the conjugated squaring chain and membership in
       V_M = { (a*u + b) / (c*u + d) : u in mu_{2^t} } when -d/c is not in mu_{2^t}.
-/

namespace MobiusTower

class CoreField (F : Type u) where
  zero : F
  one : F
  add : F → F → F
  neg : F → F
  mul : F → F → F
  inv : F → F
  add_assoc : ∀ a b c : F, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : F, add a b = add b a
  zero_add : ∀ a : F, add zero a = a
  add_left_neg : ∀ a : F, add (neg a) a = zero
  mul_assoc : ∀ a b c : F, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : F, mul a b = mul b a
  one_mul : ∀ a : F, mul one a = a
  left_distrib : ∀ a b c : F, mul a (add b c) = add (mul a b) (mul a c)
  mul_inv_cancel : ∀ a : F, a ≠ zero → mul a (inv a) = one
  zero_ne_one : zero ≠ one

section FieldLemmas

variable {F : Type u} [CoreField F]

local notation "𝟘" => CoreField.zero
local notation "𝟙" => CoreField.one
local infixl:65 " ⊞ " => CoreField.add
local prefix:75 "⊖" => CoreField.neg
local infixl:70 " ⊠ " => CoreField.mul

theorem add_zero (a : F) : a ⊞ 𝟘 = a := by
  rw [CoreField.add_comm, CoreField.zero_add]

theorem add_right_neg (a : F) : a ⊞ (⊖a) = 𝟘 := by
  rw [CoreField.add_comm, CoreField.add_left_neg]

theorem mul_one (a : F) : a ⊠ 𝟙 = a := by
  rw [CoreField.mul_comm, CoreField.one_mul]

theorem right_distrib (a b c : F) : (a ⊞ b) ⊠ c = (a ⊠ c) ⊞ (b ⊠ c) := by
  rw [CoreField.mul_comm, CoreField.left_distrib, CoreField.mul_comm c a, CoreField.mul_comm c b]

theorem add_left_cancel {a b c : F} (h : a ⊞ b = a ⊞ c) : b = c := by
  have h1 : (⊖a) ⊞ (a ⊞ b) = (⊖a) ⊞ (a ⊞ c) := congrArg (CoreField.add (⊖a)) h
  rw [← CoreField.add_assoc, ← CoreField.add_assoc, CoreField.add_left_neg,
      CoreField.zero_add, CoreField.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : F} (h : a ⊞ c = b ⊞ c) : a = b := by
  rw [CoreField.add_comm a c, CoreField.add_comm b c] at h
  exact add_left_cancel h

theorem mul_zero (a : F) : a ⊠ 𝟘 = 𝟘 := by
  have h : (a ⊠ 𝟘) ⊞ (a ⊠ 𝟘) = (a ⊠ 𝟘) ⊞ 𝟘 := by
    rw [← CoreField.left_distrib, add_zero, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : F) : 𝟘 ⊠ a = 𝟘 := by
  rw [CoreField.mul_comm, mul_zero]

theorem neg_eq_of_add_eq_zero {a b : F} (h : a ⊞ b = 𝟘) : ⊖a = b := by
  have h1 : (⊖a) ⊞ (a ⊞ b) = (⊖a) ⊞ 𝟘 := congrArg (CoreField.add (⊖a)) h
  rw [← CoreField.add_assoc, CoreField.add_left_neg, CoreField.zero_add, add_zero] at h1
  exact h1.symm

theorem neg_mul (a b : F) : (⊖a) ⊠ b = ⊖(a ⊠ b) := by
  apply (neg_eq_of_add_eq_zero _).symm
  rw [← right_distrib, add_right_neg, zero_mul]

theorem mul_neg (a b : F) : a ⊠ (⊖b) = ⊖(a ⊠ b) := by
  rw [CoreField.mul_comm, neg_mul, CoreField.mul_comm]

theorem neg_neg (a : F) : ⊖(⊖a) = a := by
  exact neg_eq_of_add_eq_zero (CoreField.add_left_neg a)

theorem neg_add (a b : F) : ⊖(a ⊞ b) = (⊖a) ⊞ (⊖b) := by
  apply neg_eq_of_add_eq_zero
  calc (a ⊞ b) ⊞ ((⊖a) ⊞ (⊖b))
      = (a ⊞ (⊖a)) ⊞ (b ⊞ (⊖b)) := by
          rw [CoreField.add_assoc, ← CoreField.add_assoc b, CoreField.add_comm b (⊖a),
              CoreField.add_assoc (⊖a), ← CoreField.add_assoc]
    _ = 𝟘 ⊞ 𝟘 := by rw [add_right_neg, add_right_neg]
    _ = 𝟘 := add_zero 𝟘

theorem inv_mul_cancel {a : F} (ha : a ≠ 𝟘) : CoreField.inv a ⊠ a = 𝟙 := by
  rw [CoreField.mul_comm, CoreField.mul_inv_cancel a ha]

theorem mul_right_cancel {a b c : F} (hc : c ≠ 𝟘) (h : a ⊠ c = b ⊠ c) : a = b := by
  have h1 : (a ⊠ c) ⊠ CoreField.inv c = (b ⊠ c) ⊠ CoreField.inv c :=
    congrArg (fun x => x ⊠ CoreField.inv c) h
  rw [CoreField.mul_assoc, CoreField.mul_assoc, CoreField.mul_inv_cancel c hc,
      mul_one, mul_one] at h1
  exact h1

theorem mul_left_cancel {a b c : F} (hc : c ≠ 𝟘) (h : c ⊠ a = c ⊠ b) : a = b := by
  rw [CoreField.mul_comm c a, CoreField.mul_comm c b] at h
  exact mul_right_cancel hc h

theorem left_ne_zero_of_mul_ne_zero {a b : F} (h : a ⊠ b ≠ 𝟘) : a ≠ 𝟘 := by
  intro ha
  apply h
  rw [ha, zero_mul]

/-- Power by repeated multiplication in a CoreField. -/
def fpow (x : F) : Nat → F
  | 0 => 𝟙
  | n + 1 => x ⊠ fpow x n

theorem fpow_zero (x : F) : fpow x 0 = 𝟙 := rfl

theorem fpow_succ (x : F) (n : Nat) : fpow x (n + 1) = x ⊠ fpow x n := rfl

theorem fpow_one (x : F) : fpow x 1 = x := by
  simp [fpow, mul_one]

theorem fpow_add (x : F) (m n : Nat) : fpow x (m + n) = fpow x m ⊠ fpow x n := by
  induction m with
  | zero =>
      rw [Nat.zero_add, fpow_zero, CoreField.one_mul]
  | succ m ih =>
      rw [Nat.succ_add, fpow_succ, fpow_succ, ih, CoreField.mul_assoc]

theorem fpow_two_mul (x : F) (n : Nat) : fpow x (2 * n) = fpow x n ⊠ fpow x n := by
  have h : 2 * n = n + n := by omega
  rw [h, fpow_add]

theorem fpow_pow_two_succ (x : F) (k : Nat) :
    fpow x (2 ^ (k + 1)) = fpow x (2 ^ k) ⊠ fpow x (2 ^ k) := by
  have h : 2 ^ (k + 1) = 2 * 2 ^ k := by
    rw [Nat.pow_succ, Nat.mul_comm]
  rw [h, fpow_two_mul]

end FieldLemmas

section MobiusBijection

variable {F : Type u} [CoreField F]

local notation "𝟘" => CoreField.zero
local notation "𝟙" => CoreField.one
local infixl:65 " ⊞ " => CoreField.add
local prefix:75 "⊖" => CoreField.neg
local infixl:70 " ⊠ " => CoreField.mul

/-- A 2x2 Mobius transformation u ↦ (a*u + b) / (c*u + d). -/
structure Mobius (F : Type u) where
  a : F
  b : F
  c : F
  d : F

def Mobius.det (M : Mobius F) : F :=
  (M.a ⊠ M.d) ⊞ (⊖(M.b ⊠ M.c))

def Mobius.denom (M : Mobius F) (u : F) : F :=
  (M.c ⊠ u) ⊞ M.d

def Mobius.invDenom (M : Mobius F) (x : F) : F :=
  ((⊖M.c) ⊠ x) ⊞ M.a

def Mobius.eval (M : Mobius F) (u : F) : F :=
  ((M.a ⊠ u) ⊞ M.b) ⊠ CoreField.inv (M.denom u)

def Mobius.invEval (M : Mobius F) (x : F) : F :=
  ((M.d ⊠ x) ⊞ (⊖M.b)) ⊠ CoreField.inv (M.invDenom x)

private theorem mobius_eval_mul_denom (M : Mobius F) (u : F) (hd : M.denom u ≠ 𝟘) :
    M.eval u ⊠ M.denom u = (M.a ⊠ u) ⊞ M.b := by
  unfold Mobius.eval
  rw [CoreField.mul_assoc, inv_mul_cancel hd, mul_one]

private theorem mobius_invEval_mul_invDenom (M : Mobius F) (x : F) (hd : M.invDenom x ≠ 𝟘) :
    M.invEval x ⊠ M.invDenom x = (M.d ⊠ x) ⊞ (⊖M.b) := by
  unfold Mobius.invEval
  rw [CoreField.mul_assoc, inv_mul_cancel hd, mul_one]

private theorem cross_det_identity (a b c d u : F) :
    ((⊖c) ⊠ ((a ⊠ u) ⊞ b)) ⊞ (a ⊠ ((c ⊠ u) ⊞ d)) = (a ⊠ d) ⊞ (⊖(b ⊠ c)) := by
  rw [CoreField.left_distrib, CoreField.left_distrib, neg_mul, neg_mul]
  have h1 : (a ⊠ (c ⊠ u)) = (c ⊠ (a ⊠ u)) := by
    rw [← CoreField.mul_assoc, ← CoreField.mul_assoc, CoreField.mul_comm a c]
  have h2 : c ⊠ b = b ⊠ c := CoreField.mul_comm c b
  rw [h1, h2]
  calc (⊖(c ⊠ (a ⊠ u)) ⊞ ⊖(b ⊠ c)) ⊞ ((c ⊠ (a ⊠ u)) ⊞ (a ⊠ d))
      = (⊖(c ⊠ (a ⊠ u)) ⊞ (c ⊠ (a ⊠ u))) ⊞ ((a ⊠ d) ⊞ ⊖(b ⊠ c)) := by
          rw [CoreField.add_assoc, CoreField.add_comm (⊖(b ⊠ c)),
              CoreField.add_assoc (c ⊠ (a ⊠ u)), CoreField.add_comm (a ⊠ d) (⊖(b ⊠ c)),
              ← CoreField.add_assoc, CoreField.add_comm (⊖(b ⊠ c)) (a ⊠ d)]
    _ = 𝟘 ⊞ ((a ⊠ d) ⊞ ⊖(b ⊠ c)) := by rw [CoreField.add_left_neg]
    _ = (a ⊠ d) ⊞ ⊖(b ⊠ c) := CoreField.zero_add _

private theorem cross_num_identity (a b c d u : F) :
    (d ⊠ ((a ⊠ u) ⊞ b)) ⊞ ((⊖b) ⊠ ((c ⊠ u) ⊞ d)) = ((a ⊠ d) ⊞ (⊖(b ⊠ c))) ⊠ u := by
  rw [CoreField.left_distrib, CoreField.left_distrib, neg_mul, neg_mul, right_distrib, neg_mul]
  have h1 : d ⊠ (a ⊠ u) = (a ⊠ d) ⊠ u := by
    rw [← CoreField.mul_assoc, CoreField.mul_comm d a]
  have h2 : b ⊠ (c ⊠ u) = (b ⊠ c) ⊠ u := by
    rw [← CoreField.mul_assoc]
  have h3 : d ⊠ b = b ⊠ d := CoreField.mul_comm d b
  rw [h1, h2, h3]
  calc (((a ⊠ d) ⊠ u) ⊞ (b ⊠ d)) ⊞ ((⊖((b ⊠ c) ⊠ u)) ⊞ (⊖(b ⊠ d)))
      = (((a ⊠ d) ⊠ u) ⊞ (⊖((b ⊠ c) ⊠ u))) ⊞ ((b ⊠ d) ⊞ (⊖(b ⊠ d))) := by
          rw [CoreField.add_assoc, ← CoreField.add_assoc (b ⊠ d),
              CoreField.add_comm (b ⊠ d) (⊖((b ⊠ c) ⊠ u)),
              CoreField.add_assoc (⊖((b ⊠ c) ⊠ u)), ← CoreField.add_assoc]
    _ = (((a ⊠ d) ⊠ u) ⊞ (⊖((b ⊠ c) ⊠ u))) ⊞ 𝟘 := by rw [add_right_neg]
    _ = ((a ⊠ d) ⊠ u) ⊞ (⊖((b ⊠ c) ⊠ u)) := add_zero _

/-- Theorem 1a: If det(M) != 0 and c*u + d != 0, then the inverse denominator -c*M(u) + a != 0. -/
theorem mobius_invDenom_ne_zero (M : Mobius F) (u : F)
    (hdet : M.det ≠ 𝟘) (hd : M.denom u ≠ 𝟘) :
    M.invDenom (M.eval u) ≠ 𝟘 := by
  apply left_ne_zero_of_mul_ne_zero (b := M.denom u)
  have hprod : M.invDenom (M.eval u) ⊠ M.denom u = M.det := by
    unfold Mobius.invDenom Mobius.det
    rw [right_distrib, CoreField.mul_assoc, mobius_eval_mul_denom M u hd]
    exact cross_det_identity M.a M.b M.c M.d u
  rw [hprod]
  exact hdet

/-- Theorem 1b: Left inverse M^{-1}(M(u)) = u whenever det(M) != 0 and c*u + d != 0. -/
theorem mobius_inv_left (M : Mobius F) (u : F)
    (hdet : M.det ≠ 𝟘) (hd : M.denom u ≠ 𝟘) :
    M.invEval (M.eval u) = u := by
  have hinv_d : M.invDenom (M.eval u) ≠ 𝟘 := mobius_invDenom_ne_zero M u hdet hd
  apply mul_right_cancel hinv_d
  rw [mobius_invEval_mul_invDenom M (M.eval u) hinv_d]
  apply mul_right_cancel hd
  have hlhs : ((M.d ⊠ M.eval u) ⊞ (⊖M.b)) ⊠ M.denom u = M.det ⊠ u := by
    rw [right_distrib, CoreField.mul_assoc, mobius_eval_mul_denom M u hd]
    exact cross_num_identity M.a M.b M.c M.d u
  have hrhs : (u ⊠ M.invDenom (M.eval u)) ⊠ M.denom u = M.det ⊠ u := by
    rw [CoreField.mul_assoc]
    have hprod : M.invDenom (M.eval u) ⊠ M.denom u = M.det := by
      unfold Mobius.invDenom Mobius.det
      rw [right_distrib, CoreField.mul_assoc, mobius_eval_mul_denom M u hd]
      exact cross_det_identity M.a M.b M.c M.d u
    rw [hprod, CoreField.mul_comm]
  rw [hlhs, hrhs]

private theorem cross_det_inv_identity (a b c d x : F) :
    (c ⊠ ((d ⊠ x) ⊞ (⊖b))) ⊞ (d ⊠ (((⊖c) ⊠ x) ⊞ a)) = (a ⊠ d) ⊞ (⊖(b ⊠ c)) := by
  rw [CoreField.left_distrib, CoreField.left_distrib, mul_neg, neg_mul, mul_neg]
  have h1 : d ⊠ (c ⊠ x) = c ⊠ (d ⊠ x) := by
    rw [← CoreField.mul_assoc, ← CoreField.mul_assoc, CoreField.mul_comm d c]
  have h2 : c ⊠ b = b ⊠ c := CoreField.mul_comm c b
  have h3 : d ⊠ a = a ⊠ d := CoreField.mul_comm d a
  rw [h1, h2, h3]
  calc ((c ⊠ (d ⊠ x)) ⊞ (⊖(b ⊠ c))) ⊞ ((⊖(c ⊠ (d ⊠ x))) ⊞ (a ⊠ d))
      = ((c ⊠ (d ⊠ x)) ⊞ (⊖(c ⊠ (d ⊠ x)))) ⊞ ((a ⊠ d) ⊞ (⊖(b ⊠ c))) := by
          rw [CoreField.add_assoc, CoreField.add_comm (⊖(b ⊠ c)),
              CoreField.add_assoc (⊖(c ⊠ (d ⊠ x))), CoreField.add_comm (a ⊠ d) (⊖(b ⊠ c)),
              ← CoreField.add_assoc, CoreField.add_comm (⊖(b ⊠ c)) (a ⊠ d)]
    _ = 𝟘 ⊞ ((a ⊠ d) ⊞ (⊖(b ⊠ c))) := by rw [add_right_neg]
    _ = (a ⊠ d) ⊞ (⊖(b ⊠ c)) := CoreField.zero_add _

private theorem cross_num_inv_identity (a b c d x : F) :
    (a ⊠ ((d ⊠ x) ⊞ (⊖b))) ⊞ (b ⊠ (((⊖c) ⊠ x) ⊞ a)) = ((a ⊠ d) ⊞ (⊖(b ⊠ c))) ⊠ x := by
  rw [CoreField.left_distrib, CoreField.left_distrib, mul_neg, neg_mul, mul_neg,
      right_distrib, neg_mul]
  have h1 : a ⊠ (d ⊠ x) = (a ⊠ d) ⊠ x := by rw [← CoreField.mul_assoc]
  have h2 : b ⊠ (c ⊠ x) = (b ⊠ c) ⊠ x := by rw [← CoreField.mul_assoc]
  have h3 : b ⊠ a = a ⊠ b := CoreField.mul_comm b a
  rw [h1, h2, h3]
  calc (((a ⊠ d) ⊠ x) ⊞ (⊖(a ⊠ b))) ⊞ ((⊖((b ⊠ c) ⊠ x)) ⊞ (a ⊠ b))
      = (((a ⊠ d) ⊠ x) ⊞ (⊖((b ⊠ c) ⊠ x))) ⊞ ((⊖(a ⊠ b)) ⊞ (a ⊠ b)) := by
          rw [CoreField.add_assoc, ← CoreField.add_assoc (⊖(a ⊠ b)),
              CoreField.add_comm (⊖(a ⊠ b)) (⊖((b ⊠ c) ⊠ x)),
              CoreField.add_assoc (⊖((b ⊠ c) ⊠ x)), ← CoreField.add_assoc]
    _ = (((a ⊠ d) ⊠ x) ⊞ (⊖((b ⊠ c) ⊠ x))) ⊞ 𝟘 := by rw [CoreField.add_left_neg]
    _ = ((a ⊠ d) ⊠ x) ⊞ (⊖((b ⊠ c) ⊠ x)) := add_zero _

/-- Theorem 1c: If det(M) != 0 and -c*x + a != 0, then c*M^{-1}(x) + d != 0. -/
theorem mobius_denom_ne_zero_of_inv (M : Mobius F) (x : F)
    (hdet : M.det ≠ 𝟘) (hd : M.invDenom x ≠ 𝟘) :
    M.denom (M.invEval x) ≠ 𝟘 := by
  apply left_ne_zero_of_mul_ne_zero (b := M.invDenom x)
  have hprod : M.denom (M.invEval x) ⊠ M.invDenom x = M.det := by
    unfold Mobius.denom Mobius.det
    rw [right_distrib, CoreField.mul_assoc, mobius_invEval_mul_invDenom M x hd]
    exact cross_det_inv_identity M.a M.b M.c M.d x
  rw [hprod]
  exact hdet

/-- Theorem 1d: Right inverse M(M^{-1}(x)) = x whenever det(M) != 0 and -c*x + a != 0. -/
theorem mobius_inv_right (M : Mobius F) (x : F)
    (hdet : M.det ≠ 𝟘) (hd : M.invDenom x ≠ 𝟘) :
    M.eval (M.invEval x) = x := by
  have hfw_d : M.denom (M.invEval x) ≠ 𝟘 := mobius_denom_ne_zero_of_inv M x hdet hd
  apply mul_right_cancel hfw_d
  rw [mobius_eval_mul_denom M (M.invEval x) hfw_d]
  apply mul_right_cancel hd
  have hlhs : ((M.a ⊠ M.invEval x) ⊞ M.b) ⊠ M.invDenom x = M.det ⊠ x := by
    rw [right_distrib, CoreField.mul_assoc, mobius_invEval_mul_invDenom M x hd]
    exact cross_num_inv_identity M.a M.b M.c M.d x
  have hrhs : (x ⊠ M.denom (M.invEval x)) ⊠ M.invDenom x = M.det ⊠ x := by
    rw [CoreField.mul_assoc]
    have hprod : M.denom (M.invEval x) ⊠ M.invDenom x = M.det := by
      unfold Mobius.denom Mobius.det
      rw [right_distrib, CoreField.mul_assoc, mobius_invEval_mul_invDenom M x hd]
      exact cross_det_inv_identity M.a M.b M.c M.d x
    rw [hprod, CoreField.mul_comm]
  rw [hlhs, hrhs]

/-- Theorem 1e: Injectivity of M on its pole-free domain when det(M) != 0. -/
theorem mobius_inj (M : Mobius F) {u1 u2 : F}
    (hdet : M.det ≠ 𝟘) (hd1 : M.denom u1 ≠ 𝟘) (hd2 : M.denom u2 ≠ 𝟘)
    (heq : M.eval u1 = M.eval u2) : u1 = u2 := by
  have h1 := mobius_inv_left M u1 hdet hd1
  have h2 := mobius_inv_left M u2 hdet hd2
  rw [heq] at h1
  exact h1.symm.trans h2

end MobiusBijection

section ConjugatedSquaringChain

variable {F : Type u} [CoreField F]

local notation "𝟘" => CoreField.zero
local notation "𝟙" => CoreField.one
local infixl:65 " ⊞ " => CoreField.add
local infixl:70 " ⊠ " => CoreField.mul

/-- Depth-t squaring chain: s(k+1) = s(k)^2 for all k < t, and s(t) = 1. -/
def sqChain (t : Nat) (s : Fin (t + 1) → F) : Prop :=
  (∀ k : Fin t, s k.succ = s k.castSucc ⊠ s k.castSucc) ∧ s (Fin.last t) = 𝟙

theorem sqChain_step_pow {t : Nat} {s : Fin (t + 1) → F}
    (hstep : ∀ k : Fin t, s k.succ = s k.castSucc ⊠ s k.castSucc) :
    ∀ k : Fin (t + 1), s k = fpow (s 0) (2 ^ k.val) := by
  intro ⟨k, hk⟩
  induction k with
  | zero =>
      simp [fpow_one]
  | succ k ih =>
      have hk' : k < t := Nat.lt_of_succ_lt_succ hk
      let kf : Fin t := ⟨k, hk'⟩
      have hsucc : (⟨k + 1, hk⟩ : Fin (t + 1)) = kf.succ := rfl
      have hcast : kf.castSucc = (⟨k, Nat.lt_trans hk' (Nat.lt_succ_self t)⟩ : Fin (t + 1)) := rfl
      rw [hsucc, hstep kf, hcast, ih (Nat.lt_trans hk' (Nat.lt_succ_self t)),
          ← fpow_pow_two_succ]
      rfl

/-- Theorem 2a: Existence of a depth-t squaring chain starting at u is equivalent to u^(2^t) = 1. -/
theorem sqChain_iff_pow_eq_one (t : Nat) (u : F) :
    (∃ s : Fin (t + 1) → F, s 0 = u ∧ sqChain t s) ↔ fpow u (2 ^ t) = 𝟙 := by
  constructor
  · rintro ⟨s, hs0, hstep, hlast⟩
    have h := sqChain_step_pow hstep (Fin.last t)
    rw [hs0] at h
    exact h.symm.trans hlast
  · intro hpow
    refine ⟨fun k => fpow u (2 ^ k.val), ?_, ?_, ?_⟩
    · simp [fpow_one]
    · intro k
      exact fpow_pow_two_succ u k.val
    · exact hpow

/-- Theorem 2b: A depth-t squaring chain is uniquely determined by its starting element. -/
theorem sqChain_unique {t : Nat} {s1 s2 : Fin (t + 1) → F}
    (h1 : sqChain t s1) (h2 : sqChain t s2) (h0 : s1 0 = s2 0) :
    s1 = s2 := by
  funext k
  rw [sqChain_step_pow h1.1 k, sqChain_step_pow h2.1 k, h0]

/-- Pole-free condition on mu_{2^t}: c*u + d != 0 for all u with u^(2^t) = 1. -/
def NoPoleOnMu (M : Mobius F) (t : Nat) : Prop :=
  ∀ u : F, fpow u (2 ^ t) = 𝟙 → M.denom u ≠ 𝟘

/-- Conjugated squaring chain system for x:
    (c*u + d)*x = a*u + b and u satisfies the depth-t squaring chain. -/
def ConjugatedChainSat (M : Mobius F) (t : Nat) (x : F) : Prop :=
  ∃ u : F, ∃ s : Fin (t + 1) → F,
    M.denom u ⊠ x = (M.a ⊠ u) ⊞ M.b ∧ s 0 = u ∧ sqChain t s

/-- Membership in the Mobius-conjugated Kummer coset V_M = M(mu_{2^t}). -/
def InMobiusKummerSet (M : Mobius F) (t : Nat) (x : F) : Prop :=
  ∃ u : F, fpow u (2 ^ t) = 𝟙 ∧ M.denom u ≠ 𝟘 ∧ x = M.eval u

/-- Theorem 3a: Under NoPoleOnMu, the conjugated squaring chain is equivalent to membership in V_M. -/
theorem conjugated_chain_iff_membership (M : Mobius F) (t : Nat) (x : F)
    (hnopole : NoPoleOnMu M t) :
    ConjugatedChainSat M t x ↔ InMobiusKummerSet M t x := by
  constructor
  · rintro ⟨u, s, hlin, hs0, hchain⟩
    have hpow : fpow u (2 ^ t) = 𝟙 := (sqChain_iff_pow_eq_one t u).mp ⟨s, hs0, hchain⟩
    have hd : M.denom u ≠ 𝟘 := hnopole u hpow
    refine ⟨u, hpow, hd, ?_⟩
    apply mul_left_cancel hd
    rw [hlin, CoreField.mul_comm (M.denom u) (M.eval u), mobius_eval_mul_denom M u hd]
  · rintro ⟨u, hpow, hd, hx⟩
    obtain ⟨s, hs0, hchain⟩ := (sqChain_iff_pow_eq_one t u).mpr hpow
    refine ⟨u, s, ?_, hs0, hchain⟩
    rw [hx, CoreField.mul_comm (M.denom u) (M.eval u), mobius_eval_mul_denom M u hd]

/-- Theorem 3b: Under det(M) != 0 and NoPoleOnMu, the conjugated chain witness (u, s) is unique. -/
theorem conjugated_chain_unique_witness (M : Mobius F) (t : Nat) (x : F)
    (hdet : M.det ≠ 𝟘) (hnopole : NoPoleOnMu M t)
    {u1 u2 : F} {s1 s2 : Fin (t + 1) → F}
    (h1 : M.denom u1 ⊠ x = (M.a ⊠ u1) ⊞ M.b ∧ s1 0 = u1 ∧ sqChain t s1)
    (h2 : M.denom u2 ⊠ x = (M.a ⊠ u2) ⊞ M.b ∧ s2 0 = u2 ∧ sqChain t s2) :
    u1 = u2 ∧ s1 = s2 := by
  have hpow1 : fpow u1 (2 ^ t) = 𝟙 := (sqChain_iff_pow_eq_one t u1).mp ⟨s1, h1.2.1, h1.2.2⟩
  have hpow2 : fpow u2 (2 ^ t) = 𝟙 := (sqChain_iff_pow_eq_one t u2).mp ⟨s2, h2.2.1, h2.2.2⟩
  have hd1 : M.denom u1 ≠ 𝟘 := hnopole u1 hpow1
  have hd2 : M.denom u2 ≠ 𝟘 := hnopole u2 hpow2
  have hx1 : x = M.eval u1 := by
    apply mul_left_cancel hd1
    rw [h1.1, CoreField.mul_comm (M.denom u1) (M.eval u1), mobius_eval_mul_denom M u1 hd1]
  have hx2 : x = M.eval u2 := by
    apply mul_left_cancel hd2
    rw [h2.1, CoreField.mul_comm (M.denom u2) (M.eval u2), mobius_eval_mul_denom M u2 hd2]
  have hu : u1 = u2 := mobius_inj M hdet hd1 hd2 (hx1.symm.trans hx2)
  have hs : s1 = s2 := sqChain_unique h1.2.2 h2.2.2 (h1.2.1.trans (hu.trans h2.2.1.symm))
  exact ⟨hu, hs⟩

end ConjugatedSquaringChain

end MobiusTower

#print axioms MobiusTower.mobius_inv_left
#print axioms MobiusTower.mobius_inv_right
#print axioms MobiusTower.mobius_inj
#print axioms MobiusTower.sqChain_iff_pow_eq_one
#print axioms MobiusTower.conjugated_chain_iff_membership
#print axioms MobiusTower.conjugated_chain_unique_witness
