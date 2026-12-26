/-!
# Commutative Class-Group Isogeny Actions (CSIDH / CRS), Dihedral Hidden-Shift,
# and the Prime-Order Ordinary E(F_p) ECDLP Triple Obstruction

Zero-dependency core Lean 4 (v4.34.1) formalization for Wave 90D
(`PRIME-COMMUTATIVE-ISOGENY-CSIDH-HIDDEN-SHIFT-VS-ECDLP-20261225`, `EXP-PCSH-001`).

All theorems are completely constructive, zero-dependency, and rely only on standard core Lean 4 logic.
-/

namespace CsidhHiddenShiftIsogenyWall

-- ============================================================================
-- Section 1: Commutative Group Actions & Free Transitive Torsors
-- ============================================================================

structure CommIntAction (X : Type) where
  act : Int → X → X
  act_zero : ∀ x : X, act 0 x = x
  act_add : ∀ a b : Int, ∀ x : X, act (a + b) x = act a (act b x)

structure FreeTransitiveTorsor (X : Type) extends CommIntAction X where
  free : ∀ a b : Int, ∀ x : X, act a x = act b x → a = b
  transitive : ∀ x y : X, ∃ s : Int, act s x = y

theorem comm_action_comm {X : Type} (A : CommIntAction X) (a b : Int) (x : X) :
    A.act a (A.act b x) = A.act b (A.act a x) := by
  rw [← A.act_add, ← A.act_add, Int.add_comm]

theorem comm_action_assoc {X : Type} (A : CommIntAction X) (a b c : Int) (x : X) :
    A.act (a + b + c) x = A.act a (A.act b (A.act c x)) := by
  rw [A.act_add, A.act_add]

theorem comm_action_neg_cancel_left {X : Type} (A : CommIntAction X) (a : Int) (x : X) :
    A.act (-a) (A.act a x) = x := by
  rw [← A.act_add, Int.add_left_neg, A.act_zero]

theorem comm_action_neg_cancel_right {X : Type} (A : CommIntAction X) (a : Int) (x : X) :
    A.act a (A.act (-a) x) = x := by
  rw [← A.act_add, Int.add_right_neg, A.act_zero]

theorem comm_action_sub {X : Type} (A : CommIntAction X) (a b : Int) (x : X) :
    A.act (a - b) x = A.act a (A.act (-b) x) := by
  rw [Int.sub_eq_add_neg, A.act_add]

theorem comm_action_injective_point {X : Type} (A : CommIntAction X) (a : Int) {x y : X}
    (h : A.act a x = A.act a y) : x = y := by
  have h1 := congrArg (A.act (-a)) h
  rw [comm_action_neg_cancel_left, comm_action_neg_cancel_left] at h1
  exact h1

theorem comm_action_eq_iff_zero_shift {X : Type} (A : CommIntAction X) (a b : Int) (x : X) :
    A.act a x = A.act b x ↔ A.act (a - b) x = x := by
  constructor
  · intro h
    have h1 := congrArg (A.act (-b)) h
    rw [← A.act_add, ← A.act_add, Int.add_left_neg, A.act_zero, Int.add_comm] at h1
    rw [Int.sub_eq_add_neg]
    exact h1
  · intro h
    have h1 := congrArg (A.act b) h
    rw [← A.act_add, Int.sub_eq_add_neg, Int.add_comm a (-b), ← Int.add_assoc,
        Int.add_right_neg, Int.zero_add] at h1
    exact h1

theorem comm_action_swap_three {X : Type} (A : CommIntAction X) (a b c : Int) (x : X) :
    A.act a (A.act b (A.act c x)) = A.act c (A.act b (A.act a x)) := by
  rw [← A.act_add, ← A.act_add, ← A.act_add, ← A.act_add]
  have h : a + b + c = c + b + a := by omega
  rw [h]

theorem comm_action_zero_left_add {X : Type} (A : CommIntAction X) (a : Int) (x : X) :
    A.act (0 + a) x = A.act a x := by
  rw [Int.zero_add]

theorem comm_action_zero_right_add {X : Type} (A : CommIntAction X) (a : Int) (x : X) :
    A.act (a + 0) x = A.act a x := by
  rw [Int.add_zero]

theorem torsor_unique_shift {X : Type} (T : FreeTransitiveTorsor X) (x y : X) (s1 s2 : Int)
    (h1 : T.act s1 x = y) (h2 : T.act s2 x = y) : s1 = s2 := by
  apply T.free s1 s2 x
  rw [h1, h2]

theorem torsor_exists_unique_shift {X : Type} (T : FreeTransitiveTorsor X) (x y : X) :
    ∃ s : Int, T.act s x = y ∧ ∀ s' : Int, T.act s' x = y → s' = s := by
  obtain ⟨s, hs⟩ := T.transitive x y
  exact ⟨s, hs, fun s' hs' => torsor_unique_shift T x y s' s hs' hs⟩

theorem torsor_self_shift_zero {X : Type} (T : FreeTransitiveTorsor X) (x : X) (s : Int)
    (h : T.act s x = x) : s = 0 := by
  apply T.free s 0 x
  rw [h, T.act_zero]

theorem torsor_shift_compose {X : Type} (T : FreeTransitiveTorsor X) (x y z : X) (s1 s2 : Int)
    (h1 : T.act s1 x = y) (h2 : T.act s2 y = z) : T.act (s2 + s1) x = z := by
  rw [T.act_add, h1, h2]

theorem torsor_shift_antisym {X : Type} (T : FreeTransitiveTorsor X) (x y : X) (s1 s2 : Int)
    (h1 : T.act s1 x = y) (h2 : T.act s2 y = x) : s1 + s2 = 0 := by
  have hc : T.act (s2 + s1) x = x := torsor_shift_compose T x y x s1 s2 h1 h2
  have hz := torsor_self_shift_zero T x (s2 + s1) hc
  omega

theorem torsor_shift_neg {X : Type} (T : FreeTransitiveTorsor X) (x y : X) (s : Int)
    (h : T.act s x = y) : T.act (-s) y = x := by
  rw [← h, comm_action_neg_cancel_left]

-- Multi-prime exponent vector action (CSIDH ideal product action)
def vecAdd : List Int → List Int → List Int
  | [], ys => ys
  | xs, [] => xs
  | x :: xs, y :: ys => (x + y) :: vecAdd xs ys

def vecNeg : List Int → List Int
  | [] => []
  | x :: xs => (-x) :: vecNeg xs

def vecZero : Nat → List Int
  | 0 => []
  | n + 1 => 0 :: vecZero n

theorem vecAdd_comm : ∀ xs ys : List Int, vecAdd xs ys = vecAdd ys xs
  | [], [] => rfl
  | [], _ :: _ => rfl
  | _ :: _, [] => rfl
  | x :: xs, y :: ys => by
      simp only [vecAdd, Int.add_comm x y, vecAdd_comm xs ys]

theorem vecAdd_assoc : ∀ xs ys zs : List Int, vecAdd (vecAdd xs ys) zs = vecAdd xs (vecAdd ys zs)
  | [], ys, zs => by simp [vecAdd]
  | x :: xs, [], zs => by simp [vecAdd]
  | x :: xs, y :: ys, [] => by simp [vecAdd]
  | x :: xs, y :: ys, z :: zs => by
      simp only [vecAdd, Int.add_assoc, vecAdd_assoc xs ys zs]

theorem vecNeg_involutive : ∀ xs : List Int, vecNeg (vecNeg xs) = xs
  | [] => rfl
  | x :: xs => by simp only [vecNeg, Int.neg_neg, vecNeg_involutive xs]

theorem vecAdd_vecNeg_zero : ∀ xs : List Int, vecAdd xs (vecNeg xs) = vecZero xs.length
  | [] => rfl
  | x :: xs => by
      simp only [vecNeg, vecAdd, List.length, vecZero, Int.add_right_neg, vecAdd_vecNeg_zero xs]

theorem vecNeg_vecAdd_zero : ∀ xs : List Int, vecAdd (vecNeg xs) xs = vecZero xs.length
  | [] => rfl
  | x :: xs => by
      simp only [vecNeg, vecAdd, List.length, vecZero, Int.add_left_neg, vecNeg_vecAdd_zero xs]

theorem vecAdd_vecZero_right : ∀ xs : List Int, vecAdd xs (vecZero xs.length) = xs
  | [] => rfl
  | x :: xs => by
      simp only [List.length, vecZero, vecAdd, Int.add_zero, vecAdd_vecZero_right xs]

-- ============================================================================
-- Section 2: Montgomery Twist Involution (A |-> -A mod p) & Dihedral Hidden-Shift
-- ============================================================================

def modNeg (p a : Nat) : Nat := (p - a % p) % p

theorem modNeg_zero (p : Nat) : modNeg p 0 = 0 := by
  simp [modNeg]

theorem modNeg_lt {p : Nat} (hp : 0 < p) (a : Nat) : modNeg p a < p :=
  Nat.mod_lt _ hp

theorem modNeg_mod_left (p a : Nat) : modNeg p (a % p) = modNeg p a := by
  simp [modNeg]

theorem modNeg_eq_zero_iff {p : Nat} (hp : 0 < p) (a : Nat) :
    modNeg p a = 0 ↔ a % p = 0 := by
  unfold modNeg
  have hlt : a % p < p := Nat.mod_lt a hp
  constructor
  · intro h
    by_cases hz : a % p = 0
    · exact hz
    · have h1 : 0 < p - a % p := by omega
      have h2 : p - a % p < p := by omega
      rw [Nat.mod_eq_of_lt h2] at h
      omega
  · intro h
    rw [h]
    simp

theorem modNeg_modNeg {p : Nat} (hp : 0 < p) (a : Nat) :
    modNeg p (modNeg p a) = a % p := by
  unfold modNeg
  have hlt : a % p < p := Nat.mod_lt a hp
  by_cases hz : a % p = 0
  · simp [hz]
  · have h1 : p - a % p < p := by omega
    rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h1]
    have h2 : p - (p - a % p) = a % p := by omega
    rw [h2, Nat.mod_eq_of_lt hlt]

theorem modNeg_involutive_lt {p a : Nat} (ha : a < p) :
    modNeg p (modNeg p a) = a := by
  have hp : 0 < p := by omega
  rw [modNeg_modNeg hp, Nat.mod_eq_of_lt ha]

theorem modNeg_add_self {p : Nat} (hp : 0 < p) (a : Nat) :
    (a + modNeg p a) % p = 0 := by
  unfold modNeg
  have hlt : a % p < p := Nat.mod_lt a hp
  by_cases hz : a % p = 0
  · rw [Nat.add_mod, hz]
    simp
  · have h1 : p - a % p < p := by omega
    rw [Nat.mod_eq_of_lt h1, Nat.add_mod, Nat.mod_eq_of_lt h1]
    have h2 : a % p + (p - a % p) = p := by omega
    rw [h2, Nat.mod_self]

theorem add_modNeg_self {p : Nat} (hp : 0 < p) (a : Nat) :
    (modNeg p a + a) % p = 0 := by
  rw [Nat.add_comm]
  exact modNeg_add_self hp a

theorem modNeg_fixed_zero_of_odd {p a : Nat} (hodd : p % 2 = 1) (ha : a < p)
    (hfix : modNeg p a = a) : a = 0 := by
  have hp : 0 < p := by omega
  unfold modNeg at hfix
  rw [Nat.mod_eq_of_lt ha] at hfix
  by_cases hz : a = 0
  · exact hz
  · have h1 : p - a < p := by omega
    rw [Nat.mod_eq_of_lt h1] at hfix
    omega

theorem modNeg_injective_lt {p a b : Nat} (ha : a < p) (hb : b < p)
    (h : modNeg p a = modNeg p b) : a = b := by
  have h1 := congrArg (modNeg p) h
  rw [modNeg_involutive_lt ha, modNeg_involutive_lt hb] at h1
  exact h1

-- Dihedral Group D_infinity = Z \rtimes {+1, -1} (modeling CSIDH shift + twist A |-> -A)
structure DihedralElem where
  refl : Bool
  shift : Int
  deriving DecidableEq

def dihOne : DihedralElem := ⟨false, 0⟩

def dihMul (x y : DihedralElem) : DihedralElem :=
  match x.refl with
  | false => ⟨y.refl, x.shift + y.shift⟩
  | true => ⟨!y.refl, x.shift - y.shift⟩

def dihInv (x : DihedralElem) : DihedralElem :=
  match x.refl with
  | false => ⟨false, -x.shift⟩
  | true => ⟨true, x.shift⟩

theorem dih_one_mul (x : DihedralElem) : dihMul dihOne x = x := by
  cases x with
  | mk r s => simp [dihMul, dihOne]

theorem dih_mul_one (x : DihedralElem) : dihMul x dihOne = x := by
  cases x with
  | mk r s =>
    cases r <;> simp [dihMul, dihOne]

theorem dih_mul_assoc (x y z : DihedralElem) :
    dihMul (dihMul x y) z = dihMul x (dihMul y z) := by
  cases x with | mk rx sx =>
  cases y with | mk ry sy =>
  cases z with | mk rz sz =>
  cases rx <;> cases ry <;> cases rz <;> simp [dihMul] <;> omega

theorem dih_mul_inv (x : DihedralElem) : dihMul x (dihInv x) = dihOne := by
  cases x with
  | mk r s =>
    cases r <;> simp [dihMul, dihInv, dihOne] <;> omega

theorem dih_inv_mul (x : DihedralElem) : dihMul (dihInv x) x = dihOne := by
  cases x with
  | mk r s =>
    cases r <;> simp [dihMul, dihInv, dihOne] <;> omega

theorem dih_reflection_sq (s : Int) :
    dihMul ⟨true, s⟩ ⟨true, s⟩ = dihOne := by
  simp [dihMul, dihOne]

theorem dih_conjugation_inverts_shift (a : Int) :
    dihMul (dihMul ⟨true, 0⟩ ⟨false, a⟩) ⟨true, 0⟩ = ⟨false, -a⟩ := by
  simp [dihMul]

-- Dihedral Hidden-Shift Oracle Equations on a Free Transitive Torsor with Twist Involution
structure TwistedTorsor (X : Type) extends FreeTransitiveTorsor X where
  base : X
  twist : X → X
  twist_invol : ∀ x : X, twist (twist x) = x
  twist_base : twist base = base
  twist_act : ∀ a : Int, twist (act a base) = act (-a) base

def hsF0 {X : Type} (T : TwistedTorsor X) (x : Int) : X := T.act x T.base
def hsF1 {X : Type} (T : TwistedTorsor X) (s x : Int) : X := T.act x (T.act s T.base)

theorem hidden_shift_relation {X : Type} (T : TwistedTorsor X) (s x : Int) :
    hsF1 T s x = hsF0 T (x + s) := by
  simp [hsF0, hsF1, T.act_add]

theorem hidden_shift_neg_query {X : Type} (T : TwistedTorsor X) (s x : Int) :
    hsF1 T s (-x) = hsF0 T (s - x) := by
  rw [hidden_shift_relation]
  have h : -x + s = s - x := by omega
  rw [h]

theorem hidden_shift_twist_f0 {X : Type} (T : TwistedTorsor X) (x : Int) :
    T.twist (hsF0 T x) = hsF0 T (-x) := by
  simp [hsF0, T.twist_act]

theorem hidden_shift_twist_f1 {X : Type} (T : TwistedTorsor X) (s x : Int) :
    T.twist (hsF1 T s x) = hsF0 T (-(x + s)) := by
  rw [hidden_shift_relation, hidden_shift_twist_f0]

theorem hidden_shift_direct_claw_recovers_s {X : Type} (T : TwistedTorsor X) (s a b : Int)
    (h : hsF0 T a = hsF1 T s b) : a - b = s := by
  rw [hidden_shift_relation] at h
  have heq := T.free a (b + s) T.base h
  omega

theorem hidden_shift_twist_claw_recovers_s {X : Type} (T : TwistedTorsor X) (s a b : Int)
    (h : hsF0 T a = T.twist (hsF1 T s b)) : -a - b = s := by
  rw [hidden_shift_twist_f1] at h
  have heq := T.free a (-(b + s)) T.base h
  omega

-- ============================================================================
-- Section 3: CSIDH Smooth-Order Divisibility vs Prime-Order E(F_p) Zero ell-Torsion
-- ============================================================================

def listProd : List Nat → Nat
  | [] => 1
  | x :: xs => x * listProd xs

theorem listProd_pos_of_pos : ∀ xs : List Nat, (∀ x ∈ xs, 0 < x) → 0 < listProd xs
  | [], _ => by simp [listProd]
  | x :: xs, h => by
      simp only [listProd]
      have hx : 0 < x := h x (List.Mem.head _)
      have hxs : 0 < listProd xs := listProd_pos_of_pos xs (fun y hy => h y (List.Mem.tail _ hy))
      exact Nat.mul_pos hx hxs

theorem dvd_listProd_of_mem : ∀ {xs : List Nat} {ell : Nat}, ell ∈ xs → ell ∣ listProd xs
  | _ :: xs, ell, List.Mem.head _ => ⟨listProd xs, rfl⟩
  | x :: xs, ell, List.Mem.tail _ hmem => by
      obtain ⟨k, hk⟩ := dvd_listProd_of_mem hmem
      refine ⟨x * k, ?_⟩
      simp only [listProd, hk]
      rw [← Nat.mul_assoc, Nat.mul_comm x ell, Nat.mul_assoc]

theorem csidh_order_dvd_four (c : Nat) (ells : List Nat) :
    4 ∣ 4 * c * listProd ells := by
  refine ⟨c * listProd ells, ?_⟩
  rw [Nat.mul_assoc]

theorem csidh_order_dvd_ell (c : Nat) (ells : List Nat) {ell : Nat} (hmem : ell ∈ ells) :
    ell ∣ 4 * c * listProd ells := by
  obtain ⟨k, hk⟩ := dvd_listProd_of_mem hmem
  refine ⟨4 * c * k, ?_⟩
  rw [hk, ← Nat.mul_assoc, Nat.mul_comm (4 * c) ell, Nat.mul_assoc]

theorem csidh_prime_mod_four {p m : Nat} (_hm : 1 ≤ m) (hp : p + 1 = 4 * m) :
    p % 4 = 3 := by
  omega

theorem csidh_cofactor_exact {n ell : Nat} (hdvd : ell ∣ n) :
    ell * (n / ell) = n :=
  Nat.mul_div_cancel' hdvd

theorem csidh_nonzero_ell_torsion_exists {n ell : Nat} (hell : 1 < ell) (hdvd : ell ∣ n)
    (hn : 0 < n) :
    ∃ x : Nat, 0 < x ∧ x < n ∧ (ell * x) % n = 0 := by
  refine ⟨n / ell, ?_, ?_, ?_⟩
  · obtain ⟨k, hk⟩ := hdvd
    have hk_pos : 0 < k := by
      cases k with
      | zero => simp at hk; omega
      | succ _ => exact Nat.succ_pos _
    rw [hk, Nat.mul_div_cancel_left k (by omega)]
    exact hk_pos
  · exact Nat.div_lt_self hn hell
  · rw [Nat.mul_div_cancel' hdvd, Nat.mod_self]

-- Prime-order E(F_p) zero rational ell-torsion rigidity
def IsPrimeNat (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

theorem prime_ge_two {n : Nat} (hn : IsPrimeNat n) : 2 ≤ n := hn.1

theorem prime_pos {n : Nat} (hn : IsPrimeNat n) : 0 < n := by
  have := hn.1; omega

theorem prime_not_dvd_of_lt {n ell : Nat} (hn : IsPrimeNat n) (h1 : 1 < ell) (h2 : ell < n) :
    ¬ (ell ∣ n) := by
  intro hdvd
  rcases hn.2 ell hdvd with rfl | rfl <;> omega

theorem prime_gcd_eq_one_of_lt {n ell : Nat} (hn : IsPrimeNat n) (h1 : 1 ≤ ell) (h2 : ell < n) :
    Nat.gcd ell n = 1 := by
  have hdvd_n : Nat.gcd ell n ∣ n := Nat.gcd_dvd_right ell n
  have hdvd_l : Nat.gcd ell n ∣ ell := Nat.gcd_dvd_left ell n
  rcases hn.2 (Nat.gcd ell n) hdvd_n with heq | heq
  · exact heq
  · have hle : Nat.gcd ell n ≤ ell := Nat.le_of_dvd (by omega) hdvd_l
    omega

theorem gcd_one_dvd_right {a b c : Nat} (hg : Nat.gcd a b = 1) (hdvd : b ∣ a * c) :
    b ∣ c := by
  have hcop : Nat.Coprime b a := by
    unfold Nat.Coprime
    rw [Nat.gcd_comm]
    exact hg
  exact hcop.dvd_of_dvd_mul_left hdvd

theorem coprime_kill_torsion {n ell x : Nat} (hg : Nat.gcd ell n = 1)
    (hzero : (ell * x) % n = 0) : x % n = 0 := by
  have hdvd : n ∣ ell * x := Nat.dvd_of_mod_eq_zero hzero
  have hdvd_x : n ∣ x := gcd_one_dvd_right hg hdvd
  exact Nat.mod_eq_zero_of_dvd hdvd_x

theorem prime_order_zero_ell_torsion {n ell x : Nat} (hn : IsPrimeNat n)
    (h1 : 1 ≤ ell) (h2 : ell < n) (hzero : (ell * x) % n = 0) : x % n = 0 :=
  coprime_kill_torsion (prime_gcd_eq_one_of_lt hn h1 h2) hzero

theorem prime_order_no_nontrivial_ell_torsion {n ell : Nat} (hn : IsPrimeNat n)
    (h1 : 1 ≤ ell) (h2 : ell < n) :
    ¬ ∃ x : Nat, 0 < x ∧ x < n ∧ (ell * x) % n = 0 := by
  rintro ⟨x, hpos, hlt, hz⟩
  have h0 := prime_order_zero_ell_torsion hn h1 h2 hz
  rw [Nat.mod_eq_of_lt hlt] at h0
  omega

theorem prime_order_ell_mul_inj {n ell x y : Nat} (hn : IsPrimeNat n)
    (h1 : 1 ≤ ell) (h2 : ell < n) (hx : x < n) (hy : y < n)
    (heq : (ell * x) % n = (ell * y) % n) : x = y := by
  have hmod_cancel : ∀ a b : Nat, (a + b) % n = a % n → b % n = 0 := by
    intro a b hab
    have h1 := Nat.add_mod a b n
    rw [hab] at h1
    have ha : a % n < n := Nat.mod_lt a (prime_pos hn)
    have hb : b % n < n := Nat.mod_lt b (prime_pos hn)
    by_cases hsum : a % n + b % n < n
    · rw [Nat.mod_eq_of_lt hsum] at h1; omega
    · have hlt2 : a % n + b % n - n < n := by omega
      have hmod2 : (a % n + b % n) % n = a % n + b % n - n := by
        rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt hlt2]
      rw [hmod2] at h1; omega
  by_cases hxy : x ≤ y
  · have hdiff : (ell * (y - x)) % n = 0 := by
      have hmul : ell * y = ell * x + ell * (y - x) := by
        rw [← Nat.mul_add, Nat.add_sub_of_le hxy]
      have hsub : (ell * x + ell * (y - x)) % n = (ell * x) % n := by
        rw [← hmul, heq]
      exact hmod_cancel (ell * x) (ell * (y - x)) hsub
    have hz := prime_order_zero_ell_torsion hn h1 h2 hdiff
    have hlt : y - x < n := by omega
    rw [Nat.mod_eq_of_lt hlt] at hz
    omega
  · have hyx : y ≤ x := by omega
    have hdiff : (ell * (x - y)) % n = 0 := by
      have hmul : ell * x = ell * y + ell * (x - y) := by
        rw [← Nat.mul_add, Nat.add_sub_of_le hyx]
      have hsub : (ell * y + ell * (x - y)) % n = (ell * y) % n := by
        rw [← hmul, heq]
      exact hmod_cancel (ell * y) (ell * (x - y)) hsub
    have hz := prime_order_zero_ell_torsion hn h1 h2 hdiff
    have hlt : x - y < n := by omega
    rw [Nat.mod_eq_of_lt hlt] at hz
    omega

theorem prime_gt13_zero_2_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (2 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem prime_gt13_zero_3_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (3 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem prime_gt13_zero_5_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (5 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem prime_gt13_zero_7_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (7 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem prime_gt13_zero_11_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (11 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem prime_gt13_zero_13_torsion {n x : Nat} (hn : IsPrimeNat n) (h13 : 13 < n)
    (hz : (13 * x) % n = 0) : x % n = 0 :=
  prime_order_zero_ell_torsion hn (by omega) (by omega) hz

theorem csidh_vs_prime_torsion_dichotomy {n_csidh n_cold ell : Nat}
    (hell : 1 < ell) (hcs : ell ∣ n_csidh) (hpos : 0 < n_csidh)
    (hcold : IsPrimeNat n_cold) (hlt : ell < n_cold) :
    (∃ x : Nat, 0 < x ∧ x < n_csidh ∧ (ell * x) % n_csidh = 0) ∧
    (¬ ∃ y : Nat, 0 < y ∧ y < n_cold ∧ (ell * y) % n_cold = 0) :=
  ⟨csidh_nonzero_ell_torsion_exists hell hcs hpos,
   prime_order_no_nontrivial_ell_torsion hcold (by omega) hlt⟩

-- ============================================================================
-- Section 4: Smooth-Norm Splitting a^2 + p b^2 = prod ell_i^{e_i} & Cl(-4p)
-- ============================================================================

theorem int_sq_diff_factor (a b : Int) :
    (a + b) * (a - b) = a * a - b * b := by
  have h1 : (a + b) * (a - b) = a * a - a * b + (b * a - b * b) := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub]
  rw [h1, Int.mul_comm b a]
  omega

theorem int_norm_plus_diff_eq (a b p : Int) :
    (a * a + p * (b * b)) - (a + b) * (a - b) = (p + 1) * (b * b) := by
  rw [int_sq_diff_factor]
  have h : (p + 1) * (b * b) = p * (b * b) + b * b := by
    rw [Int.add_mul, Int.one_mul]
  omega

theorem int_csidh_norm_dvd_sum_diff {ell p a b : Int}
    (hp : ell ∣ (p + 1)) (hnorm : ell ∣ (a * a + p * (b * b))) :
    ell ∣ (a + b) * (a - b) := by
  obtain ⟨k1, hk1⟩ := hp
  obtain ⟨k2, hk2⟩ := hnorm
  have hdiff := int_norm_plus_diff_eq a b p
  refine ⟨k2 - k1 * (b * b), ?_⟩
  have h1 : ell * (k2 - k1 * (b * b)) = ell * k2 - (ell * k1) * (b * b) := by
    rw [Int.mul_sub, Int.mul_assoc]
  rw [h1, ← hk1, ← hk2]
  omega

theorem int_dvd_sum_and_diff_implies_dvd_two_a {ell a b : Int}
    (h1 : ell ∣ (a + b)) (h2 : ell ∣ (a - b)) : ell ∣ (2 * a) := by
  obtain ⟨k1, hk1⟩ := h1
  obtain ⟨k2, hk2⟩ := h2
  refine ⟨k1 + k2, ?_⟩
  rw [Int.mul_add, ← hk1, ← hk2]
  omega

theorem int_dvd_sum_and_diff_implies_dvd_two_b {ell a b : Int}
    (h1 : ell ∣ (a + b)) (h2 : ell ∣ (a - b)) : ell ∣ (2 * b) := by
  obtain ⟨k1, hk1⟩ := h1
  obtain ⟨k2, hk2⟩ := h2
  refine ⟨k1 - k2, ?_⟩
  rw [Int.mul_sub, ← hk1, ← hk2]
  omega

theorem odd_prime_gcd_two_eq_one {ell : Nat} (hp : IsPrimeNat ell) (hodd : ell % 2 = 1) :
    Nat.gcd 2 ell = 1 := by
  have h2 : 2 < ell := by
    have := hp.1
    omega
  exact prime_gcd_eq_one_of_lt hp (by omega) h2

theorem odd_prime_coprime_no_both_sum_diff {ell a b : Nat}
    (hp : IsPrimeNat ell) (hodd : ell % 2 = 1) (hcop : Nat.gcd a b = 1)
    (hsum : ell ∣ (a + b)) (hdiff : (ell : Int) ∣ ((a : Int) - (b : Int))) : False := by
  have hsum_i : (ell : Int) ∣ ((a : Int) + (b : Int)) := by
    obtain ⟨k, hk⟩ := hsum
    exact ⟨(k : Int), by omega⟩
  have h2a_i := int_dvd_sum_and_diff_implies_dvd_two_a hsum_i hdiff
  have h2b_i := int_dvd_sum_and_diff_implies_dvd_two_b hsum_i hdiff
  have h2a : ell ∣ 2 * a := by
    obtain ⟨k, hk⟩ := h2a_i
    have hnat : (ell : Int).natAbs ∣ (2 * (a : Int)).natAbs := Int.natAbs_dvd_natAbs.mpr ⟨k, hk⟩
    have hcast : (2 * (a : Int)).natAbs = 2 * a := by
      have : (2 : Int) * (a : Int) = ((2 * a : Nat) : Int) := by omega
      rw [this, Int.natAbs_natCast]
    rw [Int.natAbs_natCast, hcast] at hnat
    exact hnat
  have h2b : ell ∣ 2 * b := by
    obtain ⟨k, hk⟩ := h2b_i
    have hnat : (ell : Int).natAbs ∣ (2 * (b : Int)).natAbs := Int.natAbs_dvd_natAbs.mpr ⟨k, hk⟩
    have hcast : (2 * (b : Int)).natAbs = 2 * b := by
      have : (2 : Int) * (b : Int) = ((2 * b : Nat) : Int) := by omega
      rw [this, Int.natAbs_natCast]
    rw [Int.natAbs_natCast, hcast] at hnat
    exact hnat
  have hg2 : Nat.gcd 2 ell = 1 := odd_prime_gcd_two_eq_one hp hodd
  have ha : ell ∣ a := gcd_one_dvd_right hg2 h2a
  have hb : ell ∣ b := gcd_one_dvd_right hg2 h2b
  have hgab : ell ∣ Nat.gcd a b := Nat.dvd_gcd ha hb
  rw [hcop] at hgab
  have hle : ell ≤ 1 := Nat.le_of_dvd (by omega) hgab
  have hge := hp.1
  omega

theorem csidh_qform_disc_exact {p ell : Nat} (hdvd : ell ∣ (p + 1)) :
    (2 : Int) * 2 - 4 * (ell : Int) * (((p + 1) / ell : Nat) : Int) = -4 * (p : Int) := by
  have hmul : ell * ((p + 1) / ell) = p + 1 := Nat.mul_div_cancel' hdvd
  have hmul_i : (ell : Int) * (((p + 1) / ell : Nat) : Int) = (p : Int) + 1 := by
    exact_mod_cast hmul
  rw [Int.mul_assoc, hmul_i]
  omega

theorem qform_disc_invariant_under_neg_b (a b c : Int) :
    (-b) * (-b) - 4 * a * c = b * b - 4 * a * c := by
  simp [Int.neg_mul, Int.mul_neg]

theorem norm_pos_of_b_pos {p a b : Nat} (hp : 0 < p) (hb : 0 < b) :
    0 < a * a + p * (b * b) := by
  have hb2 : 0 < b * b := Nat.mul_pos hb hb
  have hpb : 0 < p * (b * b) := Nat.mul_pos hp hb2
  omega

theorem norm_ge_p_of_b_pos {p a b : Nat} (hb : 1 ≤ b) :
    p ≤ a * a + p * (b * b) := by
  have hb2 : 1 ≤ b * b := Nat.mul_le_mul hb hb
  have hpb : p * 1 ≤ p * (b * b) := Nat.mul_le_mul_left p hb2
  omega

theorem norm_trivial_when_b_zero (a p : Nat) :
    a * a + p * (0 * 0) = a * a := by
  simp

theorem norm_mul_brahmagupta (a1 b1 a2 b2 p : Int) :
    (a1 * a1 + p * (b1 * b1)) * (a2 * a2 + p * (b2 * b2)) =
    (a1 * a2 - p * b1 * b2) * (a1 * a2 - p * b1 * b2) +
    p * ((a1 * b2 + b1 * a2) * (a1 * b2 + b1 * a2)) := by
  have h1 : (a1 * a1 + p * (b1 * b1)) * (a2 * a2 + p * (b2 * b2)) =
      a1 * a1 * (a2 * a2) + a1 * a1 * (p * (b2 * b2)) +
      (p * (b1 * b1) * (a2 * a2) + p * (b1 * b1) * (p * (b2 * b2))) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
  have h2 : (a1 * a2 - p * b1 * b2) * (a1 * a2 - p * b1 * b2) =
      a1 * a2 * (a1 * a2) - a1 * a2 * (p * b1 * b2) -
      (p * b1 * b2 * (a1 * a2) - p * b1 * b2 * (p * b1 * b2)) := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
  have h3 : (a1 * b2 + b1 * a2) * (a1 * b2 + b1 * a2) =
      a1 * b2 * (a1 * b2) + a1 * b2 * (b1 * a2) +
      (b1 * a2 * (a1 * b2) + b1 * a2 * (b1 * a2)) := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
  rw [h1, h2, h3, Int.mul_add, Int.mul_add, Int.mul_add]
  have c1 : a1 * a1 * (a2 * a2) = a1 * a2 * (a1 * a2) := by
    simp only [Int.mul_assoc]; rw [Int.mul_left_comm a1 a2 a2]
  have c2 : a1 * a1 * (p * (b2 * b2)) = p * (a1 * b2 * (a1 * b2)) := by
    simp only [Int.mul_comm, Int.mul_left_comm]
  have c3 : p * (b1 * b1) * (a2 * a2) = p * (b1 * a2 * (b1 * a2)) := by
    simp only [Int.mul_comm, Int.mul_left_comm]
  have c4 : p * (b1 * b1) * (p * (b2 * b2)) = p * b1 * b2 * (p * b1 * b2) := by
    simp only [Int.mul_comm, Int.mul_left_comm]
  have c5 : a1 * a2 * (p * b1 * b2) = p * (a1 * b2 * (b1 * a2)) := by
    simp only [Int.mul_comm, Int.mul_left_comm]
  have c6 : p * b1 * b2 * (a1 * a2) = p * (b1 * a2 * (a1 * b2)) := by
    simp only [Int.mul_comm, Int.mul_left_comm]
  omega

theorem norm_mod_ell_zero_of_dvd {a b p ell : Nat} (hdvd : ell ∣ (a * a + p * (b * b))) :
    (a * a + p * (b * b)) % ell = 0 :=
  Nat.mod_eq_zero_of_dvd hdvd

-- ============================================================================
-- Section 5: Group Homomorphism & Inductive Isogeny Scalar k-Invariance
-- ============================================================================

structure AbelianGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ x y z : G, add (add x y) z = add x (add y z)
  add_comm : ∀ x y : G, add x y = add y x
  zero_add : ∀ x : G, add zero x = x
  add_zero : ∀ x : G, add x zero = x
  add_neg : ∀ x : G, add x (neg x) = zero

def smul {G : Type} (grp : AbelianGroup G) : Nat → G → G
  | 0, _ => grp.zero
  | k + 1, x => grp.add x (smul grp k x)

def zsmul {G : Type} (grp : AbelianGroup G) : Int → G → G
  | Int.ofNat n, x => smul grp n x
  | Int.negSucc n, x => grp.neg (smul grp (n + 1) x)

structure IsogenyHom {G H : Type} (g1 : AbelianGroup G) (g2 : AbelianGroup H) where
  fn : G → H
  map_zero : fn g1.zero = g2.zero
  map_add : ∀ x y : G, fn (g1.add x y) = g2.add (fn x) (fn y)

theorem smul_zero {G : Type} (grp : AbelianGroup G) (x : G) :
    smul grp 0 x = grp.zero := rfl

theorem smul_one {G : Type} (grp : AbelianGroup G) (x : G) :
    smul grp 1 x = x := by
  simp [smul, grp.add_zero]

theorem smul_two {G : Type} (grp : AbelianGroup G) (x : G) :
    smul grp 2 x = grp.add x x := by
  simp [smul, grp.add_zero]

theorem smul_zero_pt {G : Type} (grp : AbelianGroup G) : ∀ k : Nat, smul grp k grp.zero = grp.zero
  | 0 => rfl
  | k + 1 => by simp [smul, grp.zero_add, smul_zero_pt grp k]

theorem smul_add {G : Type} (grp : AbelianGroup G) (x : G) :
    ∀ m n : Nat, smul grp (m + n) x = grp.add (smul grp m x) (smul grp n x)
  | 0, n => by simp [smul, grp.zero_add]
  | m + 1, n => by
      have h : m + 1 + n = (m + n) + 1 := by omega
      rw [h]
      simp only [smul, smul_add grp x m n, grp.add_assoc]

theorem smul_mul {G : Type} (grp : AbelianGroup G) (x : G) :
    ∀ m n : Nat, smul grp (m * n) x = smul grp m (smul grp n x)
  | 0, _ => by simp [smul]
  | m + 1, n => by
      rw [Nat.succ_mul, Nat.add_comm, smul_add, smul_mul grp x m n]
      rfl

theorem smul_comm_mul {G : Type} (grp : AbelianGroup G) (x : G) (m n : Nat) :
    smul grp m (smul grp n x) = smul grp n (smul grp m x) := by
  rw [← smul_mul, ← smul_mul, Nat.mul_comm]

theorem grp_neg_unique {G : Type} (grp : AbelianGroup G) {x y : G}
    (h : grp.add x y = grp.zero) : y = grp.neg x := by
  have h1 : grp.add (grp.neg x) (grp.add x y) = grp.add (grp.neg x) grp.zero :=
    congrArg (grp.add (grp.neg x)) h
  rw [← grp.add_assoc, grp.add_comm (grp.neg x) x, grp.add_neg, grp.zero_add, grp.add_zero] at h1
  exact h1

theorem isogeny_map_neg {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (x : G) : phi.fn (g1.neg x) = g2.neg (phi.fn x) := by
  apply grp_neg_unique g2
  rw [← phi.map_add, g1.add_neg, phi.map_zero]

/-- Fundamental Isogeny Scalar k-Invariance Theorem:
    Every elliptic-curve isogeny phi : E -> E' satisfies phi([k]G) = [k]phi(G) for ALL k : Nat. -/
theorem isogeny_map_smul {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (x : G) :
    ∀ k : Nat, phi.fn (smul g1 k x) = smul g2 k (phi.fn x)
  | 0 => phi.map_zero
  | k + 1 => by
      simp only [smul, phi.map_add, isogeny_map_smul phi x k]

theorem isogeny_map_zsmul {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (x : G) :
    ∀ k : Int, phi.fn (zsmul g1 k x) = zsmul g2 k (phi.fn x)
  | Int.ofNat n => isogeny_map_smul phi x n
  | Int.negSucc n => by
      simp only [zsmul, isogeny_map_neg, isogeny_map_smul]

def isogenyId {G : Type} (grp : AbelianGroup G) : IsogenyHom grp grp where
  fn := id
  map_zero := rfl
  map_add := fun _ _ => rfl

def isogenyComp {G H K : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H} {g3 : AbelianGroup K}
    (psi : IsogenyHom g2 g3) (phi : IsogenyHom g1 g2) : IsogenyHom g1 g3 where
  fn := fun x => psi.fn (phi.fn x)
  map_zero := by rw [phi.map_zero, psi.map_zero]
  map_add := fun x y => by rw [phi.map_add, psi.map_add]

theorem isogeny_comp_smul {G H K : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    {g3 : AbelianGroup K} (psi : IsogenyHom g2 g3) (phi : IsogenyHom g1 g2)
    (x : G) (k : Nat) :
    (isogenyComp psi phi).fn (smul g1 k x) = smul g3 k ((isogenyComp psi phi).fn x) :=
  isogeny_map_smul (isogenyComp psi phi) x k

theorem isogeny_preserves_order_annihilation {G H : Type} {g1 : AbelianGroup G}
    {g2 : AbelianGroup H} (phi : IsogenyHom g1 g2) (x : G) (n : Nat)
    (hord : smul g1 n x = g1.zero) : smul g2 n (phi.fn x) = g2.zero := by
  rw [← isogeny_map_smul, hord, phi.map_zero]

theorem isogeny_dlp_forward {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (G_pt Q_pt : G) (k : Nat)
    (h : Q_pt = smul g1 k G_pt) : phi.fn Q_pt = smul g2 k (phi.fn G_pt) := by
  rw [h, isogeny_map_smul]

theorem isogeny_dlp_equiv_of_injective {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (hinj : ∀ x y : G, phi.fn x = phi.fn y → x = y)
    (G_pt Q_pt : G) (k : Nat) :
    phi.fn Q_pt = smul g2 k (phi.fn G_pt) ↔ Q_pt = smul g1 k G_pt := by
  constructor
  · intro h
    rw [← isogeny_map_smul] at h
    exact hinj _ _ h
  · exact isogeny_dlp_forward phi G_pt Q_pt k

theorem isogeny_dual_smul {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (dual : IsogenyHom g2 g1) (deg : Nat)
    (hdual : ∀ x : G, dual.fn (phi.fn x) = smul g1 deg x) (x : G) (k : Nat) :
    dual.fn (phi.fn (smul g1 k x)) = smul g1 (deg * k) x := by
  rw [hdual, smul_mul]

theorem isogeny_dual_injective_of_coprime_order {G H : Type} {g1 : AbelianGroup G}
    {g2 : AbelianGroup H} (phi : IsogenyHom g1 g2) (dual : IsogenyHom g2 g1)
    (deg n : Nat) (hdual : ∀ x : G, dual.fn (phi.fn x) = smul g1 deg x)
    (hord : ∀ x : G, smul g1 n x = g1.zero)
    (inv_deg : Nat) (hinv : (inv_deg * deg) % n = 1)
    {x y : G} (heq : phi.fn x = phi.fn y) : x = y := by
  have h1 : dual.fn (phi.fn x) = dual.fn (phi.fn y) := congrArg dual.fn heq
  rw [hdual, hdual] at h1
  have h2 : smul g1 inv_deg (smul g1 deg x) = smul g1 inv_deg (smul g1 deg y) :=
    congrArg (smul g1 inv_deg) h1
  rw [← smul_mul, ← smul_mul] at h2
  have hmod : ∀ z : G, smul g1 (inv_deg * deg) z = z := by
    intro z
    have hdiv : inv_deg * deg = n * ((inv_deg * deg) / n) + (inv_deg * deg) % n :=
      (Nat.div_add_mod (inv_deg * deg) n).symm
    rw [hinv] at hdiv
    rw [hdiv, smul_add, smul_mul, smul_comm_mul, hord, smul_zero_pt, g1.zero_add, smul_one]
  rw [hmod x, hmod y] at h2
  exact h2

theorem isogeny_dlp_zero_bit_reduction {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (G_pt : G) (k1 k2 : Nat)
    (hinj : ∀ x y : G, phi.fn x = phi.fn y → x = y) :
    (smul g2 k1 (phi.fn G_pt) = smul g2 k2 (phi.fn G_pt)) ↔
    (smul g1 k1 G_pt = smul g1 k2 G_pt) := by
  rw [← isogeny_map_smul, ← isogeny_map_smul]
  exact ⟨fun h => hinj _ _ h, fun h => congrArg phi.fn h⟩

theorem isogeny_chain_two_k_invariant {G H K : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    {g3 : AbelianGroup K} (phi1 : IsogenyHom g1 g2) (phi2 : IsogenyHom g2 g3)
    (G_pt Q_pt : G) (k : Nat) (h : Q_pt = smul g1 k G_pt) :
    phi2.fn (phi1.fn Q_pt) = smul g3 k (phi2.fn (phi1.fn G_pt)) := by
  rw [h, isogeny_map_smul, isogeny_map_smul]

theorem isogeny_order_exact_of_injective {G H : Type} {g1 : AbelianGroup G} {g2 : AbelianGroup H}
    (phi : IsogenyHom g1 g2) (hinj : ∀ x y : G, phi.fn x = phi.fn y → x = y)
    (x : G) (k : Nat) :
    smul g2 k (phi.fn x) = g2.zero ↔ smul g1 k x = g1.zero := by
  rw [← isogeny_map_smul, ← phi.map_zero]
  exact ⟨fun h => hinj _ _ h, fun h => congrArg phi.fn h⟩

-- ============================================================================
-- Section 6: Hasse Discriminant Bound (4p - t^2 > 0) & CRS vs Cold Separation
-- ============================================================================

theorem hasse_disc_pos {p t : Nat} (h : t * t < 4 * p) : 0 < 4 * p - t * t := by
  omega

theorem hasse_disc_int_neg {p : Nat} {t : Int} (h : t * t < 4 * (p : Int)) :
    t * t - 4 * (p : Int) < 0 := by
  omega

theorem hasse_disc_supersingular (p : Nat) : 4 * p - 0 * 0 = 4 * p := by
  simp

theorem hasse_disc_le_4p (p t : Nat) : 4 * p - t * t ≤ 4 * p :=
  Nat.sub_le _ _

theorem hasse_disc_ge_3p_of_small_t {p t : Nat} (ht : t * t ≤ p) :
    3 * p ≤ 4 * p - t * t := by
  omega

theorem hasse_disc_ge_2p_of_moderate_t {p t : Nat} (ht : t * t ≤ 2 * p) :
    2 * p ≤ 4 * p - t * t := by
  omega

theorem hasse_disc_antitone_t {p t1 t2 : Nat} (hle : t1 ≤ t2) :
    4 * p - t2 * t2 ≤ 4 * p - t1 * t1 := by
  have hsq : t1 * t1 ≤ t2 * t2 := Nat.mul_le_mul hle hle
  omega

theorem order_plus_twist_order (p t : Int) :
    (p + 1 - t) + (p + 1 + t) = 2 * p + 2 := by
  omega

theorem order_minus_twist_order (p t : Int) :
    (p + 1 + t) - (p + 1 - t) = 2 * t := by
  omega

theorem order_mul_twist_order (p t : Int) :
    (p + 1 - t) * (p + 1 + t) = (p + 1) * (p + 1) - t * t := by
  have h := int_sq_diff_factor (p + 1) t
  rw [Int.mul_comm] at h
  exact h

theorem supersingular_twist_order_eq (p : Int) :
    (p + 1 - 0) = (p + 1 + 0) := by
  omega

theorem crs_disc_lt_p_of_small_ratio {d p : Nat} (h : 20 * d < p) : d < p := by
  omega

theorem crs_sqrt_h_le_sqrt_p {h p s_h s_p : Nat} (hh : s_h * s_h ≤ h)
    (hle : h ≤ p) (hp : p < (s_p + 1) * (s_p + 1)) : s_h ≤ s_p := by
  apply Nat.le_of_not_lt
  intro hgt
  have h1 : s_p + 1 ≤ s_h := by omega
  have h2 : (s_p + 1) * (s_p + 1) ≤ s_h * s_h := Nat.mul_le_mul h1 h1
  omega

theorem cold_disc_exceeds_crs_disc {p d_cold d_crs : Nat}
    (hcold : p ≤ d_cold) (hcrs : 50 * d_crs < p) : 50 * d_crs < d_cold := by
  omega

theorem crs_h_le_15_sqrt_le_3 {h s : Nat} (hh : h ≤ 15) (hs : s * s ≤ h) : s ≤ 3 := by
  apply Nat.le_of_not_lt
  intro hgt
  have h1 : 4 ≤ s := by omega
  have h2 : 16 ≤ s * s := Nat.mul_le_mul h1 h1
  omega

theorem hasse_disc_mod4_even_t {p t : Nat} (heven : t % 2 = 0) (_hlt : t * t < 4 * p) :
    (4 * p - t * t) % 4 = 0 := by
  obtain ⟨k, hk⟩ : ∃ k, t = 2 * k := ⟨t / 2, by omega⟩
  rw [hk]
  have h1 : 2 * k * (2 * k) = 4 * (k * k) := by
    have ha : 2 * k * (2 * k) = (2 * 2) * (k * k) := by
      simp only [Nat.mul_comm, Nat.mul_left_comm, Nat.mul_assoc]
    simpa using ha
  rw [h1]
  have h2 : 4 * p - 4 * (k * k) = 4 * (p - k * k) := by rw [← Nat.mul_sub]
  rw [h2]
  exact Nat.mul_mod_right 4 _

-- ============================================================================
-- Section 7: Generic Omega(sqrt(N)) Collision Wall & secp256k1 Certification
-- ============================================================================

theorem birthday_pair_bound (m : Nat) : m * (m - 1) ≤ m * m :=
  Nat.mul_le_mul_left m (Nat.sub_le m 1)

theorem birthday_pairs_lt_N {m N : Nat} (hm : m * m < N) : m * (m - 1) < N := by
  have := birthday_pair_bound m
  omega

theorem birthday_two_pairs_le_sq (m : Nat) : 2 * (m * (m - 1) / 2) ≤ m * m := by
  have h1 : 2 * (m * (m - 1) / 2) ≤ m * (m - 1) := Nat.mul_div_le (m * (m - 1)) 2
  have h2 := birthday_pair_bound m
  omega

theorem generic_sqrt_step_gap {m s N : Nat} (h : m * m < N) (hs : N ≤ s * s) : m < s := by
  apply Nat.lt_of_not_ge
  intro hge
  have h2 : s * s ≤ m * m := Nat.mul_le_mul hge hge
  omega

theorem quarter_exp_lt_half_exp {b : Nat} (hb : 4 ≤ b) : b / 4 < b / 2 := by
  omega

theorem csidh_mitm_beats_sqrt_p {q s : Nat} (hq : 2 ≤ q) (hqs : q * q = s) :
    q < s := by
  have h1 : 2 * q ≤ q * q := Nat.mul_le_mul_right q hq
  omega

theorem rho_w16_state_ram_constant (p_bits : Nat) :
    16 * p_bits + 4 * p_bits = 20 * p_bits := by
  omega

-- Concrete secp256k1 arithmetic certification (2^256 group order scale)
theorem secp256k1_half_bits : 256 / 2 = 128 := by decide

theorem secp256k1_quarter_bits : 256 / 4 = 64 := by decide

theorem secp256k1_sqrt_exact : (2 ^ 128) * (2 ^ 128) = 2 ^ 256 := by
  rw [← Nat.pow_add]

theorem secp256k1_fourth_root_exact : ((2 ^ 64) * (2 ^ 64)) * ((2 ^ 64) * (2 ^ 64)) = 2 ^ 256 := by
  rw [← Nat.pow_add, ← Nat.pow_add]

theorem secp256k1_csidh_vs_ecdlp_exp_gap :
    2 ^ 128 = (2 ^ 64) * (2 ^ 64) := by
  rw [← Nat.pow_add]

theorem secp256k1_2pow128_gt_10pow38 : 10 ^ 38 < 2 ^ 128 := by decide

-- Concrete secp256k1 prime order n coprimality with small CSIDH torsion primes
def secp256k1Order : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_gcd_2 : Nat.gcd 2 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_3 : Nat.gcd 3 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_5 : Nat.gcd 5 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_7 : Nat.gcd 7 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_11 : Nat.gcd 11 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_13 : Nat.gcd 13 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_17 : Nat.gcd 17 secp256k1Order = 1 := by decide
theorem secp256k1_gcd_19 : Nat.gcd 19 secp256k1Order = 1 := by decide

theorem secp256k1_zero_2_torsion {x : Nat} (hz : (2 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_2 hz

theorem secp256k1_zero_3_torsion {x : Nat} (hz : (3 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_3 hz

theorem secp256k1_zero_5_torsion {x : Nat} (hz : (5 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_5 hz

theorem secp256k1_zero_7_torsion {x : Nat} (hz : (7 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_7 hz

theorem secp256k1_zero_11_torsion {x : Nat} (hz : (11 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_11 hz

theorem secp256k1_zero_13_torsion {x : Nat} (hz : (13 * x) % secp256k1Order = 0) :
    x % secp256k1Order = 0 :=
  coprime_kill_torsion secp256k1_gcd_13 hz

-- Concrete CSIDH prime p = 4 * 3 * 5 * 7 - 1 = 419 witness certifications
theorem csidh_419_mod4 : 419 % 4 = 3 := by decide
theorem csidh_419_plus_one_eq : 419 + 1 = 4 * 3 * 5 * 7 := by decide
theorem csidh_419_div_3 : 3 ∣ (419 + 1) := ⟨140, by decide⟩
theorem csidh_419_div_5 : 5 ∣ (419 + 1) := ⟨84, by decide⟩
theorem csidh_419_div_7 : 7 ∣ (419 + 1) := ⟨60, by decide⟩

-- Concrete twist-negation witness on p = 419
theorem csidh_419_twist_invol_17 : modNeg 419 (modNeg 419 17) = 17 := by decide
theorem csidh_419_twist_fixed_0 : modNeg 419 0 = 0 := by decide

-- Concrete smooth-norm witness on p = 419: 1^2 + 419 * 1^2 = 420, 8^2 + 419 * 1^2 = 483 = 3 * 7 * 23,
-- and 2^2 + 419 * 1^2 = 423, 4^2 + 419 * 1^2 = 435, 16^2 + 419 * 1^2 = 675 = 3^3 * 5^2!
theorem csidh_419_smooth_norm_16_1 : 16 * 16 + 419 * (1 * 1) = 3 * 3 * 3 * (5 * 5) := by decide
theorem csidh_419_smooth_norm_gcd_16_1 : Nat.gcd 16 1 = 1 := by decide
theorem csidh_419_smooth_norm_3_div_diff : 3 ∣ (16 - 1) := ⟨5, by decide⟩
theorem csidh_419_smooth_norm_5_div_diff : 5 ∣ (16 - 1) := ⟨3, by decide⟩

end CsidhHiddenShiftIsogenyWall
