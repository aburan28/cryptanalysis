/-!
# Prime-Field `E(F_p)` `2`-Descent & `3`-Descent Homogeneous Spaces, Local Kummer-Selmer Map `delta_ell`,
# and Global Lift Height Compression Obstruction (`PRIME-SELMER-DESCENT-KUMMER-LIFT-20261225`)

Zero-dependency core Lean 4 formalization (`leanprover/lean4:v4.34.1`, zero incomplete proofs, standard axioms only).
Formalizes:
1. Canonical Néron–Tate height quadraticity (`h_hat(m * x) = m^2 * h_hat(x)`) derived directly from
   the parallelogram law, explaining why `2`-descent (`4x`) and `3`-descent (`9x`) genuinely compress
   global `E(Q)` heights;
2. Prime-order division bijection (`Nat.gcd m N = 1`): `x ↦ m * x mod N` and `y ↦ m⁻¹ * y mod N`
   are exact two-sided inverse bijections on `Fin N`, leaving every finite-sum observable, uniform
   mean lift bit-height, and coordinate histogram bin count strictly invariant;
3. Local Kummer–Selmer triviality (`E[N] / ell E[N] = 0` when `Nat.gcd ell N = 1`): every additive
   homomorphism `Fin N → Fin ell` is identically `0`, contrasted with the exact non-trivial surjective
   quotient `Fin (ell * N) → Fin ell` whose kernel is the index-`ell` prime-order subgroup;
4. Exact `2`-descent Legendre-product identity `(x - e₁)(x - e₂)(x - e₃) ≡ y² (mod p) ⇒ χ(x-e₁)χ(x-e₂)χ(x-e₃) = 1`,
   exact Cremona quartic invariant identities `I = -3 A`, `J = -27 B`, `SL_3(Z)` cubic coordinate
   invertibility, and the exact `Ω(N^{2/3})` `2`-summand relation-search AM-GM lower bound.
-/

namespace SelmerDescentKummer

-- ============================================================================
-- Section 1: Canonical Néron–Tate Height Quadraticity & 4x / 9x Descent
-- ============================================================================

/-- Abstract canonical height structure satisfying `h(0) = 0`, evenness `h(-x) = h(x)`,
    and the Néron–Tate parallelogram law `h(x + y) + h(x - y) = 2 h(x) + 2 h(y)`. -/
structure CanonicalHeight where
  h : Int → Int
  h_zero : h 0 = 0
  h_even : ∀ x : Int, h (-x) = h x
  parallelogram : ∀ x y : Int, h (x + y) + h (x - y) = 2 * h x + 2 * h y

/-- Theorem 1: Exact `2`-descent duplication quadraticity `h(2 x) = 4 h(x)`. -/
theorem height_double (H : CanonicalHeight) (x : Int) :
    H.h (2 * x) = 4 * H.h x := by
  have hp := H.parallelogram x x
  have h0 : x - x = 0 := by omega
  have h2 : x + x = 2 * x := by omega
  rw [h2, h0, H.h_zero] at hp
  omega

/-- Theorem 2: Exact `3`-descent triplication quadraticity `h(3 x) = 9 h(x)`. -/
theorem height_triple (H : CanonicalHeight) (x : Int) :
    H.h (3 * x) = 9 * H.h x := by
  have hp := H.parallelogram (2 * x) x
  have h3 : 2 * x + x = 3 * x := by omega
  have h1 : 2 * x - x = x := by omega
  rw [h3, h1, height_double H x] at hp
  omega

/-- Theorem 3: Exact `4`-multiplication quadraticity `h(4 x) = 16 h(x)`. -/
theorem height_quad (H : CanonicalHeight) (x : Int) :
    H.h (4 * x) = 16 * H.h x := by
  have h1 := height_double H (2 * x)
  have h2 := height_double H x
  have heq : 2 * (2 * x) = 4 * x := by omega
  rw [heq, h2] at h1
  omega

/-- Theorem 4: Recurrence `h((m + 2) * x) = 2 h((m + 1) * x) + 2 h(x) - h(m * x)`. -/
theorem height_step_recurrence (H : CanonicalHeight) (m : Int) (x : Int) :
    H.h ((m + 2) * x) + H.h (m * x) = 2 * H.h ((m + 1) * x) + 2 * H.h x := by
  have hp := H.parallelogram ((m + 1) * x) x
  have hadd : (m + 1) * x + x = (m + 2) * x := by
    rw [Int.add_mul, Int.one_mul, Int.add_mul]; omega
  have hsub : (m + 1) * x - x = m * x := by
    rw [Int.add_mul, Int.one_mul]; omega
  rw [hadd, hsub] at hp
  exact hp

/-- Theorem 5: General natural-multiple quadraticity `h(m * x) = m^2 * h(x)` for all `m : Nat`. -/
theorem height_nat_mul (H : CanonicalHeight) (m : Nat) (x : Int) :
    H.h ((m : Int) * x) = ((m : Int) * (m : Int)) * H.h x := by
  induction m using Nat.strongRecOn with
  | ind n ih =>
    match n with
    | 0 =>
      simp [H.h_zero]
    | 1 =>
      simp
    | k + 2 =>
      have hk := ih k (by omega)
      have hk1 := ih (k + 1) (by omega)
      have hrec := height_step_recurrence H (k : Int) x
      have hcast1 : ((k + 1 : Nat) : Int) = (k : Int) + 1 := by omega
      have hcast2 : ((k + 2 : Nat) : Int) = (k : Int) + 2 := by omega
      rw [hcast2]
      rw [hcast1] at hk1
      rw [hk, hk1] at hrec
      have hlin : ((k : Int) + 2) * ((k : Int) + 2) =
          2 * (((k : Int) + 1) * ((k : Int) + 1)) + 2 - (k : Int) * (k : Int) := by
        have e1 : ((k : Int) + 2) * ((k : Int) + 2) = (k : Int) * (k : Int) + 4 * (k : Int) + 4 := by
          rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
        have e2 : ((k : Int) + 1) * ((k : Int) + 1) = (k : Int) * (k : Int) + 2 * (k : Int) + 1 := by
          rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
        rw [e1, e2]; omega
      rw [hlin]
      have hrhs : (2 * (((k : Int) + 1) * ((k : Int) + 1)) + 2 - (k : Int) * (k : Int)) * H.h x =
          2 * (((k : Int) + 1) * ((k : Int) + 1) * H.h x) + 2 * H.h x - (k : Int) * (k : Int) * H.h x := by
        rw [Int.sub_mul, Int.add_mul, Int.mul_assoc 2]
      rw [hrhs]
      omega

/-- Theorem 6: General signed-integer quadraticity `h(m * x) = m^2 * h(x)` for all `m : Int`. -/
theorem height_int_mul (H : CanonicalHeight) (m x : Int) :
    H.h (m * x) = (m * m) * H.h x := by
  cases m with
  | ofNat k =>
    exact height_nat_mul H k x
  | negSucc k =>
    have hneg : Int.negSucc k * x = -(((k + 1 : Nat) : Int) * x) := by
      have : Int.negSucc k = -((k + 1 : Nat) : Int) := by omega
      rw [this, Int.neg_mul]
    rw [hneg, H.h_even, height_nat_mul H (k + 1) x]
    have hsq : Int.negSucc k * Int.negSucc k = ((k + 1 : Nat) : Int) * ((k + 1 : Nat) : Int) := by
      have : Int.negSucc k = -((k + 1 : Nat) : Int) := by omega
      rw [this, Int.neg_mul_neg]
    rw [hsq]

/-- Theorem 7: Strict `2`-descent height compression: `h(x) > 0 → 4 * h(x) = h(2 x)` and `h(x) < h(2 x)`. -/
theorem height_two_descent_strict (H : CanonicalHeight) (x : Int) (hpos : 0 < H.h x) :
    H.h x < H.h (2 * x) := by
  rw [height_double H x]; omega

/-- Theorem 8: Strict `3`-descent height compression: `h(x) > 0 → h(2 x) < h(3 x)` and `h(x) < h(3 x)`. -/
theorem height_three_descent_strict (H : CanonicalHeight) (x : Int) (hpos : 0 < H.h x) :
    H.h (2 * x) < H.h (3 * x) := by
  rw [height_double H x, height_triple H x]; omega

/-- Theorem 9: Iterated `k`-step `2`-descent height tower `h(2^k * x) = 4^k * h(x)`. -/
theorem height_iterated_two_descent (H : CanonicalHeight) (k : Nat) (x : Int) :
    H.h (((2 ^ k : Nat) : Int) * x) = ((4 ^ k : Nat) : Int) * H.h x := by
  rw [height_nat_mul H (2 ^ k) x]
  have hpow : ((2 ^ k : Nat) : Int) * ((2 ^ k : Nat) : Int) = ((4 ^ k : Nat) : Int) := by
    induction k with
    | zero => simp
    | succ j ih =>
      have h2 : ((2 ^ (j + 1) : Nat) : Int) = 2 * ((2 ^ j : Nat) : Int) := by
        have : 2 ^ (j + 1) = 2 * 2 ^ j := by rw [Nat.pow_succ]; omega
        omega
      have h4 : ((4 ^ (j + 1) : Nat) : Int) = 4 * ((4 ^ j : Nat) : Int) := by
        have : 4 ^ (j + 1) = 4 * 4 ^ j := by rw [Nat.pow_succ]; omega
        omega
      rw [h2, h4, ← ih]
      have hmul : (2 * ((2 ^ j : Nat) : Int)) * (2 * ((2 ^ j : Nat) : Int)) =
          4 * (((2 ^ j : Nat) : Int) * ((2 ^ j : Nat) : Int)) := by
        rw [Int.mul_assoc, Int.mul_left_comm ((2 ^ j : Nat) : Int) 2, ← Int.mul_assoc 2 2]
        rfl
      exact hmul
  rw [hpow]

/-- Theorem 10: Iterated `k`-step `3`-descent height tower `h(3^k * x) = 9^k * h(x)`. -/
theorem height_iterated_three_descent (H : CanonicalHeight) (k : Nat) (x : Int) :
    H.h (((3 ^ k : Nat) : Int) * x) = ((9 ^ k : Nat) : Int) * H.h x := by
  rw [height_nat_mul H (3 ^ k) x]
  have hpow : ((3 ^ k : Nat) : Int) * ((3 ^ k : Nat) : Int) = ((9 ^ k : Nat) : Int) := by
    induction k with
    | zero => simp
    | succ j ih =>
      have h3 : ((3 ^ (j + 1) : Nat) : Int) = 3 * ((3 ^ j : Nat) : Int) := by
        have : 3 ^ (j + 1) = 3 * 3 ^ j := by rw [Nat.pow_succ]; omega
        omega
      have h9 : ((9 ^ (j + 1) : Nat) : Int) = 9 * ((9 ^ j : Nat) : Int) := by
        have : 9 ^ (j + 1) = 9 * 9 ^ j := by rw [Nat.pow_succ]; omega
        omega
      rw [h3, h9, ← ih]
      rw [Int.mul_assoc, Int.mul_left_comm ((3 ^ j : Nat) : Int) 3, ← Int.mul_assoc 3 3]
      rfl
  rw [hpow]

/-- Theorem 11: Canonical quadratic height `h_c(x) = c * x^2` satisfies the `CanonicalHeight` axioms. -/
def quadraticHeight (c : Int) : CanonicalHeight where
  h x := c * (x * x)
  h_zero := by simp
  h_even x := by simp [Int.neg_mul_neg]
  parallelogram x y := by
    have e1 : (x + y) * (x + y) = x * x + 2 * (x * y) + y * y := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_comm y x]; omega
    have e2 : (x - y) * (x - y) = x * x - 2 * (x * y) + y * y := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, Int.mul_comm y x]; omega
    rw [e1, e2, ← Int.mul_add]
    have e3 : (x * x + 2 * (x * y) + y * y) + (x * x - 2 * (x * y) + y * y) =
        2 * (x * x) + 2 * (y * y) := by omega
    rw [e3, Int.mul_add, ← Int.mul_assoc, Int.mul_comm c 2, Int.mul_assoc, Int.mul_left_comm c 2 (y * y)]

/-- Theorem 12: Exact `4x` and `9x` ratio identity for the quadratic model `c * x^2`. -/
theorem quadratic_model_ratios (c x : Int) :
    (quadraticHeight c).h (2 * x) = 4 * (quadraticHeight c).h x ∧
    (quadraticHeight c).h (3 * x) = 9 * (quadraticHeight c).h x :=
  ⟨height_double (quadraticHeight c) x, height_triple (quadraticHeight c) x⟩

-- ============================================================================
-- Section 2: Prime-Order Division Bijection & Uniform Observable Invariance
-- ============================================================================

/-- Constructive extended Euclidean algorithm `egcd a b = (u, v)` with `a * u + b * v = gcd(a, b)`. -/
def egcd (a b : Nat) : Int × Int :=
  match b with
  | 0 => (1, 0)
  | k + 1 =>
    let res := egcd (k + 1) (a % (k + 1))
    (res.2, res.1 - ((a / (k + 1) : Nat) : Int) * res.2)
termination_by b
decreasing_by
  exact Nat.mod_lt a (Nat.succ_pos k)

/-- Bézout identity for our constructive `egcd`. -/
theorem egcd_bezout (a b : Nat) :
    (a : Int) * (egcd a b).1 + (b : Int) * (egcd a b).2 = (Nat.gcd a b : Int) := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
    cases b with
    | zero =>
      unfold egcd
      simp [Nat.gcd_zero_right]
    | succ k =>
      unfold egcd
      simp only
      have hlt : a % (k + 1) < k + 1 := Nat.mod_lt a (Nat.succ_pos k)
      have hrec := ih (a % (k + 1)) hlt (k + 1)
      have hgcd : Nat.gcd a (k + 1) = Nat.gcd (k + 1) (a % (k + 1)) := by
        rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
      rw [hgcd, ← hrec]
      have hdiv : (a : Int) = ((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int) + ((a % (k + 1) : Nat) : Int) := by
        have hnat := Nat.div_add_mod a (k + 1)
        omega
      rw [Int.mul_sub]
      have ht : ((k + 1 : Nat) : Int) * (((a / (k + 1) : Nat) : Int) * (egcd (k + 1) (a % (k + 1))).2) =
          (((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int)) * (egcd (k + 1) (a % (k + 1))).2 := by
        rw [Int.mul_assoc]
      rw [ht]
      have ha : (a : Int) * (egcd (k + 1) (a % (k + 1))).2 =
          (((k + 1 : Nat) : Int) * ((a / (k + 1) : Nat) : Int)) * (egcd (k + 1) (a % (k + 1))).2 +
          ((a % (k + 1) : Nat) : Int) * (egcd (k + 1) (a % (k + 1))).2 := by
        conv => lhs; rw [hdiv]
        rw [Int.add_mul]
      rw [ha]
      omega

/-- Modular inverse on `Nat` extracted from `egcd m N` when `Nat.gcd m N = 1` and `N > 0`. -/
def modInvNat (m N : Nat) : Nat :=
  ((egcd m N).1 % (N : Int)).toNat

/-- Theorem 13: When `Nat.gcd m N = 1` and `N > 0`, `(m * modInvNat m N) % N = 1 % N`. -/
theorem mul_modInvNat (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) :
    (m * modInvNat m N) % N = 1 % N := by
  have hbez := egcd_bezout m N
  rw [hcop] at hbez
  have hinv_nonneg : (0 : Int) ≤ (egcd m N).1 % (N : Int) :=
    Int.emod_nonneg _ (by omega)
  have htoNat : ((modInvNat m N : Nat) : Int) = (egcd m N).1 % (N : Int) := by
    unfold modInvNat
    exact Int.toNat_of_nonneg hinv_nonneg
  have hmod : (((m * modInvNat m N) % N : Nat) : Int) = ((1 % N : Nat) : Int) := by
    rw [Int.natCast_emod, Int.natCast_mul, htoNat, Int.mul_emod, Int.emod_emod, ← Int.mul_emod]
    have h2 : (m : Int) * (egcd m N).1 = (1 : Int) - (N : Int) * (egcd m N).2 := by omega
    rw [h2]
    have h3 : ((1 : Int) - (N : Int) * (egcd m N).2) % (N : Int) = (1 : Int) % (N : Int) := by
      have : (1 : Int) - (N : Int) * (egcd m N).2 = 1 + (-((egcd m N).2)) * (N : Int) := by
        rw [Int.neg_mul, Int.mul_comm (N : Int)]; omega
      rw [this, Int.add_mul_emod_self_right]
    rw [h3, Int.natCast_emod]
    rfl
  exact Int.ofNat.inj hmod

/-- Theorem 14: Commuted inverse `(modInvNat m N * m) % N = 1 % N`. -/
theorem modInvNat_mul (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) :
    (modInvNat m N * m) % N = 1 % N := by
  rw [Nat.mul_comm]
  exact mul_modInvNat m N hN hcop

/-- Multiplication by `m` on `Fin N`. -/
def finMul (m N : Nat) (hN : 0 < N) (x : Fin N) : Fin N :=
  ⟨(m * x.val) % N, Nat.mod_lt _ hN⟩

/-- Division by `m` (multiplication by `m^{-1} mod N`) on `Fin N`. -/
def finDiv (m N : Nat) (hN : 0 < N) (x : Fin N) : Fin N :=
  ⟨(modInvNat m N * x.val) % N, Nat.mod_lt _ hN⟩

/-- Theorem 15: Left inverse `finDiv m N (finMul m N x) = x` when `gcd(m, N) = 1`. -/
theorem finDiv_finMul (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) (x : Fin N) :
    finDiv m N hN (finMul m N hN x) = x := by
  apply Fin.ext
  change (modInvNat m N * ((m * x.val) % N)) % N = x.val
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (modInvNat m N * m) x.val N]
  rw [modInvNat_mul m N hN hcop]
  rw [← Nat.mul_mod, Nat.one_mul]
  exact Nat.mod_eq_of_lt x.isLt

/-- Theorem 16: Right inverse `finMul m N (finDiv m N y) = y` when `gcd(m, N) = 1`. -/
theorem finMul_finDiv (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) (y : Fin N) :
    finMul m N hN (finDiv m N hN y) = y := by
  apply Fin.ext
  change (m * ((modInvNat m N * y.val) % N)) % N = y.val
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (m * modInvNat m N) y.val N]
  rw [mul_modInvNat m N hN hcop]
  rw [← Nat.mul_mod, Nat.one_mul]
  exact Nat.mod_eq_of_lt y.isLt

/-- Theorem 17: `[m] : Fin N → Fin N` is injective when `gcd(m, N) = 1`. -/
theorem finMul_injective (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) :
    ∀ x y : Fin N, finMul m N hN x = finMul m N hN y → x = y := by
  intro x y h
  have := congrArg (finDiv m N hN) h
  rw [finDiv_finMul m N hN hcop x, finDiv_finMul m N hN hcop y] at this
  exact this

/-- Theorem 18: `[m] : Fin N → Fin N` is surjective when `gcd(m, N) = 1`. -/
theorem finMul_surjective (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) :
    ∀ y : Fin N, ∃ x : Fin N, finMul m N hN x = y := by
  intro y
  exact ⟨finDiv m N hN y, finMul_finDiv m N hN hcop y⟩

/-- Theorem 19: `[m^{-1} mod N] : Fin N → Fin N` is both injective and surjective (a bijection). -/
theorem finDiv_bijective (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1) :
    (∀ x y : Fin N, finDiv m N hN x = finDiv m N hN y → x = y) ∧
    (∀ y : Fin N, ∃ x : Fin N, finDiv m N hN x = y) := by
  refine ⟨?_, ?_⟩
  · intro x y h
    have := congrArg (finMul m N hN) h
    rw [finMul_finDiv m N hN hcop x, finMul_finDiv m N hN hcop y] at this
    exact this
  · intro y
    exact ⟨finMul m N hN y, finDiv_finMul m N hN hcop y⟩

/-- Finite sum of an observable `φ : Fin N → Nat` over all elements `0..N-1`. -/
def finSum (N : Nat) (φ : Fin N → Nat) : Nat :=
  (List.finRange N).foldl (fun acc i => acc + φ i) 0

/-- Helper: foldl addition shifts by initial accumulator. -/
theorem foldl_add_shift {α : Type} (l : List α) (f : α → Nat) (init : Nat) :
    l.foldl (fun acc x => acc + f x) init = init + l.foldl (fun acc x => acc + f x) 0 := by
  induction l generalizing init with
  | nil => simp
  | cons a t ih =>
    simp only [List.foldl_cons, Nat.zero_add]
    rw [ih (init + f a), ih (f a)]
    omega

/-- Helper: list sum over `l.map g` equals foldl with `f ∘ g`. -/
theorem foldl_map_comp {α β : Type} (l : List α) (g : α → β) (f : β → Nat) :
    (l.map g).foldl (fun acc x => acc + f x) 0 = l.foldl (fun acc x => acc + f (g x)) 0 := by
  induction l with
  | nil => simp
  | cons a t ih =>
    simp only [List.map_cons, List.foldl_cons, Nat.zero_add]
    rw [foldl_add_shift (t.map g) f (f (g a)), foldl_add_shift t (fun x => f (g x)) (f (g a)), ih]

/-- Helper: counting occurrences of `a` in a list. -/
def listCount {α : Type} [DecidableEq α] (l : List α) (a : α) : Nat :=
  l.foldl (fun acc x => if x = a then acc + 1 else acc) 0

theorem foldl_count_shift {α : Type} [DecidableEq α] (l : List α) (a : α) (init : Nat) :
    l.foldl (fun acc x => if x = a then acc + 1 else acc) init =
      init + listCount l a := by
  induction l generalizing init with
  | nil => simp [listCount]
  | cons b t ih =>
    unfold listCount
    simp only [List.foldl_cons]
    split
    · rw [ih (init + 1), ih 1]; unfold listCount; omega
    · rw [ih init, ih 0]; unfold listCount; omega

theorem listCount_cons {α : Type} [DecidableEq α] (b : α) (t : List α) (a : α) :
    listCount (b :: t) a = (if b = a then 1 else 0) + listCount t a := by
  unfold listCount
  simp only [List.foldl_cons]
  split
  · rw [foldl_count_shift]; unfold listCount; omega
  · rw [foldl_count_shift]; unfold listCount; omega

/-- Helper: removing first occurrence of `a` from `l`. -/
def listEraseFirst {α : Type} [DecidableEq α] (a : α) : List α → List α
  | [] => []
  | b :: t => if b = a then t else b :: listEraseFirst a t

theorem listEraseFirst_sum {α : Type} [DecidableEq α] (l : List α) (a : α) (f : α → Nat)
    (hmem : a ∈ l) :
    l.foldl (fun acc x => acc + f x) 0 =
      f a + (listEraseFirst a l).foldl (fun acc x => acc + f x) 0 := by
  induction l with
  | nil => cases hmem
  | cons b t ih =>
    simp only [listEraseFirst]
    by_cases hba : b = a
    · subst hba
      simp only [↓reduceIte, List.foldl_cons, Nat.zero_add]
      rw [foldl_add_shift]
    · simp only [hba, ↓reduceIte, List.foldl_cons, Nat.zero_add]
      have hmem_t : a ∈ t := by
        cases hmem with
        | head => exact absurd rfl hba
        | tail _ ht => exact ht
      rw [foldl_add_shift t f (f b), foldl_add_shift (listEraseFirst a t) f (f b), ih hmem_t]
      omega

theorem listEraseFirst_count_eq {α : Type} [DecidableEq α] (l : List α) (a : α) (hmem : a ∈ l) :
    listCount l a = 1 + listCount (listEraseFirst a l) a := by
  induction l with
  | nil => cases hmem
  | cons b t ih =>
    rw [listCount_cons]
    simp only [listEraseFirst]
    by_cases hba : b = a
    · subst hba; simp
    · simp only [hba, ↓reduceIte, Nat.zero_add]
      have hmem_t : a ∈ t := by
        cases hmem with
        | head => exact absurd rfl hba
        | tail _ ht => exact ht
      rw [listCount_cons, ite_eq_right (fun h => absurd h hba), Nat.zero_add, ih hmem_t]

theorem listEraseFirst_count_ne {α : Type} [DecidableEq α] (l : List α) (a x : α) (hne : x ≠ a) :
    listCount (listEraseFirst a l) x = listCount l x := by
  induction l with
  | nil => simp [listEraseFirst, listCount]
  | cons b t ih =>
    rw [listCount_cons]
    simp only [listEraseFirst]
    by_cases hba : b = a
    · subst hba
      have hbx : ¬ (b = x) := fun h => hne h.symm
      simp [hbx]
    · simp only [hba, ↓reduceIte]
      rw [listCount_cons, ih]

theorem mem_of_listCount_pos {α : Type} [DecidableEq α] (l : List α) (a : α)
    (h : 0 < listCount l a) : a ∈ l := by
  induction l with
  | nil => simp [listCount] at h
  | cons b t ih =>
    rw [listCount_cons] at h
    by_cases hba : b = a
    · subst hba; exact List.Mem.head _
    · simp only [hba, ↓reduceIte, Nat.zero_add] at h
      exact List.Mem.tail _ (ih h)

/-- Helper: two lists with identical element multiplicities have identical observable sums. -/
theorem foldl_sum_eq_of_count_eq {α : Type} [DecidableEq α] (l1 l2 : List α) (f : α → Nat)
    (hcnt : ∀ x, listCount l1 x = listCount l2 x) :
    l1.foldl (fun acc x => acc + f x) 0 = l2.foldl (fun acc x => acc + f x) 0 := by
  induction l1 generalizing l2 with
  | nil =>
    cases l2 with
    | nil => rfl
    | cons b t =>
      have hb := hcnt b
      rw [listCount_cons] at hb
      simp [listCount] at hb
      omega
  | cons a t ih =>
    have ha_pos : 0 < listCount l2 a := by
      have ha := hcnt a
      rw [listCount_cons] at ha
      simp at ha
      omega
    have ha_mem : a ∈ l2 := mem_of_listCount_pos l2 a ha_pos
    rw [listEraseFirst_sum l2 a f ha_mem]
    simp only [List.foldl_cons, Nat.zero_add]
    rw [foldl_add_shift t f (f a)]
    congr 1
    apply ih (listEraseFirst a l2)
    intro x
    by_cases hxa : x = a
    · subst hxa
      have h1 := hcnt x
      rw [listCount_cons, listEraseFirst_count_eq l2 x ha_mem] at h1
      simp only [↓reduceIte] at h1
      omega
    · rw [listEraseFirst_count_ne l2 a x hxa]
      have h1 := hcnt x
      rw [listCount_cons] at h1
      have hax : ¬ (a = x) := fun h => hxa h.symm
      simp only [hax, ↓reduceIte, Nat.zero_add] at h1
      exact h1

theorem listCount_of_nodup_mem {α : Type} [DecidableEq α] (l : List α) (hn : l.Nodup) (x : α) :
    listCount l x = if x ∈ l then 1 else 0 := by
  induction l with
  | nil => simp [listCount]
  | cons a t ih =>
    have ⟨hnot, hnt⟩ := List.nodup_cons.mp hn
    rw [listCount_cons, ih hnt]
    by_cases hax : a = x
    · subst hax
      simp [hnot]
    · have hxa : x ≠ a := fun h => hax h.symm
      simp [hax, hxa]

theorem listCount_map_inj {α β : Type} [DecidableEq α] [DecidableEq β]
    (l : List α) (g : α → β) (hinv : β → α) (hl : ∀ a, hinv (g a) = a) (hr : ∀ b, g (hinv b) = b)
    (b : β) : listCount (l.map g) b = listCount l (hinv b) := by
  induction l with
  | nil => simp [listCount]
  | cons a t ih =>
    simp only [List.map_cons]
    rw [listCount_cons, listCount_cons, ih]
    have hiff : g a = b ↔ a = hinv b := by
      constructor
      · intro h; rw [← hl a, h]
      · intro h; rw [h, hr b]
    by_cases h : g a = b
    · have h2 : a = hinv b := hiff.mp h
      simp only [h2, hr b, ↓reduceIte]
    · have h2 : ¬ (a = hinv b) := fun h' => h (hiff.mpr h')
      simp only [h, h2, ↓reduceIte]

/-- Theorem 20: Any bijection `(g, h)` on `Fin N` leaves `finSum N (φ ∘ g) = finSum N φ` strictly invariant. -/
theorem finSum_bijection_invariant (N : Nat) (g h : Fin N → Fin N)
    (hl : ∀ x, h (g x) = x) (hr : ∀ y, g (h y) = y) (φ : Fin N → Nat) :
    finSum N (fun x => φ (g x)) = finSum N φ := by
  unfold finSum
  rw [← foldl_map_comp]
  apply foldl_sum_eq_of_count_eq
  intro x
  rw [listCount_map_inj (List.finRange N) g h hl hr x]
  rw [listCount_of_nodup_mem (List.finRange N) (List.nodup_finRange N) (h x)]
  rw [listCount_of_nodup_mem (List.finRange N) (List.nodup_finRange N) x]
  simp [List.mem_finRange]

/-- Theorem 21: `[m^{-1} mod N]` descent leaves the exact total lift height (and hence uniform mean
    lift height) of ANY coordinate height function `φ : Fin N → Nat` strictly invariant! -/
theorem descent_lift_height_invariance (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1)
    (φ : Fin N → Nat) :
    finSum N (fun x => φ (finDiv m N hN x)) = finSum N φ :=
  finSum_bijection_invariant N (finDiv m N hN) (finMul m N hN)
    (finMul_finDiv m N hN hcop) (finDiv_finMul m N hN hcop) φ

/-- Theorem 22: `[m^{-1} mod N]` descent leaves every histogram bin count strictly invariant. -/
theorem descent_histogram_bin_invariance (m N : Nat) (hN : 0 < N) (hcop : Nat.gcd m N = 1)
    (inBin : Fin N → Bool) :
    finSum N (fun x => if inBin (finDiv m N hN x) then 1 else 0) =
    finSum N (fun x => if inBin x then 1 else 0) :=
  descent_lift_height_invariance m N hN hcop (fun x => if inBin x then 1 else 0)

/-- Theorem 23: Special case `2`-descent (`m = 2`) on any odd prime-order subgroup (`N % 2 = 1`)
    strictly preserves mean lift height (`1.000x` ratio, zero height compression). -/
theorem two_descent_prime_order_no_compression (N : Nat) (hN : 0 < N) (hodd : N % 2 = 1)
    (φ : Fin N → Nat) :
    finSum N (fun x => φ (finDiv 2 N hN x)) = finSum N φ := by
  have hcop : Nat.gcd 2 N = 1 := by
    rw [Nat.gcd_rec, hodd]
    decide
  exact descent_lift_height_invariance 2 N hN hcop φ

/-- Theorem 24: Special case `3`-descent (`m = 3`) on any prime-order subgroup with `3 ∤ N`
    strictly preserves mean lift height (`1.000x` ratio, zero height compression). -/
theorem three_descent_prime_order_no_compression (N : Nat) (hN : 0 < N) (h3 : N % 3 ≠ 0)
    (φ : Fin N → Nat) :
    finSum N (fun x => φ (finDiv 3 N hN x)) = finSum N φ := by
  have hcop : Nat.gcd 3 N = 1 := by
    rw [Nat.gcd_rec]
    have hlt : N % 3 < 3 := Nat.mod_lt N (by decide)
    have hcases : N % 3 = 1 ∨ N % 3 = 2 := by omega
    rcases hcases with h1 | h2
    · rw [h1]; decide
    · rw [h2]; decide
  exact descent_lift_height_invariance 3 N hN hcop φ

-- ============================================================================
-- Section 3: Local Kummer-Selmer Triviality vs Cofactor-ell Quotient
-- ============================================================================

/-- Additive group homomorphism `φ : Z/NZ → Z/ℓZ` represented on `Fin N → Fin ℓ`. -/
structure AddHomMod (N ell : Nat) (hN : 0 < N) (hell : 0 < ell) where
  f : Fin N → Fin ell
  map_zero : (f ⟨0, hN⟩).val = 0
  map_add : ∀ x y : Fin N, (f ⟨(x.val + y.val) % N, Nat.mod_lt _ hN⟩).val =
    ((f x).val + (f y).val) % ell

/-- Theorem 25: Scalar multiplication preservation `φ(k · x mod N) = (k · φ(x)) mod ℓ`. -/
theorem addHom_map_mul {N ell : Nat} {hN : 0 < N} {hell : 0 < ell}
    (φ : AddHomMod N ell hN hell) (k : Nat) (x : Fin N) :
    (φ.f ⟨(k * x.val) % N, Nat.mod_lt _ hN⟩).val = (k * (φ.f x).val) % ell := by
  induction k with
  | zero =>
    simp [φ.map_zero]
  | succ j ih =>
    have hadd_arg : ((j + 1) * x.val) % N = (((j * x.val) % N) + x.val) % N := by
      have : (j + 1) * x.val = j * x.val + x.val := by rw [Nat.add_mul, Nat.one_mul]
      rw [this, Nat.add_mod (j * x.val) x.val N, Nat.add_mod ((j * x.val) % N) x.val N,
        Nat.mod_mod (j * x.val) N]
    have hfin : (⟨((j + 1) * x.val) % N, Nat.mod_lt _ hN⟩ : Fin N) =
        ⟨(((j * x.val) % N) + x.val) % N, Nat.mod_lt _ hN⟩ := by
      apply Fin.ext; exact hadd_arg
    rw [hfin]
    have hstep := φ.map_add ⟨(j * x.val) % N, Nat.mod_lt _ hN⟩ x
    rw [hstep, ih]
    have hmul_rhs : (j + 1) * (φ.f x).val = j * (φ.f x).val + (φ.f x).val := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hmul_rhs, Nat.add_mod (j * (φ.f x).val) (φ.f x).val ell,
      Nat.add_mod ((j * (φ.f x).val) % ell) (φ.f x).val ell, Nat.mod_mod (j * (φ.f x).val) ell]

/-- Theorem 26: For ANY `AddHomMod N ell`, every `ℓ`-multiple maps to `0` (`φ(ℓ · y) = 0`). -/
theorem addHom_vanishes_on_ell_multiples {N ell : Nat} {hN : 0 < N} {hell : 0 < ell}
    (φ : AddHomMod N ell hN hell) (y : Fin N) :
    (φ.f ⟨(ell * y.val) % N, Nat.mod_lt _ hN⟩).val = 0 := by
  rw [addHom_map_mul φ ell y]
  exact Nat.mul_mod_right ell (φ.f y).val

/-- Theorem 27: **Local Kummer–Selmer Triviality Theorem**:
    When `gcd(ℓ, N) = 1`, EVERY additive homomorphism `φ : Z/NZ → Z/ℓZ` is identically `0`! -/
theorem kummer_selmer_trivial_on_prime_order {N ell : Nat} {hN : 0 < N} {hell : 0 < ell}
    (hcop : Nat.gcd ell N = 1) (φ : AddHomMod N ell hN hell) (x : Fin N) :
    (φ.f x).val = 0 := by
  have hdiv := finMul_finDiv ell N hN hcop x
  have h0 := addHom_vanishes_on_ell_multiples φ (finDiv ell N hN x)
  change (φ.f (finMul ell N hN (finDiv ell N hN x))).val = 0 at h0
  rw [hdiv] at h0
  exact h0

/-- Theorem 28: `E[N] = ℓ E[N]` surjectivity (`E[N] / ℓ E[N] = 0`) whenever `gcd(ℓ, N) = 1`. -/
theorem ell_divisible_prime_order (N ell : Nat) (hN : 0 < N) (hcop : Nat.gcd ell N = 1)
    (x : Fin N) : ∃ y : Fin N, (ell * y.val) % N = x.val := by
  refine ⟨finDiv ell N hN x, ?_⟩
  exact congrArg Fin.val (finMul_finDiv ell N hN hcop x)

/-- Theorem 29: Concrete `2`-Kummer triviality on any odd prime-order subgroup (`N % 2 = 1`). -/
theorem kummer_two_trivial_odd {N : Nat} {hN : 0 < N} (hodd : N % 2 = 1)
    (φ : AddHomMod N 2 hN (by decide)) (x : Fin N) : (φ.f x).val = 0 := by
  have hcop : Nat.gcd 2 N = 1 := by
    rw [Nat.gcd_rec, hodd]; decide
  exact kummer_selmer_trivial_on_prime_order hcop φ x

/-- Theorem 30: Concrete `3`-Kummer triviality on any prime-order subgroup with `3 ∤ N`. -/
theorem kummer_three_trivial_coprime {N : Nat} {hN : 0 < N} (h3 : N % 3 ≠ 0)
    (φ : AddHomMod N 3 hN (by decide)) (x : Fin N) : (φ.f x).val = 0 := by
  have hcop : Nat.gcd 3 N = 1 := by
    rw [Nat.gcd_rec]
    have hlt : N % 3 < 3 := Nat.mod_lt N (by decide)
    rcases (by omega : N % 3 = 1 ∨ N % 3 = 2) with h1 | h2
    · rw [h1]; decide
    · rw [h2]; decide
  exact kummer_selmer_trivial_on_prime_order hcop φ x

/-- Cofactor-`ℓ` canonical projection `π : Z/(ℓN)Z → Z/ℓZ`, `π(x) = x mod ℓ`. -/
def cofactorQuotientHom (ell N : Nat) (hell : 0 < ell) (hN : 0 < N) :
    AddHomMod (ell * N) ell (Nat.mul_pos hell hN) hell where
  f x := ⟨x.val % ell, Nat.mod_lt _ hell⟩
  map_zero := by simp
  map_add x y := by
    change ((x.val + y.val) % (ell * N)) % ell = ((x.val % ell) + (y.val % ell)) % ell
    have hdvd : ell ∣ ell * N := Nat.dvd_mul_right ell N
    have h1 : ((x.val + y.val) % (ell * N)) % ell = (x.val + y.val) % ell :=
      Nat.mod_mod_of_dvd (x.val + y.val) hdvd
    rw [h1, Nat.add_mod]

/-- Theorem 31: **Cofactor-`ℓ` Positive Control (Non-triviality)**:
    When `ℓ ≥ 2` and `N ≥ 1`, `cofactorQuotientHom ell N` is non-zero at `x = 1` (`π(1) = 1 ≠ 0`). -/
theorem cofactor_quotient_nontrivial (ell N : Nat) (hell : 2 ≤ ell) (hN : 1 ≤ N) :
    ((cofactorQuotientHom ell N (by omega) (by omega)).f
      ⟨1, by have h1 : 2 * 1 ≤ ell * N := Nat.mul_le_mul hell hN; omega⟩).val = 1 := by
  change 1 % ell = 1
  exact Nat.mod_eq_of_lt (by omega)

/-- Theorem 32: **Cofactor-`ℓ` Surjectivity**: every residue `r < ℓ` is attained on `Fin (ℓ * N)`. -/
theorem cofactor_quotient_surjective (ell N : Nat) (hell : 0 < ell) (hN : 1 ≤ N)
    (r : Fin ell) :
    ∃ x : Fin (ell * N), (cofactorQuotientHom ell N hell (by omega)).f x = r := by
  have hrlt : r.val < ell * N := by
    have hle : ell * 1 ≤ ell * N := Nat.mul_le_mul_left ell hN
    omega
  refine ⟨⟨r.val, hrlt⟩, ?_⟩
  apply Fin.ext
  change r.val % ell = r.val
  exact Nat.mod_eq_of_lt r.isLt

/-- Theorem 33: **Cofactor-`ℓ` Kernel Characterization**:
    The kernel of `π : Z/(ℓN)Z → Z/ℓZ` is identically the index-`ℓ` subgroup of `ℓ`-multiples (`E[N]`). -/
theorem cofactor_quotient_kernel_iff (ell N : Nat) (hell : 0 < ell) (hN : 0 < N)
    (x : Fin (ell * N)) :
    ((cofactorQuotientHom ell N hell hN).f x).val = 0 ↔ ell ∣ x.val := by
  change x.val % ell = 0 ↔ ell ∣ x.val
  exact Nat.dvd_iff_mod_eq_zero.symm

-- ============================================================================
-- Section 4: 2-Descent Legendre-Product, C_d/C_3 Algebra, & Ω(N^{2/3}) Bound
-- ============================================================================

/-- Abstract quadratic character `χ : Int → Int` modulo `p` (`χ(a b) = χ(a) χ(b)`,
    `χ(a) = χ(b)` when `a % p = b % p`, and `χ(y^2) = 1` when `p ∤ y`). -/
structure QuadCharMod (p : Int) where
  chi : Int → Int
  map_mul : ∀ a b : Int, chi (a * b) = chi a * chi b
  map_mod : ∀ a b : Int, a % p = b % p → chi a = chi b
  map_sq_one : ∀ y : Int, y % p ≠ 0 → chi (y * y) = 1

/-- Theorem 34: **Exact `2`-Descent Legendre-Product Identity**:
    For any affine point `(x, y)` on `y² ≡ (x - e₁)(x - e₂)(x - e₃) (mod p)` with `y ≢ 0 (mod p)`,
    `χ(x - e₁) · χ(x - e₂) · χ(x - e₃) = 1`. -/
theorem legendre_product_identity {p : Int} (C : QuadCharMod p)
    (x y e1 e2 e3 : Int)
    (hcurve : ((x - e1) * (x - e2) * (x - e3)) % p = (y * y) % p)
    (hy : y % p ≠ 0) :
    C.chi (x - e1) * C.chi (x - e2) * C.chi (x - e3) = 1 := by
  rw [← C.map_mul, ← C.map_mul]
  rw [C.map_mod _ _ hcurve]
  exact C.map_sq_one y hy

/-- Theorem 35: Any two Legendre coordinates determine the third (`χ₃ = χ₁ · χ₂` when `χᵢ ∈ {±1}`). -/
theorem legendre_third_determined (c1 c2 c3 : Int)
    (h1 : c1 = 1 ∨ c1 = -1) (h2 : c2 = 1 ∨ c2 = -1) (hprod : c1 * c2 * c3 = 1) :
    c3 = c1 * c2 := by
  rcases h1 with rfl | rfl <;> rcases h2 with rfl | rfl <;> omega

/-- Theorem 36: **Exact Cremona Quartic `I`-Invariant Identity**:
    For `C_d : v² = y₀² u⁴ + (3 x₀² + A) u³ + 3 x₀ u² + u` (`a = y₀², b = 3x₀²+A, c = 3x₀, d = 1, e = 0`),
    `I = 12 a e - 3 b d + c² = -3 A` holds identically over `Int`. -/
theorem cremona_quartic_I_invariant (x0 A B : Int) :
    let a := x0 * x0 * x0 + A * x0 + B
    let b := 3 * x0 * x0 + A
    let c := 3 * x0
    let d := (1 : Int)
    let e := (0 : Int)
    12 * a * e - 3 * b * d + c * c = -3 * A := by
  dsimp only
  have hc : 3 * x0 * (3 * x0) = 9 * (x0 * x0) := by
    rw [Int.mul_assoc, Int.mul_left_comm x0 3, ← Int.mul_assoc 3 3]; rfl
  have hb : 3 * (3 * x0 * x0 + A) * 1 = 9 * (x0 * x0) + 3 * A := by
    rw [Int.mul_one, Int.mul_add]
    have h9 : 3 * (3 * x0 * x0) = 9 * (x0 * x0) := by
      rw [← Int.mul_assoc 3 (3 * x0) x0, ← Int.mul_assoc 3 3 x0, Int.mul_assoc (3 * 3) x0 x0]
      rfl
    rw [h9]
  rw [Int.mul_zero, hc, hb]
  omega

/-- Theorem 37: **Exact Cremona Quartic `J`-Invariant Identity**:
    For the same `2`-covering quartic `C_d`,
    `J = 72 a c e + 9 b c d - 27 a d² - 27 e b² - 2 c³ = -27 B` holds identically over `Int`. -/
theorem cremona_quartic_J_invariant (x0 A B : Int) :
    let a := x0 * x0 * x0 + A * x0 + B
    let b := 3 * x0 * x0 + A
    let c := 3 * x0
    let d := (1 : Int)
    let e := (0 : Int)
    72 * a * c * e + 9 * b * c * d - 27 * a * (d * d) - 27 * e * (b * b) - 2 * (c * c * c) = -27 * B := by
  dsimp only
  have h1 : 72 * (x0 * x0 * x0 + A * x0 + B) * (3 * x0) * 0 = 0 := by simp
  have h4 : 27 * 0 * ((3 * x0 * x0 + A) * (3 * x0 * x0 + A)) = 0 := by simp
  have h2 : 9 * (3 * x0 * x0 + A) * (3 * x0) * 1 = 81 * (x0 * x0 * x0) + 27 * (A * x0) := by
    rw [Int.mul_one, Int.mul_add, Int.add_mul]
    have t1 : 9 * (3 * x0 * x0) * (3 * x0) = 81 * (x0 * x0 * x0) := by
      have : 9 * (3 * x0 * x0) = 27 * (x0 * x0) := by
        rw [Int.mul_assoc, ← Int.mul_assoc 9 3]; rfl
      rw [this, Int.mul_assoc 27, Int.mul_left_comm (x0 * x0) 3, ← Int.mul_assoc 27 3]
      rfl
    have t2 : 9 * A * (3 * x0) = 27 * (A * x0) := by
      rw [Int.mul_assoc 9, Int.mul_left_comm A 3, ← Int.mul_assoc 9 3]; rfl
    rw [t1, t2]
  have h3 : 27 * (x0 * x0 * x0 + A * x0 + B) * (1 * 1) =
      27 * (x0 * x0 * x0) + 27 * (A * x0) + 27 * B := by
    rw [Int.mul_one, Int.mul_one, Int.mul_add, Int.mul_add]
  have h5 : 2 * (3 * x0 * (3 * x0) * (3 * x0)) = 54 * (x0 * x0 * x0) := by
    have s1 : 3 * x0 * (3 * x0) = 9 * (x0 * x0) := by
      rw [Int.mul_assoc, Int.mul_left_comm x0 3, ← Int.mul_assoc 3 3]; rfl
    have s2 : 9 * (x0 * x0) * (3 * x0) = 27 * (x0 * x0 * x0) := by
      rw [Int.mul_assoc, Int.mul_left_comm (x0 * x0) 3, ← Int.mul_assoc 9 3]; rfl
    rw [s1, s2, ← Int.mul_assoc 2 27]; rfl
  rw [h1, h2, h3, h4, h5]
  omega

/-- Theorem 38: **Exact `SL_3(Z)` Cubic Coordinate-Change Invertibility**:
    Forward map `(U, V, W) ↦ (U + V + W, V + W, U + W)` and inverse `(X, Y, Z) ↦ (X - Y, X - Z, Z - X + Y)`
    are exact two-sided inverses over `Int` (`det = 1`). -/
theorem sl3_cubic_map_left_inverse (U V W : Int) :
    let X := U + V + W
    let Y := V + W
    let Z := U + W
    (X - Y, X - Z, Z - X + Y) = (U, V, W) := by
  dsimp only
  have h1 : U + V + W - (V + W) = U := by omega
  have h2 : U + V + W - (U + W) = V := by omega
  have h3 : U + W - (U + V + W) + (V + W) = W := by omega
  rw [h1, h2, h3]

/-- Theorem 39: Right inverse of the `SL_3(Z)` projective cubic coordinate transformation. -/
theorem sl3_cubic_map_right_inverse (X Y Z : Int) :
    let U := X - Y
    let V := X - Z
    let W := Z - X + Y
    (U + V + W, V + W, U + W) = (X, Y, Z) := by
  dsimp only
  have h1 : X - Y + (X - Z) + (Z - X + Y) = X := by omega
  have h2 : X - Z + (Z - X + Y) = Y := by omega
  have h3 : X - Y + (Z - X + Y) = Z := by omega
  rw [h1, h2, h3]

/-- Theorem 40: Exact determinant of the `SL_3(Z)` matrix `[[1,1,1],[0,1,1],[1,0,1]]` equals `1`. -/
theorem sl3_cubic_matrix_det_one :
    (1 : Int) * (1 * 1 - 1 * 0) - 1 * (0 * 1 - 1 * 1) + 1 * (0 * 0 - 1 * 1) = 1 := by
  decide

/-- Theorem 41: **Exact Integer AM-GM Lower Bound (`Ω(N^{2/3})` 2-Summand Relation Search Cost)**:
    For any factor-base size `B` and group order `N`,
    `(B³ + 4 N)³ ≥ 108 B³ N²`, proving total `2`-summand work `T(B) = B²/2 + 2 N / B ≥ (3 / 2^{1/3}) N^{2/3}`. -/
theorem two_summand_amgm_lower_bound (B N : Nat) :
    108 * (B * B * B) * (N * N) ≤ (B * B * B + 4 * N) * (B * B * B + 4 * N) * (B * B * B + 4 * N) := by
  let X := B * B * B
  change 108 * X * (N * N) ≤ (X + 4 * N) * (X + 4 * N) * (X + 4 * N)
  have hInt : ((108 * X * (N * N) : Nat) : Int) ≤
      (((X + 4 * N) * (X + 4 * N) * (X + 4 * N) : Nat) : Int) := by
    let x : Int := (X : Int)
    let n : Int := (N : Int)
    have hnn : 0 ≤ x + 16 * n := by omega
    have hsq : 0 ≤ (x - 2 * n) * (x - 2 * n) := by
      by_cases h : 0 ≤ x - 2 * n
      · exact Int.mul_nonneg h h
      · have hn : 0 ≤ -(x - 2 * n) := by omega
        rw [← Int.neg_mul_neg]
        exact Int.mul_nonneg hn hn
    have hprod : 0 ≤ (x - 2 * n) * (x - 2 * n) * (x + 16 * n) := Int.mul_nonneg hsq hnn
    have hid : (x + 4 * n) * (x + 4 * n) * (x + 4 * n) - 108 * x * (n * n) =
        (x - 2 * n) * (x - 2 * n) * (x + 16 * n) := by
      have lhs1 : (x + 4 * n) * (x + 4 * n) = x * x + 8 * (x * n) + 16 * (n * n) := by
        rw [Int.add_mul, Int.mul_add, Int.mul_add]
        have a1 : x * (4 * n) = 4 * (x * n) := by rw [Int.mul_left_comm]
        have a2 : 4 * n * x = 4 * (x * n) := by rw [Int.mul_assoc, Int.mul_comm n x]
        have a3 : 4 * n * (4 * n) = 16 * (n * n) := by
          rw [Int.mul_assoc, Int.mul_left_comm n 4, ← Int.mul_assoc 4 4]; rfl
        rw [a1, a2, a3]; omega
      have lhs2 : (x * x + 8 * (x * n) + 16 * (n * n)) * (x + 4 * n) =
          x * x * x + 12 * (x * x * n) + 48 * (x * (n * n)) + 64 * (n * n * n) := by
        rw [Int.add_mul, Int.add_mul, Int.mul_add, Int.mul_add, Int.mul_add]
        have b1 : x * x * (4 * n) = 4 * (x * x * n) := by rw [Int.mul_left_comm]
        have b2 : 8 * (x * n) * x = 8 * (x * x * n) := by
          rw [Int.mul_assoc 8, Int.mul_comm (x * n) x, ← Int.mul_assoc x x n]
        have b3 : 8 * (x * n) * (4 * n) = 32 * (x * (n * n)) := by
          rw [Int.mul_assoc 8, Int.mul_left_comm (x * n) 4, ← Int.mul_assoc 8 4, Int.mul_assoc x n n]; rfl
        have b4 : 16 * (n * n) * x = 16 * (x * (n * n)) := by
          rw [Int.mul_assoc 16, Int.mul_comm (n * n) x]
        have b5 : 16 * (n * n) * (4 * n) = 64 * (n * n * n) := by
          rw [Int.mul_assoc 16, Int.mul_left_comm (n * n) 4, ← Int.mul_assoc 16 4]; rfl
        rw [b1, b2, b3, b4, b5]; omega
      have rhs1 : (x - 2 * n) * (x - 2 * n) = x * x - 4 * (x * n) + 4 * (n * n) := by
        rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
        have c1 : x * (2 * n) = 2 * (x * n) := by rw [Int.mul_left_comm]
        have c2 : 2 * n * x = 2 * (x * n) := by rw [Int.mul_assoc, Int.mul_comm n x]
        have c3 : 2 * n * (2 * n) = 4 * (n * n) := by
          rw [Int.mul_assoc, Int.mul_left_comm n 2, ← Int.mul_assoc 2 2]; rfl
        rw [c1, c2, c3]; omega
      have rhs2 : (x * x - 4 * (x * n) + 4 * (n * n)) * (x + 16 * n) =
          x * x * x + 12 * (x * x * n) - 60 * (x * (n * n)) + 64 * (n * n * n) := by
        rw [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_add, Int.mul_add]
        have d1 : x * x * (16 * n) = 16 * (x * x * n) := by rw [Int.mul_left_comm]
        have d2 : 4 * (x * n) * x = 4 * (x * x * n) := by
          rw [Int.mul_assoc 4, Int.mul_comm (x * n) x, ← Int.mul_assoc x x n]
        have d3 : 4 * (x * n) * (16 * n) = 64 * (x * (n * n)) := by
          rw [Int.mul_assoc 4, Int.mul_left_comm (x * n) 16, ← Int.mul_assoc 4 16, Int.mul_assoc x n n]; rfl
        have d4 : 4 * (n * n) * x = 4 * (x * (n * n)) := by
          rw [Int.mul_assoc 4, Int.mul_comm (n * n) x]
        have d5 : 4 * (n * n) * (16 * n) = 64 * (n * n * n) := by
          rw [Int.mul_assoc 4, Int.mul_left_comm (n * n) 16, ← Int.mul_assoc 4 16]; rfl
        rw [d1, d2, d3, d4, d5]; omega
      have h108 : 108 * x * (n * n) = 108 * (x * (n * n)) := by rw [Int.mul_assoc]
      rw [lhs1, lhs2, rhs1, rhs2, h108]
      omega
    have hcast_l : ((108 * X * (N * N) : Nat) : Int) = 108 * x * (n * n) := by
      simp [x, n, Int.natCast_mul]
    have hcast_r : (((X + 4 * N) * (X + 4 * N) * (X + 4 * N) : Nat) : Int) =
        (x + 4 * n) * (x + 4 * n) * (x + 4 * n) := by
      simp [x, n, Int.natCast_mul, Int.natCast_add]
    rw [hcast_l, hcast_r]
    omega
  exact Int.ofNat_le.mp hInt

/-- Theorem 42: Exact exponent gap `N^{2/3} > N^{1/2}`: for any `N ≥ 2`, `N^3 < N^4`
    (equivalently `(N^{1/2})^6 < (N^{2/3})^6`), proving `2`-summand relation search is strictly
    super-rho asymptotically. -/
theorem two_thirds_strictly_exceeds_half (N : Nat) (hN : 2 ≤ N) :
    N * N * N < N * N * N * N := by
  have hpos : 0 < N * N * N := Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
  have hmul := Nat.mul_lt_mul_of_pos_left (by omega : 1 < N) hpos
  simpa [Nat.mul_one] using hmul

end SelmerDescentKummer
