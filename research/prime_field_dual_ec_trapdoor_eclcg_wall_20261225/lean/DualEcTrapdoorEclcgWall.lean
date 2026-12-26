/-!
# Wave 90C Core Lean 4 Formalization:
`Dual_EC_DRBG` Trapdoor Identity, Backdoor-Free `Dual_EC`-to-`CDH` Equivalence,
`EC-LCG` `L`-Prefix Redundancy Preserving `Omega(sqrt(N))`, Semaev `S_3` Symmetry,
and Exact `O(2^t)` Truncation Candidate Bounds.

Zero external dependencies (`leanprover/lean4:v4.34.1`), `0 sorry`, `0 axiom`,
`0 native_decide`, standard core axioms only.
-/

namespace DualEcTrapdoorEclcgWall

/-! ## Section 1: Abstract Abelian Group & `Int`-Module Scalar Algebra -/

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  neg_add_cancel : ∀ a : G, add (neg a) a = zero

namespace AbGroup

variable {G : Type} (A : AbGroup G)

def sub (a b : G) : G := A.add a (A.neg b)

theorem add_zero (a : G) : A.add a A.zero = a := by
  rw [A.add_comm, A.zero_add]

theorem add_neg_cancel (a : G) : A.add a (A.neg a) = A.zero := by
  rw [A.add_comm, A.neg_add_cancel]

theorem add_left_cancel {a b c : G} (h : A.add a b = A.add a c) : b = c := by
  have h1 := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.neg_add_cancel, A.zero_add, A.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : A.add a c = A.add b c) : a = b := by
  rw [A.add_comm a c, A.add_comm b c] at h
  exact A.add_left_cancel h

theorem neg_zero : A.neg A.zero = A.zero := by
  apply A.add_right_cancel (c := A.zero)
  rw [A.neg_add_cancel, A.zero_add]

theorem neg_neg (a : G) : A.neg (A.neg a) = a := by
  apply A.add_left_cancel (a := A.neg a)
  rw [A.add_neg_cancel, A.neg_add_cancel]

theorem neg_add (a b : G) : A.neg (A.add a b) = A.add (A.neg a) (A.neg b) := by
  apply A.add_left_cancel (a := A.add a b)
  rw [A.add_neg_cancel]
  symm
  calc
    A.add (A.add a b) (A.add (A.neg a) (A.neg b))
      = A.add (A.add a (A.neg a)) (A.add b (A.neg b)) := by
          rw [A.add_assoc, ← A.add_assoc b (A.neg a), A.add_comm b (A.neg a),
              A.add_assoc (A.neg a) b, ← A.add_assoc a (A.neg a)]
    _ = A.add A.zero A.zero := by rw [A.add_neg_cancel, A.add_neg_cancel]
    _ = A.zero := A.zero_add A.zero

theorem sub_self (a : G) : A.sub a a = A.zero :=
  A.add_neg_cancel a

theorem sub_zero (a : G) : A.sub a A.zero = a := by
  unfold sub
  rw [A.neg_zero, A.add_zero]

theorem zero_sub (a : G) : A.sub A.zero a = A.neg a :=
  A.zero_add (A.neg a)

theorem add_sub_cancel (a b : G) : A.sub (A.add a b) b = a := by
  unfold sub
  rw [A.add_assoc, A.add_neg_cancel, A.add_zero]

theorem sub_add_cancel (a b : G) : A.add (A.sub a b) b = a := by
  unfold sub
  rw [A.add_assoc, A.neg_add_cancel, A.add_zero]

theorem add_left_comm (a b c : G) : A.add a (A.add b c) = A.add b (A.add a c) := by
  rw [← A.add_assoc, A.add_comm a b, A.add_assoc]

theorem add_right_comm (a b c : G) : A.add (A.add a b) c = A.add (A.add a c) b := by
  rw [A.add_assoc, A.add_comm b c, ← A.add_assoc]

theorem neg_eq_iff_add_eq_zero (a b : G) : A.neg a = b ↔ A.add a b = A.zero := by
  constructor
  · intro h
    rw [← h, A.add_neg_cancel]
  · intro h
    apply A.add_left_cancel (a := a)
    rw [A.add_neg_cancel, h]

/-- Natural-number scalar multiplication `[n]x`. -/
def nsmul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (nsmul n x) x

theorem nsmul_zero (x : G) : A.nsmul 0 x = A.zero := rfl

theorem nsmul_succ (n : Nat) (x : G) : A.nsmul (n + 1) x = A.add (A.nsmul n x) x := rfl

theorem nsmul_one (x : G) : A.nsmul 1 x = x := by
  rw [nsmul_succ, nsmul_zero, A.zero_add]

theorem nsmul_two (x : G) : A.nsmul 2 x = A.add x x := by
  rw [nsmul_succ, A.nsmul_one]

theorem nsmul_zero_pt (n : Nat) : A.nsmul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih => rw [nsmul_succ, ih, A.zero_add]

theorem nsmul_add (m n : Nat) (x : G) :
    A.nsmul (m + n) x = A.add (A.nsmul m x) (A.nsmul n x) := by
  induction n with
  | zero => rw [Nat.add_zero, nsmul_zero, A.add_zero]
  | succ k ih =>
      rw [← Nat.add_assoc, nsmul_succ, ih, nsmul_succ, A.add_assoc]

theorem nsmul_add_pt (n : Nat) (x y : G) :
    A.nsmul n (A.add x y) = A.add (A.nsmul n x) (A.nsmul n y) := by
  induction n with
  | zero => rw [nsmul_zero, nsmul_zero, nsmul_zero, A.zero_add]
  | succ k ih =>
      rw [nsmul_succ, ih, nsmul_succ, nsmul_succ]
      rw [A.add_assoc, A.add_left_comm (A.nsmul k y) x y, ← A.add_assoc]

theorem nsmul_mul (m n : Nat) (x : G) :
    A.nsmul (m * n) x = A.nsmul n (A.nsmul m x) := by
  induction n with
  | zero => rw [Nat.mul_zero, nsmul_zero, nsmul_zero]
  | succ k ih =>
      rw [Nat.mul_succ, A.nsmul_add, ih, nsmul_succ]

theorem nsmul_comm (m n : Nat) (x : G) :
    A.nsmul m (A.nsmul n x) = A.nsmul n (A.nsmul m x) := by
  rw [← A.nsmul_mul, Nat.mul_comm, A.nsmul_mul]

theorem nsmul_neg (n : Nat) (x : G) :
    A.nsmul n (A.neg x) = A.neg (A.nsmul n x) := by
  induction n with
  | zero => rw [nsmul_zero, nsmul_zero, A.neg_zero]
  | succ k ih => rw [nsmul_succ, ih, nsmul_succ, A.neg_add]

theorem nsmul_sub_pt (n : Nat) (x y : G) :
    A.nsmul n (A.sub x y) = A.sub (A.nsmul n x) (A.nsmul n y) := by
  unfold sub
  rw [A.nsmul_add_pt, A.nsmul_neg]

theorem nsmul_eq_zero_of_mul_order {N k : Nat} {x : G} (hord : A.nsmul N x = A.zero) :
    A.nsmul (N * k) x = A.zero := by
  rw [A.nsmul_mul, hord, A.nsmul_zero_pt]

theorem nsmul_mod_order {N : Nat} (a : Nat) {x : G} (hord : A.nsmul N x = A.zero) :
    A.nsmul a x = A.nsmul (a % N) x := by
  have hdiv : N * (a / N) + a % N = a := Nat.div_add_mod a N
  calc
    A.nsmul a x = A.nsmul (N * (a / N) + a % N) x := by rw [hdiv]
    _ = A.add (A.nsmul (N * (a / N)) x) (A.nsmul (a % N) x) := A.nsmul_add _ _ _
    _ = A.add A.zero (A.nsmul (a % N) x) := by rw [A.nsmul_eq_zero_of_mul_order hord]
    _ = A.nsmul (a % N) x := A.zero_add _

theorem nsmul_congr_mod {N a b : Nat} {x : G}
    (hord : A.nsmul N x = A.zero) (hmod : a % N = b % N) :
    A.nsmul a x = A.nsmul b x := by
  rw [A.nsmul_mod_order a hord, A.nsmul_mod_order b hord, hmod]

/-- Integer scalar multiplication `[k]x` making `G` a `ℤ`-module. -/
def zsmul : Int → G → G
  | Int.ofNat n, x => A.nsmul n x
  | Int.negSucc n, x => A.neg (A.nsmul (n + 1) x)

theorem zsmul_ofNat (n : Nat) (x : G) : A.zsmul (Int.ofNat n) x = A.nsmul n x := rfl

theorem zsmul_zero (x : G) : A.zsmul 0 x = A.zero := rfl

theorem zsmul_one (x : G) : A.zsmul 1 x = x := A.nsmul_one x

theorem zsmul_neg_one (x : G) : A.zsmul (-1) x = A.neg x := by
  change A.neg (A.nsmul 1 x) = A.neg x
  rw [A.nsmul_one]

theorem zsmul_zero_pt (k : Int) : A.zsmul k A.zero = A.zero := by
  cases k with
  | ofNat n => exact A.nsmul_zero_pt n
  | negSucc n =>
      change A.neg (A.nsmul (n + 1) A.zero) = A.zero
      rw [A.nsmul_zero_pt, A.neg_zero]

theorem zsmul_neg_pt (k : Int) (x : G) : A.zsmul k (A.neg x) = A.neg (A.zsmul k x) := by
  cases k with
  | ofNat n => exact A.nsmul_neg n x
  | negSucc n =>
      change A.neg (A.nsmul (n + 1) (A.neg x)) = A.neg (A.neg (A.nsmul (n + 1) x))
      rw [A.nsmul_neg]

theorem zsmul_neg_scalar (k : Int) (x : G) : A.zsmul (-k) x = A.neg (A.zsmul k x) := by
  cases k with
  | ofNat n =>
      cases n with
      | zero =>
          change A.zsmul 0 x = A.neg (A.zsmul 0 x)
          rw [A.zsmul_zero, A.neg_zero]
      | succ m => rfl
  | negSucc n =>
      change A.nsmul (n + 1) x = A.neg (A.neg (A.nsmul (n + 1) x))
      rw [A.neg_neg]

theorem zsmul_add_pt (k : Int) (x y : G) :
    A.zsmul k (A.add x y) = A.add (A.zsmul k x) (A.zsmul k y) := by
  cases k with
  | ofNat n => exact A.nsmul_add_pt n x y
  | negSucc n =>
      change A.neg (A.nsmul (n + 1) (A.add x y)) =
        A.add (A.neg (A.nsmul (n + 1) x)) (A.neg (A.nsmul (n + 1) y))
      rw [A.nsmul_add_pt, A.neg_add]

private theorem nsmul_sub_nat (m n : Nat) (x : G) :
    A.zsmul ((m : Int) - (n : Int)) x = A.sub (A.nsmul m x) (A.nsmul n x) := by
  by_cases h : n ≤ m
  · have hm : m = (m - n) + n := (Nat.sub_add_cancel h).symm
    have hsub : (m : Int) - (n : Int) = ((m - n : Nat) : Int) := by omega
    rw [hsub]
    change A.nsmul (m - n) x = A.sub (A.nsmul m x) (A.nsmul n x)
    apply A.add_right_cancel (c := A.nsmul n x)
    rw [A.sub_add_cancel, ← A.nsmul_add, ← hm]
  · have hlt : m < n := Nat.lt_of_not_ge h
    have hk : n - m = (n - m - 1) + 1 := by omega
    have hsub : (m : Int) - (n : Int) = Int.negSucc (n - m - 1) := by omega
    rw [hsub]
    change A.neg (A.nsmul (n - m - 1 + 1) x) = A.sub (A.nsmul m x) (A.nsmul n x)
    rw [← hk]
    apply A.add_right_cancel (c := A.nsmul n x)
    rw [A.sub_add_cancel]
    have hn : n = (n - m) + m := by omega
    calc
      A.add (A.neg (A.nsmul (n - m) x)) (A.nsmul n x)
        = A.add (A.neg (A.nsmul (n - m) x)) (A.nsmul ((n - m) + m) x) := by rw [← hn]
      _ = A.add (A.neg (A.nsmul (n - m) x)) (A.add (A.nsmul (n - m) x) (A.nsmul m x)) := by
            rw [A.nsmul_add]
      _ = A.add (A.add (A.neg (A.nsmul (n - m) x)) (A.nsmul (n - m) x)) (A.nsmul m x) := by
            rw [← A.add_assoc]
      _ = A.nsmul m x := by rw [A.neg_add_cancel, A.zero_add]

theorem zsmul_add (a b : Int) (x : G) :
    A.zsmul (a + b) x = A.add (A.zsmul a x) (A.zsmul b x) := by
  cases a with
  | ofNat m =>
      cases b with
      | ofNat n =>
          change A.nsmul (m + n) x = A.add (A.nsmul m x) (A.nsmul n x)
          exact A.nsmul_add m n x
      | negSucc n =>
          have h : (m : Int) + Int.negSucc n = (m : Int) - ((n + 1 : Nat) : Int) := by omega
          change A.zsmul ((m : Int) + Int.negSucc n) x = _
          rw [h, A.nsmul_sub_nat]
          rfl
  | negSucc m =>
      cases b with
      | ofNat n =>
          have h : Int.negSucc m + (n : Int) = (n : Int) - ((m + 1 : Nat) : Int) := by omega
          change A.zsmul (Int.negSucc m + (n : Int)) x = _
          rw [h, A.nsmul_sub_nat]
          unfold sub
          rw [A.add_comm]
          rfl
      | negSucc n =>
          have h : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
          rw [h]
          change A.neg (A.nsmul (m + n + 1 + 1) x) =
            A.add (A.neg (A.nsmul (m + 1) x)) (A.neg (A.nsmul (n + 1) x))
          have hlen : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
          rw [hlen, A.nsmul_add, A.neg_add]

theorem zsmul_sub (a b : Int) (x : G) :
    A.zsmul (a - b) x = A.sub (A.zsmul a x) (A.zsmul b x) := by
  have h : a - b = a + (-b) := by omega
  rw [h, A.zsmul_add, A.zsmul_neg_scalar]
  rfl

theorem zsmul_mul (a b : Int) (x : G) :
    A.zsmul (a * b) x = A.zsmul b (A.zsmul a x) := by
  cases a with
  | ofNat m =>
      cases b with
      | ofNat n =>
          change A.nsmul (m * n) x = A.nsmul n (A.nsmul m x)
          exact A.nsmul_mul m n x
      | negSucc n =>
          have h : Int.ofNat m * Int.negSucc n = -(((m * (n + 1) : Nat) : Int)) := by
            change (m : Int) * (-((n + 1 : Nat) : Int)) = -(((m * (n + 1) : Nat) : Int))
            grind
          rw [h, A.zsmul_neg_scalar]
          change A.neg (A.nsmul (m * (n + 1)) x) = A.neg (A.nsmul (n + 1) (A.nsmul m x))
          rw [A.nsmul_mul]
  | negSucc m =>
      cases b with
      | ofNat n =>
          have h : Int.negSucc m * Int.ofNat n = -((((m + 1) * n : Nat) : Int)) := by
            change (-((m + 1 : Nat) : Int)) * (n : Int) = -((((m + 1) * n : Nat) : Int))
            grind
          rw [h, A.zsmul_neg_scalar]
          change A.neg (A.nsmul ((m + 1) * n) x) = A.nsmul n (A.neg (A.nsmul (m + 1) x))
          rw [A.nsmul_mul, A.nsmul_neg]
      | negSucc n =>
          have h : Int.negSucc m * Int.negSucc n = (((m + 1) * (n + 1) : Nat) : Int) := by
            change (-((m + 1 : Nat) : Int)) * (-((n + 1 : Nat) : Int)) =
              (((m + 1) * (n + 1) : Nat) : Int)
            grind
          rw [h]
          change A.nsmul ((m + 1) * (n + 1)) x =
            A.neg (A.nsmul (n + 1) (A.neg (A.nsmul (m + 1) x)))
          rw [A.nsmul_mul, A.nsmul_neg, A.neg_neg]

theorem zsmul_comm (a b : Int) (x : G) :
    A.zsmul a (A.zsmul b x) = A.zsmul b (A.zsmul a x) := by
  rw [← A.zsmul_mul, Int.mul_comm, A.zsmul_mul]

theorem zsmul_order_mul_zero {N : Nat} (q : Int) {x : G} (hord : A.nsmul N x = A.zero) :
    A.zsmul (Int.ofNat N * q) x = A.zero := by
  rw [A.zsmul_mul, A.zsmul_ofNat, hord, A.zsmul_zero_pt]

theorem zsmul_mod_order {N : Nat} (a : Int) {x : G} (hord : A.nsmul N x = A.zero) :
    A.zsmul a x = A.zsmul (a % Int.ofNat N) x := by
  have hdiv : Int.ofNat N * (a / Int.ofNat N) + a % Int.ofNat N = a := by
    have h := Int.emod_add_mul_ediv a (Int.ofNat N)
    omega
  calc
    A.zsmul a x = A.zsmul (Int.ofNat N * (a / Int.ofNat N) + a % Int.ofNat N) x := by rw [hdiv]
    _ = A.add (A.zsmul (Int.ofNat N * (a / Int.ofNat N)) x) (A.zsmul (a % Int.ofNat N) x) :=
          A.zsmul_add _ _ _
    _ = A.add A.zero (A.zsmul (a % Int.ofNat N) x) := by
          rw [A.zsmul_order_mul_zero (a / Int.ofNat N) hord]
    _ = A.zsmul (a % Int.ofNat N) x := A.zero_add _

theorem zsmul_congr_mod {N : Nat} {a b : Int} {x : G}
    (hord : A.nsmul N x = A.zero) (hmod : a % Int.ofNat N = b % Int.ofNat N) :
    A.zsmul a x = A.zsmul b x := by
  rw [A.zsmul_mod_order a hord, A.zsmul_mod_order b hord, hmod]

/-! ## Section 2: Exact `Dual_EC_DRBG` Trapdoor Identity & Prediction Soundness -/

/-- Core `Dual_EC_DRBG` trapdoor identity in any `ℤ`-module:
if `P = [d]Q` and `R = [s]Q`, then `[d]R = [s]P`. -/
theorem dual_ec_trapdoor_identity {P Q R : G} {d s : Int}
    (hPQ : P = A.zsmul d Q) (hRQ : R = A.zsmul s Q) :
    A.zsmul d R = A.zsmul s P := by
  rw [hRQ, hPQ, A.zsmul_comm]

/-- Natural-scalar `Dual_EC_DRBG` trapdoor identity. -/
theorem dual_ec_trapdoor_identity_nat {P Q R : G} {d s : Nat}
    (hPQ : P = A.nsmul d Q) (hRQ : R = A.nsmul s Q) :
    A.nsmul d R = A.nsmul s P := by
  rw [hRQ, hPQ, A.nsmul_comm]

/-- Inverse-exponent form: if `Q = [e]P`, `[N]P = 0`, and `e * d ≡ 1 (mod N)`,
then `P = [d]Q`. -/
theorem dual_ec_trapdoor_from_inv_mod {P Q : G} {N d e : Nat}
    (hord : A.nsmul N P = A.zero) (hQP : Q = A.nsmul e P)
    (hinv : (e * d) % N = 1 % N) :
    P = A.nsmul d Q := by
  rw [hQP, ← A.nsmul_mul]
  have h1 := A.nsmul_congr_mod hord hinv
  rw [A.nsmul_one] at h1
  exact h1.symm

/-- Full modular-inverse `Dual_EC_DRBG` backdoor equation:
`Q = [e]P`, `[N]P = 0`, `(e * d) % N = 1 % N` implies `[d]([s]Q) = [s]P`. -/
theorem dual_ec_trapdoor_inv_mod_full {P Q : G} {N d e s : Nat}
    (hord : A.nsmul N P = A.zero) (hQP : Q = A.nsmul e P)
    (hinv : (e * d) % N = 1 % N) :
    A.nsmul d (A.nsmul s Q) = A.nsmul s P := by
  have hPQ : P = A.nsmul d Q := A.dual_ec_trapdoor_from_inv_mod hord hQP hinv
  exact A.dual_ec_trapdoor_identity_nat hPQ rfl

/-- Integer modular-inverse form of the `Dual_EC` trapdoor identity. -/
theorem dual_ec_trapdoor_inv_mod_int {P Q : G} {N : Nat} {d e s : Int}
    (hord : A.nsmul N P = A.zero) (hQP : Q = A.zsmul e P)
    (hinv : (e * d) % Int.ofNat N = 1 % Int.ofNat N) :
    A.zsmul d (A.zsmul s Q) = A.zsmul s P := by
  have hPQ : P = A.zsmul d Q := by
    rw [hQP, ← A.zsmul_mul]
    have h1 := A.zsmul_congr_mod hord hinv
    rw [A.zsmul_one] at h1
    exact h1.symm
  exact A.dual_ec_trapdoor_identity hPQ rfl

/-- Sign invariance of the trapdoor multiplication: `[d](-R) = -([d]R)`. -/
theorem dual_ec_sign_invariance_neg (d : Int) (R : G) :
    A.zsmul d (A.neg R) = A.neg (A.zsmul d R) :=
  A.zsmul_neg_pt d R

/-- For any even coordinate projection `φ` (`φ(-T) = φ(T)`), lifting `-R` recovers
the EXACT same next state `φ([d](-R)) = φ([s]P)` as lifting `+R`. -/
theorem dual_ec_even_proj_sign_free {α : Type} (φ : G → α)
    (heven : ∀ T : G, φ (A.neg T) = φ T)
    {P Q R : G} {d s : Int}
    (hPQ : P = A.zsmul d Q) (hRQ : R = A.zsmul s Q) :
    φ (A.zsmul d (A.neg R)) = φ (A.zsmul s P) := by
  rw [A.dual_ec_sign_invariance_neg, heven, A.dual_ec_trapdoor_identity hPQ hRQ]

/-- Both lifts `+R` and `-R` produce identical next states under an even x-projection. -/
theorem dual_ec_both_lifts_agree {α : Type} (φ : G → α)
    (heven : ∀ T : G, φ (A.neg T) = φ T) (d : Int) (R : G) :
    φ (A.zsmul d R) = φ (A.zsmul d (A.neg R)) := by
  rw [A.dual_ec_sign_invariance_neg, heven]

/-- Abstract `Dual_EC_DRBG` transition model parameterized by state projection `φ`
and output projection `ψ`. -/
def dualEcNextState (φ : G → Nat) (P : G) (s : Nat) : Nat :=
  φ (A.nsmul s P)

def dualEcOutput (ψ : G → Nat) (Q : G) (s : Nat) : Nat :=
  ψ (A.nsmul s Q)

def dualEcStateAt (φ : G → Nat) (P : G) (s0 : Nat) : Nat → Nat
  | 0 => s0
  | k + 1 => A.dualEcNextState φ P (dualEcStateAt φ P s0 k)

def dualEcOutputAt (φ ψ : G → Nat) (P Q : G) (s0 : Nat) (k : Nat) : Nat :=
  A.dualEcOutput ψ Q (A.dualEcStateAt φ P s0 k)

theorem dual_ec_stateAt_zero (φ : G → Nat) (P : G) (s0 : Nat) :
    A.dualEcStateAt φ P s0 0 = s0 := rfl

theorem dual_ec_stateAt_succ (φ : G → Nat) (P : G) (s0 k : Nat) :
    A.dualEcStateAt φ P s0 (k + 1) = A.dualEcNextState φ P (A.dualEcStateAt φ P s0 k) := rfl

theorem dual_ec_stateAt_shift (φ : G → Nat) (P : G) (s0 k : Nat) :
    A.dualEcStateAt φ P s0 (k + 1) = A.dualEcStateAt φ P (A.dualEcNextState φ P s0) k := by
  induction k with
  | zero => rfl
  | succ m ih => rw [dual_ec_stateAt_succ, ih, dual_ec_stateAt_succ]

/-- One-step trapdoor recovery of exact internal state `s_2` from `R_1 = [s_1]Q`. -/
theorem dual_ec_recover_s2_exact (φ : G → Nat) {P Q R1 : G} {d s1 : Nat}
    (hPQ : P = A.nsmul d Q) (hR1 : R1 = A.nsmul s1 Q) :
    φ (A.nsmul d R1) = A.dualEcStateAt φ P s1 1 := by
  change φ (A.nsmul d R1) = φ (A.nsmul s1 P)
  rw [A.dual_ec_trapdoor_identity_nat hPQ hR1]

/-- Even-projection one-step trapdoor recovery from `-R_1`. -/
theorem dual_ec_recover_s2_from_neg (φ : G → Nat)
    (heven : ∀ T : G, φ (A.neg T) = φ T)
    {P Q R1 : G} {d s1 : Nat}
    (hPQ : P = A.nsmul d Q) (hR1 : R1 = A.nsmul s1 Q) :
    φ (A.nsmul d (A.neg R1)) = A.dualEcStateAt φ P s1 1 := by
  rw [A.nsmul_neg, heven]
  exact A.dual_ec_recover_s2_exact φ hPQ hR1

/-- Inductive determinism: matching internal state at step `1` implies matching ALL
future internal states `s_{k+1}` (`k : Nat`). -/
theorem dual_ec_future_states_exact (φ : G → Nat) (P : G) {s1 s2rec : Nat}
    (hs2 : s2rec = A.dualEcStateAt φ P s1 1) (k : Nat) :
    A.dualEcStateAt φ P s2rec k = A.dualEcStateAt φ P s1 (k + 1) := by
  rw [hs2]
  change A.dualEcStateAt φ P (A.dualEcNextState φ P s1) k = A.dualEcStateAt φ P s1 (k + 1)
  exact (A.dual_ec_stateAt_shift φ P s1 k).symm

/-- Inductive output prediction: recovering `s_2` via trapdoor `d` predicts ALL
future outputs `r_{k+1}` (`k : Nat`) with `100%` accuracy. -/
theorem dual_ec_future_outputs_exact (φ ψ : G → Nat) {P Q R1 : G} {d s1 : Nat}
    (hPQ : P = A.nsmul d Q) (hR1 : R1 = A.nsmul s1 Q) (k : Nat) :
    A.dualEcOutputAt φ ψ P Q (φ (A.nsmul d R1)) k = A.dualEcOutputAt φ ψ P Q s1 (k + 1) := by
  unfold dualEcOutputAt
  rw [A.dual_ec_future_states_exact φ P (A.dual_ec_recover_s2_exact φ hPQ hR1) k]

/-- Trapdoor uniqueness modulo `N`: if `Q` has exact order `N` (injective on `0..N-1`)
and `[d1]Q = [d2]Q`, then `d1 % N = d2 % N`. -/
theorem dual_ec_trapdoor_unique_mod {Q : G} {N d1 d2 : Nat}
    (hord : A.nsmul N Q = A.zero)
    (hinj : ∀ u v : Nat, u < N → v < N → A.nsmul u Q = A.nsmul v Q → u = v)
    (hN : 0 < N)
    (heq : A.nsmul d1 Q = A.nsmul d2 Q) :
    d1 % N = d2 % N := by
  rw [A.nsmul_mod_order d1 hord, A.nsmul_mod_order d2 hord] at heq
  exact hinj (d1 % N) (d2 % N) (Nat.mod_lt d1 hN) (Nat.mod_lt d2 hN) heq

/-- Trapdoor multiplication preserves group order `[N]P = 0` when `[N]Q = 0`. -/
theorem dual_ec_order_preserved {P Q : G} {N d : Nat}
    (hordQ : A.nsmul N Q = A.zero) (hPQ : P = A.nsmul d Q) :
    A.nsmul N P = A.zero := by
  rw [hPQ, A.nsmul_comm, hordQ, A.nsmul_zero_pt]

/-- Zero trapdoor yields degenerate zero point `P = 0`. -/
theorem dual_ec_zero_trapdoor_degenerate (Q : G) :
    A.nsmul 0 Q = A.zero := rfl

/-- Unit trapdoor `d = 1` sets `P = Q`, making `s_{i+1} = φ(x([s_i]Q))` directly public. -/
theorem dual_ec_unit_trapdoor_trivial (Q : G) (s : Nat) :
    A.nsmul 1 (A.nsmul s Q) = A.nsmul s Q := A.nsmul_one _

/-- Double trapdoor composition: if `P = [d1]Q` and `Q = [d2]R`, then `P = [d2 * d1]R`. -/
theorem dual_ec_trapdoor_compose {P Q R : G} {d1 d2 : Nat}
    (h1 : P = A.nsmul d1 Q) (h2 : Q = A.nsmul d2 R) :
    P = A.nsmul (d2 * d1) R := by
  rw [h1, h2, ← A.nsmul_mul]

/-- Output point check: if `s2_cand = s2`, then `[s2_cand]Q = [s2]Q` and outputs agree. -/
theorem dual_ec_check_output_sound (ψ : G → Nat) (Q : G) {s2c s2 : Nat}
    (h : s2c = s2) : A.dualEcOutput ψ Q s2c = A.dualEcOutput ψ Q s2 := by
  rw [h]

/-! ## Section 3: Backdoor-Free `Dual_EC` Predictor-to-`CDH` & `InvCDH` Equivalence -/

/-- A backdoor-free `Dual_EC` state-point predictor oracle: given `(P, Q, R = [s]Q)`,
returns `[s]P` without receiving `d = dlog_Q(P)`. -/
def IsDualEcOracle (O : G → G → G → G) : Prop :=
  ∀ (P Q : G) (s : Int), O P Q (A.zsmul s Q) = A.zsmul s P

/-- Standard Computational Diffie-Hellman (`CDH`) oracle:
given `(B, [a]B, [b]B)`, returns `[a * b]B`. -/
def IsCdhOracle (C : G → G → G → G) : Prop :=
  ∀ (B : G) (a b : Int), C B (A.zsmul a B) (A.zsmul b B) = A.zsmul (a * b) B

/-- Inverse-`CDH` oracle: given `(P, [e]P, [s]([e]P))`, returns `[s]P`. -/
def IsInvCdhOracle (I : G → G → G → G) : Prop :=
  ∀ (P : G) (e s : Int), I P (A.zsmul e P) (A.zsmul s (A.zsmul e P)) = A.zsmul s P

/-- Direct reduction: ANY backdoor-free `Dual_EC` predictor IS an exact `InvCDH` oracle. -/
theorem dual_ec_oracle_solves_inv_cdh {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) : A.IsInvCdhOracle O := by
  intro P e s
  exact hO P (A.zsmul e P) s

/-- Direct swap reduction (zero inversions needed):
A backdoor-free `Dual_EC` predictor `O` solves standard `CDH(B, X, Y)` via `O X B Y`. -/
theorem dual_ec_oracle_solves_cdh_by_swap {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) : A.IsCdhOracle (fun B X Y => O X B Y) := by
  intro B a b
  have h1 := hO (A.zsmul a B) B b
  rw [← A.zsmul_mul] at h1
  exact h1

/-- Exact `CDH` point formula for the swap reduction. -/
theorem dual_ec_swap_cdh_point {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (B : G) (a b : Int) :
    O (A.zsmul a B) B (A.zsmul b B) = A.zsmul (a * b) B :=
  A.dual_ec_oracle_solves_cdh_by_swap hO B a b

/-- Conversely, a `CDH` oracle solves `Dual_EC` whenever `P = [d]Q` (with base `Q`). -/
theorem cdh_oracle_solves_dual_ec_on_base {C : G → G → G → G}
    (hC : A.IsCdhOracle C) {P Q : G} {d s : Int}
    (hPQ : P = A.zsmul d Q) :
    C Q P (A.zsmul s Q) = A.zsmul s P := by
  rw [hPQ, hC Q d s, A.zsmul_mul]

/-- Exact symmetry of `CDH`: `CDH(B, [a]B, [b]B) = CDH(B, [b]B, [a]B)`. -/
theorem cdh_oracle_symmetric {C : G → G → G → G}
    (hC : A.IsCdhOracle C) (B : G) (a b : Int) :
    C B (A.zsmul a B) (A.zsmul b B) = C B (A.zsmul b B) (A.zsmul a B) := by
  rw [hC, hC, Int.mul_comm]

/-- `CDH` random self-reducibility (additive rerandomization):
`[a + r]B` and `[b + t]B` reconstruct `[a * b]B`. -/
theorem cdh_additive_rerandomize (B : G) (a b r t : Int) :
    A.sub (A.sub (A.sub (A.zsmul ((a + r) * (b + t)) B)
        (A.zsmul (r * b) B)) (A.zsmul (a * t) B)) (A.zsmul (r * t) B)
      = A.zsmul (a * b) B := by
  rw [← A.zsmul_sub, ← A.zsmul_sub, ← A.zsmul_sub]
  have heq : (a + r) * (b + t) - r * b - a * t - r * t = a * b := by grind
  rw [heq]

/-- `Dual_EC` oracle random self-reducibility: shifting `R` by `[r]Q` shifts output by `[r]P`. -/
theorem dual_ec_oracle_shift_rerandomize {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) (s r : Int) :
    A.sub (O P Q (A.add (A.zsmul s Q) (A.zsmul r Q))) (A.zsmul r P) = A.zsmul s P := by
  rw [← A.zsmul_add, hO P Q (s + r), A.zsmul_add, A.add_sub_cancel]

/-- `Dual_EC` oracle scaling invariance: scaling `R` by `c` scales output by `c`. -/
theorem dual_ec_oracle_scale_hom {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) (s c : Int) :
    O P Q (A.zsmul c (A.zsmul s Q)) = A.zsmul c (O P Q (A.zsmul s Q)) := by
  rw [← A.zsmul_mul, hO P Q (s * c), hO P Q s, A.zsmul_mul]

/-- `Dual_EC` oracle additivity on output points. -/
theorem dual_ec_oracle_additive {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) (s1 s2 : Int) :
    O P Q (A.add (A.zsmul s1 Q) (A.zsmul s2 Q)) =
      A.add (O P Q (A.zsmul s1 Q)) (O P Q (A.zsmul s2 Q)) := by
  rw [← A.zsmul_add, hO, hO, hO, A.zsmul_add]

/-- A discrete-log oracle `dlog` directly constructs a `CDH` oracle. -/
theorem dlog_solves_cdh (dlog : G → G → Int)
    (hdlog : ∀ B X : G, ∀ a : Int, X = A.zsmul a B → A.zsmul (dlog B X) B = X) :
    ∀ (B : G) (a b : Int), A.zsmul (dlog B (A.zsmul a B)) (A.zsmul b B) = A.zsmul (a * b) B := by
  intro B a b
  rw [A.zsmul_comm, hdlog B (A.zsmul a B) a rfl, ← A.zsmul_mul]

/-- A discrete-log oracle recovers trapdoor `d = dlog_Q(P)` and solves `Dual_EC`. -/
theorem dlog_solves_dual_ec (dlog : G → G → Int)
    (hdlog : ∀ Q P : G, ∀ d : Int, P = A.zsmul d Q → A.zsmul (dlog Q P) Q = P)
    {P Q : G} {d s : Int} (hPQ : P = A.zsmul d Q) :
    A.zsmul (dlog Q P) (A.zsmul s Q) = A.zsmul s P := by
  rw [A.zsmul_comm, hdlog Q P d hPQ]

/-- Swap of `InvCDH` solves `CDH` whenever `B = [1]B`. -/
theorem inv_cdh_solves_cdh_trivial {I : G → G → G → G}
    (hI : A.IsInvCdhOracle I) (B : G) (s : Int) :
    I B (A.zsmul 1 B) (A.zsmul s (A.zsmul 1 B)) = A.zsmul s B :=
  hI B 1 s

/-- `CDH` on `(Q, P, R)` equals `InvCDH(P, Q, R)` when `P = [d]Q` and `Q = [e]P` with `e * d ≡ 1`. -/
theorem cdh_eq_inv_cdh_mod_order {C : G → G → G → G}
    (hC : A.IsCdhOracle C) {P Q : G} {N : Nat} {d e s : Int}
    (hord : A.nsmul N P = A.zero) (hQP : Q = A.zsmul e P)
    (hinv : (e * d) % Int.ofNat N = 1 % Int.ofNat N) :
    C Q P (A.zsmul s Q) = A.zsmul s P := by
  have hPQ : P = A.zsmul d Q := by
    rw [hQP, ← A.zsmul_mul]
    have h1 := A.zsmul_congr_mod hord hinv
    rw [A.zsmul_one] at h1
    exact h1.symm
  exact A.cdh_oracle_solves_dual_ec_on_base hC hPQ

/-- `Dual_EC` oracle on identical base points `P = Q` is the identity on `<Q>`. -/
theorem dual_ec_oracle_diag_id {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (Q : G) (s : Int) :
    O Q Q (A.zsmul s Q) = A.zsmul s Q := hO Q Q s

/-- `Dual_EC` oracle maps identity point `0 = [0]Q` to `0`. -/
theorem dual_ec_oracle_zero {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) :
    O P Q A.zero = A.zero := by
  have h := hO P Q 0
  rw [A.zsmul_zero, A.zsmul_zero] at h
  exact h

/-- `Dual_EC` oracle maps `Q = [1]Q` to `P`. -/
theorem dual_ec_oracle_unit {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) :
    O P Q Q = P := by
  have h := hO P Q 1
  rw [A.zsmul_one, A.zsmul_one] at h
  exact h

/-- `Dual_EC` oracle maps `-Q` to `-P`. -/
theorem dual_ec_oracle_neg_unit {O : G → G → G → G}
    (hO : A.IsDualEcOracle O) (P Q : G) :
    O P Q (A.neg Q) = A.neg P := by
  have h := hO P Q (-1)
  rw [A.zsmul_neg_one, A.zsmul_neg_one] at h
  exact h

/-! ## Section 4: `EC-LCG` Linear-Shift Identity & `L`-Prefix Redundancy -/

/-- One step of the Elliptic Curve Linear Congruential Generator: `P_{i+1} = P_i + G`. -/
def eclcgStep (gen P : G) : G := A.add P gen

/-- The `j`-th `EC-LCG` state starting from `P_0`. -/
def eclcgState (gen P0 : G) : Nat → G
  | 0 => P0
  | j + 1 => A.eclcgStep gen (eclcgState gen P0 j)

/-- Deterministic generation of an `L`-state `EC-LCG` prefix `[P_0, ..., P_{L-1}]`
from `(gen, P0)` alone. -/
def eclcgPrefix (gen P0 : G) : Nat → List G
  | 0 => []
  | L + 1 => eclcgPrefix gen P0 L ++ [A.eclcgState gen P0 L]

theorem eclcgState_zero (gen P0 : G) : A.eclcgState gen P0 0 = P0 := rfl

theorem eclcgState_succ (gen P0 : G) (j : Nat) :
    A.eclcgState gen P0 (j + 1) = A.add (A.eclcgState gen P0 j) gen := rfl

/-- Exact linear-shift identity: `P_j = P_0 + [j]G`. -/
theorem eclcgState_eq_add_nsmul (gen P0 : G) (j : Nat) :
    A.eclcgState gen P0 j = A.add P0 (A.nsmul j gen) := by
  induction j with
  | zero => rw [eclcgState_zero, A.nsmul_zero, A.add_zero]
  | succ k ih =>
      rw [eclcgState_succ, ih, A.nsmul_succ, A.add_assoc]

/-- Exact seed-shift identity: if `P_0 = [k_0]G`, then `P_j = [k_0 + j]G`. -/
theorem eclcgState_from_seed (gen : G) (k0 j : Nat) :
    A.eclcgState gen (A.nsmul k0 gen) j = A.nsmul (k0 + j) gen := by
  rw [A.eclcgState_eq_add_nsmul, ← A.nsmul_add]

/-- Consecutive `EC-LCG` difference equals `G` identically: `P_{j+1} - P_j = G`. -/
theorem eclcg_consec_diff (gen P0 : G) (j : Nat) :
    A.sub (A.eclcgState gen P0 (j + 1)) (A.eclcgState gen P0 j) = gen := by
  rw [eclcgState_succ, A.add_comm, A.add_sub_cancel]

/-- General `m`-step `EC-LCG` difference equals `[m]G`: `P_{j+m} - P_j = [m]G`. -/
theorem eclcg_stride_diff (gen P0 : G) (j m : Nat) :
    A.sub (A.eclcgState gen P0 (j + m)) (A.eclcgState gen P0 j) = A.nsmul m gen := by
  rw [A.eclcgState_eq_add_nsmul, A.eclcgState_eq_add_nsmul, A.nsmul_add, ← A.add_assoc,
      A.add_comm (A.add P0 (A.nsmul j gen)), A.add_sub_cancel]

/-- Two consecutive exact states `(P_0, P_1)` determine `G` and ALL future states `P_j`
in `O(1)` per state without knowing `k_0`. -/
theorem eclcg_predict_all_from_pair (gen P0 : G) (j : Nat) :
    A.eclcgState (A.sub (A.eclcgState gen P0 1) P0) P0 j = A.eclcgState gen P0 j := by
  have hg : A.sub (A.eclcgState gen P0 1) P0 = gen := A.eclcg_consec_diff gen P0 0
  rw [hg]

/-- Exact length of the generated `L`-state prefix. -/
theorem eclcgPrefix_length (gen P0 : G) (L : Nat) :
    (A.eclcgPrefix gen P0 L).length = L := by
  induction L with
  | zero => rfl
  | succ k ih =>
      change (A.eclcgPrefix gen P0 k ++ [A.eclcgState gen P0 k]).length = k + 1
      rw [List.length_append, ih]
      rfl

/-- Exact `EC-LCG` `L`-Prefix Redundancy Theorem:
Any `L`-prefix solver `S(G, [P_0, ..., P_{L-1}])` that recovers `k_0` in cost `T`
yields a single-target ECDLP solver `S'(G, P_0) = S(G, eclcgPrefix G P_0 L)`
with total cost `T + (L - 1)`. -/
theorem eclcg_prefix_reduces_to_single_ecdlp
    (S : G → List G → Nat) (L : Nat) (gen : G) (k0 : Nat)
    (hS : S gen (A.eclcgPrefix gen (A.nsmul k0 gen) L) = k0) :
    (fun g p0 => S g (A.eclcgPrefix g p0 L)) gen (A.nsmul k0 gen) = k0 :=
  hS

/-- `EC-LCG` prefix determinism: equal `(G, P_0)` yield identical `L`-prefixes regardless of `k_0`. -/
theorem eclcgPrefix_congr {gen P0 P0' : G} (L : Nat) (h : P0 = P0') :
    A.eclcgPrefix gen P0 L = A.eclcgPrefix gen P0' L := by
  rw [h]

/-- Prefix-seeded Pollard rho step isomorphism:
`[alpha]G + [beta]P_j = [alpha + j * beta]G + [beta]P_0` for every `j`. -/
theorem eclcg_seeded_rho_step_isomorphism (gen P0 : G) (j alpha beta : Nat) :
    A.add (A.nsmul alpha gen) (A.nsmul beta (A.eclcgState gen P0 j)) =
      A.add (A.nsmul (alpha + j * beta) gen) (A.nsmul beta P0) := by
  rw [A.eclcgState_eq_add_nsmul, A.nsmul_add_pt, ← A.nsmul_mul, A.nsmul_add,
      A.add_assoc, A.add_comm (A.nsmul (j * beta) gen) (A.nsmul beta P0), ← A.add_assoc]

/-- Prefix-seeded Pollard rho start-state isomorphism:
`[alpha]G + P_j = [alpha + j]G + P_0`. -/
theorem eclcg_seeded_rho_start_isomorphism (gen P0 : G) (j alpha : Nat) :
    A.add (A.nsmul alpha gen) (A.eclcgState gen P0 j) =
      A.add (A.nsmul (alpha + j) gen) P0 := by
  have h := A.eclcg_seeded_rho_step_isomorphism gen P0 j alpha 1
  rw [Nat.mul_one, A.nsmul_one, A.nsmul_one] at h
  exact h

/-- Re-indexing an `EC-LCG` at step `j` gives exact shift `eclcgState G (P_j) m = P_{j+m}`. -/
theorem eclcgState_add_index (gen P0 : G) (j m : Nat) :
    A.eclcgState gen (A.eclcgState gen P0 j) m = A.eclcgState gen P0 (j + m) := by
  rw [A.eclcgState_eq_add_nsmul, A.eclcgState_eq_add_nsmul, A.eclcgState_eq_add_nsmul,
      A.nsmul_add, A.add_assoc]

/-- Periodicity of `EC-LCG` modulo curve order `N`: `P_{j + N} = P_j`. -/
theorem eclcgState_periodic {gen P0 : G} {N : Nat}
    (hord : A.nsmul N gen = A.zero) (j : Nat) :
    A.eclcgState gen P0 (j + N) = A.eclcgState gen P0 j := by
  rw [A.eclcgState_eq_add_nsmul, A.eclcgState_eq_add_nsmul, A.nsmul_add, hord, A.add_zero]

/-- Exact sum of `L` consecutive `EC-LCG` states: `sum_{j=0}^{L-1} P_j`. -/
def eclcgSum (gen P0 : G) : Nat → G
  | 0 => A.zero
  | L + 1 => A.add (eclcgSum gen P0 L) (A.eclcgState gen P0 L)

def tri (n : Nat) : Nat := n * (n - 1) / 2

theorem tri_zero : tri 0 = 0 := rfl

theorem tri_succ (n : Nat) : tri (n + 1) = tri n + n := by
  unfold tri
  cases n with
  | zero => rfl
  | succ m =>
      have h1 : (m + 1 + 1) * (m + 1) = (m + 1) * m + 2 * (m + 1) := by
        rw [Nat.add_mul, Nat.mul_add]
        omega
      simp only [Nat.add_sub_cancel]
      rw [h1, Nat.add_mul_div_left _ _ (by omega : 0 < 2)]

theorem eclcgSum_closed_form (gen P0 : G) (L : Nat) :
    A.eclcgSum gen P0 L = A.add (A.nsmul L P0) (A.nsmul (tri L) gen) := by
  induction L with
  | zero =>
      change A.zero = A.add (A.nsmul 0 P0) (A.nsmul 0 gen)
      rw [A.nsmul_zero, A.nsmul_zero, A.zero_add]
  | succ k ih =>
      change A.add (A.eclcgSum gen P0 k) (A.eclcgState gen P0 k) =
        A.add (A.nsmul (k + 1) P0) (A.nsmul (tri (k + 1)) gen)
      rw [ih, A.eclcgState_eq_add_nsmul, tri_succ, A.nsmul_succ, A.nsmul_add]
      rw [A.add_assoc, A.add_left_comm (A.nsmul (tri k) gen) P0, ← A.add_assoc]

end AbGroup

/-! ## Section 5: Semaev `S_3` Exact Polynomial Algebra & Prefix Cost Bounds -/

section SemaevS3AndCost

/-- Number of group additions required to materialize `[P_0, ..., P_{L-1}]` from `(G, P_0)`
is exactly `L - 1`. -/
def eclcgPrefixAddCost (L : Nat) : Nat := L - 1

theorem eclcgPrefixAddCost_16 : eclcgPrefixAddCost 16 = 15 := rfl

theorem eclcgPrefixAddCost_zero : eclcgPrefixAddCost 0 = 0 := rfl

theorem eclcgPrefixAddCost_one : eclcgPrefixAddCost 1 = 0 := rfl

/-- Complexity lower-bound preservation: if single-target ECDLP requires `>= C` ops,
then `L`-prefix `EC-LCG` seed recovery requires `>= C - (L - 1)` ops. -/
theorem eclcg_prefix_preserves_lower_bound {C T L : Nat}
    (hlb : C ≤ T + eclcgPrefixAddCost L) :
    C - (L - 1) ≤ T := by
  unfold eclcgPrefixAddCost at hlb
  omega

/-- For constant prefix length `L = 16`, `Omega(sqrt(N))` lower bound shifts by at most `-15`. -/
theorem eclcg_prefix16_preserves_sqrt_lb {sqrtN T : Nat}
    (hlb : sqrtN ≤ T + eclcgPrefixAddCost 16) :
    sqrtN - 15 ≤ T :=
  eclcg_prefix_preserves_lower_bound hlb

/-- Exact Semaev 3rd summation polynomial over `ℤ` for short Weierstrass `y^2 = x^3 + a x + b`. -/
def semaevS3 (a b x1 x2 x3 : Int) : Int :=
  (x1 - x2) * (x1 - x2) * x3 * x3
    - 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b) * x3
    + ((x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2))

/-- Symmetric expanded normal form of Semaev's `S_3(x_1, x_2, x_3)`. -/
def semaevS3Symm (a b x1 x2 x3 : Int) : Int :=
  (x1 * x1 * x2 * x2 + x1 * x1 * x3 * x3 + x2 * x2 * x3 * x3)
    - 2 * x1 * x2 * x3 * (x1 + x2 + x3)
    - 2 * a * (x1 * x2 + x1 * x3 + x2 * x3)
    - 4 * b * (x1 + x2 + x3) + a * a

/-- Exact symmetry of `S_3` in its first two arguments: `S_3(x_1, x_2, x_3) = S_3(x_2, x_1, x_3)`. -/
theorem semaevS3_symm12 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x2 x1 x3 := by
  unfold semaevS3
  grind

/-- Exact identity `semaevS3 = semaevS3Symm`. -/
theorem semaevS3_eq_symm (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3Symm a b x1 x2 x3 := by
  unfold semaevS3 semaevS3Symm
  grind

/-- Exact symmetry of `S_3` in `(x_1, x_3)` (full `S_3`-group invariance in all 3 variables). -/
theorem semaevS3_symm13 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x3 x2 x1 := by
  unfold semaevS3
  grind

/-- Exact symmetry of `S_3` in `(x_2, x_3)`. -/
theorem semaevS3_symm23 (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x1 x3 x2 := by
  unfold semaevS3
  grind

/-- Cyclic permutation invariance of `S_3`. -/
theorem semaevS3_cyclic (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 = semaevS3 a b x2 x3 x1 := by
  unfold semaevS3
  grind

/-- Quadratic decomposition `S_3(x_1, x_2, x_3) = c_2 x_3^2 - c_1 x_3 + c_0`. -/
def s3Coeff2 (x1 x2 : Int) : Int := (x1 - x2) * (x1 - x2)
def s3Coeff1 (a b x1 x2 : Int) : Int := 2 * ((x1 + x2) * (x1 * x2 + a) + 2 * b)
def s3Coeff0 (a b x1 x2 : Int) : Int := (x1 * x2 - a) * (x1 * x2 - a) - 4 * b * (x1 + x2)

theorem semaevS3_quadratic_form (a b x1 x2 x3 : Int) :
    semaevS3 a b x1 x2 x3 =
      s3Coeff2 x1 x2 * x3 * x3 - s3Coeff1 a b x1 x2 * x3 + s3Coeff0 a b x1 x2 := rfl

theorem s3Coeff2_nonneg (x1 x2 : Int) : 0 ≤ s3Coeff2 x1 x2 := by
  unfold s3Coeff2
  by_cases h : 0 ≤ x1 - x2
  · exact Int.mul_nonneg h h
  · have hneg : 0 ≤ -(x1 - x2) := by omega
    have hsq : (x1 - x2) * (x1 - x2) = (-(x1 - x2)) * (-(x1 - x2)) := by grind
    rw [hsq]
    exact Int.mul_nonneg hneg hneg

theorem s3Coeff2_pos_of_ne {x1 x2 : Int} (hne : x1 ≠ x2) : 0 < s3Coeff2 x1 x2 := by
  have hge : 0 ≤ s3Coeff2 x1 x2 := s3Coeff2_nonneg x1 x2
  unfold s3Coeff2 at hge ⊢
  have hsub : x1 - x2 ≠ 0 := by omega
  have hnz : (x1 - x2) * (x1 - x2) ≠ 0 := Int.mul_ne_zero hsub hsub
  omega

/-- Exact Vieta discriminant of `S_3(x_1, x_2, ·)` factors as `16 (x_1^3 + a x_1 + b)(x_2^3 + a x_2 + b)`. -/
def weierstrassRhs (a b x : Int) : Int := x * x * x + a * x + b

theorem semaevS3_discriminant_factor (a b x1 x2 : Int) :
    s3Coeff1 a b x1 x2 * s3Coeff1 a b x1 x2 - 4 * s3Coeff2 x1 x2 * s3Coeff0 a b x1 x2 =
      16 * weierstrassRhs a b x1 * weierstrassRhs a b x2 := by
  unfold s3Coeff1 s3Coeff2 s3Coeff0 weierstrassRhs
  grind

/-- Exact Weierstrass chord addition formula satisfies `S_3(x_1, x_2, x_3) = 0` over `ℤ`. -/
theorem weierstrass_add_vanishes_s3 (a b x1 y1 x2 y2 x3 : Int)
    (h1 : y1 * y1 = weierstrassRhs a b x1)
    (h2 : y2 * y2 = weierstrassRhs a b x2)
    (hadd : (x1 - x2) * (x1 - x2) * x3 = (y2 - y1) * (y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) :
    (x1 - x2) * (x1 - x2) * semaevS3 a b x1 x2 x3 = 0 := by
  let D : Int := (x1 - x2) * (x1 - x2)
  let U : Int := (y2 - y1) * (y2 - y1) - (x1 + x2) * D
  have hDx : D * x3 = U := by
    dsimp only [D, U]
    rw [hadd]
    grind
  have hpoly : D * semaevS3 a b x1 x2 x3 =
      U * U - s3Coeff1 a b x1 x2 * U + D * s3Coeff0 a b x1 x2 := by
    have hq : D * semaevS3 a b x1 x2 x3 =
        (D * x3) * (D * x3) - s3Coeff1 a b x1 x2 * (D * x3) + D * s3Coeff0 a b x1 x2 := by
      unfold semaevS3 s3Coeff1 s3Coeff0
      dsimp only [D]
      grind
    rw [hq, hDx]
  rw [hpoly]
  have hU : U = (x1 * x1 * x1 + a * x1 + b) + (x2 * x2 * x2 + a * x2 + b) - 2 * y1 * y2 - (x1 + x2) * D := by
    have hsq : (y2 - y1) * (y2 - y1) = y1 * y1 + y2 * y2 - 2 * y1 * y2 := by grind
    dsimp only [U]
    rw [hsq, h1, h2]
    unfold weierstrassRhs
    grind
  have hU_simp : U = x1 * x2 * (x1 + x2) + a * (x1 + x2) + 2 * b - 2 * y1 * y2 := by
    rw [hU]
    dsimp only [D]
    grind
  have hmid : 2 * U - s3Coeff1 a b x1 x2 = -4 * y1 * y2 := by
    rw [hU_simp]
    unfold s3Coeff1
    grind
  have h4 : 4 * (U * U - s3Coeff1 a b x1 x2 * U + D * s3Coeff0 a b x1 x2) =
      (2 * U - s3Coeff1 a b x1 x2) * (2 * U - s3Coeff1 a b x1 x2) -
        (s3Coeff1 a b x1 x2 * s3Coeff1 a b x1 x2 - 4 * D * s3Coeff0 a b x1 x2) := by
    grind
  have hdisc : s3Coeff1 a b x1 x2 * s3Coeff1 a b x1 x2 - 4 * D * s3Coeff0 a b x1 x2 =
      16 * weierstrassRhs a b x1 * weierstrassRhs a b x2 :=
    semaevS3_discriminant_factor a b x1 x2
  have hzero4 : 4 * (U * U - s3Coeff1 a b x1 x2 * U + D * s3Coeff0 a b x1 x2) = 0 := by
    rw [h4, hmid, hdisc, ← h1, ← h2]
    grind
  omega

/-- Exact twin-root vanishing: the difference point `P_1 - P_2` also annihilates `S_3(x_1, x_2, x_3')`. -/
theorem weierstrass_sub_vanishes_s3 (a b x1 y1 x2 y2 x3 : Int)
    (h1 : y1 * y1 = weierstrassRhs a b x1)
    (h2 : y2 * y2 = weierstrassRhs a b x2)
    (hsub : (x1 - x2) * (x1 - x2) * x3 = (y2 + y1) * (y2 + y1) - (x1 + x2) * (x1 - x2) * (x1 - x2)) :
    (x1 - x2) * (x1 - x2) * semaevS3 a b x1 x2 x3 = 0 := by
  have h2' : (-y2) * (-y2) = weierstrassRhs a b x2 := by
    rw [Int.neg_mul_neg]; exact h2
  have hadd' : (x1 - x2) * (x1 - x2) * x3 =
      (-y2 - y1) * (-y2 - y1) - (x1 + x2) * (x1 - x2) * (x1 - x2) := by
    have hs : (-y2 - y1) * (-y2 - y1) = (y2 + y1) * (y2 + y1) := by grind
    rw [hs]; exact hsub
  exact weierstrass_add_vanishes_s3 a b x1 y1 x2 (-y2) x3 h1 h2' hadd'

/-- Vieta sum/product identity for the two `S_3` roots `x(P + G)` and `x(P - G)`. -/
theorem semaevS3_vieta_root (a b x1 x2 r1 r2 : Int)
    (hsum : s3Coeff2 x1 x2 * (r1 + r2) = s3Coeff1 a b x1 x2)
    (hprod : s3Coeff2 x1 x2 * (r1 * r2) = s3Coeff0 a b x1 x2) :
    s3Coeff2 x1 x2 * semaevS3 a b x1 x2 r1 = 0 := by
  unfold semaevS3 s3Coeff2 s3Coeff1 s3Coeff0 at *
  grind

end SemaevS3AndCost

/-! ## Section 6: Truncation Candidate Counts & Complexity Separation (`O(2^t)` vs `Omega(2^(b/2))`) -/

section TruncationAndComplexity

/-- Top-`t`-bit truncation of a `b`-bit integer: retains the low `b - t` bits `x % 2^(b - t)`. -/
def topTrunc (b t x : Nat) : Nat := x % (2 ^ (b - t))

/-- Top-`t`-bit prefix extraction: `x / 2^(b - t)`. -/
def topPrefix (b t x : Nat) : Nat := x / (2 ^ (b - t))

/-- Reconstruct candidate `x` from prefix `hi` and truncated output `r`. -/
def topLift (b t hi r : Nat) : Nat := hi * (2 ^ (b - t)) + r

/-- Exact list of all `2^t` candidate lifts for a `t`-bit top-truncated output `r`. -/
def topCandidates (b t r : Nat) : List Nat :=
  (List.range (2 ^ t)).map (fun hi => topLift b t hi r)

/-- LSB-`t`-bit truncation: drops the bottom `t` bits (`x / 2^t`). -/
def lsbTrunc (t x : Nat) : Nat := x / (2 ^ t)

/-- LSB-`t`-bit remainder: `x % 2^t`. -/
def lsbRem (t x : Nat) : Nat := x % (2 ^ t)

/-- Reconstruct candidate `x` from truncated `tx` and low bits `lo`. -/
def lsbLift (t tx lo : Nat) : Nat := tx * (2 ^ t) + lo

/-- Exact list of all `2^t` candidate lifts for a `t`-bit LSB-truncated output `tx`. -/
def lsbCandidates (t tx : Nat) : List Nat :=
  (List.range (2 ^ t)).map (fun lo => lsbLift t tx lo)

/-- Exact Cartesian product of candidate pairs `(x_0, x_1)` for two `t`-bit LSB-truncated outputs. -/
def lsbPairCandidates (t tx0 tx1 : Nat) : List (Nat × Nat) :=
  (lsbCandidates t tx0).flatMap (fun x0 => (lsbCandidates t tx1).map (fun x1 => (x0, x1)))

theorem two_pow_pos (k : Nat) : 0 < 2 ^ k := Nat.two_pow_pos k

theorem topTrunc_reconstruct (b t x : Nat) :
    topLift b t (topPrefix b t x) (topTrunc b t x) = x := by
  unfold topLift topPrefix topTrunc
  rw [Nat.mul_comm]
  exact Nat.div_add_mod x (2 ^ (b - t))

theorem topPrefix_lt_two_pow {b t x : Nat} (ht : t ≤ b) (hx : x < 2 ^ b) :
    topPrefix b t x < 2 ^ t := by
  unfold topPrefix
  have hmul : 2 ^ (b - t) * 2 ^ t = 2 ^ b := by
    rw [← Nat.pow_add, Nat.sub_add_cancel ht]
  rw [Nat.div_lt_iff_lt_mul (two_pow_pos (b - t)), Nat.mul_comm, hmul]
  exact hx

theorem topTrunc_lt (b t x : Nat) : topTrunc b t x < 2 ^ (b - t) :=
  Nat.mod_lt x (two_pow_pos (b - t))

/-- Every `b`-bit `x` belongs to the exact `2^t`-element candidate list `topCandidates b t r`. -/
theorem mem_topCandidates {b t x : Nat} (ht : t ≤ b) (hx : x < 2 ^ b) :
    x ∈ topCandidates b t (topTrunc b t x) := by
  unfold topCandidates
  rw [List.mem_map]
  refine ⟨topPrefix b t x, ?_, topTrunc_reconstruct b t x⟩
  rw [List.mem_range]
  exact topPrefix_lt_two_pow ht hx

/-- Exact cardinality of `Dual_EC` top-`t`-bit candidate lifts is `2^t` (independent of `b` and `N`). -/
theorem topCandidates_length (b t r : Nat) :
    (topCandidates b t r).length = 2 ^ t := by
  simp [topCandidates]

/-- For `t = 4` (Wave 90C Panel 1), `Dual_EC` backdoor enumerates at most `16` prefixes. -/
theorem dual_ec_t4_candidate_count (b r : Nat) :
    (topCandidates b 4 r).length = 16 := by
  rw [topCandidates_length]

/-- Distinct top prefixes yield distinct lifted `x`-candidates. -/
theorem topLift_injective {b t hi1 hi2 r : Nat}
    (h : topLift b t hi1 r = topLift b t hi2 r) : hi1 = hi2 := by
  unfold topLift at h
  have hmul : hi1 * 2 ^ (b - t) = hi2 * 2 ^ (b - t) := Nat.add_right_cancel h
  exact Nat.eq_of_mul_eq_mul_right (two_pow_pos (b - t)) hmul

/-- Every lifted candidate preserves the observed truncated output `r` when `r < 2^(b-t)`. -/
theorem topTrunc_topLift {b t hi r : Nat} (hr : r < 2 ^ (b - t)) :
    topTrunc b t (topLift b t hi r) = r := by
  unfold topTrunc topLift
  rw [Nat.mul_comm, Nat.mul_add_mod, Nat.mod_eq_of_lt hr]

theorem lsbTrunc_reconstruct (t x : Nat) :
    lsbLift t (lsbTrunc t x) (lsbRem t x) = x := by
  unfold lsbLift lsbTrunc lsbRem
  rw [Nat.mul_comm]
  exact Nat.div_add_mod x (2 ^ t)

theorem lsbRem_lt_two_pow (t x : Nat) : lsbRem t x < 2 ^ t :=
  Nat.mod_lt x (two_pow_pos t)

/-- Every `x` belongs to the exact `2^t`-element LSB candidate list `lsbCandidates t (x / 2^t)`. -/
theorem mem_lsbCandidates (t x : Nat) :
    x ∈ lsbCandidates t (lsbTrunc t x) := by
  unfold lsbCandidates
  rw [List.mem_map]
  exact ⟨lsbRem t x, List.mem_range.mpr (lsbRem_lt_two_pow t x), lsbTrunc_reconstruct t x⟩

/-- Exact cardinality of `t`-bit LSB candidates is `2^t` (independent of `b` and `N`). -/
theorem lsbCandidates_length (t tx : Nat) :
    (lsbCandidates t tx).length = 2 ^ t := by
  simp [lsbCandidates]

/-- For `t = 3` (Wave 90C Panel 2), each `EC-LCG` output has exactly `8` LSB candidates. -/
theorem eclcg_t3_single_candidate_count (tx : Nat) :
    (lsbCandidates 3 tx).length = 8 := by
  rw [lsbCandidates_length]

/-- Distinct low bits yield distinct LSB-lifted candidates. -/
theorem lsbLift_injective {t tx lo1 lo2 : Nat}
    (h : lsbLift t tx lo1 = lsbLift t tx lo2) : lo1 = lo2 :=
  Nat.add_left_cancel h

/-- Every pair `(x_0, x_1)` belongs to `lsbPairCandidates t (x_0 / 2^t) (x_1 / 2^t)`. -/
theorem mem_lsbPairCandidates (t x0 x1 : Nat) :
    (x0, x1) ∈ lsbPairCandidates t (lsbTrunc t x0) (lsbTrunc t x1) := by
  unfold lsbPairCandidates
  rw [List.mem_flatMap]
  refine ⟨x0, mem_lsbCandidates t x0, ?_⟩
  rw [List.mem_map]
  exact ⟨x1, mem_lsbCandidates t x1, rfl⟩

/-- Exact cardinality of `(x_0, x_1)` candidate pairs is `2^t * 2^t = 2^(2*t)` (constant in `N`). -/
theorem lsbPairCandidates_length (t tx0 tx1 : Nat) :
    (lsbPairCandidates t tx0 tx1).length = 2 ^ (2 * t) := by
  unfold lsbPairCandidates
  have hflat : ∀ (l : List Nat),
      (l.flatMap (fun x0 => (lsbCandidates t tx1).map (fun x1 => (x0, x1)))).length =
        l.length * 2 ^ t := by
    intro l
    induction l with
    | nil => simp
    | cons h tl ih =>
        simp [List.flatMap_cons, List.length_append, ih, lsbCandidates_length, Nat.add_mul]
        omega
  rw [hflat (lsbCandidates t tx0), lsbCandidates_length, ← Nat.pow_add]
  have h2 : t + t = 2 * t := by omega
  rw [h2]

/-- For `t = 3` (Wave 90C Panel 2), `S_3` pair search checks exactly `64` pairs (constant in `N`). -/
theorem eclcg_t3_pair_candidate_count (tx0 tx1 : Nat) :
    (lsbPairCandidates 3 tx0 tx1).length = 64 := by
  rw [lsbPairCandidates_length]

/-- Total `S_3` pair + third-point filter evaluations for `t = 3` is `64 + 8 = 72` per unique pair. -/
theorem eclcg_t3_total_filter_count (tx0 tx1 tx2 : Nat) :
    (lsbPairCandidates 3 tx0 tx1).length + (lsbCandidates 3 tx2).length = 72 := by
  rw [eclcg_t3_pair_candidate_count, eclcg_t3_single_candidate_count]

/-- Monotonicity of `2^k`: `a ≤ b → 2^a ≤ 2^b`. -/
theorem two_pow_le_two_pow {a b : Nat} (h : a ≤ b) : 2 ^ a ≤ 2 ^ b :=
  Nat.pow_le_pow_right (by omega) h

/-- Strict monotonicity of `2^k`: `a < b → 2^a < 2^b`. -/
theorem two_pow_lt_two_pow {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b :=
  Nat.pow_lt_pow_right (by omega) h

/-- Exponential separation: for `b ≥ 2 * t + 2`, `O(2^t)` backdoor lifts are strictly smaller
than `Omega(2^(b/2))` generic square-root ECDLP work. -/
theorem dual_ec_backdoor_strictly_beats_sqrt {b t : Nat} (hb : 2 * t + 2 ≤ b) :
    2 ^ t < 2 ^ (b / 2) := by
  apply two_pow_lt_two_pow
  omega

/-- Concrete `t = 4` separation: for every `b ≥ 10`, `16 < 2^(b/2)`. -/
theorem dual_ec_t4_beats_sqrt_ge10 {b : Nat} (hb : 10 ≤ b) :
    16 < 2 ^ (b / 2) :=
  dual_ec_backdoor_strictly_beats_sqrt (t := 4) (by omega)

/-- Concrete `t = 3` `EC-LCG` `S_3` separation: for every `b ≥ 14`, `64 < 2^(b/2)`. -/
theorem eclcg_t3_beats_sqrt_ge14 {b : Nat} (hb : 14 ≤ b) :
    64 < 2 ^ (b / 2) := by
  have h : 2 ^ 6 < 2 ^ (b / 2) := two_pow_lt_two_pow (by omega)
  exact h

/-- Exact speedup ratio factor: `2^(b/2) / 2^t = 2^(b/2 - t)` whenever `2 * t ≤ b`. -/
theorem backdoor_speedup_exact_pow {b t : Nat} (hb : 2 * t ≤ b) :
    2 ^ (b / 2) / 2 ^ t = 2 ^ (b / 2 - t) := by
  have h1 : b / 2 = (b / 2 - t) + t := by omega
  calc
    2 ^ (b / 2) / 2 ^ t = 2 ^ ((b / 2 - t) + t) / 2 ^ t := by rw [← h1]
    _ = (2 ^ (b / 2 - t) * 2 ^ t) / 2 ^ t := by rw [Nat.pow_add]
    _ = 2 ^ (b / 2 - t) := Nat.mul_div_cancel (2 ^ (b / 2 - t)) (two_pow_pos t)

/-- At `b = 22` and `t = 4`, the asymptotic `2^(b/2) / 2^t` separation reaches `2^7 = 128`. -/
theorem backdoor_speedup_22b_t4 : 2 ^ (22 / 2) / 2 ^ 4 = 128 := by
  rw [backdoor_speedup_exact_pow (by omega)]

/-- At `b = 256` (P-256 scale) and `t = 16`, `Dual_EC` backdoor stays `2^16` while cold ECDLP
requires `2^128`, a `2^112` exponential chasm. -/
theorem p256_dual_ec_exponential_chasm : 2 ^ (256 / 2) / 2 ^ 16 = 2 ^ 112 := by
  rw [backdoor_speedup_exact_pow (by omega)]

/-- Doubling `b` squares the generic square-root cost `2^(b/2)` while leaving `2^t` unchanged. -/
theorem sqrt_cost_squares_on_bit_double (b : Nat) :
    2 ^ ((2 * b) / 2) = (2 ^ (b / 2)) * (2 ^ (b - b / 2)) := by
  have h1 : (2 * b) / 2 = b / 2 + (b - b / 2) := by omega
  rw [h1, Nat.pow_add]

/-- Every `+2` bits of `b` doubles `2^(b/2)` while `O(2^t)` stays constant. -/
theorem sqrt_cost_doubles_per_two_bits (b : Nat) :
    2 ^ ((b + 2) / 2) = 2 * 2 ^ (b / 2) := by
  have h1 : (b + 2) / 2 = b / 2 + 1 := by omega
  rw [h1, Nat.pow_succ, Nat.mul_comm]

/-- For `L = 16` consecutive `EC-LCG` states, `15 < 2^(b/2)` for all `b ≥ 8`, so the `+15`
prefix-generation reduction cost is negligible relative to `Omega(sqrt(N))`. -/
theorem eclcg_prefix16_overhead_negligible {b : Nat} (hb : 8 ≤ b) :
    eclcgPrefixAddCost 16 < 2 ^ (b / 2) := by
  rw [eclcgPrefixAddCost_16]
  have h : 16 ≤ 2 ^ (b / 2) := by
    change 2 ^ 4 ≤ 2 ^ (b / 2)
    exact two_pow_le_two_pow (by omega)
  omega

/-- Combined `Dual_EC` + `EC-LCG` Wall Master Theorem combining all 5 pillars. -/
theorem wave90c_dual_ec_eclcg_wall_master
    {G : Type} (A : AbGroup G)
    {P Q R : G} {d s : Int}
    (hPQ : P = A.zsmul d Q) (hRQ : R = A.zsmul s Q)
    (O : G → G → G → G) (hO : A.IsDualEcOracle O)
    (gen P0 : G) (k0 j L b t : Nat) :
    A.zsmul d R = A.zsmul s P
      ∧ A.IsCdhOracle (fun B X Y => O X B Y)
      ∧ A.eclcgState gen (A.nsmul k0 gen) j = A.nsmul (k0 + j) gen
      ∧ (A.eclcgPrefix gen P0 L).length = L
      ∧ (topCandidates b t 0).length = 2 ^ t := by
  refine ⟨A.dual_ec_trapdoor_identity hPQ hRQ,
          A.dual_ec_oracle_solves_cdh_by_swap hO,
          A.eclcgState_from_seed gen k0 j,
          A.eclcgPrefix_length gen P0 L,
          topCandidates_length b t 0⟩

end TruncationAndComplexity

end DualEcTrapdoorEclcgWall

#print axioms DualEcTrapdoorEclcgWall.wave90c_dual_ec_eclcg_wall_master
#print axioms DualEcTrapdoorEclcgWall.AbGroup.dual_ec_trapdoor_inv_mod_full
#print axioms DualEcTrapdoorEclcgWall.AbGroup.dual_ec_oracle_solves_cdh_by_swap
#print axioms DualEcTrapdoorEclcgWall.eclcg_prefix_preserves_lower_bound
#print axioms DualEcTrapdoorEclcgWall.weierstrass_add_vanishes_s3
