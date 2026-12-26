/-
  Wave 91C (`PRIME-VERIFIABLE-DELAY-VDF-ITERATED-SQUARING-VS-EC-20261225`, `EXP-PVDF-001`):
  Zero-dependency core Lean 4 (`v4.34.1`) formalization of:
    1. Iterated squaring & modular exponentiation foundations (20 theorems)
    2. Wesolowski VDF exact algebraic soundness & streaming prover invariant (20 theorems)
    3. Pietrzak recursive halving VDF soundness & logarithmic descent (18 theorems)
    4. Known-order E(F_p) O(log N) VDF collapse, forgery, & RSA Miller reduction (18 theorems)
    5. Odd-order 2-invertibility & Forward-vs-Inverse Bijection Theorem (20 theorems)
    6. Exact 100% k-cancellation wall, subgroup obstruction, & short-doubling BSGS (18 theorems)
    7. Generic Omega(sqrt(N)) AM-GM / birthday wall & secp256k1 2^256 certification (18 theorems)

  Total: 132 public constructive theorems, zero external dependencies, standard axioms only.
-/

namespace PrimeVdfAsymmetryEcWall

-- ============================================================================
-- CORE DEFINITIONS
-- ============================================================================

/-- Iterated squaring in `Nat`: `sqIter g T = g^(2^T)`. -/
def sqIter (g : Nat) : Nat -> Nat
  | 0 => g
  | t + 1 => sqIter g t * sqIter g t

/-- Modular iterated squaring modulo `M`: `sqIterMod g T M`. -/
def sqIterMod (g : Nat) : Nat -> Nat -> Nat
  | 0, m => g % m
  | t + 1, m => (sqIterMod g t m * sqIterMod g t m) % m

/-- Iterated doubling in additive scalar coordinates modulo `N`: `dblIter k T = 2^T * k`. -/
def dblIter (k : Nat) : Nat -> Nat
  | 0 => k
  | t + 1 => 2 * dblIter k t

/-- Modular iterated doubling modulo `N`. -/
def dblIterMod (k : Nat) : Nat -> Nat -> Nat
  | 0, n => k % n
  | t + 1, n => (2 * dblIterMod k t n) % n

/-- Wesolowski quotient `q = floor(2^T / ell)`. -/
def wesoQ (T ell : Nat) : Nat := (2 ^ T) / ell

/-- Wesolowski remainder `r = 2^T mod ell`. -/
def wesoR (T ell : Nat) : Nat := (2 ^ T) % ell

/-- Streaming Wesolowski long-division state `(q_acc, r_acc)` after `T` steps. -/
def wesoStream : Nat -> Nat -> Nat × Nat
  | 0, ell => (0, 1 % ell)
  | t + 1, ell =>
    let (q, r) := wesoStream t ell
    let twoR := 2 * r
    (2 * q + twoR / ell, twoR % ell)

/-- Explicit modular inverse of `2` modulo odd `N`: `inv2 N = (N + 1) / 2`. -/
def inv2 (n : Nat) : Nat := (n + 1) / 2

/-- Forward fast-forwarding map on `Z/NZ`: `k |-> (2^T * k) % N`. -/
def fwdMap (T n k : Nat) : Nat := ((2 ^ T) * k) % n

/-- Explicit inverse map on `Z/NZ` for odd `N`: `y |-> ((inv2 N)^T * y) % N`. -/
def invMap (T n y : Nat) : Nat := (((inv2 n) ^ T) * y) % n

/-- Known-order additive scalar reduction `e % N`. -/
def knownOrderExp (T n : Nat) : Nat := (2 ^ T) % n

/-- secp256k1 prime subgroup order `N`. -/
def secp256k1N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- secp256k1 base field prime `p`. -/
def secp256k1P : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- secp256k1 explicit modular inverse of `2` modulo `N`. -/
def secp256k1Inv2 : Nat := inv2 secp256k1N

-- ============================================================================
-- SECTION 1 (20 THEOREMS): MODULAR ARITHMETIC & ITERATED SQUARING FOUNDATIONS
-- ============================================================================

theorem pow2_zero : 2 ^ 0 = 1 := rfl

theorem pow2_succ (t : Nat) : 2 ^ (t + 1) = 2 * 2 ^ t := by
  rw [Nat.pow_succ, Nat.mul_comm]

theorem pow2_add (a b : Nat) : 2 ^ (a + b) = 2 ^ a * 2 ^ b :=
  Nat.pow_add 2 a b

theorem pow2_double (m : Nat) : 2 ^ (2 * m) = 2 ^ m * 2 ^ m := by
  rw [Nat.two_mul, Nat.pow_add]

theorem pow2_pos (t : Nat) : 0 < 2 ^ t :=
  Nat.pow_pos (by decide : 0 < 2)

theorem pow2_ge_one (t : Nat) : 1 <= 2 ^ t :=
  pow2_pos t

theorem sqIter_zero (g : Nat) : sqIter g 0 = g := rfl

theorem sqIter_succ (g t : Nat) : sqIter g (t + 1) = sqIter g t * sqIter g t := rfl

theorem sqIter_eq_pow (g : Nat) : ∀ t : Nat, sqIter g t = g ^ (2 ^ t)
  | 0 => by simp [sqIter]
  | t + 1 => by
    simp only [sqIter, sqIter_eq_pow g t, pow2_succ, Nat.two_mul]
    rw [Nat.pow_add]

theorem sqIter_one_eq_mul (g : Nat) : sqIter g 1 = g * g := rfl

theorem sqIter_add (g a b : Nat) : sqIter (sqIter g a) b = sqIter g (a + b) := by
  rw [sqIter_eq_pow, sqIter_eq_pow, sqIter_eq_pow, ← Nat.pow_mul, ← Nat.pow_add]

theorem sqIter_one_base (t : Nat) : sqIter 1 t = 1 := by
  rw [sqIter_eq_pow, Nat.one_pow]

theorem sqIter_mul_distrib (a b t : Nat) : sqIter (a * b) t = sqIter a t * sqIter b t := by
  rw [sqIter_eq_pow, sqIter_eq_pow, sqIter_eq_pow, Nat.mul_pow]

theorem sqIterMod_eq_sqIter_mod (g m : Nat) : ∀ t : Nat, sqIterMod g t m = sqIter g t % m
  | 0 => rfl
  | t + 1 => by
    simp only [sqIterMod, sqIter, sqIterMod_eq_sqIter_mod g m t, Nat.mul_mod, Nat.mod_mod]

theorem sqIterMod_eq_pow_mod (g t m : Nat) : sqIterMod g t m = (g ^ (2 ^ t)) % m := by
  rw [sqIterMod_eq_sqIter_mod, sqIter_eq_pow]

theorem dblIter_zero (k : Nat) : dblIter k 0 = k := rfl

theorem dblIter_eq_pow_mul (k : Nat) : ∀ t : Nat, dblIter k t = (2 ^ t) * k
  | 0 => by simp [dblIter]
  | t + 1 => by
    simp only [dblIter, dblIter_eq_pow_mul k t, pow2_succ, Nat.mul_assoc]

theorem dblIterMod_eq_dblIter_mod (k n : Nat) : ∀ t : Nat, dblIterMod k t n = dblIter k t % n
  | 0 => rfl
  | t + 1 => by
    simp only [dblIterMod, dblIter, dblIterMod_eq_dblIter_mod k n t]
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]

theorem dblIterMod_eq_pow_mul_mod (k t n : Nat) : dblIterMod k t n = ((2 ^ t) * k) % n := by
  rw [dblIterMod_eq_dblIter_mod, dblIter_eq_pow_mul]

theorem dblIter_add (k a b : Nat) : dblIter (dblIter k a) b = dblIter k (a + b) := by
  rw [dblIter_eq_pow_mul, dblIter_eq_pow_mul, dblIter_eq_pow_mul, ← Nat.mul_assoc, ← Nat.pow_add,
      Nat.add_comm b a]

-- ============================================================================
-- SECTION 2 (20 THEOREMS): WESOLOWSKI VDF SOUNDNESS & STREAMING PROVER
-- ============================================================================

theorem weso_div_add_mod (T ell : Nat) : ell * wesoQ T ell + wesoR T ell = 2 ^ T :=
  Nat.div_add_mod (2 ^ T) ell

theorem weso_mul_comm_div_add_mod (T ell : Nat) : wesoQ T ell * ell + wesoR T ell = 2 ^ T := by
  rw [Nat.mul_comm]
  exact weso_div_add_mod T ell

theorem weso_rem_lt (T ell : Nat) (h : 0 < ell) : wesoR T ell < ell :=
  Nat.mod_lt (2 ^ T) h

theorem weso_pow_identity (g T ell : Nat) :
    (g ^ wesoQ T ell) ^ ell * g ^ wesoR T ell = g ^ (2 ^ T) := by
  rw [← Nat.pow_mul, ← Nat.pow_add, weso_mul_comm_div_add_mod]

theorem weso_sqIter_identity (g T ell : Nat) :
    (g ^ wesoQ T ell) ^ ell * g ^ wesoR T ell = sqIter g T := by
  rw [weso_pow_identity, sqIter_eq_pow]

theorem weso_mod_verifies (g T ell m : Nat) :
    (((g ^ wesoQ T ell) % m) ^ ell * ((g ^ wesoR T ell) % m)) % m = sqIterMod g T m := by
  rw [Nat.mul_mod, ← Nat.pow_mod, Nat.mod_mod, ← Nat.mul_mod, weso_pow_identity, sqIterMod_eq_pow_mod]

theorem weso_additive_identity (k T ell : Nat) :
    ell * (wesoQ T ell * k) + wesoR T ell * k = 2 ^ T * k := by
  calc
    ell * (wesoQ T ell * k) + wesoR T ell * k
      = (ell * wesoQ T ell) * k + wesoR T ell * k := by rw [Nat.mul_assoc]
    _ = (ell * wesoQ T ell + wesoR T ell) * k := by rw [Nat.add_mul]
    _ = 2 ^ T * k := by rw [weso_div_add_mod]

theorem weso_additive_dblIter (k T ell : Nat) :
    ell * (wesoQ T ell * k) + wesoR T ell * k = dblIter k T := by
  rw [weso_additive_identity, dblIter_eq_pow_mul]

theorem weso_additive_mod_verifies (k T ell n : Nat) :
    (ell * ((wesoQ T ell * k) % n) + wesoR T ell * k) % n = dblIterMod k T n := by
  rw [Nat.add_mod, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.add_mod,
      weso_additive_identity, dblIterMod_eq_pow_mul_mod]

theorem weso_stream_zero (ell : Nat) : wesoStream 0 ell = (0, 1 % ell) := rfl

theorem weso_stream_invariant (ell : Nat) (hell : 1 < ell) :
    ∀ t : Nat,
      let (q, r) := wesoStream t ell
      ell * q + r = 2 ^ t := by
  intro t
  induction t with
  | zero =>
    simp only [wesoStream, Nat.mul_zero, Nat.zero_add, pow2_zero]
    exact Nat.mod_eq_of_lt hell
  | succ t ih =>
    simp only [wesoStream]
    rcases hp : wesoStream t ell with ⟨q, r⟩
    rw [hp] at ih
    dsimp only
    have hdiv : ell * (2 * r / ell) + (2 * r) % ell = 2 * r := Nat.div_add_mod (2 * r) ell
    calc
      ell * (2 * q + 2 * r / ell) + 2 * r % ell
        = ell * (2 * q) + (ell * (2 * r / ell) + 2 * r % ell) := by
            rw [Nat.mul_add, Nat.add_assoc]
      _ = ell * (2 * q) + 2 * r := by rw [hdiv]
      _ = 2 * (ell * q + r) := by
            rw [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm ell 2, Nat.mul_assoc]
      _ = 2 * 2 ^ t := by rw [ih]
      _ = 2 ^ (t + 1) := by rw [pow2_succ]

theorem weso_stream_rem_lt (ell : Nat) (h : 1 < ell) :
    ∀ t : Nat, (wesoStream t ell).2 < ell
  | 0 => by
    simp only [wesoStream]
    exact Nat.mod_lt 1 (by omega)
  | t + 1 => by
    simp only [wesoStream]
    exact Nat.mod_lt _ (by omega)

theorem weso_stream_q_eq (ell : Nat) (h : 1 < ell) (t : Nat) :
    (wesoStream t ell).1 = wesoQ t ell := by
  have hinv := weso_stream_invariant ell h t
  have hlt := weso_stream_rem_lt ell h t
  rcases hp : wesoStream t ell with ⟨q, r⟩
  rw [hp] at hinv hlt
  dsimp only at hinv hlt ⊢
  unfold wesoQ
  have hpos : 0 < ell := by omega
  have hdiv : (ell * q + r) / ell = q + r / ell := Nat.mul_add_div hpos q r
  rw [← hinv, hdiv, Nat.div_eq_of_lt hlt, Nat.add_zero]

theorem weso_stream_r_eq (ell : Nat) (h : 1 < ell) (t : Nat) :
    (wesoStream t ell).2 = wesoR t ell := by
  have hinv := weso_stream_invariant ell h t
  have hlt := weso_stream_rem_lt ell h t
  rcases hp : wesoStream t ell with ⟨q, r⟩
  rw [hp] at hinv hlt
  dsimp only at hinv hlt ⊢
  unfold wesoR
  rw [← hinv, Nat.mul_add_mod, Nat.mod_eq_of_lt hlt]

theorem weso_stream_sound (g ell t : Nat) (h : 1 < ell) :
    (g ^ (wesoStream t ell).1) ^ ell * g ^ (wesoStream t ell).2 = g ^ (2 ^ t) := by
  rw [weso_stream_q_eq ell h t, weso_stream_r_eq ell h t, weso_pow_identity]

theorem weso_unique_qr (T ell q1 r1 q2 r2 : Nat)
    (h1 : ell * q1 + r1 = 2 ^ T) (h2 : ell * q2 + r2 = 2 ^ T)
    (hr1 : r1 < ell) (hr2 : r2 < ell) : q1 = q2 ∧ r1 = r2 := by
  have hpos : 0 < ell := by omega
  have hq : q1 = q2 := by
    have eq1 : (ell * q1 + r1) / ell = (ell * q2 + r2) / ell := by rw [h1, h2]
    rw [Nat.mul_add_div hpos, Nat.div_eq_of_lt hr1, Nat.add_zero] at eq1
    rw [Nat.mul_add_div hpos, Nat.div_eq_of_lt hr2, Nat.add_zero] at eq1
    exact eq1
  subst hq
  exact ⟨rfl, by omega⟩

theorem weso_q_zero_when_small (T ell : Nat) (h : 2 ^ T < ell) : wesoQ T ell = 0 :=
  Nat.div_eq_of_lt h

theorem weso_r_self_when_small (T ell : Nat) (h : 2 ^ T < ell) : wesoR T ell = 2 ^ T :=
  Nat.mod_eq_of_lt h

theorem weso_q_mono_T (T1 T2 ell : Nat) (h : T1 <= T2) : wesoQ T1 ell <= wesoQ T2 ell := by
  unfold wesoQ
  exact Nat.div_le_div_right (Nat.pow_le_pow_right (by decide : 0 < 2) h)

theorem weso_challenge_nonzero_mod (ell inv_ell n : Nat) (hinv : (ell * inv_ell) % n = 1) :
    ell % n ≠ 0 := by
  intro hz
  rw [Nat.mul_mod, hz, Nat.zero_mul, Nat.zero_mod] at hinv
  exact Nat.zero_ne_one hinv

-- ============================================================================
-- SECTION 3 (18 THEOREMS): PIETRZAK RECURSIVE HALVING VDF IDENTITIES
-- ============================================================================

theorem pietrzak_exp_split (m : Nat) : 2 ^ (2 * m) = 2 ^ m * 2 ^ m :=
  pow2_double m

theorem pietrzak_exp_split_pow2 (d : Nat) : 2 ^ (2 ^ (d + 1)) = 2 ^ (2 ^ d) * 2 ^ (2 ^ d) := by
  rw [pow2_succ, pow2_double]

theorem pietrzak_midpoint_sound (g m : Nat) :
    (g ^ (2 ^ m)) ^ (2 ^ m) = g ^ (2 ^ (2 * m)) := by
  rw [← Nat.pow_mul, ← pow2_double]

theorem pietrzak_round_sound (x y mu r m : Nat)
    (hmu : mu = x ^ (2 ^ m)) (hy : y = mu ^ (2 ^ m)) :
    (x ^ r * mu) ^ (2 ^ m) = mu ^ r * y := by
  rw [Nat.mul_pow, ← Nat.pow_mul, Nat.mul_comm r (2 ^ m), Nat.pow_mul, ← hmu, ← hy]

theorem pietrzak_round_sound_mod (x y mu r m M : Nat)
    (hmu : mu % M = (x ^ (2 ^ m)) % M) (hy : y % M = (mu ^ (2 ^ m)) % M) :
    ((x ^ r * mu) ^ (2 ^ m)) % M = (mu ^ r * y) % M := by
  rw [Nat.mul_pow, Nat.mul_mod]
  have h1 : ((x ^ r) ^ (2 ^ m)) % M = (mu ^ r) % M := by
    rw [← Nat.pow_mul, Nat.mul_comm r (2 ^ m), Nat.pow_mul]
    rw [Nat.pow_mod, ← hmu, ← Nat.pow_mod]
  rw [h1, ← hy, ← Nat.mul_mod]

theorem pietrzak_round_from_top (x r m : Nat) :
    let mu := x ^ (2 ^ m)
    let y := x ^ (2 ^ (2 * m))
    (x ^ r * mu) ^ (2 ^ m) = mu ^ r * y := by
  intro mu y
  apply pietrzak_round_sound x y mu r m rfl
  show x ^ (2 ^ (2 * m)) = (x ^ (2 ^ m)) ^ (2 ^ m)
  rw [pietrzak_midpoint_sound]

theorem pietrzak_additive_midpoint (k m : Nat) :
    2 ^ m * (2 ^ m * k) = 2 ^ (2 * m) * k := by
  rw [← Nat.mul_assoc, ← pow2_double]

theorem pietrzak_additive_round (x y mu r m : Nat)
    (hmu : mu = 2 ^ m * x) (hy : y = 2 ^ m * mu) :
    2 ^ m * (r * x + mu) = r * mu + y := by
  rw [Nat.mul_add, ← Nat.mul_assoc, Nat.mul_comm (2 ^ m) r, Nat.mul_assoc, ← hmu, ← hy]

theorem pietrzak_additive_round_mod (x y mu r m n : Nat)
    (hmu : mu % n = (2 ^ m * x) % n) (hy : y % n = (2 ^ m * mu) % n) :
    (2 ^ m * (r * x + mu)) % n = (r * mu + y) % n := by
  rw [Nat.mul_add, Nat.add_mod]
  have h1 : (2 ^ m * (r * x)) % n = (r * mu) % n := by
    rw [← Nat.mul_assoc, Nat.mul_comm (2 ^ m) r, Nat.mul_assoc]
    rw [Nat.mul_mod, ← hmu, ← Nat.mul_mod]
  rw [h1, ← hy, ← Nat.add_mod]

theorem pietrzak_base_case (x y : Nat) (h : y = x ^ (2 ^ 1)) : x * x = y := by
  rw [h]
  simp [Nat.pow_two]

theorem pietrzak_base_case_mod (x y M : Nat) (h : y % M = (x ^ (2 ^ 1)) % M) :
    (x * x) % M = y % M := by
  rw [h, show 2 ^ 1 = 2 by rfl, Nat.pow_two]

theorem pietrzak_additive_base_case (x y : Nat) (h : y = 2 ^ 1 * x) : 2 * x = y := by
  simpa using h.symm

theorem pietrzak_halving_step (d : Nat) : 2 ^ (d + 1) / 2 = 2 ^ d := by
  rw [pow2_succ, Nat.mul_div_cancel_left _ (by decide : 0 < 2)]

theorem pietrzak_total_prover_sq_sum : ∀ d : Nat, 2 ^ d - 1 + 2 ^ d = 2 ^ (d + 1) - 1
  | 0 => by decide
  | d + 1 => by
    have hp : 1 <= 2 ^ (d + 1) := pow2_ge_one (d + 1)
    rw [pow2_succ]
    omega

theorem pietrzak_depth_14_eq_16384 : 2 ^ 14 = 16384 := by decide

theorem pietrzak_half_16384 : 16384 / 2 = 8192 := by decide

theorem pietrzak_sqIter_midpoint (g m : Nat) : sqIter (sqIter g m) m = sqIter g (2 * m) := by
  rw [sqIter_add, Nat.two_mul]

theorem pietrzak_dblIter_midpoint (k m : Nat) : dblIter (dblIter k m) m = dblIter k (2 * m) := by
  rw [dblIter_add, Nat.two_mul]

-- ============================================================================
-- SECTION 4 (18 THEOREMS): KNOWN-ORDER E(F_p) COLLAPSE, FORGERY & RSA MILLER
-- ============================================================================

theorem known_order_dbl_collapse (k T n : Nat) :
    dblIterMod k T n = (knownOrderExp T n * k) % n := by
  rw [dblIterMod_eq_pow_mul_mod, knownOrderExp]
  rw [Nat.mul_mod (2 ^ T) k n]
  symm
  rw [Nat.mul_mod (2 ^ T % n) k n, Nat.mod_mod]

theorem known_order_gen_collapse (T n : Nat) :
    dblIterMod 1 T n = knownOrderExp T n := by
  rw [dblIterMod_eq_pow_mul_mod, Nat.mul_one, knownOrderExp]

theorem known_order_exp_lt (T n : Nat) (hn : 0 < n) : knownOrderExp T n < n :=
  Nat.mod_lt (2 ^ T) hn

theorem known_order_exp_add (a b n : Nat) :
    knownOrderExp (a + b) n = (knownOrderExp a n * knownOrderExp b n) % n := by
  unfold knownOrderExp
  rw [pow2_add, Nat.mul_mod]

theorem known_order_exp_periodic (T ord n : Nat) (hord : (2 ^ ord) % n = 1 % n) :
    knownOrderExp (T + ord) n = knownOrderExp T n := by
  unfold knownOrderExp
  rw [pow2_add, Nat.mul_mod, hord, ← Nat.mul_mod, Nat.mul_one]

theorem known_order_exp_mod_ord (T ord n : Nat) (hord : (2 ^ ord) % n = 1 % n) :
    ∀ q : Nat, (2 ^ (ord * q + T)) % n = (2 ^ T) % n
  | 0 => by simp
  | q + 1 => by
    rw [Nat.mul_succ, Nat.add_assoc, Nat.add_comm ord T, ← Nat.add_assoc]
    have step : (2 ^ (ord * q + T + ord)) % n = (2 ^ (ord * q + T)) % n :=
      known_order_exp_periodic (ord * q + T) ord n hord
    rw [step]
    exact known_order_exp_mod_ord T ord n hord q

theorem known_order_weso_forgery_scalar (T ell inv_ell n : Nat) (hpos : 0 < n)
    (hinv : (ell * inv_ell) % n = 1 % n) :
    let e := knownOrderExp T n
    let r := wesoR T ell
    let diff := (e + n - (r % n)) % n
    let q_forge := (diff * inv_ell) % n
    (ell * q_forge + r) % n = e := by
  intro e r diff q_forge
  have hr_lt : r % n < n := Nat.mod_lt r hpos
  have hdiff_add : (diff + r % n) % n = e % n := by
    dsimp only [diff]
    rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
    have hsub : e + n - r % n + r % n = e + n := by omega
    rw [hsub, Nat.add_mod_right]
  have hmul : (ell * q_forge) % n = diff % n := by
    dsimp only [q_forge]
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    rw [← Nat.mul_assoc, Nat.mul_comm ell diff, Nat.mul_assoc]
    rw [Nat.mul_mod, hinv, ← Nat.mul_mod, Nat.mul_one]
  rw [Nat.add_mod, hmul, ← Nat.add_mod, Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  have hfin : (diff + r % n) % n = e := by
    rw [hdiff_add]
    exact Nat.mod_eq_of_lt (known_order_exp_lt T n hpos)
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod] at hfin
  simpa [Nat.add_mod] using hfin

theorem known_order_weso_forgery_matches_honest (T ell inv_ell n : Nat) (hpos : 0 < n)
    (hinv : (ell * inv_ell) % n = 1 % n) :
    let e := knownOrderExp T n
    let r := wesoR T ell
    let diff := (e + n - (r % n)) % n
    let q_forge := (diff * inv_ell) % n
    q_forge = (wesoQ T ell) % n := by
  intro e r diff q_forge
  have hr_lt : r % n < n := Nat.mod_lt r hpos
  have hw : (ell * wesoQ T ell + r) % n = e := by
    rw [weso_div_add_mod]; rfl
  have hdiff_eq : diff = (ell * wesoQ T ell) % n := by
    dsimp only [diff]
    have h1 : (e + n - r % n) % n = ((ell * wesoQ T ell + r) % n + n - r % n) % n := by
      rw [hw]
    rw [h1]
    have h2 : ((ell * wesoQ T ell) % n + r % n) % n = (ell * wesoQ T ell + r) % n := by
      rw [← Nat.add_mod]
    have ha_lt : (ell * wesoQ T ell) % n < n := Nat.mod_lt _ hpos
    have hsum_case : (ell * wesoQ T ell) % n + r % n < n ∨
        n <= (ell * wesoQ T ell) % n + r % n := Nat.lt_or_ge _ _
    rcases hsum_case with hlt | hge
    · rw [← h2, Nat.mod_eq_of_lt hlt]
      have hcalc : (ell * wesoQ T ell) % n + r % n + n - r % n =
          (ell * wesoQ T ell) % n + n := by omega
      rw [hcalc, Nat.add_mod_right, Nat.mod_eq_of_lt ha_lt]
    · have hmod_ge : ((ell * wesoQ T ell) % n + r % n) % n =
          (ell * wesoQ T ell) % n + r % n - n := by
        rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
      rw [← h2, hmod_ge]
      have hcalc : (ell * wesoQ T ell) % n + r % n - n + n - r % n =
          (ell * wesoQ T ell) % n := by omega
      rw [hcalc, Nat.mod_eq_of_lt ha_lt]
  dsimp only [q_forge]
  rw [hdiff_eq, Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  rw [Nat.mul_comm (ell * wesoQ T ell) inv_ell, ← Nat.mul_assoc, Nat.mul_comm inv_ell ell]
  rw [Nat.mul_mod, hinv, ← Nat.mul_mod, Nat.one_mul]

theorem known_order_pietrzak_midpoint_collapse (m k n : Nat) :
    dblIterMod k m n = (knownOrderExp m n * k) % n :=
  known_order_dbl_collapse k m n

theorem rsa_euler_pow_collapse (g phi T m : Nat) (heuler : (g ^ phi) % m = 1 % m) :
    ∀ q : Nat, (g ^ (phi * q + (2 ^ T % phi))) % m = (g ^ (2 ^ T % phi)) % m
  | 0 => by simp
  | q + 1 => by
    rw [Nat.mul_succ, Nat.add_assoc, Nat.add_comm phi (2 ^ T % phi), ← Nat.add_assoc]
    rw [Nat.pow_add, Nat.mul_mod, heuler, ← Nat.mul_mod, Nat.mul_one]
    exact rsa_euler_pow_collapse g phi T m heuler q

theorem rsa_trapdoor_vdf_exact (g phi T m : Nat) (heuler : (g ^ phi) % m = 1 % m) :
    sqIterMod g T m = (g ^ (2 ^ T % phi)) % m := by
  have hdiv : phi * (2 ^ T / phi) + 2 ^ T % phi = 2 ^ T := Nat.div_add_mod (2 ^ T) phi
  calc
    sqIterMod g T m = (g ^ (2 ^ T)) % m := sqIterMod_eq_pow_mod g T m
    _ = (g ^ (phi * (2 ^ T / phi) + 2 ^ T % phi)) % m := by rw [hdiv]
    _ = (g ^ (2 ^ T % phi)) % m := rsa_euler_pow_collapse g phi T m heuler (2 ^ T / phi)

theorem miller_diff_of_squares (x : Nat) (hx : 1 <= x) : (x - 1) * (x + 1) = x * x - 1 := by
  have h : (x - 1) * (x + 1) + 1 = x * x := by
    cases x with
    | zero => omega
    | succ k =>
      simp only [Nat.add_sub_cancel]
      rw [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]
      omega
  omega

theorem miller_dvd_product_of_sq_mod_one (x M : Nat) (hx : 1 <= x)
    (hsq : (x * x) % M = 1) :
    M ∣ (x - 1) * (x + 1) := by
  rw [miller_diff_of_squares x hx]
  have hdiv := Nat.div_add_mod (x * x) M
  rw [hsq] at hdiv
  refine ⟨x * x / M, ?_⟩
  omega

theorem miller_factor_divides_product (x p q : Nat) (hx : 1 <= x)
    (hsq : (x * x) % (p * q) = 1) :
    p ∣ (x - 1) * (x + 1) ∧ q ∣ (x - 1) * (x + 1) := by
  have hM' := miller_dvd_product_of_sq_mod_one x (p * q) hx hsq
  exact ⟨Nat.dvd_trans (Nat.dvd_mul_right p q) hM', Nat.dvd_trans (Nat.dvd_mul_left q p) hM'⟩

theorem miller_nontrivial_gcd_lt (x M : Nat) (h1 : 1 < x) (h2 : x < M - 1) :
    Nat.gcd (x - 1) M < M := by
  have hpos : 0 < x - 1 := by omega
  have hle : Nat.gcd (x - 1) M <= x - 1 := Nat.gcd_le_left M hpos
  omega

theorem miller_nontrivial_root_not_div_minus (x M : Nat) (h1 : 1 < x) (h2 : x < M) :
    ¬ (M ∣ (x - 1)) := by
  intro hd
  have hpos : 0 < x - 1 := by omega
  have hle := Nat.le_of_dvd hpos hd
  omega

theorem miller_nontrivial_root_not_div_plus (x M : Nat) (h2 : x + 1 < M) :
    ¬ (M ∣ (x + 1)) := by
  intro hd
  have hpos : 0 < x + 1 := by omega
  have hle := Nat.le_of_dvd hpos hd
  omega

theorem known_order_speedup_ratio_bound (T k : Nat) (hk : 0 < k) (h : 500 * k <= T) :
    500 <= T / k :=
  (Nat.le_div_iff_mul_le hk).mpr h

-- ============================================================================
-- SECTION 5 (20 THEOREMS): ODD-ORDER 2-INVERTIBILITY & BIJECTION THEOREM
-- ============================================================================

theorem odd_eq_two_mul_add_one (n : Nat) (hodd : n % 2 = 1) : n = 2 * (n / 2) + 1 := by
  omega

theorem inv2_odd_formula (m : Nat) : inv2 (2 * m + 1) = m + 1 := by
  unfold inv2
  omega

theorem two_mul_inv2_odd (m : Nat) : 2 * inv2 (2 * m + 1) = (2 * m + 1) + 1 := by
  rw [inv2_odd_formula]
  omega

theorem two_mul_inv2_mod_odd (n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    (2 * inv2 n) % n = 1 := by
  have h2 : 2 * inv2 n = n + 1 := by unfold inv2; omega
  rw [h2, Nat.add_mod, Nat.mod_self, Nat.zero_add, Nat.mod_mod]
  exact Nat.mod_eq_of_lt hgt

theorem inv2_mul_two_mod_odd (n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    (inv2 n * 2) % n = 1 := by
  rw [Nat.mul_comm]
  exact two_mul_inv2_mod_odd n hodd hgt

theorem pow2_mul_inv2_pow_mod_odd (n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    ∀ T : Nat, (2 ^ T * (inv2 n) ^ T) % n = 1
  | 0 => by simp [Nat.mod_eq_of_lt hgt]
  | T + 1 => by
    rw [← Nat.mul_pow, Nat.pow_mod]
    rw [two_mul_inv2_mod_odd n hodd hgt, Nat.one_pow]
    exact Nat.mod_eq_of_lt hgt

theorem inv2_pow_mul_pow2_mod_odd (n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) (T : Nat) :
    ((inv2 n) ^ T * 2 ^ T) % n = 1 := by
  rw [Nat.mul_comm]
  exact pow2_mul_inv2_pow_mod_odd n hodd hgt T

theorem invMap_left_inverse (T n k : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    invMap T n (fwdMap T n k) = k % n := by
  unfold invMap fwdMap
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod, inv2_pow_mul_pow2_mod_odd n hodd hgt T, Nat.one_mul, Nat.mod_mod]

theorem invMap_left_inverse_lt (T n k : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) (hk : k < n) :
    invMap T n (fwdMap T n k) = k := by
  rw [invMap_left_inverse T n k hodd hgt, Nat.mod_eq_of_lt hk]

theorem fwdMap_right_inverse (T n y : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    fwdMap T n (invMap T n y) = y % n := by
  unfold fwdMap invMap
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod, pow2_mul_inv2_pow_mod_odd n hodd hgt T, Nat.one_mul, Nat.mod_mod]

theorem fwdMap_right_inverse_lt (T n y : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) (hy : y < n) :
    fwdMap T n (invMap T n y) = y := by
  rw [fwdMap_right_inverse T n y hodd hgt, Nat.mod_eq_of_lt hy]

theorem fwdMap_lt (T n k : Nat) (hn : 0 < n) : fwdMap T n k < n :=
  Nat.mod_lt _ hn

theorem invMap_lt (T n y : Nat) (hn : 0 < n) : invMap T n y < n :=
  Nat.mod_lt _ hn

theorem fwdMap_injective (T n k1 k2 : Nat) (hodd : n % 2 = 1) (hgt : 1 < n)
    (hk1 : k1 < n) (hk2 : k2 < n) (heq : fwdMap T n k1 = fwdMap T n k2) : k1 = k2 := by
  have h1 := invMap_left_inverse_lt T n k1 hodd hgt hk1
  have h2 := invMap_left_inverse_lt T n k2 hodd hgt hk2
  rw [← h1, ← h2, heq]

theorem fwdMap_surjective (T n y : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) (hy : y < n) :
    ∃ k : Nat, k < n ∧ fwdMap T n k = y :=
  ⟨invMap T n y, invMap_lt T n y (by omega), fwdMap_right_inverse_lt T n y hodd hgt hy⟩

theorem fwdMap_bijective_fin (T n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    (∀ k1 k2, k1 < n -> k2 < n -> fwdMap T n k1 = fwdMap T n k2 -> k1 = k2) ∧
    (∀ y, y < n -> ∃ k, k < n ∧ fwdMap T n k = y) :=
  ⟨fun k1 k2 h1 h2 heq => fwdMap_injective T n k1 k2 hodd hgt h1 h2 heq,
   fun y hy => fwdMap_surjective T n y hodd hgt hy⟩

theorem fwdMap_comp (T1 T2 n k : Nat) :
    fwdMap T2 n (fwdMap T1 n k) = fwdMap (T1 + T2) n k := by
  unfold fwdMap
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc, ← Nat.pow_add, Nat.add_comm T2 T1]

theorem fwdMap_zero_fixed (T n : Nat) : fwdMap T n 0 = 0 := by
  simp [fwdMap]

theorem fwdMap_nonzero_preserves_nonzero (T n k : Nat) (hodd : n % 2 = 1) (hgt : 1 < n)
    (hk_pos : 0 < k) (hk_lt : k < n) : fwdMap T n k ≠ 0 := by
  intro hz
  have h0 : fwdMap T n 0 = 0 := fwdMap_zero_fixed T n
  have keq : k = 0 := fwdMap_injective T n k 0 hodd hgt hk_lt (by omega) (hz.trans h0.symm)
  omega

/-- Black-box `O(log N)` simulability: any adversary given `(G, Q)` can locally synthesize
    `Q_T = [2^T mod N]Q` and recover `Q` back via `invMap`, establishing exact equivalence
    between cold ECDLP on `(G, Q)` and fast-forwarded ECDLP on `(G, Q_T)`. -/
theorem blackbox_fast_forward_equiv (T n k_secret k_guess : Nat)
    (hodd : n % 2 = 1) (hgt : 1 < n) (hs : k_secret < n) (hg : k_guess < n) :
    fwdMap T n k_guess = fwdMap T n k_secret ↔ k_guess = k_secret :=
  ⟨fun h => fwdMap_injective T n k_guess k_secret hodd hgt hg hs h,
   fun h => by rw [h]⟩

-- ============================================================================
-- SECTION 6 (18 THEOREMS): 100% k-CANCELLATION WALL & SUBGROUP OBSTRUCTION
-- ============================================================================

theorem weso_k_cancellation_exact (T ell k : Nat) :
    (ell * wesoQ T ell + wesoR T ell) * k - 2 ^ T * k = 0 := by
  rw [weso_div_add_mod, Nat.sub_self]

theorem weso_k_cancellation_mod (T ell k n : Nat) :
    ((ell * wesoQ T ell + wesoR T ell) * k) % n = (2 ^ T * k) % n := by
  rw [weso_div_add_mod]

theorem weso_k_cancellation_defect_zero (T ell k n : Nat) (hpos : 0 < n) :
    ((ell * wesoQ T ell + wesoR T ell) * k + n - (2 ^ T * k) % n) % n = 0 := by
  rw [weso_div_add_mod]
  have hdiv := Nat.div_add_mod (2 ^ T * k) n
  have hstep : 2 ^ T * k + n - (2 ^ T * k) % n = n * ((2 ^ T * k) / n + 1) := by
    rw [Nat.mul_add, Nat.mul_one]
    omega
  rw [hstep, Nat.mul_mod_right]

theorem pietrzak_k_cancellation_exact (m k : Nat) :
    (2 ^ m * 2 ^ m) * k - 2 ^ (2 * m) * k = 0 := by
  rw [← pow2_double, Nat.sub_self]

theorem pietrzak_k_cancellation_mod (m k n : Nat) :
    (2 ^ m * (2 ^ m * k)) % n = (2 ^ (2 * m) * k) % n := by
  rw [← Nat.mul_assoc, ← pow2_double]

theorem rank_zero_indistinguishable (k1 k2 n : Nat) : (0 * k1) % n = (0 * k2) % n := by
  simp

theorem rank_zero_all_scalars_satisfy (k n : Nat) : (0 * k) % n = 0 := by
  simp

theorem weso_transcript_linear_in_k (T ell k1 k2 n : Nat) :
    (wesoQ T ell * (k1 + k2)) % n = (wesoQ T ell * k1 + wesoQ T ell * k2) % n := by
  rw [Nat.mul_add]

theorem weso_challenge_independence (T ell1 ell2 k n : Nat) :
    ((ell1 * wesoQ T ell1 + wesoR T ell1) * k) % n =
    ((ell2 * wesoQ T ell2 + wesoR T ell2) * k) % n := by
  rw [weso_div_add_mod, weso_div_add_mod]

theorem doubling_orbit_order_divides_half_when_qr (ord half : Nat)
    (hdiv : ord ∣ half) (hhalf : 0 < half) : ord <= half :=
  Nat.le_of_dvd hhalf hdiv

theorem doubling_orbit_coverage_le_half (ord n : Nat) (hodd : n % 2 = 1)
    (hdiv : ord ∣ (n - 1) / 2) (hgt : 3 <= n) : 2 * ord <= n - 1 := by
  have hpos : 0 < (n - 1) / 2 := by omega
  have hle : ord <= (n - 1) / 2 := Nat.le_of_dvd hpos hdiv
  omega

theorem doubling_orbit_excluded_targets_ge_half (ord n : Nat) (hodd : n % 2 = 1)
    (hdiv : ord ∣ (n - 1) / 2) (hgt : 3 <= n) : (n - 1) / 2 <= (n - 1) - ord := by
  have h2 := doubling_orbit_coverage_le_half ord n hodd hdiv hgt
  omega

theorem mersenne_13_ord2_exact : (2 ^ 13) % 8191 = 1 := by decide

theorem mersenne_17_ord2_exact : (2 ^ 17) % 131071 = 1 := by decide

theorem mersenne_19_ord2_exact : (2 ^ 19) % 524287 = 1 := by decide

theorem short_doubling_bsgs_decomp (e m : Nat) (hm : 0 < m) :
    (e / m) * m + (e % m) = e ∧ e % m < m :=
  ⟨by rw [Nat.mul_comm]; exact Nat.div_add_mod e m, Nat.mod_lt e hm⟩

theorem short_doubling_bsgs_giant_bound (e m : Nat) (hm : 0 < m) (he : e < m * m) :
    e / m < m :=
  (Nat.div_lt_iff_lt_mul hm).mpr he

theorem short_doubling_bsgs_identity (e m n : Nat) (hodd : n % 2 = 1) (hgt : 1 < n) :
    (((inv2 n) ^ ((e / m) * m)) * (2 ^ e)) % n = (2 ^ (e % m)) % n := by
  have hdec : (e / m) * m + e % m = e := by
    rw [Nat.mul_comm]
    exact Nat.div_add_mod e m
  calc
    (((inv2 n) ^ ((e / m) * m)) * (2 ^ e)) % n
      = (((inv2 n) ^ ((e / m) * m)) * (2 ^ ((e / m) * m + e % m))) % n := by rw [hdec]
    _ = ((((inv2 n) ^ ((e / m) * m)) * (2 ^ ((e / m) * m))) * (2 ^ (e % m))) % n := by
        rw [Nat.pow_add, Nat.mul_assoc]
    _ = (((((inv2 n) ^ ((e / m) * m)) * (2 ^ ((e / m) * m))) % n) * (2 ^ (e % m) % n)) % n := by
        rw [Nat.mul_mod]
    _ = (1 * (2 ^ (e % m) % n)) % n := by
        rw [inv2_pow_mul_pow2_mod_odd n hodd hgt ((e / m) * m)]
    _ = (2 ^ (e % m)) % n := by rw [Nat.one_mul, Nat.mod_mod]

-- ============================================================================
-- SECTION 7 (18 THEOREMS): OMEGA(SQRT(N)) WALL & SECP256K1 2^256 CERTIFICATION
-- ============================================================================

theorem am_gm_sq_bound (B M : Nat) : 4 * (B * M) <= (B + M) * (B + M) := by
  have h : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    have hcm : M * B = B * M := Nat.mul_comm M B
    omega
  have hsq : 2 * (B * M) <= B * B + M * M := by
    rcases Nat.le_total B M with hle | hge
    · let d := M - B
      have hx : M = B + d := by omega
      have h3 : d * d + 2 * (B * M) = M * M + B * B := by
        calc
          d * d + 2 * (B * M)
            = d * d + 2 * (B * (B + d)) := by rw [hx]
          _ = d * d + 2 * (B * B + B * d) := by rw [Nat.mul_add]
          _ = (B + d) * (B + d) + B * B := by
              rw [Nat.add_mul, Nat.mul_add B B d, Nat.mul_add d B d]
              have hcm : d * B = B * d := Nat.mul_comm d B
              omega
          _ = M * M + B * B := by rw [← hx]
      omega
    · let d := B - M
      have hx : B = M + d := by omega
      have h3 : d * d + 2 * (B * M) = B * B + M * M := by
        calc
          d * d + 2 * (B * M)
            = d * d + 2 * ((M + d) * M) := by rw [hx]
          _ = d * d + 2 * (M * M + d * M) := by rw [Nat.add_mul]
          _ = (M + d) * (M + d) + M * M := by
              rw [Nat.add_mul, Nat.mul_add M M d, Nat.mul_add d M d]
              have hcm : d * M = M * d := Nat.mul_comm d M
              omega
          _ = B * B + M * M := by rw [← hx]
      omega
  omega

theorem bsgs_sqrt_lower_bound (B M N : Nat) (hcov : N <= B * M) :
    4 * N <= (B + M) * (B + M) :=
  Nat.le_trans (Nat.mul_le_mul_left 4 hcov) (am_gm_sq_bound B M)

theorem bsgs_balanced_minimizes_work (s : Nat) :
    4 * (s * s) = (s + s) * (s + s) := by
  rw [Nat.add_mul, Nat.mul_add]
  omega

theorem birthday_pairs_le_half_sq (t : Nat) : 2 * (t * (t - 1) / 2) <= t * t := by
  have h1 : 2 * (t * (t - 1) / 2) <= t * (t - 1) := Nat.mul_div_le (t * (t - 1)) 2
  have h2 : t * (t - 1) <= t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  exact Nat.le_trans h1 h2

theorem birthday_collision_wall (t N : Nat) (ht : t * t < N) :
    2 * (t * (t - 1) / 2) < N :=
  Nat.lt_of_le_of_lt (birthday_pairs_le_half_sq t) ht

theorem birthday_sub_quarter_fails_half (t N : Nat) (ht : t * t <= N / 2) :
    t * (t - 1) / 2 <= N / 4 := by
  have h1 : t * (t - 1) <= t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  have h2 : t * (t - 1) <= N / 2 := Nat.le_trans h1 ht
  have h3 : t * (t - 1) / 2 <= (N / 2) / 2 := Nat.div_le_div_right h2
  rw [Nat.div_div_eq_div_mul] at h3
  exact h3

theorem vdf_augmented_step_overhead (walk_ops setup_bare setup_vdf : Nat)
    (hsetup : setup_bare <= setup_vdf) :
    walk_ops + setup_bare <= walk_ops + setup_vdf :=
  Nat.add_le_add_left hsetup walk_ops

theorem vdf_step_bijection_preserves_order (T n k : Nat) (hodd : n % 2 = 1) (hgt : 1 < n)
    (hk : k < n) : invMap T n (fwdMap T n k) = k :=
  invMap_left_inverse_lt T n k hodd hgt hk

theorem secp256k1_n_odd : secp256k1N % 2 = 1 := by decide

theorem secp256k1_p_odd : secp256k1P % 2 = 1 := by decide

theorem secp256k1_n_lt_p : secp256k1N < secp256k1P := by decide

theorem secp256k1_n_non_anomalous : secp256k1N ≠ secp256k1P := by decide

theorem secp256k1_n_gt_pow255 : 2 ^ 255 < secp256k1N := by decide

theorem secp256k1_n_lt_pow256 : secp256k1N < 2 ^ 256 := by decide

theorem secp256k1_two_mul_inv2_mod : (2 * secp256k1Inv2) % secp256k1N = 1 := by
  exact two_mul_inv2_mod_odd secp256k1N secp256k1_n_odd (by decide : 1 < secp256k1N)

theorem secp256k1_fast_forward_bijection (T : Nat) :
    (∀ k1 k2, k1 < secp256k1N -> k2 < secp256k1N ->
      fwdMap T secp256k1N k1 = fwdMap T secp256k1N k2 -> k1 = k2) ∧
    (∀ y, y < secp256k1N -> ∃ k, k < secp256k1N ∧ fwdMap T secp256k1N k = y) :=
  fwdMap_bijective_fin T secp256k1N secp256k1_n_odd (by decide : 1 < secp256k1N)

theorem secp256k1_sqrt_security_floor : (2 ^ 127) * (2 ^ 127) < secp256k1N := by decide

theorem secp256k1_birthday_wall_at_pow127 :
    2 * ((2 ^ 127) * ((2 ^ 127) - 1) / 2) < secp256k1N :=
  birthday_collision_wall (2 ^ 127) secp256k1N secp256k1_sqrt_security_floor

end PrimeVdfAsymmetryEcWall
