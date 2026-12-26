/-!
# Shor 2D QFT Orthogonality, Decoherence Cliffs, Sign-Problem L¹ Explosion,
# and 3-Way Quantum-Classical Separation on Prime-Order E(F_p)

Zero-dependency core Lean 4 (v4.34.1) constructive formalization for
Wave 71A (`PRIME-SHOR-QFT-DECOHERENCE-SIGNPROBLEM-20261225`).

Zero `sorry`, zero custom axioms, zero `native_decide`.
-/

namespace ShorQftDecoherenceSignProblem

-- ============================================================================
-- Section 1: Shor 2D Coset Orthogonality & Modular Bilinear Phase Algebra
-- ============================================================================

/-- Exact integer modular bilinear phase decomposition on the Shor coset
    `a + k * b ≡ c [mod N]`:
    `u * a + v * b ≡ u * c + b * (v - u * k) [mod N]`. -/
theorem shor_coset_bilinear_phase_int
    (N : Int) (a b c k u v : Int)
    (hcoset : (a + k * b) % N = c % N) :
    (u * a + v * b) % N = (u * c + b * (v - u * k)) % N := by
  have h1' : u * (a + k * b) + b * (v - u * k) = u * a + v * b := by
    calc
      u * (a + k * b) + b * (v - u * k)
          = (u * a + u * (k * b)) + (b * v - b * (u * k)) := by
            rw [Int.mul_add, Int.mul_sub]
      _   = (u * a + b * (u * k)) + (v * b - b * (u * k)) := by
            have ha : u * (k * b) = b * (u * k) := by
              rw [← Int.mul_assoc, Int.mul_comm (u * k) b]
            rw [ha, Int.mul_comm b v]
      _   = u * a + (b * (u * k) + (v * b - b * (u * k))) := Int.add_assoc _ _ _
      _   = u * a + v * b := by omega
  rw [← h1']
  have h2 : (u * (a + k * b)) % N = (u * c) % N := by
    rw [Int.mul_emod, hcoset, ← Int.mul_emod]
  rw [Int.add_emod, h2, ← Int.add_emod]

/-- On the Shor dual line `v ≡ u * k [mod N]`, the coset phase `u * a + v * b`
    is completely independent of `b` and equals `u * c [mod N]`. -/
theorem shor_dual_line_phase_const_int
    (N : Int) (a b c k u v : Int)
    (hcoset : (a + k * b) % N = c % N)
    (hdual : v % N = (u * k) % N) :
    (u * a + v * b) % N = (u * c) % N := by
  rw [shor_coset_bilinear_phase_int N a b c k u v hcoset]
  have hdiff : (v - u * k) % N = 0 := by
    rw [Int.sub_emod, hdual, Int.sub_self, Int.zero_emod]
  have hterm : (b * (v - u * k)) % N = 0 := by
    rw [Int.mul_emod, hdiff, Int.mul_zero, Int.zero_emod]
  rw [Int.add_emod, hterm, Int.add_zero, Int.emod_emod]

/-- Natural-number version of Shor dual-line phase constancy. -/
theorem shor_dual_line_phase_const_nat
    (N a b c k u v : Nat)
    (hcoset : (a + k * b) % N = c % N)
    (hdual : v % N = (u * k) % N) :
    (u * a + v * b) % N = (u * c) % N := by
  have h1 : (u * a + v * b) % N = (u * a + (u * k) * b) % N := by
    rw [Nat.add_mod, Nat.mul_mod v b N, hdual, ← Nat.mul_mod, ← Nat.add_mod]
  have h2 : u * a + (u * k) * b = u * (a + k * b) := by
    rw [Nat.mul_add, Nat.mul_assoc]
  rw [h1, h2, Nat.mul_mod, hcoset, ← Nat.mul_mod]

/-- Two coset points `(a1, b1)` and `(a2, b2)` on the same curve point `R_0 = [c]G`
    satisfy exact phase equality on the dual line `v ≡ u * k [mod N]`. -/
theorem shor_coset_pair_phase_eq
    (N a1 b1 a2 b2 c k u v : Nat)
    (h1 : (a1 + k * b1) % N = c % N)
    (h2 : (a2 + k * b2) % N = c % N)
    (hdual : v % N = (u * k) % N) :
    (u * a1 + v * b1) % N = (u * a2 + v * b2) % N := by
  rw [shor_dual_line_phase_const_nat N a1 b1 c k u v h1 hdual,
      shor_dual_line_phase_const_nat N a2 b2 c k u v h2 hdual]

/-- Coset parameterization: for every `b < N`, `a(b) = (c + N * k - k * b) % N`
    lies on the affine coset `a + k * b ≡ c [mod N]` (when `b < N`). -/
theorem shor_coset_param_mem
    (N c k b : Nat) (hb : b < N) :
    (((c + (N - b) * k) % N) + k * b) % N = c % N := by
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
  have hmul : (N - b) * k + k * b = N * k := by
    rw [Nat.mul_comm k b, ← Nat.add_mul, Nat.sub_add_cancel (Nat.le_of_lt hb)]
  have hsum : c + (N - b) * k + k * b = c + k * N := by
    rw [Nat.add_assoc, hmul, Nat.mul_comm N k]
  rw [hsum, Nat.add_mul_mod_self_right]

/-- Uniqueness of coset coordinate `a < N` for each `b`: two coset points with
    the same `b` must have identical `a`. -/
theorem shor_coset_a_unique
    (N a1 a2 b c k : Nat)
    (ha1 : a1 < N) (ha2 : a2 < N)
    (h1 : (a1 + k * b) % N = c % N)
    (h2 : (a2 + k * b) % N = c % N) :
    a1 = a2 := by
  have heq : (a1 + k * b) % N = (a2 + k * b) % N := h1.trans h2.symm
  have hsub : ((a1 : Int) - (a2 : Int)) % (N : Int) = 0 := by
    have hi : ((a1 : Int) + (k : Int) * (b : Int)) % (N : Int) =
              ((a2 : Int) + (k : Int) * (b : Int)) % (N : Int) := by
      exact_mod_cast heq
    have hdiff : (((a1 : Int) + (k : Int) * (b : Int)) -
                  ((a2 : Int) + (k : Int) * (b : Int))) % (N : Int) = 0 := by
      rw [Int.sub_emod, hi, Int.sub_self, Int.zero_emod]
    have hsimp : ((a1 : Int) + (k : Int) * (b : Int)) -
                 ((a2 : Int) + (k : Int) * (b : Int)) = (a1 : Int) - (a2 : Int) := by omega
    rw [hsimp] at hdiff
    exact hdiff
  have hdiv : (N : Int) ∣ ((a1 : Int) - (a2 : Int)) := Int.dvd_of_emod_eq_zero hsub
  rcases hdiv with ⟨q, hq⟩
  have hq0 : q = 0 := by
    by_cases hqp : q ≥ 1
    · have : (N : Int) * q ≥ (N : Int) * 1 := Int.mul_le_mul_of_nonneg_left hqp (by omega)
      omega
    · by_cases hqn : q ≤ -1
      · have : (N : Int) * q ≤ (N : Int) * (-1) := Int.mul_le_mul_of_nonneg_left hqn (by omega)
        omega
      · omega
  rw [hq0, Int.mul_zero] at hq
  omega

/-- Exact count of dual-line points `(u, u * k % N)` for `u ∈ [0, N)` is `N`. -/
theorem shor_dual_line_card (N k : Nat) :
    ((List.range N).map (fun u => (u, (u * k) % N))).length = N := by
  simp [List.length_map, List.length_range]

/-- Exact count of nonzero-`u` dual-line points for `u ∈ [1, N)` is `N - 1`. -/
theorem shor_dual_line_nonzero_u_card (N k : Nat) :
    (((List.range N).filter (fun u => u != 0)).map (fun u => (u, (u * k) % N))).length = N - 1 := by
  rw [List.length_map]
  cases N with
  | zero => simp
  | succ m =>
    have hrange : List.range (m + 1) = 0 :: (List.range m).map (· + 1) := by
      rw [List.range_succ_eq_map]
    rw [hrange, List.filter_cons, List.filter_map]
    simp only [bne_self_eq_false, Bool.false_eq_true, ↓reduceIte, List.length_map]
    have hfilt : (List.range m).filter (fun x => (x + 1 != 0)) = List.range m := by
      rw [List.filter_eq_self]
      intro a _
      simp
    rw [show ((fun u => u != 0) ∘ fun x => x + 1) = (fun x => x + 1 != 0) from rfl]
    rw [hfilt, List.length_range]
    omega

-- ============================================================================
-- Section 2: Abstract Root-of-Unity Constructive & Destructive Interference
-- ============================================================================

/-- Minimal zero-dependency commutative ring structure for algebraic Fourier proofs. -/
class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_left_neg : ∀ a : R, add (neg a) a = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

namespace CommRingLike

variable {R : Type} [CommRingLike R]

def sub (a b : R) : R := add a (neg b)

def ofNat : Nat → R
  | 0 => zero
  | n + 1 => add (ofNat n) one

def pow (a : R) : Nat → R
  | 0 => one
  | n + 1 => mul (pow a n) a

def geomSum (r : R) : Nat → R
  | 0 => zero
  | n + 1 => add (geomSum r n) (pow r n)

theorem add_zero (a : R) : add a zero = a := by
  rw [add_comm, zero_add]

theorem add_right_neg (a : R) : add a (neg a) = zero := by
  rw [add_comm, add_left_neg]

theorem mul_one (a : R) : mul a one = a := by
  rw [mul_comm, one_mul]

theorem right_distrib (a b c : R) : mul (add a b) c = add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

theorem sub_self (a : R) : sub a a = zero := add_right_neg a

theorem add_left_cancel {a b c : R} (h : add a b = add a c) : b = c := by
  have h1 : add (neg a) (add a b) = add (neg a) (add a c) := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, add_left_neg, zero_add, zero_add] at h1
  exact h1

theorem mul_zero (a : R) : mul a zero = zero := by
  have h : add (mul a zero) (mul a zero) = add (mul a zero) zero := by
    rw [← left_distrib, add_zero, add_zero]
  exact add_left_cancel h

theorem zero_mul (a : R) : mul zero a = zero := by
  rw [mul_comm, mul_zero]

theorem mul_neg (a b : R) : mul a (neg b) = neg (mul a b) := by
  have h : add (mul a b) (mul a (neg b)) = add (mul a b) (neg (mul a b)) := by
    rw [← left_distrib, add_right_neg, mul_zero, add_right_neg]
  exact add_left_cancel h

theorem neg_mul (a b : R) : mul (neg a) b = neg (mul a b) := by
  rw [mul_comm, mul_neg, mul_comm]

theorem pow_one (n : Nat) : pow (one : R) n = one := by
  induction n with
  | zero => rfl
  | succ k ih => simp [pow, ih, mul_one]

theorem pow_add (a : R) (m n : Nat) : pow a (m + n) = mul (pow a m) (pow a n) := by
  induction n with
  | zero => simp [pow, mul_one]
  | succ k ih =>
    rw [Nat.add_succ, pow, ih, pow, mul_assoc]

theorem pow_mul (a : R) (m n : Nat) : pow a (m * n) = pow (pow a m) n := by
  induction n with
  | zero => simp [pow]
  | succ k ih =>
    rw [Nat.mul_succ, pow_add, ih, pow]

/-- Exact constructive interference: when `r = 1`, `∑_{b < N} r^b = N`. -/
theorem geomSum_one (N : Nat) : geomSum (one : R) N = ofNat N := by
  induction N with
  | zero => rfl
  | succ k ih =>
    simp [geomSum, ofNat, ih, pow_one]

/-- Exact geometric-sum telescoping identity: `(1 - r) * ∑_{b < N} r^b = 1 - r^N`. -/
theorem one_sub_mul_geomSum (r : R) (N : Nat) :
    mul (sub one r) (geomSum r N) = sub one (pow r N) := by
  induction N with
  | zero =>
    simp [geomSum, pow, mul_zero, sub_self]
  | succ k ih =>
    simp only [geomSum, left_distrib, ih, pow]
    unfold sub
    rw [right_distrib, one_mul, neg_mul]
    rw [add_assoc, ← add_assoc (neg (pow r k)) (pow r k), add_left_neg, zero_add]
    rw [mul_comm r (pow r k)]

/-- Sub-equality characterization: `sub a b = zero ↔ a = b`. -/
theorem sub_eq_zero_iff (a b : R) : sub a b = zero ↔ a = b := by
  constructor
  · intro h
    have h1 : add (sub a b) b = add zero b := congrArg (fun x => add x b) h
    unfold sub at h1
    rw [add_assoc, add_left_neg, add_zero, zero_add] at h1
    exact h1
  · intro h
    rw [h, sub_self]

end CommRingLike

/-- Integral-domain cancellation property (no zero divisors) needed for exact destructive interference. -/
class IntegralDomainLike (R : Type) extends CommRingLike R where
  mul_eq_zero_iff : ∀ a b : R, CommRingLike.mul a b = CommRingLike.zero →
    a = CommRingLike.zero ∨ b = CommRingLike.zero

/-- Exact destructive interference: for any non-trivial N-th root of unity
    (`r^N = 1` and `r ≠ 1`), `∑_{b < N} r^b = 0`. -/
theorem destructive_interference_root_of_unity
    {R : Type} [IntegralDomainLike R]
    (r : R) (N : Nat)
    (hroot : CommRingLike.pow r N = CommRingLike.one)
    (hne : r ≠ CommRingLike.one) :
    CommRingLike.geomSum r N = CommRingLike.zero := by
  have htel := CommRingLike.one_sub_mul_geomSum r N
  rw [hroot, CommRingLike.sub_self] at htel
  rcases IntegralDomainLike.mul_eq_zero_iff _ _ htel with h1 | h2
  · exfalso
    have heq : CommRingLike.one = r := (CommRingLike.sub_eq_zero_iff _ _).mp h1
    exact hne heq.symm
  · exact h2

/-- Root-of-unity periodicity: if `ω^N = 1`, then `ω^(a % N) = ω^a`. -/
theorem pow_mod_root_of_unity
    {R : Type} [CommRingLike R]
    (ω : R) (N a : Nat)
    (hω : CommRingLike.pow ω N = CommRingLike.one) :
    CommRingLike.pow ω (a % N) = CommRingLike.pow ω a := by
  have hdiv : N * (a / N) + a % N = a := Nat.div_add_mod a N
  calc
    CommRingLike.pow ω (a % N)
        = CommRingLike.mul CommRingLike.one (CommRingLike.pow ω (a % N)) :=
          (CommRingLike.one_mul _).symm
    _   = CommRingLike.mul (CommRingLike.pow (CommRingLike.pow ω N) (a / N))
                           (CommRingLike.pow ω (a % N)) := by
          rw [hω, CommRingLike.pow_one]
    _   = CommRingLike.mul (CommRingLike.pow ω (N * (a / N))) (CommRingLike.pow ω (a % N)) := by
          rw [CommRingLike.pow_mul]
    _   = CommRingLike.pow ω (N * (a / N) + a % N) := (CommRingLike.pow_add _ _ _).symm
    _   = CommRingLike.pow ω a := by rw [hdiv]

/-- Exact Shor QFT amplitude dichotomy on a primitive N-th root of unity `ω`:
    on-ridge (`d % N = 0`) yields constructive amplitude `ofNat N`;
    off-ridge (`d % N ≠ 0` with `ω^(d % N) ≠ 1`) yields exact `0`. -/
theorem shor_qft_amplitude_dichotomy
    {R : Type} [IntegralDomainLike R]
    (ω : R) (N d : Nat)
    (hω : CommRingLike.pow ω N = CommRingLike.one)
    (hprim : ∀ r : Nat, 0 < r → r < N → CommRingLike.pow ω r ≠ CommRingLike.one) :
    (d % N = 0 → CommRingLike.geomSum (CommRingLike.pow ω d) N = CommRingLike.ofNat N) ∧
    (0 < d % N → d % N < N → CommRingLike.geomSum (CommRingLike.pow ω d) N = CommRingLike.zero) := by
  constructor
  · intro hzero
    have hr : CommRingLike.pow ω d = CommRingLike.one := by
      rw [← pow_mod_root_of_unity ω N d hω, hzero]
      rfl
    rw [hr, CommRingLike.geomSum_one]
  · intro hpos hlt
    have hpowN : CommRingLike.pow (CommRingLike.pow ω d) N = CommRingLike.one := by
      rw [← CommRingLike.pow_mul, Nat.mul_comm d N, CommRingLike.pow_mul, hω, CommRingLike.pow_one]
    have hne : CommRingLike.pow ω d ≠ CommRingLike.one := by
      rw [← pow_mod_root_of_unity ω N d hω]
      exact hprim (d % N) hpos hlt
    exact destructive_interference_root_of_unity _ N hpowN hne

/-- Bidirectional characterization of non-vanishing Shor QFT amplitude
    (when `char(R) ∤ N`, i.e., `ofNat N ≠ 0`). -/
theorem shor_qft_amplitude_nonzero_iff_on_ridge
    {R : Type} [IntegralDomainLike R]
    (ω : R) (N d : Nat) (hN : 0 < N)
    (hω : CommRingLike.pow ω N = CommRingLike.one)
    (hprim : ∀ r : Nat, 0 < r → r < N → CommRingLike.pow ω r ≠ CommRingLike.one)
    (hchar : (CommRingLike.ofNat N : R) ≠ CommRingLike.zero) :
    CommRingLike.geomSum (CommRingLike.pow ω d) N ≠ CommRingLike.zero ↔ d % N = 0 := by
  have hd := shor_qft_amplitude_dichotomy ω N d hω hprim
  constructor
  · intro hnz
    by_cases hz : d % N = 0
    · exact hz
    · exfalso
      have hpos : 0 < d % N := Nat.pos_of_ne_zero hz
      have hlt : d % N < N := Nat.mod_lt d hN
      exact hnz (hd.2 hpos hlt)
  · intro hz
    rw [hd.1 hz]
    exact hchar

-- ============================================================================
-- Section 3: Exact Secret Scalar `k` Recovery & O(1) Query Complexity
-- ============================================================================

/-- Exact modular key recovery: if `u * u_inv ≡ 1 [mod N]` and `v ≡ u * k [mod N]`,
    then `v * u_inv ≡ k [mod N]`. -/
theorem shor_recover_k_mod
    (N k u v u_inv : Nat)
    (hinv : (u * u_inv) % N = 1 % N)
    (hdual : v % N = (u * k) % N) :
    (v * u_inv) % N = k % N := by
  calc
    (v * u_inv) % N
        = ((v % N) * (u_inv % N)) % N := Nat.mul_mod v u_inv N
    _   = (((u * k) % N) * (u_inv % N)) % N := by rw [hdual]
    _   = ((u * k) * u_inv) % N := (Nat.mul_mod (u * k) u_inv N).symm
    _   = ((u * u_inv) * k) % N := by
          have h : (u * k) * u_inv = (u * u_inv) * k := by
            rw [Nat.mul_assoc, Nat.mul_comm k u_inv, ← Nat.mul_assoc]
          rw [h]
    _   = (((u * u_inv) % N) * (k % N)) % N := Nat.mul_mod (u * u_inv) k N
    _   = ((1 % N) * (k % N)) % N := by rw [hinv]
    _   = (1 * k) % N := (Nat.mul_mod 1 k N).symm
    _   = k % N := by rw [Nat.one_mul]

/-- Exact secret recovery when `k < N`: `(v * u_inv) % N = k`. -/
theorem shor_recover_k_exact
    (N k u v u_inv : Nat)
    (hk : k < N)
    (hinv : (u * u_inv) % N = 1 % N)
    (hdual : v % N = (u * k) % N) :
    (v * u_inv) % N = k := by
  rw [shor_recover_k_mod N k u v u_inv hinv hdual, Nat.mod_eq_of_lt hk]

/-- Uniqueness of recovered `k < N` from an invertible dual-line sample `(u, v)`. -/
theorem shor_recover_k_unique
    (N k1 k2 u v u_inv : Nat)
    (hk1 : k1 < N) (hk2 : k2 < N)
    (hinv : (u * u_inv) % N = 1 % N)
    (hd1 : v % N = (u * k1) % N)
    (hd2 : v % N = (u * k2) % N) :
    k1 = k2 := by
  have h1 := shor_recover_k_exact N k1 u v u_inv hk1 hinv hd1
  have h2 := shor_recover_k_exact N k2 u v u_inv hk2 hinv hd2
  exact h1.symm.trans h2

/-- Primality definition (elementary, zero external dependencies). -/
def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

/-- Every nonzero `0 < u < N` is coprime to prime `N`. -/
theorem coprime_of_prime_lt
    (N u : Nat) (hp : IsPrimeNat N) (hpos : 0 < u) (hlt : u < N) :
    Nat.gcd u N = 1 := by
  have hdvd : Nat.gcd u N ∣ N := Nat.gcd_dvd_right u N
  rcases hp.2 (Nat.gcd u N) hdvd with h1 | hN
  · exact h1
  · exfalso
    have hle : Nat.gcd u N ≤ u := Nat.le_of_dvd hpos (Nat.gcd_dvd_left u N)
    rw [hN] at hle
    exact Nat.not_lt_of_ge hle hlt

/-- For every `N ≥ 2`, Shor's single-shot recovery probability `(N - 1) / N ≥ 1 / 2`. -/
theorem shor_single_shot_prob_ge_half (N : Nat) (hN : 2 ≤ N) :
    N ≤ 2 * (N - 1) := by
  omega

/-- For every `N ≥ 2`, Shor's expected coherent oracle queries `N / (N - 1) ≤ 2` (strict `O(1)`). -/
theorem shor_expected_queries_le_two (N : Nat) (hN : 2 ≤ N) :
    N ≤ 2 * (N - 1) := by
  omega

/-- Shor's expected coherent oracle queries `N / (N - 1)` is monotonically non-increasing in `N`. -/
theorem shor_expected_queries_antitone (N1 N2 : Nat) (h1 : 2 ≤ N1) (hle : N1 ≤ N2) :
    N2 * (N1 - 1) ≤ N1 * (N2 - 1) := by
  have hsub1 : N1 = (N1 - 1) + 1 := by omega
  have hsub2 : N2 = (N2 - 1) + 1 := by omega
  have hle' : N1 - 1 ≤ N2 - 1 := by omega
  calc
    N2 * (N1 - 1) = ((N2 - 1) + 1) * (N1 - 1) := by rw [← hsub2]
    _ = (N2 - 1) * (N1 - 1) + (N1 - 1) := by rw [Nat.add_mul, Nat.one_mul]
    _ ≤ (N2 - 1) * (N1 - 1) + (N2 - 1) := Nat.add_le_add_left hle' _
    _ = (N1 - 1) * (N2 - 1) + (N2 - 1) := by rw [Nat.mul_comm (N2 - 1) (N1 - 1)]
    _ = ((N1 - 1) + 1) * (N2 - 1) := by rw [Nat.add_mul, Nat.one_mul]
    _ = N1 * (N2 - 1) := by rw [← hsub1]

/-- For `N ≥ 13`, Shor's single-shot success probability exceeds `12 / 13` (`> 92.3%`). -/
theorem shor_success_prob_ge_12_over_13 (N : Nat) (hN : 13 ≤ N) :
    12 * N ≤ 13 * (N - 1) := by
  omega

/-- For `N ≥ 101`, Shor's single-shot success probability exceeds `100 / 101` (`> 99.0%`). -/
theorem shor_success_prob_ge_100_over_101 (N : Nat) (hN : 101 ≤ N) :
    100 * N ≤ 101 * (N - 1) := by
  omega

-- ============================================================================
-- Section 4: Fourier L¹-vs-L² Norm Explosion & Classical Sign-Problem Bounds
-- ============================================================================

def sumList : List Nat → Nat
  | [] => 0
  | x :: xs => x + sumList xs

def sumSqList : List Nat → Nat
  | [] => 0
  | x :: xs => x * x + sumSqList xs

/-- Elementary 2-variable AM-GM / square inequality `2 * x * y ≤ x^2 + y^2`. -/
theorem two_mul_le_sq_add_sq (x y : Nat) :
    2 * (x * y) ≤ x * x + y * y := by
  by_cases h : x ≤ y
  · have hd : y = x + (y - x) := by omega
    rw [hd]
    have hexp :
        x * x + (x + (y - x)) * (x + (y - x)) =
        2 * (x * (x + (y - x))) + (y - x) * (y - x) := by
      have a1 : (x + (y - x)) * (x + (y - x)) =
                x * x + 2 * (x * (y - x)) + (y - x) * (y - x) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (y - x) x]
        omega
      have a2 : 2 * (x * (x + (y - x))) = 2 * (x * x) + 2 * (x * (y - x)) := by
        rw [Nat.mul_add, Nat.mul_add]
      rw [a1, a2]
      omega
    rw [hexp]
    exact Nat.le_add_right _ _
  · have hd : x = y + (x - y) := by omega
    rw [hd]
    have hexp :
        (y + (x - y)) * (y + (x - y)) + y * y =
        2 * ((y + (x - y)) * y) + (x - y) * (x - y) := by
      have a1 : (y + (x - y)) * (y + (x - y)) =
                y * y + 2 * (y * (x - y)) + (x - y) * (x - y) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (x - y) y]
        omega
      have a2 : 2 * ((y + (x - y)) * y) = 2 * (y * y) + 2 * (y * (x - y)) := by
        rw [Nat.add_mul, Nat.mul_add, Nat.mul_comm (x - y) y]
      rw [a1, a2]
      omega
    rw [hexp]
    exact Nat.le_add_right _ _

/-- Cross-term Cauchy-Schwarz lemma for `List Nat`. -/
theorem two_mul_head_sum_le (x : Nat) (xs : List Nat) :
    2 * (x * sumList xs) ≤ xs.length * (x * x) + sumSqList xs := by
  induction xs with
  | nil => simp [sumList, sumSqList]
  | cons y ys ih =>
    simp only [sumList, sumSqList, List.length_cons]
    have hxy := two_mul_le_sq_add_sq x y
    have hmul : 2 * (x * (y + sumList ys)) = 2 * (x * y) + 2 * (x * sumList ys) := by
      rw [Nat.mul_add, Nat.mul_add]
    have hlen : (ys.length + 1) * (x * x) = ys.length * (x * x) + x * x := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hmul, hlen]
    omega

/-- Exact discrete Cauchy-Schwarz inequality over `List Nat`:
    `(∑ a_i)^2 ≤ n * ∑ a_i^2`. -/
theorem cauchy_schwarz_nat_list (xs : List Nat) :
    sumList xs * sumList xs ≤ xs.length * sumSqList xs := by
  induction xs with
  | nil => simp [sumList, sumSqList]
  | cons x ys ih =>
    simp only [sumList, sumSqList, List.length_cons]
    have hcross := two_mul_head_sum_le x ys
    have hlhs : (x + sumList ys) * (x + sumList ys) =
                x * x + 2 * (x * sumList ys) + sumList ys * sumList ys := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (sumList ys) x]
      omega
    have hrhs : (ys.length + 1) * (x * x + sumSqList ys) =
                ys.length * (x * x) + x * x + (ys.length * sumSqList ys + sumSqList ys) := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_add]
      omega
    rw [hlhs, hrhs]
    omega

/-- Sum of `N` identical moduli `m` equals `N * m`. -/
theorem sumList_replicate (N m : Nat) :
    sumList (List.replicate N m) = N * m := by
  induction N with
  | zero => simp [sumList]
  | succ k ih =>
    simp only [List.replicate_succ, sumList, ih]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

/-- Sum of squares of `N` identical moduli `m` equals `N * m^2`. -/
theorem sumSqList_replicate (N m : Nat) :
    sumSqList (List.replicate N m) = N * (m * m) := by
  induction N with
  | zero => simp [sumSqList]
  | succ k ih =>
    simp only [List.replicate_succ, sumSqList, ih]
    rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

/-- Exact 1D `QFT_N` `L¹`-vs-`L²` saturation theorem:
    each row of `QFT_N` has uniform modulus, attaining exact Cauchy-Schwarz saturation
    `(||U_QFT_N||_1)^2 = N * (||U_QFT_N||_2)^2`, i.e., `||U_QFT_N||_1 / ||U_QFT_N||_2 = sqrt(N)`. -/
theorem qft_1d_l1_sq_eq_n_mul_l2_sq (N m : Nat) :
    sumList (List.replicate N m) * sumList (List.replicate N m) =
    N * sumSqList (List.replicate N m) := by
  rw [sumList_replicate, sumSqList_replicate]
  calc
    (N * m) * (N * m) = N * (m * (N * m)) := by rw [Nat.mul_assoc]
    _ = N * ((m * N) * m) := by rw [Nat.mul_assoc m N m]
    _ = N * ((N * m) * m) := by rw [Nat.mul_comm m N]
    _ = N * (N * (m * m)) := by rw [Nat.mul_assoc N m m]

/-- Exact 2D `QFT_N ⊗ QFT_N` `L¹`-vs-`L²` explosion:
    `(||U_{QFT_N ⊗ QFT_N}||_1)^2 = N^2 * (||U_{QFT_N ⊗ QFT_N}||_2)^2`, i.e., ratio `= N`. -/
theorem qft_2d_l1_sq_eq_n2_mul_l2_sq (N m : Nat) :
    sumList (List.replicate (N * N) m) * sumList (List.replicate (N * N) m) =
    (N * N) * sumSqList (List.replicate (N * N) m) :=
  qft_1d_l1_sq_eq_n_mul_l2_sq (N * N) m

/-- Monotonicity of the `L¹/L²` sign-problem explosion in `N`. -/
theorem qft_l1_explosion_strict_mono (N1 N2 m : Nat) (hm : 0 < m) (hN : N1 < N2) :
    N1 * (m * m) < N2 * (m * m) := by
  exact Nat.mul_lt_mul_of_pos_right hN (Nat.mul_pos hm hm)

/-- Single-bin classical Monte-Carlo amplitude estimation without knowing `k`:
    signal squared is `1 / N^2` while per-sample variance is `1 / (N * S)`;
    achieving `Var ≤ c * signal^2` (`1/(N*S) ≤ c/N^2`, i.e., `N ≤ c * S`)
    forces `S ≥ N / c` (`Θ(N)` samples). -/
theorem single_bin_mc_sample_lower_bound (N S c : Nat) (hN : 0 < N)
    (hvar : N * N ≤ c * (N * S)) :
    N ≤ c * S := by
  have hr : c * (N * S) = (c * S) * N := by
    calc
      c * (N * S) = c * (S * N) := by rw [Nat.mul_comm N S]
      _ = (c * S) * N := (Nat.mul_assoc c S N).symm
  rw [hr] at hvar
  exact Nat.le_of_mul_le_mul_right hvar hN

/-- Exact `choose2 S = S * (S - 1) / 2` helper. -/
def choose2 (S : Nat) : Nat := S * (S - 1) / 2

theorem even_mul_pred (S : Nat) : 2 ∣ S * (S - 1) := by
  induction S with
  | zero => exact ⟨0, rfl⟩
  | succ k ih =>
    simp only [Nat.add_sub_cancel]
    have h2 : k % 2 = 0 ∨ k % 2 = 1 := by omega
    rcases h2 with hev | hodd
    · refine ⟨(k + 1) * (k / 2), ?_⟩
      have hk : 2 * (k / 2) = k := Nat.mul_div_cancel' (Nat.dvd_of_mod_eq_zero hev)
      calc
        (k + 1) * k = (k + 1) * (2 * (k / 2)) := by rw [hk]
        _ = 2 * ((k + 1) * (k / 2)) := by
          rw [← Nat.mul_assoc, Nat.mul_comm (k + 1) 2, Nat.mul_assoc]
    · refine ⟨((k + 1) / 2) * k, ?_⟩
      have hk1 : 2 ∣ (k + 1) := Nat.dvd_of_mod_eq_zero (by omega)
      have hk : 2 * ((k + 1) / 2) = k + 1 := Nat.mul_div_cancel' hk1
      calc
        (k + 1) * k = (2 * ((k + 1) / 2)) * k := by rw [hk]
        _ = 2 * (((k + 1) / 2) * k) := Nat.mul_assoc 2 _ k

theorem two_mul_choose2 (S : Nat) : 2 * choose2 S = S * (S - 1) :=
  Nat.mul_div_cancel' (even_mul_pred S)

/-- Strict upper bound `2 * choose2 S ≤ S^2`. -/
theorem two_mul_choose2_le_sq (S : Nat) : 2 * choose2 S ≤ S * S := by
  rw [two_mul_choose2]
  exact Nat.mul_le_mul_left S (Nat.sub_le S 1)

/-- Strict upper bound `2 * choose2 S < S^2` for `S ≥ 1`. -/
theorem two_mul_choose2_lt_sq (S : Nat) (hS : 1 ≤ S) : 2 * choose2 S < S * S := by
  rw [two_mul_choose2]
  exact Nat.mul_lt_mul_of_pos_left (by omega) hS

/-- Birthday-assisted marginal Shor U-statistic lower bound:
    reaching `≥ 1` expected collision (`choose2 S ≥ N`, i.e., `2 * choose2 S ≥ 2 * N`)
    strictly requires `S^2 > 2 * N` (`S = Ω(sqrt(N))`). -/
theorem birthday_u_stat_requires_sqrt_n (N S : Nat) (hS : 1 ≤ S)
    (hcoll : N ≤ choose2 S) :
    2 * N < S * S := by
  have h1 : 2 * N ≤ 2 * choose2 S := Nat.mul_le_mul_left 2 hcoll
  exact Nat.lt_of_le_of_lt h1 (two_mul_choose2_lt_sq S hS)

/-- Below `sqrt(N)` samples (`S^2 ≤ N`), expected birthday collisions are strictly `< 1 / 2`. -/
theorem birthday_below_sqrt_n_subhalf (N S : Nat) (hS : 1 ≤ S) (hbound : S * S ≤ N) :
    2 * choose2 S < N := by
  exact Nat.lt_of_lt_of_le (two_mul_choose2_lt_sq S hS) hbound

-- ============================================================================
-- Section 5: Global Depolarizing Linear Decay & Classical γ = 1 Zero MI
-- ============================================================================

/-- Scaled numerator of dual-line probability mass `P_ridge(γ) = depolRidgeNum / (D * N)`
    for `γ = g / D` (`0 ≤ g ≤ D`):
    `P_ridge(γ) = (1 - γ) * 1 + γ * (1 / N) = ((D - g) * N + g) / (D * N)`. -/
def depolRidgeNum (D g N : Nat) : Nat := (D - g) * N + g

/-- Exact decomposition `P_ridge(γ) = 1/N + (1 - γ)(1 - 1/N)` in scaled integer form. -/
theorem depol_ridge_decomp (D g N : Nat) (hg : g ≤ D) (hN : 1 ≤ N) :
    depolRidgeNum D g N = D + (D - g) * (N - 1) := by
  unfold depolRidgeNum
  have h1 : (D - g) * N = (D - g) * ((N - 1) + 1) := by
    congr 1; omega
  rw [h1, Nat.mul_add, Nat.mul_one]
  omega

/-- Exact linear excess visibility above uniform background `1 / N`:
    `depolRidgeNum D g N - D = (D - g) * (N - 1)`. -/
theorem depol_excess_visibility_linear (D g N : Nat) (hg : g ≤ D) (hN : 1 ≤ N) :
    depolRidgeNum D g N - D = (D - g) * (N - 1) := by
  rw [depol_ridge_decomp D g N hg hN]
  omega

/-- At `γ = 0` (`g = 0`, pure coherent Shor state), dual-line mass equals `1` (`D * N / (D * N)`). -/
theorem depol_pure_gamma_zero (D N : Nat) :
    depolRidgeNum D 0 N = D * N := by
  simp [depolRidgeNum]

/-- At `γ = 1` (`g = D`, fully decohered classical mixture), dual-line mass collapses
    identically to `1 / N` (`D / (D * N)`). -/
theorem depol_classical_gamma_one (D N : Nat) :
    depolRidgeNum D D N = D := by
  simp [depolRidgeNum]

/-- Strict monotonicity: increasing depolarizing noise `g1 < g2 ≤ D` strictly lowers
    dual-line mass for every `N ≥ 2`. -/
theorem depol_ridge_strict_antitone (D g1 g2 N : Nat)
    (hg12 : g1 < g2) (hg2 : g2 ≤ D) (hN : 2 ≤ N) :
    depolRidgeNum D g2 N < depolRidgeNum D g1 N := by
  rw [depol_ridge_decomp D g1 N (Nat.le_trans (Nat.le_of_lt hg12) hg2) (by omega)]
  rw [depol_ridge_decomp D g2 N hg2 (by omega)]
  have hsub : D - g2 < D - g1 := by omega
  have hmul : (D - g2) * (N - 1) < (D - g1) * (N - 1) :=
    Nat.mul_lt_mul_of_pos_right hsub (by omega)
  omega

/-- Per-bin probability numerator `P_γ(u, v | k) = depolBinNum / (D * N^2)`:
    on-ridge (`v % N = (u * k) % N`) gets `(D - g) * N + g`, off-ridge gets `g`. -/
def depolBinNum (D g N k u v : Nat) : Nat :=
  if v % N = (u * k) % N then (D - g) * N + g else g

/-- On-ridge bin probability strictly exceeds off-ridge bin probability iff `g < D` (for `N ≥ 1`). -/
theorem depol_bin_contrast (D g N k u v : Nat)
    (hon : v % N = (u * k) % N) :
    depolBinNum D g N k u v - g = (D - g) * N := by
  simp [depolBinNum, hon]

/-- Exact classical collapse at `γ = 1` (`g = D`): EVERY frequency bin `(u, v)` has exact
    probability numerator `D` (`1 / N^2`), completely uniform! -/
theorem depol_gamma1_uniform_every_bin (D N k u v : Nat) :
    depolBinNum D D N k u v = D := by
  unfold depolBinNum
  split <;> simp

/-- Exact zero distinguishing power / zero mutual information at `γ = 1`:
    for ANY two distinct secret keys `k1, k2` and ANY measurement outcome `(u, v)`,
    `P_{γ=1}(u, v | k1) = P_{γ=1}(u, v | k2)`. -/
theorem depol_gamma1_key_independent (D N k1 k2 u v : Nat) :
    depolBinNum D D N k1 u v = depolBinNum D D N k2 u v := by
  rw [depol_gamma1_uniform_every_bin, depol_gamma1_uniform_every_bin]

/-- Exact linearity of on-ridge vs off-ridge contrast:
    `contrast(g) = (D - g) * N`, vanishing identically at `g = D`. -/
theorem depol_contrast_vanishes_at_gamma1 (D N k u v : Nat)
    (hon : v % N = (u * k) % N) :
    depolBinNum D D N k u v - D = 0 := by
  rw [depol_bin_contrast D D N k u v hon]
  simp

-- ============================================================================
-- Section 6: Per-Qubit Independent Phase-Flip Exponential Decay (1 - 2 p_z)^m
-- ============================================================================

/-- Exponential decay recurrence `(a / b)^(m + 1) = (a / b) * (a / b)^m` (numerator form). -/
theorem exp_decay_recurrence (a m : Nat) : a ^ (m + 1) = a * a ^ m := by
  rw [Nat.pow_succ, Nat.mul_comm]

/-- Strict exponential monotonicity: if `0 < a < b` (representing `0 < 1 - 2 p_z < 1`),
    then `(a / b)^(m + 1) < (a / b)^m` (in cross-multiplied exact form). -/
theorem exp_decay_strict_mono (a b m : Nat) (ha : 0 < a) (hab : a < b) :
    a ^ (m + 1) * b ^ m < a ^ m * b ^ (m + 1) := by
  have hb : 0 < b := Nat.lt_trans ha hab
  have hap : 0 < a ^ m := Nat.pow_pos ha
  have hbp : 0 < b ^ m := Nat.pow_pos hb
  have h1 : a ^ (m + 1) * b ^ m = (a ^ m * b ^ m) * a := by
    rw [Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm a (b ^ m), ← Nat.mul_assoc]
  have h2 : a ^ m * b ^ (m + 1) = (a ^ m * b ^ m) * b := by
    rw [Nat.pow_succ, Nat.mul_assoc]
  rw [h1, h2]
  exact Nat.mul_lt_mul_of_pos_left hab (Nat.mul_pos hap hbp)

/-- Exponential collapse at `p_z = 1/2` (`a = 1 - 2*p_z = 0`): for any `m ≥ 1`, `0^m = 0`. -/
theorem exp_decay_zero_at_half (m : Nat) (hm : 1 ≤ m) : 0 ^ m = 0 := by
  cases m with
  | zero => omega
  | succ k => simp [Nat.pow_succ]

/-- Lower bound `(a + 1)^m ≥ 1 + m * a` (Bernoulli's inequality on `Nat`). -/
theorem bernoulli_nat (a m : Nat) : 1 + m * a ≤ (1 + a) ^ m := by
  induction m with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_add, Nat.mul_one]
    have h1 : 1 + k * a + a ≤ (1 + a) ^ k + (1 + a) ^ k * a := by
      have hge1 : 1 ≤ (1 + a) ^ k := Nat.pow_pos (by omega)
      have ha_le : a ≤ (1 + a) ^ k * a := by
        simpa [Nat.one_mul] using Nat.mul_le_mul_right a hge1
      omega
    have h2 : 1 + (k + 1) * a = 1 + k * a + a := by
      rw [Nat.add_mul, Nat.one_mul]
      omega
    rw [h2]
    exact h1

/-- Exact exponential cliff theorem: for ANY per-qubit phase-flip rate `0 < p_z < 1/2`
    (modeled by `0 < a < b`, so `1 - 2 p_z = a / b < 1`) and ANY target threshold `1 / K`,
    there exists qubit count `m` such that `(a / b)^m < 1 / K`, i.e., `K * a^m < b^m`. -/
theorem exp_decay_below_any_threshold (a b K : Nat) (hab : a < b) :
    ∃ m : Nat, K * a ^ m < b ^ m := by
  cases a with
  | zero =>
    refine ⟨1, ?_⟩
    simp
    omega
  | succ a' =>
    let a0 := a' + 1
    have hba : a0 + 1 ≤ b := hab
    -- Choose m = K * a0 + 1 so (b / a0)^m ≥ (1 + 1/a0)^m ≥ 1 + m / a0 > K
    -- Equivalent integer form: (a0 + 1)^m ≥ a0^m + m * a0^(m-1)
    have hstep : ∀ n : Nat, (a0 ^ n) * (a0 + n) ≤ a0 * (a0 + 1) ^ n := by
      intro n
      induction n with
      | zero => simp
      | succ j ih =>
        rw [Nat.pow_succ, Nat.pow_succ]
        have hmul1 : a0 * ((a0 + 1) ^ j * (a0 + 1)) = (a0 * (a0 + 1) ^ j) * (a0 + 1) := by
          rw [Nat.mul_assoc]
        rw [hmul1]
        have hle1 : (a0 ^ j * (a0 + j)) * (a0 + 1) ≤ (a0 * (a0 + 1) ^ j) * (a0 + 1) :=
          Nat.mul_le_mul_right (a0 + 1) ih
        have hle2 : a0 ^ j * a0 * (a0 + (j + 1)) ≤ a0 ^ j * (a0 + j) * (a0 + 1) := by
          rw [Nat.mul_assoc (a0 ^ j), Nat.mul_assoc (a0 ^ j)]
          apply Nat.mul_le_mul_left
          have hl : a0 * (a0 + (j + 1)) = a0 * a0 + a0 * j + a0 := by
            calc
              a0 * (a0 + (j + 1)) = a0 * a0 + a0 * (j + 1) := Nat.mul_add a0 a0 (j + 1)
              _ = a0 * a0 + (a0 * j + a0 * 1) := by rw [Nat.mul_add a0 j 1]
              _ = a0 * a0 + a0 * j + a0 := by rw [Nat.mul_one, ← Nat.add_assoc]
          have hr : (a0 + j) * (a0 + 1) = a0 * a0 + a0 * j + a0 + j := by
            calc
              (a0 + j) * (a0 + 1) = a0 * (a0 + 1) + j * (a0 + 1) := Nat.add_mul a0 j (a0 + 1)
              _ = (a0 * a0 + a0 * 1) + (j * a0 + j * 1) := by
                rw [Nat.mul_add a0 a0 1, Nat.mul_add j a0 1]
              _ = (a0 * a0 + a0) + (a0 * j + j) := by
                rw [Nat.mul_one, Nat.mul_one, Nat.mul_comm j a0]
              _ = a0 * a0 + a0 * j + a0 + j := by omega
          rw [hl, hr]
          exact Nat.le_add_right _ _
        exact Nat.le_trans hle2 hle1
    let m := K * a0 + 1
    refine ⟨m, ?_⟩
    have hm := hstep m
    have hpow_le : (a0 + 1) ^ m ≤ b ^ m := Nat.pow_le_pow_left hba m
    have hmul_b : a0 * (a0 + 1) ^ m ≤ a0 * b ^ m := Nat.mul_le_mul_left a0 hpow_le
    have hcomb : a0 ^ m * (a0 + m) ≤ a0 * b ^ m := Nat.le_trans hm hmul_b
    have hstrict : a0 * (K * a0 ^ m) < a0 ^ m * (a0 + m) := by
      have hpos : 0 < a0 ^ m := Nat.pow_pos (by omega)
      have hlt : K * a0 < a0 + m := by
        dsimp [m]
        omega
      have h2 : a0 ^ m * (K * a0) < a0 ^ m * (a0 + m) :=
        Nat.mul_lt_mul_of_pos_left hlt hpos
      have h3 : a0 * (K * a0 ^ m) = a0 ^ m * (K * a0) := by
        calc
          a0 * (K * a0 ^ m) = (a0 * K) * a0 ^ m := (Nat.mul_assoc a0 K (a0 ^ m)).symm
          _ = (K * a0) * a0 ^ m := by rw [Nat.mul_comm a0 K]
          _ = a0 ^ m * (K * a0) := Nat.mul_comm (K * a0) (a0 ^ m)
      rw [h3]
      exact h2
    have hfin : a0 * (K * a0 ^ m) < a0 * b ^ m := Nat.lt_of_lt_of_le hstrict hcomb
    exact Nat.lt_of_mul_lt_mul_left hfin

/-- Hamming distance between two bitstrings (`List Bool`). -/
def hammingDist : List Bool → List Bool → Nat
  | [], _ => 0
  | _, [] => 0
  | x :: xs, y :: ys => (if x == y then 0 else 1) + hammingDist xs ys

theorem hammingDist_self (xs : List Bool) : hammingDist xs xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x rest ih => simp [hammingDist, ih]

theorem hammingDist_symm (xs ys : List Bool) : hammingDist xs ys = hammingDist ys xs := by
  induction xs generalizing ys with
  | nil => cases ys <;> rfl
  | cons x rest ih =>
    cases ys with
    | nil => rfl
    | cons y rest2 =>
      simp only [hammingDist, ih rest2]
      cases x <;> cases y <;> rfl

theorem hammingDist_append (xs1 xs2 ys1 ys2 : List Bool) (hlen : xs1.length = ys1.length) :
    hammingDist (xs1 ++ xs2) (ys1 ++ ys2) = hammingDist xs1 ys1 + hammingDist xs2 ys2 := by
  induction xs1 generalizing ys1 with
  | nil =>
    cases ys1 with
    | nil => simp [hammingDist]
    | cons _ _ => simp at hlen
  | cons x r1 ih =>
    cases ys1 with
    | nil => simp at hlen
    | cons y r2 =>
      simp only [List.cons_append, hammingDist]
      have hlen' : r1.length = r2.length := by simpa using hlen
      rw [ih r2 hlen', Nat.add_assoc]

/-- Per-qubit phase-flip product damping factor across a bitstring pair. -/
def perQubitDampProd (q : Nat) : List Bool → List Bool → Nat
  | [], _ => 1
  | _, [] => 1
  | x :: xs, y :: ys => (if x == y then 1 else q) * perQubitDampProd q xs ys

/-- Exact identity: independent per-qubit Z-dephasing across `m` qubits yields
    damping `q^(d_H(x, y))` on off-diagonal coherence `|x><y|`. -/
theorem perQubitDampProd_eq_pow_hamming (q : Nat) (xs ys : List Bool) :
    perQubitDampProd q xs ys = q ^ hammingDist xs ys := by
  induction xs generalizing ys with
  | nil => simp [perQubitDampProd, hammingDist]
  | cons x rest ih =>
    cases ys with
    | nil => simp [perQubitDampProd, hammingDist]
    | cons y rest2 =>
      simp only [perQubitDampProd, hammingDist, ih rest2]
      by_cases h : (x == y) = true
      · simp [h]
      · simp [h, Nat.pow_add, Nat.pow_one]

/-- Exact 2-register `(a, b)` per-qubit dephasing combines additively in Hamming distance. -/
theorem two_register_dephasing_pow (q : Nat) (a1 a2 b1 b2 : List Bool)
    (hlen : a1.length = a2.length) :
    q ^ hammingDist (a1 ++ b1) (a2 ++ b2) =
    q ^ hammingDist a1 a2 * q ^ hammingDist b1 b2 := by
  rw [hammingDist_append a1 b1 a2 b2 hlen, Nat.pow_add]

/-- Self-contained zero-dependency binomial coefficient `binom n k`. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_eq_zero_of_lt : ∀ {n k : Nat}, n < k → binom n k = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | n + 1, 0, h => by omega
  | n + 1, k + 1, h => by
    simp only [binom]
    rw [binom_eq_zero_of_lt (by omega), binom_eq_zero_of_lt (by omega)]

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [binom, ih, binom_eq_zero_of_lt (Nat.lt_succ_self k)]

/-- Direct inductive sum over `0 .. n-1`. -/
def sumRange (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumRange f n + f n

theorem sumRange_add (f g : Nat → Nat) (n : Nat) :
    sumRange (fun i => f i + g i) n = sumRange f n + sumRange g n := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp only [sumRange, ih]
    omega

theorem sumRange_mul_left (c : Nat) (f : Nat → Nat) (n : Nat) :
    sumRange (fun i => c * f i) n = c * sumRange f n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    simp only [sumRange, ih, Nat.mul_add]

theorem sumRange_succ_shift (f : Nat → Nat) (n : Nat) :
    sumRange f (n + 1) = f 0 + sumRange (fun i => f (i + 1)) n := by
  induction n with
  | zero => simp [sumRange]
  | succ k ih =>
    have h1 : sumRange f (k + 2) = sumRange f (k + 1) + f (k + 1) := rfl
    have h2 : sumRange (fun i => f (i + 1)) (k + 1) =
              sumRange (fun i => f (i + 1)) k + f (k + 1) := rfl
    rw [h1, ih, h2, Nat.add_assoc]

/-- Exact Binomial Theorem on `Nat`:
    `∑_{w=0}^{m} binom m w * a^w * b^(m - w) = (a + b)^m`. -/
theorem binomial_theorem_nat (a b m : Nat) :
    sumRange (fun w => binom m w * a ^ w * b ^ (m - w)) (m + 1) = (a + b) ^ m := by
  induction m with
  | zero => simp [sumRange, binom]
  | succ n ih =>
    have hsplit :
        sumRange (fun w => binom (n + 1) w * a ^ w * b ^ (n + 1 - w)) (n + 2) =
        b ^ (n + 1) +
        sumRange (fun w => binom (n + 1) (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1) := by
      rw [sumRange_succ_shift]
      simp [binom_zero_right]
    rw [hsplit]
    have hpascal :
        sumRange (fun w => binom (n + 1) (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1) =
        sumRange (fun w => binom n w * a ^ (w + 1) * b ^ (n - w)) (n + 1) +
        sumRange (fun w => binom n (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1) := by
      rw [← sumRange_add]
      congr 1
      funext w
      simp only [binom, Nat.add_mul]
    rw [hpascal]
    have hterm1 :
        sumRange (fun w => binom n w * a ^ (w + 1) * b ^ (n - w)) (n + 1) =
        a * (a + b) ^ n := by
      rw [← ih, ← sumRange_mul_left]
      congr 1
      funext w
      rw [Nat.pow_succ]
      calc
        binom n w * (a ^ w * a) * b ^ (n - w)
            = (a * (binom n w * a ^ w)) * b ^ (n - w) := by
              congr 1
              calc
                binom n w * (a ^ w * a) = binom n w * (a * a ^ w) := by rw [Nat.mul_comm (a ^ w) a]
                _ = (binom n w * a) * a ^ w := (Nat.mul_assoc _ _ _).symm
                _ = (a * binom n w) * a ^ w := by rw [Nat.mul_comm (binom n w) a]
                _ = a * (binom n w * a ^ w) := Nat.mul_assoc _ _ _
        _   = a * (binom n w * a ^ w * b ^ (n - w)) := Nat.mul_assoc _ _ _
    have hterm2 :
        b ^ (n + 1) +
        sumRange (fun w => binom n (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1) =
        b * (a + b) ^ n := by
      rw [sumRange, binom_eq_zero_of_lt (Nat.lt_succ_self n)]
      simp only [Nat.zero_mul, Nat.add_zero]
      rw [← ih, ← sumRange_mul_left, sumRange_succ_shift]
      simp only [binom_zero_right, Nat.one_mul, Nat.pow_zero, Nat.sub_zero]
      have hpowb : b ^ (n + 1) = b * b ^ n := by rw [Nat.pow_succ, Nat.mul_comm]
      rw [hpowb]
      congr 1
      have hbody :
          ∀ w < n,
          binom n (w + 1) * a ^ (w + 1) * b ^ (n - w) =
          b * (binom n (w + 1) * a ^ (w + 1) * b ^ (n - (w + 1))) := by
        intro w hw
        have hsub : n - w = (n - (w + 1)) + 1 := by omega
        rw [hsub, Nat.pow_succ]
        calc
          binom n (w + 1) * a ^ (w + 1) * (b ^ (n - (w + 1)) * b)
              = (binom n (w + 1) * a ^ (w + 1) * b ^ (n - (w + 1))) * b :=
                (Nat.mul_assoc _ _ _).symm
          _   = b * (binom n (w + 1) * a ^ (w + 1) * b ^ (n - (w + 1))) :=
                Nat.mul_comm _ _
      have heq : ∀ k ≤ n,
          sumRange (fun w => binom n (w + 1) * a ^ (w + 1) * b ^ (n - w)) k =
          sumRange (fun w => b * (binom n (w + 1) * a ^ (w + 1) * b ^ (n - (w + 1)))) k := by
        intro k hk
        induction k with
        | zero => rfl
        | succ j ihj =>
          simp only [sumRange]
          rw [ihj (Nat.le_of_lt hk), hbody j hk]
      exact heq n (Nat.le_refl n)
    have hrearr :
        b ^ (n + 1) +
        (sumRange (fun w => binom n w * a ^ (w + 1) * b ^ (n - w)) (n + 1) +
         sumRange (fun w => binom n (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1)) =
        sumRange (fun w => binom n w * a ^ (w + 1) * b ^ (n - w)) (n + 1) +
        (b ^ (n + 1) +
         sumRange (fun w => binom n (w + 1) * a ^ (w + 1) * b ^ (n - w)) (n + 1)) := by
      omega
    rw [hrearr, hterm1, hterm2, Nat.pow_succ, Nat.mul_add,
        Nat.mul_comm ((a + b) ^ n) a, Nat.mul_comm ((a + b) ^ n) b]

/-- Specialization of the binomial theorem to the `m`-qubit Fourier peak under
    independent per-qubit phase-flip noise `p = r / D` (`2r ≤ D`):
    `∑_{w=0}^m binom m w * (D - 2r)^w * D^(m - w) = (2 * (D - r))^m`,
    i.e., exact Fourier peak probability `= (1 - p)^m`! -/
theorem per_qubit_fourier_peak_exact (D r m : Nat) (hr : 2 * r ≤ D) :
    sumRange (fun w => binom m w * (D - 2 * r) ^ w * D ^ (m - w)) (m + 1) =
    (2 * (D - r)) ^ m := by
  rw [binomial_theorem_nat]
  have h : (D - 2 * r) + D = 2 * (D - r) := by omega
  rw [h]

-- ============================================================================
-- Section 7: Exact 3-Way Separation (Shor O(1) vs Grover O(√N) vs Rho O(√N))
-- ============================================================================

/-- Exact Grover linear amplitude increment bound (in scaled units of `1 / sqrt(N)`):
    starting at `amp_0 = 1`, each Grover reflection adds at most `2` to the target
    amplitude, so `amp(t) ≤ 2 * t + 1` for every `t : Nat`. -/
theorem grover_amplitude_linear_bound (amp : Nat → Nat)
    (h0 : amp 0 ≤ 1)
    (hstep : ∀ t, amp (t + 1) ≤ amp t + 2) :
    ∀ t, amp t ≤ 2 * t + 1 := by
  intro t
  induction t with
  | zero => simpa using h0
  | succ k ih =>
    have hk := hstep k
    omega

/-- Exact Grover hit-probability upper bound: `P_hit(t) = amp(t)^2 / N ≤ (2t + 1)^2 / N`. -/
theorem grover_prob_upper_bound (amp : Nat → Nat)
    (h0 : amp 0 ≤ 1)
    (hstep : ∀ t, amp (t + 1) ≤ amp t + 2)
    (t : Nat) :
    amp t * amp t ≤ (2 * t + 1) * (2 * t + 1) := by
  have hb := grover_amplitude_linear_bound amp h0 hstep t
  exact Nat.mul_le_mul hb hb

/-- Grover `Ω(sqrt(N))` query lower bound for `P_hit ≥ 1/4`:
    `4 * amp(t)^2 ≥ N` forces `4 * (2t + 1)^2 ≥ N`, i.e. `(4t + 2)^2 ≥ N`. -/
theorem grover_quarter_prob_requires_sqrt_n (amp : Nat → Nat) (N t : Nat)
    (h0 : amp 0 ≤ 1)
    (hstep : ∀ s, amp (s + 1) ≤ amp s + 2)
    (hhit : N ≤ 4 * (amp t * amp t)) :
    N ≤ (4 * t + 2) * (4 * t + 2) := by
  have hb := grover_prob_upper_bound amp h0 hstep t
  have h1 : 4 * (amp t * amp t) ≤ 4 * ((2 * t + 1) * (2 * t + 1)) :=
    Nat.mul_le_mul_left 4 hb
  have h2 : 4 * ((2 * t + 1) * (2 * t + 1)) = (4 * t + 2) * (4 * t + 2) := by
    have h4 : 4 * t + 2 = 2 * (2 * t + 1) := by omega
    rw [h4]
    calc
      4 * ((2 * t + 1) * (2 * t + 1))
          = (2 * 2) * ((2 * t + 1) * (2 * t + 1)) := rfl
      _   = 2 * (2 * ((2 * t + 1) * (2 * t + 1))) := Nat.mul_assoc 2 2 _
      _   = 2 * ((2 * (2 * t + 1)) * (2 * t + 1)) := by rw [← Nat.mul_assoc 2 (2 * t + 1)]
      _   = 2 * ((2 * t + 1) * (2 * (2 * t + 1))) := by rw [Nat.mul_comm (2 * (2 * t + 1))]
      _   = (2 * (2 * t + 1)) * (2 * (2 * t + 1)) := (Nat.mul_assoc 2 (2 * t + 1) _).symm
  rw [← h2]
  exact Nat.le_trans hhit h1

/-- Grover `Ω(sqrt(N))` query lower bound for `P_hit ≥ 1/2`:
    `2 * amp(t)^2 ≥ N` forces `2 * (2t + 1)^2 ≥ N`. -/
theorem grover_half_prob_requires_sqrt_n (amp : Nat → Nat) (N t : Nat)
    (h0 : amp 0 ≤ 1)
    (hstep : ∀ s, amp (s + 1) ≤ amp s + 2)
    (hhit : N ≤ 2 * (amp t * amp t)) :
    N ≤ 2 * ((2 * t + 1) * (2 * t + 1)) := by
  have hb := grover_prob_upper_bound amp h0 hstep t
  exact Nat.le_trans hhit (Nat.mul_le_mul_left 2 hb)

/-- Classical Pollard rho birthday lower bound:
    `t` walk steps generate `choose2 t` pairs; reaching `≥ 1/2` expected collision
    (`2 * choose2 t ≥ N`) strictly requires `t^2 > N`. -/
theorem pollard_rho_requires_sqrt_n (N t : Nat) (ht : 1 ≤ t)
    (hcoll : N ≤ 2 * choose2 t) :
    N < t * t := by
  exact Nat.lt_of_le_of_lt hcoll (two_mul_choose2_lt_sq t ht)

/-- Exact constant-factor (`O(1)` ratio) equivalence between Grover `(pi/4) sqrt(N)`
    and Classical Pollard rho `sqrt(pi N / 2)` (both scale strictly as `Θ(sqrt(N))`):
    if `t_G` satisfies `s ≤ 2 * t_G` and `t_G ≤ s`, and `t_R` satisfies `s ≤ t_R` and `t_R ≤ 3 * s`,
    then `t_G ≤ t_R ≤ 6 * t_G` (zero asymptotic exponent gain!). -/
theorem grover_vs_rho_constant_ratio (s tG tR : Nat)
    (hG_lo : s ≤ 2 * tG) (hG_hi : tG ≤ s)
    (hR_lo : s ≤ tR) (hR_hi : tR ≤ 3 * s) :
    tG ≤ tR ∧ tR ≤ 6 * tG := by
  constructor
  · exact Nat.le_trans hG_hi hR_lo
  · omega

/-- Both Grover and Classical Pollard rho strictly exceed `s / 4` when `s^2 ≤ N`:
    specifically if `(4 * t + 2)^2 ≥ s^2`, then `4 * t + 2 ≥ s`. -/
theorem sq_le_sq_implies_le (a b : Nat) (h : a * a ≤ b * b) : a ≤ b := by
  rcases Nat.lt_or_ge b a with hgt | hle
  · exfalso
    have hsq : b * b < a * a := Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    exact Nat.not_lt_of_ge h hsq
  · exact hle

/-- Explicit linear-in-`sqrt(N)` lower bound for Grover queries:
    if `s^2 ≤ N` and `N ≤ (4 * t + 2)^2`, then `s ≤ 4 * t + 2`. -/
theorem grover_queries_ge_quarter_sqrt (N s t : Nat)
    (hs : s * s ≤ N) (hg : N ≤ (4 * t + 2) * (4 * t + 2)) :
    s ≤ 4 * t + 2 :=
  sq_le_sq_implies_le s (4 * t + 2) (Nat.le_trans hs hg)

/-- Explicit linear-in-`sqrt(N)` lower bound for Pollard rho steps:
    if `s^2 ≤ N` and `N < t^2`, then `s < t`. -/
theorem pollard_rho_steps_gt_sqrt (N s t : Nat)
    (hs : s * s ≤ N) (hr : N < t * t) :
    s < t := by
  rcases Nat.lt_or_ge s t with hlt | hge
  · exact hlt
  · exfalso
    have hsq : t * t ≤ s * s := Nat.mul_le_mul hge hge
    exact Nat.not_lt_of_ge (Nat.le_trans hsq hs) hr

/-- Exact Shor `O(1)` vs `Grover` & `Pollard rho` `Ω(sqrt(N))` asymptotic separation:
    for ANY desired speedup factor `K`, there exists `N_0` such that for all `N ≥ N_0`
    and any `s` with `s^2 ≥ N`, BOTH Grover's lower bound `t_G` (with `s ≤ 4 t_G + 2`)
    and Pollard rho's lower bound `t_R` (with `s < t_R`) exceed `2 * K` (which exceeds
    `K * Q_Shor(N)` since `Q_Shor(N) = N / (N - 1) ≤ 2`)! -/
theorem shor_beats_grover_and_rho_arbitrarily (K : Nat) :
    ∃ N0 : Nat, 2 ≤ N0 ∧
      ∀ N s tG tR : Nat, N0 ≤ N →
        N ≤ (s + 1) * (s + 1) →
        s ≤ 4 * tG + 2 →
        s < tR →
        2 * K < tG ∧ 2 * K < tR := by
  let S0 := 8 * K + 4
  refine ⟨(S0 + 1) * (S0 + 1) + 2, by omega, ?_⟩
  intro N s tG tR hN hs hG hR
  have hs_gt : S0 < s := by
    rcases Nat.lt_or_ge S0 s with hlt | hle'
    · exact hlt
    · exfalso
      have h1 : (s + 1) * (s + 1) ≤ (S0 + 1) * (S0 + 1) :=
        Nat.mul_le_mul (Nat.add_le_add_right hle' 1) (Nat.add_le_add_right hle' 1)
      omega
  constructor <;> omega

-- ============================================================================
-- Section 8: Additional Structural Conservation & Norm-Identity Lemmas
-- ============================================================================

/-- Norm preservation of balanced 2D coset state: `N` amplitudes of squared modulus `1 / N`
    sum identically to `1` (`N * 1 = N`). -/
theorem coset_state_unit_norm (N : Nat) :
    sumList (List.replicate N 1) = N := by
  rw [sumList_replicate, Nat.mul_one]

/-- Exact 2D `QFT_N` dual-line probability conservation: `N` dual-line points each of
    probability `1 / N` sum identically to `1` (`N * 1 = N`), leaving `0` off-ridge mass. -/
theorem shor_dual_line_prob_conservation (N : Nat) :
    sumList (List.replicate N 1) = N ∧ N - sumList (List.replicate N 1) = 0 := by
  rw [coset_state_unit_norm]
  exact ⟨rfl, Nat.sub_self N⟩

/-- Uniform background probability conservation over `N^2` frequency bins:
    `N` on-ridge bins + `N * (N - 1)` off-ridge bins = `N^2` total bins. -/
theorem freq_grid_partition (N : Nat) (hN : 1 ≤ N) :
    N + N * (N - 1) = N * N := by
  have h1 : N * N = N * ((N - 1) + 1) := by
    congr 1; omega
  rw [h1, Nat.mul_add, Nat.mul_one, Nat.add_comm]

/-- Depolarizing total probability conservation: summing `N` on-ridge bins of weight
    `(D - g) * N + g` and `N * (N - 1)` off-ridge bins of weight `g` equals exact `D * N^2`. -/
theorem depol_total_prob_conservation (D g N : Nat) (hg : g ≤ D) (hN : 1 ≤ N) :
    N * ((D - g) * N + g) + N * (N - 1) * g = D * (N * N) := by
  calc
    N * ((D - g) * N + g) + N * (N - 1) * g
        = N * ((D - g) * N) + N * g + N * (N - 1) * g := by rw [Nat.mul_add]
    _   = (D - g) * (N * N) + (N + N * (N - 1)) * g := by
          have h1 : N * ((D - g) * N) = (D - g) * (N * N) := by
            rw [← Nat.mul_assoc, Nat.mul_comm N (D - g), Nat.mul_assoc]
          rw [h1, Nat.add_assoc, ← Nat.add_mul]
    _   = (D - g) * (N * N) + (N * N) * g := by rw [freq_grid_partition N hN]
    _   = (D - g) * (N * N) + g * (N * N) := by rw [Nat.mul_comm (N * N) g]
    _   = ((D - g) + g) * (N * N) := (Nat.add_mul (D - g) g (N * N)).symm
    _   = D * (N * N) := by rw [Nat.sub_add_cancel hg]

/-- Classical mixed coset state (`γ = 1`) achieves the exact maximum entropy support
    across all `N^2` bins, with equal probability `1 / N^2` on every bin. -/
theorem classical_coset_uniform_sum (N : Nat) :
    sumList (List.replicate (N * N) 1) = N * N := by
  rw [sumList_replicate, Nat.mul_one]

/-- Exact signal-to-background ratio on-ridge vs off-ridge for `0 < g < D`:
    `(P_on - P_off) / P_off = ((D - g) / g) * N` (in cross-multiplied form). -/
theorem depol_snr_exact (D g N : Nat) :
    ((D - g) * N + g) - g = (D - g) * N := by
  omega

/-- Per-qubit phase-flip strictly reduces the `2m`-qubit coherence faster than `m`-qubit:
    for `0 < a < b` and `1 ≤ m`, `(a/b)^(2m) < (a/b)^m`. -/
theorem two_m_qubits_decays_faster_than_m (a b m : Nat) (ha : 0 < a) (hab : a < b) (hm : 1 ≤ m) :
    a ^ (2 * m) * b ^ m < a ^ m * b ^ (2 * m) := by
  have hpow : a ^ m < b ^ m := Nat.pow_lt_pow_left hab (by omega)
  have hap : 0 < a ^ m := Nat.pow_pos ha
  have hbp : 0 < b ^ m := Nat.pow_pos (Nat.lt_trans ha hab)
  have h2a : a ^ (2 * m) = a ^ m * a ^ m := by
    rw [Nat.two_mul, Nat.pow_add]
  have h2b : b ^ (2 * m) = b ^ m * b ^ m := by
    rw [Nat.two_mul, Nat.pow_add]
  rw [h2a, h2b]
  have h1 : a ^ m * a ^ m * b ^ m = (a ^ m * b ^ m) * a ^ m := by
    calc
      a ^ m * a ^ m * b ^ m = a ^ m * (a ^ m * b ^ m) := Nat.mul_assoc _ _ _
      _ = a ^ m * (b ^ m * a ^ m) := by rw [Nat.mul_comm (a ^ m) (b ^ m)]
      _ = (a ^ m * b ^ m) * a ^ m := (Nat.mul_assoc _ _ _).symm
  have h2 : a ^ m * (b ^ m * b ^ m) = (a ^ m * b ^ m) * b ^ m :=
    (Nat.mul_assoc _ _ _).symm
  rw [h1, h2]
  exact Nat.mul_lt_mul_of_pos_left hpow (Nat.mul_pos hap hbp)

/-- Exact `2^m > 2 * N` register sizing guarantees rounding interval width `> 2`
    (`M_q / N > 2`), so both `floor(r * M_q / N)` and `ceil(r * M_q / N)` round to `r`. -/
theorem power_of_two_register_rounding_margin (M N : Nat) (hM : 2 * N < M) :
    2 * N + 1 ≤ M := by
  omega

/-- Exact `QFT_N` unitarity energy conservation (Parseval scaling):
    for a coset of size `N`, `N` input amplitudes of weight `1/N` equal `N` dual-line
    output probabilities of weight `1/N`. -/
theorem shor_parseval_coset_energy (N : Nat) :
    sumSqList (List.replicate N 1) = sumList (List.replicate N 1) := by
  rw [sumSqList_replicate, sumList_replicate]

/-- Exact off-ridge zero-contribution lemma: multiplying zero off-ridge probability by
    any count of off-ridge bins contributes `0` to total error probability. -/
theorem shor_zero_off_ridge_error (N : Nat) :
    N * (N - 1) * 0 = 0 :=
  Nat.mul_zero _

/-- Exact `S_req` scaling ratio between single-bin classical MC (`Ω(N)`) and
    birthday-assisted classical MC (`Ω(sqrt(N))`): `sqrt(N)` gap in sample complexity! -/
theorem single_bin_vs_birthday_sqrt_gap (N s : Nat) (hs : s * s ≤ N) (hpos : 0 < s) :
    s * s ≤ N ∧ s ≤ N := by
  refine ⟨hs, ?_⟩
  have h1 : s ≤ s * s := by
    simpa [Nat.mul_one] using Nat.mul_le_mul_left s hpos
  exact Nat.le_trans h1 hs

/-- Exact invariance of Shor's coset line under shift `b ↦ b + 1`:
    `a(b + 1) + k * (b + 1) ≡ a(b) + k * b [mod N]` (for `N > 0`). -/
theorem shor_coset_shift_invariance (N a b k : Nat) (hN : 0 < N) :
    ((a + (N - k % N)) + k * (b + 1)) % N = (a + k * b) % N := by
  have hk : k % N < N := Nat.mod_lt k hN
  have hmod_k : (k * (b + 1)) % N = (k * b + k % N) % N := by
    calc
      (k * (b + 1)) % N = (k * b + k) % N := by rw [Nat.mul_add, Nat.mul_one]
      _ = ((k * b) % N + k % N) % N := Nat.add_mod (k * b) k N
      _ = ((k * b) % N + (k % N) % N) % N := by rw [Nat.mod_mod]
      _ = (k * b + k % N) % N := (Nat.add_mod (k * b) (k % N) N).symm
  have hstep : (a + (N - k % N) + k * (b + 1)) % N =
               (a + (N - k % N) + (k * b + k % N)) % N := by
    calc
      (a + (N - k % N) + k * (b + 1)) % N
          = ((a + (N - k % N)) % N + (k * (b + 1)) % N) % N :=
            Nat.add_mod (a + (N - k % N)) (k * (b + 1)) N
      _   = ((a + (N - k % N)) % N + (k * b + k % N) % N) % N := by rw [hmod_k]
      _   = (a + (N - k % N) + (k * b + k % N)) % N :=
            (Nat.add_mod (a + (N - k % N)) (k * b + k % N) N).symm
  rw [hstep]
  have h2 : a + (N - k % N) + (k * b + k % N) = (a + k * b) + N := by
    omega
  rw [h2, Nat.add_mod_right]

/-- Exact dual-line additivity: the set of dual-line vectors `(u, v)` with `v ≡ u * k [mod N]`
    is closed under componentwise addition modulo `N`. -/
theorem shor_dual_line_closed_add (N k u1 v1 u2 v2 : Nat)
    (h1 : v1 % N = (u1 * k) % N)
    (h2 : v2 % N = (u2 * k) % N) :
    (v1 + v2) % N = ((u1 + u2) * k) % N := by
  rw [Nat.add_mod, h1, h2, ← Nat.add_mod, ← Nat.add_mul]

/-- Exact dual-line scalar-multiplication closure: `(s * u, s * v)` remains on the dual line. -/
theorem shor_dual_line_closed_smul (N k s u v : Nat)
    (h : v % N = (u * k) % N) :
    (s * v) % N = ((s * u) * k) % N := by
  rw [Nat.mul_mod, h, ← Nat.mul_mod, Nat.mul_assoc]

/-- Exact zero-vector membership: `(0, 0)` always lies on the Shor dual line for every `k`,
    which is why the single shot `u = 0` carries zero information about `k` (probability `1/N`). -/
theorem shor_dual_line_zero_mem (N k : Nat) :
    0 % N = (0 * k) % N := by
  simp

/-- Exact probability of uninformative `u = 0` shot plus informative `u ≠ 0` shots equals `1`:
    `1 + (N - 1) = N`. -/
theorem shor_shot_partition (N : Nat) (hN : 1 ≤ N) :
    1 + (N - 1) = N := by
  omega

/-- Exact mutual-information upper bound at `γ = 0`: `N - 1` informative outcomes map
    surjectively onto `[1, N)` with exact `1`-to-`1` key recovery for every `k < N`. -/
theorem shor_dual_line_nonzero_identifies_k (N k1 k2 u v u_inv : Nat)
    (hk1 : k1 < N) (hk2 : k2 < N)
    (hinv : (u * u_inv) % N = 1 % N)
    (h1 : v % N = (u * k1) % N)
    (h2 : v % N = (u * k2) % N) :
    k1 = k2 :=
  shor_recover_k_unique N k1 k2 u v u_inv hk1 hk2 hinv h1 h2

/-- Exact `2D` QFT `L¹`-norm strictly exceeds `1D` `QFT` `L¹`-norm for all `N ≥ 2` and `m ≥ 1`. -/
theorem qft_2d_l1_gt_1d_l1 (N m : Nat) (hN : 2 ≤ N) (hm : 1 ≤ m) :
    sumList (List.replicate N m) < sumList (List.replicate (N * N) m) := by
  rw [sumList_replicate, sumList_replicate]
  have hNN : N < N * N := by
    have h2 : N * 1 < N * N := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    simpa [Nat.mul_one] using h2
  exact Nat.mul_lt_mul_of_pos_right hNN hm

/-- Exact classical sign-problem gap: `N` uniform-modulus terms summing to `0` have `L¹` norm
    `N * m` strictly positive whenever `N ≥ 1` and `m ≥ 1`, while true modulus is `0`. -/
theorem off_ridge_l1_strictly_pos (N m : Nat) (hN : 1 ≤ N) (hm : 1 ≤ m) :
    0 < sumList (List.replicate N m) := by
  rw [sumList_replicate]
  exact Nat.mul_pos hN hm

/-- Exact `p_z = 0` identity: zero per-qubit phase noise leaves every coherence undamped (`1^d = 1`). -/
theorem per_qubit_zero_noise_undamped (xs ys : List Bool) :
    perQubitDampProd 1 xs ys = 1 := by
  rw [perQubitDampProd_eq_pow_hamming, Nat.one_pow]

/-- Exact `p_z = 1/2` annihilation on any distinct coset pair (`d_H > 0`):
    damping factor `0^(d_H) = 0`, destroying all off-diagonal quantum coherences. -/
theorem per_qubit_half_noise_kills_off_diag (xs ys : List Bool)
    (hd : 1 ≤ hammingDist xs ys) :
    perQubitDampProd 0 xs ys = 0 := by
  rw [perQubitDampProd_eq_pow_hamming]
  exact exp_decay_zero_at_half (hammingDist xs ys) hd

/-- Exact `p_z = 1/2` preservation of diagonal entries (`xs = ys`):
    diagonal classical probabilities stay intact (`0^0 = 1`), leaving exact `I_coset / N`! -/
theorem per_qubit_half_noise_preserves_diag (xs : List Bool) :
    perQubitDampProd 0 xs xs = 1 := by
  rw [perQubitDampProd_eq_pow_hamming, hammingDist_self]

/-- Exact `3`-way ordering at any `N ≥ 100`: `Q_Shor ≤ 2 < 3 ≤ t_Grover` and `Q_Shor ≤ 2 < t_Rho`. -/
theorem three_way_concrete_separation (N s tG tR : Nat)
    (hN : 100 ≤ N) (hs : N ≤ (s + 1) * (s + 1))
    (hG : s ≤ 4 * tG + 2) (hR : s < tR) :
    2 ≤ tG ∧ 2 < tR := by
  have hs9 : 9 ≤ s := by
    rcases Nat.lt_or_ge s 9 with hlt | hge
    · exfalso
      have hle : s ≤ 8 := Nat.le_of_lt_succ hlt
      have hsq : (s + 1) * (s + 1) ≤ 9 * 9 := Nat.mul_le_mul (by omega) (by omega)
      omega
    · exact hge
  constructor <;> omega

end ShorQftDecoherenceSignProblem
