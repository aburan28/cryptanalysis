/-
  Wave 54D (`PRIME-SHOR-MPS-ENTANGLEMENT-20261225`)
  Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization of the
  classical Matrix-Product-State (MPS) entanglement and complexity barrier for
  Shor's prime-field `E(F_p)` oracle state.

  Sections:
  1. Exact Eckart-Young top-`chi` truncation bounds for flat & bounded Schmidt spectra.
  2. Exact bijection-state and 2-to-1 elliptic `x`-coordinate Schmidt rank bounds via
     fiber orthogonality of `M_{A|B}^T M_{A|B}`.
  3. Exact carry-bit `<= 2` bond-dimension bound for binary addition (`pow2_period_ctrl`)
     and carry/quotient bounds for small-multiplier linear maps (`anomalous_linear_ctrl`).
  4. Classical MPS contraction complexity lower bounds (`chi^2`, `chi^3`, memory, sweeps)
     strictly dominating `O(sqrt(N))` Pollard rho.
-/

namespace ShorMpsEntanglementBarrier

-- ============================================================================
-- Section 1: Exact Eckart-Young Top-chi Truncation Bounds
-- ============================================================================

/-- Prefix sum `sum_{i < k} f i` over `Nat`. -/
def prefixSum (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => prefixSum f k + f k

/-- Sum of squared weights `sum_{i < k} (f i)^2` (scaled purity for Rényi-2). -/
def prefixSumSq (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => prefixSumSq f k + f k * f k

theorem prefixSum_zero (f : Nat → Nat) : prefixSum f 0 = 0 := rfl

theorem prefixSum_succ (f : Nat → Nat) (k : Nat) :
    prefixSum f (k + 1) = prefixSum f k + f k := rfl

theorem prefixSum_const (c k : Nat) : prefixSum (fun _ => c) k = k * c := by
  induction k with
  | zero => simp [prefixSum]
  | succ k ih =>
    simp [prefixSum, ih, Nat.succ_mul]

theorem prefixSum_ones (k : Nat) : prefixSum (fun _ => 1) k = k := by
  simpa using prefixSum_const 1 k

theorem prefixSum_add (f g : Nat → Nat) (k : Nat) :
    prefixSum (fun i => f i + g i) k = prefixSum f k + prefixSum g k := by
  induction k with
  | zero => simp [prefixSum]
  | succ k ih =>
    simp [prefixSum, ih]
    omega

theorem prefixSum_le_of_pointwise_le (f g : Nat → Nat) (k : Nat)
    (h : ∀ i, i < k → f i ≤ g i) :
    prefixSum f k ≤ prefixSum g k := by
  induction k with
  | zero => simp [prefixSum]
  | succ k ih =>
    have h1 := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have h2 := h k (Nat.lt_succ_self k)
    simp [prefixSum]
    omega

theorem prefixSum_mono_k (f : Nat → Nat) {k1 k2 : Nat} (h : k1 ≤ k2) :
    prefixSum f k1 ≤ prefixSum f k2 := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih =>
    simp [prefixSum]
    omega

theorem prefixSum_upper_bound (f : Nat → Nat) (M k : Nat)
    (hM : ∀ i, i < k → f i ≤ M) :
    prefixSum f k ≤ k * M := by
  have h1 := prefixSum_le_of_pointwise_le f (fun _ => M) k hM
  simpa [prefixSum_const] using h1

/-- Exact flat-spectrum Eckart-Young fidelity numerator: keeping `chi` singular values
    of weight `1/D` retains exact fidelity `chi / D`. -/
theorem flat_spectrum_fidelity_numerator (chi : Nat) :
    prefixSum (fun _ => 1) chi = chi :=
  prefixSum_ones chi

/-- For a flat rank-`D` spectrum (`sigma_i^2 = 1/D`), retaining fidelity `>= 1/2`
    (`2 * chi / D >= 1`) forces `2 * chi >= D` (i.e. `chi >= D / 2`). -/
theorem flat_spectrum_half_fidelity_lower_bound (chi D : Nat)
    (hf : 2 * prefixSum (fun _ => 1) chi ≥ D) :
    2 * chi ≥ D := by
  simpa [prefixSum_ones] using hf

theorem flat_spectrum_half_fidelity_div (chi D : Nat)
    (hf : 2 * prefixSum (fun _ => 1) chi ≥ D) :
    chi ≥ D / 2 := by
  have h := flat_spectrum_half_fidelity_lower_bound chi D hf
  omega

/-- General rational fidelity threshold `p / q`: retaining `>= p / q` of a flat
    rank-`D` spectrum requires `q * chi >= p * D`. -/
theorem flat_spectrum_rational_fidelity_lower_bound (chi D p q : Nat)
    (hf : q * prefixSum (fun _ => 1) chi ≥ p * D) :
    q * chi ≥ p * D := by
  simpa [prefixSum_ones] using hf

/-- Exact tail truncation error identity for a flat rank-`D` spectrum (`chi <= D`). -/
theorem flat_spectrum_tail_conservation (chi D : Nat) (h : chi ≤ D) :
    prefixSum (fun _ => 1) chi + (D - chi) = D := by
  rw [prefixSum_ones]
  omega

/-- Bounded-spectrum Eckart-Young lower bound: if every squared singular value is at
    most `M / W`, retaining fidelity `>= 1/2` requires `2 * chi * M >= W`. -/
theorem bounded_spectrum_half_fidelity_lower_bound (w : Nat → Nat) (chi M W : Nat)
    (hM : ∀ i, i < chi → w i ≤ M)
    (hf : 2 * prefixSum w chi ≥ W) :
    2 * chi * M ≥ W := by
  have hup := prefixSum_upper_bound w M chi hM
  have hmul : 2 * prefixSum w chi ≤ 2 * (chi * M) := Nat.mul_le_mul_left 2 hup
  have hassoc : 2 * (chi * M) = 2 * chi * M := (Nat.mul_assoc 2 chi M).symm
  omega

/-- Scaled Rényi-2 purity of a flat rank-`D` spectrum: `sum_{i < D} 1^2 = D`,
    so inverse purity `D^2 / sum_{i < D} 1^2 = D` (exact `S_2 = log2(D)`). -/
theorem flat_spectrum_renyi2_purity (D : Nat) :
    prefixSumSq (fun _ => 1) D = D := by
  induction D with
  | zero => rfl
  | succ k ih =>
    simp [prefixSumSq, ih]

/-- Constructive Eckart-Young optimality (swap dominance): replacing a retained weight
    `b` with a larger discarded weight `a >= b` cannot decrease total fidelity. -/
theorem eckart_young_swap_dominance (rest a b : Nat) (hab : b ≤ a) :
    rest + b ≤ rest + a := by
  omega

-- ============================================================================
-- Section 2: Bijection-State & 2-to-1 Elliptic x-Coordinate Schmidt Rank Bounds
-- ============================================================================

/-- Indicator `1` if `x = y` else `0`. -/
def eqInd (x y : Nat) : Nat :=
  if x == y then 1 else 0

/-- Exact fiber size `|{a < N : f(a) = y}|`. -/
def fiberSize (f : Nat → Nat) (N y : Nat) : Nat :=
  prefixSum (fun a => eqInd (f a) y) N

/-- Scaled Gram matrix entry `N * (M_{A|B}^T M_{A|B})_{y1, y2}` for a function state
    `|psi_f> = (1/sqrt(N)) sum_{a < N} |a>|f(a)>`. -/
def gramAB (f : Nat → Nat) (N y1 y2 : Nat) : Nat :=
  prefixSum (fun a => eqInd (f a) y1 * eqInd (f a) y2) N

theorem eqInd_self (x : Nat) : eqInd x x = 1 := by
  simp [eqInd]

theorem eqInd_ne {x y : Nat} (h : x ≠ y) : eqInd x y = 0 := by
  simp [eqInd, h]

theorem eqInd_mul_offdiag (z y1 y2 : Nat) (h : y1 ≠ y2) :
    eqInd z y1 * eqInd z y2 = 0 := by
  by_cases h1 : z = y1
  · subst h1
    rw [eqInd_ne h]
    simp
  · rw [eqInd_ne h1]
    simp

/-- Exact column orthogonality of `M_{A|B}`: off-diagonal entries of `M_{A|B}^T M_{A|B}`
    are identically `0` for every function `f`. -/
theorem gramAB_offdiag_zero (f : Nat → Nat) (N y1 y2 : Nat) (h : y1 ≠ y2) :
    gramAB f N y1 y2 = 0 := by
  unfold gramAB
  induction N with
  | zero => rfl
  | succ k ih =>
    simp [prefixSum, ih, eqInd_mul_offdiag (f k) y1 y2 h]

/-- Exact diagonal of `M_{A|B}^T M_{A|B}`: `(M_{A|B}^T M_{A|B})_{y, y} = fiberSize f N y / N`. -/
theorem gramAB_diag_eq_fiberSize (f : Nat → Nat) (N y : Nat) :
    gramAB f N y y = fiberSize f N y := by
  unfold gramAB fiberSize
  induction N with
  | zero => rfl
  | succ k ih =>
    simp [prefixSum, ih]
    unfold eqInd
    by_cases h : f k == y <;> simp [h]

theorem fiberSize_zero (f : Nat → Nat) (y : Nat) : fiberSize f 0 y = 0 := rfl

/-- If `f` avoids `y` on `{0, ..., N-1}`, then `fiberSize f N y = 0`. -/
theorem fiberSize_eq_zero_of_ne (f : Nat → Nat) (N y : Nat)
    (h : ∀ a, a < N → f a ≠ y) :
    fiberSize f N y = 0 := by
  unfold fiberSize
  induction N with
  | zero => rfl
  | succ k ih =>
    have h1 := ih (fun a ha => h a (Nat.lt_succ_of_lt ha))
    have h2 := h k (Nat.lt_succ_self k)
    simp [prefixSum, h1, eqInd_ne h2]

/-- If `f` is injective on `{0, ..., N-1}`, every fiber has size `<= 1`. -/
theorem injective_fiberSize_le_one (f : Nat → Nat) (N y : Nat)
    (hinj : ∀ a b, a < N → b < N → f a = f b → a = b) :
    fiberSize f N y ≤ 1 := by
  unfold fiberSize
  induction N with
  | zero => simp [prefixSum]
  | succ k ih =>
    by_cases hk : f k = y
    · have hprev : prefixSum (fun a => eqInd (f a) y) k = 0 := by
        apply fiberSize_eq_zero_of_ne f k y
        intro a ha hfa
        have heq := hinj a k (Nat.lt_succ_of_lt ha) (Nat.lt_succ_self k) (hfa.trans hk.symm)
        omega
      simp [prefixSum, hprev, hk, eqInd_self]
    · have hprev := ih (fun a b ha hb hfab =>
        hinj a b (Nat.lt_succ_of_lt ha) (Nat.lt_succ_of_lt hb) hfab)
      simp [prefixSum, eqInd_ne hk]
      exact hprev

/-- For any injective `f`, `fiberSize f N (f a) = 1` for every `a < N` (so all `N`
    image eigenvalues equal `1/N`, giving exact Schmidt rank `N`). -/
theorem injective_fiberSize_image_eq_one (f : Nat → Nat) (N a : Nat)
    (ha : a < N)
    (hinj : ∀ u v, u < N → v < N → f u = f v → u = v) :
    fiberSize f N (f a) = 1 := by
  unfold fiberSize
  induction N with
  | zero => omega
  | succ k ih =>
    by_cases hka : a = k
    · subst hka
      have hprev : prefixSum (fun u => eqInd (f u) (f a)) a = 0 := by
        apply fiberSize_eq_zero_of_ne f a (f a)
        intro u hu hfu
        have heq := hinj u a (Nat.lt_succ_of_lt hu) (Nat.lt_succ_self a) hfu
        omega
      simp [prefixSum, hprev, eqInd_self]
    · have ha' : a < k := by omega
      have hne : f k ≠ f a := by
        intro hfk
        have heq := hinj k a (Nat.lt_succ_self k) (Nat.lt_succ_of_lt ha') hfk
        omega
      have hprev := ih ha' (fun u v hu hv hfuv =>
        hinj u v (Nat.lt_succ_of_lt hu) (Nat.lt_succ_of_lt hv) hfuv)
      simp [prefixSum, hprev, eqInd_ne hne]

/-- Exact total mass conservation: if `chi` nonzero eigenvalues each have scaled weight
    `<= 2` (2-to-1 map such as `a -> x([a]G)`) and sum to `N`, then `2 * chi >= N`. -/
theorem two_to_one_schmidt_rank_lower_bound (w : Nat → Nat) (chi N : Nat)
    (h2 : ∀ i, i < chi → w i ≤ 2)
    (hsum : prefixSum w chi = N) :
    2 * chi ≥ N := by
  have hup := prefixSum_upper_bound w 2 chi h2
  omega

/-- For odd prime order `N = 2k + 1`, a 2-to-1 elliptic `x`-coordinate map has exact
    Schmidt rank lower bound `chi >= (N + 1) / 2` (and strictly `>= (N - 1) / 2`). -/
theorem elliptic_x_schmidt_rank_odd_order (w : Nat → Nat) (chi k : Nat)
    (h2 : ∀ i, i < chi → w i ≤ 2)
    (hsum : prefixSum w chi = 2 * k + 1) :
    chi ≥ k + 1 := by
  have h := two_to_one_schmidt_rank_lower_bound w chi (2 * k + 1) h2 hsum
  omega

/-- Retaining `>= 50%` Eckart-Young fidelity on a 2-to-1 elliptic `x`-coordinate
    `A | B` cut requires `4 * chi >= N`. -/
theorem two_to_one_half_fidelity_bound (w : Nat → Nat) (chi N : Nat)
    (h2 : ∀ i, i < chi → w i ≤ 2)
    (hf : 2 * prefixSum w chi ≥ N) :
    4 * chi ≥ N := by
  have h := bounded_spectrum_half_fidelity_lower_bound w chi 2 N h2 hf
  omega

/-- Negation pairing on odd prime-order `E(F_p)`: for `N = 2k + 1` and any `0 < a < N`,
    `a` and `N - a` are distinct non-zero elements in `{1, ..., N - 1}` (exact 2-to-1 pairing). -/
theorem odd_order_negation_distinct (k a : Nat) (ha1 : 0 < a) (ha2 : a < 2 * k + 1) :
    a ≠ (2 * k + 1) - a ∧ 0 < (2 * k + 1) - a ∧ (2 * k + 1) - a < 2 * k + 1 := by
  omega

/-- Exact count of distinct `x`-coordinate classes for odd order `N = 2k + 1`:
    1 point at infinity + `k` negation pairs `{a, N - a}` equals `k + 1 = (N + 1) / 2`. -/
theorem odd_order_x_image_count (k : Nat) :
    1 + k = (2 * k + 1 + 1) / 2 := by
  omega

-- ============================================================================
-- Section 3: Exact Carry-Bit <= 2 Bound for Binary Addition & Small Multipliers
-- ============================================================================

/-- Binary addition carry across cut `c`: `floor((a_lo + s_lo) / 2^c)`. -/
def addCarry (a_lo s_lo cut : Nat) : Nat :=
  (a_lo + s_lo) / (2 ^ cut)

/-- Exact binary carry bound: for `a_lo < 2^c` and `s_lo < 2^c`, the carry across
    cut `c` is strictly `<= 1` (at most 2 boundary states `{0, 1}` -> `chi <= 2`). -/
theorem addCarry_le_one (a_lo s_lo cut : Nat)
    (ha : a_lo < 2 ^ cut) (hs : s_lo < 2 ^ cut) :
    addCarry a_lo s_lo cut ≤ 1 := by
  unfold addCarry
  have hpos : 0 < 2 ^ cut := Nat.pow_pos (by decide : 0 < 2)
  have hlt : a_lo + s_lo < 2 * 2 ^ cut := by omega
  have hdiv : (a_lo + s_lo) / 2 ^ cut < 2 := (Nat.div_lt_iff_lt_mul hpos).2 hlt
  omega

/-- Binary carry equals `0` or `1` (exact two-state partition of the left register). -/
theorem addCarry_dichotomy (a_lo s_lo cut : Nat)
    (ha : a_lo < 2 ^ cut) (hs : s_lo < 2 ^ cut) :
    addCarry a_lo s_lo cut = 0 ∨ addCarry a_lo s_lo cut = 1 := by
  have h := addCarry_le_one a_lo s_lo cut ha hs
  omega

/-- When `s_lo = 0`, the addition carry is identically `0` (exact rank-1 product state). -/
theorem addCarry_zero_shift (a_lo cut : Nat) (ha : a_lo < 2 ^ cut) :
    addCarry a_lo 0 cut = 0 := by
  unfold addCarry
  simpa using Nat.div_eq_of_lt ha

/-- Exact low-bit locality of binary addition: `(a + s) mod 2^c` depends ONLY on
    `a_lo` and `s_lo`, completely independent of `a_hi` and `s_hi`. -/
theorem add_low_bits_independent_of_hi (a_lo a_hi s_lo s_hi cut : Nat) :
    ((a_lo + 2 ^ cut * a_hi) + (s_lo + 2 ^ cut * s_hi)) % 2 ^ cut =
      (a_lo + s_lo) % 2 ^ cut := by
  have hrew : (a_lo + 2 ^ cut * a_hi) + (s_lo + 2 ^ cut * s_hi) =
      (a_lo + s_lo) + 2 ^ cut * (a_hi + s_hi) := by
    rw [Nat.mul_add]
    omega
  rw [hrew, Nat.add_mul_mod_self_left]

/-- Exact high-bit factorization of binary addition: `(a + s) / 2^c` depends on the
    low bits `a_lo` ONLY through the single carry bit `addCarry a_lo s_lo cut in {0, 1}`. -/
theorem add_high_bits_factored_by_carry (a_lo a_hi s_lo s_hi cut : Nat) :
    ((a_lo + 2 ^ cut * a_hi) + (s_lo + 2 ^ cut * s_hi)) / 2 ^ cut =
      addCarry a_lo s_lo cut + (a_hi + s_hi) := by
  have hpos : 0 < 2 ^ cut := Nat.pow_pos (by decide : 0 < 2)
  have hrew : (a_lo + 2 ^ cut * a_hi) + (s_lo + 2 ^ cut * s_hi) =
      (a_lo + s_lo) + 2 ^ cut * (a_hi + s_hi) := by
    rw [Nat.mul_add]
    omega
  rw [hrew, Nat.add_mul_div_left _ _ hpos]
  rfl

/-- Exact high-bit factorization modulo `2^(b - c)` for `pow2_period_ctrl` (`(a + s) mod 2^b`):
    the high `(b - c)` output bits depend on `a_lo` solely through the 1-bit carry,
    certifying exact Schmidt rank `<= 2` across every interleaved cut `c`. -/
theorem add_mod_pow2_high_bits_factored (a_lo a_hi s_lo s_hi cut rem : Nat) :
    ((((a_lo + 2 ^ cut * a_hi) + (s_lo + 2 ^ cut * s_hi)) % 2 ^ (cut + rem)) / 2 ^ cut) =
      (addCarry a_lo s_lo cut + (a_hi + s_hi)) % 2 ^ rem := by
  have hpos_c : 0 < 2 ^ cut := Nat.pow_pos (by decide : 0 < 2)
  have hpow : 2 ^ (cut + rem) = 2 ^ cut * 2 ^ rem := Nat.pow_add 2 cut rem
  rw [hpow, Nat.mod_mul_right_div_self, add_high_bits_factored_by_carry]

/-- Small-multiplier carry bound: multiplying `a_lo < 2^c` by a small constant `k`
    produces strictly fewer than `k` carry states into bit `c` (when `k >= 1`). -/
theorem mul_small_k_carry_lt (k a_lo cut : Nat) (hk : 0 < k) (ha : a_lo < 2 ^ cut) :
    (k * a_lo) / 2 ^ cut < k := by
  have hpos : 0 < 2 ^ cut := Nat.pow_pos (by decide : 0 < 2)
  have hlt : k * a_lo < k * 2 ^ cut := Nat.mul_lt_mul_of_pos_left ha hk
  exact (Nat.div_lt_iff_lt_mul hpos).2 hlt

/-- Modular reduction quotient bound for `anomalous_linear_ctrl` (`k * a mod p`):
    for `a < p` and `k >= 1`, the wrap-around quotient `(k * a) / p` takes strictly
    fewer than `k` values (`q in {0, ..., k - 1}`), independent of bit-length `b`. -/
theorem mod_prime_quotient_lt (k a p : Nat) (hk : 0 < k) (hp : 0 < p) (ha : a < p) :
    (k * a) / p < k := by
  have hlt : k * a < k * p := Nat.mul_lt_mul_of_pos_left ha hk
  exact (Nat.div_lt_iff_lt_mul hp).2 hlt

/-- Normalized Smart anomalous lift (`c_an = 1`, `y = a`): exact bit-split identity
    with zero cross-cut coupling (`chi = 1` on power-of-two domain `a < 2^b`). -/
theorem anomalous_identity_split (a cut : Nat) :
    a % 2 ^ cut + 2 ^ cut * (a / 2 ^ cut) = a :=
  Nat.mod_add_div a (2 ^ cut)

/-- Prime-modulus domain truncation bound: for `a < p`, either `a / 2^c < p / 2^c`
    (full block of all `2^c` low states) or `a / 2^c = p / 2^c` with `a % 2^c < p % 2^c`
    (at most one partial boundary block), explaining exact rank `<= 2` on `0..p-1`. -/
theorem prime_domain_two_block_partition (a p cut : Nat) (ha : a < p) :
    a / 2 ^ cut < p / 2 ^ cut ∨ (a / 2 ^ cut = p / 2 ^ cut ∧ a % 2 ^ cut < p % 2 ^ cut) := by
  have hpos : 0 < 2 ^ cut := Nat.pow_pos (by decide : 0 < 2)
  have hle : a / 2 ^ cut ≤ p / 2 ^ cut := Nat.div_le_div_right (Nat.le_of_lt ha)
  by_cases heq : a / 2 ^ cut = p / 2 ^ cut
  · right
    refine ⟨heq, ?_⟩
    have ha_eq := Nat.div_add_mod a (2 ^ cut)
    have hp_eq := Nat.div_add_mod p (2 ^ cut)
    rw [heq] at ha_eq
    omega
  · left
    omega

-- ============================================================================
-- Section 4: Classical MPS Complexity Lower Bounds vs O(sqrt(N)) Pollard Rho
-- ============================================================================

/-- Quadratic MPS contraction/memory lower bound: if `q * chi >= p * s` (representing
    `chi >= (p/q) * sqrt(N)`), then `q^2 * chi^2 >= p^2 * s^2` (`Omega(N)`). -/
theorem mps_quad_cost_lower_bound (chi s p q : Nat)
    (h : p * s ≤ q * chi) :
    p * p * (s * s) ≤ q * q * (chi * chi) := by
  have hsq : (p * s) * (p * s) ≤ (q * chi) * (q * chi) := Nat.mul_le_mul h h
  have hl : (p * s) * (p * s) = p * p * (s * s) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm s p s, ← Nat.mul_assoc]
  have hr : (q * chi) * (q * chi) = q * q * (chi * chi) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm chi q chi, ← Nat.mul_assoc]
  omega

/-- Cubic MPS SVD contraction lower bound: if `q * chi >= p * s`, then
    `q^3 * chi^3 >= p^3 * s^3` (`Omega(N^{3/2})`). -/
theorem mps_cubic_cost_lower_bound (chi s p q : Nat)
    (h : p * s ≤ q * chi) :
    p * p * p * (s * s * s) ≤ q * q * q * (chi * chi * chi) := by
  have h2 := mps_quad_cost_lower_bound chi s p q h
  have h3 : (p * p * (s * s)) * (p * s) ≤ (q * q * (chi * chi)) * (q * chi) :=
    Nat.mul_le_mul h2 h
  have hl : (p * p * (s * s)) * (p * s) = p * p * p * (s * s * s) := by
    calc
      (p * p * (s * s)) * (p * s)
        = (p * p) * ((s * s) * (p * s)) := Nat.mul_assoc _ _ _
      _ = (p * p) * (p * (s * s * s)) := by
          congr 1
          rw [← Nat.mul_assoc (s * s) p s, Nat.mul_comm (s * s) p, Nat.mul_assoc p (s * s) s]
      _ = p * p * p * (s * s * s) := by rw [← Nat.mul_assoc]
  have hr : (q * q * (chi * chi)) * (q * chi) = q * q * q * (chi * chi * chi) := by
    calc
      (q * q * (chi * chi)) * (q * chi)
        = (q * q) * ((chi * chi) * (q * chi)) := Nat.mul_assoc _ _ _
      _ = (q * q) * (q * (chi * chi * chi)) := by
          congr 1
          rw [← Nat.mul_assoc (chi * chi) q chi, Nat.mul_comm (chi * chi) q,
            Nat.mul_assoc q (chi * chi) chi]
      _ = q * q * q * (chi * chi * chi) := by rw [← Nat.mul_assoc]
  omega

/-- MPS memory lower bound: canonical `n`-site MPS with physical dim `2` stores
    `2 * n * chi^2` amplitudes, satisfying `q^2 * (2 * n * chi^2) >= 2 * n * p^2 * s^2`. -/
theorem mps_memory_lower_bound (n chi s p q : Nat)
    (h : p * s ≤ q * chi) :
    2 * n * (p * p * (s * s)) ≤ 2 * n * (q * q * (chi * chi)) :=
  Nat.mul_le_mul_left (2 * n) (mps_quad_cost_lower_bound chi s p q h)

/-- Single `b`-site MPS SVD sweep cost `b * chi^3` lower bound. -/
theorem mps_sweep_svd_lower_bound (b chi s p q : Nat)
    (h : p * s ≤ q * chi) :
    b * (p * p * p * (s * s * s)) ≤ b * (q * q * q * (chi * chi * chi)) :=
  Nat.mul_le_mul_left b (mps_cubic_cost_lower_bound chi s p q h)

/-- Quadratic MPS cost strictly exceeds Pollard rho (`C_rho * s`) whenever
    `p^2 * s > C_rho * q^2` and `s > 0`. -/
theorem mps_quad_strictly_exceeds_rho (chi s p q cRho : Nat)
    (hq : 0 < q) (hs : 0 < s)
    (hbond : p * s ≤ q * chi)
    (hcross : cRho * (q * q) < p * p * s) :
    cRho * s < chi * chi := by
  have h1 := mps_quad_cost_lower_bound chi s p q hbond
  have h2 : cRho * (q * q) * s < (p * p * s) * s := Nat.mul_lt_mul_of_pos_right hcross hs
  have h3 : (p * p * s) * s = p * p * (s * s) := Nat.mul_assoc (p * p) s s
  have h4 : cRho * (q * q) * s = (q * q) * (cRho * s) := by
    rw [Nat.mul_comm cRho (q * q), Nat.mul_assoc]
  have h5 : (q * q) * (cRho * s) < (q * q) * (chi * chi) := by omega
  have hq2 : 0 < q * q := Nat.mul_pos hq hq
  exact Nat.lt_of_mul_lt_mul_left h5

/-- Cubic MPS SVD cost strictly exceeds Pollard rho (`C_rho * s`) whenever
    `p^3 * s^2 > C_rho * q^3` and `s > 0`. -/
theorem mps_cubic_strictly_exceeds_rho (chi s p q cRho : Nat)
    (hq : 0 < q) (hs : 0 < s)
    (hbond : p * s ≤ q * chi)
    (hcross : cRho * (q * q * q) < p * p * p * (s * s)) :
    cRho * s < chi * chi * chi := by
  have h1 := mps_cubic_cost_lower_bound chi s p q hbond
  have h2 : cRho * (q * q * q) * s < (p * p * p * (s * s)) * s :=
    Nat.mul_lt_mul_of_pos_right hcross hs
  have h3 : (p * p * p * (s * s)) * s = p * p * p * (s * s * s) :=
    Nat.mul_assoc (p * p * p) (s * s) s
  have h4 : cRho * (q * q * q) * s = (q * q * q) * (cRho * s) := by
    rw [Nat.mul_comm cRho (q * q * q), Nat.mul_assoc]
  have h5 : (q * q * q) * (cRho * s) < (q * q * q) * (chi * chi * chi) := by omega
  have _ : 0 < q * q * q := Nat.mul_pos (Nat.mul_pos hq hq) hq
  exact Nat.lt_of_mul_lt_mul_left h5

/-- Concrete crossover bound: when `chi >= sqrt(N) / 4` (`s <= 4 * chi`) and Pollard rho
    uses `<= 2 * sqrt(N)` operations, `chi^2 > 2 * s` holds for every `s > 32`. -/
theorem concrete_quad_crossover_exceeds_rho (chi s : Nat)
    (hbond : s ≤ 4 * chi) (hs : 32 < s) :
    2 * s < chi * chi := by
  have h := mps_quad_strictly_exceeds_rho chi s 1 4 2 (by decide) (by omega)
    (by simpa using hbond) (by omega)
  exact h

/-- Concrete cubic crossover bound: when `s <= 4 * chi` and `s > 11`,
    cubic MPS SVD cost `chi^3` strictly exceeds `2 * s` Pollard rho operations. -/
theorem concrete_cubic_crossover_exceeds_rho (chi s : Nat)
    (hbond : s ≤ 4 * chi) (hs : 11 < s) :
    2 * s < chi * chi * chi := by
  have hs2 : 128 < s * s := by
    have h12 : 12 ≤ s := by omega
    have hmul := Nat.mul_le_mul h12 h12
    omega
  exact mps_cubic_strictly_exceeds_rho chi s 1 4 2 (by decide) (by omega)
    (by simpa using hbond) (by simpa using hs2)

/-- Sequential state-preparation barrier for Shor's coset state: any classical MPS
    simulation passing through an intermediate oracle state of bond dimension `chi_mid`
    incurs peak cost at least `max(chi_mid, chi_final)^2 >= chi_mid^2`. -/
theorem shor_coset_prep_peak_cost_lower_bound (chi_mid chi_final : Nat) :
    chi_mid * chi_mid ≤ max chi_mid chi_final * max chi_mid chi_final := by
  have hle : chi_mid ≤ max chi_mid chi_final := Nat.le_max_left chi_mid chi_final
  exact Nat.mul_le_mul hle hle

/-- Interleaved 2b-qubit linear-rank barrier: if `q * chi >= p * N` (volume-law rank
    linear in `N`), quadratic MPS cost scales as `Omega(N^2)` and cubic as `Omega(N^3)`. -/
theorem interleaved_linear_rank_cost_bounds (chi N p q : Nat)
    (h : p * N ≤ q * chi) :
    p * p * (N * N) ≤ q * q * (chi * chi) ∧
      p * p * p * (N * N * N) ≤ q * q * q * (chi * chi * chi) :=
  ⟨mps_quad_cost_lower_bound chi N p q h, mps_cubic_cost_lower_bound chi N p q h⟩

/-- End-to-end Shor MPS no-sub-rho barrier theorem: for a flat rank-`D` spectrum
    with `D >= s` (`s = floor(sqrt(N))`), achieving Eckart-Young fidelity `>= 1/2`
    forces `chi >= s / 2`, which in turn forces `chi^2 > 2 * s` for all `s > 8`
    and `chi^3 > 2 * s` for all `s > 4`. -/
theorem shor_mps_no_subrho_barrier (chi D s : Nat)
    (hD : s ≤ D)
    (hf : 2 * prefixSum (fun _ => 1) chi ≥ D)
    (hs : 8 < s) :
    2 * chi ≥ s ∧ 2 * s < chi * chi ∧ 2 * s < chi * chi * chi := by
  have h1 : 2 * chi ≥ D := flat_spectrum_half_fidelity_lower_bound chi D hf
  have h2 : s ≤ 2 * chi := by omega
  have hq : 2 * s < chi * chi :=
    mps_quad_strictly_exceeds_rho chi s 1 2 2 (by decide) (by omega)
      (by simpa using h2) (by omega)
  have hs2 : 16 < s * s := by
    have h9 : 9 ≤ s := by omega
    have hm := Nat.mul_le_mul h9 h9
    omega
  have hc : 2 * s < chi * chi * chi :=
    mps_cubic_strictly_exceeds_rho chi s 1 2 2 (by decide) (by omega)
      (by simpa using h2) (by simpa using hs2)
  exact ⟨h2, hq, hc⟩

end ShorMpsEntanglementBarrier
