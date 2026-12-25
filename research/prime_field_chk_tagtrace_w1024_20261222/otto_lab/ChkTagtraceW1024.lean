/-
  Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for
  `CHK-TAGTRACE-W1024-SWEEP-20261222` (`EXP-CHK-TAGTRACE-W1024-001`, closing
  `LEAD-RHO-cheaper-step-primitives`).

  Proves (`0 sorry`, `0` compiler warnings, standard axioms only):
  (I)   Skipped-Intermediate Macro-Jump Birthday Accounting (`k`-step jump obstruction):
        Executing `T` macro-jumps of stride `k >= 2` without recording or DP-testing
        the `k - 1` intermediate points visits and tests ONLY `T` states (`T*(T-1)/2`
        unordered collision pairs, NOT `(k*T)*(k*T-1)/2`), inflating nominal scalar
        steps by `k` for the same birthday collision expectation and admitting
        explicit odd-phase trajectory crossings that remain invisible forever under stride-2 jumps.
  (II)  Cheon-Hong-Kim (CHK) Multiplicative Interval Continuity in `Z` / `F_p^*`:
        Integer multiplication `x |-> x * M` maps any `b`-bit MSB prefix bucket
        `[u * W, (u + 1) * W - 1]` into `[u * W * M, ((u + 1) * W - 1) * M]` of bounded
        width `(W - 1) * M`; whenever `(L * M) / p = (U * M) / p`, reduction `mod p`
        preserves order without wraparound (`(x * M) % p in [(L*M)%p, (U*M)%p]`), giving a
        100% sound `O(1)` certificate for unambiguous next-tag prediction, intermediate
        non-DP exclusion, and exact 2-step product associativity.
  (III) Elliptic-Curve Modular-Inverse Scrambling, `2`-to-`1` `y`-Branch Splitting & Cost Model:
        (a) Unit-step modular-inverse half-field jump (`1 -> 2` jumps by `(p - 1) / 2` in `F_p`)
            and distinctness of adjacent modular inverses (`inv(a) % p != inv(a + 1) % p`);
        (b) `2`-to-`1` `y`-sign chord-numerator splitting: even at a SINGLE fixed `x_P` (zero
            interval width!), `P_+ = (x_P, y_P)` and `P_- = (x_P, p - y_P)` yield distinct
            squared chord numerators `(y_S - y_P)^2 ≢ (y_S + y_P)^2 (mod p)` whenever
            `4 * y_P * y_S ≢ 0 (mod p)`;
        (c) Montgomery batched affine operation dominance over inversion-free mixed Jacobian
            steps, zero-skip CHK lookup overhead monotonicity, and `W`-amortization monotonicity.
-/

namespace ChkTagtraceW1024

/-! ## Part I: Skipped-Intermediate Macro-Jump Birthday Accounting -/

/-- `k`-fold iterate of a deterministic transition map `f : α → α`. -/
def iterateStep {α : Type} (f : α → α) : Nat → α → α
  | 0, s => s
  | k + 1, s => iterateStep f k (f s)

/-- Sequence of `T` recorded/visited states produced by `T` applications of `step`
    after initial state `s0` (`[step s0, step^2 s0, ..., step^T s0]`). -/
def visitedStates {α : Type} (step : α → α) (s0 : α) : Nat → List α
  | 0 => []
  | T + 1 => step s0 :: visitedStates step (step s0) T

/-- Twice the number of unordered birthday pairs among `N` visited states: `N * (N - 1)`. -/
def birthdayPairs2x (N : Nat) : Nat :=
  N * (N - 1)

/-- Number of unordered birthday collision pairs among `N` visited states: `N * (N - 1) / 2`. -/
def birthdayPairs (N : Nat) : Nat :=
  (N * (N - 1)) / 2

/-- Theorem 1: Any transition function `step` applied `T` times records exactly `T` visited states. -/
theorem visitedStates_length {α : Type} (step : α → α) (s0 : α) :
    ∀ T : Nat, (visitedStates step s0 T).length = T
  | 0 => rfl
  | T + 1 => by
      simp [visitedStates, visitedStates_length step (step s0) T]

/-- Theorem 2: Executing `T` steps of ANY `k`-step macro jump `iterateStep f k`
    records and tests ONLY `T` visited states (independent of stride `k`). -/
theorem macro_visited_length_eq_T {α : Type} (f : α → α) (k T : Nat) (s0 : α) :
    (visitedStates (iterateStep f k) s0 T).length = T :=
  visitedStates_length (iterateStep f k) s0 T

/-- Theorem 3: Executing `k * T` genuine 1-step additions records `k * T` visited states —
    strictly more than `T` macro-jumps whenever `k >= 2` and `T >= 1`. -/
theorem base_visited_strictly_exceeds_macro {α : Type} (f : α → α)
    (k T : Nat) (s0 : α) (hk : 2 ≤ k) (hT : 1 ≤ T) :
    (visitedStates (iterateStep f k) s0 T).length <
      (visitedStates f s0 (k * T)).length := by
  rw [visitedStates_length, visitedStates_length]
  have h1 : 1 * T < k * T := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

/-- Theorem 4: Tested birthday collision pairs among `T` recorded macro-states depend ONLY
    on the visited state count `T`, NOT on the nominal scalar stride `k`. -/
theorem macro_tested_pairs_eq_T_pairs {α : Type} (f : α → α) (k T : Nat) (s0 : α) :
    birthdayPairs (visitedStates (iterateStep f k) s0 T).length = birthdayPairs T := by
  rw [visitedStates_length]

/-- Theorem 5: General `k`-stride exact birthday-pair identity: for all `k >= 1` and `T >= 1`,
    `birthdayPairs2x (k * T) = k * k * birthdayPairs2x T + (k * T) * (k - 1)`. -/
theorem pairs2x_macro_exact_deficit (k T : Nat) (_hk : 1 ≤ k) (hT : 1 ≤ T) :
    birthdayPairs2x (k * T) = k * k * birthdayPairs2x T + (k * T) * (k - 1) := by
  unfold birthdayPairs2x
  have hT1 : T = (T - 1) + 1 := by omega
  have hkT : k * T = k * (T - 1) + k := by
    conv => lhs; rw [hT1]
    rw [Nat.mul_add, Nat.mul_one]
  have hkT_sub : k * T - 1 = k * (T - 1) + (k - 1) := by omega
  rw [hkT_sub, Nat.mul_add (k * T)]
  have h3 : k * k * (T * (T - 1)) = (k * T) * (k * (T - 1)) := by
    simp only [Nat.mul_assoc, Nat.mul_left_comm]
  rw [h3]

/-- Theorem 6: Exact quadratic scaling identity for stride `k = 2` (`r^2 = 256` macro table):
    `birthdayPairs2x (2 * T) = 4 * birthdayPairs2x T + 2 * T` for all `T`.
    Skipping the odd-indexed intermediate point sacrifices MORE than `3/4` of the
    `(2*T)`-state birthday collision pairs (`T` macro-jumps test `T(T-1)/2`, NOT `2T(2T-1)/2`). -/
theorem pairs2x_stride2_quadruple_gap :
    ∀ T : Nat, birthdayPairs2x (2 * T) = 4 * birthdayPairs2x T + 2 * T
  | 0 => rfl
  | T + 1 => by
      have h := pairs2x_macro_exact_deficit 2 (T + 1) (by omega) (by omega)
      have h2 : 2 * 2 = 4 := rfl
      have h1 : 2 - 1 = 1 := rfl
      rw [h2, h1, Nat.mul_one] at h
      exact h

/-- Theorem 7: Exact quadratic scaling identity for stride `k = 3` (`r^3 = 4096` macro table):
    `birthdayPairs2x (3 * T) = 9 * birthdayPairs2x T + 6 * T` for all `T`. -/
theorem pairs2x_stride3_ninefold_gap :
    ∀ T : Nat, birthdayPairs2x (3 * T) = 9 * birthdayPairs2x T + 6 * T
  | 0 => rfl
  | T + 1 => by
      have h := pairs2x_macro_exact_deficit 3 (T + 1) (by omega) (by omega)
      have h9 : 3 * 3 = 9 := rfl
      have h2 : 3 - 1 = 2 := rfl
      rw [h9, h2] at h
      omega

/-- Theorem 8: Strict `k^2` birthday pair deficit for all `k >= 2` and `T >= 1`:
    `k * k * birthdayPairs2x T < birthdayPairs2x (k * T)`. -/
theorem pairs2x_macro_strictly_below_k_sq (k T : Nat) (hk : 2 ≤ k) (hT : 1 ≤ T) :
    k * k * birthdayPairs2x T < birthdayPairs2x (k * T) := by
  rw [pairs2x_macro_exact_deficit k T (by omega) hT]
  have hpos : 0 < (k * T) * (k - 1) :=
    Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
  omega

/-- Theorem 8: Nominal scalar-step `k`-fold inflation for matched collision expectation:
    If two walks visit the same number `T` of collision-eligible group states (`T >= 1`),
    a `k`-step macro walk accumulates `k * T` nominal base steps vs `T` for the `1`-step walk. -/
theorem nominal_steps_k_inflation (k T : Nat) (hk : 2 ≤ k) (hT : 1 ≤ T) :
    T < k * T ∧ (k * T) / k = T := by
  refine ⟨?_, Nat.mul_div_right T (by omega)⟩
  have h1 : 1 * T < k * T := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  omega

/-- Theorem 9 (Constructive Odd-Phase Missed-Collision Obstruction):
    On cyclic states `Fin 4` under `f(x) = (x + 1) mod 4`, a walker starting at `0` and a
    walker starting at `1` collide immediately in `1` base step (`f 0 = 1`), yet under the
    `2`-step macro jump `iterateStep f 2` (`x |-> (x + 2) mod 4`), the even-parity orbit
    `{0, 2}` and odd-parity orbit `{1, 3}` NEVER intersect for ANY number of macro-steps `T`! -/
def cycle4Step (x : Nat) : Nat := (x + 1) % 4

theorem cycle4_one_step_collides_immediately :
    cycle4Step 0 = 1 := rfl

theorem cycle4_macro2_parity_preserved (x : Nat) :
    ∀ T : Nat, ((visitedStates (iterateStep cycle4Step 2) x T).all (fun y => y % 2 == x % 2)) = true
  | 0 => rfl
  | T + 1 => by
      have hstep : (iterateStep cycle4Step 2 x) % 2 = x % 2 := by
        simp [iterateStep, cycle4Step]
        omega
      simp only [visitedStates, List.all_cons]
      have ih := cycle4_macro2_parity_preserved (iterateStep cycle4Step 2 x) T
      rw [hstep] at ih
      simp [hstep, ih]

theorem odd_phase_crossing_missed_forever (T : Nat) :
    ∀ y ∈ visitedStates (iterateStep cycle4Step 2) 0 T,
    ∀ z ∈ visitedStates (iterateStep cycle4Step 2) 1 T,
    y ≠ z := by
  intro y hy z hz heq
  have h0 := cycle4_macro2_parity_preserved 0 T
  have h1 := cycle4_macro2_parity_preserved 1 T
  rw [List.all_eq_true] at h0 h1
  have hy0 := h0 y hy
  have hz1 := h1 z hz
  simp at hy0 hz1
  omega

/-! ## Part II: Cheon-Hong-Kim (CHK) Multiplicative Interval Continuity in `Z` / `F_p^*` -/

/-- Lower endpoint of `b`-bit MSB bucket `u` of width `W`: `u * W`. -/
def bucketLo (u W : Nat) : Nat := u * W

/-- Upper endpoint of `b`-bit MSB bucket `u` of width `W >= 1`: `(u + 1) * W - 1`. -/
def bucketHi (u W : Nat) : Nat := (u + 1) * W - 1

/-- Theorem 10: Integer multiplication by `M >= 1` maps every `x in [bucketLo u W, bucketHi u W]`
    into `[bucketLo u W * M, bucketHi u W * M]` of exact width `(W - 1) * M`. -/
theorem chk_integer_product_containment (u W x M : Nat)
    (hlo : bucketLo u W ≤ x) (hhi : x ≤ bucketHi u W) :
    bucketLo u W * M ≤ x * M ∧ x * M ≤ bucketHi u W * M :=
  ⟨Nat.mul_le_mul_right M hlo, Nat.mul_le_mul_right M hhi⟩

theorem chk_integer_product_width (u W M : Nat) (hW : 1 ≤ W) :
    bucketHi u W * M - bucketLo u W * M = (W - 1) * M := by
  unfold bucketHi bucketLo
  have h1 : (u + 1) * W - 1 = u * W + (W - 1) := by
    rw [Nat.add_mul, Nat.one_mul]
    omega
  rw [h1, Nat.add_mul]
  omega

/-- Theorem 11 (Non-Wrapping `mod p` Monotonicity):
    If `a <= y <= b` and `a / p = b / p` (`p > 0`), then `y / p = a / p` and
    `a % p <= y % p <= b % p` (zero modular wraparound across `[a, b]`). -/
theorem mod_monotone_when_quot_eq (a y b p : Nat)
    (_hp : 0 < p) (hay : a ≤ y) (hyb : y ≤ b) (hq : a / p = b / p) :
    y / p = a / p ∧ a % p ≤ y % p ∧ y % p ≤ b % p := by
  have hqa : a / p ≤ y / p := Nat.div_le_div_right hay
  have hqb : y / p ≤ b / p := Nat.div_le_div_right hyb
  have hyq : y / p = a / p := by omega
  have hdiv_a := Nat.div_add_mod a p
  have hdiv_y := Nat.div_add_mod y p
  have hdiv_b := Nat.div_add_mod b p
  rw [hyq] at hdiv_y
  rw [← hq] at hdiv_b
  refine ⟨hyq, by omega, by omega⟩

/-- Theorem 12 (CHK Non-Wrapping `F_p^*` Soundness Certificate):
    Suppose bucket `[L, U]` (`L <= x <= U`) multiplied by `M` satisfies
    `(L * M) / p = (U * M) / p` (no `mod p` wraparound). Then for EVERY `x` in `[L, U]`:
    1. If `dpMin <= (L * M) % p`, then `dpMin <= (x * M) % p` (guaranteed non-DP intermediate!);
    2. If `((L * M) % p) / tagWidth = ((U * M) % p) / tagWidth`, then
       `((x * M) % p) / tagWidth = ((L * M) % p) / tagWidth` (100% unique next branch `j_2`!). -/
theorem chk_fp_star_unambiguous_skip_sound
    (L x U M p dpMin tagWidth : Nat)
    (hp : 0 < p)
    (hlx : L ≤ x) (hxu : x ≤ U)
    (h_nowrap : (L * M) / p = (U * M) / p)
    (h_nondp : dpMin ≤ (L * M) % p)
    (h_sametag : ((L * M) % p) / tagWidth = ((U * M) % p) / tagWidth) :
    dpMin ≤ (x * M) % p ∧ ((x * M) % p) / tagWidth = ((L * M) % p) / tagWidth := by
  have hlm : L * M ≤ x * M := Nat.mul_le_mul_right M hlx
  have hxm : x * M ≤ U * M := Nat.mul_le_mul_right M hxu
  obtain ⟨_, hrem_lo, hrem_hi⟩ := mod_monotone_when_quot_eq (L * M) (x * M) (U * M) p hp hlm hxm h_nowrap
  have h_dp_ok : dpMin ≤ (x * M) % p := Nat.le_trans h_nondp hrem_lo
  have h_tag_lo : ((L * M) % p) / tagWidth ≤ ((x * M) % p) / tagWidth :=
    Nat.div_le_div_right hrem_lo
  have h_tag_hi : ((x * M) % p) / tagWidth ≤ ((U * M) % p) / tagWidth :=
    Nat.div_le_div_right hrem_hi
  exact ⟨h_dp_ok, by omega⟩

/-- Theorem 13 (Exact 2-Step Associativity in `F_p^*`):
    When `j_2` is uniquely certified, `(((x * M1) % p) * M2) % p = (x * ((M1 * M2) % p)) % p`,
    so multiplying once by precomputed `(M1 * M2) % p` produces the bit-exact 2-step state! -/
theorem chk_fp_star_two_step_exact (x M1 M2 p : Nat) :
    (((x * M1) % p) * M2) % p = (x * ((M1 * M2) % p)) % p := by
  rw [Nat.mod_mul_mod, Nat.mul_assoc]
  rw [Nat.mul_mod x (M1 * M2) p, Nat.mul_mod x ((M1 * M2) % p) p, Nat.mod_mod]

/-- Theorem 14 (Small-Multiplier Single-Boundary Containment):
    Whenever a non-wrapping interval `[rLo, rHi]` has width `rHi - rLo < tagWidth` (`tagWidth > 0`),
    it intersects AT MOST two adjacent tag sectors (`rHi / tagWidth <= rLo / tagWidth + 1`). -/
theorem chk_small_mul_at_most_one_boundary
    (rLo rHi tagWidth : Nat) (htw : 0 < tagWidth)
    (hspan : rHi - rLo < tagWidth) (hle : rLo ≤ rHi) :
    rHi / tagWidth ≤ rLo / tagWidth + 1 := by
  have h3 : rHi < (rLo / tagWidth + 2) * tagWidth := by
    rw [Nat.add_mul]
    have hdiv := Nat.div_add_mod rLo tagWidth
    have hmod : rLo % tagWidth < tagWidth := Nat.mod_lt rLo htw
    rw [Nat.mul_comm (rLo / tagWidth) tagWidth]
    omega
  have h4 : rHi / tagWidth < rLo / tagWidth + 2 :=
    (Nat.div_lt_iff_lt_mul htw).mpr h3
  omega

/-! ## Part III: Elliptic-Curve Modular-Inverse Scrambling, `y`-Sign Splitting & Cost Model -/

/-- Theorem 15 (Unit-Step Modular-Inverse Half-Field Jump):
    For every odd modulus `p >= 5`, `1` and `2` are adjacent (`2 - 1 = 1`),
    `inv(1) = 1` satisfies `(1 * 1) % p = 1`, and `inv(2) = (p + 1) / 2` satisfies
    `(2 * ((p + 1) / 2)) % p = 1`, yet their modular distance is `(p - 1) / 2 >= 2`
    (jumping across HALF of `[0, p)` in a single `+1` step!). -/
theorem mod_inv_unit_step_half_field_jump (p : Nat) (hp : 5 ≤ p) (hodd : p % 2 = 1) :
    (1 * 1) % p = 1 ∧
      (2 * ((p + 1) / 2)) % p = 1 ∧
      (p + 1) / 2 - 1 = (p - 1) / 2 ∧
      2 * ((p + 1) / 2 - 1) = p - 1 := by
  have h2 : 2 * ((p + 1) / 2) = p + 1 := by omega
  have hmod : (p + 1) % p = 1 := by
    have : p + 1 = 1 + 1 * p := by omega
    rw [this, Nat.add_mul_mod_self_right]
    exact Nat.mod_eq_of_lt (by omega)
  refine ⟨Nat.mod_eq_of_lt (by omega), ?_, by omega, by omega⟩
  rw [h2, hmod]

/-- Theorem 16 (Adjacent Modular Inverses Never Coincide):
    For any `a` with `(a * invA) % p = 1` and `((a + 1) * invB) % p = 1` (`p >= 2`),
    `invA % p ≠ invB % p`. -/
theorem adjacent_mod_inverses_distinct (a invA invB p : Nat)
    (hp : 2 ≤ p)
    (ha : (a * invA) % p = 1)
    (hb : ((a + 1) * invB) % p = 1) :
    invA % p ≠ invB % p := by
  intro heq
  have hb_orig := hb
  have h1 : ((a + 1) * invB) % p = ((a * invB) + invB) % p := by
    rw [Nat.add_mul, Nat.one_mul]
  have h2 : (a * invB) % p = (a * invA) % p := by
    rw [Nat.mul_mod a invB p, ← heq, ← Nat.mul_mod a invA p]
  have h3 : ((a * invB) + invB) % p = (((a * invB) % p) + (invB % p)) % p :=
    Nat.add_mod (a * invB) invB p
  rw [h1, h3, h2, ha] at hb
  have hlt : invB % p < p := Nat.mod_lt invB (by omega)
  have hzero : invB % p = 0 := by
    by_cases hwrap : 1 + invB % p < p
    · rw [Nat.mod_eq_of_lt hwrap] at hb
      omega
    · have heqp : 1 + invB % p = p := by omega
      have : (1 + invB % p) % p = 0 := by rw [heqp, Nat.mod_self]
      omega
  have hmul0 : ((a + 1) * invB) % p = 0 := by
    rw [Nat.mul_mod, hzero, Nat.mul_zero, Nat.zero_mod]
  rw [hmul0] at hb_orig
  omega

/-- Auxiliary exact polynomial identity for `y`-sign chord splitting:
    `(yS + q)^2 + 4 * yP * yS + 2 * (q + yP) * yP = (yS + yP)^2 + (q + yP) * ((q + yP) + 2 * yS)`. -/
theorem chord_sign_split_poly_id (yS yP q : Nat) :
    (yS + q) * (yS + q) + 4 * yP * yS + 2 * (q + yP) * yP =
      (yS + yP) * (yS + yP) + ((q + yP) + 2 * yS) * (q + yP) := by
  have h4 : 4 * yP * yS = 2 * (yP * yS) + 2 * (yP * yS) := by
    have : 4 = 2 + 2 := rfl
    rw [this, Nat.add_mul, Nat.add_mul, Nat.mul_assoc]
  rw [h4]
  simp only [Nat.add_mul, Nat.mul_add]
  have hc1 : yS * q = q * yS := Nat.mul_comm yS q
  have hc2 : yS * yP = yP * yS := Nat.mul_comm yS yP
  have hc3 : 2 * yS * q = 2 * (q * yS) := by
    rw [Nat.mul_assoc, hc1]
  have hc4 : 2 * yS * yP = 2 * (yP * yS) := by
    rw [Nat.mul_assoc, hc2]
  have hc5 : 2 * q * yP = 2 * (q * yP) := Nat.mul_assoc 2 q yP
  have hc6 : 2 * yP * yP = 2 * (yP * yP) := Nat.mul_assoc 2 yP yP
  have hc7 : yP * q = q * yP := Nat.mul_comm yP q
  rw [hc1, hc2, hc3, hc4, hc5, hc6, hc7]
  omega

/-- Theorem 17 (Elliptic-Curve `2`-to-`1` `y`-Sign Chord-Numerator Splitting):
    Even at a SINGLE fixed `x_P` (zero interval width!), the opposite curve points
    `P_+ = (x_P, y_P)` and `P_- = (x_P, p - y_P)` (`y_P <= p`) added to `S = (x_S, y_S)`
    have squared chord-slope numerators `(y_S + (p - y_P))^2` and `(y_S + y_P)^2` (`mod p`)
    that CANNOT be congruent modulo `p` whenever `(4 * y_P * y_S) % p != 0` (`p > 0`).
    Hence no `x`-only MSB prefix of ANY bit-width `b` can uniquely determine `x(P + S)`! -/
theorem ec_y_sign_chord_numerator_split (yP yS p : Nat)
    (hp : 0 < p) (hyP : yP ≤ p)
    (h_nondiv : (4 * yP * yS) % p ≠ 0) :
    ((yS + (p - yP)) * (yS + (p - yP))) % p ≠ ((yS + yP) * (yS + yP)) % p := by
  intro heq
  have hp_decomp : p = (p - yP) + yP := by omega
  have hid :
      (yS + (p - yP)) * (yS + (p - yP)) + 4 * yP * yS + (2 * yP) * p =
        (yS + yP) * (yS + yP) + (p + 2 * yS) * p := by
    have hraw := chord_sign_split_poly_id yS yP (p - yP)
    rw [← hp_decomp] at hraw
    have hm1 : 2 * p * yP = (2 * yP) * p := by
      rw [Nat.mul_assoc, Nat.mul_comm p yP, ← Nat.mul_assoc]
    rw [hm1] at hraw
    exact hraw
  have hmodL :
      ((yS + (p - yP)) * (yS + (p - yP)) + 4 * yP * yS + (2 * yP) * p) % p =
        (((yS + (p - yP)) * (yS + (p - yP))) % p + (4 * yP * yS) % p) % p := by
    rw [Nat.add_mul_mod_self_right, Nat.add_mod]
  have hmodR :
      ((yS + yP) * (yS + yP) + (p + 2 * yS) * p) % p =
        ((yS + yP) * (yS + yP)) % p := by
    rw [Nat.add_mul_mod_self_right]
  have hboth :
      (((yS + (p - yP)) * (yS + (p - yP))) % p + (4 * yP * yS) % p) % p =
        ((yS + yP) * (yS + yP)) % p := by
    rw [← hmodL, hid, hmodR]
  rw [heq] at hboth
  have hA : ((yS + yP) * (yS + yP)) % p < p := Nat.mod_lt _ hp
  have hB : (4 * yP * yS) % p < p := Nat.mod_lt _ hp
  by_cases hsum : ((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p < p
  · rw [Nat.mod_eq_of_lt hsum] at hboth
    exact h_nondiv (by omega)
  · have hwrap :
        (((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p) % p =
          ((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p - p := by
      have hsub_lt : ((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p - p < p := by omega
      have hdecomp :
          ((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p =
            (((yS + yP) * (yS + yP)) % p + (4 * yP * yS) % p - p) + 1 * p := by omega
      conv => lhs; rw [hdecomp]
      rw [Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hsub_lt]
    rw [hwrap] at hboth
    omega

/-- Theorem 18 (Exact Batched Affine Multiplication Count vs Mixed Jacobian Steps):
    In a batch of `W >= 1` walks, `plain_batched_affine` uses `(5 * W - 3)` multiplications,
    `W` squarings, and `1` inversion (`3*(W-1)` muls + `1` inv for Montgomery batch inversion,
    plus `2*W` muls and `W` sqrs for `(x3, y3)`), whereas inversion-free mixed Jacobian-affine
    addition `(X:Y:Z) + (x_S, y_S)` uses `8 * W` multiplications and `3 * W` squarings.
    Counting `1` squaring as `1` mul-equivalent and `1` inversion as `invEq` mul-equivalents,
    `plain_batched_affine` is STRICTLY cheaper than mixed Jacobian-affine whenever `invEq < 5 * W + 3`! -/
def plainBatchedMulEq (W invEq : Nat) : Nat :=
  (5 * W - 3) + W + invEq

def mixedJacobianMulEq (W : Nat) : Nat :=
  8 * W + 3 * W

theorem plain_batched_beats_mixed_jacobian (W invEq : Nat)
    (hW : 1 ≤ W) (hInv : invEq < 5 * W + 3) :
    plainBatchedMulEq W invEq < mixedJacobianMulEq W := by
  unfold plainBatchedMulEq mixedJacobianMulEq
  omega

/-- Corollary 19: For 256-bit `secp256k1` Fermat inversion (`invEq <= 255` mul-eq),
    `plain_batched_affine` strictly beats inversion-free mixed Jacobian steps across
    `W in {128, 512, 1024}` unconditionally! -/
theorem plain_batched_beats_jacobian_w128_512_1024 (invEq : Nat) (hInv : invEq ≤ 255) :
    plainBatchedMulEq 128 invEq < mixedJacobianMulEq 128 ∧
      plainBatchedMulEq 512 invEq < mixedJacobianMulEq 512 ∧
      plainBatchedMulEq 1024 invEq < mixedJacobianMulEq 1024 := by
  refine ⟨?_, ?_, ?_⟩
  · exact plain_batched_beats_mixed_jacobian 128 invEq (by omega) (by omega)
  · exact plain_batched_beats_mixed_jacobian 512 invEq (by omega) (by omega)
  · exact plain_batched_beats_mixed_jacobian 1024 invEq (by omega) (by omega)

/-- Theorem 20 (Zero-Skip CHK Cost Lower Bound):
    When `chk_msb_tag_trace` achieves `hits = 0` unambiguous skips across `W` walkers,
    its useful steps equal `W` (`ec_adds = W`), and with any positive lookup overhead
    `cLookup > 0`, its total batch cost strictly exceeds `plain_batched_affine` for all `W >= 1`. -/
theorem zero_skip_chk_cost_strictly_higher
    (baseBatchCost cLookup W : Nat) (hW : 1 ≤ W) (hL : 0 < cLookup) :
    baseBatchCost < baseBatchCost + W * cLookup := by
  have hpos : 0 < W * cLookup := Nat.mul_pos (by omega) hL
  omega

/-- Theorem 21 (Cold Precomputed `r^l` Table Amortization Obstruction):
    Adding `tableAdds >= 1` cold table construction additions (`256` for `macro_r2`, `4352`
    for `macro_r3`) to `walkMacro` walk EC additions yields strictly higher total EC additions
    than `walkPlain` whenever `walkPlain <= walkMacro + tableAdds - 1`. -/
theorem cold_macro_table_ec_adds_exceed_plain
    (walkPlain walkMacro tableAdds : Nat)
    (h_teske : walkPlain ≤ walkMacro + tableAdds - 1) (ht : 1 ≤ tableAdds) :
    walkPlain < walkMacro + tableAdds := by
  omega

/-- Theorem 22 (Batch-Width Amortization Monotonicity across Frozen Sweep `8 < 32 < 128 < 512 < 1024`):
    For `W1 < W2` (`1 <= W1`) and `invEq > 3`, per-step cost `plainBatchedMulEq W invEq / W`
    is strictly decreasing in `W` (`cost(W2) * W1 < cost(W1) * W2`). -/
theorem plain_batched_per_step_decreasing_in_W
    (W1 W2 invEq : Nat) (hW1 : 1 ≤ W1) (hW : W1 < W2) (hInv : 3 < invEq) :
    plainBatchedMulEq W2 invEq * W1 < plainBatchedMulEq W1 invEq * W2 := by
  unfold plainBatchedMulEq
  have hw1 : 5 * W1 - 3 + W1 + invEq = 6 * W1 + (invEq - 3) := by omega
  have hw2 : 5 * W2 - 3 + W2 + invEq = 6 * W2 + (invEq - 3) := by omega
  rw [hw1, hw2]
  simp only [Nat.add_mul]
  have h6 : 6 * W2 * W1 = 6 * W1 * W2 := by
    rw [Nat.mul_assoc 6 W2 W1, Nat.mul_comm W2 W1, ← Nat.mul_assoc 6 W1 W2]
  rw [h6]
  have hlt : (invEq - 3) * W1 < (invEq - 3) * W2 :=
    Nat.mul_lt_mul_of_pos_left hW (by omega)
  omega

theorem frozen_w_sweep_strictly_decreasing (invEq : Nat) (hInv : 3 < invEq) :
    plainBatchedMulEq 32 invEq * 8 < plainBatchedMulEq 8 invEq * 32 ∧
      plainBatchedMulEq 128 invEq * 32 < plainBatchedMulEq 32 invEq * 128 ∧
      plainBatchedMulEq 512 invEq * 128 < plainBatchedMulEq 128 invEq * 512 ∧
      plainBatchedMulEq 1024 invEq * 512 < plainBatchedMulEq 512 invEq * 1024 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · exact plain_batched_per_step_decreasing_in_W 8 32 invEq (by omega) (by omega) hInv
  · exact plain_batched_per_step_decreasing_in_W 32 128 invEq (by omega) (by omega) hInv
  · exact plain_batched_per_step_decreasing_in_W 128 512 invEq (by omega) (by omega) hInv
  · exact plain_batched_per_step_decreasing_in_W 512 1024 invEq (by omega) (by omega) hInv

#print axioms macro_visited_length_eq_T
#print axioms base_visited_strictly_exceeds_macro
#print axioms pairs2x_stride2_quadruple_gap
#print axioms pairs2x_stride3_ninefold_gap
#print axioms pairs2x_macro_strictly_below_k_sq
#print axioms odd_phase_crossing_missed_forever
#print axioms chk_fp_star_unambiguous_skip_sound
#print axioms chk_fp_star_two_step_exact
#print axioms chk_small_mul_at_most_one_boundary
#print axioms mod_inv_unit_step_half_field_jump
#print axioms adjacent_mod_inverses_distinct
#print axioms ec_y_sign_chord_numerator_split
#print axioms plain_batched_beats_mixed_jacobian
#print axioms zero_skip_chk_cost_strictly_higher
#print axioms plain_batched_per_step_decreasing_in_W
#print axioms frozen_w_sweep_strictly_decreasing

end ChkTagtraceW1024
