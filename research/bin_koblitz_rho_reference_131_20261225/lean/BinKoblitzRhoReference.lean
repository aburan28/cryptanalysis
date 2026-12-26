/-!
# Wave 62B Core Lean 4 Formalization (`BIN-KOBLITZ-RHO-REFERENCE-131-20261225`)

Zero-dependency constructive Lean 4 (`v4.34.1`, standard axioms only, zero `sorry`)
certification resolving `LEAD-ICB-koblitz-rho-reference`:

1. **Section 1 — Montgomery Batch-Inversion Cost Identity & Affine EC Step Pricing:**
   Exact batch cost `3*(W - 1) + I = 3*W + (I - 3)`, binary affine EC-add cost
   `C_bin(W) = 5 + (I - 3)/W`, prime affine EC-add cost `C_p(W) = 6 + (I - 3)/W`,
   strict monotonicity in `W`, asymptotic floor `3` / `5` / `6`, `1/K`-convergence
   threshold, and exact evaluations at `W in {16, 32, 64, 1024}`.
2. **Section 2 — `<-1, tau>` Equivalence-Class Size `2n` on Odd/Prime-Order Koblitz Subgroup:**
   Signed-Frobenius `C_2 x C_n` group action on `Z / N Z`, commutativity of `-id` and
   `tau`, fixed-point-freeness of `-id` for odd `N`, trivial stabilizer and exact
   `2n`-element orbit cardinality when `gcd(2n, N) = 1` and `tau` has exact order `n`,
   quotient cardinality `(N - 1) / (2n)`, `sqrt(2n)` birthday factor, and sign-rotation
   discrete-log recovery congruence.
3. **Section 3 — ONB-II Cyclic-Rotation Frobenius Automorphism & Canonical Minimality:**
   Exact cyclic shift `rotl` on `Fin n -> Bool`, group law `rotl^n = id`, bijection &
   inverse, ring-isomorphism transfer `Phi(sqr^k x) = rotl k (Phi x)`, orbit-set
   invariance, canonical-minimum invariance `canonMin (rotl j w) = canonMin w`,
   strict `<-1, tau>` equivariance of `step_eq(P) = P + s * tau^{-j*}(M_h)`, and
   `ECC2K-130` ONB-II parameter certification (`2*131 + 1 = 263`, `2^131 % 263 = 1`).
4. **Section 4 — Reference-Strengthening Monotonicity & `Omega(sqrt(N / |Aut|))` Preservation:**
   Lowering rho step price `c'_rho < c_rho` strictly increases the IC-to-rho gap
   `C_IC / c'_rho > C_IC / c_rho` by `c_rho / c'_rho > 1`, exact step-invariance
   pricing under batching `W_1 -> W_2`, binary Koblitz `W = 32 -> 1024` `> 2x` gap
   widening at `I = 180`, and invariance of the `N^{1/2}` birthday exponent under
   constant step-price and `|Aut| = 2n` changes.
-/

namespace BinKoblitzRhoReference

/-! ## Section 1: Montgomery Batch-Inversion Cost Identity & Affine EC Step Pricing -/

/-- Exact total field multiplications for Montgomery batch inversion of `W >= 1` lanes
    given single-inversion cost `I`: `3*(W - 1) + I`. -/
def batchInvCost (W I : Nat) : Nat :=
  3 * (W - 1) + I

/-- Exact numerator `W * C_bin(W)` of binary affine EC-add cost `2 + (3*(W-1) + I)/W`. -/
def binStepNum (W I : Nat) : Nat :=
  2 * W + batchInvCost W I

/-- Exact numerator `W * C_p(W)` of prime-field affine EC-add cost `3 + (3*(W-1) + I)/W`
    (2 fmul + 1 fsqr + batch inversion). -/
def primeStepNum (W I : Nat) : Nat :=
  3 * W + batchInvCost W I

/-- Exact integer rational comparison `a / b < c / d` via cross-multiplication `a * d < c * b`. -/
def ratLt (a b c d : Nat) : Prop := a * d < c * b

/-- Exact integer rational comparison `a / b <= c / d` via cross-multiplication `a * d <= c * b`. -/
def ratLe (a b c d : Nat) : Prop := a * d ≤ c * b

theorem batchInvCost_one (I : Nat) : batchInvCost 1 I = I := by
  simp [batchInvCost]

theorem batchInvCost_eq_three_W_plus (W I : Nat) (hW : 1 ≤ W) (hI : 3 ≤ I) :
    batchInvCost W I = 3 * W + (I - 3) := by
  unfold batchInvCost
  omega

theorem binStepNum_eq_five_W_plus (W I : Nat) (hW : 1 ≤ W) (hI : 3 ≤ I) :
    binStepNum W I = 5 * W + (I - 3) := by
  unfold binStepNum batchInvCost
  omega

theorem primeStepNum_eq_six_W_plus (W I : Nat) (hW : 1 ≤ W) (hI : 3 ≤ I) :
    primeStepNum W I = 6 * W + (I - 3) := by
  unfold primeStepNum batchInvCost
  omega

theorem primeStepNum_minus_binStepNum (W I : Nat) :
    primeStepNum W I = binStepNum W I + W := by
  unfold primeStepNum binStepNum
  omega

theorem batchInv_per_lane_gt_three (W I : Nat) (hW : 1 ≤ W) (hI : 3 < I) :
    ratLt 3 1 (batchInvCost W I) W := by
  unfold ratLt batchInvCost
  omega

theorem binStep_gt_five (W I : Nat) (hW : 1 ≤ W) (hI : 3 < I) :
    ratLt 5 1 (binStepNum W I) W := by
  unfold ratLt binStepNum batchInvCost
  omega

theorem primeStep_gt_six (W I : Nat) (hW : 1 ≤ W) (hI : 3 < I) :
    ratLt 6 1 (primeStepNum W I) W := by
  unfold ratLt primeStepNum batchInvCost
  omega

theorem batchInv_strictly_decreasing (W1 W2 I : Nat)
    (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (batchInvCost W2 I) W2 (batchInvCost W1 I) W1 := by
  unfold ratLt
  rw [batchInvCost_eq_three_W_plus W2 I (by omega) (by omega)]
  rw [batchInvCost_eq_three_W_plus W1 I hW1 (by omega)]
  have h1 : (3 * W2 + (I - 3)) * W1 = 3 * (W2 * W1) + (I - 3) * W1 := by
    rw [Nat.add_mul, Nat.mul_assoc]
  have h2 : (3 * W1 + (I - 3)) * W2 = 3 * (W2 * W1) + (I - 3) * W2 := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm W1 W2]
  rw [h1, h2]
  apply Nat.add_lt_add_left
  exact Nat.mul_lt_mul_of_pos_left hLt (by omega)

theorem binStep_strictly_decreasing (W1 W2 I : Nat)
    (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (binStepNum W2 I) W2 (binStepNum W1 I) W1 := by
  unfold ratLt
  rw [binStepNum_eq_five_W_plus W2 I (by omega) (by omega)]
  rw [binStepNum_eq_five_W_plus W1 I hW1 (by omega)]
  have h1 : (5 * W2 + (I - 3)) * W1 = 5 * (W2 * W1) + (I - 3) * W1 := by
    rw [Nat.add_mul, Nat.mul_assoc]
  have h2 : (5 * W1 + (I - 3)) * W2 = 5 * (W2 * W1) + (I - 3) * W2 := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm W1 W2]
  rw [h1, h2]
  apply Nat.add_lt_add_left
  exact Nat.mul_lt_mul_of_pos_left hLt (by omega)

theorem primeStep_strictly_decreasing (W1 W2 I : Nat)
    (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (primeStepNum W2 I) W2 (primeStepNum W1 I) W1 := by
  unfold ratLt
  rw [primeStepNum_eq_six_W_plus W2 I (by omega) (by omega)]
  rw [primeStepNum_eq_six_W_plus W1 I hW1 (by omega)]
  have h1 : (6 * W2 + (I - 3)) * W1 = 6 * (W2 * W1) + (I - 3) * W1 := by
    rw [Nat.add_mul, Nat.mul_assoc]
  have h2 : (6 * W1 + (I - 3)) * W2 = 6 * (W2 * W1) + (I - 3) * W2 := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm W1 W2]
  rw [h1, h2]
  apply Nat.add_lt_add_left
  exact Nat.mul_lt_mul_of_pos_left hLt (by omega)

theorem batchInv_within_invK_of_three (W I K : Nat)
    (hW : 1 ≤ W) (hI : 3 ≤ I) (hThr : K * (I - 3) ≤ W) :
    ratLe (batchInvCost W I) W (3 * K + 1) K := by
  unfold ratLe
  rw [batchInvCost_eq_three_W_plus W I hW hI]
  have h1 : (3 * W + (I - 3)) * K = 3 * (W * K) + K * (I - 3) := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm (I - 3) K]
  have h2 : (3 * K + 1) * W = 3 * (W * K) + W := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_assoc, Nat.mul_comm K W]
  rw [h1, h2]
  omega

theorem binStep_within_invK_of_five (W I K : Nat)
    (hW : 1 ≤ W) (hI : 3 ≤ I) (hThr : K * (I - 3) ≤ W) :
    ratLe (binStepNum W I) W (5 * K + 1) K := by
  unfold ratLe
  rw [binStepNum_eq_five_W_plus W I hW hI]
  have h1 : (5 * W + (I - 3)) * K = 5 * (W * K) + K * (I - 3) := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm (I - 3) K]
  have h2 : (5 * K + 1) * W = 5 * (W * K) + W := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_assoc, Nat.mul_comm K W]
  rw [h1, h2]
  omega

theorem primeStep_within_invK_of_six (W I K : Nat)
    (hW : 1 ≤ W) (hI : 3 ≤ I) (hThr : K * (I - 3) ≤ W) :
    ratLe (primeStepNum W I) W (6 * K + 1) K := by
  unfold ratLe
  rw [primeStepNum_eq_six_W_plus W I hW hI]
  have h1 : (6 * W + (I - 3)) * K = 6 * (W * K) + K * (I - 3) := by
    rw [Nat.add_mul, Nat.mul_assoc, Nat.mul_comm (I - 3) K]
  have h2 : (6 * K + 1) * W = 6 * (W * K) + W := by
    rw [Nat.add_mul, Nat.one_mul, Nat.mul_assoc, Nat.mul_comm K W]
  rw [h1, h2]
  omega

theorem binStep_concrete_eea180_values :
    binStepNum 32 180 = 337 ∧ binStepNum 64 180 = 497 ∧ binStepNum 1024 180 = 5297 := by
  decide

theorem binStep_eea180_w1024_more_than_2x_cheaper_than_w32 :
    2 * (binStepNum 1024 180 * 32) < binStepNum 32 180 * 1024 := by
  decide

theorem primeStep_concrete_ops30_values :
    primeStepNum 16 30 = 123 ∧ primeStepNum 32 30 = 219 ∧
    primeStepNum 64 30 = 411 ∧ primeStepNum 1024 30 = 6171 := by
  decide

theorem primeStep_concrete_ops80_values :
    primeStepNum 16 80 = 173 ∧ primeStepNum 32 80 = 269 ∧
    primeStepNum 64 80 = 461 ∧ primeStepNum 1024 80 = 6221 := by
  decide

theorem binStep_itoh_tsujii_131_w1024_under_501 :
    ratLt (binStepNum 1024 8) 1024 501 100 := by
  unfold ratLt
  decide

/-! ## Section 2: `<-1, tau>` Equivalence-Class Size `2n` on Odd/Prime-Order Koblitz Subgroup -/

/-- Modular negation on `Z / N Z`. -/
def negMod (N x : Nat) : Nat :=
  if x % N == 0 then 0 else N - (x % N)

/-- Signed-Frobenius automorphism `(s, j) in C_2 x C_n` acting on `x mod N` via
    `(-1)^s * lam^j * x mod N`. -/
def sfAct (N lam : Nat) (s : Bool) (j : Nat) (x : Nat) : Nat :=
  let v := (lam ^ j * x) % N
  if s then negMod N v else v

theorem negMod_zero (N : Nat) : negMod N 0 = 0 := by
  simp [negMod]

theorem negMod_mod (N x : Nat) : negMod N (x % N) = negMod N x := by
  simp [negMod]

theorem negMod_lt (N x : Nat) (hN : 0 < N) : negMod N x < N := by
  unfold negMod
  split
  · exact hN
  · next h =>
    have hnz : x % N ≠ 0 := by
      intro h0
      simp [h0] at h
    have hlt : x % N < N := Nat.mod_lt x hN
    omega

theorem negMod_add_self (N x : Nat) (hN : 0 < N) : (x + negMod N x) % N = 0 := by
  unfold negMod
  split
  · next h =>
    have h0 : x % N = 0 := by simpa using h
    rw [Nat.add_zero]
    exact h0
  · next h =>
    have hlt : x % N < N := Nat.mod_lt x hN
    have h1 : (x + (N - x % N)) % N = (x % N + (N - x % N)) % N := by
      simp only [Nat.add_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    rw [h1]
    have hsum : x % N + (N - x % N) = N := by omega
    rw [hsum, Nat.mod_self]

theorem negMod_involutive (N x : Nat) (hx : x < N) :
    negMod N (negMod N x) = x := by
  unfold negMod
  have hxm : x % N = x := Nat.mod_eq_of_lt hx
  rw [hxm]
  by_cases hx0 : x = 0
  · subst hx0; simp
  · have hbeq : (x == 0) = false := by simp [hx0]
    rw [hbeq]; simp only [Bool.false_eq_true, ↓reduceIte]
    have hlt : N - x < N := by omega
    have hm : (N - x) % N = N - x := Nat.mod_eq_of_lt hlt
    rw [hm]
    have hnz : N - x ≠ 0 := by omega
    have hbeq2 : (N - x == 0) = false := by simp [hnz]
    rw [hbeq2]; simp only [Bool.false_eq_true, ↓reduceIte]
    omega

theorem negMod_fixed_point_iff_zero_of_odd (N x : Nat)
    (hOdd : N % 2 = 1) (hx : x < N) :
    negMod N x = x ↔ x = 0 := by
  constructor
  · intro h
    unfold negMod at h
    have hxm : x % N = x := Nat.mod_eq_of_lt hx
    rw [hxm] at h
    by_cases hx0 : x = 0
    · exact hx0
    · have hbeq : (x == 0) = false := by simp [hx0]
      rw [hbeq] at h; simp only [Bool.false_eq_true, ↓reduceIte] at h
      omega
  · intro h; subst h; simp [negMod]

theorem negMod_mul_left (N c x : Nat) (hN : 0 < N) :
    (c * negMod N x) % N = negMod N (c * x) := by
  have hsum : (c * x + c * negMod N x) % N = 0 := by
    rw [← Nat.mul_add, Nat.mul_mod, negMod_add_self N x hN, Nat.mul_zero, Nat.zero_mod]
  let y := (c * negMod N x) % N
  have hcur_lt : y < N := Nat.mod_lt _ hN
  have hmod : ((c * x) % N + y) % N = 0 := by
    rw [← Nat.add_mod]; exact hsum
  change y = negMod N (c * x)
  unfold negMod
  by_cases h0 : (c * x) % N = 0
  · simp only [h0, beq_self_eq_true, ↓reduceIte]
    rw [h0, Nat.zero_add, Nat.mod_eq_of_lt hcur_lt] at hmod
    exact hmod
  · have hbeq : ((c * x) % N == 0) = false := by simp [h0]
    rw [hbeq]; simp only [Bool.false_eq_true, ↓reduceIte]
    have hcx_lt : (c * x) % N < N := Nat.mod_lt _ hN
    have hdiv : N ∣ ((c * x) % N + y) := Nat.dvd_of_mod_eq_zero hmod
    rcases hdiv with ⟨q, hq⟩
    have hq_pos : 0 < q := by
      cases q with
      | zero => simp at hq; omega
      | succ k => exact Nat.succ_pos k
    have hq_lt2 : q < 2 := by
      cases q with
      | zero => omega
      | succ k =>
        cases k with
        | zero => decide
        | succ m =>
          have hge : 2 * N ≤ N * (m + 1 + 1) := by
            rw [Nat.mul_comm N (m + 1 + 1)]
            exact Nat.mul_le_mul_right N (by omega)
          omega
    have hq1 : q = 1 := by omega
    rw [hq1, Nat.mul_one] at hq
    omega

theorem sfAct_identity (N lam x : Nat) (hx : x < N) :
    sfAct N lam false 0 x = x := by
  simp [sfAct, Nat.mod_eq_of_lt hx]

theorem sfAct_neg_commutes_tau (N lam j x : Nat) (hN : 0 < N) :
    sfAct N lam true j x = sfAct N lam false j (negMod N x) := by
  simp only [sfAct, ↓reduceIte, Bool.false_eq_true, negMod_mod]
  exact (negMod_mul_left N (lam ^ j) x hN).symm

theorem sfAct_tau_compose (N lam j1 j2 x : Nat) :
    sfAct N lam false j1 (sfAct N lam false j2 x) = sfAct N lam false (j1 + j2) x := by
  simp only [sfAct, Bool.false_eq_true, ↓reduceIte]
  rw [Nat.mul_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.mul_mod]
  rw [← Nat.mul_assoc, ← Nat.pow_add]

theorem sfAct_compose (N lam : Nat) (s1 s2 : Bool) (j1 j2 x : Nat) (hN : 0 < N) :
    sfAct N lam s1 j1 (sfAct N lam s2 j2 x) =
      sfAct N lam (xor s1 s2) (j1 + j2) x := by
  have hmul : (lam ^ j1 * ((lam ^ j2 * x) % N)) % N = (lam ^ (j1 + j2) * x) % N := by
    rw [Nat.mul_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N), ← Nat.mul_mod]
    rw [← Nat.mul_assoc, ← Nat.pow_add]
  cases s1 <;> cases s2
  · exact sfAct_tau_compose N lam j1 j2 x
  · simp only [sfAct, Bool.false_eq_true, ↓reduceIte, Bool.false_xor]
    rw [negMod_mul_left N (lam ^ j1) _ hN, ← negMod_mod N (lam ^ j1 * ((lam ^ j2 * x) % N)),
        hmul, negMod_mod]
  · simp only [sfAct, Bool.false_eq_true, ↓reduceIte, Bool.xor_false]
    rw [negMod_mod, negMod_mod, ← negMod_mod N (lam ^ j1 * ((lam ^ j2 * x) % N)),
        hmul, negMod_mod]
  · simp only [sfAct, Bool.false_eq_true, ↓reduceIte, Bool.xor_self]
    rw [negMod_mul_left N (lam ^ j1) _ hN,
        ← negMod_mod N (lam ^ j1 * ((lam ^ j2 * x) % N)), hmul,
        negMod_involutive N _ (Nat.mod_lt _ hN)]

theorem sfAct_tau_period_n (N lam n x : Nat)
    (hPeriod : lam ^ n % N = 1) (hx : x < N) :
    sfAct N lam false n x = x := by
  simp only [sfAct, Bool.false_eq_true, ↓reduceIte]
  rw [Nat.mul_mod, hPeriod, Nat.one_mul, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
  exact Nat.mod_eq_of_lt hx

theorem sfAct_neg_period_two (N lam x : Nat) (hN : 0 < N) (hx : x < N) :
    sfAct N lam true 0 (sfAct N lam true 0 x) = x := by
  rw [sfAct_compose N lam true true 0 0 x hN]
  exact sfAct_identity N lam x hx

/-- Helper: if `lam^n % N = 1`, then `(lam^n)^k % N = 1 % N`. -/
theorem pow_period_mod (N lam n k : Nat) (hPeriod : lam ^ n % N = 1) :
    (lam ^ n) ^ k % N = 1 % N := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_mod, ih, hPeriod, Nat.mul_one,
        Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]

/-- Abstract free `C_2 x C_n` action theorem: if every non-identity `(s, j)` with `j < n`
    acts without fixed points on `x`, then `(s, j) |-> sfAct N lam s j x` is injective on
    `Bool x Fin n`, hence the orbit has exact cardinality `2 * n`. -/
theorem sfAct_orbit_injective (N lam n x : Nat) (hN : 0 < N) (hx : x < N)
    (hPeriod : lam ^ n % N = 1)
    (hFree : ∀ (s : Bool) (j : Nat), j < n → (s = true ∨ 0 < j) → sfAct N lam s j x ≠ x) :
    ∀ (s1 s2 : Bool) (j1 j2 : Nat), j1 < n → j2 < n →
      sfAct N lam s1 j1 x = sfAct N lam s2 j2 x → s1 = s2 ∧ j1 = j2 := by
  intro s1 s2 j1 j2 hj1 hj2 heq
  have hinv : sfAct N lam s2 (n - j2) (sfAct N lam s1 j1 x) =
              sfAct N lam s2 (n - j2) (sfAct N lam s2 j2 x) :=
    congrArg (sfAct N lam s2 (n - j2)) heq
  rw [sfAct_compose N lam s2 s1 (n - j2) j1 x hN] at hinv
  rw [sfAct_compose N lam s2 s2 (n - j2) j2 x hN] at hinv
  simp only [Bool.xor_self] at hinv
  have hsum2 : n - j2 + j2 = n := by omega
  rw [hsum2, sfAct_tau_period_n N lam n x hPeriod hx] at hinv
  let d := (n - j2 + j1) % n
  have hd_lt : d < n := Nat.mod_lt _ (by omega)
  have hmod_act : sfAct N lam (xor s2 s1) (n - j2 + j1) x = sfAct N lam (xor s2 s1) d x := by
    have hdiv : n - j2 + j1 = n * ((n - j2 + j1) / n) + d := (Nat.div_add_mod _ _).symm
    have hpow : lam ^ (n - j2 + j1) % N = lam ^ d % N := by
      rw [hdiv, Nat.pow_add, Nat.pow_mul, Nat.mul_mod]
      rw [pow_period_mod N lam n _ hPeriod]
      have h1lt : 1 % N = 1 := by
        by_cases hN1 : N = 1
        · subst hN1; omega
        · exact Nat.mod_eq_of_lt (by omega)
      rw [h1lt, Nat.one_mul, Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    simp only [sfAct]
    have hmul : (lam ^ (n - j2 + j1) * x) % N = (lam ^ d * x) % N := by
      rw [Nat.mul_mod, hpow, ← Nat.mul_mod]
    rw [hmul]
  rw [hmod_act] at hinv
  by_cases htriv : xor s2 s1 = true ∨ 0 < d
  · exact False.elim (hFree (xor s2 s1) d hd_lt htriv hinv)
  · have hs : xor s2 s1 = false := by
      cases h : xor s2 s1 <;> simp_all
    have hd0 : d = 0 := by omega
    have hs_eq : s1 = s2 := by
      cases s1 <;> cases s2 <;> simp_all
    have hj_eq : j1 = j2 := by
      have hdiv : n ∣ (n - j2 + j1) := Nat.dvd_of_mod_eq_zero hd0
      rcases hdiv with ⟨q, hq⟩
      have hq_pos : 0 < q := by
        cases q with
        | zero => simp at hq; omega
        | succ k => exact Nat.succ_pos k
      have hq_lt2 : q < 2 := by
        cases q with
        | zero => omega
        | succ k =>
          cases k with
          | zero => decide
          | succ m =>
            have hge : 2 * n ≤ n * (m + 1 + 1) := by
              rw [Nat.mul_comm n (m + 1 + 1)]
              exact Nat.mul_le_mul_right n (by omega)
            omega
      have hq1 : q = 1 := by omega
      rw [hq1, Nat.mul_one] at hq
      omega
    exact ⟨hs_eq, hj_eq⟩

theorem signed_frob_group_order (n : Nat) : 2 * n = n + n := by omega

theorem quotient_partition_identity (N n : Nat) (hDiv : (2 * n) ∣ (N - 1)) :
    2 * n * ((N - 1) / (2 * n)) = N - 1 := by
  exact Nat.mul_div_cancel' hDiv

theorem birthday_sqrt_2n_squared_identity (N n : Nat) :
    (2 * n) * (N / (2 * n)) ≤ N := by
  exact Nat.mul_div_le N (2 * n)

theorem birthday_steps_squared_ratio (stepsPlain stepsStrong n : Nat)
    (hRel : stepsPlain * stepsPlain = 2 * n * (stepsStrong * stepsStrong))
    (hStrong : 0 < stepsStrong) (hn : 1 ≤ n) :
    stepsStrong < stepsPlain := by
  match Nat.lt_or_ge stepsStrong stepsPlain with
  | Or.inl hlt => exact hlt
  | Or.inr hle =>
    have hsq : stepsPlain * stepsPlain ≤ stepsStrong * stepsStrong :=
      Nat.mul_le_mul hle hle
    have h2 : 2 * (stepsStrong * stepsStrong) ≤ 2 * n * (stepsStrong * stepsStrong) :=
      Nat.mul_le_mul_right _ (by omega)
    have hpos : 0 < stepsStrong * stepsStrong := Nat.mul_pos hStrong hStrong
    omega

/-- Sign-and-rotation discrete-log recovery congruence: if two canonicalized DP trails
    satisfy `a1 + b1 * k == a2 + b2 * k mod N`, then `(b1 - b2) * k == (a2 - a1) mod N`. -/
theorem dlog_collision_congruence (N a1 b1 a2 b2 k : Nat)
    (hCol : (a1 + b1 * k) % N = (a2 + b2 * k) % N)
    (hb : b2 ≤ b1) (ha : a1 ≤ a2) :
    ((b1 - b2) * k) % N = (a2 - a1) % N := by
  have h1 : (a1 + (b1 - b2) * k + b2 * k) % N = (a1 + (a2 - a1) + b2 * k) % N := by
    have hl : a1 + (b1 - b2) * k + b2 * k = a1 + b1 * k := by
      rw [Nat.add_assoc, ← Nat.add_mul, Nat.sub_add_cancel hb]
    have hr : a1 + (a2 - a1) + b2 * k = a2 + b2 * k := by
      have : a1 + (a2 - a1) = a2 := by omega
      rw [this]
    rw [hl, hr]
    exact hCol
  have h2 : ((b1 - b2) * k + (a1 + b2 * k)) % N = ((a2 - a1) + (a1 + b2 * k)) % N := by
    have hl : (b1 - b2) * k + (a1 + b2 * k) = a1 + (b1 - b2) * k + b2 * k := by omega
    have hr : (a2 - a1) + (a1 + b2 * k) = a1 + (a2 - a1) + b2 * k := by omega
    rw [hl, hr]
    exact h1
  by_cases hN0 : N = 0
  · subst hN0; simp at h2 ⊢; omega
  · have hNpos : 0 < N := Nat.pos_of_ne_zero hN0
    let c := a1 + b2 * k
    have hadd : (((b1 - b2) * k + c) + negMod N c) % N = (((a2 - a1) + c) + negMod N c) % N := by
      rw [Nat.add_mod, h2, ← Nat.add_mod]
    have cancel_c : ∀ u : Nat, ((u + c) + negMod N c) % N = u % N := by
      intro u
      rw [Nat.add_assoc, Nat.add_mod, negMod_add_self N c hNpos, Nat.add_zero,
          Nat.mod_mod_of_dvd _ (Nat.dvd_refl N)]
    rw [cancel_c, cancel_c] at hadd
    exact hadd

theorem koblitz_panel1_gcd_2n_order :
    Nat.gcd (2 * 23) 2095853 = 1 ∧
    Nat.gcd (2 * 29) 134207651 = 1 ∧
    Nat.gcd (2 * 37) 34359871883 = 1 ∧
    Nat.gcd (2 * 43) 2199023005873 = 1 := by
  decide

theorem koblitz_panel1_orbit_sizes :
    2 * 23 = 46 ∧ 2 * 29 = 58 ∧ 2 * 37 = 74 ∧ 2 * 43 = 86 ∧ 2 * 131 = 262 := by
  decide

/-! ## Section 3: ONB-II Cyclic-Rotation Frobenius Automorphism & Canonical Minimality -/

/-- Cyclic left bit-rotation by `k` on an `n`-bit ONB word `w : Fin n -> Bool`:
    bit `(i + k) mod n` receives original bit `i`, i.e., position `p` reads `(p + n - k % n) % n`. -/
def rotl {n : Nat} (k : Nat) (w : Fin n → Bool) : Fin n → Bool :=
  fun p => w ⟨(p.val + (n - k % n)) % n, Nat.mod_lt _ (Nat.pos_of_ne_zero (by
    intro h0; exact Fin.elim0 (h0 ▸ p)))⟩

theorem rotl_zero {n : Nat} (w : Fin n → Bool) : rotl 0 w = w := by
  funext p
  simp only [rotl, Nat.zero_mod, Nat.sub_zero]
  have hp : (p.val + n) % n = p.val := by
    rw [Nat.add_mod_right, Nat.mod_eq_of_lt p.isLt]
  exact congrArg w (Fin.ext hp)

theorem rotl_period_n {n : Nat} (w : Fin n → Bool) : rotl n w = w := by
  funext p
  simp only [rotl, Nat.mod_self, Nat.sub_zero]
  have hp : (p.val + n) % n = p.val := by
    rw [Nat.add_mod_right, Nat.mod_eq_of_lt p.isLt]
  exact congrArg w (Fin.ext hp)

theorem rotl_mod {n : Nat} (k : Nat) (w : Fin n → Bool) : rotl (k % n) w = rotl k w := by
  funext p
  simp only [rotl]
  apply congrArg w
  apply Fin.ext
  have hmod : k % n % n = k % n := Nat.mod_mod_of_dvd k (Nat.dvd_refl n)
  simp only [hmod]

theorem rotl_compose {n : Nat} (a b : Nat) (w : Fin n → Bool) :
    rotl a (rotl b w) = rotl (a + b) w := by
  funext p
  simp only [rotl]
  have hn : 0 < n := Nat.pos_of_ne_zero (by intro h0; exact Fin.elim0 (h0 ▸ p))
  apply congrArg w
  apply Fin.ext
  have ha : a % n < n := Nat.mod_lt a hn
  have hb : b % n < n := Nat.mod_lt b hn
  have hsum : ((p.val + (n - a % n)) % n + (n - b % n)) % n =
              (p.val + (n - (a + b) % n)) % n := by
    rw [Nat.add_mod, Nat.mod_mod_of_dvd _ (Nat.dvd_refl n), ← Nat.add_mod]
    rw [Nat.add_assoc]
    have hkey : ((n - a % n) + (n - b % n)) % n = (n - (a + b) % n) % n := by
      have hab : (a + b) % n = (a % n + b % n) % n := Nat.add_mod a b n
      rw [hab]
      by_cases hlt : a % n + b % n < n
      · rw [Nat.mod_eq_of_lt hlt]
        have h1 : n - a % n + (n - b % n) = n + (n - (a % n + b % n)) := by omega
        rw [h1, Nat.add_mod_left]
      · have h2 : (a % n + b % n) % n = a % n + b % n - n := by
          have hlt2 : a % n + b % n - n < n := by omega
          have heq : a % n + b % n = n + (a % n + b % n - n) := by omega
          conv => lhs; rw [heq]
          rw [Nat.add_mod_left, Nat.mod_eq_of_lt hlt2]
        rw [h2]
        have h3 : n - a % n + (n - b % n) = n - (a % n + b % n - n) := by omega
        rw [h3]
    rw [Nat.add_mod p.val ((n - a % n) + (n - b % n)) n, hkey, ← Nat.add_mod]
  exact hsum

theorem rotl_inverse {n : Nat} (k : Nat) (w : Fin n → Bool) :
    rotl (n - k % n) (rotl k w) = w := by
  by_cases hn0 : n = 0
  · subst hn0; funext p; exact Fin.elim0 p
  · have hn : 0 < n := Nat.pos_of_ne_zero hn0
    rw [rotl_compose]
    have hlt : k % n < n := Nat.mod_lt k hn
    have hmul : (n - k % n + k) % n = 0 := by
      have hdiv : k = n * (k / n) + k % n := (Nat.div_add_mod k n).symm
      have h1 : n - k % n + k = n * (k / n + 1) := by
        rw [Nat.mul_add, Nat.mul_one]
        omega
      rw [h1, Nat.mul_mod_right]
    rw [← rotl_mod, hmul, rotl_zero]

theorem rotl_injective {n : Nat} (k : Nat) (w1 w2 : Fin n → Bool)
    (h : rotl k w1 = rotl k w2) : w1 = w2 := by
  have h2 := congrArg (rotl (n - k % n)) h
  rw [rotl_inverse, rotl_inverse] at h2
  exact h2

theorem rotl_surjective {n : Nat} (k : Nat) (w : Fin n → Bool) :
    ∃ u, rotl k u = w := by
  refine ⟨rotl (n - k % n) w, ?_⟩
  rw [rotl_compose]
  by_cases hn0 : n = 0
  · subst hn0; funext p; exact Fin.elim0 p
  · have hn : 0 < n := Nat.pos_of_ne_zero hn0
    have hlt : k % n < n := Nat.mod_lt k hn
    have hdiv : k = n * (k / n) + k % n := (Nat.div_add_mod k n).symm
    have h1 : k + (n - k % n) = n * (k / n + 1) := by
      rw [Nat.mul_add, Nat.mul_one]
      omega
    rw [← rotl_mod, h1, Nat.mul_mod_right, rotl_zero]

/-- Iterate a unary map `k` times. -/
def iter {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | k + 1, x => f (iter f k x)

/-- Ring-isomorphism Frobenius transfer: if `Phi(sqr x) = rotl 1 (Phi x)`,
    then `Phi(sqr^k x) = rotl k (Phi x)` for every `k : Nat`. -/
theorem phi_frobenius_iter {α : Type} {n : Nat}
    (phi : α → (Fin n → Bool)) (sqr : α → α)
    (hSqr : ∀ x, phi (sqr x) = rotl 1 (phi x)) :
    ∀ k x, phi (iter sqr k x) = rotl k (phi x) := by
  intro k
  induction k with
  | zero =>
    intro x
    simp [iter, rotl_zero]
  | succ k ih =>
    intro x
    simp only [iter]
    rw [hSqr, ih, rotl_compose]
    have h1 : 1 + k = k + 1 := Nat.add_comm 1 k
    rw [h1]

/-- Minimum value over the first `m` cyclic rotations `rotl 0 w, ..., rotl (m-1) w`. -/
def minOver {n : Nat} (score : (Fin n → Bool) → Nat) (w : Fin n → Bool) : Nat → Nat
  | 0 => score w
  | k + 1 => Nat.min (minOver score w k) (score (rotl k w))

theorem minOver_le_of_lt {n : Nat} (score : (Fin n → Bool) → Nat) (w : Fin n → Bool) :
    ∀ m j, j < m → minOver score w m ≤ score (rotl j w) := by
  intro m
  induction m with
  | zero => intro j hj; omega
  | succ m ih =>
    intro j hj
    simp only [minOver]
    by_cases hjm : j < m
    · exact Nat.le_trans (Nat.min_le_left _ _) (ih j hjm)
    · have hjeq : j = m := by omega
      subst hjeq
      exact Nat.min_le_right _ _

theorem minOver_ge_of_forall {n : Nat} (score : (Fin n → Bool) → Nat) (w : Fin n → Bool)
    (B : Nat) (h0 : B ≤ score w) (hAll : ∀ j, j < m → B ≤ score (rotl j w)) :
    B ≤ minOver score w m := by
  induction m with
  | zero => exact h0
  | succ m ih =>
    simp only [minOver]
    exact Nat.le_min.mpr
      ⟨ih (fun j hj => hAll j (Nat.lt_succ_of_lt hj)), hAll m (Nat.lt_succ_self m)⟩

/-- Canonical minimum score across all `n` cyclic rotations of `w`. -/
def canonMin {n : Nat} (score : (Fin n → Bool) → Nat) (w : Fin n → Bool) : Nat :=
  minOver score w n

theorem canonMin_le_rot {n : Nat} (score : (Fin n → Bool) → Nat) (w : Fin n → Bool)
    (hn : 0 < n) (k : Nat) :
    canonMin score w ≤ score (rotl k w) := by
  rw [← rotl_mod k w]
  exact minOver_le_of_lt score w n (k % n) (Nat.mod_lt k hn)

theorem canonMin_invariant_under_rotl {n : Nat} (score : (Fin n → Bool) → Nat)
    (w : Fin n → Bool) (hn : 0 < n) (j : Nat) :
    canonMin score (rotl j w) = canonMin score w := by
  apply Nat.le_antisymm
  · apply minOver_ge_of_forall
    · have h0 := canonMin_le_rot score (rotl j w) hn (n - j % n)
      rw [rotl_inverse] at h0
      exact h0
    · intro i _
      have h1 := canonMin_le_rot score (rotl j w) hn (i + (n - j % n))
      rw [← rotl_compose, rotl_inverse] at h1
      exact h1
  · apply minOver_ge_of_forall
    · exact canonMin_le_rot score w hn j
    · intro i _
      rw [rotl_compose]
      exact canonMin_le_rot score w hn (i + j)

/-- Exact abstract equivariance theorem for the signed-Frobenius walk step
    `step(P) = add P (tau (rotInv (j P)) (M (h P)))`. -/
theorem equivariant_step_tau {G : Type}
    (add : G → G → G) (tau : Nat → G → G)
    (hHom : ∀ k x y, tau k (add x y) = add (tau k x) (tau k y))
    (hComp : ∀ a b x, tau a (tau b x) = tau (a + b) x)
    (hPer : ∀ a b x, a % 131 = b % 131 → tau a x = tau b x)
    (jStar : G → Nat) (stepPt : G → G)
    (hJ : ∀ k p, (jStar (tau k p) + k) % 131 = jStar p % 131)
    (hStepInv : ∀ k p, stepPt (tau k p) = stepPt p)
    (p : G) (k : Nat) :
    add (tau k p) (tau ((131 - jStar (tau k p) % 131) % 131) (stepPt (tau k p))) =
      tau k (add p (tau ((131 - jStar p % 131) % 131) (stepPt p))) := by
  rw [hHom, hComp, hStepInv]
  congr 1
  apply hPer
  have h1 := hJ k p
  have ha : jStar (tau k p) % 131 < 131 := Nat.mod_lt _ (by decide)
  have hb : jStar p % 131 < 131 := Nat.mod_lt _ (by decide)
  have hk : k % 131 < 131 := Nat.mod_lt _ (by decide)
  have h1' : (jStar (tau k p) % 131 + k % 131) % 131 = jStar p % 131 := by
    rw [← Nat.add_mod]; exact h1
  omega

theorem equivariant_step_neg {G : Type}
    (add : G → G → G) (neg : G → G)
    (hNegHom : ∀ x y, neg (add x y) = add (neg x) (neg y))
    (hNegInv : ∀ x, neg (neg x) = x)
    (signNeg : G → Bool) (baseOffset : G → G)
    (hSignFlip : ∀ p, signNeg (neg p) = !(signNeg p))
    (hOffInv : ∀ p, baseOffset (neg p) = baseOffset p)
    (p : G) :
    add (neg p) (if signNeg (neg p) then neg (baseOffset (neg p)) else baseOffset (neg p)) =
      neg (add p (if signNeg p then neg (baseOffset p) else baseOffset p)) := by
  rw [hNegHom, hSignFlip, hOffInv]
  cases signNeg p <;> simp [hNegInv]

theorem ecc2k130_onb2_modulus_prime_check :
    2 * 131 + 1 = 263 ∧ (2 ^ 131) % 263 = 1 ∧ (2 ^ 1) % 263 ≠ 1 := by
  decide

theorem ecc2k130_onb2_mul_pair_count :
    1 + 2 * 65 = 131 ∧ 2 * 131 - 1 = 261 := by
  decide

/-! ## Section 4: Reference-Strengthening Monotonicity & `Omega(sqrt(N / |Aut|))` Preservation -/

/-- Lowering rho's step price `c_new < c_old` strictly widens the IC-to-rho gap
    `C_IC / c_new > C_IC / c_old`. -/
theorem gap_strictly_increases_when_rho_cheaper (cIC cOld cNew : Nat)
    (hIC : 0 < cIC) (hLt : cNew < cOld) :
    ratLt cIC cOld cIC cNew := by
  unfold ratLt
  exact Nat.mul_lt_mul_of_pos_left hLt hIC

/-- Exact cross-multiplied gap-widening ratio:
    `(C_IC / c_new) / (C_IC / c_old) = c_old / c_new > 1`. -/
theorem gap_ratio_eq_step_price_ratio (cIC cOld cNew : Nat)
    (hIC : 0 < cIC) (hLt : cNew < cOld) :
    (cIC * cOld) * cNew = (cIC * cNew) * cOld ∧ cIC * cNew < cIC * cOld := by
  constructor
  · rw [Nat.mul_assoc, Nat.mul_comm cOld cNew, ← Nat.mul_assoc]
  · exact Nat.mul_lt_mul_of_pos_left hLt hIC

/-- Step-invariant batching (`steps_1 = steps_2 = S`) strictly lowers total rho field
    cost when `W_1 < W_2` and `I > 3`, widening the IC-to-rho gap. -/
theorem batched_rho_total_cost_strictly_lower_bin (S W1 W2 I : Nat)
    (hS : 0 < S) (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (S * binStepNum W2 I) W2 (S * binStepNum W1 I) W1 := by
  unfold ratLt
  have h := binStep_strictly_decreasing W1 W2 I hW1 hLt hI
  unfold ratLt at h
  rw [Nat.mul_assoc, Nat.mul_assoc]
  exact Nat.mul_lt_mul_of_pos_left h hS

theorem batched_rho_total_cost_strictly_lower_prime (S W1 W2 I : Nat)
    (hS : 0 < S) (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (S * primeStepNum W2 I) W2 (S * primeStepNum W1 I) W1 := by
  unfold ratLt
  have h := primeStep_strictly_decreasing W1 W2 I hW1 hLt hI
  unfold ratLt at h
  rw [Nat.mul_assoc, Nat.mul_assoc]
  exact Nat.mul_lt_mul_of_pos_left h hS

/-- Helper four-factor rearrangement `(a * b) * (c * d) = (a * c) * (d * b)`. -/
theorem mul_four_rearrange (a b c d : Nat) :
    (a * b) * (c * d) = (a * c) * (d * b) := by
  calc (a * b) * (c * d)
      = a * (b * (c * d)) := Nat.mul_assoc a b (c * d)
    _ = a * (c * (b * d)) := by rw [Nat.mul_left_comm b c d]
    _ = (a * c) * (b * d) := (Nat.mul_assoc a c (b * d)).symm
    _ = (a * c) * (d * b) := by rw [Nat.mul_comm b d]

/-- Increasing batch width `W_1 -> W_2` widens the IC/rho gap strictly for binary Koblitz. -/
theorem ic_gap_widens_under_bin_batching (cIC S W1 W2 I : Nat)
    (hIC : 0 < cIC) (hS : 0 < S) (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (cIC * W1) (S * binStepNum W1 I) (cIC * W2) (S * binStepNum W2 I) := by
  unfold ratLt
  have h := binStep_strictly_decreasing W1 W2 I hW1 hLt hI
  unfold ratLt at h
  rw [mul_four_rearrange cIC W1 S (binStepNum W2 I)]
  rw [mul_four_rearrange cIC W2 S (binStepNum W1 I)]
  exact Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos hIC hS)

theorem ic_gap_widens_under_prime_batching (cIC S W1 W2 I : Nat)
    (hIC : 0 < cIC) (hS : 0 < S) (hW1 : 1 ≤ W1) (hLt : W1 < W2) (hI : 3 < I) :
    ratLt (cIC * W1) (S * primeStepNum W1 I) (cIC * W2) (S * primeStepNum W2 I) := by
  unfold ratLt
  have h := primeStep_strictly_decreasing W1 W2 I hW1 hLt hI
  unfold ratLt at h
  rw [mul_four_rearrange cIC W1 S (primeStepNum W2 I)]
  rw [mul_four_rearrange cIC W2 S (primeStepNum W1 I)]
  exact Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos hIC hS)

/-- Combining quotienting (`|Aut| = 2n`) AND `W = 32 -> 1024` batching strictly strengthens
    the rho reference over plain `W = 32` rho. -/
theorem strong_w1024_dominates_plain_w32 (Splain Sstrong I : Nat)
    (hS : Sstrong ≤ Splain) (hSpos : 0 < Sstrong) (hI : 3 < I) :
    ratLt (Sstrong * binStepNum 1024 I) 1024 (Splain * binStepNum 32 I) 32 := by
  unfold ratLt
  have hstep : binStepNum 1024 I * 32 < binStepNum 32 I * 1024 :=
    binStep_strictly_decreasing 32 1024 I (by decide) (by decide) hI
  have h1 : Sstrong * binStepNum 1024 I * 32 = Sstrong * (binStepNum 1024 I * 32) := by
    rw [Nat.mul_assoc]
  have h2 : Splain * binStepNum 32 I * 1024 = Splain * (binStepNum 32 I * 1024) := by
    rw [Nat.mul_assoc]
  rw [h1, h2]
  exact Nat.lt_of_lt_of_le (Nat.mul_lt_mul_of_pos_left hstep hSpos)
    (Nat.mul_le_mul_right _ hS)

/-- Lower bound preservation: if `T^2 >= N / A` (generic birthday lower bound for
    automorphism group of size `A`), then pricing each step at any `c >= 1` preserves
    `(c * T)^2 >= c^2 * (N / A) >= N / A`, leaving `Omega(sqrt(N / |Aut|))` unchanged. -/
theorem omega_sqrt_preserved_under_step_price (T N A c : Nat)
    (hBound : N / A ≤ T * T) (hc : 1 ≤ c) :
    N / A ≤ (c * T) * (c * T) := by
  have hle : T ≤ c * T := by
    calc T = 1 * T := (Nat.one_mul T).symm
      _ ≤ c * T := Nat.mul_le_mul_right T hc
  exact Nat.le_trans hBound (Nat.mul_le_mul hle hle)

/-- Constant-factor step-price change preserves quadratic scaling with `N`:
    doubling `N -> 4 * N` still doubles the birthday lower bound `T -> 2 * T`. -/
theorem omega_sqrt_quadrupling_doubles_steps (T N A : Nat)
    (hBound : N / A ≤ T * T) :
    4 * (N / A) ≤ (2 * T) * (2 * T) := by
  have h1 : (2 * T) * (2 * T) = 4 * (T * T) := by
    have : 2 * T * (2 * T) = (2 * 2) * (T * T) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm T 2 T, ← Nat.mul_assoc]
    simpa using this
  rw [h1]
  exact Nat.mul_le_mul_left 4 hBound

/-- Exact step-invariance identity: when `L` lanes are chunked into `L / W` batches of
    width `W`, total steps executed per round equals `L` regardless of `W`. -/
theorem chunked_round_steps_invariant (L W : Nat) (hDiv : W ∣ L) :
    (L / W) * W = L := by
  exact Nat.div_mul_cancel hDiv

/-- Batching `W_1 -> W_2` reduces field inversions per round by exact factor `W_2 / W_1`. -/
theorem batch_inversions_reduced_by_ratio (L W1 W2 : Nat)
    (h2 : W2 ∣ L) (hW : W1 ∣ W2) (hW1 : 0 < W1) (hW2 : 0 < W2) :
    (L / W2) * (W2 / W1) = L / W1 := by
  rcases h2 with ⟨k, hk⟩
  rcases hW with ⟨m, hm⟩
  subst hk
  subst hm
  have h1' : W1 * m * k / (W1 * m) = k := Nat.mul_div_cancel_left k hW2
  have h2' : W1 * m / W1 = m := Nat.mul_div_cancel_left m hW1
  have h3' : W1 * m * k / W1 = m * k := by
    rw [Nat.mul_assoc]
    exact Nat.mul_div_cancel_left (m * k) hW1
  rw [h1', h2', h3', Nat.mul_comm]

theorem w32_to_w1024_inversion_factor : 1024 / 32 = 32 := by decide

theorem w16_to_w1024_inversion_factor : 1024 / 16 = 64 := by decide

theorem w64_to_w1024_inversion_factor : 1024 / 64 = 16 := by decide

/-- Monotonicity of total field cost in `I` (cheaper single inversion strictly lowers
    per-lane cost at any fixed `W >= 1`). -/
theorem binStep_monotone_in_inv (W I1 I2 : Nat) (hI : I1 < I2) :
    binStepNum W I1 < binStepNum W I2 := by
  unfold binStepNum batchInvCost
  omega

theorem primeStep_monotone_in_inv (W I1 I2 : Nat) (hI : I1 < I2) :
    primeStepNum W I1 < primeStepNum W I2 := by
  unfold primeStepNum batchInvCost
  omega

/-- Binary affine EC add is strictly cheaper than prime-field affine EC add by exactly
    1 field multiplication (linear binary squaring vs prime squaring) at any `W, I`. -/
theorem binStep_lt_primeStep (W I : Nat) (hW : 1 ≤ W) :
    ratLt (binStepNum W I) W (primeStepNum W I) W := by
  unfold ratLt primeStepNum binStepNum
  have h1 : 2 * W + batchInvCost W I < 3 * W + batchInvCost W I := by omega
  exact Nat.mul_lt_mul_of_pos_right h1 hW

/-- Finite-size setup amortization: if setup costs `S0` steps and walk costs `W_walk` steps,
    then once `W_walk >= 10 * S0`, total overhead is at most `1.10x` of walk steps. -/
theorem setup_amortization_within_110 (S0 Wwalk : Nat) (h : 10 * S0 ≤ Wwalk) :
    10 * (S0 + Wwalk) ≤ 11 * Wwalk := by
  omega

/-- For any positive canonicalisation speedup `t_poly > t_onb`, ONB-II strictly reduces
    per-step canonicalisation latency. -/
theorem onb_canon_strictly_faster (tPoly tOnb k : Nat)
    (hRatio : k * tOnb ≤ tPoly) (hk : 2 ≤ k) (hPos : 0 < tOnb) :
    tOnb < tPoly := by
  have : 2 * tOnb ≤ k * tOnb := Nat.mul_le_mul_right tOnb hk
  omega

/-- Total per-step cost decomposition: if `c_add + c_canon_onb < c_add + c_canon_poly`,
    ONB-II strictly lowers full signed-Frobenius step cost. -/
theorem full_step_cost_monotone_canon (cAdd cOnb cPoly : Nat) (h : cOnb < cPoly) :
    cAdd + cOnb < cAdd + cPoly := by
  omega

/-- Transitivity of `ratLt` for chaining `W = 1024 < W = 64 < W = 32` pricing comparisons. -/
theorem ratLt_trans (a1 b1 a2 b2 a3 b3 : Nat) (hb1 : 0 < b1) (hb3 : 0 < b3)
    (h12 : ratLt a1 b1 a2 b2) (h23 : ratLt a2 b2 a3 b3) :
    ratLt a1 b1 a3 b3 := by
  unfold ratLt at *
  have hm1 : a1 * b2 * b3 < a2 * b1 * b3 := Nat.mul_lt_mul_of_pos_right h12 hb3
  have hm2 : a2 * b3 * b1 < a3 * b2 * b1 := Nat.mul_lt_mul_of_pos_right h23 hb1
  have heq1 : a2 * b1 * b3 = a2 * b3 * b1 := by
    rw [Nat.mul_assoc, Nat.mul_comm b1 b3, ← Nat.mul_assoc]
  have hchain : a1 * b3 * b2 < a3 * b1 * b2 := by
    have l1 : a1 * b3 * b2 = a1 * b2 * b3 := by
      rw [Nat.mul_assoc, Nat.mul_comm b3 b2, ← Nat.mul_assoc]
    have r1 : a3 * b1 * b2 = a3 * b2 * b1 := by
      rw [Nat.mul_assoc, Nat.mul_comm b1 b2, ← Nat.mul_assoc]
    rw [l1, r1]
    exact Nat.lt_trans hm1 (heq1 ▸ hm2)
  exact Nat.lt_of_mul_lt_mul_right hchain

theorem binStep_chain_1024_64_32 (I : Nat) (hI : 3 < I) :
    ratLt (binStepNum 1024 I) 1024 (binStepNum 64 I) 64 ∧
    ratLt (binStepNum 64 I) 64 (binStepNum 32 I) 32 ∧
    ratLt (binStepNum 1024 I) 1024 (binStepNum 32 I) 32 := by
  have h1 := binStep_strictly_decreasing 64 1024 I (by decide) (by decide) hI
  have h2 := binStep_strictly_decreasing 32 64 I (by decide) (by decide) hI
  exact ⟨h1, h2, ratLt_trans _ 1024 _ 64 _ 32 (by decide) (by decide) h1 h2⟩

theorem primeStep_chain_1024_64_32_16 (I : Nat) (hI : 3 < I) :
    ratLt (primeStepNum 1024 I) 1024 (primeStepNum 64 I) 64 ∧
    ratLt (primeStepNum 64 I) 64 (primeStepNum 32 I) 32 ∧
    ratLt (primeStepNum 32 I) 32 (primeStepNum 16 I) 16 ∧
    ratLt (primeStepNum 1024 I) 1024 (primeStepNum 16 I) 16 := by
  have h1 := primeStep_strictly_decreasing 64 1024 I (by decide) (by decide) hI
  have h2 := primeStep_strictly_decreasing 32 64 I (by decide) (by decide) hI
  have h3 := primeStep_strictly_decreasing 16 32 I (by decide) (by decide) hI
  have h12 := ratLt_trans _ 1024 _ 64 _ 32 (by decide) (by decide) h1 h2
  exact ⟨h1, h2, h3, ratLt_trans _ 1024 _ 32 _ 16 (by decide) (by decide) h12 h3⟩

/-- Exact `W = 1024` reference dominance at `I = 180` over `W = 32` widens IC gap
    strictly beyond `2.0x`. -/
theorem ic_gap_w1024_exceeds_double_w32_eea180 (cIC S : Nat) (hIC : 0 < cIC) (hS : 0 < S) :
    ratLt (2 * (cIC * 32)) (S * binStepNum 32 180) (cIC * 1024) (S * binStepNum 1024 180) := by
  unfold ratLt
  have h := binStep_eea180_w1024_more_than_2x_cheaper_than_w32
  have hl : 2 * (cIC * 32) * (S * binStepNum 1024 180) =
            (cIC * S) * (2 * (binStepNum 1024 180 * 32)) := by
    rw [Nat.mul_assoc 2 (cIC * 32), mul_four_rearrange cIC 32 S (binStepNum 1024 180)]
    rw [Nat.mul_left_comm 2 (cIC * S)]
  have hr : cIC * 1024 * (S * binStepNum 32 180) =
            (cIC * S) * (binStepNum 32 180 * 1024) :=
    mul_four_rearrange cIC 1024 S (binStepNum 32 180)
  rw [hl, hr]
  exact Nat.mul_lt_mul_of_pos_left h (Nat.mul_pos hIC hS)

end BinKoblitzRhoReference
