/-!
# Wave 82A Core Lean 4 Formalization (`PRIME-LATTES-MAP-ARITHMETIC-DYNAMICS-ORBIT-20261225`)

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`, `0 sorry`, standard axioms only)
formalizing the exact arithmetic dynamics of elliptic Lattes rational maps `f_2(x)` and
`f_3(x)` on `P^1(F_p)`:

1. Exact algebraic derivation of `f_2(x) = (x^4 - 2 A x^2 - 8 B x + A^2) / (4 (x^3 + A x + B))`
   from the Weierstrass tangent slope, division-polynomial `psi_2, psi_3` identity,
   `y -> -y` and quadratic-twist invariance, and projective non-vanishing on prime-order curves.
2. Odd-modulus doubling bijection (`x |-> 2 * x mod N`), zero-collision injectivity,
   exact modular halving inverse, unique `2`-adic arboreal preimage collapse (`0` branching),
   pure periodicity (`mu = 0`), and `Z/NZ / {+-1}` canonical quotient well-definedness.
3. Uniform cycle length `L_2 = ord_{(Z/NZ)^*/{+-1}}(2)` for every nonzero point on prime-order
   `E(F_p)`, disjoint orbit equivalence relation, exact orbit-partition counting
   `(N - 1) / 2 = num_orbits * L_2`, cold on-orbit hit probability collapse, and concrete
   Mersenne/Fermat prime instantiations.
4. Quadratic-twist parity conservation (`#E + #E' = 2(p + 1)`), even-order exact `e`-depth
   preperiodic tail theorem (`mu = e` when `2^e | M`), exact `2`-to-`1` preimage merges,
   and periodic vs tail partition sizing.
5. Pure bijection zero-collision impossibility and Lattes-mixed Pollard walk field-mult
   overhead theorems.
-/

namespace LattesMapArithmeticDynamics

/-! ## Section 1: Exact Algebraic Derivation of Lattes `f_2(x)` & Projective Non-Vanishing -/

/-- Short Weierstrass cubic `x^3 + A x + B`. -/
def weierstrassRHS (A B x : Int) : Int :=
  x * x * x + A * x + B

/-- Tangent slope numerator `3 x^2 + A`. -/
def slopeNum (A x : Int) : Int :=
  3 * x * x + A

/-- Exact Lattes doubling numerator `N_2(x) = x^4 - 2 A x^2 - 8 B x + A^2`. -/
def lattesNum (A B x : Int) : Int :=
  x * x * x * x - 2 * A * x * x - 8 * B * x + A * A

/-- Exact Lattes doubling denominator `D_2(x) = 4 (x^3 + A x + B)`. -/
def lattesDen (A B x : Int) : Int :=
  4 * weierstrassRHS A B x

/-- Exact 3rd division polynomial `psi_3(x) = 3 x^4 + 6 A x^2 + 12 B x - A^2`. -/
def psi3 (A B x : Int) : Int :=
  3 * x * x * x * x + 6 * A * x * x + 12 * B * x - A * A

/-- Exact 2nd division-polynomial numerator `phi_2(x) = x * D_2(x) - psi_3(x)`. -/
def phi2 (A B x : Int) : Int :=
  x * lattesDen A B x - psi3 A B x

/-- Tangent-slope clearing numerator `(3 x^2 + A)^2 - 8 x (x^3 + A x + B)`. -/
def tangentClearedNum (A B x : Int) : Int :=
  slopeNum A x * slopeNum A x - 2 * x * lattesDen A B x

theorem lattes_tangent_algebraic_identity (A B x : Int) :
    tangentClearedNum A B x = lattesNum A B x := by
  unfold tangentClearedNum slopeNum lattesDen weierstrassRHS lattesNum
  grind

theorem lattes_phi2_eq_num (A B x : Int) :
    phi2 A B x = lattesNum A B x := by
  unfold phi2 lattesDen weierstrassRHS psi3 lattesNum
  grind

theorem lattes_psi3_from_num_den (A B x : Int) :
    psi3 A B x = x * lattesDen A B x - lattesNum A B x := by
  unfold psi3 lattesDen weierstrassRHS lattesNum
  grind

theorem lattes_den_eq_four_y_sq (A B x y : Int) (hcurve : y * y = weierstrassRHS A B x) :
    lattesDen A B x = (2 * y) * (2 * y) := by
  unfold lattesDen
  rw [← hcurve]
  grind

theorem lattes_doubling_cross_mul (A B x y x2 : Int)
    (hcurve : y * y = weierstrassRHS A B x)
    (hdbl : (2 * y) * (2 * y) * x2 = slopeNum A x * slopeNum A x - 2 * x * ((2 * y) * (2 * y))) :
    lattesDen A B x * x2 = lattesNum A B x := by
  rw [lattes_den_eq_four_y_sq A B x y hcurve, hdbl, ← lattes_den_eq_four_y_sq A B x y hcurve]
  exact lattes_tangent_algebraic_identity A B x

theorem lattes_doubling_y_sign_invariance (A B x y : Int)
    (hcurve : y * y = weierstrassRHS A B x) :
    (-y) * (-y) = weierstrassRHS A B x ∧
    (2 * (-y)) * (2 * (-y)) = lattesDen A B x := by
  constructor
  · grind
  · rw [lattes_den_eq_four_y_sq A B x y hcurve]
    grind

theorem lattes_quadratic_twist_den_invariance (A B x y d : Int)
    (htwist : d * (y * y) = weierstrassRHS A B x) :
    lattesDen A B x = 4 * d * (y * y) := by
  unfold lattesDen
  rw [← htwist]
  grind

theorem lattes_quadratic_twist_cross_mul (A B x y d x2 : Int)
    (htwist : d * (y * y) = weierstrassRHS A B x)
    (hdbl : (4 * d * (y * y)) * x2 = slopeNum A x * slopeNum A x - 2 * x * (4 * d * (y * y))) :
    lattesDen A B x * x2 = lattesNum A B x := by
  have hden := lattes_quadratic_twist_den_invariance A B x y d htwist
  rw [hden, hdbl, ← hden]
  exact lattes_tangent_algebraic_identity A B x

theorem lattes_mod_identity (A B x p : Int) :
    tangentClearedNum A B x % p = lattesNum A B x % p := by
  rw [lattes_tangent_algebraic_identity]

theorem lattes_num_at_zero (A B : Int) :
    lattesNum A B 0 = A * A := by
  unfold lattesNum
  grind

theorem lattes_den_at_zero (A B : Int) :
    lattesDen A B 0 = 4 * B := by
  unfold lattesDen weierstrassRHS
  grind

theorem lattes_j0_num (B x : Int) :
    lattesNum 0 B x = x * x * x * x - 8 * B * x := by
  unfold lattesNum
  grind

theorem lattes_j0_den (B x : Int) :
    lattesDen 0 B x = 4 * (x * x * x + B) := by
  unfold lattesDen weierstrassRHS
  grind

theorem lattes_j1728_num (A x : Int) :
    lattesNum A 0 x = (x * x - A) * (x * x - A) := by
  unfold lattesNum
  grind

theorem lattes_j1728_den (A x : Int) :
    lattesDen A 0 x = 4 * x * (x * x + A) := by
  unfold lattesDen weierstrassRHS
  grind

theorem lattes_den_zero_iff_two_torsion (A B x : Int) :
    lattesDen A B x = 0 ↔ weierstrassRHS A B x = 0 := by
  unfold lattesDen
  omega

theorem odd_prime_four_coprime (p : Nat) (hodd : p % 2 = 1) :
    Nat.Coprime 4 p := by
  have h2 : Nat.Coprime 2 p := by
    rw [Nat.coprime_iff_gcd_eq_one]
    have hdvd : Nat.gcd 2 p ∣ 2 := Nat.gcd_dvd_left 2 p
    have hdvd_p : Nat.gcd 2 p ∣ p := Nat.gcd_dvd_right 2 p
    have hle : Nat.gcd 2 p ≤ 2 := Nat.le_of_dvd (by decide) hdvd
    have hpos : 0 < Nat.gcd 2 p := Nat.gcd_pos_of_pos_left p (by decide)
    have hne2 : Nat.gcd 2 p ≠ 2 := by
      intro heq
      rw [heq] at hdvd_p
      omega
    omega
  exact h2.mul_left h2

theorem lattes_den_nonvanishing_mod_prime (p : Nat) (hodd : p % 2 = 1) (rhs : Nat)
    (hrhs : rhs % p ≠ 0) :
    (4 * rhs) % p ≠ 0 := by
  intro hzero
  have hdvd : p ∣ 4 * rhs := Nat.dvd_of_mod_eq_zero hzero
  have hcop : Nat.Coprime p 4 := (odd_prime_four_coprime p hodd).symm
  have hdvd_rhs : p ∣ rhs := hcop.dvd_of_dvd_mul_left hdvd
  exact hrhs (Nat.mod_eq_zero_of_dvd hdvd_rhs)

theorem lattes_projective_no_affine_poles (p : Nat) (hodd : p % 2 = 1)
    (rhs : Nat → Nat) (hno2tor : ∀ x, rhs x % p ≠ 0) :
    ∀ x, (4 * rhs x) % p ≠ 0 := by
  intro x
  exact lattes_den_nonvanishing_mod_prime p hodd (rhs x) (hno2tor x)

theorem lattes_psi3_at_zero (A B : Int) :
    psi3 A B 0 = -(A * A) := by
  unfold psi3
  grind

/-! ## Section 2: Odd-Modulus Doubling Bijection, Pure Periodicity (`mu = 0`), & Arboreal Collapse -/

/-- Modular doubling map `x |-> 2 * x mod N`. -/
def doubleMod (N x : Nat) : Nat :=
  (2 * x) % N

/-- `t`-fold modular doubling `(2^t * x) % N`. -/
def iterDouble (N t x : Nat) : Nat :=
  (2 ^ t * x) % N

/-- Exact modular halving map on `Z/NZ` for odd `N`. -/
def halfMod (N x : Nat) : Nat :=
  if x % 2 = 0 then x / 2 else (x + N) / 2

/-- Canonical representative of `±x mod N` representing the `x`-coordinate quotient `Z/NZ / {+-1}`. -/
def canonMod (N x : Nat) : Nat :=
  min (x % N) ((N - x % N) % N)

theorem doubleMod_lt (N x : Nat) (hN : 0 < N) :
    doubleMod N x < N :=
  Nat.mod_lt (2 * x) hN

theorem iterDouble_lt (N t x : Nat) (hN : 0 < N) :
    iterDouble N t x < N :=
  Nat.mod_lt (2 ^ t * x) hN

theorem doubleMod_zero (N : Nat) :
    doubleMod N 0 = 0 := by
  simp [doubleMod]

theorem iterDouble_zero_steps (N x : Nat) (hx : x < N) :
    iterDouble N 0 x = x := by
  simp [iterDouble, Nat.mod_eq_of_lt hx]

theorem iterDouble_zero_val (N t : Nat) :
    iterDouble N t 0 = 0 := by
  simp [iterDouble]

/-- `t`-fold function iteration in core Lean 4 (zero external dependencies). -/
def iterateN {α : Type} (f : α → α) : Nat → α → α
  | 0, x => x
  | t + 1, x => f (iterateN f t x)

theorem iterDouble_succ (N t x : Nat) :
    iterDouble N (t + 1) x = doubleMod N (iterDouble N t x) := by
  unfold iterDouble doubleMod
  rw [Nat.pow_succ]
  have h1 : (2 ^ t * 2 * x) % N = (2 * (2 ^ t * x)) % N := by
    congr 1
    grind
  rw [h1, Nat.mul_mod_mod]

theorem iterDouble_eq_iterate (N t x : Nat) (hx : x < N) :
    iterateN (doubleMod N) t x = iterDouble N t x := by
  induction t with
  | zero =>
    simp [iterateN, iterDouble_zero_steps N x hx]
  | succ t ih =>
    simp only [iterateN, ih, iterDouble_succ]

theorem iterDouble_add (N s t x : Nat) :
    iterDouble N (s + t) x = iterDouble N s (iterDouble N t x) := by
  unfold iterDouble
  rw [Nat.pow_add, Nat.mul_assoc, Nat.mul_mod_mod]

theorem halfMod_lt (N x : Nat) (hodd : N % 2 = 1) (hx : x < N) :
    halfMod N x < N := by
  unfold halfMod
  split <;> omega

theorem doubleMod_halfMod (N x : Nat) (hodd : N % 2 = 1) (hx : x < N) :
    doubleMod N (halfMod N x) = x := by
  unfold doubleMod halfMod
  split
  · next hev =>
    have h1 : 2 * (x / 2) = x := by omega
    rw [h1, Nat.mod_eq_of_lt hx]
  · next hne =>
    have h1 : 2 * ((x + N) / 2) = x + N := by omega
    rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt hx]

theorem halfMod_doubleMod (N x : Nat) (hodd : N % 2 = 1) (hx : x < N) :
    halfMod N (doubleMod N x) = x := by
  unfold doubleMod halfMod
  by_cases h2x : 2 * x < N
  · rw [Nat.mod_eq_of_lt h2x]
    have hev : (2 * x) % 2 = 0 := by omega
    simp [hev]
  · have hlt : 2 * x - N < N := by omega
    have hmod : (2 * x) % N = 2 * x - N := by
      have hsub : 2 * x = (2 * x - N) + N := by omega
      calc (2 * x) % N = ((2 * x - N) + N) % N := by rw [← hsub]
        _ = (2 * x - N) % N := Nat.add_mod_right _ _
        _ = 2 * x - N := Nat.mod_eq_of_lt hlt
    rw [hmod]
    have hne : (2 * x - N) % 2 ≠ 0 := by omega
    simp [hne]
    omega

/-- **Zero-Collision (Injectivity) Theorem:** on odd `N`, doubling has ZERO distinct-point collisions. -/
theorem odd_doubleMod_injective (N x y : Nat) (hodd : N % 2 = 1)
    (hx : x < N) (hy : y < N) (heq : doubleMod N x = doubleMod N y) :
    x = y := by
  have h1 := congrArg (halfMod N) heq
  rw [halfMod_doubleMod N x hodd hx, halfMod_doubleMod N y hodd hy] at h1
  exact h1

/-- **Surjectivity Theorem:** on odd `N`, every element has a preimage under doubling. -/
theorem odd_doubleMod_surjective (N y : Nat) (hodd : N % 2 = 1) (hy : y < N) :
    ∃ x, x < N ∧ doubleMod N x = y :=
  ⟨halfMod N y, halfMod_lt N y hodd hy, doubleMod_halfMod N y hodd hy⟩

/-- **Unique 2-Adic Preimage (Arboreal Collapse) Theorem:** exactly 1 preimage, 0 branching. -/
theorem odd_doubleMod_unique_preimage (N y : Nat) (hodd : N % 2 = 1) (hy : y < N) :
    (∃ x, x < N ∧ doubleMod N x = y) ∧
    (∀ x1 x2, x1 < N → x2 < N → doubleMod N x1 = y → doubleMod N x2 = y → x1 = x2) := by
  refine ⟨odd_doubleMod_surjective N y hodd hy, ?_⟩
  intro x1 x2 hx1 hx2 h1 h2
  exact odd_doubleMod_injective N x1 x2 hodd hx1 hx2 (h1.trans h2.symm)

theorem odd_iterDouble_injective (N t x y : Nat) (hodd : N % 2 = 1)
    (hx : x < N) (hy : y < N) (heq : iterDouble N t x = iterDouble N t y) :
    x = y := by
  induction t with
  | zero =>
    rw [iterDouble_zero_steps N x hx, iterDouble_zero_steps N y hy] at heq
    exact heq
  | succ t ih =>
    rw [iterDouble_succ, iterDouble_succ] at heq
    have hN : 0 < N := by omega
    have hstep := odd_doubleMod_injective N (iterDouble N t x) (iterDouble N t y) hodd
      (iterDouble_lt N t x hN) (iterDouble_lt N t y hN) heq
    exact ih hstep

theorem odd_iterDouble_unique_preimage (N t y : Nat) (hodd : N % 2 = 1) (hy : y < N) :
    (∃ x, x < N ∧ iterDouble N t x = y) ∧
    (∀ x1 x2, x1 < N → x2 < N → iterDouble N t x1 = y → iterDouble N t x2 = y → x1 = x2) := by
  constructor
  · induction t generalizing y with
    | zero => exact ⟨y, hy, iterDouble_zero_steps N y hy⟩
    | succ t ih =>
      have hy1 := halfMod_lt N y hodd hy
      obtain ⟨x0, hx0, hxt⟩ := ih (halfMod N y) hy1
      refine ⟨x0, hx0, ?_⟩
      rw [iterDouble_succ, hxt, doubleMod_halfMod N y hodd hy]
  · intro x1 x2 hx1 hx2 h1 h2
    exact odd_iterDouble_injective N t x1 x2 hodd hx1 hx2 (h1.trans h2.symm)

/-- **Zero-Tail Pure-Periodicity Theorem (`mu = 0`):** any repeat `f^{t1}(x) = f^{t2}(x)` implies
    `x` itself is already purely periodic (`f^{t2 - t1}(x) = x`). -/
theorem odd_pure_periodicity_zero_tail (N t1 t2 x : Nat) (hodd : N % 2 = 1)
    (hx : x < N) (hle : t1 ≤ t2) (hrep : iterDouble N t1 x = iterDouble N t2 x) :
    iterDouble N (t2 - t1) x = x := by
  have hN : 0 < N := by omega
  have hsplit : t1 + (t2 - t1) = t2 := by omega
  rw [← hsplit, iterDouble_add] at hrep
  exact (odd_iterDouble_injective N t1 x (iterDouble N (t2 - t1) x) hodd hx
    (iterDouble_lt N (t2 - t1) x hN) hrep).symm

theorem odd_nonzero_preserved (N x : Nat) (hodd : N % 2 = 1)
    (hx_pos : 0 < x) (hx_lt : x < N) :
    0 < doubleMod N x := by
  rcases Nat.eq_zero_or_pos (doubleMod N x) with hzero | hpos
  · have heq := odd_doubleMod_injective N x 0 hodd hx_lt (by omega)
      (hzero.trans (doubleMod_zero N).symm)
    omega
  · exact hpos

theorem odd_iterDouble_nonzero (N t x : Nat) (hodd : N % 2 = 1)
    (hx_pos : 0 < x) (hx_lt : x < N) :
    0 < iterDouble N t x := by
  rcases Nat.eq_zero_or_pos (iterDouble N t x) with hzero | hpos
  · have heq := odd_iterDouble_injective N t x 0 hodd hx_lt (by omega)
      (hzero.trans (iterDouble_zero_val N t).symm)
    omega
  · exact hpos

theorem canonMod_neg (N x : Nat) (hx_pos : 0 < x) (hx_lt : x < N) :
    canonMod N (N - x) = canonMod N x := by
  unfold canonMod
  have h1 : (N - x) % N = N - x := Nat.mod_eq_of_lt (by omega)
  have h2 : x % N = x := Nat.mod_eq_of_lt hx_lt
  have h3 : N - (N - x) = x := by omega
  rw [h1, h2, h3, Nat.mod_eq_of_lt hx_lt, Nat.mod_eq_of_lt (by omega)]
  exact Nat.min_comm (N - x) x

theorem canonMod_le_half (N x : Nat) (hN : 0 < N) :
    canonMod N x ≤ N / 2 := by
  unfold canonMod
  have hlt : x % N < N := Nat.mod_lt x hN
  by_cases h0 : x % N = 0
  · simp [h0]
  · have hsub : (N - x % N) % N = N - x % N := Nat.mod_eq_of_lt (by omega)
    rw [hsub]
    omega

theorem canonMod_zero (N : Nat) :
    canonMod N 0 = 0 := by
  simp [canonMod]

theorem canonMod_eq_self_of_le_half (N x : Nat) (hodd : N % 2 = 1) (hx : x ≤ N / 2) :
    canonMod N x = x := by
  unfold canonMod
  have hlt : x < N := by omega
  rw [Nat.mod_eq_of_lt hlt]
  by_cases h0 : x = 0
  · simp [h0]
  · rw [Nat.mod_eq_of_lt (by omega)]
    omega

/-- Helper lemma: for `a < N, b < N`, `(a + b) % N = 0` iff `a = b = 0` or `a + b = N`. -/
theorem add_mod_eq_zero_of_lt (N a b : Nat) (ha : a < N) (hb : b < N) (h : (a + b) % N = 0) :
    (a = 0 ∧ b = 0) ∨ a + b = N := by
  by_cases hlt : a + b < N
  · rw [Nat.mod_eq_of_lt hlt] at h; left; omega
  · have hsub : a + b - N < N := by omega
    have hmod : (a + b) % N = a + b - N := by
      calc (a + b) % N = ((a + b - N) + N) % N := by congr 1; omega
        _ = (a + b - N) % N := Nat.add_mod_right _ _
        _ = a + b - N := Nat.mod_eq_of_lt hsub
    rw [hmod] at h; right; omega

/-- Helper lemma: for `a < N, b < N`, `(a + b) % N = b` forces `a = 0`. -/
theorem add_mod_eq_right_of_lt (N a b : Nat) (ha : a < N) (hb : b < N) (h : (a + b) % N = b) :
    a = 0 := by
  by_cases hlt : a + b < N
  · rw [Nat.mod_eq_of_lt hlt] at h; omega
  · have hsub : a + b - N < N := by omega
    have hmod : (a + b) % N = a + b - N := by
      calc (a + b) % N = ((a + b - N) + N) % N := by congr 1; omega
        _ = (a + b - N) % N := Nat.add_mod_right _ _
        _ = a + b - N := Nat.mod_eq_of_lt hsub
    rw [hmod] at h; omega

theorem canonMod_double_eq_iff (N x y : Nat) (hodd : N % 2 = 1)
    (hx_pos : 0 < x) (hx_half : x ≤ N / 2)
    (hy_pos : 0 < y) (hy_half : y ≤ N / 2)
    (heq : canonMod N (2 * x) = canonMod N (2 * y)) :
    x = y := by
  unfold canonMod at heq
  have hxlt : x < N := by omega
  have hylt : y < N := by omega
  have h2x_pos : 0 < (2 * x) % N := odd_nonzero_preserved N x hodd hx_pos hxlt
  have h2y_pos : 0 < (2 * y) % N := odd_nonzero_preserved N y hodd hy_pos hylt
  have h2x_lt : (2 * x) % N < N := Nat.mod_lt (2 * x) (by omega)
  have h2y_lt : (2 * y) % N < N := Nat.mod_lt (2 * y) (by omega)
  have hsubx : (N - (2 * x) % N) % N = N - (2 * x) % N := Nat.mod_eq_of_lt (by omega)
  have hsuby : (N - (2 * y) % N) % N = N - (2 * y) % N := Nat.mod_eq_of_lt (by omega)
  rw [hsubx, hsuby] at heq
  have hcases : (2 * x) % N = (2 * y) % N ∨ (2 * x) % N = N - (2 * y) % N := by omega
  rcases hcases with hsame | hneg
  · exact odd_doubleMod_injective N x y hodd hxlt hylt hsame
  · have hneg_y : doubleMod N (N - y) = N - (2 * y) % N := by
      unfold doubleMod
      have hmul : 2 * (N - y) + 2 * y = 2 * N := by omega
      have hsum : ((2 * (N - y)) % N + (2 * y) % N) % N = 0 := by
        rw [← Nat.add_mod, hmul]
        exact Nat.mod_eq_zero_of_dvd (Nat.dvd_mul_left N 2)
      have hny_lt : (2 * (N - y)) % N < N := Nat.mod_lt _ (by omega)
      rcases add_mod_eq_zero_of_lt N ((2 * (N - y)) % N) ((2 * y) % N) hny_lt h2y_lt hsum with h0 | hNsum
      · omega
      · omega
    have heq2 : doubleMod N x = doubleMod N (N - y) := hneg.trans hneg_y.symm
    have hxy := odd_doubleMod_injective N x (N - y) hodd hxlt (by omega) heq2
    omega

/-! ## Section 3: Uniform Cycle Length `L_2` & Exact Orbit-Partition Counting Theorem -/

/-- Projective doubling relation: `b = ± 2^t * a (mod N)`. -/
def ProjDoublesTo (N t a b : Nat) : Prop :=
  (2 ^ t * a) % N = b % N ∨ (2 ^ t * a + b) % N = 0

/-- Two nonzero residues lie on the same projective Lattes `f_2` orbit. -/
def SameLattesOrbit (N a b : Nat) : Prop :=
  ∃ t, ProjDoublesTo N t a b

theorem proj_period_if_pow2_one (N L x : Nat) (hL : 2 ^ L % N = 1) (hx : x < N) :
    iterDouble N L x = x := by
  unfold iterDouble
  rw [Nat.mul_mod, hL, Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hx]

theorem proj_period_if_pow2_neg_one (N L x : Nat) (hN : 1 < N)
    (hL : 2 ^ L % N = N - 1) (hx_pos : 0 < x) (hx_lt : x < N) :
    iterDouble N L x = N - x := by
  unfold iterDouble
  have hsum : (2 ^ L * x + x) % N = 0 := by
    have hfac : 2 ^ L * x + x = (2 ^ L + 1) * x := by grind
    rw [hfac, Nat.mul_mod, Nat.add_mod, hL]
    have hadd : (N - 1 + 1 % N) % N = 0 := by
      rw [Nat.mod_eq_of_lt hN]
      have : N - 1 + 1 = N := by omega
      rw [this, Nat.mod_self]
    rw [hadd, Nat.zero_mul, Nat.zero_mod]
  have hlt : (2 ^ L * x) % N < N := Nat.mod_lt _ (by omega)
  have hpos : (2 ^ L * x) % N ≠ 0 := by
    intro h0
    rw [Nat.add_mod, h0, Nat.zero_add, Nat.mod_mod, Nat.mod_eq_of_lt hx_lt] at hsum
    omega
  rw [Nat.add_mod, Nat.mod_eq_of_lt hx_lt] at hsum
  rcases add_mod_eq_zero_of_lt N ((2 ^ L * x) % N) x hlt hx_lt hsum with h0 | hNsum
  · omega
  · omega

theorem proj_canon_period_if_pow2_pm1 (N L x : Nat) (hN : 1 < N)
    (hL : 2 ^ L % N = 1 ∨ 2 ^ L % N = N - 1) (hx_pos : 0 < x) (hx_lt : x < N) :
    canonMod N (iterDouble N L x) = canonMod N x := by
  rcases hL with h1 | hm1
  · rw [proj_period_if_pow2_one N L x h1 hx_lt]
  · rw [proj_period_if_pow2_neg_one N L x hN hm1 hx_pos hx_lt, canonMod_neg N x hx_pos hx_lt]

/-- **Uniform Doubling-Period Equivalence (Plus Branch):** for coprime `k` (all nonzero `k`
    when `N` is prime!), `2^t * k ≡ k (mod N) ↔ 2^t ≡ 1 (mod N)`. -/
theorem uniform_period_plus_iff (N t k : Nat) (hN : 1 < N) (hcop : Nat.Coprime k N) :
    (2 ^ t * k) % N = k % N ↔ 2 ^ t % N = 1 := by
  constructor
  · intro heq
    have hpow : 1 ≤ 2 ^ t := Nat.one_le_pow t 2 (by decide)
    have hsub : (2 ^ t - 1) * k = 2 ^ t * k - k := by
      rw [Nat.sub_mul, Nat.one_mul]
    have hdvd_diff : N ∣ (2 ^ t - 1) * k := by
      rw [hsub]
      have hle : k ≤ 2 ^ t * k := Nat.le_mul_of_pos_left k (by omega)
      have hmod0 : (2 ^ t * k - k) % N = 0 := by
        have h1 : 2 ^ t * k = (2 ^ t * k - k) + k := by omega
        have h2 := congrArg (· % N) h1
        rw [heq, Nat.add_mod] at h2
        have hlt : (2 ^ t * k - k) % N < N := Nat.mod_lt _ (by omega)
        have hklt : k % N < N := Nat.mod_lt _ (by omega)
        exact add_mod_eq_right_of_lt N ((2 ^ t * k - k) % N) (k % N) hlt hklt h2.symm
      exact Nat.dvd_of_mod_eq_zero hmod0
    have hdvd : N ∣ 2 ^ t - 1 := hcop.symm.dvd_of_dvd_mul_right hdvd_diff
    obtain ⟨q, hq⟩ := hdvd
    have h2t : 2 ^ t = N * q + 1 := by omega
    rw [h2t, Nat.mul_add_mod, Nat.mod_eq_of_lt hN]
  · intro h1
    rw [Nat.mul_mod, h1, Nat.one_mul, Nat.mod_mod]

/-- **Uniform Doubling-Period Equivalence (Minus Branch):** for coprime `k`,
    `2^t * k + k ≡ 0 (mod N) ↔ 2^t ≡ N - 1 (mod N)`. -/
theorem uniform_period_minus_iff (N t k : Nat) (hN : 1 < N) (hcop : Nat.Coprime k N) :
    (2 ^ t * k + k) % N = 0 ↔ 2 ^ t % N = N - 1 := by
  constructor
  · intro h0
    have hfac : (2 ^ t + 1) * k = 2 ^ t * k + k := by grind
    rw [← hfac] at h0
    have hdvd : N ∣ 2 ^ t + 1 := hcop.symm.dvd_of_dvd_mul_right (Nat.dvd_of_mod_eq_zero h0)
    have hmod0 : (2 ^ t + 1) % N = 0 := Nat.mod_eq_zero_of_dvd hdvd
    rw [Nat.add_mod, Nat.mod_eq_of_lt hN] at hmod0
    have hlt : 2 ^ t % N < N := Nat.mod_lt _ (by omega)
    rcases add_mod_eq_zero_of_lt N (2 ^ t % N) 1 hlt hN hmod0 with h0 | hNsum
    · omega
    · omega
  · intro hm1
    have hfac : 2 ^ t * k + k = (2 ^ t + 1) * k := by grind
    rw [hfac, Nat.mul_mod, Nat.add_mod, hm1, Nat.mod_eq_of_lt hN]
    have hsum : N - 1 + 1 = N := by omega
    rw [hsum, Nat.mod_self, Nat.zero_mul, Nat.zero_mod]

/-- **Uniform Projective Cycle-Length Theorem:** every coprime `k` (all `0 < k < N` for prime `N`)
    returns to `±k` at the EXACT same exponents `t` as `k = 1`! -/
theorem uniform_proj_cycle_length_iff (N t k : Nat) (hN : 1 < N) (hcop : Nat.Coprime k N) :
    ProjDoublesTo N t k k ↔ (2 ^ t % N = 1 ∨ 2 ^ t % N = N - 1) := by
  unfold ProjDoublesTo
  rw [uniform_period_plus_iff N t k hN hcop, uniform_period_minus_iff N t k hN hcop]

theorem sameLattesOrbit_refl (N a : Nat) :
    SameLattesOrbit N a a :=
  ⟨0, Or.inl (by simp)⟩

theorem sameLattesOrbit_trans (N a b c : Nat)
    (hab : SameLattesOrbit N a b) (hbc : SameLattesOrbit N b c) :
    SameLattesOrbit N a c := by
  rcases hab with ⟨t1, h1⟩
  rcases hbc with ⟨t2, h2⟩
  refine ⟨t2 + t1, ?_⟩
  rcases h1 with h1p | h1m <;> rcases h2 with h2p | h2m
  · left
    rw [Nat.pow_add, Nat.mul_assoc, Nat.mul_mod, h1p, ← Nat.mul_mod, h2p]
  · right
    rw [Nat.pow_add, Nat.mul_assoc, Nat.add_mod, Nat.mul_mod, h1p, ← Nat.mul_mod, ← Nat.add_mod, h2m]
  · right
    have hmul : (2 ^ t2 * (2 ^ t1 * a + b)) % N = 0 := by
      rw [Nat.mul_mod, h1m, Nat.mul_zero, Nat.zero_mod]
    have hdist : 2 ^ t2 * (2 ^ t1 * a + b) = 2 ^ (t2 + t1) * a + 2 ^ t2 * b := by
      rw [Nat.pow_add]; grind
    rw [hdist, Nat.add_mod, h2p, ← Nat.add_mod] at hmul
    exact hmul
  · left
    have h1d : N ∣ 2 ^ t1 * a + b := Nat.dvd_of_mod_eq_zero h1m
    have hmul1 : N ∣ 2 ^ t2 * (2 ^ t1 * a + b) := Nat.dvd_mul_left_of_dvd h1d (2 ^ t2)
    have hadd : (2 ^ (t2 + t1) * a + 2 ^ t2 * b) % N = 0 := by
      have heq : 2 ^ (t2 + t1) * a + 2 ^ t2 * b = 2 ^ t2 * (2 ^ t1 * a + b) := by
        rw [Nat.pow_add]; grind
      rw [heq]
      exact Nat.mod_eq_zero_of_dvd hmul1
    by_cases h0 : N = 0
    · subst h0
      simp at h1m h2m ⊢
      omega
    · have hposN : 0 < N := Nat.pos_of_ne_zero h0
      rw [Nat.add_mod] at hadd h2m
      have hltA := Nat.mod_lt (2 ^ (t2 + t1) * a) hposN
      have hltB := Nat.mod_lt (2 ^ t2 * b) hposN
      have hltC := Nat.mod_lt c hposN
      have hAB := add_mod_eq_zero_of_lt N ((2 ^ (t2 + t1) * a) % N) ((2 ^ t2 * b) % N) hltA hltB hadd
      have hBC := add_mod_eq_zero_of_lt N ((2 ^ t2 * b) % N) (c % N) hltB hltC h2m
      omega

theorem sameLattesOrbit_symm_of_period (N L a b : Nat) (hN : 1 < N)
    (hL_pos : 0 < L) (hL : 2 ^ L % N = 1 ∨ 2 ^ L % N = N - 1)
    (hab : SameLattesOrbit N a b) :
    SameLattesOrbit N b a := by
  rcases hab with ⟨t, ht⟩
  let r := (L - t % L) % L
  have hsum_dvd : L ∣ (r + t) := by
    dsimp [r]
    have htmod_lt : t % L < L := Nat.mod_lt t hL_pos
    by_cases h0 : t % L = 0
    · rw [h0, Nat.sub_zero, Nat.mod_self, Nat.zero_add]
      exact Nat.dvd_of_mod_eq_zero h0
    · have hlt : L - t % L < L := by omega
      rw [Nat.mod_eq_of_lt hlt]
      have hmod : (L - t % L + t) % L = 0 := by
        rw [Nat.add_mod]
        have : (L - t % L) % L = L - t % L := Nat.mod_eq_of_lt hlt
        rw [this]
        have hadd : L - t % L + t % L = L := by omega
        rw [hadd, Nat.mod_self]
      exact Nat.dvd_of_mod_eq_zero hmod
  obtain ⟨q, hq⟩ := hsum_dvd
  have h2Lq : ∀ k, 2 ^ (L * k) % N = 1 ∨ 2 ^ (L * k) % N = N - 1 := by
    intro k
    induction k with
    | zero => left; simp [Nat.mod_eq_of_lt hN]
    | succ k ih =>
      rw [Nat.mul_succ, Nat.pow_add, Nat.mul_mod]
      rcases ih with ih1 | ihm1 <;> rcases hL with h1 | hm1
      · left; rw [ih1, h1, Nat.one_mul, Nat.mod_eq_of_lt hN]
      · right; rw [ih1, hm1, Nat.one_mul, Nat.mod_eq_of_lt (by omega)]
      · right; rw [ihm1, h1, Nat.mul_one, Nat.mod_eq_of_lt (by omega)]
      · left
        rw [ihm1, hm1]
        have hsq : (N - 1) * (N - 1) = N * (N - 2) + 1 := by
          cases N with
          | zero => omega
          | succ m =>
            cases m with
            | zero => omega
            | succ k2 => grind
        rw [hsq, Nat.mul_add_mod, Nat.mod_eq_of_lt hN]
  have hba_from : ProjDoublesTo N (r + t) a a := by
    rw [hq]
    rcases h2Lq q with h1 | hm1
    · left; rw [Nat.mul_mod, h1, Nat.one_mul, Nat.mod_mod]
    · right
      have hfac : 2 ^ (L * q) * a + a = (2 ^ (L * q) + 1) * a := by grind
      rw [hfac, Nat.mul_mod, Nat.add_mod, hm1, Nat.mod_eq_of_lt hN]
      have : N - 1 + 1 = N := by omega
      rw [this, Nat.mod_self, Nat.zero_mul, Nat.zero_mod]
  refine ⟨r, ?_⟩
  rcases ht with hp | hm
  · rcases hba_from with h1 | h2
    · left
      rw [Nat.pow_add, Nat.mul_assoc, Nat.mul_mod, hp, ← Nat.mul_mod] at h1
      exact h1
    · right
      rw [Nat.pow_add, Nat.mul_assoc, Nat.add_mod, Nat.mul_mod, hp, ← Nat.mul_mod, ← Nat.add_mod] at h2
      exact h2
  · have hmul : (2 ^ r * (2 ^ t * a + b)) % N = 0 := by
      rw [Nat.mul_mod, hm, Nat.mul_zero, Nat.zero_mod]
    have hdist : 2 ^ r * (2 ^ t * a + b) = 2 ^ (r + t) * a + 2 ^ r * b := by
      rw [Nat.pow_add]; grind
    rw [hdist] at hmul
    rcases hba_from with h1 | h2
    · right
      rw [Nat.add_mod, h1] at hmul
      rw [Nat.add_mod, Nat.add_comm]
      exact hmul
    · left
      rw [Nat.add_mod] at hmul h2
      have hposN : 0 < N := by omega
      have hA := Nat.mod_lt (2 ^ (r + t) * a) hposN
      have hB := Nat.mod_lt (2 ^ r * b) hposN
      have hC := Nat.mod_lt a hposN
      have hAB := add_mod_eq_zero_of_lt N ((2 ^ (r + t) * a) % N) ((2 ^ r * b) % N) hA hB hmul
      have hAC := add_mod_eq_zero_of_lt N ((2 ^ (r + t) * a) % N) (a % N) hA hC h2
      omega

/-- **Exact Orbit-Partition Counting Theorem:** `(N - 1) / 2 = num_orbits * L_2` implies
    exact total scalar count `2 * num_orbits * L_2 = N - 1` for odd `N`. -/
theorem orbit_partition_scalar_count (N numOrbits L2 : Nat) (hodd : N % 2 = 1)
    (hpart : numOrbits * L2 = (N - 1) / 2) :
    2 * numOrbits * L2 = N - 1 := by
  have h2 : 2 * ((N - 1) / 2) = N - 1 := by omega
  calc 2 * numOrbits * L2 = 2 * (numOrbits * L2) := by grind
    _ = 2 * ((N - 1) / 2) := by rw [hpart]
    _ = N - 1 := h2

/-- Cold hit numerator `2 * L_2` vs total nonzero scalars `N - 1`: hit ratio is `1 / num_orbits`. -/
theorem cold_hit_ratio_eq_inv_num_orbits (N numOrbits L2 : Nat) (hodd : N % 2 = 1)
    (hpart : numOrbits * L2 = (N - 1) / 2) :
    numOrbits * (2 * L2) = N - 1 := by
  have h := orbit_partition_scalar_count N numOrbits L2 hodd hpart
  grind

/-- Small `L_2` creates strictly more disjoint orbits (`num_orbits >= bound`). -/
theorem small_L2_forces_many_disjoint_orbits (N numOrbits L2 bound : Nat) (hodd : N % 2 = 1)
    (hL2 : 0 < L2) (hpart : numOrbits * L2 = (N - 1) / 2)
    (hsmall : 2 * L2 * bound ≤ N - 1) :
    bound ≤ numOrbits := by
  have h1 : 2 * (bound * L2) ≤ 2 * (numOrbits * L2) := by
    have heq := orbit_partition_scalar_count N numOrbits L2 hodd hpart
    have ha : 2 * (bound * L2) = 2 * L2 * bound := by grind
    have hb : 2 * (numOrbits * L2) = 2 * numOrbits * L2 := by grind
    omega
  have h2 : bound * L2 ≤ numOrbits * L2 := by omega
  exact Nat.le_of_mul_le_mul_right h2 hL2

/-- Smaller `L_2` strictly reduces cold on-orbit hit count `2 * L_2` relative to `N - 1`. -/
theorem smaller_L2_strictly_fewer_cold_hits (L2_small L2_large : Nat) (hlt : L2_small < L2_large) :
    2 * L2_small < 2 * L2_large := by
  omega

/-- Zero cold shortcut: if `num_orbits >= 2`, at least half of all nonzero targets miss `G`'s orbit. -/
theorem cold_miss_majority_of_disjoint_orbits (N numOrbits L2 : Nat) (hodd : N % 2 = 1)
    (hpart : numOrbits * L2 = (N - 1) / 2) (hge2 : 2 ≤ numOrbits) :
    (N - 1) - 2 * L2 ≥ 2 * L2 := by
  have h1 : numOrbits * (2 * L2) = N - 1 := cold_hit_ratio_eq_inv_num_orbits N numOrbits L2 hodd hpart
  have h2 : 2 * (2 * L2) ≤ numOrbits * (2 * L2) := Nat.mul_le_mul_right (2 * L2) hge2
  omega

theorem mersenne_13_exact_L2 : 2 ^ 13 % 8191 = 1 := by decide
theorem mersenne_13_exact_orbits : 315 * 13 = (8191 - 1) / 2 := by decide
theorem fermat_16_exact_L2 : 2 ^ 16 % 65537 = 65536 := by decide
theorem fermat_16_exact_orbits : 2048 * 16 = (65537 - 1) / 2 := by decide
theorem mersenne_17_exact_L2 : 2 ^ 17 % 131071 = 1 := by decide
theorem mersenne_17_exact_orbits : 3855 * 17 = (131071 - 1) / 2 := by decide
theorem mersenne_19_exact_L2 : 2 ^ 19 % 524287 = 1 := by decide
theorem mersenne_19_exact_orbits : 13797 * 19 = (524287 - 1) / 2 := by decide
theorem factor_20b_exact_L2 : 2 ^ 33 % 599479 = 1 := by decide
theorem factor_20b_exact_orbits : 9083 * 33 = (599479 - 1) / 2 := by decide

/-! ## Section 4: Quadratic-Twist Parity Conservation & Even-Order Exact `e`-Depth Preperiodic Trees -/

/-- **Quadratic-Twist Parity Conservation Theorem:** `#E + #E' = 2(p + 1)` forces `#E` and `#E'`
    to share exact parity; prime (odd) `#E` forces `#E'` to ALSO be odd! -/
theorem quadratic_twist_odd_of_prime_order (p nE nTwist : Nat)
    (hsum : nE + nTwist = 2 * (p + 1)) (hodd : nE % 2 = 1) :
    nTwist % 2 = 1 := by
  omega

theorem quadratic_twist_even_iff_curve_even (p nE nTwist : Nat)
    (hsum : nE + nTwist = 2 * (p + 1)) :
    nTwist % 2 = 0 ↔ nE % 2 = 0 := by
  omega

theorem quadratic_twist_both_odd_zero_tail_p1 (p nE nTwist : Nat)
    (hsum : nE + nTwist = 2 * (p + 1)) (hodd : nE % 2 = 1) :
    nE % 2 = 1 ∧ nTwist % 2 = 1 :=
  ⟨hodd, quadratic_twist_odd_of_prime_order p nE nTwist hsum hodd⟩

/-- **Even-Order 2-to-1 Preimage Merge Theorem:** for even order `M = 2 * h`, distinct points
    `x` and `x + h` collide under `doubleMod M` (impossible on odd/prime `N`!). -/
theorem even_doubleMod_merge (h x : Nat) :
    doubleMod (2 * h) x = doubleMod (2 * h) (x + h) := by
  unfold doubleMod
  have h1 : 2 * (x + h) = 2 * x + 2 * h := by omega
  rw [h1, Nat.add_mod_right]

theorem even_doubleMod_merge_distinct (h x : Nat) (hh : 0 < h) (hx : x < h) :
    x ≠ x + h ∧ x < 2 * h ∧ x + h < 2 * h := by
  omega

theorem even_two_torsion_reaches_zero_in_one_step (h : Nat) :
    doubleMod (2 * h) h = 0 := by
  unfold doubleMod
  exact Nat.mod_self (2 * h)

/-- **Even-Order Exact `e`-Depth Preperiodic Tail Theorem (Upper Bound):**
    In `Z / (2^e * m) Z`, the element `m` of exact order `2^e` reaches `0` in `e` doubling steps. -/
theorem even_order_2pow_reaches_zero_at_e (e m : Nat) :
    iterDouble (2 ^ e * m) e m = 0 := by
  unfold iterDouble
  exact Nat.mod_self (2 ^ e * m)

/-- **Even-Order Exact `e`-Depth Preperiodic Tail Theorem (Strict Lower Bound):**
    For every `t < e`, `iterDouble (2^e * m) t m != 0` when `m > 0`, so exact tail depth `mu == e`! -/
theorem even_order_2pow_nonzero_before_e (e t m : Nat) (hm : 0 < m) (hlt : t < e) :
    iterDouble (2 ^ e * m) t m ≠ 0 := by
  unfold iterDouble
  have hpow_lt : 2 ^ t < 2 ^ e := Nat.pow_lt_pow_right (by decide) hlt
  have hmul_lt : 2 ^ t * m < 2 ^ e * m := Nat.mul_lt_mul_of_pos_right hpow_lt hm
  have hpos : 0 < 2 ^ t * m := Nat.mul_pos (Nat.pow_pos (by decide)) hm
  rw [Nat.mod_eq_of_lt hmul_lt]
  omega

/-- Combined exact `e`-depth preperiodic tree certificate: reaches `0` at step `e` and not earlier. -/
theorem even_order_exact_tail_depth_e (e m : Nat) (hm : 0 < m) :
    iterDouble (2 ^ e * m) e m = 0 ∧
    ∀ t, t < e → iterDouble (2 ^ e * m) t m ≠ 0 :=
  ⟨even_order_2pow_reaches_zero_at_e e m,
   fun t hlt => even_order_2pow_nonzero_before_e e t m hm hlt⟩

/-- **Exact `2`-Valuation Tail Theorem:** an element `2^r * u` (`r < e`, `u` odd) enters the
    odd-order periodic subgroup `2^e * Z / (2^e * m) Z` in exact `e - r` doubling steps! -/
theorem even_order_valuation_enters_periodic_at_e_sub_r (e r u : Nat) (hr : r ≤ e) :
    2 ^ e ∣ 2 ^ (e - r) * (2 ^ r * u) := by
  have h1 : 2 ^ (e - r) * (2 ^ r * u) = 2 ^ e * u := by
    rw [← Nat.mul_assoc, ← Nat.pow_add, Nat.sub_add_cancel hr]
  rw [h1]
  exact Nat.dvd_mul_right (2 ^ e) u

theorem even_order_valuation_not_periodic_before_e_sub_r (e r t u : Nat)
    (hu_odd : u % 2 = 1) (ht : t + r < e) :
    ¬ (2 ^ e ∣ 2 ^ t * (2 ^ r * u)) := by
  intro hdvd
  have h1 : 2 ^ t * (2 ^ r * u) = 2 ^ (t + r) * u := by
    rw [← Nat.mul_assoc, ← Nat.pow_add]
  rw [h1] at hdvd
  have hsplit : 2 ^ e = 2 ^ (t + r) * 2 ^ (e - (t + r)) := by
    rw [← Nat.pow_add, Nat.add_sub_of_le (by omega)]
  rw [hsplit] at hdvd
  have h2pos : 0 < 2 ^ (t + r) := Nat.pow_pos (by decide)
  have hdvd_u : 2 ^ (e - (t + r)) ∣ u := (Nat.mul_dvd_mul_iff_left h2pos).mp hdvd
  have h2dvd : 2 ∣ 2 ^ (e - (t + r)) := by
    have hsucc : e - (t + r) = (e - (t + r) - 1) + 1 := by omega
    have hexp : 2 ^ (e - (t + r)) = 2 * 2 ^ (e - (t + r) - 1) := by
      calc 2 ^ (e - (t + r)) = 2 ^ ((e - (t + r) - 1) + 1) := by rw [← hsucc]
        _ = 2 * 2 ^ (e - (t + r) - 1) := Nat.pow_succ'
    rw [hexp]
    exact Nat.dvd_mul_right 2 _
  have h2u : 2 ∣ u := Nat.dvd_trans h2dvd hdvd_u
  omega

/-- Exact periodic vs preperiodic tail sizing in `Z / (2^e * m) Z` (`m` odd). -/
theorem even_group_tail_count (e m : Nat) :
    2 ^ e * m - m = (2 ^ e - 1) * m := by
  rw [Nat.sub_mul, Nat.one_mul]

theorem even_group_periodic_plus_tail (e m : Nat) :
    m + (2 ^ e - 1) * m = 2 ^ e * m := by
  have h1 : 1 ≤ 2 ^ e := Nat.one_le_pow e 2 (by decide)
  rw [Nat.sub_mul, Nat.one_mul]
  have hle : m ≤ 2 ^ e * m := Nat.le_mul_of_pos_left m (by omega)
  omega

theorem even_group_tail_positive_of_e_pos (e m : Nat) (he : 0 < e) (hm : 0 < m) :
    0 < (2 ^ e - 1) * m := by
  have hpow : 2 ≤ 2 ^ e := by
    have : 2 ^ 1 ≤ 2 ^ e := Nat.pow_le_pow_right (by decide) he
    simpa using this
  exact Nat.mul_pos (by omega) hm

theorem even_group_x_coord_count (e m : Nat) (hm_odd : m % 2 = 1) (he : 0 < e) :
    2 ^ e * ((m - 1) / 2) + 2 ^ (e - 1) = (2 ^ e * m) / 2 := by
  have heq_e : e = (e - 1) + 1 := by omega
  have h2e : 2 ^ e = 2 * 2 ^ (e - 1) := by
    calc 2 ^ e = 2 ^ ((e - 1) + 1) := by rw [← heq_e]
      _ = 2 * 2 ^ (e - 1) := Nat.pow_succ'
  rw [h2e]
  have h1 : 2 * 2 ^ (e - 1) * ((m - 1) / 2) = 2 ^ (e - 1) * (m - 1) := by
    have : 2 * ((m - 1) / 2) = m - 1 := by omega
    calc 2 * 2 ^ (e - 1) * ((m - 1) / 2)
        = 2 ^ (e - 1) * (2 * ((m - 1) / 2)) := by grind
      _ = 2 ^ (e - 1) * (m - 1) := by rw [this]
  rw [h1]
  have h2 : 2 ^ (e - 1) * (m - 1) + 2 ^ (e - 1) = 2 ^ (e - 1) * m := by
    cases m with
    | zero => omega
    | succ k => simp [Nat.mul_succ]
  rw [h2]
  have h3 : (2 * 2 ^ (e - 1) * m) / 2 = 2 ^ (e - 1) * m := by
    have : 2 * 2 ^ (e - 1) * m = 2 * (2 ^ (e - 1) * m) := by grind
    rw [this, Nat.mul_div_cancel_left _ (by decide)]
  rw [h3]

theorem even_tail_fraction_ge_half (e m : Nat) (he : 0 < e) :
    2 * ((2 ^ e - 1) * m) ≥ 2 ^ e * m := by
  have hpow : 2 ≤ 2 ^ e := by
    have : 2 ^ 1 ≤ 2 ^ e := Nat.pow_le_pow_right (by decide) he
    simpa using this
  rw [Nat.sub_mul, Nat.one_mul]
  have hle : m ≤ 2 ^ e * m := Nat.le_mul_of_pos_left m (by omega)
  have h2m : 2 * m ≤ 2 ^ e * m := Nat.mul_le_mul_right m hpow
  omega

/-! ## Section 5: Bijection Non-Collision & Lattes-Mixed Pollard Walk Overhead Bounds -/

/-- Any injective step function has ZERO distinct-point collisions. -/
theorem injective_step_zero_collisions {α : Type} (f : α → α)
    (hinj : ∀ x y, f x = f y → x = y) :
    ∀ x y, x ≠ y → f x ≠ f y := by
  intro x y hne hfeq
  exact hne (hinj x y hfeq)

/-- Iterates of an injective step function are injective (zero trajectory merges!). -/
theorem injective_iterate_zero_merges {α : Type} (f : α → α)
    (hinj : ∀ x y, f x = f y → x = y) (t : Nat) :
    ∀ x y, iterateN f t x = iterateN f t y → x = y := by
  induction t with
  | zero => intro x y h; exact h
  | succ t ih =>
    intro x y h
    simp only [iterateN] at h
    exact ih x y (hinj _ _ h)

/-- Pure Lattes doubling on odd `N` has zero distinct-point merges at any step depth `t`. -/
theorem pure_lattes_zero_trajectory_merges (N t x y : Nat) (hodd : N % 2 = 1)
    (hx : x < N) (hy : y < N) (hne : x ≠ y) :
    iterDouble N t x ≠ iterDouble N t y := by
  intro heq
  exact hne (odd_iterDouble_injective N t x y hodd hx hy heq)

/-- Pure Lattes trajectory starting at `x` cannot enter a rho-tail merge (`f^{t1}(x) = f^{t2}(x)`
    with `t1 > 0` forces `f^{t1-1}(x) = f^{t2-1}(x)`). -/
theorem pure_lattes_no_rho_tail_entry (N t1 t2 x : Nat) (hodd : N % 2 = 1)
    (h1 : 0 < t1) (h2 : 0 < t2)
    (heq : iterDouble N t1 x = iterDouble N t2 x) :
    iterDouble N (t1 - 1) x = iterDouble N (t2 - 1) x := by
  have hN : 0 < N := by omega
  have ht1 : t1 = (t1 - 1) + 1 := by omega
  have ht2 : t2 = (t2 - 1) + 1 := by omega
  rw [ht1, ht2, iterDouble_succ, iterDouble_succ] at heq
  exact odd_doubleMod_injective N _ _ hodd (iterDouble_lt N (t1 - 1) x hN)
    (iterDouble_lt N (t2 - 1) x hN) heq

/-- **Mixed-Walk Field-Multiplication Overhead Theorem:** replacing `n_lat > 0` additive steps
    (cost `c_add`) with Lattes doubling steps (cost `c_lat > c_add`) strictly increases total
    field multiplications at matched step count. -/
theorem mixed_walk_strict_fmul_overhead (n_add n_lat c_add c_lat : Nat)
    (hn_lat : 0 < n_lat) (hcost : c_add < c_lat) :
    (n_add + n_lat) * c_add < n_add * c_add + n_lat * c_lat := by
  rw [Nat.add_mul]
  have hlt : n_lat * c_add < n_lat * c_lat := Nat.mul_lt_mul_of_pos_left hcost hn_lat
  omega

/-- Exact excess field multiplications of a Lattes-mixed walk over pure additive rho. -/
theorem mixed_walk_exact_fmul_excess (n_add n_lat c_add c_lat : Nat) (hle : c_add ≤ c_lat) :
    (n_add * c_add + n_lat * c_lat) - (n_add + n_lat) * c_add = n_lat * (c_lat - c_add) := by
  rw [Nat.add_mul, Nat.mul_sub]
  have h1 : n_lat * c_add ≤ n_lat * c_lat := Nat.mul_le_mul_left n_lat hle
  omega

/-- Concrete affine cost instantiation: pure additive (`3` mul/sqr) vs Lattes `f_2`+`y` (`10` mul/sqr). -/
theorem lattes_mixed_concrete_overhead_10_vs_3 (n_add n_lat : Nat) (hn_lat : 0 < n_lat) :
    (n_add + n_lat) * 3 < n_add * 3 + n_lat * 10 :=
  mixed_walk_strict_fmul_overhead n_add n_lat 3 10 hn_lat (by decide)

/-- Concrete affine cost instantiation: pure additive (`3` mul/sqr) vs optimal tangent dbl (`4` mul/sqr). -/
theorem tangent_mixed_concrete_overhead_4_vs_3 (n_add n_lat : Nat) (hn_lat : 0 < n_lat) :
    (n_add + n_lat) * 3 < n_add * 3 + n_lat * 4 :=
  mixed_walk_strict_fmul_overhead n_add n_lat 3 4 hn_lat (by decide)

/-- At `4/16` (`1/4`) Lattes doubling branches (`3 * n_lat` additive + `n_lat` Lattes),
    the `fmul+fsqr` ratio is exact `19 / 12 > 3 / 2` (`+58.3%`). -/
theorem lattes_quarter_branch_exact_ratio (k : Nat) :
    (3 * k) * 3 + k * 10 = 19 * k ∧ (4 * k) * 3 = 12 * k := by
  omega

/-- At `4/16` (`1/4`) tangent doubling branches, the `fmul+fsqr` ratio is exact `13 / 12` (`+8.3%`). -/
theorem tangent_quarter_branch_exact_ratio (k : Nat) :
    (3 * k) * 3 + k * 4 = 13 * k ∧ (4 * k) * 3 = 12 * k := by
  omega

/-- Monotonicity of work when mixed walk has both higher step count and higher per-step cost. -/
theorem mixed_walk_double_penalty (steps_std steps_mix c_std c_mix : Nat)
    (hsteps : steps_std ≤ steps_mix) (hcost : c_std < c_mix) (hpos : 0 < steps_mix) :
    steps_std * c_std < steps_mix * c_mix := by
  have h1 : steps_std * c_std ≤ steps_mix * c_std := Nat.mul_le_mul_right c_std hsteps
  have h2 : steps_mix * c_std < steps_mix * c_mix := Nat.mul_lt_mul_of_pos_left hcost hpos
  omega

/-- `<-1>`-quotient size relation for odd prime `N`: `2 * ((N - 1) / 2) = N - 1`. -/
theorem neg_quotient_size_odd (N : Nat) (hodd : N % 2 = 1) :
    2 * ((N - 1) / 2) = N - 1 := by
  omega

end LattesMapArithmeticDynamics
