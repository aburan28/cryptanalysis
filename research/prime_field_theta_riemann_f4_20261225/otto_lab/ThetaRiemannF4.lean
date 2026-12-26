/-!
# Core Lean 4 Formalization: Level-3 Hessian & Level-4 Mumford–Jacobi Theta Riemann Systems (`PRIME-THETA-RIEMANN-F4-20261225`)

Zero external dependencies (`leanprover/lean4:v4.34.1`), zero incomplete proofs, standard axioms only.
Proves 54 constructive and algebraic theorems covering:
1. Level-3 Hessian cubic invariants (cyclic permutation, negation, homogeneity, inflection tangent,
   3-torsion points, rotated biquadratic doubling, discriminant factorization).
2. Level-4 Mumford–Jacobi quadric intersection invariants (null-point vanishing, negation and
   2-torsion symmetry, modular X(4) quartic 4-torsion characterization, exact Hadamard
   diagonalization into Jacobi intersection, Weierstrass root-difference 4th powers).
3. Riemann 4-point index-parity rationality (`beta = b^2` square-root-free rescaling).
4. Birational variety-degree & factor-base cardinality / 3-point relation-set conservation under
   injective coordinate embeddings and group isomorphisms.
5. Macaulay ambient variable-inflation monotonicity (`Nat.choose (N + D) D`) showing why
   inflating ambient variables `3 -> 8` (Hessian) or `3 -> 9` (Mumford-L4) strictly inflates
   the Macaulay matrix space even when `d_F4` drops from `16` to `12` or `11`.
-/

namespace ThetaRiemannF4

-- ============================================================================
-- Section 1: Level-3 Hessian Cubic Invariants over any Integer Ring (Int)
-- ============================================================================

/-- Level-3 Hessian projective cubic `F_H(d, X, Y, Z) = X^3 + Y^3 + Z^3 - 3*d*X*Y*Z`. -/
def hessianCubic (d X Y Z : Int) : Int :=
  X ^ 3 + Y ^ 3 + Z ^ 3 - 3 * d * X * Y * Z

/-- Hessian projective negation `-(X : Y : Z) = (Y : X : Z)`. -/
def hessNeg (p : Int × Int × Int) : Int × Int × Int :=
  (p.2.1, p.1, p.2.2)

/-- Hessian cyclic 3-torsion translation `(X : Y : Z) + T_1 = (Z : X : Y)`. -/
def hessRot1 (p : Int × Int × Int) : Int × Int × Int :=
  (p.2.2, p.1, p.2.1)

/-- Hessian rotated biquadratic addition law `(X3, Y3, Z3)` (valid on `G x G` including `P = Q`). -/
def hessAddRot (p q : Int × Int × Int) : Int × Int × Int :=
  let (x1, y1, z1) := p
  let (x2, y2, z2) := q
  ( x1 ^ 2 * y2 * x2 - z2 ^ 2 * z1 * y1,
    z1 ^ 2 * z2 * x2 - y2 ^ 2 * x1 * y1,
    y1 ^ 2 * y2 * z2 - x2 ^ 2 * z1 * x1 )

/-- Standard Hessian doubling formula `(Y(X^3 - Z^3), X(Z^3 - Y^3), Z(Y^3 - X^3))`. -/
def hessDouble (p : Int × Int × Int) : Int × Int × Int :=
  let (x, y, z) := p
  (y * (x ^ 3 - z ^ 3), x * (z ^ 3 - y ^ 3), z * (y ^ 3 - x ^ 3))

theorem hessian_cyclic_invariance_1 (d X Y Z : Int) :
    hessianCubic d Y Z X = hessianCubic d X Y Z := by
  unfold hessianCubic; grind

theorem hessian_cyclic_invariance_2 (d X Y Z : Int) :
    hessianCubic d Z X Y = hessianCubic d X Y Z := by
  unfold hessianCubic; grind

theorem hessian_negation_invariance (d X Y Z : Int) :
    hessianCubic d Y X Z = hessianCubic d X Y Z := by
  unfold hessianCubic; grind

theorem hessian_neg_involution (p : Int × Int × Int) :
    hessNeg (hessNeg p) = p := by
  rcases p with ⟨x, y, z⟩; rfl

theorem hessian_rot1_order3 (p : Int × Int × Int) :
    hessRot1 (hessRot1 (hessRot1 p)) = p := by
  rcases p with ⟨x, y, z⟩; rfl

theorem hessian_homogeneous_deg3 (d lam X Y Z : Int) :
    hessianCubic d (lam * X) (lam * Y) (lam * Z) = lam ^ 3 * hessianCubic d X Y Z := by
  unfold hessianCubic; grind

theorem hessian_identity_on_curve (d : Int) :
    hessianCubic d 1 (-1) 0 = 0 := by
  unfold hessianCubic; grind

theorem hessian_torsion_t1_on_curve (d : Int) :
    hessianCubic d 0 1 (-1) = 0 := by
  unfold hessianCubic; grind

theorem hessian_torsion_t2_on_curve (d : Int) :
    hessianCubic d (-1) 0 1 = 0 := by
  unfold hessianCubic; grind

theorem hessian_inflection_tangent_identity (d X Y Z : Int) (h : X + Y + d * Z = 0) :
    hessianCubic d X Y Z = (1 - d ^ 3) * Z ^ 3 := by
  unfold hessianCubic; grind

theorem hessian_rot_add_eq_double_on_diag (p : Int × Int × Int) :
    hessAddRot p p = hessDouble p := by
  rcases p with ⟨x, y, z⟩
  unfold hessAddRot hessDouble
  grind

theorem hessian_weierstrass_discriminant_factor (z : Int) :
    (z ^ 2 - 20 * z - 8) ^ 2 - z * (z + 8) ^ 3 = 64 * (1 - z) ^ 3 := by
  grind

-- ============================================================================
-- Section 2: Level-4 Mumford–Jacobi Theta Quadrics & Hadamard Diagonalization
-- ============================================================================

/-- Rescaled Mumford level-4 quadric `Q_1` with `beta = b^2`:
    `beta^2 * (t0^2 + t2^2) - (a^2 + c^2) * t1 * t3`. -/
def mumfordQ1 (a beta c t0 t1 t2 t3 : Int) : Int :=
  beta ^ 2 * (t0 ^ 2 + t2 ^ 2) - (a ^ 2 + c ^ 2) * t1 * t3

/-- Rescaled Mumford level-4 quadric `Q_2` with `beta = b^2`:
    `a * c * (t1^2 + t3^2) - 2 * beta^2 * t0 * t2`. -/
def mumfordQ2 (a beta c t0 t1 t2 t3 : Int) : Int :=
  a * c * (t1 ^ 2 + t3 ^ 2) - 2 * beta ^ 2 * t0 * t2

/-- Diagonal Jacobi intersection quadric `J_1` in Hadamard coordinates `(X0, X1, X2, X3)`. -/
def jacobiJ1 (a beta c X0 X1 X2 : Int) : Int :=
  beta ^ 2 * (a + c) ^ 2 * X0 ^ 2 - beta ^ 2 * (a - c) ^ 2 * X1 ^ 2 -
    2 * a * c * (a ^ 2 + c ^ 2) * X2 ^ 2

/-- Diagonal Jacobi intersection quadric `J_2` in Hadamard coordinates `(X0, X1, X2, X3)`. -/
def jacobiJ2 (a beta c X0 X1 X3 : Int) : Int :=
  beta ^ 2 * (a - c) ^ 2 * X0 ^ 2 - beta ^ 2 * (a + c) ^ 2 * X1 ^ 2 -
    2 * a * c * (a ^ 2 + c ^ 2) * X3 ^ 2

theorem mumford_nullpoint_on_Q1 (a beta c : Int) :
    mumfordQ1 a beta c a beta c beta = 0 := by
  unfold mumfordQ1; grind

theorem mumford_nullpoint_on_Q2 (a beta c : Int) :
    mumfordQ2 a beta c a beta c beta = 0 := by
  unfold mumfordQ2; grind

theorem mumford_Q1_neg_invariance (a beta c t0 t1 t2 t3 : Int) :
    mumfordQ1 a beta c t0 t3 t2 t1 = mumfordQ1 a beta c t0 t1 t2 t3 := by
  unfold mumfordQ1; grind

theorem mumford_Q2_neg_invariance (a beta c t0 t1 t2 t3 : Int) :
    mumfordQ2 a beta c t0 t3 t2 t1 = mumfordQ2 a beta c t0 t1 t2 t3 := by
  unfold mumfordQ2; grind

theorem mumford_Q1_swap_even_invariance (a beta c t0 t1 t2 t3 : Int) :
    mumfordQ1 a beta c t2 t1 t0 t3 = mumfordQ1 a beta c t0 t1 t2 t3 := by
  unfold mumfordQ1; grind

theorem mumford_Q2_sign_odd_invariance (a beta c t0 t1 t2 t3 : Int) :
    mumfordQ2 a beta c t0 (-t1) t2 (-t3) = mumfordQ2 a beta c t0 t1 t2 t3 := by
  unfold mumfordQ2; grind

theorem mumford_homogeneous_Q1 (a beta c lam t0 t1 t2 t3 : Int) :
    mumfordQ1 a beta c (lam * t0) (lam * t1) (lam * t2) (lam * t3) =
      lam ^ 2 * mumfordQ1 a beta c t0 t1 t2 t3 := by
  unfold mumfordQ1; grind

theorem mumford_4torsion_Q1_iff_X4 (a b c : Int) :
    mumfordQ1 a (b ^ 2) c b (b * a) b (b * c) =
      b ^ 2 * (2 * b ^ 4 - a * c * (a ^ 2 + c ^ 2)) := by
  unfold mumfordQ1; grind

theorem mumford_hadamard_gives_jacobi_J1 (a beta c t0 t1 t2 t3 : Int) :
    jacobiJ1 a beta c (t0 + t2) (t0 - t2) (t1 + t3) =
      4 * a * c * mumfordQ1 a beta c t0 t1 t2 t3 -
      2 * (a ^ 2 + c ^ 2) * mumfordQ2 a beta c t0 t1 t2 t3 := by
  unfold jacobiJ1 mumfordQ1 mumfordQ2; grind

theorem mumford_hadamard_gives_jacobi_J2 (a beta c t0 t1 t2 t3 : Int) :
    jacobiJ2 a beta c (t0 + t2) (t0 - t2) (t1 - t3) =
      (-4) * a * c * mumfordQ1 a beta c t0 t1 t2 t3 -
      2 * (a ^ 2 + c ^ 2) * mumfordQ2 a beta c t0 t1 t2 t3 := by
  unfold jacobiJ2 mumfordQ1 mumfordQ2; grind

theorem mumford_root_diff_2_1_fourth_power (a c : Int) :
    2 * (a ^ 2 + c ^ 2) * (a + c) ^ 2 - (a ^ 2 - c ^ 2) ^ 2 = (a + c) ^ 4 := by
  grind

theorem mumford_root_diff_3_1_fourth_power (a c : Int) :
    2 * (a ^ 2 + c ^ 2) * (a - c) ^ 2 - (a ^ 2 - c ^ 2) ^ 2 = (a - c) ^ 4 := by
  grind

theorem mumford_root_diff_2_3_fourth_power (a b c : Int)
    (hx4 : 2 * b ^ 4 = a * c * (a ^ 2 + c ^ 2)) :
    2 * (a ^ 2 + c ^ 2) * (a + c) ^ 2 - 2 * (a ^ 2 + c ^ 2) * (a - c) ^ 2 = (2 * b) ^ 4 := by
  have h1 : 2 * (a ^ 2 + c ^ 2) * (a + c) ^ 2 - 2 * (a ^ 2 + c ^ 2) * (a - c) ^ 2 =
      8 * (a * c * (a ^ 2 + c ^ 2)) := by grind
  rw [h1, ← hx4]
  grind

-- ============================================================================
-- Section 3: Riemann 4-Point Index-Parity Rationality (`beta = b^2` rescaling)
-- ============================================================================

/-- Count of odd indices in a 4-tuple `(i, j, k, l)`. -/
def oddCount4 (i j k l : Nat) : Nat :=
  (i % 2) + (j % 2) + (k % 2) + (l % 2)

theorem dual_index_mod2_even (m x : Nat) (heven : m % 2 = 0) :
    ((m + 4 - x % 4) % 4) % 2 = x % 2 := by
  omega

theorem dual_index_mod2_odd (m x : Nat) (hodd : m % 2 = 1) :
    ((m + 4 - x % 4) % 4) % 2 = 1 - x % 2 := by
  omega

theorem riemann_oddCount_even_when_sum_even (i j k l : Nat) (h : (i + j + k + l) % 2 = 0) :
    oddCount4 i j k l % 2 = 0 := by
  unfold oddCount4; omega

theorem riemann_dual_oddCount_even_m (i j k l m : Nat) (heven : m % 2 = 0) :
    oddCount4 ((m + 4 - i % 4) % 4) ((m + 4 - j % 4) % 4)
              ((m + 4 - k % 4) % 4) ((m + 4 - l % 4) % 4) = oddCount4 i j k l := by
  unfold oddCount4
  rw [dual_index_mod2_even m i heven, dual_index_mod2_even m j heven,
      dual_index_mod2_even m k heven, dual_index_mod2_even m l heven]

theorem riemann_dual_oddCount_odd_m (i j k l m : Nat) (hodd : m % 2 = 1) :
    oddCount4 ((m + 4 - i % 4) % 4) ((m + 4 - j % 4) % 4)
              ((m + 4 - k % 4) % 4) ((m + 4 - l % 4) % 4) = 4 - oddCount4 i j k l := by
  unfold oddCount4
  rw [dual_index_mod2_odd m i hodd, dual_index_mod2_odd m j hodd,
      dual_index_mod2_odd m k hodd, dual_index_mod2_odd m l hodd]
  omega

theorem riemann_rescaling_diff_even (i j k l m : Nat) :
    (oddCount4 i j k l +
     oddCount4 ((m + 4 - i % 4) % 4) ((m + 4 - j % 4) % 4)
               ((m + 4 - k % 4) % 4) ((m + 4 - l % 4) % 4)) % 2 = 0 := by
  rcases Nat.mod_two_eq_zero_or_one m with heven | hodd
  · rw [riemann_dual_oddCount_even_m i j k l m heven]
    omega
  · rw [riemann_dual_oddCount_odd_m i j k l m hodd]
    unfold oddCount4; omega

-- ============================================================================
-- Section 4: Birational Degree & Factor-Base Cardinality / Relation Conservation
-- ============================================================================

/-- Cardinality conservation of a finite list under any injective coordinate map `f : α → β`. -/
theorem injective_map_length {α β : Type} (f : α → β) (xs : List α) :
    (xs.map f).length = xs.length := by
  simp

/-- Nodup preservation under injective coordinate maps `E(F_p) ↪ P^{n-1}`. -/
theorem injective_map_nodup {α β : Type} {f : α → β} (hf : Function.Injective f)
    (xs : List α) (hnd : xs.Nodup) : (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons a tl ih =>
    simp only [List.map_cons, List.nodup_cons] at hnd ⊢
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rw [List.mem_map] at hmem
    rcases hmem with ⟨b, hb, hba⟩
    exact hnd.1 (hf hba ▸ hb)

/-- Exact 3-point decomposition relation conservation under any group isomorphism `φ : G ≃ G'`:
    `P1 + P2 + P3 = Q` iff `φ(P1) + φ(P2) + φ(P3) = φ(Q)`. -/
theorem group_iso_preserves_3pt_relations
    {G H : Type} (addG : G → G → G) (addH : H → H → H)
    (φ : G → H) (hφ_inj : Function.Injective φ)
    (hφ_hom : ∀ x y, φ (addG x y) = addH (φ x) (φ y))
    (p1 p2 p3 q : G) :
    addG (addG p1 p2) p3 = q ↔ addH (addH (φ p1) (φ p2)) (φ p3) = φ q := by
  constructor
  · intro h
    rw [← hφ_hom, ← hφ_hom, h]
  · intro h
    rw [← hφ_hom, ← hφ_hom] at h
    exact hφ_inj h

-- ============================================================================
-- Section 5: Macaulay Ambient Variable-Inflation Monotonicity & Concrete Bounds
-- ============================================================================

/-- Binomial coefficient `binom n k` defined structurally by Pascal's recurrence. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_zero_right (n : Nat) : binom n 0 = 1 := by
  cases n <;> rfl

theorem binom_eq_zero_of_lt (n k : Nat) (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ j => rfl
  | succ m ih =>
    cases k with
    | zero => omega
    | succ j =>
      simp only [binom]
      rw [ih j (by omega), ih (j + 1) (by omega)]

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ m ih =>
    simp only [binom, ih, binom_eq_zero_of_lt m (m + 1) (by omega)]

theorem binom_pos (n k : Nat) (h : k ≤ n) : 0 < binom n k := by
  induction n generalizing k with
  | zero =>
    have : k = 0 := by omega
    subst this; decide
  | succ m ih =>
    cases k with
    | zero => simp [binom_zero_right]
    | succ j =>
      simp only [binom]
      have h1 : 0 < binom m j := ih j (by omega)
      omega

/-- Total number of monomials of degree `≤ D` in `N` affine variables: `binom (N + D) D`. -/
def macaulayDim (N D : Nat) : Nat :=
  binom (N + D) D

theorem choose_mono_left (n D : Nat) : binom n D ≤ binom (n + 1) D := by
  cases D with
  | zero => simp [binom_zero_right]
  | succ k =>
    simp only [binom]
    omega

theorem choose_strict_left (n D : Nat) (hD : 0 < D) (hDn : D ≤ n + 1) :
    binom n D < binom (n + 1) D := by
  cases D with
  | zero => omega
  | succ k =>
    simp only [binom]
    have hpos : 0 < binom n k := binom_pos n k (by omega)
    omega

/-- Adding `r` auxiliary projective/theta coordinates never decreases the Macaulay monomial count. -/
theorem macaulayDim_mono_vars (N r D : Nat) :
    macaulayDim N D ≤ macaulayDim (N + r) D := by
  induction r with
  | zero => simp [macaulayDim]
  | succ k ih =>
    unfold macaulayDim at ih ⊢
    have hstep : binom (N + k + D) D ≤ binom (N + k + D + 1) D :=
      choose_mono_left (N + k + D) D
    have heq : N + (k + 1) + D = N + k + D + 1 := by omega
    rw [heq]
    exact Nat.le_trans ih hstep

/-- Adding even `1` auxiliary variable strictly inflates the Macaulay monomial space at every `D ≥ 1`. -/
theorem macaulayDim_strict_var_inflation (N r D : Nat) (hr : 0 < r) (hD : 0 < D) :
    macaulayDim N D < macaulayDim (N + r) D := by
  cases r with
  | zero => omega
  | succ k =>
    have h1 : macaulayDim N D < macaulayDim (N + 1) D := by
      unfold macaulayDim
      have heq : N + 1 + D = (N + D) + 1 := by omega
      rw [heq]
      exact choose_strict_left (N + D) D hD (by omega)
    have h2 : macaulayDim (N + 1) D ≤ macaulayDim ((N + 1) + k) D :=
      macaulayDim_mono_vars (N + 1) k D
    have heq2 : (N + 1) + k = N + (k + 1) := by omega
    rw [heq2] at h2
    exact Nat.lt_of_lt_of_le h1 h2

/-- Standard factorial for fast O(n) binomial identity proofs (avoiding exponential kernel reduction). -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem fact_pos (n : Nat) : 0 < fact n := by
  induction n with
  | zero => decide
  | succ k ih =>
    unfold fact
    exact Nat.mul_pos (Nat.succ_pos k) ih

theorem choose_mul_fact (n k : Nat) (hk : k ≤ n) :
    binom n k * (fact k * fact (n - k)) = fact n := by
  induction n generalizing k with
  | zero =>
    have : k = 0 := by omega
    subst this; decide
  | succ m ih =>
    cases k with
    | zero => simp [binom_zero_right, fact]
    | succ j =>
      by_cases hjm : j + 1 = m + 1
      · have : j = m := by omega
        subst this
        simp [binom_self, fact]
      · have hj1 : j ≤ m := by omega
        have hj2 : j + 1 ≤ m := by omega
        have h1 := ih j hj1
        have h2 := ih (j + 1) hj2
        have hsub1 : m + 1 - (j + 1) = m - j := by omega
        have hsub2 : m - j = (m - (j + 1)) + 1 := by omega
        simp only [binom]
        rw [hsub1]
        have hf_j : fact (j + 1) = (j + 1) * fact j := rfl
        have hf_mj : fact (m - j) = (m - j) * fact (m - (j + 1)) := by
          have hs : fact ((m - (j + 1)) + 1) = ((m - (j + 1)) + 1) * fact (m - (j + 1)) := rfl
          rw [← hsub2] at hs
          exact hs
        have hterm1 :
            binom m j * (fact (j + 1) * fact (m - j)) = (j + 1) * fact m := by
          rw [hf_j]
          have : binom m j * ((j + 1) * fact j * fact (m - j)) =
              (j + 1) * (binom m j * (fact j * fact (m - j))) := by grind
          rw [this, h1]
        have hterm2 :
            binom m (j + 1) * (fact (j + 1) * fact (m - j)) = (m - j) * fact m := by
          rw [hf_mj]
          have : binom m (j + 1) * (fact (j + 1) * ((m - j) * fact (m - (j + 1)))) =
              (m - j) * (binom m (j + 1) * (fact (j + 1) * fact (m - (j + 1)))) := by grind
          rw [this, h2]
        have hdist :
            (binom m j + binom m (j + 1)) * (fact (j + 1) * fact (m - j)) =
              binom m j * (fact (j + 1) * fact (m - j)) +
              binom m (j + 1) * (fact (j + 1) * fact (m - j)) := Nat.add_mul ..
        rw [hdist, hterm1, hterm2]
        have hsum : (j + 1) * fact m + (m - j) * fact m = (m + 1) * fact m := by
          rw [← Nat.add_mul]
          have : j + 1 + (m - j) = m + 1 := by omega
          rw [this]
        exact hsum

theorem choose_eq_of_fact (n k c : Nat) (hk : k ≤ n)
    (heq : c * (fact k * fact (n - k)) = fact n) : binom n k = c := by
  have h1 := choose_mul_fact n k hk
  have hpos : 0 < fact k * fact (n - k) := Nat.mul_pos (fact_pos k) (fact_pos (n - k))
  exact Nat.eq_of_mul_eq_mul_right hpos (h1.trans heq.symm)

theorem macaulayDim_3_16 : macaulayDim 3 16 = 969 := by
  unfold macaulayDim
  exact choose_eq_of_fact 19 16 969 (by omega) (by decide)

theorem macaulayDim_4_12 : macaulayDim 4 12 = 1820 := by
  unfold macaulayDim
  exact choose_eq_of_fact 16 12 1820 (by omega) (by decide)

theorem macaulayDim_8_12 : macaulayDim 8 12 = 125970 := by
  unfold macaulayDim
  exact choose_eq_of_fact 20 12 125970 (by omega) (by decide)

theorem macaulayDim_9_11 : macaulayDim 9 11 = 167960 := by
  unfold macaulayDim
  exact choose_eq_of_fact 20 11 167960 (by omega) (by decide)

theorem macaulayDim_9_8 : macaulayDim 9 8 = 24310 := by
  unfold macaulayDim
  exact choose_eq_of_fact 17 8 24310 (by omega) (by decide)

/-- Concrete `|B| = 8` comparison: Weierstrass `S_4` (`N = 3, d_F4 = 16`, `969` monomials) is
    over `100x` smaller than Level-3 Hessian (`N = 8, d_F4 = 12`, `125,970` monomials). -/
theorem macaulay_s4_dominates_hessian_b8 :
    100 * macaulayDim 3 16 < macaulayDim 8 12 := by
  rw [macaulayDim_3_16, macaulayDim_8_12]; omega

/-- Concrete `|B| = 8` comparison: Weierstrass `S_4` (`N = 3, d_F4 = 16`, `969` monomials) is
    over `150x` smaller than Level-4 Mumford–Jacobi (`N = 9, d_F4 = 11`, `167,960` monomials),
    even though Mumford–Jacobi drops `d_F4` by `5` degrees! -/
theorem macaulay_s4_dominates_mumford4_b8 :
    150 * macaulayDim 3 16 < macaulayDim 9 11 := by
  rw [macaulayDim_3_16, macaulayDim_9_11]; omega

/-- Concrete `|B| = 8` comparison: Weierstrass `S_3`-chained (`N = 4, d_F4 = 12`, `1,820` monomials)
    is over `60x` smaller than both Hessian (`125,970`) and Mumford–Jacobi (`167,960`). -/
theorem macaulay_s3_dominates_hessian_and_mumford4_b8 :
    60 * macaulayDim 4 12 < macaulayDim 8 12 ∧ 60 * macaulayDim 4 12 < macaulayDim 9 11 := by
  rw [macaulayDim_4_12, macaulayDim_8_12, macaulayDim_9_11]; omega

/-- Positive control theorem: cutting `d_F4` from `11 -> 8` at fixed `N = 9` (via planted linear
    theta-hyperplanes) reduces Macaulay monomial dimension by over `6x` (`24,310` vs `167,960`). -/
theorem macaulay_planted_linear_ctrl_drop :
    6 * macaulayDim 9 8 < macaulayDim 9 11 := by
  rw [macaulayDim_9_8, macaulayDim_9_11]; omega

end ThetaRiemannF4
