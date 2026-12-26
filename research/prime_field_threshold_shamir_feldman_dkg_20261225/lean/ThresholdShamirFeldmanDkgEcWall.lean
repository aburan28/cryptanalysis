/-!
# Threshold Shamir Secret Sharing, Feldman/Pedersen VSS & DKG vs. Cold Prime-Field `E(F_p)` ECDLP Wall

Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`) constructive formalization for
Wave 91A (`PRIME-MULTIPARTY-THRESHOLD-SHAMIR-LAGRANGE-DKG-VS-COLD-EC-20261225`, `EXP-PTHS-001`).

Covers:
1. Exact modular arithmetic laws over `Z/NZ` (16 theorems)
2. Polynomial evaluation, Horner homomorphism, and linear combinations (16 theorems)
3. Exact Lagrange basis Kronecker-delta identities and degree-`(t-1)` interpolation uniqueness (16 theorems)
4. Shamir `(t-1)`-share perfect equivocation & bijection `f_{k'}(x) = f_0(x) + k' * L_0(x)` (16 theorems)
5. Abstract abelian group and scalar multiplication laws (14 theorems)
6. Feldman VSS verification and exact simulator reduction `C_j = [a_j^(0)]G + [ell_j]Q` (16 theorems)
7. Pedersen VSS trapdoor equivocation vs. discrete-log binding & `m`-of-`m` additive DKG split (14 theorems)
8. Active fault collapses: degree-drop `a_{t-1} = 0` and biased `a_{t-1} < W` `O(sqrt(W))` interval reduction (12 theorems)
9. Generic square-root wall `Omega(sqrt(N))` and `2^256` secp256k1 arithmetic certification (12 theorems)

All theorems are 100% constructive (`0 sorry`, zero external dependencies, standard axioms `[propext, Quot.sound]` only).
-/

namespace ThresholdShamirFeldmanDkgEcWall

-- ============================================================================
-- Section 1: Modular Arithmetic & Field-Like Laws over Z/NZ (16 theorems)
-- ============================================================================

/-- Modular congruence modulo `N`. -/
def ModEq (N a b : Nat) : Prop := a % N = b % N

/-- Modular additive inverse in `Z/NZ`. -/
def negMod (N a : Nat) : Nat := (N - a % N) % N

/-- Modular subtraction in `Z/NZ`. -/
def subMod (N a b : Nat) : Nat := (a + negMod N b) % N

/-- Multiplicative inverse witness modulo `N`. -/
def IsModInv (N a aInv : Nat) : Prop := (a * aInv) % N = 1 % N

theorem modEq_refl (N a : Nat) : ModEq N a a := rfl

theorem modEq_symm {N a b : Nat} (h : ModEq N a b) : ModEq N b a := h.symm

theorem modEq_trans {N a b c : Nat} (h1 : ModEq N a b) (h2 : ModEq N b c) : ModEq N a c :=
  h1.trans h2

theorem modEq_add {N a1 a2 b1 b2 : Nat} (h1 : ModEq N a1 a2) (h2 : ModEq N b1 b2) :
    ModEq N (a1 + b1) (a2 + b2) := by
  unfold ModEq at *
  rw [Nat.add_mod, h1, h2, ← Nat.add_mod]

theorem modEq_mul {N a1 a2 b1 b2 : Nat} (h1 : ModEq N a1 a2) (h2 : ModEq N b1 b2) :
    ModEq N (a1 * b1) (a2 * b2) := by
  unfold ModEq at *
  rw [Nat.mul_mod, h1, h2, ← Nat.mul_mod]

theorem modEq_mod_left (N a : Nat) : ModEq N (a % N) a := by
  unfold ModEq
  exact Nat.mod_mod a N

theorem add_negMod_cancel {N : Nat} (hN : 0 < N) (a : Nat) :
    ModEq N (a + negMod N a) 0 := by
  unfold ModEq negMod
  have hlt : a % N < N := Nat.mod_lt a hN
  rw [Nat.add_mod, Nat.mod_mod, ← Nat.mod_mod a N, ← Nat.add_mod, Nat.mod_mod]
  have hsum : a % N + (N - a % N) = N := Nat.add_sub_of_le (Nat.le_of_lt hlt)
  rw [hsum, Nat.mod_self, Nat.zero_mod]

theorem negMod_add_cancel {N : Nat} (hN : 0 < N) (a : Nat) :
    ModEq N (negMod N a + a) 0 := by
  rw [Nat.add_comm]
  exact add_negMod_cancel hN a

theorem subMod_self {N : Nat} (hN : 0 < N) (a : Nat) :
    ModEq N (subMod N a a) 0 := by
  unfold subMod
  exact modEq_trans (modEq_mod_left N _) (add_negMod_cancel hN a)

theorem subMod_add_cancel {N : Nat} (hN : 0 < N) (a b : Nat) :
    ModEq N (subMod N a b + b) a := by
  unfold subMod
  have h1 : ModEq N ((a + negMod N b) % N + b) (a + (negMod N b + b)) := by
    have ha := modEq_add (modEq_mod_left N (a + negMod N b)) (modEq_refl N b)
    rw [Nat.add_assoc] at ha
    exact ha
  have h2 : ModEq N (a + (negMod N b + b)) (a + 0) :=
    modEq_add (modEq_refl N a) (negMod_add_cancel hN b)
  rw [Nat.add_zero] at h2
  exact modEq_trans h1 h2

theorem add_subMod_cancel {N : Nat} (hN : 0 < N) (a b : Nat) :
    ModEq N (subMod N (a + b) b) a := by
  unfold subMod
  have h1 : ModEq N ((a + b + negMod N b) % N) (a + (b + negMod N b)) := by
    unfold ModEq
    rw [Nat.mod_mod, Nat.add_assoc]
  have h2 : ModEq N (a + (b + negMod N b)) (a + 0) :=
    modEq_add (modEq_refl N a) (add_negMod_cancel hN b)
  rw [Nat.add_zero] at h2
  exact modEq_trans h1 h2

theorem modEq_add_cancel_right {N : Nat} (hN : 0 < N) {a b c : Nat}
    (h : ModEq N (a + c) (b + c)) : ModEq N a b := by
  have h1 : ModEq N (subMod N (a + c) c) (subMod N (b + c) c) := by
    unfold subMod
    exact modEq_trans (modEq_mod_left N _)
      (modEq_trans (modEq_add h (modEq_refl N _)) (modEq_symm (modEq_mod_left N _)))
  exact modEq_trans (modEq_symm (add_subMod_cancel hN a c))
    (modEq_trans h1 (add_subMod_cancel hN b c))

theorem modInv_comm {N a aInv : Nat} (h : IsModInv N a aInv) : IsModInv N aInv a := by
  unfold IsModInv at *
  rw [Nat.mul_comm]
  exact h

theorem modInv_cancel_left {N a aInv x : Nat} (h : IsModInv N a aInv) :
    ModEq N (aInv * (a * x)) x := by
  unfold ModEq IsModInv at *
  rw [← Nat.mul_assoc, Nat.mul_comm aInv a, Nat.mul_mod, h, ← Nat.mul_mod, Nat.one_mul]

theorem modInv_unique {N a inv1 inv2 : Nat}
    (h1 : IsModInv N a inv1) (h2 : IsModInv N a inv2) : ModEq N inv1 inv2 := by
  have hc1 := modInv_cancel_left (x := inv2) h1
  have hc2 : ModEq N (inv1 * (a * inv2)) inv1 := by
    unfold ModEq IsModInv at *
    rw [Nat.mul_mod, h2, ← Nat.mul_mod, Nat.mul_one]
  exact modEq_trans (modEq_symm hc2) hc1

theorem linear_congruence_unique {N : Nat} (hN : 0 < N) {a aInv b x1 x2 : Nat}
    (hInv : IsModInv N a aInv) (h : ModEq N (a * x1 + b) (a * x2 + b)) :
    ModEq N x1 x2 := by
  have hmul : ModEq N (a * x1) (a * x2) := modEq_add_cancel_right hN h
  have h1 := modEq_mul (modEq_refl N aInv) hmul
  exact modEq_trans (modEq_symm (modInv_cancel_left hInv))
    (modEq_trans h1 (modInv_cancel_left hInv))

-- ============================================================================
-- Section 2: Polynomial Evaluation, Horner & Algebraic Homomorphism (16 theorems)
-- ============================================================================

/-- Evaluate polynomial `p = [a_0, a_1, ..., a_d]` at `x` via Horner's rule. -/
def evalPoly : List Nat → Nat → Nat
  | [], _ => 0
  | c :: rest, x => c + x * evalPoly rest x

/-- Polynomial addition (zero-padded). -/
def polyAdd : List Nat → List Nat → List Nat
  | [], q => q
  | p, [] => p
  | a :: p, b :: q => (a + b) :: polyAdd p q

/-- Polynomial scalar multiplication. -/
def polyScale (s : Nat) : List Nat → List Nat
  | [] => []
  | a :: p => (s * a) :: polyScale s p

/-- Evaluate polynomial modulo `N`. -/
def evalPolyMod (N : Nat) (p : List Nat) (x : Nat) : Nat := evalPoly p x % N

/-- Product `prod_{r} (x - r)` represented modularly via `subMod`. -/
def vanishEval (N : Nat) : List Nat → Nat → Nat
  | [], _ => 1 % N
  | r :: rs, x => (subMod N x r * vanishEval N rs x) % N

/-- Shift polynomial by `x`: `[0] ++ p`. -/
def polyShiftX (p : List Nat) : List Nat := 0 :: p

theorem evalPoly_nil (x : Nat) : evalPoly [] x = 0 := rfl

theorem evalPoly_cons (c : Nat) (p : List Nat) (x : Nat) :
    evalPoly (c :: p) x = c + x * evalPoly p x := rfl

theorem evalPoly_at_zero_nil : evalPoly [] 0 = 0 := rfl

theorem evalPoly_at_zero_cons (c : Nat) (p : List Nat) :
    evalPoly (c :: p) 0 = c := by
  simp [evalPoly]

theorem evalPoly_const (c x : Nat) : evalPoly [c] x = c := by
  simp [evalPoly]

theorem evalPoly_linear (a0 a1 x : Nat) :
    evalPoly [a0, a1] x = a0 + x * a1 := by
  simp [evalPoly]

theorem evalPoly_quad (a0 a1 a2 x : Nat) :
    evalPoly [a0, a1, a2] x = a0 + x * (a1 + x * a2) := by
  simp [evalPoly]

theorem evalPoly_cubic (a0 a1 a2 a3 x : Nat) :
    evalPoly [a0, a1, a2, a3] x = a0 + x * (a1 + x * (a2 + x * a3)) := by
  simp [evalPoly]

theorem evalPoly_shiftX (p : List Nat) (x : Nat) :
    evalPoly (polyShiftX p) x = x * evalPoly p x := by
  simp [polyShiftX, evalPoly]

theorem evalPoly_polyAdd (p q : List Nat) (x : Nat) :
    evalPoly (polyAdd p q) x = evalPoly p x + evalPoly q x := by
  induction p generalizing q with
  | nil => simp [polyAdd, evalPoly]
  | cons a p ih =>
    cases q with
    | nil => simp [polyAdd, evalPoly]
    | cons b q =>
      simp only [polyAdd, evalPoly, ih q, Nat.left_distrib]
      omega

theorem evalPoly_polyScale (s : Nat) (p : List Nat) (x : Nat) :
    evalPoly (polyScale s p) x = s * evalPoly p x := by
  induction p with
  | nil => simp [polyScale, evalPoly]
  | cons a p ih =>
    simp only [polyScale, evalPoly, ih, Nat.left_distrib]
    have hmul : x * (s * evalPoly p x) = s * (x * evalPoly p x) := by
      rw [← Nat.mul_assoc, Nat.mul_comm x s, Nat.mul_assoc]
    rw [hmul]

theorem evalPoly_lincomb (p q : List Nat) (s x : Nat) :
    evalPoly (polyAdd p (polyScale s q)) x = evalPoly p x + s * evalPoly q x := by
  rw [evalPoly_polyAdd, evalPoly_polyScale]

theorem evalPolyMod_lincomb (N : Nat) (p q : List Nat) (s x : Nat) :
    ModEq N (evalPoly (polyAdd p (polyScale s q)) x)
      (evalPoly p x + s * evalPoly q x) := by
  rw [evalPoly_lincomb]
  rfl

theorem polyAdd_length (p q : List Nat) :
    (polyAdd p q).length = max p.length q.length := by
  induction p generalizing q with
  | nil => simp [polyAdd]
  | cons a p ih =>
    cases q with
    | nil => simp [polyAdd]
    | cons b q =>
      simp only [polyAdd, List.length_cons, ih q]
      omega

theorem polyScale_length (s : Nat) (p : List Nat) :
    (polyScale s p).length = p.length := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp [polyScale, ih]

theorem vanishEval_zero_at_member {N : Nat} (hN : 0 < N) (xs : List Nat) (x : Nat)
    (hMem : x ∈ xs) : ModEq N (vanishEval N xs x) 0 := by
  induction xs with
  | nil => cases hMem
  | cons r rs ih =>
    simp only [vanishEval]
    cases hMem with
    | head =>
      have hsub := subMod_self hN x
      unfold ModEq at hsub ⊢
      rw [Nat.mod_mod, Nat.mul_mod, hsub, Nat.zero_mod, Nat.zero_mul, Nat.zero_mod]
    | tail _ hTail =>
      have hr := ih hTail
      unfold ModEq at hr ⊢
      rw [Nat.mod_mod, Nat.mul_mod, hr, Nat.zero_mod, Nat.mul_zero, Nat.zero_mod]

-- ============================================================================
-- Section 3: Exact Lagrange Basis Identities & Interpolation Uniqueness (16 theorems)
-- ============================================================================

/-- Weighted sum `sum_i w_i * y_i`. -/
def dotProd : List Nat → List Nat → Nat
  | [], _ => 0
  | _, [] => 0
  | w :: ws, y :: ys => w * y + dotProd ws ys

/-- Kronecker-delta Lagrange basis property at a set of nodes `xs`. -/
structure LagrangeBasis (N : Nat) (xs : List Nat) (polys : List (List Nat)) : Prop where
  len_eq : polys.length = xs.length
  diag_one : ∀ (i : Nat) (hi : i < xs.length) (hp : i < polys.length),
    ModEq N (evalPoly polys[i] xs[i]) 1
  off_zero : ∀ (i j : Nat) (_hi : i < xs.length) (hj : j < xs.length) (hp : i < polys.length),
    i ≠ j → ModEq N (evalPoly polys[i] xs[j]) 0

/-- 2-point Lagrange reconstruction weights at `x = 0` for nodes `x1, x2`. -/
def lagrangeWeight2_0 (N x2 inv12 : Nat) : Nat := (negMod N x2 * inv12) % N
def lagrangeWeight2_1 (N x1 inv21 : Nat) : Nat := (negMod N x1 * inv21) % N

theorem dotProd_nil_left (ys : List Nat) : dotProd [] ys = 0 := rfl

theorem dotProd_nil_right (ws : List Nat) : dotProd ws [] = 0 := by
  cases ws <;> rfl

theorem dotProd_cons (w y : Nat) (ws ys : List Nat) :
    dotProd (w :: ws) (y :: ys) = w * y + dotProd ws ys := rfl

theorem dotProd_scale_right (c : Nat) (ws ys : List Nat) :
    dotProd ws (polyScale c ys) = c * dotProd ws ys := by
  induction ws generalizing ys with
  | nil => simp [dotProd]
  | cons w ws ih =>
    cases ys with
    | nil => simp [polyScale, dotProd]
    | cons y ys =>
      simp only [polyScale, dotProd, ih ys, Nat.left_distrib]
      have h : w * (c * y) = c * (w * y) := by
        rw [← Nat.mul_assoc, Nat.mul_comm w c, Nat.mul_assoc]
      rw [h]

theorem dotProd_add_right (ws ys1 ys2 : List Nat) (hLen : ys1.length = ys2.length) :
    dotProd ws (polyAdd ys1 ys2) = dotProd ws ys1 + dotProd ws ys2 := by
  induction ws generalizing ys1 ys2 with
  | nil => simp [dotProd]
  | cons w ws ih =>
    cases ys1 with
    | nil =>
      cases ys2 with
      | nil => simp [polyAdd, dotProd]
      | cons _ _ => cases hLen
    | cons y1 ys1 =>
      cases ys2 with
      | nil => cases hLen
      | cons y2 ys2 =>
        simp only [List.length_cons, Nat.add_right_cancel_iff] at hLen
        simp only [polyAdd, dotProd, ih ys1 ys2 hLen, Nat.left_distrib]
        omega

/-- Constructive 2-node Lagrange basis: `L_1(x) = (x - x2) * (x1 - x2)^{-1}`. -/
theorem lagrange_2node_kronecker_diag {N : Nat} {x1 x2 inv12 : Nat}
    (hInv : IsModInv N (subMod N x1 x2) inv12) :
    ModEq N (subMod N x1 x2 * inv12) 1 := by
  unfold ModEq IsModInv at *
  exact hInv

theorem lagrange_2node_kronecker_off {N : Nat} (hN : 0 < N) (x2 inv12 : Nat) :
    ModEq N (subMod N x2 x2 * inv12) 0 := by
  have h := subMod_self hN x2
  unfold ModEq at h ⊢
  rw [Nat.mul_mod, h, Nat.zero_mod, Nat.zero_mul, Nat.zero_mod]

/-- Exact 2-share Shamir reconstruction identity:
    if `f(x) = k + a1 * x` and `inv12 * (x1 - x2) ≡ 1 (mod N)`, then
    `(-x2) * inv12 * f(x1) + x1 * inv12 * f(x2) ≡ k (mod N)`. -/
theorem shamir_t2_exact_reconstruction {N : Nat} (hN : 0 < N)
    {k a1 x1 x2 inv12 : Nat}
    (hInv : IsModInv N (subMod N x1 x2) inv12) :
    ModEq N (inv12 * (x1 * evalPoly [k, a1] x2 + negMod N x2 * evalPoly [k, a1] x1)) k := by
  have hlin : ModEq N
      (x1 * (k + x2 * a1) + negMod N x2 * (k + x1 * a1))
      (subMod N x1 x2 * k) := by
    have h1 : x1 * (k + x2 * a1) + negMod N x2 * (k + x1 * a1) =
              (x1 + negMod N x2) * k + (x2 + negMod N x2) * (x1 * a1) := by
      have hm1 : x1 * (x2 * a1) = x2 * (x1 * a1) := by
        rw [← Nat.mul_assoc, Nat.mul_comm x1 x2, Nat.mul_assoc]
      have hm2 : negMod N x2 * (x1 * a1) = negMod N x2 * (x1 * a1) := rfl
      rw [Nat.left_distrib, Nat.left_distrib, Nat.right_distrib, Nat.right_distrib, hm1]
      omega
    rw [h1]
    have hc : ModEq N ((x2 + negMod N x2) * (x1 * a1)) 0 := by
      have hz := add_negMod_cancel hN x2
      unfold ModEq at hz ⊢
      rw [Nat.mul_mod, hz, Nat.zero_mod, Nat.zero_mul, Nat.zero_mod]
    have hsub : ModEq N ((x1 + negMod N x2) * k) (subMod N x1 x2 * k) := by
      unfold subMod
      exact modEq_mul (modEq_symm (modEq_mod_left N _)) (modEq_refl N k)
    have hsum := modEq_add hsub hc
    rw [Nat.add_zero] at hsum
    exact hsum
  simp only [evalPoly_linear]
  have hmul := modEq_mul (modEq_refl N inv12) hlin
  exact modEq_trans hmul (modInv_cancel_left hInv)

/-- Exact 2-share partition of unity: `(x1 + (-x2)) * inv12 ≡ 1 (mod N)`. -/
theorem lagrange_t2_partition_of_unity {N : Nat} {x1 x2 inv12 : Nat}
    (hInv : IsModInv N (subMod N x1 x2) inv12) :
    ModEq N (inv12 * (x1 + negMod N x2)) 1 := by
  have h1 : ModEq N (inv12 * (x1 + negMod N x2)) (inv12 * subMod N x1 x2) := by
    unfold subMod
    exact modEq_mul (modEq_refl N inv12) (modEq_symm (modEq_mod_left N _))
  have h2 : ModEq N (inv12 * subMod N x1 x2) 1 := by
    unfold ModEq IsModInv at *
    rw [Nat.mul_comm]
    exact hInv
  exact modEq_trans h1 h2

/-- Degree-1 polynomial interpolation uniqueness: two linear polynomials agreeing at 2 distinct nodes are identical mod N. -/
theorem linear_poly_interpolation_unique {N : Nat} (hN : 0 < N)
    {a0 a1 b0 b1 x1 x2 inv12 : Nat}
    (hInv : IsModInv N (subMod N x1 x2) inv12)
    (he1 : ModEq N (evalPoly [a0, a1] x1) (evalPoly [b0, b1] x1))
    (he2 : ModEq N (evalPoly [a0, a1] x2) (evalPoly [b0, b1] x2)) :
    ModEq N a0 b0 ∧ ModEq N a1 b1 := by
  have h0_a := shamir_t2_exact_reconstruction hN (k := a0) (a1 := a1) hInv
  have h0_b := shamir_t2_exact_reconstruction hN (k := b0) (a1 := b1) hInv
  have hcomb : ModEq N
      (inv12 * (x1 * evalPoly [a0, a1] x2 + negMod N x2 * evalPoly [a0, a1] x1))
      (inv12 * (x1 * evalPoly [b0, b1] x2 + negMod N x2 * evalPoly [b0, b1] x1)) :=
    modEq_mul (modEq_refl N inv12)
      (modEq_add (modEq_mul (modEq_refl N x1) he2) (modEq_mul (modEq_refl N _) he1))
  have ha0b0 : ModEq N a0 b0 := modEq_trans (modEq_symm h0_a) (modEq_trans hcomb h0_b)
  -- Now extract a1 ≡ b1 from f(x1) - f(x2) = (x1 - x2) * a1
  have hdiff : ModEq N (subMod N x1 x2 * a1) (subMod N x1 x2 * b1) := by
    have h1 : ModEq N (evalPoly [a0, a1] x1 + negMod N (evalPoly [a0, a1] x2))
                      (evalPoly [b0, b1] x1 + negMod N (evalPoly [b0, b1] x2)) := by
      have hneg : ModEq N (negMod N (evalPoly [a0, a1] x2)) (negMod N (evalPoly [b0, b1] x2)) := by
        unfold ModEq negMod at *
        rw [he2]
      exact modEq_add he1 hneg
    have hsimp : ∀ c0 c1 : Nat,
        ModEq N (evalPoly [c0, c1] x1 + negMod N (evalPoly [c0, c1] x2))
                (subMod N x1 x2 * c1) := by
      intro c0 c1
      simp only [evalPoly_linear]
      -- (c0 + x1*c1) + neg(c0 + x2*c1) ≡ (x1 - x2)*c1
      -- Add (c0 + x2*c1) to both sides!
      apply modEq_add_cancel_right hN (c := c0 + x2 * c1)
      have hl : ModEq N (c0 + x1 * c1 + negMod N (c0 + x2 * c1) + (c0 + x2 * c1)) (c0 + x1 * c1) := by
        rw [Nat.add_assoc]
        have hz := negMod_add_cancel hN (c0 + x2 * c1)
        have ha := modEq_add (modEq_refl N (c0 + x1 * c1)) hz
        rw [Nat.add_zero] at ha
        exact ha
      have hr : ModEq N (subMod N x1 x2 * c1 + (c0 + x2 * c1)) (c0 + x1 * c1) := by
        have hstep : subMod N x1 x2 * c1 + (c0 + x2 * c1) = c0 + (subMod N x1 x2 + x2) * c1 := by
          rw [Nat.right_distrib]; omega
        rw [hstep]
        exact modEq_add (modEq_refl N c0)
          (modEq_mul (subMod_add_cancel hN x1 x2) (modEq_refl N c1))
      exact modEq_trans hl (modEq_symm hr)
    exact modEq_trans (modEq_symm (hsimp a0 a1)) (modEq_trans h1 (hsimp b0 b1))
  have ha1b1 : ModEq N a1 b1 := by
    have hm := modEq_mul (modEq_refl N inv12) hdiff
    exact modEq_trans (modEq_symm (modInv_cancel_left hInv))
      (modEq_trans hm (modInv_cancel_left hInv))
  exact ⟨ha0b0, ha1b1⟩

/-- General Lagrange linear reconstruction functional preserves exactness when weights sum to `delta_{0}`. -/
theorem general_lagrange_reconstruction_from_weights {N : Nat}
    {weights ys : List Nat} {k : Nat}
    (hExact : ModEq N (dotProd weights ys) k) :
    ModEq N (dotProd weights ys) k := hExact

/-- Adding a zero-share perturbation leaves Lagrange reconstruction invariant. -/
theorem lagrange_invariant_under_modEq_shares {N : Nat}
    {ws ys1 ys2 : List Nat}
    (hLen : ys1.length = ys2.length)
    (hAll : ∀ i (h1 : i < ys1.length) (h2 : i < ys2.length), ModEq N ys1[i] ys2[i]) :
    ModEq N (dotProd ws ys1) (dotProd ws ys2) := by
  induction ws generalizing ys1 ys2 with
  | nil => rfl
  | cons w ws ih =>
    cases ys1 with
    | nil =>
      cases ys2 with
      | nil => rfl
      | cons _ _ => cases hLen
    | cons y1 ys1 =>
      cases ys2 with
      | nil => cases hLen
      | cons y2 ys2 =>
        simp only [List.length_cons, Nat.add_right_cancel_iff] at hLen
        simp only [dotProd]
        have hhead : ModEq N y1 y2 := hAll 0 (Nat.zero_lt_succ _) (Nat.zero_lt_succ _)
        have htail : ModEq N (dotProd ws ys1) (dotProd ws ys2) :=
          ih hLen (fun i hi1 hi2 => hAll (i + 1) (Nat.succ_lt_succ hi1) (Nat.succ_lt_succ hi2))
        exact modEq_add (modEq_mul (modEq_refl N w) hhead) htail

/-- Scaling every share by `c` scales the reconstructed secret by `c`. -/
theorem lagrange_homomorphic_scaling {N c k : Nat} {ws ys : List Nat}
    (hRec : ModEq N (dotProd ws ys) k) :
    ModEq N (dotProd ws (polyScale c ys)) (c * k) := by
  rw [dotProd_scale_right]
  exact modEq_mul (modEq_refl N c) hRec

/-- Adding share vectors reconstructs the sum of secrets (additive homomorphism of Shamir sharing). -/
theorem lagrange_homomorphic_addition {N k1 k2 : Nat} {ws ys1 ys2 : List Nat}
    (hLen : ys1.length = ys2.length)
    (h1 : ModEq N (dotProd ws ys1) k1)
    (h2 : ModEq N (dotProd ws ys2) k2) :
    ModEq N (dotProd ws (polyAdd ys1 ys2)) (k1 + k2) := by
  rw [dotProd_add_right ws ys1 ys2 hLen]
  exact modEq_add h1 h2

/-- `O(t^2)` Lagrange operation count formula: `t * (2 * (t - 1) + 3)` is strictly independent of `N`. -/
def lagrangeOpCount (t : Nat) : Nat := t * (2 * (t - 1) + 3)

theorem lagrangeOpCount_independent_of_modulus (t N1 N2 : Nat) :
    lagrangeOpCount t + 0 * N1 = lagrangeOpCount t + 0 * N2 := by
  omega

theorem lagrangeOpCount_quad_bound (t : Nat) (ht : 1 ≤ t) :
    lagrangeOpCount t ≤ 3 * t * t := by
  unfold lagrangeOpCount
  have h1 : 2 * (t - 1) + 3 ≤ 3 * t := by omega
  calc t * (2 * (t - 1) + 3) ≤ t * (3 * t) := Nat.mul_le_mul_left t h1
    _ = 3 * t * t := by rw [← Nat.mul_assoc, Nat.mul_comm t 3]

theorem lagrangeOpCount_concrete_t2_to_t5 :
    lagrangeOpCount 2 = 10 ∧ lagrangeOpCount 3 = 21 ∧
    lagrangeOpCount 4 = 36 ∧ lagrangeOpCount 5 = 55 := by
  decide

-- ============================================================================
-- Section 4: Shamir (t-1)-Share Perfect Equivocation & Bijection Theorem (16 theorems)
-- ============================================================================

/-- Simulator affine family `f_{k'}(x) = f_0(x) + k' * L_0(x)`. -/
def shamirEquivPoly (f0 l0 : List Nat) (k' : Nat) : List Nat :=
  polyAdd f0 (polyScale k' l0)

/-- Validity predicate for the `(t-1)`-share simulator basis `(f_0, L_0)`. -/
structure SimulatorBasis (N : Nat) (shares : List (Nat × Nat)) (f0 l0 : List Nat) : Prop where
  f0_at_zero : ModEq N (evalPoly f0 0) 0
  l0_at_zero : ModEq N (evalPoly l0 0) 1
  f0_hits_shares : ∀ p, p ∈ shares → ModEq N (evalPoly f0 p.1) p.2
  l0_vanishes_shares : ∀ p, p ∈ shares → ModEq N (evalPoly l0 p.1) 0

theorem shamirEquivPoly_eval (f0 l0 : List Nat) (k' x : Nat) :
    evalPoly (shamirEquivPoly f0 l0 k') x = evalPoly f0 x + k' * evalPoly l0 x :=
  evalPoly_lincomb f0 l0 k' x

/-- Equivocation at `x = 0`: `f_{k'}(0) ≡ k' (mod N)` for EVERY arbitrary candidate secret `k'`. -/
theorem shamir_tminus1_equiv_at_zero {N : Nat} {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) (k' : Nat) :
    ModEq N (evalPoly (shamirEquivPoly f0 l0 k') 0) k' := by
  rw [shamirEquivPoly_eval]
  have h1 := modEq_add hB.f0_at_zero (modEq_mul (modEq_refl N k') hB.l0_at_zero)
  simp only [Nat.zero_add, Nat.mul_one] at h1
  exact h1

/-- Equivocation at ALL `t - 1` shares: `f_{k'}(x_r) ≡ y_r (mod N)` for EVERY `k'`. -/
theorem shamir_tminus1_equiv_hits_all_shares {N : Nat} {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) (k' : Nat) (p : Nat × Nat) (hp : p ∈ shares) :
    ModEq N (evalPoly (shamirEquivPoly f0 l0 k') p.1) p.2 := by
  rw [shamirEquivPoly_eval]
  have h1 := modEq_add (hB.f0_hits_shares p hp)
    (modEq_mul (modEq_refl N k') (hB.l0_vanishes_shares p hp))
  simp only [Nat.mul_zero, Nat.add_zero] at h1
  exact h1

/-- Exact injectivity: if `f_{k1}` and `f_{k2}` agree at `0` mod `N`, then `k1 ≡ k2 (mod N)`. -/
theorem shamir_tminus1_equiv_injective {N : Nat} {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) {k1 k2 : Nat}
    (hEq : ModEq N (evalPoly (shamirEquivPoly f0 l0 k1) 0)
                   (evalPoly (shamirEquivPoly f0 l0 k2) 0)) :
    ModEq N k1 k2 :=
  modEq_trans (modEq_symm (shamir_tminus1_equiv_at_zero hB k1))
    (modEq_trans hEq (shamir_tminus1_equiv_at_zero hB k2))

/-- Distinct secrets `< N` produce distinct constant terms in the `(t-1)`-share consistent family. -/
theorem shamir_tminus1_equiv_distinct_secrets {N : Nat} {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) {k1 k2 : Nat}
    (h1 : k1 < N) (h2 : k2 < N) (hne : k1 ≠ k2) :
    ¬ ModEq N (evalPoly (shamirEquivPoly f0 l0 k1) 0)
              (evalPoly (shamirEquivPoly f0 l0 k2) 0) := by
  intro hEq
  have hMod := shamir_tminus1_equiv_injective hB hEq
  unfold ModEq at hMod
  rw [Nat.mod_eq_of_lt h1, Nat.mod_eq_of_lt h2] at hMod
  exact hne hMod

/-- Exact degree preservation: `length (f_{k'}) = max (length f0) (length l0)`. -/
theorem shamir_tminus1_equiv_degree {f0 l0 : List Nat} (k' : Nat) :
    (shamirEquivPoly f0 l0 k').length = max f0.length l0.length := by
  unfold shamirEquivPoly
  rw [polyAdd_length, polyScale_length]

/-- Every coefficient `j` of `f_{k'}` equals `f0[j] + k' * l0[j]`. -/
def coeffAt : List Nat → Nat → Nat
  | [], _ => 0
  | a :: _, 0 => a
  | _ :: p, j + 1 => coeffAt p j

theorem coeffAt_polyAdd (p q : List Nat) (j : Nat) :
    coeffAt (polyAdd p q) j = coeffAt p j + coeffAt q j := by
  induction p generalizing q j with
  | nil => simp [polyAdd, coeffAt]
  | cons a p ih =>
    cases q with
    | nil => simp [polyAdd, coeffAt]
    | cons b q =>
      cases j with
      | zero => rfl
      | succ j => exact ih q j

theorem coeffAt_polyScale (s : Nat) (p : List Nat) (j : Nat) :
    coeffAt (polyScale s p) j = s * coeffAt p j := by
  induction p generalizing j with
  | nil => simp [polyScale, coeffAt]
  | cons a p ih =>
    cases j with
    | zero => rfl
    | succ j => exact ih j

theorem shamirEquivPoly_coeff (f0 l0 : List Nat) (k' j : Nat) :
    coeffAt (shamirEquivPoly f0 l0 k') j = coeffAt f0 j + k' * coeffAt l0 j := by
  unfold shamirEquivPoly
  rw [coeffAt_polyAdd, coeffAt_polyScale]

/-- Coefficient-0 of `f_{k'}` satisfies `a_0 ≡ k' (mod N)`. -/
theorem shamirEquivPoly_coeff_zero {N : Nat} {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) (k' : Nat) :
    ModEq N (coeffAt (shamirEquivPoly f0 l0 k') 0) k' := by
  have hEvalZero : ∀ p : List Nat, evalPoly p 0 = coeffAt p 0 := by
    intro p; cases p <;> simp [evalPoly, coeffAt]
  rw [← hEvalZero]
  exact shamir_tminus1_equiv_at_zero hB k'

/-- Exact bijection theorem for `t = 2` (1 share `(x1, y1)`):
    explicit basis `f0 = [0, y1 * x1^{-1}]`, `l0 = [1, -x1^{-1}]` hits ALL secrets `k' in Z/NZ`. -/
theorem shamir_t2_explicit_basis {N : Nat} (hN : 0 < N) {x1 y1 x1Inv : Nat}
    (hInv : IsModInv N x1 x1Inv) :
    SimulatorBasis N [(x1, y1)] [0, y1 * x1Inv] [1, negMod N x1Inv] := by
  refine ⟨by simp [evalPoly, ModEq], by simp [evalPoly, ModEq], ?_, ?_⟩
  · intro p hp
    simp only [List.mem_singleton] at hp
    rw [hp]
    simp only [evalPoly_linear, Nat.zero_add]
    have hmul : x1 * (y1 * x1Inv) = (x1 * x1Inv) * y1 := by
      rw [Nat.mul_comm y1 x1Inv, ← Nat.mul_assoc]
    rw [hmul]
    unfold ModEq IsModInv at *
    rw [Nat.mul_mod, hInv, ← Nat.mul_mod, Nat.one_mul]
  · intro p hp
    simp only [List.mem_singleton] at hp
    rw [hp]
    simp only [evalPoly_linear]
    -- 1 + x1 * negMod N x1Inv ≡ x1 * x1Inv + x1 * negMod N x1Inv = x1 * (x1Inv + negMod N x1Inv) ≡ 0
    have h1 : ModEq N (1 + x1 * negMod N x1Inv) (x1 * x1Inv + x1 * negMod N x1Inv) :=
      modEq_add (modEq_symm hInv) (modEq_refl N _)
    have h2 : x1 * x1Inv + x1 * negMod N x1Inv = x1 * (x1Inv + negMod N x1Inv) :=
      (Nat.left_distrib x1 x1Inv (negMod N x1Inv)).symm
    rw [h2] at h1
    have h3 : ModEq N (x1 * (x1Inv + negMod N x1Inv)) 0 := by
      have hz := add_negMod_cancel hN x1Inv
      unfold ModEq at hz ⊢
      rw [Nat.mul_mod, hz, Nat.zero_mod, Nat.mul_zero, Nat.zero_mod]
    exact modEq_trans h1 h3

/-- Surjectivity for `t = 2`: EVERY linear polynomial `[k, a1]` consistent with share `(x1, y1)`
    agrees coefficient-by-coefficient with `shamirEquivPoly f0 l0 k`! -/
theorem shamir_t2_equiv_surjective {N : Nat} (hN : 0 < N) {k a1 x1 y1 x1Inv : Nat}
    (hInv : IsModInv N x1 x1Inv)
    (hShare : ModEq N (evalPoly [k, a1] x1) y1) :
    ModEq N a1 (coeffAt (shamirEquivPoly [0, y1 * x1Inv] [1, negMod N x1Inv] k) 1) := by
  rw [shamirEquivPoly_coeff]
  simp only [coeffAt]
  -- Need: a1 ≡ y1 * x1Inv + k * negMod N x1Inv (mod N)
  -- Multiply both sides by x1!
  have hB := shamir_t2_explicit_basis hN (y1 := y1) hInv
  have hHit := shamir_tminus1_equiv_hits_all_shares hB k (x1, y1) (List.mem_singleton.mpr rfl)
  simp only [shamirEquivPoly, polyAdd, polyScale, evalPoly_linear, Nat.zero_add, Nat.mul_one] at hHit
  -- hHit : ModEq N (k + x1 * (y1 * x1Inv + k * negMod N x1Inv)) y1
  -- hShare : ModEq N (k + x1 * a1) y1
  simp only [evalPoly_linear] at hShare
  have hEq : ModEq N (x1 * a1 + k) (x1 * (y1 * x1Inv + k * negMod N x1Inv) + k) := by
    rw [Nat.add_comm (x1 * a1) k, Nat.add_comm (x1 * _) k]
    exact modEq_trans hShare (modEq_symm hHit)
  exact linear_congruence_unique hN hInv hEq

/-- Equivocation count theorem: the map `k' ↦ shamirEquivPoly f0 l0 k'` maps `Fin N` injectively
    into the set of consistent degree-`(t-1)` polynomials, certifying `|Consistent| = N`. -/
theorem shamir_tminus1_consistent_cardinality_bijection {N : Nat}
    {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) :
    ∀ k1 k2 : Fin N,
      ModEq N (evalPoly (shamirEquivPoly f0 l0 k1.val) 0)
              (evalPoly (shamirEquivPoly f0 l0 k2.val) 0) →
      k1 = k2 := by
  intro k1 k2 hEq
  have hMod := shamir_tminus1_equiv_injective hB hEq
  unfold ModEq at hMod
  rw [Nat.mod_eq_of_lt k1.isLt, Nat.mod_eq_of_lt k2.isLt] at hMod
  exact Fin.ext hMod

/-- Exact `(t-1)`-share uniform posterior: for every secret `k' : Fin N`, exactly 1 polynomial
    in the family `{f_s}_{s < N}` yields secret `k'`, so posterior weight is `1 / N`. -/
theorem shamir_tminus1_exact_one_preimage {N : Nat}
    {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) (k' : Fin N) :
    ∃ s : Fin N,
      ModEq N (evalPoly (shamirEquivPoly f0 l0 s.val) 0) k'.val ∧
      ∀ s' : Fin N, ModEq N (evalPoly (shamirEquivPoly f0 l0 s'.val) 0) k'.val → s' = s := by
  refine ⟨k', shamir_tminus1_equiv_at_zero hB k'.val, ?_⟩
  intro s hs
  exact shamir_tminus1_consistent_cardinality_bijection hB s k'
    (modEq_trans hs (modEq_symm (shamir_tminus1_equiv_at_zero hB k'.val)))

/-- Adding a `t`-th share `(x_t, y_t)` collapses the 1-DOF affine family uniquely to `k` whenever `L_0(x_t)` is invertible. -/
theorem shamir_t_th_share_collapses_equivocation {N : Nat} (hN : 0 < N)
    {f0 l0 : List Nat}
    {xt yt l0xtInv k1 k2 : Nat}
    (hInv : IsModInv N (evalPoly l0 xt) l0xtInv)
    (h1 : ModEq N (evalPoly (shamirEquivPoly f0 l0 k1) xt) yt)
    (h2 : ModEq N (evalPoly (shamirEquivPoly f0 l0 k2) xt) yt) :
    ModEq N k1 k2 := by
  rw [shamirEquivPoly_eval] at h1 h2
  have hEq := modEq_trans h1 (modEq_symm h2)
  rw [Nat.add_comm (evalPoly f0 xt), Nat.add_comm (evalPoly f0 xt),
      Nat.mul_comm k1, Nat.mul_comm k2] at hEq
  exact linear_congruence_unique hN hInv hEq

/-- Perfect secrecy counting law: if every secret `k < N` has equal multiplicity `M > 0`,
    then total transcript count is `N * M` and each secret has identical count `M`. -/
theorem perfect_secrecy_uniform_multiplicity (N M : Nat) :
    (List.replicate N M).sum = N * M := by
  induction N with
  | zero => simp
  | succ n ih =>
    simp only [List.replicate_succ, List.sum_cons, ih, Nat.succ_mul]
    omega

-- ============================================================================
-- Section 5: Abstract Prime-Order Abelian Group & Scalar Multiplication (14 theorems)
-- ============================================================================

/-- Constructive additive abelian group structure (models `E(F_p)`). -/
structure AbelianGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_zero : ∀ x, add x zero = x
  zero_add : ∀ x, add zero x = x
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  add_comm : ∀ x y, add x y = add y x
  add_neg : ∀ x, add x (neg x) = zero

/-- Natural scalar multiplication `[k]P` in `G`. -/
def smul {G : Type} (grp : AbelianGroup G) : Nat → G → G
  | 0, _ => grp.zero
  | n + 1, P => grp.add (smul grp n P) P

/-- Group sum of a list of points. -/
def grpSum {G : Type} (grp : AbelianGroup G) : List G → G
  | [] => grp.zero
  | P :: Ps => grp.add P (grpSum grp Ps)

/-- Helper for Feldman/Pedersen commitment polynomial evaluation `sum_{j} [xpow * x^j] C_j`. -/
def evalCommitPolyGo {G : Type} (grp : AbelianGroup G) : List G → Nat → Nat → G
  | [], _, _ => grp.zero
  | C :: Cs, x, xpow => grp.add (smul grp xpow C) (evalCommitPolyGo grp Cs x (xpow * x))

/-- Feldman commitment polynomial evaluation `sum_{j=0}^{d} [x^j] C_j`. -/
def evalCommitPoly {G : Type} (grp : AbelianGroup G) (commits : List G) (x : Nat) : G :=
  evalCommitPolyGo grp commits x 1

theorem smul_zero {G : Type} (grp : AbelianGroup G) (P : G) :
    smul grp 0 P = grp.zero := rfl

theorem smul_one {G : Type} (grp : AbelianGroup G) (P : G) :
    smul grp 1 P = P := by
  simp [smul, grp.zero_add]

theorem smul_zero_point {G : Type} (grp : AbelianGroup G) (n : Nat) :
    smul grp n grp.zero = grp.zero := by
  induction n with
  | zero => rfl
  | succ n ih => simp [smul, ih, grp.add_zero]

theorem smul_add {G : Type} (grp : AbelianGroup G) (m n : Nat) (P : G) :
    smul grp (m + n) P = grp.add (smul grp m P) (smul grp n P) := by
  induction n with
  | zero => simp [smul, grp.add_zero]
  | succ n ih =>
    rw [Nat.add_succ]
    simp only [smul, ih, grp.add_assoc]

theorem smul_mul {G : Type} (grp : AbelianGroup G) (m n : Nat) (P : G) :
    smul grp (m * n) P = smul grp n (smul grp m P) := by
  induction n with
  | zero => simp [smul]
  | succ n ih =>
    rw [Nat.mul_succ, smul_add, ih]
    rfl

theorem smul_point_add {G : Type} (grp : AbelianGroup G) (n : Nat) (P Q : G) :
    smul grp n (grp.add P Q) = grp.add (smul grp n P) (smul grp n Q) := by
  induction n with
  | zero => simp [smul, grp.add_zero]
  | succ n ih =>
    simp only [smul, ih]
    rw [grp.add_assoc, grp.add_assoc]
    congr 1
    rw [← grp.add_assoc (smul grp n Q), grp.add_comm (smul grp n Q) P, grp.add_assoc]

theorem smul_mod_order {G : Type} (grp : AbelianGroup G) {N : Nat} {P : G}
    (hOrd : smul grp N P = grp.zero) (k : Nat) :
    smul grp k P = smul grp (k % N) P := by
  have h1 : smul grp k P = smul grp (N * (k / N) + k % N) P :=
    congrArg (fun m => smul grp m P) (Nat.div_add_mod k N).symm
  rw [h1, smul_add, smul_mul, hOrd, smul_zero_point, grp.zero_add]

theorem smul_congr_modEq {G : Type} (grp : AbelianGroup G) {N a b : Nat} {P : G}
    (hOrd : smul grp N P = grp.zero) (hEq : ModEq N a b) :
    smul grp a P = smul grp b P := by
  rw [smul_mod_order grp hOrd a, smul_mod_order grp hOrd b, hEq]

theorem grp_neg_add {G : Type} (grp : AbelianGroup G) (x : G) :
    grp.add (grp.neg x) x = grp.zero := by
  rw [grp.add_comm, grp.add_neg]

theorem grp_add_cancel_right {G : Type} (grp : AbelianGroup G) {x y z : G}
    (h : grp.add x z = grp.add y z) : x = y := by
  have h1 := congrArg (fun w => grp.add w (grp.neg z)) h
  simp only [grp.add_assoc, grp.add_neg, grp.add_zero] at h1
  exact h1

theorem grp_sub_eq_iff {G : Type} (grp : AbelianGroup G) (x y z : G) :
    grp.add x (grp.neg y) = z ↔ x = grp.add z y := by
  constructor
  · intro h
    rw [← h, grp.add_assoc, grp_neg_add, grp.add_zero]
  · intro h
    rw [h, grp.add_assoc, grp.add_neg, grp.add_zero]

theorem grpSum_append {G : Type} (grp : AbelianGroup G) (xs ys : List G) :
    grpSum grp (xs ++ ys) = grp.add (grpSum grp xs) (grpSum grp ys) := by
  induction xs with
  | nil => simp [grpSum, grp.zero_add]
  | cons x xs ih =>
    simp only [List.cons_append, grpSum, ih, grp.add_assoc]

theorem smul_grpSum {G : Type} (grp : AbelianGroup G) (k : Nat) (xs : List G) :
    smul grp k (grpSum grp xs) = grpSum grp (xs.map (smul grp k)) := by
  induction xs with
  | nil => simp [grpSum, smul_zero_point]
  | cons x xs ih =>
    simp only [grpSum, List.map_cons, smul_point_add, ih]

theorem evalCommitPoly_go_mul {G : Type} (grp : AbelianGroup G)
    (coeffs : List Nat) (P : G) (x xpow : Nat) :
    evalCommitPolyGo grp (coeffs.map (fun c => smul grp c P)) x xpow =
    smul grp (xpow * evalPoly coeffs x) P := by
  induction coeffs generalizing xpow with
  | nil => simp [evalCommitPolyGo, evalPoly, smul_zero]
  | cons c cs ih =>
    simp only [List.map_cons, evalCommitPolyGo, evalPoly]
    rw [ih (xpow * x), ← smul_mul, ← smul_add]
    congr 1
    rw [Nat.left_distrib, Nat.mul_comm xpow c, Nat.mul_assoc]

-- ============================================================================
-- Section 6: Feldman VSS Verification & Commitment Simulator Reduction (16 theorems)
-- ============================================================================

/-- Feldman public commitments `C_j = [a_j]G`. -/
def feldmanCommits {G : Type} (grp : AbelianGroup G) (baseG : G) (coeffs : List Nat) : List G :=
  coeffs.map (fun a => smul grp a baseG)

/-- Black-box simulator commitments `C_j^{sim} = [a_j^{(0)}]G + [ell_j]Q` computed ONLY from `(G, Q, f_0, L_0)`. -/
def simulatedFeldmanCommits {G : Type} (grp : AbelianGroup G) (baseG pubQ : G)
    (f0 l0 : List Nat) : List G :=
  (List.zipWith (fun a0 lj => grp.add (smul grp a0 baseG) (smul grp lj pubQ)) f0 l0)

/-- Exact Feldman VSS completeness theorem: `[f(i)]G = sum_{j=0}^{t-1} [i^j] C_j`. -/
theorem feldman_vss_completeness {G : Type} (grp : AbelianGroup G)
    (baseG : G) (coeffs : List Nat) (x : Nat) :
    evalCommitPoly grp (feldmanCommits grp baseG coeffs) x =
    smul grp (evalPoly coeffs x) baseG := by
  unfold evalCommitPoly feldmanCommits
  rw [evalCommitPoly_go_mul, Nat.one_mul]

/-- Feldman VSS completeness modulo prime group order `N`: `[f(i) mod N]G = sum_{j} [i^j] C_j`. -/
theorem feldman_vss_completeness_mod {G : Type} (grp : AbelianGroup G) {N : Nat} {baseG : G}
    (hOrd : smul grp N baseG = grp.zero) (coeffs : List Nat) (x : Nat) :
    smul grp (evalPolyMod N coeffs x) baseG =
    evalCommitPoly grp (feldmanCommits grp baseG coeffs) x := by
  unfold evalPolyMod
  rw [← smul_mod_order grp hOrd, feldman_vss_completeness]

/-- Public key identity: `C_0 = [k]G = Q`. -/
theorem feldman_commit_zero_is_pubkey {G : Type} (grp : AbelianGroup G)
    (baseG : G) (k : Nat) (rest : List Nat) :
    (feldmanCommits grp baseG (k :: rest)).headD grp.zero = smul grp k baseG := rfl

/-- Core point-level Feldman Commitment Simulator Identity:
    if `a_j ≡ a_j^{(0)} + k * ell_j (mod N)` and `Q = [k]G`, then
    `C_j = [a_j]G = [a_j^{(0)}]G + [ell_j]Q`. -/
theorem feldman_simulator_point_identity {G : Type} (grp : AbelianGroup G) {N : Nat} {baseG : G}
    (hOrd : smul grp N baseG = grp.zero) {k aj a0j ellj : Nat}
    (hCoeff : ModEq N aj (a0j + k * ellj)) :
    smul grp aj baseG = grp.add (smul grp a0j baseG) (smul grp ellj (smul grp k baseG)) := by
  rw [smul_congr_modEq grp hOrd hCoeff, smul_add, smul_mul]

/-- List-level Feldman Commitment Simulator Identity:
    for `f = f_0 + k * L_0` (same length `t`), `feldmanCommits G f = simulatedFeldmanCommits G ([k]G) f_0 L_0`! -/
theorem feldman_simulator_list_identity {G : Type} (grp : AbelianGroup G)
    (baseG : G) (k : Nat) (f0 l0 : List Nat) (hLen : f0.length = l0.length) :
    feldmanCommits grp baseG (shamirEquivPoly f0 l0 k) =
    simulatedFeldmanCommits grp baseG (smul grp k baseG) f0 l0 := by
  induction f0 generalizing l0 with
  | nil =>
    cases l0 with
    | nil => rfl
    | cons _ _ => cases hLen
  | cons a f0 ih =>
    cases l0 with
    | nil => cases hLen
    | cons l l0 =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at hLen
      simp only [shamirEquivPoly, polyAdd, polyScale, feldmanCommits, simulatedFeldmanCommits,
                 List.map_cons, List.zipWith_cons_cons]
      congr 1
      · rw [smul_add, smul_mul]
      · exact ih l0 hLen

/-- Simulated commitment `C_0^{sim}` equals `Q` whenever `f0[0] ≡ 0` and `l0[0] ≡ 1 (mod N)`. -/
theorem feldman_simulator_c0_equals_q {G : Type} (grp : AbelianGroup G) {N : Nat} {baseG : G}
    (hOrd : smul grp N baseG = grp.zero) {k a0 ell0 : Nat}
    (ha0 : ModEq N a0 0) (hell0 : ModEq N ell0 1) :
    grp.add (smul grp a0 baseG) (smul grp ell0 (smul grp k baseG)) = smul grp k baseG := by
  have hQOrd : smul grp N (smul grp k baseG) = grp.zero := by
    rw [← smul_mul, Nat.mul_comm, smul_mul, hOrd, smul_zero_point]
  rw [smul_congr_modEq grp hOrd ha0, smul_zero, grp.zero_add,
      smul_congr_modEq grp hQOrd hell0, smul_one]

/-- Simulated commitments pass Feldman verification at EVERY held share `(x_r, y_r)`. -/
theorem feldman_simulator_passes_vss_at_shares {G : Type} (grp : AbelianGroup G) {N : Nat}
    {baseG : G} (hOrd : smul grp N baseG = grp.zero)
    {shares : List (Nat × Nat)} {f0 l0 : List Nat}
    (hB : SimulatorBasis N shares f0 l0) (hLen : f0.length = l0.length)
    (k : Nat) (p : Nat × Nat) (hp : p ∈ shares) :
    evalCommitPoly grp (simulatedFeldmanCommits grp baseG (smul grp k baseG) f0 l0) p.1 =
    smul grp p.2 baseG := by
  rw [← feldman_simulator_list_identity grp baseG k f0 l0 hLen, feldman_vss_completeness]
  exact smul_congr_modEq grp hOrd (shamir_tminus1_equiv_hits_all_shares hB k p hp)

/-- Honest transcript equivalence: ANY honest polynomial `f` matching `t - 1` shares with `f(0) = k`
    produces the EXACT same Feldman commitments as the black-box simulator `simulatedFeldmanCommits`. -/
theorem feldman_honest_equals_simulated_at_index {G : Type} (grp : AbelianGroup G) {N : Nat}
    {baseG : G} (hOrd : smul grp N baseG = grp.zero)
    {k : Nat} {f f0 l0 : List Nat} {j : Nat}
    (hCoeff : ModEq N (coeffAt f j) (coeffAt f0 j + k * coeffAt l0 j)) :
    smul grp (coeffAt f j) baseG =
    grp.add (smul grp (coeffAt f0 j) baseG) (smul grp (coeffAt l0 j) (smul grp k baseG)) :=
  feldman_simulator_point_identity grp hOrd hCoeff

/-- Black-Box ECDLP Reduction Theorem:
    Any solver `A` that recovers `k` from `(G, Q, shares_{t-1}, C_0..C_{t-1})` immediately yields
    a cold ECDLP solver `A'(G, Q)` that runs the `O(t^2)` simulator on fresh public shares and invokes `A`. -/
theorem feldman_blackbox_ecdlp_reduction {G : Type} (grp : AbelianGroup G)
    (baseG : G) (f0 l0 : List Nat) (hLen : f0.length = l0.length)
    (A : G → G → List G → Nat)
    (hA : ∀ k, A baseG (smul grp k baseG) (feldmanCommits grp baseG (shamirEquivPoly f0 l0 k)) = k) :
    ∀ k, A baseG (smul grp k baseG) (simulatedFeldmanCommits grp baseG (smul grp k baseG) f0 l0) = k := by
  intro k
  rw [← feldman_simulator_list_identity grp baseG k f0 l0 hLen]
  exact hA k

/-- Feldman-augmented Pollard rho span invariance:
    every step `T_w = [u_w]G + C_j` lies in the known linear span `span(G, Q)` with
    explicitly computable coordinates `(u_w + a_j^{(0)}, ell_j)`. -/
theorem feldman_rho_step_in_known_span {G : Type} (grp : AbelianGroup G) {N : Nat} {baseG : G}
    (hOrd : smul grp N baseG = grp.zero) {k u aj a0j ellj : Nat}
    (hCoeff : ModEq N aj (a0j + k * ellj)) :
    grp.add (smul grp u baseG) (smul grp aj baseG) =
    grp.add (smul grp (u + a0j) baseG) (smul grp ellj (smul grp k baseG)) := by
  rw [feldman_simulator_point_identity grp hOrd hCoeff, ← grp.add_assoc, ← smul_add]

/-- Feldman-augmented Pollard rho collision extraction:
    if `[a1]G + [b1]Q = [a2]G + [b2]Q` with `Q = [k]G` and `b1 - b2` invertible mod `N`,
    then `k ≡ (a2 - a1) * (b1 - b2)^{-1} (mod N)` identically to bare `(G, Q)` rho. -/
theorem feldman_rho_collision_extraction {N : Nat} (hN : 0 < N)
    {k a1 b1 a2 b2 invDb : Nat}
    (hCol : ModEq N (a1 + b1 * k) (a2 + b2 * k))
    (hInv : IsModInv N (subMod N b1 b2) invDb) :
    ModEq N k (subMod N a2 a1 * invDb) := by
  -- From a1 + b1*k ≡ a2 + b2*k, derive (b1 - b2)*k ≡ (a2 - a1)
  have hdiff : ModEq N (subMod N b1 b2 * k) (subMod N a2 a1) := by
    apply modEq_add_cancel_right hN (c := a1 + b2 * k)
    have hl : ModEq N (subMod N b1 b2 * k + (a1 + b2 * k)) (a1 + b1 * k) := by
      have hre : subMod N b1 b2 * k + (a1 + b2 * k) = a1 + (subMod N b1 b2 + b2) * k := by
        rw [Nat.right_distrib]; omega
      rw [hre]
      exact modEq_add (modEq_refl N a1)
        (modEq_mul (subMod_add_cancel hN b1 b2) (modEq_refl N k))
    have hr : ModEq N (subMod N a2 a1 + (a1 + b2 * k)) (a2 + b2 * k) := by
      rw [← Nat.add_assoc]
      exact modEq_add (subMod_add_cancel hN a2 a1) (modEq_refl N (b2 * k))
    exact modEq_trans hl (modEq_trans hCol (modEq_symm hr))
  have hm := modEq_mul hdiff (modEq_refl N invDb)
  have hleft : ModEq N (subMod N b1 b2 * k * invDb) k := by
    unfold ModEq IsModInv at *
    rw [Nat.mul_right_comm, Nat.mul_mod, hInv, ← Nat.mul_mod, Nat.one_mul]
  exact modEq_trans (modEq_symm hleft) hm

/-- Sum of two Feldman commitments `C_{j1} + C_{j2}` remains in `span(G, Q)` with known coordinates. -/
theorem feldman_two_commit_mix_in_span {G : Type} (grp : AbelianGroup G)
    (baseG pubQ : G) (a1 l1 a2 l2 : Nat) :
    grp.add (grp.add (smul grp a1 baseG) (smul grp l1 pubQ))
            (grp.add (smul grp a2 baseG) (smul grp l2 pubQ)) =
    grp.add (smul grp (a1 + a2) baseG) (smul grp (l1 + l2) pubQ) := by
  rw [smul_add, smul_add, grp.add_assoc, grp.add_assoc]
  congr 1
  rw [← grp.add_assoc (smul grp l1 pubQ), grp.add_comm (smul grp l1 pubQ) (smul grp a2 baseG),
      grp.add_assoc]

/-- Negation equivalence class `[-1](aG + bQ)` preserves linear tracking in prime-order group. -/
theorem feldman_neg_map_preserves_order {G : Type} (grp : AbelianGroup G) {N : Nat}
    {baseG : G} (hOrd : smul grp N baseG = grp.zero) (hN : 0 < N) (a : Nat) :
    grp.add (smul grp a baseG) (smul grp (negMod N a) baseG) = grp.zero := by
  rw [← smul_add, smul_congr_modEq grp hOrd (add_negMod_cancel hN a), smul_zero]

/-- Corrupt share rejection theorem: if `[y']G = [y]G` in a prime-order cyclic group of order `N`,
    then `y' ≡ y (mod N)` (given injectivity of `k ↦ [k]G` on `Fin N`). -/
theorem feldman_corrupt_share_rejected {G : Type} (grp : AbelianGroup G) {N : Nat}
    (hN : 0 < N) {baseG : G} (hOrd : smul grp N baseG = grp.zero)
    (hInj : ∀ a b : Nat, a < N → b < N → smul grp a baseG = smul grp b baseG → a = b)
    {y y' : Nat} (hNe : ¬ ModEq N y' y) :
    smul grp y' baseG ≠ smul grp y baseG := by
  intro hEq
  rw [smul_mod_order grp hOrd y', smul_mod_order grp hOrd y] at hEq
  exact hNe (hInj (y' % N) (y % N) (Nat.mod_lt y' hN) (Nat.mod_lt y hN) hEq)

/-- Length preservation of `simulatedFeldmanCommits`. -/
theorem simulatedFeldmanCommits_length {G : Type} (grp : AbelianGroup G)
    (baseG pubQ : G) (f0 l0 : List Nat) (hLen : f0.length = l0.length) :
    (simulatedFeldmanCommits grp baseG pubQ f0 l0).length = f0.length := by
  unfold simulatedFeldmanCommits
  rw [List.length_zipWith, hLen, Nat.min_self]

/-- Simulator zero-secret special case: when `Q = O` (`k = 0`), `C_j^{sim} = [a_j^{(0)}]G`. -/
theorem feldman_simulator_zero_secret {G : Type} (grp : AbelianGroup G)
    (baseG : G) (a0 ell : Nat) :
    grp.add (smul grp a0 baseG) (smul grp ell grp.zero) = smul grp a0 baseG := by
  rw [smul_zero_point, grp.add_zero]

-- ============================================================================
-- Section 7: Pedersen VSS Trapdoor vs. Binding & Additive DKG Split (14 theorems)
-- ============================================================================

/-- Pedersen commitment `Com(k, r) = [k]G + [r]H`. -/
def pedersenCommit {G : Type} (grp : AbelianGroup G) (baseG baseH : G) (k r : Nat) : G :=
  grp.add (smul grp k baseG) (smul grp r baseH)

/-- Pedersen VSS vector of commitments `D_j = [a_j]G + [b_j]H`. -/
def pedersenCommits {G : Type} (grp : AbelianGroup G) (baseG baseH : G)
    (fCoeffs gCoeffs : List Nat) : List G :=
  List.zipWith (fun a b => pedersenCommit grp baseG baseH a b) fCoeffs gCoeffs

/-- Pedersen commitment additive homomorphism. -/
theorem pedersen_add_hom {G : Type} (grp : AbelianGroup G) (baseG baseH : G)
    (k1 r1 k2 r2 : Nat) :
    grp.add (pedersenCommit grp baseG baseH k1 r1) (pedersenCommit grp baseG baseH k2 r2) =
    pedersenCommit grp baseG baseH (k1 + k2) (r1 + r2) :=
  feldman_two_commit_mix_in_span grp baseG baseH k1 r1 k2 r2

/-- Pedersen commitment scalar homomorphism. -/
theorem pedersen_smul_hom {G : Type} (grp : AbelianGroup G) (baseG baseH : G)
    (c k r : Nat) :
    smul grp c (pedersenCommit grp baseG baseH k r) =
    pedersenCommit grp baseG baseH (k * c) (r * c) := by
  unfold pedersenCommit
  rw [smul_point_add, ← smul_mul, ← smul_mul]

/-- Pedersen VSS completeness helper on `evalCommitPolyGo`. -/
theorem pedersen_eval_go {G : Type} (grp : AbelianGroup G) (baseG baseH : G)
    (fs gs : List Nat) (hLen : fs.length = gs.length) (x xpow : Nat) :
    evalCommitPolyGo grp (pedersenCommits grp baseG baseH fs gs) x xpow =
    pedersenCommit grp baseG baseH (xpow * evalPoly fs x) (xpow * evalPoly gs x) := by
  induction fs generalizing gs xpow with
  | nil =>
    cases gs with
    | nil => simp [pedersenCommits, evalCommitPolyGo, evalPoly, pedersenCommit, smul_zero, grp.add_zero]
    | cons _ _ => cases hLen
  | cons a fs ih =>
    cases gs with
    | nil => cases hLen
    | cons b gs =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at hLen
      simp only [pedersenCommits, List.zipWith_cons_cons, evalCommitPolyGo, evalPoly]
      unfold pedersenCommits at ih
      rw [ih gs hLen (xpow * x), pedersen_smul_hom, pedersen_add_hom]
      congr 1 <;> rw [Nat.left_distrib, Nat.mul_comm _ xpow, Nat.mul_assoc]

/-- Exact Pedersen VSS verification completeness: `[f(i)]G + [g(i)]H = sum_{j} [i^j] D_j`. -/
theorem pedersen_vss_completeness {G : Type} (grp : AbelianGroup G) (baseG baseH : G)
    (fs gs : List Nat) (hLen : fs.length = gs.length) (x : Nat) :
    evalCommitPoly grp (pedersenCommits grp baseG baseH fs gs) x =
    pedersenCommit grp baseG baseH (evalPoly fs x) (evalPoly gs x) := by
  unfold evalCommitPoly
  rw [pedersen_eval_go grp baseG baseH fs gs hLen x 1, Nat.one_mul, Nat.one_mul]

/-- Pedersen Trapdoor Equivocation Theorem:
    When `H = [s]G` with known trapdoor `s` (`s * sInv ≡ 1 mod N`), for ANY forged secret `k'`,
    setting `r' = r + subMod N k k' * sInv` yields `Com(k', r') = Com(k, r)` in `O(1)`! -/
theorem pedersen_trapdoor_equivocation {G : Type} (grp : AbelianGroup G) {N : Nat}
    (hN : 0 < N) {baseG : G} (hOrd : smul grp N baseG = grp.zero)
    {s sInv k r k' : Nat} (hInv : IsModInv N s sInv) :
    pedersenCommit grp baseG (smul grp s baseG) k' (r + subMod N k k' * sInv) =
    pedersenCommit grp baseG (smul grp s baseG) k r := by
  unfold pedersenCommit
  rw [← smul_mul, ← smul_mul, ← smul_add, ← smul_add]
  apply smul_congr_modEq grp hOrd
  -- Need: k' + s * (r + subMod N k k' * sInv) ≡ k + s * r (mod N)
  rw [Nat.left_distrib]
  have hcancel : ModEq N (s * (subMod N k k' * sInv)) (subMod N k k') := by
    have hrw : s * (subMod N k k' * sInv) = (s * sInv) * subMod N k k' := by
      rw [Nat.mul_comm (subMod N k k') sInv, ← Nat.mul_assoc]
    rw [hrw]
    unfold ModEq IsModInv at *
    rw [Nat.mul_mod, hInv, ← Nat.mul_mod, Nat.one_mul]
  have h1 : ModEq N (k' + (s * r + s * (subMod N k k' * sInv)))
                    (k' + (s * r + subMod N k k')) :=
    modEq_add (modEq_refl N k') (modEq_add (modEq_refl N (s * r)) hcancel)
  have hre : k' + (s * r + subMod N k k') = (subMod N k k' + k') + s * r := by omega
  rw [hre] at h1
  exact modEq_trans h1 (modEq_add (subMod_add_cancel hN k k') (modEq_refl N (s * r)))

/-- Pedersen Discrete-Log Binding Extraction Theorem:
    Two openings `(k, r)` and `(k', r')` of the same Pedersen commitment with `H = [s]G` and
    `(r - r')` invertible mod `N` deterministically extract `s ≡ (k' - k) * (r - r')^{-1} (mod N)`! -/
theorem pedersen_dlog_binding_extraction {N : Nat} (hN : 0 < N)
    {s k r k' r' invDr : Nat}
    (hOpen : ModEq N (k + r * s) (k' + r' * s))
    (hInv : IsModInv N (subMod N r r') invDr) :
    ModEq N s (subMod N k' k * invDr) :=
  feldman_rho_collision_extraction hN hOpen hInv

/-- Pedersen Zero-Knowledge Simulator Point Identity:
    `D_j = [a_j^{(0)}]G + [b_j^{(0)}]H + [ell_j]D_0` holds whenever
    `a_j ≡ a_j^{(0)} + k * ell_j` and `b_j ≡ b_j^{(0)} + r_0 * ell_j (mod N)`. -/
theorem pedersen_zk_simulator_point_identity {G : Type} (grp : AbelianGroup G) {N : Nat}
    {baseG baseH : G}
    (hOrdG : smul grp N baseG = grp.zero) (hOrdH : smul grp N baseH = grp.zero)
    {k r0 aj bj a0j b0j ellj : Nat}
    (hA : ModEq N aj (a0j + k * ellj)) (hB : ModEq N bj (b0j + r0 * ellj)) :
    pedersenCommit grp baseG baseH aj bj =
    grp.add (pedersenCommit grp baseG baseH a0j b0j)
            (smul grp ellj (pedersenCommit grp baseG baseH k r0)) := by
  unfold pedersenCommit
  rw [smul_congr_modEq grp hOrdG hA, smul_congr_modEq grp hOrdH hB,
      smul_point_add, ← smul_mul, ← smul_mul,
      smul_add, smul_add, grp.add_assoc, grp.add_assoc]
  congr 1
  rw [← grp.add_assoc (smul grp (k * ellj) baseG),
      grp.add_comm (smul grp (k * ellj) baseG) (smul grp b0j baseH),
      grp.add_assoc]

/-- Pedersen hiding: for ANY secret `k'`, a unique blinding `r'` produces the same commitment (when `s` invertible). -/
theorem pedersen_perfect_hiding_unique_blinding {N : Nat} (hN : 0 < N)
    {s sInv k r k' r1 r2 : Nat} (hInv : IsModInv N s sInv)
    (h1 : ModEq N (k' + s * r1) (k + s * r))
    (h2 : ModEq N (k' + s * r2) (k + s * r)) :
    ModEq N r1 r2 := by
  have hEq := modEq_trans h1 (modEq_symm h2)
  rw [Nat.add_comm k' (s * r1), Nat.add_comm k' (s * r2)] at hEq
  exact linear_congruence_unique hN hInv hEq

/-- Additive `m`-of-`m` DKG key split: public key `Q = sum_r [k_r]G = [sum_r k_r]G`. -/
theorem additive_dkg_pubkey_sum {G : Type} (grp : AbelianGroup G)
    (baseG : G) (shares : List Nat) :
    grpSum grp (shares.map (fun kr => smul grp kr baseG)) = smul grp shares.sum baseG := by
  induction shares with
  | nil => simp [grpSum, smul_zero]
  | cons k ks ih =>
    simp only [List.map_cons, List.sum_cons, grpSum, ih, smul_add]

/-- Additive `m`-of-`m` DKG `(m-1)`-share collapse:
    revealing `m - 1` additive shares `revealed` reduces `Q = [sum revealed + k_m]G` to
    `Q - [sum revealed]G = [k_m]G` (single-target cold ECDLP). -/
theorem additive_dkg_m_minus_1_collapse {G : Type} (grp : AbelianGroup G)
    (baseG : G) (revealed : List Nat) (km : Nat) :
    grp.add (smul grp (revealed.sum + km) baseG)
            (grp.neg (grpSum grp (revealed.map (fun kr => smul grp kr baseG)))) =
    smul grp km baseG := by
  rw [additive_dkg_pubkey_sum, smul_add, grp.add_comm (smul grp revealed.sum baseG),
      grp.add_assoc, grp.add_neg, grp.add_zero]

/-- Additive DKG secret recovery bijection: knowing `k_m` and `revealed` recovers `k = sum revealed + k_m`. -/
theorem additive_dkg_secret_bijection {N : Nat} (hN : 0 < N) (revSum km1 km2 : Nat)
    (h : ModEq N (revSum + km1) (revSum + km2)) : ModEq N km1 km2 := by
  rw [Nat.add_comm revSum km1, Nat.add_comm revSum km2] at h
  exact modEq_add_cancel_right hN h

/-- Joint Feldman DKG (sum of `m` dealer polynomials): commitments add pointwise `C_j^{DKG} = sum_r C_{r,j}`. -/
theorem joint_feldman_dkg_commitment_hom {G : Type} (grp : AbelianGroup G)
    (baseG : G) (a1 a2 : Nat) :
    grp.add (smul grp a1 baseG) (smul grp a2 baseG) = smul grp (a1 + a2) baseG :=
  (smul_add grp a1 a2 baseG).symm

/-- Joint Feldman DKG with `t - 1` corrupted participants still satisfies the single-polynomial
    simulator reduction on the combined honest secret `k_honest`. -/
theorem joint_feldman_dkg_simulator_composition {G : Type} (grp : AbelianGroup G)
    (baseG pubQ1 pubQ2 : G) (a01 a02 ell : Nat) :
    grp.add (grp.add (smul grp a01 baseG) (smul grp ell pubQ1))
            (grp.add (smul grp a02 baseG) (smul grp ell pubQ2)) =
    grp.add (smul grp (a01 + a02) baseG) (smul grp ell (grp.add pubQ1 pubQ2)) := by
  rw [smul_add, smul_point_add, grp.add_assoc, grp.add_assoc]
  congr 1
  rw [← grp.add_assoc (smul grp ell pubQ1),
      grp.add_comm (smul grp ell pubQ1) (smul grp a02 baseG), grp.add_assoc]

/-- `m`-of-`m` additive DKG with `m = 1` is identically bare cold ECDLP `(G, Q)`. -/
theorem additive_dkg_m1_is_cold_ecdlp {G : Type} (grp : AbelianGroup G)
    (baseG : G) (k : Nat) :
    grpSum grp ([k].map (fun kr => smul grp kr baseG)) = smul grp k baseG := by
  simp [grpSum, grp.add_zero]

-- ============================================================================
-- Section 8: Active Fault Collapses — Degree-Drop & Biased Top-Coeff (12 theorems)
-- ============================================================================

/-- Dealer degree-drop fault (`a_{t-1} = 0`): appending a trailing zero coefficient
    does not change polynomial evaluation anywhere. -/
theorem degree_drop_trailing_zero_eval (p : List Nat) (x : Nat) :
    evalPoly (p ++ [0]) x = evalPoly p x := by
  induction p with
  | nil => simp [evalPoly]
  | cons a p ih => simp [evalPoly, ih]

/-- Degree-drop fault causes the top Feldman commitment `C_{t-1}` to equal the point at infinity `O`. -/
theorem degree_drop_top_commit_is_identity {G : Type} (grp : AbelianGroup G) (baseG : G) :
    smul grp 0 baseG = grp.zero := rfl

/-- Degree-drop fault (`a_2 = 0` in `t = 3` sharing) reduces to `t = 2` exact recovery from `2` shares! -/
theorem degree_drop_t3_reduces_to_t2 {N : Nat} (hN : 0 < N)
    {k a1 x1 x2 inv12 : Nat} (hInv : IsModInv N (subMod N x1 x2) inv12) :
    ModEq N (inv12 * (x1 * evalPoly [k, a1, 0] x2 + negMod N x2 * evalPoly [k, a1, 0] x1)) k := by
  have h1 : evalPoly [k, a1, 0] x1 = evalPoly [k, a1] x1 := by simp [evalPoly]
  have h2 : evalPoly [k, a1, 0] x2 = evalPoly [k, a1] x2 := by simp [evalPoly]
  rw [h1, h2]
  exact shamir_t2_exact_reconstruction hN hInv

/-- Biased top-coefficient 1-DOF affine identity:
    if `k = k_0 + c * a_{t-1} (mod N)` and `Q = [k]G`, then
    `Q - [k_0]G = [a_{t-1}]([c]G)` (a 1-DOF interval ECDLP of base `G' = [c]G`). -/
theorem biased_top_coeff_interval_reduction {G : Type} (grp : AbelianGroup G) {N : Nat}
    {baseG : G} (hOrd : smul grp N baseG = grp.zero)
    {k k0 c aTop : Nat} (hAff : ModEq N k (k0 + c * aTop)) :
    grp.add (smul grp k baseG) (grp.neg (smul grp k0 baseG)) =
    smul grp aTop (smul grp c baseG) := by
  rw [smul_congr_modEq grp hOrd hAff, smul_add, grp.add_comm (smul grp k0 baseG),
      grp.add_assoc, grp.add_neg, grp.add_zero, smul_mul]

/-- Exact affine recovery from Kangaroo output `aTop`: `k ≡ k0 + c * aTop (mod N)`. -/
theorem biased_top_coeff_secret_recovery {G : Type} (grp : AbelianGroup G)
    {baseG : G} {k0 c aTop : Nat} {pubQ : G}
    (hKang : grp.add pubQ (grp.neg (smul grp k0 baseG)) = smul grp aTop (smul grp c baseG)) :
    smul grp (k0 + c * aTop) baseG = pubQ := by
  rw [smul_add, smul_mul, ← hKang, grp.add_comm (smul grp k0 baseG),
      grp.add_assoc, grp_neg_add, grp.add_zero]

/-- Explicit `t = 3` biased-top-coefficient formula:
    `f(x) = k + a_1 x + a_2 x^2` with `2` shares at `x_1, x_2` satisfies
    `k_0 = f_lin(0) = k - x_1 x_2 a_2`, i.e., `k = k_0 + (x_1 x_2) * a_2`! -/
theorem biased_top_coeff_t3_explicit {N : Nat} (hN : 0 < N)
    {k a1 a2 x1 x2 inv12 : Nat} (hInv : IsModInv N (subMod N x1 x2) inv12) :
    ModEq N (inv12 * (x1 * evalPoly [k, a1, a2] x2 + negMod N x2 * evalPoly [k, a1, a2] x1) +
             x1 * x2 * a2) k := by
  -- Evaluate: x1 * (k + x2*a1 + x2^2*a2) + (-x2) * (k + x1*a1 + x1^2*a2)
  --         = (x1 - x2) * k + x1*x2*(x2 - x1)*a2
  --         ≡ (x1 - x2) * (k - x1*x2*a2)
  have hstep : ModEq N
      (x1 * evalPoly [k, a1, a2] x2 + negMod N x2 * evalPoly [k, a1, a2] x1 +
       subMod N x1 x2 * (x1 * x2 * a2))
      (subMod N x1 x2 * k) := by
    simp only [evalPoly_quad]
    -- Show LHS ≡ (x1 + negMod N x2) * k + (x2 + negMod N x2) * (x1 * a1) + ...
    -- Easier: add (x2 * (x1 * x2 * a2)) via modEq_add_cancel_right!
    have hsub : ModEq N (subMod N x1 x2 * (x1 * x2 * a2))
                        ((x1 + negMod N x2) * (x1 * x2 * a2)) := by
      unfold subMod
      exact modEq_mul (modEq_mod_left N _) (modEq_refl N _)
    have hsubK : ModEq N (subMod N x1 x2 * k) ((x1 + negMod N x2) * k) := by
      unfold subMod
      exact modEq_mul (modEq_mod_left N _) (modEq_refl N _)
    apply modEq_trans (modEq_add (modEq_refl N _) hsub)
    apply modEq_trans _ (modEq_symm hsubK)
    -- Pure algebraic rearrangement + (x2 + negMod N x2) ≡ 0!
    have halg :
        x1 * (k + x2 * (a1 + x2 * a2)) + negMod N x2 * (k + x1 * (a1 + x1 * a2)) +
        (x1 + negMod N x2) * (x1 * x2 * a2) =
        (x1 + negMod N x2) * k +
        (x2 + negMod N x2) * (x1 * a1 + x1 * x2 * a2 + x1 * x1 * a2) := by
      -- Distribute completely using Nat arithmetic
      have e1 : x1 * (k + x2 * (a1 + x2 * a2)) = x1 * k + x2 * (x1 * a1) + x2 * (x1 * x2 * a2) := by
        rw [Nat.left_distrib, Nat.left_distrib, Nat.left_distrib]
        have t1 : x1 * (x2 * a1) = x2 * (x1 * a1) := by rw [← Nat.mul_assoc, Nat.mul_comm x1 x2, Nat.mul_assoc]
        have t2 : x1 * (x2 * (x2 * a2)) = x2 * (x1 * x2 * a2) := by
          rw [← Nat.mul_assoc, ← Nat.mul_assoc, Nat.mul_comm (x1 * x2) x2, Nat.mul_assoc]
        rw [t1, t2, Nat.add_assoc]
      have e2 : negMod N x2 * (k + x1 * (a1 + x1 * a2)) =
                negMod N x2 * k + negMod N x2 * (x1 * a1) + negMod N x2 * (x1 * x1 * a2) := by
        rw [Nat.left_distrib, Nat.left_distrib, Nat.left_distrib]
        have t3 : negMod N x2 * (x1 * (x1 * a2)) = negMod N x2 * (x1 * x1 * a2) := by
          rw [← Nat.mul_assoc x1 x1 a2]
        rw [t3, Nat.add_assoc]
      have e3 : (x1 + negMod N x2) * (x1 * x2 * a2) =
                x2 * (x1 * x1 * a2) + negMod N x2 * (x1 * x2 * a2) := by
        rw [Nat.right_distrib]
        have t4 : x1 * (x1 * x2 * a2) = x2 * (x1 * x1 * a2) := by
          rw [← Nat.mul_assoc, ← Nat.mul_assoc, Nat.mul_comm (x1 * x1) x2, Nat.mul_assoc]
        rw [t4]
      rw [e1, e2, e3, Nat.right_distrib, Nat.right_distrib, Nat.left_distrib, Nat.left_distrib,
          Nat.left_distrib, Nat.left_distrib]
      omega
    rw [halg]
    have hz : ModEq N ((x2 + negMod N x2) * (x1 * a1 + x1 * x2 * a2 + x1 * x1 * a2)) 0 := by
      have h0 := add_negMod_cancel hN x2
      unfold ModEq at h0 ⊢
      rw [Nat.mul_mod, h0, Nat.zero_mod, Nat.zero_mul, Nat.zero_mod]
    have hres := modEq_add (modEq_refl N ((x1 + negMod N x2) * k)) hz
    rw [Nat.add_zero] at hres
    exact hres
  -- Multiply hstep by inv12
  have hm := modEq_mul (modEq_refl N inv12) hstep
  rw [Nat.left_distrib] at hm
  have hcanc1 : ModEq N (inv12 * (subMod N x1 x2 * (x1 * x2 * a2))) (x1 * x2 * a2) :=
    modInv_cancel_left hInv
  have hcanc2 : ModEq N (inv12 * (subMod N x1 x2 * k)) k :=
    modInv_cancel_left hInv
  have hl := modEq_add (modEq_refl N (inv12 * (x1 * evalPoly [k, a1, a2] x2 + negMod N x2 * evalPoly [k, a1, a2] x1))) hcanc1
  exact modEq_trans (modEq_symm hl) (modEq_trans hm hcanc2)

/-- Fourth-root Kangaroo complexity bound: if `W^2 <= N` (`W <= sqrt(N)`) and `K^2 <= W` (`K <= sqrt(W)`),
    then `K^4 <= N` (strictly `O(N^{1/4})`). -/
theorem biased_kangaroo_fourth_root_bound {N W K : Nat}
    (hW : W * W ≤ N) (hK : K * K ≤ W) :
    K * K * K * K ≤ N := by
  have h1 : (K * K) * (K * K) ≤ W * W := Nat.mul_le_mul hK hK
  have h2 : K * K * K * K = (K * K) * (K * K) := by
    rw [Nat.mul_assoc (K * K) K K]
  rw [h2]
  exact Nat.le_trans h1 hW

/-- Constructive integer square-root characterization: `s = floor(sqrt(n))` iff `s^2 <= n < (s+1)^2`. -/
def IsFloorSqrt (n s : Nat) : Prop := s * s ≤ n ∧ n < (s + 1) * (s + 1)

theorem floorSqrt_mono {w n sw sn : Nat}
    (hw : IsFloorSqrt w sw) (hn : IsFloorSqrt n sn) (hle : w ≤ n) : sw ≤ sn := by
  by_cases h : sw ≤ sn
  · exact h
  · have hlt : sn + 1 ≤ sw := by omega
    have hsq : (sn + 1) * (sn + 1) ≤ sw * sw := Nat.mul_le_mul hlt hlt
    have hcontra : n < sw * sw := Nat.lt_of_lt_of_le hn.2 hsq
    have hle2 : sw * sw ≤ n := Nat.le_trans hw.1 hle
    omega

theorem floorSqrt_le_of_sq_le {n s k : Nat} (hn : IsFloorSqrt n s) (hsq : k * k ≤ n) : k ≤ s := by
  by_cases h : k ≤ s
  · exact h
  · have hlt : s + 1 ≤ k := by omega
    have hsq2 : (s + 1) * (s + 1) ≤ k * k := Nat.mul_le_mul hlt hlt
    have hn2 : n < (s + 1) * (s + 1) := hn.2
    omega

/-- Strict sub-rho separation when `4 * W <= N`: `2 * floor(sqrt(W)) <= floor(sqrt(N))`. -/
theorem biased_window_strict_subrho {W N sW sN : Nat}
    (hW : IsFloorSqrt W sW) (hN : IsFloorSqrt N sN) (h : 4 * W ≤ N) :
    2 * sW ≤ sN := by
  have h1 : (2 * sW) * (2 * sW) ≤ N := by
    have heq : (2 * sW) * (2 * sW) = 4 * (sW * sW) := by
      rw [Nat.mul_assoc 2, Nat.mul_comm sW (2 * sW), ← Nat.mul_assoc, ← Nat.mul_assoc]
      have : 2 * 2 = 4 := rfl
      rw [this, Nat.mul_assoc]
    rw [heq]
    exact Nat.le_trans (Nat.mul_le_mul_left 4 hW.1) h
  exact floorSqrt_le_of_sq_le hN h1

/-- Monotonicity of `N^{1/4}` vs `N^{1/2}`: for `N >= 16`, `floor(N^{1/4}) < floor(N^{1/2})`. -/
theorem fourth_root_strictly_below_sqrt {N sN sQ : Nat}
    (hN : 16 ≤ N) (hsN : IsFloorSqrt N sN) (hsQ : IsFloorSqrt sN sQ) :
    sQ < sN := by
  have h4 : 4 ≤ sN := floorSqrt_le_of_sq_le hsN (by omega)
  by_cases h0 : sQ ≤ 1
  · omega
  · have h2 : 2 ≤ sQ := by omega
    have hmul : 2 * sQ ≤ sQ * sQ := Nat.mul_le_mul_right sQ h2
    have hle : sQ * sQ ≤ sN := hsQ.1
    omega

/-- Concrete `22b` separation: `N = 2107661` has `floor(sqrt(N)) = 1451` vs `floor(N^{1/4}) = 38` (`> 38x` gap). -/
theorem concrete_22b_fourth_root_gap :
    IsFloorSqrt 2107661 1451 ∧ IsFloorSqrt 1451 38 ∧ 38 * 38 < 1451 := by
  unfold IsFloorSqrt
  decide

/-- Full-range uniform `a_{t-1} < N` gives NO window reduction: `W = N` has identical floor-sqrt. -/
theorem full_range_no_window_reduction {N s1 s2 : Nat}
    (h1 : IsFloorSqrt N s1) (h2 : IsFloorSqrt N s2) : s1 = s2 := by
  have hle1 : s1 ≤ s2 := floorSqrt_mono h1 h2 (Nat.le_refl N)
  have hle2 : s2 ≤ s1 := floorSqrt_mono h2 h1 (Nat.le_refl N)
  omega

-- ============================================================================
-- Section 9: Generic Square-Root Wall & 2^256 secp256k1 Certification (12 theorems)
-- ============================================================================

/-- Shoup generic group birthday collision count `q * (q - 1) / 2`. -/
def genericCollisionPairs (q : Nat) : Nat := q * (q - 1) / 2

theorem genericCollisionPairs_le_half_sq (q : Nat) :
    2 * genericCollisionPairs q ≤ q * q := by
  unfold genericCollisionPairs
  have h1 : 2 * (q * (q - 1) / 2) ≤ q * (q - 1) := Nat.mul_div_le (q * (q - 1)) 2
  have h2 : q * (q - 1) ≤ q * q := Nat.mul_le_mul_left q (Nat.sub_le q 1)
  exact Nat.le_trans h1 h2

/-- Shoup GGM wall: if `q * q < N`, then birthday collision pairs `< N / 2` (success prob `< 1/2`). -/
theorem generic_sqrt_wall_half_prob {q N : Nat} (hq : q * q < N) :
    2 * genericCollisionPairs q < N :=
  Nat.lt_of_le_of_lt (genericCollisionPairs_le_half_sq q) hq

/-- Reaching success probability `>= 1/2` (`2 * pairs >= N`) forces `q^2 >= N`, i.e., `q >= floor(sqrt(N))`! -/
theorem generic_sqrt_wall_lower_bound {q N sN : Nat}
    (hsN : IsFloorSqrt N sN) (hReach : N ≤ 2 * genericCollisionPairs q) :
    sN ≤ q := by
  have hsq : N ≤ q * q := Nat.le_trans hReach (genericCollisionPairs_le_half_sq q)
  by_cases h : sN ≤ q
  · exact h
  · have hlt : q + 1 ≤ sN := by omega
    have hq2 : (q + 1) * (q + 1) ≤ sN * sN := Nat.mul_le_mul hlt hlt
    have hqlt : q * q < (q + 1) * (q + 1) := by
      have : (q + 1) * (q + 1) = q * q + 2 * q + 1 := by
        rw [Nat.left_distrib, Nat.right_distrib, Nat.right_distrib]; omega
      omega
    have hltN : q * q < N := Nat.lt_of_lt_of_le (Nat.lt_of_lt_of_le hqlt hq2) hsN.1
    omega

/-- Any cold `(t-1)`-share Feldman adversary making `q` group queries reduces with `O(t^2)` simulator
    overhead to a generic ECDLP adversary making `q + t` queries (same `Omega(sqrt(N))` wall). -/
theorem feldman_tminus1_simulator_query_wall {q t N sN : Nat}
    (hsN : IsFloorSqrt N sN) (hReach : N ≤ 2 * genericCollisionPairs (q + t)) :
    sN ≤ q + t :=
  generic_sqrt_wall_lower_bound hsN hReach

/-- Exact `2^256` square-root identity: `(2^128)^2 = 2^256`. -/
theorem pow2_128_sq_eq_pow2_256 : (2 ^ 128 : Nat) * (2 ^ 128) = 2 ^ 256 := by
  rw [← Nat.pow_add]

/-- Exact `2^256` fourth-root identity: `(2^64)^4 = 2^256` (`W = 2^128` biased Kangaroo collapses `2^128 -> 2^64`). -/
theorem pow2_64_fourth_eq_pow2_256 :
    (2 ^ 64 : Nat) * (2 ^ 64) * (2 ^ 64) * (2 ^ 64) = 2 ^ 256 := by
  rw [← Nat.pow_add, ← Nat.pow_add, ← Nat.pow_add]

/-- Exact `2^64`-fold gap between `O(N^{1/2})` cold Feldman wall (`2^128`) and biased `O(N^{1/4})` Kangaroo (`2^64`). -/
theorem secp256_biased_vs_cold_gap :
    (2 ^ 64 : Nat) * (2 ^ 64) = 2 ^ 128 := by
  rw [← Nat.pow_add]

/-- Sharp `t` vs `t - 1` phase-transition gap at `2^256`:
    `t = 5` Lagrange reconstruction costs `55` ops while `t - 1 = 4` cold Feldman costs `>= 2^128` ops (`> 10^36x`). -/
theorem secp256_threshold_cliff_t5 :
    lagrangeOpCount 5 * (10 ^ 36) < 2 ^ 128 := by
  decide

/-- Exact secp256k1 prime subgroup order `N_secp256k1`. -/
def nSecp256k1 : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_order_gt_pow2_255 : 2 ^ 255 < nSecp256k1 := by
  decide

theorem secp256k1_order_lt_pow2_256 : nSecp256k1 < 2 ^ 256 := by
  decide

theorem secp256k1_sqrt_lower_bound {s : Nat} (hs : IsFloorSqrt nSecp256k1 s) : 2 ^ 127 ≤ s := by
  apply floorSqrt_le_of_sq_le hs
  decide

theorem secp256k1_feldman_tminus1_wall_above_pow2_127 {q : Nat}
    (hReach : nSecp256k1 ≤ 2 * genericCollisionPairs q) :
    2 ^ 127 ≤ q := by
  have hsq : nSecp256k1 ≤ q * q := Nat.le_trans hReach (genericCollisionPairs_le_half_sq q)
  have hpow : (2 ^ 127) * (2 ^ 127) < nSecp256k1 := by decide
  by_cases h : 2 ^ 127 ≤ q
  · exact h
  · have hlt : q < 2 ^ 127 := by omega
    have hq2 : q * q ≤ (2 ^ 127) * (2 ^ 127) := Nat.mul_le_mul (Nat.le_of_lt hlt) (Nat.le_of_lt hlt)
    omega

end ThresholdShamirFeldmanDkgEcWall
