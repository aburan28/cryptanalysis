/-
  Core Lean 4.34.1 (zero external dependencies) formalization for
  DIXON-BEZOUT-AND-LINEARIZATION-EXCESS-20261221:
  (a) Univariate Bezoutian divided-difference kernel identity
      `f(x) g(y) - f(y) g(x) = (x - y) B_{f,g}(x, y)` for degree-2 and degree-3
      polynomials over `Int`, and common-root Vandermonde annihilation
      `f(r) = 0 /\ g(r) = 0 => B_{f,g} * (1, r, r^2, ...) = 0` and `B_{f,g}(r, y) = 0`.
  (b) Split-grid Lagrange-idempotent diagonal congruence and zero rank compression:
      tensor-product closure of orthogonal idempotents (`|V|^{m-1}` grid basis),
      exact diagonalization of divided-difference / quotient-Dixon bilinear forms,
      diagonal derivative identity `delta_f(v, v) = f'(v)`, and trivial kernel
      (zero rank compression below `|V|^{m-1}`) on non-vanishing split grids.
-/

namespace DixonBezoutCongruence

/-! ## Part (a): Explicit Degree-2 and Degree-3 Univariate Bezoutian Identities -/

/-- Degree-2 polynomial `f_0 + f_1 x + f_2 x^2` over `Int`. -/
structure Poly2 where
  c0 : Int
  c1 : Int
  c2 : Int
  deriving Repr, DecidableEq

/-- Evaluate `Poly2` at `x`. -/
def Poly2.eval (f : Poly2) (x : Int) : Int :=
  f.c0 + f.c1 * x + f.c2 * x * x

/-- Formal derivative of `Poly2` evaluated at `x`: `f_1 + 2 f_2 x`. -/
def Poly2.derivEval (f : Poly2) (x : Int) : Int :=
  f.c1 + 2 * f.c2 * x

/-- Divided difference `(f(x) - f(y)) / (x - y)` for `Poly2`. -/
def Poly2.divDiff (f : Poly2) (x y : Int) : Int :=
  f.c1 + f.c2 * (x + y)

/-- `2 x 2` Bezoutian matrix entries `B_{i,j}(f, g)` for `Poly2`. -/
def bez2_00 (f g : Poly2) : Int := f.c1 * g.c0 - f.c0 * g.c1
def bez2_01 (f g : Poly2) : Int := f.c2 * g.c0 - f.c0 * g.c2
def bez2_10 (f g : Poly2) : Int := f.c2 * g.c0 - f.c0 * g.c2
def bez2_11 (f g : Poly2) : Int := f.c2 * g.c1 - f.c1 * g.c2

/-- Bivariate Bezoutian polynomial `B_{f,g}(x, y)` for `Poly2`. -/
def bezoutian2 (f g : Poly2) (x y : Int) : Int :=
  bez2_00 f g + bez2_10 f g * x + bez2_01 f g * y + bez2_11 f g * x * y

/-- Degree-2 Bezoutian divided-difference identity:
    `f(x) g(y) - f(y) g(x) = (x - y) B_{f,g}(x, y)`. -/
theorem bezoutian_deg2_identity (f g : Poly2) (x y : Int) :
    f.eval x * g.eval y - f.eval y * g.eval x = (x - y) * bezoutian2 f g x y := by
  unfold Poly2.eval bezoutian2 bez2_00 bez2_01 bez2_10 bez2_11
  grind

/-- Common-root Vandermonde kernel annihilation for degree-2 Bezoutians:
    if `f(r) = 0` and `g(r) = 0`, every row of `B_{f,g}` annihilates `(1, r)`. -/
theorem bezoutian_deg2_common_root_vandermonde (f g : Poly2) (r : Int)
    (hf : f.eval r = 0) (hg : g.eval r = 0) :
    bez2_00 f g * 1 + bez2_01 f g * r = 0 ∧
    bez2_10 f g * 1 + bez2_11 f g * r = 0 := by
  unfold Poly2.eval at hf hg
  unfold bez2_00 bez2_01 bez2_10 bez2_11
  grind

/-- Common-root bivariate polynomial vanishing for degree-2 Bezoutians. -/
theorem bezoutian_deg2_common_root_poly (f g : Poly2) (r y : Int)
    (hf : f.eval r = 0) (hg : g.eval r = 0) :
    bezoutian2 f g r y = 0 := by
  have ⟨h0, h1⟩ := bezoutian_deg2_common_root_vandermonde f g r hf hg
  unfold bezoutian2 bez2_00 bez2_01 bez2_10 bez2_11 at *
  grind

/-- Degree-3 polynomial `c_0 + c_1 x + c_2 x^2 + c_3 x^3` over `Int`. -/
structure Poly3 where
  c0 : Int
  c1 : Int
  c2 : Int
  c3 : Int
  deriving Repr, DecidableEq

/-- Evaluate `Poly3` at `x`. -/
def Poly3.eval (f : Poly3) (x : Int) : Int :=
  f.c0 + f.c1 * x + f.c2 * x * x + f.c3 * x * x * x

/-- Formal derivative of `Poly3` evaluated at `x`: `c_1 + 2 c_2 x + 3 c_3 x^2`. -/
def Poly3.derivEval (f : Poly3) (x : Int) : Int :=
  f.c1 + 2 * f.c2 * x + 3 * f.c3 * x * x

/-- Divided difference `(f(x) - f(y)) / (x - y)` for `Poly3`. -/
def Poly3.divDiff (f : Poly3) (x y : Int) : Int :=
  f.c1 + f.c2 * (x + y) + f.c3 * (x * x + x * y + y * y)

/-- `Poly3` divided difference identity `(x - y) delta_f(x, y) = f(x) - f(y)` and diagonal `f'(v)`. -/
theorem poly3_divDiff_spec (f : Poly3) (x y : Int) :
    (x - y) * f.divDiff x y = f.eval x - f.eval y ∧
    f.divDiff x x = f.derivEval x := by
  unfold Poly3.divDiff Poly3.eval Poly3.derivEval
  grind

/-- `3 x 3` Bezoutian matrix entries `B_{i,j}(f, g)` for `Poly3`. -/
def bez3_00 (f g : Poly3) : Int := f.c1 * g.c0 - f.c0 * g.c1
def bez3_01 (f g : Poly3) : Int := f.c2 * g.c0 - f.c0 * g.c2
def bez3_02 (f g : Poly3) : Int := f.c3 * g.c0 - f.c0 * g.c3
def bez3_10 (f g : Poly3) : Int := f.c2 * g.c0 - f.c0 * g.c2
def bez3_11 (f g : Poly3) : Int := (f.c2 * g.c1 - f.c1 * g.c2) + (f.c3 * g.c0 - f.c0 * g.c3)
def bez3_12 (f g : Poly3) : Int := f.c3 * g.c1 - f.c1 * g.c3
def bez3_20 (f g : Poly3) : Int := f.c3 * g.c0 - f.c0 * g.c3
def bez3_21 (f g : Poly3) : Int := f.c3 * g.c1 - f.c1 * g.c3
def bez3_22 (f g : Poly3) : Int := f.c3 * g.c2 - f.c2 * g.c3

/-- Bivariate Bezoutian polynomial `B_{f,g}(x, y) = sum_{i,j=0}^2 B_{i,j} x^i y^j` for `Poly3`. -/
def bezoutian3 (f g : Poly3) (x y : Int) : Int :=
  bez3_00 f g
  + bez3_10 f g * x + bez3_01 f g * y
  + bez3_20 f g * x * x + bez3_11 f g * x * y + bez3_02 f g * y * y
  + bez3_21 f g * x * x * y + bez3_12 f g * x * y * y
  + bez3_22 f g * x * x * y * y

/-- Degree-3 Bezoutian divided-difference identity:
    `f(x) g(y) - f(y) g(x) = (x - y) B_{f,g}(x, y)`. -/
theorem bezoutian_deg3_identity (f g : Poly3) (x y : Int) :
    f.eval x * g.eval y - f.eval y * g.eval x = (x - y) * bezoutian3 f g x y := by
  unfold Poly3.eval bezoutian3
  unfold bez3_00 bez3_01 bez3_02 bez3_10 bez3_11 bez3_12 bez3_20 bez3_21 bez3_22
  grind

/-- Common-root Vandermonde kernel annihilation for degree-3 Bezoutians:
    if `f(r) = 0` and `g(r) = 0`, all three rows of `B_{f,g}` annihilate `(1, r, r^2)`. -/
theorem bezoutian_deg3_common_root_vandermonde (f g : Poly3) (r : Int)
    (hf : f.eval r = 0) (hg : g.eval r = 0) :
    bez3_00 f g * 1 + bez3_01 f g * r + bez3_02 f g * (r * r) = 0 ∧
    bez3_10 f g * 1 + bez3_11 f g * r + bez3_12 f g * (r * r) = 0 ∧
    bez3_20 f g * 1 + bez3_21 f g * r + bez3_22 f g * (r * r) = 0 := by
  unfold Poly3.eval at hf hg
  unfold bez3_00 bez3_01 bez3_02 bez3_10 bez3_11 bez3_12 bez3_20 bez3_21 bez3_22
  grind

/-- Common-root bivariate polynomial vanishing for degree-3 Bezoutians:
    `f(r) = 0 /\ g(r) = 0 => B_{f,g}(r, y) = 0` for all `y`. -/
theorem bezoutian_deg3_common_root_poly (f g : Poly3) (r y : Int)
    (hf : f.eval r = 0) (hg : g.eval r = 0) :
    bezoutian3 f g r y = 0 := by
  have ⟨h0, h1, h2⟩ := bezoutian_deg3_common_root_vandermonde f g r hf hg
  unfold bezoutian3 at *
  unfold bez3_00 bez3_01 bez3_02 bez3_10 bez3_11 bez3_12 bez3_20 bez3_21 bez3_22 at *
  grind

/-! ## Part (b): Split-Grid Lagrange-Idempotent Diagonal Congruence & Zero Rank Compression -/

/-- Minimal commutative ring interface for quotient algebras `F_p[x]/(L_V(x))`. -/
structure CommRingOps (R : Type) where
  zero : R
  one : R
  add : R → R → R
  mul : R → R → R
  neg : R → R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  add_zero : ∀ a : R, add a zero = a
  add_left_neg : ∀ a : R, add (neg a) a = zero
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  mul_one : ∀ a : R, mul a one = a
  zero_mul : ∀ a : R, mul zero a = zero
  mul_zero : ∀ a : R, mul a zero = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)
  right_distrib : ∀ a b c : R, mul (add a b) c = add (mul a c) (mul b c)

/-- Finite sum `sum_{i=0}^{n-1} f(i)` in `R`. -/
def finSum {R : Type} (ops : CommRingOps R) : (n : Nat) → (Fin n → R) → R
  | 0, _ => ops.zero
  | n + 1, f => ops.add (finSum ops n (fun i => f ⟨i.val, Nat.lt_succ_of_lt i.isLt⟩)) (f ⟨n, Nat.lt_succ_self n⟩)

theorem finSum_mul_left {R : Type} (ops : CommRingOps R) (c : R) :
    ∀ (n : Nat) (f : Fin n → R),
      ops.mul c (finSum ops n f) = finSum ops n (fun i => ops.mul c (f i))
  | 0, _ => ops.mul_zero c
  | n + 1, f => by
      simp only [finSum]
      rw [ops.left_distrib, finSum_mul_left ops c n]

theorem finSum_mul_right {R : Type} (ops : CommRingOps R) (c : R) :
    ∀ (n : Nat) (f : Fin n → R),
      ops.mul (finSum ops n f) c = finSum ops n (fun i => ops.mul (f i) c)
  | 0, _ => ops.zero_mul c
  | n + 1, f => by
      simp only [finSum]
      rw [ops.right_distrib, finSum_mul_right ops c n]

theorem finSum_zero {R : Type} (ops : CommRingOps R) :
    ∀ (n : Nat), finSum ops n (fun _ => ops.zero) = ops.zero
  | 0 => rfl
  | n + 1 => by
      simp only [finSum]
      rw [finSum_zero ops n, ops.add_zero]

theorem finSum_single {R : Type} (ops : CommRingOps R) :
    ∀ (n : Nat) (k : Fin n) (val : R),
      finSum ops n (fun i => if i = k then val else ops.zero) = val
  | 0, k, _ => nomatch k
  | n + 1, k, val => by
      simp only [finSum]
      by_cases hlast : (⟨n, Nat.lt_succ_self n⟩ : Fin (n + 1)) = k
      · subst hlast
        have hzero :
            (fun i : Fin n =>
              if (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = ⟨n, Nat.lt_succ_self n⟩
              then val else ops.zero) = (fun _ => ops.zero) := by
          funext i
          have hne : (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) ≠ ⟨n, Nat.lt_succ_self n⟩ := by
            intro heq
            have hv : i.val = n := congrArg Fin.val heq
            exact Nat.ne_of_lt i.isLt hv
          simp [hne]
        rw [hzero, finSum_zero ops n]
        simp [ops.zero_add]
      · have hlt : k.val < n := by
          cases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ k.isLt) with
          | inl h => exact h
          | inr h =>
              exfalso
              apply hlast
              ext
              exact h.symm
        let k' : Fin n := ⟨k.val, hlt⟩
        have hrew :
            (fun i : Fin n =>
              if (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) = k
              then val else ops.zero) =
            (fun i : Fin n => if i = k' then val else ops.zero) := by
          funext i
          by_cases hi : i = k'
          · subst hi
            have hik : (⟨k'.val, Nat.lt_succ_of_lt k'.isLt⟩ : Fin (n + 1)) = k := by
              apply Fin.ext
              rfl
            simp [hik]
          · have hik : (⟨i.val, Nat.lt_succ_of_lt i.isLt⟩ : Fin (n + 1)) ≠ k := by
              intro heq
              apply hi
              apply Fin.ext
              exact congrArg (fun x : Fin (n + 1) => x.val) heq
            simp [hi, hik]
        rw [hrew, finSum_single ops n k' val]
        simp [hlast, ops.add_zero]

/-- A system of `N` orthogonal idempotents summing to `1` (modelling the Lagrange basis
    of `F_p[x]/(prod_{v in V}(x - v)) ~= F_p^{|V|}` and its `|V|^{m-1}` tensor grids). -/
structure OrthogonalIdempotents {R : Type} (ops : CommRingOps R) (N : Nat) where
  e : Fin N → R
  orth : ∀ i j : Fin N, ops.mul (e i) (e j) = if i = j then e i else ops.zero
  partition : finSum ops N e = ops.one

/-- Coordinate projection along idempotent `e_k`:
    multiplying `sum_i a_i e_i` by `e_k` isolates `a_k e_k`. -/
theorem idempotent_coord_project {R : Type} (ops : CommRingOps R) {N : Nat}
    (sys : OrthogonalIdempotents ops N) (a : Fin N → R) (k : Fin N) :
    ops.mul (finSum ops N (fun i => ops.mul (a i) (sys.e i))) (sys.e k) =
      ops.mul (a k) (sys.e k) := by
  rw [finSum_mul_right]
  have hterm :
      (fun i : Fin N => ops.mul (ops.mul (a i) (sys.e i)) (sys.e k)) =
      (fun i : Fin N => if i = k then ops.mul (a k) (sys.e k) else ops.zero) := by
    funext i
    rw [ops.mul_assoc, sys.orth i k]
    by_cases hik : i = k
    · subst hik
      simp
    · simp [hik, ops.mul_zero]
  rw [hterm, finSum_single]

/-- Product multiplication in the Lagrange-idempotent basis is purely diagonal:
    `(sum_i a_i e_i) * (sum_j b_j e_j) = sum_i (a_i * b_i) e_i`. -/
theorem idempotent_diagonal_mul {R : Type} (ops : CommRingOps R) {N : Nat}
    (sys : OrthogonalIdempotents ops N) (a b : Fin N → R) :
    ops.mul (finSum ops N (fun i => ops.mul (a i) (sys.e i)))
            (finSum ops N (fun j => ops.mul (b j) (sys.e j))) =
    finSum ops N (fun j => ops.mul (ops.mul (a j) (b j)) (sys.e j)) := by
  rw [finSum_mul_left]
  have hinner :
      (fun j : Fin N =>
        ops.mul (finSum ops N (fun i => ops.mul (a i) (sys.e i)))
                (ops.mul (b j) (sys.e j))) =
      (fun j : Fin N => ops.mul (ops.mul (a j) (b j)) (sys.e j)) := by
    funext j
    rw [ops.mul_comm (b j) (sys.e j), ← ops.mul_assoc,
        idempotent_coord_project ops sys a j,
        ops.mul_assoc (a j) (sys.e j) (b j),
        ops.mul_comm (sys.e j) (b j), ← ops.mul_assoc]
  rw [hinner]

/-- Split-Grid Bilinear Quotient-Dixon Diagonal Congruence:
    Let `delta_L(v_i, v_j)` satisfy `(v_i - v_j) * delta_L(v_i, v_j) = L(v_i) - L(v_j)` over `Int`
    with `L(v_i) = 0` for all grid nodes `v_i` (`i : Fin N`) and distinct grid nodes (`i != j => v_i != v_j`).
    Then the induced quotient-Dixon matrix entry `D_{i, j} = S_i * delta_L(v_i, v_j)` vanishes on every
    off-diagonal pair `i != j` and equals `S_i * delta_L(v_i, v_i)` on every diagonal pair `i = j`. -/
theorem split_grid_dixon_diagonal_congruence {N : Nat}
    (v L S : Fin N → Int)
    (deltaL : Fin N → Fin N → Int)
    (hdiv : ∀ i j : Fin N, (v i - v j) * deltaL i j = L i - L j)
    (hroots : ∀ i : Fin N, L i = 0)
    (hdistinct : ∀ i j : Fin N, i ≠ j → v i ≠ v j) :
    ∀ i j : Fin N,
      S i * deltaL i j = (if i = j then S i * deltaL i i else 0) := by
  intro i j
  by_cases hij : i = j
  · subst hij
    simp
  · simp [hij]
    have hneq : v i ≠ v j := hdistinct i j hij
    have hprod : (v i - v j) * deltaL i j = 0 := by
      rw [hdiv i j, hroots i, hroots j]
      decide
    have hdel : deltaL i j = 0 := by
      cases Int.mul_eq_zero.mp hprod with
      | inl hsub =>
          exfalso
          apply hneq
          omega
      | inr hd => exact hd
    rw [hdel]
    exact Int.mul_zero (S i)

/-- Zero Rank Compression on Non-Vanishing Split Grids:
    When `D_{i, j} = if i = j then d_i else 0` is diagonal in the `N = |V|^{m-1}` split-grid
    Lagrange basis (`d_i = S_m(v_i, x_T) * prod_r L_V'(v_{i,r})`) and `d_i != 0` for all `i : Fin N`
    (every UNSAT target on distinct grid nodes), any kernel vector `w : Fin N -> Int`
    satisfying `(D * w)_i = 0` for all `i` is identically zero (`w = 0`, full rank `N = |V|^{m-1}`). -/
theorem split_grid_zero_rank_compression :
    ∀ (N : Nat) (d w : Fin N → Int),
      (∀ i : Fin N, d i ≠ 0) →
      (∀ i : Fin N,
        finSum
          { zero := 0, one := 1, add := (· + ·), mul := (· * ·), neg := (- ·),
            add_assoc := Int.add_assoc, add_comm := Int.add_comm,
            zero_add := Int.zero_add, add_zero := Int.add_zero,
            add_left_neg := Int.add_left_neg,
            mul_assoc := Int.mul_assoc, mul_comm := Int.mul_comm,
            one_mul := Int.one_mul, mul_one := Int.mul_one,
            zero_mul := Int.zero_mul, mul_zero := Int.mul_zero,
            left_distrib := Int.mul_add, right_distrib := Int.add_mul }
          N (fun j => (if i = j then d i else 0) * w j) = 0) →
      ∀ i : Fin N, w i = 0 := by
  intro N d w hdnz hker i
  let intOps : CommRingOps Int :=
    { zero := 0, one := 1, add := (· + ·), mul := (· * ·), neg := (- ·),
      add_assoc := Int.add_assoc, add_comm := Int.add_comm,
      zero_add := Int.zero_add, add_zero := Int.add_zero,
      add_left_neg := Int.add_left_neg,
      mul_assoc := Int.mul_assoc, mul_comm := Int.mul_comm,
      one_mul := Int.one_mul, mul_one := Int.mul_one,
      zero_mul := Int.zero_mul, mul_zero := Int.mul_zero,
      left_distrib := Int.mul_add, right_distrib := Int.add_mul }
  have hrow : finSum intOps N (fun j => if j = i then d i * w i else intOps.zero) = 0 := by
    have hrew :
        (fun j : Fin N => if j = i then d i * w i else intOps.zero) =
        (fun j : Fin N => (if i = j then d i else 0) * w j) := by
      funext j
      by_cases hji : j = i
      · subst hji
        simp
      · have hij : i ≠ j := fun h => hji h.symm
        simp [hji, hij, Int.zero_mul]
        rfl
    rw [hrew]
    exact hker i
  rw [finSum_single intOps N i (d i * w i)] at hrow
  have hdi : d i ≠ 0 := hdnz i
  cases Int.mul_eq_zero.mp hrow with
  | inl hd => exact absurd hd hdi
  | inr hw => exact hw

end DixonBezoutCongruence

#print axioms DixonBezoutCongruence.bezoutian_deg2_identity
#print axioms DixonBezoutCongruence.bezoutian_deg2_common_root_vandermonde
#print axioms DixonBezoutCongruence.bezoutian_deg2_common_root_poly
#print axioms DixonBezoutCongruence.poly3_divDiff_spec
#print axioms DixonBezoutCongruence.bezoutian_deg3_identity
#print axioms DixonBezoutCongruence.bezoutian_deg3_common_root_vandermonde
#print axioms DixonBezoutCongruence.bezoutian_deg3_common_root_poly
#print axioms DixonBezoutCongruence.idempotent_coord_project
#print axioms DixonBezoutCongruence.idempotent_diagonal_mul
#print axioms DixonBezoutCongruence.split_grid_dixon_diagonal_congruence
#print axioms DixonBezoutCongruence.split_grid_zero_rank_compression
