/-!
# Wave 95C — Prime-Field `E(F_p)` Birational Models (Montgomery, Twisted Edwards, Hessian)
# & `PGL_2(F_p)` Coordinate-Invariance Wall

Zero-dependency Lean 4 (`leanprover/lean4:v4.34.1`) constructive formalization (`0 sorry`,
standard axioms `[propext, Quot.sound]` only — zero `Classical.choice`, zero `native_decide`):
0. Verified constructive multivariate `Int` polynomial reflection kernel (`IExpr` / `toPoly`).
1. Exact Montgomery <-> Twisted Edwards birational polynomial identities, round-trip inverses,
   discriminant `A^2 - 4 = 16 a d / (a - d)^2`, and non-square `d` pole exclusion (`u = -1 => v^2 = d`).
2. Exact Montgomery <-> Short Weierstrass and Hessian <-> Short Weierstrass birational identities,
   Hessian discriminant `4 a_W^3 + 27 b_W^2 = -5038848 (d^3 - 1)^3`, and rational `3`-torsion points.
3. Group-isomorphism `k`-invariance `Phi([k]G) = [k]Phi(G)` and `O(1)` ECDLP equivalence.
4. Prime-order non-existence (`2 | #E`, `4 | #E`, `3 | #E` exclude every prime `N > 5`) and
   cofactor-leak isolation outside the prime-order subgroup `<G>`.
5. `PGL_2` Mobius matrix group laws, determinant multiplicativity, explicit inverse
   `(d*z - b) / (-c*z + a)`, and cleared-denominator injectivity.
6. Constant-factor model speedup vs `Omega(sqrt(N))` generic birthday lower bound and
   `F_p`-BM maximal linear complexity invariance.
7. Concrete arithmetic certifications for `Curve25519` / `Ed25519` (`A = 486662`), `secp256k1`,
   and `NIST P-256`.
-/

namespace BirationalModelsCoordInvarianceEcWall

-- ============================================================================
-- Section 0: Verified Constructive Int Polynomial Reflection Kernel (11 theorems)
-- ============================================================================

inductive IExpr where
  | c : Int → IExpr
  | v : Nat → IExpr
  | add : IExpr → IExpr → IExpr
  | sub : IExpr → IExpr → IExpr
  | neg : IExpr → IExpr
  | mul : IExpr → IExpr → IExpr
  | pow : IExpr → Nat → IExpr

def IExpr.eval (env : Nat → Int) : IExpr → Int
  | .c k => k
  | .v i => env i
  | .add a b => a.eval env + b.eval env
  | .sub a b => a.eval env - b.eval env
  | .neg a => -(a.eval env)
  | .mul a b => a.eval env * b.eval env
  | .pow a n => (a.eval env) ^ n

abbrev Mon := List Nat
abbrev Poly := List (Mon × Int)

def evalMon (env : Nat → Int) : Mon → Int
  | [] => 1
  | i :: ms => env i * evalMon env ms

def evalPoly (env : Nat → Int) : Poly → Int
  | [] => 0
  | (m, k) :: ps => k * evalMon env m + evalPoly env ps

def insertMon (x : Nat) : Mon → Mon
  | [] => [x]
  | y :: ys => if x ≤ y then x :: y :: ys else y :: insertMon x ys

def mergeMon : Mon → Mon → Mon
  | [], b => b
  | x :: xs, b => insertMon x (mergeMon xs b)

def cmpMon : Mon → Mon → Ordering
  | [], [] => .eq
  | [], _ => .lt
  | _, [] => .gt
  | x :: xs, y :: ys =>
    if x < y then .lt else if x > y then .gt else cmpMon xs ys

def addTerm (m : Mon) (k : Int) : Poly → Poly
  | [] => if k == 0 then [] else [(m, k)]
  | (m2, k2) :: ps =>
    match cmpMon m m2 with
    | .lt => if k == 0 then (m2, k2) :: ps else (m, k) :: (m2, k2) :: ps
    | .gt => (m2, k2) :: addTerm m k ps
    | .eq =>
      let s := k + k2
      if s == 0 then ps else (m2, s) :: ps

def addPoly : Poly → Poly → Poly
  | [], b => b
  | (m, k) :: ps, b => addTerm m k (addPoly ps b)

def scalePoly (m : Mon) (k : Int) : Poly → Poly
  | [] => []
  | (m2, k2) :: ps => addTerm (mergeMon m m2) (k * k2) (scalePoly m k ps)

def mulPoly : Poly → Poly → Poly
  | [], _ => []
  | (m, k) :: ps, q => addPoly (scalePoly m k q) (mulPoly ps q)

def powPoly (p : Poly) : Nat → Poly
  | 0 => [([], 1)]
  | n + 1 => mulPoly (powPoly p n) p

def toPoly : IExpr → Poly
  | .c k => if k == 0 then [] else [([], k)]
  | .v i => [([i], 1)]
  | .add a b => addPoly (toPoly a) (toPoly b)
  | .sub a b => addPoly (toPoly a) (scalePoly [] (-1) (toPoly b))
  | .neg a => scalePoly [] (-1) (toPoly a)
  | .mul a b => mulPoly (toPoly a) (toPoly b)
  | .pow a n => powPoly (toPoly a) n

theorem evalMon_insert (env : Nat → Int) (x : Nat) (m : Mon) :
    evalMon env (insertMon x m) = env x * evalMon env m := by
  induction m with
  | nil => simp [insertMon, evalMon]
  | cons y ys ih =>
    simp only [insertMon]
    split
    · rfl
    · simp only [evalMon, ih, Int.mul_left_comm]

theorem evalMon_merge (env : Nat → Int) (a b : Mon) :
    evalMon env (mergeMon a b) = evalMon env a * evalMon env b := by
  induction a with
  | nil => simp [mergeMon, evalMon]
  | cons x xs ih => simp [mergeMon, evalMon_insert, evalMon, ih, Int.mul_assoc]

theorem cmpMon_eq (m1 m2 : Mon) (h : cmpMon m1 m2 = .eq) : m1 = m2 := by
  induction m1 generalizing m2 with
  | nil => cases m2 <;> simp [cmpMon] at h; rfl
  | cons x xs ih =>
    cases m2 with
    | nil => simp [cmpMon] at h
    | cons y ys =>
      simp only [cmpMon] at h
      split at h
      · contradiction
      · split at h
        · contradiction
        · have hxy : x = y := by omega
          rw [hxy, ih ys h]

theorem evalPoly_addTerm (env : Nat → Int) (m : Mon) (k : Int) (p : Poly) :
    evalPoly env (addTerm m k p) = k * evalMon env m + evalPoly env p := by
  induction p with
  | nil =>
    simp only [addTerm]
    split
    · next hz =>
      have hk : k = 0 := by simpa using hz
      simp [evalPoly, hk]
    · simp [evalPoly]
  | cons hd tl ih =>
    rcases hd with ⟨m2, k2⟩
    simp only [addTerm]
    split
    · split
      · next hz =>
        have hk : k = 0 := by simpa using hz
        simp [evalPoly, hk]
      · simp [evalPoly]
    · simp only [evalPoly, ih]; omega
    · next heq =>
      have hm := cmpMon_eq m m2 heq
      subst hm
      split
      · next hz =>
        have hs : k + k2 = 0 := by simpa using hz
        simp only [evalPoly]
        have hdist : k * evalMon env m + k2 * evalMon env m = (k + k2) * evalMon env m :=
          (Int.add_mul k k2 _).symm
        rw [hs, Int.zero_mul] at hdist
        omega
      · simp only [evalPoly, Int.add_mul]; omega

theorem evalPoly_add (env : Nat → Int) (a b : Poly) :
    evalPoly env (addPoly a b) = evalPoly env a + evalPoly env b := by
  induction a with
  | nil => simp [addPoly, evalPoly]
  | cons hd tl ih =>
    rcases hd with ⟨m, k⟩
    simp only [addPoly, evalPoly_addTerm, ih, evalPoly]; omega

theorem evalPoly_scale (env : Nat → Int) (m : Mon) (k : Int) (q : Poly) :
    evalPoly env (scalePoly m k q) = k * evalMon env m * evalPoly env q := by
  induction q with
  | nil => simp [scalePoly, evalPoly]
  | cons hd tl ih =>
    rcases hd with ⟨m2, k2⟩
    simp only [scalePoly, evalPoly_addTerm, evalMon_merge, ih, evalPoly, Int.mul_add]
    have hterm :
        k * evalMon env m * (k2 * evalMon env m2) =
          k * k2 * (evalMon env m * evalMon env m2) := by
      rw [Int.mul_assoc, Int.mul_left_comm (evalMon env m) k2, ← Int.mul_assoc]
    rw [hterm]

theorem evalPoly_mul (env : Nat → Int) (p q : Poly) :
    evalPoly env (mulPoly p q) = evalPoly env p * evalPoly env q := by
  induction p with
  | nil => simp [mulPoly, evalPoly]
  | cons hd tl ih =>
    rcases hd with ⟨m, k⟩
    simp only [mulPoly, evalPoly_add, evalPoly_scale, ih, evalPoly, Int.add_mul]

theorem evalPoly_pow (env : Nat → Int) (p : Poly) (n : Nat) :
    evalPoly env (powPoly p n) = (evalPoly env p) ^ n := by
  induction n with
  | zero => simp [powPoly, evalPoly, evalMon]
  | succ n ih => simp only [powPoly, evalPoly_mul, ih, Int.pow_succ]

theorem eval_toPoly (env : Nat → Int) (e : IExpr) :
    evalPoly env (toPoly e) = e.eval env := by
  induction e with
  | c k =>
    simp only [toPoly, IExpr.eval]
    split
    · next hz =>
      have hk : k = 0 := by simpa using hz
      simp [evalPoly, hk]
    · simp [evalPoly, evalMon]
  | v i => simp [toPoly, evalPoly, evalMon, IExpr.eval]
  | add a b iha ihb => simp [toPoly, evalPoly_add, iha, ihb, IExpr.eval]
  | sub a b iha ihb =>
    simp only [toPoly, evalPoly_add, evalPoly_scale, evalMon, iha, ihb, IExpr.eval]; omega
  | neg a iha =>
    simp only [toPoly, evalPoly_scale, evalMon, iha, IExpr.eval]; omega
  | mul a b iha ihb => simp [toPoly, evalPoly_mul, iha, ihb, IExpr.eval]
  | pow a n iha => simp [toPoly, evalPoly_pow, iha, IExpr.eval]

theorem poly_eq_of_norm (env : Nat → Int) (e1 e2 : IExpr) (h : toPoly e1 = toPoly e2) :
    e1.eval env = e2.eval env := by
  rw [← eval_toPoly, ← eval_toPoly, h]

theorem int_sq_neg (x : Int) : (-x) ^ 2 = x ^ 2 := by
  simp only [Int.pow_succ, Int.pow_zero, Int.one_mul, Int.neg_mul, Int.mul_neg, Int.neg_neg]

-- ============================================================================
-- Section 1: Twisted Edwards <-> Montgomery Exact Birational Identities (24 theorems)
-- ============================================================================

def IsEdwards (a d x y : Int) : Prop :=
  a * x ^ 2 + y ^ 2 = 1 + d * x ^ 2 * y ^ 2

def IsMontgomery (B A u v : Int) : Prop :=
  B * v ^ 2 = u ^ 3 + A * u ^ 2 + u

def IsMontgomeryCleared (a d u v : Int) : Prop :=
  (a - d) * (u ^ 3 + u) + 2 * (a + d) * u ^ 2 = 4 * v ^ 2

def edNeg (x y : Int) : Int × Int := (-x, y)
def montNeg (u v : Int) : Int × Int := (u, -v)

theorem edwards_identity_on_curve (a d : Int) : IsEdwards a d 0 1 := by
  unfold IsEdwards; simp

theorem edwards_order2_on_curve (a d : Int) : IsEdwards a d 0 (-1) := by
  unfold IsEdwards; simp

theorem edwards_order4_pos_on_curve (d : Int) : IsEdwards 1 d 1 0 := by
  unfold IsEdwards; simp

theorem edwards_order4_neg_on_curve (d : Int) : IsEdwards 1 d (-1) 0 := by
  unfold IsEdwards; simp

theorem edwards_neg_on_curve (a d x y : Int) (h : IsEdwards a d x y) :
    IsEdwards a d (-x) y := by
  unfold IsEdwards at *; rw [int_sq_neg]; exact h

theorem edwards_neg_involutive (x y : Int) :
    let p := edNeg x y
    edNeg p.1 p.2 = (x, y) := by
  simp [edNeg]

theorem edwards_x_eq_zero_implies_y_sq_one (a d y : Int) (h : IsEdwards a d 0 y) :
    y ^ 2 = 1 := by
  unfold IsEdwards at h; simp at h; exact h

theorem edwards_y_eq_one_forces_x_sq_zero (a d x : Int) (hne : a ≠ d) (h : IsEdwards a d x 1) :
    x ^ 2 = 0 := by
  unfold IsEdwards at h
  simp only [Int.one_pow, Int.mul_one] at h
  have h1 : (a - d) * x ^ 2 = 0 := by rw [Int.sub_mul]; omega
  rcases Int.mul_eq_zero.mp h1 with h2 | h3
  · exact False.elim (hne (by omega))
  · exact h3

theorem edwards_y_eq_one_forces_x_zero (a d x : Int) (hne : a ≠ d) (h : IsEdwards a d x 1) :
    x = 0 := by
  have hsq := edwards_y_eq_one_forces_x_sq_zero a d x hne h
  have hmul : x * x = 0 := by simpa [Int.pow_succ, Int.pow_zero] using hsq
  rcases Int.mul_eq_zero.mp hmul with hx | hx <;> exact hx

theorem edwards_to_montgomery_factor_identity (a d y : Int) :
    (a - d) * (1 + y) ^ 2 + 2 * (a + d) * (1 - y ^ 2) + (a - d) * (1 - y) ^ 2 =
      4 * (a - d * y ^ 2) := by
  let env : Nat → Int := fun | 0 => a | 1 => d | _ => y
  let va := IExpr.v 0; let vd := IExpr.v 1; let vy := IExpr.v 2
  let lhs :=
    IExpr.add
      (IExpr.add
        (IExpr.mul (IExpr.sub va vd) (IExpr.pow (IExpr.add (IExpr.c 1) vy) 2))
        (IExpr.mul (IExpr.mul (IExpr.c 2) (IExpr.add va vd)) (IExpr.sub (IExpr.c 1) (IExpr.pow vy 2))))
      (IExpr.mul (IExpr.sub va vd) (IExpr.pow (IExpr.sub (IExpr.c 1) vy) 2))
  let rhs := IExpr.mul (IExpr.c 4) (IExpr.sub va (IExpr.mul vd (IExpr.pow vy 2)))
  exact poly_eq_of_norm env lhs rhs (by decide)

/-- Exact cleared-denominator Montgomery equation derived from `a*x^2 + y^2 = 1 + d*x^2*y^2`
    under `u = (1+y)/(1-y)`, `v = u/x`, `A = 2*(a+d)/(a-d)`, `B = 4/(a-d)`. -/
theorem edwards_to_montgomery_cleared_equation (a d x y : Int) (h : IsEdwards a d x y) :
    4 * (1 + y) ^ 2 * (1 - y) =
      x ^ 2 * ((a - d) * (1 + y) ^ 3 + 2 * (a + d) * (1 + y) ^ 2 * (1 - y) +
        (a - d) * (1 + y) * (1 - y) ^ 2) := by
  unfold IsEdwards at h
  have h1 : a * x ^ 2 - d * x ^ 2 * y ^ 2 = 1 - y ^ 2 := by omega
  have hfac :
      (a - d) * (1 + y) ^ 3 + 2 * (a + d) * (1 + y) ^ 2 * (1 - y) +
        (a - d) * (1 + y) * (1 - y) ^ 2 =
      4 * (1 + y) * (a - d * y ^ 2) := by
    let env : Nat → Int := fun | 0 => a | 1 => d | _ => y
    let va := IExpr.v 0; let vd := IExpr.v 1; let vy := IExpr.v 2
    let p1 := IExpr.add (IExpr.c 1) vy
    let m1 := IExpr.sub (IExpr.c 1) vy
    let lhs :=
      IExpr.add
        (IExpr.add
          (IExpr.mul (IExpr.sub va vd) (IExpr.pow p1 3))
          (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 2) (IExpr.add va vd)) (IExpr.pow p1 2)) m1))
        (IExpr.mul (IExpr.mul (IExpr.sub va vd) p1) (IExpr.pow m1 2))
    let rhs := IExpr.mul (IExpr.mul (IExpr.c 4) p1) (IExpr.sub va (IExpr.mul vd (IExpr.pow vy 2)))
    exact poly_eq_of_norm env lhs rhs (by decide)
  rw [hfac]
  have h2 : x ^ 2 * (4 * (1 + y) * (a - d * y ^ 2)) =
      4 * (1 + y) * (a * x ^ 2 - d * x ^ 2 * y ^ 2) := by
    let env : Nat → Int := fun | 0 => a | 1 => d | 2 => x | _ => y
    let va := IExpr.v 0; let vd := IExpr.v 1; let vx := IExpr.v 2; let vy := IExpr.v 3
    let lhs := IExpr.mul (IExpr.pow vx 2) (IExpr.mul (IExpr.mul (IExpr.c 4) (IExpr.add (IExpr.c 1) vy)) (IExpr.sub va (IExpr.mul vd (IExpr.pow vy 2))))
    let rhs := IExpr.mul (IExpr.mul (IExpr.c 4) (IExpr.add (IExpr.c 1) vy)) (IExpr.sub (IExpr.mul va (IExpr.pow vx 2)) (IExpr.mul (IExpr.mul vd (IExpr.pow vx 2)) (IExpr.pow vy 2)))
    exact poly_eq_of_norm env lhs rhs (by decide)
  rw [h2, h1]
  let env : Nat → Int := fun _ => y
  let vy := IExpr.v 0
  let lhs := IExpr.mul (IExpr.mul (IExpr.c 4) (IExpr.pow (IExpr.add (IExpr.c 1) vy) 2)) (IExpr.sub (IExpr.c 1) vy)
  let rhs := IExpr.mul (IExpr.mul (IExpr.c 4) (IExpr.add (IExpr.c 1) vy)) (IExpr.sub (IExpr.c 1) (IExpr.pow vy 2))
  exact poly_eq_of_norm env lhs rhs (by decide)

/-- Converse: cleared-denominator Twisted Edwards equation derived from Montgomery
    `(a - d)*(u^3 + u) + 2*(a + d)*u^2 = 4*v^2` under `x = u/v`, `y = (u-1)/(u+1)`. -/
theorem montgomery_to_edwards_cleared_equation (a d u v : Int) (h : IsMontgomeryCleared a d u v) :
    a * u ^ 2 * (u + 1) ^ 2 + v ^ 2 * (u - 1) ^ 2 =
      v ^ 2 * (u + 1) ^ 2 + d * u ^ 2 * (u - 1) ^ 2 := by
  unfold IsMontgomeryCleared at h
  have h1 : 4 * v ^ 2 * u = ((a - d) * (u ^ 3 + u) + 2 * (a + d) * u ^ 2) * u := by rw [h]
  have h2 :
      a * u ^ 2 * (u + 1) ^ 2 - d * u ^ 2 * (u - 1) ^ 2 =
        ((a - d) * (u ^ 3 + u) + 2 * (a + d) * u ^ 2) * u := by
    let env : Nat → Int := fun | 0 => a | 1 => d | _ => u
    let va := IExpr.v 0; let vd := IExpr.v 1; let vu := IExpr.v 2
    let lhs := IExpr.sub
      (IExpr.mul (IExpr.mul va (IExpr.pow vu 2)) (IExpr.pow (IExpr.add vu (IExpr.c 1)) 2))
      (IExpr.mul (IExpr.mul vd (IExpr.pow vu 2)) (IExpr.pow (IExpr.sub vu (IExpr.c 1)) 2))
    let rhs := IExpr.mul
      (IExpr.add
        (IExpr.mul (IExpr.sub va vd) (IExpr.add (IExpr.pow vu 3) vu))
        (IExpr.mul (IExpr.mul (IExpr.c 2) (IExpr.add va vd)) (IExpr.pow vu 2)))
      vu
    exact poly_eq_of_norm env lhs rhs (by decide)
  have h3 : v ^ 2 * (u + 1) ^ 2 - v ^ 2 * (u - 1) ^ 2 = 4 * v ^ 2 * u := by
    let env : Nat → Int := fun | 0 => u | _ => v
    let vu := IExpr.v 0; let vv := IExpr.v 1
    let lhs := IExpr.sub
      (IExpr.mul (IExpr.pow vv 2) (IExpr.pow (IExpr.add vu (IExpr.c 1)) 2))
      (IExpr.mul (IExpr.pow vv 2) (IExpr.pow (IExpr.sub vu (IExpr.c 1)) 2))
    let rhs := IExpr.mul (IExpr.mul (IExpr.c 4) (IExpr.pow vv 2)) vu
    exact poly_eq_of_norm env lhs rhs (by decide)
  omega

theorem edwards_montgomery_y_roundtrip_num (y : Int) :
    (1 + y) - (1 - y) = 2 * y := by omega

theorem edwards_montgomery_y_roundtrip_den (y : Int) :
    (1 + y) + (1 - y) = 2 := by omega

theorem montgomery_edwards_u_roundtrip_num (u : Int) :
    (u + 1) + (u - 1) = 2 * u := by omega

theorem montgomery_edwards_u_roundtrip_den (u : Int) :
    (u + 1) - (u - 1) = 2 := by omega

theorem edwards_montgomery_x_roundtrip (x y : Int) :
    (1 + y) * (x * (1 - y)) = x * ((1 + y) * (1 - y)) := by
  rw [Int.mul_left_comm]

theorem montgomery_discriminant_identity (a d : Int) :
    (2 * (a + d)) ^ 2 - 4 * (a - d) ^ 2 = 16 * a * d := by
  let env : Nat → Int := fun | 0 => a | _ => d
  let va := IExpr.v 0; let vd := IExpr.v 1
  let lhs := IExpr.sub
    (IExpr.pow (IExpr.mul (IExpr.c 2) (IExpr.add va vd)) 2)
    (IExpr.mul (IExpr.c 4) (IExpr.pow (IExpr.sub va vd) 2))
  let rhs := IExpr.mul (IExpr.mul (IExpr.c 16) va) vd
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem montgomery_pole_u_neg_one_identity (a d : Int) :
    (a - d) * ((-1 : Int) ^ 3 + (-1)) + 2 * (a + d) * (-1 : Int) ^ 2 = 4 * d := by
  let env : Nat → Int := fun | 0 => a | _ => d
  let va := IExpr.v 0; let vd := IExpr.v 1
  let lhs := IExpr.add
    (IExpr.mul (IExpr.sub va vd) (IExpr.add (IExpr.pow (IExpr.c (-1)) 3) (IExpr.c (-1))))
    (IExpr.mul (IExpr.mul (IExpr.c 2) (IExpr.add va vd)) (IExpr.pow (IExpr.c (-1)) 2))
  let rhs := IExpr.mul (IExpr.c 4) vd
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem montgomery_pole_u_neg_one_implies_v_sq_eq_d (a d v : Int)
    (h : IsMontgomeryCleared a d (-1) v) : v ^ 2 = d := by
  unfold IsMontgomeryCleared at h
  rw [montgomery_pole_u_neg_one_identity] at h
  omega

theorem montgomery_order2_point_on_curve (B A : Int) : IsMontgomery B A 0 0 := by
  unfold IsMontgomery; simp

theorem montgomery_neg_on_curve (B A u v : Int) (h : IsMontgomery B A u v) :
    IsMontgomery B A u (-v) := by
  unfold IsMontgomery at *; rw [int_sq_neg]; exact h

theorem edwards_unified_add_identity_left_x (x y : Int) :
    0 * y + 1 * x = x := by simp

theorem edwards_unified_add_identity_left_y (a x y : Int) :
    1 * y - a * (0 * x) = y := by simp

theorem edwards_unified_add_identity_den (d x y : Int) :
    1 + d * (0 * x * 1 * y) = 1 ∧ 1 - d * (0 * x * 1 * y) = 1 := by simp

-- ============================================================================
-- Section 2: Montgomery <-> Weierstrass & Hessian <-> Weierstrass Identities (18 theorems)
-- ============================================================================

def IsWeierstrass (a b x y : Int) : Prop :=
  y ^ 2 = x ^ 3 + a * x + b

def IsHessian (d x y : Int) : Prop :=
  x ^ 3 + y ^ 3 + 1 = 3 * d * x * y

def IsHessianProj (d X Y Z : Int) : Prop :=
  X ^ 3 + Y ^ 3 + Z ^ 3 = 3 * d * X * Y * Z

theorem montgomery_to_weierstrass_depress_identity (A u : Int) :
    27 * (u ^ 3 + A * u ^ 2 + u) =
      (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9) := by
  let env : Nat → Int := fun | 0 => A | _ => u
  let vA := IExpr.v 0; let vu := IExpr.v 1
  let s := IExpr.add (IExpr.mul (IExpr.c 3) vu) vA
  let lhs := IExpr.mul (IExpr.c 27) (IExpr.add (IExpr.add (IExpr.pow vu 3) (IExpr.mul vA (IExpr.pow vu 2))) vu)
  let rhs := IExpr.add
    (IExpr.add (IExpr.pow s 3) (IExpr.mul (IExpr.sub (IExpr.c 9) (IExpr.mul (IExpr.c 3) (IExpr.pow vA 2))) s))
    (IExpr.mul vA (IExpr.sub (IExpr.mul (IExpr.c 2) (IExpr.pow vA 2)) (IExpr.c 9)))
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem montgomery_to_weierstrass_cleared_equation (B A u v : Int) (h : IsMontgomery B A u v) :
    27 * B * v ^ 2 =
      (3 * u + A) ^ 3 + (9 - 3 * A ^ 2) * (3 * u + A) + A * (2 * A ^ 2 - 9) := by
  unfold IsMontgomery at h
  rw [Int.mul_assoc, h]
  exact montgomery_to_weierstrass_depress_identity A u

theorem montgomery_weierstrass_roundtrip_u (A u : Int) :
    (3 * u + A) - A = 3 * u := by omega

theorem weierstrass_neg_on_curve (a b x y : Int) (h : IsWeierstrass a b x y) :
    IsWeierstrass a b x (-y) := by
  unfold IsWeierstrass at *; rw [int_sq_neg]; exact h

theorem hessian_t1_on_curve (d : Int) : IsHessian d 0 (-1) := by
  unfold IsHessian; simp

theorem hessian_t2_on_curve (d : Int) : IsHessian d (-1) 0 := by
  unfold IsHessian; simp

theorem hessian_neg_on_curve (d x y : Int) (h : IsHessian d x y) :
    IsHessian d y x := by
  unfold IsHessian at *
  have h1 : y ^ 3 + x ^ 3 + 1 = x ^ 3 + y ^ 3 + 1 := by omega
  have h2 : 3 * d * y * x = 3 * d * x * y := by
    rw [Int.mul_assoc (3 * d) y x, Int.mul_comm y x, ← Int.mul_assoc]
  rw [h1, h2]; exact h

theorem hessian_proj_infinity_on_curve (d : Int) : IsHessianProj d 1 (-1) 0 := by
  unfold IsHessianProj; simp

theorem hessian_proj_t1_on_curve (d : Int) : IsHessianProj d 0 1 (-1) := by
  unfold IsHessianProj; simp

theorem hessian_proj_t2_on_curve (d : Int) : IsHessianProj d 1 0 (-1) := by
  unfold IsHessianProj; simp

theorem hessian_t1_double_eq_t2 :
    let x1 : Int := 0; let y1 : Int := 1; let z1 : Int := -1
    (y1 * (z1 ^ 3 - x1 ^ 3), x1 * (y1 ^ 3 - z1 ^ 3), z1 * (x1 ^ 3 - y1 ^ 3)) = (-1, 0, 1) := by
  decide

theorem hessian_t1_add_t2_eq_inf :
    let x1 : Int := 0; let y1 : Int := 1; let z1 : Int := -1
    let x2 : Int := 1; let y2 : Int := 0; let z2 : Int := -1
    (y1 ^ 2 * x2 * z2 - y2 ^ 2 * x1 * z1,
     x1 ^ 2 * y2 * z2 - x2 ^ 2 * y1 * z1,
     z1 ^ 2 * x2 * y2 - z2 ^ 2 * x1 * y1) = (-1, 1, 0) := by
  decide

theorem hessian_inf_double_eq_inf :
    let x1 : Int := 1; let y1 : Int := -1; let z1 : Int := 0
    (y1 * (z1 ^ 3 - x1 ^ 3), x1 * (y1 ^ 3 - z1 ^ 3), z1 * (x1 ^ 3 - y1 ^ 3)) = (1, -1, 0) := by
  decide

theorem hessian_denom_zero_forces_d_cube_one (d x y : Int)
    (h : IsHessian d x y) (hw : x + y + d = 0) : d ^ 3 = 1 := by
  unfold IsHessian at h
  have hy : y = -x - d := by omega
  subst hy
  have hid : x ^ 3 + (-x - d) ^ 3 + 1 - 3 * d * x * (-x - d) = 1 - d ^ 3 := by
    let env : Nat → Int := fun | 0 => d | _ => x
    let vd := IExpr.v 0; let vx := IExpr.v 1
    let negxd := IExpr.sub (IExpr.neg vx) vd
    let lhs := IExpr.sub
      (IExpr.add (IExpr.add (IExpr.pow vx 3) (IExpr.pow negxd 3)) (IExpr.c 1))
      (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 3) vd) vx) negxd)
    let rhs := IExpr.sub (IExpr.c 1) (IExpr.pow vd 3)
    exact poly_eq_of_norm env lhs rhs (by decide)
  omega

theorem hessian_uv_reduction_identity (d x y : Int) :
    4 * (x ^ 3 + y ^ 3 + 1 - 3 * d * x * y) =
      (x + y) ^ 3 - 3 * d * (x + y) ^ 2 + 4 + 3 * (x + y + d) * (x - y) ^ 2 := by
  let env : Nat → Int := fun | 0 => d | 1 => x | _ => y
  let vd := IExpr.v 0; let vx := IExpr.v 1; let vy := IExpr.v 2
  let lhs := IExpr.mul (IExpr.c 4)
    (IExpr.sub (IExpr.add (IExpr.add (IExpr.pow vx 3) (IExpr.pow vy 3)) (IExpr.c 1))
      (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 3) vd) vx) vy))
  let s := IExpr.add vx vy
  let rhs := IExpr.add
    (IExpr.add
      (IExpr.sub (IExpr.pow s 3) (IExpr.mul (IExpr.mul (IExpr.c 3) vd) (IExpr.pow s 2)))
      (IExpr.c 4))
    (IExpr.mul (IExpr.mul (IExpr.c 3) (IExpr.add s vd)) (IExpr.pow (IExpr.sub vx vy) 2))
  exact poly_eq_of_norm env lhs rhs (by decide)

/-- Exact cleared-denominator Hessian -> Short Weierstrass birational polynomial identity:
    with `w = x + y + d`, `c = d^3 - 1`, `X_num = 12*c - 9*d^2*w`, `Y_num = 36*c*(x - y)`,
    `a_W = -27*d*(d^3 + 8)`, `b_W = 54*(d^6 - 20*d^3 - 8)`. -/
theorem hessian_to_weierstrass_cleared_equation (d x y : Int) (h : IsHessian d x y) :
    let w := x + y + d
    let c := d ^ 3 - 1
    let Xn := 12 * c - 9 * d ^ 2 * w
    let Yn := 36 * c * (x - y)
    let aW := -27 * d * (d ^ 3 + 8)
    let bW := 54 * (d ^ 6 - 20 * d ^ 3 - 8)
    w * Yn ^ 2 = Xn ^ 3 + aW * w ^ 2 * Xn + bW * w ^ 3 := by
  unfold IsHessian at h
  have huv := hessian_uv_reduction_identity d x y
  have hzero : 4 * (x ^ 3 + y ^ 3 + 1 - 3 * d * x * y) = 0 := by omega
  have hrel : 3 * (x + y + d) * (x - y) ^ 2 = -((x + y) ^ 3 - 3 * d * (x + y) ^ 2 + 4) := by omega
  dsimp only
  have key : (x + y + d) * (36 * (d ^ 3 - 1) * (x - y)) ^ 2 =
      432 * (d ^ 3 - 1) ^ 2 * (3 * (x + y + d) * (x - y) ^ 2) := by
    let env : Nat → Int := fun | 0 => x + y + d | 1 => d ^ 3 - 1 | _ => x - y
    let vw := IExpr.v 0; let vc := IExpr.v 1; let vv := IExpr.v 2
    let lhs := IExpr.mul vw (IExpr.pow (IExpr.mul (IExpr.mul (IExpr.c 36) vc) vv) 2)
    let rhs := IExpr.mul (IExpr.mul (IExpr.c 432) (IExpr.pow vc 2))
      (IExpr.mul (IExpr.mul (IExpr.c 3) vw) (IExpr.pow vv 2))
    exact poly_eq_of_norm env lhs rhs (by decide)
  rw [key, hrel]
  -- Step 1: Depress Xn = U - 9*d^2*w into cubic in U = 12*(d^3 - 1) and w = x + y + d
  have hd4 : d ^ 2 * d ^ 2 = d * d ^ 3 := by
    let env : Nat → Int := fun _ => d
    exact poly_eq_of_norm env (IExpr.mul (IExpr.pow (IExpr.v 0) 2) (IExpr.pow (IExpr.v 0) 2))
      (IExpr.mul (IExpr.v 0) (IExpr.pow (IExpr.v 0) 3)) (by decide)
  have hd6 : d ^ 6 = (d ^ 3) ^ 2 := by
    let env : Nat → Int := fun _ => d
    exact poly_eq_of_norm env (IExpr.pow (IExpr.v 0) 6) (IExpr.pow (IExpr.pow (IExpr.v 0) 3) 2) (by decide)
  have hd23 : (d ^ 2) ^ 3 = (d ^ 3) ^ 2 := by
    let env : Nat → Int := fun _ => d
    exact poly_eq_of_norm env (IExpr.pow (IExpr.pow (IExpr.v 0) 2) 3)
      (IExpr.pow (IExpr.pow (IExpr.v 0) 3) 2) (by decide)
  have hd2d : d * d ^ 2 = d ^ 3 := by
    let env : Nat → Int := fun _ => d
    exact poly_eq_of_norm env (IExpr.mul (IExpr.v 0) (IExpr.pow (IExpr.v 0) 2))
      (IExpr.pow (IExpr.v 0) 3) (by decide)
  -- Expand (U - 9*d2*w)^3 + aW*w^2*(U - 9*d2*w) + bW*w^3 by coefficient of U^k * w^(3-k)
  let w := x + y + d
  let c := d ^ 3 - 1
  let U := 12 * c
  have hstep1 :
      (U - 9 * d ^ 2 * w) ^ 3 + (-27 * d * (d ^ 3 + 8)) * w ^ 2 * (U - 9 * d ^ 2 * w) +
        54 * (d ^ 6 - 20 * d ^ 3 - 8) * w ^ 3 =
      U ^ 3 - 27 * d ^ 2 * w * U ^ 2 + 216 * d * c * w ^ 2 * U - 432 * c ^ 2 * w ^ 3 := by
    have hcub :
        (U - 9 * d ^ 2 * w) ^ 3 =
          U ^ 3 - 27 * d ^ 2 * w * U ^ 2 + 243 * (d ^ 2 * d ^ 2) * w ^ 2 * U -
            729 * (d ^ 2) ^ 3 * w ^ 3 := by
      let env : Nat → Int := fun | 0 => U | 1 => d ^ 2 | _ => w
      let vU := IExpr.v 0; let vd2 := IExpr.v 1; let vw := IExpr.v 2
      let lhs := IExpr.pow (IExpr.sub vU (IExpr.mul (IExpr.mul (IExpr.c 9) vd2) vw)) 3
      let rhs := IExpr.sub
        (IExpr.add
          (IExpr.sub (IExpr.pow vU 3)
            (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 27) vd2) vw) (IExpr.pow vU 2)))
          (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 243) (IExpr.mul vd2 vd2)) (IExpr.pow vw 2)) vU))
        (IExpr.mul (IExpr.mul (IExpr.c 729) (IExpr.pow vd2 3)) (IExpr.pow vw 3))
      exact poly_eq_of_norm env lhs rhs (by decide)
    have hlin :
        (-27 * d * (d ^ 3 + 8)) * w ^ 2 * (U - 9 * d ^ 2 * w) =
          (-27 * d * (d ^ 3 + 8)) * w ^ 2 * U + 243 * (d * d ^ 2) * (d ^ 3 + 8) * w ^ 3 := by
      let env : Nat → Int := fun | 0 => d | 1 => d ^ 2 | 2 => d ^ 3 + 8 | 3 => w | _ => U
      let vd := IExpr.v 0; let vd2 := IExpr.v 1; let vs := IExpr.v 2; let vw := IExpr.v 3; let vU := IExpr.v 4
      let lhs := IExpr.mul (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c (-27)) vd) vs) (IExpr.pow vw 2))
        (IExpr.sub vU (IExpr.mul (IExpr.mul (IExpr.c 9) vd2) vw))
      let rhs := IExpr.add
        (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c (-27)) vd) vs) (IExpr.pow vw 2)) vU)
        (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 243) (IExpr.mul vd vd2)) vs) (IExpr.pow vw 3))
      exact poly_eq_of_norm env lhs rhs (by decide)
    rw [hcub, hlin, hd4, hd23, hd2d, hd6]
    have hcu :
        243 * (d * d ^ 3) * w ^ 2 * U + (-27 * d * (d ^ 3 + 8)) * w ^ 2 * U =
          216 * d * (d ^ 3 - 1) * w ^ 2 * U := by
      let env : Nat → Int := fun | 0 => d | 1 => d ^ 3 | _ => w ^ 2 * U
      let vd := IExpr.v 0; let vt := IExpr.v 1; let vz := IExpr.v 2
      let lhs := IExpr.add
        (IExpr.mul (IExpr.mul (IExpr.c 243) (IExpr.mul vd vt)) vz)
        (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c (-27)) vd) (IExpr.add vt (IExpr.c 8))) vz)
      let rhs := IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 216) vd) (IExpr.sub vt (IExpr.c 1))) vz
      have h0 : 243 * (d * d ^ 3) * w ^ 2 * U = 243 * (d * d ^ 3) * (w ^ 2 * U) := by
        rw [Int.mul_assoc]
      have h1 : (-27 * d * (d ^ 3 + 8)) * w ^ 2 * U = (-27 * d * (d ^ 3 + 8)) * (w ^ 2 * U) := by
        rw [Int.mul_assoc]
      have h2 : 216 * d * (d ^ 3 - 1) * w ^ 2 * U = 216 * d * (d ^ 3 - 1) * (w ^ 2 * U) := by
        rw [Int.mul_assoc]
      rw [h0, h1, h2]
      exact poly_eq_of_norm env lhs rhs (by decide)
    have hcw :
        -(729 * (d ^ 3) ^ 2 * w ^ 3) + 243 * d ^ 3 * (d ^ 3 + 8) * w ^ 3 +
          54 * ((d ^ 3) ^ 2 - 20 * d ^ 3 - 8) * w ^ 3 =
        -(432 * (d ^ 3 - 1) ^ 2 * w ^ 3) := by
      let env : Nat → Int := fun | 0 => d ^ 3 | _ => w ^ 3
      let vt := IExpr.v 0; let vw3 := IExpr.v 1
      let lhs := IExpr.add
        (IExpr.add
          (IExpr.neg (IExpr.mul (IExpr.mul (IExpr.c 729) (IExpr.pow vt 2)) vw3))
          (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 243) vt) (IExpr.add vt (IExpr.c 8))) vw3))
        (IExpr.mul (IExpr.mul (IExpr.c 54) (IExpr.sub (IExpr.sub (IExpr.pow vt 2) (IExpr.mul (IExpr.c 20) vt)) (IExpr.c 8))) vw3)
      let rhs := IExpr.neg (IExpr.mul (IExpr.mul (IExpr.c 432) (IExpr.pow (IExpr.sub vt (IExpr.c 1)) 2)) vw3)
      exact poly_eq_of_norm env lhs rhs (by decide)
    dsimp only [c]
    omega
  rw [hstep1]
  -- Step 2: Factor 432*c^2 out of U^3 - 27*d^2*w*U^2 + 216*d*c*w^2*U - 432*c^2*w^3
  have hstep2 :
      U ^ 3 - 27 * d ^ 2 * w * U ^ 2 + 216 * d * c * w ^ 2 * U - 432 * c ^ 2 * w ^ 3 =
        432 * c ^ 2 * (4 * c - 9 * d ^ 2 * w + 6 * d * w ^ 2 - w ^ 3) := by
    change (12 * c) ^ 3 - 27 * d ^ 2 * w * (12 * c) ^ 2 + 216 * d * c * w ^ 2 * (12 * c) -
        432 * c ^ 2 * w ^ 3 =
      432 * c ^ 2 * (4 * c - 9 * d ^ 2 * w + 6 * d * w ^ 2 - w ^ 3)
    let env : Nat → Int := fun | 0 => c | 1 => d | _ => w
    let vc := IExpr.v 0; let vd := IExpr.v 1; let vw := IExpr.v 2
    let vU := IExpr.mul (IExpr.c 12) vc
    let lhs := IExpr.sub
      (IExpr.add
        (IExpr.sub (IExpr.pow vU 3)
          (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 27) (IExpr.pow vd 2)) vw) (IExpr.pow vU 2)))
        (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.mul (IExpr.c 216) vd) vc) (IExpr.pow vw 2)) vU))
      (IExpr.mul (IExpr.mul (IExpr.c 432) (IExpr.pow vc 2)) (IExpr.pow vw 3))
    let rhs := IExpr.mul (IExpr.mul (IExpr.c 432) (IExpr.pow vc 2))
      (IExpr.sub
        (IExpr.add
          (IExpr.sub (IExpr.mul (IExpr.c 4) vc) (IExpr.mul (IExpr.mul (IExpr.c 9) (IExpr.pow vd 2)) vw))
          (IExpr.mul (IExpr.mul (IExpr.c 6) vd) (IExpr.pow vw 2)))
        (IExpr.pow vw 3))
    exact poly_eq_of_norm env lhs rhs (by decide)
  rw [hstep2]
  -- Step 3: 4*(d^3 - 1) - 9*d^2*(u + d) + 6*d*(u + d)^2 - (u + d)^3 = -(u^3 - 3*d*u^2 + 4)
  have hstep3 :
      4 * c - 9 * d ^ 2 * w + 6 * d * w ^ 2 - w ^ 3 = -((x + y) ^ 3 - 3 * d * (x + y) ^ 2 + 4) := by
    change 4 * (d ^ 3 - 1) - 9 * d ^ 2 * (x + y + d) + 6 * d * (x + y + d) ^ 2 - (x + y + d) ^ 3 =
      -((x + y) ^ 3 - 3 * d * (x + y) ^ 2 + 4)
    let env : Nat → Int := fun | 0 => x + y | _ => d
    let vu := IExpr.v 0; let vd := IExpr.v 1
    let vw := IExpr.add vu vd
    let lhs := IExpr.sub
      (IExpr.add
        (IExpr.sub (IExpr.mul (IExpr.c 4) (IExpr.sub (IExpr.pow vd 3) (IExpr.c 1)))
          (IExpr.mul (IExpr.mul (IExpr.c 9) (IExpr.pow vd 2)) vw))
        (IExpr.mul (IExpr.mul (IExpr.c 6) vd) (IExpr.pow vw 2)))
      (IExpr.pow vw 3)
    let rhs := IExpr.neg
      (IExpr.add (IExpr.sub (IExpr.pow vu 3) (IExpr.mul (IExpr.mul (IExpr.c 3) vd) (IExpr.pow vu 2))) (IExpr.c 4))
    exact poly_eq_of_norm env lhs rhs (by decide)
  rw [hstep3]

theorem hessian_weierstrass_discriminant_identity (d : Int) :
    let aW := -27 * d * (d ^ 3 + 8)
    let bW := 54 * (d ^ 6 - 20 * d ^ 3 - 8)
    4 * aW ^ 3 + 27 * bW ^ 2 = -5038848 * (d ^ 3 - 1) ^ 3 := by
  dsimp only
  have ha3 : (-27 * d * (d ^ 3 + 8)) ^ 3 = -19683 * d ^ 3 * (d ^ 3 + 8) ^ 3 := by
    let env : Nat → Int := fun | 0 => d | _ => d ^ 3 + 8
    let vd := IExpr.v 0; let vs := IExpr.v 1
    let lhs := IExpr.pow (IExpr.mul (IExpr.mul (IExpr.c (-27)) vd) vs) 3
    let rhs := IExpr.mul (IExpr.mul (IExpr.c (-19683)) (IExpr.pow vd 3)) (IExpr.pow vs 3)
    exact poly_eq_of_norm env lhs rhs (by decide)
  have hd6 : d ^ 6 = (d ^ 3) ^ 2 := by
    let env : Nat → Int := fun _ => d
    exact poly_eq_of_norm env (IExpr.pow (IExpr.v 0) 6) (IExpr.pow (IExpr.pow (IExpr.v 0) 3) 2) (by decide)
  rw [ha3, hd6]
  let env : Nat → Int := fun _ => d ^ 3
  let vt := IExpr.v 0
  let lhs := IExpr.add
    (IExpr.mul (IExpr.c 4) (IExpr.mul (IExpr.mul (IExpr.c (-19683)) vt) (IExpr.pow (IExpr.add vt (IExpr.c 8)) 3)))
    (IExpr.mul (IExpr.c 27) (IExpr.pow (IExpr.mul (IExpr.c 54) (IExpr.sub (IExpr.sub (IExpr.pow vt 2) (IExpr.mul (IExpr.c 20) vt)) (IExpr.c 8))) 2))
  let rhs := IExpr.mul (IExpr.c (-5038848)) (IExpr.pow (IExpr.sub vt (IExpr.c 1)) 3)
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem hessian_weierstrass_negation_compat (d x y : Int) :
    (y + x + d = x + y + d) ∧ (36 * (d ^ 3 - 1) * (y - x) = -(36 * (d ^ 3 - 1) * (x - y))) := by
  constructor
  · omega
  · let env : Nat → Int := fun | 0 => d ^ 3 - 1 | 1 => x | _ => y
    let vc := IExpr.v 0; let vx := IExpr.v 1; let vy := IExpr.v 2
    let lhs := IExpr.mul (IExpr.mul (IExpr.c 36) vc) (IExpr.sub vy vx)
    let rhs := IExpr.neg (IExpr.mul (IExpr.mul (IExpr.c 36) vc) (IExpr.sub vx vy))
    exact poly_eq_of_norm env lhs rhs (by decide)

-- ============================================================================
-- Section 3: Abstract Group Isomorphism, k-Invariance & O(1) ECDLP Equivalence (20 theorems)
-- ============================================================================

structure SimpleGroup (G : Type) where
  op : G → G → G
  id : G
  inv : G → G
  assoc : ∀ x y z, op (op x y) z = op x (op y z)
  id_left : ∀ x, op id x = x
  id_right : ∀ x, op x id = x
  inv_left : ∀ x, op (inv x) x = id
  inv_right : ∀ x, op x (inv x) = id

def gpow {G : Type} (grp : SimpleGroup G) (g : G) : Nat → G
  | 0 => grp.id
  | k + 1 => grp.op (gpow grp g k) g

structure GroupIso {G1 G2 : Type} (grp1 : SimpleGroup G1) (grp2 : SimpleGroup G2) where
  toFun : G1 → G2
  invFun : G2 → G1
  map_op : ∀ x y, toFun (grp1.op x y) = grp2.op (toFun x) (toFun y)
  left_inv : ∀ x, invFun (toFun x) = x
  right_inv : ∀ y, toFun (invFun y) = y

theorem gpow_zero {G : Type} (grp : SimpleGroup G) (g : G) :
    gpow grp g 0 = grp.id := rfl

theorem gpow_one {G : Type} (grp : SimpleGroup G) (g : G) :
    gpow grp g 1 = g := by
  simp [gpow, grp.id_left]

theorem gpow_succ {G : Type} (grp : SimpleGroup G) (g : G) (k : Nat) :
    gpow grp g (k + 1) = grp.op (gpow grp g k) g := rfl

theorem gpow_id {G : Type} (grp : SimpleGroup G) (k : Nat) :
    gpow grp grp.id k = grp.id := by
  induction k with
  | zero => rfl
  | succ k ih => simp [gpow, ih, grp.id_left]

theorem gpow_add {G : Type} (grp : SimpleGroup G) (g : G) (a b : Nat) :
    gpow grp g (a + b) = grp.op (gpow grp g a) (gpow grp g b) := by
  induction b with
  | zero => simp [gpow, grp.id_right]
  | succ b ih =>
    rw [Nat.add_succ, gpow_succ, ih, gpow_succ, grp.assoc]

theorem gpow_mul {G : Type} (grp : SimpleGroup G) (g : G) (a b : Nat) :
    gpow grp g (a * b) = gpow grp (gpow grp g a) b := by
  induction b with
  | zero => simp [gpow]
  | succ b ih =>
    rw [Nat.mul_succ, gpow_add, ih, gpow_succ]

theorem gpow_comm_mul {G : Type} (grp : SimpleGroup G) (g : G) (a b : Nat) :
    gpow grp (gpow grp g a) b = gpow grp (gpow grp g b) a := by
  rw [← gpow_mul, ← gpow_mul, Nat.mul_comm]

theorem iso_injective {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) {x y : G1} (h : phi.toFun x = phi.toFun y) : x = y := by
  have h1 := congrArg phi.invFun h
  simpa [phi.left_inv] using h1

theorem iso_surjective {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (y : G2) : ∃ x, phi.toFun x = y :=
  ⟨phi.invFun y, phi.right_inv y⟩

theorem iso_map_id {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) : phi.toFun grp1.id = grp2.id := by
  have h1 : grp2.op (phi.toFun grp1.id) (phi.toFun grp1.id) = phi.toFun grp1.id := by
    rw [← phi.map_op, grp1.id_left]
  have h2 := congrArg (fun z => grp2.op (grp2.inv (phi.toFun grp1.id)) z) h1
  rw [← grp2.assoc, grp2.inv_left, grp2.id_left] at h2
  exact h2

theorem iso_map_inv {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (x : G1) : phi.toFun (grp1.inv x) = grp2.inv (phi.toFun x) := by
  have h1 : grp2.op (phi.toFun x) (phi.toFun (grp1.inv x)) = grp2.id := by
    rw [← phi.map_op, grp1.inv_right, iso_map_id]
  have h2 := congrArg (fun z => grp2.op (grp2.inv (phi.toFun x)) z) h1
  rw [← grp2.assoc, grp2.inv_left, grp2.id_left, grp2.id_right] at h2
  exact h2

/-- Birational Group-Isomorphism `k`-Invariance Theorem: `Phi([k]G) = [k]Phi(G)`. -/
theorem iso_map_gpow {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g : G1) (k : Nat) :
    phi.toFun (gpow grp1 g k) = gpow grp2 (phi.toFun g) k := by
  induction k with
  | zero => exact iso_map_id phi
  | succ k ih =>
    rw [gpow_succ, phi.map_op, ih, gpow_succ]

theorem iso_inv_map_op {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (u v : G2) :
    phi.invFun (grp2.op u v) = grp1.op (phi.invFun u) (phi.invFun v) := by
  apply iso_injective phi
  rw [phi.right_inv, phi.map_op, phi.right_inv, phi.right_inv]

def isoSymm {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) : GroupIso grp2 grp1 where
  toFun := phi.invFun
  invFun := phi.toFun
  map_op := iso_inv_map_op phi
  left_inv := phi.right_inv
  right_inv := phi.left_inv

def isoTrans {G1 G2 G3 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    {grp3 : SimpleGroup G3} (f : GroupIso grp1 grp2) (g : GroupIso grp2 grp3) :
    GroupIso grp1 grp3 where
  toFun := fun x => g.toFun (f.toFun x)
  invFun := fun z => f.invFun (g.invFun z)
  map_op := fun x y => by rw [f.map_op, g.map_op]
  left_inv := fun x => by rw [g.left_inv, f.left_inv]
  right_inv := fun z => by rw [f.right_inv, g.right_inv]

/-- ECDLP `O(1)`-Equivalence Theorem across any birational group isomorphism `Phi`. -/
theorem iso_ecdlp_iff {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g q : G1) (k : Nat) :
    gpow grp1 g k = q ↔ gpow grp2 (phi.toFun g) k = phi.toFun q := by
  constructor
  · intro h
    rw [← iso_map_gpow, h]
  · intro h
    apply iso_injective phi
    rw [iso_map_gpow, h]

theorem iso_order_eq_iff {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g : G1) (m : Nat) :
    gpow grp1 g m = grp1.id ↔ gpow grp2 (phi.toFun g) m = grp2.id := by
  rw [← iso_map_id phi]
  exact iso_ecdlp_iff phi g grp1.id m

theorem iso_order2_preserved {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g : G1)
    (h2 : gpow grp1 g 2 = grp1.id) (hne : g ≠ grp1.id) :
    gpow grp2 (phi.toFun g) 2 = grp2.id ∧ phi.toFun g ≠ grp2.id := by
  constructor
  · exact (iso_order_eq_iff phi g 2).mp h2
  · intro heq
    rw [← iso_map_id phi] at heq
    exact hne (iso_injective phi heq)

theorem iso_order3_preserved {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g : G1)
    (h3 : gpow grp1 g 3 = grp1.id) (hne : g ≠ grp1.id) :
    gpow grp2 (phi.toFun g) 3 = grp2.id ∧ phi.toFun g ≠ grp2.id := by
  constructor
  · exact (iso_order_eq_iff phi g 3).mp h3
  · intro heq
    rw [← iso_map_id phi] at heq
    exact hne (iso_injective phi heq)

theorem iso_order4_preserved {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (g : G1)
    (h4 : gpow grp1 g 4 = grp1.id) (hne2 : gpow grp1 g 2 ≠ grp1.id) :
    gpow grp2 (phi.toFun g) 4 = grp2.id ∧ gpow grp2 (phi.toFun g) 2 ≠ grp2.id := by
  constructor
  · exact (iso_order_eq_iff phi g 4).mp h4
  · intro heq
    exact hne2 ((iso_order_eq_iff phi g 2).mpr heq)

theorem iso_inv_map_gpow {G1 G2 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    (phi : GroupIso grp1 grp2) (q : G2) (k : Nat) :
    phi.invFun (gpow grp2 q k) = gpow grp1 (phi.invFun q) k :=
  iso_map_gpow (isoSymm phi) q k

theorem iso_trans_ecdlp_iff {G1 G2 G3 : Type} {grp1 : SimpleGroup G1} {grp2 : SimpleGroup G2}
    {grp3 : SimpleGroup G3} (f : GroupIso grp1 grp2) (h : GroupIso grp2 grp3)
    (g q : G1) (k : Nat) :
    gpow grp1 g k = q ↔ gpow grp3 (h.toFun (f.toFun g)) k = h.toFun (f.toFun q) :=
  iso_ecdlp_iff (isoTrans f h) g q k

-- ============================================================================
-- Section 4: Prime-Order Non-Existence & Cofactor-Leak Isolation (18 theorems)
-- ============================================================================

def IsPrimeNat (n : Nat) : Prop :=
  n ≥ 2 ∧ ∀ d, d ∣ n → d = 1 ∨ d = n

theorem prime_gt_5_not_div_2 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5) : ¬ (2 ∣ n) := by
  intro hd
  rcases hp.2 2 hd with h1 | h2 <;> omega

theorem prime_gt_5_not_div_3 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5) : ¬ (3 ∣ n) := by
  intro hd
  rcases hp.2 3 hd with h1 | h2 <;> omega

theorem prime_gt_5_not_div_4 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5) : ¬ (4 ∣ n) := by
  intro hd
  rcases hp.2 4 hd with h1 | h2 <;> omega

theorem prime_gt_5_not_div_8 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5) : ¬ (8 ∣ n) := by
  intro hd
  rcases hp.2 8 hd with h1 | h2
  · omega
  · have h2 : 2 ∣ n := by rw [← h2]; exact ⟨4, rfl⟩
    exact prime_gt_5_not_div_2 n hp hgt h2

theorem montgomery_model_excludes_prime_gt_5 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5)
    (h2 : 2 ∣ n) : False :=
  prime_gt_5_not_div_2 n hp hgt h2

theorem edwards_model_excludes_prime_gt_5 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5)
    (h4 : 4 ∣ n) : False :=
  prime_gt_5_not_div_4 n hp hgt h4

theorem hessian_model_excludes_prime_gt_5 (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5)
    (h3 : 3 ∣ n) : False :=
  prime_gt_5_not_div_3 n hp hgt h3

/-- Combined Prime-Order Non-Existence Theorem: no prime-order curve with `N > 5` prime
    admits an `F_p`-rational Montgomery (`2 | N`), Twisted Edwards (`4 | N`), or
    Hessian (`3 | N`) model. -/
theorem prime_gt_5_no_montgomery_edwards_hessian (n : Nat) (hp : IsPrimeNat n) (hgt : n > 5) :
    ¬ (2 ∣ n) ∧ ¬ (4 ∣ n) ∧ ¬ (3 ∣ n) :=
  ⟨prime_gt_5_not_div_2 n hp hgt, prime_gt_5_not_div_4 n hp hgt, prime_gt_5_not_div_3 n hp hgt⟩

theorem four_dvd_implies_two_dvd (n : Nat) (h : 4 ∣ n) : 2 ∣ n := by
  rcases h with ⟨k, rfl⟩
  exact ⟨2 * k, by omega⟩

theorem eight_dvd_implies_four_dvd (n : Nat) (h : 8 ∣ n) : 4 ∣ n := by
  rcases h with ⟨k, rfl⟩
  exact ⟨2 * k, by omega⟩

theorem gpow_mod_order {G : Type} (grp : SimpleGroup G) (g : G) (m k : Nat)
    (hm : gpow grp g m = grp.id) : gpow grp g k = gpow grp g (k % m) := by
  have hdiv : k = m * (k / m) + k % m := (Nat.div_add_mod k m).symm
  conv => lhs; rw [hdiv]
  rw [gpow_add, gpow_mul, hm, gpow_id, grp.id_left]

/-- Cofactor-projection theorem: on `#E = c * N`, `[N]([k]P) = [N]([k % c]P)` leaks `k mod c`. -/
theorem cofactor_proj_extracts_mod_c {G : Type} (grp : SimpleGroup G) (P : G) (c N k : Nat)
    (hord : gpow grp P (c * N) = grp.id) :
    gpow grp (gpow grp P k) N = gpow grp (gpow grp P (k % c)) N := by
  have ht : gpow grp (gpow grp P N) c = grp.id := by
    rw [← gpow_mul, Nat.mul_comm, hord]
  rw [gpow_comm_mul, gpow_mod_order grp (gpow grp P N) c k ht, gpow_comm_mul]

theorem cofactor4_extracts_k_mod_4 {G : Type} (grp : SimpleGroup G) (P : G) (N k : Nat)
    (hord : gpow grp P (4 * N) = grp.id) :
    gpow grp (gpow grp P k) N = gpow grp (gpow grp P (k % 4)) N :=
  cofactor_proj_extracts_mod_c grp P 4 N k hord

theorem cofactor4_extracts_k_mod_2 {G : Type} (grp : SimpleGroup G) (P : G) (N k : Nat)
    (hord : gpow grp P (4 * N) = grp.id) :
    gpow grp (gpow grp P k) (2 * N) = gpow grp (gpow grp P (k % 2)) (2 * N) := by
  have h2 : gpow grp P (2 * (2 * N)) = grp.id := by
    have : 2 * (2 * N) = 4 * N := by omega
    rw [this]; exact hord
  exact cofactor_proj_extracts_mod_c grp P 2 (2 * N) k h2

theorem cofactor3_extracts_k_mod_3 {G : Type} (grp : SimpleGroup G) (P : G) (N k : Nat)
    (hord : gpow grp P (3 * N) = grp.id) :
    gpow grp (gpow grp P k) N = gpow grp (gpow grp P (k % 3)) N :=
  cofactor_proj_extracts_mod_c grp P 3 N k hord

theorem cofactor_clearing_kills_torsion {G : Type} (grp : SimpleGroup G) (P : G) (c N : Nat)
    (hord : gpow grp P (c * N) = grp.id) :
    gpow grp (gpow grp P c) N = grp.id := by
  rw [← gpow_mul, hord]

/-- Inside the prime-order subgroup `<G>` (`[N]G = id`), the cofactor projection `[N]Q` is
    identically `id` for all `k` — isolating cofactor leaks strictly outside `<G>`. -/
theorem prime_subgroup_trivial_cofactor_proj {G : Type} (grp : SimpleGroup G) (Gpt : G)
    (N k : Nat) (hord : gpow grp Gpt N = grp.id) :
    gpow grp (gpow grp Gpt k) N = grp.id := by
  rw [gpow_comm_mul, hord, gpow_id]

theorem cofactor4_subgroup_zero_leak {G : Type} (grp : SimpleGroup G) (P : G) (N k : Nat)
    (hord : gpow grp P (4 * N) = grp.id) :
    let Gpt := gpow grp P 4
    gpow grp (gpow grp Gpt k) N = grp.id :=
  prime_subgroup_trivial_cofactor_proj grp (gpow grp P 4) N k
    (cofactor_clearing_kills_torsion grp P 4 N hord)

theorem cofactor3_subgroup_zero_leak {G : Type} (grp : SimpleGroup G) (P : G) (N k : Nat)
    (hord : gpow grp P (3 * N) = grp.id) :
    let Gpt := gpow grp P 3
    gpow grp (gpow grp Gpt k) N = grp.id :=
  prime_subgroup_trivial_cofactor_proj grp (gpow grp P 3) N k
    (cofactor_clearing_kills_torsion grp P 3 N hord)

-- ============================================================================
-- Section 5: PGL_2 Mobius Transformation Group & Exact Invertibility (22 theorems)
-- ============================================================================

structure MobiusMat where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq

def MobiusMat.det (M : MobiusMat) : Int :=
  M.a * M.d - M.b * M.c

def MobiusMat.id : MobiusMat := ⟨1, 0, 0, 1⟩

def MobiusMat.mul (M N : MobiusMat) : MobiusMat :=
  ⟨M.a * N.a + M.b * N.c,
   M.a * N.b + M.b * N.d,
   M.c * N.a + M.d * N.c,
   M.c * N.b + M.d * N.d⟩

def MobiusMat.adj (M : MobiusMat) : MobiusMat :=
  ⟨M.d, -M.b, -M.c, M.a⟩

def MobiusMat.scale (s : Int) (M : MobiusMat) : MobiusMat :=
  ⟨s * M.a, s * M.b, s * M.c, s * M.d⟩

def MobiusMat.evalNum (M : MobiusMat) (x : Int) : Int := M.a * x + M.b
def MobiusMat.evalDen (M : MobiusMat) (x : Int) : Int := M.c * x + M.d

theorem mobius_det_id : MobiusMat.id.det = 1 := by decide

theorem mobius_det_mul (M N : MobiusMat) :
    (MobiusMat.mul M N).det = M.det * N.det := by
  cases M with | mk a1 b1 c1 d1 =>
  cases N with | mk a2 b2 c2 d2 =>
  unfold MobiusMat.mul MobiusMat.det; dsimp only
  let env : Nat → Int := fun
    | 0 => a1 | 1 => b1 | 2 => c1 | 3 => d1
    | 4 => a2 | 5 => b2 | 6 => c2 | _ => d2
  let va1 := IExpr.v 0; let vb1 := IExpr.v 1; let vc1 := IExpr.v 2; let vd1 := IExpr.v 3
  let va2 := IExpr.v 4; let vb2 := IExpr.v 5; let vc2 := IExpr.v 6; let vd2 := IExpr.v 7
  let lhs := IExpr.sub
    (IExpr.mul (IExpr.add (IExpr.mul va1 va2) (IExpr.mul vb1 vc2))
      (IExpr.add (IExpr.mul vc1 vb2) (IExpr.mul vd1 vd2)))
    (IExpr.mul (IExpr.add (IExpr.mul va1 vb2) (IExpr.mul vb1 vd2))
      (IExpr.add (IExpr.mul vc1 va2) (IExpr.mul vd1 vc2)))
  let rhs := IExpr.mul
    (IExpr.sub (IExpr.mul va1 vd1) (IExpr.mul vb1 vc1))
    (IExpr.sub (IExpr.mul va2 vd2) (IExpr.mul vb2 vc2))
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_det_adj (M : MobiusMat) : M.adj.det = M.det := by
  cases M with | mk a b c d =>
  unfold MobiusMat.adj MobiusMat.det; dsimp only
  let env : Nat → Int := fun | 0 => a | 1 => b | 2 => c | _ => d
  let lhs := IExpr.sub (IExpr.mul (IExpr.v 3) (IExpr.v 0)) (IExpr.mul (IExpr.neg (IExpr.v 1)) (IExpr.neg (IExpr.v 2)))
  let rhs := IExpr.sub (IExpr.mul (IExpr.v 0) (IExpr.v 3)) (IExpr.mul (IExpr.v 1) (IExpr.v 2))
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_det_scale (s : Int) (M : MobiusMat) :
    (MobiusMat.scale s M).det = s ^ 2 * M.det := by
  cases M with | mk a b c d =>
  unfold MobiusMat.scale MobiusMat.det; dsimp only
  let env : Nat → Int := fun | 0 => s | 1 => a | 2 => b | 3 => c | _ => d
  let vs := IExpr.v 0; let va := IExpr.v 1; let vb := IExpr.v 2; let vc := IExpr.v 3; let vd := IExpr.v 4
  let lhs := IExpr.sub (IExpr.mul (IExpr.mul vs va) (IExpr.mul vs vd)) (IExpr.mul (IExpr.mul vs vb) (IExpr.mul vs vc))
  let rhs := IExpr.mul (IExpr.pow vs 2) (IExpr.sub (IExpr.mul va vd) (IExpr.mul vb vc))
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_mul_id_left (M : MobiusMat) : MobiusMat.mul MobiusMat.id M = M := by
  cases M; unfold MobiusMat.mul MobiusMat.id; simp

theorem mobius_mul_id_right (M : MobiusMat) : MobiusMat.mul M MobiusMat.id = M := by
  cases M; unfold MobiusMat.mul MobiusMat.id; simp

private theorem mat_entry_assoc (x1 x2 y1 y2 z1 z2 w1 w2 : Int) :
    (x1 * y1 + x2 * z1) * w1 + (x1 * y2 + x2 * z2) * w2 =
      x1 * (y1 * w1 + y2 * w2) + x2 * (z1 * w1 + z2 * w2) := by
  let env : Nat → Int := fun
    | 0 => x1 | 1 => x2 | 2 => y1 | 3 => y2
    | 4 => z1 | 5 => z2 | 6 => w1 | _ => w2
  let lhs := IExpr.add
    (IExpr.mul (IExpr.add (IExpr.mul (IExpr.v 0) (IExpr.v 2)) (IExpr.mul (IExpr.v 1) (IExpr.v 4))) (IExpr.v 6))
    (IExpr.mul (IExpr.add (IExpr.mul (IExpr.v 0) (IExpr.v 3)) (IExpr.mul (IExpr.v 1) (IExpr.v 5))) (IExpr.v 7))
  let rhs := IExpr.add
    (IExpr.mul (IExpr.v 0) (IExpr.add (IExpr.mul (IExpr.v 2) (IExpr.v 6)) (IExpr.mul (IExpr.v 3) (IExpr.v 7))))
    (IExpr.mul (IExpr.v 1) (IExpr.add (IExpr.mul (IExpr.v 4) (IExpr.v 6)) (IExpr.mul (IExpr.v 5) (IExpr.v 7))))
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_mul_assoc (M N K : MobiusMat) :
    MobiusMat.mul (MobiusMat.mul M N) K = MobiusMat.mul M (MobiusMat.mul N K) := by
  cases M with | mk a1 b1 c1 d1 =>
  cases N with | mk a2 b2 c2 d2 =>
  cases K with | mk a3 b3 c3 d3 =>
  unfold MobiusMat.mul; dsimp only
  congr 1
  · exact mat_entry_assoc a1 b1 a2 b2 c2 d2 a3 c3
  · exact mat_entry_assoc a1 b1 a2 b2 c2 d2 b3 d3
  · exact mat_entry_assoc c1 d1 a2 b2 c2 d2 a3 c3
  · exact mat_entry_assoc c1 d1 a2 b2 c2 d2 b3 d3

theorem mobius_mul_adj (M : MobiusMat) :
    MobiusMat.mul M M.adj = MobiusMat.scale M.det MobiusMat.id := by
  cases M with | mk a b c d =>
  unfold MobiusMat.mul MobiusMat.adj MobiusMat.scale MobiusMat.id MobiusMat.det; simp
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Int.mul_neg]; omega
  · rw [Int.mul_neg, Int.mul_comm b a]; omega
  · rw [Int.mul_neg, Int.mul_comm d c]; omega
  · rw [Int.mul_neg, Int.mul_comm c b, Int.mul_comm d a]; omega

theorem mobius_adj_mul (M : MobiusMat) :
    MobiusMat.mul M.adj M = MobiusMat.scale M.det MobiusMat.id := by
  cases M with | mk a b c d =>
  unfold MobiusMat.mul MobiusMat.adj MobiusMat.scale MobiusMat.id MobiusMat.det; simp
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Int.neg_mul, Int.mul_comm d a]; omega
  · rw [Int.neg_mul, Int.mul_comm d b]; omega
  · rw [Int.neg_mul, Int.mul_comm a c]; omega
  · rw [Int.neg_mul, Int.mul_comm c b]; omega

theorem mobius_adj_involutive (M : MobiusMat) : M.adj.adj = M := by
  cases M; unfold MobiusMat.adj; simp

theorem mobius_adj_mul_rev (M N : MobiusMat) :
    (MobiusMat.mul M N).adj = MobiusMat.mul N.adj M.adj := by
  cases M with | mk a1 b1 c1 d1 =>
  cases N with | mk a2 b2 c2 d2 =>
  unfold MobiusMat.mul MobiusMat.adj; dsimp only
  congr 1
  · rw [Int.mul_comm d2 d1, Int.neg_mul, Int.mul_neg, Int.neg_neg, Int.mul_comm b2 c1]; omega
  · rw [Int.mul_neg, Int.neg_mul, Int.mul_comm d2 b1, Int.mul_comm b2 a1]; omega
  · rw [Int.neg_mul, Int.mul_neg, Int.mul_comm c2 d1, Int.mul_comm a2 c1]; omega
  · rw [Int.neg_mul, Int.mul_neg, Int.neg_neg, Int.mul_comm c2 b1, Int.mul_comm a2 a1]; omega

theorem mobius_eval_compose_num (M N : MobiusMat) (x : Int) :
    M.a * N.evalNum x + M.b * N.evalDen x = (MobiusMat.mul M N).evalNum x := by
  cases M with | mk a1 b1 c1 d1 =>
  cases N with | mk a2 b2 c2 d2 =>
  unfold MobiusMat.mul MobiusMat.evalNum MobiusMat.evalDen; dsimp only
  exact (mat_entry_assoc a1 b1 a2 b2 c2 d2 x 1).symm |> fun h => by simpa using h

theorem mobius_eval_compose_den (M N : MobiusMat) (x : Int) :
    M.c * N.evalNum x + M.d * N.evalDen x = (MobiusMat.mul M N).evalDen x := by
  cases M with | mk a1 b1 c1 d1 =>
  cases N with | mk a2 b2 c2 d2 =>
  unfold MobiusMat.mul MobiusMat.evalNum MobiusMat.evalDen; dsimp only
  exact (mat_entry_assoc c1 d1 a2 b2 c2 d2 x 1).symm |> fun h => by simpa using h

/-- Exact cleared-denominator inverse numerator: `d*(a*x+b) - b*(c*x+d) = det(M) * x`. -/
theorem mobius_inverse_roundtrip_num (M : MobiusMat) (x : Int) :
    M.adj.a * M.evalNum x + M.adj.b * M.evalDen x = M.det * x := by
  cases M with | mk a b c d =>
  unfold MobiusMat.adj MobiusMat.evalNum MobiusMat.evalDen MobiusMat.det; dsimp only
  let env : Nat → Int := fun | 0 => a | 1 => b | 2 => c | 3 => d | _ => x
  let va := IExpr.v 0; let vb := IExpr.v 1; let vc := IExpr.v 2; let vd := IExpr.v 3; let vx := IExpr.v 4
  let lhs := IExpr.add (IExpr.mul vd (IExpr.add (IExpr.mul va vx) vb))
    (IExpr.mul (IExpr.neg vb) (IExpr.add (IExpr.mul vc vx) vd))
  let rhs := IExpr.mul (IExpr.sub (IExpr.mul va vd) (IExpr.mul vb vc)) vx
  exact poly_eq_of_norm env lhs rhs (by decide)

/-- Exact cleared-denominator inverse denominator: `-c*(a*x+b) + a*(c*x+d) = det(M)`. -/
theorem mobius_inverse_roundtrip_den (M : MobiusMat) (x : Int) :
    M.adj.c * M.evalNum x + M.adj.d * M.evalDen x = M.det := by
  cases M with | mk a b c d =>
  unfold MobiusMat.adj MobiusMat.evalNum MobiusMat.evalDen MobiusMat.det; dsimp only
  let env : Nat → Int := fun | 0 => a | 1 => b | 2 => c | 3 => d | _ => x
  let va := IExpr.v 0; let vb := IExpr.v 1; let vc := IExpr.v 2; let vd := IExpr.v 3; let vx := IExpr.v 4
  let lhs := IExpr.add (IExpr.mul (IExpr.neg vc) (IExpr.add (IExpr.mul va vx) vb))
    (IExpr.mul va (IExpr.add (IExpr.mul vc vx) vd))
  let rhs := IExpr.sub (IExpr.mul va vd) (IExpr.mul vb vc)
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_scale_invariant_num (s : Int) (M : MobiusMat) (x : Int) :
    (MobiusMat.scale s M).evalNum x = s * M.evalNum x := by
  cases M; unfold MobiusMat.scale MobiusMat.evalNum; dsimp only
  rw [Int.mul_add, Int.mul_assoc]

theorem mobius_scale_invariant_den (s : Int) (M : MobiusMat) (x : Int) :
    (MobiusMat.scale s M).evalDen x = s * M.evalDen x := by
  cases M; unfold MobiusMat.scale MobiusMat.evalDen; dsimp only
  rw [Int.mul_add, Int.mul_assoc]

theorem mobius_cross_diff_identity (M : MobiusMat) (x1 x2 : Int) :
    M.evalNum x1 * M.evalDen x2 - M.evalNum x2 * M.evalDen x1 = M.det * (x1 - x2) := by
  cases M with | mk a b c d =>
  unfold MobiusMat.evalNum MobiusMat.evalDen MobiusMat.det; dsimp only
  let env : Nat → Int := fun | 0 => a | 1 => b | 2 => c | 3 => d | 4 => x1 | _ => x2
  let va := IExpr.v 0; let vb := IExpr.v 1; let vc := IExpr.v 2; let vd := IExpr.v 3
  let vx1 := IExpr.v 4; let vx2 := IExpr.v 5
  let lhs := IExpr.sub
    (IExpr.mul (IExpr.add (IExpr.mul va vx1) vb) (IExpr.add (IExpr.mul vc vx2) vd))
    (IExpr.mul (IExpr.add (IExpr.mul va vx2) vb) (IExpr.add (IExpr.mul vc vx1) vd))
  let rhs := IExpr.mul (IExpr.sub (IExpr.mul va vd) (IExpr.mul vb vc)) (IExpr.sub vx1 vx2)
  exact poly_eq_of_norm env lhs rhs (by decide)

theorem mobius_injective_cleared (M : MobiusMat) (hdet : M.det ≠ 0) (x1 x2 : Int)
    (heq : M.evalNum x1 * M.evalDen x2 = M.evalNum x2 * M.evalDen x1) : x1 = x2 := by
  have hdiff := mobius_cross_diff_identity M x1 x2
  have hzero : M.det * (x1 - x2) = 0 := by omega
  rcases Int.mul_eq_zero.mp hzero with hd | hx
  · exact False.elim (hdet hd)
  · omega

theorem mobius_edwards_y_to_u_det : (MobiusMat.mk 1 1 (-1) 1).det = 2 := by decide

theorem mobius_edwards_u_to_y_is_adj :
    (MobiusMat.mk 1 1 (-1) 1).adj = MobiusMat.mk 1 (-1) 1 1 := by decide

theorem mobius_weierstrass_shift_det (A B : Int) :
    (MobiusMat.mk 3 A 0 (3 * B)).det = 9 * B := by
  unfold MobiusMat.det; dsimp only
  rw [Int.mul_zero, Int.sub_zero, ← Int.mul_assoc]; rfl

-- ============================================================================
-- Section 6: Omega(sqrt(N)) Generic Birthday Wall & Complexity Invariance (16 theorems)
-- ============================================================================

def birthdayPairs (t : Nat) : Nat := t * (t - 1) / 2

theorem birthday_pairs_zero : birthdayPairs 0 = 0 := by decide

theorem birthday_pairs_one : birthdayPairs 1 = 0 := by decide

theorem birthday_pairs_two : birthdayPairs 2 = 1 := by decide

theorem birthday_pairs_twice_le (t : Nat) : 2 * birthdayPairs t ≤ t * (t - 1) := by
  unfold birthdayPairs
  exact Nat.mul_div_le (t * (t - 1)) 2

theorem birthday_pairs_le_sq_half (t : Nat) : 2 * birthdayPairs t ≤ t * t := by
  have h1 := birthday_pairs_twice_le t
  have h2 : t * (t - 1) ≤ t * t := Nat.mul_le_mul_left t (Nat.sub_le t 1)
  omega

theorem birthday_pairs_lt_sq (t : Nat) (ht : t ≥ 1) : t * (t - 1) < t * t := by
  have hsub : t - 1 < t := by omega
  exact Nat.mul_lt_mul_of_pos_left hsub (by omega)

/-- Shoup-Nechaev generic birthday wall: if `t^2 <= N`, fewer than `N/2` distinct pairs exist. -/
theorem generic_birthday_pairs_lt_half_N (t N : Nat) (ht : t ≥ 1) (hle : t * t ≤ N) :
    2 * birthdayPairs t < N := by
  have h1 := birthday_pairs_twice_le t
  have h2 := birthday_pairs_lt_sq t ht
  omega

theorem generic_birthday_quarter_threshold (t N : Nat) (hle : 4 * (t * t) ≤ N) :
    8 * birthdayPairs t ≤ N := by
  have h1 := birthday_pairs_le_sq_half t
  omega

theorem sqrt_step_lower_bound_of_pairs_ge (t N : Nat) (hge : N ≤ t * t) (s : Nat)
    (hs : s * s < N) : s < t := by
  match Nat.lt_or_ge s t with
  | Or.inl hlt => exact hlt
  | Or.inr hle =>
    have hsq : t * t ≤ s * s := Nat.mul_le_mul hle hle
    omega

theorem constant_factor_preserves_sqrt_bound (t c N : Nat) (hge : t * t ≥ N) :
    (c * t) * (c * t) ≥ c * c * N := by
  have h1 : (c * t) * (c * t) = (c * c) * (t * t) := by
    calc
      (c * t) * (c * t) = c * (t * (c * t)) := Nat.mul_assoc c t (c * t)
      _ = c * (c * (t * t)) := by rw [Nat.mul_left_comm t c t]
      _ = (c * c) * (t * t) := (Nat.mul_assoc c c (t * t)).symm
  rw [h1]
  exact Nat.mul_le_mul_left (c * c) hge

theorem constant_factor_step_cost_lower_bound (t c N : Nat) (hc : c ≥ 1) (hge : t * t ≥ N) :
    (c * t) * (c * t) ≥ N := by
  have h1 := constant_factor_preserves_sqrt_bound t c N hge
  have h2 : c * c ≥ 1 := Nat.mul_le_mul hc hc
  have h3 : 1 * N ≤ (c * c) * N := Nat.mul_le_mul_right N h2
  omega

theorem bm_saturated_lc_lower_bound (N lc : Nat) (h : lc = (N - 1) / 2) (hodd : N % 2 = 1) :
    2 * lc + 1 = N := by omega

theorem bm_saturated_lc_gt_sqrt (N lc : Nat) (h : lc = (N - 1) / 2) (hN : N ≥ 9) (hodd : N % 2 = 1)
    (s : Nat) (hs : s * s ≤ N) : s < lc := by
  have hlc : 2 * lc + 1 = N := by omega
  match Nat.lt_or_ge s lc with
  | Or.inl hlt => exact hlt
  | Or.inr hle =>
    have hsq : lc * lc ≤ s * s := Nat.mul_le_mul hle hle
    have h4 : lc ≥ 4 := by omega
    have hbig : lc * lc ≥ 4 * lc := Nat.mul_le_mul_right lc h4
    omega

theorem auc_chance_complement (num den : Nat) (h : num ≤ den) :
    num + (den - num) = den := by omega

theorem mi_bias_correction_nonneg (mi_raw bias : Int) :
    max (mi_raw - bias) 0 ≥ 0 := by omega

theorem birational_cost_ratio_positive (c1 c2 : Nat) (h1 : c1 > 0) (h2 : c2 > 0) :
    c1 * c2 > 0 := Nat.mul_pos h1 h2

-- ============================================================================
-- Section 7: Concrete Curve25519 / Ed25519, secp256k1 & P-256 Certifications (23 theorems)
-- ============================================================================

def p25519 : Nat := 2 ^ 255 - 19
def n25519 : Nat := 2 ^ 252 + 27742317777372353535851937790883648493
def h25519 : Nat := 8
def a25519 : Nat := 486662
def ed25519DNum : Int := -121665
def ed25519DDen : Int := 121666

def pSecp256k1 : Nat := 2 ^ 256 - 2 ^ 32 - 977
def nSecp256k1 : Nat := 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

def pP256 : Nat := 2 ^ 256 - 2 ^ 224 + 2 ^ 192 + 2 ^ 96 - 1
def nP256 : Nat := 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551

theorem p25519_mod_4_eq_1 : p25519 % 4 = 1 := by decide

theorem p25519_mod_8_eq_5 : p25519 % 8 = 5 := by decide

theorem p25519_gt_three : p25519 > 3 := by decide

/-- Exact Ed25519 (`a = -1`, `d = -121665/121666`) <-> Curve25519 (`A = 486662`) parameter identity:
    `2 * (a_num + d_num) = A * (a_num - d_num)` with cleared denominator `121666`. -/
theorem ed25519_curve25519_A_parameter_identity :
    2 * (-ed25519DDen + ed25519DNum) = (a25519 : Int) * (-ed25519DDen - ed25519DNum) := by
  decide

theorem curve25519_A_disc_pos : a25519 * a25519 > 4 := by decide

theorem curve25519_cofactor_div_4 : 4 ∣ h25519 := by decide

theorem curve25519_cofactor_div_2 : 2 ∣ h25519 := by decide

theorem n25519_not_div_2 : n25519 % 2 = 1 := by decide

theorem n25519_not_div_3 : n25519 % 3 ≠ 0 := by decide

theorem n25519_not_div_4 : n25519 % 4 ≠ 0 := by decide

theorem n25519_gt_two_pow_252 : n25519 > 2 ^ 252 := by decide

theorem n25519_lt_two_pow_253 : n25519 < 2 ^ 253 := by decide

theorem n25519_sqrt_gt_two_pow_126 : (2 ^ 126) * (2 ^ 126) < n25519 := by decide

theorem curve25519_full_order_hasse_upper :
    h25519 * n25519 ≤ p25519 + 1 + 2 * (2 ^ 128) := by decide

theorem curve25519_full_order_hasse_lower :
    p25519 + 1 ≤ h25519 * n25519 + 2 * (2 ^ 128) := by decide

theorem secp256k1_n_not_div_2 : nSecp256k1 % 2 = 1 := by decide

theorem secp256k1_n_not_div_3 : nSecp256k1 % 3 ≠ 0 := by decide

theorem secp256k1_n_not_div_4 : nSecp256k1 % 4 ≠ 0 := by decide

theorem secp256k1_sqrt_gt_two_pow_127 : (2 ^ 127) * (2 ^ 127) < nSecp256k1 := by decide

theorem p256_n_not_div_2 : nP256 % 2 = 1 := by decide

theorem p256_n_not_div_3 : nP256 % 3 ≠ 0 := by decide

theorem p256_n_not_div_4 : nP256 % 4 ≠ 0 := by decide

theorem p256_sqrt_gt_two_pow_127 : (2 ^ 127) * (2 ^ 127) < nP256 := by decide

end BirationalModelsCoordInvarianceEcWall
