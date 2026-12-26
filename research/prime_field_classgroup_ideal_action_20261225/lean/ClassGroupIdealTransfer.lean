/-
  ClassGroupIdealTransfer.lean

  Zero-dependency core Lean 4 (v4.34.1) formalization for Wave 52A
  (PRIME-CLASSGROUP-IDEAL-ACTION-20261225):
  1. Binary quadratic form SL_2(Z) discriminant invariance & Gauss reduction bound
  2. Frobenius fixed-point scalar collapse for Z[pi] and non-maximal orders
  3. Isogeny-walk equivariance, bijective 3-point relation invariance & closed
     Cl(O)-relation loop k-independence
  4. Blind smooth-ideal MITM cardinality and Omega(sqrt(N)) birthday lower bounds
-/

namespace ClassGroupIdealTransfer

-- ============================================================================
-- Section 1: Binary Quadratic Forms & SL_2(Z) Discriminant Invariance
-- ============================================================================

structure BQF where
  a : Int
  b : Int
  c : Int
  deriving Repr, DecidableEq

def disc (f : BQF) : Int :=
  f.b * f.b - 4 * f.a * f.c

def invForm (f : BQF) : BQF :=
  { a := f.a, b := -f.b, c := f.c }

def actS (f : BQF) : BQF :=
  { a := f.c, b := -f.b, c := f.a }

def actT (k : Int) (f : BQF) : BQF :=
  { a := f.a
    b := f.b + 2 * f.a * k
    c := f.a * k * k + f.b * k + f.c }

def actMat (p q r s : Int) (f : BQF) : BQF :=
  { a := f.a * p * p + f.b * p * r + f.c * r * r
    b := 2 * f.a * p * q + f.b * (p * s + q * r) + 2 * f.c * r * s
    c := f.a * q * q + f.b * q * s + f.c * s * s }

theorem disc_def (f : BQF) : disc f = f.b * f.b - 4 * f.a * f.c := rfl

theorem disc_invForm (f : BQF) : disc (invForm f) = disc f := by
  simp only [disc, invForm, Int.neg_mul_neg]

theorem disc_S_invariance (f : BQF) : disc (actS f) = disc f := by
  simp only [disc, actS, Int.neg_mul_neg]
  have h : 4 * f.c * f.a = 4 * f.a * f.c := by ac_rfl
  rw [h]

theorem S_involutive (f : BQF) : actS (actS f) = f := by
  cases f
  simp [actS]

theorem disc_T_invariance (k : Int) (f : BQF) : disc (actT k f) = disc f := by
  simp only [disc, actT]
  grind

theorem T_zero (f : BQF) : actT 0 f = f := by
  cases f
  simp [actT]

theorem T_comp (j k : Int) (f : BQF) : actT j (actT k f) = actT (j + k) f := by
  cases f with
  | mk a b c =>
    simp only [actT, BQF.mk.injEq, true_and]
    constructor <;> grind

theorem T_inv_left (k : Int) (f : BQF) : actT (-k) (actT k f) = f := by
  rw [T_comp, Int.add_left_neg, T_zero]

theorem disc_actMat_scale (p q r s : Int) (f : BQF) :
    disc (actMat p q r s f) = (p * s - q * r) * (p * s - q * r) * disc f := by
  simp only [disc, actMat]
  grind

theorem disc_unimodular_invariance (p q r s : Int) (f : BQF) (hdet : p * s - q * r = 1) :
    disc (actMat p q r s f) = disc f := by
  rw [disc_actMat_scale, hdet]
  simp

theorem disc_neg_det_invariance (p q r s : Int) (f : BQF) (hdet : p * s - q * r = -1) :
    disc (actMat p q r s f) = disc f := by
  rw [disc_actMat_scale, hdet]
  simp

theorem gauss_reduction_norm_bound (f : BQF)
    (ha : 0 ≤ f.a) (hac : f.a ≤ f.c) (hb1 : -f.a ≤ f.b) (hb2 : f.b ≤ f.a) :
    3 * f.a * f.a ≤ -(disc f) := by
  simp only [disc]
  have hbb : f.b * f.b ≤ f.a * f.a := by
    have h1 : 0 ≤ (f.a - f.b) * (f.a + f.b) :=
      Int.mul_nonneg (by omega) (by omega)
    have h2 : (f.a - f.b) * (f.a + f.b) = f.a * f.a - f.b * f.b := by grind
    omega
  have hac_mul : 4 * f.a * f.a ≤ 4 * f.a * f.c := by
    have h1 : 0 ≤ (4 * f.a) * (f.c - f.a) :=
      Int.mul_nonneg (by omega) (by omega)
    rw [Int.mul_sub] at h1
    omega
  have h34 : 3 * f.a * f.a + f.a * f.a = 4 * f.a * f.a := by grind
  omega

theorem disc_principal_even (k : Int) : disc { a := 1, b := 0, c := k } = -4 * k := by
  simp only [disc]
  grind

theorem disc_principal_odd (k : Int) : disc { a := 1, b := 1, c := k } = 1 - 4 * k := by
  simp only [disc]
  grind

-- ============================================================================
-- Section 2: Abstract Additive Groups & Frobenius Fixed-Point Scalar Collapse
-- ============================================================================

class AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ x y z : G, add (add x y) z = add x (add y z)
  add_comm : ∀ x y : G, add x y = add y x
  zero_add : ∀ x : G, add zero x = x
  add_left_neg : ∀ x : G, add (neg x) x = zero

open AbGroup

theorem add_zero {G : Type} [AbGroup G] (x : G) : add x zero = x := by
  rw [add_comm, zero_add]

theorem add_right_neg {G : Type} [AbGroup G] (x : G) : add x (neg x) = zero := by
  rw [add_comm, add_left_neg]

theorem neg_zero {G : Type} [AbGroup G] : neg (zero : G) = zero := by
  have h := add_left_neg (zero : G)
  rw [add_zero] at h
  exact h

theorem neg_neg {G : Type} [AbGroup G] (x : G) : neg (neg x) = x := by
  calc neg (neg x)
      = add (neg (neg x)) zero := (add_zero _).symm
    _ = add (neg (neg x)) (add (neg x) x) := by rw [add_left_neg]
    _ = add (add (neg (neg x)) (neg x)) x := (add_assoc _ _ _).symm
    _ = add zero x := by rw [add_left_neg]
    _ = x := zero_add x

theorem neg_add {G : Type} [AbGroup G] (x y : G) :
    neg (add x y) = add (neg x) (neg y) := by
  have h1 : add (add x y) (add (neg x) (neg y)) = zero := by
    calc add (add x y) (add (neg x) (neg y))
        = add x (add y (add (neg x) (neg y))) := add_assoc _ _ _
      _ = add x (add (add y (neg x)) (neg y)) := by rw [add_assoc]
      _ = add x (add (add (neg x) y) (neg y)) := by rw [add_comm y (neg x)]
      _ = add x (add (neg x) (add y (neg y))) := by rw [add_assoc]
      _ = add x (add (neg x) zero) := by rw [add_right_neg]
      _ = add x (neg x) := by rw [add_zero]
      _ = zero := add_right_neg x
  calc neg (add x y)
      = add (neg (add x y)) zero := (add_zero _).symm
    _ = add (neg (add x y)) (add (add x y) (add (neg x) (neg y))) := by rw [h1]
    _ = add (add (neg (add x y)) (add x y)) (add (neg x) (neg y)) := (add_assoc _ _ _).symm
    _ = add zero (add (neg x) (neg y)) := by rw [add_left_neg]
    _ = add (neg x) (neg y) := zero_add _

def smulNat {G : Type} [AbGroup G] : Nat → G → G
  | 0, _ => zero
  | n + 1, x => add (smulNat n x) x

def smulInt {G : Type} [AbGroup G] : Int → G → G
  | Int.ofNat n, x => smulNat n x
  | Int.negSucc n, x => neg (smulNat (n + 1) x)

theorem smulNat_zero {G : Type} [AbGroup G] (x : G) : smulNat 0 x = zero := rfl

theorem smulNat_one {G : Type} [AbGroup G] (x : G) : smulNat 1 x = x := by
  simp [smulNat, zero_add]

theorem smulNat_zero_elem {G : Type} [AbGroup G] (n : Nat) : smulNat n (zero : G) = zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [smulNat, ih, add_zero]

theorem smulNat_add {G : Type} [AbGroup G] (m n : Nat) (x : G) :
    smulNat (m + n) x = add (smulNat m x) (smulNat n x) := by
  induction n with
  | zero => simp [smulNat, add_zero]
  | succ k ih =>
    rw [Nat.add_succ, smulNat, ih, smulNat, add_assoc]

theorem smulNat_mul {G : Type} [AbGroup G] (m n : Nat) (x : G) :
    smulNat (m * n) x = smulNat m (smulNat n x) := by
  induction m with
  | zero => simp [smulNat]
  | succ k ih =>
    rw [Nat.succ_mul, smulNat_add, ih, smulNat]

theorem smulNat_neg {G : Type} [AbGroup G] (n : Nat) (x : G) :
    smulNat n (neg x) = neg (smulNat n x) := by
  induction n with
  | zero => simp [smulNat, neg_zero]
  | succ k ih =>
    simp [smulNat, ih, neg_add]

theorem smulInt_zero {G : Type} [AbGroup G] (x : G) : smulInt 0 x = zero := rfl

theorem smulInt_one {G : Type} [AbGroup G] (x : G) : smulInt 1 x = x := smulNat_one x

theorem smulInt_zero_elem {G : Type} [AbGroup G] (k : Int) : smulInt k (zero : G) = zero := by
  cases k with
  | ofNat n => exact smulNat_zero_elem n
  | negSucc n => simp [smulInt, smulNat_zero_elem, neg_zero]

theorem smulInt_neg {G : Type} [AbGroup G] (k : Int) (x : G) :
    smulInt (-k) x = neg (smulInt k x) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero => simp [smulInt, smulNat, neg_zero]
    | succ m =>
      change smulInt (Int.negSucc m) x = neg (smulNat (m + 1) x)
      rfl
  | negSucc m =>
    change smulNat (m + 1) x = neg (neg (smulNat (m + 1) x))
    exact (neg_neg _).symm

theorem smulNat_sub_aux {G : Type} [AbGroup G] (a b : Nat) (x : G) :
    add (smulNat a x) (neg (smulNat b x)) = smulInt ((a : Int) - (b : Int)) x := by
  induction b generalizing a with
  | zero =>
    simp only [smulNat, neg_zero, add_zero, Int.ofNat_zero, Int.sub_zero]
    rfl
  | succ k ih =>
    cases a with
    | zero =>
      have h : ((0 : Nat) : Int) - ((k + 1 : Nat) : Int) = Int.negSucc k := rfl
      rw [h]
      simp only [smulNat, zero_add, smulInt]
    | succ m =>
      have hstep : ((m + 1 : Nat) : Int) - ((k + 1 : Nat) : Int) = (m : Int) - (k : Int) := by
        omega
      rw [hstep, ← ih m]
      simp only [smulNat, neg_add]
      calc add (add (smulNat m x) x) (add (neg (smulNat k x)) (neg x))
          = add (smulNat m x) (add x (add (neg (smulNat k x)) (neg x))) := add_assoc _ _ _
        _ = add (smulNat m x) (add (add x (neg (smulNat k x))) (neg x)) := by rw [add_assoc]
        _ = add (smulNat m x) (add (add (neg (smulNat k x)) x) (neg x)) := by
              rw [add_comm x (neg (smulNat k x))]
        _ = add (smulNat m x) (add (neg (smulNat k x)) (add x (neg x))) := by rw [add_assoc]
        _ = add (smulNat m x) (add (neg (smulNat k x)) zero) := by rw [add_right_neg]
        _ = add (smulNat m x) (neg (smulNat k x)) := by rw [add_zero]

theorem smulInt_add {G : Type} [AbGroup G] (a b : Int) (x : G) :
    smulInt (a + b) x = add (smulInt a x) (smulInt b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      exact smulNat_add m n x
    | negSucc n =>
      have h : Int.ofNat m + Int.negSucc n = ((m : Nat) : Int) - ((n + 1 : Nat) : Int) := by
        change (m : Int) + (-(n + 1 : Int)) = (m : Int) - ((n + 1 : Nat) : Int)
        omega
      rw [h]
      exact (smulNat_sub_aux m (n + 1) x).symm
  | negSucc m =>
    cases b with
    | ofNat n =>
      have h : Int.negSucc m + Int.ofNat n = ((n : Nat) : Int) - ((m + 1 : Nat) : Int) := by
        change (-(m + 1 : Int)) + (n : Int) = (n : Int) - ((m + 1 : Nat) : Int)
        omega
      rw [h, add_comm]
      exact (smulNat_sub_aux n (m + 1) x).symm
    | negSucc n =>
      have h : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by
        change (-(m + 1 : Int)) + (-(n + 1 : Int)) = -(m + n + 1 + 1 : Int)
        omega
      rw [h]
      simp only [smulInt]
      have hmn : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
      rw [hmn, smulNat_add, neg_add]

theorem smulInt_mul {G : Type} [AbGroup G] (a b : Int) (x : G) :
    smulInt (a * b) x = smulInt a (smulInt b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      exact smulNat_mul m n x
    | negSucc n =>
      have h : Int.ofNat m * Int.negSucc n = -(Int.ofNat (m * (n + 1))) := by
        change (m : Int) * (-(n + 1 : Nat) : Int) = -((m * (n + 1) : Nat) : Int)
        rw [Int.mul_neg]; rfl
      rw [h, smulInt_neg]
      simp only [smulInt, smulNat_neg, smulNat_mul]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have h : Int.negSucc m * Int.ofNat n = -(Int.ofNat ((m + 1) * n)) := by
        change (-(m + 1 : Nat) : Int) * (n : Int) = -(((m + 1) * n : Nat) : Int)
        rw [Int.neg_mul]; rfl
      rw [h, smulInt_neg]
      simp only [smulInt, smulNat_mul]
    | negSucc n =>
      have h : Int.negSucc m * Int.negSucc n = Int.ofNat ((m + 1) * (n + 1)) := by
        change (-(m + 1 : Nat) : Int) * (-(n + 1 : Nat) : Int) = (((m + 1) * (n + 1) : Nat) : Int)
        rw [Int.neg_mul_neg]; rfl
      rw [h]
      simp only [smulInt, smulNat_neg, neg_neg, smulNat_mul]

def iterFn {G : Type} (f : G → G) : Nat → G → G
  | 0, x => x
  | n + 1, x => f (iterFn f n x)

def evalPolyAction {G : Type} [AbGroup G] (pi : G → G) : List Int → G → G
  | [], _ => zero
  | c :: rest, x => add (smulInt c x) (evalPolyAction pi rest (pi x))

def evalIntPoly : List Int → Int → Int
  | [], _ => 0
  | c :: rest, t => c + t * evalIntPoly rest t

theorem frobenius_iter_fixed {G : Type} (pi : G → G) (P : G) (hfix : pi P = P) :
    ∀ n : Nat, iterFn pi n P = P := by
  intro n
  induction n with
  | zero => rfl
  | succ k ih => simp [iterFn, ih, hfix]

theorem frobenius_linear_collapse {G : Type} [AbGroup G]
    (pi : G → G) (P : G) (hfix : pi P = P) (a b : Int) :
    add (smulInt a P) (smulInt b (pi P)) = smulInt (a + b) P := by
  rw [hfix, ← smulInt_add]

theorem frobenius_poly_collapse {G : Type} [AbGroup G]
    (pi : G → G) (P : G) (hfix : pi P = P) (cs : List Int) :
    evalPolyAction pi cs P = smulInt (evalIntPoly cs 1) P := by
  induction cs with
  | nil => rfl
  | cons c rest ih =>
    simp only [evalPolyAction, evalIntPoly, Int.one_mul, hfix, ih, ← smulInt_add]

theorem frobenius_charpoly_collapse {G : Type} [AbGroup G]
    (pi : G → G) (P : G) (hfix : pi P = P) (t p : Int) :
    add (add (pi (pi P)) (neg (smulInt t (pi P)))) (smulInt p P) =
    smulInt (1 - t + p) P := by
  rw [hfix, hfix]
  have h1 : P = smulInt 1 P := (smulInt_one P).symm
  have hneg : neg (smulInt t P) = smulInt (-t) P := (smulInt_neg t P).symm
  calc add (add P (neg (smulInt t P))) (smulInt p P)
      = add (add (smulInt 1 P) (smulInt (-t) P)) (smulInt p P) := by rw [← h1, hneg]
    _ = add (smulInt (1 + -t) P) (smulInt p P) := by rw [← smulInt_add]
    _ = smulInt (1 + -t + p) P := (smulInt_add _ _ _).symm
    _ = smulInt (1 - t + p) P := by
          have : (1 : Int) + -t + p = 1 - t + p := by omega
          rw [this]

theorem frobenius_nonmax_order_collapse {G : Type} [AbGroup G]
    (pi omega : G → G) (P : G) (d dInv r N q : Int)
    (hfix : pi P = P)
    (hord : smulInt N (omega P) = zero)
    (hinv : dInv * d = 1 + q * N)
    (hdef : smulInt d (omega P) = add (pi P) (neg (smulInt r P))) :
    omega P = smulInt (dInv * (1 - r)) P := by
  have hrhs : add (pi P) (neg (smulInt r P)) = smulInt (1 - r) P := by
    rw [hfix]
    calc add P (neg (smulInt r P))
        = add (smulInt 1 P) (smulInt (-r) P) := by rw [smulInt_one, smulInt_neg]
      _ = smulInt (1 + -r) P := (smulInt_add _ _ _).symm
      _ = smulInt (1 - r) P := by
            have : (1 : Int) + -r = 1 - r := by omega
            rw [this]
  have hlhs : smulInt dInv (smulInt d (omega P)) = omega P := by
    rw [← smulInt_mul, hinv, smulInt_add, smulInt_one, smulInt_mul, hord,
        smulInt_zero_elem, add_zero]
  calc omega P
      = smulInt dInv (smulInt d (omega P)) := hlhs.symm
    _ = smulInt dInv (smulInt (1 - r) P) := by rw [hdef, hrhs]
    _ = smulInt (dInv * (1 - r)) P := (smulInt_mul _ _ _).symm

-- ============================================================================
-- Section 3: Isogeny-Walk Equivariance & Class-Group Loop k-Independence
-- ============================================================================

structure GrpHom (G H : Type) [AbGroup G] [AbGroup H] where
  toFun : G → H
  map_zero : toFun zero = zero
  map_add : ∀ x y : G, toFun (add x y) = add (toFun x) (toFun y)

def GrpHom.comp {G H K : Type} [AbGroup G] [AbGroup H] [AbGroup K]
    (psi : GrpHom H K) (phi : GrpHom G H) : GrpHom G K where
  toFun := fun x => psi.toFun (phi.toFun x)
  map_zero := by rw [phi.map_zero, psi.map_zero]
  map_add := fun x y => by rw [phi.map_add, psi.map_add]

def GrpHom.idHom (G : Type) [AbGroup G] : GrpHom G G where
  toFun := fun x => x
  map_zero := rfl
  map_add := fun _ _ => rfl

def evalChain {G : Type} [AbGroup G] : List (GrpHom G G) → G → G
  | [], x => x
  | phi :: rest, x => evalChain rest (phi.toFun x)

theorem hom_map_neg {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (x : G) :
    phi.toFun (neg x) = neg (phi.toFun x) := by
  have h1 : add (phi.toFun (neg x)) (phi.toFun x) = zero := by
    rw [← phi.map_add, add_left_neg, phi.map_zero]
  calc phi.toFun (neg x)
      = add (phi.toFun (neg x)) zero := (add_zero _).symm
    _ = add (phi.toFun (neg x)) (add (phi.toFun x) (neg (phi.toFun x))) := by rw [add_right_neg]
    _ = add (add (phi.toFun (neg x)) (phi.toFun x)) (neg (phi.toFun x)) := (add_assoc _ _ _).symm
    _ = add zero (neg (phi.toFun x)) := by rw [h1]
    _ = neg (phi.toFun x) := zero_add _

theorem hom_smulNat_equivariance {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (k : Nat) (P : G) :
    phi.toFun (smulNat k P) = smulNat k (phi.toFun P) := by
  induction k with
  | zero => exact phi.map_zero
  | succ m ih =>
    simp only [smulNat, phi.map_add, ih]

theorem hom_smulInt_equivariance {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (k : Int) (P : G) :
    phi.toFun (smulInt k P) = smulInt k (phi.toFun P) := by
  cases k with
  | ofNat n => exact hom_smulNat_equivariance phi n P
  | negSucc n =>
    simp only [smulInt, hom_map_neg, hom_smulNat_equivariance]

theorem hom_comp_equivariance {G H K : Type} [AbGroup G] [AbGroup H] [AbGroup K]
    (psi : GrpHom H K) (phi : GrpHom G H) (k : Int) (P : G) :
    (psi.comp phi).toFun (smulInt k P) = smulInt k ((psi.comp phi).toFun P) :=
  hom_smulInt_equivariance (psi.comp phi) k P

theorem isogeny_chain_equivariance {G : Type} [AbGroup G]
    (chain : List (GrpHom G G)) (k : Int) (P : G) :
    evalChain chain (smulInt k P) = smulInt k (evalChain chain P) := by
  induction chain generalizing P with
  | nil => rfl
  | cons phi rest ih =>
    simp only [evalChain, hom_smulInt_equivariance]
    exact ih (phi.toFun P)

theorem dual_isogeny_norm_equivariance {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (dual : GrpHom H G) (d : Nat) (P : G)
    (hdual : dual.toFun (phi.toFun P) = smulNat d P) (k : Int) :
    dual.toFun (phi.toFun (smulInt k P)) = smulInt k (smulNat d P) := by
  rw [hom_smulInt_equivariance phi, hom_smulInt_equivariance dual, hdual]

theorem hom_preserves_3pt_homog {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (P1 P2 P3 : G) (h : add P1 P2 = P3) :
    add (phi.toFun P1) (phi.toFun P2) = phi.toFun P3 := by
  rw [← phi.map_add, h]

theorem inj_hom_iff_3pt_homog {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (hinj : ∀ x y, phi.toFun x = phi.toFun y → x = y)
    (P1 P2 P3 : G) :
    add P1 P2 = P3 ↔ add (phi.toFun P1) (phi.toFun P2) = phi.toFun P3 := by
  constructor
  · exact hom_preserves_3pt_homog phi P1 P2 P3
  · intro h
    apply hinj
    rw [phi.map_add]
    exact h

theorem inj_hom_iff_3pt_shifted {G H : Type} [AbGroup G] [AbGroup H]
    (phi : GrpHom G H) (hinj : ∀ x y, phi.toFun x = phi.toFun y → x = y)
    (P1 P2 P3 Q : G) :
    add (add P1 P2) P3 = Q ↔
    add (add (phi.toFun P1) (phi.toFun P2)) (phi.toFun P3) = phi.toFun Q := by
  constructor
  · intro h
    rw [← phi.map_add, ← phi.map_add, h]
  · intro h
    apply hinj
    rw [phi.map_add, phi.map_add]
    exact h

theorem loop_eigenvalue_k_independence {G : Type} [AbGroup G]
    (phi : GrpHom G G) (P : G) (c : Int) (heig : phi.toFun P = smulInt c P) (k : Int) :
    phi.toFun (smulInt k P) = smulInt c (smulInt k P) := by
  rw [hom_smulInt_equivariance, heig, ← smulInt_mul, Int.mul_comm k c, smulInt_mul]

theorem loop_eigenvalue_constant_across_targets {G : Type} [AbGroup G]
    (phi : GrpHom G G) (P Q1 Q2 : G) (c k1 k2 : Int)
    (heig : phi.toFun P = smulInt c P)
    (hQ1 : Q1 = smulInt k1 P) (hQ2 : Q2 = smulInt k2 P) :
    phi.toFun Q1 = smulInt c Q1 ∧ phi.toFun Q2 = smulInt c Q2 := by
  rw [hQ1, hQ2]
  exact ⟨loop_eigenvalue_k_independence phi P c heig k1,
         loop_eigenvalue_k_independence phi P c heig k2⟩

theorem cyclic_endos_commute {G : Type} [AbGroup G]
    (phi psi : GrpHom G G) (P : G) (c1 c2 : Int)
    (h1 : phi.toFun P = smulInt c1 P) (h2 : psi.toFun P = smulInt c2 P) :
    phi.toFun (psi.toFun P) = psi.toFun (phi.toFun P) := by
  rw [h1, h2, hom_smulInt_equivariance, hom_smulInt_equivariance, h1, h2,
      ← smulInt_mul, ← smulInt_mul, Int.mul_comm]

-- ============================================================================
-- Section 4: Blind Smooth-Ideal MITM Cardinality & Birthday Lower Bound
-- ============================================================================

def listProd {α β : Type} (s1 : List α) (s2 : List β) : List (α × β) :=
  s1.flatMap (fun a => s2.map (fun b => (a, b)))

theorem listProd_length {α β : Type} (s1 : List α) (s2 : List β) :
    (listProd s1 s2).length = s1.length * s2.length := by
  induction s1 with
  | nil => simp [listProd]
  | cons a rest ih =>
    simp only [listProd, List.flatMap_cons, List.length_append, List.length_map, List.length_cons]
    have h1 : (rest.flatMap (fun x => s2.map (fun b => (x, b)))).length = rest.length * s2.length :=
      ih
    rw [h1, Nat.succ_mul, Nat.add_comm]

theorem mem_listProd {α β : Type} {a : α} {b : β} {s1 : List α} {s2 : List β}
    (ha : a ∈ s1) (hb : b ∈ s2) : (a, b) ∈ listProd s1 s2 := by
  simp only [listProd, List.mem_flatMap, List.mem_map]
  exact ⟨a, ha, b, hb, rfl⟩

theorem list_erase_length_lt {α : Type} [BEq α] [LawfulBEq α] (x : α) (L : List α)
    (hmem : x ∈ L) : (L.erase x).length + 1 = L.length := by
  induction L with
  | nil => cases hmem
  | cons hd tl ih =>
    simp only [List.erase_cons]
    by_cases h : hd == x
    · simp [h]
    · simp only [h, Bool.false_eq_true, ↓reduceIte, List.length_cons]
      have hne : x ≠ hd := by
        intro heq
        subst heq
        simp at h
      have htl : x ∈ tl := by
        cases hmem with
        | head => exact absurd rfl hne
        | tail _ h' => exact h'
      have := ih htl
      omega

theorem mem_erase_of_ne {α : Type} [BEq α] [LawfulBEq α] {x y : α} {L : List α}
    (hne : y ≠ x) (hy : y ∈ L) : y ∈ L.erase x := by
  induction L with
  | nil => cases hy
  | cons hd tl ih =>
    simp only [List.erase_cons]
    by_cases h : hd == x
    · simp only [h, ↓reduceIte]
      have hdx : hd = x := eq_of_beq h
      cases hy with
      | head => exact absurd hdx hne
      | tail _ hy' => exact hy'
    · simp only [h, Bool.false_eq_true, ↓reduceIte]
      cases hy with
      | head => exact List.Mem.head _
      | tail _ hy' => exact List.Mem.tail _ (ih hy')

theorem surj_list_length_ge (N : Nat) :
    ∀ L : List Nat, (∀ x : Nat, x < N → x ∈ L) → N ≤ L.length := by
  induction N with
  | zero =>
    intro _ _
    exact Nat.zero_le _
  | succ m ih =>
    intro L hcov
    have hm_mem : m ∈ L := hcov m (Nat.lt_succ_self m)
    have hcov_er : ∀ x : Nat, x < m → x ∈ L.erase m := by
      intro x hx
      have hne : x ≠ m := Nat.ne_of_lt hx
      exact mem_erase_of_ne hne (hcov x (Nat.lt_succ_of_lt hx))
    have hle := ih (L.erase m) hcov_er
    have hlen := list_erase_length_lt m L hm_mem
    omega

theorem mitm_product_cardinality_bound {α β : Type}
    (f : α → β → Nat) (s1 : List α) (s2 : List β) (N : Nat)
    (hcov : ∀ k : Nat, k < N → ∃ a ∈ s1, ∃ b ∈ s2, f a b = k) :
    N ≤ s1.length * s2.length := by
  let imgs : List Nat := (listProd s1 s2).map (fun p => f p.1 p.2)
  have himg_cov : ∀ k : Nat, k < N → k ∈ imgs := by
    intro k hk
    rcases hcov k hk with ⟨a, ha, b, hb, hfab⟩
    simp only [imgs, List.mem_map]
    exact ⟨(a, b), mem_listProd ha hb, hfab⟩
  have hle := surj_list_length_ge N imgs himg_cov
  have hlen : imgs.length = s1.length * s2.length := by
    simp [imgs, listProd_length]
  omega

theorem nat_am_gm_square (a b : Nat) :
    4 * (a * b) ≤ (a + b) * (a + b) := by
  have h : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by grind
  rw [h]
  by_cases hle : a ≤ b
  · have hdiff : a * a + b * b = 2 * (a * b) + (b - a) * (b - a) := by
      have h1 : b = a + (b - a) := (Nat.add_sub_cancel' hle).symm
      generalize hba : b - a = d at h1 ⊢
      subst h1
      grind
    omega
  · have hge : b ≤ a := Nat.le_of_not_ge hle
    have hdiff : a * a + b * b = 2 * (a * b) + (a - b) * (a - b) := by
      have h1 : a = b + (a - b) := (Nat.add_sub_cancel' hge).symm
      generalize hab : a - b = d at h1 ⊢
      subst h1
      grind
    omega

theorem mitm_birthday_square_bound (N a b : Nat) (hcov : N ≤ a * b) :
    4 * N ≤ (a + b) * (a + b) := by
  have h1 := nat_am_gm_square a b
  omega

theorem mitm_birthday_linear_bound (N s a b : Nat)
    (hs : s * s ≤ N) (hcov : N ≤ a * b) :
    2 * s ≤ a + b := by
  have hsq : (2 * s) * (2 * s) ≤ (a + b) * (a + b) := by
    have h1 := mitm_birthday_square_bound N a b hcov
    have h2 : (2 * s) * (2 * s) = 4 * (s * s) := by grind
    omega
  cases Nat.lt_or_ge (a + b) (2 * s) with
  | inr hge => exact hge
  | inl hgt =>
    have hlt : (a + b) * (a + b) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

theorem mitm_covering_birthday_floor {α β : Type}
    (f : α → β → Nat) (s1 : List α) (s2 : List β) (N : Nat)
    (hcov : ∀ k : Nat, k < N → ∃ a ∈ s1, ∃ b ∈ s2, f a b = k) :
    4 * N ≤ (s1.length + s2.length) * (s1.length + s2.length) :=
  mitm_birthday_square_bound N s1.length s2.length
    (mitm_product_cardinality_bound f s1 s2 N hcov)

theorem single_sided_covering_bound {α : Type}
    (f : α → Nat) (s : List α) (N : Nat)
    (hcov : ∀ k : Nat, k < N → ∃ a ∈ s, f a = k) :
    N ≤ s.length := by
  have himg : ∀ k : Nat, k < N → k ∈ s.map f := by
    intro k hk
    rcases hcov k hk with ⟨a, ha, hfa⟩
    exact List.mem_map.mpr ⟨a, ha, hfa⟩
  have hle := surj_list_length_ge N (s.map f) himg
  simp only [List.length_map] at hle
  exact hle

def sumFirst : Nat → Nat
  | 0 => 0
  | n + 1 => sumFirst n + (n + 1)

theorem single_sided_sum_hit_times (N : Nat) :
    2 * sumFirst N = N * (N + 1) := by
  induction N with
  | zero => rfl
  | succ m ih =>
    simp only [sumFirst]
    grind

theorem half_cover_mitm_bound (N M a b : Nat)
    (hM : N ≤ 2 * M) (hcov : M ≤ a * b) :
    2 * N ≤ (a + b) * (a + b) := by
  have h1 := nat_am_gm_square a b
  omega

-- Axiom hygiene verification (zero sorry, standard axioms only)
#print axioms disc_unimodular_invariance
#print axioms gauss_reduction_norm_bound
#print axioms frobenius_poly_collapse
#print axioms frobenius_nonmax_order_collapse
#print axioms loop_eigenvalue_k_independence
#print axioms mitm_covering_birthday_floor

end ClassGroupIdealTransfer
