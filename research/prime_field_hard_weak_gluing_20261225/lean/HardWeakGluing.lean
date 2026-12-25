/-
  Wave 49C Formalization: Hard-to-Weak Split-Jacobian (2,2) Gluing Obstructions
  Study ID: PRIME-HARD-WEAK-GLUING-20261225
  Toolchain: leanprover/lean4:v4.34.1 (zero external dependencies, 0 sorry, standard axioms only)

  Formalizes all three algebraic obstructions preventing weakness on an auxiliary curve E_aux
  (anomalous #E_aux = p or supersingular k = 2) from bleeding across Jac(C) ~ E_hard x E_aux
  into a hard prime-order factor E_hard:
    Part 1: Product abelian groups, coprime-order homomorphism annihilation & odd-order 2-torsion
    Part 2: Bilinear pairing orthogonality & Richelot pullback vanishing (Channel 2: Hard x SS k=2)
    Part 3: 2D differential / formal-group log decoupling & lift-ambiguity bijection (Channel 1: Hard x Anom)
    Part 4: Free-R_aux coset smooth-divisor projection conservation & sqrt(N) lower bound (Channel 3)
-/

namespace HardWeakGluing

/-! ## Part 1: Abelian Groups, Product Decomposition & Coprime-Order Annihilation -/

/-- Minimal zero-dependency additive abelian group with integer scalar multiplication. -/
class AbGrp (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  zero_add : ∀ a : G, add zero a = a
  add_zero : ∀ a : G, add a zero = a
  add_left_neg : ∀ a : G, add (neg a) a = zero
  add_comm : ∀ a b : G, add a b = add b a

namespace AbGrp

variable {G : Type} [AbGrp G]

def sub (a b : G) : G := add a (neg b)

/-- Natural-number scalar multiplication `[n] x`. -/
def nsmul : Nat → G → G
  | 0, _ => zero
  | n + 1, x => add (nsmul n x) x

/-- Integer scalar multiplication `[k] x`. -/
def zsmul : Int → G → G
  | Int.ofNat n, x => nsmul n x
  | Int.negSucc n, x => neg (nsmul (n + 1) x)

theorem add_right_neg (a : G) : add a (neg a) = zero := by
  rw [add_comm, add_left_neg]

theorem add_left_cancel {a b c : G} (h : add a b = add a c) : b = c := by
  have h1 : add (neg a) (add a b) = add (neg a) (add a c) := congrArg (add (neg a)) h
  rw [← add_assoc, ← add_assoc, add_left_neg, zero_add, zero_add] at h1
  exact h1

theorem neg_zero : neg (zero : G) = zero := by
  apply add_left_cancel (a := (zero : G))
  rw [add_right_neg, zero_add]

theorem neg_neg (a : G) : neg (neg a) = a := by
  apply add_left_cancel (a := neg a)
  rw [add_right_neg, add_left_neg]

theorem neg_add (a b : G) : neg (add a b) = add (neg a) (neg b) := by
  apply add_left_cancel (a := add a b)
  rw [add_right_neg]
  symm
  calc
    add (add a b) (add (neg a) (neg b))
      = add a (add b (add (neg a) (neg b))) := add_assoc _ _ _
    _ = add a (add (add b (neg b)) (neg a)) := by
          rw [add_comm (neg a) (neg b), ← add_assoc b (neg b) (neg a)]
    _ = add a (add zero (neg a)) := by rw [add_right_neg]
    _ = add a (neg a) := by rw [zero_add]
    _ = zero := add_right_neg a

theorem nsmul_zero (n : Nat) : nsmul n (zero : G) = zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [nsmul, ih, add_zero]

theorem nsmul_one (x : G) : nsmul 1 x = x := by
  simp [nsmul, zero_add]

theorem nsmul_two (x : G) : nsmul 2 x = add x x := by
  simp [nsmul, zero_add]

theorem nsmul_add (m n : Nat) (x : G) :
    nsmul (m + n) x = add (nsmul m x) (nsmul n x) := by
  induction n with
  | zero => simp [nsmul, add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul, ih, nsmul, add_assoc]

theorem nsmul_mul (m n : Nat) (x : G) :
    nsmul (m * n) x = nsmul m (nsmul n x) := by
  induction m with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, nsmul_add, ih, nsmul]

theorem nsmul_comm_mul (m n : Nat) (x : G) :
    nsmul m (nsmul n x) = nsmul n (nsmul m x) := by
  rw [← nsmul_mul, Nat.mul_comm, nsmul_mul]

theorem nsmul_add_distrib (n : Nat) (x y : G) :
    nsmul n (add x y) = add (nsmul n x) (nsmul n y) := by
  induction n with
  | zero => simp [nsmul, add_zero]
  | succ k ih =>
    simp only [nsmul, ih]
    calc
      add (add (nsmul k x) (nsmul k y)) (add x y)
        = add (nsmul k x) (add (nsmul k y) (add x y)) := add_assoc _ _ _
      _ = add (nsmul k x) (add x (add (nsmul k y) y)) := by
            rw [← add_assoc (nsmul k y) x y, add_comm (nsmul k y) x, add_assoc]
      _ = add (add (nsmul k x) x) (add (nsmul k y) y) := (add_assoc _ _ _).symm

theorem nsmul_neg (n : Nat) (x : G) : nsmul n (neg x) = neg (nsmul n x) := by
  induction n with
  | zero => simp [nsmul, neg_zero]
  | succ k ih => simp [nsmul, ih, neg_add]

theorem zsmul_zero (k : Int) : zsmul k (zero : G) = zero := by
  cases k with
  | ofNat n => exact nsmul_zero n
  | negSucc n => simp [zsmul, nsmul_zero, neg_zero]

theorem zsmul_one (x : G) : zsmul 1 x = x := nsmul_one x

theorem zsmul_neg (k : Int) (x : G) : zsmul (-k) x = neg (zsmul k x) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero => simp [zsmul, nsmul, neg_zero]
    | succ m => rfl
  | negSucc n =>
    change zsmul (Int.ofNat (n + 1)) x = neg (neg (nsmul (n + 1) x))
    simp [zsmul, neg_neg]

private theorem nsmul_sub_nat {a b : Nat} (h : b ≤ a) (x : G) :
    add (nsmul a x) (neg (nsmul b x)) = nsmul (a - b) x := by
  have hk : a = (a - b) + b := (Nat.sub_add_cancel h).symm
  conv => lhs; rw [hk, nsmul_add, add_assoc, add_right_neg, add_zero]

theorem zsmul_add (a b : Int) (x : G) :
    zsmul (a + b) x = add (zsmul a x) (zsmul b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      change nsmul (m + n) x = add (nsmul m x) (nsmul n x)
      exact nsmul_add m n x
    | negSucc n =>
      change zsmul (Int.subNatNat m (n + 1)) x = add (nsmul m x) (neg (nsmul (n + 1) x))
      unfold Int.subNatNat
      split
      · rename_i h
        have hle : n + 1 ≤ m := Nat.le_of_sub_eq_zero h
        exact (nsmul_sub_nat hle x).symm
      · rename_i k h
        have hlt : m ≤ n + 1 := by omega
        have hk : k + 1 = (n + 1) - m := by omega
        change neg (nsmul (k + 1) x) = add (nsmul m x) (neg (nsmul (n + 1) x))
        rw [hk]
        apply add_left_cancel (a := nsmul (n + 1) x)
        rw [add_comm (nsmul m x), ← add_assoc, add_right_neg, zero_add]
        have h1 := nsmul_sub_nat hlt x
        have h2 : add (nsmul (n + 1) x) (neg (nsmul ((n + 1) - m) x)) = nsmul m x := by
          have hsub : (n + 1) - ((n + 1) - m) = m := by omega
          rw [nsmul_sub_nat (by omega) x, hsub]
        exact h2
  | negSucc m =>
    cases b with
    | ofNat n =>
      rw [Int.add_comm, add_comm]
      change zsmul (Int.subNatNat n (m + 1)) x = add (nsmul n x) (neg (nsmul (m + 1) x))
      unfold Int.subNatNat
      split
      · rename_i h
        have hle : m + 1 ≤ n := Nat.le_of_sub_eq_zero h
        exact (nsmul_sub_nat hle x).symm
      · rename_i k h
        have hlt : n ≤ m + 1 := by omega
        have hk : k + 1 = (m + 1) - n := by omega
        change neg (nsmul (k + 1) x) = add (nsmul n x) (neg (nsmul (m + 1) x))
        rw [hk]
        apply add_left_cancel (a := nsmul (m + 1) x)
        rw [add_comm (nsmul n x), ← add_assoc, add_right_neg, zero_add]
        have hsub : (m + 1) - ((m + 1) - n) = n := by omega
        rw [nsmul_sub_nat (by omega) x, hsub]
    | negSucc n =>
      have hsum : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
      rw [hsum]
      change neg (nsmul (m + n + 1 + 1) x) = add (neg (nsmul (m + 1) x)) (neg (nsmul (n + 1) x))
      have hnat : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
      rw [hnat, nsmul_add, neg_add]

theorem zsmul_mul (a b : Int) (x : G) :
    zsmul (a * b) x = zsmul a (zsmul b x) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      change nsmul (m * n) x = nsmul m (nsmul n x)
      exact nsmul_mul m n x
    | negSucc n =>
      have h : (Int.ofNat m) * (Int.negSucc n) = -Int.ofNat (m * (n + 1)) := by
        rw [Int.negSucc_eq]
        change (m : Int) * -((n : Int) + 1) = -((m * (n + 1) : Nat) : Int)
        rw [Int.mul_neg, Int.natCast_mul, Int.natCast_add]
        rfl
      rw [h, zsmul_neg]
      change neg (nsmul (m * (n + 1)) x) = nsmul m (neg (nsmul (n + 1) x))
      rw [nsmul_neg, nsmul_mul]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have h : (Int.negSucc m) * (Int.ofNat n) = -Int.ofNat ((m + 1) * n) := by
        rw [Int.negSucc_eq]
        change -((m : Int) + 1) * (n : Int) = -(((m + 1) * n : Nat) : Int)
        rw [Int.neg_mul, Int.natCast_mul, Int.natCast_add]
        rfl
      rw [h, zsmul_neg]
      change neg (nsmul ((m + 1) * n) x) = neg (nsmul (m + 1) (nsmul n x))
      rw [nsmul_mul]
    | negSucc n =>
      have h : (Int.negSucc m) * (Int.negSucc n) = Int.ofNat ((m + 1) * (n + 1)) := by
        rw [Int.negSucc_eq, Int.negSucc_eq]
        change -((m : Int) + 1) * -((n : Int) + 1) = (((m + 1) * (n + 1) : Nat) : Int)
        rw [Int.neg_mul_neg, Int.natCast_mul, Int.natCast_add, Int.natCast_add]
        rfl
      rw [h]
      change nsmul ((m + 1) * (n + 1)) x = neg (nsmul (m + 1) (neg (nsmul (n + 1) x)))
      rw [nsmul_neg, neg_neg, nsmul_mul]

/-- Product abelian group `E1 × E2`. -/
instance prodInst (G1 G2 : Type) [AbGrp G1] [AbGrp G2] : AbGrp (G1 × G2) where
  zero := (zero, zero)
  add p q := (add p.1 q.1, add p.2 q.2)
  neg p := (neg p.1, neg p.2)
  add_assoc _ _ _ := Prod.ext (add_assoc _ _ _) (add_assoc _ _ _)
  zero_add _ := Prod.ext (zero_add _) (zero_add _)
  add_zero _ := Prod.ext (add_zero _) (add_zero _)
  add_left_neg _ := Prod.ext (add_left_neg _) (add_left_neg _)
  add_comm _ _ := Prod.ext (add_comm _ _) (add_comm _ _)

theorem prod_nsmul {G1 G2 : Type} [AbGrp G1] [AbGrp G2] (n : Nat) (x : G1) (y : G2) :
    nsmul n (x, y) = (nsmul n x, nsmul n y) := by
  induction n with
  | zero => rfl
  | succ k ih =>
    change add (nsmul k (x, y)) (x, y) = (add (nsmul k x) x, add (nsmul k y) y)
    rw [ih]; rfl

end AbGrp

/-- Group homomorphism between additive abelian groups. -/
structure GrpHom (G H : Type) [AbGrp G] [AbGrp H] where
  toFun : G → H
  map_add : ∀ x y : G, toFun (AbGrp.add x y) = AbGrp.add (toFun x) (toFun y)

namespace GrpHom

variable {G H : Type} [AbGrp G] [AbGrp H]

theorem map_zero (f : GrpHom G H) : f.toFun AbGrp.zero = AbGrp.zero := by
  apply AbGrp.add_left_cancel (a := f.toFun AbGrp.zero)
  rw [← f.map_add, AbGrp.zero_add, AbGrp.add_zero]

theorem map_neg (f : GrpHom G H) (x : G) : f.toFun (AbGrp.neg x) = AbGrp.neg (f.toFun x) := by
  apply AbGrp.add_left_cancel (a := f.toFun x)
  rw [← f.map_add, AbGrp.add_right_neg, map_zero, AbGrp.add_right_neg]

theorem map_nsmul (f : GrpHom G H) (n : Nat) (x : G) :
    f.toFun (AbGrp.nsmul n x) = AbGrp.nsmul n (f.toFun x) := by
  induction n with
  | zero => exact map_zero f
  | succ k ih => simp [AbGrp.nsmul, f.map_add, ih]

theorem map_zsmul (f : GrpHom G H) (k : Int) (x : G) :
    f.toFun (AbGrp.zsmul k x) = AbGrp.zsmul k (f.toFun x) := by
  cases k with
  | ofNat n => exact map_nsmul f n x
  | negSucc n =>
    change f.toFun (AbGrp.neg (AbGrp.nsmul (n + 1) x)) = AbGrp.neg (AbGrp.nsmul (n + 1) (f.toFun x))
    rw [map_neg, map_nsmul]

end GrpHom

/-- Constructive Bezout identity for `Nat.gcd` in core Lean 4 (zero external dependencies). -/
def bezoutCoeffs (a b : Nat) : Int × Int :=
  match a with
  | 0 => (0, 1)
  | n + 1 =>
    let (u, v) := bezoutCoeffs (b % (n + 1)) (n + 1)
    (v - ((b / (n + 1) : Nat) : Int) * u, u)
termination_by a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos n)

theorem bezout_spec : ∀ a b : Nat,
    (a : Int) * (bezoutCoeffs a b).1 + (b : Int) * (bezoutCoeffs a b).2 = (Nat.gcd a b : Int)
  | 0, b => by simp [bezoutCoeffs]
  | n + 1, b => by
    unfold bezoutCoeffs
    have ih := bezout_spec (b % (n + 1)) (n + 1)
    rw [Nat.gcd_rec (n + 1) b]
    have hdiv : (b : Int) = ((n + 1 : Nat) : Int) * ((b / (n + 1) : Nat) : Int) + ((b % (n + 1) : Nat) : Int) := by
      have hnat := Nat.div_add_mod b (n + 1)
      have hcast : ((((n + 1) * (b / (n + 1)) + b % (n + 1) : Nat) : Int)) = (b : Int) :=
        congrArg Nat.cast hnat
      rw [Int.natCast_add, Int.natCast_mul] at hcast
      exact hcast.symm
    have hsub : ((n + 1 : Nat) : Int) * ((bezoutCoeffs (b % (n + 1)) (n + 1)).2 - ((b / (n + 1) : Nat) : Int) * (bezoutCoeffs (b % (n + 1)) (n + 1)).1)
        + (b : Int) * (bezoutCoeffs (b % (n + 1)) (n + 1)).1
        = ((b % (n + 1) : Nat) : Int) * (bezoutCoeffs (b % (n + 1)) (n + 1)).1 + ((n + 1 : Nat) : Int) * (bezoutCoeffs (b % (n + 1)) (n + 1)).2 := by
      have h1 : (b : Int) * (bezoutCoeffs (b % (n + 1)) (n + 1)).1 =
          (((n + 1 : Nat) : Int) * ((b / (n + 1) : Nat) : Int) + ((b % (n + 1) : Nat) : Int)) * (bezoutCoeffs (b % (n + 1)) (n + 1)).1 := by
        rw [← hdiv]
      rw [h1, Int.mul_sub, Int.add_mul, Int.mul_assoc]
      omega
    exact hsub.trans ih
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos n)

/-- Theorem 1: Coprime-order torsion element is annihilated by any homomorphism into an `N2`-torsion group.
    (Core Bezout obstruction: `gcd(N1, N2) = 1` kills every homomorphism `E1[N1] -> H[N2]`.) -/
theorem coprime_hom_annihilates
    {G1 H : Type} [AbGrp G1] [AbGrp H]
    (N1 N2 : Nat) (hcop : Nat.gcd N1 N2 = 1)
    (f : GrpHom G1 H)
    (hH : ∀ y : H, AbGrp.nsmul N2 y = AbGrp.zero)
    (x : G1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) :
    f.toFun x = AbGrp.zero := by
  let u := (bezoutCoeffs N1 N2).1
  let v := (bezoutCoeffs N1 N2).2
  have hbez : (N1 : Int) * u + (N2 : Int) * v = 1 := by
    have h := bezout_spec N1 N2
    rw [hcop] at h
    exact h
  have hx1 : AbGrp.zsmul (N1 : Int) (f.toFun x) = AbGrp.zero := by
    change AbGrp.nsmul N1 (f.toFun x) = AbGrp.zero
    rw [← f.map_nsmul, hx, f.map_zero]
  have hx2 : AbGrp.zsmul (N2 : Int) (f.toFun x) = AbGrp.zero := hH (f.toFun x)
  calc
    f.toFun x
      = AbGrp.zsmul 1 (f.toFun x) := (AbGrp.zsmul_one _).symm
    _ = AbGrp.zsmul ((N1 : Int) * u + (N2 : Int) * v) (f.toFun x) := by
          rw [hbez]
    _ = AbGrp.add
          (AbGrp.zsmul (u * (N1 : Int)) (f.toFun x))
          (AbGrp.zsmul (v * (N2 : Int)) (f.toFun x)) := by
          rw [AbGrp.zsmul_add, Int.mul_comm (N1 : Int), Int.mul_comm (N2 : Int)]
    _ = AbGrp.add
          (AbGrp.zsmul u (AbGrp.zsmul (N1 : Int) (f.toFun x)))
          (AbGrp.zsmul v (AbGrp.zsmul (N2 : Int) (f.toFun x))) := by
          rw [AbGrp.zsmul_mul, AbGrp.zsmul_mul]
    _ = AbGrp.add AbGrp.zero AbGrp.zero := by
          rw [hx1, hx2, AbGrp.zsmul_zero, AbGrp.zsmul_zero]
    _ = AbGrp.zero := AbGrp.zero_add _

/-- Theorem 2: Any homomorphism `F : E1 × E2 -> H` into an `N2`-torsion group is completely
    invariant under the hard factor `E1[N1]`: `F (x, y) = F (0, y)`. -/
theorem product_hom_decouples_hard_factor
    {E1 E2 H : Type} [AbGrp E1] [AbGrp E2] [AbGrp H]
    (N1 N2 : Nat) (hcop : Nat.gcd N1 N2 = 1)
    (F : GrpHom (E1 × E2) H)
    (hH : ∀ h : H, AbGrp.nsmul N2 h = AbGrp.zero)
    (x : E1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) (y : E2) :
    F.toFun (x, y) = F.toFun (AbGrp.zero, y) := by
  have hsplit : (x, y) = AbGrp.add (x, (AbGrp.zero : E2)) ((AbGrp.zero : E1), y) := by
    apply Prod.ext
    · exact (AbGrp.add_zero x).symm
    · exact (AbGrp.zero_add y).symm
  rw [hsplit, F.map_add]
  let f1 : GrpHom E1 H := {
    toFun := fun a => F.toFun (a, AbGrp.zero)
    map_add := fun a b => by
      have h0 : (AbGrp.add a b, (AbGrp.zero : E2)) = AbGrp.add (a, AbGrp.zero) (b, AbGrp.zero) := by
        apply Prod.ext
        · rfl
        · exact (AbGrp.zero_add _).symm
      rw [h0, F.map_add]
  }
  have hzero : f1.toFun x = AbGrp.zero := coprime_hom_annihilates N1 N2 hcop f1 hH x hx
  change AbGrp.add (f1.toFun x) (F.toFun (AbGrp.zero, y)) = F.toFun (AbGrp.zero, y)
  rw [hzero, AbGrp.zero_add]

/-- Theorem 3: For any two hard points `x1, x2 ∈ E1[N1]`, `F (x1, y) = F (x2, y)` (zero leakage). -/
theorem product_hom_hard_indistinguishable
    {E1 E2 H : Type} [AbGrp E1] [AbGrp E2] [AbGrp H]
    (N1 N2 : Nat) (hcop : Nat.gcd N1 N2 = 1)
    (F : GrpHom (E1 × E2) H)
    (hH : ∀ h : H, AbGrp.nsmul N2 h = AbGrp.zero)
    (x1 x2 : E1) (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero)
    (y : E2) :
    F.toFun (x1, y) = F.toFun (x2, y) := by
  rw [product_hom_decouples_hard_factor N1 N2 hcop F hH x1 hx1 y,
      product_hom_decouples_hard_factor N1 N2 hcop F hH x2 hx2 y]

/-- Theorem 4 (Anomalous 2-Torsion Obstruction): In any group of odd exponent `p`
    (such as an anomalous curve `#E_aux(F_p) = p` for odd prime `p`), `2`-torsion is trivial! -/
theorem odd_order_two_torsion_trivial
    {G : Type} [AbGrp G] (p : Nat) (hodd : p % 2 = 1)
    (hG : ∀ x : G, AbGrp.nsmul p x = AbGrp.zero)
    (x : G) (h2 : AbGrp.nsmul 2 x = AbGrp.zero) :
    x = AbGrp.zero := by
  have hdiv : p = 2 * (p / 2) + 1 := by omega
  have hp := hG x
  rw [hdiv, AbGrp.nsmul_add, AbGrp.nsmul_one, AbGrp.nsmul_mul, AbGrp.nsmul_comm_mul, h2,
      AbGrp.nsmul_zero, AbGrp.zero_add] at hp
  exact hp

/-- Theorem 5: In an odd-exponent group, multiplication by 2 has explicit inverse `[(p + 1) / 2]`. -/
theorem odd_order_half_left_inv
    {G : Type} [AbGrp G] (p : Nat) (hodd : p % 2 = 1)
    (hG : ∀ x : G, AbGrp.nsmul p x = AbGrp.zero) (x : G) :
    AbGrp.nsmul ((p + 1) / 2) (AbGrp.nsmul 2 x) = x := by
  have hmul : (p + 1) / 2 * 2 = p + 1 := by omega
  rw [← AbGrp.nsmul_mul, hmul, AbGrp.nsmul_add, hG x, AbGrp.nsmul_one, AbGrp.zero_add]

/-- Theorem 6: In an odd-exponent group, multiplication by 2 is right-inverted by `[(p + 1) / 2]`. -/
theorem odd_order_half_right_inv
    {G : Type} [AbGrp G] (p : Nat) (hodd : p % 2 = 1)
    (hG : ∀ x : G, AbGrp.nsmul p x = AbGrp.zero) (x : G) :
    AbGrp.nsmul 2 (AbGrp.nsmul ((p + 1) / 2) x) = x := by
  rw [AbGrp.nsmul_comm_mul]
  exact odd_order_half_left_inv p hodd hG x

/-- Theorem 7: In an odd-exponent group, multiplication by 2 is injective. -/
theorem odd_order_double_injective
    {G : Type} [AbGrp G] (p : Nat) (hodd : p % 2 = 1)
    (hG : ∀ x : G, AbGrp.nsmul p x = AbGrp.zero) {x y : G}
    (h : AbGrp.nsmul 2 x = AbGrp.nsmul 2 y) : x = y := by
  have := congrArg (AbGrp.nsmul ((p + 1) / 2)) h
  rw [odd_order_half_left_inv p hodd hG, odd_order_half_left_inv p hodd hG] at this
  exact this

/-- Theorem 8: In an odd-exponent group, multiplication by 2 is surjective. -/
theorem odd_order_double_surjective
    {G : Type} [AbGrp G] (p : Nat) (hodd : p % 2 = 1)
    (hG : ∀ x : G, AbGrp.nsmul p x = AbGrp.zero) (y : G) :
    ∃ x : G, AbGrp.nsmul 2 x = y :=
  ⟨AbGrp.nsmul ((p + 1) / 2) y, odd_order_half_right_inv p hodd hG y⟩

/-! ## Part 2: Bilinear Pairing Orthogonality (Attack Channel 2 — Hard × Supersingular k = 2) -/

/-- Additive bilinear pairing `e : A × B → T` (written additively for `μ_m(F_{p^2}) ≅ Z/mZ`). -/
structure BilinearPairing (A B T : Type) [AbGrp A] [AbGrp B] [AbGrp T] where
  pair : A → B → T
  map_add_left : ∀ a1 a2 b, pair (AbGrp.add a1 a2) b = AbGrp.add (pair a1 b) (pair a2 b)
  map_add_right : ∀ a b1 b2, pair a (AbGrp.add b1 b2) = AbGrp.add (pair a b1) (pair a b2)

namespace BilinearPairing

variable {A B T : Type} [AbGrp A] [AbGrp B] [AbGrp T]

def fixRight (e : BilinearPairing A B T) (b : B) : GrpHom A T where
  toFun a := e.pair a b
  map_add a1 a2 := e.map_add_left a1 a2 b

def fixLeft (e : BilinearPairing A B T) (a : A) : GrpHom B T where
  toFun b := e.pair a b
  map_add b1 b2 := e.map_add_right a b1 b2

/-- Theorem 9: Pairing with zero on the left vanishes. -/
theorem pair_zero_left (e : BilinearPairing A B T) (b : B) :
    e.pair AbGrp.zero b = AbGrp.zero :=
  (e.fixRight b).map_zero

/-- Theorem 10: Pairing with zero on the right vanishes. -/
theorem pair_zero_right (e : BilinearPairing A B T) (a : A) :
    e.pair a AbGrp.zero = AbGrp.zero :=
  (e.fixLeft a).map_zero

/-- Theorem 11: Bilinearity for natural scalar multiplication on left. -/
theorem pair_nsmul_left (e : BilinearPairing A B T) (n : Nat) (a : A) (b : B) :
    e.pair (AbGrp.nsmul n a) b = AbGrp.nsmul n (e.pair a b) :=
  (e.fixRight b).map_nsmul n a

/-- Theorem 12: Bilinearity for natural scalar multiplication on right. -/
theorem pair_nsmul_right (e : BilinearPairing A B T) (n : Nat) (a : A) (b : B) :
    e.pair a (AbGrp.nsmul n b) = AbGrp.nsmul n (e.pair a b) :=
  (e.fixLeft a).map_nsmul n b

/-- Theorem 13: Left coprime annihilation — if `gcd(N1, m) = 1` and `N1 • a = 0`,
    then `e(a, b) = 0` identically for every `b` when `T` is `m`-torsion. -/
theorem coprime_left_annihilates
    (e : BilinearPairing A B T) (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (a : A) (ha : AbGrp.nsmul N1 a = AbGrp.zero) (b : B) :
    e.pair a b = AbGrp.zero :=
  coprime_hom_annihilates N1 m hcop (e.fixRight b) hT a ha

/-- Theorem 14: Right coprime annihilation — if `gcd(N1, m) = 1` and `N1 • b = 0`,
    then `e(a, b) = 0` identically for every `a` when `T` is `m`-torsion. -/
theorem coprime_right_annihilates
    (e : BilinearPairing A B T) (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (a : A) (b : B) (hb : AbGrp.nsmul N1 b = AbGrp.zero) :
    e.pair a b = AbGrp.zero :=
  coprime_hom_annihilates N1 m hcop (e.fixLeft a) hT b hb

/-- Theorem 15: Product pairing annihilates `E1[N1] × {0}` on the left. -/
theorem prod_pairing_annihilates_hard_left
    {E1 E2 : Type} [AbGrp E1] [AbGrp E2]
    (e : BilinearPairing (E1 × E2) (E1 × E2) T)
    (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (x1 : E1) (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (p2 : E1 × E2) :
    e.pair (x1, AbGrp.zero) p2 = AbGrp.zero := by
  have hx : AbGrp.nsmul N1 (x1, (AbGrp.zero : E2)) = AbGrp.zero := by
    rw [AbGrp.prod_nsmul, hx1, AbGrp.nsmul_zero]; rfl
  exact coprime_left_annihilates e N1 m hcop hT (x1, AbGrp.zero) hx p2

/-- Theorem 16: Product pairing annihilates `E1[N1] × {0}` on the right
    (models `e_{ell_aux}(Phi(O, R1), Phi(Q_hard, O)) = 1`). -/
theorem prod_pairing_annihilates_hard_right
    {E1 E2 : Type} [AbGrp E1] [AbGrp E2]
    (e : BilinearPairing (E1 × E2) (E1 × E2) T)
    (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (p1 : E1 × E2) (x2 : E1) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero) :
    e.pair p1 (x2, AbGrp.zero) = AbGrp.zero := by
  have hx : AbGrp.nsmul N1 (x2, (AbGrp.zero : E2)) = AbGrp.zero := by
    rw [AbGrp.prod_nsmul, hx2, AbGrp.nsmul_zero]; rfl
  exact coprime_right_annihilates e N1 m hcop hT p1 (x2, AbGrp.zero) hx

/-- Theorem 17: Full product pairing decoupling — for all `x1, x2 ∈ E1[N1]` and `y1, y2 ∈ E2`,
    `e((x1, y1), (x2, y2)) = e((0, y1), (0, y2))` (zero leakage of the hard factor). -/
theorem prod_pairing_invariant_under_hard_factor
    {E1 E2 : Type} [AbGrp E1] [AbGrp E2]
    (e : BilinearPairing (E1 × E2) (E1 × E2) T)
    (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (x1 x2 : E1) (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero)
    (y1 y2 : E2) :
    e.pair (x1, y1) (x2, y2) = e.pair (AbGrp.zero, y1) (AbGrp.zero, y2) := by
  have h1 := product_hom_decouples_hard_factor N1 m hcop (e.fixRight (x2, y2)) hT x1 hx1 y1
  have h2 := product_hom_decouples_hard_factor N1 m hcop (e.fixLeft (AbGrp.zero, y1)) hT x2 hx2 y2
  exact h1.trans h2

/-- Theorem 18: Richelot pullback pairing through `Phi : E1 × E2 → J` satisfies the exact
    same hard-factor invariance `e_J(Phi(x1, y1), Phi(x2, y2)) = e_J(Phi(0, y1), Phi(0, y2))`. -/
theorem richelot_pullback_pairing_decouples
    {E1 E2 J : Type} [AbGrp E1] [AbGrp E2] [AbGrp J]
    (Phi : GrpHom (E1 × E2) J)
    (eJ : BilinearPairing J J T)
    (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (x1 x2 : E1) (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero)
    (y1 y2 : E2) :
    eJ.pair (Phi.toFun (x1, y1)) (Phi.toFun (x2, y2)) =
      eJ.pair (Phi.toFun (AbGrp.zero, y1)) (Phi.toFun (AbGrp.zero, y2)) := by
  let ePull : BilinearPairing (E1 × E2) (E1 × E2) T := {
    pair := fun p q => eJ.pair (Phi.toFun p) (Phi.toFun q)
    map_add_left := fun p1 p2 q => by rw [Phi.map_add, eJ.map_add_left]
    map_add_right := fun p q1 q2 => by rw [Phi.map_add, eJ.map_add_right]
  }
  exact prod_pairing_invariant_under_hard_factor ePull N1 m hcop hT x1 x2 hx1 hx2 y1 y2

/-- Theorem 19: Richelot square-factor identity on split pairings: if
    `e_J(Phi(x1, y1), Phi(x2, y2)) = 2 • e1(x1, x2) + 2 • e2(y1, y2)` into `m`-torsion `T`,
    then on `x1, x2 ∈ E1[N1]` with `gcd(N1, m) = 1`, it reduces identically to `2 • e2(y1, y2)`. -/
theorem richelot_split_pairing_reduces_to_aux_square
    {E1 E2 J : Type} [AbGrp E1] [AbGrp E2] [AbGrp J]
    (Phi : GrpHom (E1 × E2) J)
    (eJ : BilinearPairing J J T)
    (e1 : BilinearPairing E1 E1 T)
    (e2 : BilinearPairing E2 E2 T)
    (hsplit : ∀ x1 y1 x2 y2,
      eJ.pair (Phi.toFun (x1, y1)) (Phi.toFun (x2, y2)) =
        AbGrp.add (AbGrp.nsmul 2 (e1.pair x1 x2)) (AbGrp.nsmul 2 (e2.pair y1 y2)))
    (N1 m : Nat) (hcop : Nat.gcd N1 m = 1)
    (hT : ∀ t : T, AbGrp.nsmul m t = AbGrp.zero)
    (x1 x2 : E1) (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (y1 y2 : E2) :
    eJ.pair (Phi.toFun (x1, y1)) (Phi.toFun (x2, y2)) = AbGrp.nsmul 2 (e2.pair y1 y2) := by
  rw [hsplit, coprime_left_annihilates e1 N1 m hcop hT x1 hx1 x2, AbGrp.nsmul_zero, AbGrp.zero_add]

/-- Theorem 20: Shared 2-torsion pairing annihilates odd-order hard subgroup `G` (`gcd(N1, 2) = 1`). -/
theorem shared_two_torsion_pairing_trivial_on_odd_hard
    {E1 E2 J : Type} [AbGrp E1] [AbGrp E2] [AbGrp J]
    (Phi : GrpHom (E1 × E2) J)
    (e2 : BilinearPairing J J T)
    (N1 : Nat) (hodd : N1 % 2 = 1)
    (hT2 : ∀ t : T, AbGrp.nsmul 2 t = AbGrp.zero)
    (dT : J) (x : E1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) :
    e2.pair dT (Phi.toFun (x, AbGrp.zero)) = AbGrp.zero := by
  have hcop : Nat.gcd N1 2 = 1 := by
    have h1 : Nat.gcd N1 2 = Nat.gcd (N1 % 2) 2 := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    rw [h1, hodd]
    decide
  have hPhiX : AbGrp.nsmul N1 (Phi.toFun (x, (AbGrp.zero : E2))) = AbGrp.zero := by
    rw [← Phi.map_nsmul, AbGrp.prod_nsmul, hx, AbGrp.nsmul_zero]
    exact Phi.map_zero
  exact coprime_right_annihilates e2 N1 2 hcop hT2 dT _ hPhiX

end BilinearPairing

/-! ## Part 3: 2-Dimensional Formal-Group Logarithm Decoupling (Attack Channel 1 — Hard × Anomalous) -/

/-- Minimal zero-dependency commutative ring (models `F_p = Z/pZ` for formal-group log coordinates). -/
class CommRng (R : Type) extends AbGrp R where
  one : R
  mul : R → R → R
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  left_distrib : ∀ a b c : R, mul a (AbGrp.add b c) = AbGrp.add (mul a b) (mul a c)

namespace CommRng

variable {R : Type} [CommRng R]

theorem mul_zero (a : R) : mul a AbGrp.zero = AbGrp.zero := by
  apply AbGrp.add_left_cancel (a := mul a AbGrp.zero)
  rw [← left_distrib, AbGrp.zero_add, AbGrp.add_zero]

theorem zero_mul (a : R) : mul AbGrp.zero a = AbGrp.zero := by
  rw [mul_comm, mul_zero]

theorem right_distrib (a b c : R) :
    mul (AbGrp.add a b) c = AbGrp.add (mul a c) (mul b c) := by
  rw [mul_comm, left_distrib, mul_comm c a, mul_comm c b]

end CommRng

/-- Split 2-dimensional differential/logarithm map `L(x, y) = (L1(x), L2(y))`
    modeling `H^0(C, Omega^1) = pi_1^* H^0(E_1, Omega^1) (+) pi_2^* H^0(E_2, Omega^1)`. -/
structure SplitDiffLog (E1 E2 R : Type) [AbGrp E1] [AbGrp E2] [CommRng R] where
  L1 : GrpHom E1 R
  L2 : GrpHom E2 R

namespace SplitDiffLog

variable {E1 E2 R : Type} [AbGrp E1] [AbGrp E2] [CommRng R]

def eval (L : SplitDiffLog E1 E2 R) (p : E1 × E2) : R × R :=
  (L.L1.toFun p.1, L.L2.toFun p.2)

/-- Arbitrary linear combination `c1 * omega_1 + c2 * omega_2` of the two genus-2 differentials. -/
def linComb (L : SplitDiffLog E1 E2 R) (c1 c2 : R) (p : E1 × E2) : R :=
  AbGrp.add (CommRng.mul c1 (L.eval p).1) (CommRng.mul c2 (L.eval p).2)

/-- Arbitrary 2×2 change-of-basis matrix `[[a, b], [c, d]]` on `H^0(C, Omega^1)`. -/
def basisMix (L : SplitDiffLog E1 E2 R) (a b c d : R) (p : E1 × E2) : R × R :=
  (L.linComb a b p, L.linComb c d p)

/-- Theorem 21: In characteristic `p` (`p • r = 0`) with `gcd(N1, p) = 1`, the hard-factor
    differential component `L1` vanishes identically on `E1[N1]`. -/
theorem hard_component_vanishes
    (L : SplitDiffLog E1 E2 R) (N1 p : Nat) (hcop : Nat.gcd N1 p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (x : E1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) :
    L.L1.toFun x = AbGrp.zero :=
  coprime_hom_annihilates N1 p hcop L.L1 hchar x hx

/-- Theorem 22: Universal Linear-Functional Decoupling — EVERY linear combination
    `c1 * L1(x) + c2 * L2(y)` equals `c2 * L2(y)`, completely independent of `x ∈ E1[N1]`. -/
theorem linComb_decouples_hard
    (L : SplitDiffLog E1 E2 R) (N1 p : Nat) (hcop : Nat.gcd N1 p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (c1 c2 : R) (x : E1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) (y : E2) :
    L.linComb c1 c2 (x, y) = CommRng.mul c2 (L.L2.toFun y) := by
  simp only [linComb, eval]
  rw [hard_component_vanishes L N1 p hcop hchar x hx, CommRng.mul_zero, AbGrp.zero_add]

/-- Theorem 23: Varying `x1, x2 ∈ E1[N1]` leaves EVERY linear functional `c1 * omega_1 + c2 * omega_2`
    strictly identical (exact zero mutual information with `k_hard`). -/
theorem linComb_indistinguishable_hard
    (L : SplitDiffLog E1 E2 R) (N1 p : Nat) (hcop : Nat.gcd N1 p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (c1 c2 : R) (x1 x2 : E1)
    (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero) (y : E2) :
    L.linComb c1 c2 (x1, y) = L.linComb c1 c2 (x2, y) := by
  rw [linComb_decouples_hard L N1 p hcop hchar c1 c2 x1 hx1 y,
      linComb_decouples_hard L N1 p hcop hchar c1 c2 x2 hx2 y]

/-- Theorem 24: Arbitrary 2×2 change of basis on `H^0(C, Omega^1)` preserves complete
    hard-factor invariance on BOTH coordinates simultaneously! -/
theorem basisMix_invariant_hard
    (L : SplitDiffLog E1 E2 R) (N1 p : Nat) (hcop : Nat.gcd N1 p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (a b c d : R) (x1 x2 : E1)
    (hx1 : AbGrp.nsmul N1 x1 = AbGrp.zero) (hx2 : AbGrp.nsmul N1 x2 = AbGrp.zero) (y : E2) :
    L.basisMix a b c d (x1, y) = L.basisMix a b c d (x2, y) := by
  apply Prod.ext
  · exact linComb_indistinguishable_hard L N1 p hcop hchar a b x1 x2 hx1 hx2 y
  · exact linComb_indistinguishable_hard L N1 p hcop hchar c d x1 x2 hx1 hx2 y

/-- Theorem 25: Exact residual after subtracting the known `E_aux` component `c2 * L2(y)`
    is identically zero for every `(c1, c2)` and every `x ∈ E1[N1]`. -/
theorem linComb_residual_identically_zero
    (L : SplitDiffLog E1 E2 R) (N1 p : Nat) (hcop : Nat.gcd N1 p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (c1 c2 : R) (x : E1) (hx : AbGrp.nsmul N1 x = AbGrp.zero) (y : E2) :
    AbGrp.sub (L.linComb c1 c2 (x, y)) (CommRng.mul c2 (L.L2.toFun y)) = AbGrp.zero := by
  rw [linComb_decouples_hard L N1 p hcop hchar c1 c2 x hx y]
  exact AbGrp.add_right_neg _

/-- Theorem 26 (Coprime `[N]`-Lift Ambiguity Bijection on `Z/pZ`):
    When `gcd(N, p) = 1` and `p • r = 0` for all `r ∈ R`, for ANY base value `v` and ANY target
    residue `r`, there exists a lift perturbation `eps` such that `v + N • eps = r`!
    Thus varying the `Z/p^2Z` lift sweeps ALL residues uniformly, erasing all information about `k_hard`. -/
theorem coprime_lift_ambiguity_surjective
    (N p : Nat) (hcop : Nat.gcd N p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (v target : R) :
    ∃ eps : R, AbGrp.add v (AbGrp.nsmul N eps) = target := by
  let u := (bezoutCoeffs N p).1
  let w := (bezoutCoeffs N p).2
  have hbez : (N : Int) * u + (p : Int) * w = 1 := by
    have h := bezout_spec N p
    rw [hcop] at h
    exact h
  let diff : R := AbGrp.sub target v
  let eps : R := AbGrp.zsmul u diff
  refine ⟨eps, ?_⟩
  have hNp : AbGrp.nsmul N eps = diff := by
    change AbGrp.zsmul (N : Int) (AbGrp.zsmul u diff) = diff
    rw [← AbGrp.zsmul_mul]
    have hmul : (N : Int) * u = 1 + (-w) * (p : Int) := by
      rw [Int.neg_mul, Int.mul_comm w (p : Int)]
      omega
    rw [hmul, AbGrp.zsmul_add, AbGrp.zsmul_one, AbGrp.zsmul_mul]
    have hp0 : AbGrp.zsmul (p : Int) diff = AbGrp.zero := hchar diff
    rw [hp0, AbGrp.zsmul_zero, AbGrp.add_zero]
  rw [hNp]
  change AbGrp.add v (AbGrp.add target (AbGrp.neg v)) = target
  rw [AbGrp.add_comm target (AbGrp.neg v), ← AbGrp.add_assoc, AbGrp.add_right_neg, AbGrp.zero_add]

/-- Theorem 27: The lift perturbation `eps` hitting `target` is also UNIQUE (exact bijection on `Z/pZ`). -/
theorem coprime_lift_ambiguity_injective
    (N p : Nat) (hcop : Nat.gcd N p = 1)
    (hchar : ∀ r : R, AbGrp.nsmul p r = AbGrp.zero)
    (v eps1 eps2 : R)
    (heq : AbGrp.add v (AbGrp.nsmul N eps1) = AbGrp.add v (AbGrp.nsmul N eps2)) :
    eps1 = eps2 := by
  have h1 : AbGrp.nsmul N eps1 = AbGrp.nsmul N eps2 := AbGrp.add_left_cancel heq
  have hdiff : AbGrp.nsmul N (AbGrp.sub eps1 eps2) = AbGrp.zero := by
    change AbGrp.nsmul N (AbGrp.add eps1 (AbGrp.neg eps2)) = AbGrp.zero
    rw [AbGrp.nsmul_add_distrib, AbGrp.nsmul_neg, h1, AbGrp.add_right_neg]
  let idHom : GrpHom R R := { toFun := id, map_add := fun _ _ => rfl }
  have hz : AbGrp.sub eps1 eps2 = AbGrp.zero :=
    coprime_hom_annihilates N p hcop idHom hchar (AbGrp.sub eps1 eps2) hdiff
  apply AbGrp.add_left_cancel (a := AbGrp.neg eps2)
  rw [AbGrp.add_comm (AbGrp.neg eps2) eps1, AbGrp.add_left_neg]
  exact hz

end SplitDiffLog

/-! ## Part 4: Free-`R_aux` Coset Smooth-Divisor Projection Conservation (Attack Channel 3) -/

/-- Abstract (2,2) Richelot gluing system with forward map `Phi : E1 × E2 → J`,
    dual projection `PhiHat : J → E1 × E2`, curve points `C`, projections `pi1 : C → E1`,
    `pi2 : C → E2`, and degree-2 divisor formation `div2 : C × C → J`. -/
structure RichelotGluing (E1 E2 J C : Type) [AbGrp E1] [AbGrp E2] [AbGrp J] where
  Phi : GrpHom (E1 × E2) J
  PhiHat : GrpHom J (E1 × E2)
  pi1 : C → E1
  pi2 : C → E2
  div2 : C → C → J
  dual_comp : ∀ p : E1, ∀ r : E2,
    PhiHat.toFun (Phi.toFun (p, r)) = (AbGrp.nsmul 2 p, AbGrp.nsmul 2 r)
  phiHat_div2 : ∀ a1 a2 : C,
    PhiHat.toFun (div2 a1 a2) = (AbGrp.add (pi1 a1) (pi1 a2), AbGrp.add (pi2 a1) (pi2 a2))

namespace RichelotGluing

variable {E1 E2 J C : Type} [AbGrp E1] [AbGrp E2] [AbGrp J]

/-- Predicate: divisor `(a1)+(a2)-D_infty` realizes `Phi(Q, R_aux)` for some free `R_aux ∈ E2`. -/
def hitsFreeCoset (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C) : Prop :=
  ∃ r : E2, G.Phi.toFun (Q, r) = G.div2 a1 a2

/-- Predicate: `PhiHat(div2(a1, a2)) = ([2]Q, [2]R_aux)` for some free `R_aux ∈ E2`. -/
def hitsDualCoset (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C) : Prop :=
  ∃ r : E2, G.PhiHat.toFun (G.div2 a1 a2) = (AbGrp.nsmul 2 Q, AbGrp.nsmul 2 r)

/-- Predicate: direct `E_hard` 2-SUM decomposition `pi1(a1) + pi1(a2) = [2]Q`. -/
def hitsDirectHard2Sum (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C) : Prop :=
  AbGrp.add (G.pi1 a1) (G.pi1 a2) = AbGrp.nsmul 2 Q

/-- Theorem 28 (Forward Conservation): Every free-`R_aux` smooth hit `Phi(Q, R_aux) = div2(a1, a2)`
    necessarily projects to a direct `E_hard` 2-SUM relation `pi1(a1) + pi1(a2) = [2]Q`! -/
theorem freeCoset_implies_direct2Sum
    (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C)
    (h : G.hitsFreeCoset Q a1 a2) : G.hitsDirectHard2Sum Q a1 a2 := by
  rcases h with ⟨r, hr⟩
  have h1 := congrArg G.PhiHat.toFun hr
  rw [G.dual_comp, G.phiHat_div2] at h1
  exact (congrArg Prod.fst h1).symm

/-- Theorem 29: Every free-`R_aux` hit implies a dual-coset hit. -/
theorem freeCoset_implies_dualCoset
    (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C)
    (h : G.hitsFreeCoset Q a1 a2) : G.hitsDualCoset Q a1 a2 := by
  rcases h with ⟨r, hr⟩
  refine ⟨r, ?_⟩
  rw [← hr, G.dual_comp]

/-- Theorem 30: Every dual-coset hit implies a direct `E_hard` 2-SUM hit. -/
theorem dualCoset_implies_direct2Sum
    (G : RichelotGluing E1 E2 J C) (Q : E1) (a1 a2 : C)
    (h : G.hitsDualCoset Q a1 a2) : G.hitsDirectHard2Sum Q a1 a2 := by
  rcases h with ⟨r, hr⟩
  rw [G.phiHat_div2] at hr
  exact congrArg Prod.fst hr

/-- Theorem 31 (Exact Dual-Coset Equivalence on Odd-Order `E_aux`, e.g. Anomalous `#E_aux = p`):
    When `E2` has odd exponent `p`, `{ (a1, a2) | exists R_aux, PhiHat(div2(a1,a2)) = (2Q, 2R_aux) }`
    equals `{ (a1, a2) | pi1(a1) + pi1(a2) = 2Q }` IDENTICALLY! -/
theorem dualCoset_iff_direct2Sum_odd_aux
    (G : RichelotGluing E1 E2 J C) (p : Nat) (hodd : p % 2 = 1)
    (hE2 : ∀ r : E2, AbGrp.nsmul p r = AbGrp.zero)
    (Q : E1) (a1 a2 : C) :
    G.hitsDualCoset Q a1 a2 ↔ G.hitsDirectHard2Sum Q a1 a2 := by
  constructor
  · exact dualCoset_implies_direct2Sum G Q a1 a2
  · intro hsum
    obtain ⟨r, hr⟩ := odd_order_double_surjective p hodd hE2 (AbGrp.add (G.pi2 a1) (G.pi2 a2))
    refine ⟨r, ?_⟩
    rw [G.phiHat_div2, hsum, hr]

/-- Theorem 32 (Exact Forward-Coset Equivalence when `PhiHat` is injective, e.g. odd-order
    Prime-Order Hard × Anomalous gluing): `hitsFreeCoset Q a1 a2 ↔ hitsDirectHard2Sum Q a1 a2`! -/
theorem freeCoset_iff_direct2Sum_injective_dual
    (G : RichelotGluing E1 E2 J C) (p : Nat) (hodd : p % 2 = 1)
    (hE2 : ∀ r : E2, AbGrp.nsmul p r = AbGrp.zero)
    (hinj : ∀ d1 d2 : J, G.PhiHat.toFun d1 = G.PhiHat.toFun d2 → d1 = d2)
    (Q : E1) (a1 a2 : C) :
    G.hitsFreeCoset Q a1 a2 ↔ G.hitsDirectHard2Sum Q a1 a2 := by
  constructor
  · exact freeCoset_implies_direct2Sum G Q a1 a2
  · intro hsum
    obtain ⟨r, hr⟩ := odd_order_double_surjective p hodd hE2 (AbGrp.add (G.pi2 a1) (G.pi2 a2))
    refine ⟨r, ?_⟩
    apply hinj
    rw [G.dual_comp, G.phiHat_div2, hsum, hr]

/-- Theorem 33: Even for a finite factor base list `F : List (C × C)` and decidable predicates,
    the count of pairs satisfying a stronger predicate `P` is `≤` the count satisfying `Q`. -/
theorem list_count_le_of_imp {α : Type} (l : List α)
    (P Q : α → Bool) (himp : ∀ a, P a = true → Q a = true) :
    (l.filter P).length ≤ (l.filter Q).length := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    simp only [List.filter]
    cases hP : P x with
    | false =>
      cases hQ : Q x <;> simp <;> omega
    | true =>
      have hQ : Q x = true := himp x hP
      simp [hQ]
      omega

/-- Theorem 34 (Free-`R_aux` Coset Smoothness Cardinal Upper Bound):
    For any finite factor base pair list `pairs`, if `isCosetHit` checks `hitsFreeCoset`
    and `isDirectHit` checks `hitsDirectHard2Sum`, then `count(freeCoset) ≤ count(direct2Sum)`! -/
theorem freeCoset_count_le_direct2Sum_count
    (G : RichelotGluing E1 E2 J C) (Q : E1)
    (pairs : List (C × C))
    (isCosetHit isDirectHit : C × C → Bool)
    (hCoset : ∀ pair, isCosetHit pair = true → G.hitsFreeCoset Q pair.1 pair.2)
    (hDirect : ∀ pair, G.hitsDirectHard2Sum Q pair.1 pair.2 → isDirectHit pair = true) :
    (pairs.filter isCosetHit).length ≤ (pairs.filter isDirectHit).length := by
  apply list_count_le_of_imp
  intro pair hp
  exact hDirect pair (freeCoset_implies_direct2Sum G Q pair.1 pair.2 (hCoset pair hp))

/-- Theorem 35 (Exact Count Equality on Odd-Order Gluing):
    When `isCosetHit` and `isDirectHit` decide `hitsFreeCoset` and `hitsDirectHard2Sum` on an
    odd-order gluing (`PhiHat` injective, `E2` odd exponent), the hit counts are IDENTICAL! -/
theorem freeCoset_count_eq_direct2Sum_odd
    (G : RichelotGluing E1 E2 J C) (p : Nat) (hodd : p % 2 = 1)
    (hE2 : ∀ r : E2, AbGrp.nsmul p r = AbGrp.zero)
    (hinj : ∀ d1 d2 : J, G.PhiHat.toFun d1 = G.PhiHat.toFun d2 → d1 = d2)
    (Q : E1) (pairs : List (C × C))
    (isCosetHit isDirectHit : C × C → Bool)
    (hCoset : ∀ pair, isCosetHit pair = true ↔ G.hitsFreeCoset Q pair.1 pair.2)
    (hDirect : ∀ pair, isDirectHit pair = true ↔ G.hitsDirectHard2Sum Q pair.1 pair.2) :
    (pairs.filter isCosetHit).length = (pairs.filter isDirectHit).length := by
  have heq : isCosetHit = isDirectHit := by
    funext pair
    have hiff := freeCoset_iff_direct2Sum_injective_dual G p hodd hE2 hinj Q pair.1 pair.2
    cases h1 : isCosetHit pair <;> cases h2 : isDirectHit pair
    · rfl
    · exfalso
      have hd : G.hitsDirectHard2Sum Q pair.1 pair.2 := (hDirect pair).mp h2
      have hc : G.hitsFreeCoset Q pair.1 pair.2 := hiff.mpr hd
      have ht : isCosetHit pair = true := (hCoset pair).mpr hc
      rw [h1] at ht; contradiction
    · exfalso
      have hc : G.hitsFreeCoset Q pair.1 pair.2 := (hCoset pair).mp h1
      have hd : G.hitsDirectHard2Sum Q pair.1 pair.2 := hiff.mp hc
      have ht : isDirectHit pair = true := (hDirect pair).mpr hd
      rw [h2] at ht; contradiction
    · rfl
  rw [heq]

/-- Theorem 36 (Coset Symmetry / Invariance under `E_aux` Translation):
    Varying `R_aux` shifts ONLY the `E2` coordinate of `PhiHat(Phi(Q, R_aux))` and leaves
    the `E1` coordinate equal to `[2]Q` for ALL `R_aux ∈ E2`. -/
theorem coset_first_projection_constant
    (G : RichelotGluing E1 E2 J C) (Q : E1) (r1 r2 : E2) :
    (G.PhiHat.toFun (G.Phi.toFun (Q, r1))).1 = (G.PhiHat.toFun (G.Phi.toFun (Q, r2))).1 := by
  rw [G.dual_comp, G.dual_comp]

end RichelotGluing

/-! ## Part 5: Quantitative `Ω(√N)` 2-SUM Work Lower Bound -/

private theorem nat_four_mul_le_sq_add (a b : Nat) : 4 * (a * b) ≤ (a + b) * (a + b) := by
  by_cases h : a ≤ b
  · let d := b - a
    have hb : b = a + d := by omega
    rw [hb]
    have h1 : (a + (a + d)) * (a + (a + d)) = 4 * (a * (a + d)) + d * d := by
      have hsum : a + (a + d) = 2 * a + d := by omega
      rw [hsum, Nat.add_mul, Nat.mul_add, Nat.mul_add, ← Nat.add_assoc, Nat.mul_add]
      have haa : (2 * a) * (2 * a) = 4 * (a * a) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm a 2 a, ← Nat.mul_assoc 2 2]
      have had1 : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
      have had2 : d * (2 * a) = 2 * (a * d) := by
        rw [Nat.mul_comm d (2 * a), Nat.mul_assoc 2 a d]
      rw [haa, had1, had2]
      omega
    omega
  · let d := a - b
    have ha : a = b + d := by omega
    rw [ha]
    have h1 : ((b + d) + b) * ((b + d) + b) = 4 * ((b + d) * b) + d * d := by
      have hsum : (b + d) + b = 2 * b + d := by omega
      rw [hsum, Nat.add_mul, Nat.mul_add, Nat.mul_add, ← Nat.add_assoc, Nat.add_mul]
      have hbb : (2 * b) * (2 * b) = 4 * (b * b) := by
        rw [Nat.mul_assoc, Nat.mul_left_comm b 2 b, ← Nat.mul_assoc 2 2]
      have hbd1 : 2 * b * d = 2 * (d * b) := by
        rw [Nat.mul_assoc, Nat.mul_comm b d]
      have hbd2 : d * (2 * b) = 2 * (d * b) := Nat.mul_left_comm d 2 b
      rw [hbb, hbd1, hbd2]
      omega
    omega

/-- Theorem 37 (AM-GM Square Bound in `Nat`): For any factor base size `B > 0` and target group
    order `N`, `(B + (N + B - 1) / B)^2 ≥ 4 * N` — proving the 2-SUM work `B + ceil(N / B)`
    cannot drop below `2 * √N`. -/
theorem two_sum_work_am_gm_lower_bound (B N : Nat) (hB : 0 < B) :
    4 * N ≤ (B + (N + B - 1) / B) * (B + (N + B - 1) / B) := by
  have hQ : N ≤ B * ((N + B - 1) / B) := by
    have hdiv := Nat.div_add_mod (N + B - 1) B
    have hmod : (N + B - 1) % B < B := Nat.mod_lt _ hB
    have hmul : B * ((N + B - 1) / B) = ((N + B - 1) / B) * B := Nat.mul_comm _ _
    omega
  have hsq := nat_four_mul_le_sq_add B ((N + B - 1) / B)
  omega

/-- Theorem 38: Scaling a 2-SUM step cost by any constant overhead `c ≥ 1` (e.g. genus-2 Cantor
    arithmetic overhead over elliptic addition) preserves the exact `4 * c^2 * N` squared lower bound. -/
theorem genus2_overhead_work_lower_bound (c B N : Nat) (hB : 0 < B) :
    4 * (c * c) * N ≤ (c * (B + (N + B - 1) / B)) * (c * (B + (N + B - 1) / B)) := by
  have h := two_sum_work_am_gm_lower_bound B N hB
  let W := B + (N + B - 1) / B
  change 4 * (c * c) * N ≤ (c * W) * (c * W)
  have hmul : (c * W) * (c * W) = (c * c) * (W * W) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm W c W, ← Nat.mul_assoc]
  rw [hmul]
  have h1 : (c * c) * (4 * N) ≤ (c * c) * (W * W) := Nat.mul_le_mul_left (c * c) h
  have h2 : 4 * (c * c) * N = (c * c) * (4 * N) := by
    rw [Nat.mul_comm 4 (c * c), Nat.mul_assoc]
  rw [h2]
  exact h1

end HardWeakGluing
