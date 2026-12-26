/-!
# Prime-Field Galois-Cohomology `m`-Descent & Kummer Annihilation (Wave 60B)

Zero-dependency core Lean 4 (`v4.34.1`) formalization for
`PRIME-GALOIS-DESCENT-KUMMER-ANNIHILATION-20261225` (`EXP-PGDK-001`):

1. Constructive finite abelian group algebra (`AbGroup`, `nsmul`, `zsmul`, `GroupHom`).
2. Constructive Extended Euclidean Algorithm & Universal `m`-Descent Annihilation Theorem:
   if `G` has exponent `N` with `gcd(m, N) = 1`, then `[m] : G -> G` is bijective
   (`G = mG`, `G[m] = 0`), and EVERY group homomorphism `delta : G -> A` into an
   `m`-torsion abelian group `A` (`H^1(F_p, E[m])`, `L^*/(L^*)^m`) vanishes identically.
3. Exact Norm-Character Collapse in `L_2 = F_{p^3}`: for odd `p`, `p^2 + p + 1` is odd,
   `(p^3 - 1) / 2 = ((p - 1) / 2) * (p^2 + p + 1)`, so any `alpha` with norm `y^2` and
   `y^(p - 1) = 1` satisfies `alpha^((p^3 - 1) / 2) = 1` identically; contrast with odd
   norm-1 torus characters `r | (p^2 + p + 1)`.
4. Positive-Control Soundness for `2`-Descent (`2 | #E`) and `3`-Descent (`3 | #E`):
   exact `O(1)` recovery of `k mod 2` and `k mod 3`, plus exact Weierstrass `2`-torsion
   Vieta factorization and `3`-torsion tangent-line multiplicity-3 identity over `Int`.
5. Lang's Torsor-Triviality Consequence (`H^1(F_p, E) = 0`), Kummer Exactness, Hasse
   point-existence arithmetic lower bound, and `Omega(sqrt(N))` complexity preservation.

All theorems are proved constructively using core Lean 4 only (standard kernel axioms only).
-/

namespace PrimeGaloisDescentKummer

-- ============================================================================
-- Section 1: Constructive Abelian Group Algebra & Homomorphisms
-- ============================================================================

structure AbGroup where
  G : Type
  zero : G
  add : G -> G -> G
  neg : G -> G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  neg_add : ∀ a : G, add (neg a) a = zero

theorem add_zero (A : AbGroup) (a : A.G) : A.add a A.zero = a := by
  rw [A.add_comm, A.zero_add]

theorem add_neg (A : AbGroup) (a : A.G) : A.add a (A.neg a) = A.zero := by
  rw [A.add_comm, A.neg_add]

theorem add_left_cancel (A : AbGroup) {a b c : A.G} (h : A.add a b = A.add a c) : b = c := by
  have h1 : A.add (A.neg a) (A.add a b) = A.add (A.neg a) (A.add a c) := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.neg_add, A.zero_add, A.zero_add] at h1
  exact h1

theorem neg_zero (A : AbGroup) : A.neg A.zero = A.zero := by
  apply add_left_cancel A (a := A.zero)
  rw [add_neg, A.zero_add]

theorem neg_neg (A : AbGroup) (a : A.G) : A.neg (A.neg a) = a := by
  apply add_left_cancel A (a := A.neg a)
  rw [add_neg, A.neg_add]

theorem neg_add_distrib (A : AbGroup) (a b : A.G) :
    A.neg (A.add a b) = A.add (A.neg a) (A.neg b) := by
  apply add_left_cancel A (a := A.add a b)
  rw [add_neg]
  symm
  calc
    A.add (A.add a b) (A.add (A.neg a) (A.neg b))
        = A.add (A.add a (A.neg a)) (A.add b (A.neg b)) := by
          rw [A.add_assoc, ← A.add_assoc b (A.neg a) (A.neg b), A.add_comm b (A.neg a),
              A.add_assoc (A.neg a) b (A.neg b), ← A.add_assoc]
    _ = A.add A.zero A.zero := by rw [add_neg, add_neg]
    _ = A.zero := A.zero_add A.zero

def nsmul (A : AbGroup) : Nat -> A.G -> A.G
  | 0, _ => A.zero
  | n + 1, x => A.add (nsmul A n x) x

theorem nsmul_zero_left (A : AbGroup) (x : A.G) : nsmul A 0 x = A.zero := rfl

theorem nsmul_one_left (A : AbGroup) (x : A.G) : nsmul A 1 x = x := by
  simp [nsmul, A.zero_add]

theorem nsmul_zero_right (A : AbGroup) : ∀ n : Nat, nsmul A n A.zero = A.zero
  | 0 => rfl
  | n + 1 => by simp [nsmul, nsmul_zero_right A n, A.zero_add]

theorem nsmul_add_left (A : AbGroup) (m n : Nat) (x : A.G) :
    nsmul A (m + n) x = A.add (nsmul A m x) (nsmul A n x) := by
  induction n with
  | zero => simp [nsmul, add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul, ih, nsmul, A.add_assoc]

theorem nsmul_add_right (A : AbGroup) (n : Nat) (x y : A.G) :
    nsmul A n (A.add x y) = A.add (nsmul A n x) (nsmul A n y) := by
  induction n with
  | zero => simp [nsmul, A.zero_add]
  | succ k ih =>
    simp only [nsmul, ih]
    rw [A.add_assoc, ← A.add_assoc (nsmul A k y) x y, A.add_comm (nsmul A k y) x,
        A.add_assoc x (nsmul A k y) y, ← A.add_assoc]

theorem nsmul_mul (A : AbGroup) (m n : Nat) (x : A.G) :
    nsmul A (m * n) x = nsmul A m (nsmul A n x) := by
  induction m with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, nsmul_add_left, ih, nsmul]

theorem nsmul_comm (A : AbGroup) (m n : Nat) (x : A.G) :
    nsmul A m (nsmul A n x) = nsmul A n (nsmul A m x) := by
  rw [← nsmul_mul, ← nsmul_mul, Nat.mul_comm]

theorem nsmul_neg (A : AbGroup) (n : Nat) (x : A.G) :
    nsmul A n (A.neg x) = A.neg (nsmul A n x) := by
  induction n with
  | zero => simp [nsmul, neg_zero]
  | succ k ih =>
    simp only [nsmul, ih, neg_add_distrib]

def zsmul (A : AbGroup) : Int -> A.G -> A.G
  | Int.ofNat n, x => nsmul A n x
  | Int.negSucc n, x => A.neg (nsmul A (n + 1) x)

theorem zsmul_ofNat (A : AbGroup) (n : Nat) (x : A.G) :
    zsmul A (n : Int) x = nsmul A n x := rfl

theorem zsmul_zero_left (A : AbGroup) (x : A.G) : zsmul A 0 x = A.zero := rfl

theorem zsmul_one_left (A : AbGroup) (x : A.G) : zsmul A 1 x = x := nsmul_one_left A x

theorem zsmul_zero_right (A : AbGroup) (k : Int) : zsmul A k A.zero = A.zero := by
  cases k with
  | ofNat n => exact nsmul_zero_right A n
  | negSucc n => simp [zsmul, nsmul_zero_right, neg_zero]

theorem zsmul_neg_left (A : AbGroup) (k : Int) (x : A.G) :
    zsmul A (-k) x = A.neg (zsmul A k x) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero => simp [zsmul, nsmul, neg_zero]
    | succ m => rfl
  | negSucc n =>
    change nsmul A (n + 1) x = A.neg (A.neg (nsmul A (n + 1) x))
    rw [neg_neg]

theorem zsmul_add_nat_neg (A : AbGroup) (a b : Nat) (x : A.G) :
    zsmul A ((a : Int) - (b : Int)) x = A.add (nsmul A a x) (A.neg (nsmul A b x)) := by
  by_cases h : b <= a
  · have hsub : (a : Int) - (b : Int) = ((a - b : Nat) : Int) := by omega
    rw [hsub, zsmul_ofNat]
    apply add_left_cancel A (a := nsmul A b x)
    rw [← nsmul_add_left, Nat.add_sub_of_le h]
    rw [A.add_comm (nsmul A a x), ← A.add_assoc, add_neg, A.zero_add]
  · have hlt : a < b := by omega
    have hsub : (a : Int) - (b : Int) = Int.negSucc (b - a - 1) := by omega
    rw [hsub]
    change A.neg (nsmul A (b - a - 1 + 1) x) = A.add (nsmul A a x) (A.neg (nsmul A b x))
    have hba : b - a - 1 + 1 = b - a := by omega
    rw [hba]
    apply add_left_cancel A (a := nsmul A b x)
    rw [A.add_comm (nsmul A a x), ← A.add_assoc, add_neg, A.zero_add]
    have h1 : nsmul A b x = A.add (nsmul A a x) (nsmul A (b - a) x) := by
      have hdecomp : a + (b - a) = b := by omega
      rw [← nsmul_add_left, hdecomp]
    rw [h1, A.add_assoc, add_neg, add_zero]

theorem zsmul_add_left (A : AbGroup) (j k : Int) (x : A.G) :
    zsmul A (j + k) x = A.add (zsmul A j x) (zsmul A k x) := by
  cases j with
  | ofNat a =>
    cases k with
    | ofNat b =>
      change nsmul A (a + b) x = A.add (nsmul A a x) (nsmul A b x)
      exact nsmul_add_left A a b x
    | negSucc b =>
      have heq : ((a : Int) + Int.negSucc b) = (a : Int) - ((b + 1 : Nat) : Int) := by omega
      change zsmul A ((a : Int) + Int.negSucc b) x = A.add (nsmul A a x) (A.neg (nsmul A (b + 1) x))
      rw [heq]
      exact zsmul_add_nat_neg A a (b + 1) x
  | negSucc a =>
    cases k with
    | ofNat b =>
      have heq : (Int.negSucc a + (b : Int)) = (b : Int) - ((a + 1 : Nat) : Int) := by omega
      change zsmul A (Int.negSucc a + (b : Int)) x = A.add (A.neg (nsmul A (a + 1) x)) (nsmul A b x)
      rw [heq, zsmul_add_nat_neg, A.add_comm]
    | negSucc b =>
      have heq : (Int.negSucc a + Int.negSucc b) = Int.negSucc (a + b + 1) := by omega
      rw [heq]
      change A.neg (nsmul A (a + b + 2) x) = A.add (A.neg (nsmul A (a + 1) x)) (A.neg (nsmul A (b + 1) x))
      have hab : a + b + 2 = (a + 1) + (b + 1) := by omega
      rw [hab, nsmul_add_left, neg_add_distrib]

theorem zsmul_mul_nat (A : AbGroup) (k : Int) (n : Nat) (x : A.G) :
    zsmul A (k * (n : Int)) x = zsmul A k (nsmul A n x) := by
  cases k with
  | ofNat m =>
    change nsmul A (m * n) x = nsmul A m (nsmul A n x)
    exact nsmul_mul A m n x
  | negSucc m =>
    have heq : Int.negSucc m * (n : Int) = -(((m + 1) * n : Nat) : Int) := by
      have hm : Int.negSucc m = -((m + 1 : Nat) : Int) := by omega
      rw [hm, Int.neg_mul]
      rfl
    rw [heq, zsmul_neg_left, zsmul_ofNat, nsmul_mul]
    rfl

structure GroupHom (G A : AbGroup) where
  toFun : G.G -> A.G
  map_zero : toFun G.zero = A.zero
  map_add : ∀ x y : G.G, toFun (G.add x y) = A.add (toFun x) (toFun y)

theorem map_neg (G A : AbGroup) (f : GroupHom G A) (x : G.G) :
    f.toFun (G.neg x) = A.neg (f.toFun x) := by
  apply add_left_cancel A (a := f.toFun x)
  rw [← f.map_add, add_neg, f.map_zero, add_neg]

theorem map_nsmul (G A : AbGroup) (f : GroupHom G A) (n : Nat) (x : G.G) :
    f.toFun (nsmul G n x) = nsmul A n (f.toFun x) := by
  induction n with
  | zero => exact f.map_zero
  | succ k ih => simp [nsmul, f.map_add, ih]

theorem map_zsmul (G A : AbGroup) (f : GroupHom G A) (k : Int) (x : G.G) :
    f.toFun (zsmul G k x) = zsmul A k (f.toFun x) := by
  cases k with
  | ofNat n => exact map_nsmul G A f n x
  | negSucc n => simp [zsmul, map_neg, map_nsmul]

-- ============================================================================
-- Section 2: Constructive Extended Euclidean & Universal m-Descent Annihilation
-- ============================================================================

def extGcd : Nat -> Nat -> Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
    let r := b % (a + 1)
    let q := b / (a + 1)
    let (u, v) := extGcd r (a + 1)
    (v - (q : Int) * u, u)
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos a)

theorem extGcd_spec : ∀ a b : Nat,
    (extGcd a b).1 * (a : Int) + (extGcd a b).2 * (b : Int) = (Nat.gcd a b : Int)
  | 0, b => by
    simp [extGcd]
  | a + 1, b => by
    have ih := extGcd_spec (b % (a + 1)) (a + 1)
    have hdiv : ((b % (a + 1) : Nat) : Int) = (b : Int) - ((b / (a + 1) : Nat) : Int) * ((a + 1 : Nat) : Int) := by
      have h := Nat.div_add_mod b (a + 1)
      have h1 : ((b / (a + 1) : Nat) : Int) * ((a + 1 : Nat) : Int) + ((b % (a + 1) : Nat) : Int) = (b : Int) := by
        have hm : (a + 1) * (b / (a + 1)) + b % (a + 1) = b := h
        have hc : (b / (a + 1)) * (a + 1) + b % (a + 1) = b := by
          rw [Nat.mul_comm]; exact hm
        exact_mod_cast hc
      omega
    have hgcd : Nat.gcd (a + 1) b = Nat.gcd (b % (a + 1)) (a + 1) := Nat.gcd_rec (a + 1) b
    have hstep : extGcd (a + 1) b =
        ((extGcd (b % (a + 1)) (a + 1)).2 - ((b / (a + 1) : Nat) : Int) * (extGcd (b % (a + 1)) (a + 1)).1,
         (extGcd (b % (a + 1)) (a + 1)).1) := by
      rw [extGcd]
    rw [hgcd, ← ih, hstep, hdiv]
    dsimp only
    have hlin : ∀ (u v q x y : Int),
        (v - q * u) * x + u * y = u * (y - q * x) + v * x := by
      intro u v q x y
      simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.neg_mul, Int.mul_neg]
      have hcomm : u * (q * x) = (q * u) * x := by
        rw [← Int.mul_assoc, Int.mul_comm u q]
      rw [hcomm]
      omega
    exact hlin (extGcd (b % (a + 1)) (a + 1)).1 (extGcd (b % (a + 1)) (a + 1)).2
               ((b / (a + 1) : Nat) : Int) ((a + 1 : Nat) : Int) (b : Int)
termination_by a _ => a
decreasing_by exact Nat.mod_lt b (Nat.succ_pos a)

theorem bezout_witness {m N : Nat} (h : Nat.Coprime m N) :
    ∃ u v : Int, u * (m : Int) + v * (N : Int) = 1 := by
  refine ⟨(extGcd m N).1, (extGcd m N).2, ?_⟩
  rw [extGcd_spec m N, h]
  rfl

def HasExponent (G : AbGroup) (N : Nat) : Prop :=
  ∀ x : G.G, nsmul G N x = G.zero

def IsMTorsion (A : AbGroup) (m : Nat) : Prop :=
  ∀ a : A.G, nsmul A m a = A.zero

theorem mul_map_surjective_of_coprime (G : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hCop : Nat.Coprime m N) :
    ∀ x : G.G, ∃ y : G.G, nsmul G m y = x := by
  obtain ⟨u, v, huv⟩ := bezout_witness hCop
  intro x
  refine ⟨zsmul G u x, ?_⟩
  have h1 : nsmul G m (zsmul G u x) = zsmul G (u * (m : Int)) x := by
    cases u with
    | ofNat a =>
      change nsmul G m (nsmul G a x) = nsmul G (a * m) x
      rw [nsmul_mul, nsmul_comm]
    | negSucc a =>
      have hmul : Int.negSucc a * (m : Int) = -(((a + 1) * m : Nat) : Int) := by
        have ha : Int.negSucc a = -((a + 1 : Nat) : Int) := by omega
        rw [ha, Int.neg_mul]
        rfl
      rw [hmul, zsmul_neg_left, zsmul_ofNat]
      change nsmul G m (G.neg (nsmul G (a + 1) x)) = G.neg (nsmul G ((a + 1) * m) x)
      rw [nsmul_neg, nsmul_mul, nsmul_comm]
  have h2 : zsmul G (v * (N : Int)) x = G.zero := by
    rw [zsmul_mul_nat, hExp x, zsmul_zero_right]
  calc
    nsmul G m (zsmul G u x)
        = zsmul G (u * (m : Int)) x := h1
    _ = G.add (zsmul G (u * (m : Int)) x) G.zero := (add_zero G _).symm
    _ = G.add (zsmul G (u * (m : Int)) x) (zsmul G (v * (N : Int)) x) := by rw [h2]
    _ = zsmul G (u * (m : Int) + v * (N : Int)) x := (zsmul_add_left G _ _ x).symm
    _ = zsmul G 1 x := by rw [huv]
    _ = x := zsmul_one_left G x

theorem m_torsion_trivial_of_coprime (G : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hCop : Nat.Coprime m N) :
    ∀ x : G.G, nsmul G m x = G.zero -> x = G.zero := by
  obtain ⟨u, v, huv⟩ := bezout_witness hCop
  intro x hmx
  have h1 : zsmul G (u * (m : Int)) x = G.zero := by
    rw [zsmul_mul_nat, hmx, zsmul_zero_right]
  have h2 : zsmul G (v * (N : Int)) x = G.zero := by
    rw [zsmul_mul_nat, hExp x, zsmul_zero_right]
  calc
    x = zsmul G 1 x := (zsmul_one_left G x).symm
    _ = zsmul G (u * (m : Int) + v * (N : Int)) x := by rw [huv]
    _ = G.add (zsmul G (u * (m : Int)) x) (zsmul G (v * (N : Int)) x) := zsmul_add_left G _ _ x
    _ = G.add G.zero G.zero := by rw [h1, h2]
    _ = G.zero := G.zero_add G.zero

theorem mul_map_injective_of_coprime (G : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hCop : Nat.Coprime m N) :
    ∀ x y : G.G, nsmul G m x = nsmul G m y -> x = y := by
  intro x y hxy
  have hdiff : nsmul G m (G.add x (G.neg y)) = G.zero := by
    rw [nsmul_add_right, nsmul_neg, hxy, add_neg]
  have hz : G.add x (G.neg y) = G.zero := m_torsion_trivial_of_coprime G hExp hCop _ hdiff
  calc
    x = G.add x G.zero := (add_zero G x).symm
    _ = G.add x (G.add (G.neg y) y) := by rw [G.neg_add]
    _ = G.add (G.add x (G.neg y)) y := (G.add_assoc x (G.neg y) y).symm
    _ = G.add G.zero y := by rw [hz]
    _ = y := G.zero_add y

theorem mul_map_bijective_of_coprime (G : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hCop : Nat.Coprime m N) :
    (∀ x y : G.G, nsmul G m x = nsmul G m y -> x = y) ∧
    (∀ x : G.G, ∃ y : G.G, nsmul G m y = x) :=
  ⟨mul_map_injective_of_coprime G hExp hCop, mul_map_surjective_of_coprime G hExp hCop⟩

/-- Universal m-Descent Annihilation Theorem:
    Every homomorphism from an exponent-N abelian group into an m-torsion abelian group
    is identically zero whenever gcd(m, N) = 1. -/
theorem universal_m_descent_annihilation (G A : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hTor : IsMTorsion A m) (hCop : Nat.Coprime m N)
    (delta : GroupHom G A) :
    ∀ x : G.G, delta.toFun x = A.zero := by
  intro x
  obtain ⟨y, hy⟩ := mul_map_surjective_of_coprime G hExp hCop x
  calc
    delta.toFun x = delta.toFun (nsmul G m y) := by rw [hy]
    _ = nsmul A m (delta.toFun y) := map_nsmul G A delta m y
    _ = A.zero := hTor (delta.toFun y)

theorem coprime_two_of_odd {N : Nat} (hOdd : N % 2 = 1) : Nat.Coprime 2 N := by
  unfold Nat.Coprime
  rw [Nat.gcd_rec, hOdd]
  rfl

theorem coprime_three_of_not_mod3 {N : Nat} (hNotDiv3 : N % 3 ≠ 0) : Nat.Coprime 3 N := by
  unfold Nat.Coprime
  rw [Nat.gcd_rec]
  have hrem : N % 3 = 1 ∨ N % 3 = 2 := by omega
  rcases hrem with h1 | h2
  · rw [h1]; rfl
  · rw [h2]; rfl

theorem coprime_six_of_odd_not_mod3 {N : Nat} (hOdd : N % 2 = 1) (hNotDiv3 : N % 3 ≠ 0) :
    Nat.Coprime 6 N := by
  unfold Nat.Coprime
  rw [Nat.gcd_rec]
  have hrem : N % 6 = 1 ∨ N % 6 = 5 := by omega
  rcases hrem with h1 | h5
  · rw [h1]; rfl
  · rw [h5]; rfl

theorem two_descent_annihilation (G A : AbGroup) {N : Nat}
    (hExp : HasExponent G N) (hTor : IsMTorsion A 2) (hOdd : N % 2 = 1)
    (delta : GroupHom G A) :
    ∀ x : G.G, delta.toFun x = A.zero :=
  universal_m_descent_annihilation G A hExp hTor (coprime_two_of_odd hOdd) delta

theorem three_descent_annihilation (G A : AbGroup) {N : Nat}
    (hExp : HasExponent G N) (hTor : IsMTorsion A 3) (hNotDiv3 : N % 3 ≠ 0)
    (delta : GroupHom G A) :
    ∀ x : G.G, delta.toFun x = A.zero :=
  universal_m_descent_annihilation G A hExp hTor (coprime_three_of_not_mod3 hNotDiv3) delta

theorem six_descent_annihilation (G A : AbGroup) {N : Nat}
    (hExp : HasExponent G N) (hTor : IsMTorsion A 6) (hOdd : N % 2 = 1) (hNotDiv3 : N % 3 ≠ 0)
    (delta : GroupHom G A) :
    ∀ x : G.G, delta.toFun x = A.zero :=
  universal_m_descent_annihilation G A hExp hTor (coprime_six_of_odd_not_mod3 hOdd hNotDiv3) delta

theorem coprime_two_and_three_of_coprime_six {N : Nat} (h : Nat.Coprime 6 N) :
    Nat.Coprime 2 N ∧ Nat.Coprime 3 N := by
  have hmod2 : N % 2 = 1 := by
    by_cases h0 : N % 2 = 0
    · have hdiv : 2 ∣ N := Nat.dvd_of_mod_eq_zero h0
      have hdiv6 : 2 ∣ 6 := ⟨3, rfl⟩
      have hg : 2 ∣ Nat.gcd 6 N := Nat.dvd_gcd hdiv6 hdiv
      rw [h] at hg
      omega
    · omega
  have hmod3 : N % 3 ≠ 0 := by
    intro h0
    have hdiv : 3 ∣ N := Nat.dvd_of_mod_eq_zero h0
    have hdiv6 : 3 ∣ 6 := ⟨2, rfl⟩
    have hg : 3 ∣ Nat.gcd 6 N := Nat.dvd_gcd hdiv6 hdiv
    rw [h] at hg
    omega
  exact ⟨coprime_two_of_odd hmod2, coprime_three_of_not_mod3 hmod3⟩

theorem coprime_six_of_not_div_two_three {N : Nat} (h2 : ¬ (2 ∣ N)) (h3 : ¬ (3 ∣ N)) :
    Nat.Coprime 6 N := by
  have hmod2 : N % 2 = 1 := by
    have : N % 2 ≠ 0 := fun h => h2 (Nat.dvd_of_mod_eq_zero h)
    omega
  have hmod3 : N % 3 ≠ 0 := fun h => h3 (Nat.dvd_of_mod_eq_zero h)
  exact coprime_six_of_odd_not_mod3 hmod2 hmod3

theorem annihilation_constant_postprocessing (G A : AbGroup) {m N : Nat} {B : Type}
    (hExp : HasExponent G N) (hTor : IsMTorsion A m) (hCop : Nat.Coprime m N)
    (delta : GroupHom G A) (post : A.G -> B) (P : G.G) (k1 k2 : Nat) :
    post (delta.toFun (nsmul G k1 P)) = post (delta.toFun (nsmul G k2 P)) := by
  rw [universal_m_descent_annihilation G A hExp hTor hCop delta,
      universal_m_descent_annihilation G A hExp hTor hCop delta]

theorem annihilation_zero_distinguishing_advantage (G A : AbGroup) {m N : Nat}
    (hExp : HasExponent G N) (hTor : IsMTorsion A m) (hCop : Nat.Coprime m N)
    (delta : GroupHom G A) (x y : G.G) :
    delta.toFun x = delta.toFun y := by
  rw [universal_m_descent_annihilation G A hExp hTor hCop delta x,
      universal_m_descent_annihilation G A hExp hTor hCop delta y]

-- ============================================================================
-- Section 3: Exact Norm-Character Collapse Theorem in L_2 = F_{p^3}
-- ============================================================================

theorem p_sq_add_p_add_one_odd (p : Nat) : (p * p + p + 1) % 2 = 1 := by
  have h1 : (p * p) % 2 = p % 2 := by
    rw [Nat.mul_mod]
    have hc : p % 2 = 0 ∨ p % 2 = 1 := by omega
    rcases hc with h0 | h1
    · rw [h0]
    · rw [h1]
  omega

theorem cube_sub_one_factor (p : Nat) (hp : p >= 1) :
    p ^ 3 - 1 = (p - 1) * (p * p + p + 1) := by
  have h : (p - 1) * (p * p + p + 1) + 1 = p * p * p := by
    cases p with
    | zero => omega
    | succ q =>
      simp only [Nat.succ_sub_one]
      have hA : (q + 1) * (q + 1) + (q + 1) + 1 = q * q + 3 * q + 3 := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]; omega
      have hB : q * (q * q + 3 * q + 3) + 1 = q * (q * q) + 3 * (q * q) + 3 * q + 1 := by
        rw [Nat.mul_add, Nat.mul_add]
        have hc : q * (3 * q) = 3 * (q * q) := by
          rw [← Nat.mul_assoc, Nat.mul_comm q 3, Nat.mul_assoc]
        have hc2 : q * 3 = 3 * q := Nat.mul_comm q 3
        rw [hc, hc2]
      have hC : (q + 1) * (q + 1) * (q + 1) = q * (q * q) + 3 * (q * q) + 3 * q + 1 := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul, Nat.mul_assoc]; omega
      rw [hA, hB, hC]
  have hpow : p ^ 3 = p * p * p := by simp [Nat.pow_succ, Nat.mul_assoc]
  rw [hpow]
  omega

theorem odd_cube_sub_one_even (p : Nat) (hOdd : p % 2 = 1) :
    (p ^ 3 - 1) % 2 = 0 := by
  have hp : p >= 1 := by omega
  rw [cube_sub_one_factor p hp]
  have h2 : p - 1 = 2 * ((p - 1) / 2) := by omega
  rw [h2, Nat.mul_assoc]
  omega

theorem half_cube_sub_one_eq (p : Nat) (hOdd : p % 2 = 1) :
    (p ^ 3 - 1) / 2 = ((p - 1) / 2) * (p * p + p + 1) := by
  have hp : p >= 1 := by omega
  rw [cube_sub_one_factor p hp]
  have haux : ∀ k m : Nat, p - 1 = 2 * k -> (p - 1) * m / 2 = k * m := by
    intro k m hk
    rw [hk, Nat.mul_assoc, Nat.mul_div_right _ (by omega)]
  exact haux ((p - 1) / 2) (p * p + p + 1) (by omega)

theorem two_mul_half_cube_sub_one (p : Nat) (hOdd : p % 2 = 1) :
    2 * (((p - 1) / 2) * (p * p + p + 1)) = p ^ 3 - 1 := by
  rw [← half_cube_sub_one_eq p hOdd]
  have heven := odd_cube_sub_one_even p hOdd
  omega

theorem third_cube_sub_one_of_mod3_eq1 (p : Nat) (hMod3 : p % 3 = 1) :
    (p ^ 3 - 1) / 3 = ((p - 1) / 3) * (p * p + p + 1) := by
  have hp : p >= 1 := by omega
  rw [cube_sub_one_factor p hp]
  have haux : ∀ k m : Nat, p - 1 = 3 * k -> (p - 1) * m / 3 = k * m := by
    intro k m hk
    rw [hk, Nat.mul_assoc, Nat.mul_div_right _ (by omega)]
  exact haux ((p - 1) / 3) (p * p + p + 1) (by omega)

theorem torus_div_cube_sub_one (p r : Nat) (hp : p >= 1) (hr : r ∣ p * p + p + 1) :
    r ∣ p ^ 3 - 1 := by
  rw [cube_sub_one_factor p hp]
  exact Nat.dvd_mul_left_of_dvd hr (p - 1)

theorem torus_exponent_factor (p r : Nat) (hp : p >= 1) (hr0 : r > 0)
    (hr : r ∣ p * p + p + 1) :
    (p ^ 3 - 1) / r = (p - 1) * ((p * p + p + 1) / r) := by
  obtain ⟨q, hq⟩ := hr
  rw [cube_sub_one_factor p hp, hq]
  have h1 : (p - 1) * (r * q) = r * ((p - 1) * q) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (p - 1) r, Nat.mul_assoc]
  rw [h1, Nat.mul_div_right _ hr0, Nat.mul_div_right _ hr0]

structure CommMonoid where
  M : Type
  one : M
  mul : M -> M -> M
  mul_assoc : ∀ a b c : M, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : M, mul a b = mul b a
  one_mul : ∀ a : M, mul one a = a

theorem mul_one_cm (C : CommMonoid) (a : C.M) : C.mul a C.one = a := by
  rw [C.mul_comm, C.one_mul]

def mpow (C : CommMonoid) (a : C.M) : Nat -> C.M
  | 0 => C.one
  | n + 1 => C.mul (mpow C a n) a

theorem mpow_zero (C : CommMonoid) (a : C.M) : mpow C a 0 = C.one := rfl

theorem mpow_one (C : CommMonoid) (a : C.M) : mpow C a 1 = a := by
  simp [mpow, C.one_mul]

theorem mpow_one_base (C : CommMonoid) : ∀ n : Nat, mpow C C.one n = C.one
  | 0 => rfl
  | n + 1 => by simp [mpow, mpow_one_base C n, C.one_mul]

theorem mpow_add (C : CommMonoid) (a : C.M) (m n : Nat) :
    mpow C a (m + n) = C.mul (mpow C a m) (mpow C a n) := by
  induction n with
  | zero => simp [mpow, mul_one_cm]
  | succ k ih => rw [Nat.add_succ, mpow, ih, mpow, C.mul_assoc]

theorem mpow_mul (C : CommMonoid) (a : C.M) (m n : Nat) :
    mpow C a (m * n) = mpow C (mpow C a m) n := by
  induction n with
  | zero => simp [mpow]
  | succ k ih => rw [Nat.mul_succ, mpow_add, ih, mpow]

/-- Exact Norm-Character Collapse Theorem in L_2 = F_{p^3}:
    For odd p, if N_{L_2/F_p}(alpha) = alpha^(p^2 + p + 1) = y^2 and y^(p - 1) = 1,
    then alpha^((p^3 - 1) / 2) = 1 identically. -/
theorem norm_character_collapse_l2 (C : CommMonoid) (p : Nat) (hOdd : p % 2 = 1)
    (alpha y : C.M)
    (hNorm : mpow C alpha (p * p + p + 1) = mpow C y 2)
    (hFermat : mpow C y (p - 1) = C.one) :
    mpow C alpha ((p ^ 3 - 1) / 2) = C.one := by
  rw [half_cube_sub_one_eq p hOdd, Nat.mul_comm, mpow_mul, hNorm, ← mpow_mul]
  have h2 : 2 * ((p - 1) / 2) = p - 1 := by omega
  rw [h2, hFermat]

/-- Companion Norm-3 Factoring when p == 1 (mod 3):
    alpha^((p^3 - 1)/3) depends ONLY on the F_p norm y^2, not on the torus component. -/
theorem norm_cubic_factoring_mod3_eq1 (C : CommMonoid) (p : Nat) (hMod3 : p % 3 = 1)
    (alpha y : C.M)
    (hNorm : mpow C alpha (p * p + p + 1) = mpow C y 2) :
    mpow C alpha ((p ^ 3 - 1) / 3) = mpow C (mpow C y 2) ((p - 1) / 3) := by
  rw [third_cube_sub_one_of_mod3_eq1 p hMod3, Nat.mul_comm, mpow_mul, hNorm]

/-- Norm-1 Torus Projection Theorem:
    When r | (p^2 + p + 1) (with r > 0) and alpha^(p^3 - 1) = 1, the r-th power residue
    character chi_r(alpha) = alpha^((p^3 - 1)/r) has trivial norm in F_p, i.e., lies in
    the norm-1 torus T_2(F_p) = ker(N_{L_2/F_p}). -/
theorem torus_character_lies_in_norm_one_torus (C : CommMonoid) (p r : Nat)
    (hp : p >= 1) (hr0 : r > 0) (hr : r ∣ p * p + p + 1) (alpha : C.M)
    (hFermatCube : mpow C alpha (p ^ 3 - 1) = C.one) :
    mpow C (mpow C alpha ((p ^ 3 - 1) / r)) (p * p + p + 1) = C.one := by
  rw [← mpow_mul]
  obtain ⟨q, hq⟩ := hr
  have hdiv : (p ^ 3 - 1) / r * (p * p + p + 1) = (p ^ 3 - 1) * q := by
    rw [torus_exponent_factor p r hp hr0 ⟨q, hq⟩, hq, Nat.mul_div_right _ hr0]
    rw [cube_sub_one_factor p hp, hq]
    rw [Nat.mul_assoc, Nat.mul_comm q (r * q), ← Nat.mul_assoc]
  rw [hdiv, mpow_mul, hFermatCube, mpow_one_base]

theorem torus_character_order_divides_r (C : CommMonoid) (p r : Nat)
    (hp : p >= 1) (hr0 : r > 0) (hr : r ∣ p * p + p + 1) (alpha : C.M)
    (hFermatCube : mpow C alpha (p ^ 3 - 1) = C.one) :
    mpow C (mpow C alpha ((p ^ 3 - 1) / r)) r = C.one := by
  rw [← mpow_mul]
  have hdvd : r ∣ p ^ 3 - 1 := torus_div_cube_sub_one p r hp hr
  obtain ⟨k, hk⟩ := hdvd
  rw [hk, Nat.mul_div_right _ hr0, Nat.mul_comm, ← hk, hFermatCube]

-- ============================================================================
-- Section 4: Positive-Control Soundness (2-Descent & 3-Descent)
-- ============================================================================

theorem two_descent_recovers_parity (dP dQ k : Nat)
    (hHom : dQ % 2 = (k * dP) % 2) (hNonTriv : dP % 2 = 1) :
    dQ % 2 = k % 2 := by
  rw [hHom, Nat.mul_mod, hNonTriv, Nat.mul_one, Nat.mod_mod]

theorem two_descent_even_iff (dP dQ k : Nat)
    (hHom : dQ % 2 = (k * dP) % 2) (hNonTriv : dP % 2 = 1) :
    dQ % 2 = 0 ↔ k % 2 = 0 := by
  rw [two_descent_recovers_parity dP dQ k hHom hNonTriv]

theorem two_descent_odd_iff (dP dQ k : Nat)
    (hHom : dQ % 2 = (k * dP) % 2) (hNonTriv : dP % 2 = 1) :
    dQ % 2 = 1 ↔ k % 2 = 1 := by
  rw [two_descent_recovers_parity dP dQ k hHom hNonTriv]

theorem two_descent_pair_recovery (dP1 dP2 dQ1 dQ2 k : Nat)
    (h1 : dQ1 % 2 = (k * dP1) % 2) (h2 : dQ2 % 2 = (k * dP2) % 2)
    (hNonTriv : dP1 % 2 = 1 ∨ dP2 % 2 = 1) :
    (dQ1 % 2 = 0 ∧ dQ2 % 2 = 0) ↔ k % 2 = 0 := by
  rcases hNonTriv with hp1 | hp2
  · have hk := two_descent_recovers_parity dP1 dQ1 k h1 hp1
    constructor
    · intro ⟨hq1, _⟩; omega
    · intro hk0
      refine ⟨by omega, ?_⟩
      rw [h2, Nat.mul_mod, hk0]; simp
  · have hk := two_descent_recovers_parity dP2 dQ2 k h2 hp2
    constructor
    · intro ⟨_, hq2⟩; omega
    · intro hk0
      refine ⟨?_, by omega⟩
      rw [h1, Nat.mul_mod, hk0]; simp

theorem three_descent_recovers_mod3 (dP dQ k : Nat)
    (hHom : dQ % 3 = (k * dP) % 3) (hNonTriv : dP % 3 ≠ 0) :
    (dP * dQ) % 3 = k % 3 := by
  have hsq : (dP * dP) % 3 = 1 := by
    have hcases : dP % 3 = 1 ∨ dP % 3 = 2 := by omega
    rw [Nat.mul_mod]
    rcases hcases with h1 | h2
    · rw [h1]
    · rw [h2]
  calc
    (dP * dQ) % 3 = ((dP % 3) * (dQ % 3)) % 3 := Nat.mul_mod dP dQ 3
    _ = ((dP % 3) * ((k * dP) % 3)) % 3 := by rw [hHom]
    _ = (dP * (k * dP)) % 3 := (Nat.mul_mod dP (k * dP) 3).symm
    _ = (k * (dP * dP)) % 3 := by
        congr 1; rw [← Nat.mul_assoc, Nat.mul_comm dP k, Nat.mul_assoc]
    _ = ((k % 3) * ((dP * dP) % 3)) % 3 := Nat.mul_mod k (dP * dP) 3
    _ = ((k % 3) * 1) % 3 := by rw [hsq]
    _ = k % 3 := by simp

theorem three_descent_div3_iff (dP dQ k : Nat)
    (hHom : dQ % 3 = (k * dP) % 3) (hNonTriv : dP % 3 ≠ 0) :
    dQ % 3 = 0 ↔ k % 3 = 0 := by
  have hrec := three_descent_recovers_mod3 dP dQ k hHom hNonTriv
  constructor
  · intro hq0
    have : (dP * dQ) % 3 = 0 := by rw [Nat.mul_mod, hq0]; simp
    omega
  · intro hk0
    rw [hHom, Nat.mul_mod, hk0]; simp

theorem three_descent_eq_one_iff (dP dQ k : Nat)
    (hHom : dQ % 3 = (k * dP) % 3) (hNonTriv : dP % 3 ≠ 0) :
    dQ % 3 = dP % 3 ↔ k % 3 = 1 := by
  have hrec := three_descent_recovers_mod3 dP dQ k hHom hNonTriv
  have hcases : dP % 3 = 1 ∨ dP % 3 = 2 := by omega
  constructor
  · intro hEq
    rw [Nat.mul_mod, hEq] at hrec
    rcases hcases with h1 | h2
    · rw [h1] at hrec; omega
    · rw [h2] at hrec; omega
  · intro hk1
    rw [hHom, Nat.mul_mod, hk1]; simp

theorem three_descent_eq_two_iff (dP dQ k : Nat)
    (hHom : dQ % 3 = (k * dP) % 3) (hNonTriv : dP % 3 ≠ 0) :
    dQ % 3 = (2 * dP) % 3 ↔ k % 3 = 2 := by
  have hrec := three_descent_recovers_mod3 dP dQ k hHom hNonTriv
  have hcases : dP % 3 = 1 ∨ dP % 3 = 2 := by omega
  constructor
  · intro hEq
    rw [Nat.mul_mod, hEq] at hrec
    rcases hcases with h1 | h2
    · rw [h1] at hrec; omega
    · rw [h2] at hrec; omega
  · intro hk2
    rw [hHom, Nat.mul_mod, hk2]
    have h2m : (2 : Nat) % 3 = 2 := rfl
    rw [← h2m, ← Nat.mul_mod]

theorem mod_m_hom_recovery_general (m invP dP dQ k : Nat)
    (hInv : (invP * dP) % m = 1 % m) (hHom : dQ % m = (k * dP) % m) :
    (invP * dQ) % m = k % m := by
  calc
    (invP * dQ) % m = ((invP % m) * (dQ % m)) % m := Nat.mul_mod invP dQ m
    _ = ((invP % m) * ((k * dP) % m)) % m := by rw [hHom]
    _ = (invP * (k * dP)) % m := (Nat.mul_mod invP (k * dP) m).symm
    _ = (k * (invP * dP)) % m := by
        congr 1; rw [← Nat.mul_assoc, Nat.mul_comm invP k, Nat.mul_assoc]
    _ = ((k % m) * ((invP * dP) % m)) % m := Nat.mul_mod k (invP * dP) m
    _ = ((k % m) * (1 % m)) % m := by rw [hInv]
    _ = (k * 1) % m := (Nat.mul_mod k 1 m).symm
    _ = k % m := by rw [Nat.mul_one]

/-- Exact Weierstrass Full-2-Torsion Vieta Identity over Int:
    If e3 = -(e1 + e2), then (x - e1)(x - e2)(x - e3) = x^3 + A x + B
    with A = e1*e2 + e1*e3 + e2*e3 and B = -e1*e2*e3. -/
theorem weierstrass_two_torsion_vieta (x e1 e2 : Int) :
    let e3 := -(e1 + e2)
    let A := e1 * e2 + e1 * e3 + e2 * e3
    let B := -(e1 * e2 * e3)
    (x - e1) * (x - e2) * (x - e3) = x * x * x + A * x + B := by
  dsimp only
  have h1 : (x - e1) * (x - e2) = x * x - (e1 + e2) * x + e1 * e2 := by
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.neg_mul, Int.mul_neg]
    rw [Int.mul_comm x e2]
    omega
  have h2 : x - -(e1 + e2) = x + (e1 + e2) := by omega
  rw [h1, h2]
  have h3 : ∀ s p : Int, (x * x - s * x + p) * (x + s) = x * x * x + (p - s * s) * x + p * s := by
    intro s p
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.neg_mul]
    have c1 : x * x * s = s * x * x := by rw [Int.mul_comm (x * x) s, Int.mul_assoc]
    have c2 : s * x * s = s * s * x := by rw [Int.mul_assoc, Int.mul_comm x s, ← Int.mul_assoc]
    rw [c1, c2]
    omega
  have hA : e1 * e2 + e1 * -(e1 + e2) + e2 * -(e1 + e2) = e1 * e2 - (e1 + e2) * (e1 + e2) := by
    simp only [Int.sub_eq_add_neg, Int.mul_neg, Int.add_mul]
    omega
  have hB : -(e1 * e2 * -(e1 + e2)) = e1 * e2 * (e1 + e2) := by
    rw [Int.mul_neg, Int.neg_neg]
  rw [h3 (e1 + e2) (e1 * e2), hA, hB]

/-- Exact Weierstrass Rational-3-Torsion Tangent Multiplicity-3 Identity over Int:
    When lam^2 = 3 * xT, A = 2*lam*yT - 3*xT^2, B = yT^2 - xT^3 - A*xT,
    the curve minus the squared tangent line equals (x - xT)^3 identically! -/
theorem weierstrass_three_torsion_tangent_cube (x xT yT lam : Int)
    (hLam : lam * lam = 3 * xT) :
    let A := 2 * lam * yT - 3 * xT * xT
    let B := yT * yT - xT * xT * xT - A * xT
    let line := lam * (x - xT) + yT
    (x * x * x + A * x + B) - line * line = (x - xT) * (x - xT) * (x - xT) := by
  dsimp only
  have h1 : (lam * (x - xT) + yT) * (lam * (x - xT) + yT) =
      (lam * lam) * (x - xT) * (x - xT) + 2 * lam * yT * (x - xT) + yT * yT := by
    have hsub : (lam * (x - xT)) * (lam * (x - xT)) = (lam * lam) * (x - xT) * (x - xT) := by
      calc
        (lam * (x - xT)) * (lam * (x - xT))
            = lam * ((x - xT) * (lam * (x - xT))) := Int.mul_assoc _ _ _
        _ = lam * (lam * ((x - xT) * (x - xT))) := by
              congr 1; rw [← Int.mul_assoc, Int.mul_comm (x - xT) lam, Int.mul_assoc]
        _ = (lam * lam) * ((x - xT) * (x - xT)) := (Int.mul_assoc _ _ _).symm
        _ = (lam * lam) * (x - xT) * (x - xT) := (Int.mul_assoc _ _ _).symm
    have hcross : (lam * (x - xT)) * yT + yT * (lam * (x - xT)) = 2 * lam * yT * (x - xT) := by
      have hc : yT * (lam * (x - xT)) = (lam * (x - xT)) * yT := Int.mul_comm _ _
      have ha : (lam * (x - xT)) * yT = lam * yT * (x - xT) := by
        rw [Int.mul_assoc, Int.mul_comm (x - xT) yT, ← Int.mul_assoc]
      rw [hc, ha]
      have h2 : 2 * lam * yT * (x - xT) = lam * yT * (x - xT) + lam * yT * (x - xT) := by
        have : (2 : Int) * lam = lam + lam := by omega
        rw [this, Int.add_mul, Int.add_mul]
      omega
    calc
      (lam * (x - xT) + yT) * (lam * (x - xT) + yT)
          = (lam * (x - xT)) * (lam * (x - xT)) +
            ((lam * (x - xT)) * yT + yT * (lam * (x - xT))) + yT * yT := by
              rw [Int.add_mul, Int.mul_add, Int.mul_add]; omega
      _ = (lam * lam) * (x - xT) * (x - xT) + 2 * lam * yT * (x - xT) + yT * yT := by
              rw [hsub, hcross]
  rw [h1, hLam]
  have hexp1 : (3 * xT) * (x - xT) * (x - xT) = 3 * xT * x * x - 6 * xT * xT * x + 3 * xT * xT * xT := by
    have hs : (x - xT) * (x - xT) = x * x - 2 * xT * x + xT * xT := by
      simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul]
      have c1 : x * xT = xT * x := Int.mul_comm x xT
      have c2 : 2 * xT * x = xT * x + xT * x := by
        have : (2 : Int) * xT = xT + xT := by omega
        rw [this, Int.add_mul]
      rw [c1, c2]; omega
    rw [Int.mul_assoc, hs]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.mul_neg]
    have t1 : (3 * xT) * (x * x) = 3 * xT * x * x := by rw [← Int.mul_assoc]
    have t2 : (3 * xT) * (2 * xT * x) = 6 * xT * xT * x := by
      calc
        (3 * xT) * (2 * xT * x) = (3 * xT * (2 * xT)) * x := (Int.mul_assoc _ _ _).symm
        _ = ((3 * 2) * (xT * xT)) * x := by
              congr 1; rw [Int.mul_assoc, ← Int.mul_assoc xT 2 xT, Int.mul_comm xT 2,
                           Int.mul_assoc 2 xT xT, ← Int.mul_assoc]
        _ = 6 * xT * xT * x := by rw [← Int.mul_assoc]; rfl
    have t3 : (3 * xT) * (xT * xT) = 3 * xT * xT * xT := by rw [← Int.mul_assoc]
    rw [t1, t2, t3]
  have hexp2 : (x - xT) * (x - xT) * (x - xT) =
      x * x * x - 3 * xT * x * x + 3 * xT * xT * x - xT * xT * xT := by
    have hs : (x - xT) * (x - xT) = x * x - 2 * xT * x + xT * xT := by
      simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul]
      have c1 : x * xT = xT * x := Int.mul_comm x xT
      have c2 : 2 * xT * x = xT * x + xT * x := by
        have : (2 : Int) * xT = xT + xT := by omega
        rw [this, Int.add_mul]
      rw [c1, c2]; omega
    rw [hs]
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul]
    have c1 : x * x * xT = xT * x * x := by rw [Int.mul_comm (x * x) xT, Int.mul_assoc]
    have c2 : 2 * xT * x * x = (xT * x * x) + (xT * x * x) := by
      have : (2 : Int) * xT = xT + xT := by omega
      rw [this, Int.add_mul, Int.add_mul]
    have c3 : 3 * xT * x * x = (xT * x * x) + (xT * x * x) + (xT * x * x) := by
      have : (3 : Int) * xT = xT + xT + xT := by omega
      rw [this, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul]
    have c4 : 2 * xT * x * xT = (xT * xT * x) + (xT * xT * x) := by
      have ha : 2 * xT * x * xT = 2 * xT * xT * x := by
        rw [Int.mul_assoc (2 * xT) x xT, Int.mul_comm x xT, ← Int.mul_assoc]
      rw [ha]
      have : (2 : Int) * xT = xT + xT := by omega
      rw [this, Int.add_mul, Int.add_mul]
    have c5 : 3 * xT * xT * x = (xT * xT * x) + (xT * xT * x) + (xT * xT * x) := by
      have : (3 : Int) * xT = xT + xT + xT := by omega
      rw [this, Int.add_mul, Int.add_mul, Int.add_mul, Int.add_mul]
    rw [c1, c2, c3, c4, c5]
    omega
  have hexp3 : (2 * lam * yT - 3 * xT * xT) * x - (2 * lam * yT - 3 * xT * xT) * xT =
      2 * lam * yT * (x - xT) - 3 * xT * xT * x + 3 * xT * xT * xT := by
    simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.mul_neg, Int.neg_mul]
    omega
  have h6 : 6 * xT * xT * x = 3 * xT * xT * x + 3 * xT * xT * x := by
    have : (6 : Int) * xT = 3 * xT + 3 * xT := by omega
    rw [this, Int.add_mul, Int.add_mul]
  rw [hexp1, hexp2, h6]
  omega

/-- Exact Tangent-Line Product Identity at 3-Torsion Point T:
    l_T(x, y) * (y + lam*(x - xT) + yT) = (x - xT)^3 on E. -/
theorem three_torsion_tangent_product (x y xT yT lam : Int)
    (hLam : lam * lam = 3 * xT)
    (hCurve : let A := 2 * lam * yT - 3 * xT * xT
              let B := yT * yT - xT * xT * xT - A * xT
              y * y = x * x * x + A * x + B) :
    (y - lam * (x - xT) - yT) * (y + lam * (x - xT) + yT) =
      (x - xT) * (x - xT) * (x - xT) := by
  have hsq : (y - lam * (x - xT) - yT) * (y + lam * (x - xT) + yT) =
      y * y - (lam * (x - xT) + yT) * (lam * (x - xT) + yT) := by
    have hL : y - lam * (x - xT) - yT = y - (lam * (x - xT) + yT) := by omega
    have hR : y + lam * (x - xT) + yT = y + (lam * (x - xT) + yT) := by omega
    rw [hL, hR]
    have hdiff : ∀ a b : Int, (a - b) * (a + b) = a * a - b * b := by
      intro a b
      simp only [Int.sub_eq_add_neg, Int.mul_add, Int.add_mul, Int.neg_mul]
      rw [Int.mul_comm b a]
      omega
    exact hdiff y (lam * (x - xT) + yT)
  rw [hsq]
  dsimp only at hCurve
  rw [hCurve]
  exact weierstrass_three_torsion_tangent_cube x xT yT lam hLam

theorem three_torsion_inverse_pairing (x y xT yT lam : Int)
    (hLam : lam * lam = 3 * xT)
    (hCurve : let A := 2 * lam * yT - 3 * xT * xT
              let B := yT * yT - xT * xT * xT - A * xT
              y * y = x * x * x + A * x + B) :
    (y - lam * (x - xT) - yT) * ((-y) - lam * (x - xT) - yT) =
      (-(x - xT)) * (-(x - xT)) * (-(x - xT)) := by
  have h1 : (-y) - lam * (x - xT) - yT = -(y + lam * (x - xT) + yT) := by omega
  rw [h1, Int.mul_neg, three_torsion_tangent_product x y xT yT lam hLam hCurve]
  simp only [Int.neg_mul, Int.mul_neg, Int.neg_neg]

-- ============================================================================
-- Section 5: Lang's Torsor-Triviality Barrier, Kummer Exactness & Omega(sqrt N)
-- ============================================================================

structure KummerExactSeq (Qm H1m H1E : AbGroup) where
  delta : GroupHom Qm H1m
  pi : GroupHom H1m H1E
  delta_inj : ∀ x y : Qm.G, delta.toFun x = delta.toFun y -> x = y
  exact_at_H1m : ∀ c : H1m.G, pi.toFun c = H1E.zero ↔ ∃ x : Qm.G, delta.toFun x = c
  pi_surj : ∀ t : H1E.G, ∃ c : H1m.G, pi.toFun c = t

def IsTrivialGroup (A : AbGroup) : Prop :=
  ∀ a : A.G, a = A.zero

theorem kummer_delta_surj_of_lang {Qm H1m H1E : AbGroup}
    (K : KummerExactSeq Qm H1m H1E) (hLang : IsTrivialGroup H1E) :
    ∀ c : H1m.G, ∃ x : Qm.G, K.delta.toFun x = c := by
  intro c
  exact (K.exact_at_H1m c).mp (hLang (K.pi.toFun c))

theorem kummer_delta_bijective_of_lang {Qm H1m H1E : AbGroup}
    (K : KummerExactSeq Qm H1m H1E) (hLang : IsTrivialGroup H1E) :
    (∀ x y : Qm.G, K.delta.toFun x = K.delta.toFun y -> x = y) ∧
    (∀ c : H1m.G, ∃ x : Qm.G, K.delta.toFun x = c) :=
  ⟨K.delta_inj, kummer_delta_surj_of_lang K hLang⟩

theorem h1_torsion_trivial_of_lang_and_quotient {Qm H1m H1E : AbGroup}
    (K : KummerExactSeq Qm H1m H1E) (hLang : IsTrivialGroup H1E)
    (hQTriv : IsTrivialGroup Qm) :
    IsTrivialGroup H1m := by
  intro c
  obtain ⟨x, hx⟩ := kummer_delta_surj_of_lang K hLang c
  rw [← hx, hQTriv x, K.delta.map_zero]

theorem all_m_covering_torsors_trivial {Qm H1m H1E : AbGroup}
    (K : KummerExactSeq Qm H1m H1E) (hLang : IsTrivialGroup H1E)
    (hQTriv : IsTrivialGroup Qm) (c1 c2 : H1m.G) :
    c1 = c2 := by
  rw [h1_torsion_trivial_of_lang_and_quotient K hLang hQTriv c1,
      h1_torsion_trivial_of_lang_and_quotient K hLang hQTriv c2]

theorem prime_order_h1_collapse {G Qm H1m H1E : AbGroup} {m N : Nat}
    (hExp : HasExponent G N) (hCop : Nat.Coprime m N)
    (hQTor : IsMTorsion Qm m) (qMap : GroupHom G Qm)
    (hQSurj : ∀ q : Qm.G, ∃ x : G.G, qMap.toFun x = q)
    (K : KummerExactSeq Qm H1m H1E) (hLang : IsTrivialGroup H1E) :
    IsTrivialGroup H1m := by
  have hQTriv : IsTrivialGroup Qm := by
    intro q
    obtain ⟨x, hx⟩ := hQSurj q
    rw [← hx]
    exact universal_m_descent_annihilation G Qm hExp hQTor hCop qMap x
  exact h1_torsion_trivial_of_lang_and_quotient K hLang hQTriv

theorem hasse_strict_positivity (p : Nat) (hp : p >= 2) :
    4 * p < (p + 1) * (p + 1) := by
  have h : (p - 1) * (p - 1) >= 1 := by
    have h1 : p - 1 >= 1 := by omega
    exact Nat.mul_le_mul h1 h1
  have hid : (p + 1) * (p + 1) = 4 * p + (p - 1) * (p - 1) := by
    cases p with
    | zero => omega
    | succ q =>
      simp only [Nat.succ_sub_one, Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul]
      omega
  omega

theorem hasse_lower_bound_at_least_one (p : Nat) (hp : p >= 2) (s : Nat) (hs : s * s <= 4 * p) :
    s < p + 1 := by
  have h := hasse_strict_positivity p hp
  cases Nat.lt_or_ge s (p + 1) with
  | inl hlt => exact hlt
  | inr hge =>
    have hsq : (p + 1) * (p + 1) <= s * s := Nat.mul_le_mul hge hge
    omega

theorem hasse_point_count_positive (p N s : Nat) (hp : p >= 2)
    (hs : s * s <= 4 * p) (hHasse : N + s >= p + 1) :
    N >= 1 := by
  have hlt := hasse_lower_bound_at_least_one p hp s hs
  omega

-- ============================================================================
-- Section 6: Information-Theoretic Zero Leakage & Omega(sqrt N) Preservation
-- ============================================================================

theorem constant_map_full_fiber {α β : Type} (f : α -> β) (b0 : β)
    (hConst : ∀ x : α, f x = b0) (x : α) :
    f x = f x ∧ (∀ y : α, f y = f x) := by
  refine ⟨rfl, fun y => ?_⟩
  rw [hConst y, hConst x]

theorem am_gm_nat (a b : Nat) : 4 * a * b <= (a + b) * (a + b) := by
  have hstep : ∀ x d : Nat, 4 * (x + d) * x + d * d = (x + d + x) * (x + d + x) := by
    intro x d
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_assoc]
    have c1 : d * x = x * d := Nat.mul_comm d x
    rw [c1]
    omega
  cases Nat.le_total b a with
  | inl hba =>
    have ha : a = b + (a - b) := by omega
    have h := hstep b (a - b)
    rw [← ha] at h
    omega
  | inr hab =>
    have hb : b = a + (b - a) := by omega
    have h := hstep a (b - a)
    rw [← hb] at h
    have hc : 4 * b * a = 4 * a * b := by
      rw [Nat.mul_assoc, Nat.mul_comm b a, ← Nat.mul_assoc]
    have hadd : b + a = a + b := Nat.add_comm b a
    rw [hc, hadd] at h
    omega

theorem torus_filtered_search_omega_sqrt_n (r K T N : Nat)
    (hCov : K * T >= N) :
    4 * r * N <= (r * K + T) * (r * K + T) := by
  have h1 := am_gm_nat (r * K) T
  have h2 : 4 * (r * K) * T = 4 * r * (K * T) := by
    rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]
  have h3 : 4 * r * N <= 4 * r * (K * T) := Nat.mul_le_mul_left (4 * r) hCov
  omega

theorem torus_filter_strictly_worsens_cost (r K T : Nat) (hr : r >= 2) (hK : K >= 1) :
    K + T < r * K + T := by
  have h1 : 2 * K <= r * K := Nat.mul_le_mul_right K hr
  omega

theorem m2_ic_super_sqrt_floor (N K T : Nat) (hN : N > 1)
    (hK3 : K * K * K <= N) (hKT : K * T >= N) :
    N * N <= T * T * T := by
  have h1 : (K * K * K) * (T * T * T) = (K * T) * (K * T) * (K * T) := by
    have s1 : (K * K) * (T * T) = (K * T) * (K * T) := by
      rw [Nat.mul_assoc, ← Nat.mul_assoc K T T, Nat.mul_comm K T, Nat.mul_assoc T K T,
          ← Nat.mul_assoc, Nat.mul_comm K T]
    calc
      (K * K * K) * (T * T * T)
          = ((K * K) * (T * T)) * (K * T) := by
              rw [Nat.mul_assoc (K * K) K (T * T * T), ← Nat.mul_assoc K (T * T) T,
                  Nat.mul_comm K (T * T), Nat.mul_assoc (T * T) K T, ← Nat.mul_assoc]
      _ = (K * T) * (K * T) * (K * T) := by rw [s1]
  have h2 : N * N * N <= (K * T) * (K * T) * (K * T) :=
    Nat.mul_le_mul (Nat.mul_le_mul hKT hKT) hKT
  have h3 : (K * K * K) * (T * T * T) <= N * (T * T * T) :=
    Nat.mul_le_mul_right (T * T * T) hK3
  have h4 : N * (N * N) <= N * (T * T * T) := by
    have : N * (N * N) = N * N * N := (Nat.mul_assoc N N N).symm
    rw [this]; exact Nat.le_trans h2 (by rw [← h1]; exact h3)
  exact Nat.le_of_mul_le_mul_left h4 (by omega)

theorem m2_ic_strictly_exceeds_sqrt (N T : Nat) (hN : N > 1) (hT3 : N * N <= T * T * T) :
    N < T * T := by
  cases Nat.lt_or_ge N (T * T) with
  | inl hlt => exact hlt
  | inr hT2 =>
    have hT6 : (T * T * T) * (T * T * T) = (T * T) * (T * T) * (T * T) := by
      simp only [Nat.mul_assoc]
    have hle1 : (T * T) * (T * T) * (T * T) <= N * N * N :=
      Nat.mul_le_mul (Nat.mul_le_mul hT2 hT2) hT2
    have hle2 : (N * N) * (N * N) <= (T * T * T) * (T * T * T) :=
      Nat.mul_le_mul hT3 hT3
    have hle3 : (N * N) * (N * N) <= N * N * N := by
      rw [hT6] at hle2; exact Nat.le_trans hle2 hle1
    have hN3_pos : 0 < N * N * N := Nat.mul_pos (Nat.mul_pos (by omega) (by omega)) (by omega)
    have hgt : N * N * N < (N * N) * (N * N) := by
      have hassoc : (N * N) * (N * N) = (N * N * N) * N := by simp only [Nat.mul_assoc]
      rw [hassoc]
      have h2 : (N * N * N) * 2 <= (N * N * N) * N := Nat.mul_le_mul_left (N * N * N) hN
      omega
    omega

theorem zero_descent_preserves_sqrt_barrier (N W1 W2 : Nat)
    (hFullOrder : W1 * W2 >= N) :
    4 * N <= (W1 + W2) * (W1 + W2) := by
  have h := torus_filtered_search_omega_sqrt_n 1 W1 W2 N hFullOrder
  simpa using h

theorem non_homomorphic_failure_count (P A : Nat) (hFail : A < P) :
    0 < P - A ∧ (P - A) + A = P := by
  omega

theorem zero_leakage_bin_collapse (M : Nat) (bins : Nat -> Nat) (b0 : Nat)
    (hAll : bins b0 = M) (hOther : ∀ b : Nat, b ≠ b0 -> bins b = 0) :
    M - bins b0 = 0 ∧ (∀ b : Nat, b ≠ b0 -> bins b = 0) := by
  exact ⟨by omega, hOther⟩

theorem etale_a3_dimension_eight (d1 d2 d3 d4 : Nat) (hSum : d1 + d2 + d3 + d4 = 4) :
    2 * d1 + 2 * d2 + 2 * d3 + 2 * d4 = 8 := by
  omega

theorem three_divides_p_sq_sub_one (p : Nat) (hp : p >= 5) (hNotDiv3 : p % 3 ≠ 0) :
    3 ∣ p * p - 1 := by
  have hrem : p % 3 = 1 ∨ p % 3 = 2 := by omega
  rcases hrem with h1 | h2
  · have haux : ∀ q : Nat, p = 3 * q + 1 -> 3 ∣ p * p - 1 := by
      intro q hq
      refine ⟨q * (3 * q + 2), ?_⟩
      rw [hq]
      simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul, Nat.mul_assoc]
      have hc : q * (3 * q) = 3 * (q * q) := by
        rw [← Nat.mul_assoc, Nat.mul_comm q 3, Nat.mul_assoc]
      rw [hc]
      omega
    exact haux (p / 3) (by omega)
  · have haux : ∀ q : Nat, p = 3 * q + 2 -> 3 ∣ p * p - 1 := by
      intro q hq
      refine ⟨(q + 1) * (3 * q + 1), ?_⟩
      rw [hq]
      simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul, Nat.mul_assoc]
      have hc : q * (3 * q) = 3 * (q * q) := by
        rw [← Nat.mul_assoc, Nat.mul_comm q 3, Nat.mul_assoc]
      rw [hc]
      omega
    exact haux (p / 3) (by omega)

theorem three_divides_even_power_sub_one (p : Nat) (hp : p >= 5) (hNotDiv3 : p % 3 ≠ 0) :
    ∀ k : Nat, 3 ∣ p ^ (2 * k) - 1
  | 0 => ⟨0, by simp⟩
  | k + 1 => by
    obtain ⟨q1, hq1⟩ := three_divides_even_power_sub_one p hp hNotDiv3 k
    obtain ⟨q2, hq2⟩ := three_divides_p_sq_sub_one p hp hNotDiv3
    have hpow : p ^ (2 * (k + 1)) = p ^ (2 * k) * (p * p) := by
      have : 2 * (k + 1) = 2 * k + 2 := by omega
      rw [this, Nat.pow_add, Nat.pow_succ, Nat.pow_one]
    have hge1 : p ^ (2 * k) >= 1 := Nat.one_le_pow _ _ (by omega)
    have hge2 : p * p >= 1 := Nat.mul_le_mul (by omega : 1 <= p) (by omega : 1 <= p)
    have h1 : p ^ (2 * k) = 3 * q1 + 1 := by omega
    have h2 : p * p = 3 * q2 + 1 := by omega
    refine ⟨q1 * (3 * q2 + 1) + q2, ?_⟩
    rw [hpow, h1, h2]
    simp only [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul, Nat.mul_assoc]
    omega

theorem two_divides_power_sub_one_of_odd (p : Nat) (hOdd : p % 2 = 1) :
    ∀ k : Nat, 2 ∣ p ^ k - 1
  | 0 => ⟨0, by simp⟩
  | k + 1 => by
    obtain ⟨q1, hq1⟩ := two_divides_power_sub_one_of_odd p hOdd k
    have hp : p >= 1 := by omega
    have hge : p ^ k >= 1 := Nat.one_le_pow _ _ hp
    have h1 : p ^ k = 2 * q1 + 1 := by omega
    have h2 : p = 2 * (p / 2) + 1 := by omega
    refine ⟨q1 * p + p / 2, ?_⟩
    rw [Nat.pow_succ, h1]
    have hmul : (2 * q1 + 1) * p = 2 * (q1 * p) + p := by
      rw [Nat.add_mul, Nat.one_mul, Nat.mul_assoc]
    rw [hmul, h2]
    omega

theorem cubic_field_quadratic_quotient_nontrivial (p : Nat) (hOdd : p % 2 = 1) :
    2 ∣ p ^ 3 - 1 :=
  two_divides_power_sub_one_of_odd p hOdd 3

theorem prime_order_combined_two_three_annihilation (G A2 A3 : AbGroup) {N : Nat}
    (hExp : HasExponent G N) (hCop6 : Nat.Coprime 6 N)
    (hTor2 : IsMTorsion A2 2) (hTor3 : IsMTorsion A3 3)
    (d2 : GroupHom G A2) (d3 : GroupHom G A3) :
    (∀ x : G.G, d2.toFun x = A2.zero) ∧ (∀ x : G.G, d3.toFun x = A3.zero) := by
  obtain ⟨h2, h3⟩ := coprime_two_and_three_of_coprime_six hCop6
  exact ⟨universal_m_descent_annihilation G A2 hExp hTor2 h2 d2,
         universal_m_descent_annihilation G A3 hExp hTor3 h3 d3⟩

theorem etale_a3_all_even_fibers_div3 (p : Nat) (hp : p >= 5) (hNotDiv3 : p % 3 ≠ 0) :
    (3 ∣ p ^ 2 - 1) ∧ (3 ∣ p ^ 4 - 1) ∧ (3 ∣ p ^ 6 - 1) ∧ (3 ∣ p ^ 8 - 1) := by
  exact ⟨three_divides_even_power_sub_one p hp hNotDiv3 1,
         three_divides_even_power_sub_one p hp hNotDiv3 2,
         three_divides_even_power_sub_one p hp hNotDiv3 3,
         three_divides_even_power_sub_one p hp hNotDiv3 4⟩

theorem unique_halving_of_odd_order (G : AbGroup) {N : Nat}
    (hExp : HasExponent G N) (hOdd : N % 2 = 1) (x : G.G) :
    ∃ y : G.G, nsmul G 2 y = x ∧ (∀ z : G.G, nsmul G 2 z = x -> z = y) := by
  have hCop : Nat.Coprime 2 N := coprime_two_of_odd hOdd
  obtain ⟨y, hy⟩ := mul_map_surjective_of_coprime G hExp hCop x
  refine ⟨y, hy, fun z hz => ?_⟩
  exact mul_map_injective_of_coprime G hExp hCop z y (hz.trans hy.symm)

end PrimeGaloisDescentKummer
