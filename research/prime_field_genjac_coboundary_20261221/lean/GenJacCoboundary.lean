/-
  GenJacCoboundary.lean — Core Lean 4 (zero external dependencies)
  Formalizes the exact algebraic dichotomies behind GEN-JAC-COBOUNDARY-AND-MOV:
  1. Hasse bound excludes `r | p - 1` (split nodal `G_m` transfer) and `r | p + 1`
     (inert nodal `G_m` transfer) for every odd curve order `r` at every odd `p >= 17`:
       (p + 1 - r)^2 <= 4 * p  ==>  ¬ (r ∣ p - 1) ∧ ¬ (r ∣ p + 1)
     (proved both over `Nat` and over signed `Int`).
  2. Schur–Zassenhaus abelian coboundary triviality: for any finite group `G` of order `r`
     with right-translation-invariant summation (concretely instantiated on cyclic `Z / r Z`)
     and any normalized 2-cocycle `f : G → G → A` into an abelian group `A` where
     multiplication by `r` admits an inverse endomorphism `invR`, `h(y) = -invR(∑_{x ∈ G} f(x, y))`
     splits `f` as an exact coboundary `h(y) + h(z) + f(y, z) = h(y · z)`, making the section
     `s(x) = (x, h(x))` an exact group homomorphism satisfying `s([k] g) = [k]_Ext s(g)`
     identically for all `k : Nat`.
  3. Anomalous / Frey–Rück / MOV transfer corollary: from the same universal identity
     `S(y) + S(z) = S(y · z) + r • f(y, z)`, whenever `m * r` annihilates `A`,
     `τ(y) = m • S(y)` is an exact group homomorphism `τ(y · z) = τ(y) + τ(z)` with
     `τ([k] g) = k • τ(g)`.
-/

namespace GenJacCoboundary

/-! ## 1. Hasse Bound Excludes `r ∣ p - 1` and `r ∣ p + 1` for Odd `r` at `p >= 17` -/

/-- For every `p >= 17`, `16 * p < (p + 1)^2`. -/
theorem sixteen_mul_lt_succ_sq (p : Nat) (hp : 17 ≤ p) :
    16 * p < (p + 1) * (p + 1) := by
  have hmul : 17 * p ≤ p * p := Nat.mul_le_mul_right p hp
  have hexp : (p + 1) * (p + 1) = p * p + 2 * p + 1 := by
    calc
      (p + 1) * (p + 1) = p * (p + 1) + 1 * (p + 1) := Nat.add_mul p 1 (p + 1)
      _ = (p * p + p * 1) + (p + 1) := by rw [Nat.mul_add, Nat.one_mul]
      _ = p * p + 2 * p + 1 := by omega
  omega

/-- If an odd natural number `r` divides a positive even natural number `n`, then `2 * r <= n`. -/
theorem two_mul_le_of_odd_dvd_even
    (r n : Nat)
    (hn_pos : 0 < n)
    (hn_even : n % 2 = 0)
    (hr_odd : r % 2 = 1)
    (hdvd : r ∣ n) :
    2 * r ≤ n := by
  rcases hdvd with ⟨k, hk⟩
  have hk_ne_zero : k ≠ 0 := by
    intro hk0
    rw [hk0, Nat.mul_zero] at hk
    omega
  have hk_ne_one : k ≠ 1 := by
    intro hk1
    rw [hk1, Nat.mul_one] at hk
    omega
  have hk_ge_two : 2 ≤ k := by omega
  have hle : r * 2 ≤ r * k := Nat.mul_le_mul_left r hk_ge_two
  omega

/-- Helper `(2 * x) * (2 * x) = 4 * (x * x)`. -/
theorem two_mul_sq_eq_four_mul_sq (x : Nat) :
    (2 * x) * (2 * x) = 4 * (x * x) := by
  calc
    (2 * x) * (2 * x) = 2 * (x * (2 * x)) := Nat.mul_assoc 2 x (2 * x)
    _ = 2 * (2 * (x * x)) := by rw [Nat.mul_left_comm x 2 x]
    _ = (2 * 2) * (x * x) := (Nat.mul_assoc 2 2 (x * x)).symm
    _ = 4 * (x * x) := rfl

/-- Hasse's bound `(p + 1 - r)^2 <= 4 * p` excludes `r ∣ p - 1` for odd `r` and odd `p >= 17`. -/
theorem hasse_excludes_dvd_pred
    (p r : Nat)
    (hp : 17 ≤ p)
    (hp_odd : p % 2 = 1)
    (hr_odd : r % 2 = 1)
    (h_hasse : (p + 1 - r) * (p + 1 - r) ≤ 4 * p) :
    ¬ (r ∣ p - 1) := by
  intro hdvd
  have hpred_pos : 0 < p - 1 := by omega
  have hpred_even : (p - 1) % 2 = 0 := by omega
  have h2r : 2 * r ≤ p - 1 :=
    two_mul_le_of_odd_dvd_even r (p - 1) hpred_pos hpred_even hr_odd hdvd
  have hlin : p + 1 ≤ 2 * (p + 1 - r) := by omega
  have hsq1 : (p + 1) * (p + 1) ≤ (2 * (p + 1 - r)) * (2 * (p + 1 - r)) :=
    Nat.mul_le_mul hlin hlin
  rw [two_mul_sq_eq_four_mul_sq] at hsq1
  have hsq2 : 4 * ((p + 1 - r) * (p + 1 - r)) ≤ 4 * (4 * p) :=
    Nat.mul_le_mul_left 4 h_hasse
  have hgt : 16 * p < (p + 1) * (p + 1) := sixteen_mul_lt_succ_sq p hp
  omega

/-- Hasse's bound `(p + 1 - r)^2 <= 4 * p` also excludes `r ∣ p + 1` for odd `r` and odd `p >= 17`. -/
theorem hasse_excludes_dvd_succ
    (p r : Nat)
    (hp : 17 ≤ p)
    (hp_odd : p % 2 = 1)
    (hr_odd : r % 2 = 1)
    (h_hasse : (p + 1 - r) * (p + 1 - r) ≤ 4 * p) :
    ¬ (r ∣ p + 1) := by
  intro hdvd
  have hsucc_pos : 0 < p + 1 := by omega
  have hsucc_even : (p + 1) % 2 = 0 := by omega
  have h2r : 2 * r ≤ p + 1 :=
    two_mul_le_of_odd_dvd_even r (p + 1) hsucc_pos hsucc_even hr_odd hdvd
  have hlin : p + 1 ≤ 2 * (p + 1 - r) := by omega
  have hsq1 : (p + 1) * (p + 1) ≤ (2 * (p + 1 - r)) * (2 * (p + 1 - r)) :=
    Nat.mul_le_mul hlin hlin
  rw [two_mul_sq_eq_four_mul_sq] at hsq1
  have hsq2 : 4 * ((p + 1 - r) * (p + 1 - r)) ≤ 4 * (4 * p) :=
    Nat.mul_le_mul_left 4 h_hasse
  have hgt : 16 * p < (p + 1) * (p + 1) := sixteen_mul_lt_succ_sq p hp
  omega

/-- Signed `Int` Hasse bound `((p : Int) + 1 - (r : Int))^2 <= 4 * p` excludes both `r ∣ p - 1`
    and `r ∣ p + 1` (eliminating any `Nat` truncated-subtraction concern when `r > p + 1`). -/
theorem hasse_int_excludes_dvd_pred_and_succ
    (p r : Nat)
    (hp : 17 ≤ p)
    (hp_odd : p % 2 = 1)
    (hr_odd : r % 2 = 1)
    (h_hasse_int : ((p : Int) + 1 - (r : Int)) * ((p : Int) + 1 - (r : Int)) ≤ 4 * (p : Int)) :
    ¬ (r ∣ p - 1) ∧ ¬ (r ∣ p + 1) := by
  have h_nat_of_le (hle : r ≤ p + 1) : (p + 1 - r) * (p + 1 - r) ≤ 4 * p := by
    have hcast : ((p + 1 - r : Nat) : Int) = (p : Int) + 1 - (r : Int) := by omega
    have hmul : (((p + 1 - r) * (p + 1 - r) : Nat) : Int) ≤ ((4 * p : Nat) : Int) := by
      rw [Int.natCast_mul, Int.natCast_mul, hcast]
      exact h_hasse_int
    exact Int.ofNat_le.mp hmul
  refine ⟨?_, ?_⟩
  · intro hdvd
    have hle : r ≤ p - 1 := Nat.le_of_dvd (by omega) hdvd
    exact hasse_excludes_dvd_pred p r hp hp_odd hr_odd (h_nat_of_le (by omega)) hdvd
  · intro hdvd
    have hle : r ≤ p + 1 := Nat.le_of_dvd (by omega) hdvd
    exact hasse_excludes_dvd_succ p r hp hp_odd hr_odd (h_nat_of_le hle) hdvd

/-! ## 2. Abelian Group Summation and Schur–Zassenhaus Coboundary Splitting -/

/-- Self-contained additive abelian group structure. -/
structure AbGroup (A : Type u) where
  zero : A
  add : A → A → A
  neg : A → A
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  neg_add_cancel : ∀ a, add (neg a) a = zero

namespace AbGroup

theorem add_neg_cancel {A : Type u} (M : AbGroup A) (a : A) :
    M.add a (M.neg a) = M.zero := by
  rw [M.add_comm, M.neg_add_cancel]

theorem add_left_cancel {A : Type u} (M : AbGroup A) {a b c : A}
    (h : M.add a b = M.add a c) : b = c := by
  have h1 : M.add (M.neg a) (M.add a b) = M.add (M.neg a) (M.add a c) :=
    congrArg (M.add (M.neg a)) h
  rw [← M.add_assoc, ← M.add_assoc, M.neg_add_cancel, M.zero_add, M.zero_add] at h1
  exact h1

theorem neg_zero {A : Type u} (M : AbGroup A) :
    M.neg M.zero = M.zero := by
  apply M.add_left_cancel (a := M.zero)
  rw [M.add_neg_cancel, M.add_zero]

theorem neg_add {A : Type u} (M : AbGroup A) (a b : A) :
    M.neg (M.add a b) = M.add (M.neg a) (M.neg b) := by
  apply M.add_left_cancel (a := M.add a b)
  rw [M.add_neg_cancel]
  calc
    M.zero = M.add a (M.neg a) := (M.add_neg_cancel a).symm
    _ = M.add a (M.add M.zero (M.neg a)) := by rw [M.zero_add]
    _ = M.add a (M.add (M.add b (M.neg b)) (M.neg a)) := by rw [M.add_neg_cancel b]
    _ = M.add a (M.add b (M.add (M.neg b) (M.neg a))) := by rw [M.add_assoc b (M.neg b) (M.neg a)]
    _ = M.add (M.add a b) (M.add (M.neg b) (M.neg a)) := (M.add_assoc a b _).symm
    _ = M.add (M.add a b) (M.add (M.neg a) (M.neg b)) := by rw [M.add_comm (M.neg b) (M.neg a)]

/-- Natural-number scalar multiple `n • a` in `M`. -/
def nsmul {A : Type u} (M : AbGroup A) : Nat → A → A
  | 0, _ => M.zero
  | n + 1, a => M.add a (M.nsmul n a)

theorem nsmul_zero_right {A : Type u} (M : AbGroup A) (n : Nat) :
    M.nsmul n M.zero = M.zero := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp [nsmul, ih, M.zero_add]

theorem nsmul_add {A : Type u} (M : AbGroup A) (n : Nat) (a b : A) :
    M.nsmul n (M.add a b) = M.add (M.nsmul n a) (M.nsmul n b) := by
  induction n with
  | zero =>
    simp [nsmul, M.zero_add]
  | succ n ih =>
    simp only [nsmul, ih]
    calc
      M.add (M.add a b) (M.add (M.nsmul n a) (M.nsmul n b))
        = M.add a (M.add b (M.add (M.nsmul n a) (M.nsmul n b))) := M.add_assoc _ _ _
      _ = M.add a (M.add (M.add b (M.nsmul n a)) (M.nsmul n b)) := by rw [← M.add_assoc b]
      _ = M.add a (M.add (M.add (M.nsmul n a) b) (M.nsmul n b)) := by rw [M.add_comm b (M.nsmul n a)]
      _ = M.add a (M.add (M.nsmul n a) (M.add b (M.nsmul n b))) := by rw [M.add_assoc (M.nsmul n a)]
      _ = M.add (M.add a (M.nsmul n a)) (M.add b (M.nsmul n b)) := (M.add_assoc _ _ _).symm

theorem add_nsmul {A : Type u} (M : AbGroup A) (m n : Nat) (a : A) :
    M.nsmul (m + n) a = M.add (M.nsmul m a) (M.nsmul n a) := by
  induction m with
  | zero =>
    simp [nsmul, M.zero_add]
  | succ m ih =>
    rw [Nat.succ_add]
    simp only [nsmul, ih, M.add_assoc]

theorem mul_nsmul {A : Type u} (M : AbGroup A) (m n : Nat) (a : A) :
    M.nsmul (m * n) a = M.nsmul m (M.nsmul n a) := by
  induction m with
  | zero =>
    simp [nsmul]
  | succ m ih =>
    rw [Nat.succ_mul, Nat.add_comm (m * n) n, M.add_nsmul, ih]
    rfl

/-- Sum of a list in `M`. -/
def listSum {A : Type u} (M : AbGroup A) : List A → A
  | [] => M.zero
  | a :: as => M.add a (M.listSum as)

theorem listSum_append {A : Type u} (M : AbGroup A) (xs ys : List A) :
    M.listSum (xs ++ ys) = M.add (M.listSum xs) (M.listSum ys) := by
  induction xs with
  | nil =>
    simp [listSum, M.zero_add]
  | cons x xs ih =>
    simp [listSum, ih, M.add_assoc]

theorem listSum_map_add {X : Type v} {A : Type u} (M : AbGroup A)
    (xs : List X) (f g : X → A) :
    M.listSum (xs.map (fun x => M.add (f x) (g x))) =
      M.add (M.listSum (xs.map f)) (M.listSum (xs.map g)) := by
  induction xs with
  | nil =>
    simp [listSum, M.zero_add]
  | cons x xs ih =>
    simp only [List.map, listSum, ih]
    calc
      M.add (M.add (f x) (g x)) (M.add (M.listSum (xs.map f)) (M.listSum (xs.map g)))
        = M.add (f x) (M.add (g x) (M.add (M.listSum (xs.map f)) (M.listSum (xs.map g)))) := M.add_assoc _ _ _
      _ = M.add (f x) (M.add (M.add (g x) (M.listSum (xs.map f))) (M.listSum (xs.map g))) := by rw [← M.add_assoc (g x)]
      _ = M.add (f x) (M.add (M.add (M.listSum (xs.map f)) (g x)) (M.listSum (xs.map g))) := by rw [M.add_comm (g x)]
      _ = M.add (f x) (M.add (M.listSum (xs.map f)) (M.add (g x) (M.listSum (xs.map g)))) := by rw [M.add_assoc (M.listSum (xs.map f))]
      _ = M.add (M.add (f x) (M.listSum (xs.map f))) (M.add (g x) (M.listSum (xs.map g))) := (M.add_assoc _ _ _).symm

theorem listSum_map_const {X : Type v} {A : Type u} (M : AbGroup A)
    (xs : List X) (c : A) :
    M.listSum (xs.map (fun _ => c)) = M.nsmul xs.length c := by
  induction xs with
  | nil => rfl
  | cons _ xs ih =>
    simp [List.map, listSum, nsmul, ih]

end AbGroup

/-- Finite group equipped with an enumeration whose sums are right-translation invariant. -/
structure FinGroupEnum (G : Type u) where
  e : G
  op : G → G → G
  op_assoc : ∀ x y z, op (op x y) z = op x (op y z)
  e_op : ∀ x, op e x = x
  op_e : ∀ x, op x e = x
  elems : List G
  sum_translate_right :
    ∀ {A : Type u} (M : AbGroup A) (phi : G → A) (y : G),
      M.listSum (elems.map (fun x => phi (op x y))) = M.listSum (elems.map phi)

/-- Power / scalar multiple `[k] g` in `G`. -/
def gPow {G : Type u} (FG : FinGroupEnum G) : Nat → G → G
  | 0, _ => FG.e
  | k + 1, g => FG.op g (gPow FG k g)

/-- Normalized 2-cocycle `f : G → G → A` with trivial `G`-action on `A`. -/
structure TwoCocycle {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A) where
  f : G → G → A
  zero_left : ∀ x, f FG.e x = M.zero
  zero_right : ∀ x, f x FG.e = M.zero
  cocycle_eq : ∀ x y z, M.add (f x y) (f (FG.op x y) z) = M.add (f x (FG.op y z)) (f y z)

/-- Extension group operation `(x, a) * (y, b) = (x * y, a + b + f(x, y))` on `G × A`. -/
def extOp {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (p q : G × A) : G × A :=
  (FG.op p.1 q.1, M.add (M.add p.2 q.2) (C.f p.1 q.1))

/-- Scalar multiplication `[k]_Ext` in the extension `G ×_f A`. -/
def extPow {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) : Nat → (G × A) → (G × A)
  | 0, _ => (FG.e, M.zero)
  | k + 1, p => extOp FG M C p (extPow FG M C k p)

/-- Averaged 1-cochain `S(y) = ∑_{x ∈ G} f(x, y)`. -/
def cochainSum {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (y : G) : A :=
  M.listSum (FG.elems.map (fun x => C.f x y))

theorem cochainSum_e {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) :
    cochainSum FG M C FG.e = M.zero := by
  unfold cochainSum
  have h0 : FG.elems.map (fun x => C.f x FG.e) = FG.elems.map (fun _ => M.zero) := by
    induction FG.elems with
    | nil => rfl
    | cons x xs ih => simp [C.zero_right]
  rw [h0, M.listSum_map_const, M.nsmul_zero_right]

/-- Universal summed cocycle identity: `S(y) + S(z) = S(y · z) + |G| • f(y, z)`. -/
theorem cochainSum_identity {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (y z : G) :
    M.add (cochainSum FG M C y) (cochainSum FG M C z) =
      M.add (cochainSum FG M C (FG.op y z)) (M.nsmul FG.elems.length (C.f y z)) := by
  have hmap :
      FG.elems.map (fun x => M.add (C.f x y) (C.f (FG.op x y) z)) =
        FG.elems.map (fun x => M.add (C.f x (FG.op y z)) (C.f y z)) := by
    induction FG.elems with
    | nil => rfl
    | cons x xs ih => simp [C.cocycle_eq]
  have hsum :
      M.listSum (FG.elems.map (fun x => M.add (C.f x y) (C.f (FG.op x y) z))) =
        M.listSum (FG.elems.map (fun x => M.add (C.f x (FG.op y z)) (C.f y z))) :=
    congrArg M.listSum hmap
  rw [M.listSum_map_add, M.listSum_map_add] at hsum
  have htr : M.listSum (FG.elems.map (fun x => C.f (FG.op x y) z)) =
      M.listSum (FG.elems.map (fun x => C.f x z)) :=
    FG.sum_translate_right M (fun t => C.f t z) y
  rw [htr, M.listSum_map_const] at hsum
  exact hsum

/-- An endomorphism of `A` inverting multiplication by `r`. -/
structure GroupInvOfNat {A : Type u} (M : AbGroup A) (r : Nat) where
  inv : A → A
  map_zero : inv M.zero = M.zero
  map_add : ∀ a b, inv (M.add a b) = M.add (inv a) (inv b)
  inv_nsmul : ∀ a, inv (M.nsmul r a) = a

/-- Schur–Zassenhaus coboundary 1-cochain `h(y) = -r⁻¹ S(y)`. -/
def coboundary {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (I : GroupInvOfNat M FG.elems.length) (y : G) : A :=
  M.neg (I.inv (cochainSum FG M C y))

theorem coboundary_e {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (I : GroupInvOfNat M FG.elems.length) :
    coboundary FG M C I FG.e = M.zero := by
  unfold coboundary
  rw [cochainSum_e, I.map_zero, M.neg_zero]

/-- Exact coboundary splitting: `h(y) + h(z) + f(y, z) = h(y · z)`. -/
theorem schur_zassenhaus_coboundary_splits
    {G : Type u} {A : Type u}
    (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M)
    (I : GroupInvOfNat M FG.elems.length)
    (y z : G) :
    M.add (M.add (coboundary FG M C I y) (coboundary FG M C I z)) (C.f y z) =
      coboundary FG M C I (FG.op y z) := by
  have hid := cochainSum_identity FG M C y z
  have hinv := congrArg I.inv hid
  rw [I.map_add, I.map_add, I.inv_nsmul] at hinv
  unfold coboundary
  have hneg := congrArg M.neg hinv
  rw [M.neg_add, M.neg_add] at hneg
  -- hneg : (-I(S y)) + (-I(S z)) = (-I(S (y·z))) + (-(f y z))
  calc
    M.add (M.add (M.neg (I.inv (cochainSum FG M C y))) (M.neg (I.inv (cochainSum FG M C z)))) (C.f y z)
      = M.add (M.add (M.neg (I.inv (cochainSum FG M C (FG.op y z)))) (M.neg (C.f y z))) (C.f y z) := by
          rw [hneg]
    _ = M.add (M.neg (I.inv (cochainSum FG M C (FG.op y z)))) (M.add (M.neg (C.f y z)) (C.f y z)) :=
          M.add_assoc _ _ _
    _ = M.add (M.neg (I.inv (cochainSum FG M C (FG.op y z)))) M.zero := by
          rw [M.neg_add_cancel]
    _ = M.neg (I.inv (cochainSum FG M C (FG.op y z))) := M.add_zero _

/-- Schur–Zassenhaus section `s(x) = (x, h(x))`. -/
def sectionMap {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (I : GroupInvOfNat M FG.elems.length) (x : G) : G × A :=
  (x, coboundary FG M C I x)

/-- The section `s : G → G ×_f A` is an exact group homomorphism. -/
theorem sectionMap_homomorphism
    {G : Type u} {A : Type u}
    (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M)
    (I : GroupInvOfNat M FG.elems.length)
    (y z : G) :
    extOp FG M C (sectionMap FG M C I y) (sectionMap FG M C I z) =
      sectionMap FG M C I (FG.op y z) := by
  unfold extOp sectionMap
  rw [schur_zassenhaus_coboundary_splits FG M C I y z]

/-- Tautology on discrete-log targets `Q = [k] G`: `s([k] G) = [k]_Ext s(G)` holds identically
    for every scalar `k : Nat`, reducing the fiber relation to `h(Q) = h(Q)`. -/
theorem sectionMap_pow_tautology
    {G : Type u} {A : Type u}
    (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M)
    (I : GroupInvOfNat M FG.elems.length)
    (k : Nat) (g : G) :
    extPow FG M C k (sectionMap FG M C I g) =
      sectionMap FG M C I (gPow FG k g) := by
  induction k with
  | zero =>
    simp [extPow, gPow, sectionMap, coboundary_e]
  | succ k ih =>
    simp only [extPow, gPow]
    rw [ih, sectionMap_homomorphism]

/-! ## 3. Exponent-Annihilated Transfer Homomorphism (Anomalous `r = p` and MOV/Frey–Rück `r ∣ p ∓ 1`) -/

/-- When `m * |G|` annihilates `A` (`m = 1` for anomalous `r = p`, `m = (p ∓ 1) / r` for
    `k_emb ∈ {1, 2}`), `τ(y) = m • S(y)` is an exact group homomorphism `G → A`. -/
def transferMap {G : Type u} {A : Type u} (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M) (m : Nat) (y : G) : A :=
  M.nsmul m (cochainSum FG M C y)

theorem transferMap_homomorphism
    {G : Type u} {A : Type u}
    (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M)
    (m : Nat)
    (h_ann : ∀ a : A, M.nsmul (m * FG.elems.length) a = M.zero)
    (y z : G) :
    M.add (transferMap FG M C m y) (transferMap FG M C m z) =
      transferMap FG M C m (FG.op y z) := by
  unfold transferMap
  rw [← M.nsmul_add, cochainSum_identity FG M C y z, M.nsmul_add, ← M.mul_nsmul, h_ann, M.add_zero]

theorem transferMap_pow
    {G : Type u} {A : Type u}
    (FG : FinGroupEnum G) (M : AbGroup A)
    (C : TwoCocycle FG M)
    (m : Nat)
    (h_ann : ∀ a : A, M.nsmul (m * FG.elems.length) a = M.zero)
    (k : Nat) (g : G) :
    transferMap FG M C m (gPow FG k g) = M.nsmul k (transferMap FG M C m g) := by
  induction k with
  | zero =>
    unfold gPow transferMap
    rw [cochainSum_e, M.nsmul_zero_right]
    rfl
  | succ k ih =>
    simp only [gPow, AbGroup.nsmul]
    rw [← transferMap_homomorphism FG M C m h_ann g (gPow FG k g), ih]

/-! ## 4. Concrete Non-Vacuity Instantiation on Cyclic `Z / r Z` (`Fin r`) -/

theorem range_add_split (a b : Nat) :
    List.range (a + b) = List.range a ++ (List.range b).map (fun i => i + a) := by
  induction b with
  | zero =>
    simp [List.range_zero]
  | succ b ih =>
    rw [← Nat.add_assoc, List.range_succ, ih, List.range_succ, List.map_append, List.append_assoc]
    simp [Nat.add_comm]

def cyclicElems (r : Nat) (hr : 0 < r) : List (Fin r) :=
  (List.range r).map (fun n => ⟨n % r, Nat.mod_lt _ hr⟩)

theorem cyclicElems_translate_right {r : Nat} (hr : 0 < r) {A : Type u}
    (M : AbGroup A) (phi : Fin r → A) (y : Fin r) :
    M.listSum ((cyclicElems r hr).map (fun x => phi ⟨(x.val + y.val) % r, Nat.mod_lt _ hr⟩)) =
      M.listSum ((cyclicElems r hr).map phi) := by
  unfold cyclicElems
  rw [List.map_map, List.map_map]
  let fNat : Nat → A := fun n => phi ⟨n % r, Nat.mod_lt _ hr⟩
  have hlhs :
      (List.range r).map ((fun x : Fin r => phi ⟨(x.val + y.val) % r, Nat.mod_lt _ hr⟩) ∘
        (fun n => ⟨n % r, Nat.mod_lt _ hr⟩)) =
        (List.range r).map (fun n => fNat (n + y.val)) := by
    apply List.map_congr_left
    intro n _
    simp [Function.comp, fNat, Nat.mod_add_mod]
  have hrhs :
      (List.range r).map (phi ∘ (fun n => ⟨n % r, Nat.mod_lt _ hr⟩)) =
        (List.range r).map fNat := rfl
  rw [hlhs, hrhs]
  have hr1 : List.range r = List.range ((r - y.val) + y.val) :=
    congrArg List.range (by omega)
  have hr2 : List.range r = List.range (y.val + (r - y.val)) :=
    congrArg List.range (by omega)
  have h1 :
      (List.range r).map (fun n => fNat (n + y.val)) =
        ((List.range (r - y.val)).map (fun i => i + y.val)).map fNat ++
          (List.range y.val).map fNat := by
    rw [hr1, range_add_split (r - y.val) y.val, List.map_append]
    congr 1
    · rw [List.map_map]
      rfl
    · rw [List.map_map]
      apply List.map_congr_left
      intro i hi
      have hlt : i < y.val := List.mem_range.mp hi
      have hsum_eq : i + (r - y.val) + y.val = i + r := by omega
      simp [Function.comp, fNat, hsum_eq, Nat.add_mod_right]
  have h2 :
      (List.range r).map fNat =
        (List.range y.val).map fNat ++
          ((List.range (r - y.val)).map (fun i => i + y.val)).map fNat := by
    rw [hr2, range_add_split y.val (r - y.val), List.map_append]
  rw [h1, h2, M.listSum_append, M.listSum_append, M.add_comm]

/-- Concrete `FinGroupEnum (Fin r)` for cyclic group `Z / r Z` of positive order `r`. -/
def cyclicFinGroup (r : Nat) (hr : 0 < r) : FinGroupEnum (Fin r) where
  e := ⟨0, hr⟩
  op := fun x y => ⟨(x.val + y.val) % r, Nat.mod_lt _ hr⟩
  op_assoc := by
    intro x y z
    apply Fin.ext
    simp [Nat.add_assoc]
  e_op := by
    intro x
    apply Fin.ext
    simp [Nat.mod_eq_of_lt x.isLt]
  op_e := by
    intro x
    apply Fin.ext
    simp [Nat.mod_eq_of_lt x.isLt]
  elems := cyclicElems r hr
  sum_translate_right := fun M phi y => cyclicElems_translate_right hr M phi y

end GenJacCoboundary

#print axioms GenJacCoboundary.hasse_excludes_dvd_pred
#print axioms GenJacCoboundary.hasse_excludes_dvd_succ
#print axioms GenJacCoboundary.hasse_int_excludes_dvd_pred_and_succ
#print axioms GenJacCoboundary.schur_zassenhaus_coboundary_splits
#print axioms GenJacCoboundary.sectionMap_homomorphism
#print axioms GenJacCoboundary.sectionMap_pow_tautology
#print axioms GenJacCoboundary.transferMap_homomorphism
#print axioms GenJacCoboundary.transferMap_pow
#print axioms GenJacCoboundary.cyclicFinGroup
