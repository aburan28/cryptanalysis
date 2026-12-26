/-
  Wave 54A (PRIME-SMOOTH-TWIST-COUPLING-20261225)
  Zero-dependency Core Lean 4 (v4.34.1) formalization of:
    1. Exact Frobenius +1 / -1 eigenspace splitting in odd-order / 2-torsion-free abelian groups
       with an additive involution pi (pi^2 = id).
    2. Exact mixed-sum exclusion (P in E^+, R in E^- \ {0} => P + R notin E^+).
    3. Exact List linear-relation decoupling in E^+ (+) E^-:
       sum c_i (P_i + R_i) = 0 <-> (sum c_i P_i = 0) /\ (sum c_i R_i = 0).
    4. Exact F_{p^2} = F_p[sqrt(d)] conjugation and mixed-sum x-coordinate non-rationality.
    5. Exact Semaev S_3 polynomial discriminant identity
       Delta_u(S_3(x_1, x_2, u)) = 16 * f(x_1) * f(x_2)
       and quadratic-non-residue root impossibility over F_p.
    6. Exact shared Lattes doubling L_2(x) numerator invariance under quadratic twist.
    7. Exact coprimality gcd(N, #E^d) = 1 for prime N > 2 and Hom(E^d, E) = {0}.
-/

namespace SmoothTwistCoupling

-- ============================================================================
-- Section 1: Abelian Groups, Odd Order -> 2-Torsion-Free, and Involution pi
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_left_neg : ∀ a, add (neg a) a = zero

namespace AbGroup

variable {G : Type} (A : AbGroup G)

def sub (a b : G) : G := A.add a (A.neg b)

def nsmul : Nat → G → G
  | 0, _ => A.zero
  | n + 1, x => A.add (nsmul n x) x

def zsmul : Int → G → G
  | Int.ofNat n, x => A.nsmul n x
  | Int.negSucc n, x => A.neg (A.nsmul (n + 1) x)

theorem add_zero (a : G) : A.add a A.zero = a := by
  rw [A.add_comm, A.zero_add]

theorem add_right_neg (a : G) : A.add a (A.neg a) = A.zero := by
  rw [A.add_comm, A.add_left_neg]

theorem add_left_cancel {a b c : G} (h : A.add a b = A.add a c) : b = c := by
  have h1 := congrArg (A.add (A.neg a)) h
  rw [← A.add_assoc, ← A.add_assoc, A.add_left_neg, A.zero_add, A.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : A.add a c = A.add b c) : a = b := by
  rw [A.add_comm a c, A.add_comm b c] at h
  exact A.add_left_cancel h

theorem neg_zero : A.neg A.zero = A.zero := by
  have h : A.add (A.neg A.zero) A.zero = A.add A.zero A.zero := by
    rw [A.add_left_neg, A.zero_add]
  exact A.add_right_cancel h

theorem neg_neg (a : G) : A.neg (A.neg a) = a := by
  have h : A.add (A.neg (A.neg a)) (A.neg a) = A.add a (A.neg a) := by
    rw [A.add_left_neg, A.add_right_neg]
  exact A.add_right_cancel h

theorem neg_add (a b : G) : A.neg (A.add a b) = A.add (A.neg a) (A.neg b) := by
  have h : A.add (A.neg (A.add a b)) (A.add a b) =
           A.add (A.add (A.neg a) (A.neg b)) (A.add a b) := by
    rw [A.add_left_neg]
    calc A.zero
      _ = A.add A.zero A.zero := (A.zero_add A.zero).symm
      _ = A.add (A.add (A.neg a) a) (A.add (A.neg b) b) := by
            rw [A.add_left_neg, A.add_left_neg]
      _ = A.add (A.add (A.neg a) (A.neg b)) (A.add a b) := by
            rw [A.add_assoc, ← A.add_assoc a, A.add_comm a (A.neg b), A.add_assoc, ← A.add_assoc]
  exact A.add_right_cancel h

theorem sub_self (a : G) : A.sub a a = A.zero :=
  A.add_right_neg a

theorem eq_of_sub_eq_zero {a b : G} (h : A.sub a b = A.zero) : a = b := by
  have h1 : A.add (A.sub a b) b = A.add A.zero b := congrArg (fun z => A.add z b) h
  unfold sub at h1
  rw [A.add_assoc, A.add_left_neg, A.add_zero, A.zero_add] at h1
  exact h1

theorem sub_eq_zero_iff (a b : G) : A.sub a b = A.zero ↔ a = b := by
  constructor
  · exact A.eq_of_sub_eq_zero
  · intro h; subst h; exact A.sub_self a

theorem nsmul_zero (n : Nat) : A.nsmul n A.zero = A.zero := by
  induction n with
  | zero => rfl
  | succ k ih =>
    simp [nsmul, ih, A.zero_add]

theorem nsmul_add (n : Nat) (x y : G) :
    A.nsmul n (A.add x y) = A.add (A.nsmul n x) (A.nsmul n y) := by
  induction n with
  | zero => simp [nsmul, A.zero_add]
  | succ k ih =>
    simp only [nsmul, ih]
    rw [A.add_assoc, ← A.add_assoc (A.nsmul k y) x y, A.add_comm (A.nsmul k y) x,
        A.add_assoc x (A.nsmul k y) y, ← A.add_assoc]

theorem nsmul_add_nat (m n : Nat) (x : G) :
    A.nsmul (m + n) x = A.add (A.nsmul m x) (A.nsmul n x) := by
  induction n with
  | zero => simp [nsmul, A.add_zero]
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [nsmul, ih, A.add_assoc]

theorem nsmul_mul (m n : Nat) (x : G) :
    A.nsmul (m * n) x = A.nsmul m (A.nsmul n x) := by
  induction m with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.succ_mul, A.nsmul_add_nat, ih]
    rfl

theorem nsmul_neg (n : Nat) (x : G) : A.nsmul n (A.neg x) = A.neg (A.nsmul n x) := by
  induction n with
  | zero => simp [nsmul, A.neg_zero]
  | succ k ih =>
    simp only [nsmul, ih, A.neg_add]

theorem nsmul_two (x : G) : A.nsmul 2 x = A.add x x := by
  simp [nsmul, A.zero_add]

theorem zsmul_add (c : Int) (x y : G) :
    A.zsmul c (A.add x y) = A.add (A.zsmul c x) (A.zsmul c y) := by
  cases c with
  | ofNat n => exact A.nsmul_add n x y
  | negSucc n =>
    simp only [zsmul, A.nsmul_add, A.neg_add]

theorem zsmul_neg (c : Int) (x : G) :
    A.zsmul c (A.neg x) = A.neg (A.zsmul c x) := by
  cases c with
  | ofNat n => exact A.nsmul_neg n x
  | negSucc n =>
    simp only [zsmul, A.nsmul_neg, A.neg_neg]

/-- An abelian group with no nonzero 2-torsion. -/
def TwoTorsionFree : Prop := ∀ x : G, A.add x x = A.zero → x = A.zero

/-- Every odd-exponent abelian group (in particular odd-order E(F_{p^2})) is 2-torsion-free. -/
theorem odd_exponent_two_torsion_free (k : Nat) (hexp : ∀ x : G, A.nsmul (2 * k + 1) x = A.zero) :
    A.TwoTorsionFree := by
  intro x hx
  have h2k : A.nsmul (2 * k) x = A.zero := by
    rw [Nat.mul_comm, A.nsmul_mul, A.nsmul_two, hx, A.nsmul_zero]
  have h1 := hexp x
  rw [A.nsmul_add_nat, h2k, A.zero_add] at h1
  simpa [nsmul, A.zero_add] using h1

end AbGroup

-- ============================================================================
-- Section 2: Additive Involution (Frobenius pi) & Exact +/-1 Eigenspace Splitting
-- ============================================================================

structure AbInvGroup (G : Type) extends AbGroup G where
  pi : G → G
  pi_add : ∀ x y, pi (add x y) = add (pi x) (pi y)
  pi_inv : ∀ x, pi (pi x) = x

namespace AbInvGroup

variable {G : Type} (E : AbInvGroup G)

def EPlus (x : G) : Prop := E.pi x = x
def EMinus (x : G) : Prop := E.pi x = E.neg x

theorem pi_zero : E.pi E.zero = E.zero := by
  have h : E.add (E.pi E.zero) (E.pi E.zero) = E.add (E.pi E.zero) E.zero := by
    rw [← E.pi_add, E.zero_add, E.toAbGroup.add_zero]
  exact E.toAbGroup.add_left_cancel h

theorem pi_neg (x : G) : E.pi (E.neg x) = E.neg (E.pi x) := by
  have h : E.add (E.pi (E.neg x)) (E.pi x) = E.add (E.neg (E.pi x)) (E.pi x) := by
    rw [← E.pi_add, E.add_left_neg, E.pi_zero, E.add_left_neg]
  exact E.toAbGroup.add_right_cancel h

theorem pi_sub (x y : G) : E.pi (E.toAbGroup.sub x y) = E.toAbGroup.sub (E.pi x) (E.pi y) := by
  unfold AbGroup.sub
  rw [E.pi_add, E.pi_neg]

theorem pi_nsmul (n : Nat) (x : G) : E.pi (E.toAbGroup.nsmul n x) = E.toAbGroup.nsmul n (E.pi x) := by
  induction n with
  | zero => exact E.pi_zero
  | succ k ih =>
    simp only [AbGroup.nsmul, E.pi_add, ih]

theorem pi_zsmul (c : Int) (x : G) : E.pi (E.toAbGroup.zsmul c x) = E.toAbGroup.zsmul c (E.pi x) := by
  cases c with
  | ofNat n => exact E.pi_nsmul n x
  | negSucc n =>
    simp only [AbGroup.zsmul, E.pi_neg, E.pi_nsmul]

theorem zero_mem_plus : E.EPlus E.zero := E.pi_zero

theorem zero_mem_minus : E.EMinus E.zero := by
  unfold EMinus
  rw [E.pi_zero, E.toAbGroup.neg_zero]

theorem add_mem_plus {x y : G} (hx : E.EPlus x) (hy : E.EPlus y) : E.EPlus (E.add x y) := by
  unfold EPlus at *
  rw [E.pi_add, hx, hy]

theorem add_mem_minus {x y : G} (hx : E.EMinus x) (hy : E.EMinus y) : E.EMinus (E.add x y) := by
  unfold EMinus at *
  rw [E.pi_add, hx, hy, E.toAbGroup.neg_add]

theorem neg_mem_plus {x : G} (hx : E.EPlus x) : E.EPlus (E.neg x) := by
  unfold EPlus at *
  rw [E.pi_neg, hx]

theorem neg_mem_minus {x : G} (hx : E.EMinus x) : E.EMinus (E.neg x) := by
  unfold EMinus at *
  rw [E.pi_neg, hx]

theorem zsmul_mem_plus (c : Int) {x : G} (hx : E.EPlus x) : E.EPlus (E.toAbGroup.zsmul c x) := by
  unfold EPlus at *
  rw [E.pi_zsmul, hx]

theorem zsmul_mem_minus (c : Int) {x : G} (hx : E.EMinus x) : E.EMinus (E.toAbGroup.zsmul c x) := by
  unfold EMinus at *
  rw [E.pi_zsmul, hx, E.toAbGroup.zsmul_neg]

/-- Exact Frobenius +1 projection: pi(x + pi x) = +(x + pi x). -/
theorem symm_mem_plus (x : G) : E.EPlus (E.add x (E.pi x)) := by
  unfold EPlus
  rw [E.pi_add, E.pi_inv, E.add_comm]

/-- Exact Frobenius -1 projection: pi(x - pi x) = -(x - pi x). -/
theorem antisymm_mem_minus (x : G) : E.EMinus (E.toAbGroup.sub x (E.pi x)) := by
  unfold EMinus AbGroup.sub
  rw [E.pi_add, E.pi_neg, E.pi_inv, E.toAbGroup.neg_add, E.toAbGroup.neg_neg, E.add_comm]

/-- Exact doubling eigenspace splitting: [2]x = (x + pi x) + (x - pi x). -/
theorem doubling_eigenspace_split (x : G) :
    E.add x x = E.add (E.add x (E.pi x)) (E.toAbGroup.sub x (E.pi x)) := by
  unfold AbGroup.sub
  rw [E.add_assoc, ← E.add_assoc (E.pi x) x (E.neg (E.pi x)), E.add_comm (E.pi x) x,
      E.add_assoc x (E.pi x) (E.neg (E.pi x)), E.toAbGroup.add_right_neg, E.toAbGroup.add_zero]

/-- On a mixed sum S = P + R (P in E^+, R in E^-), pi(S) + S = [2]P. -/
theorem mixed_sum_plus_proj {p r : G} (hp : E.EPlus p) (hr : E.EMinus r) :
    E.add (E.pi (E.add p r)) (E.add p r) = E.add p p := by
  rw [E.pi_add, hp, hr]
  rw [E.add_assoc, ← E.add_assoc (E.neg r) p r, E.add_comm (E.neg r) p,
      E.add_assoc p (E.neg r) r, E.add_left_neg, E.toAbGroup.add_zero]

/-- On a mixed sum S = P + R (P in E^+, R in E^-), S - pi(S) = [2]R. -/
theorem mixed_sum_minus_proj {p r : G} (hp : E.EPlus p) (hr : E.EMinus r) :
    E.toAbGroup.sub (E.add p r) (E.pi (E.add p r)) = E.add r r := by
  unfold AbGroup.sub
  rw [E.pi_add, hp, hr, E.toAbGroup.neg_add, E.toAbGroup.neg_neg]
  rw [E.add_assoc, ← E.add_assoc r (E.neg p) r, E.add_comm r (E.neg p),
      E.add_assoc (E.neg p) r r, ← E.add_assoc p (E.neg p) (E.add r r),
      E.toAbGroup.add_right_neg, E.zero_add]

/-- In any 2-torsion-free (odd-order) group, E^+ cap E^- = {0}. -/
theorem eigenspace_inter_trivial (htf : E.toAbGroup.TwoTorsionFree) {x : G}
    (hp : E.EPlus x) (hm : E.EMinus x) : x = E.zero := by
  have h1 : x = E.neg x := hp.symm.trans hm
  have h2 : E.add x x = E.zero := by
    calc E.add x x = E.add x (E.neg x) := congrArg (E.add x) h1
    _ = E.zero := E.toAbGroup.add_right_neg x
  exact htf x h2

/-- Unique direct-sum decomposition in E^+ (+) E^-. -/
theorem direct_sum_unique (htf : E.toAbGroup.TwoTorsionFree) {p1 p2 r1 r2 : G}
    (hp1 : E.EPlus p1) (hp2 : E.EPlus p2) (hr1 : E.EMinus r1) (hr2 : E.EMinus r2)
    (heq : E.add p1 r1 = E.add p2 r2) : p1 = p2 ∧ r1 = r2 := by
  have hsub : E.toAbGroup.sub p1 p2 = E.toAbGroup.sub r2 r1 := by
    apply E.toAbGroup.eq_of_sub_eq_zero
    unfold AbGroup.sub
    rw [E.toAbGroup.neg_add, E.toAbGroup.neg_neg]
    calc E.add (E.add p1 (E.neg p2)) (E.add (E.neg r2) r1)
      _ = E.add (E.add p1 r1) (E.add (E.neg p2) (E.neg r2)) := by
            rw [E.add_assoc, ← E.add_assoc (E.neg p2) (E.neg r2) r1,
                E.add_comm (E.add (E.neg p2) (E.neg r2)) r1, ← E.add_assoc]
      _ = E.add (E.add p2 r2) (E.neg (E.add p2 r2)) := by
            rw [heq, E.toAbGroup.neg_add]
      _ = E.zero := E.toAbGroup.add_right_neg _
  have h_plus : E.EPlus (E.toAbGroup.sub p1 p2) := E.add_mem_plus hp1 (E.neg_mem_plus hp2)
  have h_minus : E.EMinus (E.toAbGroup.sub p1 p2) := by
    rw [hsub]
    exact E.add_mem_minus hr2 (E.neg_mem_minus hr1)
  have h0 : E.toAbGroup.sub p1 p2 = E.zero := E.eigenspace_inter_trivial htf h_plus h_minus
  have hp_eq : p1 = p2 := (E.toAbGroup.sub_eq_zero_iff p1 p2).mp h0
  rw [h0] at hsub
  have hr_eq : r2 = r1 := (E.toAbGroup.sub_eq_zero_iff r2 r1).mp hsub.symm
  exact ⟨hp_eq, hr_eq.symm⟩

/-- Exact mixed-sum exclusion (Curve side): P in E^+, R in E^- \ {0} => P + R notin E^+. -/
theorem mixed_sum_not_in_plus (htf : E.toAbGroup.TwoTorsionFree) {p r : G}
    (hp : E.EPlus p) (hr : E.EMinus r) (hr0 : r ≠ E.zero) : ¬ E.EPlus (E.add p r) := by
  intro hpr
  have h1 : E.add p r = E.add (E.add p r) E.zero := (E.toAbGroup.add_zero _).symm
  have ⟨_, hr_zero⟩ := E.direct_sum_unique htf hp hpr hr E.zero_mem_minus h1
  exact hr0 hr_zero

/-- Exact mixed-sum exclusion (Twist side): P in E^+ \ {0}, R in E^- => P + R notin E^-. -/
theorem mixed_sum_not_in_minus (htf : E.toAbGroup.TwoTorsionFree) {p r : G}
    (hp : E.EPlus p) (hp0 : p ≠ E.zero) (hr : E.EMinus r) : ¬ E.EMinus (E.add p r) := by
  intro hpr
  have h1 : E.add p r = E.add E.zero (E.add p r) := (E.zero_add _).symm
  have ⟨hp_zero, _⟩ := E.direct_sum_unique htf hp E.zero_mem_plus hr hpr h1
  exact hp0 hp_zero

/-- Neither subgroup contains any nontrivial mixed sum P + R. -/
theorem mixed_sum_not_in_union (htf : E.toAbGroup.TwoTorsionFree) {p r : G}
    (hp : E.EPlus p) (hp0 : p ≠ E.zero) (hr : E.EMinus r) (hr0 : r ≠ E.zero) :
    ¬ E.EPlus (E.add p r) ∧ ¬ E.EMinus (E.add p r) :=
  ⟨E.mixed_sum_not_in_plus htf hp hr hr0, E.mixed_sum_not_in_minus htf hp hp0 hr⟩

-- ============================================================================
-- Section 3: Exact Linear-Relation Decoupling over Lists
-- ============================================================================

def linComb (E : AbInvGroup G) : List Int → List G → G
  | [], _ => E.zero
  | _, [] => E.zero
  | c :: cs, x :: xs => E.add (E.toAbGroup.zsmul c x) (linComb E cs xs)

def zipAdd (E : AbInvGroup G) : List G → List G → List G
  | [], _ => []
  | _, [] => []
  | x :: xs, y :: ys => E.add x y :: zipAdd E xs ys

theorem pi_linComb (cs : List Int) (xs : List G) :
    E.pi (E.linComb cs xs) = E.linComb cs (xs.map E.pi) := by
  induction cs generalizing xs with
  | nil => simp [linComb, E.pi_zero]
  | cons c cs ih =>
    cases xs with
    | nil => simp [linComb, E.pi_zero]
    | cons x xs =>
      simp only [linComb, List.map, E.pi_add, E.pi_zsmul, ih]

theorem linComb_zipAdd (cs : List Int) (xs ys : List G) (hlen : xs.length = ys.length) :
    E.linComb cs (E.zipAdd xs ys) = E.add (E.linComb cs xs) (E.linComb cs ys) := by
  induction cs generalizing xs ys with
  | nil => simp [linComb, E.zero_add]
  | cons c cs ih =>
    cases xs with
    | nil =>
      cases ys with
      | nil => simp [linComb, zipAdd, E.zero_add]
      | cons _ _ => simp at hlen
    | cons x xs =>
      cases ys with
      | nil => simp at hlen
      | cons y ys =>
        simp only [List.length_cons, Nat.succ.injEq] at hlen
        simp only [zipAdd, linComb, E.toAbGroup.zsmul_add, ih xs ys hlen]
        rw [E.add_assoc, ← E.add_assoc (E.toAbGroup.zsmul c y) (E.linComb cs xs),
            E.add_comm (E.toAbGroup.zsmul c y) (E.linComb cs xs),
            E.add_assoc (E.linComb cs xs), ← E.add_assoc]

theorem linComb_mem_plus (cs : List Int) (ps : List G) (h : ∀ p ∈ ps, E.EPlus p) :
    E.EPlus (E.linComb cs ps) := by
  induction cs generalizing ps with
  | nil => exact E.zero_mem_plus
  | cons c cs ih =>
    cases ps with
    | nil => exact E.zero_mem_plus
    | cons p ps =>
      simp only [linComb]
      apply E.add_mem_plus
      · exact E.zsmul_mem_plus c (h p (List.Mem.head ps))
      · exact ih ps (fun q hq => h q (List.Mem.tail p hq))

theorem linComb_mem_minus (cs : List Int) (rs : List G) (h : ∀ r ∈ rs, E.EMinus r) :
    E.EMinus (E.linComb cs rs) := by
  induction cs generalizing rs with
  | nil => exact E.zero_mem_minus
  | cons c cs ih =>
    cases rs with
    | nil => exact E.zero_mem_minus
    | cons r rs =>
      simp only [linComb]
      apply E.add_mem_minus
      · exact E.zsmul_mem_minus c (h r (List.Mem.head rs))
      · exact ih rs (fun q hq => h q (List.Mem.tail r hq))

/-- Exact relation decoupling: sum c_i (P_i + R_i) = 0 iff sum c_i P_i = 0 AND sum c_i R_i = 0. -/
theorem mixed_relation_iff_independent (htf : E.toAbGroup.TwoTorsionFree)
    (cs : List Int) (ps rs : List G) (hlen : ps.length = rs.length)
    (hp : ∀ p ∈ ps, E.EPlus p) (hr : ∀ r ∈ rs, E.EMinus r) :
    E.linComb cs (E.zipAdd ps rs) = E.zero ↔
      E.linComb cs ps = E.zero ∧ E.linComb cs rs = E.zero := by
  rw [E.linComb_zipAdd cs ps rs hlen]
  constructor
  · intro hsum
    have h0 : E.add (E.linComb cs ps) (E.linComb cs rs) = E.add E.zero E.zero := by
      rw [hsum, E.zero_add]
    exact E.direct_sum_unique htf
      (E.linComb_mem_plus cs ps hp) E.zero_mem_plus
      (E.linComb_mem_minus cs rs hr) E.zero_mem_minus h0
  · rintro ⟨h1, h2⟩
    rw [h1, h2, E.zero_add]

/-- Any E^- twist relation sum c_i R_i = 0 collapses sum c_i (P_i + R_i) to sum c_i P_i,
    imposing ZERO algebraic constraint on E^+ points. -/
theorem twist_relation_imposes_zero_curve_constraint
    (cs : List Int) (ps rs : List G) (hlen : ps.length = rs.length)
    (hrel : E.linComb cs rs = E.zero) :
    E.linComb cs (E.zipAdd ps rs) = E.linComb cs ps := by
  rw [E.linComb_zipAdd cs ps rs hlen, hrel, E.toAbGroup.add_zero]

end AbInvGroup

-- ============================================================================
-- Section 4: Quadratic Extension F_{p^2} = F_p[sqrt(d)] & Mixed-Sum Slope Im
-- ============================================================================

structure QuadExt where
  re : Int
  im : Int
  deriving DecidableEq

namespace QuadExt

def conj (z : QuadExt) : QuadExt := ⟨z.re, -z.im⟩
def qadd (x y : QuadExt) : QuadExt := ⟨x.re + y.re, x.im + y.im⟩
def qmul (d : Int) (x y : QuadExt) : QuadExt :=
  ⟨x.re * y.re + d * x.im * y.im, x.re * y.im + x.im * y.re⟩
def qnorm (d : Int) (x : QuadExt) : Int := x.re * x.re - d * x.im * x.im

theorem conj_conj (z : QuadExt) : conj (conj z) = z := by
  cases z with | mk a b => simp [conj]

theorem conj_add (x y : QuadExt) : conj (qadd x y) = qadd (conj x) (conj y) := by
  cases x with | mk a b =>
  cases y with | mk c e =>
    simp [conj, qadd]
    omega

theorem conj_mul (d : Int) (x y : QuadExt) :
    conj (qmul d x y) = qmul d (conj x) (conj y) := by
  cases x with | mk a b =>
  cases y with | mk c e =>
    simp [conj, qmul]
    grind

theorem mul_conj_eq_norm (d : Int) (x : QuadExt) :
    qmul d x (conj x) = ⟨qnorm d x, 0⟩ := by
  cases x with | mk a b =>
    simp [qmul, conj, qnorm]
    grind

theorem fixed_by_conj_iff_im_zero (z : QuadExt) : conj z = z ↔ z.im = 0 := by
  cases z with | mk a b =>
    simp [conj]
    omega

/-- Exact numerator of lambda^2 for slope lambda = (-y_P + y'_R * sqrt(d)) / (x_R - x_P):
    (-y_P + y'_R * sqrt(d))^2 = (y_P^2 + d * y'_R^2) - (2 * y_P * y'_R) * sqrt(d). -/
theorem mixed_slope_sq_im (d yP yR : Int) :
    (qmul d ⟨-yP, yR⟩ ⟨-yP, yR⟩).im = -(2 * yP * yR) := by
  simp only [qmul]
  grind

/-- If p does not divide 2 * y_P * y'_R, the sqrt(d)-component of x(P + R) is nonzero mod p. -/
theorem mixed_slope_sq_im_not_dvd (p d yP yR : Int) (hnd : ¬ (p ∣ 2 * yP * yR)) :
    ¬ (p ∣ (qmul d ⟨-yP, yR⟩ ⟨-yP, yR⟩).im) := by
  rw [mixed_slope_sq_im]
  intro hdvd
  exact hnd (Int.dvd_neg.mp hdvd)

end QuadExt

-- ============================================================================
-- Section 5: Shared Semaev S_3 Discriminant Identity & Cold S_3 Impossibility
-- ============================================================================

def curveRhs (A B x : Int) : Int := x * x * x + A * x + B

def s3_c2 (x1 x2 : Int) : Int := (x1 - x2) * (x1 - x2)

def s3_c1 (A B x1 x2 : Int) : Int :=
  -(2 * ((x1 + x2) * (x1 * x2 + A) + 2 * B))

def s3_c0 (A B x1 x2 : Int) : Int :=
  (x1 * x2 - A) * (x1 * x2 - A) - 4 * B * (x1 + x2)

def s3_poly (A B x1 x2 u : Int) : Int :=
  s3_c2 x1 x2 * (u * u) + s3_c1 A B x1 x2 * u + s3_c0 A B x1 x2

/-- Exact algebraic identity over Z:
    Delta_u(S_3(x_1, x_2, u)) = c_1^2 - 4 c_2 c_0 = 16 * f(x_1) * f(x_2). -/
theorem s3_discriminant_identity (A B x1 x2 : Int) :
    s3_c1 A B x1 x2 * s3_c1 A B x1 x2 - 4 * s3_c2 x1 x2 * s3_c0 A B x1 x2 =
      16 * curveRhs A B x1 * curveRhs A B x2 := by
  unfold s3_c1 s3_c2 s3_c0 curveRhs
  grind

/-- Completing the square for S_3(x_1, x_2, u):
    4 * c_2 * S_3(x_1, x_2, u) = (2 * c_2 * u + c_1)^2 - 16 * f(x_1) * f(x_2). -/
theorem s3_complete_square (A B x1 x2 u : Int) :
    4 * s3_c2 x1 x2 * s3_poly A B x1 x2 u =
      (2 * s3_c2 x1 x2 * u + s3_c1 A B x1 x2) * (2 * s3_c2 x1 x2 * u + s3_c1 A B x1 x2) -
        16 * curveRhs A B x1 * curveRhs A B x2 := by
  unfold s3_poly s3_c2 s3_c1 s3_c0 curveRhs
  grind

/-- Any integer root u of S_3(x_1, x_2, u) = 0 mod p forces 16 * f(x_1) * f(x_2) to be a square mod p! -/
theorem s3_root_implies_disc_is_square_mod (p A B x1 x2 u : Int)
    (hroot : p ∣ s3_poly A B x1 x2 u) :
    ∃ w : Int, p ∣ (w * w - 16 * curveRhs A B x1 * curveRhs A B x2) := by
  refine ⟨2 * s3_c2 x1 x2 * u + s3_c1 A B x1 x2, ?_⟩
  rw [← s3_complete_square A B x1 x2 u]
  exact Int.dvd_mul_of_dvd_right hroot

/-- Product of a quadratic residue and a non-residue is a non-residue when the QR is invertible mod p. -/
theorem mul_qr_qnr_is_qnr (p a b inv_y : Int)
    (hy : ∃ y : Int, p ∣ (y * y - a) ∧ p ∣ (y * inv_y - 1))
    (hb : ∀ z : Int, ¬ (p ∣ (z * z - b))) :
    ∀ w : Int, ¬ (p ∣ (w * w - a * b)) := by
  rcases hy with ⟨y, hy_sq, hy_inv⟩
  intro w hw
  apply hb (w * inv_y)
  have h1 : p ∣ (inv_y * inv_y * (w * w - a * b)) := Int.dvd_mul_of_dvd_right hw
  have h2 : p ∣ (inv_y * inv_y * b * (y * y - a)) := Int.dvd_mul_of_dvd_right hy_sq
  have h3 : p ∣ (b * ((y * inv_y + 1) * (y * inv_y - 1))) :=
    Int.dvd_mul_of_dvd_right (Int.dvd_mul_of_dvd_right hy_inv)
  have hid :
      (w * inv_y) * (w * inv_y) - b =
        inv_y * inv_y * (w * w - a * b) -
        inv_y * inv_y * b * (y * y - a) +
        b * ((y * inv_y + 1) * (y * inv_y - 1)) := by
    grind
  rw [hid]
  exact Int.dvd_add (Int.dvd_sub h1 h2) h3

/-- Cold Shared-S_3 Impossibility Theorem:
    When x_1 in x(E(F_p)) (4*f(x_1) has invertible sqrt 4*y_1 mod p) and x_2 in x(E^d(F_p))
    (f(x_2) is a quadratic non-residue mod p), S_3(x_1, x_2, u) = 0 has ZERO solutions u in F_p! -/
theorem s3_mixed_no_fp_root (p A B x1 x2 inv_4y1 : Int)
    (h_on_e : ∃ y1 : Int, p ∣ (y1 * y1 - curveRhs A B x1) ∧ p ∣ (4 * y1 * inv_4y1 - 1))
    (h_on_ed : ∀ z : Int, ¬ (p ∣ (z * z - curveRhs A B x2))) :
    ∀ u : Int, ¬ (p ∣ s3_poly A B x1 x2 u) := by
  intro u hroot
  rcases s3_root_implies_disc_is_square_mod p A B x1 x2 u hroot with ⟨w, hw⟩
  rcases h_on_e with ⟨y1, hy1_sq, hy1_inv⟩
  have h16_sq : p ∣ ((4 * y1) * (4 * y1) - 16 * curveRhs A B x1) := by
    have : (4 * y1) * (4 * y1) - 16 * curveRhs A B x1 = 16 * (y1 * y1 - curveRhs A B x1) := by
      grind
    rw [this]
    exact Int.dvd_mul_of_dvd_right hy1_sq
  exact mul_qr_qnr_is_qnr p (16 * curveRhs A B x1) (curveRhs A B x2) inv_4y1
    ⟨4 * y1, h16_sq, hy1_inv⟩ h_on_ed w hw

-- ============================================================================
-- Section 6: Shared Lattes Doubling L_2(x) Numerator Twist Invariance
-- ============================================================================

def lattes_num (A B x : Int) : Int := x * x * x * x - 2 * A * x * x - 8 * B * x + A * A

/-- Exact polynomial identity showing the unscaled twist doubling formula
    (3x^2 + A)^2 / (4 d y'^2) - 2x with d y'^2 = f(x) equals L_2(x) identically! -/
theorem lattes_l2_twist_invariance (A B x : Int) :
    (3 * x * x + A) * (3 * x * x + A) - 8 * x * curveRhs A B x = lattes_num A B x := by
  unfold curveRhs lattes_num
  grind

-- ============================================================================
-- Section 7: Exact Coprimality gcd(N, #E^d) = 1 and Hom(E^d, E) = {0}
-- ============================================================================

def IsPrimeNat (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

theorem prime_coprime_of_not_dvd {n m : Nat} (hn : IsPrimeNat n) (hnd : ¬ (n ∣ m)) :
    Nat.gcd n m = 1 := by
  have hd : Nat.gcd n m ∣ n := Nat.gcd_dvd_left n m
  rcases hn.2 (Nat.gcd n m) hd with h1 | h2
  · exact h1
  · exfalso
    apply hnd
    rw [← h2]
    exact Nat.gcd_dvd_right n m

/-- If N is prime and 0 < M < 2*N with M != N (which holds for every prime-order curve
    and its twist M = 2p + 2 - N whenever p >= 17 by Hasse's bound |M - N| <= 4*sqrt(p) < N),
    then gcd(N, M) = 1. -/
theorem prime_order_twist_coprime {n m : Nat} (hn : IsPrimeNat n)
    (hm_pos : 0 < m) (hm_lt : m < 2 * n) (hne : m ≠ n) :
    Nat.gcd n m = 1 := by
  apply prime_coprime_of_not_dvd hn
  rintro ⟨k, hk⟩
  cases k with
  | zero => omega
  | succ k' =>
    cases k' with
    | zero => omega
    | succ k'' =>
      have hge : n * (k'' + 1 + 1) ≥ 2 * n := by
        have h1 : k'' + 1 + 1 ≥ 2 := by omega
        calc n * (k'' + 1 + 1) ≥ n * 2 := Nat.mul_le_mul_left n h1
        _ = 2 * n := Nat.mul_comm n 2
      omega

/-- Exact twist parity: if p is odd and N is odd and M + N = 2*p + 2, then M is odd. -/
theorem twist_order_odd {p n m : Nat} (hn_odd : n % 2 = 1) (hsum : m + n = 2 * p + 2) :
    m % 2 = 1 := by
  omega

/-- Product of two odd orders (#E(F_{p^2}) = N * M) is odd. -/
theorem fp2_order_odd {n m : Nat} (hn : n % 2 = 1) (hm : m % 2 = 1) :
    (n * m) % 2 = 1 := by
  rw [Nat.mul_mod, hn, hm]

/-- Structure of a group homomorphism between AbGroups. -/
structure AbHom {H K : Type} (AH : AbGroup H) (AK : AbGroup K) where
  toFun : H → K
  map_add : ∀ x y, toFun (AH.add x y) = AK.add (toFun x) (toFun y)

namespace AbHom

variable {H K : Type} {AH : AbGroup H} {AK : AbGroup K}

theorem map_zero (f : AbHom AH AK) : f.toFun AH.zero = AK.zero := by
  have h : AK.add (f.toFun AH.zero) (f.toFun AH.zero) = AK.add (f.toFun AH.zero) AK.zero := by
    rw [← f.map_add, AH.zero_add, AK.add_zero]
  exact AK.add_left_cancel h

theorem map_nsmul (f : AbHom AH AK) (n : Nat) (x : H) :
    f.toFun (AH.nsmul n x) = AK.nsmul n (f.toFun x) := by
  induction n with
  | zero => exact f.map_zero
  | succ k ih =>
    simp only [AbGroup.nsmul, f.map_add, ih]

end AbHom

/-- Bezout's identity for Nat.gcd in integer form (pure core Lean 4). -/
theorem gcd_bezout_nat (a b : Nat) :
    ∃ u v : Int, u * (a : Int) + v * (b : Int) = (Nat.gcd a b : Int) := by
  induction b using Nat.strongRecOn generalizing a with
  | ind b ih =>
    cases b with
    | zero =>
      refine ⟨1, 0, ?_⟩
      simp
    | succ b' =>
      have hlt : a % (b' + 1) < b' + 1 := Nat.mod_lt a (Nat.succ_pos b')
      rcases ih (a % (b' + 1)) hlt (b' + 1) with ⟨u', v', huv⟩
      have hgcd : Nat.gcd (b' + 1) (a % (b' + 1)) = Nat.gcd a (b' + 1) := by
        rw [Nat.gcd_comm a (b' + 1), Nat.gcd_rec (b' + 1) a, Nat.gcd_comm]
      rw [hgcd] at huv
      have hdiv : (a % (b' + 1) : Int) =
          (a : Int) - ((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int) := by
        have hnat : (b' + 1) * (a / (b' + 1)) + a % (b' + 1) = a := Nat.div_add_mod a (b' + 1)
        have hint : (((b' + 1) * (a / (b' + 1)) : Nat) : Int) + ((a % (b' + 1) : Nat) : Int) = (a : Int) := by
          rw [← Int.natCast_add, hnat]
        have hmul : ((a / (b' + 1) : Nat) : Int) * ((b' + 1 : Nat) : Int) =
            (((b' + 1) * (a / (b' + 1)) : Nat) : Int) := by
          rw [Nat.mul_comm, Int.natCast_mul]
        rw [hmul, ← hint]
        grind
      refine ⟨v', u' - v' * ((a / (b' + 1) : Nat) : Int), ?_⟩
      grind

theorem zsmul_ofNat_eq {G : Type} (A : AbGroup G) (n : Nat) (x : G) :
    A.zsmul (Int.ofNat n) x = A.nsmul n x := rfl

theorem zsmul_add_int {G : Type} (A : AbGroup G) (a b : Int) (x : G) :
    A.zsmul (a + b) x = A.add (A.zsmul a x) (A.zsmul b x) := by
  have hsub : ∀ m n : Nat,
      A.zsmul ((m : Int) - (n : Int)) x = A.add (A.nsmul m x) (A.neg (A.nsmul n x)) := by
    intro m n
    by_cases h : n ≤ m
    · have hmn : (m : Int) - (n : Int) = Int.ofNat (m - n) := by
        rw [Int.ofNat_eq_natCast]
        omega
      rw [hmn, zsmul_ofNat_eq]
      apply A.add_right_cancel (c := A.nsmul n x)
      rw [← A.nsmul_add_nat, Nat.sub_add_cancel h, A.add_assoc, A.add_left_neg, A.add_zero]
    · have hnm : m < n := Nat.lt_of_not_ge h
      have hdiff : (m : Int) - (n : Int) = Int.negSucc (n - m - 1) := by omega
      rw [hdiff]
      simp only [AbGroup.zsmul]
      have hstep : n - m - 1 + 1 = n - m := by omega
      rw [hstep]
      apply A.add_right_cancel (c := A.nsmul n x)
      rw [A.add_assoc, A.add_left_neg, A.add_zero]
      have hdecomp : n = (n - m) + m := by omega
      have hn_eq : A.nsmul n x = A.add (A.nsmul (n - m) x) (A.nsmul m x) := by
        rw [← A.nsmul_add_nat, ← hdecomp]
      rw [hn_eq, ← A.add_assoc, A.add_left_neg, A.zero_add]
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      exact A.nsmul_add_nat m n x
    | negSucc n =>
      have : Int.ofNat m + Int.negSucc n = (m : Int) - ((n + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_natCast]; omega
      rw [this]
      exact hsub m (n + 1)
  | negSucc m =>
    cases b with
    | ofNat n =>
      have : Int.negSucc m + Int.ofNat n = (n : Int) - ((m + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_natCast]; omega
      rw [this, hsub n (m + 1), A.add_comm]
      rfl
    | negSucc n =>
      have : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
      rw [this]
      simp only [AbGroup.zsmul]
      have hlen : m + n + 1 + 1 = (m + 1) + (n + 1) := by omega
      rw [hlen, A.nsmul_add_nat, A.neg_add]

theorem zsmul_mul_int {G : Type} (A : AbGroup G) (a : Int) (n : Nat) (x : G) :
    A.zsmul (a * (n : Int)) x = A.zsmul a (A.nsmul n x) := by
  cases a with
  | ofNat m =>
    change A.nsmul (m * n) x = A.nsmul m (A.nsmul n x)
    exact A.nsmul_mul m n x
  | negSucc m =>
    cases n with
    | zero =>
      have h0 : Int.negSucc m * ((0 : Nat) : Int) = 0 := by omega
      rw [h0]
      change A.zero = A.neg (A.nsmul (m + 1) A.zero)
      rw [A.nsmul_zero, A.neg_zero]
    | succ n' =>
      have h1 : Int.negSucc m * ((n' + 1 : Nat) : Int) = Int.negSucc ((m + 1) * (n' + 1) - 1) := by
        have hpos : (m + 1) * (n' + 1) ≥ 1 := Nat.mul_pos (Nat.succ_pos m) (Nat.succ_pos n')
        have : Int.negSucc m = -((m + 1 : Nat) : Int) := by omega
        rw [this, Int.neg_mul]
        omega
      rw [h1]
      simp only [AbGroup.zsmul]
      have hpos : (m + 1) * (n' + 1) ≥ 1 := Nat.mul_pos (Nat.succ_pos m) (Nat.succ_pos n')
      rw [Nat.sub_add_cancel hpos, A.nsmul_mul]

theorem zsmul_zero {G : Type} (A : AbGroup G) (c : Int) : A.zsmul c A.zero = A.zero := by
  cases c with
  | ofNat n => exact A.nsmul_zero n
  | negSucc n => simp [AbGroup.zsmul, A.nsmul_zero, A.neg_zero]

theorem zsmul_one {G : Type} (A : AbGroup G) (x : G) : A.zsmul 1 x = x := by
  change A.nsmul 1 x = x
  simp [AbGroup.nsmul, A.zero_add]

/-- Exact Hom(E^d, E) = {0}:
    Any group homomorphism phi : H -> K between groups annihilated by coprime exponents M and N
    is identically zero! -/
theorem hom_trivial_of_coprime_exponents {H K : Type} {AH : AbGroup H} {AK : AbGroup K}
    {m n : Nat} (hcop : Nat.gcd n m = 1)
    (hm : ∀ x : H, AH.nsmul m x = AH.zero)
    (hn : ∀ y : K, AK.nsmul n y = AK.zero)
    (f : AbHom AH AK) :
    ∀ x : H, f.toFun x = AK.zero := by
  intro x
  rcases gcd_bezout_nat n m with ⟨u, v, huv⟩
  rw [hcop] at huv
  have hfm : AK.nsmul m (f.toFun x) = AK.zero := by
    rw [← f.map_nsmul, hm x, f.map_zero]
  have hfn : AK.nsmul n (f.toFun x) = AK.zero := hn (f.toFun x)
  calc f.toFun x
    _ = AK.zsmul 1 (f.toFun x) := (zsmul_one AK _).symm
    _ = AK.zsmul (u * (n : Int) + v * (m : Int)) (f.toFun x) := by rw [huv]; rfl
    _ = AK.add (AK.zsmul (u * (n : Int)) (f.toFun x))
               (AK.zsmul (v * (m : Int)) (f.toFun x)) := zsmul_add_int AK _ _ _
    _ = AK.add (AK.zsmul u (AK.nsmul n (f.toFun x)))
               (AK.zsmul v (AK.nsmul m (f.toFun x))) := by
          rw [zsmul_mul_int, zsmul_mul_int]
    _ = AK.add (AK.zsmul u AK.zero) (AK.zsmul v AK.zero) := by rw [hfn, hfm]
    _ = AK.zero := by rw [zsmul_zero, zsmul_zero, AK.zero_add]

/-- Corollary: Hom(E, E^d) = {0} symmetrically when gcd(N, M) = 1. -/
theorem hom_reverse_trivial_of_coprime_exponents {H K : Type} {AH : AbGroup H} {AK : AbGroup K}
    {m n : Nat} (hcop : Nat.gcd n m = 1)
    (hm : ∀ x : H, AH.nsmul m x = AH.zero)
    (hn : ∀ y : K, AK.nsmul n y = AK.zero)
    (g : AbHom AK AH) :
    ∀ y : K, g.toFun y = AH.zero := by
  have hcop' : Nat.gcd m n = 1 := by rw [Nat.gcd_comm]; exact hcop
  exact hom_trivial_of_coprime_exponents hcop' hn hm g

/-- Coprime-order Chinese Remainder / direct-product orthogonality:
    In an abelian group where P has order dividing N and R has order dividing M with gcd(N, M) = 1,
    P + R = 0 implies P = 0 and R = 0 directly without needing Frobenius! -/
theorem coprime_order_direct_sum_trivial {G : Type} (A : AbGroup G) {n m : Nat}
    (hcop : Nat.gcd n m = 1) {p r : G}
    (hp : A.nsmul n p = A.zero) (hr : A.nsmul m r = A.zero)
    (hsum : A.add p r = A.zero) : p = A.zero ∧ r = A.zero := by
  rcases gcd_bezout_nat n m with ⟨u, v, huv⟩
  rw [hcop] at huv
  have hmp : A.nsmul m p = A.zero := by
    have h1 : A.add (A.nsmul m p) (A.nsmul m r) = A.zero := by
      rw [← A.nsmul_add, hsum, A.nsmul_zero]
    rw [hr, A.add_zero] at h1
    exact h1
  have hp0 : p = A.zero := by
    calc p = A.zsmul 1 p := (zsmul_one A p).symm
    _ = A.zsmul (u * (n : Int) + v * (m : Int)) p := by rw [huv]; rfl
    _ = A.add (A.zsmul (u * (n : Int)) p) (A.zsmul (v * (m : Int)) p) := zsmul_add_int A _ _ _
    _ = A.add (A.zsmul u (A.nsmul n p)) (A.zsmul v (A.nsmul m p)) := by
          rw [zsmul_mul_int, zsmul_mul_int]
    _ = A.zero := by rw [hp, hmp, zsmul_zero, zsmul_zero, A.zero_add]
  rw [hp0, A.zero_add] at hsum
  exact ⟨hp0, hsum⟩

end SmoothTwistCoupling

#print axioms SmoothTwistCoupling.AbInvGroup.doubling_eigenspace_split
#print axioms SmoothTwistCoupling.AbInvGroup.mixed_sum_not_in_plus
#print axioms SmoothTwistCoupling.AbInvGroup.mixed_relation_iff_independent
#print axioms SmoothTwistCoupling.s3_discriminant_identity
#print axioms SmoothTwistCoupling.s3_mixed_no_fp_root
#print axioms SmoothTwistCoupling.lattes_l2_twist_invariance
#print axioms SmoothTwistCoupling.prime_order_twist_coprime
#print axioms SmoothTwistCoupling.hom_trivial_of_coprime_exponents
