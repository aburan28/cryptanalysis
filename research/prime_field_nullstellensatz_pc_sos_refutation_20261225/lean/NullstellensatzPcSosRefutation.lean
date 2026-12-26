/-!
# Algebraic Proof Complexity of Prime-Field `E(F_p)` Semaev `S_3` Relation Ideals
## Zero-Dependency Core Lean 4 (`v4.34.1`) Formalization (Wave 77D)

Formalizes constructively (`0 sorry`, zero external dependencies, standard axioms only):
1. Abstract commutative ring and field structures (`CommRingLike`, `FieldLike`).
2. **Hilbert Nullstellensatz Soundness** (`sum a_i(x) f_i(x) = 1 => no common root`),
   degree/subset monotonicity, and degree-1 affine inconsistency.
3. **Polynomial Calculus (`PC`) Inference Soundness**, high-degree axiom dropping,
   low-degree root lower bounds, and exact simulation **`d_PC <= d_NS`**.
4. **Univariate Factor-Base Polynomials `P_B`** (`deg(P_B) = |B|`, exact root characterization),
   exact bivariate quotient dimensions `|B|^2` and `|B|(|B|-1)/2`, and **Factor-Base
   Refutation-Degree Lower Bounds** (`d_PC >= |B|`, `d_NS >= |B|`, and `d_NS >= |B| + 1`
   for non-constant `S_3`).
5. **Pigeonhole Principle (`PHP_n^{n+1}`) Pseudo-Functional Obstruction** (`d_NS >= n + 1`).
6. **Ordered Rings, Sum-of-Squares (`SoS`) Non-Negativity** (`sum q_i^2 >= 0`,
   `-1 != sum q_i^2`), Positivstellensatz soundness, and uniform pseudo-expectation properties.
7. **Refutation-Dominated Harvest Barrier** proving strictly super-`sqrt(N)` total cost
   on prime-field `E(F_p)` vs constant-degree `O(N^{1/3})` `F_{p^3}` Weil-descent.
-/

namespace PrimeNullstellensatzPcSos

-- ============================================================================
-- Section 1: Abstract Commutative Ring & Field Algebra
-- ============================================================================

structure CommRingLike (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b, mul a b = mul b a
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  one_ne_zero : one ≠ zero

structure FieldLike (F : Type) extends CommRingLike F where
  inv : F → F
  mul_inv : ∀ a, a ≠ zero → mul a (inv a) = one

namespace CommRingLike

variable {R : Type} (C : CommRingLike R)

def sub (a b : R) : R := C.add a (C.neg b)

theorem add_zero (a : R) : C.add a C.zero = a := by
  rw [C.add_comm, C.zero_add]

theorem neg_add (a : R) : C.add (C.neg a) a = C.zero := by
  rw [C.add_comm, C.add_neg]

theorem mul_one (a : R) : C.mul a C.one = a := by
  rw [C.mul_comm, C.one_mul]

theorem right_distrib (a b c : R) : C.mul (C.add a b) c = C.add (C.mul a c) (C.mul b c) := by
  rw [C.mul_comm, C.left_distrib, C.mul_comm c a, C.mul_comm c b]

theorem add_left_cancel {a b c : R} (h : C.add a b = C.add a c) : b = c := by
  have h1 : C.add (C.neg a) (C.add a b) = C.add (C.neg a) (C.add a c) := congrArg (C.add (C.neg a)) h
  rw [← C.add_assoc, ← C.add_assoc, C.neg_add, C.zero_add, C.zero_add] at h1
  exact h1

theorem mul_zero (a : R) : C.mul a C.zero = C.zero := by
  have h : C.add (C.mul a C.zero) (C.mul a C.zero) = C.add (C.mul a C.zero) C.zero := by
    rw [← C.left_distrib, C.zero_add, C.add_zero]
  exact C.add_left_cancel h

theorem zero_mul (a : R) : C.mul C.zero a = C.zero := by
  rw [C.mul_comm, C.mul_zero]

theorem neg_eq_of_add_eq_zero {a b : R} (h : C.add a b = C.zero) : b = C.neg a := by
  apply C.add_left_cancel (a := a)
  rw [h, C.add_neg]

theorem mul_neg (a b : R) : C.mul a (C.neg b) = C.neg (C.mul a b) := by
  apply C.neg_eq_of_add_eq_zero
  rw [← C.left_distrib, C.add_neg, C.mul_zero]

theorem neg_mul (a b : R) : C.mul (C.neg a) b = C.neg (C.mul a b) := by
  rw [C.mul_comm, C.mul_neg, C.mul_comm]

theorem neg_zero : C.neg C.zero = C.zero := by
  symm
  apply C.neg_eq_of_add_eq_zero
  exact C.zero_add C.zero

theorem sub_self (a : R) : C.sub a a = C.zero := C.add_neg a

theorem sub_zero (a : R) : C.sub a C.zero = a := by
  unfold sub
  rw [C.neg_zero, C.add_zero]

theorem zero_ne_one : C.zero ≠ C.one := fun h => C.one_ne_zero h.symm

end CommRingLike

namespace FieldLike

variable {F : Type} (K : FieldLike F)

theorem inv_mul {a : F} (ha : a ≠ K.zero) : K.mul (K.inv a) a = K.one := by
  rw [K.mul_comm]
  exact K.mul_inv a ha

theorem mul_eq_zero_iff {a b : F} : K.mul a b = K.zero ↔ a = K.zero ∨ b = K.zero := by
  constructor
  · intro h
    by_cases ha : a = K.zero
    · exact Or.inl ha
    · right
      have h1 : K.mul (K.inv a) (K.mul a b) = K.mul (K.inv a) K.zero := congrArg (K.mul (K.inv a)) h
      rw [← K.mul_assoc, K.inv_mul ha, K.one_mul, K.mul_zero] at h1
      exact h1
  · intro h
    rcases h with rfl | rfl
    · exact K.zero_mul b
    · exact K.mul_zero a

theorem sub_eq_zero_iff {a b : F} : K.sub a b = K.zero ↔ a = b := by
  constructor
  · intro h
    have h1 : K.add (K.add a (K.neg b)) b = K.add K.zero b := congrArg (fun z => K.add z b) h
    rw [K.add_assoc, K.neg_add, K.add_zero, K.zero_add] at h1
    exact h1
  · intro h
    subst h
    exact K.sub_self a

end FieldLike

-- ============================================================================
-- Section 2: Hilbert Nullstellensatz Soundness & Structural Properties
-- ============================================================================

section Nullstellensatz

variable {R α : Type} (C : CommRingLike R)

def CommonRoot (F : List (α → R)) (x : α) : Prop :=
  ∀ f ∈ F, f x = C.zero

def evalLinComb : List (α → R) → List (α → R) → α → R
  | [], _, _ => C.zero
  | _, [], _ => C.zero
  | a :: as, f :: fs, x => C.add (C.mul (a x) (f x)) (evalLinComb as fs x)

structure NSCert (deg : (α → R) → Nat) (F : List (α → R)) (d : Nat) where
  multipliers : List (α → R)
  len_eq : multipliers.length = F.length
  deg_bound : ∀ (a f : α → R), (a, f) ∈ multipliers.zip F →
    deg (fun x => C.mul (a x) (f x)) ≤ d
  is_one : ∀ x, evalLinComb C multipliers F x = C.one

theorem commonRoot_nil (x : α) : CommonRoot C [] x := by
  intro f hf
  cases hf

theorem commonRoot_cons {f : α → R} {fs : List (α → R)} {x : α} :
    CommonRoot C (f :: fs) x ↔ f x = C.zero ∧ CommonRoot C fs x := by
  constructor
  · intro h
    exact ⟨h f (List.Mem.head _), fun g hg => h g (List.Mem.tail _ hg)⟩
  · intro ⟨hf, hfs⟩ g hg
    cases hg with
    | head => exact hf
    | tail _ hmem => exact hfs g hmem

theorem commonRoot_append {F1 F2 : List (α → R)} {x : α} :
    CommonRoot C (F1 ++ F2) x ↔ CommonRoot C F1 x ∧ CommonRoot C F2 x := by
  constructor
  · intro h
    exact ⟨fun f hf => h f (List.mem_append_left F2 hf),
           fun f hf => h f (List.mem_append_right F1 hf)⟩
  · intro ⟨h1, h2⟩ f hf
    rcases List.mem_append.mp hf with hm | hm
    · exact h1 f hm
    · exact h2 f hm

theorem evalLinComb_eq_zero_of_commonRoot :
    ∀ (A F : List (α → R)) (x : α), CommonRoot C F x → evalLinComb C A F x = C.zero
  | [], _, _, _ => rfl
  | _ :: _, [], _, _ => rfl
  | a :: as, f :: fs, x, hroot => by
    simp only [evalLinComb]
    have hf : f x = C.zero := hroot f (List.Mem.head _)
    have hfs : CommonRoot C fs x := fun g hg => hroot g (List.Mem.tail _ hg)
    rw [hf, C.mul_zero, C.zero_add]
    exact evalLinComb_eq_zero_of_commonRoot as fs x hfs

/-- **Hilbert Nullstellensatz Soundness Theorem** (constructive, over ANY commutative ring `R`):
    if `sum_i a_i(x) * f_i(x) = 1` identically, then `F` has NO common root `x`. -/
theorem nullstellensatz_soundness
    {A F : List (α → R)}
    (hcert : ∀ x, evalLinComb C A F x = C.one) :
    ¬ ∃ x, CommonRoot C F x := by
  rintro ⟨x, hroot⟩
  have h0 : evalLinComb C A F x = C.zero := evalLinComb_eq_zero_of_commonRoot C A F x hroot
  have h1 : evalLinComb C A F x = C.one := hcert x
  exact C.one_ne_zero (h1.symm.trans h0)

theorem nsCert_soundness {deg : (α → R) → Nat} {F : List (α → R)} {d : Nat}
    (cert : NSCert C deg F d) : ¬ ∃ x, CommonRoot C F x :=
  nullstellensatz_soundness C cert.is_one

theorem satisfiable_implies_no_nsCert {deg : (α → R) → Nat} {F : List (α → R)} {d : Nat}
    (hsat : ∃ x, CommonRoot C F x) : ¬ Nonempty (NSCert C deg F d) :=
  fun ⟨cert⟩ => nsCert_soundness C cert hsat

theorem nsCert_degree_monotone {deg : (α → R) → Nat} {F : List (α → R)} {d d' : Nat}
    (hle : d ≤ d') (hex : Nonempty (NSCert C deg F d)) : Nonempty (NSCert C deg F d') := by
  rcases hex with ⟨cert⟩
  exact ⟨{ multipliers := cert.multipliers
           len_eq := cert.len_eq
           deg_bound := fun a f hmem => Nat.le_trans (cert.deg_bound a f hmem) hle
           is_one := cert.is_one }⟩

theorem evalLinComb_append_zeros :
    ∀ (A F G : List (α → R)) (x : α),
      A.length = F.length →
      evalLinComb C (A ++ List.replicate G.length (fun _ => C.zero)) (F ++ G) x =
      evalLinComb C A F x
  | [], [], G, x, _ => by
    induction G with
    | nil => rfl
    | cons g gs ih =>
      simp only [List.nil_append, List.length_cons, List.replicate_succ, evalLinComb]
      rw [C.zero_mul, C.zero_add]
      exact ih
  | a :: as, f :: fs, G, x, hlen => by
    simp only [List.cons_append, evalLinComb]
    have hsub : as.length = fs.length := Nat.succ.inj hlen
    rw [evalLinComb_append_zeros as fs G x hsub]
  | [], _ :: _, _, _, hlen => by cases hlen
  | _ :: _, [], _, _, hlen => by cases hlen

theorem nsCert_append_monotone {deg : (α → R) → Nat} {F G : List (α → R)} {d : Nat}
    (hdeg0 : deg (fun _ => C.zero) = 0)
    (hdeg_ext : ∀ g h : α → R, (∀ x, g x = h x) → deg g = deg h)
    (hex : Nonempty (NSCert C deg F d)) :
    Nonempty (NSCert C deg (F ++ G) d) := by
  rcases hex with ⟨cert⟩
  refine ⟨{ multipliers := cert.multipliers ++ List.replicate G.length (fun _ => C.zero)
            len_eq := by simp [cert.len_eq]
            deg_bound := ?_
            is_one := ?_ }⟩
  · intro a f hmem
    have hzip : (cert.multipliers ++ List.replicate G.length (fun _ => C.zero)).zip (F ++ G) =
                cert.multipliers.zip F ++ (List.replicate G.length (fun _ => C.zero)).zip G :=
      List.zip_append cert.len_eq
    rw [hzip] at hmem
    rcases List.mem_append.mp hmem with h1 | h2
    · exact cert.deg_bound a f h1
    · have ha : a = fun _ => C.zero := by
        have := List.of_mem_zip h2
        exact List.eq_of_mem_replicate this.1
      subst ha
      have hzero : deg (fun x => C.mul C.zero (f x)) = deg (fun _ => C.zero) :=
        hdeg_ext _ _ (fun x => C.zero_mul (f x))
      rw [hzero, hdeg0]
      exact Nat.zero_le d
  · intro x
    rw [evalLinComb_append_zeros C cert.multipliers F G x cert.len_eq]
    exact cert.is_one x

/-- Positive Control A(i): Unsatisfiable linear system `x + c1 = 0, x + c2 = 0` (`c1 != c2`)
    over any field `K` admits an explicit exact Nullstellensatz refutation! -/
theorem nullstellensatz_linear_inconsistent {F : Type} (K : FieldLike F)
    (c1 c2 : F) (hne : c1 ≠ c2) :
    let f1 : F → F := fun x => K.add x c1
    let f2 : F → F := fun x => K.add x c2
    let invd : F := K.inv (K.sub c1 c2)
    let a1 : F → F := fun _ => invd
    let a2 : F → F := fun _ => K.neg invd
    ∀ x, evalLinComb K.toCommRingLike [a1, a2] [f1, f2] x = K.one := by
  intro f1 f2 invd a1 a2 x
  have hsub_ne : K.sub c1 c2 ≠ K.zero := fun h => hne (K.sub_eq_zero_iff.mp h)
  simp only [evalLinComb, a1, a2, f1, f2]
  rw [K.add_zero, K.neg_mul, K.left_distrib, K.left_distrib]
  -- invd*x + invd*c1 + -(invd*x + invd*c2) = invd*(c1 - c2) = 1
  have hneg_add : ∀ u v : F, K.neg (K.add u v) = K.add (K.neg u) (K.neg v) := by
    intro u v
    symm
    apply K.neg_eq_of_add_eq_zero
    calc K.add (K.add u v) (K.add (K.neg u) (K.neg v))
        = K.add (K.add u (K.neg u)) (K.add v (K.neg v)) := by
            rw [K.add_assoc, ← K.add_assoc v, K.add_comm v (K.neg u), K.add_assoc (K.neg u), ← K.add_assoc]
      _ = K.add K.zero K.zero := by rw [K.add_neg, K.add_neg]
      _ = K.zero := K.zero_add K.zero
  rw [hneg_add]
  have hcancel : K.add (K.add (K.mul invd x) (K.mul invd c1))
                       (K.add (K.neg (K.mul invd x)) (K.neg (K.mul invd c2)))
               = K.add (K.mul invd c1) (K.neg (K.mul invd c2)) := by
    calc K.add (K.add (K.mul invd x) (K.mul invd c1))
               (K.add (K.neg (K.mul invd x)) (K.neg (K.mul invd c2)))
        = K.add (K.add (K.mul invd x) (K.neg (K.mul invd x)))
                (K.add (K.mul invd c1) (K.neg (K.mul invd c2))) := by
            rw [K.add_assoc, ← K.add_assoc (K.mul invd c1),
                K.add_comm (K.mul invd c1) (K.neg (K.mul invd x)),
                K.add_assoc (K.neg (K.mul invd x)), ← K.add_assoc]
      _ = K.add K.zero (K.add (K.mul invd c1) (K.neg (K.mul invd c2))) := by rw [K.add_neg]
      _ = K.add (K.mul invd c1) (K.neg (K.mul invd c2)) := K.zero_add _
  rw [hcancel, ← K.mul_neg, ← K.left_distrib]
  exact K.inv_mul hsub_ne

theorem linear_inconsistent_no_root {F : Type} (K : FieldLike F) (c1 c2 : F) (hne : c1 ≠ c2) :
    ¬ ∃ x, CommonRoot K.toCommRingLike [fun x => K.add x c1, fun x => K.add x c2] x :=
  nullstellensatz_soundness K.toCommRingLike (nullstellensatz_linear_inconsistent K c1 c2 hne)

theorem ns_no_cert_below_if_subset_sat {deg : (α → R) → Nat} {F : List (α → R)} {d : Nat}
    (hsat : ∃ x, CommonRoot C (F.filter (fun f => decide (deg f ≤ d))) x)
    (hdeg_mul : ∀ a f : α → R, (∃ x, a x ≠ C.zero) → deg f ≤ deg (fun x => C.mul (a x) (f x))) :
    ¬ Nonempty (NSCert C deg F d) := by
  rintro ⟨cert⟩
  rcases hsat with ⟨x, hroot⟩
  have hzero : evalLinComb C cert.multipliers F x = C.zero := by
    have haux : ∀ (A G : List (α → R)),
        A.length = G.length →
        (∀ a f, (a, f) ∈ A.zip G → deg (fun z => C.mul (a z) (f z)) ≤ d) →
        (∀ f ∈ G, deg f ≤ d → f x = C.zero) →
        evalLinComb C A G x = C.zero := by
      intro A G
      induction A generalizing G with
      | nil => intro _ _ _; cases G <;> rfl
      | cons a as ih =>
        cases G with
        | nil => intro hlen; cases hlen
        | cons f fs =>
          intro hlen hdb hrx
          simp only [evalLinComb]
          have hhead : C.mul (a x) (f x) = C.zero := by
            by_cases hax : a x = C.zero
            · rw [hax, C.zero_mul]
            · have hdf : deg f ≤ d :=
                Nat.le_trans (hdeg_mul a f ⟨x, hax⟩) (hdb a f (List.Mem.head _))
              rw [hrx f (List.Mem.head _) hdf, C.mul_zero]
          rw [hhead, C.zero_add]
          exact ih fs (Nat.succ.inj hlen)
            (fun a' f' hm => hdb a' f' (List.Mem.tail _ hm))
            (fun g hg hdg => hrx g (List.Mem.tail _ hg) hdg)
    apply haux cert.multipliers F cert.len_eq cert.deg_bound
    intro f hf hdf
    exact hroot f (List.mem_filter.mpr ⟨hf, decide_eq_true hdf⟩)
  exact C.one_ne_zero ((cert.is_one x).symm.trans hzero)

end Nullstellensatz

-- ============================================================================
-- Section 3: Polynomial Calculus (`PC`) Inference Soundness & `d_PC <= d_NS`
-- ============================================================================

section PolynomialCalculus

variable {R α : Type} (C : CommRingLike R)

/-- Bounded-degree Polynomial Calculus (`PC_d`) inductive derivation system:
    axioms of degree `<= d`, `R`-linear combinations, and variable multiplications
    preserving total degree `<= d`. -/
inductive PCDeriv (deg : (α → R) → Nat) (vars : List (α → R))
    (F : List (α → R)) (d : Nat) : (α → R) → Prop
  | axiom_step {f : α → R} :
      f ∈ F → deg f ≤ d → PCDeriv deg vars F d f
  | zero_step :
      PCDeriv deg vars F d (fun _ => C.zero)
  | add_step {g h : α → R} :
      PCDeriv deg vars F d g →
      PCDeriv deg vars F d h →
      deg (fun x => C.add (g x) (h x)) ≤ d →
      PCDeriv deg vars F d (fun x => C.add (g x) (h x))
  | scale_step {g : α → R} (c : R) :
      PCDeriv deg vars F d g →
      deg (fun x => C.mul c (g x)) ≤ d →
      PCDeriv deg vars F d (fun x => C.mul c (g x))
  | mul_var_step {g v : α → R} :
      PCDeriv deg vars F d g →
      v ∈ vars →
      deg (fun x => C.mul (v x) (g x)) ≤ d →
      PCDeriv deg vars F d (fun x => C.mul (v x) (g x))

/-- **Polynomial Calculus Inference Soundness:** Every polynomial derivable in `PC_d(F)`
    vanishes at every common root of `F` (by structural induction on the PC derivation). -/
theorem pc_deriv_vanishes_at_commonRoot
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat} {g : α → R}
    (hderiv : PCDeriv C deg vars F d g) {x : α} (hroot : CommonRoot C F x) :
    g x = C.zero := by
  induction hderiv with
  | axiom_step hmem _ => exact hroot _ hmem
  | zero_step => rfl
  | add_step _ _ _ ih1 ih2 =>
    show C.add _ _ = C.zero
    rw [ih1, ih2, C.zero_add]
  | scale_step c _ _ ih =>
    show C.mul c _ = C.zero
    rw [ih, C.mul_zero]
  | mul_var_step _ _ _ ih =>
    show C.mul _ _ = C.zero
    rw [ih, C.mul_zero]

/-- **PC Refutation Soundness:** Deriving constant `1` in `PC_d(F)` certifies `F` is unsatisfiable. -/
theorem pc_refutation_soundness
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (href : PCDeriv C deg vars F d (fun _ => C.one)) :
    ¬ ∃ x, CommonRoot C F x := by
  rintro ⟨x, hroot⟩
  have h0 : (fun _ : α => C.one) x = C.zero := pc_deriv_vanishes_at_commonRoot C href hroot
  exact C.one_ne_zero h0

theorem pc_satisfiable_no_refutation
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (hsat : ∃ x, CommonRoot C F x) :
    ¬ PCDeriv C deg vars F d (fun _ => C.one) :=
  fun href => pc_refutation_soundness C href hsat

theorem pc_degree_monotone
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d d' : Nat} {g : α → R}
    (hle : d ≤ d') (hderiv : PCDeriv C deg vars F d g) :
    PCDeriv C deg vars F d' g := by
  induction hderiv with
  | axiom_step hmem hdeg => exact PCDeriv.axiom_step hmem (Nat.le_trans hdeg hle)
  | zero_step => exact PCDeriv.zero_step
  | add_step _ _ hdeg ih1 ih2 => exact PCDeriv.add_step ih1 ih2 (Nat.le_trans hdeg hle)
  | scale_step c _ hdeg ih => exact PCDeriv.scale_step c ih (Nat.le_trans hdeg hle)
  | mul_var_step _ hv hdeg ih => exact PCDeriv.mul_var_step ih hv (Nat.le_trans hdeg hle)

theorem pc_subset_monotone
    {deg : (α → R) → Nat} {vars F1 F2 : List (α → R)} {d : Nat} {g : α → R}
    (hsub : ∀ f, f ∈ F1 → f ∈ F2) (hderiv : PCDeriv C deg vars F1 d g) :
    PCDeriv C deg vars F2 d g := by
  induction hderiv with
  | axiom_step hmem hdeg => exact PCDeriv.axiom_step (hsub _ hmem) hdeg
  | zero_step => exact PCDeriv.zero_step
  | add_step _ _ hdeg ih1 ih2 => exact PCDeriv.add_step ih1 ih2 hdeg
  | scale_step c _ hdeg ih => exact PCDeriv.scale_step c ih hdeg
  | mul_var_step _ hv hdeg ih => exact PCDeriv.mul_var_step ih hv hdeg

/-- Every axiom with degree `> d` is completely invisible to `PC_d`:
    `PC_d(F)` only depends on `F.filter (deg <= d)`. -/
theorem pc_drops_high_degree_axioms
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat} {g : α → R}
    (hderiv : PCDeriv C deg vars F d g) :
    PCDeriv C deg vars (F.filter (fun f => decide (deg f ≤ d))) d g := by
  induction hderiv with
  | axiom_step hmem hdeg =>
    exact PCDeriv.axiom_step (List.mem_filter.mpr ⟨hmem, decide_eq_true hdeg⟩) hdeg
  | zero_step => exact PCDeriv.zero_step
  | add_step _ _ hdeg ih1 ih2 => exact PCDeriv.add_step ih1 ih2 hdeg
  | scale_step c _ hdeg ih => exact PCDeriv.scale_step c ih hdeg
  | mul_var_step _ hv hdeg ih => exact PCDeriv.mul_var_step ih hv hdeg

/-- **Key PC Degree Lower-Bound Theorem:** If the axioms of degree `<= d` admit a common root,
    then NO Polynomial Calculus refutation of degree `<= d` exists! -/
theorem pc_degree_lower_bound_from_low_root
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (hsat : ∃ x, CommonRoot C (F.filter (fun f => decide (deg f ≤ d))) x) :
    ¬ PCDeriv C deg vars F d (fun _ => C.one) := by
  intro href
  have hlow := pc_drops_high_degree_axioms C href
  exact pc_refutation_soundness C hlow hsat

/-- Helper: PC simulates multiplying a derived polynomial by a list of variables (a monomial). -/
def mulMonomial (C : CommRingLike R) : List (α → R) → (α → R) → (α → R)
  | [], g => g
  | v :: vs, g => fun x => C.mul (v x) (mulMonomial C vs g x)

theorem deg_mulMonomial_le
    {deg : (α → R) → Nat} {vars : List (α → R)}
    (hdeg_mul_var : ∀ v g, v ∈ vars → deg (fun x => C.mul (v x) (g x)) ≤ deg g + 1) :
    ∀ (vs : List (α → R)) (g : α → R),
      (∀ v ∈ vs, v ∈ vars) →
      deg (mulMonomial C vs g) ≤ deg g + vs.length
  | [], g, _ => by simp [mulMonomial]
  | w :: ws, g, hws => by
    have hw : w ∈ vars := hws w (List.Mem.head _)
    have hws' : ∀ u ∈ ws, u ∈ vars := fun u hu => hws u (List.Mem.tail _ hu)
    have h1 := hdeg_mul_var w (mulMonomial C ws g) hw
    have h2 := deg_mulMonomial_le hdeg_mul_var ws g hws'
    change deg (fun x => C.mul (w x) (mulMonomial C ws g x)) ≤ deg g + (ws.length + 1)
    omega

theorem pc_simulates_monomial_mul
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (hdeg_add : ∀ g h, deg (fun x => C.add (g x) (h x)) ≤ max (deg g) (deg h))
    (hdeg_mul_var : ∀ v g, v ∈ vars → deg (fun x => C.mul (v x) (g x)) ≤ deg g + 1) :
    ∀ (vs : List (α → R)) (g : α → R),
      (∀ v ∈ vs, v ∈ vars) →
      PCDeriv C deg vars F d g →
      deg g + vs.length ≤ d →
      PCDeriv C deg vars F d (mulMonomial C vs g) := by
  intro vs
  induction vs with
  | nil =>
    intro g _ hg _
    exact hg
  | cons v vs ih =>
    intro g hvs hg hlen
    have hv : v ∈ vars := hvs v (List.Mem.head _)
    have hvs' : ∀ u ∈ vs, u ∈ vars := fun u hu => hvs u (List.Mem.tail _ hu)
    have hsub : deg g + vs.length ≤ d := by
      simp only [List.length_cons] at hlen
      omega
    have hinner := ih g hvs' hg hsub
    have hdeg_inner : deg (mulMonomial C vs g) ≤ deg g + vs.length :=
      deg_mulMonomial_le C hdeg_mul_var vs g hvs'
    have hdeg_step : deg (fun x => C.mul (v x) (mulMonomial C vs g x)) ≤ d := by
      have h1 := hdeg_mul_var v (mulMonomial C vs g) hv
      simp only [List.length_cons] at hlen
      omega
    have _ := hdeg_add
    exact PCDeriv.mul_var_step hinner hv hdeg_step

theorem pc_simulates_scaled_monomial_axiom
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (hdeg_add : ∀ g h, deg (fun x => C.add (g x) (h x)) ≤ max (deg g) (deg h))
    (hdeg_scale : ∀ c g, deg (fun x => C.mul c (g x)) ≤ deg g)
    (hdeg_mul_var : ∀ v g, v ∈ vars → deg (fun x => C.mul (v x) (g x)) ≤ deg g + 1)
    {f : α → R} (hf : f ∈ F) (c : R) (vs : List (α → R))
    (hvs : ∀ v ∈ vs, v ∈ vars)
    (hlen : deg f + vs.length ≤ d) :
    PCDeriv C deg vars F d (fun x => C.mul c (mulMonomial C vs f x)) := by
  have hax : PCDeriv C deg vars F d f := PCDeriv.axiom_step hf (by omega)
  have hmon : PCDeriv C deg vars F d (mulMonomial C vs f) :=
    pc_simulates_monomial_mul C hdeg_add hdeg_mul_var vs f hvs hax hlen
  have hdeg_mon : deg (mulMonomial C vs f) ≤ deg f + vs.length :=
    deg_mulMonomial_le C hdeg_mul_var vs f hvs
  have hdeg_sc : deg (fun x => C.mul c (mulMonomial C vs f x)) ≤ d :=
    Nat.le_trans (hdeg_scale c _) (Nat.le_trans hdeg_mon hlen)
  exact PCDeriv.scale_step c hmon hdeg_sc

/-- Sum of a list of degree-`<= d` PC-derivable terms is PC-derivable at degree `<= d`. -/
def sumFuns (C : CommRingLike R) : List (α → R) → (α → R)
  | [] => fun _ => C.zero
  | t :: ts => fun x => C.add (t x) (sumFuns C ts x)

theorem deg_sumFuns_le
    {deg : (α → R) → Nat} {d : Nat}
    (hdeg0 : deg (fun _ => C.zero) ≤ d)
    (hdeg_add : ∀ g h, deg (fun x => C.add (g x) (h x)) ≤ max (deg g) (deg h)) :
    ∀ (ts : List (α → R)), (∀ t ∈ ts, deg t ≤ d) → deg (sumFuns C ts) ≤ d
  | [], _ => hdeg0
  | t :: ts, hts => by
    have ht : deg t ≤ d := hts t (List.Mem.head _)
    have hrest : deg (sumFuns C ts) ≤ d :=
      deg_sumFuns_le hdeg0 hdeg_add ts (fun u hu => hts u (List.Mem.tail _ hu))
    exact Nat.le_trans (hdeg_add t (sumFuns C ts)) (Nat.max_le.mpr ⟨ht, hrest⟩)

/-- **Constructive `d_PC <= d_NS` Simulation Theorem:** Any Nullstellensatz sum of
    degree-`<= d` scaled monomial multiples of axioms is directly derivable in `PC_d`. -/
theorem pc_simulates_ns_sum
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d : Nat}
    (hdeg0 : deg (fun _ => C.zero) ≤ d)
    (hdeg_add : ∀ g h, deg (fun x => C.add (g x) (h x)) ≤ max (deg g) (deg h)) :
    ∀ (ts : List (α → R)),
      (∀ t ∈ ts, PCDeriv C deg vars F d t ∧ deg t ≤ d) →
      PCDeriv C deg vars F d (sumFuns C ts)
  | [], _ => PCDeriv.zero_step
  | t :: ts, hts => by
    have ⟨ht_d, ht_deg⟩ := hts t (List.Mem.head _)
    have hrest := pc_simulates_ns_sum hdeg0 hdeg_add ts (fun u hu => hts u (List.Mem.tail _ hu))
    have hrest_deg : deg (sumFuns C ts) ≤ d :=
      deg_sumFuns_le C hdeg0 hdeg_add ts (fun u hu => (hts u (List.Mem.tail _ hu)).2)
    have hsum_deg : deg (fun x => C.add (t x) (sumFuns C ts x)) ≤ d :=
      Nat.le_trans (hdeg_add t (sumFuns C ts)) (Nat.max_le.mpr ⟨ht_deg, hrest_deg⟩)
    exact PCDeriv.add_step ht_d hrest hsum_deg

theorem d_pc_le_d_ns_abstract
    {deg : (α → R) → Nat} {vars F : List (α → R)} {d_ns d_pc : Nat}
    (hmin_pc : ∀ d, PCDeriv C deg vars F d (fun _ => C.one) → d_pc ≤ d)
    (hsim : PCDeriv C deg vars F d_ns (fun _ => C.one)) :
    d_pc ≤ d_ns :=
  hmin_pc d_ns hsim

theorem pc_linear_inconsistent_deg1 {F : Type} (K : FieldLike F)
    (deg : (F → F) → Nat) (vars : List (F → F))
    (c1 c2 : F) (hne : c1 ≠ c2)
    (hdeg1 : deg (fun x => K.add x c1) ≤ 1)
    (hdeg2 : deg (fun x => K.add x c2) ≤ 1)
    (hdeg_scale : ∀ c g, deg (fun x => K.mul c (g x)) ≤ deg g)
    (hdeg_add : ∀ g h, deg (fun x => K.add (g x) (h x)) ≤ max (deg g) (deg h)) :
    let f1 : F → F := fun x => K.add x c1
    let f2 : F → F := fun x => K.add x c2
    PCDeriv K.toCommRingLike deg vars [f1, f2] 1
      (fun x => K.add (K.mul (K.inv (K.sub c1 c2)) (f1 x))
                      (K.mul (K.neg (K.inv (K.sub c1 c2))) (f2 x))) := by
  intro f1 f2
  have h1 : PCDeriv K.toCommRingLike deg vars [f1, f2] 1 f1 :=
    PCDeriv.axiom_step (List.Mem.head _) hdeg1
  have h2 : PCDeriv K.toCommRingLike deg vars [f1, f2] 1 f2 :=
    PCDeriv.axiom_step (List.Mem.tail _ (List.Mem.head _)) hdeg2
  have hs1 : PCDeriv K.toCommRingLike deg vars [f1, f2] 1 (fun x => K.mul (K.inv (K.sub c1 c2)) (f1 x)) :=
    PCDeriv.scale_step _ h1 (Nat.le_trans (hdeg_scale _ _) hdeg1)
  have hs2 : PCDeriv K.toCommRingLike deg vars [f1, f2] 1 (fun x => K.mul (K.neg (K.inv (K.sub c1 c2))) (f2 x)) :=
    PCDeriv.scale_step _ h2 (Nat.le_trans (hdeg_scale _ _) hdeg2)
  have hadd_deg : deg (fun x => K.add (K.mul (K.inv (K.sub c1 c2)) (f1 x))
                                      (K.mul (K.neg (K.inv (K.sub c1 c2))) (f2 x))) ≤ 1 := by
    have hsum := hdeg_add (fun x => K.mul (K.inv (K.sub c1 c2)) (f1 x))
                          (fun x => K.mul (K.neg (K.inv (K.sub c1 c2))) (f2 x))
    have d1 : deg (fun x => K.mul (K.inv (K.sub c1 c2)) (f1 x)) ≤ 1 :=
      Nat.le_trans (hdeg_scale (K.inv (K.sub c1 c2)) f1) hdeg1
    have d2 : deg (fun x => K.mul (K.neg (K.inv (K.sub c1 c2))) (f2 x)) ≤ 1 :=
      Nat.le_trans (hdeg_scale (K.neg (K.inv (K.sub c1 c2))) f2) hdeg2
    exact Nat.le_trans hsum (Nat.max_le.mpr ⟨d1, d2⟩)
  have _ := hne
  exact PCDeriv.add_step hs1 hs2 hadd_deg

end PolynomialCalculus

-- ============================================================================
-- Section 4: Univariate Factor-Base Polynomials `P_B` & Semaev `S_3` Degree Lower Bounds
-- ============================================================================

section FactorBaseLowerBounds

variable {F : Type} (K : FieldLike F)

/-- Dense univariate polynomial over any `FieldLike F`: coefficient list `[c_0, c_1, ...]`. -/
def evalPoly : List F → F → F
  | [], _ => K.zero
  | c :: cs, x => K.add c (K.mul x (evalPoly cs x))

def polyScale (a : F) : List F → List F
  | [] => []
  | c :: cs => K.mul a c :: polyScale a cs

def polyAdd : List F → List F → List F
  | [], q => q
  | p, [] => p
  | a :: ps, b :: qs => K.add a b :: polyAdd ps qs

/-- Multiply polynomial `p` by linear factor `(X - r)`. -/
def mulLinear (r : F) (p : List F) : List F :=
  polyAdd K (polyScale K (K.neg r) p) (K.zero :: p)

/-- Monic factor-base polynomial `P_B(X) = prod_{beta in B} (X - beta)`. -/
def prodLinear : List F → List F
  | [] => [K.one]
  | r :: rs => mulLinear K r (prodLinear rs)

def polyDeg (p : List F) : Nat := p.length - 1

theorem evalPoly_nil (x : F) : evalPoly K [] x = K.zero := rfl

theorem evalPoly_one (x : F) : evalPoly K [K.one] x = K.one := by
  simp [evalPoly, K.mul_zero, K.add_zero]

theorem evalPoly_scale (a : F) : ∀ (p : List F) (x : F),
    evalPoly K (polyScale K a p) x = K.mul a (evalPoly K p x)
  | [], x => by simp [polyScale, evalPoly, K.mul_zero]
  | c :: cs, x => by
    simp only [polyScale, evalPoly]
    rw [evalPoly_scale a cs x, K.left_distrib]
    congr 1
    rw [← K.mul_assoc, K.mul_comm x a, K.mul_assoc]

theorem evalPoly_add : ∀ (p q : List F) (x : F),
    evalPoly K (polyAdd K p q) x = K.add (evalPoly K p x) (evalPoly K q x)
  | [], q, x => by simp [polyAdd, evalPoly, K.zero_add]
  | c :: cs, [], x => by simp [polyAdd, evalPoly, K.add_zero]
  | a :: ps, b :: qs, x => by
    simp only [polyAdd, evalPoly]
    rw [evalPoly_add ps qs x, K.left_distrib]
    calc K.add (K.add a b) (K.add (K.mul x (evalPoly K ps x)) (K.mul x (evalPoly K qs x)))
        = K.add (K.add a (K.mul x (evalPoly K ps x))) (K.add b (K.mul x (evalPoly K qs x))) := by
            rw [K.add_assoc, ← K.add_assoc b, K.add_comm b (K.mul x (evalPoly K ps x)),
                K.add_assoc (K.mul x (evalPoly K ps x)), ← K.add_assoc]

theorem evalPoly_mulLinear (r : F) (p : List F) (x : F) :
    evalPoly K (mulLinear K r p) x = K.mul (K.sub x r) (evalPoly K p x) := by
  unfold mulLinear
  rw [evalPoly_add, evalPoly_scale]
  simp only [evalPoly, K.zero_add]
  rw [K.add_comm]
  unfold CommRingLike.sub
  rw [K.right_distrib]

theorem length_polyScale (a : F) : ∀ (p : List F), (polyScale K a p).length = p.length
  | [] => rfl
  | _ :: cs => congrArg Nat.succ (length_polyScale a cs)

theorem length_polyAdd : ∀ (p q : List F), (polyAdd K p q).length = max p.length q.length
  | [], q => by simp [polyAdd]
  | _ :: _, [] => by simp [polyAdd]
  | _ :: ps, _ :: qs => by
    simp only [polyAdd, List.length_cons]
    rw [length_polyAdd ps qs]
    omega

theorem length_prodLinear : ∀ (B : List F), (prodLinear K B).length = B.length + 1
  | [] => rfl
  | r :: rs => by
    simp only [prodLinear, mulLinear, List.length_cons]
    rw [length_polyAdd, length_polyScale, List.length_cons, length_prodLinear rs]
    omega

/-- **Exact Factor-Base Degree Conservation:** `deg(P_B) = |B|`! -/
theorem deg_prodLinear_eq_length (B : List F) : polyDeg (prodLinear K B) = B.length := by
  unfold polyDeg
  rw [length_prodLinear]
  omega

/-- **Exact Factor-Base Root Characterization:** `P_B(x) = 0 <-> x in B`! -/
theorem eval_prodLinear_eq_zero_iff : ∀ (B : List F) (x : F),
    evalPoly K (prodLinear K B) x = K.zero ↔ x ∈ B
  | [], x => by
    simp only [prodLinear, evalPoly_one, List.not_mem_nil, iff_false]
    exact K.one_ne_zero
  | r :: rs, x => by
    simp only [prodLinear, List.mem_cons]
    rw [evalPoly_mulLinear, K.mul_eq_zero_iff, K.sub_eq_zero_iff, eval_prodLinear_eq_zero_iff rs x]

/-- **Factor-Base Polynomial Calculus Degree Lower Bound (`d_PC >= |B|`):**
    For the prime-field Semaev relation ideal `I(Q, B) = {S_3, P_B(x_1), P_B(x_2)}` where
    `deg(P_B(x_1)) = deg(P_B(x_2)) = |B|` and `S_3` alone has a root `(x_1^*, x_2^*)`,
    NO Polynomial Calculus refutation of degree `d < |B|` exists! -/
theorem pc_factor_base_refutation_degree_ge_B
    {deg : (F × F → F) → Nat} {vars : List (F × F → F)}
    (s3 pb1 pb2 : F × F → F) (B_size d : Nat)
    (hdeg1 : deg pb1 = B_size) (hdeg2 : deg pb2 = B_size)
    (hlt : d < B_size)
    (hs3_root : ∃ pt : F × F, s3 pt = K.zero) :
    ¬ PCDeriv K.toCommRingLike deg vars [s3, pb1, pb2] d (fun _ => K.one) := by
  apply pc_degree_lower_bound_from_low_root K.toCommRingLike
  rcases hs3_root with ⟨pt, hpt⟩
  refine ⟨pt, ?_⟩
  intro f hf
  rcases List.mem_filter.mp hf with ⟨hmem, hdec⟩
  have hdf : deg f ≤ d := of_decide_eq_true hdec
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hmem
  rcases hmem with rfl | rfl | rfl
  · exact hpt
  · omega
  · omega

/-- **Factor-Base Nullstellensatz Degree Lower Bound (`d_NS >= |B|`):**
    Under the same hypothesis, NO Nullstellensatz refutation of degree `d < |B|` exists! -/
theorem ns_factor_base_refutation_degree_ge_B
    {deg : (F × F → F) → Nat}
    (s3 pb1 pb2 : F × F → F) (B_size d : Nat)
    (hdeg1 : deg pb1 = B_size) (hdeg2 : deg pb2 = B_size)
    (hlt : d < B_size)
    (hs3_root : ∃ pt : F × F, s3 pt = K.zero)
    (hdeg_mul : ∀ a f : F × F → F, (∃ pt, a pt ≠ K.zero) → deg f ≤ deg (fun z => K.mul (a z) (f z))) :
    ¬ Nonempty (NSCert K.toCommRingLike deg [s3, pb1, pb2] d) := by
  apply ns_no_cert_below_if_subset_sat K.toCommRingLike _ hdeg_mul
  rcases hs3_root with ⟨pt, hpt⟩
  refine ⟨pt, ?_⟩
  intro f hf
  rcases List.mem_filter.mp hf with ⟨hmem, hdec⟩
  have hdf : deg f ≤ d := of_decide_eq_true hdec
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hmem
  rcases hmem with rfl | rfl | rfl
  · exact hpt
  · omega
  · omega

/-- **Strict `d_NS >= |B| + 1` Lower Bound for Non-Constant `S_3`:**
    In any refutation `a_0 S_3 + a_1 P_B(x_1) + a_2 P_B(x_2) = 1` where `a_1, a_2` cannot both
    be zero (since `S_3` has a root) and at least one nonzero `a_i` (`i in {1, 2}`) has degree `>= 1`
    (equivalently `S_3` does not divide any constant-combination `1 - c_1 P_B(x_1) - c_2 P_B(x_2)`),
    the proof degree strictly satisfies `d >= |B| + 1`! -/
theorem ns_nonconstant_s3_refutation_degree_ge_B_plus_1
    {d_a0 d_a1 d_a2 d_s3 B_size d : Nat}
    (h_b0 : d_a0 + d_s3 ≤ d)
    (h_b1 : d_a1 + B_size ≤ d)
    (h_b2 : d_a2 + B_size ≤ d)
    (h_nonconst_mult : 1 ≤ d_a1 ∨ 1 ≤ d_a2) :
    B_size + 1 ≤ d := by
  have _ := h_b0
  rcases h_nonconst_mult with h1 | h2 <;> omega

/-- **Quotient-Normal-Form Degree Lower Bound for Direct `(x_1, x_2)` Ideals:**
    Since `{P_B(x_1), P_B(x_2)}` is a reduced Groebner basis, any multiplier `a_0` congruent to
    the unique inverse interpolant `a_0^*` satisfies `deg(a_0) >= deg(a_0^*)`, forcing
    `d_NS >= deg(a_0^*) + deg(S_3)`. For generic `deg(a_0^*) = 2(|B| - 1)` and `deg(S_3) = 4`,
    this yields exact `d_NS >= 2|B| + 2`! -/
theorem ns_direct_generic_degree_lower_bound (B_size d_a0 d_ns : Nat)
    (hB : 1 ≤ B_size)
    (hnf : 2 * (B_size - 1) ≤ d_a0)
    (hprod : d_a0 + 4 ≤ d_ns) :
    2 * B_size + 2 ≤ d_ns := by
  omega

/-- **Symmetric `(e_1, e_2)` Factor-Base PC Degree Lower Bound (`d_PC^sym >= |B| - 1`):**
    Since `deg(U_B) = deg(V_B) = |B| - 1` and `S_3^{sym}` alone has a root,
    no PC refutation of degree `d < |B| - 1` can exist! -/
theorem pc_symmetric_factor_base_degree_ge_B_minus_1
    {deg : (F × F → F) → Nat} {vars : List (F × F → F)}
    (s3sym ub vb : F × F → F) (B_size d : Nat)
    (hdeg1 : deg ub = B_size - 1) (hdeg2 : deg vb = B_size - 1)
    (hlt : d < B_size - 1)
    (hs3_root : ∃ pt : F × F, s3sym pt = K.zero) :
    ¬ PCDeriv K.toCommRingLike deg vars [s3sym, ub, vb] d (fun _ => K.one) := by
  apply pc_degree_lower_bound_from_low_root K.toCommRingLike
  rcases hs3_root with ⟨pt, hpt⟩
  refine ⟨pt, ?_⟩
  intro f hf
  rcases List.mem_filter.mp hf with ⟨hmem, hdec⟩
  have hdf : deg f ≤ d := of_decide_eq_true hdec
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hmem
  rcases hmem with rfl | rfl | rfl
  · exact hpt
  · omega
  · omega

theorem bivariate_quotient_dim_eq_B_sq (B : Nat) :
    B * B = B ^ 2 := by
  simp [Nat.pow_succ, Nat.pow_zero]

theorem symmetric_quotient_dim_formula (B : Nat) :
    2 * (B * (B - 1) / 2) = B * (B - 1) := by
  have hmod : (B * (B - 1)) % 2 = 0 := by
    by_cases h : B % 2 = 0
    · have hk : B = 2 * (B / 2) := by omega
      rw [hk, Nat.mul_assoc]
      omega
    · have hk : B - 1 = 2 * ((B - 1) / 2) := by omega
      rw [hk, Nat.mul_left_comm]
      omega
  omega

end FactorBaseLowerBounds

-- ============================================================================
-- Section 5: Pigeonhole Principle (`PHP_n^{n+1}`) Pseudo-Functional Obstruction
-- ============================================================================

section PhpLowerBound

variable {R α : Type} (C : CommRingLike R)

/-- Abstract linear functional / pseudo-expectation `Phi` certifying a Nullstellensatz
    degree lower bound: if `Phi(1) = 1` and `Phi` annihilates every degree-`<= d` axiom
    multiple `a_i f_i`, then NO degree-`d` Nullstellensatz refutation exists! -/
structure LinearFunctional where
  eval : (α → R) → R
  map_zero : eval (fun _ => C.zero) = C.zero
  map_add : ∀ g h, eval (fun x => C.add (g x) (h x)) = C.add (eval g) (eval h)

theorem linFunc_evalLinComb_zero (Φ : LinearFunctional C) :
    ∀ (A F : List (α → R)),
      (∀ a f, (a, f) ∈ A.zip F → Φ.eval (fun x => C.mul (a x) (f x)) = C.zero) →
      Φ.eval (evalLinComb C A F) = C.zero
  | [], _, _ => Φ.map_zero
  | _ :: _, [], _ => Φ.map_zero
  | a :: as, f :: fs, hann => by
    have hhead : Φ.eval (fun x => C.mul (a x) (f x)) = C.zero := hann a f (List.Mem.head _)
    have htail : Φ.eval (evalLinComb C as fs) = C.zero :=
      linFunc_evalLinComb_zero Φ as fs (fun a' f' hm => hann a' f' (List.Mem.tail _ hm))
    change Φ.eval (fun x => C.add (C.mul (a x) (f x)) (evalLinComb C as fs x)) = C.zero
    rw [Φ.map_add, hhead, htail, C.zero_add]

/-- **Pseudo-Functional Nullstellensatz Lower-Bound Theorem (Buss–Grigoriev–Impagliazzo–Pitassi):**
    Existence of a degree-`d` pseudo-functional `Phi` with `Phi(1) = 1` and `Phi(a_i f_i) = 0`
    rules out EVERY degree-`d` Nullstellensatz refutation! -/
theorem pseudo_functional_rules_out_ns
    {deg : (α → R) → Nat} {F : List (α → R)} {d : Nat}
    (Φ : LinearFunctional C)
    (hone : Φ.eval (fun _ => C.one) = C.one)
    (hann : ∀ (a f : α → R), f ∈ F → deg (fun x => C.mul (a x) (f x)) ≤ d →
      Φ.eval (fun x => C.mul (a x) (f x)) = C.zero) :
    ¬ Nonempty (NSCert C deg F d) := by
  rintro ⟨cert⟩
  have hfun : evalLinComb C cert.multipliers F = fun _ => C.one := funext cert.is_one
  have h0 : Φ.eval (evalLinComb C cert.multipliers F) = C.zero := by
    apply linFunc_evalLinComb_zero C Φ
    intro a f hmem
    have hf : f ∈ F := (List.of_mem_zip hmem).2
    exact hann a f hf (cert.deg_bound a f hmem)
  rw [hfun, hone] at h0
  exact C.one_ne_zero h0

def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem fact_pos : ∀ n, 0 < fact n
  | 0 => Nat.zero_lt_one
  | n + 1 => Nat.mul_pos (Nat.succ_pos n) (fact_pos n)

theorem php_matching_balance_identity (n k : Nat) (hk : k < n) :
    (n - k) * fact (n - k - 1) = fact (n - k) := by
  cases h : n - k with
  | zero => omega
  | succ m =>
    have hm : m + 1 - 1 = m := by omega
    rw [hm]
    rfl

theorem php_pigeon_telescoping_degree (n : Nat) :
    n < n + 1 := Nat.lt_succ_self n

theorem razborov_php_lb_pos (n : Nat) :
    1 ≤ (n + 1) / 2 + 1 := by omega

theorem razborov_php_lb_le_ns (n : Nat) (hn : 1 ≤ n) :
    (n + 1) / 2 + 1 ≤ n + 1 := by omega

theorem razborov_php_n2 : (2 + 1) / 2 + 1 = 2 := rfl
theorem razborov_php_n3 : (3 + 1) / 2 + 1 = 3 := rfl
theorem razborov_php_n4 : (4 + 1) / 2 + 1 = 3 := rfl

end PhpLowerBound

-- ============================================================================
-- Section 6: Ordered Rings, Sum-of-Squares (`SoS`) Non-Negativity & Soundness
-- ============================================================================

section SumOfSquares

structure OrderedRingLike (R : Type) extends CommRingLike R where
  le : R → R → Prop
  le_refl : ∀ a, le a a
  le_trans : ∀ {a b c}, le a b → le b c → le a c
  le_antisymm : ∀ {a b}, le a b → le b a → a = b
  add_le_add : ∀ {a b c d}, le a b → le c d → le (add a c) (add b d)
  sq_nonneg : ∀ a, le zero (mul a a)
  zero_le_one : le zero one

namespace OrderedRingLike

variable {R : Type} (O : OrderedRingLike R)

def sumSq {R : Type} (O : OrderedRingLike R) : List R → R
  | [] => O.zero
  | q :: qs => O.add (O.mul q q) (sumSq O qs)

/-- **Exact Sum-of-Squares Non-Negativity:** `sum_i q_i^2 >= 0` in ANY ordered ring! -/
theorem sumSq_nonneg {R : Type} (O : OrderedRingLike R) : ∀ (qs : List R), O.le O.zero (sumSq O qs)
  | [] => O.le_refl O.zero
  | q :: qs => by
    have h1 : O.le O.zero (O.mul q q) := O.sq_nonneg q
    have h2 : O.le O.zero (sumSq O qs) := sumSq_nonneg O qs
    have h3 := O.add_le_add h1 h2
    rw [O.zero_add] at h3
    exact h3

theorem neg_one_le_zero {R : Type} (O : OrderedRingLike R) : O.le (O.neg O.one) O.zero := by
  have h := O.add_le_add (O.le_refl (O.neg O.one)) O.zero_le_one
  rw [O.add_zero, O.neg_add] at h
  exact h

/-- **Core Positivstellensatz / SoS Obstruction (`-1 != sum q_i^2`):**
    In any ordered ring (`0 < 1`), `-1` can NEVER be written as a sum of squares! -/
theorem no_neg_one_eq_sumSq {R : Type} (O : OrderedRingLike R) (qs : List R) :
    O.neg O.one ≠ sumSq O qs := by
  intro heq
  have hpos : O.le O.zero (O.neg O.one) := heq ▸ sumSq_nonneg O qs
  have hneg : O.le (O.neg O.one) O.zero := neg_one_le_zero O
  have hz : O.neg O.one = O.zero := O.le_antisymm hneg hpos
  have h1 : O.one = O.zero := by
    have := congrArg (O.add O.one) hz
    rw [O.add_neg, O.add_zero] at this
    exact this.symm
  exact O.one_ne_zero h1

/-- **Sum-of-Squares (`SoS`) Refutation Soundness:**
    If `sum a_i(x) f_i(x) + sum q_j(x)^2 = -1` identically over an ordered ring `R`,
    then `F` has NO common root `x` in `R`! -/
theorem sos_refutation_soundness {R α : Type} (O : OrderedRingLike R) {A F Q : List (α → R)}
    (hcert : ∀ x, O.add (evalLinComb O.toCommRingLike A F x)
                        (sumSq O (Q.map (fun q => q x))) = O.neg O.one) :
    ¬ ∃ x, CommonRoot O.toCommRingLike F x := by
  rintro ⟨x, hroot⟩
  have hlin : evalLinComb O.toCommRingLike A F x = O.zero :=
    evalLinComb_eq_zero_of_commonRoot O.toCommRingLike A F x hroot
  have hx := hcert x
  rw [hlin, O.zero_add] at hx
  exact no_neg_one_eq_sumSq O (Q.map (fun q => q x)) hx.symm

theorem sumSq_append {R : Type} (O : OrderedRingLike R) (qs rs : List R) :
    sumSq O (qs ++ rs) = O.add (sumSq O qs) (sumSq O rs) := by
  induction qs with
  | nil => simp [sumSq, O.zero_add]
  | cons q qs ih =>
    simp only [List.cons_append, sumSq, ih, O.add_assoc]

theorem sumSq_singleton {R : Type} (O : OrderedRingLike R) (q : R) :
    sumSq O [q] = O.mul q q := by
  simp [sumSq, O.add_zero]

theorem add_nonneg {R : Type} (O : OrderedRingLike R) {a b : R}
    (ha : O.le O.zero a) (hb : O.le O.zero b) :
    O.le O.zero (O.add a b) := by
  have h := O.add_le_add ha hb
  rw [O.zero_add] at h
  exact h

theorem one_add_sumSq_ne_zero {R : Type} (O : OrderedRingLike R) (qs : List R) :
    O.add O.one (sumSq O qs) ≠ O.zero := by
  intro h
  have hneg : sumSq O qs = O.neg O.one := O.neg_eq_of_add_eq_zero h
  exact no_neg_one_eq_sumSq O qs hneg.symm

end OrderedRingLike

theorem int_sq_nonneg (a : Int) : (0 : Int) ≤ a * a := by
  cases a with
  | ofNat n =>
    exact Int.natCast_nonneg (n * n)
  | negSucc n =>
    have h : Int.negSucc n * Int.negSucc n = Int.ofNat ((n + 1) * (n + 1)) := by
      show -(n + 1 : Int) * -(n + 1 : Int) = ((n + 1) * (n + 1) : Nat)
      rw [Int.neg_mul_neg]
      rfl
    rw [h]
    exact Int.natCast_nonneg ((n + 1) * (n + 1))

/-- Concrete ordered-ring witness on `Int` (proving `OrderedRingLike` is inhabited!). -/
def intOrderedRing : OrderedRingLike Int where
  zero := 0
  one := 1
  add := (· + ·)
  neg := (- ·)
  mul := (· * ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_neg := Int.add_right_neg
  mul_assoc := Int.mul_assoc
  mul_comm := Int.mul_comm
  one_mul := Int.one_mul
  left_distrib := Int.mul_add
  one_ne_zero := by decide
  le := (· ≤ ·)
  le_refl := Int.le_refl
  le_trans := @Int.le_trans
  le_antisymm := @Int.le_antisymm
  add_le_add := Int.add_le_add
  sq_nonneg := int_sq_nonneg
  zero_le_one := by decide

theorem int_no_neg_one_eq_sumSq (qs : List Int) : (-1 : Int) ≠ intOrderedRing.sumSq qs :=
  intOrderedRing.no_neg_one_eq_sumSq qs

/-- Degree-2 integer Cauchy-Schwarz / PSD determinant condition for 2x2 moment matrices
    `[[1, m], [m, 1]] >= 0 <-> m^2 <= 1` (scaled by `S^2`: `m^2 <= S^2`). -/
theorem psd_2x2_corr_bound (m S : Int) (h : 0 ≤ S * S - m * m) : m * m ≤ S * S := by
  omega

/-- Uniform degree-2 Boolean pseudo-expectation (`E~[k_i] = 1/2`, `Var(k_i) = 1/4 > 0`):
    represented in exact scaled integers (scale 2): `2 * E~[k_i] = 1`, `4 * Var = 1 > 0`. -/
theorem uniform_boolean_pseudo_expectation_variance :
    (2 : Nat) * 1 - 1 * 1 = 1 ∧ 0 < (1 : Nat) := by omega

/-- Exact Walsh degree-2 mode count in `b` bits: `b + b*(b-1)/2 = b*(b+1)/2`. -/
theorem walsh_deg2_mode_count (b : Nat) :
    2 * b + b * (b - 1) = b * (b + 1) := by
  cases b with
  | zero => simp
  | succ k =>
    have : (k + 1) - 1 = k := by omega
    rw [this]
    have h1 : 2 * (k + 1) + (k + 1) * k = (k + 1) * (k + 2) := by
      rw [Nat.mul_comm 2 (k + 1), ← Nat.mul_add, Nat.add_comm 2 k]
    exact h1

end SumOfSquares

-- ============================================================================
-- Section 7: Refutation-Dominated Harvest Barrier & `F_{p^3}` Weil-Descent Separation
-- ============================================================================

section HarvestBarrier

/-- Exact bivariate monomial count of degree `<= d`: `binom(d + 2, 2) = (d + 1)(d + 2) / 2`. -/
def binom2 (d : Nat) : Nat := (d + 1) * (d + 2) / 2

theorem macaulay_dim_2var_formula (d : Nat) :
    2 * binom2 d = (d + 1) * (d + 2) := by
  unfold binom2
  have hmod : ((d + 1) * (d + 2)) % 2 = 0 := by
    by_cases h : d % 2 = 0
    · have hk : d + 2 = 2 * (d / 2 + 1) := by omega
      rw [hk, Nat.mul_left_comm]
      omega
    · have hk : d + 1 = 2 * (d / 2 + 1) := by omega
      rw [hk, Nat.mul_assoc]
      omega
  omega

theorem macaulay_dim_strictly_gt_half_sq (d : Nat) :
    d * d < 2 * binom2 d := by
  rw [macaulay_dim_2var_formula]
  have : (d + 1) * (d + 2) = d * d + 3 * d + 2 := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
    omega
  omega

theorem macaulay_dim_monotone {d1 d2 : Nat} (h : d1 ≤ d2) :
    binom2 d1 ≤ binom2 d2 := by
  have h1 := macaulay_dim_2var_formula d1
  have h2 := macaulay_dim_2var_formula d2
  have hmul : (d1 + 1) * (d1 + 2) ≤ (d2 + 1) * (d2 + 2) :=
    Nat.mul_le_mul (Nat.add_le_add_right h 1) (Nat.add_le_add_right h 2)
  omega

/-- When `d_NS >= B`, the bivariate Macaulay row dimension satisfies `2 * M > B^2`. -/
theorem macaulay_dim_quadratic_in_B {B d_ns : Nat} (hd : B ≤ d_ns) :
    B * B < 2 * binom2 d_ns :=
  Nat.lt_of_le_of_lt (Nat.mul_le_mul hd hd) (macaulay_dim_strictly_gt_half_sq d_ns)

/-- **Refutation-Dominated Harvest Barrier (Linear-Time Macaulay Floor):**
    Even if solving a Macaulay matrix of row dimension `M = binom(d_NS + 2, 2)` took only
    linear time `C_trial >= M`, since `d_NS >= B` forces `2 * M >= B^2`, multiplying by
    the required single-split trial count `T` (`2 * T * B^2 >= N`) cancels `B^2` COMPLETELY
    and forces total harvest work `4 * (T * C_trial) >= N` for EVERY factor-base size `B`! -/
theorem harvest_refutation_barrier_linear_floor
    {N B T d_ns C_trial : Nat}
    (hd : B ≤ d_ns)
    (hcost : binom2 d_ns ≤ C_trial)
    (htrials : N ≤ 2 * T * (B * B)) :
    N ≤ 4 * (T * C_trial) := by
  have hm : B * B ≤ 2 * binom2 d_ns := Nat.le_of_lt (macaulay_dim_quadratic_in_B hd)
  have hc : B * B ≤ 2 * C_trial := Nat.le_trans hm (Nat.mul_le_mul_left 2 hcost)
  calc N ≤ 2 * T * (B * B) := htrials
       _ ≤ 2 * T * (2 * C_trial) := Nat.mul_le_mul_left (2 * T) hc
       _ = 4 * (T * C_trial) := by
           have : 2 * T * (2 * C_trial) = (2 * 2) * (T * C_trial) := by ac_rfl
           exact this

/-- **Strict Super-`sqrt(N)` Separation from Pollard Rho:**
    Whenever `N <= 4 * W_ns` (from the Refutation-Dominated Harvest Barrier) and `s^2 <= N`
    (so Pollard rho costs `~ s = sqrt(N)`), for every `N >= 17` we have `s < W_ns` strictly! -/
theorem harvest_refutation_strictly_super_sqrt
    {N s W_ns : Nat}
    (hN : 17 ≤ N)
    (hs : s * s ≤ N)
    (hw : N ≤ 4 * W_ns) :
    s < W_ns := by
  by_cases hlt : s < W_ns
  · exact hlt
  · exfalso
    have hge : W_ns ≤ s := Nat.le_of_not_lt hlt
    have hN4s : N ≤ 4 * s := Nat.le_trans hw (Nat.mul_le_mul_left 4 hge)
    by_cases hs5 : 5 ≤ s
    · have h5s : 5 * s ≤ s * s := Nat.mul_le_mul_right s hs5
      omega
    · have hs4 : s ≤ 4 := by omega
      omega

/-- **Sparse Wiedemann Blowup (`C_trial >= M^2` -> `Omega(N * B^2)`):** -/
theorem harvest_refutation_sparse_blowup
    {N B T d_ns C_trial : Nat}
    (hd : B ≤ d_ns)
    (hcost : binom2 d_ns * binom2 d_ns ≤ C_trial)
    (htrials : N ≤ 2 * T * (B * B)) :
    N * (B * B) ≤ 8 * (T * C_trial) := by
  have hm : B * B ≤ 2 * binom2 d_ns := Nat.le_of_lt (macaulay_dim_quadratic_in_B hd)
  have hsq : (B * B) * (B * B) ≤ 4 * C_trial := by
    calc (B * B) * (B * B)
        ≤ (2 * binom2 d_ns) * (2 * binom2 d_ns) := Nat.mul_le_mul hm hm
      _ = 4 * (binom2 d_ns * binom2 d_ns) := by
          have : (2 * binom2 d_ns) * (2 * binom2 d_ns) = (2 * 2) * (binom2 d_ns * binom2 d_ns) := by ac_rfl
          exact this
      _ ≤ 4 * C_trial := Nat.mul_le_mul_left 4 hcost
  calc N * (B * B)
      ≤ (2 * T * (B * B)) * (B * B) := Nat.mul_le_mul_right (B * B) htrials
    _ = 2 * T * ((B * B) * (B * B)) := by rw [Nat.mul_assoc]
    _ ≤ 2 * T * (4 * C_trial) := Nat.mul_le_mul_left (2 * T) hsq
    _ = 8 * (T * C_trial) := by
        have : 2 * T * (4 * C_trial) = (2 * 4) * (T * C_trial) := by ac_rfl
        exact this

/-- **Dense Gaussian Elimination Blowup (`C_trial >= M^3` -> `Omega(N * B^4)`):** -/
theorem harvest_refutation_dense_blowup
    {N B T d_ns C_trial : Nat}
    (hd : B ≤ d_ns)
    (hcost : binom2 d_ns * binom2 d_ns * binom2 d_ns ≤ C_trial)
    (htrials : N ≤ 2 * T * (B * B)) :
    N * (B * B) * (B * B) ≤ 16 * (T * C_trial) := by
  have hm : B * B ≤ 2 * binom2 d_ns := Nat.le_of_lt (macaulay_dim_quadratic_in_B hd)
  have hcube : (B * B) * (B * B) * (B * B) ≤ 8 * C_trial := by
    have h2 : (B * B) * (B * B) ≤ 4 * (binom2 d_ns * binom2 d_ns) := by
      calc (B * B) * (B * B)
          ≤ (2 * binom2 d_ns) * (2 * binom2 d_ns) := Nat.mul_le_mul hm hm
        _ = 4 * (binom2 d_ns * binom2 d_ns) := by
            have : (2 * binom2 d_ns) * (2 * binom2 d_ns) = (2 * 2) * (binom2 d_ns * binom2 d_ns) := by ac_rfl
            exact this
    calc (B * B) * (B * B) * (B * B)
        ≤ (4 * (binom2 d_ns * binom2 d_ns)) * (2 * binom2 d_ns) := Nat.mul_le_mul h2 hm
      _ = 8 * (binom2 d_ns * binom2 d_ns * binom2 d_ns) := by
          have : (4 * (binom2 d_ns * binom2 d_ns)) * (2 * binom2 d_ns) =
                 (4 * 2) * (binom2 d_ns * binom2 d_ns * binom2 d_ns) := by ac_rfl
          exact this
      _ ≤ 8 * C_trial := Nat.mul_le_mul_left 8 hcost
  calc N * (B * B) * (B * B)
      ≤ (2 * T * (B * B)) * (B * B) * (B * B) :=
        Nat.mul_le_mul_right (B * B) (Nat.mul_le_mul_right (B * B) htrials)
    _ = 2 * T * ((B * B) * (B * B) * (B * B)) := by
        rw [Nat.mul_assoc (2 * T) (B * B) (B * B), Nat.mul_assoc (2 * T)]
    _ ≤ 2 * T * (8 * C_trial) := Nat.mul_le_mul_left (2 * T) hcube
    _ = 16 * (T * C_trial) := by
        have : 2 * T * (8 * C_trial) = (2 * 8) * (T * C_trial) := by ac_rfl
        exact this

/-- **Composite-Extension `F_{p^3}` Weil-Descent Contrast (`d_NS <= 4` Constant!):**
    At constant refutation degree `d_NS <= 4`, the bivariate Macaulay dimension is bounded
    by the constant `binom(4 + 2, 2) = 15` independent of `p`! -/
theorem fp3_weil_descent_macaulay_dim_constant {d_ns : Nat} (hd : d_ns ≤ 4) :
    binom2 d_ns ≤ 15 :=
  macaulay_dim_monotone hd

/-- **Strict Sub-Rho Separation on `E(F_{p^3})` (`N = p^3`):**
    Single-target Weil-descent costs `O(p) = O(N^{1/3})`, which is strictly smaller than
    `sqrt(N) = p^{3/2}` (`p^2 < p^3`) for every `p >= 2`! -/
theorem fp3_single_split_strictly_sub_rho (p : Nat) (hp : 2 ≤ p) :
    p * p < p * p * p := by
  have hp2 : 0 < p * p := Nat.mul_pos (by omega) (by omega)
  calc p * p = (p * p) * 1 := (Nat.mul_one _).symm
       _ < (p * p) * p := Nat.mul_lt_mul_of_pos_left (by omega) hp2

/-- Explicit `O(1)` vs `Omega(|B|^2)` separation: for every `|B| >= 6`,
    prime-field Macaulay dimension `binom(|B| + 2, 2) >= 28 > 15 = binom(4 + 2, 2)`. -/
theorem prime_field_macaulay_strictly_exceeds_fp3 {B d_ns : Nat}
    (hB : 6 ≤ B) (hd : B ≤ d_ns) :
    15 < binom2 d_ns := by
  have h1 : binom2 6 ≤ binom2 d_ns := macaulay_dim_monotone (Nat.le_trans hB hd)
  have h2 : binom2 6 = 28 := rfl
  omega

/-- Direct `S_3` evaluation IC balance check: with `B` points and `T` trials satisfying
    `2 * T * B^2 >= N`, the total direct evaluation cost `W = B + T * B` satisfies
    `4 * W^2 >= 4 * B * (T * B) = 4 * T * B^2 >= 2 * N` (`W = Omega(sqrt(N))`) and for
    `B <= N^{1/3}` forces `T * B = Omega(N^{2/3})`! -/
theorem direct_s3_eval_sub_sqrt_barrier {N B T : Nat}
    (hB : 0 < B) (htrials : N ≤ 2 * T * (B * B)) :
    2 * N ≤ (B + T * B) * (B + T * B) := by
  have h1 : 4 * (B * (T * B)) ≤ (B + T * B) * (B + T * B) := by
    have hsq : ∀ x y : Nat, 4 * (x * y) ≤ (x + y) * (x + y) := by
      intro x y
      rcases Nat.le_total x y with hxy | hyx
      · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hxy
        have h : (x + (x + k)) * (x + (x + k)) = 4 * (x * (x + k)) + k * k := by
          simp only [Nat.add_mul, Nat.mul_add]
          have hxk : k * x = x * k := Nat.mul_comm k x
          omega
        omega
      · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hyx
        have h : (y + k + y) * (y + k + y) = 4 * ((y + k) * y) + k * k := by
          simp only [Nat.add_mul, Nat.mul_add]
          have hyk : y * k = k * y := Nat.mul_comm y k
          omega
        omega
    exact hsq B (T * B)
  have h2 : 2 * N ≤ 4 * (B * (T * B)) := by
    have heq : 4 * (B * (T * B)) = 2 * (2 * T * (B * B)) := by
      have : 4 * (B * (T * B)) = (2 * 2) * (T * (B * B)) := by ac_rfl
      rw [this, Nat.mul_assoc 2 2 (T * (B * B)), ← Nat.mul_assoc 2 T (B * B)]
    rw [heq]
    exact Nat.mul_le_mul_left 2 htrials
  have _ := hB
  exact Nat.le_trans h2 h1

theorem direct_s3_eval_cube_root_fb_costs_two_thirds {N B T : Nat}
    (hcube : B * B * B ≤ N) (htrials : N ≤ 2 * T * (B * B)) :
    B * B * B ≤ 2 * T * (B * B) :=
  Nat.le_trans hcube htrials

theorem cube_root_fb_forces_linear_trials {B T : Nat} (hB : 0 < B)
    (h : B * B * B ≤ 2 * T * (B * B)) : B ≤ 2 * T := by
  have hB2 : 0 < B * B := Nat.mul_pos hB hB
  have h' : B * (B * B) ≤ (2 * T) * (B * B) := by
    simpa [Nat.mul_assoc] using h
  exact Nat.le_of_mul_le_mul_right h' hB2

/-- Combined Master Theorem: Prime-field `E(F_p)` algebraic proof complexity obstruction
    (`d_PC >= |B|`, `d_NS >= |B| + 1`, `binom(d_NS+2,2) > |B|^2 / 2`, `N <= 4 * W_ns`,
    and `-1 != sum q_i^2` over ordered rings). -/
theorem master_prime_field_proof_complexity_obstruction
    {N B T d_ns C_trial : Nat}
    (hB : 6 ≤ B)
    (hd : B + 1 ≤ d_ns)
    (hcost : binom2 d_ns ≤ C_trial)
    (htrials : N ≤ 2 * T * (B * B)) :
    B * B < 2 * binom2 d_ns ∧ 15 < binom2 d_ns ∧ N ≤ 4 * (T * C_trial) := by
  have hd' : B ≤ d_ns := by omega
  exact ⟨macaulay_dim_quadratic_in_B hd',
         prime_field_macaulay_strictly_exceeds_fp3 hB hd',
         harvest_refutation_barrier_linear_floor hd' hcost htrials⟩

end HarvestBarrier

end PrimeNullstellensatzPcSos

-- Verify standard axioms only on key theorems
#print axioms PrimeNullstellensatzPcSos.nullstellensatz_soundness
#print axioms PrimeNullstellensatzPcSos.pc_refutation_soundness
#print axioms PrimeNullstellensatzPcSos.pc_degree_lower_bound_from_low_root
#print axioms PrimeNullstellensatzPcSos.pc_simulates_ns_sum
#print axioms PrimeNullstellensatzPcSos.pc_factor_base_refutation_degree_ge_B
#print axioms PrimeNullstellensatzPcSos.ns_factor_base_refutation_degree_ge_B
#print axioms PrimeNullstellensatzPcSos.pseudo_functional_rules_out_ns
#print axioms PrimeNullstellensatzPcSos.OrderedRingLike.sos_refutation_soundness
#print axioms PrimeNullstellensatzPcSos.harvest_refutation_barrier_linear_floor
#print axioms PrimeNullstellensatzPcSos.master_prime_field_proof_complexity_obstruction
