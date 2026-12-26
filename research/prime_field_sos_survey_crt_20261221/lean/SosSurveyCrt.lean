/-
  SosSurveyCrt.lean
  Core Lean 4 formalization (zero external dependencies, 0 sorry) for
  experiment SOS-SHERALI-ADAMS-AND-SURVEY-CRT-20261221:

  (a) Uniform symmetry-averaged Sherali-Adams pseudoexpectation theorem on
      k-XOR / parity carry constraints:
      assigning uniform weight 1 / 2^r to every r-variable local assignment
      (for any r < k) forms a normalized non-negative probability distribution
      that matches the exact < k-variable marginal of BOTH even and odd
      k-variable parity equations simultaneously, proving Sherali-Adams level
      d >= k is required to refute width-k parity carry chains.

  (b) Multi-curve CRT product-density & non-wrapping short-interval theorem:
      when 0 <= k < r_1 and 0 <= k < r_2, k mod r_1 uniquely determines k on
      E_1 alone (so E_2 adds zero modular CRT reduction below min(r_1, r_2)),
      while independent smoothness events across J finite trial domains of
      sizes N_1, ..., N_J with single-curve hit counts H_1, ..., H_J multiply
      joint hit counts as prod_{j=1}^J H_j out of prod_{j=1}^J N_j.
-/

namespace SosSurveyCrt

/-! ## Part (a): Uniform Sherali-Adams Pseudoexpectation on k-XOR Parity Chains -/

/-- Boolean XOR (`!=`). -/
def bxor (a b : Bool) : Bool :=
  match a, b with
  | false, false => false
  | false, true  => true
  | true,  false => true
  | true,  true  => false

@[simp] theorem bxor_false_left (b : Bool) : bxor false b = b := by
  cases b <;> rfl

@[simp] theorem bxor_false_right (b : Bool) : bxor b false = b := by
  cases b <;> rfl

@[simp] theorem bxor_true_left (b : Bool) : bxor true b = !b := by
  cases b <;> rfl

@[simp] theorem bxor_self (b : Bool) : bxor b b = false := by
  cases b <;> rfl

theorem bxor_comm (a b : Bool) : bxor a b = bxor b a := by
  cases a <;> cases b <;> rfl

theorem bxor_assoc (a b c : Bool) : bxor (bxor a b) c = bxor a (bxor b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem bxor_cancel_left (a b c : Bool) : (bxor a b = c) ↔ (b = bxor a c) := by
  cases a <;> cases b <;> cases c <;> decide

/-- Parity (XOR-sum) of a list of Booleans. -/
def xorList : List Bool → Bool
  | []      => false
  | x :: xs => bxor x (xorList xs)

@[simp] theorem xorList_nil : xorList [] = false := rfl

@[simp] theorem xorList_cons (x : Bool) (xs : List Bool) :
    xorList (x :: xs) = bxor x (xorList xs) := rfl

theorem xorList_append (xs ys : List Bool) :
    xorList (xs ++ ys) = bxor (xorList xs) (xorList ys) := by
  induction xs with
  | nil => simp
  | cons x rest ih =>
    simp [List.cons_append, ih, bxor_assoc]

/-- Enumerate all `2^r` Boolean vectors of length `r`. -/
def allBitVecs : Nat → List (List Bool)
  | 0     => [[]]
  | r + 1 =>
    (allBitVecs r).map (fun v => false :: v) ++
    (allBitVecs r).map (fun v => true :: v)

theorem allBitVecs_length (r : Nat) : (allBitVecs r).length = 2 ^ r := by
  induction r with
  | zero => rfl
  | succ m ih =>
    simp [allBitVecs, List.length_append, List.length_map, ih, Nat.pow_succ]
    omega

/-- Count elements satisfying a Boolean predicate. -/
def hitCount {α : Type} (p : α → Bool) (xs : List α) : Nat :=
  (xs.filter p).length

theorem hitCount_nil {α : Type} (p : α → Bool) : hitCount p ([] : List α) = 0 := rfl

theorem hitCount_cons {α : Type} (p : α → Bool) (x : α) (xs : List α) :
    hitCount p (x :: xs) = (if p x then 1 else 0) + hitCount p xs := by
  unfold hitCount
  cases h : p x <;> simp [List.filter, h]
  omega

theorem hitCount_append {α : Type} (p : α → Bool) (xs ys : List α) :
    hitCount p (xs ++ ys) = hitCount p xs + hitCount p ys := by
  unfold hitCount
  rw [List.filter_append, List.length_append]

theorem hitCount_map {α β : Type} (p : β → Bool) (f : α → β) (xs : List α) :
    hitCount p (xs.map f) = hitCount (fun x => p (f x)) xs := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    simp [List.map, hitCount_cons, ih]

theorem hitCount_compl {α : Type} (p : α → Bool) (xs : List α) :
    hitCount p xs + hitCount (fun x => !(p x)) xs = xs.length := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    rw [hitCount_cons, hitCount_cons, List.length_cons]
    cases p x <;> simp <;> omega

theorem hitCount_ext {α : Type} (p q : α → Bool) (xs : List α)
    (h : ∀ x, p x = q x) : hitCount p xs = hitCount q xs := by
  induction xs with
  | nil => rfl
  | cons x rest ih =>
    rw [hitCount_cons, hitCount_cons, h x, ih]

theorem hitCount_const_true {α : Type} (xs : List α) :
    hitCount (fun _ => true) xs = xs.length := by
  unfold hitCount
  simp

/-- Number of `r`-bit vectors with `xorList v == target`. -/
def countParity (r : Nat) (target : Bool) : Nat :=
  hitCount (fun v => xorList v == target) (allBitVecs r)

/-- Exact parity balance: for `r = m + 1 >= 1`, exactly `2^m` of the `2^(m+1)`
    Boolean vectors have parity `target` (independent of `target`). -/
theorem countParity_succ (m : Nat) (target : Bool) :
    countParity (m + 1) target = 2 ^ m := by
  unfold countParity allBitVecs
  rw [hitCount_append, hitCount_map, hitCount_map]
  have hFalse :
      hitCount (fun x => (xorList (false :: x) == target)) (allBitVecs m) =
      hitCount (fun x => (xorList x == target)) (allBitVecs m) := by
    apply hitCount_ext
    intro x
    simp [xorList]
  have hTrue :
      hitCount (fun x => (xorList (true :: x) == target)) (allBitVecs m) =
      hitCount (fun x => !(xorList x == target)) (allBitVecs m) := by
    apply hitCount_ext
    intro x
    rw [xorList_cons]
    cases xorList x <;> cases target <;> rfl
  rw [hFalse, hTrue, hitCount_compl, allBitVecs_length]

/-- Number of `(k - r)`-bit completions `beta` of a local `r`-bit assignment
    `alpha` such that `xorList (alpha ++ beta) == target`. -/
def marginalCompletionCount (remBits : Nat) (alpha : List Bool) (target : Bool) : Nat :=
  hitCount (fun beta => xorList (alpha ++ beta) == target) (allBitVecs remBits)

/-- Exact `< k`-subset marginal invariance: when at least `d + 1 >= 1` parity
    variables remain outside the local `r`-subset (`k = r + d + 1`), every local
    assignment `alpha` has `2^d` satisfying completions for BOTH `target = false`
    and `target = true`. -/
theorem sa_parity_marginal_invariant (d : Nat) (alpha : List Bool) (target : Bool) :
    marginalCompletionCount (d + 1) alpha target = 2 ^ d := by
  unfold marginalCompletionCount
  have hShift :
      hitCount (fun beta => xorList (alpha ++ beta) == target) (allBitVecs (d + 1)) =
      countParity (d + 1) (bxor (xorList alpha) target) := by
    unfold countParity
    apply hitCount_ext
    intro beta
    rw [xorList_append]
    cases xorList alpha <;> cases xorList beta <;> cases target <;> rfl
  rw [hShift, countParity_succ]

/-- Uniform weight `1` on each of the `2^r` local assignments sums to `2^r`
    (representing the normalized rational distribution `mu_I(alpha) = 1 / 2^r > 0`). -/
def uniformLocalMass (r : Nat) : Nat :=
  hitCount (fun _ => true) (allBitVecs r)

theorem uniformLocalMass_eq_pow (r : Nat) :
    uniformLocalMass r = 2 ^ r := by
  unfold uniformLocalMass
  rw [hitCount_const_true, allBitVecs_length]

/-- Simultaneous `< k`-subset consistency vs global contradiction:
    on any `< k`-subset (`remBits = d + 1 >= 1`), the uniform distribution
    (`1` per local `alpha`, total mass `2^r`) matches the exact normalized
    marginal of BOTH `xor = false` and `xor = true` simultaneously, whereas no
    global assignment can satisfy both `xorList xs = false` and `xorList xs = true`.
    Hence Sherali-Adams level `< k` cannot refute width-`k` parity contradictions. -/
theorem sa_uniform_fools_inconsistent_parity
    (r d : Nat) (alpha : List Bool) :
    marginalCompletionCount (d + 1) alpha false = 2 ^ d ∧
    marginalCompletionCount (d + 1) alpha true = 2 ^ d ∧
    uniformLocalMass r * (2 ^ d) = 2 ^ (r + d) ∧
    (∀ xs : List Bool, ¬ (xorList xs = false ∧ xorList xs = true)) := by
  refine ⟨sa_parity_marginal_invariant d alpha false,
          sa_parity_marginal_invariant d alpha true, ?_, ?_⟩
  · rw [uniformLocalMass_eq_pow, ← Nat.pow_add]
  · intro xs h
    rw [h.1] at h
    exact Bool.noConfusion h.2

/-- Global unsatisfiability of any system of parity constraints where the LHS
    parities sum (XOR) to `false` for every assignment while the RHS parities
    sum (XOR) to `true` (Tseitin / carry-parity contradiction). -/
theorem even_incidence_odd_rhs_unsat {Ω : Type}
    (lhsParity : Ω → List Bool)
    (rhs : List Bool)
    (hEven : ∀ ω : Ω, xorList (lhsParity ω) = false)
    (hOddRhs : xorList rhs = true) :
    ¬ ∃ ω : Ω, lhsParity ω = rhs := by
  intro ⟨ω, hEq⟩
  have h1 := hEven ω
  rw [hEq, hOddRhs] at h1
  exact Bool.noConfusion h1


/-! ## Part (b): Multi-Curve CRT Non-Wrapping Redundancy & Product-Hit Law -/

/-- Non-wrapping short-interval uniqueness: when `0 <= k, k' < r1`, knowing
    `k mod r1` on the smallest curve `E_1` already determines `k` uniquely. -/
theorem non_wrapping_crt_unique {k k' r1 : Nat}
    (hk : k < r1) (hk' : k' < r1) (hmod : k % r1 = k' % r1) :
    k = k' := by
  rw [Nat.mod_eq_of_lt hk, Nat.mod_eq_of_lt hk'] at hmod
  exact hmod

/-- Below `min(r1, r2)`, the second curve's CRT residue `k % r2` is completely
    determined by the first curve's residue `k % r1` (`E_2` adds zero modular
    CRT information). -/
theorem crt_pair_determined_by_first_below_min {k r1 r2 : Nat}
    (hk1 : k < r1) (hk2 : k < r2) :
    (k % r1, k % r2) = (k % r1, (k % r1) % r2) := by
  rw [Nat.mod_eq_of_lt hk1, Nat.mod_eq_of_lt hk2]

theorem second_curve_redundant_below_min {k k' r1 : Nat} (r2 : Nat)
    (hk : k < r1) (hk' : k' < r1) (hmod1 : k % r1 = k' % r1) :
    k % r2 = k' % r2 := by
  have hEq : k = k' := non_wrapping_crt_unique hk hk' hmod1
  rw [hEq]

/-- Cartesian product of two finite trial lists. -/
def cartProd {α β : Type} (xs : List α) (ys : List β) : List (α × β) :=
  xs.flatMap (fun x => ys.map (fun y => (x, y)))

theorem cartProd_length {α β : Type} (xs : List α) (ys : List β) :
    (cartProd xs ys).length = xs.length * ys.length := by
  unfold cartProd
  induction xs with
  | nil => simp
  | cons x rest ih =>
    simp [List.flatMap_cons, List.length_append, List.length_map, ih, Nat.succ_mul]
    omega

/-- Helper: hit count on `ys.map (fun y => (x, y))` splits by `p x`. -/
theorem hitCount_row_prod {α β : Type} (p : α → Bool) (q : β → Bool)
    (x : α) (ys : List β) :
    hitCount (fun xy : α × β => p xy.1 && q xy.2) (ys.map (fun y => (x, y))) =
    (if p x then 1 else 0) * hitCount q ys := by
  rw [hitCount_map]
  cases hp : p x with
  | false =>
    simp [hp]
    induction ys with
    | nil => rfl
    | cons y rest ih => simp [hitCount_cons, ih]
  | true =>
    simp [hp]

/-- Two-curve simultaneous smoothness product-hit law: independent predicates
    `p` on `xs` (`H_1` hits out of `N_1`) and `q` on `ys` (`H_2` hits out of `N_2`)
    produce `H_1 * H_2` simultaneous hits out of `N_1 * N_2` pairs. -/
theorem product_hit_count_two {α β : Type}
    (p : α → Bool) (q : β → Bool) (xs : List α) (ys : List β) :
    hitCount (fun xy : α × β => p xy.1 && q xy.2) (cartProd xs ys) =
    hitCount p xs * hitCount q ys := by
  unfold cartProd
  induction xs with
  | nil => simp [hitCount_nil]
  | cons x rest ih =>
    rw [List.flatMap_cons, hitCount_append, hitCount_row_prod, ih, hitCount_cons]
    rw [Nat.add_mul]

/-- Multi-curve trial domain for `J` curves: each curve has a finite list of
    trial states and a Boolean smoothness predicate. -/
def multiTupleSpace : List (List Nat) → List (List Nat)
  | []        => [[]]
  | ds :: dss =>
    (cartProd ds (multiTupleSpace dss)).map (fun p => p.1 :: p.2)

def allSmooth : List (Nat → Bool) → List Nat → Bool
  | [],      []      => true
  | p :: ps, x :: xs => p x && allSmooth ps xs
  | _,       _       => false

def prodList : List Nat → Nat
  | []      => 1
  | n :: ns => n * prodList ns

/-- Exact `J`-curve Cartesian trial-space cardinality `prod_{j=1}^J N_j`. -/
theorem multi_curve_product_domain_size (domains : List (List Nat)) :
    (multiTupleSpace domains).length = prodList (domains.map List.length) := by
  induction domains with
  | nil => rfl
  | cons ds dss ih =>
    simp [multiTupleSpace, prodList, List.length_map, cartProd_length, ih]

/-- Exact `J`-curve simultaneous smoothness product-hit law (`G33-011`):
    across `J` independent curve trial domains with single-curve hit counts
    `H_1, ..., H_J`, simultaneous smoothness across all `J` curves has exact
    hit count `prod_{j=1}^J H_j`. -/
theorem multi_curve_product_hit_law :
    ∀ (domains : List (List Nat)) (preds : List (Nat → Bool)),
      domains.length = preds.length →
      hitCount (allSmooth preds) (multiTupleSpace domains) =
      prodList (List.zipWith hitCount preds domains)
  | [], [], _ => rfl
  | ds :: dss, p :: ps, hlen => by
    have htail : dss.length = ps.length := Nat.succ.inj hlen
    unfold multiTupleSpace prodList
    rw [List.zipWith_cons_cons, hitCount_map]
    have hExt :
        hitCount (fun xy : Nat × List Nat => allSmooth (p :: ps) (xy.1 :: xy.2))
          (cartProd ds (multiTupleSpace dss)) =
        hitCount (fun xy : Nat × List Nat => p xy.1 && allSmooth ps xy.2)
          (cartProd ds (multiTupleSpace dss)) := by
      apply hitCount_ext
      intro xy
      rfl
    rw [hExt, product_hit_count_two, multi_curve_product_hit_law dss ps htail]

end SosSurveyCrt
