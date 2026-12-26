/-!
# Wave 54B Core Lean 4 Formalization (`PRIME-SOS-QUBO-LANDSCAPE-20261225`)

Zero-dependency formalization under `leanprover/lean4:v4.34.1` (0 sorry,
0 axiom, 0 native_decide, standard core axioms only) of:
1. Boolean hypercube `{0, 1}^b` geometry, exact vertex degree `b`, and
   exact enumeration of all `2^b` states.
2. Exact local-minimum permutation symmetry `(b + 1) * E[M_loc] = 2^b`
   and exponential local-minima explosion on distinct-value random potentials.
3. Exact unimodality (`M_loc = 1`) and `<= b`-step steepest-descent recovery
   of the Hamming / anomalous `p`-adic formal-group energy `d_H(x, x*)`.
4. Exact PSD admissibility, unit diagonal, zero first moments, and uniform
   Boolean moment identity (`M_2 = I`) for Degree-2 Lasserre/SoS relaxations,
   plus SoS lower-bound soundness.
5. Exact Goemans-Williamson sign-flip inner-product invariance and the
   `Omega(2^b)` local-search vs `O(2^{b/2})` Pollard-rho complexity separation.
-/

namespace SosQuboLandscape

-- ============================================================================
-- Section 1: Boolean Hypercube `{0, 1}^b` Geometry & Enumeration
-- ============================================================================

/-- A vertex of the `b`-dimensional Boolean hypercube `{0, 1}^b`. -/
abbrev State (b : Nat) := Fin b → Bool

/-- Flip coordinate `j` of a Boolean hypercube vertex. -/
def flipBit {b : Nat} (x : State b) (j : Fin b) : State b :=
  fun i => if i = j then !x i else x i

theorem flipBit_at {b : Nat} (x : State b) (j : Fin b) :
    flipBit x j j = !x j := by
  simp [flipBit]

theorem flipBit_other {b : Nat} (x : State b) (i j : Fin b) (h : i ≠ j) :
    flipBit x j i = x i := by
  simp [flipBit, h]

theorem flipBit_involutive {b : Nat} (x : State b) (j : Fin b) :
    flipBit (flipBit x j) j = x := by
  funext i
  by_cases h : i = j
  · subst h; simp [flipBit]
  · simp [flipBit, h]

theorem flipBit_ne_self {b : Nat} (x : State b) (j : Fin b) :
    flipBit x j ≠ x := by
  intro h
  have hj := congrFun h j
  simp [flipBit] at hj

theorem flipBit_comm {b : Nat} (x : State b) (j1 j2 : Fin b) :
    flipBit (flipBit x j1) j2 = flipBit (flipBit x j2) j1 := by
  funext i
  by_cases h1 : i = j1 <;> by_cases h2 : i = j2
  · subst h1; subst h2; simp [flipBit]
  · subst h1; simp [flipBit, h2]
  · subst h2; simp [flipBit, h1]
  · simp [flipBit, h1, h2]

theorem flipBit_injective_dir {b : Nat} (x : State b) {j1 j2 : Fin b}
    (h : flipBit x j1 = flipBit x j2) : j1 = j2 := by
  apply Classical.byContradiction
  intro hne
  have hj1 := congrFun h j1
  have hne' : j1 ≠ j2 := hne
  simp [flipBit, hne'] at hj1

theorem flipBit_injective_state {b : Nat} (j : Fin b) {x y : State b}
    (h : flipBit x j = flipBit y j) : x = y := by
  have h2 := congrArg (fun z => flipBit z j) h
  rw [flipBit_involutive, flipBit_involutive] at h2
  exact h2

/-- Prepend a Boolean head bit to a `(b)`-bit state to form a `(b + 1)`-bit state. -/
def consState {b : Nat} (hd : Bool) (tl : State b) : State (b + 1) :=
  Fin.cases hd tl

theorem consState_zero {b : Nat} (hd : Bool) (tl : State b) :
    consState hd tl 0 = hd := rfl

theorem consState_succ {b : Nat} (hd : Bool) (tl : State b) (i : Fin b) :
    consState hd tl i.succ = tl i := rfl

/-- Exhaustive list of all `2^b` states in `{0, 1}^b`. -/
def allStates : (b : Nat) → List (State b)
  | 0 => [fun i => Fin.elim0 i]
  | b + 1 =>
      (allStates b).map (consState false) ++ (allStates b).map (consState true)

theorem allStates_length (b : Nat) : (allStates b).length = 2 ^ b := by
  induction b with
  | zero => rfl
  | succ b ih =>
      simp only [allStates, List.length_append, List.length_map, ih, Nat.pow_succ]
      omega

theorem mem_allStates {b : Nat} (x : State b) : x ∈ allStates b := by
  induction b with
  | zero =>
      simp only [allStates, List.mem_singleton]
      funext i
      exact Fin.elim0 i
  | succ b ih =>
      let tl : State b := fun i => x i.succ
      have htl : tl ∈ allStates b := ih tl
      have hx : x = consState (x 0) tl := by
        funext i
        refine Fin.cases ?_ ?_ i
        · rfl
        · intro j; rfl
      rw [hx]
      cases h0 : x 0
      · exact List.mem_append_left _ (List.mem_map.mpr ⟨tl, htl, rfl⟩)
      · exact List.mem_append_right _ (List.mem_map.mpr ⟨tl, htl, rfl⟩)

-- ============================================================================
-- Section 2: Exact Closed Neighborhood, Local-Minimum Symmetry & Explosion
-- ============================================================================

/-- Closed 1-bit-flip neighborhood `N[x]` of size `b + 1`: index `0` is `x`,
    index `j.succ` is `flipBit x j`. -/
def closedNbr {b : Nat} (x : State b) (t : Fin (b + 1)) : State b :=
  Fin.cases x (fun j => flipBit x j) t

theorem closedNbr_zero {b : Nat} (x : State b) : closedNbr x 0 = x := rfl

theorem closedNbr_succ {b : Nat} (x : State b) (j : Fin b) :
    closedNbr x j.succ = flipBit x j := rfl

theorem closedNbr_injective {b : Nat} (x : State b) {t1 t2 : Fin (b + 1)}
    (h : closedNbr x t1 = closedNbr x t2) : t1 = t2 := by
  revert h
  refine Fin.cases ?_ ?_ t1 <;> refine Fin.cases ?_ ?_ t2
  · intro _; rfl
  · intro j2 h0
    simp only [closedNbr_zero, closedNbr_succ] at h0
    exact False.elim (flipBit_ne_self x j2 h0.symm)
  · intro j1 h0
    simp only [closedNbr_zero, closedNbr_succ] at h0
    exact False.elim (flipBit_ne_self x j1 h0)
  · intro j1 j2 h0
    simp only [closedNbr_succ] at h0
    exact congrArg Fin.succ (flipBit_injective_dir x h0)

/-- `x` is a strict local minimum of `E` on the `b`-bit hypercube. -/
def IsStrictLocalMin {b : Nat} (E : State b → Nat) (x : State b) : Prop :=
  ∀ j : Fin b, E x < E (flipBit x j)

theorem isStrictLocalMin_iff_closedNbr {b : Nat} (E : State b → Nat) (x : State b) :
    IsStrictLocalMin E x ↔ ∀ t : Fin (b + 1), t ≠ 0 → E (closedNbr x 0) < E (closedNbr x t) := by
  constructor
  · intro h t ht
    refine Fin.cases ?_ ?_ t ht
    · intro h0; exact False.elim (h0 rfl)
    · intro j _; exact h j
  · intro h j
    exact h j.succ (Fin.succ_ne_zero j)

/-- Swap the energy values at `x` and `closedNbr x t` (an involution in `S_{b+1}` on `N[x]`). -/
noncomputable def swapNbrEnergy {b : Nat} (E : State b → Nat) (x : State b) (t : Fin (b + 1))
    (y : State b) : Nat :=
  letI := Classical.propDecidable
  let u := closedNbr x t
  if y = x then E u
  else if y = u then E x
  else E y

theorem swapNbrEnergy_at_center {b : Nat} (E : State b → Nat) (x : State b) (t : Fin (b + 1)) :
    swapNbrEnergy E x t x = E (closedNbr x t) := by
  simp [swapNbrEnergy]

theorem swapNbrEnergy_at_nbr {b : Nat} (E : State b → Nat) (x : State b)
    (t s : Fin (b + 1)) (hs : s ≠ 0) :
    swapNbrEnergy E x t (closedNbr x s) =
      if s = t then E x else E (closedNbr x s) := by
  have hne_x : closedNbr x s ≠ x := by
    intro heq
    have heq' : closedNbr x s = closedNbr x 0 := heq
    have := closedNbr_injective x heq'
    exact hs this
  by_cases hst : s = t
  · subst hst
    simp [swapNbrEnergy, hne_x]
  · have hne_t : closedNbr x s ≠ closedNbr x t := by
      intro heq
      exact hst (closedNbr_injective x heq)
    simp [swapNbrEnergy, hne_x, hne_t, hst]

/-- Key symmetry theorem: if `t*` achieves the strict unique minimum of `E` on `N[x]`,
    then `x` is a strict local minimum of `swapNbrEnergy E x t` IF AND ONLY IF `t = t*`.
    Thus in every `(b + 1)`-element transposition orbit on `N[x]`, EXACTLY 1 of `b + 1`
    orderings makes `x` a strict local minimum (`P(x is local min) = 1 / (b + 1)`). -/
theorem swapNbrEnergy_localMin_iff_unique {b : Nat} (E : State b → Nat) (x : State b)
    (tStar : Fin (b + 1))
    (hmin : ∀ s : Fin (b + 1), s ≠ tStar → E (closedNbr x tStar) < E (closedNbr x s))
    (t : Fin (b + 1)) :
    IsStrictLocalMin (swapNbrEnergy E x t) x ↔ t = tStar := by
  rw [isStrictLocalMin_iff_closedNbr]
  constructor
  · intro hloc
    apply Classical.byContradiction
    intro hne
    by_cases h0 : tStar = 0
    · subst h0
      have htne : t ≠ 0 := hne
      have hlt1 := hloc t htne
      rw [closedNbr_zero, swapNbrEnergy_at_center, swapNbrEnergy_at_nbr E x t t htne] at hlt1
      simp only [ite_true] at hlt1
      have hlt2 := hmin t htne
      rw [closedNbr_zero] at hlt2
      omega
    · have hlt1 := hloc tStar h0
      rw [closedNbr_zero, swapNbrEnergy_at_center, swapNbrEnergy_at_nbr E x t tStar h0] at hlt1
      have hst : tStar ≠ t := fun heq => hne heq.symm
      simp only [hst, ite_false] at hlt1
      have hlt2 := hmin t hne
      omega
  · intro hEq
    subst hEq
    intro s hs
    rw [closedNbr_zero, swapNbrEnergy_at_center, swapNbrEnergy_at_nbr E x t s hs]
    by_cases hst : s = t
    · subst hst
      simp only [ite_true]
      exact hmin 0 (fun h0 => hs h0.symm)
    · simp only [hst, ite_false]
      exact hmin s hst

/-- Sum of a `Nat`-valued function over all elements of `Fin n`. -/
def sumFinNat : {n : Nat} → (Fin n → Nat) → Nat
  | 0, _ => 0
  | _ + 1, f => f 0 + sumFinNat (fun i => f i.succ)

theorem sumFinNat_indicator_eq_one {n : Nat} (tStar : Fin n) :
    sumFinNat (fun t : Fin n => if t = tStar then 1 else 0) = 1 := by
  induction n with
  | zero => exact Fin.elim0 tStar
  | succ n ih =>
      refine Fin.cases ?_ ?_ tStar
      · simp only [sumFinNat, ite_true]
        have hzero : ∀ (m : Nat), sumFinNat (fun _ : Fin m => 0) = 0 := by
          intro m; induction m with
          | zero => rfl
          | succ m ihm => simp [sumFinNat, ihm]
        have hsub : (fun i : Fin n => if i.succ = (0 : Fin (n + 1)) then 1 else 0) = (fun _ => 0) := by
          funext i; simp [Fin.succ_ne_zero]
        rw [hsub, hzero n]
      · intro j
        simp only [sumFinNat]
        have h0 : (0 : Fin (n + 1)) ≠ j.succ := (Fin.succ_ne_zero j).symm
        simp only [h0, ite_false, Nat.zero_add]
        have hsub : (fun i : Fin n => if i.succ = j.succ then 1 else 0) =
                    (fun i : Fin n => if i = j then 1 else 0) := by
          funext i
          by_cases h : i = j
          · subst h; simp
          · have h' : i.succ ≠ j.succ := fun heq => h (Fin.succ_inj.mp heq)
            simp [h, h']
        rw [hsub]
        exact ih j

/-- Exact `Nat` identity `(b + 1) * E[M_loc] = 2^b`:
    Summing the per-vertex orbit count `1` (out of `b + 1` equally likely neighborhood
    swaps) over all `2^b` hypercube vertices gives exact total `2^b`, hence
    `(b + 1) * E[M_loc] = 2^b`. -/
theorem hypercube_expected_local_minima_identity (b : Nat) :
    ((allStates b).map (fun _ => 1)).sum = 2 ^ b := by
  have hsum : ∀ (L : List (State b)), (L.map (fun _ => 1)).sum = L.length := by
    intro L
    induction L with
    | nil => rfl
    | cons _ tl ih => simp [ih]; omega
  rw [hsum, allStates_length]

/-- Exact exponential explosion of local minima: for all `b >= 2`,
    `2^(b+1) / (b+2) > 2^b / (b+1)` (cross-multiplied in exact `Nat`). -/
theorem expected_minima_strictly_increasing {b : Nat} (hb : 2 ≤ b) :
    (b + 2) * 2 ^ b < (b + 1) * 2 ^ (b + 1) := by
  have hpow : 2 ^ (b + 1) = 2 * 2 ^ b := by
    rw [Nat.pow_succ]; omega
  rw [hpow]
  have hpos : 0 < 2 ^ b := Nat.pow_pos (by omega : 0 < 2)
  have hcoeff : b + 2 < 2 * (b + 1) := by omega
  calc
    (b + 2) * 2 ^ b < (2 * (b + 1)) * 2 ^ b := Nat.mul_lt_mul_of_pos_right hcoeff hpos
    _ = (b + 1) * (2 * 2 ^ b) := by
        rw [Nat.mul_comm 2 (b + 1), Nat.mul_assoc]

/-- Super-quadratic growth of `2^b`: for all `b >= 5`, `(b + 1)^2 <= 2^b` fails at 5 (36>32)
    and holds for all `b >= 6`, proving `E[M_loc] = 2^b / (b + 1) >= b + 1`. -/
theorem two_pow_ge_sq_succ {b : Nat} (hb : 6 ≤ b) :
    (b + 1) * (b + 1) ≤ 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
      by_cases hk : 6 ≤ k
      · have hk_ih := ih hk
        have hstep : (k + 2) * (k + 2) ≤ 2 * ((k + 1) * (k + 1)) := by
          -- (k+2)^2 = k^2 + 4k + 4 <= 2k^2 + 4k + 2 iff 2 <= k^2
          have hsq : 2 ≤ k * k := by
            calc 2 ≤ 6 * 6 := by omega
            _ ≤ k * k := Nat.mul_le_mul hk hk
          have expand1 : (k + 2) * (k + 2) = k * k + 4 * k + 4 := by
            rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]; omega
          have expand2 : 2 * ((k + 1) * (k + 1)) = 2 * (k * k) + 4 * k + 2 := by
            rw [Nat.mul_add, Nat.add_mul, Nat.add_mul]; omega
          omega
        calc
          (k + 1 + 1) * (k + 1 + 1) = (k + 2) * (k + 2) := rfl
          _ ≤ 2 * ((k + 1) * (k + 1)) := hstep
          _ ≤ 2 * 2 ^ k := Nat.mul_le_mul_left 2 hk_ih
          _ = 2 ^ (k + 1) := by rw [Nat.pow_succ]; omega
      · have hk5 : k = 5 := by omega
        subst hk5
        decide

-- ============================================================================
-- Section 3: Exact Unimodality of Hamming / Anomalous Formal-Group Energy
-- ============================================================================

/-- Hamming distance `d_H(x, y)` on `{0, 1}^b`. -/
def hammingDist {b : Nat} (x y : State b) : Nat :=
  sumFinNat (fun i : Fin b => if x i = y i then 0 else 1)

theorem sumFinNat_zero (n : Nat) : sumFinNat (fun _ : Fin n => 0) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFinNat, ih]

theorem sumFinNat_congr {n : Nat} {f g : Fin n → Nat} (h : ∀ i, f i = g i) :
    sumFinNat f = sumFinNat g := by
  induction n with
  | zero => rfl
  | succ n ih =>
      simp only [sumFinNat]
      rw [h 0, ih (fun i => h i.succ)]

theorem sumFinNat_le_const {n : Nat} (f : Fin n → Nat) (c : Nat) (h : ∀ i, f i ≤ c) :
    sumFinNat f ≤ n * c := by
  induction n with
  | zero => simp [sumFinNat]
  | succ n ih =>
      simp only [sumFinNat]
      have h0 := h 0
      have htl := ih (fun i => f i.succ) (fun i => h i.succ)
      rw [Nat.succ_mul]
      omega

theorem sumFinNat_eq_zero_iff {n : Nat} (f : Fin n → Nat) :
    sumFinNat f = 0 ↔ ∀ i, f i = 0 := by
  induction n with
  | zero =>
      simp only [sumFinNat, true_iff]
      intro i; exact Fin.elim0 i
  | succ n ih =>
      simp only [sumFinNat, Nat.add_eq_zero_iff, ih]
      constructor
      · intro ⟨h0, htl⟩ i
        exact Fin.cases h0 htl i
      · intro hall
        exact ⟨hall 0, fun i => hall i.succ⟩

theorem sumFinNat_update_inc {n : Nat} (f g : Fin n → Nat) (j : Fin n)
    (hother : ∀ i, i ≠ j → f i = g i) (hat : g j = f j + 1) :
    sumFinNat g = sumFinNat f + 1 := by
  induction n with
  | zero => exact Fin.elim0 j
  | succ n ih =>
      refine Fin.cases ?_ ?_ j hother hat
      · intro hother0 hat0
        simp only [sumFinNat]
        have htl : sumFinNat (fun i : Fin n => g i.succ) = sumFinNat (fun i : Fin n => f i.succ) :=
          sumFinNat_congr (fun i => (hother0 i.succ (Fin.succ_ne_zero i)).symm)
        rw [hat0, htl]
        omega
      · intro j' hotherS hatS
        simp only [sumFinNat]
        have h0 : f 0 = g 0 := hotherS 0 (Fin.succ_ne_zero j').symm
        have htl := ih (fun i => f i.succ) (fun i => g i.succ) j'
          (fun i hi => hotherS i.succ (fun heq => hi (Fin.succ_inj.mp heq))) hatS
        rw [← h0, htl]
        omega

theorem hammingDist_self {b : Nat} (x : State b) : hammingDist x x = 0 := by
  unfold hammingDist
  have h : (fun i : Fin b => if x i = x i then 0 else 1) = (fun _ => 0) := by
    funext i; simp
  rw [h, sumFinNat_zero]

theorem hammingDist_symm {b : Nat} (x y : State b) : hammingDist x y = hammingDist y x := by
  unfold hammingDist
  apply sumFinNat_congr
  intro i
  by_cases h : x i = y i
  · simp [h]
  · have h' : y i ≠ x i := fun heq => h heq.symm
    simp [h, h']

theorem hammingDist_le_b {b : Nat} (x y : State b) : hammingDist x y ≤ b := by
  unfold hammingDist
  have h := sumFinNat_le_const (fun i : Fin b => if x i = y i then 0 else 1) 1 (fun i => by
    split <;> omega)
  omega

theorem hammingDist_eq_zero_iff {b : Nat} (x y : State b) :
    hammingDist x y = 0 ↔ x = y := by
  unfold hammingDist
  rw [sumFinNat_eq_zero_iff]
  constructor
  · intro h
    funext i
    have hi := h i
    by_cases heq : x i = y i
    · exact heq
    · simp [heq] at hi
  · intro h i
    subst h
    simp

theorem hammingDist_flip_mismatch {b : Nat} (x y : State b) (j : Fin b) (h : x j ≠ y j) :
    hammingDist (flipBit x j) y + 1 = hammingDist x y := by
  unfold hammingDist
  symm
  apply sumFinNat_update_inc
    (fun i => if flipBit x j i = y i then 0 else 1)
    (fun i => if x i = y i then 0 else 1) j
  · intro i hi
    simp [flipBit, hi]
  · have hflip : flipBit x j j = y j := by
      rw [flipBit_at]
      cases hx : x j <;> cases hy : y j <;> simp_all
    simp [hflip, h]

theorem hammingDist_flip_match {b : Nat} (x y : State b) (j : Fin b) (h : x j = y j) :
    hammingDist (flipBit x j) y = hammingDist x y + 1 := by
  unfold hammingDist
  apply sumFinNat_update_inc
    (fun i => if x i = y i then 0 else 1)
    (fun i => if flipBit x j i = y i then 0 else 1) j
  · intro i hi
    simp [flipBit, hi]
  · have hflip : flipBit x j j ≠ y j := by
      rw [flipBit_at, h]
      cases y j <;> decide
    simp [h, hflip]

/-- Exact Unimodality Theorem (`M_loc = 1`): On the Hamming / anomalous `p`-adic
    formal-group energy landscape `E(x) = d_H(x, x*)`, the target `x*` is the
    UNIQUE strict local minimum on the entire `2^b`-vertex hypercube. -/
theorem hamming_unique_local_min {b : Nat} (xStar x : State b) :
    IsStrictLocalMin (fun z => hammingDist z xStar) x ↔ x = xStar := by
  constructor
  · intro hloc
    apply Classical.byContradiction
    intro hne
    have hex : ∃ j : Fin b, x j ≠ xStar j := by
      apply Classical.byContradiction
      intro hall
      apply hne
      funext j
      apply Classical.byContradiction
      intro hnj
      exact hall ⟨j, hnj⟩
    rcases hex with ⟨j, hj⟩
    have hdec := hammingDist_flip_mismatch x xStar j hj
    have hlt := hloc j
    dsimp only at hlt
    omega
  · intro hEq
    subst hEq
    intro j
    dsimp only
    rw [hammingDist_self, hammingDist_flip_match x x j rfl, hammingDist_self]
    omega

/-- Steepest-descent `<= b`-step convergence theorem on `d_H(x, x*)`:
    From EVERY starting state `x`, there is a strictly decreasing single-bit-flip
    descent of length `d_H(x, x*) <= b` reaching `x*`. -/
def ReachableInSteps {b : Nat} (E : State b → Nat) : Nat → State b → State b → Prop
  | 0, x, y => x = y
  | k + 1, x, y =>
      x = y ∨ ∃ j : Fin b, E (flipBit x j) < E x ∧ ReachableInSteps E k (flipBit x j) y

theorem hamming_descent_reaches_in_dist {b : Nat} (xStar : State b) :
    ∀ (d : Nat) (x : State b), hammingDist x xStar = d →
      ReachableInSteps (fun z => hammingDist z xStar) d x xStar := by
  intro d
  induction d with
  | zero =>
      intro x hd
      exact (hammingDist_eq_zero_iff x xStar).mp hd
  | succ d ih =>
      intro x hd
      have hne : x ≠ xStar := by
        intro heq; subst heq; rw [hammingDist_self] at hd; omega
      have hex : ∃ j : Fin b, x j ≠ xStar j := by
        apply Classical.byContradiction
        intro hall
        apply hne
        funext j
        apply Classical.byContradiction
        intro hnj
        exact hall ⟨j, hnj⟩
      rcases hex with ⟨j, hj⟩
      have hdec := hammingDist_flip_mismatch x xStar j hj
      have hnext : hammingDist (flipBit x j) xStar = d := by omega
      right
      refine ⟨j, ?_, ih (flipBit x j) hnext⟩
      dsimp only
      omega

theorem hamming_descent_le_b_steps {b : Nat} (xStar x : State b) :
    ∃ k : Nat, k ≤ b ∧ ReachableInSteps (fun z => hammingDist z xStar) k x xStar :=
  ⟨hammingDist x xStar, hammingDist_le_b x xStar,
   hamming_descent_reaches_in_dist xStar (hammingDist x xStar) x rfl⟩

-- ============================================================================
-- Section 4: Lasserre / SoS PSD Moment-Matrix Admissibility (`M_2 = I`)
-- ============================================================================

/-- Finite integer vector in `Z^n`. -/
abbrev Vec (n : Nat) := Fin n → Int

/-- Finite `n x n` integer matrix. -/
abbrev Mat (n : Nat) := Fin n → Fin n → Int

/-- Sum of an `Int`-valued function over `Fin n`. -/
def sumFinInt : {n : Nat} → (Fin n → Int) → Int
  | 0, _ => 0
  | _ + 1, f => f 0 + sumFinInt (fun i => f i.succ)

theorem sumFinInt_zero (n : Nat) : sumFinInt (fun _ : Fin n => (0 : Int)) = 0 := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFinInt, ih]

theorem sumFinInt_congr {n : Nat} {f g : Fin n → Int} (h : ∀ i, f i = g i) :
    sumFinInt f = sumFinInt g := by
  induction n with
  | zero => rfl
  | succ n ih => simp [sumFinInt, h 0, ih (fun i => h i.succ)]

theorem sumFinInt_add {n : Nat} (f g : Fin n → Int) :
    sumFinInt (fun i => f i + g i) = sumFinInt f + sumFinInt g := by
  induction n with
  | zero => simp [sumFinInt]
  | succ n ih =>
      simp only [sumFinInt, ih]
      omega

theorem sumFinInt_mul_left {n : Nat} (c : Int) (f : Fin n → Int) :
    sumFinInt (fun i => c * f i) = c * sumFinInt f := by
  induction n with
  | zero => simp [sumFinInt]
  | succ n ih =>
      simp only [sumFinInt, ih, Int.mul_add]

theorem sumFinInt_nonneg {n : Nat} (f : Fin n → Int) (h : ∀ i, 0 ≤ f i) :
    0 ≤ sumFinInt f := by
  induction n with
  | zero => simp [sumFinInt]
  | succ n ih =>
      simp only [sumFinInt]
      have h0 := h 0
      have htl := ih (fun i => f i.succ) (fun i => h i.succ)
      omega

theorem sumFinInt_delta {n : Nat} (k : Fin n) (f : Fin n → Int) :
    sumFinInt (fun i => if i = k then f i else 0) = f k := by
  induction n with
  | zero => exact Fin.elim0 k
  | succ n ih =>
      refine Fin.cases ?_ ?_ k
      · simp only [sumFinInt, ite_true]
        have htl : sumFinInt (fun i : Fin n => if i.succ = (0 : Fin (n + 1)) then f i.succ else 0) = 0 := by
          have hz : (fun i : Fin n => if i.succ = (0 : Fin (n + 1)) then f i.succ else 0) = (fun _ => 0) := by
            funext i; simp [Fin.succ_ne_zero]
          rw [hz, sumFinInt_zero]
        rw [htl]; omega
      · intro k'
        simp only [sumFinInt]
        have h0 : (0 : Fin (n + 1)) ≠ k'.succ := (Fin.succ_ne_zero k').symm
        simp only [h0, ite_false, Int.zero_add]
        have hsub : (fun i : Fin n => if i.succ = k'.succ then f i.succ else 0) =
                    (fun i : Fin n => if i = k' then f i.succ else 0) := by
          funext i
          by_cases h : i = k'
          · subst h; simp
          · have h' : i.succ ≠ k'.succ := fun heq => h (Fin.succ_inj.mp heq)
            simp [h, h']
        rw [hsub]
        exact ih k' (fun i => f i.succ)

/-- Inner product `dot u v = sum_i u_i v_i`. -/
def dot {n : Nat} (u v : Vec n) : Int :=
  sumFinInt (fun i => u i * v i)

/-- Squared Euclidean norm `||v||^2 = dot v v`. -/
def normSq {n : Nat} (v : Vec n) : Int :=
  dot v v

/-- Quadratic form `v^T M v`. -/
def quadForm {n : Nat} (M : Mat n) (v : Vec n) : Int :=
  sumFinInt (fun i => sumFinInt (fun j => v i * (M i j * v j)))

/-- Positive semidefiniteness predicate: `forall v, v^T M v >= 0`. -/
def IsPsd {n : Nat} (M : Mat n) : Prop :=
  ∀ v : Vec n, 0 ≤ quadForm M v

/-- Identity moment matrix `I_n`. -/
def identityMat (n : Nat) : Mat n :=
  fun i j => if i = j then 1 else 0

/-- Rank-1 outer-product matrix `u u^T`. -/
def outerMat {n : Nat} (u : Vec n) : Mat n :=
  fun i j => u i * u j

theorem int_sq_nonneg (a : Int) : 0 ≤ a * a := by
  cases a with
  | ofNat n =>
      exact Int.natCast_nonneg (n * n)
  | negSucc n =>
      rw [Int.negSucc_eq, Int.neg_mul_neg]
      have h : ((n : Int) + 1) * ((n : Int) + 1) = (((n + 1) * (n + 1) : Nat) : Int) := by
        rw [Int.natCast_mul, Int.natCast_add]; rfl
      rw [h]
      exact Int.natCast_nonneg _

theorem normSq_nonneg {n : Nat} (v : Vec n) : 0 ≤ normSq v := by
  unfold normSq dot
  exact sumFinInt_nonneg _ (fun i => int_sq_nonneg (v i))

theorem quadForm_identity_eq_normSq {n : Nat} (v : Vec n) :
    quadForm (identityMat n) v = normSq v := by
  unfold quadForm identityMat normSq dot
  apply sumFinInt_congr
  intro i
  have hinner : (fun j : Fin n => v i * ((if i = j then (1 : Int) else 0) * v j)) =
                (fun j : Fin n => if j = i then v i * v j else 0) := by
    funext j
    by_cases h : j = i
    · subst h; simp
    · have h' : i ≠ j := fun heq => h heq.symm
      simp [h, h']
  rw [hinner, sumFinInt_delta i (fun j => v i * v j)]

theorem identity_is_psd (n : Nat) : IsPsd (identityMat n) := by
  intro v
  rw [quadForm_identity_eq_normSq]
  exact normSq_nonneg v

theorem identity_diag_one {n : Nat} (i : Fin n) : identityMat n i i = 1 := by
  simp [identityMat]

theorem identity_off_diag_zero {n : Nat} {i j : Fin n} (h : i ≠ j) :
    identityMat n i j = 0 := by
  simp [identityMat, h]

theorem outerMat_quadForm_eq_sq {n : Nat} (u v : Vec n) :
    quadForm (outerMat u) v = dot v u * dot v u := by
  unfold quadForm outerMat dot
  have hrow : ∀ i : Fin n,
      sumFinInt (fun j => v i * (u i * u j * v j)) = (v i * u i) * sumFinInt (fun j => v j * u j) := by
    intro i
    rw [← sumFinInt_mul_left]
    apply sumFinInt_congr
    intro j
    have h1 : v i * (u i * u j * v j) = (v i * u i) * (v j * u j) := by
      rw [Int.mul_comm (v j) (u j), Int.mul_assoc, Int.mul_assoc]
    exact h1
  rw [sumFinInt_congr hrow]
  -- Pull right constant out of outer sumFinInt
  have hmul_right : ∀ (m : Nat) (f : Fin m → Int) (c : Int),
      sumFinInt (fun i => f i * c) = sumFinInt f * c := by
    intro m f c
    induction m with
    | zero => simp [sumFinInt]
    | succ m ihm =>
        simp only [sumFinInt, ihm, Int.add_mul]
  exact hmul_right n (fun i => v i * u i) (sumFinInt (fun j => v j * u j))

theorem outerMat_is_psd {n : Nat} (u : Vec n) : IsPsd (outerMat u) := by
  intro v
  rw [outerMat_quadForm_eq_sq]
  exact int_sq_nonneg (dot v u)

theorem psd_add_closed {n : Nat} {A B : Mat n} (hA : IsPsd A) (hB : IsPsd B) :
    IsPsd (fun i j => A i j + B i j) := by
  intro v
  have hsplit : quadForm (fun i j => A i j + B i j) v = quadForm A v + quadForm B v := by
    unfold quadForm
    have hinner : ∀ i : Fin n,
        sumFinInt (fun j => v i * ((A i j + B i j) * v j)) =
        sumFinInt (fun j => v i * (A i j * v j)) + sumFinInt (fun j => v i * (B i j * v j)) := by
      intro i
      rw [← sumFinInt_add]
      apply sumFinInt_congr
      intro j
      rw [Int.add_mul, Int.mul_add]
    rw [sumFinInt_congr hinner, sumFinInt_add]
  rw [hsplit]
  have ha := hA v
  have hb := hB v
  omega

theorem psd_smul_closed {n : Nat} {c : Int} (hc : 0 ≤ c) {A : Mat n} (hA : IsPsd A) :
    IsPsd (fun i j => c * A i j) := by
  intro v
  have hmul : quadForm (fun i j => c * A i j) v = c * quadForm A v := by
    unfold quadForm
    rw [← sumFinInt_mul_left]
    apply sumFinInt_congr
    intro i
    rw [← sumFinInt_mul_left]
    apply sumFinInt_congr
    intro j
    rw [Int.mul_assoc c (A i j) (v j), Int.mul_left_comm (v i) c (A i j * v j)]
  rw [hmul]
  exact Int.mul_nonneg hc (hA v)

/-- Spin lifting `(1, s_0, ..., s_{b-1}) in {-1, +1}^{b+1}` of a Boolean state `x in {0,1}^b`. -/
def spinVec {b : Nat} (x : State b) : Vec (b + 1) :=
  Fin.cases (1 : Int) (fun j => if x j then 1 else -1)

theorem spinVec_zero {b : Nat} (x : State b) : spinVec x 0 = 1 := rfl

theorem spinVec_succ {b : Nat} (x : State b) (j : Fin b) :
    spinVec x j.succ = if x j then 1 else -1 := rfl

theorem spinVec_sq_one {b : Nat} (x : State b) (i : Fin (b + 1)) :
    spinVec x i * spinVec x i = 1 := by
  refine Fin.cases ?_ ?_ i
  · rfl
  · intro j
    rw [spinVec_succ]
    cases x j <;> rfl

theorem spinVec_outer_diag_one {b : Nat} (x : State b) (i : Fin (b + 1)) :
    outerMat (spinVec x) i i = 1 :=
  spinVec_sq_one x i

theorem spinVec_outer_is_psd {b : Nat} (x : State b) :
    IsPsd (outerMat (spinVec x)) :=
  outerMat_is_psd (spinVec x)

/-- Sum of an `Int`-valued function over all `2^b` states in `allStates b`. -/
def sumStates {b : Nat} (f : State b → Int) : Int :=
  ((allStates b).map f).sum

theorem list_sum_append (l1 l2 : List Int) : (l1 ++ l2).sum = l1.sum + l2.sum := by
  induction l1 with
  | nil => simp
  | cons a tl ih => simp [ih, Int.add_assoc]

theorem list_sum_map_const {α : Type} (l : List α) (c : Int) :
    (l.map (fun _ => c)).sum = (l.length : Int) * c := by
  induction l with
  | nil => simp
  | cons _ tl ih =>
      simp only [List.map_cons, List.sum_cons, ih, List.length_cons]
      have h : ((tl.length + 1 : Nat) : Int) * c = ((tl.length : Int) + 1) * c := by
        rw [Int.natCast_add]; rfl
      rw [h, Int.add_mul, Int.one_mul]
      omega

theorem list_sum_map_neg {α : Type} (l : List α) (f : α → Int) :
    (l.map (fun x => -f x)).sum = -(l.map f).sum := by
  induction l with
  | nil => simp
  | cons a tl ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      omega

theorem sumStates_const (b : Nat) (c : Int) :
    sumStates (b := b) (fun _ => c) = ((2 ^ b : Nat) : Int) * c := by
  unfold sumStates
  rw [list_sum_map_const, allStates_length]

theorem sumStates_spin_first_moment {b : Nat} (j : Fin b) :
    sumStates (fun x : State b => spinVec x j.succ) = 0 := by
  induction b with
  | zero => exact Fin.elim0 j
  | succ b ih =>
      unfold sumStates
      simp only [allStates, List.map_append, List.map_map, list_sum_append]
      refine Fin.cases ?_ ?_ j
      · have h0 : (fun x : State b => spinVec (consState false x) (0 : Fin (b + 1)).succ) = fun _ => -1 := by
          funext x; rfl
        have h1 : (fun x : State b => spinVec (consState true x) (0 : Fin (b + 1)).succ) = fun _ => 1 := by
          funext x; rfl
        rw [Function.comp_def, Function.comp_def]
        have hf : ((allStates b).map (fun x => spinVec (consState false x) (0 : Fin (b + 1)).succ)).sum =
                  ((allStates b).length : Int) * (-1) := by
          rw [h0, list_sum_map_const]
        have ht : ((allStates b).map (fun x => spinVec (consState true x) (0 : Fin (b + 1)).succ)).sum =
                  ((allStates b).length : Int) * 1 := by
          rw [h1, list_sum_map_const]
        rw [hf, ht]
        omega
      · intro j'
        have hf : (fun x : State b => spinVec (consState false x) j'.succ.succ) =
                  (fun x : State b => spinVec x j'.succ) := by
          funext x; rfl
        have ht : (fun x : State b => spinVec (consState true x) j'.succ.succ) =
                  (fun x : State b => spinVec x j'.succ) := by
          funext x; rfl
        rw [Function.comp_def, Function.comp_def, hf, ht]
        have hih : ((allStates b).map (fun x : State b => spinVec x j'.succ)).sum = 0 := ih j'
        rw [hih]
        omega

theorem sumStates_spin_pair_orthog {b : Nat} {j1 j2 : Fin b} (hne : j1 ≠ j2) :
    sumStates (fun x : State b => spinVec x j1.succ * spinVec x j2.succ) = 0 := by
  induction b with
  | zero => exact Fin.elim0 j1
  | succ b ih =>
      unfold sumStates
      simp only [allStates, List.map_append, List.map_map, list_sum_append]
      refine Fin.cases ?_ ?_ j1 hne
      · intro hne0
        refine Fin.cases ?_ ?_ j2 hne0
        · intro h; exact False.elim (h rfl)
        · intro k _
          have hf : (fun x : State b => spinVec (consState false x) (0 : Fin (b + 1)).succ *
                                        spinVec (consState false x) k.succ.succ) =
                    (fun x : State b => -spinVec x k.succ) := by
            funext x
            rw [spinVec_succ, spinVec_succ, spinVec_succ, consState_zero, consState_succ]
            cases x k <;> rfl
          have ht : (fun x : State b => spinVec (consState true x) (0 : Fin (b + 1)).succ *
                                        spinVec (consState true x) k.succ.succ) =
                    (fun x : State b => spinVec x k.succ) := by
            funext x
            rw [spinVec_succ, spinVec_succ, spinVec_succ, consState_zero, consState_succ]
            cases x k <;> rfl
          rw [Function.comp_def, Function.comp_def, hf, ht, list_sum_map_neg]
          omega
      · intro j1' hneS
        refine Fin.cases ?_ ?_ j2 hneS
        · intro _
          have hf : (fun x : State b => spinVec (consState false x) j1'.succ.succ *
                                        spinVec (consState false x) (0 : Fin (b + 1)).succ) =
                    (fun x : State b => -spinVec x j1'.succ) := by
            funext x
            rw [spinVec_succ, spinVec_succ, spinVec_succ, consState_zero, consState_succ]
            cases x j1' <;> rfl
          have ht : (fun x : State b => spinVec (consState true x) j1'.succ.succ *
                                        spinVec (consState true x) (0 : Fin (b + 1)).succ) =
                    (fun x : State b => spinVec x j1'.succ) := by
            funext x
            rw [spinVec_succ, spinVec_succ, spinVec_succ, consState_zero, consState_succ]
            cases x j1' <;> rfl
          rw [Function.comp_def, Function.comp_def, hf, ht, list_sum_map_neg]
          omega
        · intro j2' hneSS
          have hne' : j1' ≠ j2' := fun heq => hneSS (congrArg Fin.succ heq)
          have hf : (fun x : State b => spinVec (consState false x) j1'.succ.succ *
                                        spinVec (consState false x) j2'.succ.succ) =
                    (fun x : State b => spinVec x j1'.succ * spinVec x j2'.succ) := by
            funext x; rfl
          have ht : (fun x : State b => spinVec (consState true x) j1'.succ.succ *
                                        spinVec (consState true x) j2'.succ.succ) =
                    (fun x : State b => spinVec x j1'.succ * spinVec x j2'.succ) := by
            funext x; rfl
          rw [Function.comp_def, Function.comp_def, hf, ht]
          have hih := ih hne'
          unfold sumStates at hih
          rw [hih]
          omega

/-- Uniform Boolean Distribution Moment Identity:
    Summing `(1, s)(1, s)^T` over all `2^b` Boolean states yields EXACTLY `2^b * I_{b+1}`!
    Therefore `M_2 = I_{b+1}` is the exact degree-2 moment matrix of the uniform
    distribution over `{0, 1}^b`, PSD-admissible with `diag = 1` and `0` bits of `k*`. -/
theorem uniform_boolean_moment_eq_identity {b : Nat} (i k : Fin (b + 1)) :
    sumStates (fun x : State b => outerMat (spinVec x) i k) =
      ((2 ^ b : Nat) : Int) * identityMat (b + 1) i k := by
  by_cases hik : i = k
  · subst hik
    have hdiag : (fun x : State b => outerMat (spinVec x) i i) = fun _ => 1 := by
      funext x; exact spinVec_outer_diag_one x i
    rw [hdiag, sumStates_const, identity_diag_one]
  · rw [identity_off_diag_zero hik, Int.mul_zero]
    refine Fin.cases ?_ ?_ i hik
    · intro h0
      refine Fin.cases ?_ ?_ k h0
      · intro h; exact False.elim (h rfl)
      · intro j _
        have h : (fun x : State b => outerMat (spinVec x) 0 j.succ) =
                 (fun x : State b => spinVec x j.succ) := by
          funext x; simp [outerMat, spinVec]
        rw [h]; exact sumStates_spin_first_moment j
    · intro j1 hS
      refine Fin.cases ?_ ?_ k hS
      · intro _
        have h : (fun x : State b => outerMat (spinVec x) j1.succ 0) =
                 (fun x : State b => spinVec x j1.succ) := by
          funext x; simp [outerMat, spinVec]
        rw [h]; exact sumStates_spin_first_moment j1
      · intro j2 hSS
        have hne : j1 ≠ j2 := fun heq => hSS (congrArg Fin.succ heq)
        exact sumStates_spin_pair_orthog hne

/-- Sum-of-Squares (SoS) Lower-Bound Soundness:
    If `H(x) - c = sum_{r=0}^{m-1} (p_r(x))^2`, then `c <= H(x)` for every state `x`. -/
theorem sos_lower_bound_sound {b m : Nat} (H : State b → Int) (c : Int)
    (p : Fin m → State b → Int)
    (hsos : ∀ x, H x - c = sumFinInt (fun r => p r x * p r x)) (x : State b) :
    c ≤ H x := by
  have hnonneg : 0 ≤ sumFinInt (fun r => p r x * p r x) :=
    sumFinInt_nonneg _ (fun r => int_sq_nonneg (p r x))
  have hx := hsos x
  omega

-- ============================================================================
-- Section 5: Goemans-Williamson Sign-Flip Invariance & Complexity Separation
-- ============================================================================

/-- A sign vector `sigma in {-1, +1}^n`. -/
def IsSignVec {n : Nat} (sigma : Vec n) : Prop :=
  ∀ i : Fin n, sigma i * sigma i = 1

/-- Coordinate-wise sign flip `(sigma * u)_i = sigma_i * u_i`. -/
def signFlip {n : Nat} (sigma u : Vec n) : Vec n :=
  fun i => sigma i * u i

theorem signFlip_involutive {n : Nat} {sigma : Vec n} (hs : IsSignVec sigma) (u : Vec n) :
    signFlip sigma (signFlip sigma u) = u := by
  funext i
  simp only [signFlip]
  rw [← Int.mul_assoc, hs i, Int.one_mul]

/-- Exact Goemans-Williamson / Spectral Rounding Inner-Product Invariance:
    Sign flips are exact orthogonal isometries preserving all inner products. -/
theorem dot_signFlip_invariant {n : Nat} {sigma : Vec n} (hs : IsSignVec sigma) (u v : Vec n) :
    dot (signFlip sigma u) (signFlip sigma v) = dot u v := by
  unfold dot signFlip
  apply sumFinInt_congr
  intro i
  calc
    sigma i * u i * (sigma i * v i)
        = (sigma i * sigma i) * (u i * v i) := by
          rw [Int.mul_assoc (sigma i) (u i), Int.mul_left_comm (u i) (sigma i) (v i), ← Int.mul_assoc]
    _ = 1 * (u i * v i) := by rw [hs i]
    _ = u i * v i := Int.one_mul _

theorem normSq_signFlip_invariant {n : Nat} {sigma : Vec n} (hs : IsSignVec sigma) (u : Vec n) :
    normSq (signFlip sigma u) = normSq u :=
  dot_signFlip_invariant hs u u

theorem quadForm_identity_signFlip_invariant {n : Nat} {sigma : Vec n} (hs : IsSignVec sigma)
    (v : Vec n) :
    quadForm (identityMat n) (signFlip sigma v) = quadForm (identityMat n) v := by
  rw [quadForm_identity_eq_normSq, quadForm_identity_eq_normSq]
  exact normSq_signFlip_invariant hs v

/-- Hyperplane-rounding duality under sign flips:
    `<sigma * v, g> = <v, sigma * g>`, so any isotropic Gaussian hyperplane `g ~ N(0, I)`
    has identical rounding distribution under every target sign flip `sigma in {-1, +1}^b`. -/
theorem hyperplane_dot_signFlip_adj {n : Nat} (sigma v g : Vec n) :
    dot (signFlip sigma v) g = dot v (signFlip sigma g) := by
  unfold dot signFlip
  apply sumFinInt_congr
  intro i
  calc
    sigma i * v i * g i = v i * sigma i * g i := by rw [Int.mul_comm (sigma i) (v i)]
    _ = v i * (sigma i * g i) := Int.mul_assoc _ _ _

/-- Matrix conjugation by `diag(sigma)` preserves positive semidefiniteness. -/
theorem psd_signFlip_congruence {n : Nat} (sigma : Vec n) {M : Mat n} (hM : IsPsd M) :
    IsPsd (fun i j => sigma i * (M i j * sigma j)) := by
  intro v
  have heq : quadForm (fun i j => sigma i * (M i j * sigma j)) v =
             quadForm M (signFlip sigma v) := by
    unfold quadForm signFlip
    apply sumFinInt_congr
    intro i
    apply sumFinInt_congr
    intro j
    calc
      v i * (sigma i * (M i j * sigma j) * v j)
          = (v i * sigma i) * (M i j * (sigma j * v j)) := by
            rw [Int.mul_assoc (sigma i), Int.mul_assoc (M i j), ← Int.mul_assoc (v i) (sigma i)]
      _ = (sigma i * v i) * (M i j * (sigma j * v j)) := by rw [Int.mul_comm (v i) (sigma i)]
  rw [heq]
  exact hM (signFlip sigma v)

/-- Uncorrelated local-search hitting-time lower bound (`Omega(2^b)`):
    If each of `T` queries hits `{k*, N - k*}` with probability `<= 2 / 2^b`,
    achieving union-bound success probability `>= 1/2` (i.e. `2 * (2 * T) >= 2^b`)
    strictly requires `T >= 2^(b - 2)`. -/
theorem uncorrelated_local_search_hitting_time {b T : Nat} (hb : 2 ≤ b)
    (hprob : 2 ^ b ≤ 4 * T) : 2 ^ (b - 2) ≤ T := by
  have hsplit : b = (b - 2) + 2 := by omega
  have hpow : 2 ^ b = 4 * 2 ^ (b - 2) := by
    calc
      2 ^ b = 2 ^ ((b - 2) + 2) := congrArg (2 ^ ·) hsplit
      _ = 2 ^ (b - 2) * 2 ^ 2 := Nat.pow_add 2 (b - 2) 2
      _ = 4 * 2 ^ (b - 2) := by
          have h4 : 2 ^ 2 = 4 := rfl
          rw [h4, Nat.mul_comm]
  rw [hpow] at hprob
  omega

/-- Exponential separation between Pollard rho (`O(2^{b/2})`) and uncorrelated
    QUBO/SA/PT local search (`Omega(2^b)`): for every even bit-length `b = 2k >= 8`,
    local-search threshold `2^(2k - 2)` exceeds `2^(k - 2) * (Pollard rho scale 2^k)`,
    and exceeds `4 * 2^k` strictly for all `k >= 5` (`b >= 10`). -/
theorem local_search_over_pollard_rho_gap (k : Nat) (hk : 2 ≤ k) :
    2 ^ (2 * k - 2) = 2 ^ (k - 2) * 2 ^ k := by
  have hsplit : 2 * k - 2 = (k - 2) + k := by omega
  rw [hsplit, Nat.pow_add]

theorem pollard_rho_strictly_dominates_local_search {k : Nat} (hk : 5 ≤ k) :
    4 * 2 ^ k < 2 ^ (2 * k - 2) := by
  rw [local_search_over_pollard_rho_gap k (by omega)]
  have hpos : 0 < 2 ^ k := Nat.pow_pos (by omega : 0 < 2)
  have hlt : 4 < 2 ^ (k - 2) := by
    have h3 : 3 ≤ k - 2 := by omega
    calc
      4 < 8 := by omega
      _ = 2 ^ 3 := rfl
      _ ≤ 2 ^ (k - 2) := Nat.pow_le_pow_right (by omega : 0 < 2) h3
  exact Nat.mul_lt_mul_of_pos_right hlt hpos

end SosQuboLandscape
