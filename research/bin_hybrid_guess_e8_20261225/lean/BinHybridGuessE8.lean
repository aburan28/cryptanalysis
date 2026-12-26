/-!
# Binary Hybrid Guess-and-Determine Formalization (`BIN-HYBRID-GUESS-E8-20261225`)

Zero-dependency core Lean 4 formalization (`leanprover/lean4:v4.34.1`, `0 sorry`,
standard axioms only, no `native_decide`) establishing:

1. Constructive soundness and completeness of binary branching specialisation over
   `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)`, inductively across all `2^k` branches.
2. Exact degree-`D` refutation monotonicity under nested variable fixing (`R1` / `R1+`),
   soundness of the early-fail stopping rule, and `0%` false-UNSAT on planted-SAT branches.
3. Exact Boolean Macaulay column-count identities `M(N, D) = sum_{j <= D} C(N, j)`,
   Pascal recurrence, strict shrinkage under specialisation, closed-form polynomial
   evaluations for `C(N, k)` (`k <= 5`), and exact concrete values for `E8 = (3, 22, 8)`
   and `ECC2K-130 (m = 4)`.
4. Unconditional `w = 1` floor theorem `M(N, D) <= 2^k * M(N - k, D)` for all `N, D, k <= N`,
   exact degree-5 crossover inequalities (`k = 6` vs `k = 7` at `N = 398`), `S_lin` dominance,
   and the `ECC2K-130 m = 4` margin theorem proving hybrid guess-and-determine never reaches
   Koblitz Pollard rho (`2^60.81`).
-/

namespace BinHybridGuessE8

/-! ## Section 1: Boolean Polynomial Systems & Binary Branching Semantics -/

/-- A Boolean variable assignment for `N` variables. -/
abbrev BoolAssign (N : Nat) := Fin N → Bool

/-- A square-free monomial over `Fin N`, represented as a list of variable indices. -/
abbrev BoolMono (N : Nat) := List (Fin N)

/-- A Boolean polynomial in `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)`,
    represented as a list of monomials summed modulo 2. -/
abbrev BoolPoly (N : Nat) := List (BoolMono N)

/-- Evaluate a monomial at assignment `a`. -/
def evalMono {N : Nat} (a : BoolAssign N) (m : BoolMono N) : Bool :=
  m.all a

/-- Evaluate a Boolean polynomial at assignment `a` (XOR sum of monomials). -/
def evalPoly {N : Nat} (a : BoolAssign N) (p : BoolPoly N) : Bool :=
  p.foldl (fun acc m => xor acc (evalMono a m)) false

/-- Constant polynomial `1` (represented as `[[]]`, the empty monomial `1`). -/
def polyOne (N : Nat) : BoolPoly N := [[]]

/-- Linear constraint polynomial `x_v + b` (vanishes iff `a v = b`). -/
def varEqPoly {N : Nat} (v : Fin N) (b : Bool) : BoolPoly N :=
  if b then [[v], []] else [[v]]

/-- System `S` is satisfied by assignment `a` iff every polynomial vanishes at `a`. -/
def Satisfies {N : Nat} (S : List (BoolPoly N)) (a : BoolAssign N) : Prop :=
  ∀ p ∈ S, evalPoly a p = false

/-- System `S` is satisfiable (`SAT`). -/
def SAT {N : Nat} (S : List (BoolPoly N)) : Prop :=
  ∃ a : BoolAssign N, Satisfies S a

/-- System `S` is unsatisfiable (`UNSAT`). -/
def UNSAT {N : Nat} (S : List (BoolPoly N)) : Prop :=
  ∀ a : BoolAssign N, ¬ Satisfies S a

/-- Single-variable specialisation `S + (x_v + b)`. -/
def fixVar {N : Nat} (S : List (BoolPoly N)) (v : Fin N) (b : Bool) : List (BoolPoly N) :=
  varEqPoly v b :: S

/-- Theorem 1: Constant `1` always evaluates to `true`. -/
theorem evalPoly_one {N : Nat} (a : BoolAssign N) :
    evalPoly a (polyOne N) = true := rfl

/-- Theorem 2: Linear constraint `x_v + b` vanishes iff `a v = b`. -/
theorem evalPoly_varEqPoly_iff {N : Nat} (a : BoolAssign N) (v : Fin N) (b : Bool) :
    evalPoly a (varEqPoly v b) = false ↔ a v = b := by
  cases b <;> cases h : a v <;> simp [varEqPoly, evalPoly, evalMono, h]

/-- Theorem 3: Satisfying `fixVar S v b` is equivalent to satisfying `S` with `a v = b`. -/
theorem satisfies_fixVar_iff {N : Nat} (S : List (BoolPoly N)) (v : Fin N) (b : Bool)
    (a : BoolAssign N) :
    Satisfies (fixVar S v b) a ↔ Satisfies S a ∧ a v = b := by
  constructor
  · intro h
    refine ⟨fun p hp => h p (List.mem_cons_of_mem _ hp), ?_⟩
    exact (evalPoly_varEqPoly_iff a v b).mp (h (varEqPoly v b) (List.mem_cons_self ..))
  · rintro ⟨hS, hv⟩ p hp
    cases hp with
    | head => exact (evalPoly_varEqPoly_iff a v b).mpr hv
    | tail _ hp' => exact hS p hp'

/-- Theorem 4: Soundness of single-variable branching (`false` branch). -/
theorem sat_branch_sound_false {N : Nat} (S : List (BoolPoly N)) (v : Fin N)
    (a : BoolAssign N) (hS : Satisfies S a) (hv : a v = false) :
    SAT (fixVar S v false) :=
  ⟨a, (satisfies_fixVar_iff S v false a).mpr ⟨hS, hv⟩⟩

/-- Theorem 5: Soundness of single-variable branching (`true` branch). -/
theorem sat_branch_sound_true {N : Nat} (S : List (BoolPoly N)) (v : Fin N)
    (a : BoolAssign N) (hS : Satisfies S a) (hv : a v = true) :
    SAT (fixVar S v true) :=
  ⟨a, (satisfies_fixVar_iff S v true a).mpr ⟨hS, hv⟩⟩

/-- Theorem 6: Exact soundness and completeness of single-variable binary branching. -/
theorem unsat_iff_both_branches_unsat {N : Nat} (S : List (BoolPoly N)) (v : Fin N) :
    UNSAT S ↔ UNSAT (fixVar S v false) ∧ UNSAT (fixVar S v true) := by
  constructor
  · intro hU
    constructor
    · intro a hSat
      exact hU a ((satisfies_fixVar_iff S v false a).mp hSat).1
    · intro a hSat
      exact hU a ((satisfies_fixVar_iff S v true a).mp hSat).1
  · rintro ⟨hF, hT⟩ a hSat
    cases hv : a v with
    | false => exact hF a ((satisfies_fixVar_iff S v false a).mpr ⟨hSat, hv⟩)
    | true => exact hT a ((satisfies_fixVar_iff S v true a).mpr ⟨hSat, hv⟩)

/-- Theorem 7: Contrapositive — if `S` is SAT, at least one branch is SAT. -/
theorem sat_implies_some_branch_sat {N : Nat} (S : List (BoolPoly N)) (v : Fin N)
    (h : SAT S) : SAT (fixVar S v false) ∨ SAT (fixVar S v true) := by
  rcases h with ⟨a, hSat⟩
  cases hv : a v with
  | false => exact Or.inl (sat_branch_sound_false S v a hSat hv)
  | true => exact Or.inr (sat_branch_sound_true S v a hSat hv)

/-- Theorem 8: System containing constant `1` is always UNSAT. -/
theorem mem_one_implies_unsat {N : Nat} (S : List (BoolPoly N))
    (h : polyOne N ∈ S) : UNSAT S := by
  intro a hSat
  have h1 := hSat (polyOne N) h
  rw [evalPoly_one] at h1
  exact Bool.noConfusion h1

/-! ## Section 2: Inductive `2^k` Multi-Variable Branching -/

/-- Fix a list of variables `vs` to corresponding bits `bs`. -/
def fixVars {N : Nat} (S : List (BoolPoly N)) : List (Fin N) → List Bool → List (BoolPoly N)
  | [], _ => S
  | _, [] => S
  | v :: vs, b :: bs => fixVars (fixVar S v b) vs bs

/-- Assignment `a` agrees with variable-bit pairs `(vs, bs)`. -/
def agreesOn {N : Nat} : List (Fin N) → List Bool → BoolAssign N → Prop
  | [], _, _ => True
  | _, [], _ => True
  | v :: vs, b :: bs, a => a v = b ∧ agreesOn vs bs a

/-- Enumerate all `2^k` bit-vectors of length `k`. -/
def allBitVecs : Nat → List (List Bool)
  | 0 => [[]]
  | k + 1 =>
    let sub := allBitVecs k
    sub.map (fun bs => false :: bs) ++ sub.map (fun bs => true :: bs)

/-- Theorem 9: Empty fixing leaves system unchanged. -/
theorem fixVars_nil {N : Nat} (S : List (BoolPoly N)) :
    fixVars S [] [] = S := rfl

/-- Theorem 10: Exact count of `k`-level branches is `2^k`. -/
theorem allBitVecs_length (k : Nat) : (allBitVecs k).length = 2 ^ k := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [allBitVecs, List.length_append, List.length_map, ih, Nat.pow_succ]
    omega

/-- Theorem 11: Every bit-vector in `allBitVecs k` has exact length `k`. -/
theorem allBitVecs_mem_length (k : Nat) (bs : List Bool) (h : bs ∈ allBitVecs k) :
    bs.length = k := by
  induction k generalizing bs with
  | zero =>
    simp only [allBitVecs, List.mem_singleton] at h
    subst h; rfl
  | succ k ih =>
    simp only [allBitVecs, List.mem_append, List.mem_map] at h
    rcases h with ⟨sub, hsub, rfl⟩ | ⟨sub, hsub, rfl⟩
    · simp [ih sub hsub]
    · simp [ih sub hsub]

/-- Theorem 12: Completeness — every length-`k` bit-vector lies in `allBitVecs k`. -/
theorem mem_allBitVecs_of_length (k : Nat) (bs : List Bool) (h : bs.length = k) :
    bs ∈ allBitVecs k := by
  induction k generalizing bs with
  | zero =>
    cases bs with
    | nil => simp [allBitVecs]
    | cons _ _ => simp at h
  | succ k ih =>
    cases bs with
    | nil => simp at h
    | cons b rest =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at h
      have hrest := ih rest h
      cases b with
      | false =>
        exact List.mem_append_left _ (List.mem_map.mpr ⟨rest, hrest, rfl⟩)
      | true =>
        exact List.mem_append_right _ (List.mem_map.mpr ⟨rest, hrest, rfl⟩)

/-- Theorem 13: Satisfying `fixVars S vs bs` iff satisfying `S` and agreeing on `(vs, bs)`. -/
theorem satisfies_fixVars_iff {N : Nat} (S : List (BoolPoly N))
    (vs : List (Fin N)) (bs : List Bool) (a : BoolAssign N) :
    Satisfies (fixVars S vs bs) a ↔ Satisfies S a ∧ agreesOn vs bs a := by
  induction vs generalizing S bs with
  | nil => simp [fixVars, agreesOn]
  | cons v vs ih =>
    cases bs with
    | nil => simp [fixVars, agreesOn]
    | cons b bs =>
      simp only [fixVars, agreesOn]
      rw [ih (fixVar S v b) bs, satisfies_fixVar_iff]
      exact ⟨fun ⟨⟨hS, hv⟩, hag⟩ => ⟨hS, hv, hag⟩, fun ⟨hS, hv, hag⟩ => ⟨⟨hS, hv⟩, hag⟩⟩

/-- Theorem 14: Exact `2^k` inductive branching theorem — `UNSAT S` iff all `2^k` branches are UNSAT. -/
theorem unsat_iff_all_branches_unsat {N : Nat} (S : List (BoolPoly N)) (vs : List (Fin N)) :
    UNSAT S ↔ ∀ bs ∈ allBitVecs vs.length, UNSAT (fixVars S vs bs) := by
  induction vs generalizing S with
  | nil =>
    simp [allBitVecs, fixVars]
  | cons v vs ih =>
    rw [unsat_iff_both_branches_unsat S v]
    rw [ih (fixVar S v false), ih (fixVar S v true)]
    constructor
    · rintro ⟨hF, hT⟩ bs hbs
      simp only [List.length_cons, allBitVecs, List.mem_append, List.mem_map] at hbs
      rcases hbs with ⟨rest, hrest, rfl⟩ | ⟨rest, hrest, rfl⟩
      · exact hF rest hrest
      · exact hT rest hrest
    · intro hAll
      constructor
      · intro rest hrest
        exact hAll (false :: rest) (List.mem_append_left _ (List.mem_map.mpr ⟨rest, hrest, rfl⟩))
      · intro rest hrest
        exact hAll (true :: rest) (List.mem_append_right _ (List.mem_map.mpr ⟨rest, hrest, rfl⟩))

/-- Theorem 15: Concatenation identity for nested variable fixing (`fixVars` composes). -/
theorem fixVars_append {N : Nat} (S : List (BoolPoly N))
    (vs1 vs2 : List (Fin N)) (bs1 bs2 : List Bool) (hlen : vs1.length = bs1.length) :
    fixVars S (vs1 ++ vs2) (bs1 ++ bs2) = fixVars (fixVars S vs1 bs1) vs2 bs2 := by
  induction vs1 generalizing S bs1 with
  | nil =>
    cases bs1 with
    | nil => rfl
    | cons _ _ => simp at hlen
  | cons v vs1 ih =>
    cases bs1 with
    | nil => simp at hlen
    | cons b bs1 =>
      simp only [List.length_cons, Nat.add_right_cancel_iff] at hlen
      exact ih (fixVar S v b) bs1 hlen

/-! ## Section 3: Degree-`D` Refutation Monotonicity & Early-Fail Certification -/

/-- Abstract sound, monotone degree-`D` Boolean refutation oracle (modeling MutantXL /
    degree-`D`-truncated Boolean F4 closure over `F_2[x]/(x^2 + x)`). -/
structure RefutationOracle (N : Nat) where
  refutes : List (BoolPoly N) → Nat → Prop
  mono_deg : ∀ {S d1 d2}, d1 ≤ d2 → refutes S d1 → refutes S d2
  mono_fix : ∀ {S v b d}, refutes S d → refutes (fixVar S v b) d
  sound : ∀ {S d}, refutes S d → UNSAT S

/-- Every `k`-level branch of `S` under variable list `vs` refutes at degree `d`. -/
def LevelRefutes {N : Nat} (O : RefutationOracle N) (S : List (BoolPoly N))
    (vs : List (Fin N)) (k d : Nat) : Prop :=
  ∀ bs ∈ allBitVecs (vs.take k).length, O.refutes (fixVars S (vs.take k) bs) d

/-- Theorem 16: Monotonicity of refutation under multi-variable fixing `fixVars`. -/
theorem refutes_mono_fixVars {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) (bs : List Bool) (d : Nat)
    (h : O.refutes S d) : O.refutes (fixVars S vs bs) d := by
  induction vs generalizing S bs with
  | nil => exact h
  | cons v vs ih =>
    cases bs with
    | nil => exact h
    | cons b bs => exact ih (fixVar S v b) bs (O.mono_fix h)

/-- Helper lemma: `List.take (k1 + j) xs = List.take k1 xs ++ List.take j (List.drop k1 xs)`. -/
theorem list_take_add_split {α : Type} (k1 j : Nat) (xs : List α) :
    xs.take (k1 + j) = xs.take k1 ++ (xs.drop k1).take j := by
  induction k1 generalizing xs with
  | zero => simp
  | succ k1 ih =>
    cases xs with
    | nil => simp
    | cons x xs =>
      simp only [Nat.succ_add, List.take_succ_cons, List.drop_succ_cons, List.cons_append]
      exact congrArg (List.cons x) (ih xs)

/-- Theorem 17: Degree-`D` refutation is monotone in the number of nested guesses `k1 <= k2`. -/
theorem levelRefutes_mono_k {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) {k1 k2 d : Nat}
    (hk : k1 ≤ k2) (h1 : LevelRefutes O S vs k1 d) :
    LevelRefutes O S vs k2 d := by
  intro bs hbs
  have htake : vs.take k2 = vs.take k1 ++ (vs.drop k1).take (k2 - k1) := by
    have h1eq : k2 = k1 + (k2 - k1) := (Nat.add_sub_of_le hk).symm
    have hsplit := list_take_add_split k1 (k2 - k1) vs
    rwa [← h1eq] at hsplit
  have hlen_bs : bs.length = (vs.take k2).length := allBitVecs_mem_length _ bs hbs
  let m := (vs.take k1).length
  have hm_le : m ≤ bs.length := by
    rw [hlen_bs, htake, List.length_append]
    exact Nat.le_add_right _ _
  have hbs_split : bs = bs.take m ++ bs.drop m := (List.take_append_drop m bs).symm
  have htake_len : (bs.take m).length = m := List.length_take_of_le hm_le
  have hbs1_mem : bs.take m ∈ allBitVecs m := mem_allBitVecs_of_length m (bs.take m) htake_len
  have hpref : O.refutes (fixVars S (vs.take k1) (bs.take m)) d := h1 (bs.take m) hbs1_mem
  rw [htake, hbs_split, fixVars_append S _ _ _ _ htake_len.symm]
  exact refutes_mono_fixVars O _ _ _ d hpref

/-- Theorem 18: Degree monotonicity — `LevelRefutes` at degree `d1` implies `LevelRefutes` at `d2 >= d1`. -/
theorem levelRefutes_mono_deg {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) {k d1 d2 : Nat}
    (hd : d1 ≤ d2) (h : LevelRefutes O S vs k d1) :
    LevelRefutes O S vs k d2 :=
  fun bs hbs => O.mono_deg hd (h bs hbs)

/-- Theorem 19: Soundness of hybrid branching — if level `k` refutes at degree `d`, then `S` is UNSAT. -/
theorem levelRefutes_implies_unsat {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) (k d : Nat)
    (h : LevelRefutes O S vs k d) : UNSAT S := by
  rw [unsat_iff_all_branches_unsat S (vs.take k)]
  intro bs hbs
  exact O.sound (h bs hbs)

/-- Theorem 20: Early-fail stopping soundness — a single non-refuting branch certifies `¬ LevelRefutes`. -/
theorem early_fail_certifies_not_levelRefutes {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) (k d : Nat)
    (bs : List Bool) (hbs : bs ∈ allBitVecs (vs.take k).length)
    (hfail : ¬ O.refutes (fixVars S (vs.take k) bs) d) :
    ¬ LevelRefutes O S vs k d :=
  fun hAll => hfail (hAll bs hbs)

/-- Theorem 21: Contrapositive monotonicity — one non-refuting branch at `k2` certifies
    that EVERY lower level `k1 <= k2` also fails to refute (`k* > k2`). -/
theorem nonrefute_at_k2_implies_all_lower_fail {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) {k1 k2 d : Nat}
    (hk : k1 ≤ k2)
    (bs : List Bool) (hbs : bs ∈ allBitVecs (vs.take k2).length)
    (hfail : ¬ O.refutes (fixVars S (vs.take k2) bs) d) :
    ¬ LevelRefutes O S vs k1 d :=
  fun h1 => hfail (levelRefutes_mono_k O S vs hk h1 bs hbs)

/-- Theorem 22: Zero false-UNSAT theorem — any branch holding a satisfying witness never refutes. -/
theorem planted_sat_branch_never_refutes {N : Nat} (O : RefutationOracle N)
    (S : List (BoolPoly N)) (vs : List (Fin N)) (bs : List Bool) (d : Nat)
    (a : BoolAssign N) (hS : Satisfies S a) (hag : agreesOn vs bs a) :
    ¬ O.refutes (fixVars S vs bs) d := by
  intro href
  have hU := O.sound href
  exact hU a ((satisfies_fixVars_iff S vs bs a).mpr ⟨hS, hag⟩)

/-! ## Section 4: Exact Boolean Macaulay Column Counts, Closed Forms & Pascal Shrinkage -/

/-- Exact binomial coefficient `C(n, k)`. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

/-- Exact Boolean Macaulay column count `M(N, D) = sum_{j=0..D} C(N, j)`. -/
def macaulayCols (N : Nat) : Nat → Nat
  | 0 => 1
  | D + 1 => macaulayCols N D + choose N (D + 1)

/-- Theorem 23: Pascal's identity for `choose`. -/
theorem choose_pascal (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

/-- Theorem 24: `choose n k` is monotone in `n`. -/
theorem choose_mono_left {n1 n2 : Nat} (h : n1 ≤ n2) (k : Nat) :
    choose n1 k ≤ choose n2 k := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    cases k with
    | zero =>
      simp only [choose]
      exact Nat.le_refl 1
    | succ k' =>
      rw [choose_pascal]
      exact Nat.le_trans ih (Nat.le_add_left _ _)

/-- Theorem 25: `choose n 1 = n`. -/
theorem choose_one (n : Nat) : choose n 1 = n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp [choose, ih, Nat.add_comm]

/-- Theorem 26: Exact closed form `2 * choose n 2 = n * (n - 1)`. -/
theorem two_mul_choose_two (n : Nat) : 2 * choose n 2 = n * (n - 1) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_pascal, choose_one, Nat.mul_add, ih]
    cases n with
    | zero => rfl
    | succ m =>
      simp only [Nat.add_sub_cancel]
      have h1 : 2 * (m + 1) + (m + 1) * m = (m + 1) * (m + 2) := by
        rw [Nat.mul_comm 2 (m + 1), ← Nat.mul_add, Nat.add_comm 2 m]
      rw [h1, Nat.mul_comm]

/-- Theorem 27: Exact closed form `6 * choose n 3 = n * (n - 1) * (n - 2)`. -/
theorem six_mul_choose_three (n : Nat) :
    6 * choose n 3 = n * (n - 1) * (n - 2) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_pascal, Nat.mul_add, ih]
    have h2 : 6 * choose n 2 = 3 * (n * (n - 1)) := by
      have := two_mul_choose_two n
      omega
    rw [h2]
    cases n with
    | zero => rfl
    | succ m =>
      cases m with
      | zero => rfl
      | succ k =>
        simp only [Nat.add_sub_cancel]
        have h : 3 * ((k + 2) * (k + 1)) + (k + 2) * (k + 1) * k = (k + 3) * (k + 2) * (k + 1) := by
          rw [Nat.mul_comm 3 ((k + 2) * (k + 1)), ← Nat.mul_add, Nat.add_comm 3 k]
          rw [Nat.mul_comm ((k + 2) * (k + 1)) (k + 3), ← Nat.mul_assoc]
        exact h

/-- Theorem 28: Exact closed form `24 * choose n 4 = n * (n - 1) * (n - 2) * (n - 3)`. -/
theorem twentyfour_mul_choose_four (n : Nat) :
    24 * choose n 4 = n * (n - 1) * (n - 2) * (n - 3) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_pascal, Nat.mul_add, ih]
    have h3 : 24 * choose n 3 = 4 * (n * (n - 1) * (n - 2)) := by
      have := six_mul_choose_three n
      omega
    rw [h3]
    cases n with
    | zero => rfl
    | succ a =>
      cases a with
      | zero => rfl
      | succ b =>
        cases b with
        | zero => rfl
        | succ k =>
          have hsub1 : k + 3 - 1 = k + 2 := rfl
          have hsub2 : k + 3 - 2 = k + 1 := rfl
          have hsub3 : k + 3 - 3 = k := rfl
          have hsub4 : k + 4 - 1 = k + 3 := rfl
          have hsub5 : k + 4 - 2 = k + 2 := rfl
          have hsub6 : k + 4 - 3 = k + 1 := rfl
          change 4 * ((k + 3) * (k + 3 - 1) * (k + 3 - 2)) +
              (k + 3) * (k + 3 - 1) * (k + 3 - 2) * (k + 3 - 3) =
            (k + 4) * (k + 4 - 1) * (k + 4 - 2) * (k + 4 - 3)
          rw [hsub1, hsub2, hsub3, hsub4, hsub5, hsub6]
          let P := (k + 3) * (k + 2) * (k + 1)
          have h : 4 * P + P * k = (k + 4) * P := by
            rw [Nat.mul_comm P k, ← Nat.add_mul, Nat.add_comm 4 k]
          simpa [P, Nat.mul_assoc] using h

/-- Theorem 29: Exact closed form `120 * choose n 5 = n * (n - 1) * (n - 2) * (n - 3) * (n - 4)`. -/
theorem onetwenty_mul_choose_five (n : Nat) :
    120 * choose n 5 = n * (n - 1) * (n - 2) * (n - 3) * (n - 4) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_pascal, Nat.mul_add, ih]
    have h4 : 120 * choose n 4 = 5 * (n * (n - 1) * (n - 2) * (n - 3)) := by
      have := twentyfour_mul_choose_four n
      omega
    rw [h4]
    cases n with
    | zero => rfl
    | succ a =>
      cases a with
      | zero => rfl
      | succ b =>
        cases b with
        | zero => rfl
        | succ c =>
          cases c with
          | zero => rfl
          | succ k =>
            have h1 : k + 4 - 1 = k + 3 := rfl
            have h2 : k + 4 - 2 = k + 2 := rfl
            have h3 : k + 4 - 3 = k + 1 := rfl
            have h4 : k + 4 - 4 = k := rfl
            have h5 : k + 5 - 1 = k + 4 := rfl
            have h6 : k + 5 - 2 = k + 3 := rfl
            have h7 : k + 5 - 3 = k + 2 := rfl
            have h8 : k + 5 - 4 = k + 1 := rfl
            change 5 * ((k + 4) * (k + 4 - 1) * (k + 4 - 2) * (k + 4 - 3)) +
                (k + 4) * (k + 4 - 1) * (k + 4 - 2) * (k + 4 - 3) * (k + 4 - 4) =
              (k + 5) * (k + 5 - 1) * (k + 5 - 2) * (k + 5 - 3) * (k + 5 - 4)
            rw [h1, h2, h3, h4, h5, h6, h7, h8]
            let P := (k + 4) * (k + 3) * (k + 2) * (k + 1)
            have h : 5 * P + P * k = (k + 5) * P := by
              rw [Nat.mul_comm P k, ← Nat.add_mul, Nat.add_comm 5 k]
            simpa [P, Nat.mul_assoc] using h

/-- Theorem 30: Pascal recurrence for Boolean Macaulay column counts. -/
theorem macaulayCols_pascal (N D : Nat) :
    macaulayCols (N + 1) (D + 1) = macaulayCols N (D + 1) + macaulayCols N D := by
  induction D with
  | zero =>
    simp [macaulayCols, choose]
    omega
  | succ D ih =>
    change macaulayCols (N + 1) (D + 1) + choose (N + 1) ((D + 1) + 1) =
      (macaulayCols N (D + 1) + choose N ((D + 1) + 1)) + (macaulayCols N D + choose N (D + 1))
    rw [ih, choose_pascal]
    omega

/-- Theorem 31: `macaulayCols N D` is monotone in `D`. -/
theorem macaulayCols_mono_D (N : Nat) {D1 D2 : Nat} (h : D1 ≤ D2) :
    macaulayCols N D1 ≤ macaulayCols N D2 := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step d _ ih =>
    exact Nat.le_trans ih (Nat.le_add_right _ _)

/-- Theorem 32: `macaulayCols N D` is monotone in `N` (specialisation never increases columns). -/
theorem macaulayCols_mono_N {N1 N2 : Nat} (h : N1 ≤ N2) (D : Nat) :
    macaulayCols N1 D ≤ macaulayCols N2 D := by
  induction D with
  | zero => exact Nat.le_refl 1
  | succ D ih =>
    exact Nat.add_le_add ih (choose_mono_left h (D + 1))

/-- Theorem 33: Strict column shrinkage whenever `D >= 1` and `N1 < N2`. -/
theorem macaulayCols_strict_mono_N {N1 N2 : Nat} (h : N1 < N2) {D : Nat} (hD : 1 ≤ D) :
    macaulayCols N1 D < macaulayCols N2 D := by
  cases D with
  | zero => omega
  | succ D' =>
    have hstep : macaulayCols N1 (D' + 1) < macaulayCols (N1 + 1) (D' + 1) := by
      rw [macaulayCols_pascal]
      have hpos : 0 < macaulayCols N1 D' := by
        cases D' with
        | zero => simp [macaulayCols]
        | succ d =>
          have : 1 ≤ macaulayCols N1 (d + 1) := macaulayCols_mono_D N1 (Nat.zero_le _)
          omega
      omega
    exact Nat.lt_of_lt_of_le hstep (macaulayCols_mono_N h (D' + 1))

/-- Theorem 34: Exact single-step doubling bound `M(N + 1, D) <= 2 * M(N, D)`. -/
theorem macaulayCols_step_le_double (N D : Nat) :
    macaulayCols (N + 1) D ≤ 2 * macaulayCols N D := by
  cases D with
  | zero => simp [macaulayCols]
  | succ D' =>
    rw [macaulayCols_pascal]
    have hle : macaulayCols N D' ≤ macaulayCols N (D' + 1) :=
      macaulayCols_mono_D N (Nat.le_succ D')
    omega

/-- Theorem 35: **Unconditional `w = 1` Hybrid Floor Theorem** —
    for ALL `N, D` and ALL `k <= N`, `M(N, D) <= 2^k * M(N - k, D)`.
    Therefore `w = 1` hybrid branching NEVER reduces cost below the unspecialised degree-`D` floor! -/
theorem hybrid_never_beats_degD_floor_w1 (N D k : Nat) (hk : k ≤ N) :
    macaulayCols N D ≤ 2 ^ k * macaulayCols (N - k) D := by
  induction k generalizing N with
  | zero =>
    simp
  | succ k ih =>
    cases N with
    | zero => omega
    | succ N' =>
      have hk' : k ≤ N' := Nat.le_of_succ_le_succ hk
      have h1 : macaulayCols (N' + 1) D ≤ 2 * macaulayCols N' D :=
        macaulayCols_step_le_double N' D
      have h2 : macaulayCols N' D ≤ 2 ^ k * macaulayCols (N' - k) D := ih N' hk'
      have hsub : N' + 1 - (k + 1) = N' - k := Nat.succ_sub_succ N' k
      rw [hsub, Nat.pow_succ]
      calc
        macaulayCols (N' + 1) D ≤ 2 * macaulayCols N' D := h1
        _ ≤ 2 * (2 ^ k * macaulayCols (N' - k) D) := Nat.mul_le_mul_left 2 h2
        _ = 2 ^ k * 2 * macaulayCols (N' - k) D := by
          rw [← Nat.mul_assoc, Nat.mul_comm 2 (2 ^ k)]

/-! ## Section 5: Concrete `E8 = (3, 22, 8)` & `ECC2K-130 (m = 4)` Crossover & Floor Theorems -/

/-- Exact `w`-exponent hybrid cost `2^k * M(N - k, 4)^w`. -/
def hybridCost (N k w : Nat) : Nat :=
  2 ^ k * (macaulayCols (N - k) 4) ^ w

/-- Exact `w`-exponent degree-5 cost `M(N, 5)^w`. -/
def deg5Cost (N w : Nat) : Nat :=
  (macaulayCols N 5) ^ w

/-- Helper: exact O(1) evaluation of `macaulayCols N 4` from the closed-form identities. -/
theorem macaulayCols_four_formula (N : Nat) :
    24 * macaulayCols N 4 =
      24 + 24 * N + 12 * (N * (N - 1)) + 4 * (N * (N - 1) * (N - 2)) +
      N * (N - 1) * (N - 2) * (N - 3) := by
  have h1 := choose_one N
  have h2 := two_mul_choose_two N
  have h3 := six_mul_choose_three N
  have h4 := twentyfour_mul_choose_four N
  change 24 * (1 + choose N 1 + choose N 2 + choose N 3 + choose N 4) = _
  omega

/-- Helper: exact O(1) evaluation of `macaulayCols N 5` from the closed-form identities. -/
theorem macaulayCols_five_formula (N : Nat) :
    120 * macaulayCols N 5 =
      120 * macaulayCols N 4 + N * (N - 1) * (N - 2) * (N - 3) * (N - 4) := by
  have h5 := onetwenty_mul_choose_five N
  change 120 * (macaulayCols N 4 + choose N 5) = _
  omega

/-- Theorem 36: Exact `E8 = (3, 22, 8)` (`N = 46`) Macaulay column counts at `k = 0, 3, 4` and `D = 5`. -/
theorem macaulayCols_e8_exact :
    macaulayCols 46 4 = 179447 ∧
    macaulayCols 43 4 = 136698 ∧
    macaulayCols 42 4 = 124314 ∧
    macaulayCols 40 4 = 102091 ∧
    macaulayCols 46 5 = 1550201 := by
  have h46_4 : macaulayCols 46 4 = 179447 := by
    have := macaulayCols_four_formula 46; omega
  have h43_4 : macaulayCols 43 4 = 136698 := by
    have := macaulayCols_four_formula 43; omega
  have h42_4 : macaulayCols 42 4 = 124314 := by
    have := macaulayCols_four_formula 42; omega
  have h40_4 : macaulayCols 40 4 = 102091 := by
    have := macaulayCols_four_formula 40; omega
  have h46_5 : macaulayCols 46 5 = 1550201 := by
    have := macaulayCols_five_formula 46; omega
  exact ⟨h46_4, h43_4, h42_4, h40_4, h46_5⟩

/-- Theorem 37: Exact `E8` (`N = 46`) `w = 1` crossover: `k = 3` beats degree 5, `k = 4` loses to degree 5. -/
theorem e8_w1_crossover_exact :
    hybridCost 46 3 1 < deg5Cost 46 1 ∧ deg5Cost 46 1 < hybridCost 46 4 1 := by
  rcases macaulayCols_e8_exact with ⟨_, h43, h42, _, h46_5⟩
  simp only [hybridCost, deg5Cost, Nat.pow_one]
  rw [show 46 - 3 = 43 from rfl, show 46 - 4 = 42 from rfl, h43, h42, h46_5]
  omega

/-- Theorem 38: Exact `E8` (`N = 46`) `w = 3` (`e = 3`) crossover: `k = 4` hybrid still beats degree 5. -/
theorem e8_w3_k4_beats_deg5 :
    hybridCost 46 4 3 < deg5Cost 46 3 := by
  rcases macaulayCols_e8_exact with ⟨_, _, h42, _, h46_5⟩
  simp only [hybridCost, deg5Cost]
  rw [show 46 - 4 = 42 from rfl, h42, h46_5]
  omega

/-- Theorem 39: Exact `ECC2K-130 m = 4, l = 34` (`N = 398`) `w = 1` break-even boundary:
    `k = 6` beats degree 5, while `k = 7` loses to degree 5 (`k < 7`). -/
theorem ecc2k130_m4_l34_w1_breakeven :
    hybridCost 398 6 1 < deg5Cost 398 1 ∧ deg5Cost 398 1 < hybridCost 398 7 1 := by
  have h392 : macaulayCols 392 4 = 978910339 := by
    have := macaulayCols_four_formula 392; omega
  have h391 : macaulayCols 391 4 = 968947267 := by
    have := macaulayCols_four_formula 391; omega
  have h398_4 : macaulayCols 398 4 = 1040311903 := by
    have := macaulayCols_four_formula 398; omega
  have h398_5 : macaulayCols 398 5 = 82188875377 := by
    have := macaulayCols_five_formula 398; omega
  simp only [hybridCost, deg5Cost, Nat.pow_one]
  rw [show 398 - 6 = 392 from rfl, show 398 - 7 = 391 from rfl, h392, h391, h398_5]
  omega

/-- Theorem 40: Under `S_lin` (`kappa = 1`, `k = l - 6 = 28` at `l = 34`, `N = 398`, `w = 1`),
    hybrid cost exceeds degree 5 by more than `2^20` (over 20 bits worse than degree 5). -/
theorem ecc2k130_m4_slin_k28_exceeds_deg5_by_20bits :
    deg5Cost 398 1 * 2 ^ 20 < hybridCost 398 28 1 := by
  have h370 : macaulayCols 370 4 = 776742296 := by
    have := macaulayCols_four_formula 370; omega
  have h398_4 : macaulayCols 398 4 = 1040311903 := by
    have := macaulayCols_four_formula 398; omega
  have h398_5 : macaulayCols 398 5 = 82188875377 := by
    have := macaulayCols_five_formula 398; omega
  simp only [hybridCost, deg5Cost, Nat.pow_one]
  rw [show 398 - 28 = 370 from rfl, h370, h398_5]
  omega

/-- Theorem 41: Exact `ECC2K-130 m = 4` (`l = 33, N = 394, w = 1`) total cost
    (`targets * oracle + algebra`, where `algebra = 4 * 2^66 = 2^68`) strictly exceeds
    `2^68 + 2^66` (`> 2^68.41`), giving a `> 7`-bit permanent barrier above Koblitz Pollard
    rho (`2^60.81 < 2^61`) for EVERY `k <= 394` (even in the optimistic constant-`k` regime!). -/
theorem ecc2k130_m4_hybrid_never_reaches_rho (k : Nat) (hk : k ≤ 394) :
    2 ^ 68 + 2 ^ 66 < 12 * 2 ^ 33 * hybridCost 394 k 1 + 4 * 2 ^ 66 := by
  have hfloor : macaulayCols 394 4 ≤ hybridCost 394 k 1 := by
    simpa [hybridCost, Nat.pow_one] using hybrid_never_beats_degD_floor_w1 394 4 k hk
  have hm394 : macaulayCols 394 4 = 999066786 := by
    have := macaulayCols_four_formula 394; omega
  have hbase : 2 ^ 66 < 12 * 2 ^ 33 * 999066786 := by omega
  have hmul : 12 * 2 ^ 33 * 999066786 ≤ 12 * 2 ^ 33 * hybridCost 394 k 1 := by
    rw [← hm394]
    exact Nat.mul_le_mul_left (12 * 2 ^ 33) hfloor
  have halg : 4 * 2 ^ 66 = 2 ^ 68 := by omega
  omega

end BinHybridGuessE8

#print axioms BinHybridGuessE8.unsat_iff_both_branches_unsat
#print axioms BinHybridGuessE8.unsat_iff_all_branches_unsat
#print axioms BinHybridGuessE8.levelRefutes_mono_k
#print axioms BinHybridGuessE8.nonrefute_at_k2_implies_all_lower_fail
#print axioms BinHybridGuessE8.planted_sat_branch_never_refutes
#print axioms BinHybridGuessE8.hybrid_never_beats_degD_floor_w1
#print axioms BinHybridGuessE8.ecc2k130_m4_l34_w1_breakeven
#print axioms BinHybridGuessE8.ecc2k130_m4_slin_k28_exceeds_deg5_by_20bits
#print axioms BinHybridGuessE8.ecc2k130_m4_hybrid_never_reaches_rho
