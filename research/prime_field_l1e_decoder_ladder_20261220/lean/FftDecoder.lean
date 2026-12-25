/-
Core Lean 4 (zero external dependencies) proof of the exact cyclic convolution
counting identity over Z/NZ used in Experiment L1E (arm c: NTT cyclic-convolution
decoder).

Main theorems:
  1. `cyclicConv_ind_eq_pairCount`:
     For any list `V` of residues in `[0, N)` and any `s < N`,
     `cyclicConv N (ind V) (ind V) s = pairCount N V s`,
     where `pairCount N V s` counts all ordered pairs `(u, v) ∈ V × V`
     with `(u + v) % N = s`.
  2. `cyclicConv_bool_ind_eq_pairCount`:
     When `V` has no duplicates (`V.Nodup`), `ind V x = if x ∈ V then 1 else 0`,
     yielding the 0/1 indicator form of the cyclic convolution counting identity.
-/

namespace FftDecoder

/-- Multiplicity indicator of a list `V` at residue `x`. -/
def ind (V : List Nat) (x : Nat) : Nat :=
  V.count x

/-- Boolean (0/1) indicator of membership in `V`. -/
def boolInd (V : List Nat) (x : Nat) : Nat :=
  if x ∈ V then 1 else 0

/-- Cyclic convolution of `f` and `g` over `Z/NZ` evaluated at `s`. -/
def cyclicConv (N : Nat) (f g : Nat → Nat) (s : Nat) : Nat :=
  ((List.range N).map (fun u => f u * g ((s + N - u) % N))).sum

/-- Number of ordered pairs `(u, v)` in `V × V` with `(u + v) % N = s`. -/
def pairCount (N : Nat) (V : List Nat) (s : Nat) : Nat :=
  (V.flatMap (fun u => V.filter (fun v => (u + v) % N == s))).length

/-- Exact modular difference equivalence for residues in `[0, N)`. -/
theorem mod_add_eq_iff (N u v s : Nat) (hu : u < N) (hv : v < N) (hs : s < N) :
    (u + v) % N = s ↔ v = (s + N - u) % N := by
  have hmod_uv : (u + v) % N = if u + v < N then u + v else u + v - N := by
    split
    · exact Nat.mod_eq_of_lt ‹_›
    · rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)]
  have hmod_su : (s + N - u) % N = if u ≤ s then s - u else s + N - u := by
    split
    · have h1 : s + N - u = (s - u) + N := by omega
      rw [h1, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega)]
    · exact Nat.mod_eq_of_lt (by omega)
  rw [hmod_uv, hmod_su]
  split <;> split <;> omega

/-- Helper: filtering `V` by `(u + v) % N == s` equals counting `(s + N - u) % N` in `V`. -/
theorem filter_mod_add_eq_count (N u s : Nat) (V : List Nat)
    (hu : u < N) (hs : s < N) (hV : ∀ v ∈ V, v < N) :
    (V.filter (fun v => (u + v) % N == s)).length = V.count ((s + N - u) % N) := by
  induction V with
  | nil => simp
  | cons x xs ih =>
    have hx : x < N := hV x (List.Mem.head _)
    have hxs : ∀ v ∈ xs, v < N := fun v hv => hV v (List.Mem.tail _ hv)
    have hiff : ((u + x) % N == s) = (x == (s + N - u) % N) := by
      cases h1 : ((u + x) % N == s) <;> cases h2 : (x == (s + N - u) % N)
      · rfl
      · exfalso
        have eq2 : x = (s + N - u) % N := beq_iff_eq.mp h2
        have eq1 : (u + x) % N = s := (mod_add_eq_iff N u x s hu hx hs).mpr eq2
        have : ((u + x) % N == s) = true := beq_iff_eq.mpr eq1
        rw [this] at h1
        exact Bool.false_ne_true h1.symm
      · exfalso
        have eq1 : (u + x) % N = s := beq_iff_eq.mp h1
        have eq2 : x = (s + N - u) % N := (mod_add_eq_iff N u x s hu hx hs).mp eq1
        have : (x == (s + N - u) % N) = true := beq_iff_eq.mpr eq2
        rw [this] at h2
        exact Bool.false_ne_true h2.symm
      · rfl
    simp only [List.filter, hiff, List.count_cons]
    cases hxmatch : (x == (s + N - u) % N)
    · simp [ih hxs]
    · simp [ih hxs]

/-- Helper: summing `0 * f u` over `List.range k` is `0`. -/
theorem sum_range_zero_mul (f : Nat → Nat) :
    ∀ k, ((List.range k).map (fun u => 0 * f u)).sum = 0
  | 0 => rfl
  | k + 1 => by
    rw [List.range_succ, List.map_append, List.sum_append, sum_range_zero_mul f k]
    simp

/-- Helper: linearity of `List.sum` over pointwise sum of two functions. -/
theorem sum_map_add (R : List Nat) (g h : Nat → Nat) :
    (R.map (fun u => g u + h u)).sum = (R.map g).sum + (R.map h).sum := by
  induction R with
  | nil => simp
  | cons r rs ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    omega

/-- Helper: summing `L.count u * f u` over `u ∈ List.range N` equals summing `f u` over `u ∈ L`
    whenever every element of `L` is `< N`. -/
theorem sum_range_count_mul (N : Nat) (f : Nat → Nat) (L : List Nat)
    (hL : ∀ u ∈ L, u < N) :
    ((List.range N).map (fun u => L.count u * f u)).sum = (L.map f).sum := by
  induction L with
  | nil =>
    simpa [List.count_nil] using sum_range_zero_mul f N
  | cons x xs ih =>
    have hx : x < N := hL x (List.Mem.head _)
    have hxs : ∀ u ∈ xs, u < N := fun u hu => hL u (List.Mem.tail _ hu)
    have hpoint :
        ∀ k,
          ((List.range k).map (fun u => (if x == u then 1 else 0) * f u)).sum =
          if x < k then f x else 0 := by
      intro k
      induction k with
      | zero => simp
      | succ k ihk =>
        rw [List.range_succ, List.map_append, List.sum_append, ihk]
        simp only [List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, Nat.add_zero]
        by_cases hxk : x < k
        · have hne : (x == k) = false := beq_false_of_ne (Nat.ne_of_lt hxk)
          have hlt : x < k + 1 := Nat.lt_succ_of_lt hxk
          simp [hxk, hne, hlt]
        · by_cases heq : x = k
          · subst heq
            simp [Nat.lt_irrefl]
          · have hgt : ¬ x < k + 1 := by omega
            have hne : (x == k) = false := beq_false_of_ne heq
            simp [hxk, hne, hgt]
    have hrewrite :
        ((List.range N).map (fun u => (x :: xs).count u * f u)).sum =
        ((List.range N).map (fun u => (if x == u then 1 else 0) * f u + xs.count u * f u)).sum := by
      congr 1
      apply List.map_congr_left
      intro u _
      rw [List.count_cons]
      have hbeq : (x == u) = (u == x) := by
        cases h1 : (x == u) <;> cases h2 : (u == x)
        · rfl
        · exfalso; exact Bool.false_ne_true (h1.symm.trans (beq_iff_eq.mpr (beq_iff_eq.mp h2).symm))
        · exfalso; exact Bool.false_ne_true (h2.symm.trans (beq_iff_eq.mpr (beq_iff_eq.mp h1).symm))
        · rfl
      rw [hbeq]
      cases (u == x) <;> simp [Nat.add_mul, Nat.add_comm]
    rw [hrewrite, sum_map_add, hpoint N, ih hxs]
    simp [hx]

/-- Helper: length of `V.flatMap g` equals `(V.map (fun u => (g u).length)).sum`. -/
theorem length_flatMap (V : List Nat) (g : Nat → List Nat) :
    (V.flatMap g).length = (V.map (fun u => (g u).length)).sum := by
  induction V with
  | nil => simp
  | cons x xs ih => simp [List.flatMap_cons, List.length_append, ih]

/-- Exact cyclic convolution counting identity for arbitrary residue lists `V` in `[0, N)`. -/
theorem cyclicConv_ind_eq_pairCount (N s : Nat) (V : List Nat)
    (hs : s < N) (hV : ∀ u ∈ V, u < N) :
    cyclicConv N (ind V) (ind V) s = pairCount N V s := by
  unfold cyclicConv ind pairCount
  rw [sum_range_count_mul N (fun u => V.count ((s + N - u) % N)) V hV]
  rw [length_flatMap]
  congr 1
  apply List.map_congr_left
  intro u hu
  exact (filter_mod_add_eq_count N u s V (hV u hu) hs hV).symm

/-- For duplicate-free `V`, multiplicity indicator `ind V` equals the 0/1 indicator `boolInd V`. -/
theorem ind_eq_boolInd_of_nodup (V : List Nat) (hnd : V.Nodup) (x : Nat) :
    ind V x = boolInd V x := by
  unfold ind boolInd
  induction V with
  | nil => simp
  | cons y ys ih =>
    rw [List.nodup_cons] at hnd
    have ⟨hy_notin, hnd_ys⟩ := hnd
    by_cases hxy : x = y
    · subst hxy
      have hcnt : ys.count x = 0 := List.count_eq_zero.mpr hy_notin
      simp [hcnt]
    · have hne : (y == x) = false := beq_false_of_ne (Ne.symm hxy)
      have hmem : (x ∈ y :: ys) ↔ (x ∈ ys) := by simp [hxy]
      simp [List.count_cons, hne, hmem, ih hnd_ys]

/-- Exact cyclic convolution counting identity in 0/1 indicator form for duplicate-free `V`. -/
theorem cyclicConv_bool_ind_eq_pairCount (N s : Nat) (V : List Nat)
    (hs : s < N) (hV : ∀ u ∈ V, u < N) (hnd : V.Nodup) :
    cyclicConv N (boolInd V) (boolInd V) s = pairCount N V s := by
  have hfn : (fun u => boolInd V u * boolInd V ((s + N - u) % N)) =
             (fun u => ind V u * ind V ((s + N - u) % N)) := by
    funext u
    rw [ind_eq_boolInd_of_nodup V hnd u, ind_eq_boolInd_of_nodup V hnd ((s + N - u) % N)]
  unfold cyclicConv
  rw [hfn]
  exact cyclicConv_ind_eq_pairCount N s V hs hV

end FftDecoder

#print axioms FftDecoder.cyclicConv_ind_eq_pairCount
#print axioms FftDecoder.cyclicConv_bool_ind_eq_pairCount
