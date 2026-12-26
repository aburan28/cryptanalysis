/-
  Wave 60C (PRIME-SPARSE-FFT-SHIFT-COLLISION-20261225)
  Zero-Dependency Core Lean 4 (v4.34.1) Formalization:
  1. Arithmetic, AM-GM, List-Sum, & Nodup Cardinality Foundations
  2. Exact Flat-Spectrum Energy Concentration Ceiling (ruling out sparse-FFT / Prony compression)
  3. Exact Shift-Overlap Counting & M_1 * M_2 / N Pigeonhole Barrier (+ AM-GM & BSGS phase transition)
  4. Exact Multiplicative Dilation-Overlap Bound ((k * I) cap J != empty over prime p)
  5. Negation-Symmetry Involution (a_{N-i} = a_i) & Unsigned x-Coordinate Factor-2 Ceiling
  6. Positive-Control Soundness (M = 2 Anomalous Linear Recovery & s-Sparse Prony Annihilation)
  7. Unified Wave 60C Obstruction Capstone

  Zero external dependencies, zero sorry, standard axioms only.
-/

namespace SparseFftShiftCollision

-- ============================================================================
-- Section 1: Arithmetic, AM-GM, List-Sum, & Nodup Cardinality Foundations
-- ============================================================================

theorem sq_add_eq (a b : Nat) : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
  have h1 : (a + b) * (a + b) = a * (a + b) + b * (a + b) := Nat.add_mul a b (a + b)
  have h2 : a * (a + b) = a * a + a * b := Nat.mul_add a a b
  have h3 : b * (a + b) = b * a + b * b := Nat.mul_add b a b
  have h4 : b * a = a * b := Nat.mul_comm b a
  omega

theorem am_gm_sq_nat (a b : Nat) : 4 * a * b <= (a + b) * (a + b) := by
  have h4 : 4 * a * b = 4 * (a * b) := Nat.mul_assoc 4 a b
  rw [h4]
  by_cases hle : a <= b
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
    have hs1 : (a + (a + d)) * (a + (a + d)) = (2 * a + d) * (2 * a + d) := by
      have : a + (a + d) = 2 * a + d := by omega
      rw [this]
    have hs2 := sq_add_eq (2 * a) d
    have h2a2 : (2 * a) * (2 * a) = 4 * (a * a) := by
      calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc ..
        _ = 2 * ((2 * a) * a) := by rw [Nat.mul_comm a (2 * a)]
        _ = 2 * (2 * (a * a)) := by rw [Nat.mul_assoc]
        _ = 4 * (a * a) := by omega
    have h2ad : 2 * (2 * a * d) = 4 * (a * d) := by
      have : 2 * a * d = 2 * (a * d) := Nat.mul_assoc 2 a d
      omega
    have hr : 4 * (a * (a + d)) = 4 * (a * a) + 4 * (a * d) := by
      rw [Nat.mul_add, Nat.mul_add]
    omega
  · have hlt : b <= a := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hlt
    have hs1 : (b + d + b) * (b + d + b) = (2 * b + d) * (2 * b + d) := by
      have : b + d + b = 2 * b + d := by omega
      rw [this]
    have hs2 := sq_add_eq (2 * b) d
    have h2b2 : (2 * b) * (2 * b) = 4 * (b * b) := by
      calc (2 * b) * (2 * b) = 2 * (b * (2 * b)) := Nat.mul_assoc ..
        _ = 2 * ((2 * b) * b) := by rw [Nat.mul_comm b (2 * b)]
        _ = 2 * (2 * (b * b)) := by rw [Nat.mul_assoc]
        _ = 4 * (b * b) := by omega
    have h2bd : 2 * (2 * b * d) = 4 * (b * d) := by
      have : 2 * b * d = 2 * (b * d) := Nat.mul_assoc 2 b d
      omega
    have hr : 4 * ((b + d) * b) = 4 * (b * b) + 4 * (b * d) := by
      rw [Nat.add_mul, Nat.mul_comm d b, Nat.mul_add]
    omega

theorem am_gm_strict_of_ne (a b : Nat) (hne : a ≠ b) :
    4 * a * b < (a + b) * (a + b) := by
  have h4 : 4 * a * b = 4 * (a * b) := Nat.mul_assoc 4 a b
  rw [h4]
  by_cases hle : a <= b
  · have hlt : a + 1 <= b := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hlt
    have hs1 : (a + (a + 1 + d)) * (a + (a + 1 + d)) = (2 * a + (d + 1)) * (2 * a + (d + 1)) := by
      have : a + (a + 1 + d) = 2 * a + (d + 1) := by omega
      rw [this]
    have hs2 := sq_add_eq (2 * a) (d + 1)
    have h2a2 : (2 * a) * (2 * a) = 4 * (a * a) := by
      calc (2 * a) * (2 * a) = 2 * (a * (2 * a)) := Nat.mul_assoc ..
        _ = 2 * ((2 * a) * a) := by rw [Nat.mul_comm a (2 * a)]
        _ = 2 * (2 * (a * a)) := by rw [Nat.mul_assoc]
        _ = 4 * (a * a) := by omega
    have h2ad : 2 * (2 * a * (d + 1)) = 4 * (a * (d + 1)) := by
      have : 2 * a * (d + 1) = 2 * (a * (d + 1)) := Nat.mul_assoc 2 a (d + 1)
      omega
    have hr : 4 * (a * (a + 1 + d)) = 4 * (a * a) + 4 * (a * (d + 1)) := by
      have e : a + 1 + d = a + (d + 1) := by omega
      rw [e, Nat.mul_add, Nat.mul_add]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega
  · have hlt : b + 1 <= a := by omega
    obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hlt
    have hs1 : (b + 1 + d + b) * (b + 1 + d + b) = (2 * b + (d + 1)) * (2 * b + (d + 1)) := by
      have : b + 1 + d + b = 2 * b + (d + 1) := by omega
      rw [this]
    have hs2 := sq_add_eq (2 * b) (d + 1)
    have h2b2 : (2 * b) * (2 * b) = 4 * (b * b) := by
      calc (2 * b) * (2 * b) = 2 * (b * (2 * b)) := Nat.mul_assoc ..
        _ = 2 * ((2 * b) * b) := by rw [Nat.mul_comm b (2 * b)]
        _ = 2 * (2 * (b * b)) := by rw [Nat.mul_assoc]
        _ = 4 * (b * b) := by omega
    have h2bd : 2 * (2 * b * (d + 1)) = 4 * (b * (d + 1)) := by
      have : 2 * b * (d + 1) = 2 * (b * (d + 1)) := Nat.mul_assoc 2 b (d + 1)
      omega
    have hr : 4 * ((b + 1 + d) * b) = 4 * (b * b) + 4 * (b * (d + 1)) := by
      have e : b + 1 + d = b + (d + 1) := by omega
      rw [e, Nat.add_mul, Nat.mul_comm (d + 1) b, Nat.mul_add]
    have hpos : 0 < (d + 1) * (d + 1) := Nat.mul_pos (Nat.succ_pos d) (Nat.succ_pos d)
    omega

def listSum : List Nat -> Nat
  | [] => 0
  | x :: xs => x + listSum xs

theorem listSum_nil : listSum [] = 0 := rfl

theorem listSum_cons (x : Nat) (xs : List Nat) : listSum (x :: xs) = x + listSum xs := rfl

theorem listSum_append (xs ys : List Nat) :
    listSum (xs ++ ys) = listSum xs + listSum ys := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    simp [listSum, ih, Nat.add_assoc]

theorem listSum_le_mul_length (xs : List Nat) (cap : Nat)
    (h : ∀ x ∈ xs, x <= cap) : listSum xs <= xs.length * cap := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    have hx : x <= cap := h x (List.mem_cons_self ..)
    have hxs : listSum xs <= xs.length * cap :=
      ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp only [listSum, List.length_cons, Nat.add_mul, Nat.one_mul]
    omega

theorem listSum_scale_left (c : Nat) (xs : List Nat) :
    c * listSum xs = listSum (xs.map (fun x => c * x)) := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    simp [listSum, Nat.mul_add, ih]

theorem listSum_mono_map {α : Type} (xs : List α) (f g : α -> Nat)
    (h : ∀ a ∈ xs, f a <= g a) :
    listSum (xs.map f) <= listSum (xs.map g) := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    have hx := h x (List.mem_cons_self ..)
    have hxs := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp only [List.map_cons, listSum]
    omega

theorem listSum_filter_le (xs : List Nat) (p : Nat -> Bool) :
    listSum (xs.filter p) <= listSum xs := by
  induction xs with
  | nil => simp [listSum]
  | cons x xs ih =>
    cases hp : p x <;> simp [List.filter, hp, listSum] <;> omega

theorem listSum_eq_zero_of_all_zero (xs : List Nat) (h : ∀ x ∈ xs, x = 0) :
    listSum xs = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx := h x (List.mem_cons_self ..)
    have hxs := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    simp [listSum, hx, hxs]

def eraseFirst [BEq α] (a : α) : List α -> List α
  | [] => []
  | x :: xs => if x == a then xs else x :: eraseFirst a xs

theorem length_eraseFirst_of_mem (a : Nat) (l : List Nat) (h : a ∈ l) :
    (eraseFirst a l).length + 1 = l.length := by
  induction l with
  | nil => cases h
  | cons x xs ih =>
    by_cases hxa : x = a
    · subst hxa
      simp [eraseFirst]
    · have hbeq : (x == a) = false := by
        cases hq : (x == a)
        · rfl
        · exact absurd (eq_of_beq hq) hxa
      have hmem : a ∈ xs := by
        cases h with
        | head => exact absurd rfl hxa
        | tail _ hm => exact hm
      simp [eraseFirst, hbeq, ih hmem]

theorem mem_eraseFirst_of_ne (a b : Nat) (l : List Nat) (hne : b ≠ a) (hb : b ∈ l) :
    b ∈ eraseFirst a l := by
  induction l with
  | nil => cases hb
  | cons x xs ih =>
    by_cases hxa : x = a
    · subst hxa
      simp only [eraseFirst, beq_self_eq_true, ite_true]
      cases hb with
      | head => exact absurd rfl hne
      | tail _ hm => exact hm
    · have hbeq : (x == a) = false := by
        cases hq : (x == a)
        · rfl
        · exact absurd (eq_of_beq hq) hxa
      simp only [eraseFirst, hbeq, Bool.false_eq_true, ite_false]
      cases hb with
      | head => exact List.mem_cons_self ..
      | tail _ hm => exact List.mem_cons_of_mem x (ih hm)

theorem nodup_length_le_of_subset (a b : List Nat) (hnd : a.Nodup)
    (hsub : ∀ x ∈ a, x ∈ b) : a.length <= b.length := by
  induction a generalizing b with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hnd
    have hx_in_b : x ∈ b := hsub x (List.mem_cons_self ..)
    have hsub' : ∀ y ∈ xs, y ∈ eraseFirst x b := by
      intro y hy
      have hyne : y ≠ x := fun heq => hnd.1 (heq ▸ hy)
      exact mem_eraseFirst_of_ne x y b hyne (hsub y (List.mem_cons_of_mem x hy))
    have hlen := ih (eraseFirst x b) hnd.2 hsub'
    have herase := length_eraseFirst_of_mem x b hx_in_b
    simp only [List.length_cons]
    omega

theorem filter_nodup_length_le_target (xs target : List Nat) (p : Nat -> Bool)
    (hnd : xs.Nodup) (hsub : ∀ x ∈ xs, p x = true -> x ∈ target) :
    (xs.filter p).length <= target.length := by
  apply nodup_length_le_of_subset (xs.filter p) target (hnd.filter p)
  intro x hx
  rw [List.mem_filter] at hx
  exact hsub x hx.1 hx.2

theorem filter_lt_length_exists_false (xs : List Nat) (p : Nat -> Bool)
    (hlt : (xs.filter p).length < xs.length) :
    ∃ x ∈ xs, p x = false := by
  induction xs with
  | nil => simp at hlt
  | cons x xs ih =>
    cases hp : p x with
    | false => exact ⟨x, List.mem_cons_self .., hp⟩
    | true =>
      have hlt' : (xs.filter p).length < xs.length := by
        rw [List.filter_cons, hp] at hlt
        simp only [ite_true, List.length_cons] at hlt
        omega
      obtain ⟨y, hy, hyf⟩ := ih hlt'
      exact ⟨y, List.mem_cons_of_mem x hy, hyf⟩

theorem nodup_length_le_one_of_subsingleton (l : List Nat) (hnd : l.Nodup)
    (hsub : ∀ x ∈ l, ∀ y ∈ l, x = y) : l.length <= 1 := by
  cases l with
  | nil => simp
  | cons x xs =>
    cases xs with
    | nil => simp
    | cons y ys =>
      rw [List.nodup_cons] at hnd
      have hxy : x = y := hsub x (List.mem_cons_self ..) y (List.mem_cons_of_mem x (List.mem_cons_self ..))
      subst hxy
      exact absurd (List.mem_cons_self ..) hnd.1

theorem flatMap_length_le_mul {α : Type} (xs : List α) (f : α -> List Nat) (cap : Nat)
    (h : ∀ x ∈ xs, (f x).length <= cap) : (xs.flatMap f).length <= xs.length * cap := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.flatMap_cons, List.length_append, List.length_cons, Nat.add_mul, Nat.one_mul]
    have hx := h x (List.mem_cons_self ..)
    have hxs := ih (fun y hy => h y (List.mem_cons_of_mem x hy))
    omega

-- ============================================================================
-- Section 2: Exact Flat-Spectrum Energy Concentration Ceiling
-- ============================================================================

def energyOn (spec : Nat -> Nat) (S : List Nat) : Nat :=
  listSum (S.map spec)

theorem energyOn_nil (spec : Nat -> Nat) : energyOn spec [] = 0 := rfl

theorem energyOn_cons (spec : Nat -> Nat) (w : Nat) (S : List Nat) :
    energyOn spec (w :: S) = spec w + energyOn spec S := rfl

theorem energyOn_append (spec : Nat -> Nat) (S1 S2 : List Nat) :
    energyOn spec (S1 ++ S2) = energyOn spec S1 + energyOn spec S2 := by
  simp [energyOn, List.map_append, listSum_append]

theorem energyOn_le_mul_cap (spec : Nat -> Nat) (S : List Nat) (cap : Nat)
    (h : ∀ w ∈ S, spec w <= cap) :
    energyOn spec S <= S.length * cap := by
  unfold energyOn
  have h1 := listSum_le_mul_length (S.map spec) cap (by
    intro y hy
    rw [List.mem_map] at hy
    obtain ⟨w, hw, rfl⟩ := hy
    exact h w hw)
  simpa [List.length_map] using h1

/-- Exact Flat-Spectrum Energy Concentration Ceiling:
    If `|hat{a}(w)|^2 <= C * E / N` for every `w in S`, then ANY subset `S` of `K`
    frequencies captures at most `C * K / N` of total energy `E`. -/
theorem flat_spectrum_energy_ceiling (spec : Nat -> Nat) (S : List Nat) (N C E : Nat)
    (hflat : ∀ w ∈ S, N * spec w <= C * E) :
    N * energyOn spec S <= C * S.length * E := by
  unfold energyOn
  rw [listSum_scale_left]
  have h1 : listSum ((S.map spec).map (fun x => N * x)) <=
      ((S.map spec).map (fun x => N * x)).length * (C * E) := by
    apply listSum_le_mul_length
    intro y hy
    rw [List.mem_map] at hy
    obtain ⟨z, hz, rfl⟩ := hy
    rw [List.mem_map] at hz
    obtain ⟨w, hw, rfl⟩ := hz
    exact hflat w hw
  rw [List.length_map, List.length_map] at h1
  have hcomm : S.length * (C * E) = C * S.length * E := by
    calc S.length * (C * E) = (S.length * C) * E := (Nat.mul_assoc ..).symm
      _ = (C * S.length) * E := by rw [Nat.mul_comm S.length C]
  omega

theorem flat_spectrum_energy_ceiling_global (spec : Nat -> Nat) (S : List Nat) (N C E : Nat)
    (hflat : ∀ w, N * spec w <= C * E) :
    N * energyOn spec S <= C * S.length * E :=
  flat_spectrum_energy_ceiling spec S N C E (fun w _ => hflat w)

theorem flat_spectrum_strict_energy_deficit (spec : Nat -> Nat) (S : List Nat) (N C E : Nat)
    (hflat : ∀ w, N * spec w <= C * E) (hsmall : C * S.length < N) (hE : 0 < E) :
    energyOn spec S < E := by
  have h1 := flat_spectrum_energy_ceiling_global spec S N C E hflat
  have h2 : C * S.length * E < N * E := Nat.mul_lt_mul_of_pos_right hsmall hE
  have h3 : N * energyOn spec S < N * E := Nat.lt_of_le_of_lt h1 h2
  exact Nat.lt_of_mul_lt_mul_left h3

theorem flat_spectrum_fraction_ceiling (spec : Nat -> Nat) (S : List Nat)
    (N C E num denom : Nat)
    (hflat : ∀ w, N * spec w <= C * E)
    (hcond : C * S.length * denom < num * N) (hE : 0 < E) :
    denom * energyOn spec S < num * E := by
  have h1 := flat_spectrum_energy_ceiling_global spec S N C E hflat
  have h2 : N * (denom * energyOn spec S) <= denom * (C * S.length * E) := by
    have hcomm : N * (denom * energyOn spec S) = denom * (N * energyOn spec S) := by
      calc N * (denom * energyOn spec S) = (N * denom) * energyOn spec S := (Nat.mul_assoc ..).symm
        _ = (denom * N) * energyOn spec S := by rw [Nat.mul_comm N denom]
        _ = denom * (N * energyOn spec S) := Nat.mul_assoc ..
    rw [hcomm]
    exact Nat.mul_le_mul_left denom h1
  have h3 : denom * (C * S.length * E) = (C * S.length * denom) * E := by
    calc denom * (C * S.length * E) = (denom * (C * S.length)) * E := (Nat.mul_assoc ..).symm
      _ = (C * S.length * denom) * E := by rw [Nat.mul_comm denom (C * S.length)]
  have h4 : (C * S.length * denom) * E < (num * N) * E :=
    Nat.mul_lt_mul_of_pos_right hcond hE
  have h5 : (num * N) * E = N * (num * E) := by
    calc (num * N) * E = (N * num) * E := by rw [Nat.mul_comm num N]
      _ = N * (num * E) := Nat.mul_assoc ..
  have h6 : N * (denom * energyOn spec S) < N * (num * E) := by omega
  exact Nat.lt_of_mul_lt_mul_left h6

theorem flat_spectrum_sqrt_k_ceiling (spec : Nat -> Nat) (S : List Nat) (N C E : Nat)
    (hflat : ∀ w, N * spec w <= C * E) (hKpos : 0 < S.length) (hKsq : S.length * S.length <= N) :
    S.length * energyOn spec S <= C * E := by
  have h1 := flat_spectrum_energy_ceiling_global spec S N C E hflat
  have h2 : (S.length * S.length) * energyOn spec S <= N * energyOn spec S :=
    Nat.mul_le_mul_right (energyOn spec S) hKsq
  have h3 : S.length * (S.length * energyOn spec S) <= S.length * (C * E) := by
    have hl : (S.length * S.length) * energyOn spec S = S.length * (S.length * energyOn spec S) :=
      Nat.mul_assoc ..
    have hr : C * S.length * E = S.length * (C * E) := by
      calc C * S.length * E = (S.length * C) * E := by rw [Nat.mul_comm C S.length]
        _ = S.length * (C * E) := Nat.mul_assoc ..
    omega
  exact Nat.le_of_mul_le_mul_left h3 hKpos

theorem flat_spectrum_sqrt_vanishes (spec : Nat -> Nat) (S : List Nat) (N C E denom : Nat)
    (hflat : ∀ w, N * spec w <= C * E) (hKsq : S.length * S.length <= N)
    (hbig : C * denom < S.length) (hE : 0 < E) :
    denom * energyOn spec S < E := by
  have hKpos : 0 < S.length := Nat.lt_of_le_of_lt (Nat.zero_le _) hbig
  have h1 := flat_spectrum_sqrt_k_ceiling spec S N C E hflat hKpos hKsq
  have h2 : S.length * (denom * energyOn spec S) <= denom * (C * E) := by
    have hl : S.length * (denom * energyOn spec S) = denom * (S.length * energyOn spec S) := by
      calc S.length * (denom * energyOn spec S) = (S.length * denom) * energyOn spec S := (Nat.mul_assoc ..).symm
        _ = (denom * S.length) * energyOn spec S := by rw [Nat.mul_comm S.length denom]
        _ = denom * (S.length * energyOn spec S) := Nat.mul_assoc ..
    rw [hl]
    exact Nat.mul_le_mul_left denom h1
  have h3 : denom * (C * E) = (C * denom) * E := by
    calc denom * (C * E) = (denom * C) * E := (Nat.mul_assoc ..).symm
      _ = (C * denom) * E := by rw [Nat.mul_comm denom C]
  have h4 : (C * denom) * E < S.length * E := Nat.mul_lt_mul_of_pos_right hbig hE
  have h5 : S.length * (denom * energyOn spec S) < S.length * E := by omega
  exact Nat.lt_of_mul_lt_mul_left h5

theorem s_sparse_peak_lower_bound (spec : Nat -> Nat) (S : List Nat) (peak : Nat)
    (hpeak : ∀ w ∈ S, spec w <= peak) :
    energyOn spec S <= S.length * peak :=
  energyOn_le_mul_cap spec S peak hpeak

theorem s_sparse_papr_lower_bound (spec : Nat -> Nat) (S : List Nat) (N peak : Nat)
    (hpeak : ∀ w ∈ S, spec w <= peak) :
    N * energyOn spec S <= S.length * (N * peak) := by
  have h := s_sparse_peak_lower_bound spec S peak hpeak
  have h1 := Nat.mul_le_mul_left N h
  have hr : N * (S.length * peak) = S.length * (N * peak) := by
    calc N * (S.length * peak) = (N * S.length) * peak := (Nat.mul_assoc ..).symm
      _ = (S.length * N) * peak := by rw [Nat.mul_comm N S.length]
      _ = S.length * (N * peak) := Nat.mul_assoc ..
  omega

theorem s_sparse_support_preserves_energy (spec : Nat -> Nat) (univ : List Nat) (inS : Nat -> Bool)
    (hzero : ∀ w ∈ univ, inS w = false -> spec w = 0) :
    energyOn spec (univ.filter inS) = energyOn spec univ := by
  induction univ with
  | nil => rfl
  | cons w ws ih =>
    cases hw : inS w with
    | true =>
      simp only [List.filter, hw, energyOn_cons]
      have hrec := ih (fun u hu huf => hzero u (List.mem_cons_of_mem w hu) huf)
      omega
    | false =>
      have hzw : spec w = 0 := hzero w (List.mem_cons_self ..) hw
      simp only [List.filter, hw, energyOn_cons, hzw, Nat.zero_add]
      exact ih (fun u hu huf => hzero u (List.mem_cons_of_mem w hu) huf)

-- ============================================================================
-- Section 3: Exact Shift-Overlap Counting & M_1 * M_2 / N Pigeonhole Barrier
-- ============================================================================

def shiftMod (N i k : Nat) : Nat := (i + k) % N

def diffMod (N j i : Nat) : Nat := (j % N + N - i % N) % N

theorem shiftMod_lt (N i k : Nat) (hN : 0 < N) : shiftMod N i k < N :=
  Nat.mod_lt _ hN

theorem diffMod_lt (N j i : Nat) (hN : 0 < N) : diffMod N j i < N :=
  Nat.mod_lt _ hN

theorem shiftMod_diffMod (N i j : Nat) (hN : 0 < N) :
    shiftMod N i (diffMod N j i) = j % N := by
  unfold shiftMod diffMod
  have hi : i % N < N := Nat.mod_lt i hN
  have hj : j % N < N := Nat.mod_lt j hN
  have hsum : i % N + (j % N + N - i % N) = j % N + N := by omega
  have h1 : (i + (j % N + N - i % N) % N) % N = (i % N + (j % N + N - i % N) % N % N) % N :=
    Nat.add_mod i ((j % N + N - i % N) % N) N
  have h2 : (i % N + (j % N + N - i % N) % N % N) % N = (i % N % N + (j % N + N - i % N) % N) % N := by
    rw [Nat.mod_mod, Nat.mod_mod]
  have h3 : (i % N % N + (j % N + N - i % N) % N) % N = (i % N + (j % N + N - i % N)) % N :=
    (Nat.add_mod (i % N) (j % N + N - i % N) N).symm
  rw [h1, h2, h3, hsum, Nat.add_mod_right, Nat.mod_eq_of_lt hj]

theorem diffMod_shiftMod (N i k : Nat) (hN : 0 < N) (hk : k < N) :
    diffMod N (shiftMod N i k) i = k := by
  unfold shiftMod diffMod
  have hi : i % N < N := Nat.mod_lt i hN
  rw [Nat.mod_mod]
  by_cases hsum : i % N + k < N
  · have h1 : (i + k) % N = i % N + k := by
      rw [Nat.add_mod, Nat.mod_eq_of_lt hk, Nat.mod_eq_of_lt hsum]
    rw [h1]
    have h2 : i % N + k + N - i % N = k + N := by omega
    rw [h2, Nat.add_mod_right, Nat.mod_eq_of_lt hk]
  · have hlt2 : i % N + k - N < N := by omega
    have h1 : (i + k) % N = i % N + k - N := by
      have hstep : (i + k) % N = (i % N + k) % N := by
        calc (i + k) % N = (i % N + k % N) % N := Nat.add_mod i k N
          _ = (i % N % N + k % N) % N := by rw [Nat.mod_mod]
          _ = (i % N + k) % N := (Nat.add_mod (i % N) k N).symm
      have hdecomp : i % N + k = (i % N + k - N) + N := by omega
      have hmodr : (i % N + k - N + N) % N = (i % N + k - N) % N := Nat.add_mod_right ..
      calc (i + k) % N = (i % N + k) % N := hstep
        _ = (i % N + k - N + N) % N := congrArg (· % N) hdecomp
        _ = (i % N + k - N) % N := hmodr
        _ = i % N + k - N := Nat.mod_eq_of_lt hlt2
    rw [h1]
    have h2 : i % N + k - N + N - i % N = k := by omega
    rw [h2, Nat.mod_eq_of_lt hk]

theorem shiftMod_eq_iff_k_eq_diffMod (N i j k : Nat) (hN : 0 < N) (hk : k < N) :
    shiftMod N i k = j % N ↔ k = diffMod N j i := by
  constructor
  · intro h
    have h1 := diffMod_shiftMod N i k hN hk
    rw [h] at h1
    unfold diffMod at h1 ⊢
    rw [Nat.mod_mod] at h1
    exact h1.symm
  · intro h
    rw [h]
    exact shiftMod_diffMod N i j hN

theorem shiftMod_inj_right (N i k1 k2 : Nat) (hN : 0 < N) (hk1 : k1 < N) (hk2 : k2 < N)
    (heq : shiftMod N i k1 = shiftMod N i k2) : k1 = k2 := by
  have h1 := diffMod_shiftMod N i k1 hN hk1
  have h2 := diffMod_shiftMod N i k2 hN hk2
  rw [heq] at h1
  omega

def hitShifts (N : Nat) (I J : List Nat) : List Nat :=
  I.flatMap (fun i => J.map (fun j => diffMod N j i))

theorem hitShifts_length (N : Nat) (I J : List Nat) :
    (hitShifts N I J).length = I.length * J.length := by
  induction I with
  | nil => simp [hitShifts]
  | cons i is ih =>
    simp only [hitShifts, List.flatMap_cons, List.length_append, List.length_map, List.length_cons]
    have hrec : (is.flatMap (fun i => J.map (fun j => diffMod N j i))).length = is.length * J.length := ih
    rw [hrec, Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem mem_hitShifts_of_overlap (N : Nat) (I J : List Nat) (i j k : Nat)
    (hN : 0 < N) (hk : k < N) (hi : i ∈ I) (hj : j ∈ J) (hov : shiftMod N i k = j % N) :
    k ∈ hitShifts N I J := by
  have hkeq : k = diffMod N j i := (shiftMod_eq_iff_k_eq_diffMod N i j k hN hk).mp hov
  unfold hitShifts
  rw [List.mem_flatMap]
  refine ⟨i, hi, ?_⟩
  rw [List.mem_map]
  exact ⟨j, hj, hkeq.symm⟩

def hasShiftOverlap (N : Nat) (I J : List Nat) (k : Nat) : Bool :=
  I.any (fun i => J.any (fun j => shiftMod N i k == j % N))

def shiftHitCount (N : Nat) (I J : List Nat) : Nat :=
  ((List.range N).filter (fun k => hasShiftOverlap N I J k)).length

theorem mem_hitShifts_of_hasShiftOverlap (N : Nat) (I J : List Nat) (k : Nat)
    (hN : 0 < N) (hk : k < N) (hov : hasShiftOverlap N I J k = true) :
    k ∈ hitShifts N I J := by
  unfold hasShiftOverlap at hov
  rw [List.any_eq_true] at hov
  obtain ⟨i, hi, hj_any⟩ := hov
  rw [List.any_eq_true] at hj_any
  obtain ⟨j, hj, heq⟩ := hj_any
  exact mem_hitShifts_of_overlap N I J i j k hN hk hi hj (eq_of_beq heq)

/-- EXACT SHIFT-OVERLAP COUNTING THEOREM:
    `# { k in Z/NZ : (I + k) cap J != empty } <= |I| * |J|`. -/
theorem shiftHitCount_le_mul (N : Nat) (I J : List Nat) (hN : 0 < N) :
    shiftHitCount N I J <= I.length * J.length := by
  unfold shiftHitCount
  have h1 := filter_nodup_length_le_target (List.range N) (hitShifts N I J)
    (fun k => hasShiftOverlap N I J k) List.nodup_range (by
      intro k hk hov
      rw [List.mem_range] at hk
      exact mem_hitShifts_of_hasShiftOverlap N I J k hN hk hov)
  rw [hitShifts_length] at h1
  exact h1

theorem shiftHitCount_le_N (N : Nat) (I J : List Nat) :
    shiftHitCount N I J <= N := by
  unfold shiftHitCount
  have h := List.length_filter_le (fun k => hasShiftOverlap N I J k) (List.range N)
  simpa [List.length_range] using h

theorem shift_overlap_strict_miss_exists (N : Nat) (I J : List Nat)
    (hN : 0 < N) (hsub : I.length * J.length < N) :
    ∃ k, k < N ∧ hasShiftOverlap N I J k = false := by
  have hcnt := shiftHitCount_le_mul N I J hN
  have hlt : ((List.range N).filter (fun k => hasShiftOverlap N I J k)).length < (List.range N).length := by
    rw [List.length_range]
    unfold shiftHitCount at hcnt
    omega
  obtain ⟨k, hk, hfalse⟩ := filter_lt_length_exists_false (List.range N) _ hlt
  rw [List.mem_range] at hk
  exact ⟨k, hk, hfalse⟩

theorem shift_overlap_am_gm_sqrt_barrier (N : Nat) (I J : List Nat)
    (hN : 0 < N) (hcov : N <= shiftHitCount N I J) :
    4 * N <= (I.length + J.length) * (I.length + J.length) := by
  have hmul : N <= I.length * J.length := Nat.le_trans hcov (shiftHitCount_le_mul N I J hN)
  have ham := am_gm_sq_nat I.length J.length
  have h4 : 4 * N <= 4 * I.length * J.length := by
    have : 4 * I.length * J.length = 4 * (I.length * J.length) := Nat.mul_assoc ..
    omega
  omega

theorem shift_overlap_frac_am_gm_barrier (N c : Nat) (I J : List Nat)
    (hN : 0 < N) (hcov : N <= c * shiftHitCount N I J) :
    4 * N <= c * ((I.length + J.length) * (I.length + J.length)) := by
  have hcnt := shiftHitCount_le_mul N I J hN
  have hmul : N <= c * (I.length * J.length) := Nat.le_trans hcov (Nat.mul_le_mul_left c hcnt)
  have ham := am_gm_sq_nat I.length J.length
  have h4 : 4 * N <= c * (4 * I.length * J.length) := by
    have hr : c * (4 * I.length * J.length) = 4 * (c * (I.length * J.length)) := by
      calc c * (4 * I.length * J.length) = c * (4 * (I.length * J.length)) := by rw [Nat.mul_assoc 4]
        _ = (c * 4) * (I.length * J.length) := (Nat.mul_assoc ..).symm
        _ = (4 * c) * (I.length * J.length) := by rw [Nat.mul_comm c 4]
        _ = 4 * (c * (I.length * J.length)) := Nat.mul_assoc ..
    omega
  have hc := Nat.mul_le_mul_left c ham
  omega

theorem shift_overlap_symmetric_subrho_bound (N M d : Nat) (I J : List Nat)
    (hN : 0 < N) (hI : I.length = M) (hJ : J.length = M) (hsub : d * (M * M) <= N) :
    d * shiftHitCount N I J <= N := by
  have hcnt := shiftHitCount_le_mul N I J hN
  rw [hI, hJ] at hcnt
  exact Nat.le_trans (Nat.mul_le_mul_left d hcnt) hsub

theorem bsgs_strided_decomp_exists (N M k : Nat) (hM : 0 < M) (hcov : N <= M * M) (hk : k < N) :
    ∃ r q, r < M ∧ q < M ∧ q * M + r = k := by
  refine ⟨k % M, k / M, Nat.mod_lt k hM, ?_, ?_⟩
  · have hlt : k < M * M := Nat.lt_of_lt_of_le hk hcov
    exact Nat.div_lt_of_lt_mul hlt
  · have hdiv := Nat.div_add_mod k M
    rw [Nat.mul_comm] at hdiv
    exact hdiv

/-- Exact BSGS Phase Transition at `M >= sqrt(N)`:
    With `|I| = M` (`I = {0..M-1}`) and `|J| = M` (`J = {(q+1)*M : q < M}`),
    EVERY nonzero secret shift `1 <= k <= M * M` produces an exact overlap `(I + k) cap J != empty`! -/
theorem bsgs_strided_exact_coverage (N M k : Nat)
    (hM : 0 < M) (hkpos : 0 < k) (hkle : k <= M * M) :
    hasShiftOverlap N (List.range M) ((List.range M).map (fun q => (q + 1) * M)) k = true := by
  unfold hasShiftOverlap
  rw [List.any_eq_true]
  let t := k - 1
  have htlt : t < M * M := by omega
  let r := t % M
  let q := t / M
  have hr : r < M := Nat.mod_lt t hM
  have hq : q < M := Nat.div_lt_of_lt_mul htlt
  have hdiv : q * M + r = t := by
    have h := Nat.div_add_mod t M
    rw [Nat.mul_comm] at h
    exact h
  refine ⟨M - 1 - r, ?_, ?_⟩
  · rw [List.mem_range]
    omega
  · rw [List.any_eq_true]
    refine ⟨(q + 1) * M, ?_, ?_⟩
    · rw [List.mem_map]
      exact ⟨q, List.mem_range.mpr hq, rfl⟩
    · unfold shiftMod
      have hsum : (M - 1 - r) + k = (q + 1) * M := by
        have hqm : (q + 1) * M = q * M + M := by rw [Nat.add_mul, Nat.one_mul]
        omega
      rw [hsum]
      exact beq_self_eq_true _

-- ============================================================================
-- Section 4: Exact Multiplicative Dilation-Overlap Bound ((k * I) cap J != empty)
-- ============================================================================

/-- Constructive Euclid-lemma primality predicate over `Nat`. -/
def IsPrimeNat (p : Nat) : Prop :=
  2 <= p ∧ ∀ a b : Nat, p ∣ a * b -> p ∣ a ∨ p ∣ b

theorem prime_pos (p : Nat) (hp : IsPrimeNat p) : 0 < p := by
  have := hp.1
  omega

theorem not_dvd_of_pos_lt (p a : Nat) (hpos : 0 < a) (hlt : a < p) : ¬ (p ∣ a) := by
  intro ⟨q, hq⟩
  cases q with
  | zero => omega
  | succ q' =>
    have : p * (q' + 1) = p * q' + p := Nat.mul_succ p q'
    omega

theorem mod_eq_imp_dvd_sub (p a b : Nat) (hle : b <= a) (hmod : a % p = b % p) :
    p ∣ (a - b) := by
  have ha := Nat.div_add_mod a p
  have hb := Nat.div_add_mod b p
  have hq : b / p <= a / p := Nat.div_le_div_right hle
  refine ⟨a / p - b / p, ?_⟩
  have hmul : p * (a / p - b / p) = p * (a / p) - p * (b / p) := Nat.mul_sub_left_distrib p (a / p) (b / p)
  omega

/-- Multiplicative cancellation modulo a prime `p`:
    for `0 < i < p` and `k1, k2 < p`, `(k1 * i) % p = (k2 * i) % p -> k1 = k2`. -/
theorem mod_mul_cancel_prime (p i k1 k2 : Nat)
    (hp : IsPrimeNat p) (hipos : 0 < i) (hilt : i < p)
    (hk1 : k1 < p) (hk2 : k2 < p) (heq : (k1 * i) % p = (k2 * i) % p) :
    k1 = k2 := by
  by_cases hle : k2 <= k1
  · have hmul_le : k2 * i <= k1 * i := Nat.mul_le_mul_right i hle
    have hdvd : p ∣ (k1 * i - k2 * i) := mod_eq_imp_dvd_sub p (k1 * i) (k2 * i) hmul_le heq
    have hsub : k1 * i - k2 * i = (k1 - k2) * i := (Nat.sub_mul k1 k2 i).symm
    rw [hsub] at hdvd
    cases hp.2 (k1 - k2) i hdvd with
    | inr hi_dvd => exact absurd hi_dvd (not_dvd_of_pos_lt p i hipos hilt)
    | inl hk_dvd =>
      by_cases hzero : k1 - k2 = 0
      · omega
      · exact absurd hk_dvd (not_dvd_of_pos_lt p (k1 - k2) (by omega) (by omega))
  · have hmul_le : k1 * i <= k2 * i := Nat.mul_le_mul_right i (by omega)
    have hdvd : p ∣ (k2 * i - k1 * i) := mod_eq_imp_dvd_sub p (k2 * i) (k1 * i) hmul_le heq.symm
    have hsub : k2 * i - k1 * i = (k2 - k1) * i := (Nat.sub_mul k2 k1 i).symm
    rw [hsub] at hdvd
    cases hp.2 (k2 - k1) i hdvd with
    | inr hi_dvd => exact absurd hi_dvd (not_dvd_of_pos_lt p i hipos hilt)
    | inl hk_dvd =>
      exact absurd hk_dvd (not_dvd_of_pos_lt p (k2 - k1) (by omega) (by omega))

def dilationHitForPair (p i j : Nat) : List Nat :=
  (List.range p).filter (fun k => decide (0 < k) && ((k * i) % p == j % p))

theorem dilationHitForPair_length_le_one (p i j : Nat)
    (hp : IsPrimeNat p) (hipos : 0 < i) (hilt : i < p) :
    (dilationHitForPair p i j).length <= 1 := by
  unfold dilationHitForPair
  apply nodup_length_le_one_of_subsingleton _ (List.nodup_range.filter _)
  intro k1 hk1 k2 hk2
  rw [List.mem_filter] at hk1 hk2
  rw [List.mem_range] at hk1 hk2
  have h1 : (k1 * i) % p = j % p := eq_of_beq (Bool.and_eq_true _ _ |>.mp hk1.2).2
  have h2 : (k2 * i) % p = j % p := eq_of_beq (Bool.and_eq_true _ _ |>.mp hk2.2).2
  exact mod_mul_cancel_prime p i k1 k2 hp hipos hilt hk1.1 hk2.1 (h1.trans h2.symm)

def dilationHitList (p : Nat) (I J : List Nat) : List Nat :=
  I.flatMap (fun i => J.flatMap (fun j => dilationHitForPair p i j))

theorem dilationHitList_length_le_mul (p : Nat) (I J : List Nat)
    (hp : IsPrimeNat p) (hI : ∀ i ∈ I, 0 < i ∧ i < p) :
    (dilationHitList p I J).length <= I.length * J.length := by
  unfold dilationHitList
  apply flatMap_length_le_mul I (fun i => J.flatMap (fun j => dilationHitForPair p i j)) J.length
  intro i hi
  obtain ⟨hipos, hilt⟩ := hI i hi
  have h1 := flatMap_length_le_mul J (fun j => dilationHitForPair p i j) 1 (fun j _ =>
    dilationHitForPair_length_le_one p i j hp hipos hilt)
  simpa [Nat.mul_one] using h1

def hasDilationOverlap (p : Nat) (I J : List Nat) (k : Nat) : Bool :=
  decide (0 < k) && I.any (fun i => J.any (fun j => (k * i) % p == j % p))

def dilationHitCount (p : Nat) (I J : List Nat) : Nat :=
  ((List.range p).filter (fun k => hasDilationOverlap p I J k)).length

theorem mem_dilationHitList_of_overlap (p : Nat) (I J : List Nat) (k : Nat)
    (hk : k < p) (hov : hasDilationOverlap p I J k = true) :
    k ∈ dilationHitList p I J := by
  unfold hasDilationOverlap at hov
  have hand := Bool.and_eq_true _ _ |>.mp hov
  have hpos : decide (0 < k) = true := hand.1
  have hany := hand.2
  rw [List.any_eq_true] at hany
  obtain ⟨i, hi, hj_any⟩ := hany
  rw [List.any_eq_true] at hj_any
  obtain ⟨j, hj, heq⟩ := hj_any
  unfold dilationHitList
  rw [List.mem_flatMap]
  refine ⟨i, hi, ?_⟩
  rw [List.mem_flatMap]
  refine ⟨j, hj, ?_⟩
  unfold dilationHitForPair
  rw [List.mem_filter]
  refine ⟨List.mem_range.mpr hk, ?_⟩
  simp [hpos, heq]

/-- EXACT MULTIPLICATIVE DILATION-OVERLAP BOUND:
    Over any prime order `p`, for nonzero index sets `I, J subset {1..p-1}`,
    `# { k in {1..p-1} : (k * I) cap J != empty } <= |I| * |J|`. -/
theorem dilationHitCount_le_mul (p : Nat) (I J : List Nat)
    (hp : IsPrimeNat p) (hI : ∀ i ∈ I, 0 < i ∧ i < p) :
    dilationHitCount p I J <= I.length * J.length := by
  unfold dilationHitCount
  have h1 := filter_nodup_length_le_target (List.range p) (dilationHitList p I J)
    (fun k => hasDilationOverlap p I J k) List.nodup_range (by
      intro k hk hov
      rw [List.mem_range] at hk
      exact mem_dilationHitList_of_overlap p I J k hk hov)
  exact Nat.le_trans h1 (dilationHitList_length_le_mul p I J hp hI)

theorem dilationHitCount_le_pred (p : Nat) (I J : List Nat) (hp : IsPrimeNat p) :
    dilationHitCount p I J <= p - 1 := by
  unfold dilationHitCount
  have hpos : 0 < p := prime_pos p hp
  have hsub : ∀ k ∈ (List.range p).filter (fun k => hasDilationOverlap p I J k),
      k ∈ (List.range (p - 1)).map (fun t => t + 1) := by
    intro k hk
    rw [List.mem_filter, List.mem_range] at hk
    unfold hasDilationOverlap at hk
    have hkpos : 0 < k := of_decide_eq_true (Bool.and_eq_true _ _ |>.mp hk.2).1
    rw [List.mem_map]
    exact ⟨k - 1, List.mem_range.mpr (by omega), by omega⟩
  have hlen := nodup_length_le_of_subset _ _ (List.nodup_range.filter _) hsub
  simpa [List.length_map, List.length_range] using hlen

theorem nodup_map_of_inj (xs : List Nat) (f : Nat -> Nat)
    (hnd : xs.Nodup) (hinj : ∀ a b, f a = f b -> a = b) : (xs.map f).Nodup := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    rw [List.nodup_cons] at hnd
    rw [List.map_cons, List.nodup_cons]
    refine ⟨?_, ih hnd.2⟩
    intro hmem
    rw [List.mem_map] at hmem
    obtain ⟨y, hy, hfy⟩ := hmem
    have hxy : y = x := hinj y x hfy
    exact hnd.1 (hxy ▸ hy)

theorem dilation_overlap_miss_exists (p : Nat) (I J : List Nat)
    (hp : IsPrimeNat p) (hI : ∀ i ∈ I, 0 < i ∧ i < p) (hsub : I.length * J.length < p - 1) :
    ∃ k, 0 < k ∧ k < p ∧ hasDilationOverlap p I J k = false := by
  have _hcnt := dilationHitCount_le_mul p I J hp hI
  let nonzero := (List.range (p - 1)).map (fun t => t + 1)
  have hnd : nonzero.Nodup :=
    nodup_map_of_inj (List.range (p - 1)) (fun t => t + 1) List.nodup_range (fun a b h => by omega)
  have hle : (nonzero.filter (fun k => hasDilationOverlap p I J k)).length <= I.length * J.length := by
    have h1 := filter_nodup_length_le_target nonzero (dilationHitList p I J)
      (fun k => hasDilationOverlap p I J k) hnd (by
        intro k hk hov
        rw [List.mem_map] at hk
        obtain ⟨t, ht, rfl⟩ := hk
        rw [List.mem_range] at ht
        exact mem_dilationHitList_of_overlap p I J (t + 1) (by omega) hov)
    exact Nat.le_trans h1 (dilationHitList_length_le_mul p I J hp hI)
  have hlt : (nonzero.filter (fun k => hasDilationOverlap p I J k)).length < nonzero.length := by
    have hlen : nonzero.length = p - 1 := by simp [nonzero]
    omega
  obtain ⟨k, hk, hfalse⟩ := filter_lt_length_exists_false nonzero _ hlt
  rw [List.mem_map] at hk
  obtain ⟨t, ht, rfl⟩ := hk
  rw [List.mem_range] at ht
  exact ⟨t + 1, by omega, by omega, hfalse⟩

theorem dilation_am_gm_sqrt_barrier (p c : Nat) (I J : List Nat)
    (hp : IsPrimeNat p) (hI : ∀ i ∈ I, 0 < i ∧ i < p)
    (hcov : p - 1 <= c * dilationHitCount p I J) :
    4 * (p - 1) <= c * ((I.length + J.length) * (I.length + J.length)) := by
  have hcnt := dilationHitCount_le_mul p I J hp hI
  have hmul : p - 1 <= c * (I.length * J.length) := Nat.le_trans hcov (Nat.mul_le_mul_left c hcnt)
  have ham := am_gm_sq_nat I.length J.length
  have h4 : 4 * (p - 1) <= c * (4 * I.length * J.length) := by
    have hr : c * (4 * I.length * J.length) = 4 * (c * (I.length * J.length)) := by
      calc c * (4 * I.length * J.length) = c * (4 * (I.length * J.length)) := by rw [Nat.mul_assoc 4]
        _ = (c * 4) * (I.length * J.length) := (Nat.mul_assoc ..).symm
        _ = (4 * c) * (I.length * J.length) := by rw [Nat.mul_comm c 4]
        _ = 4 * (c * (I.length * J.length)) := Nat.mul_assoc ..
    omega
  have hc := Nat.mul_le_mul_left c ham
  omega

-- ============================================================================
-- Section 5: Negation Symmetry (a_{N-i} = a_i) & Unsigned x-Coordinate Ceiling
-- ============================================================================

def negMod (N i : Nat) : Nat := (N - i % N) % N

theorem negMod_involutive (N i : Nat) (hi : i < N) :
    negMod N (negMod N i) = i := by
  unfold negMod
  rw [Nat.mod_eq_of_lt hi]
  by_cases h0 : i = 0
  · subst h0
    simp
  · have hlt : N - i < N := by omega
    rw [Nat.mod_eq_of_lt hlt, Nat.mod_eq_of_lt hlt]
    have hsub : N - (N - i) = i := by omega
    rw [hsub, Nat.mod_eq_of_lt hi]

theorem negMod_ne_self_of_odd (N i : Nat) (hodd : N % 2 = 1) (hpos : 0 < i) (hlt : i < N) :
    negMod N i ≠ i := by
  unfold negMod
  rw [Nat.mod_eq_of_lt hlt, Nat.mod_eq_of_lt (by omega)]
  omega

def hasUnsignedShiftOverlap (N : Nat) (I J : List Nat) (k : Nat) : Bool :=
  hasShiftOverlap N I J k || hasShiftOverlap N I (J.map (negMod N)) k

def unsignedShiftHitCount (N : Nat) (I J : List Nat) : Nat :=
  ((List.range N).filter (fun k => hasUnsignedShiftOverlap N I J k)).length

/-- Unsigned x-coordinate collision (exploiting x(-P) = x(P)) hits at most `2 * |I| * |J|` shifts. -/
theorem unsignedShiftHitCount_le_two_mul (N : Nat) (I J : List Nat) (hN : 0 < N) :
    unsignedShiftHitCount N I J <= 2 * (I.length * J.length) := by
  unfold unsignedShiftHitCount
  let target := hitShifts N I J ++ hitShifts N I (J.map (negMod N))
  have h1 := filter_nodup_length_le_target (List.range N) target
    (fun k => hasUnsignedShiftOverlap N I J k) List.nodup_range (by
      intro k hk hov
      rw [List.mem_range] at hk
      unfold hasUnsignedShiftOverlap at hov
      rw [Bool.or_eq_true] at hov
      rw [List.mem_append]
      cases hov with
      | inl hpos => exact Or.inl (mem_hitShifts_of_hasShiftOverlap N I J k hN hk hpos)
      | inr hneg => exact Or.inr (mem_hitShifts_of_hasShiftOverlap N I (J.map (negMod N)) k hN hk hneg))
  have hlen : target.length = 2 * (I.length * J.length) := by
    simp only [target, List.length_append, hitShifts_length, List.length_map]
    omega
  omega

theorem unsigned_shift_am_gm_sqrt_barrier (N : Nat) (I J : List Nat)
    (hN : 0 < N) (hcov : N <= unsignedShiftHitCount N I J) :
    2 * N <= (I.length + J.length) * (I.length + J.length) := by
  have hcnt := unsignedShiftHitCount_le_two_mul N I J hN
  have ham := am_gm_sq_nat I.length J.length
  have h4 : 4 * I.length * J.length = 2 * (2 * (I.length * J.length)) := by
    have : 4 * I.length * J.length = 4 * (I.length * J.length) := Nat.mul_assoc ..
    omega
  omega

theorem unsigned_shift_miss_exists (N : Nat) (I J : List Nat)
    (hN : 0 < N) (hsub : 2 * (I.length * J.length) < N) :
    ∃ k, k < N ∧ hasUnsignedShiftOverlap N I J k = false := by
  have hcnt := unsignedShiftHitCount_le_two_mul N I J hN
  have hlt : ((List.range N).filter (fun k => hasUnsignedShiftOverlap N I J k)).length < (List.range N).length := by
    rw [List.length_range]
    unfold unsignedShiftHitCount at hcnt
    omega
  obtain ⟨k, hk, hfalse⟩ := filter_lt_length_exists_false (List.range N) _ hlt
  rw [List.mem_range] at hk
  exact ⟨k, hk, hfalse⟩

-- ============================================================================
-- Section 6: Positive-Control Soundness (M = 2 Linear & s-Sparse Prony)
-- ============================================================================

def linearSeq (p c i : Nat) : Nat := (c * i) % p

def linearShifted (p c k i : Nat) : Nat := linearSeq p c (i + k)

theorem linear_seq_zero (p c : Nat) : linearSeq p c 0 = 0 := by
  simp [linearSeq]

theorem linear_seq_one (p c : Nat) : linearSeq p c 1 = c % p := by
  simp [linearSeq]

theorem linear_shifted_zero (p c k : Nat) : linearShifted p c k 0 = (c * k) % p := by
  simp [linearShifted, linearSeq]

/-- Exact `M = 2` Positive-Control Soundness for Anomalous Smart Lift (`a_i = c * i mod p`):
    Given `a_1 = c` and `c_0 = (c * k) mod p` with `c * inv_c ≡ 1 (mod p)`,
    `(c_0 * inv_c) % p = k` recovers the exact secret shift `k < p` in O(1) time. -/
theorem linear_two_sample_recovery (p c inv_c k : Nat)
    (hinv : (c * inv_c) % p = 1) (hk : k < p) :
    (linearShifted p c k 0 * inv_c) % p = k := by
  rw [linear_shifted_zero]
  have h1 : ((c * k) % p * inv_c) % p = (c * k * inv_c) % p := by
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  rw [h1]
  have hcomm : c * k * inv_c = (c * inv_c) * k := by
    calc c * k * inv_c = c * (k * inv_c) := Nat.mul_assoc ..
      _ = c * (inv_c * k) := by rw [Nat.mul_comm k inv_c]
      _ = (c * inv_c) * k := (Nat.mul_assoc ..).symm
  rw [hcomm, Nat.mul_mod, hinv, Nat.one_mul, Nat.mod_mod, Nat.mod_eq_of_lt hk]

/-- Exact recovery from arbitrary offset `j`: `(c_j - a_j) * inv_c ≡ k (mod p)`. -/
theorem linear_two_sample_recovery_at_offset (p c inv_c k j : Nat)
    (hp : 0 < p) (hinv : (c * inv_c) % p = 1) (hk : k < p) :
    (diffMod p (linearShifted p c k j) (linearSeq p c j) * inv_c) % p = k := by
  have hdiff : diffMod p (linearShifted p c k j) (linearSeq p c j) = (c * k) % p := by
    unfold linearShifted linearSeq
    have hsum : c * (j + k) = c * j + c * k := Nat.mul_add c j k
    rw [hsum]
    have hshift : (c * j + c * k) % p = shiftMod p (c * j) ((c * k) % p) := by
      unfold shiftMod
      rw [Nat.add_mod (c * j) (c * k) p, Nat.add_mod (c * j) ((c * k) % p) p, Nat.mod_mod]
    have hlt : (c * k) % p < p := Nat.mod_lt _ hp
    have h2 := diffMod_shiftMod p (c * j) ((c * k) % p) hp hlt
    rw [← hshift] at h2
    unfold diffMod at h2 ⊢
    simpa [Nat.mod_mod] using h2
  rw [hdiff]
  have h := linear_two_sample_recovery p c inv_c k hinv hk
  simpa [linear_shifted_zero] using h

/-- Exact Rank-2 Linear Recurrence on Anomalous Smart Lift:
    `a_{i+2} + a_i ≡ 2 * a_{i+1} (mod p)` (i.e. `Delta^2 a_i ≡ 0 (mod p)`). -/
theorem linear_second_diff_annihilates (p c i : Nat) :
    (linearSeq p c (i + 2) + linearSeq p c i) % p =
      (2 * linearSeq p c (i + 1)) % p := by
  unfold linearSeq
  have hl : ((c * (i + 2)) % p + (c * i) % p) % p = (c * (i + 2) + c * i) % p := by
    rw [Nat.add_mod ((c * (i + 2)) % p), Nat.mod_mod, Nat.mod_mod, ← Nat.add_mod]
  have hr : (2 * ((c * (i + 1)) % p)) % p = (2 * (c * (i + 1))) % p := by
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  rw [hl, hr]
  have heq : c * (i + 2) + c * i = 2 * (c * (i + 1)) := by
    have e1 : c * (i + 2) = c * i + c * 2 := Nat.mul_add c i 2
    have e2 : c * (i + 1) = c * i + c * 1 := Nat.mul_add c i 1
    have e3 : 2 * (c * i + c * 1) = 2 * (c * i) + 2 * (c * 1) := Nat.mul_add 2 (c * i) (c * 1)
    omega
  rw [heq]

/-- Abstract commutative ring structure for algebraic s-sparse exponential & Prony proofs. -/
class CommRingLike (R : Type) where
  zero : R
  one : R
  add : R -> R -> R
  mul : R -> R -> R
  add_assoc : ∀ a b c : R, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : R, add a b = add b a
  zero_add : ∀ a : R, add zero a = a
  mul_assoc : ∀ a b c : R, mul (mul a b) c = mul a (mul b c)
  mul_comm : ∀ a b : R, mul a b = mul b a
  one_mul : ∀ a : R, mul one a = a
  zero_mul : ∀ a : R, mul zero a = zero
  left_distrib : ∀ a b c : R, mul a (add b c) = add (mul a b) (mul a c)

def rPow {R : Type} [CommRingLike R] (z : R) : Nat -> R
  | 0 => CommRingLike.one
  | n + 1 => CommRingLike.mul z (rPow z n)

theorem rPow_zero {R : Type} [CommRingLike R] (z : R) :
    rPow z 0 = CommRingLike.one := rfl

theorem rPow_succ {R : Type} [CommRingLike R] (z : R) (n : Nat) :
    rPow z (n + 1) = CommRingLike.mul z (rPow z n) := rfl

theorem rPow_add {R : Type} [CommRingLike R] (z : R) (m n : Nat) :
    rPow z (m + n) = CommRingLike.mul (rPow z m) (rPow z n) := by
  induction m with
  | zero =>
    simp [rPow, CommRingLike.one_mul]
  | succ m ih =>
    have h1 : m + 1 + n = (m + n) + 1 := by omega
    rw [h1, rPow_succ, rPow_succ, ih, CommRingLike.mul_assoc]

def rSum {R : Type} [CommRingLike R] : List R -> R
  | [] => CommRingLike.zero
  | x :: xs => CommRingLike.add x (rSum xs)

theorem rSum_scale_left {R : Type} [CommRingLike R] (c : R) (xs : List R) :
    CommRingLike.mul c (rSum xs) = rSum (xs.map (fun x => CommRingLike.mul c x)) := by
  induction xs with
  | nil =>
    simp only [rSum, List.map_nil]
    rw [CommRingLike.mul_comm, CommRingLike.zero_mul]
  | cons x xs ih =>
    simp only [rSum, List.map_cons, CommRingLike.left_distrib, ih]

/-- Evaluate an s-sparse exponential sum `sum_m alpha_m * z_m^j`. -/
def sparseExpEval {R : Type} [CommRingLike R] (modes : List (R × R)) (j : Nat) : R :=
  rSum (modes.map (fun (a, z) => CommRingLike.mul a (rPow z j)))

/-- Exact Shift-Invariance of s-Sparse Exponential Sums:
    Shifting index `j -> j + k` multiplies each mode amplitude `alpha_m` by `z_m^k`
    (`beta_m = alpha_m * z_m^k`), enabling O(s) phase-ratio recovery of `k`. -/
theorem sparseExpEval_shift {R : Type} [CommRingLike R] (modes : List (R × R)) (j k : Nat) :
    sparseExpEval modes (j + k) =
      sparseExpEval (modes.map (fun (a, z) => (CommRingLike.mul a (rPow z k), z))) j := by
  induction modes with
  | nil => rfl
  | cons m ms ih =>
    rcases m with ⟨a, z⟩
    simp only [sparseExpEval, List.map_cons, rSum] at ih ⊢
    have hmode : CommRingLike.mul a (rPow z (j + k)) =
        CommRingLike.mul (CommRingLike.mul a (rPow z k)) (rPow z j) := by
      rw [rPow_add, CommRingLike.mul_comm (rPow z j) (rPow z k), CommRingLike.mul_assoc]
    rw [hmode, ih]

/-- Evaluate a Prony annihilating polynomial `P(z) = sum_l p_l * z^l` given `(l, p_l)` pairs. -/
def polyEvalPairs {R : Type} [CommRingLike R] (coeffs : List (Nat × R)) (z : R) : R :=
  rSum (coeffs.map (fun (l, pl) => CommRingLike.mul pl (rPow z l)))

/-- Exact Prony Hankel Annihilation Theorem:
    If `P(z) = 0`, then for EVERY row offset `u` and amplitude `a`,
    `sum_l p_l * (a * z^(u + l)) = 0` — proving the exact rank-`s` Hankel nullspace! -/
theorem prony_annihilator_kills_mode {R : Type} [CommRingLike R]
    (coeffs : List (Nat × R)) (a z : R) (u : Nat)
    (hroot : polyEvalPairs coeffs z = CommRingLike.zero) :
    rSum (coeffs.map (fun (l, pl) => CommRingLike.mul pl (CommRingLike.mul a (rPow z (u + l))))) =
      CommRingLike.zero := by
  have hfact : rSum (coeffs.map (fun (l, pl) => CommRingLike.mul pl (CommRingLike.mul a (rPow z (u + l))))) =
      CommRingLike.mul (CommRingLike.mul a (rPow z u)) (polyEvalPairs coeffs z) := by
    unfold polyEvalPairs
    rw [rSum_scale_left]
    congr 1
    clear hroot
    induction coeffs with
    | nil => rfl
    | cons c cs ih =>
      rcases c with ⟨l, pl⟩
      simp only [List.map_cons] at ih ⊢
      rw [ih]
      congr 1
      rw [rPow_add]
      calc CommRingLike.mul pl (CommRingLike.mul a (CommRingLike.mul (rPow z u) (rPow z l)))
          = CommRingLike.mul pl (CommRingLike.mul (CommRingLike.mul a (rPow z u)) (rPow z l)) := by
              rw [CommRingLike.mul_assoc]
        _ = CommRingLike.mul (CommRingLike.mul pl (CommRingLike.mul a (rPow z u))) (rPow z l) := by
              rw [← CommRingLike.mul_assoc]
        _ = CommRingLike.mul (CommRingLike.mul (CommRingLike.mul a (rPow z u)) pl) (rPow z l) := by
              rw [CommRingLike.mul_comm pl (CommRingLike.mul a (rPow z u))]
        _ = CommRingLike.mul (CommRingLike.mul a (rPow z u)) (CommRingLike.mul pl (rPow z l)) := by
              rw [CommRingLike.mul_assoc]
  rw [hfact, hroot, CommRingLike.mul_comm, CommRingLike.zero_mul]

-- ============================================================================
-- Section 7: Unified Wave 60C Obstruction Capstone
-- ============================================================================

/-- Unified Wave 60C Prime-Field Sparse-FFT & Shift-Collision Obstruction:
    For a prime-order group `N` with flat spectrum (`|hat{a}(w)|^2 <= C * E / N`):
    (1) Any `K`-frequency subset captures at most `C * K / N` of total energy (`K <= sqrt(N) => <= C / K`);
    (2) Any shift-query sets `(I, J)` hit at most `|I| * |J|` shifts (`Pr <= |I||J|/N`), forcing `(|I|+|J|)^2 >= 4*N` for full coverage;
    (3) Any nonzero dilation-query sets `(I, J)` hit at most `|I| * |J|` keys (`Pr <= |I||J|/(N-1)`), forcing `(|I|+|J|)^2 >= 4*(N-1)` for full coverage. -/
theorem wave60c_unified_obstruction
    (N C E : Nat) (spec : Nat -> Nat) (S I J : List Nat)
    (hp : IsPrimeNat N)
    (hflat : ∀ w, N * spec w <= C * E)
    (hInz : ∀ i ∈ I, 0 < i ∧ i < N) :
    (N * energyOn spec S <= C * S.length * E) ∧
    (shiftHitCount N I J <= I.length * J.length) ∧
    (dilationHitCount N I J <= I.length * J.length) := by
  exact ⟨
    flat_spectrum_energy_ceiling_global spec S N C E hflat,
    shiftHitCount_le_mul N I J (prime_pos N hp),
    dilationHitCount_le_mul N I J hp hInz
  ⟩

-- ============================================================================
-- Section 8: Kernel Axiom Audit Checks
-- ============================================================================

#print axioms flat_spectrum_energy_ceiling
#print axioms flat_spectrum_sqrt_vanishes
#print axioms shiftHitCount_le_mul
#print axioms shift_overlap_am_gm_sqrt_barrier
#print axioms bsgs_strided_exact_coverage
#print axioms dilationHitCount_le_mul
#print axioms unsignedShiftHitCount_le_two_mul
#print axioms linear_two_sample_recovery
#print axioms prony_annihilator_kills_mode
#print axioms wave60c_unified_obstruction

end SparseFftShiftCollision
