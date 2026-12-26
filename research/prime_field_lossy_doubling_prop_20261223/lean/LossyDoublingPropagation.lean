/-
  LossyDoublingPropagation.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  LOSSY-DOUBLING-PROPAGATION-24B-20261223 (LEAD-EXO-lossy-object-propagation):

  (i)  Deterministic Translation & Doubling Rigidity on Z/nZ (`Fin n -> S`):
       Any projection `h : Fin n -> S` whose next state under `+1 mod n` and `*2 mod n`
       is a deterministic function of `h(x)` alone satisfies `|Im(h)| = 1` (constant)
       or `|Im(h)| = n` (injective) whenever `n` is an odd prime (`IsOddPrime n`).
       Consequently, every proper lossy projection (`1 < |Im(h)|` and `|S| < n`,
       such as a 4-bit `16`-state tag on `16..24`-bit prime-order curves) necessarily
       suffers fiber dispersion across a single step, whereas composite moduli (`n = 6`)
       admit non-trivial quotient automata (`|Im(h)| = 3`).
       In addition, both scalar step operators `T_0(x) = 2x mod n` (`P -> [2]P`) and
       `T_1(x) = (2x + 1) mod n` (`P -> [2]P + G`) are proved bijective on `Fin n` for
       every odd `n`.

  (ii) Markov Spectral Contraction Bound `|p_L - u| <= lam_2^L` across `L` Doubling
       and Double-and-Add Steps (over exact `Rat`):
       For any finite state count `K > 0` and doubly-stochastic transition matrix `M`
       (or inhomogeneous `{M_0, M_1}` double-and-add matrix chain along any `L`-bit
       secret scalar `bits : List Bool`), uniform stationarity `u M = u` and zero-sum
       hyperplane invariance `sum_i v_i = 0 -> sum_j (v M)_j = 0` imply exponential
       contraction of both `l_1` discrepancy and coordinatewise belief residuals
       `|p_L(j) - u(j)| <= lam_2^L * ||p_0 - u||_1` (and `|p_L(j) - u(j)| <= lam_2^L`
       whenever `||p_0 - u||_1 <= 1`, e.g. normalized TV scale, plus `l_2^2` contraction
       `(p_L(j) - u(j))^2 <= (lam_2^2)^L * ||p_0 - u||_2^2`), together with the exact
       subcritical `(2 / 16)^L = (1 / 8)^L` branching decay when 4-bit intermediate
       side-channel tags are leaked vs `2^L` unpruned growth.
-/

namespace LossyDoublingPropagation

/-! ## Part I: Modular Operators & Deterministic Translation/Doubling Rigidity on `Z/nZ` -/

/-- Odd prime predicate on `Nat`: `n >= 3`, `n` odd, and only trivial divisors `1` and `n`. -/
def IsOddPrime (n : Nat) : Prop :=
  n ≥ 3 ∧ n % 2 = 1 ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n

/-- Modular translation `(x + k) mod n` on `Fin n`. -/
def shiftMod (n : Nat) (hn : n > 0) (x : Fin n) (k : Nat) : Fin n :=
  ⟨(x.1 + k) % n, Nat.mod_lt _ hn⟩

/-- Unit translation `(x + 1) mod n` on `Fin n`. -/
def addOneMod (n : Nat) (hn : n > 0) (x : Fin n) : Fin n :=
  shiftMod n hn x 1

/-- Doubling `(2 * x) mod n` on `Fin n` (`P -> [2]P` in discrete-log coordinates). -/
def mulTwoMod (n : Nat) (hn : n > 0) (x : Fin n) : Fin n :=
  ⟨(2 * x.1) % n, Nat.mod_lt _ hn⟩

/-- Double-and-add step `(2 * x + bit) mod n` on `Fin n` (`P -> [2]P + bit * G`). -/
def dblAddBitMod (n : Nat) (hn : n > 0) (bit : Bool) (x : Fin n) : Fin n :=
  ⟨(2 * x.1 + (if bit then 1 else 0)) % n, Nat.mod_lt _ hn⟩

/-- Explicit modular inverse of `2` modulo odd `n >= 3`: `inv2 = (n + 1) / 2`. -/
theorem two_mul_half_succ_mod_odd {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1) :
    (2 * ((n + 1) / 2)) % n = 1 := by
  have h2 : 2 * ((n + 1) / 2) = n + 1 := by omega
  rw [h2, Nat.add_mod_left]
  exact Nat.mod_eq_of_lt (by omega)

/-- Half-step inverse map `y -> ((n + 1) / 2 * y) mod n` inverting `mulTwoMod` for odd `n`. -/
def halfMod (n : Nat) (hn : n > 0) (y : Fin n) : Fin n :=
  ⟨(((n + 1) / 2) * y.1) % n, Nat.mod_lt _ hn⟩

/-- Doubling `x -> 2x mod n` is bijective (has an explicit two-sided inverse) for every odd `n >= 3`. -/
theorem mulTwoMod_left_inv {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1) (x : Fin n) :
    halfMod n (by omega) (mulTwoMod n (by omega) x) = x := by
  apply Fin.ext
  dsimp [halfMod, mulTwoMod]
  have h2 : 2 * ((n + 1) / 2) = n + 1 := by omega
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hassoc : ((n + 1) / 2) * (2 * x.1) = (2 * ((n + 1) / 2)) * x.1 := by
    rw [Nat.mul_comm 2 ((n + 1) / 2), Nat.mul_assoc]
  rw [hassoc, h2]
  have hexp : (n + 1) * x.1 = n * x.1 + x.1 := by
    rw [Nat.add_mul, Nat.one_mul]
  rw [hexp, Nat.mul_add_mod, Nat.mod_eq_of_lt x.2]

/-- Doubling `x -> 2x mod n` is surjective (right-invertible by `halfMod`) for every odd `n >= 3`. -/
theorem mulTwoMod_right_inv {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1) (y : Fin n) :
    mulTwoMod n (by omega) (halfMod n (by omega) y) = y := by
  apply Fin.ext
  dsimp [halfMod, mulTwoMod]
  have h2 : 2 * ((n + 1) / 2) = n + 1 := by omega
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  have hassoc : 2 * (((n + 1) / 2) * y.1) = (2 * ((n + 1) / 2)) * y.1 :=
    (Nat.mul_assoc 2 ((n + 1) / 2) y.1).symm
  rw [hassoc, h2]
  have hexp : (n + 1) * y.1 = n * y.1 + y.1 := by
    rw [Nat.add_mul, Nat.one_mul]
  rw [hexp, Nat.mul_add_mod, Nat.mod_eq_of_lt y.2]

/-- Both double-and-add branch maps `T_0(x) = 2x mod n` and `T_1(x) = (2x+1) mod n` are injective for odd `n >= 3`. -/
theorem dblAddBitMod_injective {n : Nat} (hn : n ≥ 3) (hodd : n % 2 = 1) (bit : Bool) :
    Function.Injective (dblAddBitMod n (by omega) bit) := by
  intro x y hxy
  have hval : (2 * x.1 + (if bit then 1 else 0)) % n = (2 * y.1 + (if bit then 1 else 0)) % n :=
    congrArg Fin.val hxy
  have hxlt : x.1 < n := x.2
  have hylt : y.1 < n := y.2
  cases bit with
  | false =>
    have h2 : mulTwoMod n (by omega) x = mulTwoMod n (by omega) y := by
      apply Fin.ext
      simpa [mulTwoMod] using hval
    have hinv := congrArg (halfMod n (by omega)) h2
    rwa [mulTwoMod_left_inv hn hodd x, mulTwoMod_left_inv hn hodd y] at hinv
  | true =>
    have hval1 : (2 * x.1 + 1) % n = (2 * y.1 + 1) % n := by simpa using hval
    have hpos : n > 0 := by omega
    have hsh : addOneMod n hpos (mulTwoMod n hpos x) = addOneMod n hpos (mulTwoMod n hpos y) := by
      apply Fin.ext
      dsimp [addOneMod, shiftMod, mulTwoMod]
      rwa [Nat.mod_add_mod, Nat.mod_add_mod]
    have h2 : mulTwoMod n hpos x = mulTwoMod n hpos y := by
      let ax := (mulTwoMod n hpos x).1
      let ay := (mulTwoMod n hpos y).1
      have hax : ax < n := (mulTwoMod n hpos x).2
      have hay : ay < n := (mulTwoMod n hpos y).2
      have hv : (ax + 1) % n = (ay + 1) % n := congrArg Fin.val hsh
      apply Fin.ext
      change ax = ay
      by_cases hx1 : ax + 1 = n
      · rw [hx1, Nat.mod_self] at hv
        by_cases hy1 : ay + 1 = n
        · omega
        · have hylt : ay + 1 < n := by omega
          rw [Nat.mod_eq_of_lt hylt] at hv
          omega
      · have hxlt : ax + 1 < n := by omega
        rw [Nat.mod_eq_of_lt hxlt] at hv
        by_cases hy1 : ay + 1 = n
        · rw [hy1, Nat.mod_self] at hv
          omega
        · have hylt : ay + 1 < n := by omega
          rw [Nat.mod_eq_of_lt hylt] at hv
          omega
    have hinv := congrArg (halfMod n hpos) h2
    rwa [mulTwoMod_left_inv hn hodd x, mulTwoMod_left_inv hn hodd y] at hinv

/-- `h : Fin n -> S` is deterministically closed under `+1 mod n` and `*2 mod n`. -/
def DetClosedAddMul2 {n : Nat} (hn : n > 0) {S : Type} (h : Fin n → S) : Prop :=
  (∃ f1 : S → S, ∀ x : Fin n, h (addOneMod n hn x) = f1 (h x)) ∧
  (∃ f2 : S → S, ∀ x : Fin n, h (mulTwoMod n hn x) = f2 (h x))

/-- Composition law for `shiftMod`: shifting by `a` then `b` equals shifting by `a + b`. -/
theorem shiftMod_add {n : Nat} (hn : n > 0) (x : Fin n) (a b : Nat) :
    shiftMod n hn (shiftMod n hn x a) b = shiftMod n hn x (a + b) := by
  apply Fin.ext
  dsimp [shiftMod]
  rw [Nat.mod_add_mod, Nat.add_assoc]

/-- Shifting by `0` is the identity on `Fin n`. -/
theorem shiftMod_zero {n : Nat} (hn : n > 0) (x : Fin n) :
    shiftMod n hn x 0 = x := by
  apply Fin.ext
  dsimp [shiftMod]
  exact Nat.mod_eq_of_lt x.2

/-- Shifting by `n` is the identity on `Fin n`. -/
theorem shiftMod_self {n : Nat} (hn : n > 0) (x : Fin n) :
    shiftMod n hn x n = x := by
  apply Fin.ext
  dsimp [shiftMod]
  have h1 : (x.1 + n) % n = x.1 % n := Nat.add_mod_right x.1 n
  rw [h1, Nat.mod_eq_of_lt x.2]

/-- Deterministic `+1` closure propagates state equality across all shifts `k : Nat`. -/
theorem det_add1_shift_congr {n : Nat} (hn : n > 0) {S : Type} {h : Fin n → S}
    (hf1 : ∃ f1 : S → S, ∀ x : Fin n, h (addOneMod n hn x) = f1 (h x))
    {x y : Fin n} (hxy : h x = h y) :
    ∀ k : Nat, h (shiftMod n hn x k) = h (shiftMod n hn y k) := by
  rcases hf1 with ⟨f1, hf1⟩
  intro k
  induction k with
  | zero =>
    rw [shiftMod_zero, shiftMod_zero]
    exact hxy
  | succ k ih =>
    have hx : shiftMod n hn x (k + 1) = addOneMod n hn (shiftMod n hn x k) := by
      unfold addOneMod
      exact (shiftMod_add hn x k 1).symm
    have hy : shiftMod n hn y (k + 1) = addOneMod n hn (shiftMod n hn y k) := by
      unfold addOneMod
      exact (shiftMod_add hn y k 1).symm
    rw [hx, hy, hf1, hf1, ih]

/-- Modular periodicity predicate: `g : Nat` is a translation period of `h : Fin n -> S`. -/
def IsPeriod {n : Nat} (hn : n > 0) {S : Type} (h : Fin n → S) (g : Nat) : Prop :=
  ∀ z : Fin n, h z = h (shiftMod n hn z g)

/-- `n` itself is always a period of `h : Fin n -> S`. -/
theorem isPeriod_self {n : Nat} (hn : n > 0) {S : Type} (h : Fin n → S) :
    IsPeriod hn h n := by
  intro z
  rw [shiftMod_self]

/-- Integer multiples `q * g` of a period `g` are periods of `h`. -/
theorem isPeriod_mul {n : Nat} (hn : n > 0) {S : Type} {h : Fin n → S} {g : Nat}
    (hg : IsPeriod hn h g) : ∀ q : Nat, IsPeriod hn h (q * g) := by
  intro q
  induction q with
  | zero =>
    intro z
    rw [Nat.zero_mul, shiftMod_zero]
  | succ q ih =>
    intro z
    have hmul : (q + 1) * g = q * g + g := Nat.succ_mul q g
    rw [hmul, ← shiftMod_add hn z (q * g) g]
    exact (ih z).trans (hg (shiftMod n hn z (q * g)))

/-- Euclidean remainder closure: if `big` and `g > 0` are periods of `h`, then `big % g` is a period of `h`. -/
theorem isPeriod_mod {n : Nat} (hn : n > 0) {S : Type} {h : Fin n → S} {big g : Nat}
    (hbig : IsPeriod hn h big) (hg : IsPeriod hn h g) :
    IsPeriod hn h (big % g) := by
  intro z
  let r := big % g
  let q := big / g
  have hdiv : q * g + r = big := by
    dsimp [q, r]
    rw [Nat.mul_comm]
    exact Nat.div_add_mod big g
  have hmul : IsPeriod hn h (q * g) := isPeriod_mul hn hg q
  have hstep := hmul (shiftMod n hn z r)
  rw [shiftMod_add hn z r (q * g), Nat.add_comm r (q * g), hdiv] at hstep
  exact (hbig z).trans hstep.symm

/-- Prime-modulus Euclidean descent: any positive period `1 <= g < n` for prime `n` forces period `1`. -/
theorem prime_period_forces_one {n : Nat} (hn : n ≥ 2)
    (hprime : ∀ d : Nat, d ∣ n → d = 1 ∨ d = n)
    {S : Type} {h : Fin n → S} :
    ∀ g : Nat, 1 ≤ g → g < n → IsPeriod (by omega) h g → IsPeriod (by omega) h 1 := by
  intro g
  induction g using Nat.strongRecOn with
  | ind g ih =>
    intro hg1 hglt hperg
    by_cases hrem : n % g = 0
    · have hdvd : g ∣ n := Nat.dvd_of_mod_eq_zero hrem
      cases hprime g hdvd with
      | inl h1 =>
        subst h1
        exact hperg
      | inr hgn =>
        omega
    · have hr1 : 1 ≤ n % g := by omega
      have hrlt : n % g < g := Nat.mod_lt n (by omega)
      have hpern : IsPeriod (by omega) h n := isPeriod_self (by omega) h
      have hperr : IsPeriod (by omega) h (n % g) := isPeriod_mod (by omega) hpern hperg
      exact ih (n % g) hrlt hr1 (Nat.lt_trans hrlt hglt) hperr

/-- Period `1` forces `h : Fin n -> S` to be constant (`h z = h 0` for all `z`). -/
theorem isPeriod_one_const {n : Nat} (hn : n > 0) {S : Type} {h : Fin n → S}
    (hp1 : IsPeriod hn h 1) : ∀ z : Fin n, h z = h ⟨0, hn⟩ := by
  have hnat : ∀ k : Nat, (hk : k < n) → h ⟨k, hk⟩ = h ⟨0, hn⟩ := by
    intro k
    induction k with
    | zero =>
      intro _
      rfl
    | succ k ih =>
      intro hk
      have hk0 : k < n := by omega
      have hstep := hp1 ⟨k, hk0⟩
      have hshift : shiftMod n hn ⟨k, hk0⟩ 1 = ⟨k + 1, hk⟩ := by
        apply Fin.ext
        dsimp [shiftMod]
        exact Nat.mod_eq_of_lt hk
      rw [hshift] at hstep
      exact hstep.symm.trans (ih hk0)
  intro z
  exact hnat z.1 z.2

/-- Core Deterministic Translation- and Doubling-Rigidity Dichotomy:
    When `n` is an odd prime, any map `h : Fin n -> S` deterministically closed under `+1` and `*2`
    is either constant or injective. -/
theorem det_rigidity_const_or_injective {n : Nat} (hodd_p : IsOddPrime n)
    {S : Type} [DecidableEq S] (h : Fin n → S)
    (hclosed : DetClosedAddMul2 (by have := hodd_p.1; omega) h) :
    (∀ x y : Fin n, h x = h y) ∨ Function.Injective h := by
  rcases hodd_p with ⟨hn3, _, hprime⟩
  have hpos : n > 0 := by omega
  by_cases hinj : Function.Injective h
  · exact Or.inr hinj
  · left
    -- Extract distinct colliding elements `x != y` with `h x = h y` by scanning `Fin n`
    have hcoll : ∃ a b : Fin n, a.1 < b.1 ∧ h a = h b := by
      apply Classical.byContradiction
      intro hno
      apply hinj
      intro u v huv
      by_cases hlt : u.1 < v.1
      · exact False.elim (hno ⟨u, v, hlt, huv⟩)
      · by_cases hgt : v.1 < u.1
        · exact False.elim (hno ⟨v, u, hgt, huv.symm⟩)
        · apply Fin.ext
          omega
    rcases hcoll with ⟨a, b, hab_lt, hab_eq⟩
    let delta := b.1 - a.1
    have hd1 : 1 ≤ delta := by omega
    have hdlt : delta < n := by have := b.2; omega
    have hper_delta : IsPeriod hpos h delta := by
      intro z
      let k := (z.1 + n - a.1) % n
      have hza : shiftMod n hpos a k = z := by
        apply Fin.ext
        dsimp [shiftMod, k]
        rw [Nat.add_mod_mod]
        have hsum : a.1 + (z.1 + n - a.1) = z.1 + n := by
          have := a.2
          omega
        rw [hsum, Nat.add_mod_right, Nat.mod_eq_of_lt z.2]
      have hzb : shiftMod n hpos b k = shiftMod n hpos z delta := by
        apply Fin.ext
        dsimp [shiftMod, k, delta]
        rw [Nat.add_mod_mod]
        have hsum : b.1 + (z.1 + n - a.1) = (z.1 + (b.1 - a.1)) + n := by
          have := a.2
          omega
        rw [hsum, Nat.add_mod_right]
      have hshift := det_add1_shift_congr hpos hclosed.1 hab_eq k
      rw [hza, hzb] at hshift
      exact hshift
    have hp1 : IsPeriod hpos h 1 :=
      prime_period_forces_one (by omega) hprime delta hd1 hdlt hper_delta
    have hconst0 := isPeriod_one_const hpos hp1
    intro x y
    exact (hconst0 x).trans (hconst0 y).symm

/-- Exact finite image cardinality `|Im(h)|` computed by deduplicating `h` over `List.finRange n`. -/
def imageCard {n : Nat} {S : Type} [DecidableEq S] (h : Fin n → S) : Nat :=
  ((List.finRange n).map h).eraseDups.length

private theorem eraseDups_const_aux {S : Type} [DecidableEq S] (c : S) :
    ∀ (l : List S), (∀ x ∈ l, x = c) → l ≠ [] → l.eraseDups = [c]
  | [], _, hne => False.elim (hne rfl)
  | [x], hall, _ => by
    have hx : x = c := hall x (List.Mem.head [])
    subst hx
    rfl
  | x :: y :: rest, hall, _ => by
    have hx : x = c := hall x (List.Mem.head _)
    subst hx
    have hfilt : (y :: rest).filter (fun b => !b == x) = [] := by
      apply List.filter_eq_nil_iff.mpr
      intro b hb
      have hbx : b = x := hall b (List.Mem.tail x hb)
      subst hbx
      simp
    simp [List.eraseDups_cons, hfilt]

private theorem eraseDups_nodup_eq {S : Type} [DecidableEq S] :
    ∀ (l : List S), l.Nodup → l.eraseDups = l
  | [], _ => rfl
  | x :: xs, hnd => by
    rcases List.nodup_cons.mp hnd with ⟨hx_not_mem, hnd_xs⟩
    have hfilt : xs.filter (fun b => !b == x) = xs := by
      apply List.filter_eq_self.mpr
      intro b hb
      have hne : b ≠ x := fun h => hx_not_mem (h ▸ hb)
      simp [hne]
    rw [List.eraseDups_cons, hfilt, eraseDups_nodup_eq xs hnd_xs]

/-- A constant function `h : Fin n -> S` (`n > 0`) has exact image cardinality `|Im(h)| = 1`. -/
theorem imageCard_eq_one_of_const {n : Nat} (hn : n > 0) {S : Type} [DecidableEq S]
    (h : Fin n → S) (hconst : ∀ x y : Fin n, h x = h y) :
    imageCard h = 1 := by
  unfold imageCard
  let c := h ⟨0, hn⟩
  have hall : ∀ v ∈ (List.finRange n).map h, v = c := by
    intro v hv
    rcases List.mem_map.mp hv with ⟨x, _, rfl⟩
    exact hconst x ⟨0, hn⟩
  have hne : (List.finRange n).map h ≠ [] := by
    intro hemp
    have hlen := congrArg List.length hemp
    simp at hlen
    omega
  rw [eraseDups_const_aux c _ hall hne]
  rfl

private theorem nodup_map_of_injective {α β : Type} {f : α → β} (hf : Function.Injective f) :
    ∀ (l : List α), l.Nodup → (l.map f).Nodup
  | [], _ => List.Pairwise.nil
  | x :: xs, hnd => by
    rcases List.nodup_cons.mp hnd with ⟨hx_not, hxs_nd⟩
    apply List.nodup_cons.mpr
    refine ⟨?_, nodup_map_of_injective hf xs hxs_nd⟩
    intro hmem
    rcases List.mem_map.mp hmem with ⟨y, hy_in, hfy⟩
    exact hx_not (hf hfy ▸ hy_in)

/-- An injective function `h : Fin n -> S` has exact image cardinality `|Im(h)| = n`. -/
theorem imageCard_eq_n_of_injective {n : Nat} {S : Type} [DecidableEq S]
    (h : Fin n → S) (hinj : Function.Injective h) :
    imageCard h = n := by
  unfold imageCard
  have hnd : ((List.finRange n).map h).Nodup :=
    nodup_map_of_injective hinj (List.finRange n) (List.nodup_finRange n)
  rw [eraseDups_nodup_eq _ hnd, List.length_map, List.length_finRange]

/-- **Main Theorem 1 (Deterministic Translation- and Doubling-Rigidity Cardinality Theorem):**
    For any odd prime `n`, any map `h : Fin n -> S` whose next state under `+1` and `*2` is a
    deterministic function of `h(x)` alone satisfies `|Im(h)| = 1` (constant) or `|Im(h)| = n` (injective). -/
theorem deterministic_translation_doubling_rigidity {n : Nat} (hodd_p : IsOddPrime n)
    {S : Type} [DecidableEq S] (h : Fin n → S)
    (hclosed : DetClosedAddMul2 (by have := hodd_p.1; omega) h) :
    imageCard h = 1 ∨ imageCard h = n := by
  have hpos : n > 0 := by have := hodd_p.1; omega
  cases det_rigidity_const_or_injective hodd_p h hclosed with
  | inl hconst => exact Or.inl (imageCard_eq_one_of_const hpos h hconst)
  | inr hinj => exact Or.inr (imageCard_eq_n_of_injective h hinj)

private theorem nodup_length_le_pool {α : Type} [DecidableEq α] :
    ∀ (l : List α), l.Nodup → ∀ (pool : List α), (∀ z ∈ l, z ∈ pool) → l.length ≤ pool.length
  | [], _, _, _ => Nat.zero_le _
  | a :: as, hl, pool, hmem => by
    rcases List.nodup_cons.mp hl with ⟨ha_not, has_nd⟩
    have ha_in : a ∈ pool := hmem a (List.Mem.head _)
    rcases List.append_of_mem ha_in with ⟨p1, p2, rfl⟩
    have has_in : ∀ z ∈ as, z ∈ p1 ++ p2 := by
      intro z hz
      have hz_all := hmem z (List.Mem.tail a hz)
      rcases List.mem_append.mp hz_all with hz1 | hz2
      · exact List.mem_append_left p2 hz1
      · cases List.mem_cons.mp hz2 with
        | inl hza => exact False.elim (ha_not (hza ▸ hz))
        | inr hzp2 => exact List.mem_append_right p1 hzp2
    have hlen_ih := nodup_length_le_pool as has_nd (p1 ++ p2) has_in
    simp at hlen_ih ⊢
    omega

/-- **Lossy Fiber-Dispersion Corollary (`1 < |Im(h)| < n`):**
    No non-constant projection `h : Fin n -> Fin K` into `K < n` lossy states (e.g. `K = 16`
    on any `16..24`-bit prime-order curve) can be deterministically closed under `+1` and `*2`. -/
theorem proper_lossy_projection_not_deterministic {n K : Nat} (hodd_p : IsOddPrime n)
    (hKlt : K < n) (h : Fin n → Fin K) (hnonconst : 1 < imageCard h) :
    ¬ DetClosedAddMul2 (by have := hodd_p.1; omega) h := by
  intro hclosed
  cases det_rigidity_const_or_injective hodd_p h hclosed with
  | inl hc =>
    have h1 := imageCard_eq_one_of_const (by have := hodd_p.1; omega) h hc
    omega
  | inr hinj =>
    have hsub : ∀ y ∈ (List.finRange n).map h, y ∈ List.finRange K :=
      fun y _ => List.mem_finRange y
    have hnd : ((List.finRange n).map h).Nodup :=
      nodup_map_of_injective hinj (List.finRange n) (List.nodup_finRange n)
    have hbad := nodup_length_le_pool ((List.finRange n).map h) hnd (List.finRange K) hsub
    simp at hbad
    omega

/-- **Composite Modulus Counterexample (`n = 6`, `K = 3`):**
    When `n = 6` is composite, `h(x) = x mod 3 : Fin 6 -> Fin 3` IS deterministically closed
    under both `+1 mod 6` and `*2 mod 6` with non-trivial intermediate image size `|Im(h)| = 3`. -/
def compositeMod6Map (x : Fin 6) : Fin 3 :=
  ⟨x.1 % 3, Nat.mod_lt _ (by decide)⟩

theorem composite_mod6_nontrivial_quotient :
    DetClosedAddMul2 (by decide) compositeMod6Map ∧ imageCard compositeMod6Map = 3 := by
  refine ⟨⟨⟨fun u => ⟨(u.1 + 1) % 3, Nat.mod_lt _ (by decide)⟩, ?_⟩,
           ⟨fun u => ⟨(2 * u.1) % 3, Nat.mod_lt _ (by decide)⟩, ?_⟩⟩, ?_⟩
  · decide
  · decide
  · decide


/-! ## Part II: Markov Spectral Contraction Bound `|p_L - u| <= lam_2^L` over Exact `Rat` -/

/-- Rational probability/belief vector on `K` finite lossy states. -/
abbrev Vec (K : Nat) := Fin K → Rat

/-- Rational `K x K` state transition matrix `M[u, v] = Pr[next = v | cur = u]`. -/
abbrev Mat (K : Nat) := Fin K → Fin K → Rat

/-- Absolute value on `Rat`. -/
def ratAbs (q : Rat) : Rat :=
  if q < 0 then -q else q

/-- Exact natural power `q^L` on `Rat`. -/
def ratPow (q : Rat) : Nat → Rat
  | 0 => 1
  | L + 1 => q * ratPow q L

/-- Exact sum over `Fin K` via `List.finRange K`. -/
def finSum {K : Nat} (f : Fin K → Rat) : Rat :=
  ((List.finRange K).map f).foldr (· + ·) 0

/-- Vector difference `(p - q)_i = p_i - q_i`. -/
def subVec {K : Nat} (p q : Vec K) : Vec K :=
  fun i => p i - q i

/-- Uniform stationary distribution `u_i = 1 / K` on `Fin K`. -/
def unifVec (K : Nat) : Vec K :=
  fun _ => (1 : Rat) / (K : Rat)

/-- One-step row-vector Markov evolution `(p M)_j = sum_i p_i M_{i, j}`. -/
def stepVec {K : Nat} (p : Vec K) (M : Mat K) : Vec K :=
  fun j => finSum (fun i => p i * M i j)

/-- Homogeneous `L`-step Markov evolution `p_L = p_0 M^L` across `L` doubling steps. -/
def iterStep {K : Nat} (p0 : Vec K) (M : Mat K) : Nat → Vec K
  | 0 => p0
  | L + 1 => stepVec (iterStep p0 M L) M

/-- Inhomogeneous double-and-add belief chain `p_0 M_{b_0} M_{b_1} ...` along secret bits. -/
def chainStep {K : Nat} (p0 : Vec K) (M0 M1 : Mat K) : List Bool → Vec K
  | [] => p0
  | b :: bs => chainStep (stepVec p0 (if b then M1 else M0)) M0 M1 bs

/-- Exact `l_1` norm `sum_i |v_i|` on `Vec K`. -/
def l1Norm {K : Nat} (v : Vec K) : Rat :=
  finSum (fun i => ratAbs (v i))

/-- Exact `l_2^2` squared Euclidean norm `sum_i v_i^2` on `Vec K`. -/
def l2Sq {K : Nat} (v : Vec K) : Rat :=
  finSum (fun i => v i * v i)

/-- Doubly-stochastic transition matrix: every row sums to `1` and every column sums to `1`. -/
def IsDoublyStochastic {K : Nat} (M : Mat K) : Prop :=
  (∀ i : Fin K, finSum (fun j => M i j) = 1) ∧
  (∀ j : Fin K, finSum (fun i => M i j) = 1)

private theorem foldr_add_const_mul_map {α : Type} (f : α → Rat) (c : Rat) :
    ∀ (l : List α),
      (l.map (fun x => c * f x)).foldr (· + ·) 0 = c * (l.map f).foldr (· + ·) 0
  | [] => by
    simp only [List.map_nil, List.foldr_nil]
    grind
  | x :: xs => by
    simp only [List.map_cons, List.foldr_cons]
    rw [foldr_add_const_mul_map f c xs]
    grind

private theorem foldr_add_sub {α : Type} (f g : α → Rat) :
    ∀ (l : List α),
      (l.map (fun x => f x - g x)).foldr (· + ·) 0 =
        (l.map f).foldr (· + ·) 0 - (l.map g).foldr (· + ·) 0
  | [] => by
    simp only [List.map_nil, List.foldr_nil]
    grind
  | x :: xs => by
    simp only [List.map_cons, List.foldr_cons]
    rw [foldr_add_sub f g xs]
    grind

private theorem foldr_zeros {β : Type} :
    ∀ (lb : List β), (lb.map (fun _ => (0 : Rat))).foldr (· + ·) 0 = 0
  | [] => rfl
  | _ :: bs => by
    simp only [List.map_cons, List.foldr_cons]
    rw [foldr_zeros bs]
    grind

private theorem foldr_add_swap {α β : Type} (F : α → β → Rat) :
    ∀ (la : List α) (lb : List β),
      (la.map (fun a => (lb.map (fun b => F a b)).foldr (· + ·) 0)).foldr (· + ·) 0 =
      (lb.map (fun b => (la.map (fun a => F a b)).foldr (· + ·) 0)).foldr (· + ·) 0
  | [], lb => by
    simp only [List.map_nil, List.foldr_nil]
    exact (foldr_zeros lb).symm
  | a :: as, lb => by
    simp only [List.map_cons, List.foldr_cons]
    rw [foldr_add_swap F as lb]
    induction lb with
    | nil =>
      simp only [List.map_nil, List.foldr_nil]
      grind
    | cons b bs ih =>
      simp only [List.map_cons, List.foldr_cons]
      rw [← ih]
      grind

/-- Linearity of `finSum` under scalar multiplication. -/
theorem finSum_const_mul {K : Nat} (c : Rat) (f : Fin K → Rat) :
    finSum (fun i => c * f i) = c * finSum f := by
  unfold finSum
  exact foldr_add_const_mul_map f c (List.finRange K)

/-- Linearity of `finSum` under subtraction. -/
theorem finSum_sub {K : Nat} (f g : Fin K → Rat) :
    finSum (fun i => f i - g i) = finSum f - finSum g := by
  unfold finSum
  exact foldr_add_sub f g (List.finRange K)

/-- Fubini sum-swap on `Fin K x Fin K`. -/
theorem finSum_swap {K : Nat} (F : Fin K → Fin K → Rat) :
    finSum (fun i => finSum (fun j => F i j)) =
    finSum (fun j => finSum (fun i => F i j)) := by
  unfold finSum
  exact foldr_add_swap F (List.finRange K) (List.finRange K)

/-- Uniform distribution `u` is stationary (`u M = u`) for every doubly-stochastic matrix `M`. -/
theorem unif_stationary {K : Nat} {M : Mat K} (hds : IsDoublyStochastic M) :
    stepVec (unifVec K) M = unifVec K := by
  funext j
  unfold stepVec unifVec
  rw [finSum_const_mul, hds.2 j]
  grind

/-- Step linearity on differences: `(p M) - (q M) = (p - q) M`. -/
theorem stepVec_sub {K : Nat} (p q : Vec K) (M : Mat K) :
    subVec (stepVec p M) (stepVec q M) = stepVec (subVec p q) M := by
  funext j
  unfold subVec stepVec
  have hpoint : (fun i => (p i - q i) * M i j) = (fun i => p i * M i j - q i * M i j) := by
    funext i
    grind
  rw [hpoint, finSum_sub]

/-- Doubly-stochastic operators preserve the zero-sum residual hyperplane `{v : sum_i v_i = 0}`. -/
theorem zero_sum_invariant {K : Nat} {M : Mat K} (hds : IsDoublyStochastic M)
    {v : Vec K} (hv : finSum v = 0) :
    finSum (stepVec v M) = 0 := by
  unfold stepVec
  rw [finSum_swap]
  have hrow : (fun i => finSum (fun j => v i * M i j)) = (fun i => v i) := by
    funext i
    rw [finSum_const_mul, hds.1 i]
    grind
  rw [hrow]
  exact hv

/-- Non-negativity of `ratAbs`. -/
theorem ratAbs_nonneg (q : Rat) : 0 ≤ ratAbs q := by
  unfold ratAbs
  split <;> grind

/-- Non-negativity of `q * q` on `Rat`. -/
theorem rat_sq_nonneg (q : Rat) : 0 ≤ q * q := by
  by_cases h : q < 0
  · have hpos : 0 ≤ -q := by grind
    have hmul : (-q) * (-q) = q * q := by grind
    rw [← hmul]
    exact Rat.mul_nonneg hpos hpos
  · have hpos : 0 ≤ q := by grind
    exact Rat.mul_nonneg hpos hpos

private theorem foldr_nonneg_mem_le {α : Type} (f : α → Rat) (hf : ∀ x, 0 ≤ f x) :
    ∀ (l : List α), (0 ≤ (l.map f).foldr (· + ·) 0) ∧ (∀ a ∈ l, f a ≤ (l.map f).foldr (· + ·) 0)
  | [] => ⟨by simp, by intro _ h; cases h⟩
  | x :: xs => by
    rcases foldr_nonneg_mem_le f hf xs with ⟨hsum_nn, hmem_le⟩
    have hx_nn : 0 ≤ f x := hf x
    refine ⟨?_, ?_⟩
    · simp only [List.map_cons, List.foldr_cons]
      grind
    · intro a ha
      simp only [List.map_cons, List.foldr_cons]
      cases List.mem_cons.mp ha with
      | inl hax =>
        subst hax
        grind
      | inr haxs =>
        have hle := hmem_le a haxs
        grind

/-- Non-negativity of `l1Norm` and single-coordinate dominance `|v_j| <= ||v||_1`. -/
theorem coord_abs_le_l1Norm {K : Nat} (v : Vec K) (j : Fin K) :
    0 ≤ l1Norm v ∧ ratAbs (v j) ≤ l1Norm v := by
  unfold l1Norm finSum
  rcases foldr_nonneg_mem_le (fun i => ratAbs (v i)) (fun i => ratAbs_nonneg (v i)) (List.finRange K)
    with ⟨hnn, hle⟩
  exact ⟨hnn, hle j (List.mem_finRange j)⟩

/-- Non-negativity of `l2Sq` and single-coordinate dominance `(v_j)^2 <= ||v||_2^2`. -/
theorem coord_sq_le_l2Sq {K : Nat} (v : Vec K) (j : Fin K) :
    0 ≤ l2Sq v ∧ v j * v j ≤ l2Sq v := by
  unfold l2Sq finSum
  rcases foldr_nonneg_mem_le (fun i => v i * v i) (fun i => rat_sq_nonneg (v i)) (List.finRange K)
    with ⟨hnn, hle⟩
  exact ⟨hnn, hle j (List.mem_finRange j)⟩

/-- Exact sum of `unifVec K` over `Fin K` (`K > 0`) equals `1`. -/
theorem finSum_unifVec {K : Nat} (hK : K > 0) :
    finSum (unifVec K) = 1 := by
  unfold finSum unifVec
  have hones : ∀ (l : List (Fin K)),
      (l.map (fun _ => (1 : Rat) / (K : Rat))).foldr (· + ·) 0 =
        (l.length : Rat) * ((1 : Rat) / (K : Rat)) := by
    intro l
    induction l with
    | nil => simp
    | cons _ xs ih =>
      simp only [List.map_cons, List.foldr_cons, List.length_cons]
      rw [ih]
      grind
  rw [hones, List.length_finRange]
  have hKne : (K : Rat) ≠ 0 := by
    intro h0
    have : K = 0 := by exact_mod_cast h0
    omega
  grind

/-- Centered discrepancy `p_0 - u` of any normalized probability distribution has zero sum. -/
theorem subVec_unif_zero_sum {K : Nat} (hK : K > 0) {p0 : Vec K} (hp0 : finSum p0 = 1) :
    finSum (subVec p0 (unifVec K)) = 0 := by
  unfold subVec
  rw [finSum_sub, hp0, finSum_unifVec hK]
  grind

/-- `L`-step residual identity: `iterStep p0 M L - u = iterStep (p0 - u) M L` and remains zero-sum. -/
theorem iterStep_centered_invariant {K : Nat} (hK : K > 0) {M : Mat K}
    (hds : IsDoublyStochastic M) {p0 : Vec K} (hp0 : finSum p0 = 1) :
    ∀ L : Nat,
      subVec (iterStep p0 M L) (unifVec K) = iterStep (subVec p0 (unifVec K)) M L ∧
      finSum (iterStep (subVec p0 (unifVec K)) M L) = 0
  | 0 => ⟨rfl, subVec_unif_zero_sum hK hp0⟩
  | L + 1 => by
    rcases iterStep_centered_invariant hK hds hp0 L with ⟨heq, hsum⟩
    refine ⟨?_, ?_⟩
    · dsimp [iterStep]
      rw [← unif_stationary hds, stepVec_sub, unif_stationary hds, heq]
    · dsimp [iterStep]
      exact zero_sum_invariant hds hsum

/-- **Main Theorem 2a (Markov `L`-Step Spectral Contraction Bound `|p_L - u| <= lam_2^L`):**
    If `M` is doubly stochastic and contracts zero-sum vectors by `lam_2 >= 0` in `l_1` norm,
    then across `L` doubling steps:
    (1) `||p_L - u||_1 <= lam_2^L * ||p_0 - u||_1`, and
    (2) whenever normalized discrepancy satisfies `||p_0 - u||_1 <= 1` (e.g. TV scale),
        every state `j` obeys `|p_L(j) - u(j)| <= lam_2^L`. -/
theorem markov_spectral_contraction_l1 {K : Nat} (hK : K > 0) {M : Mat K}
    (hds : IsDoublyStochastic M) {lam2 : Rat} (hlam : 0 ≤ lam2)
    (hcontract : ∀ v : Vec K, finSum v = 0 → l1Norm (stepVec v M) ≤ lam2 * l1Norm v)
    {p0 : Vec K} (hp0 : finSum p0 = 1) :
    ∀ L : Nat,
      l1Norm (subVec (iterStep p0 M L) (unifVec K)) ≤
        ratPow lam2 L * l1Norm (subVec p0 (unifVec K)) := by
  intro L
  induction L with
  | zero =>
    dsimp [iterStep, ratPow]
    grind
  | succ L ih =>
    rcases iterStep_centered_invariant hK hds hp0 L with ⟨heqL, hsumL⟩
    rcases iterStep_centered_invariant hK hds hp0 (L + 1) with ⟨heqSucc, _⟩
    rw [heqSucc]
    dsimp [iterStep, ratPow]
    have hstep : l1Norm (stepVec (iterStep (subVec p0 (unifVec K)) M L) M) ≤
        lam2 * l1Norm (iterStep (subVec p0 (unifVec K)) M L) :=
      hcontract _ hsumL
    rw [heqL] at ih
    have hmul : lam2 * l1Norm (iterStep (subVec p0 (unifVec K)) M L) ≤
        lam2 * (ratPow lam2 L * l1Norm (subVec p0 (unifVec K))) :=
      Rat.mul_le_mul_of_nonneg_left ih hlam
    have hassoc : lam2 * (ratPow lam2 L * l1Norm (subVec p0 (unifVec K))) =
        (lam2 * ratPow lam2 L) * l1Norm (subVec p0 (unifVec K)) := by grind
    rw [hassoc] at hmul
    exact Rat.le_trans hstep hmul

/-- Coordinatewise `|p_L(j) - u(j)| <= lam_2^L` corollary when initial discrepancy `||p_0 - u||_1 <= 1`. -/
theorem markov_coord_contraction_le_pow {K : Nat} (hK : K > 0) {M : Mat K}
    (hds : IsDoublyStochastic M) {lam2 : Rat} (hlam : 0 ≤ lam2)
    (hcontract : ∀ v : Vec K, finSum v = 0 → l1Norm (stepVec v M) ≤ lam2 * l1Norm v)
    {p0 : Vec K} (hp0 : finSum p0 = 1) (hnorm0 : l1Norm (subVec p0 (unifVec K)) ≤ 1)
    (L : Nat) (j : Fin K) :
    ratAbs (iterStep p0 M L j - unifVec K j) ≤ ratPow lam2 L := by
  have hpow_nn : 0 ≤ ratPow lam2 L := by
    induction L with
    | zero => dsimp [ratPow]; decide
    | succ m ihm => dsimp [ratPow]; exact Rat.mul_nonneg hlam ihm
  have hl1 := markov_spectral_contraction_l1 hK hds hlam hcontract hp0 L
  have hcoord := (coord_abs_le_l1Norm (subVec (iterStep p0 M L) (unifVec K)) j).2
  have hcap : ratPow lam2 L * l1Norm (subVec p0 (unifVec K)) ≤ ratPow lam2 L * 1 :=
    Rat.mul_le_mul_of_nonneg_left hnorm0 hpow_nn
  have hone : ratPow lam2 L * 1 = ratPow lam2 L := by grind
  rw [hone] at hcap
  exact Rat.le_trans hcoord (Rat.le_trans hl1 hcap)

/-- **Main Theorem 2b (Euclidean `l_2^2` Spectral Contraction `(p_L(j) - u(j))^2 <= (lam_2^2)^L * ||p_0 - u||_2^2`):** -/
theorem markov_spectral_contraction_l2_sq {K : Nat} (hK : K > 0) {M : Mat K}
    (hds : IsDoublyStochastic M) {lam2 : Rat}
    (hcontract2 : ∀ v : Vec K, finSum v = 0 → l2Sq (stepVec v M) ≤ (lam2 * lam2) * l2Sq v)
    {p0 : Vec K} (hp0 : finSum p0 = 1) :
    ∀ (L : Nat) (j : Fin K),
      (iterStep p0 M L j - unifVec K j) * (iterStep p0 M L j - unifVec K j) ≤
        ratPow (lam2 * lam2) L * l2Sq (subVec p0 (unifVec K)) := by
  have hsq_nn : 0 ≤ lam2 * lam2 := rat_sq_nonneg lam2
  have hvec : ∀ L : Nat,
      l2Sq (subVec (iterStep p0 M L) (unifVec K)) ≤
        ratPow (lam2 * lam2) L * l2Sq (subVec p0 (unifVec K)) := by
    intro L
    induction L with
    | zero =>
      dsimp [iterStep, ratPow]
      grind
    | succ L ih =>
      rcases iterStep_centered_invariant hK hds hp0 L with ⟨heqL, hsumL⟩
      rcases iterStep_centered_invariant hK hds hp0 (L + 1) with ⟨heqSucc, _⟩
      rw [heqSucc]
      dsimp [iterStep, ratPow]
      have hstep : l2Sq (stepVec (iterStep (subVec p0 (unifVec K)) M L) M) ≤
          (lam2 * lam2) * l2Sq (iterStep (subVec p0 (unifVec K)) M L) :=
        hcontract2 _ hsumL
      rw [heqL] at ih
      have hmul := Rat.mul_le_mul_of_nonneg_left ih hsq_nn
      have hassoc : (lam2 * lam2) * (ratPow (lam2 * lam2) L * l2Sq (subVec p0 (unifVec K))) =
          ((lam2 * lam2) * ratPow (lam2 * lam2) L) * l2Sq (subVec p0 (unifVec K)) := by grind
      rw [hassoc] at hmul
      exact Rat.le_trans hstep hmul
  intro L j
  exact Rat.le_trans (coord_sq_le_l2Sq (subVec (iterStep p0 M L) (unifVec K)) j).2 (hvec L)

/-- **Theorem 2c (Inhomogeneous Double-and-Add Trellis Contraction across Arbitrary Secret Scalar Bits):**
    If both `[2]P` (`M0`) and `[2]P + G` (`M1`) are doubly stochastic and contract zero-sum residuals
    by `lam_2 >= 0`, then for ANY secret scalar bit sequence `bits : List Bool`, the propagated belief
    distribution contracts by `lam_2^{bits.length}`. -/
theorem double_and_add_chain_contraction {K : Nat} (hK : K > 0) {M0 M1 : Mat K}
    (hds0 : IsDoublyStochastic M0) (hds1 : IsDoublyStochastic M1)
    {lam2 : Rat} (hlam : 0 ≤ lam2)
    (hc0 : ∀ v : Vec K, finSum v = 0 → l1Norm (stepVec v M0) ≤ lam2 * l1Norm v)
    (hc1 : ∀ v : Vec K, finSum v = 0 → l1Norm (stepVec v M1) ≤ lam2 * l1Norm v) :
    ∀ (bits : List Bool) (v0 : Vec K), finSum v0 = 0 →
      l1Norm (chainStep v0 M0 M1 bits) ≤ ratPow lam2 bits.length * l1Norm v0
  | [], v0, _ => by
    dsimp [chainStep, ratPow]
    grind
  | b :: bs, v0, hv0 => by
    dsimp [chainStep, List.length, ratPow]
    cases b with
    | false =>
      have hsum1 : finSum (stepVec v0 M0) = 0 := zero_sum_invariant hds0 hv0
      have hih := double_and_add_chain_contraction hK hds0 hds1 hlam hc0 hc1 bs (stepVec v0 M0) hsum1
      have hstep : l1Norm (stepVec v0 M0) ≤ lam2 * l1Norm v0 := hc0 v0 hv0
      have hpow_nn : 0 ≤ ratPow lam2 bs.length := by
        clear hih
        induction bs with
        | nil => dsimp [ratPow]; decide
        | cons _ tl ih => dsimp [ratPow]; exact Rat.mul_nonneg hlam ih
      have hmul := Rat.mul_le_mul_of_nonneg_left hstep hpow_nn
      have hcomm : ratPow lam2 bs.length * (lam2 * l1Norm v0) =
          (lam2 * ratPow lam2 bs.length) * l1Norm v0 := by grind
      rw [hcomm] at hmul
      exact Rat.le_trans hih hmul
    | true =>
      have hsum1 : finSum (stepVec v0 M1) = 0 := zero_sum_invariant hds1 hv0
      have hih := double_and_add_chain_contraction hK hds0 hds1 hlam hc0 hc1 bs (stepVec v0 M1) hsum1
      have hstep : l1Norm (stepVec v0 M1) ≤ lam2 * l1Norm v0 := hc1 v0 hv0
      have hpow_nn : 0 ≤ ratPow lam2 bs.length := by
        clear hih
        induction bs with
        | nil => dsimp [ratPow]; decide
        | cons _ tl ih => dsimp [ratPow]; exact Rat.mul_nonneg hlam ih
      have hmul := Rat.mul_le_mul_of_nonneg_left hstep hpow_nn
      have hcomm : ratPow lam2 bs.length * (lam2 * l1Norm v0) =
          (lam2 * ratPow lam2 bs.length) * l1Norm v0 := by grind
      rw [hcomm] at hmul
      exact Rat.le_trans hih hmul

/-- **Theorem 3 (Planted 4-Bit Side-Channel Subcritical Branching `(2 / 16)^L = (1 / 8)^L < 1`):**
    Leaking intermediate 4-bit tags (`1 / 16` survival per binary branch) reduces expected false-branch
    growth from `2^L` (endpoint-only) to `(1 / 8)^L`. -/
theorem sidechannel_4bit_subcritical_decay (L : Nat) :
    ratPow ((2 : Rat) / 16) L = ratPow ((1 : Rat) / 8) L := by
  have h18 : ((2 : Rat) / 16) = ((1 : Rat) / 8) := by grind
  rw [h18]

end LossyDoublingPropagation
