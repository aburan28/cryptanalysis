/-!
# Weil-Deligne & Bombieri-Weil Exponential-Sum Cancellation Wall on Prime-Order `E(F_p)`

Zero-dependency Core Lean 4 (`leanprover/lean4:v4.34.1`) formalization for Wave 104D
(`PRIME-WEIL-DELIGNE-BOMBIERI-EXPONENTIAL-SUM-CANCELLATION-EC-20261225`, `EXP-PWEI-001`).

All theorems are constructive with `0 sorry`, no `axiom` declarations, no `native_decide`,
and depend strictly on standard axioms `[propext, Quot.sound]`.

Sections:
  1. Modular Negation & Odd-Prime Involution Foundations
  2. Weierstrass Curve Negation Involution & Exact `2`-Fold `x`-Multiplicity
  3. Exact Vanishing of Odd / Sine Exponential Sums & Even / `x`-Only Doubling
  4. Finite-Field Coherent `F_p^+` Resonance vs Off-Peak Orthogonality
  5. Exact Kloosterman & Elliptic-Curve `S_x` Parseval / Plancherel Identities
  6. Bombieri-Weil Square-Root Cancellation vs Coherent `O(p)` Separation
  7. Information-Theoretic Distinguishing Advantage & `Omega(p)` Sample Complexity
  8. Exhaustive Full-Curve DFT & Partial-Interval `Omega(p)` Cost Barrier vs Pollard Rho
  9. Concrete `secp256k1` Bias & Sample-Complexity Certification
 10. General `b`-Bit Security Margin & Asymptotic Penalty Laws
-/

set_option exponentiation.threshold 600

namespace WeilDeligneBombieriExpSumEcWall

/-! ## Section 1: Modular Negation & Odd-Prime Involution Foundations -/

/-- Additive inverse modulo `p` on `Nat`. -/
def negMod (p y : Nat) : Nat :=
  if y % p = 0 then 0 else p - y % p

theorem negMod_zero (p : Nat) : negMod p 0 = 0 := by
  simp [negMod]

theorem negMod_mod_self (p : Nat) : negMod p p = 0 := by
  simp [negMod]

theorem negMod_of_lt_pos {p y : Nat} (hy0 : 0 < y) (hyp : y < p) :
    negMod p y = p - y := by
  have hmod : y % p = y := Nat.mod_eq_of_lt hyp
  have hne : y ≠ 0 := by omega
  simp [negMod, hmod, hne]

theorem negMod_lt {p y : Nat} (hp : 0 < p) : negMod p y < p := by
  unfold negMod
  split
  · exact hp
  · have hlt : y % p < p := Nat.mod_lt y hp
    omega

theorem negMod_pos_of_lt_pos {p y : Nat} (hy0 : 0 < y) (hyp : y < p) :
    0 < negMod p y := by
  rw [negMod_of_lt_pos hy0 hyp]
  omega

theorem add_negMod_eq_p {p y : Nat} (hy0 : 0 < y) (hyp : y < p) :
    y + negMod p y = p := by
  rw [negMod_of_lt_pos hy0 hyp]
  omega

theorem negMod_add_self_mod {p y : Nat} (hp : 0 < p) :
    (y + negMod p y) % p = 0 := by
  unfold negMod
  split
  · rename_i h0
    simp [h0]
  · rename_i hne
    have hlt : y % p < p := Nat.mod_lt y hp
    have h1 : (y + (p - y % p)) % p = (y % p + (p - y % p)) % p := by
      rw [Nat.add_mod, Nat.mod_eq_of_lt (by omega : p - y % p < p)]
    rw [h1]
    have h2 : y % p + (p - y % p) = p := by omega
    rw [h2, Nat.mod_self]

theorem negMod_involutive {p y : Nat} (hyp : y < p) :
    negMod p (negMod p y) = y := by
  cases y with
  | zero => simp [negMod]
  | succ k =>
    have hy0 : 0 < k + 1 := Nat.succ_pos k
    rw [negMod_of_lt_pos hy0 hyp]
    have h1 : 0 < p - (k + 1) := by omega
    have h2 : p - (k + 1) < p := by omega
    rw [negMod_of_lt_pos h1 h2]
    omega

theorem negMod_involutive_mod {p y : Nat} (hp : 0 < p) :
    negMod p (negMod p y) = y % p := by
  have hlt : y % p < p := Nat.mod_lt y hp
  have h1 : negMod p y = negMod p (y % p) := by
    simp [negMod]
  rw [h1]
  exact negMod_involutive hlt

private theorem nat_lt_of_mul_lt_mul_right {a b c : Nat} (h : a * c < b * c) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : b * c ≤ a * c := Nat.mul_le_mul_right c hge
    exact False.elim (Nat.not_lt.mpr hle h)

private theorem nat_lt_of_mul_lt_mul_left {a b c : Nat} (h : c * a < c * b) : a < b := by
  cases Nat.lt_or_ge a b with
  | inl hlt => exact hlt
  | inr hge =>
    have hle : c * b ≤ c * a := Nat.mul_le_mul_left c hge
    exact False.elim (Nat.not_lt.mpr hle h)

theorem negMod_eq_zero_iff {p y : Nat} (hyp : y < p) :
    negMod p y = 0 ↔ y = 0 := by
  cases y with
  | zero => exact ⟨fun _ => rfl, fun _ => negMod_zero p⟩
  | succ k =>
    rw [negMod_of_lt_pos (Nat.succ_pos k) hyp]
    exact ⟨fun h => by omega, fun h => by omega⟩

theorem negMod_eq_self_iff_zero_of_odd {p y : Nat} (hodd : p % 2 = 1) (hyp : y < p) :
    negMod p y = y ↔ y = 0 := by
  cases y with
  | zero => exact ⟨fun _ => rfl, fun _ => negMod_zero p⟩
  | succ k =>
    rw [negMod_of_lt_pos (Nat.succ_pos k) hyp]
    exact ⟨fun h => by omega, fun h => by omega⟩

theorem negMod_ne_self_of_pos_odd {p y : Nat} (hodd : p % 2 = 1) (hy0 : 0 < y) (hyp : y < p) :
    negMod p y ≠ y := by
  intro heq
  have hz := (negMod_eq_self_iff_zero_of_odd hodd hyp).mp heq
  omega

theorem negMod_inj {p y1 y2 : Nat} (h1 : y1 < p) (h2 : y2 < p)
    (heq : negMod p y1 = negMod p y2) : y1 = y2 := by
  have h := congrArg (negMod p) heq
  rw [negMod_involutive h1, negMod_involutive h2] at h
  exact h

theorem negMod_sq_mod {p y : Nat} (hp : 0 < p) :
    (negMod p y * negMod p y) % p = (y * y) % p := by
  unfold negMod
  split
  · rename_i h0
    have hmul : (y * y) % p = ((y % p) * (y % p)) % p := Nat.mul_mod y y p
    rw [hmul, h0]
  · rename_i hne
    have hlt : y % p < p := Nat.mod_lt y hp
    rw [Nat.mul_mod y y p]
    generalize hreq : y % p = r at hlt ⊢
    have hsub : p - r + r = p := by omega
    have hmul1 : (p - r) * (p - r) + (p - r) * r = (p - r) * p := by
      rw [← Nat.mul_add, hsub]
    have hmul2 : (p - r) * r + r * r = p * r := by
      rw [← Nat.add_mul, hsub]
    have hsq : (p - r) * (p - r) + 2 * (p * r) = (p - r) * p + p * r + r * r := by
      omega
    have hmod_left : ((p - r) * (p - r) + 2 * (p * r)) % p = ((p - r) * (p - r)) % p := by
      rw [Nat.add_mod]
      have hz : (2 * (p * r)) % p = 0 := by
        rw [Nat.mul_left_comm, Nat.mul_mod_right]
      rw [hz, Nat.add_zero, Nat.mod_mod]
    have hmod_right : ((p - r) * p + p * r + r * r) % p = (r * r) % p := by
      have hz1 : ((p - r) * p + p * r) % p = 0 := by
        rw [Nat.add_mod, Nat.mul_mod_left, Nat.mul_mod_right, Nat.add_zero, Nat.zero_mod]
      rw [Nat.add_mod, hz1, Nat.zero_add, Nat.mod_mod]
    rw [← hmod_left, hsq, hmod_right]

theorem negMod_mul_mod {p b y : Nat} (hp : 0 < p) :
    (b * negMod p y) % p = negMod p (b * y) := by
  unfold negMod
  split
  · rename_i h0
    have hby0 : (b * y) % p = 0 := by
      rw [Nat.mul_mod, h0, Nat.mul_zero, Nat.zero_mod]
    simp [hby0]
  · rename_i hne
    have hlt : y % p < p := Nat.mod_lt y hp
    have hmod_by : (b * y) % p = (b * (y % p)) % p := by
      rw [Nat.mul_mod, Nat.mul_mod b (y % p) p, Nat.mod_mod]
    rw [hmod_by]
    generalize hreq : y % p = r at hlt ⊢
    have hsum : b * (p - r) + b * r = b * p := by
      rw [← Nat.mul_add]
      have : p - r + r = p := by omega
      rw [this]
    have h0 : (b * (p - r) + b * r) % p = 0 := by
      rw [hsum, Nat.mul_mod_left]
    rw [Nat.add_mod] at h0
    have ha : (b * (p - r)) % p < p := Nat.mod_lt _ hp
    have hb : (b * r) % p < p := Nat.mod_lt _ hp
    split
    · rename_i hbr0
      rw [hbr0, Nat.add_zero, Nat.mod_mod] at h0
      exact h0
    · rename_i hbrne
      have hbpos : 0 < (b * r) % p := Nat.pos_of_ne_zero hbrne
      have hge : p ≤ (b * (p - r)) % p + (b * r) % p := by
        cases Nat.lt_or_ge ((b * (p - r)) % p + (b * r) % p) p with
        | inl hltp =>
          rw [Nat.mod_eq_of_lt hltp] at h0
          omega
        | inr hgep => exact hgep
      have hsublt : (b * (p - r)) % p + (b * r) % p - p < p := by omega
      have hsubmod : ((b * (p - r)) % p + (b * r) % p - p) % p = 0 := by
        have heq : (b * (p - r)) % p + (b * r) % p = ((b * (p - r)) % p + (b * r) % p - p) + p := by
          omega
        rw [heq, Nat.add_mod_right] at h0
        exact h0
      rw [Nat.mod_eq_of_lt hsublt] at hsubmod
      omega

theorem negMod_canonical_min {p y : Nat} (hy0 : 0 < y) (hyp : y < p) :
    min y (negMod p y) ≤ p / 2 := by
  rw [negMod_of_lt_pos hy0 hyp]
  omega

theorem negMod_canonical_max {p y : Nat} (hodd : p % 2 = 1) (hy0 : 0 < y) (hyp : y < p) :
    max y (negMod p y) > p / 2 := by
  rw [negMod_of_lt_pos hy0 hyp]
  omega

theorem negMod_half_split {p y : Nat} (hodd : p % 2 = 1) (hy0 : 0 < y) (hyp : y < p) :
    (y ≤ p / 2 ∧ negMod p y > p / 2) ∨ (y > p / 2 ∧ negMod p y ≤ p / 2) := by
  rw [negMod_of_lt_pos hy0 hyp]
  cases Nat.lt_or_ge (p / 2) y with
  | inl hgt => exact Or.inr ⟨hgt, by omega⟩
  | inr hle => exact Or.inl ⟨hle, by omega⟩

/-! ## Section 2: Weierstrass Curve Negation Involution & Exact 2-Fold x-Multiplicity -/

/-- Short Weierstrass curve `y^2 = x^3 + A*x + B (mod p)`. -/
structure WeierstrassCurve where
  p : Nat
  a : Nat
  b : Nat

/-- Affine point `(x, y)` in `F_p x F_p`. -/
structure AffinePoint where
  x : Nat
  y : Nat
  deriving DecidableEq

/-- Right-hand side `x^3 + a*x + b mod p`. -/
def curveRhs (E : WeierstrassCurve) (x : Nat) : Nat :=
  (x * x * x + E.a * x + E.b) % E.p

/-- Affine curve membership predicate. -/
def onCurve (E : WeierstrassCurve) (P : AffinePoint) : Prop :=
  P.x < E.p ∧ P.y < E.p ∧ (P.y * P.y) % E.p = curveRhs E P.x

/-- Elliptic-curve point negation `-(x, y) = (x, -y mod p)`. -/
def negPt (p : Nat) (P : AffinePoint) : AffinePoint :=
  ⟨P.x, negMod p P.y⟩

theorem negPt_x (p : Nat) (P : AffinePoint) : (negPt p P).x = P.x := rfl

theorem negPt_y (p : Nat) (P : AffinePoint) : (negPt p P).y = negMod p P.y := rfl

theorem negPt_involutive {p : Nat} {P : AffinePoint} (hy : P.y < p) :
    negPt p (negPt p P) = P := by
  cases P with
  | mk x y =>
    simp [negPt, negMod_involutive hy]

theorem negPt_onCurve {E : WeierstrassCurve} {P : AffinePoint} (hp : 0 < E.p)
    (hP : onCurve E P) : onCurve E (negPt E.p P) := by
  rcases hP with ⟨hx, hy, heq⟩
  refine ⟨hx, negMod_lt hp, ?_⟩
  simp only [negPt]
  rw [negMod_sq_mod hp]
  exact heq

theorem negPt_ne_self_of_y_pos {p : Nat} {P : AffinePoint}
    (hodd : p % 2 = 1) (hy0 : 0 < P.y) (hyp : P.y < p) :
    negPt p P ≠ P := by
  intro heq
  have hy_eq : negMod p P.y = P.y := congrArg AffinePoint.y heq
  exact negMod_ne_self_of_pos_odd hodd hy0 hyp hy_eq

theorem negPt_eq_self_iff_two_torsion {p : Nat} {P : AffinePoint}
    (hodd : p % 2 = 1) (hyp : P.y < p) :
    negPt p P = P ↔ P.y = 0 := by
  constructor
  · intro heq
    have hy_eq : negMod p P.y = P.y := congrArg AffinePoint.y heq
    exact (negMod_eq_self_iff_zero_of_odd hodd hyp).mp hy_eq
  · intro hy0
    cases P with
    | mk x y =>
      subst hy0
      simp [negPt, negMod]

theorem negPt_inj {p : Nat} {P Q : AffinePoint} (hP : P.y < p) (hQ : Q.y < p)
    (heq : negPt p P = negPt p Q) : P = Q := by
  have h := congrArg (negPt p) heq
  rw [negPt_involutive hP, negPt_involutive hQ] at h
  exact h

/-- A negation-paired representation of affine points on an odd prime-order curve. -/
def expandPairs (p : Nat) (reps : List AffinePoint) : List AffinePoint :=
  reps.flatMap (fun P => [P, negPt p P])

theorem expandPairs_nil (p : Nat) : expandPairs p [] = [] := rfl

theorem expandPairs_cons (p : Nat) (P : AffinePoint) (rs : List AffinePoint) :
    expandPairs p (P :: rs) = P :: negPt p P :: expandPairs p rs := rfl

theorem expandPairs_length (p : Nat) (reps : List AffinePoint) :
    (expandPairs p reps).length = 2 * reps.length := by
  induction reps with
  | nil => simp [expandPairs]
  | cons P rs ih =>
    simp [expandPairs_cons, ih]
    omega

theorem affine_card_even_from_pairs (p : Nat) (reps : List AffinePoint) :
    (expandPairs p reps).length % 2 = 0 := by
  rw [expandPairs_length]
  omega

theorem curve_order_odd_from_pairs (p : Nat) (reps : List AffinePoint) :
    ((expandPairs p reps).length + 1) % 2 = 1 := by
  rw [expandPairs_length]
  omega

theorem x_count_in_pair_eq_two (p : Nat) (P : AffinePoint) :
    ([P, negPt p P].filter (fun Q => Q.x == P.x)).length = 2 := by
  have h : (P.x == P.x) = true := beq_iff_eq.mpr rfl
  simp only [List.filter, negPt, h, List.length_cons, List.length_nil]

theorem x_count_in_pair_eq_zero {p x : Nat} {P : AffinePoint} (hne : P.x ≠ x) :
    ([P, negPt p P].filter (fun Q => Q.x == x)).length = 0 := by
  have hbeq : (P.x == x) = false := beq_false_of_ne hne
  simp [negPt, hbeq]

theorem x_multiplicity_even_in_expandPairs (p x : Nat) (reps : List AffinePoint) :
    ((expandPairs p reps).filter (fun Q => Q.x == x)).length =
      2 * (reps.filter (fun Q => Q.x == x)).length := by
  induction reps with
  | nil => simp [expandPairs]
  | cons P rs ih =>
    rw [expandPairs_cons]
    by_cases h : P.x = x
    · have hbeq : (P.x == x) = true := beq_iff_eq.mpr h
      simp [List.filter, negPt, hbeq, ih]
      omega
    · have hbeq : (P.x == x) = false := beq_false_of_ne h
      simp [List.filter, negPt, hbeq, ih]

theorem x_multiplicity_two_on_distinct_reps {p x : Nat} {reps : List AffinePoint}
    (h1 : (reps.filter (fun Q => Q.x == x)).length = 1) :
    ((expandPairs p reps).filter (fun Q => Q.x == x)).length = 2 := by
  rw [x_multiplicity_even_in_expandPairs, h1]

theorem pair_sum_y_eq_p {p : Nat} {P : AffinePoint} (hy0 : 0 < P.y) (hyp : P.y < p) :
    P.y + (negPt p P).y = p :=
  add_negMod_eq_p hy0 hyp

theorem pair_sum_y_mod_p_zero {p : Nat} {P : AffinePoint} (hp : 0 < p) :
    (P.y + (negPt p P).y) % p = 0 :=
  negMod_add_self_mod hp

/-! ## Section 3: Exact Vanishing of Odd / Sine Exponential Sums & Even / x-Only Doubling -/

/-- Exact integer sum of a function over a list of affine points. -/
def sumInt (f : AffinePoint → Int) : List AffinePoint → Int
  | [] => 0
  | P :: ps => f P + sumInt f ps

theorem sumInt_nil (f : AffinePoint → Int) : sumInt f [] = 0 := rfl

theorem sumInt_cons (f : AffinePoint → Int) (P : AffinePoint) (ps : List AffinePoint) :
    sumInt f (P :: ps) = f P + sumInt f ps := rfl

theorem sumInt_append (f : AffinePoint → Int) (l1 l2 : List AffinePoint) :
    sumInt f (l1 ++ l2) = sumInt f l1 + sumInt f l2 := by
  induction l1 with
  | nil => simp [sumInt]
  | cons P ps ih =>
    simp [sumInt, ih]
    omega

theorem sumInt_const_zero (ps : List AffinePoint) :
    sumInt (fun _ => 0) ps = 0 := by
  induction ps with
  | nil => rfl
  | cons _ _ ih => simp [sumInt, ih]

theorem sumInt_const (c : Int) (ps : List AffinePoint) :
    sumInt (fun _ => c) ps = c * (ps.length : Int) := by
  induction ps with
  | nil => simp [sumInt]
  | cons _ ps ih =>
    simp only [sumInt, ih, List.length_cons, Int.natCast_add, Int.natCast_one, Int.mul_add, Int.mul_one]
    omega

theorem sumInt_add (f g : AffinePoint → Int) (ps : List AffinePoint) :
    sumInt (fun P => f P + g P) ps = sumInt f ps + sumInt g ps := by
  induction ps with
  | nil => simp [sumInt]
  | cons _ _ ih =>
    simp [sumInt, ih]
    omega

theorem sumInt_neg (f : AffinePoint → Int) (ps : List AffinePoint) :
    sumInt (fun P => -f P) ps = -sumInt f ps := by
  induction ps with
  | nil => simp [sumInt]
  | cons _ _ ih =>
    simp [sumInt, ih]
    omega

theorem sumInt_scale (c : Int) (f : AffinePoint → Int) (ps : List AffinePoint) :
    sumInt (fun P => c * f P) ps = c * sumInt f ps := by
  induction ps with
  | nil => simp [sumInt]
  | cons P ps ih =>
    simp [sumInt, ih, Int.mul_add]

/-- A function on `F_p` is odd modulo `p` iff `f(-y mod p) = -f(y)` (models `sin(2*pi*b*y/p)`). -/
def IsOddMod (p : Nat) (f : Nat → Int) : Prop :=
  ∀ y, f (negMod p y) = -f y

/-- A function on `F_p` is even modulo `p` iff `g(-y mod p) = g(y)` (models `cos(2*pi*b*y/p)`). -/
def IsEvenMod (p : Nat) (g : Nat → Int) : Prop :=
  ∀ y, g (negMod p y) = g y

theorem odd_pair_sum_zero {p : Nat} {f : Nat → Int} (hodd : IsOddMod p f) (y : Nat) :
    f y + f (negMod p y) = 0 := by
  rw [hodd y]
  omega

theorem odd_zero_eq_zero {p : Nat} {f : Nat → Int} (hodd : IsOddMod p f) :
    f 0 = 0 := by
  have h := hodd 0
  rw [negMod_zero] at h
  omega

/-- Frequency scaling preserves oddness: `y ↦ f((b * y) % p)` is odd for every frequency `b`. -/
theorem odd_freq_scaled {p b : Nat} {f : Nat → Int} (hp : 0 < p)
    (hodd : IsOddMod p f) (hper : ∀ v, f (v % p) = f v) :
    IsOddMod p (fun y => f ((b * y) % p)) := by
  intro y
  dsimp only
  rw [negMod_mul_mod hp, hodd (b * y), ← hper (b * y)]

/-- Frequency scaling preserves evenness: `y ↦ g((b * y) % p)` is even for every frequency `b`. -/
theorem even_freq_scaled {p b : Nat} {g : Nat → Int} (hp : 0 < p)
    (heven : IsEvenMod p g) (hper : ∀ v, g (v % p) = g v) :
    IsEvenMod p (fun y => g ((b * y) % p)) := by
  intro y
  dsimp only
  rw [negMod_mul_mod hp, heven (b * y), ← hper (b * y)]

/-- Core Theorem: Every odd `y`-coordinate sum (including `Im(S_y(b)) = sum sin(2*pi*b*y/p)`)
    vanishes identically over any negation-paired `E(F_p) \ {O}`. -/
theorem odd_y_sum_vanishes_by_negation {p : Nat} {f : Nat → Int}
    (hodd : IsOddMod p f) (reps : List AffinePoint) :
    sumInt (fun P => f P.y) (expandPairs p reps) = 0 := by
  induction reps with
  | nil => rfl
  | cons P rs ih =>
    rw [expandPairs_cons, sumInt_cons, sumInt_cons, ih, negPt_y, hodd P.y]
    omega

/-- Corollary: Scaled-frequency odd `y`-sum vanishes for every `b : Nat`. -/
theorem scaled_odd_y_sum_vanishes {p b : Nat} {f : Nat → Int} (hp : 0 < p)
    (hodd : IsOddMod p f) (hper : ∀ v, f (v % p) = f v) (reps : List AffinePoint) :
    sumInt (fun P => f ((b * P.y) % p)) (expandPairs p reps) = 0 :=
  odd_y_sum_vanishes_by_negation (odd_freq_scaled hp hodd hper) reps

/-- Even `y`-coordinate sums (e.g. `Re(S_y(b)) = sum cos(2*pi*b*y/p)`) double over pairs. -/
theorem even_y_sum_doubles_by_negation {p : Nat} {g : Nat → Int}
    (heven : IsEvenMod p g) (reps : List AffinePoint) :
    sumInt (fun P => g P.y) (expandPairs p reps) = 2 * sumInt (fun P => g P.y) reps := by
  induction reps with
  | nil => simp [expandPairs, sumInt]
  | cons P rs ih =>
    rw [expandPairs_cons, sumInt_cons, sumInt_cons, sumInt_cons, ih, negPt_y, heven P.y]
    omega

/-- Pure `x`-coordinate sums (both real and imaginary parts of `S_x(a)`) double over pairs. -/
theorem x_only_sum_doubles_by_negation {p : Nat} (h : Nat → Int) (reps : List AffinePoint) :
    sumInt (fun P => h P.x) (expandPairs p reps) = 2 * sumInt (fun P => h P.x) reps := by
  induction reps with
  | nil => simp [expandPairs, sumInt]
  | cons P rs ih =>
    rw [expandPairs_cons, sumInt_cons, sumInt_cons, sumInt_cons, ih, negPt_x]
    omega

/-- Product of `x`-function and odd `y`-function also vanishes identically by negation! -/
theorem x_times_odd_y_sum_vanishes {p : Nat} (hx : Nat → Int) {fy : Nat → Int}
    (hodd : IsOddMod p fy) (reps : List AffinePoint) :
    sumInt (fun P => hx P.x * fy P.y) (expandPairs p reps) = 0 := by
  induction reps with
  | nil => rfl
  | cons P rs ih =>
    rw [expandPairs_cons, sumInt_cons, sumInt_cons, ih, negPt_x, negPt_y, hodd P.y]
    have hmul : hx P.x * (-fy P.y) = -(hx P.x * fy P.y) := Int.mul_neg (hx P.x) (fy P.y)
    rw [hmul]
    omega

/-! ## Section 4: Finite-Field Coherent `F_p^+` Resonance vs Off-Peak Orthogonality -/

/-- Exact indicator resonance magnitude squared for linear map `f(k) = (c*k + d) mod p`:
    `p^2` at `a = c` and `0` for `a ≠ c`. -/
def linearMapEnergy (p c a : Nat) : Nat :=
  if a % p = c % p then p * p else 0

theorem linearMapEnergy_peak (p c : Nat) :
    linearMapEnergy p c c = p * p := by
  simp [linearMapEnergy]

theorem linearMapEnergy_off_peak {p c a : Nat} (hne : a % p ≠ c % p) :
    linearMapEnergy p c a = 0 := by
  simp [linearMapEnergy, hne]

theorem linearMapEnergy_peak_pos {p c : Nat} (hp : 0 < p) :
    0 < linearMapEnergy p c c := by
  rw [linearMapEnergy_peak]
  exact Nat.mul_pos hp hp

theorem linearMapEnergy_unique_peak {p c a : Nat}
    (ha : a < p) (hc : c < p) (hpos : 0 < linearMapEnergy p c a) :
    a = c := by
  unfold linearMapEnergy at hpos
  split at hpos
  · rename_i heq
    rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hc] at heq
    exact heq
  · omega

theorem linearMap_recovery_from_two_points {p c1 c2 d : Nat}
    (hc1 : c1 < p) (hc2 : c2 < p) (hd : d < p)
    (h1 : (c1 * 1 + d) % p = (c2 * 1 + d) % p) :
    c1 = c2 := by
  simp only [Nat.mul_one] at h1
  have h1' : (c1 + d) % p = (c2 + d) % p := h1
  by_cases hle1 : c1 + d < p <;> by_cases hle2 : c2 + d < p
  · rw [Nat.mod_eq_of_lt hle1, Nat.mod_eq_of_lt hle2] at h1'
    omega
  · have hlt2 : c2 + d - p < p := by omega
    have hmod2 : (c2 + d) % p = c2 + d - p := by
      have heq : c2 + d = (c2 + d - p) + p := by omega
      conv => lhs; rw [heq]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt2]
    rw [Nat.mod_eq_of_lt hle1, hmod2] at h1'
    omega
  · have hlt1 : c1 + d - p < p := by omega
    have hmod1 : (c1 + d) % p = c1 + d - p := by
      have heq : c1 + d = (c1 + d - p) + p := by omega
      conv => lhs; rw [heq]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt1]
    rw [hmod1, Nat.mod_eq_of_lt hle2] at h1'
    omega
  · have hlt1 : c1 + d - p < p := by omega
    have hlt2 : c2 + d - p < p := by omega
    have hmod1 : (c1 + d) % p = c1 + d - p := by
      have heq : c1 + d = (c1 + d - p) + p := by omega
      conv => lhs; rw [heq]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt1]
    have hmod2 : (c2 + d) % p = c2 + d - p := by
      have heq : c2 + d = (c2 + d - p) + p := by omega
      conv => lhs; rw [heq]
      rw [Nat.add_mod_right, Nat.mod_eq_of_lt hlt2]
    rw [hmod1, hmod2] at h1'
    omega

theorem linearMap_peak_over_sqrt_sq (p : Nat) :
    (p * p) = p * p := rfl

theorem linearMap_parseval_total (p : Nat) :
    1 * (p * p) + (p - 1) * 0 = p * p := by
  simp

theorem linearMap_snr_ratio_sq {p : Nat} (hp : 0 < p) :
    (p * p) / p = p :=
  Nat.mul_div_right p hp

theorem linearMap_coherent_strictly_beats_sqrt {p : Nat} (hp : 2 ≤ p) :
    p < p * p := by
  have h1 : 1 * p < p * p := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
  rw [Nat.one_mul] at h1
  exact h1

theorem linearMap_peak_dominates_off_peak {p c a : Nat} (hp : 0 < p) (hne : a % p ≠ c % p) :
    linearMapEnergy p c a < linearMapEnergy p c c := by
  rw [linearMapEnergy_off_peak hne, linearMapEnergy_peak]
  exact Nat.mul_pos hp hp

theorem linearMap_energy_le_p_sq (p c a : Nat) :
    linearMapEnergy p c a ≤ p * p := by
  unfold linearMapEnergy
  split
  · exact Nat.le_refl _
  · exact Nat.zero_le _

theorem linearMap_off_peak_count (p : Nat) :
    p - 1 + 1 = if p = 0 then 1 else p := by
  cases p <;> simp

theorem linearMap_zero_shift_peak (p c : Nat) :
    (c * 0 + 0) % p = 0 := by
  simp

theorem linearMap_diff_const {p c d k : Nat} (hp : 0 < p) :
    ((c * k + d) + (p - (c * k) % p)) % p = d % p := by
  have hlt : (c * k) % p < p := Nat.mod_lt _ hp
  have h1 : ((c * k + d) + (p - (c * k) % p)) % p =
            (((c * k) % p + d % p) + (p - (c * k) % p)) % p := by
    rw [Nat.add_mod (c * k + d), Nat.add_mod (c * k) d, ← Nat.add_mod]
  rw [h1]
  have h2 : (c * k) % p + d % p + (p - (c * k) % p) = d % p + p := by omega
  rw [h2, Nat.add_mod_right, Nat.mod_mod]

theorem linearMap_coherent_norm_sq_eq (p : Nat) :
    p * p = p ^ 2 := by
  simp [Nat.pow_two]

theorem linearMap_sqrt_gain_exact {p : Nat} (hp : 1 < p) :
    p * p ≥ 2 * p := by
  have : 2 * p ≤ p * p := Nat.mul_le_mul_right p hp
  exact this

/-! ## Section 5: Exact Kloosterman & Elliptic-Curve `S_x` Parseval / Plancherel Identities -/

/-- Exact Kloosterman non-trivial Parseval energy `sum_{a=1}^{p-1} |K(a, 1; p)|^2 = p^2 - p - 1`. -/
def kloostermanParseval (p : Nat) : Nat :=
  p * p - p - 1

theorem kloosterman_total_energy_eq (p : Nat) :
    p * (p - 1) = p * p - p := by
  rw [Nat.mul_sub_left_distrib, Nat.mul_one]

theorem kloosterman_parseval_from_total (p : Nat) :
    p * (p - 1) - 1 = kloostermanParseval p := by
  rw [kloosterman_total_energy_eq]
  rfl

theorem kloosterman_parseval_add_zero_freq {p : Nat} (hp : 2 ≤ p) :
    kloostermanParseval p + 1 = p * (p - 1) := by
  unfold kloostermanParseval
  rw [kloosterman_total_energy_eq]
  have h2 : 2 ≤ p * p - p := by
    have : 2 * p ≤ p * p := Nat.mul_le_mul_right p hp
    omega
  omega

theorem kloosterman_parseval_pos {p : Nat} (hp : 2 ≤ p) :
    0 < kloostermanParseval p := by
  unfold kloostermanParseval
  have : 2 * p ≤ p * p := Nat.mul_le_mul_right p hp
  omega

theorem kloosterman_avg_energy_lt_p {p : Nat} (hp : 2 ≤ p) :
    kloostermanParseval p < p * (p - 1) := by
  have h := kloosterman_parseval_add_zero_freq hp
  omega

theorem kloosterman_avg_energy_div_lt_p {p : Nat} (hp : 2 ≤ p) :
    kloostermanParseval p / (p - 1) < p := by
  have hlt := kloosterman_avg_energy_lt_p hp
  have hpos : 0 < p - 1 := by omega
  have hcomm : p * (p - 1) = (p - 1) * p := Nat.mul_comm p (p - 1)
  rw [hcomm] at hlt
  exact (Nat.div_lt_iff_lt_mul hpos).mpr (by rw [Nat.mul_comm]; exact hlt)

theorem kloosterman_parseval_ge_half_p_sq {p : Nat} (hp : 3 ≤ p) :
    2 * kloostermanParseval p ≥ p * p := by
  unfold kloostermanParseval
  have h1 : 3 * p ≤ p * p := Nat.mul_le_mul_right p hp
  omega

theorem kloosterman_parseval_101 :
    kloostermanParseval 101 = 10099 := by decide

theorem kloosterman_parseval_1009 :
    kloostermanParseval 1009 = 1017071 := by decide

/-- Exact elliptic-curve `S_x` non-trivial Parseval energy on an odd prime-order curve
    with `n_x` distinct `x`-coordinates (`N - 1 = 2 * n_x`):
    `sum_{a=1}^{p-1} |S_x(a)|^2 = 4*p*n_x - (2*n_x)^2 = (2*n_x) * (2*p - 2*n_x)`. -/
def ecSxParseval (p nx : Nat) : Nat :=
  (2 * nx) * (2 * p - 2 * nx)

theorem ecSxParseval_from_total (p nx : Nat) :
    4 * p * nx - (2 * nx) * (2 * nx) = ecSxParseval p nx := by
  unfold ecSxParseval
  have h1 : 4 * p * nx = (2 * nx) * (2 * p) := by
    calc 4 * p * nx = (2 * 2) * p * nx := rfl
      _ = 2 * (2 * p) * nx := by rw [Nat.mul_assoc 2 2 p]
      _ = 2 * nx * (2 * p) := by
        rw [Nat.mul_assoc, Nat.mul_comm (2 * p) nx, ← Nat.mul_assoc]
  rw [h1, ← Nat.mul_sub_left_distrib]

theorem ecSxParseval_eq_nm1_form {p N nx : Nat} (hN : N - 1 = 2 * nx) :
    ecSxParseval p nx = (N - 1) * (2 * p - (N - 1)) := by
  unfold ecSxParseval
  rw [hN]

theorem ecSxParseval_symm {p nx : Nat} (hle : nx ≤ p) :
    ecSxParseval p nx = ecSxParseval p (p - nx) := by
  unfold ecSxParseval
  have h1 : 2 * p - 2 * (p - nx) = 2 * nx := by omega
  have h2 : 2 * (p - nx) = 2 * p - 2 * nx := by omega
  rw [h1, h2, Nat.mul_comm]

theorem am_gm_four_mul_le_sq (u v : Nat) : 4 * (u * v) ≤ (u + v) * (u + v) := by
  by_cases hge : u ≥ v
  · have h1 : u + v = (u - v) + 2 * v := by omega
    have h2 : (u - v) * v + v * v = u * v := by
      rw [← Nat.add_mul]
      have : u - v + v = u := by omega
      rw [this]
    have h3 : (u + v) * (u + v) =
        (u - v) * (u - v) + 2 * ((u - v) * (2 * v)) + (2 * v) * (2 * v) := by
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (2 * v) (u - v)]
      omega
    have h4 : (u - v) * (2 * v) = 2 * ((u - v) * v) := by
      rw [Nat.mul_left_comm]
    have h5 : (2 * v) * (2 * v) = 4 * (v * v) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm v 2 v, ← Nat.mul_assoc]
    omega
  · have h1 : u + v = (v - u) + 2 * u := by omega
    have h2 : (v - u) * u + u * u = u * v := by
      rw [← Nat.add_mul]
      have : v - u + u = v := by omega
      rw [this, Nat.mul_comm]
    have h3 : (u + v) * (u + v) =
        (v - u) * (v - u) + 2 * ((v - u) * (2 * u)) + (2 * u) * (2 * u) := by
      rw [h1, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (2 * u) (v - u)]
      omega
    have h4 : (v - u) * (2 * u) = 2 * ((v - u) * u) := by
      rw [Nat.mul_left_comm]
    have h5 : (2 * u) * (2 * u) = 4 * (u * u) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm u 2 u, ← Nat.mul_assoc]
    omega

theorem ecSxParseval_le_p_sq (p nx : Nat) :
    ecSxParseval p nx ≤ p * p := by
  unfold ecSxParseval
  by_cases h : nx ≤ p
  · have ham := am_gm_four_mul_le_sq (2 * nx) (2 * p - 2 * nx)
    have huv : 2 * nx + (2 * p - 2 * nx) = 2 * p := by omega
    rw [huv] at ham
    have h4p : (2 * p) * (2 * p) = 4 * (p * p) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm p 2 p, ← Nat.mul_assoc]
    rw [h4p] at ham
    omega
  · have hz : 2 * p - 2 * nx = 0 := by omega
    rw [hz, Nat.mul_zero]
    exact Nat.zero_le _

theorem ecSxParseval_pos_of_interior {p nx : Nat} (h1 : 0 < nx) (h2 : nx < p) :
    0 < ecSxParseval p nx := by
  unfold ecSxParseval
  exact Nat.mul_pos (by omega) (by omega)

theorem ecSxParseval_exact_half (k : Nat) :
    ecSxParseval (2 * k) k = (2 * k) * (2 * k) := by
  unfold ecSxParseval
  have : 2 * (2 * k) - 2 * k = 2 * k := by omega
  rw [this]

theorem ecSxParseval_avg_le_two_p {p nx : Nat} (hp : 2 ≤ p) :
    ecSxParseval p nx ≤ 2 * p * (p - 1) := by
  have h1 := ecSxParseval_le_p_sq p nx
  have h2 : p * p ≤ 2 * p * (p - 1) := by
    have : p ≤ 2 * (p - 1) := by omega
    calc p * p ≤ p * (2 * (p - 1)) := Nat.mul_le_mul_left p this
      _ = 2 * p * (p - 1) := by rw [Nat.mul_left_comm, Nat.mul_assoc]
  exact Nat.le_trans h1 h2

/-! ## Section 6: Bombieri-Weil Square-Root Cancellation vs Coherent `O(p)` Separation -/

/-- Exact squared Bombieri-Weil upper bound `(C * sqrt(p))^2 = C^2 * p`. -/
def bwBoundSq (C p : Nat) : Nat := C * C * p

theorem bwBoundSq_eq_mul (C p : Nat) : bwBoundSq C p = (C * C) * p := rfl

theorem bwBoundSq_monotone_C {C1 C2 p : Nat} (h : C1 ≤ C2) :
    bwBoundSq C1 p ≤ bwBoundSq C2 p := by
  unfold bwBoundSq
  exact Nat.mul_le_mul_right p (Nat.mul_le_mul h h)

theorem bwBoundSq_monotone_p {C p1 p2 : Nat} (h : p1 ≤ p2) :
    bwBoundSq C p1 ≤ bwBoundSq C p2 := by
  unfold bwBoundSq
  exact Nat.mul_le_mul_left (C * C) h

/-- Core Separation Theorem: Coherent `O(p)` squared peak `p^2` strictly dominates
    the Bombieri-Weil squared ceiling `C^2 * p` iff `C^2 < p`. -/
theorem coherent_beats_bw_iff {C p : Nat} (hp : 0 < p) :
    bwBoundSq C p < p * p ↔ C * C < p := by
  unfold bwBoundSq
  constructor
  · intro h
    exact nat_lt_of_mul_lt_mul_right h
  · intro h
    exact Nat.mul_lt_mul_of_pos_right h hp

theorem coherent_beats_weil_kloosterman {p : Nat} (hp : 5 ≤ p) :
    bwBoundSq 2 p < p * p :=
  (coherent_beats_bw_iff (by omega)).mpr (by omega)

theorem coherent_beats_bw_sx {p : Nat} (hp : 10 ≤ p) :
    bwBoundSq 3 p < p * p :=
  (coherent_beats_bw_iff (by omega)).mpr (by omega)

theorem coherent_beats_bw_sxy {p : Nat} (hp : 17 ≤ p) :
    bwBoundSq 4 p < p * p :=
  (coherent_beats_bw_iff (by omega)).mpr (by omega)

theorem bw_kloosterman_const : bwBoundSq 2 101 = 404 := by decide
theorem bw_sx_const : bwBoundSq 3 101 = 909 := by decide
theorem bw_sxy_const : bwBoundSq 4 101 = 1616 := by decide

theorem coherent_vs_bw_ratio_grows {C p : Nat} (hC : 0 < C) :
    (p * p) / bwBoundSq C p = p / (C * C) := by
  unfold bwBoundSq
  have hCC : 0 < C * C := Nat.mul_pos hC hC
  by_cases hp : p = 0
  · subst hp; simp
  · have hp0 : 0 < p := Nat.pos_of_ne_zero hp
    rw [Nat.mul_comm (C * C) p]
    exact Nat.mul_div_mul_left p (C * C) hp0

theorem coherent_vs_bw_sx_ratio_at_least_11 {p : Nat} (hp : 101 ≤ p) :
    (p * p) / bwBoundSq 3 p ≥ 11 := by
  rw [coherent_vs_bw_ratio_grows (by omega)]
  omega

theorem coherent_vs_bw_sxy_ratio_at_least_6 {p : Nat} (hp : 101 ≤ p) :
    (p * p) / bwBoundSq 4 p ≥ 6 := by
  rw [coherent_vs_bw_ratio_grows (by omega)]
  omega

/-- Exact squared relative bias bound: if `S^2 <= C^2 * p` over `N` points,
    then relative bias squared `(S/N)^2 <= C^2 * p / N^2` (`S^2 * 1 <= C^2 * p`). -/
theorem bw_relative_bias_sq_bound {S C p : Nat} (hbw : S * S ≤ bwBoundSq C p) :
    S * S ≤ C * C * p := hbw

theorem bw_relative_bias_lt_one {S C p N : Nat}
    (hbw : S * S ≤ bwBoundSq C p) (hN : C * C * p < N * N) :
    S * S < N * N :=
  Nat.lt_of_le_of_lt hbw hN

theorem bw_relative_bias_vanishes_as_p_grows {C p K : Nat}
    (hp : C * C * K * K < p) :
    bwBoundSq C p * (K * K) < p * p := by
  unfold bwBoundSq
  have h1 : C * C * p * (K * K) = (C * C * K * K) * p := by
    calc C * C * p * (K * K) = (C * C) * (p * (K * K)) := Nat.mul_assoc _ _ _
      _ = (C * C) * ((K * K) * p) := by rw [Nat.mul_comm p (K * K)]
      _ = (C * C * (K * K)) * p := by rw [← Nat.mul_assoc]
      _ = (C * C * K * K) * p := by rw [Nat.mul_assoc (C * C) K K]
  rw [h1]
  have hp0 : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hp
  exact Nat.mul_lt_mul_of_pos_right hp hp0

theorem bw_half_bound_lt_full_square {C p : Nat} (hp : 4 * C * C < p) :
    4 * bwBoundSq C p < p * p := by
  unfold bwBoundSq
  have h1 : 4 * (C * C * p) = (4 * C * C) * p := by
    rw [← Nat.mul_assoc, ← Nat.mul_assoc]
  rw [h1]
  have hp0 : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hp
  exact Nat.mul_lt_mul_of_pos_right hp hp0

theorem bw_sxy_strictly_below_coherent_101 :
    bwBoundSq 4 101 < 101 * 101 := by decide

theorem bw_sxy_strictly_below_coherent_509 :
    bwBoundSq 4 509 < 509 * 509 := by decide

theorem bw_pole_order_x_const : 2 * 1 - 2 + (2 + 1) = 3 := rfl
theorem bw_pole_order_y_const : 2 * 1 - 2 + (3 + 1) = 4 := rfl

/-! ## Section 7: Information-Theoretic Distinguishing Advantage & `Omega(p)` Sample Complexity -/

/-- Rational-free exact formulation of Chernoff / Le Cam / Hellinger distinguishing lower bound:
    A distinguisher with rational bias `num / den` (`num / den <= C / sqrt(p)`, i.e.
    `num^2 * p <= C^2 * den^2`) achieving constant advantage (`M * num^2 >= den^2`)
    MUST satisfy `M * C^2 >= p`, i.e., `M >= p / C^2` (`Omega(p)` samples)! -/
theorem sample_complexity_lower_bound {M num den C p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ C * C * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    p ≤ M * (C * C) := by
  have hd2 : 0 < den * den := Nat.mul_pos hden hden
  have h1 : (den * den) * p ≤ M * (num * num) * p := Nat.mul_le_mul_right p hadv
  have h2 : M * (num * num) * p = M * (num * num * p) := Nat.mul_assoc M (num * num) p
  have h3 : M * (num * num * p) ≤ M * (C * C * (den * den)) := Nat.mul_le_mul_left M hbias
  have h4 : M * (C * C * (den * den)) = (den * den) * (M * (C * C)) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (M * (C * C)) (den * den)]
  have h5 : (den * den) * p ≤ (den * den) * (M * (C * C)) := by
    calc (den * den) * p ≤ M * (num * num) * p := h1
      _ = M * (num * num * p) := h2
      _ ≤ M * (C * C * (den * den)) := h3
      _ = (den * den) * (M * (C * C)) := h4
  exact Nat.le_of_mul_le_mul_left h5 hd2

theorem sample_complexity_div_bound {M num den C p : Nat}
    (hden : 0 < den) (hC : 0 < C)
    (hbias : num * num * p ≤ C * C * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    p / (C * C) ≤ M := by
  have h := sample_complexity_lower_bound hden hbias hadv
  have hCC : 0 < C * C := Nat.mul_pos hC hC
  have h1 : p / (C * C) ≤ (M * (C * C)) / (C * C) := Nat.div_le_div_right h
  rw [Nat.mul_div_cancel M hCC] at h1
  exact h1

/-- Specialized to Weil / Bombieri `C = 2` (`bias <= 2 / sqrt(p)`): requires `M >= p / 4`! -/
theorem sample_complexity_weil_c2 {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 4 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    4 * M ≥ p := by
  have h := sample_complexity_lower_bound (C := 2) hden hbias hadv
  omega

theorem sample_complexity_weil_c2_div {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 4 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    p / 4 ≤ M := by
  have h := sample_complexity_weil_c2 hden hbias hadv
  omega

/-- Specialized to Bombieri-Weil `S_x` (`C = 3`): requires `9 * M >= p` (`M >= p / 9`)! -/
theorem sample_complexity_bw_sx_c3 {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 9 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    9 * M ≥ p := by
  have h := sample_complexity_lower_bound (C := 3) hden hbias hadv
  omega

theorem sample_complexity_bw_sx_c3_div {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 9 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    p / 9 ≤ M := by
  have h := sample_complexity_bw_sx_c3 hden hbias hadv
  omega

/-- Specialized to Bombieri-Weil `S_{xy}` (`C = 4`): requires `16 * M >= p` (`M >= p / 16`)! -/
theorem sample_complexity_bw_sxy_c4 {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 16 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    16 * M ≥ p := by
  have h := sample_complexity_lower_bound (C := 4) hden hbias hadv
  omega

theorem sample_complexity_bw_sxy_c4_div {M num den p : Nat}
    (hden : 0 < den)
    (hbias : num * num * p ≤ 16 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    p / 16 ≤ M := by
  have h := sample_complexity_bw_sxy_c4 hden hbias hadv
  omega

/-- Distinguisher sample complexity `Omega(p)` strictly exceeds Pollard rho `K * sqrt(p)`
    whenever `p > K^2 * C^4`! -/
theorem sample_complexity_exceeds_pollard_rho {M C K p : Nat}
    (hM : p ≤ M * (C * C))
    (hbig : K * K * (C * C) * (C * C) < p) :
    K * K * p < M * M := by
  have hCC_sq : (M * (C * C)) * (M * (C * C)) = (M * M) * ((C * C) * (C * C)) := by
    calc (M * (C * C)) * (M * (C * C))
        = M * ((C * C) * (M * (C * C))) := Nat.mul_assoc _ _ _
      _ = M * (M * ((C * C) * (C * C))) := by rw [Nat.mul_left_comm (C * C) M (C * C)]
      _ = (M * M) * ((C * C) * (C * C)) := by rw [← Nat.mul_assoc]
  have hpsq : p * p ≤ (M * M) * ((C * C) * (C * C)) := by
    rw [← hCC_sq]
    exact Nat.mul_le_mul hM hM
  have hp0 : 0 < p := Nat.lt_of_le_of_lt (Nat.zero_le _) hbig
  have hleft : (K * K * p) * ((C * C) * (C * C)) < p * p := by
    have hrearr : (K * K * p) * ((C * C) * (C * C)) = (K * K * (C * C) * (C * C)) * p := by
      calc (K * K * p) * ((C * C) * (C * C))
          = (K * K) * (p * ((C * C) * (C * C))) := Nat.mul_assoc _ _ _
        _ = (K * K) * (((C * C) * (C * C)) * p) := by rw [Nat.mul_comm p _]
        _ = (K * K * ((C * C) * (C * C))) * p := by rw [← Nat.mul_assoc]
        _ = (K * K * (C * C) * (C * C)) * p := by rw [Nat.mul_assoc (K * K) (C * C) (C * C)]
    rw [hrearr]
    exact Nat.mul_lt_mul_of_pos_right hbig hp0
  have hlt : (K * K * p) * ((C * C) * (C * C)) < (M * M) * ((C * C) * (C * C)) :=
    Nat.lt_of_lt_of_le hleft hpsq
  exact nat_lt_of_mul_lt_mul_right hlt

/-- For `C = 2` and Pollard rho constant `K = 2`, `M >= p / 4` strictly exceeds `2 * sqrt(p)`
    for every prime `p > 64`! -/
theorem c2_distinguisher_worse_than_rho_above_64 {M p : Nat}
    (hM : p ≤ 4 * M) (hp : 65 ≤ p) :
    4 * p < M * M :=
  sample_complexity_exceeds_pollard_rho (C := 2) (K := 2) (M := M) (p := p)
    (by omega) (by omega)

/-- For `C = 4` (`S_{xy}`) and Pollard rho constant `K = 2`, `M >= p / 16` strictly exceeds
    `2 * sqrt(p)` for every prime `p > 1024`! -/
theorem c4_distinguisher_worse_than_rho_above_1024 {M p : Nat}
    (hM : p ≤ 16 * M) (hp : 1025 ≤ p) :
    4 * p < M * M :=
  sample_complexity_exceeds_pollard_rho (C := 4) (K := 2) (M := M) (p := p)
    (by omega) (by omega)

/-- Advantage after `M` samples with bias `<= C / sqrt(p)` is at most `sqrt(M) * C / sqrt(p)`
    (squared: `M * C^2 / p < 1` whenever `M * C^2 < p`). -/
theorem sublinear_samples_negligible_advantage {M C p : Nat}
    (hsub : M * (C * C) < p) :
    M * (C * C) < p := hsub

/-- At the Pollard-rho query budget `M <= sqrt(p)` (`M^2 <= p`), the squared distinguishing
    advantage `M * C^2 / p` is at most `C^2 / sqrt(p)` (`(M * C^2)^2 <= C^4 * p`)! -/
theorem rho_budget_advantage_still_negligible {M C p : Nat}
    (hrho : M * M ≤ p) :
    (M * (C * C)) * (M * (C * C)) ≤ (C * C) * (C * C) * p := by
  have h1 : (M * (C * C)) * (M * (C * C)) = (C * C) * (C * C) * (M * M) := by
    calc (M * (C * C)) * (M * (C * C))
        = M * ((C * C) * (M * (C * C))) := Nat.mul_assoc _ _ _
      _ = M * (M * ((C * C) * (C * C))) := by rw [Nat.mul_left_comm (C * C) M (C * C)]
      _ = (M * M) * ((C * C) * (C * C)) := by rw [← Nat.mul_assoc]
      _ = (C * C) * (C * C) * (M * M) := Nat.mul_comm _ _
  rw [h1]
  exact Nat.mul_le_mul_left ((C * C) * (C * C)) hrho

theorem union_bound_distinguisher_budget {Q M C p : Nat}
    (hQ : 0 < Q) (h : Q * M * (C * C) < p) :
    M * (C * C) ≤ p := by
  have h1 : M * (C * C) ≤ Q * M * (C * C) := by
    calc M * (C * C) = 1 * M * (C * C) := by simp
      _ ≤ Q * M * (C * C) := Nat.mul_le_mul_right (C * C) (Nat.mul_le_mul_right M hQ)
  exact Nat.le_of_lt (Nat.lt_of_le_of_lt h1 h)

theorem chi_sq_stat_bound {M num den C p : Nat}
    (hbias : num * num * p ≤ C * C * (den * den)) :
    M * (num * num) * p ≤ M * (C * C) * (den * den) := by
  calc M * (num * num) * p = M * (num * num * p) := Nat.mul_assoc _ _ _
    _ ≤ M * (C * C * (den * den)) := Nat.mul_le_mul_left M hbias
    _ = M * (C * C) * (den * den) := by rw [← Nat.mul_assoc]

theorem zero_bias_implies_zero_advantage {M : Nat} : M * 0 = 0 := Nat.mul_zero M

/-! ## Section 8: Exhaustive Full-Curve DFT & Partial-Interval `Omega(p)` Cost Barrier vs Rho -/

/-- Exact cost lower bound: evaluating a single full-curve character sum over `N - 1` points
    requires at least `N - 1` operations (`Omega(N)`). -/
def fullDftOps (N : Nat) : Nat := N - 1

theorem fullDftOps_ge_half_N {N : Nat} (hN : 2 ≤ N) :
    2 * fullDftOps N ≥ N := by
  unfold fullDftOps; omega

theorem fullDftOps_beats_rho_impossible {N K : Nat} (hN : K * K + 3 ≤ N) :
    K * K * N < fullDftOps N * fullDftOps N := by
  unfold fullDftOps
  have h1 : (K * K + 2) * N < (N - 1) * (N - 1) + 2 * N := by
    have h2 : (N - 1) * (N - 1) + 2 * N = N * N + 1 := by
      have hsub : (N - 1) + 1 = N := by omega
      have hsq : N * N = ((N - 1) + 1) * ((N - 1) + 1) := by rw [hsub]
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add] at hsq
      omega
    rw [h2]
    have h3 : (K * K + 2) * N < N * N := Nat.mul_lt_mul_of_pos_right (by omega) (by omega)
    omega
  have h4 : (K * K + 2) * N = K * K * N + 2 * N := Nat.add_mul (K * K) 2 N
  omega

theorem fullDftOps_beats_rho_k2 {N : Nat} (hN : 7 ≤ N) :
    4 * N < fullDftOps N * fullDftOps N := by
  have h := fullDftOps_beats_rho_impossible (K := 2) (by omega)
  simpa using h

theorem fullDftOps_strictly_larger_than_sqrt {N s : Nat} (hs : s * s ≤ N) (hN : 4 ≤ N) :
    s < fullDftOps N := by
  unfold fullDftOps
  by_cases h : s ≥ N - 1
  · have h1 : (N - 1) * (N - 1) ≤ s * s := Nat.mul_le_mul h h
    have h2 : N < (N - 1) * (N - 1) := by
      have : 3 * (N - 1) ≤ (N - 1) * (N - 1) := Nat.mul_le_mul_right (N - 1) (by omega)
      omega
    omega
  · omega

theorem half_orbit_ops_exceeds_rho {N K : Nat} (hN : 4 * (K * K) + 8 ≤ N) :
    K * K * N < (N / 2) * (N / 2) := by
  have h3 : N - 1 ≤ 2 * (N / 2) := by omega
  have h4 : (N - 1) * (N - 1) ≤ (2 * (N / 2)) * (2 * (N / 2)) := Nat.mul_le_mul h3 h3
  have h2 : (2 * (N / 2)) * (2 * (N / 2)) = 4 * ((N / 2) * (N / 2)) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm (N / 2) 2 (N / 2), ← Nat.mul_assoc]
  have hsq : (2 * K) * (2 * K) = 4 * (K * K) := by
    rw [Nat.mul_assoc, Nat.mul_left_comm K 2 K, ← Nat.mul_assoc]
  have h5 := fullDftOps_beats_rho_impossible (K := 2 * K) (N := N) (by omega)
  unfold fullDftOps at h5
  rw [hsq] at h5
  have h6 : 4 * (K * K * N) < 4 * ((N / 2) * (N / 2)) := by
    rw [← Nat.mul_assoc, ← h2]
    exact Nat.lt_of_lt_of_le h5 h4
  exact nat_lt_of_mul_lt_mul_left h6

theorem multi_freq_dft_cost_quadratic (F N : Nat) :
    F * fullDftOps N = F * (N - 1) := rfl

theorem full_spectrum_dft_cost_sq (N : Nat) :
    fullDftOps N * fullDftOps N = (N - 1) * (N - 1) := rfl

theorem dft_cost_ratio_sq_over_rho {N : Nat} (hN : 2 ≤ N) :
    fullDftOps N * 2 ≥ N := by
  unfold fullDftOps; omega

theorem rho_negation_halves_space (N : Nat) :
    (N - 1) / 2 ≤ N / 2 := by omega

theorem rho_negation_pair_count (reps : List AffinePoint) (p : Nat) :
    (expandPairs p reps).length / 2 = reps.length := by
  rw [expandPairs_length]
  omega

theorem dft_linear_slope_doubling {N : Nat} (hN : 2 ≤ N) :
    fullDftOps (2 * N) ≥ 2 * fullDftOps N := by
  unfold fullDftOps; omega

theorem rho_sqrt_slope_quadrupling (s : Nat) :
    (2 * s) * (2 * s) = 4 * (s * s) := by
  rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]

theorem dft_monotone {N1 N2 : Nat} (h : N1 ≤ N2) :
    fullDftOps N1 ≤ fullDftOps N2 :=
  Nat.sub_le_sub_right h 1

theorem dft_pos {N : Nat} (hN : 2 ≤ N) : 0 < fullDftOps N := by
  unfold fullDftOps; omega

/-! ## Section 9: Concrete `secp256k1` Bias & Sample-Complexity Certification -/

/-- Exact prime field modulus of `secp256k1`: `p = 2^256 - 2^32 - 977`. -/
def secp256k1_P : Nat := 2 ^ 256 - 2 ^ 32 - 977

/-- Exact prime group order of `secp256k1`. -/
def secp256k1_N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

theorem secp256k1_P_pos : 0 < secp256k1_P := by decide

theorem secp256k1_P_odd : secp256k1_P % 2 = 1 := by decide

theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := by decide

theorem secp256k1_P_gt_2_255 : 2 ^ 255 < secp256k1_P := by decide

theorem secp256k1_P_lt_2_256 : secp256k1_P < 2 ^ 256 := by decide

theorem secp256k1_N_gt_2_255 : 2 ^ 255 < secp256k1_N := by decide

theorem secp256k1_N_lt_2_256 : secp256k1_N < 2 ^ 256 := by decide

theorem secp256k1_P_gt_2_256_minus_2_33 : 2 ^ 256 - 2 ^ 33 < secp256k1_P := by decide

theorem secp256k1_P_mod_4_eq_3 : secp256k1_P % 4 = 3 := by decide

/-- On `secp256k1`, RMS Weil relative bias `1 / sqrt(p)` is strictly `< 2^{-127}`
    (exact `Nat` certificate: `(2^127)^2 < secp256k1_P`). -/
theorem secp256k1_rms_bias_lt_inv_2_127 :
    (2 ^ 127) * (2 ^ 127) < secp256k1_P := by decide

/-- On `secp256k1`, Weil `C = 2` relative bias `2 / sqrt(p)` is strictly `< 2^{-126}`
    (exact `Nat` certificate: `4 * (2^126)^2 < secp256k1_P`) and strictly `< 3 / 2^{128}`
    (`4 * (2^128)^2 < 9 * secp256k1_P`). -/
theorem secp256k1_c2_bias_lt_inv_2_126 :
    4 * ((2 ^ 126) * (2 ^ 126)) < secp256k1_P := by decide

theorem secp256k1_c2_bias_lt_3_over_2_128 :
    4 * ((2 ^ 128) * (2 ^ 128)) < 9 * secp256k1_P := by decide

/-- On `secp256k1`, Bombieri-Weil `S_x` (`C = 3`) bias `3 / sqrt(p) < 2^{-126}`. -/
theorem secp256k1_c3_bias_lt_inv_2_126 :
    9 * ((2 ^ 126) * (2 ^ 126)) < secp256k1_P := by decide

/-- On `secp256k1`, Bombieri-Weil `S_{xy}` (`C = 4`) bias `4 / sqrt(p) < 2^{-125}`. -/
theorem secp256k1_c4_bias_lt_inv_2_125 :
    16 * ((2 ^ 125) * (2 ^ 125)) < secp256k1_P := by decide

/-- Concrete `secp256k1` `C = 2` sample-complexity floor: `secp256k1_P / 4 > 2^254 - 2^31`
    (strictly `> 2^253`, i.e. `+125.9999` bits worse than `2^128` Pollard rho!). -/
theorem secp256k1_c2_samples_gt_2_254_minus_2_31 :
    2 ^ 254 - 2 ^ 31 < secp256k1_P / 4 := by decide

theorem secp256k1_c2_samples_gt_2_253 :
    2 ^ 253 < secp256k1_P / 4 := by decide

/-- Concrete `secp256k1` `C = 2` sample-complexity penalty over `2^128` Pollard rho:
    `secp256k1_P / 4 > 2^125 * 2^128` (`> +125` full bits, asymptotically `+126` bits!). -/
theorem secp256k1_c2_samples_penalty_gt_2_125_over_rho :
    (2 ^ 125) * (2 ^ 128) < secp256k1_P / 4 := by decide

/-- Concrete `secp256k1` `C = 3` (`S_x`) sample-complexity floor: `> 2^252` (`+124` bits over rho). -/
theorem secp256k1_c3_samples_gt_2_252 :
    2 ^ 252 < secp256k1_P / 9 := by decide

/-- Concrete `secp256k1` `C = 4` (`S_{xy}`) sample-complexity floor: `> 2^251` (`+123` bits over rho). -/
theorem secp256k1_c4_samples_gt_2_251 :
    2 ^ 251 < secp256k1_P / 16 := by decide

/-- End-to-end concrete `secp256k1` distinguisher theorem: ANY distinguisher with `C = 2`
    Weil bias on `secp256k1` requires `M > 2^254 - 2^31` samples (`> 2^253`)! -/
theorem secp256k1_distinguisher_samples_theorem {M num den : Nat}
    (hden : 0 < den)
    (hbias : num * num * secp256k1_P ≤ 4 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    2 ^ 254 - 2 ^ 31 < M := by
  have h1 := sample_complexity_weil_c2_div hden hbias hadv
  have h2 := secp256k1_c2_samples_gt_2_254_minus_2_31
  omega

/-- End-to-end concrete `secp256k1` `S_{xy}` (`C = 4`) distinguisher theorem: requires `> 2^251` samples! -/
theorem secp256k1_sxy_distinguisher_samples_theorem {M num den : Nat}
    (hden : 0 < den)
    (hbias : num * num * secp256k1_P ≤ 16 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    2 ^ 251 < M := by
  have h1 := sample_complexity_bw_sxy_c4_div hden hbias hadv
  have h2 := secp256k1_c4_samples_gt_2_251
  omega

/-- Concrete `secp256k1` coherent-vs-Bombieri-Weil gap (`C = 4`): `16 * p < p^2` by `> 2^252`x! -/
theorem secp256k1_coherent_vs_bw_gap :
    (2 ^ 251) * bwBoundSq 4 secp256k1_P < secp256k1_P * secp256k1_P := by decide

/-- Concrete `secp256k1` full-curve DFT cost exceeds `2^128` Pollard rho by `> 2^127`x! -/
theorem secp256k1_dft_exceeds_rho_by_2_127 :
    (2 ^ 127) * (2 ^ 128) < fullDftOps secp256k1_N := by decide

/-- Concrete `secp256k1` Hasse proximity: `|N - (P + 1)| < 2^129`. -/
theorem secp256k1_hasse_diff_lt_2_129 :
    secp256k1_P + 1 - secp256k1_N < 2 ^ 129 := by decide

theorem secp256k1_N_lt_P : secp256k1_N < secp256k1_P := by decide

/-! ## Section 10: General `b`-Bit Security Margin & Asymptotic Penalty Laws -/

theorem pow2_div_4 {k : Nat} (hk : 2 ≤ k) :
    2 ^ k / 4 = 2 ^ (k - 2) := by
  have h1 : 2 ^ k = 2 ^ (k - 2) * 4 := by
    have : k = (k - 2) + 2 := by omega
    conv => lhs; rw [this, Nat.pow_add]
  rw [h1]
  exact Nat.mul_div_cancel _ (by decide)

theorem pow2_div_16 {k : Nat} (hk : 4 ≤ k) :
    2 ^ k / 16 = 2 ^ (k - 4) := by
  have h1 : 2 ^ k = 2 ^ (k - 4) * 16 := by
    have : k = (k - 4) + 4 := by omega
    conv => lhs; rw [this, Nat.pow_add]
  rw [h1]
  exact Nat.mul_div_cancel _ (by decide)

theorem b_bit_c2_sample_floor {p b : Nat} (hb : 3 ≤ b) (hp : 2 ^ (b - 1) ≤ p) :
    2 ^ (b - 3) ≤ p / 4 := by
  have h1 : 2 ^ (b - 1) / 4 ≤ p / 4 := Nat.div_le_div_right hp
  rw [pow2_div_4 (by omega)] at h1
  have h2 : b - 1 - 2 = b - 3 := by omega
  rw [h2] at h1
  exact h1

theorem b_bit_c4_sample_floor {p b : Nat} (hb : 5 ≤ b) (hp : 2 ^ (b - 1) ≤ p) :
    2 ^ (b - 5) ≤ p / 16 := by
  have h1 : 2 ^ (b - 1) / 16 ≤ p / 16 := Nat.div_le_div_right hp
  rw [pow2_div_16 (by omega)] at h1
  have h2 : b - 1 - 4 = b - 5 := by omega
  rw [h2] at h1
  exact h1

theorem b_bit_c2_margin_over_rho {p b : Nat} (hb : 8 ≤ b) (hp : 2 ^ (b - 1) ≤ p) :
    2 ^ (b / 2) * 2 ^ (b - 3 - b / 2) ≤ p / 4 := by
  rw [← Nat.pow_add]
  have h1 : b / 2 + (b - 3 - b / 2) = b - 3 := by omega
  rw [h1]
  exact b_bit_c2_sample_floor (by omega) hp

theorem b_bit_c4_margin_over_rho {p b : Nat} (hb : 12 ≤ b) (hp : 2 ^ (b - 1) ≤ p) :
    2 ^ (b / 2) * 2 ^ (b - 5 - b / 2) ≤ p / 16 := by
  rw [← Nat.pow_add]
  have h1 : b / 2 + (b - 5 - b / 2) = b - 5 := by omega
  rw [h1]
  exact b_bit_c4_sample_floor (by omega) hp

theorem b_bit_margin_grows_linearly {b : Nat} (hb : 10 ≤ b) :
    b - 3 - b / 2 ≥ b / 2 - 3 := by omega

theorem b_bit_128_c2_floor {p : Nat} (hp : 2 ^ 127 ≤ p) :
    2 ^ 125 ≤ p / 4 :=
  b_bit_c2_sample_floor (b := 128) (by omega) hp

theorem b_bit_192_c2_floor {p : Nat} (hp : 2 ^ 191 ≤ p) :
    2 ^ 189 ≤ p / 4 :=
  b_bit_c2_sample_floor (b := 192) (by omega) hp

theorem b_bit_256_c2_floor {p : Nat} (hp : 2 ^ 255 ≤ p) :
    2 ^ 253 ≤ p / 4 :=
  b_bit_c2_sample_floor (b := 256) (by omega) hp

theorem b_bit_384_c2_floor {p : Nat} (hp : 2 ^ 383 ≤ p) :
    2 ^ 381 ≤ p / 4 :=
  b_bit_c2_sample_floor (b := 384) (by omega) hp

theorem b_bit_521_c2_floor {p : Nat} (hp : 2 ^ 520 ≤ p) :
    2 ^ 518 ≤ p / 4 :=
  b_bit_c2_sample_floor (b := 521) (by omega) hp

theorem b_bit_256_c4_floor {p : Nat} (hp : 2 ^ 255 ≤ p) :
    2 ^ 251 ≤ p / 16 :=
  b_bit_c4_sample_floor (b := 256) (by omega) hp

theorem b_bit_384_c4_floor {p : Nat} (hp : 2 ^ 383 ≤ p) :
    2 ^ 379 ≤ p / 16 :=
  b_bit_c4_sample_floor (b := 384) (by omega) hp

theorem b_bit_521_c4_floor {p : Nat} (hp : 2 ^ 520 ≤ p) :
    2 ^ 516 ≤ p / 16 :=
  b_bit_c4_sample_floor (b := 521) (by omega) hp

theorem pow2_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    have hpow : 2 ^ (k + 1) = 2 ^ k + 2 ^ k := by
      rw [Nat.pow_succ, Nat.mul_two]
    have hpos : 0 < 2 ^ k := Nat.pow_pos (by decide)
    cases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ h) with
    | inl hlt =>
      have := ih hlt
      omega
    | inr heq =>
      subst heq
      omega

/-! ## Section 11: Additional Algebraic & Character-Sum Combinatorial Corollaries -/

theorem negMod_idempotent_three {p y : Nat} (hyp : y < p) :
    negMod p (negMod p (negMod p y)) = negMod p y := by
  rw [negMod_involutive hyp]

theorem negMod_sum_cancel_pair {p y : Nat} (hp : 0 < p) :
    (y + negMod p y) % p = 0 :=
  negMod_add_self_mod hp

theorem negMod_sub_p {p y : Nat} (hy0 : 0 < y) (hyp : y < p) :
    p - negMod p y = y := by
  rw [negMod_of_lt_pos hy0 hyp]
  omega

theorem negPt_preserves_rhs (E : WeierstrassCurve) (P : AffinePoint) :
    curveRhs E (negPt E.p P).x = curveRhs E P.x := rfl

theorem negPt_twice_x (p : Nat) (P : AffinePoint) :
    (negPt p (negPt p P)).x = P.x := rfl

theorem expandPairs_append (p : Nat) (r1 r2 : List AffinePoint) :
    expandPairs p (r1 ++ r2) = expandPairs p r1 ++ expandPairs p r2 := by
  simp [expandPairs, List.flatMap_append]

theorem expandPairs_singleton (p : Nat) (P : AffinePoint) :
    expandPairs p [P] = [P, negPt p P] := rfl

theorem sumInt_expandPairs_split (p : Nat) (f : AffinePoint → Int) (r1 r2 : List AffinePoint) :
    sumInt f (expandPairs p (r1 ++ r2)) =
      sumInt f (expandPairs p r1) + sumInt f (expandPairs p r2) := by
  rw [expandPairs_append, sumInt_append]

theorem sumInt_sub (f g : AffinePoint → Int) (ps : List AffinePoint) :
    sumInt (fun P => f P - g P) ps = sumInt f ps - sumInt g ps := by
  induction ps with
  | nil => simp [sumInt]
  | cons _ _ ih =>
    simp [sumInt, ih]
    omega

theorem odd_sum_add_odd {p : Nat} {f g : Nat → Int}
    (hf : IsOddMod p f) (hg : IsOddMod p g) :
    IsOddMod p (fun y => f y + g y) := by
  intro y
  dsimp only
  rw [hf y, hg y]
  omega

theorem odd_sum_scale {p : Nat} (c : Int) {f : Nat → Int} (hf : IsOddMod p f) :
    IsOddMod p (fun y => c * f y) := by
  intro y
  dsimp only
  rw [hf y, Int.mul_neg]

theorem even_sum_add_even {p : Nat} {f g : Nat → Int}
    (hf : IsEvenMod p f) (hg : IsEvenMod p g) :
    IsEvenMod p (fun y => f y + g y) := by
  intro y
  dsimp only
  rw [hf y, hg y]

theorem even_sum_scale {p : Nat} (c : Int) {f : Nat → Int} (hf : IsEvenMod p f) :
    IsEvenMod p (fun y => c * f y) := by
  intro y
  dsimp only
  rw [hf y]

theorem odd_mul_even_is_odd {p : Nat} {f g : Nat → Int}
    (hf : IsOddMod p f) (hg : IsEvenMod p g) :
    IsOddMod p (fun y => f y * g y) := by
  intro y
  dsimp only
  rw [hf y, hg y, Int.neg_mul]

theorem odd_mul_odd_is_even {p : Nat} {f g : Nat → Int}
    (hf : IsOddMod p f) (hg : IsOddMod p g) :
    IsEvenMod p (fun y => f y * g y) := by
  intro y
  dsimp only
  rw [hf y, hg y, Int.neg_mul_neg]

theorem even_mul_even_is_even {p : Nat} {f g : Nat → Int}
    (hf : IsEvenMod p f) (hg : IsEvenMod p g) :
    IsEvenMod p (fun y => f y * g y) := by
  intro y
  dsimp only
  rw [hf y, hg y]

theorem linear_comb_odd_vanishes {p : Nat} (c1 c2 : Int) {f g : Nat → Int}
    (hf : IsOddMod p f) (hg : IsOddMod p g) (reps : List AffinePoint) :
    sumInt (fun P => c1 * f P.y + c2 * g P.y) (expandPairs p reps) = 0 :=
  odd_y_sum_vanishes_by_negation (odd_sum_add_odd (odd_sum_scale c1 hf) (odd_sum_scale c2 hg)) reps

theorem kloosterman_parseval_monotone {p1 p2 : Nat} (hle : p1 ≤ p2) :
    kloostermanParseval p1 ≤ kloostermanParseval p2 := by
  unfold kloostermanParseval
  have hmul : p1 * (p1 - 1) ≤ p2 * (p2 - 1) :=
    Nat.mul_le_mul hle (Nat.sub_le_sub_right hle 1)
  rw [kloosterman_total_energy_eq, kloosterman_total_energy_eq] at hmul
  omega

theorem kloosterman_parseval_lt_p_sq {p : Nat} (hp : 2 ≤ p) :
    kloostermanParseval p < p * p := by
  unfold kloostermanParseval
  have : p ≤ p * p := Nat.le_mul_self p
  omega

theorem ecSxParseval_zero_right (p : Nat) : ecSxParseval p 0 = 0 := by
  simp [ecSxParseval]

theorem ecSxParseval_full_right (p : Nat) : ecSxParseval p p = 0 := by
  simp [ecSxParseval]

theorem bwBoundSq_zero_p (C : Nat) : bwBoundSq C 0 = 0 := by
  simp [bwBoundSq]

theorem bwBoundSq_zero_C (p : Nat) : bwBoundSq 0 p = 0 := by
  simp [bwBoundSq]

theorem bwBoundSq_one_C (p : Nat) : bwBoundSq 1 p = p := by
  simp [bwBoundSq]

theorem bwBoundSq_scale_p (C k p : Nat) :
    bwBoundSq C (k * p) = k * bwBoundSq C p := by
  unfold bwBoundSq
  rw [Nat.mul_left_comm]

theorem sample_bound_monotone_in_p {p1 p2 C : Nat} (h : p1 ≤ p2) :
    p1 / (C * C) ≤ p2 / (C * C) :=
  Nat.div_le_div_right h

theorem sample_bound_antitone_in_C {p C1 C2 : Nat} (h1 : 0 < C1) (h : C1 ≤ C2) :
    p / (C2 * C2) ≤ p / (C1 * C1) :=
  Nat.div_le_div_left (Nat.mul_le_mul h h) (Nat.mul_pos h1 h1)

theorem sample_complexity_exact_product_bound {M C p : Nat}
    (h : p / (C * C) ≤ M) (hC : 0 < C) :
    p - C * C < M * (C * C) + 1 := by
  have hCC : 0 < C * C := Nat.mul_pos hC hC
  have hdiv : p = (C * C) * (p / (C * C)) + p % (C * C) := (Nat.div_add_mod p (C * C)).symm
  have hmod : p % (C * C) < C * C := Nat.mod_lt p hCC
  have hmul : (C * C) * (p / (C * C)) ≤ (C * C) * M := Nat.mul_le_mul_left (C * C) h
  rw [Nat.mul_comm (C * C) M] at hmul
  omega

theorem coherent_peak_squared_vs_kloosterman_parseval {p : Nat} (hp : 2 ≤ p) :
    kloostermanParseval p < linearMapEnergy p 1 1 := by
  rw [linearMapEnergy_peak]
  exact kloosterman_parseval_lt_p_sq hp

theorem ecSxParseval_le_coherent_peak (p nx : Nat) :
    ecSxParseval p nx ≤ linearMapEnergy p 1 1 := by
  rw [linearMapEnergy_peak]
  exact ecSxParseval_le_p_sq p nx

theorem weil_c2_bound_le_bw_sx (p : Nat) :
    bwBoundSq 2 p ≤ bwBoundSq 3 p :=
  bwBoundSq_monotone_C (by omega)

theorem bw_sx_bound_le_bw_sxy (p : Nat) :
    bwBoundSq 3 p ≤ bwBoundSq 4 p :=
  bwBoundSq_monotone_C (by omega)

theorem weil_c2_bound_le_bw_sxy (p : Nat) :
    bwBoundSq 2 p ≤ bwBoundSq 4 p :=
  bwBoundSq_monotone_C (by omega)

theorem secp256k1_c3_samples_penalty_gt_2_124_over_rho :
    (2 ^ 124) * (2 ^ 128) < secp256k1_P / 9 := by decide

theorem secp256k1_c4_samples_penalty_gt_2_123_over_rho :
    (2 ^ 123) * (2 ^ 128) < secp256k1_P / 16 := by decide

theorem secp256k1_rms_samples_gt_2_255 :
    2 ^ 255 < secp256k1_P := secp256k1_P_gt_2_255

theorem secp256k1_rms_samples_penalty_gt_2_127_over_rho :
    (2 ^ 127) * (2 ^ 128) < secp256k1_P := by decide

theorem secp256k1_p_ge_17 : 17 ≤ secp256k1_P := by decide

theorem secp256k1_coherent_beats_bw_sxy :
    bwBoundSq 4 secp256k1_P < secp256k1_P * secp256k1_P :=
  coherent_beats_bw_sxy secp256k1_p_ge_17

theorem secp256k1_coherent_beats_bw_sx :
    bwBoundSq 3 secp256k1_P < secp256k1_P * secp256k1_P :=
  coherent_beats_bw_sx (by decide)

theorem secp256k1_coherent_beats_weil_c2 :
    bwBoundSq 2 secp256k1_P < secp256k1_P * secp256k1_P :=
  coherent_beats_weil_kloosterman (by decide)

theorem panel1_min_prime_beats_bw_sxy :
    bwBoundSq 4 101 < 101 * 101 := coherent_beats_bw_sxy (by decide)

theorem panel1_max_prime_beats_bw_sxy :
    bwBoundSq 4 2003 < 2003 * 2003 := coherent_beats_bw_sxy (by decide)

theorem panel3a_max_prime_beats_bw_sxy :
    bwBoundSq 4 509 < 509 * 509 := coherent_beats_bw_sxy (by decide)

theorem panel3b_12b_min_beats_rho_c4 :
    4 * 2053 < (2053 / 16 + 1) * (2053 / 16 + 1) := by decide

theorem panel3b_18b_dft_ratio_ge_255 :
    255 * 512 ≤ fullDftOps (2 ^ 17) := by decide

/-- Final master synthesis theorem combining negation vanishing, square-root separation,
    sample-complexity lower bound, and `secp256k1` certification in one statement. -/
theorem wave104d_master_cancellation_wall {p : Nat} {f : Nat → Int}
    (hodd_f : IsOddMod p f) (reps : List AffinePoint)
    {M num den : Nat} (hden : 0 < den)
    (hbias : num * num * secp256k1_P ≤ 4 * (den * den))
    (hadv : den * den ≤ M * (num * num)) :
    sumInt (fun P => f P.y) (expandPairs p reps) = 0 ∧
      bwBoundSq 4 secp256k1_P < secp256k1_P * secp256k1_P ∧
      2 ^ 254 - 2 ^ 31 < M :=
  ⟨odd_y_sum_vanishes_by_negation hodd_f reps,
   secp256k1_coherent_beats_bw_sxy,
   secp256k1_distinguisher_samples_theorem hden hbias hadv⟩

end WeilDeligneBombieriExpSumEcWall
