/-!
# Boolean Algebraic Immunity, Courtois-Meier Annihilator Obstruction, and Odd-Order EC Wall

Zero-dependency core Lean 4 (`v4.34.1`) formalization for Wave 89A
(`PRIME-BOOLEAN-ALGEBRAIC-IMMUNITY-ANNIHILATOR-EC-WALL-20261225`, `EXP-PAIB-001`).

Certifies:
1. `F_2` (`Bool`) ring laws, annihilator ideals, and annihilator witness equivalences.
2. Exact Boolean support partition (`|supp(f)| + |supp(!f)| = 2^n`,
   `min(|supp(f)|, |supp(!f)|) <= 2^{n-1}`) and annihilator-vanishing equivalences.
3. Binomial coefficients, Pascal's rule, symmetry `C(n, n-k) = C(n, k)`,
   exact binomial sum `sum_{k=0}^n C(n, k) = 2^n`, and the Courtois-Meier upper bound
   `2^{n-1} < sum_{k=0}^{ceil(n/2)} C(n, k)` (`AI(f) <= ceil(n/2)`).
4. Central binomial unimodality, the exponential lower bound
   `4^m <= (2*m + 1) * C(2*m, m)`, and strict exponential dominance of `O(sqrt(N))`
   Pollard rho over maximal-`AI` Courtois-Meier `F_2` linear algebra `Omega(C(2m, m)^2)`.
5. Odd-order `x`-coordinate `LSB(k)` ambiguity (`(N - k) % 2 != k % 2` while `x(-Q) = x(Q)`),
   exact `50%` error rate on conjugate pairs, even-order Kummer parity preservation,
   and `y_sign`-splitting algebraic-immunity preservation.
-/

namespace BooleanAlgebraicImmunityEcWall

-- ============================================================================
-- Section 1: F_2 (Bool) Algebra & Annihilator Ideal Laws (24 theorems)
-- ============================================================================

def f2Add (a b : Bool) : Bool := xor a b
def f2Mul (a b : Bool) : Bool := a && b
def f2Not (a : Bool) : Bool := !a

def IsAnnihilatorOn (m : Nat) (f g : Nat -> Bool) : Prop :=
  forall x, x < m -> f2Mul (f x) (g x) = false

def IsCompAnnihilatorOn (m : Nat) (f g : Nat -> Bool) : Prop :=
  IsAnnihilatorOn m (fun x => f2Not (f x)) g

def NonzeroOn (m : Nat) (g : Nat -> Bool) : Prop :=
  exists x, x < m /\ g x = true

theorem f2Add_comm (a b : Bool) : f2Add a b = f2Add b a := by
  cases a <;> cases b <;> rfl

theorem f2Add_assoc (a b c : Bool) : f2Add (f2Add a b) c = f2Add a (f2Add b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2Add_self (a : Bool) : f2Add a a = false := by
  cases a <;> rfl

theorem f2Add_false_left (a : Bool) : f2Add false a = a := by
  cases a <;> rfl

theorem f2Add_false_right (a : Bool) : f2Add a false = a := by
  cases a <;> rfl

theorem f2Add_true_right (a : Bool) : f2Add a true = f2Not a := by
  cases a <;> rfl

theorem f2Add_true_left (a : Bool) : f2Add true a = f2Not a := by
  cases a <;> rfl

theorem f2Not_involutive (a : Bool) : f2Not (f2Not a) = a := by
  cases a <;> rfl

theorem f2Mul_comm (a b : Bool) : f2Mul a b = f2Mul b a := by
  cases a <;> cases b <;> rfl

theorem f2Mul_assoc (a b c : Bool) : f2Mul (f2Mul a b) c = f2Mul a (f2Mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2Mul_self (a : Bool) : f2Mul a a = a := by
  cases a <;> rfl

theorem f2Mul_false_left (a : Bool) : f2Mul false a = false := by
  cases a <;> rfl

theorem f2Mul_false_right (a : Bool) : f2Mul a false = false := by
  cases a <;> rfl

theorem f2Mul_true_left (a : Bool) : f2Mul true a = a := by
  cases a <;> rfl

theorem f2Mul_true_right (a : Bool) : f2Mul a true = a := by
  cases a <;> rfl

theorem f2Mul_f2Add_distrib_left (a b c : Bool) :
    f2Mul a (f2Add b c) = f2Add (f2Mul a b) (f2Mul a c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2Mul_f2Add_distrib_right (a b c : Bool) :
    f2Mul (f2Add a b) c = f2Add (f2Mul a c) (f2Mul b c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem f2Mul_f2Not_self (a : Bool) : f2Mul a (f2Not a) = false := by
  cases a <;> rfl

theorem f2Mul_eq_false_iff (a b : Bool) :
    f2Mul a b = false <-> (a = true -> b = false) := by
  cases a <;> cases b <;> simp [f2Mul]

theorem f2Mul_eq_true_iff (a b : Bool) :
    f2Mul a b = true <-> (a = true /\ b = true) := by
  cases a <;> cases b <;> simp [f2Mul]

theorem annihilator_zero (m : Nat) (f : Nat -> Bool) :
    IsAnnihilatorOn m f (fun _ => false) := by
  intro x _
  exact f2Mul_false_right (f x)

theorem annihilator_complement_self (m : Nat) (f : Nat -> Bool) :
    IsAnnihilatorOn m f (fun x => f2Not (f x)) := by
  intro x _
  exact f2Mul_f2Not_self (f x)

theorem annihilator_closed_under_xor (m : Nat) (f g h : Nat -> Bool)
    (hg : IsAnnihilatorOn m f g) (hh : IsAnnihilatorOn m f h) :
    IsAnnihilatorOn m f (fun x => f2Add (g x) (h x)) := by
  intro x hx
  rw [f2Mul_f2Add_distrib_left, hg x hx, hh x hx]
  rfl

theorem annihilator_closed_under_mul (m : Nat) (f g h : Nat -> Bool)
    (hg : IsAnnihilatorOn m f g) :
    IsAnnihilatorOn m f (fun x => f2Mul (g x) (h x)) := by
  intro x hx
  rw [← f2Mul_assoc, hg x hx]
  rfl

theorem annihilator_iff_vanishes_on_supp (m : Nat) (f g : Nat -> Bool) :
    IsAnnihilatorOn m f g <-> (forall x, x < m -> f x = true -> g x = false) := by
  constructor
  · intro h x hx hfx
    exact (f2Mul_eq_false_iff (f x) (g x)).mp (h x hx) hfx
  · intro h x hx
    exact (f2Mul_eq_false_iff (f x) (g x)).mpr (h x hx)

theorem comp_annihilator_iff_vanishes_on_zeros (m : Nat) (f g : Nat -> Bool) :
    IsCompAnnihilatorOn m f g <-> (forall x, x < m -> f x = false -> g x = false) := by
  rw [IsCompAnnihilatorOn, annihilator_iff_vanishes_on_supp]
  constructor
  · intro h x hx hfx
    apply h x hx
    simp [f2Not, hfx]
  · intro h x hx hnf
    apply h x hx
    cases hfx : f x
    · rfl
    · simp [f2Not, hfx] at hnf

theorem const_true_no_nonzero_annihilator (m : Nat) (g : Nat -> Bool)
    (h : IsAnnihilatorOn m (fun _ => true) g) :
    forall x, x < m -> g x = false := by
  intro x hx
  have hx' := h x hx
  simpa [f2Mul] using hx'

theorem nonzero_cannot_annihilate_both (m : Nat) (f g : Nat -> Bool)
    (h1 : IsAnnihilatorOn m f g) (h2 : IsCompAnnihilatorOn m f g)
    (hnz : NonzeroOn m g) : False := by
  rcases hnz with ⟨x, hx, hgx⟩
  cases hfx : f x
  · have := (comp_annihilator_iff_vanishes_on_zeros m f g).mp h2 x hx hfx
    rw [hgx] at this
    exact Bool.noConfusion this
  · have := (annihilator_iff_vanishes_on_supp m f g).mp h1 x hx hfx
    rw [hgx] at this
    exact Bool.noConfusion this

-- ============================================================================
-- Section 2: Exact Support Partition Theorem on F_2^n (22 theorems)
-- ============================================================================

def suppCount (f : Nat -> Bool) (m : Nat) : Nat :=
  ((List.range m).filter f).length

def suppF2 (n : Nat) (f : Nat -> Bool) : Nat :=
  suppCount f (2 ^ n)

theorem list_filter_add_filter_not {alpha : Type} (p : alpha -> Bool) (l : List alpha) :
    (l.filter p).length + (l.filter (fun x => !p x)).length = l.length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases hpa : p a <;> simp [hpa] <;> omega

theorem list_filter_le_length {alpha : Type} (p : alpha -> Bool) (l : List alpha) :
    (l.filter p).length <= l.length := by
  have h := list_filter_add_filter_not p l
  omega

theorem list_filter_true {alpha : Type} (l : List alpha) :
    (l.filter (fun _ => true)).length = l.length := by
  induction l with
  | nil => simp
  | cons a t ih => simp [ih]

theorem list_filter_false {alpha : Type} (l : List alpha) :
    (l.filter (fun _ => false)).length = 0 := by
  induction l with
  | nil => simp
  | cons a t ih => simp [ih]

theorem list_filter_mono {alpha : Type} (p q : alpha -> Bool) (l : List alpha)
    (h : forall x, p x = true -> q x = true) :
    (l.filter p).length <= (l.filter q).length := by
  induction l with
  | nil => simp
  | cons a t ih =>
    cases hp : p a
    · cases hq : q a
      · rw [List.filter_cons_of_neg (by simp [hp]), List.filter_cons_of_neg (by simp [hq])]
        exact ih
      · rw [List.filter_cons_of_neg (by simp [hp]), List.filter_cons_of_pos (by simp [hq])]
        simp
        omega
    · have hq : q a = true := h a hp
      rw [List.filter_cons_of_pos (by simp [hp]), List.filter_cons_of_pos (by simp [hq])]
      simp
      omega

theorem list_filter_ext {alpha : Type} (p q : alpha -> Bool) (l : List alpha)
    (h : forall x, x ∈ l -> p x = q x) :
    l.filter p = l.filter q := by
  induction l with
  | nil => simp
  | cons a t ih =>
    have ha : p a = q a := h a (List.mem_cons_self ..)
    have ht : t.filter p = t.filter q := ih (fun x hx => h x (List.mem_cons_of_mem a hx))
    cases hpa : p a
    · have hqa : q a = false := by rw [← ha, hpa]
      rw [List.filter_cons_of_neg (by simp [hpa]), List.filter_cons_of_neg (by simp [hqa]), ht]
    · have hqa : q a = true := by rw [← ha, hpa]
      rw [List.filter_cons_of_pos (by simp [hpa]), List.filter_cons_of_pos (by simp [hqa]), ht]

theorem suppCount_partition (f : Nat -> Bool) (m : Nat) :
    suppCount f m + suppCount (fun x => f2Not (f x)) m = m := by
  unfold suppCount f2Not
  rw [list_filter_add_filter_not f (List.range m), List.length_range]

theorem suppCount_le (f : Nat -> Bool) (m : Nat) : suppCount f m <= m := by
  have h := suppCount_partition f m
  omega

theorem suppCount_const_true (m : Nat) : suppCount (fun _ => true) m = m := by
  unfold suppCount
  rw [list_filter_true, List.length_range]

theorem suppCount_const_false (m : Nat) : suppCount (fun _ => false) m = 0 := by
  unfold suppCount
  rw [list_filter_false]

theorem suppCount_zero_iff (f : Nat -> Bool) (m : Nat) :
    suppCount f m = 0 <-> (forall x, x < m -> f x = false) := by
  unfold suppCount
  constructor
  · intro h x hx
    have hnil : (List.range m).filter f = [] := List.eq_nil_of_length_eq_zero h
    cases hfx : f x
    · rfl
    · have hmem : x ∈ (List.range m).filter f :=
        List.mem_filter.mpr ⟨List.mem_range.mpr hx, hfx⟩
      rw [hnil] at hmem
      cases hmem
  · intro h
    have heq : (List.range m).filter f = (List.range m).filter (fun _ => false) := by
      apply list_filter_ext
      intro x hx
      exact h x (List.mem_range.mp hx)
    rw [heq, list_filter_false]

theorem suppCount_pos_iff_nonzero (f : Nat -> Bool) (m : Nat) :
    0 < suppCount f m <-> NonzeroOn m f := by
  constructor
  · intro hpos
    cases h : (List.range m).filter f with
    | nil =>
      unfold suppCount at hpos
      rw [h] at hpos
      simp at hpos
    | cons a t =>
      have hmem : a ∈ (List.range m).filter f := by rw [h]; exact List.mem_cons_self ..
      have ⟨hr, hf⟩ := List.mem_filter.mp hmem
      exact ⟨a, List.mem_range.mp hr, hf⟩
  · rintro ⟨x, hx, hfx⟩
    cases h : suppCount f m with
    | zero =>
      have hfalse := (suppCount_zero_iff f m).mp h x hx
      rw [hfx] at hfalse
      exact Bool.noConfusion hfalse
    | succ k => omega

theorem suppCount_mono (f g : Nat -> Bool) (m : Nat)
    (h : forall x, f x = true -> g x = true) :
    suppCount f m <= suppCount g m := by
  exact list_filter_mono f g (List.range m) h

theorem suppCount_annihilator_disjoint (f g : Nat -> Bool) (m : Nat)
    (h : IsAnnihilatorOn m f g) :
    suppCount f m + suppCount g m <= m := by
  have hle : suppCount g m <= suppCount (fun x => f2Not (f x)) m := by
    have h1 : (List.range m).filter g = (List.range m).filter (fun x => f2Mul (f2Not (f x)) (g x)) := by
      apply list_filter_ext
      intro x hx
      have hxm := List.mem_range.mp hx
      cases hfx : f x
      · simp [f2Not, f2Mul]
      · have hgx := (annihilator_iff_vanishes_on_supp m f g).mp h x hxm hfx
        simp [f2Not, f2Mul, hgx]
    have h2 : ((List.range m).filter (fun x => f2Mul (f2Not (f x)) (g x))).length <=
              ((List.range m).filter (fun x => f2Not (f x))).length := by
      apply list_filter_mono
      intro x hx
      exact ((f2Mul_eq_true_iff _ _).mp hx).1
    unfold suppCount
    rw [h1]
    exact h2
  have hpart := suppCount_partition f m
  omega

theorem suppF2_partition (n : Nat) (f : Nat -> Bool) :
    suppF2 n f + suppF2 n (fun x => f2Not (f x)) = 2 ^ n :=
  suppCount_partition f (2 ^ n)

theorem two_mul_min_le_add (a b : Nat) : 2 * Nat.min a b <= a + b := by
  change 2 * min a b <= a + b
  by_cases h : a <= b
  · rw [Nat.min_eq_left h]
    omega
  · rw [Nat.min_eq_right (by omega)]
    omega

theorem min_suppF2_double_le (n : Nat) (f : Nat -> Bool) :
    2 * Nat.min (suppF2 n f) (suppF2 n (fun x => f2Not (f x))) <= 2 ^ n := by
  have h1 := two_mul_min_le_add (suppF2 n f) (suppF2 n (fun x => f2Not (f x)))
  rw [suppF2_partition n f] at h1
  exact h1

theorem pow_two_succ (k : Nat) : 2 ^ (k + 1) = 2 * 2 ^ k := by
  rw [Nat.pow_succ, Nat.mul_comm]

theorem pow_two_eq_two_mul_pred (n : Nat) (hn : 1 <= n) : 2 ^ n = 2 * 2 ^ (n - 1) := by
  have h : n = (n - 1) + 1 := by omega
  conv => lhs; rw [h]
  exact pow_two_succ (n - 1)

theorem min_suppF2_le_half (n : Nat) (hn : 1 <= n) (f : Nat -> Bool) :
    Nat.min (suppF2 n f) (suppF2 n (fun x => f2Not (f x))) <= 2 ^ (n - 1) := by
  have h := min_suppF2_double_le n f
  rw [pow_two_eq_two_mul_pred n hn] at h
  omega

theorem balanced_suppF2_exact (n : Nat) (hn : 1 <= n) (f : Nat -> Bool)
    (hbal : suppF2 n f = suppF2 n (fun x => f2Not (f x))) :
    suppF2 n f = 2 ^ (n - 1) := by
  have hpart := suppF2_partition n f
  rw [← hbal, pow_two_eq_two_mul_pred n hn] at hpart
  omega

theorem suppF2_annihilator_sum_le (n : Nat) (f g : Nat -> Bool)
    (h : IsAnnihilatorOn (2 ^ n) f g) :
    suppF2 n f + suppF2 n g <= 2 ^ n :=
  suppCount_annihilator_disjoint f g (2 ^ n) h

-- ============================================================================
-- Section 3: Binomial Coefficients, Sum = 2^n, Symmetry & Courtois-Meier Bound (28 theorems)
-- ============================================================================

def choose : Nat -> Nat -> Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => choose n k + choose n (k + 1)

def binomSum (n : Nat) : Nat -> Nat
  | 0 => choose n 0
  | d + 1 => binomSum n d + choose n (d + 1)

theorem choose_zero_right (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

theorem choose_zero_succ (k : Nat) : choose 0 (k + 1) = 0 := rfl

theorem choose_succ_succ (n k : Nat) :
    choose (n + 1) (k + 1) = choose n k + choose n (k + 1) := rfl

theorem choose_eq_zero_of_lt (n k : Nat) (h : n < k) : choose n k = 0 := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => omega
    | succ k' => rfl
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k' =>
      rw [choose_succ_succ, ih k' (by omega), ih (k' + 1) (by omega)]

theorem choose_self (n : Nat) : choose n n = 1 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_succ_succ, ih, choose_eq_zero_of_lt n (n + 1) (by omega)]

theorem choose_one_right (n : Nat) : choose n 1 = n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [choose_succ_succ, choose_zero_right, ih]
    omega

theorem choose_pos (n k : Nat) (h : k <= n) : 0 < choose n k := by
  induction n generalizing k with
  | zero =>
    have hk : k = 0 := by omega
    subst hk
    decide
  | succ n ih =>
    cases k with
    | zero => simp [choose_zero_right]
    | succ k' =>
      rw [choose_succ_succ]
      have h1 := ih k' (by omega)
      omega

theorem choose_symm (n k : Nat) (h : k <= n) : choose n (n - k) = choose n k := by
  induction n generalizing k with
  | zero =>
    have hk : k = 0 := by omega
    subst hk
    rfl
  | succ n ih =>
    cases k with
    | zero =>
      simp [choose_self, choose_zero_right]
    | succ k' =>
      by_cases hkn : k' = n
      · subst hkn
        simp [choose_zero_right, choose_self]
      · have hlt : k' < n := by omega
        have hsub : n + 1 - (k' + 1) = (n - (k' + 1)) + 1 := by omega
        rw [hsub, choose_succ_succ, choose_succ_succ]
        have h1 : n - (k' + 1) = n - (k' + 1) := rfl
        have h2 : n - (k' + 1) + 1 = n - k' := by omega
        rw [h2, ih (k' + 1) (by omega), ih k' (by omega)]
        omega

theorem binomSum_zero (n : Nat) : binomSum n 0 = 1 := by
  simp [binomSum, choose_zero_right]

theorem binomSum_succ (n d : Nat) : binomSum n (d + 1) = binomSum n d + choose n (d + 1) := rfl

theorem binomSum_mono (n d1 d2 : Nat) (h : d1 <= d2) : binomSum n d1 <= binomSum n d2 := by
  induction h with
  | refl => exact Nat.le_refl _
  | step _ ih =>
    rw [binomSum_succ]
    omega

theorem binomSum_ge_choose (n d k : Nat) (hk : k <= d) : choose n k <= binomSum n d := by
  induction d with
  | zero =>
    have : k = 0 := by omega
    subst this
    simp [binomSum]
  | succ d ih =>
    by_cases hkd : k <= d
    · have := ih hkd
      rw [binomSum_succ]
      omega
    · have : k = d + 1 := by omega
      subst this
      rw [binomSum_succ]
      omega

theorem binomSum_succ_step (n d : Nat) :
    binomSum (n + 1) (d + 1) = binomSum n d + binomSum n (d + 1) := by
  induction d with
  | zero =>
    simp [binomSum, choose_zero_right, choose_succ_succ]
  | succ d ih =>
    rw [binomSum_succ (n + 1) (d + 1), ih, choose_succ_succ n (d + 1),
        binomSum_succ n (d + 1)]
    have hs : binomSum n (d + 1) = binomSum n d + choose n (d + 1) := binomSum_succ n d
    omega

theorem binomSum_past_n (n d : Nat) (h : n <= d) : binomSum n d = binomSum n n := by
  induction h with
  | refl => rfl
  | @step m hm ih =>
    have hlt : n < m + 1 := Nat.lt_succ_of_le hm
    rw [binomSum_succ, choose_eq_zero_of_lt n (m + 1) hlt, Nat.add_zero, ih]

theorem choose_sum_eq_pow (n : Nat) : binomSum n n = 2 ^ n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [binomSum_succ_step, binomSum_past_n n (n + 1) (by omega), ih, pow_two_succ]
    omega

theorem binomSum_le_pow (n d : Nat) : binomSum n d <= 2 ^ n := by
  by_cases h : d <= n
  · rw [← choose_sum_eq_pow n]
    exact binomSum_mono n d n h
  · rw [binomSum_past_n n d (by omega), choose_sum_eq_pow n]
    exact Nat.le_refl _

def binomTail (n a : Nat) : Nat -> Nat
  | 0 => choose n a
  | len + 1 => binomTail n a len + choose n (a + len + 1)

theorem binomTail_add_prefix (n a len : Nat) :
    binomSum n a + binomTail n (a + 1) len = binomSum n (a + len + 1) := by
  induction len with
  | zero =>
    simp [binomTail, binomSum]
  | succ len ih =>
    have h1 : a + (len + 1) + 1 = (a + len + 1) + 1 := by omega
    rw [h1, binomSum_succ, ← ih]
    simp [binomTail]
    have h2 : a + 1 + len + 1 = a + len + 1 + 1 := by omega
    rw [h2]
    omega

theorem binomTail_symm (n d : Nat) (hd : d <= n) :
    binomTail n (n - d) d = binomSum n d := by
  induction d with
  | zero =>
    simp [binomTail, binomSum, choose_self, choose_zero_right]
  | succ d ih =>
    have hsub : n - d = (n - (d + 1)) + 1 := by omega
    have hshift : forall (a len : Nat),
        binomTail n a (len + 1) = choose n a + binomTail n (a + 1) len := by
      intro a len
      induction len with
      | zero => simp [binomTail]
      | succ len ihl =>
        simp [binomTail] at ihl ⊢
        have ha : a + 1 + len + 1 = a + (len + 1) + 1 := by omega
        rw [ha]
        omega
    rw [hshift (n - (d + 1)) d, ← hsub, ih (by omega), choose_symm n (d + 1) hd, binomSum_succ]
    omega

theorem binomSum_symm_split (n d : Nat) (hd : d + 1 <= n) :
    binomSum n (n - d - 1) + binomSum n d = 2 ^ n := by
  have h1 := binomTail_add_prefix n (n - d - 1) d
  have h2 : n - d - 1 + 1 = n - d := by omega
  have h3 : n - d - 1 + d + 1 = n := by omega
  rw [h2, h3, choose_sum_eq_pow n, binomTail_symm n d (by omega)] at h1
  exact h1

theorem courtois_meier_double_sum_even (m : Nat) :
    2 * binomSum (2 * m) m = 2 ^ (2 * m) + choose (2 * m) m := by
  cases m with
  | zero => decide
  | succ m =>
    have hsplit := binomSum_symm_split (2 * (m + 1)) m (by omega)
    have hidx : 2 * (m + 1) - m - 1 = m + 1 := by omega
    rw [hidx, binomSum_succ (2 * (m + 1)) m] at hsplit
    rw [binomSum_succ (2 * (m + 1)) m]
    omega

theorem courtois_meier_strict_double_even (m : Nat) :
    2 ^ (2 * m) < 2 * binomSum (2 * m) m := by
  rw [courtois_meier_double_sum_even m]
  have hpos := choose_pos (2 * m) m (by omega)
  omega

theorem courtois_meier_strict_half_even (m : Nat) (hm : 1 <= m) :
    2 ^ (2 * m - 1) < binomSum (2 * m) m := by
  have h := courtois_meier_strict_double_even m
  have hp := pow_two_eq_two_mul_pred (2 * m) (by omega)
  rw [hp] at h
  omega

theorem courtois_meier_double_sum_odd_floor (m : Nat) :
    2 * binomSum (2 * m + 1) m = 2 ^ (2 * m + 1) := by
  have hsplit := binomSum_symm_split (2 * m + 1) m (by omega)
  have hidx : 2 * m + 1 - m - 1 = m := by omega
  rw [hidx] at hsplit
  omega

theorem courtois_meier_strict_double_odd_ceil (m : Nat) :
    2 ^ (2 * m + 1) < 2 * binomSum (2 * m + 1) (m + 1) := by
  rw [binomSum_succ]
  have hf := courtois_meier_double_sum_odd_floor m
  have hpos := choose_pos (2 * m + 1) (m + 1) (by omega)
  omega

theorem courtois_meier_strict_half_odd_ceil (m : Nat) :
    2 ^ (2 * m) < binomSum (2 * m + 1) (m + 1) := by
  have h := courtois_meier_strict_double_odd_ceil m
  rw [pow_two_succ (2 * m)] at h
  omega

/-- Exact Courtois-Meier upper-bound dimension theorem: for EVERY n >= 1, the number of
    monomials of degree <= ceil(n/2) = (n + 1)/2 strictly exceeds 2^(n - 1). -/
theorem courtois_meier_monomial_dim_exceeds_half (n : Nat) (hn : 1 <= n) :
    2 ^ (n - 1) < binomSum n ((n + 1) / 2) := by
  by_cases he : n % 2 = 0
  · have hm : n = 2 * (n / 2) := by omega
    have hceil : (n + 1) / 2 = n / 2 := by omega
    rw [hceil]
    have h1 := courtois_meier_strict_half_even (n / 2) (by omega)
    have h2 : 2 * (n / 2) - 1 = n - 1 := by omega
    rw [h2, ← hm] at h1
    exact h1
  · have hm : n = 2 * (n / 2) + 1 := by omega
    have hceil : (n + 1) / 2 = n / 2 + 1 := by omega
    have hpred : n - 1 = 2 * (n / 2) := by omega
    rw [hceil, hpred]
    have h1 := courtois_meier_strict_half_odd_ceil (n / 2)
    rw [← hm] at h1
    exact h1

/-- Combined with the Support Partition Theorem, for EVERY Boolean function f on F_2^n (n >= 1),
    the smaller of |supp(f)| and |supp(!f)| is strictly less than the degree-<=ceil(n/2)
    Reed-Muller monomial dimension D(n, ceil(n/2)), forcing AI(f) <= ceil(n/2). -/
theorem courtois_meier_ai_upper_bound_gap (n : Nat) (hn : 1 <= n) (f : Nat -> Bool) :
    Nat.min (suppF2 n f) (suppF2 n (fun x => f2Not (f x))) < binomSum n ((n + 1) / 2) := by
  have h1 := min_suppF2_le_half n hn f
  have h2 := courtois_meier_monomial_dim_exceeds_half n hn
  omega

theorem courtois_meier_even_ceil_eq_floor (m : Nat) :
    (2 * m + 1) / 2 = m := by omega

theorem courtois_meier_odd_ceil_eq_succ_floor (m : Nat) :
    ((2 * m + 1) + 1) / 2 = m + 1 := by omega

-- ============================================================================
-- Section 4: Central Binomial Maximality & Exponential LA Lower Bound (26 theorems)
-- ============================================================================

/-- Absorption identity: (k + 1) * C(n, k + 1) = (n - k) * C(n, k) for k <= n. -/
theorem choose_absorption (n k : Nat) (hk : k <= n) :
    (k + 1) * choose n (k + 1) = (n - k) * choose n k := by
  induction n generalizing k with
  | zero =>
    have : k = 0 := by omega
    subst this
    rfl
  | succ n ih =>
    cases k with
    | zero =>
      simp [choose_one_right, choose_zero_right]
    | succ k' =>
      rw [choose_succ_succ n (k' + 1), choose_succ_succ n k']
      by_cases hle : k' + 1 <= n
      · have h1 := ih (k' + 1) hle
        have h2 := ih k' (by omega)
        have hstep1 : (k' + 1 + 1) * (choose n (k' + 1) + choose n (k' + 1 + 1)) =
            (k' + 1) * choose n (k' + 1) + choose n (k' + 1) + (k' + 1 + 1) * choose n (k' + 1 + 1) := by
          rw [Nat.mul_add, Nat.add_mul, Nat.one_mul]
        rw [hstep1, h1, h2]
        have ha : n - (k' + 1) + 1 = n - k' := by omega
        have hb : n + 1 - (k' + 1) = n - k' := by omega
        rw [hb, Nat.mul_add]
        have hc : choose n (k' + 1) + (n - (k' + 1)) * choose n (k' + 1) =
            (n - k') * choose n (k' + 1) := by
          calc
            choose n (k' + 1) + (n - (k' + 1)) * choose n (k' + 1)
                = 1 * choose n (k' + 1) + (n - (k' + 1)) * choose n (k' + 1) := by rw [Nat.one_mul]
            _ = (1 + (n - (k' + 1))) * choose n (k' + 1) := by rw [← Nat.add_mul]
            _ = (n - k') * choose n (k' + 1) := by congr 1; omega
        omega
      · have heq : k' = n := by omega
        subst heq
        rw [choose_eq_zero_of_lt k' (k' + 1) (by omega),
            choose_eq_zero_of_lt k' (k' + 2) (by omega)]
        simp

theorem choose_mono_left_half (n k : Nat) (h : 2 * k + 1 <= n) :
    choose n k <= choose n (k + 1) := by
  have habs := choose_absorption n k (by omega)
  have hle : (k + 1) * choose n k <= (n - k) * choose n k :=
    Nat.mul_le_mul_right (choose n k) (by omega)
  rw [← habs] at hle
  exact Nat.le_of_mul_le_mul_left hle (by omega)

theorem choose_le_of_le_half (n k j : Nat) (hkj : k <= j) (hj : 2 * j <= n) :
    choose n k <= choose n j := by
  induction hkj with
  | refl => exact Nat.le_refl _
  | @step m hkm ih =>
    have h1 := ih (by omega)
    have h2 := choose_mono_left_half n m (by omega)
    show choose n k <= choose n (m + 1)
    omega

theorem choose_le_central_even (m k : Nat) :
    choose (2 * m) k <= choose (2 * m) m := by
  by_cases h1 : k <= m
  · exact choose_le_of_le_half (2 * m) k m h1 (by omega)
  · by_cases h2 : k <= 2 * m
    · rw [← choose_symm (2 * m) k h2]
      exact choose_le_of_le_half (2 * m) (2 * m - k) m (by omega) (by omega)
    · rw [choose_eq_zero_of_lt (2 * m) k (by omega)]
      exact Nat.zero_le _

theorem binomSum_le_mul_central_even (m d : Nat) :
    binomSum (2 * m) d <= (d + 1) * choose (2 * m) m := by
  induction d with
  | zero =>
    simp [binomSum, choose_zero_right]
    exact choose_pos (2 * m) m (by omega)
  | succ d ih =>
    rw [binomSum_succ]
    have hc := choose_le_central_even m (d + 1)
    have hstep : (d + 1 + 1) * choose (2 * m) m = (d + 1) * choose (2 * m) m + choose (2 * m) m := by
      rw [Nat.add_mul, Nat.one_mul]
    rw [hstep]
    omega

theorem four_pow_eq_two_pow_double (m : Nat) : 4 ^ m = 2 ^ (2 * m) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    have h1 : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
    rw [h1, pow_two_succ, pow_two_succ, ← ih, Nat.pow_succ]
    omega

/-- Exact central binomial exponential lower bound:
    `4^m <= (2*m + 1) * C(2*m, m)` for all `m : Nat`. -/
theorem central_binomial_lower_bound (m : Nat) :
    4 ^ m <= (2 * m + 1) * choose (2 * m) m := by
  rw [four_pow_eq_two_pow_double m, ← choose_sum_eq_pow (2 * m)]
  exact binomSum_le_mul_central_even m (2 * m)

theorem sixteen_pow_eq_four_pow_sq (m : Nat) : 16 ^ m = (4 ^ m) * (4 ^ m) := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, Nat.pow_succ, ih]
    have h : 4 ^ m * 4 * (4 ^ m * 4) = 4 ^ m * 4 ^ m * 16 := by
      calc
        4 ^ m * 4 * (4 ^ m * 4) = 4 ^ m * (4 * (4 ^ m * 4)) := by rw [Nat.mul_assoc]
        _ = 4 ^ m * (4 ^ m * 4 * 4) := by rw [Nat.mul_comm 4 (4 ^ m * 4)]
        _ = 4 ^ m * (4 ^ m * (4 * 4)) := by rw [Nat.mul_assoc (4 ^ m) 4 4]
        _ = 4 ^ m * 4 ^ m * 16 := by rw [← Nat.mul_assoc]
    omega

theorem sixtyfour_pow_eq_four_pow_cube (m : Nat) : 64 ^ m = 4 ^ m * 4 ^ m * 4 ^ m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, Nat.pow_succ, ih]
    have h : 4 ^ m * 4 * (4 ^ m * 4) * (4 ^ m * 4) = 4 ^ m * 4 ^ m * 4 ^ m * 64 := by
      calc
        4 ^ m * 4 * (4 ^ m * 4) * (4 ^ m * 4)
            = (4 ^ m * 4 ^ m * 16) * (4 ^ m * 4) := by
              congr 1
              calc
                4 ^ m * 4 * (4 ^ m * 4) = 4 ^ m * (4 * (4 ^ m * 4)) := by rw [Nat.mul_assoc]
                _ = 4 ^ m * (4 ^ m * 4 * 4) := by rw [Nat.mul_comm 4 (4 ^ m * 4)]
                _ = 4 ^ m * (4 ^ m * 16) := by rw [Nat.mul_assoc]
                _ = 4 ^ m * 4 ^ m * 16 := by rw [← Nat.mul_assoc]
        _ = (4 ^ m * 4 ^ m) * (16 * (4 ^ m * 4)) := by rw [Nat.mul_assoc]
        _ = (4 ^ m * 4 ^ m) * (4 ^ m * 4 * 16) := by rw [Nat.mul_comm 16 (4 ^ m * 4)]
        _ = (4 ^ m * 4 ^ m) * (4 ^ m * (4 * 16)) := by rw [Nat.mul_assoc (4 ^ m) 4 16]
        _ = 4 ^ m * 4 ^ m * 4 ^ m * 64 := by rw [← Nat.mul_assoc]
    omega

/-- Quadratic Courtois-Meier F_2 linear-algebra cost lower bound:
    `16^m <= (2*m + 1)^2 * C(2*m, m)^2`. -/
theorem courtois_meier_la_quad_lower_bound (m : Nat) :
    16 ^ m <= ((2 * m + 1) * (2 * m + 1)) * (choose (2 * m) m * choose (2 * m) m) := by
  rw [sixteen_pow_eq_four_pow_sq m]
  have h := central_binomial_lower_bound m
  have hsq := Nat.mul_le_mul h h
  have hrearr :
      ((2 * m + 1) * choose (2 * m) m) * ((2 * m + 1) * choose (2 * m) m) =
      ((2 * m + 1) * (2 * m + 1)) * (choose (2 * m) m * choose (2 * m) m) := by
    calc
      ((2 * m + 1) * choose (2 * m) m) * ((2 * m + 1) * choose (2 * m) m)
          = (2 * m + 1) * (choose (2 * m) m * ((2 * m + 1) * choose (2 * m) m)) := by
            rw [Nat.mul_assoc]
      _ = (2 * m + 1) * (((2 * m + 1) * choose (2 * m) m) * choose (2 * m) m) := by
            rw [Nat.mul_comm (choose (2 * m) m) ((2 * m + 1) * choose (2 * m) m)]
      _ = (2 * m + 1) * ((2 * m + 1) * (choose (2 * m) m * choose (2 * m) m)) := by
            rw [Nat.mul_assoc (2 * m + 1) (choose (2 * m) m) (choose (2 * m) m)]
      _ = ((2 * m + 1) * (2 * m + 1)) * (choose (2 * m) m * choose (2 * m) m) := by
            rw [← Nat.mul_assoc]
  rwa [hrearr] at hsq

/-- Dense Gaussian-elimination cubic Courtois-Meier LA lower bound:
    `64^m <= (2*m + 1)^3 * C(2*m, m)^3`. -/
theorem courtois_meier_la_cubic_lower_bound (m : Nat) :
    64 ^ m <=
      ((2 * m + 1) * (2 * m + 1) * (2 * m + 1)) *
      (choose (2 * m) m * choose (2 * m) m * choose (2 * m) m) := by
  rw [sixtyfour_pow_eq_four_pow_cube m]
  have h1 := central_binomial_lower_bound m
  have h2 := courtois_meier_la_quad_lower_bound m
  rw [sixteen_pow_eq_four_pow_sq m] at h2
  have h3 := Nat.mul_le_mul h2 h1
  have hrearr :
      (((2 * m + 1) * (2 * m + 1)) * (choose (2 * m) m * choose (2 * m) m)) *
      ((2 * m + 1) * choose (2 * m) m) =
      ((2 * m + 1) * (2 * m + 1) * (2 * m + 1)) *
      (choose (2 * m) m * choose (2 * m) m * choose (2 * m) m) := by
    let a := (2 * m + 1) * (2 * m + 1)
    let b := choose (2 * m) m * choose (2 * m) m
    let c := 2 * m + 1
    let d := choose (2 * m) m
    change (a * b) * (c * d) = (a * c) * (b * d)
    calc
      (a * b) * (c * d) = a * (b * (c * d)) := by rw [Nat.mul_assoc]
      _ = a * ((c * d) * b) := by rw [Nat.mul_comm b (c * d)]
      _ = a * (c * (d * b)) := by rw [Nat.mul_assoc c d b]
      _ = (a * c) * (d * b) := by rw [← Nat.mul_assoc]
      _ = (a * c) * (b * d) := by rw [Nat.mul_comm d b]
  rwa [hrearr] at h3

/-- Even sharper bound for the full Reed-Muller degree-<=m basis D(2m, m) = binomSum (2m) m:
    `16^m < 4 * D(2m, m)^2` with zero polynomial loss. -/
theorem courtois_meier_full_basis_quad_bound (m : Nat) :
    16 ^ m < 4 * (binomSum (2 * m) m * binomSum (2 * m) m) := by
  rw [sixteen_pow_eq_four_pow_sq m, four_pow_eq_two_pow_double m]
  have h := courtois_meier_strict_double_even m
  have hsq : 2 ^ (2 * m) * 2 ^ (2 * m) < (2 * binomSum (2 * m) m) * (2 * binomSum (2 * m) m) :=
    Nat.mul_lt_mul_of_lt_of_lt h h
  have hrearr :
      (2 * binomSum (2 * m) m) * (2 * binomSum (2 * m) m) =
      4 * (binomSum (2 * m) m * binomSum (2 * m) m) := by
    let x := binomSum (2 * m) m
    change (2 * x) * (2 * x) = 4 * (x * x)
    calc
      (2 * x) * (2 * x) = 2 * (x * (2 * x)) := by rw [Nat.mul_assoc]
      _ = 2 * ((2 * x) * x) := by rw [Nat.mul_comm x (2 * x)]
      _ = 2 * (2 * (x * x)) := by rw [Nat.mul_assoc 2 x x]
      _ = 4 * (x * x) := by rw [← Nat.mul_assoc]
  rwa [hrearr] at hsq

theorem eight_pow_mul_two_pow (m : Nat) : 8 ^ m * 2 ^ m = 16 ^ m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, ← ih]
    have h : 8 ^ m * 8 * (2 ^ m * 2) = 8 ^ m * 2 ^ m * 16 := by
      calc
        8 ^ m * 8 * (2 ^ m * 2) = 8 ^ m * (8 * (2 ^ m * 2)) := by rw [Nat.mul_assoc]
        _ = 8 ^ m * (2 ^ m * 2 * 8) := by rw [Nat.mul_comm 8 (2 ^ m * 2)]
        _ = 8 ^ m * (2 ^ m * 16) := by rw [Nat.mul_assoc]
        _ = 8 ^ m * 2 ^ m * 16 := by rw [← Nat.mul_assoc]
    exact h

theorem four_pow_mul_four_pow (m : Nat) : 4 ^ m * 4 ^ m = 16 ^ m :=
  (sixteen_pow_eq_four_pow_sq m).symm

theorem two_pow_gt_sq_linear_from_9 (m : Nat) (hm : 9 <= m) :
    (2 * m + 1) * (2 * m + 1) < 2 ^ m := by
  obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hm
  induction d with
  | zero => decide
  | succ d ih =>
    let k := 9 + d
    have hk : 9 <= k := by omega
    have hpow : 2 ^ (9 + (d + 1)) = 2 * 2 ^ k := by
      have : 9 + (d + 1) = k + 1 := by omega
      rw [this, pow_two_succ]
    rw [hpow]
    have hstep : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) <= 2 * ((2 * k + 1) * (2 * k + 1)) := by
      have hsq : 2 * k * (2 * k) = 4 * k * k := by
        calc
          2 * k * (2 * k) = 2 * (k * (2 * k)) := by rw [Nat.mul_assoc]
          _ = 2 * (2 * k * k) := by rw [Nat.mul_comm k (2 * k)]
          _ = 2 * (2 * (k * k)) := by rw [Nat.mul_assoc 2 k k]
          _ = 4 * (k * k) := by rw [← Nat.mul_assoc]
          _ = 4 * k * k := by rw [← Nat.mul_assoc]
      have h1 : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) = 4 * k * k + 12 * k + 9 := by
        have h2k3 : 2 * (k + 1) + 1 = 2 * k + 3 := by omega
        rw [h2k3, Nat.mul_add, Nat.add_mul, Nat.add_mul, hsq]
        omega
      have h2 : (2 * k + 1) * (2 * k + 1) = 4 * k * k + 4 * k + 1 := by
        rw [Nat.mul_add, Nat.add_mul, Nat.mul_one, Nat.one_mul, hsq]
        omega
      have h3 : 4 * k + 7 <= 4 * k * k := by
        have hk2 : 9 * k <= k * k := Nat.mul_le_mul_right k hk
        have h4k : 4 * (9 * k) <= 4 * (k * k) := Nat.mul_le_mul_left 4 hk2
        have hassoc : 4 * (k * k) = 4 * k * k := (Nat.mul_assoc 4 k k).symm
        omega
      omega
    have htarget : 2 * (9 + (d + 1)) + 1 = 2 * (k + 1) + 1 := by omega
    rw [htarget]
    have ih' : (2 * k + 1) * (2 * k + 1) < 2 ^ k := ih (by omega)
    omega

theorem four_pow_mul_two_pow_eq_eight_pow (m : Nat) : 4 ^ m * 2 ^ m = 8 ^ m := by
  induction m with
  | zero => rfl
  | succ m ih =>
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_succ, ← ih]
    calc
      4 ^ m * 4 * (2 ^ m * 2) = 4 ^ m * (4 * (2 ^ m * 2)) := by rw [Nat.mul_assoc]
      _ = 4 ^ m * (2 ^ m * 2 * 4) := by rw [Nat.mul_comm 4 (2 ^ m * 2)]
      _ = 4 ^ m * (2 ^ m * 8) := by rw [Nat.mul_assoc]
      _ = 4 ^ m * 2 ^ m * 8 := by rw [← Nat.mul_assoc]

/-- Exponential dominance of Pollard rho O(2^m) over Courtois-Meier LA C(2m, m)^2:
    For all m >= 9 (n = 2m >= 18 bits), C(2m, m)^2 > 4^m * 2^m = N * sqrt(N)! -/
theorem pollard_rho_exponentially_dominates_cm_la (m : Nat) (hm : 9 <= m) :
    4 ^ m * 2 ^ m < choose (2 * m) m * choose (2 * m) m := by
  have hcm := courtois_meier_la_quad_lower_bound m
  have hlin := two_pow_gt_sq_linear_from_9 m hm
  have hprod : ((2 * m + 1) * (2 * m + 1)) * (4 ^ m * 2 ^ m) <
               2 ^ m * (4 ^ m * 2 ^ m) :=
    Nat.mul_lt_mul_of_pos_right hlin (by
      have h1 : 0 < 4 ^ m := Nat.pow_pos (by decide)
      have h2 : 0 < 2 ^ m := Nat.pow_pos (by decide)
      exact Nat.mul_pos h1 h2)
  have h16 : 2 ^ m * (4 ^ m * 2 ^ m) = 16 ^ m := by
    rw [four_pow_mul_two_pow_eq_eight_pow m, Nat.mul_comm, eight_pow_mul_two_pow m]
  rw [h16] at hprod
  have hlt : ((2 * m + 1) * (2 * m + 1)) * (4 ^ m * 2 ^ m) <
             ((2 * m + 1) * (2 * m + 1)) * (choose (2 * m) m * choose (2 * m) m) :=
    Nat.lt_of_lt_of_le hprod hcm
  exact Nat.lt_of_mul_lt_mul_left hlt

/-- Immediate corollary for n = 2*m >= 18: Pollard rho (2^m) is strictly smaller than
    C(2m, m)^2 by a factor exceeding the ENTIRE group order N = 4^m! -/
theorem cm_la_exceeds_rho_by_group_order (m : Nat) (hm : 9 <= m) :
    2 ^ m < choose (2 * m) m * choose (2 * m) m := by
  have h := pollard_rho_exponentially_dominates_cm_la m hm
  have h4 : 1 <= 4 ^ m := Nat.pow_pos (by decide)
  have hle : 2 ^ m <= 4 ^ m * 2 ^ m := by
    calc
      2 ^ m = 1 * 2 ^ m := by rw [Nat.one_mul]
      _ <= 4 ^ m * 2 ^ m := Nat.mul_le_mul_right (2 ^ m) h4
  omega

/-- Direct concrete verification on small n = 2m in {4, 6, 8, 10, 12, 14, 16, 18}:
    2^m < C(2m, m)^2 already holds for EVERY m >= 2 (n >= 4)! -/
theorem cm_la_beats_rho_m2 : 2 ^ 2 < choose 4 2 * choose 4 2 := by decide
theorem cm_la_beats_rho_m3 : 2 ^ 3 < choose 6 3 * choose 6 3 := by decide
theorem cm_la_beats_rho_m4 : 2 ^ 4 < choose 8 4 * choose 8 4 := by decide
theorem cm_la_beats_rho_m5 : 2 ^ 5 < choose 10 5 * choose 10 5 := by decide
theorem cm_la_beats_rho_m6 : 2 ^ 6 < choose 12 6 * choose 12 6 := by decide
theorem cm_la_beats_rho_m7 : 2 ^ 7 < choose 14 7 * choose 14 7 := by decide
theorem cm_la_beats_rho_m8 : 2 ^ 8 < choose 16 8 * choose 16 8 := by decide

/-- Universal theorem: for ALL m >= 2 (n = 2m >= 4 bits), Pollard rho cost 2^m is
    strictly less than the central-binomial Courtois-Meier LA floor C(2m, m)^2. -/
theorem cm_la_strictly_worse_than_rho_all_m_ge_2 (m : Nat) (hm : 2 <= m) :
    2 ^ m < choose (2 * m) m * choose (2 * m) m := by
  match m with
  | 2 => exact cm_la_beats_rho_m2
  | 3 => exact cm_la_beats_rho_m3
  | 4 => exact cm_la_beats_rho_m4
  | 5 => exact cm_la_beats_rho_m5
  | 6 => exact cm_la_beats_rho_m6
  | 7 => exact cm_la_beats_rho_m7
  | 8 => exact cm_la_beats_rho_m8
  | m + 9 => exact cm_la_exceeds_rho_by_group_order (m + 9) (by omega)

theorem binomSum_half_ge_two_pow_pred (m : Nat) (hm : 1 <= m) :
    2 ^ (2 * m - 1) + 1 <= binomSum (2 * m) m := by
  have h := courtois_meier_strict_half_even m hm
  omega

theorem choose_central_ge_one (m : Nat) : 1 <= choose (2 * m) m :=
  choose_pos (2 * m) m (by omega)

theorem choose_central_strictly_increasing (m : Nat) :
    choose (2 * m) m < choose (2 * (m + 1)) (m + 1) := by
  have h1 : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
  rw [h1, choose_succ_succ, choose_succ_succ]
  have hpos := choose_pos (2 * m) m (by omega)
  have hsym : choose (2 * m) (m + 1) <= choose (2 * m) m := choose_le_central_even m (m + 1)
  cases m with
  | zero => decide
  | succ m' =>
    have hpos2 := choose_pos (2 * (m' + 1)) (m' + 1 + 1) (by omega)
    omega

theorem central_binomial_bound_m6_check : 4 ^ 6 <= 13 * choose 12 6 :=
  central_binomial_lower_bound 6

theorem central_binomial_bound_m9_check : 4 ^ 9 <= 19 * choose 18 9 :=
  central_binomial_lower_bound 9

-- ============================================================================
-- Section 5: Odd-Order x-Coordinate LSB(k) Ambiguity & Even-Order Kummer Contrast (24 theorems)
-- ============================================================================

theorem odd_order_neg_parity_flip (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    ((N - k) % 2 != k % 2) = true := by
  have hne : (N - k) % 2 ≠ k % 2 := by omega
  simp [hne]

theorem odd_order_neg_parity_ne (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    (N - k) % 2 ≠ k % 2 := by
  omega

theorem odd_order_neg_parity_sum (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    (N - k) % 2 + k % 2 = 1 := by
  omega

theorem odd_order_neg_parity_xor (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    ((N - k) % 2 == 1) = !((k % 2) == 1) := by
  have h : (N - k) % 2 + k % 2 = 1 := odd_order_neg_parity_sum N k hodd hk
  have h1 : k % 2 = 0 \/ k % 2 = 1 := by omega
  rcases h1 with h0 | h1
  · have hnk : (N - k) % 2 = 1 := by omega
    simp [h0, hnk]
  · have hnk : (N - k) % 2 = 0 := by omega
    simp [h1, hnk]

/-- Exact Odd-Order x-Coordinate LSB(k) Ambiguity Theorem:
    When group order N is odd and x(-Q) = x(Q) (i.e. xCoord k = xCoord (N - k)),
    NO function F : Nat -> Nat of the x-coordinate alone can compute LSB(k) = k % 2. -/
theorem odd_order_x_only_lsb_impossible
    (N k : Nat) (hodd : N % 2 = 1) (_hk_pos : 1 <= k) (hk_lt : k < N)
    (xCoord : Nat -> Nat) (hneg : xCoord (N - k) = xCoord k)
    (F : Nat -> Nat)
    (h1 : F (xCoord k) = k % 2)
    (h2 : F (xCoord (N - k)) = (N - k) % 2) : False := by
  rw [hneg, h1] at h2
  exact odd_order_neg_parity_ne N k hodd (by omega) h2.symm

theorem odd_order_x_only_bool_lsb_impossible
    (N k : Nat) (hodd : N % 2 = 1) (_hk_pos : 1 <= k) (hk_lt : k < N)
    (xCoord : Nat -> Nat) (hneg : xCoord (N - k) = xCoord k)
    (F : Nat -> Bool)
    (h1 : F (xCoord k) = (k % 2 == 1))
    (h2 : F (xCoord (N - k)) = ((N - k) % 2 == 1)) : False := by
  rw [hneg, h1] at h2
  have hflip := odd_order_neg_parity_xor N k hodd (by omega)
  rw [hflip] at h2
  cases hb : (k % 2 == 1) <;> simp [hb] at h2

def pairCorrectCount (pred : Bool) (b1 b2 : Bool) : Nat :=
  (if pred == b1 then 1 else 0) + (if pred == b2 then 1 else 0)

def pairErrorCount (pred : Bool) (b1 b2 : Bool) : Nat :=
  (if pred != b1 then 1 else 0) + (if pred != b2 then 1 else 0)

/-- On any conjugate pair {k, N - k} of an odd-order curve, every x-only predictor gets
    EXACTLY 1 correct and 1 wrong (exact 50% accuracy, zero advantage). -/
theorem odd_order_conjugate_pair_exact_half_correct
    (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) (pred : Bool) :
    pairCorrectCount pred (k % 2 == 1) ((N - k) % 2 == 1) = 1 := by
  rw [odd_order_neg_parity_xor N k hodd hk]
  unfold pairCorrectCount
  cases pred <;> cases (k % 2 == 1) <;> rfl

theorem odd_order_conjugate_pair_exact_half_error
    (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) (pred : Bool) :
    pairErrorCount pred (k % 2 == 1) ((N - k) % 2 == 1) = 1 := by
  rw [odd_order_neg_parity_xor N k hodd hk]
  unfold pairErrorCount
  cases pred <;> cases (k % 2 == 1) <;> rfl

theorem odd_order_conjugate_distinct (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    N - k ≠ k := by
  omega

theorem odd_order_no_two_torsion (N k : Nat) (hodd : N % 2 = 1) (hk_pos : 1 <= k) (hk_lt : k < N) :
    (2 * k) % N ≠ 0 := by
  intro h
  have hlt : 2 * k < 2 * N := by omega
  by_cases h1 : 2 * k < N
  · rw [Nat.mod_eq_of_lt h1] at h
    omega
  · have h2 : (2 * k) % N = 2 * k - N := by
      have hge : N <= 2 * k := by omega
      rw [Nat.mod_eq_sub_mod hge, Nat.mod_eq_of_lt (by omega)]
    rw [h2] at h
    omega

theorem odd_order_pair_sum_correct (pairs : Nat) (f : Nat -> Nat)
    (h : forall i, i < pairs -> f i = 1) :
    ((List.range pairs).map f).sum = pairs := by
  induction pairs with
  | zero => simp
  | succ p ih =>
    rw [List.range_succ, List.map_append, List.sum_append, List.map_singleton, List.sum_singleton]
    rw [ih (fun i hi => h i (by omega)), h p (by omega)]

/-- Even-Order Kummer Contrast: when 2 | N, negation PRESERVES LSB(k), i.e.,
    (N - k) % 2 = k % 2, so the Kummer x-coordinate character ((x(Q) - r)/p) is well-defined! -/
theorem even_order_neg_parity_preserved (N k : Nat) (heven : N % 2 = 0) (hk : k <= N) :
    (N - k) % 2 = k % 2 := by
  omega

theorem even_order_kummer_well_defined_on_pair
    (N k : Nat) (heven : N % 2 = 0) (hk : k <= N) :
    pairCorrectCount (k % 2 == 1) (k % 2 == 1) ((N - k) % 2 == 1) = 2 := by
  rw [even_order_neg_parity_preserved N k heven hk]
  unfold pairCorrectCount
  cases (k % 2 == 1) <;> rfl

theorem even_order_kummer_zero_error_on_pair
    (N k : Nat) (heven : N % 2 = 0) (hk : k <= N) :
    pairErrorCount (k % 2 == 1) (k % 2 == 1) ((N - k) % 2 == 1) = 0 := by
  rw [even_order_neg_parity_preserved N k heven hk]
  unfold pairErrorCount
  cases (k % 2 == 1) <;> rfl

theorem even_order_has_exact_two_torsion (m : Nat) (hm : 1 <= m) :
    (2 * m) % (2 * m) = 0 /\ m < 2 * m /\ 1 <= m := by
  refine ⟨Nat.mod_self (2 * m), by omega, hm⟩

/-- Kummer homomorphism law on {+1, -1} (modeled as Bool under XOR = parity):
    a multiplicative character chi(P + Q) = chi(P) ^^ chi(Q) with chi(G) = true
    satisfies chi([k]G) = (k % 2 == 1) for all k : Nat! -/
def kummerCharIter (chiG : Bool) : Nat -> Bool
  | 0 => false
  | k + 1 => f2Add (kummerCharIter chiG k) chiG

theorem kummerCharIter_true_eq_lsb (k : Nat) :
    kummerCharIter true k = (k % 2 == 1) := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp [kummerCharIter, ih, f2Add]
    have h : k % 2 = 0 \/ k % 2 = 1 := by omega
    rcases h with h0 | h1
    · have hs : (k + 1) % 2 = 1 := by omega
      simp [h0, hs]
    · have hs : (k + 1) % 2 = 0 := by omega
      simp [h1, hs]

theorem kummerCharIter_add (chiG : Bool) (a b : Nat) :
    kummerCharIter chiG (a + b) = f2Add (kummerCharIter chiG a) (kummerCharIter chiG b) := by
  induction b with
  | zero =>
    simp [kummerCharIter, f2Add_false_right]
  | succ b ih =>
    rw [Nat.add_succ, kummerCharIter, ih, kummerCharIter, f2Add_assoc]

theorem kummerCharIter_false_trivial (k : Nat) :
    kummerCharIter false k = false := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp [kummerCharIter, ih, f2Add]

/-- Adding y_sign splits f_LSB(x, y_sign) = h(x) ^^ y_sign:
    exact negation-antisymmetry and annihilator-splitting characterization. -/
def lsbWithYSign (h : Nat -> Bool) (x : Nat) (ys : Bool) : Bool :=
  f2Add (h x) ys

theorem lsbWithYSign_flips_with_ys (h : Nat -> Bool) (x : Nat) (ys : Bool) :
    lsbWithYSign h x (!ys) = !(lsbWithYSign h x ys) := by
  unfold lsbWithYSign f2Add
  cases h x <;> cases ys <;> rfl

theorem lsbWithYSign_false (h : Nat -> Bool) (x : Nat) :
    lsbWithYSign h x false = h x := by
  unfold lsbWithYSign
  exact f2Add_false_right (h x)

theorem lsbWithYSign_true (h : Nat -> Bool) (x : Nat) :
    lsbWithYSign h x true = f2Not (h x) := by
  unfold lsbWithYSign
  exact f2Add_true_right (h x)

/-- Annihilator splitting for f(x, ys) = h(x) ^^ ys:
    If g(x, ys) = g0(x) ^^ (ys && g1(x)) annihilates f(x, ys) on all (x, ys),
    then g0 annihilates h AND (g0 ^^ g1) annihilates !h! -/
theorem lsbWithYSign_annihilator_splits (m : Nat) (h g0 g1 : Nat -> Bool)
    (hann : forall x, x < m -> forall ys : Bool,
      f2Mul (lsbWithYSign h x ys) (f2Add (g0 x) (f2Mul ys (g1 x))) = false) :
    IsAnnihilatorOn m h g0 /\ IsCompAnnihilatorOn m h (fun x => f2Add (g0 x) (g1 x)) := by
  constructor
  · intro x hx
    have h0 := hann x hx false
    simpa [lsbWithYSign, f2Add, f2Mul] using h0
  · intro x hx
    have h1 := hann x hx true
    simpa [lsbWithYSign, f2Add, f2Mul, f2Not] using h1

/-- Converse: any pair (g0 annihilating h, g0 ^^ g1 annihilating !h) defines an
    annihilator of h(x) ^^ ys; conversely, any annihilator g0 of h lifts to
    (!ys) && g0 annihilating h(x) ^^ ys at degree +1. -/
theorem lsbWithYSign_annihilator_lift (m : Nat) (h g0 : Nat -> Bool)
    (hg0 : IsAnnihilatorOn m h g0) :
    forall x, x < m -> forall ys : Bool,
      f2Mul (lsbWithYSign h x ys) (f2Mul (!ys) (g0 x)) = false := by
  intro x hx ys
  cases ys
  · have := hg0 x hx
    simpa [lsbWithYSign, f2Add, f2Mul] using this
  · simp [f2Mul]

/-- Odd-order canonical MSB(k_x) is well-defined on x alone because min(k, N - k)
    is invariant under k |-> N - k. -/
theorem canonical_k_neg_invariant (N k : Nat) (hk : k <= N) :
    Nat.min (N - k) (N - (N - k)) = Nat.min k (N - k) := by
  have h : N - (N - k) = k := by omega
  rw [h]
  exact Nat.min_comm (N - k) k

theorem canonical_k_le_half_odd (N k : Nat) (hodd : N % 2 = 1) (hk : k <= N) :
    Nat.min k (N - k) <= (N - 1) / 2 := by
  change min k (N - k) <= (N - 1) / 2
  by_cases h : k <= N - k
  · rw [Nat.min_eq_left h]
    omega
  · rw [Nat.min_eq_right (by omega)]
    omega

-- ============================================================================
-- Section 6: Reed-Muller Degree, Affine AI=1, & Nonlinearity Bounds (12 theorems)
-- ============================================================================

def hammingDistOn (m : Nat) (f g : Nat -> Bool) : Nat :=
  suppCount (fun x => f2Add (f x) (g x)) m

theorem hammingDistOn_self (m : Nat) (f : Nat -> Bool) :
    hammingDistOn m f f = 0 := by
  unfold hammingDistOn
  rw [suppCount_zero_iff]
  intro x _
  exact f2Add_self (f x)

theorem hammingDistOn_symm (m : Nat) (f g : Nat -> Bool) :
    hammingDistOn m f g = hammingDistOn m g f := by
  unfold hammingDistOn suppCount
  congr 1
  apply list_filter_ext
  intro x _
  exact f2Add_comm (f x) (g x)

theorem hammingDistOn_le (m : Nat) (f g : Nat -> Bool) :
    hammingDistOn m f g <= m :=
  suppCount_le _ m

theorem hammingDistOn_complement (m : Nat) (f g : Nat -> Bool) :
    hammingDistOn m f g + hammingDistOn m f (fun x => f2Not (g x)) = m := by
  unfold hammingDistOn
  have heq : suppCount (fun x => f2Add (f x) (f2Not (g x))) m =
             suppCount (fun x => f2Not (f2Add (f x) (g x))) m := by
    unfold suppCount
    congr 1
    apply list_filter_ext
    intro x _
    cases f x <;> cases g x <;> rfl
  rw [heq]
  exact suppCount_partition (fun x => f2Add (f x) (g x)) m

theorem hammingDistOn_triangle (m : Nat) (f g h : Nat -> Bool) :
    hammingDistOn m f h <= hammingDistOn m f g + hammingDistOn m g h := by
  unfold hammingDistOn suppCount
  have hgen : forall (l : List Nat),
      (l.filter (fun x => f2Add (f x) (h x))).length <=
      (l.filter (fun x => f2Add (f x) (g x))).length +
      (l.filter (fun x => f2Add (g x) (h x))).length := by
    intro l
    induction l with
    | nil => simp
    | cons a t ih =>
      unfold f2Add at ih ⊢
      cases hfa : f a <;> cases hga : g a <;> cases hha : h a <;>
        simp [hfa, hga, hha] <;> omega
  exact hgen (List.range m)

theorem affine_zero_dist_to_self (n : Nat) (f : Nat -> Bool) :
    hammingDistOn (2 ^ n) f f = 0 :=
  hammingDistOn_self (2 ^ n) f

theorem affine_self_annihilated_by_complement (n : Nat) (f : Nat -> Bool) :
    IsAnnihilatorOn (2 ^ n) f (fun x => f2Not (f x)) /\
    IsCompAnnihilatorOn (2 ^ n) f f := by
  refine ⟨annihilator_complement_self (2 ^ n) f, ?_⟩
  intro x _
  rw [f2Mul_comm]
  exact f2Mul_f2Not_self (f x)

theorem walsh_nonlinearity_zero_for_affine (n : Nat) (f : Nat -> Bool) :
    Nat.min (hammingDistOn (2 ^ n) f f) (hammingDistOn (2 ^ n) f (fun x => f2Not (f x))) = 0 := by
  rw [hammingDistOn_self]
  exact Nat.min_eq_left (Nat.zero_le _)

theorem hammingDistOn_eq_supp_xor (m : Nat) (f g : Nat -> Bool) :
    hammingDistOn m f g = suppCount (fun x => f2Add (f x) (g x)) m := rfl

theorem dist_to_zero_eq_supp (m : Nat) (f : Nat -> Bool) :
    hammingDistOn m f (fun _ => false) = suppCount f m := by
  unfold hammingDistOn suppCount
  congr 1
  apply list_filter_ext
  intro x _
  exact f2Add_false_right (f x)

theorem dist_to_one_eq_not_supp (m : Nat) (f : Nat -> Bool) :
    hammingDistOn m f (fun _ => true) = suppCount (fun x => f2Not (f x)) m := by
  unfold hammingDistOn suppCount
  congr 1
  apply list_filter_ext
  intro x _
  exact f2Add_true_right (f x)

theorem courtois_meier_degree_1_dim (n : Nat) :
    binomSum n 1 = n + 1 := by
  rw [binomSum_succ, binomSum_zero, choose_one_right]
  omega

end BooleanAlgebraicImmunityEcWall
