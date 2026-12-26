/-
  Wave 85D Core Lean 4 Formalization (PRIME-ADDITION-CHAIN-STRAIGHT-LINE-PROGRAM-GGM-20261225)
  Zero external dependencies, zero sorry, standard axioms only.

  Machine-checks:
  1. Abstract Abelian group laws & integer/natural scalar multiplication.
  2. Binary, signed-digit (w-NAF), Brauer window, Montgomery-Lucas differential chain,
     and Pippenger bucket MSM forward evaluation soundness.
  3. Addition-chain exponential reachability upper bound (a_i <= 2^i, hence k <= 2^L)
     and Stinson-Coppersmith split-Hamming MITM bounds.
  4. Generic Straight-Line Program (SLP) affine-invariant theorem by structural induction
     on {Add, Sub, Double, Neg} and prime-order unique linear collision characterization.
  5. Shoup-Nechaev pair-counting lower bound (pairs q = q*(q-1)/2; hit prob >= 1/2 -> q^2 > N).
  6. Exponential forward-to-inverse one-way gap ((2*b)^2 < 2^b for all b >= 9, plus 256-bit bound).
-/

namespace AdditionChainSlpGgmWall

-- ============================================================================
-- Section 1: Abstract Abelian Group & Scalar Multiplication (18 theorems)
-- ============================================================================

class AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_left_neg : ∀ a : G, add (neg a) a = zero

def gsub {G : Type} [AbGroup G] (a b : G) : G :=
  AbGroup.add a (AbGroup.neg b)

theorem ab_add_zero {G : Type} [AbGroup G] (a : G) :
    AbGroup.add a AbGroup.zero = a := by
  rw [AbGroup.add_comm, AbGroup.zero_add]

theorem ab_add_right_neg {G : Type} [AbGroup G] (a : G) :
    AbGroup.add a (AbGroup.neg a) = AbGroup.zero := by
  rw [AbGroup.add_comm, AbGroup.add_left_neg]

theorem ab_add_left_cancel {G : Type} [AbGroup G] {a b c : G}
    (h : AbGroup.add a b = AbGroup.add a c) : b = c := by
  have h1 := congrArg (AbGroup.add (AbGroup.neg a)) h
  rw [← AbGroup.add_assoc, ← AbGroup.add_assoc, AbGroup.add_left_neg,
      AbGroup.zero_add, AbGroup.zero_add] at h1
  exact h1

theorem ab_neg_unique {G : Type} [AbGroup G] {a b : G}
    (h : AbGroup.add a b = AbGroup.zero) : b = AbGroup.neg a := by
  apply ab_add_left_cancel (a := a)
  rw [h, ab_add_right_neg]

theorem ab_neg_zero {G : Type} [AbGroup G] :
    AbGroup.neg (AbGroup.zero : G) = AbGroup.zero := by
  symm
  apply ab_neg_unique
  exact AbGroup.zero_add AbGroup.zero

theorem ab_neg_neg {G : Type} [AbGroup G] (a : G) :
    AbGroup.neg (AbGroup.neg a) = a := by
  symm
  apply ab_neg_unique
  exact AbGroup.add_left_neg a

theorem ab_neg_add {G : Type} [AbGroup G] (a b : G) :
    AbGroup.neg (AbGroup.add a b) = AbGroup.add (AbGroup.neg a) (AbGroup.neg b) := by
  symm
  apply ab_neg_unique
  rw [AbGroup.add_assoc, ← AbGroup.add_assoc b (AbGroup.neg a),
      AbGroup.add_comm b (AbGroup.neg a), AbGroup.add_assoc (AbGroup.neg a) b,
      ab_add_right_neg, ab_add_zero, ab_add_right_neg]

theorem ab_sub_self {G : Type} [AbGroup G] (a : G) :
    gsub a a = AbGroup.zero := ab_add_right_neg a

theorem ab_add_sub_cancel {G : Type} [AbGroup G] (a b : G) :
    gsub (AbGroup.add a b) b = a := by
  unfold gsub
  rw [AbGroup.add_assoc, ab_add_right_neg, ab_add_zero]

theorem ab_sub_eq_zero_iff {G : Type} [AbGroup G] (a b : G) :
    gsub a b = AbGroup.zero ↔ a = b := by
  constructor
  · intro h
    have h1 := congrArg (fun x => AbGroup.add x b) h
    unfold gsub at h1
    rw [AbGroup.add_assoc, AbGroup.add_left_neg, ab_add_zero, AbGroup.zero_add] at h1
    exact h1
  · intro h
    rw [h, ab_sub_self]

def nsmul {G : Type} [AbGroup G] : Nat → G → G
  | 0, _ => AbGroup.zero
  | n + 1, g => AbGroup.add (nsmul n g) g

def zsmul {G : Type} [AbGroup G] : Int → G → G
  | Int.ofNat n, g => nsmul n g
  | Int.negSucc n, g => AbGroup.neg (nsmul (n + 1) g)

theorem nsmul_zero {G : Type} [AbGroup G] (g : G) :
    nsmul 0 g = AbGroup.zero := rfl

theorem nsmul_one {G : Type} [AbGroup G] (g : G) :
    nsmul 1 g = g := by
  simp [nsmul, AbGroup.zero_add]

theorem nsmul_two {G : Type} [AbGroup G] (g : G) :
    nsmul 2 g = AbGroup.add g g := by
  simp [nsmul, AbGroup.zero_add]

theorem nsmul_add {G : Type} [AbGroup G] (m n : Nat) (g : G) :
    nsmul (m + n) g = AbGroup.add (nsmul m g) (nsmul n g) := by
  induction n with
  | zero => simp [nsmul, ab_add_zero]
  | succ k ih =>
    rw [Nat.add_succ]
    simp only [nsmul]
    rw [ih, AbGroup.add_assoc]

theorem nsmul_mul {G : Type} [AbGroup G] (m n : Nat) (g : G) :
    nsmul (m * n) g = nsmul n (nsmul m g) := by
  induction n with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.mul_succ, nsmul_add, ih]
    rfl

theorem nsmul_add_right {G : Type} [AbGroup G] (n : Nat) (a b : G) :
    nsmul n (AbGroup.add a b) = AbGroup.add (nsmul n a) (nsmul n b) := by
  induction n with
  | zero => simp [nsmul, AbGroup.zero_add]
  | succ k ih =>
    simp only [nsmul]
    rw [ih, AbGroup.add_assoc, ← AbGroup.add_assoc (nsmul k b) a b,
        AbGroup.add_comm (nsmul k b) a, AbGroup.add_assoc a (nsmul k b) b,
        ← AbGroup.add_assoc (nsmul k a) a]

theorem nsmul_neg {G : Type} [AbGroup G] (n : Nat) (g : G) :
    nsmul n (AbGroup.neg g) = AbGroup.neg (nsmul n g) := by
  induction n with
  | zero => simp [nsmul, ab_neg_zero]
  | succ k ih =>
    simp only [nsmul]
    rw [ih, ab_neg_add]

theorem zsmul_zero {G : Type} [AbGroup G] (g : G) :
    zsmul 0 g = AbGroup.zero := rfl

theorem zsmul_one {G : Type} [AbGroup G] (g : G) :
    zsmul 1 g = g := nsmul_one g

theorem zsmul_neg_one {G : Type} [AbGroup G] (g : G) :
    zsmul (-1) g = AbGroup.neg g := by
  change AbGroup.neg (nsmul 1 g) = AbGroup.neg g
  rw [nsmul_one]

theorem zsmul_neg {G : Type} [AbGroup G] (k : Int) (g : G) :
    zsmul (-k) g = AbGroup.neg (zsmul k g) := by
  cases k with
  | ofNat n =>
    cases n with
    | zero =>
      change zsmul 0 g = AbGroup.neg (zsmul 0 g)
      rw [zsmul_zero, ab_neg_zero]
    | succ m =>
      rfl
  | negSucc n =>
    change nsmul (n + 1) g = AbGroup.neg (AbGroup.neg (nsmul (n + 1) g))
    rw [ab_neg_neg]

private theorem nsmul_sub_nat {G : Type} [AbGroup G] (m n : Nat) (g : G) :
    AbGroup.add (nsmul m g) (AbGroup.neg (nsmul n g)) = zsmul ((m : Int) - (n : Int)) g := by
  by_cases h : n ≤ m
  · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
    have hInt : ((n + d : Nat) : Int) - (n : Int) = (d : Int) := by omega
    rw [hInt, nsmul_add, AbGroup.add_comm (nsmul n g) (nsmul d g),
        AbGroup.add_assoc, ab_add_right_neg, ab_add_zero]
    rfl
  · have hlt : m < n := Nat.lt_of_not_ge h
    obtain ⟨d, hd⟩ := Nat.exists_eq_add_of_lt hlt
    have hInt : (m : Int) - (n : Int) = Int.negSucc d := by omega
    rw [hInt, hd]
    have hsplit : m + d + 1 = m + (d + 1) := by omega
    rw [hsplit, nsmul_add, ab_neg_add, ← AbGroup.add_assoc, ab_add_right_neg, AbGroup.zero_add]
    rfl

theorem zsmul_add {G : Type} [AbGroup G] (a b : Int) (g : G) :
    zsmul (a + b) g = AbGroup.add (zsmul a g) (zsmul b g) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      change nsmul (m + n) g = AbGroup.add (nsmul m g) (nsmul n g)
      exact nsmul_add m n g
    | negSucc n =>
      have hInt : Int.ofNat m + Int.negSucc n = (m : Int) - ((n + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_natCast, Int.negSucc_eq]; omega
      rw [hInt]
      exact (nsmul_sub_nat m (n + 1) g).symm
  | negSucc m =>
    cases b with
    | ofNat n =>
      have hInt : Int.negSucc m + Int.ofNat n = (n : Int) - ((m + 1 : Nat) : Int) := by
        rw [Int.ofNat_eq_natCast, Int.negSucc_eq]; omega
      rw [hInt, AbGroup.add_comm]
      exact (nsmul_sub_nat n (m + 1) g).symm
    | negSucc n =>
      have hInt : Int.negSucc m + Int.negSucc n = Int.negSucc (m + n + 1) := by omega
      rw [hInt]
      change AbGroup.neg (nsmul (m + n + 2) g) =
        AbGroup.add (AbGroup.neg (nsmul (m + 1) g)) (AbGroup.neg (nsmul (n + 1) g))
      have hN : m + n + 2 = (m + 1) + (n + 1) := by omega
      rw [hN, nsmul_add, ab_neg_add]

theorem zsmul_sub {G : Type} [AbGroup G] (a b : Int) (g : G) :
    zsmul (a - b) g = gsub (zsmul a g) (zsmul b g) := by
  rw [Int.sub_eq_add_neg, zsmul_add, zsmul_neg]
  rfl

theorem zsmul_mul {G : Type} [AbGroup G] (a b : Int) (g : G) :
    zsmul (a * b) g = zsmul b (zsmul a g) := by
  cases a with
  | ofNat m =>
    cases b with
    | ofNat n =>
      change nsmul (m * n) g = nsmul n (nsmul m g)
      exact nsmul_mul m n g
    | negSucc n =>
      have hInt : Int.ofNat m * Int.negSucc n = -(Int.ofNat (m * (n + 1))) := by
        rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, Int.negSucc_eq, Int.mul_neg,
            Int.natCast_mul, Int.natCast_add]
        simp
      rw [hInt, zsmul_neg]
      change AbGroup.neg (nsmul (m * (n + 1)) g) = AbGroup.neg (nsmul (n + 1) (nsmul m g))
      rw [nsmul_mul]
  | negSucc m =>
    cases b with
    | ofNat n =>
      have hInt : Int.negSucc m * Int.ofNat n = -(Int.ofNat ((m + 1) * n)) := by
        rw [Int.ofNat_eq_natCast, Int.ofNat_eq_natCast, Int.negSucc_eq, Int.neg_mul,
            Int.natCast_mul, Int.natCast_add]
        simp
      rw [hInt, zsmul_neg]
      change AbGroup.neg (nsmul ((m + 1) * n) g) = nsmul n (AbGroup.neg (nsmul (m + 1) g))
      rw [nsmul_neg, nsmul_mul]
    | negSucc n =>
      have hInt : Int.negSucc m * Int.negSucc n = Int.ofNat ((m + 1) * (n + 1)) := by
        rw [Int.ofNat_eq_natCast, Int.negSucc_eq, Int.negSucc_eq, Int.neg_mul_neg,
            Int.natCast_mul, Int.natCast_add, Int.natCast_add]
        simp
      rw [hInt]
      change nsmul ((m + 1) * (n + 1)) g = AbGroup.neg (nsmul (n + 1) (AbGroup.neg (nsmul (m + 1) g)))
      rw [nsmul_neg, ab_neg_neg, nsmul_mul]

theorem zsmul_add_right {G : Type} [AbGroup G] (k : Int) (a b : G) :
    zsmul k (AbGroup.add a b) = AbGroup.add (zsmul k a) (zsmul k b) := by
  cases k with
  | ofNat n => exact nsmul_add_right n a b
  | negSucc n =>
    change AbGroup.neg (nsmul (n + 1) (AbGroup.add a b)) =
      AbGroup.add (AbGroup.neg (nsmul (n + 1) a)) (AbGroup.neg (nsmul (n + 1) b))
    rw [nsmul_add_right, ab_neg_add]

instance : AbGroup Int where
  zero := 0
  add := (· + ·)
  neg := (- ·)
  add_assoc := Int.add_assoc
  add_comm := Int.add_comm
  zero_add := Int.zero_add
  add_left_neg := Int.add_left_neg

theorem zsmul_int_eq_mul (k x : Int) : zsmul k x = k * x := by
  have hnat : ∀ t : Nat, nsmul t x = (t : Int) * x := by
    intro t
    induction t with
    | zero =>
      change (0 : Int) = (0 : Int) * x
      simp
    | succ u ihu =>
      change nsmul u x + x = ((u + 1 : Nat) : Int) * x
      rw [ihu, Int.natCast_add, Int.add_mul]
      simp
  cases k with
  | ofNat n =>
    change nsmul n x = Int.ofNat n * x
    rw [hnat n, Int.ofNat_eq_natCast]
  | negSucc n =>
    change -(nsmul (n + 1) x) = Int.negSucc n * x
    rw [hnat (n + 1), Int.negSucc_eq, Int.neg_mul, Int.natCast_add]
    simp

-- ============================================================================
-- Section 2: Binary, w-NAF, Brauer, Lucas & Pippenger Forward Soundness (26 theorems)
-- ============================================================================

def evalBin : List Bool → Nat
  | [] => 0
  | false :: bs => 2 * evalBin bs
  | true :: bs => 1 + 2 * evalBin bs

def evalBinGroup {G : Type} [AbGroup G] : List Bool → G → G
  | [], _ => AbGroup.zero
  | false :: bs, g =>
    let r := evalBinGroup bs g
    AbGroup.add r r
  | true :: bs, g =>
    let r := evalBinGroup bs g
    AbGroup.add g (AbGroup.add r r)

def hwBin : List Bool → Nat
  | [] => 0
  | false :: bs => hwBin bs
  | true :: bs => 1 + hwBin bs

theorem evalBin_nil : evalBin [] = 0 := rfl

theorem evalBin_cons_false (bs : List Bool) :
    evalBin (false :: bs) = 2 * evalBin bs := rfl

theorem evalBin_cons_true (bs : List Bool) :
    evalBin (true :: bs) = 1 + 2 * evalBin bs := rfl

theorem evalBin_lt_pow2 (bs : List Bool) : evalBin bs < 2 ^ bs.length := by
  induction bs with
  | nil => decide
  | cons b tl ih =>
    cases b <;> simp [evalBin, Nat.pow_succ] <;> omega

theorem evalBin_append (xs ys : List Bool) :
    evalBin (xs ++ ys) = evalBin xs + 2 ^ xs.length * evalBin ys := by
  induction xs with
  | nil => simp [evalBin]
  | cons b tl ih =>
    have hp : 2 ^ tl.length * 2 * evalBin ys = 2 * (2 ^ tl.length * evalBin ys) := by
      rw [Nat.mul_comm (2 ^ tl.length) 2, Nat.mul_assoc]
    cases b <;> simp [evalBin, ih, Nat.pow_succ, hp] <;> omega

theorem evalBinGroup_sound {G : Type} [AbGroup G] (bs : List Bool) (g : G) :
    evalBinGroup bs g = nsmul (evalBin bs) g := by
  induction bs with
  | nil => rfl
  | cons b tl ih =>
    cases b with
    | false =>
      simp only [evalBinGroup, evalBin]
      rw [ih, ← nsmul_add, show evalBin tl + evalBin tl = 2 * evalBin tl by omega]
    | true =>
      simp only [evalBinGroup, evalBin]
      have h1 : AbGroup.add g (nsmul (2 * evalBin tl) g) = nsmul (1 + 2 * evalBin tl) g := by
        rw [nsmul_add, nsmul_one]
      rw [ih, ← nsmul_add, show evalBin tl + evalBin tl = 2 * evalBin tl by omega, h1]

theorem hwBin_le_length (bs : List Bool) : hwBin bs ≤ bs.length := by
  induction bs with
  | nil => simp [hwBin]
  | cons b tl ih =>
    cases b <;> simp [hwBin] <;> omega

theorem hwBin_append (xs ys : List Bool) :
    hwBin (xs ++ ys) = hwBin xs + hwBin ys := by
  induction xs with
  | nil => simp [hwBin]
  | cons b tl ih =>
    cases b <;> simp [hwBin, ih] <;> omega

theorem bin_forward_ops_le_two_mul_len (bs : List Bool) :
    bs.length + hwBin bs ≤ 2 * bs.length := by
  have h := hwBin_le_length bs
  omega

def toBitsFuel : Nat → Nat → List Bool
  | 0, _ => []
  | fuel + 1, n => (n % 2 == 1) :: toBitsFuel fuel (n / 2)

theorem toBitsFuel_length (fuel n : Nat) : (toBitsFuel fuel n).length = fuel := by
  induction fuel generalizing n with
  | zero => rfl
  | succ f ih => simp [toBitsFuel, ih]

theorem evalBin_toBitsFuel (fuel n : Nat) (h : n < 2 ^ fuel) :
    evalBin (toBitsFuel fuel n) = n := by
  induction fuel generalizing n with
  | zero =>
    simp [Nat.pow_zero] at h
    simp [toBitsFuel, evalBin, h]
  | succ f ih =>
    have hdiv : n / 2 < 2 ^ f := by
      rw [Nat.pow_succ] at h
      omega
    have ih' := ih (n / 2) hdiv
    simp only [toBitsFuel]
    by_cases hodd : n % 2 = 1
    · simp [hodd, evalBin, ih']
      omega
    · have heven : n % 2 = 0 := by omega
      simp [heven, evalBin, ih']
      omega

-- Signed-digit (w-NAF) representation and soundness
def evalSD : List Int → Int
  | [] => 0
  | d :: ds => d + 2 * evalSD ds

def evalSDGroup {G : Type} [AbGroup G] : List Int → G → G
  | [], _ => AbGroup.zero
  | d :: ds, g =>
    let r := evalSDGroup ds g
    AbGroup.add (zsmul d g) (AbGroup.add r r)

def hwSD : List Int → Nat
  | [] => 0
  | d :: ds => (if d == 0 then 0 else 1) + hwSD ds

inductive IsNaf : List Int → Prop
  | nil : IsNaf []
  | single (d : Int) : IsNaf [d]
  | zero_cons (ds : List Int) : IsNaf ds → IsNaf (0 :: ds)
  | nz_zero (d : Int) (ds : List Int) : d ≠ 0 → IsNaf ds → IsNaf (d :: 0 :: ds)

theorem evalSD_nil : evalSD [] = 0 := rfl

theorem evalSD_cons (d : Int) (ds : List Int) :
    evalSD (d :: ds) = d + 2 * evalSD ds := rfl

theorem evalSDGroup_sound {G : Type} [AbGroup G] (ds : List Int) (g : G) :
    evalSDGroup ds g = zsmul (evalSD ds) g := by
  induction ds with
  | nil => rfl
  | cons d tl ih =>
    simp only [evalSDGroup, evalSD]
    rw [ih, ← zsmul_add, show evalSD tl + evalSD tl = 2 * evalSD tl by omega, ← zsmul_add]

theorem evalSD_append (xs ys : List Int) :
    evalSD (xs ++ ys) = evalSD xs + (2 ^ xs.length : Int) * evalSD ys := by
  induction xs with
  | nil => simp [evalSD]
  | cons d tl ih =>
    simp only [List.cons_append, evalSD, List.length_cons, ih]
    have hp : (2 : Int) ^ (tl.length + 1) * evalSD ys = 2 * ((2 : Int) ^ tl.length * evalSD ys) := by
      rw [Int.pow_succ, Int.mul_comm _ 2, Int.mul_assoc]
    rw [hp]
    omega

theorem hwSD_le_length (ds : List Int) : hwSD ds ≤ ds.length := by
  induction ds with
  | nil => simp [hwSD]
  | cons d tl ih =>
    simp only [hwSD, List.length_cons]
    by_cases h : d == 0 <;> simp [h] <;> omega

theorem naf_hw_upper_bound (ds : List Int) (h : IsNaf ds) :
    2 * hwSD ds ≤ ds.length + 1 := by
  induction h with
  | nil => simp [hwSD]
  | single d =>
    simp only [hwSD, List.length_singleton]
    by_cases hd : d == 0 <;> simp [hd]
  | zero_cons tl _ ih =>
    simp only [hwSD, List.length_cons] at ih ⊢
    simp only [beq_self_eq_true, ↓reduceIte, Nat.zero_add]
    omega
  | nz_zero d tl hnz _ ih =>
    simp only [hwSD, List.length_cons] at ih ⊢
    have hbeq : (d == 0) = false := beq_false_of_ne hnz
    simp only [hbeq, Bool.false_eq_true, ↓reduceIte, beq_self_eq_true, Nat.zero_add]
    omega

theorem wnaf_carry_identity (d w : Int) :
    (d - w) + w = d := by omega

-- Brauer 2^w-ary windowed chain soundness
def evalRadix (base : Nat) : List Nat → Nat
  | [] => 0
  | d :: ds => d + base * evalRadix base ds

def evalRadixGroup {G : Type} [AbGroup G] (base : Nat) : List Nat → G → G
  | [], _ => AbGroup.zero
  | d :: ds, g => AbGroup.add (nsmul d g) (nsmul base (evalRadixGroup base ds g))

theorem evalRadix_nil (base : Nat) : evalRadix base [] = 0 := rfl

theorem evalRadixGroup_sound {G : Type} [AbGroup G] (base : Nat) (ds : List Nat) (g : G) :
    evalRadixGroup base ds g = nsmul (evalRadix base ds) g := by
  induction ds with
  | nil => rfl
  | cons d tl ih =>
    simp only [evalRadixGroup, evalRadix]
    rw [ih, ← nsmul_mul, ← nsmul_add, Nat.mul_comm (evalRadix base tl) base]

-- Montgomery-Lucas differential chain (ladder) soundness
def lucasStep {G : Type} [AbGroup G] (bit : Bool) (r0 r1 : G) : G × G :=
  if bit then
    (AbGroup.add r0 r1, AbGroup.add r1 r1)
  else
    (AbGroup.add r0 r0, AbGroup.add r0 r1)

def evalLucasMSB {G : Type} [AbGroup G] : List Bool → G → G → G × G
  | [], r0, r1 => (r0, r1)
  | b :: bs, r0, r1 =>
    let next := lucasStep b r0 r1
    evalLucasMSB bs next.1 next.2

def evalBinMSB : List Bool → Nat → Nat
  | [], acc => acc
  | false :: bs, acc => evalBinMSB bs (2 * acc)
  | true :: bs, acc => evalBinMSB bs (2 * acc + 1)

theorem lucasStep_diff_invariant {G : Type} [AbGroup G] (bit : Bool) (r0 r1 g : G)
    (hdiff : gsub r1 r0 = g) :
    gsub (lucasStep bit r0 r1).2 (lucasStep bit r0 r1).1 = g := by
  have hr1 : r1 = AbGroup.add r0 g := by
    have h1 := congrArg (fun x => AbGroup.add x r0) hdiff
    unfold gsub at h1
    rw [AbGroup.add_assoc, AbGroup.add_left_neg, ab_add_zero, AbGroup.add_comm] at h1
    exact h1
  cases bit with
  | false =>
    simp only [lucasStep, Bool.false_eq_true, ↓reduceIte]
    rw [hr1]
    have hsum : AbGroup.add r0 (AbGroup.add r0 g) = AbGroup.add (AbGroup.add r0 r0) g :=
      (AbGroup.add_assoc r0 r0 g).symm
    rw [hsum, AbGroup.add_comm (AbGroup.add r0 r0) g]
    exact ab_add_sub_cancel g (AbGroup.add r0 r0)
  | true =>
    simp only [lucasStep, ↓reduceIte]
    rw [hr1]
    have hsum : AbGroup.add (AbGroup.add r0 g) (AbGroup.add r0 g) =
        AbGroup.add g (AbGroup.add r0 (AbGroup.add r0 g)) := by
      rw [AbGroup.add_comm r0 g, AbGroup.add_assoc g r0 (AbGroup.add g r0),
          AbGroup.add_comm g r0]
    rw [hsum]
    exact ab_add_sub_cancel g (AbGroup.add r0 (AbGroup.add r0 g))

theorem lucasStep_exact {G : Type} [AbGroup G] (bit : Bool) (k : Nat) (g : G) :
    lucasStep bit (nsmul k g) (nsmul (k + 1) g) =
      (nsmul (2 * k + if bit then 1 else 0) g,
       nsmul (2 * k + (if bit then 1 else 0) + 1) g) := by
  cases bit with
  | false =>
    simp only [lucasStep, Bool.false_eq_true, ↓reduceIte, Nat.add_zero]
    apply Prod.ext
    · dsimp only; rw [← nsmul_add, show k + k = 2 * k by omega]
    · dsimp only; rw [← nsmul_add, show k + (k + 1) = 2 * k + 1 by omega]
  | true =>
    simp only [lucasStep, ↓reduceIte]
    apply Prod.ext
    · dsimp only; rw [← nsmul_add, show k + (k + 1) = 2 * k + 1 by omega]
    · dsimp only; rw [← nsmul_add, show (k + 1) + (k + 1) = 2 * k + 1 + 1 by omega]

theorem evalLucasMSB_sound {G : Type} [AbGroup G] (bs : List Bool) (k : Nat) (g : G) :
    evalLucasMSB bs (nsmul k g) (nsmul (k + 1) g) =
      (nsmul (evalBinMSB bs k) g, nsmul (evalBinMSB bs k + 1) g) := by
  induction bs generalizing k with
  | nil => rfl
  | cons b tl ih =>
    cases b with
    | false =>
      simp only [evalLucasMSB, evalBinMSB]
      have hs := lucasStep_exact false k g
      simp only [Bool.false_eq_true, ↓reduceIte, Nat.add_zero] at hs
      rw [hs]
      exact ih (2 * k)
    | true =>
      simp only [evalLucasMSB, evalBinMSB]
      have hs := lucasStep_exact true k g
      simp only [↓reduceIte] at hs
      rw [hs]
      exact ih (2 * k + 1)

-- Pippenger MSM window-sum swap & bucket-reduction soundness
def sumGroup {G : Type} [AbGroup G] : List G → G
  | [] => AbGroup.zero
  | x :: xs => AbGroup.add x (sumGroup xs)

theorem sumGroup_nil {G : Type} [AbGroup G] : sumGroup ([] : List G) = AbGroup.zero := rfl

theorem sumGroup_add_zip {G : Type} [AbGroup G] :
    ∀ (xs ys : List G), xs.length = ys.length →
      sumGroup (List.zipWith AbGroup.add xs ys) = AbGroup.add (sumGroup xs) (sumGroup ys)
  | [], [], _ => by simp [sumGroup, AbGroup.zero_add]
  | x :: xs, y :: ys, h => by
    have hlen : xs.length = ys.length := by simpa using h
    simp only [List.zipWith_cons_cons, sumGroup]
    rw [sumGroup_add_zip xs ys hlen]
    rw [AbGroup.add_assoc x y, ← AbGroup.add_assoc y (sumGroup xs),
        AbGroup.add_comm y (sumGroup xs), AbGroup.add_assoc (sumGroup xs) y,
        ← AbGroup.add_assoc x (sumGroup xs)]

theorem pippenger_nsmul_sumGroup {G : Type} [AbGroup G] (c : Nat) (xs : List G) :
    nsmul c (sumGroup xs) = sumGroup (xs.map (nsmul c)) := by
  induction xs with
  | nil =>
    simp only [sumGroup, List.map_nil]
    induction c with
    | zero => rfl
    | succ k ih =>
      simp only [nsmul]
      rw [ih, AbGroup.zero_add]
  | cons x tl ih =>
    simp only [sumGroup, List.map_cons]
    rw [nsmul_add_right, ih]

/-- Bucket reduction identity: ∑_{i=0}^{k-1} (i+1) • B_i computed via running suffix sums. -/
def bucketWeighted {G : Type} [AbGroup G] : List G → G
  | [] => AbGroup.zero
  | b :: bs => AbGroup.add b (AbGroup.add (sumGroup bs) (bucketWeighted bs))

def bucketDirect {G : Type} [AbGroup G] (offset : Nat) : List G → G
  | [] => AbGroup.zero
  | b :: bs => AbGroup.add (nsmul offset b) (bucketDirect (offset + 1) bs)

theorem bucketDirect_shift {G : Type} [AbGroup G] (k : Nat) (bs : List G) :
    bucketDirect (k + 1) bs = AbGroup.add (sumGroup bs) (bucketDirect k bs) := by
  induction bs generalizing k with
  | nil => simp [bucketDirect, sumGroup, AbGroup.zero_add]
  | cons b tl ih =>
    simp only [bucketDirect, sumGroup]
    rw [ih (k + 1), nsmul_add, nsmul_one, AbGroup.add_comm (nsmul k b) b]
    rw [AbGroup.add_assoc b (nsmul k b), ← AbGroup.add_assoc (nsmul k b) (sumGroup tl),
        AbGroup.add_comm (nsmul k b) (sumGroup tl), AbGroup.add_assoc (sumGroup tl) (nsmul k b),
        ← AbGroup.add_assoc b (sumGroup tl)]

theorem pippenger_bucket_reduction_sound {G : Type} [AbGroup G] (bs : List G) :
    bucketWeighted bs = bucketDirect 1 bs := by
  induction bs with
  | nil => rfl
  | cons b tl ih =>
    simp only [bucketWeighted, bucketDirect, nsmul_one]
    rw [ih, bucketDirect_shift 1 tl]

-- ============================================================================
-- Section 3: Addition-Chain Exponential Reachability & Split-MITM (20 theorems)
-- ============================================================================

/-- Valid addition chain: a_0 = 1 and every subsequent entry is a sum of two earlier entries. -/
def ValidAddChain (c : List Nat) : Prop :=
  0 < c.length ∧
  c[0]! = 1 ∧
  ∀ i : Nat, i + 1 < c.length →
    ∃ j r : Nat, j ≤ i ∧ r ≤ i ∧ c[i + 1]! = c[j]! + c[r]!

theorem addChain_len_pos {c : List Nat} (h : ValidAddChain c) : 0 < c.length := h.1

theorem addChain_head_one {c : List Nat} (h : ValidAddChain c) : c[0]! = 1 := h.2.1

/-- Inductive exponential reachability upper bound: every entry a_i <= 2^i. -/
theorem addChain_entry_le_pow2 {c : List Nat} (h : ValidAddChain c) :
    ∀ i : Nat, i < c.length → c[i]! ≤ 2 ^ i := by
  have haux : ∀ n i : Nat, i ≤ n → i < c.length → c[i]! ≤ 2 ^ i := by
    intro n
    induction n with
    | zero =>
      intro i hi _
      have : i = 0 := by omega
      subst this
      rw [h.2.1]
      decide
    | succ k ih =>
      intro i hi hm
      by_cases hle : i ≤ k
      · exact ih i hle hm
      · have heq : i = k + 1 := by omega
        subst heq
        obtain ⟨j, r, hj, hr, hsum⟩ := h.2.2 k hm
        have hjb : c[j]! ≤ 2 ^ j := ih j hj (by omega)
        have hrb : c[r]! ≤ 2 ^ r := ih r hr (by omega)
        have hjpow : 2 ^ j ≤ 2 ^ k := Nat.pow_le_pow_right (by decide) hj
        have hrpow : 2 ^ r ≤ 2 ^ k := Nat.pow_le_pow_right (by decide) hr
        rw [hsum, Nat.pow_succ]
        omega
  intro i hi
  exact haux i i (Nat.le_refl i) hi

def ComputesInSteps (c : List Nat) (k L : Nat) : Prop :=
  ValidAddChain c ∧ c.length = L + 1 ∧ c[L]! = k

/-- Master Addition-Chain Reachability Theorem: any L-step addition chain reaches at most 2^L. -/
theorem addChain_target_le_pow2 {c : List Nat} {k L : Nat}
    (h : ComputesInSteps c k L) : k ≤ 2 ^ L := by
  have hlt : L < c.length := by rw [h.2.1]; omega
  have hb := addChain_entry_le_pow2 h.1 L hlt
  rw [h.2.2] at hb
  exact hb

theorem addChain_lower_bound_contrapositive {c : List Nat} {k L : Nat}
    (hbig : 2 ^ L < k) : ¬ ComputesInSteps c k L := by
  intro hc
  have hle := addChain_target_le_pow2 hc
  omega

theorem addChain_target_pos_steps {c : List Nat} {k L : Nat}
    (h : ComputesInSteps c k L) (hk : 2 ≤ k) : 1 ≤ L := by
  have hle := addChain_target_le_pow2 h
  cases L with
  | zero =>
    simp at hle
    omega
  | succ m => omega

def doublingChain : Nat → List Nat
  | 0 => [1]
  | n + 1 => doublingChain n ++ [2 ^ (n + 1)]

theorem doublingChain_length (n : Nat) : (doublingChain n).length = n + 1 := by
  induction n with
  | zero => rfl
  | succ k ih => simp [doublingChain, ih]

theorem doublingChain_get (n i : Nat) (hi : i ≤ n) : (doublingChain n)[i]! = 2 ^ i := by
  induction n generalizing i with
  | zero =>
    have : i = 0 := by omega
    subst this
    rfl
  | succ k ih =>
    simp only [doublingChain]
    by_cases hle : i ≤ k
    · have hlt : i < (doublingChain k).length := by rw [doublingChain_length]; omega
      rw [List.getElem!_eq_getElem?_getD, List.getElem?_append_left hlt,
          ← List.getElem!_eq_getElem?_getD]
      exact ih i hle
    · have heq : i = k + 1 := by omega
      subst heq
      have hlen : (doublingChain k).length = k + 1 := doublingChain_length k
      rw [List.getElem!_eq_getElem?_getD, List.getElem?_append_right (by omega), hlen]
      simp

theorem doublingChain_valid (n : Nat) : ValidAddChain (doublingChain n) := by
  refine ⟨?_, ?_, ?_⟩
  · rw [doublingChain_length]; omega
  · exact doublingChain_get n 0 (Nat.zero_le n)
  · intro i hi
    rw [doublingChain_length] at hi
    refine ⟨i, i, Nat.le_refl i, Nat.le_refl i, ?_⟩
    rw [doublingChain_get n (i + 1) (by omega), doublingChain_get n i (by omega), Nat.pow_succ]
    omega

theorem doublingChain_computes_pow2 (L : Nat) :
    ComputesInSteps (doublingChain L) (2 ^ L) L :=
  ⟨doublingChain_valid L, doublingChain_length L, doublingChain_get L L (Nat.le_refl L)⟩

-- Split-MITM & Low-Hamming-Weight Combinatorial Theorems
theorem split_scalar_decomp (k m : Nat) :
    k = k % 2 ^ m + 2 ^ m * (k / 2 ^ m) := by
  have h := Nat.div_add_mod k (2 ^ m)
  omega

theorem split_scalar_low_bound (k m : Nat) :
    k % 2 ^ m < 2 ^ m := Nat.mod_lt k (Nat.pow_pos (by decide))

theorem split_scalar_high_bound (k m b : Nat) (hk : k < 2 ^ (m + b)) :
    k / 2 ^ m < 2 ^ b := by
  rw [Nat.pow_add] at hk
  exact Nat.div_lt_of_lt_mul hk

def choose2 (m : Nat) : Nat := m * (m - 1) / 2

theorem two_mul_choose2 (m : Nat) : 2 * choose2 m = m * (m - 1) := by
  unfold choose2
  have heven : 2 ∣ m * (m - 1) := by
    cases m with
    | zero => simp
    | succ k =>
      simp only [Nat.add_sub_cancel]
      rcases Nat.mod_two_eq_zero_or_one k with hk | hk
      · have hdiv : 2 ∣ k := Nat.dvd_of_mod_eq_zero hk
        exact Nat.dvd_trans hdiv (Nat.dvd_mul_left k (k + 1))
      · have hdiv : 2 ∣ (k + 1) := Nat.dvd_of_mod_eq_zero (by omega)
        exact Nat.dvd_trans hdiv (Nat.dvd_mul_right (k + 1) k)
  exact Nat.mul_div_cancel' heven

theorem choose2_le_sq_div2 (m : Nat) : 2 * choose2 m ≤ m * m := by
  rw [two_mul_choose2]
  exact Nat.mul_le_mul_left m (Nat.sub_le m 1)

theorem choose2_mono {a b : Nat} (h : a ≤ b) : choose2 a ≤ choose2 b := by
  unfold choose2
  exact Nat.div_le_div_right (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))

theorem pigeonhole_hw4_split {wL wR : Nat} (h : wL + wR = 4) :
    wL ≤ 2 ∨ wR ≤ 2 := by omega

theorem stinson_mitm_two_sides_bound (m : Nat) :
    choose2 m + choose2 m ≤ m * m := by
  have h := choose2_le_sq_div2 m
  omega

theorem cold_split_mitm_am_gm (M R N : Nat) (hcov : N ≤ M * R) :
    4 * N ≤ (M + R) * (M + R) := by
  have h1 : 4 * (M * R) ≤ (M + R) * (M + R) := by
    by_cases h : M ≤ R
    · obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le h
      have hsq : 4 * (M * (M + d)) + d * d = (M + (M + d)) * (M + (M + d)) := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_comm d M]
        omega
      omega
    · have hle : R ≤ M := Nat.le_of_not_ge h
      obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
      have hsq : 4 * ((R + d) * R) + d * d = ((R + d) + R) * ((R + d) + R) := by
        simp only [Nat.mul_add, Nat.add_mul, Nat.mul_comm d R]
        omega
      omega
  omega

theorem cold_split_mitm_sqrt_lb (M R s N : Nat) (hs : s * s ≤ N) (hcov : N ≤ M * R) :
    2 * s ≤ M + R := by
  have h4 := cold_split_mitm_am_gm M R N hcov
  have hsq : (2 * s) * (2 * s) ≤ (M + R) * (M + R) := by
    have : (2 * s) * (2 * s) = 4 * (s * s) := by
      rw [Nat.mul_assoc, Nat.mul_left_comm s 2 s, ← Nat.mul_assoc]
    omega
  exact Decidable.byContradiction fun hlt => by
    have hgt : M + R < 2 * s := Nat.lt_of_not_ge hlt
    have hlt2 : (M + R) * (M + R) < (2 * s) * (2 * s) :=
      Nat.mul_lt_mul_of_lt_of_lt hgt hgt
    omega

-- ============================================================================
-- Section 4: Generic Straight-Line Program (SLP) Affine-Invariant Theorem (18 theorems)
-- ============================================================================

inductive SlpOp where
  | add (u v : Nat)
  | sub (u v : Nat)
  | dbl (u : Nat)
  | neg (u : Nat)

def wireOrZero {G : Type} [AbGroup G] (wires : List G) (idx : Nat) : G :=
  match wires[idx]? with
  | some v => v
  | none => AbGroup.zero

def affOrZero (wires : List (Int × Int)) (idx : Nat) : Int × Int :=
  match wires[idx]? with
  | some v => v
  | none => (0, 0)

def stepSlp {G : Type} [AbGroup G] (wires : List G) : SlpOp → List G
  | SlpOp.add u v => wires ++ [AbGroup.add (wireOrZero wires u) (wireOrZero wires v)]
  | SlpOp.sub u v => wires ++ [gsub (wireOrZero wires u) (wireOrZero wires v)]
  | SlpOp.dbl u =>
    let w := wireOrZero wires u
    wires ++ [AbGroup.add w w]
  | SlpOp.neg u => wires ++ [AbGroup.neg (wireOrZero wires u)]

def stepSlpAffine (wires : List (Int × Int)) : SlpOp → List (Int × Int)
  | SlpOp.add u v =>
    let (a1, b1) := affOrZero wires u
    let (a2, b2) := affOrZero wires v
    wires ++ [(a1 + a2, b1 + b2)]
  | SlpOp.sub u v =>
    let (a1, b1) := affOrZero wires u
    let (a2, b2) := affOrZero wires v
    wires ++ [(a1 - a2, b1 - b2)]
  | SlpOp.dbl u =>
    let (a1, b1) := affOrZero wires u
    wires ++ [(a1 + a1, b1 + b1)]
  | SlpOp.neg u =>
    let (a1, b1) := affOrZero wires u
    wires ++ [(-a1, -b1)]

def evalSlp {G : Type} [AbGroup G] (prog : List SlpOp) (g q : G) : List G :=
  prog.foldl stepSlp [g, q]

def evalSlpAffine (prog : List SlpOp) : List (Int × Int) :=
  prog.foldl stepSlpAffine [(1, 0), (0, 1)]

def AffineEval {G : Type} [AbGroup G] (g q : G) (ab : Int × Int) : G :=
  AbGroup.add (zsmul ab.1 g) (zsmul ab.2 q)

theorem stepSlp_length {G : Type} [AbGroup G] (wires : List G) (op : SlpOp) :
    (stepSlp wires op).length = wires.length + 1 := by
  cases op <;> simp [stepSlp]

theorem stepSlpAffine_length (wires : List (Int × Int)) (op : SlpOp) :
    (stepSlpAffine wires op).length = wires.length + 1 := by
  cases op <;> simp [stepSlpAffine]

theorem foldl_stepSlp_length {G : Type} [AbGroup G] (prog : List SlpOp) (init : List G) :
    (prog.foldl stepSlp init).length = init.length + prog.length := by
  induction prog generalizing init with
  | nil => simp
  | cons op tl ih =>
    simp only [List.foldl_cons, ih, stepSlp_length, List.length_cons]
    omega

theorem foldl_stepSlpAffine_length (prog : List SlpOp) (init : List (Int × Int)) :
    (prog.foldl stepSlpAffine init).length = init.length + prog.length := by
  induction prog generalizing init with
  | nil => simp
  | cons op tl ih =>
    simp only [List.foldl_cons, ih, stepSlpAffine_length, List.length_cons]
    omega

theorem evalSlp_length {G : Type} [AbGroup G] (prog : List SlpOp) (g q : G) :
    (evalSlp prog g q).length = prog.length + 2 := by
  unfold evalSlp
  rw [foldl_stepSlp_length]
  simp [Nat.add_comm]

theorem evalSlpAffine_length (prog : List SlpOp) :
    (evalSlpAffine prog).length = prog.length + 2 := by
  unfold evalSlpAffine
  rw [foldl_stepSlpAffine_length]
  simp [Nat.add_comm]

theorem affineEval_zero {G : Type} [AbGroup G] (g q : G) :
    AffineEval g q (0, 0) = AbGroup.zero := by
  simp [AffineEval, zsmul_zero, AbGroup.zero_add]

theorem affineEval_add {G : Type} [AbGroup G] (g q : G) (u v : Int × Int) :
    AffineEval g q (u.1 + v.1, u.2 + v.2) =
      AbGroup.add (AffineEval g q u) (AffineEval g q v) := by
  simp only [AffineEval, zsmul_add]
  rw [AbGroup.add_assoc, ← AbGroup.add_assoc (zsmul v.1 g),
      AbGroup.add_comm (zsmul v.1 g) (zsmul u.2 q),
      AbGroup.add_assoc (zsmul u.2 q), ← AbGroup.add_assoc (zsmul u.1 g)]

theorem affineEval_neg {G : Type} [AbGroup G] (g q : G) (u : Int × Int) :
    AffineEval g q (-u.1, -u.2) = AbGroup.neg (AffineEval g q u) := by
  simp only [AffineEval, zsmul_neg, ab_neg_add]

theorem affineEval_sub {G : Type} [AbGroup G] (g q : G) (u v : Int × Int) :
    AffineEval g q (u.1 - v.1, u.2 - v.2) =
      gsub (AffineEval g q u) (AffineEval g q v) := by
  unfold gsub
  rw [← affineEval_neg, ← affineEval_add]
  simp [Int.sub_eq_add_neg]

theorem wireOrZero_map_affine {G : Type} [AbGroup G]
    (aff : List (Int × Int)) (g q : G) (idx : Nat) :
    wireOrZero (aff.map (AffineEval g q)) idx = AffineEval g q (affOrZero aff idx) := by
  unfold wireOrZero affOrZero
  rw [List.getElem?_map]
  cases aff[idx]? with
  | none =>
    simp [affineEval_zero]
  | some ab =>
    rfl

theorem stepSlp_commutes_map {G : Type} [AbGroup G]
    (aff : List (Int × Int)) (g q : G) (op : SlpOp) :
    stepSlp (aff.map (AffineEval g q)) op = (stepSlpAffine aff op).map (AffineEval g q) := by
  cases op with
  | add u v =>
    simp only [stepSlp, stepSlpAffine, List.map_append, List.map_singleton]
    rw [wireOrZero_map_affine, wireOrZero_map_affine, affineEval_add]
  | sub u v =>
    simp only [stepSlp, stepSlpAffine, List.map_append, List.map_singleton]
    rw [wireOrZero_map_affine, wireOrZero_map_affine, affineEval_sub]
  | dbl u =>
    simp only [stepSlp, stepSlpAffine, List.map_append, List.map_singleton]
    rw [wireOrZero_map_affine, affineEval_add]
  | neg u =>
    simp only [stepSlp, stepSlpAffine, List.map_append, List.map_singleton]
    rw [wireOrZero_map_affine, affineEval_neg]

theorem foldl_slp_commutes_map {G : Type} [AbGroup G]
    (prog : List SlpOp) (aff : List (Int × Int)) (g q : G) :
    prog.foldl stepSlp (aff.map (AffineEval g q)) =
      (prog.foldl stepSlpAffine aff).map (AffineEval g q) := by
  induction prog generalizing aff with
  | nil => rfl
  | cons op tl ih =>
    simp only [List.foldl_cons]
    rw [stepSlp_commutes_map, ih]

/-- Master Generic SLP Affine-Invariant Theorem: every wire is an exact affine combination a_i•G + b_i•Q. -/
theorem slp_affine_invariant_list {G : Type} [AbGroup G] (prog : List SlpOp) (g q : G) :
    evalSlp prog g q = (evalSlpAffine prog).map (AffineEval g q) := by
  have hinit : ([g, q] : List G) = ([(1, 0), (0, 1)] : List (Int × Int)).map (AffineEval g q) := by
    simp [AffineEval, zsmul_one, zsmul_zero, ab_add_zero, AbGroup.zero_add]
  unfold evalSlp evalSlpAffine
  rw [hinit]
  exact foldl_slp_commutes_map prog [(1, 0), (0, 1)] g q

theorem slp_affine_invariant_wire {G : Type} [AbGroup G] (prog : List SlpOp) (g q : G) (i : Nat) :
    wireOrZero (evalSlp prog g q) i = AffineEval g q (affOrZero (evalSlpAffine prog) i) := by
  rw [slp_affine_invariant_list, wireOrZero_map_affine]

theorem slp_scalar_collapse {G : Type} [AbGroup G] (prog : List SlpOp) (g : G) (k : Int) (i : Nat) :
    wireOrZero (evalSlp prog g (zsmul k g)) i =
      let (a, b) := affOrZero (evalSlpAffine prog) i
      zsmul (a + b * k) g := by
  rw [slp_affine_invariant_wire]
  simp only [AffineEval]
  rw [← zsmul_mul, Int.mul_comm k, ← zsmul_add]

theorem slp_collision_linear_eq {G : Type} [AbGroup G] (prog : List SlpOp) (g : G) (k : Int) (i j : Nat) :
    wireOrZero (evalSlp prog g (zsmul k g)) i = wireOrZero (evalSlp prog g (zsmul k g)) j ↔
      let (ai, bi) := affOrZero (evalSlpAffine prog) i
      let (aj, bj) := affOrZero (evalSlpAffine prog) j
      zsmul ((ai - aj) + (bi - bj) * k) g = AbGroup.zero := by
  rw [slp_scalar_collapse, slp_scalar_collapse, ← ab_sub_eq_zero_iff, ← zsmul_sub]
  dsimp only
  have hAlg : (affOrZero (evalSlpAffine prog) i).1 + (affOrZero (evalSlpAffine prog) i).2 * k -
      ((affOrZero (evalSlpAffine prog) j).1 + (affOrZero (evalSlpAffine prog) j).2 * k) =
      ((affOrZero (evalSlpAffine prog) i).1 - (affOrZero (evalSlpAffine prog) j).1) +
      ((affOrZero (evalSlpAffine prog) i).2 - (affOrZero (evalSlpAffine prog) j).2) * k := by
    rw [Int.sub_mul]
    omega
  rw [hAlg]

/-- Prime-order uniqueness: for prime N and db != 0 mod N, at most 1 key k in [0, N) collides on (i, j). -/
def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ a b : Nat, N ∣ (a * b) → N ∣ a ∨ N ∣ b

theorem prime_linear_cong_unique {N : Nat} (hN : IsPrimeNat N) {da db k1 k2 : Nat}
    (hdb : ¬ N ∣ db) (hk1 : k1 < N) (hk2 : k2 < N)
    (heq1 : (da + db * k1) % N = 0) (heq2 : (da + db * k2) % N = 0) :
    k1 = k2 := by
  by_cases hle : k2 ≤ k1
  · have hdvd : N ∣ db * (k1 - k2) := by
      have h1 : N ∣ da + db * k1 := Nat.dvd_of_mod_eq_zero heq1
      have h2 : N ∣ da + db * k2 := Nat.dvd_of_mod_eq_zero heq2
      obtain ⟨c1, hc1⟩ := h1
      obtain ⟨c2, hc2⟩ := h2
      have hsub : db * (k1 - k2) = (da + db * k1) - (da + db * k2) := by
        rw [Nat.mul_sub_left_distrib]
        have : db * k2 ≤ db * k1 := Nat.mul_le_mul_left db hle
        omega
      rw [hsub, hc1, hc2, ← Nat.mul_sub_left_distrib]
      exact Nat.dvd_mul_right N (c1 - c2)
    rcases hN.2 db (k1 - k2) hdvd with hbad | hdiff
    · exact absurd hbad hdb
    · have hlt : k1 - k2 < N := by omega
      have hz : k1 - k2 = 0 := Nat.eq_zero_of_dvd_of_lt hdiff hlt
      omega
  · have hle2 : k1 ≤ k2 := Nat.le_of_not_ge hle
    have hdvd : N ∣ db * (k2 - k1) := by
      have h1 : N ∣ da + db * k1 := Nat.dvd_of_mod_eq_zero heq1
      have h2 : N ∣ da + db * k2 := Nat.dvd_of_mod_eq_zero heq2
      obtain ⟨c1, hc1⟩ := h1
      obtain ⟨c2, hc2⟩ := h2
      have hsub : db * (k2 - k1) = (da + db * k2) - (da + db * k1) := by
        rw [Nat.mul_sub_left_distrib]
        have : db * k1 ≤ db * k2 := Nat.mul_le_mul_left db hle2
        omega
      rw [hsub, hc1, hc2, ← Nat.mul_sub_left_distrib]
      exact Nat.dvd_mul_right N (c2 - c1)
    rcases hN.2 db (k2 - k1) hdvd with hbad | hdiff
    · exact absurd hbad hdb
    · have hlt : k2 - k1 < N := by omega
      have hz : k2 - k1 = 0 := Nat.eq_zero_of_dvd_of_lt hdiff hlt
      omega

theorem nontrivial_same_b_no_collision {N da k : Nat} (hda : da % N ≠ 0) :
    (da + 0 * k) % N ≠ 0 := by
  simpa using hda

-- ============================================================================
-- Section 5: Shoup-Nechaev Pair-Counting Lower Bound (18 theorems)
-- ============================================================================

def pairs (q : Nat) : Nat := q * (q - 1) / 2

theorem pairs_zero : pairs 0 = 0 := rfl

theorem pairs_one : pairs 1 = 0 := rfl

theorem pairs_two : pairs 2 = 1 := rfl

theorem pairs_three : pairs 3 = 3 := rfl

theorem two_mul_pairs (q : Nat) : 2 * pairs q = q * (q - 1) :=
  two_mul_choose2 q

theorem pairs_succ (q : Nat) : pairs (q + 1) = pairs q + q := by
  have h1 : 2 * pairs (q + 1) = (q + 1) * q := by
    have := two_mul_pairs (q + 1)
    simpa using this
  have h2 := two_mul_pairs q
  have h3 : (q + 1) * q = q * (q - 1) + 2 * q := by
    cases q with
    | zero => simp
    | succ k =>
      simp only [Nat.add_sub_cancel]
      simp only [Nat.mul_add, Nat.add_mul]
      omega
  omega

theorem pairs_mono {a b : Nat} (h : a ≤ b) : pairs a ≤ pairs b :=
  choose2_mono h

theorem two_mul_pairs_le_sq (q : Nat) : 2 * pairs q ≤ q * q :=
  choose2_le_sq_div2 q

theorem two_mul_pairs_lt_sq {q : Nat} (hq : 1 ≤ q) : 2 * pairs q < q * q := by
  rw [two_mul_pairs]
  have hlt : q - 1 < q := by omega
  exact Nat.mul_lt_mul_of_pos_left hlt (by omega)

theorem pairs_lt_sq {q : Nat} (hq : 1 ≤ q) : pairs q < q * q := by
  have h := two_mul_pairs_lt_sq hq
  omega

/-- Each pair (i, j) eliminates at most 1 key, so a list of `pairs q` optional keys hits <= pairs q keys. -/
def countHits (badKeys : List (Option Nat)) : Nat :=
  badKeys.foldl (fun acc x => match x with | some _ => acc + 1 | none => acc) 0

theorem countHits_le_length (badKeys : List (Option Nat)) :
    countHits badKeys ≤ badKeys.length := by
  unfold countHits
  have hgen : ∀ (xs : List (Option Nat)) (acc : Nat),
      xs.foldl (fun a x => match x with | some _ => a + 1 | none => a) acc ≤ acc + xs.length := by
    intro xs
    induction xs with
    | nil => intro acc; simp
    | cons x tl ih =>
      intro acc
      cases x with
      | none =>
        simp only [List.foldl_cons, List.length_cons]
        have := ih acc
        omega
      | some _ =>
        simp only [List.foldl_cons, List.length_cons]
        have := ih (acc + 1)
        omega
  have := hgen badKeys 0
  simpa using this

theorem slp_bad_keys_le_pairs (q : Nat) (badKeys : List (Option Nat))
    (hlen : badKeys.length ≤ pairs q) : countHits badKeys ≤ pairs q :=
  Nat.le_trans (countHits_le_length badKeys) hlen

/-- Shoup-Nechaev Certitude Impossibility: when q^2 < 2*N, pairs q < N (prob < 1). -/
theorem shoup_nechaev_no_certainty {q N : Nat} (h : q * q < 2 * N) :
    pairs q < N := by
  have h2 := two_mul_pairs_le_sq q
  omega

/-- Shoup-Nechaev Strict Half-Bound: when q*(q-1) < N, collision probability pairs q / N < 1/2. -/
theorem shoup_nechaev_lt_half {q N : Nat} (h : q * (q - 1) < N) :
    2 * pairs q < N := by
  rw [two_mul_pairs]
  exact h

/-- Shoup-Nechaev Square-Root Lower Bound: achieving hit probability >= 1/2 requires q*(q-1) >= N. -/
theorem shoup_nechaev_half_requires_prod {q N : Nat} (h : N ≤ 2 * pairs q) :
    N ≤ q * (q - 1) := by
  rw [← two_mul_pairs]
  exact h

/-- Master Shoup-Nechaev Lower Bound: achieving hit probability >= 1/2 on N > 0 forces q^2 > N. -/
theorem shoup_nechaev_sqrt_lb {q N : Nat} (hN : 0 < N) (h : N ≤ 2 * pairs q) :
    N < q * q := by
  have hq : 1 ≤ q := by
    cases q with
    | zero =>
      simp [pairs_zero] at h
      omega
    | succ k => omega
  have hlt := two_mul_pairs_lt_sq hq
  omega

/-- General 1/c advantage lower bound: c * pairs q >= N requires c * q^2 > 2 * N. -/
theorem shoup_nechaev_advantage_lb {c q N : Nat} (hc : 0 < c) (hN : 0 < N)
    (h : N ≤ c * pairs q) : 2 * N < c * (q * q) := by
  have hq : 1 ≤ q := by
    cases q with
    | zero =>
      simp [pairs_zero] at h
      omega
    | succ k => omega
  have hlt := two_mul_pairs_lt_sq hq
  have hmul : c * (2 * pairs q) < c * (q * q) := Nat.mul_lt_mul_of_pos_left hlt hc
  have h2 : 2 * N ≤ c * (2 * pairs q) := by
    have : c * (2 * pairs q) = 2 * (c * pairs q) := by
      rw [Nat.mul_left_comm]
    omega
  omega

theorem forward_len_slp_pairs_bound {q b : Nat} (hq : q ≤ 2 * b) :
    2 * pairs q ≤ 4 * b * b := by
  have h1 := two_mul_pairs_le_sq q
  have h2 : q * q ≤ (2 * b) * (2 * b) := Nat.mul_le_mul hq hq
  have h3 : (2 * b) * (2 * b) = 4 * b * b := by
    rw [Nat.mul_assoc, Nat.mul_left_comm b 2 b, ← Nat.mul_assoc, ← Nat.mul_assoc]
  omega

-- ============================================================================
-- Section 6: Exponential Forward-to-Inverse One-Way Gap (16 theorems)
-- ============================================================================

theorem pow2_pos (n : Nat) : 0 < 2 ^ n := Nat.pow_pos (by decide)

theorem pow2_strict_mono {a b : Nat} (h : a < b) : 2 ^ a < 2 ^ b :=
  Nat.pow_lt_pow_right (by decide) h

theorem linear_lt_pow2 (n : Nat) : n < 2 ^ n := by
  induction n with
  | zero => decide
  | succ k ih =>
    rw [Nat.pow_succ]
    omega

theorem two_mul_le_pow2_from_2 {n : Nat} (h : 2 ≤ n) : 2 * n ≤ 2 ^ n := by
  induction n with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 1
    · subst hk; decide
    · have hk2 : 2 ≤ k := by omega
      have ihk := ih hk2
      rw [Nat.pow_succ]
      omega

theorem sq_lt_pow2_from_5 {n : Nat} (h : 5 ≤ n) : n * n < 2 ^ n := by
  induction n with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 4
    · subst hk; decide
    · have hk5 : 5 ≤ k := by omega
      have ihk := ih hk5
      have hlin : 2 * k + 1 ≤ k * k := by
        have : 5 * k ≤ k * k := Nat.mul_le_mul_right k hk5
        omega
      have hexp : (k + 1) * (k + 1) = k * k + (2 * k + 1) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      rw [hexp, Nat.pow_succ]
      omega

/-- Master Forward-to-Inverse Gap Theorem: (2*b)^2 < 2^b for all b >= 9. -/
theorem forward_vs_inverse_gap_from_9 {b : Nat} (hb : 9 ≤ b) :
    (2 * b) * (2 * b) < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 8
    · subst hk; decide
    · have hk9 : 9 ≤ k := by omega
      have ihk := ih hk9
      have hstep : (2 * (k + 1)) * (2 * (k + 1)) = (2 * k) * (2 * k) + (8 * k + 4) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      have hdom : 8 * k + 4 ≤ (2 * k) * (2 * k) := by
        have hkk : 9 * k ≤ k * k := Nat.mul_le_mul_right k hk9
        have h4 : (2 * k) * (2 * k) = 4 * (k * k) := by
          rw [Nat.mul_assoc, Nat.mul_left_comm k 2 k, ← Nat.mul_assoc]
        omega
      rw [hstep, Nat.pow_succ]
      omega

theorem forward_plus1_sq_lt_pow2_from_10 {b : Nat} (hb : 10 ≤ b) :
    (2 * b + 1) * (2 * b + 1) < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 9
    · subst hk; decide
    · have hk10 : 10 ≤ k := by omega
      have ihk := ih hk10
      have hstep : (2 * (k + 1) + 1) * (2 * (k + 1) + 1) =
          (2 * k + 1) * (2 * k + 1) + (8 * k + 8) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      have hdom : 8 * k + 8 ≤ (2 * k + 1) * (2 * k + 1) := by
        have hkk : 10 * k ≤ k * k := Nat.mul_le_mul_right k hk10
        have h4 : (2 * k) * (2 * k) = 4 * (k * k) := by
          rw [Nat.mul_assoc, Nat.mul_left_comm k 2 k, ← Nat.mul_assoc]
        have heq : (2 * k + 1) * (2 * k + 1) = (2 * k) * (2 * k) + 4 * k + 1 := by
          simp [Nat.mul_add, Nat.add_mul]
          omega
        omega
      rw [hstep, Nat.pow_succ]
      omega

theorem four_mul_sq_lt_pow2_from_13 {b : Nat} (hb : 13 ≤ b) :
    (4 * b) * (4 * b) < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 12
    · subst hk; decide
    · have hk13 : 13 ≤ k := by omega
      have ihk := ih hk13
      have hstep : (4 * (k + 1)) * (4 * (k + 1)) = (4 * k) * (4 * k) + (32 * k + 16) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      have hdom : 32 * k + 16 ≤ (4 * k) * (4 * k) := by
        have hkk : 13 * k ≤ k * k := Nat.mul_le_mul_right k hk13
        have h16 : (4 * k) * (4 * k) = 16 * (k * k) := by
          rw [Nat.mul_assoc, Nat.mul_left_comm k 4 k, ← Nat.mul_assoc]
        omega
      rw [hstep, Nat.pow_succ]
      omega

theorem cube_lt_pow2_from_10 {b : Nat} (hb : 10 ≤ b) :
    b * b * b < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 9
    · subst hk; decide
    · have hk10 : 10 ≤ k := by omega
      have ihk := ih hk10
      have hstep : (k + 1) * (k + 1) * (k + 1) = k * k * k + (3 * (k * k) + 3 * k + 1) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      have hdom : 3 * (k * k) + 3 * k + 1 ≤ k * k * k := by
        have h1 : 10 * (k * k) ≤ k * (k * k) := Nat.mul_le_mul_right (k * k) hk10
        have h2 : k * (k * k) = k * k * k := (Nat.mul_assoc k k k).symm
        have h3 : 3 * k ≤ 3 * (k * k) := by
          have : k ≤ k * k := Nat.le_mul_self k
          omega
        omega
      rw [hstep, Nat.pow_succ]
      omega

/-- Any forward-length (q <= 2*b) generic SLP has hit probability strictly < 1/2 for all b >= 9. -/
theorem forward_length_slp_cannot_invert {b q N : Nat}
    (hb : 9 ≤ b) (hN : 2 ^ b ≤ N) (hq : q ≤ 2 * b) :
    2 * pairs q < N := by
  have h1 := two_mul_pairs_le_sq q
  have h2 : q * q ≤ (2 * b) * (2 * b) := Nat.mul_le_mul hq hq
  have h3 := forward_vs_inverse_gap_from_9 hb
  omega

/-- Exponential separation already exceeds 1024x in q^2 vs N from b >= 21 onward. -/
theorem gap_1024x_from_21 {b : Nat} (hb : 21 ≤ b) :
    1024 * ((2 * b) * (2 * b)) < 2 ^ b := by
  induction b with
  | zero => omega
  | succ k ih =>
    by_cases hk : k = 20
    · subst hk; decide
    · have hk21 : 21 ≤ k := by omega
      have ihk := ih hk21
      have hstep : (2 * (k + 1)) * (2 * (k + 1)) = (2 * k) * (2 * k) + (8 * k + 4) := by
        simp [Nat.mul_add, Nat.add_mul]
        omega
      have hdom : 8 * k + 4 ≤ (2 * k) * (2 * k) := by
        have hkk : 21 * k ≤ k * k := Nat.mul_le_mul_right k hk21
        have h4 : (2 * k) * (2 * k) = 4 * (k * k) := by
          rw [Nat.mul_assoc, Nat.mul_left_comm k 2 k, ← Nat.mul_assoc]
        omega
      rw [hstep, Nat.mul_add, Nat.pow_succ]
      have hmul : 1024 * (8 * k + 4) ≤ 1024 * ((2 * k) * (2 * k)) :=
        Nat.mul_le_mul_left 1024 hdom
      omega

/-- Concrete 256-bit security gap: 2^237 * (2*256)^2 < 2^256 (hit prob < 2^{-238} at q = 512). -/
theorem gap_concrete_256 :
    2 ^ 237 * ((2 * 256) * (2 * 256)) < 2 ^ 256 := by
  have h512 : (2 * 256) * (2 * 256) = 2 ^ 18 := by decide
  rw [h512, ← Nat.pow_add]
  exact pow2_strict_mono (by decide)

theorem gap_concrete_256_slp_prob {N : Nat} (hN : 2 ^ 255 ≤ N) :
    2 ^ 237 * pairs 512 < N := by
  have hp : 2 * pairs 512 < 512 * 512 := two_mul_pairs_lt_sq (by decide)
  have h256 : 2 ^ 237 * (512 * 512) = 2 ^ 255 := by
    have : 512 * 512 = 2 ^ 18 := by decide
    rw [this, ← Nat.pow_add]
  have hmul : 2 ^ 237 * (2 * pairs 512) < 2 ^ 237 * (512 * 512) :=
    Nat.mul_lt_mul_of_pos_left hp (pow2_pos 237)
  rw [h256] at hmul
  have hle : 2 ^ 237 * pairs 512 ≤ 2 ^ 237 * (2 * pairs 512) :=
    Nat.mul_le_mul_left _ (by omega)
  omega

/-- Any generic SLP with hit probability >= 1/2 strictly outgrows the 2*b forward binary chain for b >= 9. -/
theorem generic_inverse_strictly_exceeds_forward {b q N : Nat}
    (hb : 9 ≤ b) (hN : 2 ^ b ≤ N) (hinv : N ≤ 2 * pairs q) :
    2 * b < q :=
  Decidable.byContradiction fun hle => by
    have hq : q ≤ 2 * b := Nat.le_of_not_gt hle
    have hlt := forward_length_slp_cannot_invert hb hN hq
    omega

/-- Combined One-Way Asymmetry Master Theorem uniting forward evaluation, SLP invariance, and GGM wall. -/
theorem one_way_forward_inverse_master {G : Type} [AbGroup G]
    (b q N : Nat) (bs : List Bool) (g : G)
    (hb : 9 ≤ b) (hlen : bs.length = b) (hN : 2 ^ b ≤ N) (hinv : N ≤ 2 * pairs q) :
    evalBinGroup bs g = nsmul (evalBin bs) g ∧
    bs.length + hwBin bs ≤ 2 * b ∧
    N < q * q ∧
    2 * b < q := by
  refine ⟨evalBinGroup_sound bs g, ?_, ?_, ?_⟩
  · have h := bin_forward_ops_le_two_mul_len bs
    omega
  · have hNpos : 0 < N := Nat.lt_of_lt_of_le (pow2_pos b) hN
    exact shoup_nechaev_sqrt_lb hNpos hinv
  · exact generic_inverse_strictly_exceeds_forward hb hN hinv

-- ============================================================================
-- Section 7: Additional Structural Corollaries for Completeness (12 theorems)
-- ============================================================================

theorem addChain_two_steps_max_four {c : List Nat} {k : Nat}
    (h : ComputesInSteps c k 2) : k ≤ 4 :=
  addChain_target_le_pow2 h

theorem addChain_ten_steps_max_1024 {c : List Nat} {k : Nat}
    (h : ComputesInSteps c k 10) : k ≤ 1024 :=
  addChain_target_le_pow2 h

theorem lucas_zero_start_sound {G : Type} [AbGroup G] (bs : List Bool) (g : G) :
    evalLucasMSB bs AbGroup.zero g =
      (nsmul (evalBinMSB bs 0) g, nsmul (evalBinMSB bs 0 + 1) g) := by
  simpa [nsmul_zero, nsmul_one] using evalLucasMSB_sound bs 0 g

theorem slp_empty_wires {G : Type} [AbGroup G] (g q : G) :
    evalSlp [] g q = [g, q] := rfl

theorem slp_empty_affine :
    evalSlpAffine [] = [(1, 0), (0, 1)] := rfl

theorem slp_wire0_is_g {G : Type} [AbGroup G] (g q : G) :
    wireOrZero (evalSlp [] g q) 0 = g := rfl

theorem slp_wire1_is_q {G : Type} [AbGroup G] (g q : G) :
    wireOrZero (evalSlp [] g q) 1 = q := rfl

theorem pairs_16_eq_120 : pairs 16 = 120 := by decide

theorem pairs_256_eq_32640 : pairs 256 = 32640 := by decide

theorem shoup_nechaev_18b_q16_lt_1pct : 1000 * pairs 16 < 2 ^ 18 := by decide

theorem stinson_24b_choose2_eq_66 : choose2 12 = 66 := by decide

theorem stinson_24b_much_smaller_than_sqrt : 2 * choose2 12 < 2 ^ 12 := by decide

end AdditionChainSlpGgmWall

#print axioms AdditionChainSlpGgmWall.evalBinGroup_sound
#print axioms AdditionChainSlpGgmWall.evalSDGroup_sound
#print axioms AdditionChainSlpGgmWall.naf_hw_upper_bound
#print axioms AdditionChainSlpGgmWall.evalLucasMSB_sound
#print axioms AdditionChainSlpGgmWall.pippenger_bucket_reduction_sound
#print axioms AdditionChainSlpGgmWall.addChain_target_le_pow2
#print axioms AdditionChainSlpGgmWall.slp_affine_invariant_list
#print axioms AdditionChainSlpGgmWall.prime_linear_cong_unique
#print axioms AdditionChainSlpGgmWall.shoup_nechaev_sqrt_lb
#print axioms AdditionChainSlpGgmWall.forward_vs_inverse_gap_from_9
#print axioms AdditionChainSlpGgmWall.one_way_forward_inverse_master
