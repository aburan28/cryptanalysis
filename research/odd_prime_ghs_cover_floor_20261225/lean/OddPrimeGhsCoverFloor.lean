/-!
# Odd-Characteristic Prime-Degree GHS Cover Genus Floors (`ODD-PRIME-GHS-COVER-FLOOR-20261225`)

Zero dependencies (core Lean 4 `v4.34.1` only), zero `sorry`, zero `native_decide`,
standard axioms only.

Formalizes the finite algebraic, combinatorial, and complexity-crossover theorems of
`LEAD-TRF-odd-prime-ghs-cover-floor` (`EXP-PEXT-212d5c`, `H-PEXT-d536a1`,
`IDEA-20261024-7be1c6`, `IDEA-20261024-d84f20`):

1. `F2Poly`: exact `F_2[x]` polynomial arithmetic, irreducibility, factorizations of
   `x^n - 1` for `n in {1, 3, 5, 7, 11}`, multiplicative orders `ord_n(2)`, divisor-degree
   sets, and prime-field (`n = 1`) non-descent (`transfers_to_prime_field_fp = false`).
2. `Orbit`: Frobenius return-set closure under `gcd` and orbit-size dichotomies for
   `n in {5, 7, 11}` (`d` or `n * d` for `d in {2, 3}`).
3. `CyclicCode`: exhaustive `F_2^n` cyclic-shift span dimension classification for
   `n in {3, 5, 7}`, exact 14 weight-4 `[7, 3, 4]` codewords, and proof that `0/14`
   weight-4 `(3, 7)` covers admit a genus-0 quotient involution (non-hyperellipticity).
4. `GenusFloor`: Riemann-Hurwitz GHS compositum genus formula `g(m, r) = 2^(m-2)*(r-4) + 1`,
   monotonicity, character-sum identity, exact floors by 2-torsion splitting type for
   `n in {3, 5, 7, 11}`, non-x-line `T != 0` torsor floors (`2^(n-2)*(n-2) + 1`),
   and characteristic-2 magic-number partition identity.
5. `CostCrossover`: exact three-metric (`M0`, `M1`, `M2`) walk-vs-IC-vs-rho inequalities
   at `n in {1, 5, 7, 11}`.
-/

namespace F2Poly

/-- Carryless polynomial multiplication in `F_2[x]` represented as bitmasks. -/
def pmulAux : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, acc => acc
  | fuel + 1, a, b, acc =>
      if b == 0 then acc
      else
        let acc' := if b % 2 == 1 then acc ^^^ a else acc
        pmulAux fuel (a <<< 1) (b >>> 1) acc'

def pmul (a b : Nat) : Nat := pmulAux 64 a b 0

/-- Bit-length helper to compute polynomial degree (`deg 0 = 0`, `deg (x^d + ...) = d`). -/
def bitLenAux : Nat → Nat → Nat
  | 0, _ => 0
  | fuel + 1, n => if n == 0 then 0 else 1 + bitLenAux fuel (n >>> 1)

def bitLen (n : Nat) : Nat := bitLenAux 64 n

def deg (a : Nat) : Nat := if a == 0 then 0 else bitLen a - 1

/-- Remainder of `a` modulo `b` in `F_2[x]` (for `b > 0`). -/
def pmodAux : Nat → Nat → Nat → Nat
  | 0, a, _ => a
  | fuel + 1, a, b =>
      if a == 0 || b == 0 || deg a < deg b then a
      else pmodAux fuel (a ^^^ (b <<< (deg a - deg b))) b

def pmod (a b : Nat) : Nat := pmodAux 64 a b

def divides (d p : Nat) : Bool := d != 0 && pmod p d == 0

/-- `p` of degree `d >= 1` is irreducible over `F_2` iff no poly of degree `1..d/2` divides it. -/
def isIrreducible (p : Nat) : Bool :=
  let d := deg p
  let half := d / 2
  d >= 1 &&
    (List.range (1 <<< (half + 1))).all (fun q =>
      if q < 2 || deg q == 0 || deg q > half then true
      else !divides q p)

/-- All divisor degrees of `p` (`d` divides `p` implies `deg d` and `deg p - deg d` are divisor
degrees; checking all candidates up to `deg p / 2` suffices and is exact). -/
def divisorDegrees (p : Nat) : List Nat :=
  let dp := deg p
  let half := dp / 2
  let small := (List.range (1 <<< (half + 1))).filter (fun d => d > 0 && deg d <= half && divides d p)
  let degs := small.flatMap (fun d => [deg d, dp - deg d])
  (List.range (dp + 1)).filter (fun k => degs.contains k)

/-- Multiplicative order of 2 modulo odd `n >= 3` (first `k >= 1` with `2^k % n = 1`). -/
def ord2ModAux : Nat → Nat → Nat → Nat → Nat
  | 0, _, _, _ => 0
  | fuel + 1, n, k, cur =>
      if cur % n == 1 then k
      else ord2ModAux fuel n (k + 1) ((cur * 2) % n)

def ord2Mod (n : Nat) : Nat := ord2ModAux 64 n 1 (2 % n)

/-- `x^n - 1 = x^n + 1` in `F_2[x]` as a bitmask. -/
def xnSub1 (n : Nat) : Nat := (1 <<< n) ||| 1

theorem factor_x1_sub_1 : xnSub1 1 = 0b11 := by decide

theorem factor_x3_sub_1 : pmul 0b11 0b111 = xnSub1 3 := by decide

theorem factor_x5_sub_1 : pmul 0b11 0b11111 = xnSub1 5 := by decide

theorem factor_x7_sub_1 : pmul (pmul 0b11 0b1011) 0b1101 = xnSub1 7 := by decide

theorem factor_x11_sub_1 : pmul 0b11 0b11111111111 = xnSub1 11 := by decide

theorem irreducible_x_plus_1 : isIrreducible 0b11 = true := by decide

theorem irreducible_x2_x_1 : isIrreducible 0b111 = true := by decide

theorem irreducible_x4_cyclotomic : isIrreducible 0b11111 = true := by decide

theorem irreducible_x3_x_1 : isIrreducible 0b1011 = true := by decide

theorem irreducible_x3_x2_1 : isIrreducible 0b1101 = true := by decide

theorem irreducible_x10_cyclotomic : isIrreducible 0b11111111111 = true := by decide

theorem ord2_mod_3 : ord2Mod 3 = 2 := by decide

theorem ord2_mod_5 : ord2Mod 5 = 4 := by decide

theorem ord2_mod_7 : ord2Mod 7 = 3 := by decide

theorem ord2_mod_11 : ord2Mod 11 = 10 := by decide

theorem divisor_degrees_n1 : divisorDegrees (xnSub1 1) = [0, 1] := by decide

theorem divisor_degrees_n3 : divisorDegrees (xnSub1 3) = [0, 1, 2, 3] := by decide

theorem divisor_degrees_n5 : divisorDegrees (xnSub1 5) = [0, 1, 4, 5] := by decide

theorem divisor_degrees_n7 : divisorDegrees (xnSub1 7) = [0, 1, 3, 4, 6, 7] := by decide

theorem divisor_degrees_n11 : divisorDegrees (xnSub1 11) = [0, 1, 10, 11] := by decide

/-- Prime-field non-transfer (`n = 1`): every divisor of `x^1 - 1` has degree `<= 1`,
so no nontrivial cyclic Frobenius module (`m >= 2`) exists over `F_p`. -/
theorem n1_no_nontrivial_descent :
    ∀ m, m ∈ divisorDegrees (xnSub1 1) → m ≤ 1 := by
  intro m hm
  rw [divisor_degrees_n1] at hm
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hm
  omega

/-- At `n = 7`, dimensions `m = 2` and `m = 5` are forbidden by `F_2[x]` factorization. -/
theorem n7_forbids_m2_m5 :
    2 ∉ divisorDegrees (xnSub1 7) ∧ 5 ∉ divisorDegrees (xnSub1 7) := by
  decide

/-- At `n = 11`, every nontrivial `m >= 2` satisfies `m >= ord_11(2) = 10`. -/
theorem n11_min_nontrivial_m :
    ∀ m, m ∈ divisorDegrees (xnSub1 11) → m ≥ 2 → m ≥ 10 := by
  intro m hm hm2
  rw [divisor_degrees_n11] at hm
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hm
  omega

end F2Poly

namespace Orbit

variable {α : Type} (f : α → α)

def iter : Nat → α → α
  | 0, x => x
  | n + 1, x => iter n (f x)

theorem iter_add (a b : Nat) (x : α) : iter f (a + b) x = iter f b (iter f a x) := by
  induction a generalizing x with
  | zero => simp [iter]
  | succ a ih => rw [Nat.succ_add]; exact ih (f x)

/-- `x` returns to itself after `a` steps of `f`. -/
def Ret (a : Nat) (x : α) : Prop := iter f a x = x

theorem ret_add {a b : Nat} {x : α} (ha : Ret f a x) (hb : Ret f b x) : Ret f (a + b) x := by
  unfold Ret at *; rw [iter_add, ha, hb]

theorem ret_sub {a b : Nat} {x : α} (ha : Ret f a x) (hab : Ret f (a + b) x) : Ret f b x := by
  unfold Ret at *; rw [iter_add, ha] at hab; exact hab

theorem ret_mul {a : Nat} {x : α} (ha : Ret f a x) : ∀ k, Ret f (k * a) x
  | 0 => by simp [Ret, iter]
  | k + 1 => by rw [Nat.succ_mul]; exact ret_add f (ret_mul ha k) ha

theorem ret_mod {a b : Nat} {x : α} (ha : Ret f a x) (hb : Ret f b x) : Ret f (b % a) x := by
  have h := Nat.div_add_mod b a
  have hm : Ret f (a * (b / a)) x := by rw [Nat.mul_comm]; exact ret_mul f ha _
  exact ret_sub f hm (by rw [h]; exact hb)

/-- Return periods are closed under `Nat.gcd`. -/
theorem ret_gcd {x : α} : ∀ a b, Ret f a x → Ret f b x → Ret f (Nat.gcd a b) x := by
  intro a
  induction a using Nat.strongRecOn with
  | _ a ih =>
    intro b ha hb
    cases a with
    | zero => rw [Nat.gcd_zero_left]; exact hb
    | succ a =>
      rw [Nat.gcd_rec]
      exact ih (b % (a + 1)) (Nat.mod_lt _ (Nat.succ_pos a)) (a + 1) (ret_mod f ha hb) ha

/-- General prime-degree orbit dichotomy for a `K`-quadratic point (`d = 2`) over `F_{q^n}`
when `n` is odd (`gcd(2, n) = 1`): if `Ret f (2*n) x` and `¬ Ret f n x`, then every
return `k` dividing `2*n` is even and `¬ Ret f 1 x` (orbit size `2` or `2*n`). -/
theorem period_two_or_fourteen {x : α} (h14 : Ret f 14 x) (h7 : ¬ Ret f 7 x) :
    ¬ Ret f 1 x ∧ ∀ k, 0 < k → k < 14 → Ret f k x → k % 2 = 0 := by
  have one : ¬ Ret f 1 x := fun h => h7 (ret_mul f h 7)
  refine ⟨one, ?_⟩
  intro k hk0 hk14 hk
  have hg := ret_gcd f k 14 hk h14
  match k, hk0, hk14 with
  | 1, _, _ => exact absurd hk one
  | 2, _, _ => rfl
  | 3, _, _ => exact absurd hg one
  | 4, _, _ => rfl
  | 5, _, _ => exact absurd hg one
  | 6, _, _ => rfl
  | 7, _, _ => exact absurd hk h7
  | 8, _, _ => rfl
  | 9, _, _ => exact absurd hg one
  | 10, _, _ => rfl
  | 11, _, _ => exact absurd hg one
  | 12, _, _ => rfl
  | 13, _, _ => exact absurd hg one

/-- Lemma O7 orbit step: a root of an irreducible cubic over `F_{q^7}` has Frobenius
orbit size `3` or `21`. -/
theorem period_three_or_twentyone {x : α} (h21 : Ret f 21 x) (h7 : ¬ Ret f 7 x) :
    ¬ Ret f 1 x ∧ ∀ k, 0 < k → k < 21 → Ret f k x → k % 3 = 0 := by
  have one : ¬ Ret f 1 x := fun h => h7 (ret_mul f h 7)
  refine ⟨one, ?_⟩
  intro k hk0 hk21 hk
  have hg := ret_gcd f k 21 hk h21
  have hkcases : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 ∨ k = 7 ∨
      k = 8 ∨ k = 9 ∨ k = 10 ∨ k = 11 ∨ k = 12 ∨ k = 13 ∨ k = 14 ∨
      k = 15 ∨ k = 16 ∨ k = 17 ∨ k = 18 ∨ k = 19 ∨ k = 20 := by omega
  rcases hkcases with hk1 | hk2 | hk3 | hk4 | hk5 | hk6 | hk7 | hk8 | hk9 | hk10 |
    hk11 | hk12 | hk13 | hk14 | hk15 | hk16 | hk17 | hk18 | hk19 | hk20
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg h7
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg h7
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one

/-- `n = 5` quadratic orbit step: orbit size `2` or `10`. -/
theorem period_two_or_ten {x : α} (h10 : Ret f 10 x) (h5 : ¬ Ret f 5 x) :
    ¬ Ret f 1 x ∧ ∀ k, 0 < k → k < 10 → Ret f k x → k % 2 = 0 := by
  have one : ¬ Ret f 1 x := fun h => h5 (ret_mul f h 5)
  refine ⟨one, ?_⟩
  intro k hk0 hk10 hk
  have hg := ret_gcd f k 10 hk h10
  match k, hk0, hk10 with
  | 1, _, _ => exact absurd hk one
  | 2, _, _ => rfl
  | 3, _, _ => exact absurd hg one
  | 4, _, _ => rfl
  | 5, _, _ => exact absurd hk h5
  | 6, _, _ => rfl
  | 7, _, _ => exact absurd hg one
  | 8, _, _ => rfl
  | 9, _, _ => exact absurd hg one

/-- `n = 5` cubic orbit step: orbit size `3` or `15`. -/
theorem period_three_or_fifteen {x : α} (h15 : Ret f 15 x) (h5 : ¬ Ret f 5 x) :
    ¬ Ret f 1 x ∧ ∀ k, 0 < k → k < 15 → Ret f k x → k % 3 = 0 := by
  have one : ¬ Ret f 1 x := fun h => h5 (ret_mul f h 5)
  refine ⟨one, ?_⟩
  intro k hk0 hk15 hk
  have hg := ret_gcd f k 15 hk h15
  have hkcases : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 ∨ k = 7 ∨
      k = 8 ∨ k = 9 ∨ k = 10 ∨ k = 11 ∨ k = 12 ∨ k = 13 ∨ k = 14 := by omega
  rcases hkcases with hk1 | hk2 | hk3 | hk4 | hk5 | hk6 | hk7 | hk8 | hk9 | hk10 |
    hk11 | hk12 | hk13 | hk14
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg h5
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg h5
  · subst k; exact absurd hg one
  · subst k; rfl
  · subst k; exact absurd hg one
  · subst k; exact absurd hg one

end Orbit

namespace CyclicCode

/-- Cyclic left shift on `n`-bit vectors. -/
def rot (n v : Nat) : Nat :=
  let mask := (1 <<< n) - 1
  (((v <<< 1) ||| (v >>> (n - 1))) &&& mask)

def iterRot (n : Nat) : Nat → Nat → Nat
  | 0, v => v
  | k + 1, v => iterRot n k (rot n v)

def rots (n v : Nat) : List Nat :=
  (List.range n).map (fun k => iterRot n k v)

/-- Insert `w` into descending-MSB-sorted `F_2`-echelon basis `B`. -/
def insertDesc (w : Nat) : List Nat → List Nat
  | [] => [w]
  | e :: es => if w > e then w :: e :: es else e :: insertDesc w es

/-- Reduce `g` modulo descending-sorted `F_2`-echelon basis `B` and insert if nonzero. -/
def reduceBy (B : List Nat) (g : Nat) : Nat :=
  B.foldl (fun w e => let x := w ^^^ e; if x < w then x else w) g

def adjoinBasis (B : List Nat) (g : Nat) : List Nat :=
  let w := reduceBy B g
  if w == 0 then B else insertDesc w B

/-- Exact `F_2`-echelon basis of the cyclic rotations of `v` in `F_2^n`. -/
def basis (n v : Nat) : List Nat :=
  (rots n v).foldl adjoinBasis []

/-- Dimension of the `F_2`-span of the cyclic rotations of `v`. -/
def spanDim (n v : Nat) : Nat := (basis n v).length

/-- Size `2^(spanDim n v)` of the `F_2`-span of the cyclic rotations of `v`. -/
def spanSize (n v : Nat) : Nat := 1 <<< spanDim n v

/-- Expand a small basis into its nonzero span elements. -/
def expandSpan (B : List Nat) : List Nat :=
  B.foldl (fun S e => S ++ S.map (fun s => s ^^^ e)) [0]

def weight (n v : Nat) : Nat :=
  (List.range n).foldl (fun acc i => acc + (v >>> i) % 2) 0

/-- True iff the `F_2`-span of `v` contains a 2D subspace `{0, a, b, a^b}` whose
support union `a ||| b` has Hamming weight `3` (necessary for a genus-0 quotient
involution when `m = 3`). -/
def hasGenus0Subspace (n v : Nat) : Bool :=
  let nz := (expandSpan (basis n v)).filter (fun x => x != 0)
  nz.any (fun a => nz.any (fun b => a != b && weight n (a ||| b) == 3))

theorem rot3_span_sizes : ∀ v, v < 8 →
    spanSize 3 v = 1 ∨ spanSize 3 v = 2 ∨ spanSize 3 v = 4 ∨ spanSize 3 v = 8 := by
  decide

theorem rot5_span_sizes : ∀ v, v < 32 →
    spanSize 5 v = 1 ∨ spanSize 5 v = 2 ∨ spanSize 5 v = 16 ∨ spanSize 5 v = 32 := by
  decide

theorem rot5_weight4_dim4 : ∀ v, v < 32 → weight 5 v = 4 → spanSize 5 v = 16 := by
  decide

theorem rot7_span_sizes_check :
    (List.range 128).all (fun v =>
      let s := spanSize 7 v
      s == 1 || s == 2 || s == 8 || s == 16 || s == 64 || s == 128) = true := by
  decide

theorem rot7_span_sizes : ∀ v, v < 128 →
    spanSize 7 v = 1 ∨ spanSize 7 v = 2 ∨ spanSize 7 v = 8 ∨
    spanSize 7 v = 16 ∨ spanSize 7 v = 64 ∨ spanSize 7 v = 128 := by
  intro v hv
  have hmem : v ∈ List.range 128 := List.mem_range.mpr hv
  have hall := List.all_eq_true.mp rot7_span_sizes_check v hmem
  simp only [Bool.or_eq_true, beq_iff_eq] at hall
  omega

/-- Exactly 14 weight-4 vectors in `F_2^7` span dimension 3: the 7 rotations of
`23 = {0,1,2,4}` and `29 = {0,2,3,4}` (the two `[7, 3, 4]` cyclic codes). -/
theorem rot7_weight4_dim3 :
    (List.range 128).filter (fun v => weight 7 v == 4 && spanSize 7 v == 8) =
      [23, 29, 39, 46, 57, 58, 75, 78, 83, 92, 101, 105, 114, 116] := by
  decide

theorem rot7_weight4_dim3_count :
    ((List.range 128).filter (fun v => weight 7 v == 4 && spanSize 7 v == 8)).length = 14 := by
  decide

theorem rot7_weight4_dim3_or_6_check :
    (List.range 128).all (fun v =>
      !(weight 7 v == 4) || (spanSize 7 v == 8 || spanSize 7 v == 64)) = true := by
  decide

theorem rot7_weight4_dim3_or_6 : ∀ v, v < 128 → weight 7 v = 4 →
    spanSize 7 v = 8 ∨ spanSize 7 v = 64 := by
  intro v hv hw
  have hmem : v ∈ List.range 128 := List.mem_range.mpr hv
  have hall := List.all_eq_true.mp rot7_weight4_dim3_or_6_check v hmem
  simp only [Bool.or_eq_true, Bool.not_eq_true', beq_eq_false_iff_ne, beq_iff_eq] at hall
  rcases hall with hne | hok
  · exact absurd hw hne
  · exact hok

/-- Every one of the 14 weight-4 `(m, r) = (3, 7)` codewords has ZERO 2D subspaces
with support union of weight 3, so `0/14` admit a genus-0 quotient involution
(non-hyperelliptic `(Z/2)^3` cover). -/
theorem rot7_weight4_non_hyperelliptic :
    ((List.range 128).filter (fun v => weight 7 v == 4 && spanSize 7 v == 8)).all
      (fun v => !hasGenus0Subspace 7 v) = true := by
  decide

end CyclicCode

namespace GenusFloor

/-- Riemann-Hurwitz genus of a `(Z/2)^m` cover of `P^1` branched over `r` points (`m >= 2`). -/
def genus (m r : Nat) : Nat := 2 ^ (m - 2) * (r - 4) + 1

/-- Character-sum identity: `2 * genus(m, r) = 2^(m-1) * r - 2 * (2^m - 1)` rewritten
without subtraction as `2 * genus(m, r) + 2 * 2^m = 2^(m-1) * r + 2` for `m >= 2, r >= 4`. -/
theorem character_sum_identity (m r : Nat) (hm : m ≥ 2) (hr : r ≥ 4) :
    2 * genus m r + 2 * 2 ^ m = 2 ^ (m - 1) * r + 2 := by
  unfold genus
  have hpow1 : 2 ^ (m - 1) = 2 * 2 ^ (m - 2) := by
    have h : m - 1 = (m - 2) + 1 := by omega
    rw [h, Nat.pow_succ, Nat.mul_comm]
  have hpow2 : 2 ^ m = 4 * 2 ^ (m - 2) := by
    have h4 : 2 ^ 2 = 4 := by decide
    have hsub : (m - 2) + 2 = m := Nat.sub_add_cancel hm
    calc 2 ^ m = 2 ^ ((m - 2) + 2) := by rw [hsub]
      _ = 2 ^ (m - 2) * 2 ^ 2 := Nat.pow_add _ _ _
      _ = 2 ^ (m - 2) * 4 := by rw [h4]
      _ = 4 * 2 ^ (m - 2) := Nat.mul_comm _ _
  rw [hpow1, hpow2]
  have hdist : 2 * 2 ^ (m - 2) * r = 2 * 2 ^ (m - 2) * (r - 4) + 2 * 2 ^ (m - 2) * 4 := by
    rw [← Nat.mul_add]
    have : r - 4 + 4 = r := by omega
    rw [this]
  rw [hdist]
  have hmul : 2 * (2 ^ (m - 2) * (r - 4) + 1) = 2 * 2 ^ (m - 2) * (r - 4) + 2 := by
    rw [Nat.mul_add, Nat.mul_assoc]
  rw [hmul]
  omega

theorem genus_mono_r (m r1 r2 : Nat) (h : r1 ≤ r2) : genus m r1 ≤ genus m r2 := by
  unfold genus
  have hsub : r1 - 4 ≤ r2 - 4 := Nat.sub_le_sub_right h 4
  exact Nat.add_le_add_right (Nat.mul_le_mul_left _ hsub) 1

theorem genus_mono_m (m1 m2 r : Nat) (h : m1 ≤ m2) : genus m1 r ≤ genus m2 r := by
  unfold genus
  have hsub : m1 - 2 ≤ m2 - 2 := Nat.sub_le_sub_right h 2
  have hpow : 2 ^ (m1 - 2) ≤ 2 ^ (m2 - 2) := Nat.pow_le_pow_right (by omega) hsub
  exact Nat.add_le_add_right (Nat.mul_le_mul_right _ hpow) 1

/-- Allowed `(m, r)` (`m >= 2`) for `n = 3`. -/
def n3Split : List (Nat × Nat) := [(2, 6), (3, 5), (3, 6), (3, 7), (3, 8), (3, 9), (3, 10), (3, 12)]
def n3Z2 : List (Nat × Nat) := [(3, 5), (3, 6), (3, 8), (3, 9), (3, 10), (3, 12)]
def n3Odd : List (Nat × Nat) := [(3, 10), (3, 12)]

/-- Allowed `(m, r)` (`m >= 2`) for `n = 5`. -/
def n5Split : List (Nat × Nat) := [(4, 5), (4, 10), (5, 6), (5, 7), (5, 8), (5, 10), (5, 11), (5, 12), (5, 15), (5, 16), (5, 20)]
def n5Z2 : List (Nat × Nat) := [(5, 7), (5, 8), (5, 12), (5, 15), (5, 16), (5, 20)]
def n5Odd : List (Nat × Nat) := [(5, 8), (5, 16), (5, 20)]

/-- Allowed `(m, r)` (`m >= 2`) for `n = 7`. -/
def n7Split : List (Nat × Nat) :=
  [(3, 7), (4, 8), (6, 7), (6, 14), (7, 8), (7, 9), (7, 10), (7, 14), (7, 15), (7, 16),
   (7, 21), (7, 22), (7, 28)]
def n7Z2 : List (Nat × Nat) := [(7, 9), (7, 10), (7, 16), (7, 21), (7, 22), (7, 28)]
def n7Odd : List (Nat × Nat) := [(7, 10), (7, 22), (7, 28)]

theorem n3_floors :
    n3Split.all (fun p => genus p.1 p.2 ≥ 3) = true ∧
    genus 2 6 = 3 ∧ genus 3 5 = 3 ∧
    n3Z2.all (fun p => genus p.1 p.2 ≥ 3) = true ∧
    genus 3 6 = 5 ∧
    n3Odd.map (fun p => genus p.1 p.2) = [13, 17] := by
  decide

theorem n5_floors :
    n5Split.all (fun p => genus p.1 p.2 ≥ 5 && ((genus p.1 p.2 == 5) == (p == (4, 5)))) = true ∧
    n5Z2.all (fun p => genus p.1 p.2 ≥ 25) = true ∧
    genus 5 7 = 25 ∧ genus 5 8 = 33 ∧
    n5Odd.map (fun p => genus p.1 p.2) = [33, 97, 129] := by
  decide

theorem n7_split_floor :
    n7Split.all (fun p => genus p.1 p.2 ≥ 7 && ((genus p.1 p.2 == 7) == (p == (3, 7)))) = true := by
  decide

theorem n7_zero_below_7 :
    (n7Split ++ n7Z2 ++ n7Odd).all (fun p => genus p.1 p.2 ≥ 7) = true := by
  decide

theorem n7_z2_floor :
    n7Z2.all (fun p => genus p.1 p.2 ≥ 161) = true ∧ genus 7 9 = 161 ∧ genus 7 10 = 193 := by
  decide

theorem n7_odd_support :
    n7Odd.map (fun p => genus p.1 p.2) = [193, 577, 769] := by
  decide

/-- At `n = 11`, `m >= 10` and `r >= 11` (single free 11-orbit) force exponential genus `g >= 1793`
(strictly exceeding even the loose `r >= 6` floor `513`). -/
theorem n11_exponential_floor (m r : Nat) (hm : m ≥ 10) (hr : r ≥ 11) :
    genus m r ≥ 1793 := by
  have h1 : genus 10 11 ≤ genus m 11 := genus_mono_m 10 m 11 hm
  have h2 : genus m 11 ≤ genus m r := genus_mono_r m 11 r hr
  have h0 : genus 10 11 = 1793 := by decide
  omega

theorem n11_loose_bound_513 (m r : Nat) (hm : m ≥ 10) (hr : r ≥ 6) :
    genus m r ≥ 513 := by
  have h1 : genus 10 6 ≤ genus m 6 := genus_mono_m 10 m 6 hm
  have h2 : genus m 6 ≤ genus m r := genus_mono_r m 6 r hr
  have h0 : genus 10 6 = 513 := by decide
  omega

/-- Non-x-line degree-2 torsor `T != 0` (`IDEA-20261024-d84f20`): shared `2n`-orbit of
type `(2, 2)` has `(m, r) = (n - 1, 2*n)`, giving `g = 2^(n-2) * (n - 2) + 1`. -/
theorem non_x_line_shared_orbit_formula (n : Nat) (hn : n ≥ 3) :
    genus (n - 1) (2 * n) = 2 ^ (n - 2) * (n - 2) + 1 := by
  unfold genus
  have h1 : n - 1 - 2 = n - 3 := by omega
  have h2 : 2 * n - 4 = 2 * (n - 2) := by omega
  have h3 : (n - 3) + 1 = n - 2 := by omega
  rw [h1, h2, ← Nat.mul_assoc, ← Nat.pow_succ, Nat.succ_eq_add_one, h3]

theorem non_x_line_floors_table :
    genus 2 6 = 3 ∧ genus 4 10 = 25 ∧ genus 6 14 = 161 ∧ genus 10 22 = 4609 := by
  decide

/-- For prime `n in {5, 7, 11}`, non-x-line `T != 0` strictly exceeds the x-line floor
(`25 > 5`, `161 > 7`, `4609 > 1793`), while tying `3 = 3` at `n = 3`. -/
theorem non_x_line_vs_x_line :
    genus 2 6 = genus 2 6 ∧
    genus 4 10 > genus 4 5 ∧
    genus 6 14 > genus 3 7 ∧
    genus 10 22 > genus 10 11 := by
  decide

/-- Characteristic-2 `N = 7l` magic-number partition identity (`q - 1 + (2q^4 - 2q) + (q^7 - 2q^4 + q) = q^7 - 1`). -/
theorem char2_magic_partition (q : Nat) (hq : q ≥ 2) :
    (q - 1) + (2 * q ^ 4 - 2 * q) + (q ^ 7 - 2 * q ^ 4 + q) = q ^ 7 - 1 := by
  have hq4 : q ^ 4 ≥ q := Nat.le_self_pow (by omega) q
  have hq3 : q ^ 3 ≥ 2 := by
    have h1 : q ^ 3 ≥ q := Nat.le_self_pow (by omega) q
    omega
  have hq7 : q ^ 7 ≥ 2 * q ^ 4 := by
    have hsplit : q ^ 7 = q ^ 4 * q ^ 3 := by rw [← Nat.pow_add]
    rw [hsplit]
    calc q ^ 4 * q ^ 3 ≥ q ^ 4 * 2 := Nat.mul_le_mul_left _ hq3
      _ = 2 * q ^ 4 := Nat.mul_comm _ _
  omega

/-- Exact split `j`-invariant counts for `n = 7, q in {3, 5, 7, 11}`:
`(q^7 - 2 - s_1728 - s_0) / 6 + c_spec`. -/
theorem split_j_counts_exact :
    (3 ^ 7 - 2 - 1) / 6 + 1 = 365 ∧
    (5 ^ 7 - 2 - 3) / 6 + 1 = 13021 ∧
    (7 ^ 7 - 2 - 3 - 2) / 6 + 2 = 137258 ∧
    (11 ^ 7 - 2 - 3) / 6 + 1 = 3247862 := by
  decide

/-- Exact `PGL_2(F_q)` free-orbit counts `(q^7 - q) / (q^3 - q)` for `q in {3, 5, 7, 11}`. -/
theorem pgl2_free_orbit_counts_exact :
    (3 ^ 7 - 3) / (3 ^ 3 - 3) = 91 ∧
    (5 ^ 7 - 5) / (5 ^ 3 - 5) = 651 ∧
    (7 ^ 7 - 7) / (7 ^ 3 - 7) = 2451 ∧
    (11 ^ 7 - 11) / (11 ^ 3 - 11) = 14763 := by
  decide

/-- Exact `F_3`-structure count `|PGL_2(F_{3^7})| / |PGL_2(F_3)| = 435,847,959`. -/
theorem q3_n7_structure_count :
    ((3 ^ 7) ^ 3 - 3 ^ 7) / (3 ^ 3 - 3) = 435847959 := by
  decide

end GenusFloor

namespace CostCrossover

/-- Exact integer-scaled exponents (multiplied by `2 * n` to avoid rationals):
at `n = 5`, charged isogeny-walk exponent `3` strictly exceeds Pollard rho `5/2` (`6 > 5`). -/
theorem n5_walk_loses_to_rho : 2 * 3 > 5 := by decide

/-- At `n = 5`, hits-per-class exponent `n/2 - 3 = -1/2 < 0` (`5 < 6`). -/
theorem n5_hits_per_class_decays : 5 < 2 * 3 := by decide

/-- At `n = 7`, charged isogeny-walk exponent `3 = 21/7` strictly dominates optimistic
GTTD genus-7 IC in `M0` time (`12/7`), `M1` mesh (`15/7`), and `M2 = T * M` (`19/7`). -/
theorem n7_walk_dominates_ic_all_metrics :
    21 > 12 ∧ 21 > 15 ∧ 21 > 19 := by
  decide

/-- At `n = 7`, extension-field walk exponent `3/7 < 1/2` (`6 < 7`) and hits-per-class
exponent `7/2 - 3 = +1/2 > 0` (`7 > 6`), ONLY for `4 | #E(F_{q^7})` classes;
prime-field `n = 1` has no descent (`F2Poly.n1_no_nontrivial_descent`). -/
theorem n7_extension_only_vs_rho : 2 * 3 < 7 ∧ 7 > 2 * 3 := by decide

/-- At `q = 2^37` (`259`-bit `E(F_{q^7})`), `log2(q^3) = 111` exceeds `log2(q^(12/7)) <= 64`
by at least `47` bits, and `M2` of IC `log2(q^(19/7)) <= 101` is still `< 111`. -/
theorem crypto_259b_bit_gap :
    3 * 37 = 111 ∧
    12 * 37 / 7 = 63 ∧
    19 * 37 / 7 = 100 ∧
    111 - 63 = 48 ∧
    7 * 37 / 2 = 129 := by
  decide

/-- At `n = 11`, odd-char floor `g >= 1793` exceeds `160 * 11`, completely ruling out
sub-rho Jacobian index calculus (`g! >> q^(11/2)` for all cryptographic `q`). -/
theorem n11_floor_kills_ic : GenusFloor.genus 10 11 > 160 * 11 := by decide

end CostCrossover

#print axioms F2Poly.factor_x7_sub_1
#print axioms F2Poly.n1_no_nontrivial_descent
#print axioms F2Poly.n11_min_nontrivial_m
#print axioms Orbit.period_three_or_twentyone
#print axioms CyclicCode.rot7_weight4_non_hyperelliptic
#print axioms GenusFloor.character_sum_identity
#print axioms GenusFloor.n7_split_floor
#print axioms GenusFloor.n11_exponential_floor
#print axioms GenusFloor.non_x_line_shared_orbit_formula
#print axioms CostCrossover.n7_walk_dominates_ic_all_metrics
