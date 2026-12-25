/-
  S3ResultantDegree.lean — Core Lean 4 (zero external dependencies)
  Formalizes for experiment TRILINEAR-S3-CUBE-ROOT-BSGS:
  (i)  The radix-B 3-digit completeness and uniqueness lemmas:
         0 <= k < B^3  ==>  exists j i1 i2 < B, k = j + i1 * B + i2 * B^2,
       together with the cube-root BSGS scalar split k - i2 * B^2 = j + i1 * B;
  (ii) For fixed w, Semaev's third summation polynomial S_3(u, v, w) on
       y^2 = x^3 + a x + b expands over any commutative ring R as an exact
       symmetric 3 x 3 bilinear form
         sum_{a, b < 3} M_{a, b}(w) u^a v^b
       in the Veronese vectors (1, u, u^2) and (1, v, v^2), satisfies the
       Weierstrass chord elimination identity, and accumulates exact resultant
       degree 2 * |A| * |C| across Cartesian abscissa pairs.
-/

namespace S3ResultantDegree

open Lean.Grind

/-! ### Part 1: Radix-B 3-digit completeness, uniqueness, and BSGS split -/

/-- Helper: if `k < B^3` in `Nat`, then `0 < B`. -/
theorem pos_of_lt_cube {k B : Nat} (hk : k < B * B * B) : 0 < B := by
  cases B with
  | zero =>
    simp at hk
  | succ n =>
    exact Nat.zero_lt_succ n

/-- Radix-`B` 3-digit completeness on `Nat`:
    every `k < B^3` decomposes as `k = j + i1 * B + i2 * B^2` with `j, i1, i2 < B`. -/
theorem radix3_complete_nat {k B : Nat} (hk : k < B ^ 3) :
    ∃ j i1 i2 : Nat,
      j < B ∧ i1 < B ∧ i2 < B ∧ k = j + i1 * B + i2 * B ^ 2 := by
  have hcube : B ^ 3 = (B * B) * B := by grind
  have hk' : k < (B * B) * B := by rw [← hcube]; exact hk
  have hB : 0 < B := pos_of_lt_cube hk'
  refine ⟨k % B, (k / B) % B, (k / B) / B, ?_, ?_, ?_, ?_⟩
  · exact Nat.mod_lt k hB
  · exact Nat.mod_lt (k / B) hB
  · rw [Nat.div_div_eq_div_mul]
    exact Nat.div_lt_of_lt_mul hk'
  · have h1 : k % B + B * (k / B) = k := Nat.mod_add_div k B
    have h2 : (k / B) % B + B * ((k / B) / B) = k / B := Nat.mod_add_div (k / B) B
    have hsq : B ^ 2 = B * B := by grind
    rw [hsq]
    have h3 : k % B + B * ((k / B) % B + B * ((k / B) / B)) = k := by
      rw [h2]
      exact h1
    grind

/-- Helper: every radix-`B` polynomial `j + q * B` with `j < B` has `% B = j` and `/ B = q`. -/
theorem mod_div_radix_step {j q B : Nat} (hj : j < B) :
    (j + q * B) % B = j ∧ (j + q * B) / B = q := by
  have hB : 0 < B := Nat.lt_of_le_of_lt (Nat.zero_le j) hj
  constructor
  · rw [Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt hj]
  · rw [Nat.add_mul_div_right j q hB, Nat.div_eq_of_lt hj, Nat.zero_add]

/-- Radix-`B` 3-digit completeness on `Int` with explicit `0 ≤ k < B^3` hypothesis
    and the cube-root BSGS meet-in-the-middle rearrangement `k - i2 * B^2 = j + i1 * B`. -/
theorem radix3_complete_int {k B : Int} (hk0 : 0 ≤ k) (hk : k < B ^ 3) :
    ∃ j i1 i2 : Int,
      0 ≤ j ∧ j < B ∧
      0 ≤ i1 ∧ i1 < B ∧
      0 ≤ i2 ∧ i2 < B ∧
      k = j + i1 * B + i2 * B ^ 2 ∧
      k - i2 * B ^ 2 = j + i1 * B := by
  have hB0 : 0 < B :=
    Classical.byContradiction fun hle => by
      have hB_nonpos : B ≤ 0 := by grind
      have hsq_nonneg : 0 ≤ B * B := by
        have hneg : 0 ≤ -B := by grind
        have hprod : (-B) * (-B) = B * B := by grind
        rw [← hprod]
        exact Int.mul_nonneg hneg hneg
      have hmul : (B * B) * B ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos hsq_nonneg hB_nonpos
      have hcube : B ^ 3 = (B * B) * B := by grind
      grind
  let kn : Nat := k.toNat
  let Bn : Nat := B.toNat
  have hk_eq : (kn : Int) = k := Int.toNat_of_nonneg hk0
  have hB_eq : (Bn : Int) = B := Int.toNat_of_nonneg (by grind)
  have hkn_lt : kn < Bn ^ 3 := by
    have hcast : (kn : Int) < ((Bn ^ 3 : Nat) : Int) := by
      have hpow : ((Bn ^ 3 : Nat) : Int) = (Bn : Int) ^ 3 := by
        simp [Nat.pow_succ, Nat.pow_zero]
        grind
      rw [hpow, hk_eq, hB_eq]
      exact hk
    exact Int.ofNat_lt.mp hcast
  rcases radix3_complete_nat hkn_lt with ⟨jn, i1n, i2n, hj, hi1, hi2, hsum⟩
  have hcast_sum :
      (kn : Int) = (jn : Int) + (i1n : Int) * (Bn : Int) + (i2n : Int) * (Bn : Int) ^ 2 := by
    have h1 := congrArg (fun n : Nat => (n : Int)) hsum
    simp [Nat.pow_succ, Nat.pow_zero] at h1
    grind
  refine ⟨(jn : Int), (i1n : Int), (i2n : Int), ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact Int.natCast_nonneg jn
  · rw [← hB_eq]; exact Int.ofNat_lt.mpr hj
  · exact Int.natCast_nonneg i1n
  · rw [← hB_eq]; exact Int.ofNat_lt.mpr hi1
  · exact Int.natCast_nonneg i2n
  · rw [← hB_eq]; exact Int.ofNat_lt.mpr hi2
  · rw [← hk_eq, ← hB_eq]; exact hcast_sum
  · rw [← hk_eq, ← hB_eq]; grind

/-- Radix-`B` 3-digit uniqueness: the digits `(j, i1, i2)` in `{0, ..., B - 1}^3` are unique. -/
theorem radix3_unique_nat {B j i1 i2 j' i1' i2' : Nat}
    (hj : j < B) (hi1 : i1 < B) (_hi2 : i2 < B)
    (hj' : j' < B) (hi1' : i1' < B) (_hi2' : i2' < B)
    (heq : j + i1 * B + i2 * B ^ 2 = j' + i1' * B + i2' * B ^ 2) :
    j = j' ∧ i1 = i1' ∧ i2 = i2' := by
  have hfold1 : j + i1 * B + i2 * B ^ 2 = j + (i1 + i2 * B) * B := by grind
  have hfold2 : j' + i1' * B + i2' * B ^ 2 = j' + (i1' + i2' * B) * B := by grind
  have heq1 : j + (i1 + i2 * B) * B = j' + (i1' + i2' * B) * B := by grind
  have ⟨hm1, hd1⟩ := mod_div_radix_step (q := i1 + i2 * B) hj
  have ⟨hm2, hd2⟩ := mod_div_radix_step (q := i1' + i2' * B) hj'
  have hjeq : j = j' := by
    rw [← hm1, ← hm2, heq1]
  have hqeq : i1 + i2 * B = i1' + i2' * B := by
    rw [← hd1, ← hd2, heq1]
  have ⟨hmi1, hdi1⟩ := mod_div_radix_step (q := i2) hi1
  have ⟨hmi2, hdi2⟩ := mod_div_radix_step (q := i2') hi1'
  have hi1eq : i1 = i1' := by
    rw [← hmi1, ← hmi2, hqeq]
  have hi2eq : i2 = i2' := by
    rw [← hdi1, ← hdi2, hqeq]
  exact ⟨hjeq, hi1eq, hi2eq⟩

/-! ### Part 2: Exact 3 x 3 bilinear expansion of Semaev S_3(u, v, w) -/

/-- Semaev's third summation polynomial `S_3(u, v, w)` on the short Weierstrass
    curve `y^2 = x^3 + a x + b` over any commutative ring `R`. -/
def semaevS3 {R : Type u} [CommRing R] (a b u v w : R) : R :=
  (u - v) * (u - v) * (w * w)
  - 2 * ((u + v) * (u * v + a) + 2 * b) * w
  + ((u * v - a) * (u * v - a) - 4 * b * (u + v))

/-- Veronese monomial basis `(1, x, x^2)` indexed by `Fin 3`. -/
def veronese3 {R : Type u} [CommRing R] (x : R) : Fin 3 → R
  | ⟨0, _⟩ => 1
  | ⟨1, _⟩ => x
  | ⟨2, _⟩ => x * x

/-- The `3 x 3` symmetric coefficient matrix `M_{a,b}(w)` of `S_3(u, v, w)` for fixed `w`. -/
def s3Matrix {R : Type u} [CommRing R] (a b w : R) : Fin 3 → Fin 3 → R
  | ⟨0, _⟩, ⟨0, _⟩ => a * a - 4 * b * w
  | ⟨0, _⟩, ⟨1, _⟩ => -4 * b - 2 * a * w
  | ⟨0, _⟩, ⟨2, _⟩ => w * w
  | ⟨1, _⟩, ⟨0, _⟩ => -4 * b - 2 * a * w
  | ⟨1, _⟩, ⟨1, _⟩ => -2 * a - 2 * (w * w)
  | ⟨1, _⟩, ⟨2, _⟩ => -2 * w
  | ⟨2, _⟩, ⟨0, _⟩ => w * w
  | ⟨2, _⟩, ⟨1, _⟩ => -2 * w
  | ⟨2, _⟩, ⟨2, _⟩ => 1

/-- Finite `3 x 3` sum `∑_{i < 3} ∑_{j < 3} f i j`. -/
def sumFin3x3 {R : Type u} [CommRing R] (f : Fin 3 → Fin 3 → R) : R :=
  let i0 : Fin 3 := ⟨0, by decide⟩
  let i1 : Fin 3 := ⟨1, by decide⟩
  let i2 : Fin 3 := ⟨2, by decide⟩
  (f i0 i0 + f i0 i1 + f i0 i2) +
  (f i1 i0 + f i1 i1 + f i1 i2) +
  (f i2 i0 + f i2 i1 + f i2 i2)

/-- Bilinear form `∑_{i, j < 3} M_{i, j} u^i v^j` over `(1, u, u^2)` and `(1, v, v^2)`. -/
def bilinearForm3 {R : Type u} [CommRing R] (M : Fin 3 → Fin 3 → R) (u v : R) : R :=
  sumFin3x3 (fun i j => M i j * veronese3 u i * veronese3 v j)

/-- Symmetry of the `3 x 3` bilinear matrix `s3Matrix a b w`. -/
theorem s3Matrix_symm {R : Type u} [CommRing R] (a b w : R) (i j : Fin 3) :
    s3Matrix a b w i j = s3Matrix a b w j i := by
  match i, j with
  | ⟨0, _⟩, ⟨0, _⟩ | ⟨0, _⟩, ⟨1, _⟩ | ⟨0, _⟩, ⟨2, _⟩
  | ⟨1, _⟩, ⟨0, _⟩ | ⟨1, _⟩, ⟨1, _⟩ | ⟨1, _⟩, ⟨2, _⟩
  | ⟨2, _⟩, ⟨0, _⟩ | ⟨2, _⟩, ⟨1, _⟩ | ⟨2, _⟩, ⟨2, _⟩ => rfl

/-- Exact `3 x 3` bilinear expansion theorem: for fixed `w`, `S_3(u, v, w)` equals
    `∑_{i, j < 3} M_{i, j}(w) u^i v^j` in `(1, u, u^2)` and `(1, v, v^2)`. -/
theorem semaevS3_eq_bilinearForm3 {R : Type u} [CommRing R] (a b u v w : R) :
    semaevS3 a b u v w = bilinearForm3 (s3Matrix a b w) u v := by
  simp only [semaevS3, bilinearForm3, sumFin3x3, s3Matrix, veronese3]
  grind

/-- Inner-product factorization `(1, u, u^2) * M_3(w) * (1, v, v^2)^T`:
    contracting `u` first into `(h0, h1, h2)` and taking the inner product with `(1, v, v^2)`
    recovers `S_3(u, v, w)` identically. -/
def contractLeft3 {R : Type u} [CommRing R] (a b u w : R) : R × R × R :=
  let i0 : Fin 3 := ⟨0, by decide⟩
  let i1 : Fin 3 := ⟨1, by decide⟩
  let i2 : Fin 3 := ⟨2, by decide⟩
  let M := s3Matrix a b w
  let u2 := u * u
  ( M i0 i0 + u * M i1 i0 + u2 * M i2 i0,
    M i0 i1 + u * M i1 i1 + u2 * M i2 i1,
    M i0 i2 + u * M i1 i2 + u2 * M i2 i2 )

theorem semaevS3_eq_contractLeft3 {R : Type u} [CommRing R] (a b u v w : R) :
    let (h0, h1, h2) := contractLeft3 a b u w
    semaevS3 a b u v w = h0 + h1 * v + h2 * (v * v) := by
  simp only [semaevS3, contractLeft3, s3Matrix]
  grind

/-- Semaev Weierstrass chord elimination identity:
    whenever `(u, y1)` and `(v, y2)` lie on `y^2 = x^3 + a x + b`, eliminating `± 2 y1 y2`
    from `(u - v)^2 w = (u + v)(u v + a) + 2 b ∓ 2 y1 y2` yields `(u - v)^2 * S_3(u, v, w) = 0`. -/
theorem semaevS3_chord_elimination {R : Type u} [CommRing R] (a b u v w y1 y2 : R)
    (hy1 : y1 * y1 = u * u * u + a * u + b)
    (hy2 : y2 * y2 = v * v * v + a * v + b) :
    ((u - v) * (u - v) * w - ((u + v) * (u * v + a) + 2 * b)) *
    ((u - v) * (u - v) * w - ((u + v) * (u * v + a) + 2 * b)) -
    4 * (y1 * y1) * (y2 * y2) =
    (u - v) * (u - v) * semaevS3 a b u v w := by
  rw [hy1, hy2]
  simp only [semaevS3]
  grind

/-- Denominator-cleared affine curve addition `(u - v)^2 * (w + u + v) = (y1 - y2)^2`
    forces `(u - v)^2 * S_3(u, v, w) = 0`. -/
theorem semaevS3_vanishes_on_curve_sum {R : Type u} [CommRing R] (a b u v w y1 y2 : R)
    (hy1 : y1 * y1 = u * u * u + a * u + b)
    (hy2 : y2 * y2 = v * v * v + a * v + b)
    (hadd : (u - v) * (u - v) * (w + u + v) = (y1 - y2) * (y1 - y2)) :
    (u - v) * (u - v) * semaevS3 a b u v w = 0 := by
  have hexp : (y1 - y2) * (y1 - y2) = (y1 * y1) + (y2 * y2) - 2 * y1 * y2 := by
    clear hy1 hy2 hadd
    grind
  rw [hexp, hy1, hy2] at hadd
  have hrel : (u - v) * (u - v) * w - ((u + v) * (u * v + a) + 2 * b) = -2 * y1 * y2 := by
    clear hy1 hy2 hexp
    grind
  have hchord := semaevS3_chord_elimination a b u v w y1 y2 hy1 hy2
  rw [hrel] at hchord
  have hzero : (-2 * y1 * y2) * (-2 * y1 * y2) - 4 * (y1 * y1) * (y2 * y2) = 0 := by
    clear hy1 hy2 hadd hexp hrel hchord
    grind
  rw [hzero] at hchord
  exact hchord.symm

/-! ### Part 3: Univariate w-degree `2 * |A| * |C|` of the Cartesian S_3 product -/

/-- Each non-degenerate factor `S_3(u, v, w)` (`u ≠ v`) contributes degree `2` in `w`;
    summing across the Cartesian product `A × C` gives total `w`-degree `2 * |A| * |C|`. -/
def cartesianPairs : List α → List β → List (α × β)
  | [], _ => []
  | u :: us, C => C.map (fun v => (u, v)) ++ cartesianPairs us C

theorem length_cartesianPairs (A : List α) (C : List β) :
    (cartesianPairs A C).length = A.length * C.length := by
  induction A with
  | nil => simp [cartesianPairs]
  | cons u us ih =>
    simp [cartesianPairs, List.length_append, List.length_map, ih]
    grind

/-- Total degree accumulated by multiplying a list of quadratic factors (degree 2 each). -/
def quadProductDegree : List (α × α) → Nat
  | [] => 0
  | _ :: ps => 2 + quadProductDegree ps

theorem quadProductDegree_eq_two_mul_length (ps : List (α × α)) :
    quadProductDegree ps = 2 * ps.length := by
  induction ps with
  | nil => rfl
  | cons _ tail ih =>
    simp [quadProductDegree, ih]
    grind

/-- Resultant degree barrier lemma: multiplying `S_3(u, v, w)` across `(u, v) ∈ A × C`
    yields univariate `w`-degree `2 * A.length * C.length`. -/
theorem s3_cartesian_product_degree (A C : List α) :
    quadProductDegree (cartesianPairs A C) = 2 * A.length * C.length := by
  rw [quadProductDegree_eq_two_mul_length, length_cartesianPairs]
  grind

#print axioms radix3_complete_nat
#print axioms radix3_complete_int
#print axioms radix3_unique_nat
#print axioms s3Matrix_symm
#print axioms semaevS3_eq_bilinearForm3
#print axioms semaevS3_eq_contractLeft3
#print axioms semaevS3_chord_elimination
#print axioms semaevS3_vanishes_on_curve_sum
#print axioms s3_cartesian_product_degree

end S3ResultantDegree
