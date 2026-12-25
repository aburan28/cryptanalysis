/-
  SignedGainGraph.lean
  Zero-dependency core Lean 4 (leanprover/lean4:v4.34.1) formalization for
  PRIME-SIGNED-GAIN-GRAPH-CONSTRUCTOR-20261223:

  1. `{+1, -1}`-Signed Label-Propagation Graph & Semaev Coordinate Pair Index `F_{ij}(Z)`
     (completing `docs/known-label-pair-index-20261029/PairIndex.lean` and concrete
     odd-modulus `ZMod r` invertibility in core zero-dep Lean 4).
  2. Cycle-Discrepancy & Balanced-Cycle Direct ECDLP Extraction.
  3. 4-Seed Cubic Base Prony Signed-Moment Reconstruction & Modulo-11 Cross-Sign
     Proportionality Counterexample (completing `docs/known-label-next-leads-20261028/Algebra.lean`
     plus full field decoder soundness and unordered-pair quadratic uniqueness).
  4. Zaslavsky Nonabelian Gain-Graph Coboundary Equivalence & Prime-Order Cayley
     Group-Homomorphism Obstruction (`ECDLP-IDEA-173`).
  5. `2LP` Large-Prime Multigraph Cyclomatic Cycle-Space Identity (`LEAD-ICE-relation-graph-rank-large-prime`).
-/

namespace SignedGainGraph

open Lean.Grind

/-! ## Section 1: `{+1, -1}`-Signed Affine Walk Transport, Root Recovery & Semaev Pair Factor -/

/-- Theorem 1: Affine step composition `a * (b * z + v) + u = (a * b) * z + (a * v + u)`. -/
theorem affine_composition {R : Type u} [CommRing R] (a b z u v : R) :
    a * (b * z + v) + u = (a * b) * z + (a * v + u) := by
  grind

/-- Fold a sequence of signed affine edge transitions `(mult, offset)` starting from `(a, c)`. -/
def foldAffineWalk {R : Type u} [CommRing R] (es : List (R × R)) (a c : R) : R × R :=
  es.foldl (fun ac e => (e.1 * ac.1, e.1 * ac.2 + e.2)) (a, c)

/-- Theorem 2: Folded `{+1, -1}` affine path transport invariant along arbitrary-length walks. -/
theorem affine_path_fold {R : Type u} [CommRing R] (es : List (R × R)) (z a c : R) :
    es.foldl (fun point e => e.1 * point + e.2) (a * z + c) =
      (foldAffineWalk es a c).1 * z + (foldAffineWalk es a c).2 := by
  unfold foldAffineWalk
  induction es generalizing a c with
  | nil => rfl
  | cons e tail ih =>
    simp only [List.foldl_cons]
    have hstep : e.1 * (a * z + c) + e.2 = (e.1 * a) * z + (e.1 * c + e.2) := by grind
    rw [hstep]
    exact ih (e.1 * a) (e.1 * c + e.2)

/-- Theorem 3: Unit-square (`{+1, -1}`) multiplier preservation along any folded walk. -/
theorem signed_multiplier_invariant {R : Type u} [CommRing R]
    (es : List (R × R)) (a c : R)
    (ha : a * a = 1) (hes : ∀ e ∈ es, e.1 * e.1 = 1) :
    (foldAffineWalk es a c).1 * (foldAffineWalk es a c).1 = 1 := by
  unfold foldAffineWalk
  induction es generalizing a c with
  | nil => exact ha
  | cons e tail ih =>
    simp only [List.foldl_cons]
    have he : e.1 * e.1 = 1 := hes e (List.Mem.head _)
    have hnext : (e.1 * a) * (e.1 * a) = 1 := by grind
    exact ih (e.1 * a) (e.1 * c + e.2) hnext (fun x hx => hes x (List.Mem.tail _ hx))

/-- Theorem 4: Closed-walk root constraint `z = a * z + c -> (1 - a) * z = c`. -/
theorem cycle_constraint {R : Type u} [CommRing R] (a z c : R)
    (h : z = a * z + c) :
    (1 - a) * z = c := by
  grind

/-- Theorem 5: Unbalanced (`a = -1`) closed-walk doubling constraint `z = (-1) * z + c -> 2 * z = c`. -/
theorem unbalanced_cycle_double_root {R : Type u} [CommRing R] (z c : R)
    (h : z = (-1) * z + c) :
    2 * z = c := by
  grind

/-- Theorem 6: Field root recovery from any non-unit-multiplier (`a ≠ 1`) closed walk. -/
theorem cycle_recovery_field {K : Type u} [Field K] (a z c : K)
    (ha : a ≠ 1) (h : z = a * z + c) :
    z = (1 - a)⁻¹ * c := by
  grind

/-- Theorem 7: Two-generator label transport `gamma * z = alpha * p + beta * q -> z = (gamma⁻¹ * alpha) * p + (gamma⁻¹ * beta) * q`. -/
theorem label_two_gen_transport {K : Type u} [Field K] (gamma alpha beta z p q : K)
    (hg : gamma ≠ 0) (h : gamma * z = alpha * p + beta * q) :
    z = (gamma⁻¹ * alpha) * p + (gamma⁻¹ * beta) * q := by
  grind

/-- Theorem 8: Concrete odd-order `Z / (2k + 1)Z` modular inverse of `2` (`inv2 = k + 1`)
    and exact modular root recovery `(2 * z0) % r = c % r -> ((k + 1) * c) % r = z0 % r`. -/
theorem odd_order_inv2_exists_and_recovers (k : Nat) (hk : k ≥ 1) (z0 c : Int)
    (hcong : (2 * z0) % (2 * (k : Int) + 1) = c % (2 * (k : Int) + 1)) :
    let r : Int := 2 * (k : Int) + 1
    let inv2 : Int := (k : Int) + 1
    (2 * inv2) % r = 1 ∧ (inv2 * c) % r = z0 % r := by
  dsimp only
  let m : Int := 2 * (k : Int) + 1
  have h1 : 2 * ((k : Int) + 1) = 1 + 1 * m := by dsimp [m]; omega
  have hr_pos : m > 1 := by dsimp [m]; omega
  constructor
  · change (2 * ((k : Int) + 1)) % m = 1
    rw [h1, Int.add_mul_emod_self_right]
    exact Int.emod_eq_of_lt (by omega) hr_pos
  · change (((k : Int) + 1) * c) % m = z0 % m
    have hmul : (((k : Int) + 1) * c) % m = (((k : Int) + 1) * (c % m)) % m := by
      rw [Int.mul_emod ((k : Int) + 1) c m,
          Int.mul_emod ((k : Int) + 1) (c % m) m,
          Int.emod_emod_of_dvd c (Int.dvd_refl m)]
    have hcong' : (2 * z0) % m = c % m := hcong
    rw [hmul, ← hcong']
    have hmul2 : (((k : Int) + 1) * ((2 * z0) % m)) % m = (((k : Int) + 1) * (2 * z0)) % m := by
      rw [Int.mul_emod ((k : Int) + 1) (2 * z0) m,
          Int.mul_emod ((k : Int) + 1) ((2 * z0) % m) m,
          Int.emod_emod_of_dvd (2 * z0) (Int.dvd_refl m)]
    rw [hmul2]
    have hexpand : ((k : Int) + 1) * (2 * z0) = z0 + z0 * m := by dsimp [m]; grind
    rw [hexpand, Int.add_mul_emod_self_right]

/-- Theorem 9: Positive-edge triangle (`3` sum edges, path multiplier `(-1)^3 = -1`) root recovery. -/
theorem triangle_sum_root_recovery {R : Type u} [CommRing R]
    (r0 r1 r2 t01 t12 t20 : R)
    (h01 : r0 + r1 = t01) (h12 : r1 + r2 = t12) (h20 : r2 + r0 = t20) :
    2 * r0 = t01 - t12 + t20 := by
  grind

/-- Theorem 10: Unbalanced even square (`3` sum edges + `1` difference edge, multiplier `-1`)
    recovers `2 * r0 = t01 - t12 + t23 - t30` without any anchor. -/
theorem signed_even_square_root_recovery {R : Type u} [CommRing R]
    (r0 r1 r2 r3 t01 t12 t23 t30 : R)
    (h01 : r1 = t01 - r0) (h12 : r2 = t12 - r1)
    (h23 : r3 = t23 - r2) (h30 : r0 = r3 - t30) :
    2 * r0 = t01 - t12 + t23 - t30 := by
  grind

/-- Theorem 11: Balanced all-sum even square (`4` sum edges, multiplier `+1`) cancels `r0`
    identically and emits a direct zero-relation certificate `t01 - t12 + t23 - t30 = 0`. -/
theorem balanced_all_sum_square_zero_relation {R : Type u} [CommRing R]
    (r0 r1 r2 r3 t01 t12 t23 t30 : R)
    (h01 : r0 + r1 = t01) (h12 : r1 + r2 = t12)
    (h23 : r2 + r3 = t23) (h30 : r3 + r0 = t30) :
    t01 - t12 + t23 - t30 = 0 := by
  grind

/-- Quadratic pair factor `F_{xy}(z) = S_3(x, y, z)` used as leaves of `H(Z)`. -/
def pairFactor {R : Type u} [CommRing R] (a b x y z : R) : R :=
  (x - y) ^ 2 * z ^ 2
    - 2 * ((x + y) * (x * y + a) + 2 * b) * z
    + (x * y - a) ^ 2 - 4 * b * (x + y)

/-- Theorem 12: Cleared-denominator Semaev pair-factor identity over any `[CommRing R]`. -/
theorem semaev_cleared_pair_identity {R : Type u} [CommRing R] (x y z u v a b : R)
    (hu : u ^ 2 = x ^ 3 + a * x + b) (hv : v ^ 2 = y ^ 3 + a * y + b) :
    ((x - y) ^ 2 * (z + x + y) - (u + v) ^ 2) *
      ((x - y) ^ 2 * (z + x + y) - (u - v) ^ 2) =
    (x - y) ^ 2 * pairFactor a b x y z := by
  unfold pairFactor
  grind

/-- Theorem 13: Over any `[Field K]`, for distinct abscissas `x ≠ y` on `E : Y^2 = X^3 + a X + b`,
    `pairFactor a b x y z = 0` iff `z` equals the chord-sum or chord-difference abscissa. -/
theorem semaev_pair_zero_iff_chord_roots {K : Type u} [Field K] (x y z u v a b : K)
    (hxy : x ≠ y)
    (hu : u ^ 2 = x ^ 3 + a * x + b) (hv : v ^ 2 = y ^ 3 + a * y + b) :
    pairFactor a b x y z = 0 ↔
      z = ((u - v) / (x - y)) * ((u - v) / (x - y)) - x - y ∨
      z = ((u + v) / (x - y)) * ((u + v) / (x - y)) - x - y := by
  have hid := semaev_cleared_pair_identity x y z u v a b hu hv
  have hid' : ((x - y) * (x - y) * (z + x + y) - (u + v) * (u + v)) *
      ((x - y) * (x - y) * (z + x + y) - (u - v) * (u - v)) =
      (x - y) * (x - y) * pairFactor a b x y z := by
    grind
  clear hu hv hid
  constructor
  · intro hp
    by_cases h1 : (x - y) * (x - y) * (z + x + y) - (u - v) * (u - v) = 0
    · exact Or.inl (by grind)
    · have h2 : (x - y) * (x - y) * (z + x + y) - (u + v) * (u + v) = 0 := by grind
      exact Or.inr (by grind)
  · intro hor
    cases hor with
    | inl hl =>
      have h1 : (x - y) * (x - y) * (z + x + y) - (u - v) * (u - v) = 0 := by grind
      grind
    | inr hr =>
      have h2 : (x - y) * (x - y) * (z + x + y) - (u + v) * (u + v) = 0 := by grind
      grind

/-! ## Section 2: Cycle-Discrepancy & Balanced-Cycle Direct ECDLP Extraction -/

/-- Theorem 14: Two unbalanced cycle constraints on the same root yield a homogeneous scalar zero-relation. -/
theorem unbalanced_cycle_discrepancy_zero_rel {R : Type u} [CommRing R]
    (r0 a1 b1 a2 b2 d : R)
    (hc1 : 2 * r0 = a1 + b1 * d) (hc2 : 2 * r0 = a2 + b2 * d) :
    (a1 - a2) + (b1 - b2) * d = 0 := by
  grind

/-- Theorem 15: Whenever two unbalanced cycles disagree on the `Q`-coefficient (`b1 ≠ b2`),
    the discrete logarithm `d` is uniquely recovered as `-(a1 - a2) * (b1 - b2)⁻¹`. -/
theorem cycle_discrepancy_recovers_dlp_field {K : Type u} [Field K]
    (r0 a1 b1 a2 b2 d : K)
    (hc1 : 2 * r0 = a1 + b1 * d) (hc2 : 2 * r0 = a2 + b2 * d) (hb : b1 ≠ b2) :
    d = -(a1 - a2) * (b1 - b2)⁻¹ := by
  grind

/-- Theorem 16: Any balanced cycle (`a = +1`) emitting residual `alpha + beta * d = 0` with `beta ≠ 0`
    uniquely recovers `d = -alpha * beta⁻¹` without needing any vertex anchor. -/
theorem balanced_cycle_recovers_dlp_field {K : Type u} [Field K]
    (alpha beta d : K) (hrel : alpha + beta * d = 0) (hb : beta ≠ 0) :
    d = -alpha * beta⁻¹ := by
  grind

/-! ## Section 3: 4-Seed Cubic Prony Signed-Moment Reconstruction & Mod-11 Counterexample -/

/-- Theorem 17: Prony second signed-moment identity `(i + j - k)^2 - (i^2 + j^2 - k^2) = 2(i - k)(j - k)`. -/
theorem prony_second_moment_identity {R : Type u} [CommRing R] (i j k : R) :
    (i + j - k) ^ 2 - (i ^ 2 + j ^ 2 - k ^ 2) = 2 * (i - k) * (j - k) := by
  grind

/-- Theorem 18: Prony third signed-moment identity `-s_1^3 + 3 s_1 s_2 - 2 s_3 = 6 k (i - k)(j - k)`. -/
theorem prony_third_moment_identity {R : Type u} [CommRing R] (i j k : R) :
    -(i + j - k) ^ 3 + 3 * (i + j - k) * (i ^ 2 + j ^ 2 - k ^ 2) -
      2 * (i ^ 3 + j ^ 3 - k ^ 3) =
    6 * k * (i - k) * (j - k) := by
  grind

/-- Theorem 19: Prony positive-pair product identity `2 * i * j = s_1^2 - s_2 + 2 * k * s_1`. -/
theorem prony_positive_pair_product_identity {R : Type u} [CommRing R] (i j k : R) :
    2 * i * j = (i + j - k) ^ 2 - (i ^ 2 + j ^ 2 - k ^ 2) + 2 * k * (i + j - k) := by
  grind

/-- Theorem 20: Full field Prony signed-moment decoder soundness over `[Field K]` (`char K > 3`):
    for `i ≠ k` and `j ≠ k`, `delta = (s_1^2 - s_2) / 2 ≠ 0`, `k_rec = k`, `sum_rec = i + j`,
    `prod_rec = i * j`, and both `i, j` satisfy `X^2 - sum_rec * X + prod_rec = 0`. -/
theorem prony_exact_decoder_soundness {K : Type u} [Field K] (i j k : K)
    (hchar2 : (2 : K) ≠ 0) (hchar3 : (3 : K) ≠ 0)
    (hik : i ≠ k) (hjk : j ≠ k) :
    let s1 := i + j - k
    let s2 := i ^ 2 + j ^ 2 - k ^ 2
    let s3 := i ^ 3 + j ^ 3 - k ^ 3
    let delta := (s1 ^ 2 - s2) / 2
    let k_rec := (-s1 ^ 3 + 3 * s1 * s2 - 2 * s3) / (6 * delta)
    let sum_rec := s1 + k_rec
    let prod_rec := delta + k_rec * s1
    delta ≠ 0 ∧
    k_rec = k ∧
    sum_rec = i + j ∧
    prod_rec = i * j ∧
    i ^ 2 - sum_rec * i + prod_rec = 0 ∧
    j ^ 2 - sum_rec * j + prod_rec = 0 := by
  dsimp only
  have hm2 := prony_second_moment_identity i j k
  have hm3 := prony_third_moment_identity i j k
  have hdelta_eq : ((i + j - k) ^ 2 - (i ^ 2 + j ^ 2 - k ^ 2)) / 2 = (i - k) * (j - k) := by grind
  have hdelta_ne : ((i + j - k) ^ 2 - (i ^ 2 + j ^ 2 - k ^ 2)) / 2 ≠ 0 := by grind
  have h6ne : (6 : K) ≠ 0 := by
    have hmul3 : (2 : K)⁻¹ * (6 : K) = (3 : K) := by
      have h2inv : (2 : K)⁻¹ * (2 : K) = 1 := by grind
      have hsplit : (2 : K)⁻¹ * (6 : K) = ((2 : K)⁻¹ * (2 : K)) * (3 : K) := by grind
      rw [hsplit, h2inv]
      grind
    intro hzero
    rw [hzero] at hmul3
    have hz0 : (2 : K)⁻¹ * (0 : K) = 0 := by grind
    rw [hz0] at hmul3
    exact hchar3 hmul3.symm
  have h6d_ne : 6 * ((i - k) * (j - k)) ≠ 0 := by
    clear hm2 hm3 hdelta_eq hdelta_ne
    grind
  have hk_eq : (-(i + j - k) ^ 3 + 3 * (i + j - k) * (i ^ 2 + j ^ 2 - k ^ 2) -
      2 * (i ^ 3 + j ^ 3 - k ^ 3)) /
      (6 * (((i + j - k) ^ 2 - (i ^ 2 + j ^ 2 - k ^ 2)) / 2)) = k := by
    rw [hm3, hdelta_eq]
    have hnum : 6 * k * (i - k) * (j - k) = k * (6 * ((i - k) * (j - k))) := by
      clear hm2 hm3 hdelta_eq hdelta_ne h6d_ne
      grind
    rw [hnum]
    clear hm2 hm3 hdelta_eq hdelta_ne hnum
    grind
  refine ⟨hdelta_ne, hk_eq, ?_, ?_, ?_, ?_⟩
  · rw [hk_eq]; grind
  · rw [hk_eq, hdelta_eq]; grind
  · rw [hk_eq, hdelta_eq]; grind
  · rw [hk_eq, hdelta_eq]; grind

/-- Theorem 21: Unordered positive-pair uniqueness from the recovered Prony quadratic. -/
theorem prony_quadratic_uniqueness {K : Type u} [Field K] (x i j : K)
    (hroot : x ^ 2 - (i + j) * x + i * j = 0) :
    x = i ∨ x = j := by
  grind

/-- Theorem 22: Explicit modulo-11 cross-sign moment proportionality counterexample:
    the 4-seed coefficient vector of all-plus `(0, 1, 2)` equals `3` times that of
    one-minus `(3, 10; -1)` modulo `11`, proving cross-sign zero-sum dependence. -/
theorem prony_mod11_all_plus_proportionality_counterexample :
    let allPlus := ((1 + 1 + 1) % 11, (0 + 1 + 2) % 11,
                    (0 ^ 2 + 1 ^ 2 + 2 ^ 2) % 11, (0 ^ 3 + 1 ^ 3 + 2 ^ 3) % 11)
    let oneMinus := ((1 + 1 + 10) % 11, (3 + 10 + 10) % 11,
                     (3 ^ 2 + 10 ^ 2 + 10 * 1 ^ 2) % 11, (3 ^ 3 + 10 ^ 3 + 10 * 1 ^ 3) % 11)
    allPlus.1 ≠ 0 ∧
    allPlus = ((3 * oneMinus.1) % 11, (3 * oneMinus.2.1) % 11,
               (3 * oneMinus.2.2.1) % 11, (3 * oneMinus.2.2.2) % 11) := by
  decide

/-! ## Section 4: Zaslavsky Nonabelian Gain-Graph Coboundary Theorem & Cayley Homomorphism Obstruction -/

/-- General (not necessarily abelian) group structure for Zaslavsky gain groups `Γ` (including `PGL_2(F_p)`). -/
structure GainGroup (G : Type u) where
  mul : G → G → G
  one : G
  inv : G → G
  mul_assoc : ∀ a b c : G, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : G, mul one a = a
  mul_one : ∀ a : G, mul a one = a
  inv_mul_cancel : ∀ a : G, mul (inv a) a = one
  mul_inv_cancel : ∀ a : G, mul a (inv a) = one

/-- Ordered walk gain along vertex chain `u -> v1 -> ... -> vm`: `g(u, v1) * g(v1, v2) * ...`. -/
def walkGain {V : Type u} {G : Type w} (grp : GainGroup G) (g : V → V → G) :
    V → List V → G
  | _, [] => grp.one
  | u, v :: rest => grp.mul (g u v) (walkGain grp g v rest)

/-- Theorem 23: Nonabelian coboundary walk telescoping: if `g(u, v) = phi(u)⁻¹ * phi(v)`,
    then `walkGain` along any chain starting at `u` and ending at `lastVertex` telescopes to `phi(u)⁻¹ * phi(last)`. -/
def lastVertex {V : Type u} (u : V) : List V → V
  | [] => u
  | v :: rest => lastVertex v rest

theorem coboundary_walk_telescopes {V : Type u} {G : Type w}
    (grp : GainGroup G) (phi : V → G) (u : V) (vs : List V) :
    let g := fun x y => grp.mul (grp.inv (phi x)) (phi y)
    walkGain grp g u vs = grp.mul (grp.inv (phi u)) (phi (lastVertex u vs)) := by
  dsimp only
  induction vs generalizing u with
  | nil =>
    simp only [walkGain, lastVertex]
    rw [grp.inv_mul_cancel]
  | cons v rest ih =>
    simp only [walkGain, lastVertex]
    rw [ih v]
    rw [← grp.mul_assoc (grp.mul (grp.inv (phi u)) (phi v)) (grp.inv (phi v))]
    rw [grp.mul_assoc (grp.inv (phi u)) (phi v) (grp.inv (phi v))]
    rw [grp.mul_inv_cancel (phi v), grp.mul_one]

/-- Theorem 24: Every coboundary gain `g(u, v) = phi(u)⁻¹ * phi(v)` is Zaslavsky-balanced (`= 1`)
    on every closed walk (`lastVertex u vs = u`), even for nonabelian `Γ`. -/
theorem coboundary_closed_walk_balanced {V : Type u} {G : Type w}
    (grp : GainGroup G) (phi : V → G) (u : V) (vs : List V)
    (hclosed : lastVertex u vs = u) :
    walkGain grp (fun x y => grp.mul (grp.inv (phi x)) (phi y)) u vs = grp.one := by
  rw [coboundary_walk_telescopes grp phi u vs, hclosed, grp.inv_mul_cancel]

/-- Walk concatenation law for `walkGain`. -/
theorem walkGain_append {V : Type u} {G : Type w}
    (grp : GainGroup G) (g : V → V → G) (u : V) (xs ys : List V) :
    walkGain grp g u (xs ++ ys) =
      grp.mul (walkGain grp g u xs) (walkGain grp g (lastVertex u xs) ys) := by
  induction xs generalizing u with
  | nil =>
    simp only [List.nil_append, walkGain, lastVertex, grp.one_mul]
  | cons v rest ih =>
    simp only [List.cons_append, walkGain, lastVertex]
    rw [ih v, grp.mul_assoc]

/-- `lastVertex` across walk append. -/
theorem lastVertex_append {V : Type u} (u : V) (xs ys : List V) :
    lastVertex u (xs ++ ys) = lastVertex (lastVertex u xs) ys := by
  induction xs generalizing u with
  | nil => rfl
  | cons v rest ih => exact ih v

/-- Reversed vertex trail starting from `lastVertex u xs` back to `u`. -/
def reverseTrail {V : Type u} : V → List V → List V
  | _, [] => []
  | u, v :: rest => reverseTrail v rest ++ [u]

theorem lastVertex_reverseTrail {V : Type u} (u : V) (xs : List V) :
    lastVertex (lastVertex u xs) (reverseTrail u xs) = u := by
  induction xs generalizing u with
  | nil => rfl
  | cons v rest ih =>
    simp only [lastVertex, reverseTrail]
    rw [lastVertex_append, ih v]
    rfl

theorem walkGain_reverseTrail_cancel {V : Type u} {G : Type w}
    (grp : GainGroup G) (g : V → V → G)
    (hskew : ∀ x y : V, g y x = grp.inv (g x y))
    (u : V) (xs : List V) :
    grp.mul (walkGain grp g u xs) (walkGain grp g (lastVertex u xs) (reverseTrail u xs)) = grp.one := by
  induction xs generalizing u with
  | nil =>
    simp only [walkGain, lastVertex, reverseTrail, grp.mul_one]
  | cons v rest ih =>
    simp only [walkGain, lastVertex, reverseTrail]
    rw [walkGain_append, lastVertex_reverseTrail v rest]
    simp only [walkGain, grp.mul_one]
    rw [grp.mul_assoc (g u v), ← grp.mul_assoc (walkGain grp g v rest)]
    rw [ih v, grp.one_mul, hskew u v, grp.mul_inv_cancel]

theorem gainGroup_right_inv_comm {G : Type u} (grp : GainGroup G) (a b : G)
    (h : grp.mul a b = grp.one) : grp.mul b a = grp.one := by
  have h1 := congrArg (grp.mul (grp.inv a)) h
  rw [← grp.mul_assoc, grp.inv_mul_cancel, grp.one_mul, grp.mul_one] at h1
  rw [h1, grp.inv_mul_cancel]

/-- Theorem 25 (Zaslavsky Balanced Gain-Graph Coboundary Converse):
    On any connected rooted transition graph (every vertex `v` equipped with a tree path `treePath v`
    from `root` ending at `v`) with skew-symmetric gains `g(y, x) = g(x, y)⁻¹`, if every fundamental
    closed walk `treePath u ++ [v] ++ reverseTrail root (treePath v)` based at `root` is balanced (`= 1`),
    then `phi(v) := walkGain grp g root (treePath v)` satisfies `g(u, v) = phi(u)⁻¹ * phi(v)` on every edge! -/
theorem zaslavsky_balanced_implies_coboundary {V : Type u} {G : Type w}
    (grp : GainGroup G) (g : V → V → G) (root : V)
    (treePath : V → List V)
    (hend : ∀ v : V, lastVertex root (treePath v) = v)
    (hskew : ∀ x y : V, g y x = grp.inv (g x y))
    (hbal : ∀ u v : V,
      walkGain grp g root (treePath u ++ [v] ++ reverseTrail root (treePath v)) = grp.one) :
    let phi := fun v => walkGain grp g root (treePath v)
    ∀ u v : V, g u v = grp.mul (grp.inv (phi u)) (phi v) := by
  dsimp only
  intro u v
  have hcyc := hbal u v
  rw [List.append_assoc, walkGain_append, hend u] at hcyc
  simp only [List.cons_append, List.nil_append, walkGain] at hcyc
  have hrev := walkGain_reverseTrail_cancel grp g hskew root (treePath v)
  rw [hend v] at hrev
  have hpv_inv : grp.mul (walkGain grp g v (reverseTrail root (treePath v)))
      (walkGain grp g root (treePath v)) = grp.one :=
    gainGroup_right_inv_comm grp _ _ hrev
  have h1 := congrArg (grp.mul (grp.inv (walkGain grp g root (treePath u)))) hcyc
  rw [← grp.mul_assoc, grp.inv_mul_cancel, grp.one_mul, grp.mul_one] at h1
  have h2 := congrArg (fun x => grp.mul x (walkGain grp g root (treePath v))) h1
  rw [grp.mul_assoc (g u v), hpv_inv, grp.mul_one] at h2
  exact h2

/-- Theorem 26 (Cayley Partial-Sum Homomorphism Obstruction — `ECDLP-IDEA-173`):
    On any domain group `A` (such as `E(F_p)`) and target gain group `G`, if a partial-sum
    transition gain is step-invariant (`g(u, v) = psi(u⁻¹ * v)` with skew-symmetry `psi(f⁻¹) = psi(f)⁻¹`)
    and Zaslavsky-balanced on 3-step relation triangles `1 -> f1 -> f1 * f2 -> 1`, then `psi` MUST
    be a group homomorphism `psi(f1 * f2) = psi(f1) * psi(f2)` and `psi(1) = 1`! -/
theorem cayley_step_invariant_balanced_is_homomorphism
    {A : Type u} {G : Type w} (dom : GainGroup A) (grp : GainGroup G)
    (psi : A → G)
    (hskew : ∀ f : A, psi (dom.inv f) = grp.inv (psi f))
    (htri : ∀ f1 f2 : A,
      let g := fun x y : A => psi (dom.mul (dom.inv x) y)
      walkGain grp g dom.one [f1, dom.mul f1 f2, dom.one] = grp.one) :
    psi dom.one = grp.one ∧ ∀ f1 f2 : A, psi (dom.mul f1 f2) = grp.mul (psi f1) (psi f2) := by
  have h1inv : dom.inv dom.one = dom.one := by
    have h := dom.inv_mul_cancel dom.one
    rw [dom.mul_one] at h
    exact h
  have hs1 : ∀ f1 : A, dom.mul (dom.inv dom.one) f1 = f1 := by
    intro f1; rw [h1inv, dom.one_mul]
  have hs2 : ∀ f1 f2 : A, dom.mul (dom.inv f1) (dom.mul f1 f2) = f2 := by
    intro f1 f2; rw [← dom.mul_assoc, dom.inv_mul_cancel, dom.one_mul]
  have hs3 : ∀ f1 f2 : A, dom.mul (dom.inv (dom.mul f1 f2)) dom.one = dom.inv (dom.mul f1 f2) := by
    intro f1 f2; rw [dom.mul_one]
  have hhom : ∀ f1 f2 : A, psi (dom.mul f1 f2) = grp.mul (psi f1) (psi f2) := by
    intro f1 f2
    have h := htri f1 f2
    simp only [walkGain, grp.mul_one] at h
    rw [hs1 f1, hs2 f1 f2, hs3 f1 f2, hskew (dom.mul f1 f2)] at h
    rw [← grp.mul_assoc] at h
    have hmul := congrArg (fun x => grp.mul x (psi (dom.mul f1 f2))) h
    rw [grp.mul_assoc (grp.mul (psi f1) (psi f2)), grp.inv_mul_cancel, grp.mul_one, grp.one_mul] at hmul
    exact hmul.symm
  have hzero : psi dom.one = grp.one := by
    have h00 := hhom dom.one dom.one
    rw [dom.one_mul] at h00
    have hinv := congrArg (grp.mul (grp.inv (psi dom.one))) h00
    rw [← grp.mul_assoc, grp.inv_mul_cancel, grp.one_mul] at hinv
    exact hinv.symm
  exact ⟨hzero, hhom⟩

/-- Power `a ^ n` in a general `GainGroup`. -/
def gpow {G : Type u} (grp : GainGroup G) (a : G) : Nat → G
  | 0 => grp.one
  | n + 1 => grp.mul a (gpow grp a n)

theorem gpow_add {G : Type u} (grp : GainGroup G) (a : G) (m n : Nat) :
    gpow grp a (m + n) = grp.mul (gpow grp a m) (gpow grp a n) := by
  induction m with
  | zero => simp only [Nat.zero_add, gpow, grp.one_mul]
  | succ k ih =>
    simp only [Nat.succ_add, gpow]
    rw [ih, grp.mul_assoc]

theorem gpow_mul {G : Type u} (grp : GainGroup G) (a : G) (m n : Nat) :
    gpow grp a (m * n) = gpow grp (gpow grp a m) n := by
  induction n with
  | zero => simp only [Nat.mul_zero, gpow]
  | succ k ih =>
    rw [Nat.mul_succ, Nat.add_comm, gpow_add, ih]
    rfl

theorem gpow_one {G : Type u} (grp : GainGroup G) (n : Nat) :
    gpow grp grp.one n = grp.one := by
  induction n with
  | zero => rfl
  | succ k ih => simp only [gpow, ih, grp.mul_one]

/-- Theorem 27 (Coprime Group-Order Triviality Theorem — `ECDLP-IDEA-173`):
    If a homomorphic image element `y = psi(x) ∈ Γ` satisfies `y^r = 1` (prime curve order `r`)
    and `y^M = 1` (`M = |Γ|`, e.g., `p`, `p - 1`, or `p(p^2 - 1) = |PGL_2(F_p)|`), and `r` is
    coprime to `M` (witnessed by `u * r = v * M + 1`), then `y = 1` identically! -/
theorem coprime_prime_order_hom_trivial {G : Type u} (grp : GainGroup G)
    (y : G) (r M u v : Nat)
    (hr : gpow grp y r = grp.one)
    (hM : gpow grp y M = grp.one)
    (hbezout : u * r = v * M + 1) :
    y = grp.one := by
  have lhs : gpow grp y (u * r) = grp.one := by
    rw [Nat.mul_comm u r, gpow_mul, hr, gpow_one]
  rw [hbezout, gpow_add] at lhs
  have rhsM : gpow grp y (v * M) = grp.one := by
    rw [Nat.mul_comm v M, gpow_mul, hM, gpow_one]
  rw [rhsM, grp.one_mul] at lhs
  simp only [gpow, grp.mul_one] at lhs
  exact lhs

/-- Theorem 27b: Concrete coprimality verification `gcd(r, p * (p^2 - 1)) = 1` across the
    frozen primary curve orders `r` (`4049, 16447, 65537, 263167, 1046657, 4195307`), certifying
    `Hom(E(F_p), F_p) = Hom(E(F_p), F_p^*) = Hom(E(F_p), PGL_2(F_p)) = {1}`! -/
theorem frozen_ladder_pgl2_orders_coprime :
    Nat.gcd 4049 (4159 * (4159 * 4159 - 1)) = 1 ∧
    Nat.gcd 16447 (16661 * (16661 * 16661 - 1)) = 1 ∧
    Nat.gcd 65537 (65557 * (65557 * 65557 - 1)) = 1 ∧
    Nat.gcd 263167 (262501 * (262501 * 262501 - 1)) = 1 ∧
    Nat.gcd 1046657 (1048681 * (1048681 * 1048681 - 1)) = 1 ∧
    Nat.gcd 4195307 (4195441 * (4195441 * 4195441 - 1)) = 1 := by
  decide

/-! ## Section 5: `2LP` Multigraph Cyclomatic Cycle-Space Identity (`LEAD-ICE-relation-graph-rank-large-prime`) -/

/-- Graphic-matroid cyclomatic cycle rank `beta_1 = E - (V - C)` when `E >= V - C >= 0`. -/
def cyclomaticRank (edges vertices components : Nat) : Nat :=
  edges - (vertices - components)

/-- Theorem 28: Inserting `edges` `2LP` partial relations on `vertices` active large primes across
    `components` connected components (`components <= vertices`) partitions edges into `vertices - components`
    forest merges and `cyclomaticRank` independent cycles, yielding `0` cycles in any forest (`edges = vertices - components`). -/
theorem lp2_forest_merge_cyclomatic_bound (edges vertices components : Nat)
    (hcv : components ≤ vertices) (hef : vertices - components ≤ edges) :
    (vertices - components) + cyclomaticRank edges vertices components = edges ∧
    cyclomaticRank (vertices - components) vertices components = 0 := by
  unfold cyclomaticRank
  omega

#print axioms affine_composition
#print axioms affine_path_fold
#print axioms signed_multiplier_invariant
#print axioms cycle_constraint
#print axioms unbalanced_cycle_double_root
#print axioms cycle_recovery_field
#print axioms label_two_gen_transport
#print axioms odd_order_inv2_exists_and_recovers
#print axioms triangle_sum_root_recovery
#print axioms signed_even_square_root_recovery
#print axioms balanced_all_sum_square_zero_relation
#print axioms semaev_cleared_pair_identity
#print axioms semaev_pair_zero_iff_chord_roots
#print axioms unbalanced_cycle_discrepancy_zero_rel
#print axioms cycle_discrepancy_recovers_dlp_field
#print axioms balanced_cycle_recovers_dlp_field
#print axioms prony_second_moment_identity
#print axioms prony_third_moment_identity
#print axioms prony_positive_pair_product_identity
#print axioms prony_exact_decoder_soundness
#print axioms prony_quadratic_uniqueness
#print axioms prony_mod11_all_plus_proportionality_counterexample
#print axioms coboundary_walk_telescopes
#print axioms coboundary_closed_walk_balanced
#print axioms zaslavsky_balanced_implies_coboundary
#print axioms cayley_step_invariant_balanced_is_homomorphism
#print axioms coprime_prime_order_hom_trivial
#print axioms frozen_ladder_pgl2_orders_coprime
#print axioms lp2_forest_merge_cyclomatic_bound

end SignedGainGraph
