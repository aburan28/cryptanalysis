/-!
# FP6-JV-WALK-AND-TESKE-20261222 — Core Lean 4 Formalization

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) proofs of:
1. Shortest-path distance lower bound / BFS optimality on finite graphs
   (modeling the `F_{p^6}`-rational `2`-isogeny graph explored via `Phi_2`).
2. DLP invariance under a group homomorphism whose kernel has order dividing `2^d`
   when the subgroup order `r` is odd (`Nat.gcd (2^d) r = 1`).
3. Composition invariance for a `d`-step chain of `2`-isogenies.
4. `2`-core / linear-algebra row invariance: eliminating a factor-base variable
   preserves the discrete-logarithm relation `a * x + b ≡ 0 (mod r)`.

Zero `sorry`, zero extra axioms.
-/

namespace Fp6JvWalk

/-! ## Part 1: Shortest-Path Distance & BFS Optimality -/

/-- A directed/undirected step relation on vertices `V` (e.g. `Phi_2(u, v) = 0`). -/
inductive Walk {V : Type} (step : V → V → Prop) : V → V → Nat → Prop where
  | refl (v : V) : Walk step v v 0
  | cons {u w v : V} {n : Nat} : step u w → Walk step w v n → Walk step u v (n + 1)

/-- `dist_le` holds for a layered BFS distance function `d : V → Nat` whenever:
    - every target vertex `t` has `d t = 0`, and
    - every edge `u → w` satisfies `d u ≤ d w + 1`. -/
def ValidBfsLayers {V : Type} (step : V → V → Prop) (isTarget : V → Prop) (d : V → Nat) : Prop :=
  (∀ t, isTarget t → d t = 0) ∧ (∀ u w, step u w → d u ≤ d w + 1)

/-- **BFS Lower-Bound / Optimality Theorem:**
    For any valid BFS layer assignment `d` and any walk of length `n` from `u` to a
    weak target vertex `t`, the BFS distance satisfies `d u ≤ n`. -/
theorem bfs_dist_le_walk_len {V : Type} {step : V → V → Prop} {isTarget : V → Prop}
    {d : V → Nat} (hbfs : ValidBfsLayers step isTarget d)
    {u t : V} {n : Nat} (hw : Walk step u t n) (ht : isTarget t) :
    d u ≤ n := by
  induction hw with
  | refl v =>
    have h0 : d v = 0 := hbfs.1 v ht
    omega
  | cons hstep _ ih =>
    have hle : d _ ≤ d _ + 1 := hbfs.2 _ _ hstep
    have hrest : d _ ≤ _ := ih ht
    omega

/-- Concatenation of two walks adds their lengths. -/
theorem walk_append {V : Type} {step : V → V → Prop}
    {u v w : V} {m n : Nat} (h1 : Walk step u v m) (h2 : Walk step v w n) :
    Walk step u w (m + n) := by
  induction h1 with
  | refl _ =>
    simpa [Nat.zero_add] using h2
  | cons hstep _ ih =>
    have := Walk.cons hstep (ih h2)
    simpa [Nat.succ_add] using this

/-- If a BFS layer assignment also has a witness predecessor edge for every vertex
    with `d u > 0` (`∀ u, d u > 0 → ∃ w, step u w ∧ d w + 1 = d u`), and `d u = 0`
    implies `isTarget u`, then every vertex admits a walk to a target of exact length `d u`,
    which by `bfs_dist_le_walk_len` is strictly minimal. -/
theorem bfs_exact_shortest_walk {V : Type} {step : V → V → Prop} {isTarget : V → Prop}
    {d : V → Nat} (hbfs : ValidBfsLayers step isTarget d)
    (hzero : ∀ u, d u = 0 → isTarget u)
    (hpred : ∀ u, 0 < d u → ∃ w, step u w ∧ d w + 1 = d u) :
    ∀ k u, d u = k → ∃ t, isTarget t ∧ Walk step u t k ∧
      (∀ t' n', isTarget t' → Walk step u t' n' → k ≤ n') := by
  intro k
  induction k with
  | zero =>
    intro u hu
    refine ⟨u, hzero u hu, Walk.refl u, ?_⟩
    intro _ _ _ _
    exact Nat.zero_le _
  | succ k ih =>
    intro u hu
    have hpos : 0 < d u := by omega
    rcases hpred u hpos with ⟨w, hstep, hw_eq⟩
    have hwk : d w = k := by omega
    rcases ih w hwk with ⟨t, ht, hwalk, _⟩
    refine ⟨t, ht, Walk.cons hstep hwalk, ?_⟩
    intro t' n' ht' hw'
    have hle := bfs_dist_le_walk_len hbfs hw' ht'
    omega

/-! ## Part 2: DLP Invariance Under Coprime `2^d`-Isogeny Composition -/

/-- Minimal additive-group interface for elliptic-curve subgroups `E(F_{p^6})`. -/
structure AddGroupLite (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_zero : ∀ a, add a zero = a
  add_left_neg : ∀ a, add (neg a) a = zero

/-- Scalar multiplication `[n]P` in an `AddGroupLite`. -/
def smul {G : Type} (grp : AddGroupLite G) : Nat → G → G
  | 0, _ => grp.zero
  | n + 1, p => grp.add p (smul grp n p)

/-- A group homomorphism (modeling a `2`-isogeny or composite `2^d`-isogeny). -/
structure Hom {G H : Type} (gG : AddGroupLite G) (gH : AddGroupLite H) where
  toFun : G → H
  map_zero : toFun gG.zero = gH.zero
  map_add : ∀ a b, toFun (gG.add a b) = gH.add (toFun a) (toFun b)

/-- A homomorphism preserves scalar multiplication `[n]P`. -/
theorem hom_map_smul {G H : Type} {gG : AddGroupLite G} {gH : AddGroupLite H}
    (φ : Hom gG gH) (n : Nat) (p : G) :
    φ.toFun (smul gG n p) = smul gH n (φ.toFun p) := by
  induction n with
  | zero => exact φ.map_zero
  | succ k ih =>
    simp [smul, φ.map_add, ih]

/-- Composition of two group homomorphisms. -/
def Hom.comp {G H K : Type} {gG : AddGroupLite G} {gH : AddGroupLite H} {gK : AddGroupLite K}
    (ψ : Hom gH gK) (φ : Hom gG gH) : Hom gG gK where
  toFun := fun x => ψ.toFun (φ.toFun x)
  map_zero := by rw [φ.map_zero, ψ.map_zero]
  map_add := by intro a b; rw [φ.map_add, ψ.map_add]

/-- Composition preserves scalar multiplication across an entire `2^d`-isogeny chain. -/
theorem hom_comp_map_smul {G H K : Type}
    {gG : AddGroupLite G} {gH : AddGroupLite H} {gK : AddGroupLite K}
    (ψ : Hom gH gK) (φ : Hom gG gH) (n : Nat) (p : G) :
    (ψ.comp φ).toFun (smul gG n p) = smul gK n ((ψ.comp φ).toFun p) :=
  hom_map_smul (ψ.comp φ) n p

/-- Self-contained extended Euclidean algorithm over `Nat` returning `(a, b)` with
    `a * m + b * n = gcd(m, n)` (in `Int`). -/
def xgcd (m n : Nat) : Int × Int :=
  if h : m = 0 then
    (0, 1)
  else
    let (a, b) := xgcd (n % m) m
    (b - (n / m : Int) * a, a)
termination_by m
decreasing_by exact Nat.mod_lt n (Nat.pos_of_ne_zero h)

/-- Bézout's identity for `xgcd` in core Lean 4. -/
theorem xgcd_spec (m n : Nat) :
    (m : Int) * (xgcd m n).1 + (n : Int) * (xgcd m n).2 = (Nat.gcd m n : Int) := by
  unfold xgcd
  by_cases hm : m = 0
  · subst hm
    simp
  · rw [dif_neg hm]
    have ih := xgcd_spec (n % m) m
    rw [Nat.gcd_rec m n]
    have hdiv : (n : Int) = (m : Int) * (n / m : Int) + (n % m : Int) := by
      exact_mod_cast (Nat.div_add_mod n m).symm
    let p := xgcd (n % m) m
    change (m : Int) * (p.2 - (n / m : Int) * p.1) + (n : Int) * p.1 = (Nat.gcd (n % m) m : Int)
    have hcalc : (m : Int) * (p.2 - (n / m : Int) * p.1) + (n : Int) * p.1
        = ((n % m : Int) * p.1 + (m : Int) * p.2) := by
      have hn : (n : Int) * p.1 = (m : Int) * (n / m : Int) * p.1 + (n % m : Int) * p.1 := by
        rw [← Int.add_mul, ← hdiv]
      rw [hn, Int.mul_sub, ← Int.mul_assoc]
      omega
    rw [hcalc]
    exact ih
termination_by m
decreasing_by exact Nat.mod_lt n (Nat.pos_of_ne_zero hm)

/-- `2^d` is coprime to any odd prime (or odd integer) `r`. -/
theorem gcd_pow_two_odd (d r : Nat) (hodd : r % 2 = 1) : Nat.gcd (2 ^ d) r = 1 := by
  have h2r : Nat.Coprime 2 r := by
    rw [Nat.Coprime]
    rw [Nat.gcd_rec 2 r, hodd]
    simp
  exact h2r.pow_left d

/-- **Coprime Kernel Injectivity:** If `p ∈ G` has order dividing `r` (so `[r]p = 0`),
    its image `φ(p)` is zero only when `p = 0`, provided any element of `ker φ` has
    order dividing `2^d` and `r` is odd. -/
theorem coprime_pow2_ker_trivial {G H : Type} {gG : AddGroupLite G} {gH : AddGroupLite H}
    (φ : Hom gG gH) (d r : Nat) (hodd : r % 2 = 1)
    (hker : ∀ k, φ.toFun k = gH.zero → smul gG (2 ^ d) k = gG.zero)
    (p : G) (hp_ord : smul gG r p = gG.zero)
    (hsmul_mul : ∀ m n x, smul gG (m * n) x = smul gG m (smul gG n x))
    (hsmul_add : ∀ m n x, smul gG (m + n) x = gG.add (smul gG m x) (smul gG n x))
    (hsmul_one : ∀ x, smul gG 1 x = x)
    (hmap_zero : φ.toFun p = gH.zero) :
    p = gG.zero := by
  have h2d : smul gG (2 ^ d) p = gG.zero := hker p hmap_zero
  -- By Bézout for `gcd(2^d, r) = 1`, write `a * 2^d + b * r = 1` over `Int`.
  have hgcd : Nat.gcd (2 ^ d) r = 1 := gcd_pow_two_odd d r hodd
  have hbez := xgcd_spec (2 ^ d) r
  have h1 : (2 ^ d : Int) * (xgcd (2 ^ d) r).1 + (r : Int) * (xgcd (2 ^ d) r).2 = 1 := by
    rw [hgcd] at hbez
    simpa using hbez
  -- Helper: `[m]p = 0` for any `m` divisible by `2^d` or `r`.
  have hzero_smul : ∀ n, smul gG n gG.zero = gG.zero := by
    intro n
    induction n with
    | zero => rfl
    | succ n ih => simp [smul, ih, gG.zero_add]
  have hsmul_mul_2d : ∀ k, smul gG (k * 2 ^ d) p = gG.zero := by
    intro k; rw [hsmul_mul, h2d, hzero_smul]
  have hsmul_mul_r : ∀ k, smul gG (k * r) p = gG.zero := by
    intro k; rw [hsmul_mul, hp_ord, hzero_smul]
  -- Extract nonnegative coefficients by splitting on the signs of `xgcd`.
  let A := (xgcd (2 ^ d) r).1
  let B := (xgcd (2 ^ d) r).2
  cases hA : A with
  | ofNat a =>
    cases hB : B with
    | ofNat b =>
      have heq : 1 = a * 2 ^ d + b * r := by
        have h' : (2 ^ d : Int) * (a : Int) + (r : Int) * (b : Int) = 1 := by
          simpa [A, B, hA, hB] using h1
        have h'' : ((a * 2 ^ d + b * r : Nat) : Int) = (1 : Int) := by
          push_cast
          have h1c : (2 ^ d : Int) * (a : Int) = (a : Int) * (2 ^ d : Int) := Int.mul_comm _ _
          have h2c : (r : Int) * (b : Int) = (b : Int) * (r : Int) := Int.mul_comm _ _
          rw [h1c, h2c] at h'
          exact h'
        exact (Int.ofNat.inj h'').symm
      calc p = smul gG 1 p := (hsmul_one p).symm
        _ = smul gG (a * 2 ^ d + b * r) p := by rw [heq]
        _ = gG.add (smul gG (a * 2 ^ d) p) (smul gG (b * r) p) := hsmul_add _ _ _
        _ = gG.add gG.zero gG.zero := by rw [hsmul_mul_2d, hsmul_mul_r]
        _ = gG.zero := gG.zero_add _
    | negSucc b =>
      have heq : 1 + (b + 1) * r = a * 2 ^ d := by
        have h' := h1
        change (2 ^ d : Int) * A + (r : Int) * B = 1 at h'
        rw [hA, hB] at h'
        have h'' : (1 : Int) + ((b + 1) * r : Nat) = (a * 2 ^ d : Nat) := by
          simp only [Int.ofNat_eq_natCast, Int.negSucc_eq] at h'
          push_cast
          have := h'
          have h1c : (2 ^ d : Int) * (a : Int) = (a : Int) * (2 ^ d : Int) := Int.mul_comm _ _
          have h2c : (r : Int) * (-((b : Int) + 1)) = -(((b : Int) + 1) * (r : Int)) := by
            rw [Int.mul_neg, Int.mul_comm]
          rw [h1c, h2c] at this
          omega
        exact_mod_cast h''
      have hl : gG.add p gG.zero = gG.zero := by
        calc gG.add p gG.zero
            = gG.add (smul gG 1 p) (smul gG ((b + 1) * r) p) := by rw [hsmul_one, hsmul_mul_r]
          _ = smul gG (1 + (b + 1) * r) p := (hsmul_add _ _ _).symm
          _ = smul gG (a * 2 ^ d) p := by rw [heq]
          _ = gG.zero := hsmul_mul_2d a
      simpa [gG.add_zero] using hl
  | negSucc a =>
    cases hB : B with
    | ofNat b =>
      have heq : 1 + (a + 1) * 2 ^ d = b * r := by
        have h' := h1
        change (2 ^ d : Int) * A + (r : Int) * B = 1 at h'
        rw [hA, hB] at h'
        have h'' : (1 : Int) + ((a + 1) * 2 ^ d : Nat) = (b * r : Nat) := by
          simp only [Int.ofNat_eq_natCast, Int.negSucc_eq] at h'
          push_cast
          have := h'
          have h1c : (2 ^ d : Int) * (-((a : Int) + 1)) = -(((a : Int) + 1) * (2 ^ d : Int)) := by
            rw [Int.mul_neg, Int.mul_comm]
          have h2c : (r : Int) * (b : Int) = (b : Int) * (r : Int) := Int.mul_comm _ _
          rw [h1c, h2c] at this
          omega
        exact_mod_cast h''
      have hl : gG.add p gG.zero = gG.zero := by
        calc gG.add p gG.zero
            = gG.add (smul gG 1 p) (smul gG ((a + 1) * 2 ^ d) p) := by rw [hsmul_one, hsmul_mul_2d]
          _ = smul gG (1 + (a + 1) * 2 ^ d) p := (hsmul_add _ _ _).symm
          _ = smul gG (b * r) p := by rw [heq]
          _ = gG.zero := hsmul_mul_r b
      simpa [gG.add_zero] using hl
    | negSucc b =>
      have hfalse : False := by
        have h' := h1
        change (2 ^ d : Int) * A + (r : Int) * B = 1 at h'
        rw [hA, hB] at h'
        simp only [Int.negSucc_eq] at h'
        have hpos1 : (0 : Int) ≤ (2 ^ d : Int) * ((a : Int) + 1) :=
          Int.mul_nonneg (Int.natCast_nonneg _) (by omega)
        have hpos2 : (0 : Int) ≤ (r : Int) * ((b : Int) + 1) :=
          Int.mul_nonneg (Int.natCast_nonneg _) (by omega)
        rw [Int.mul_neg, Int.mul_neg] at h'
        omega
      exact False.elim hfalse

/-- **DLP Forward Preservation:** If `Q = [x]G` on `E`, then after pushing along any
    composite `2^d`-isogeny `φ : E → E_w`, we have `φ(Q) = [x]φ(G)` on `E_w`. -/
theorem dlp_preserved_under_isogeny {G H : Type} {gG : AddGroupLite G} {gH : AddGroupLite H}
    (φ : Hom gG gH) (g q : G) (x : Nat) (hq : q = smul gG x g) :
    φ.toFun q = smul gH x (φ.toFun g) := by
  rw [hq]
  exact hom_map_smul φ x g

/-- **Final Linear-Algebra Relation Soundness:**
    In `ZMod r` (represented as `Int` congruences mod `r`), if `u + v * x ≡ 0 (mod r)`
    and `b * v ≡ 1 (mod r)` (modular inverse of `v`), then `x ≡ -u * b (mod r)`. -/
theorem la_col_g_pivot_sound (r u v x b : Int)
    (hrel : r ∣ (u + v * x))
    (hinv : r ∣ (b * v - 1)) :
    r ∣ (x + b * u) := by
  rcases hrel with ⟨k1, hk1⟩
  rcases hinv with ⟨k2, hk2⟩
  refine ⟨b * k1 - k2 * x, ?_⟩
  have h1 : u + v * x = r * k1 := hk1
  have h2 : b * v - 1 = r * k2 := hk2
  calc x + b * u
      = b * (u + v * x) - (b * v - 1) * x := by
          simp [Int.mul_add, Int.sub_mul, Int.mul_assoc]
          omega
    _ = b * (r * k1) - (r * k2) * x := by rw [h1, h2]
    _ = r * (b * k1 - k2 * x) := by
          simp [Int.mul_sub]
          congr 1 <;> ac_rfl

end Fp6JvWalk

#print axioms Fp6JvWalk.bfs_dist_le_walk_len
#print axioms Fp6JvWalk.bfs_exact_shortest_walk
#print axioms Fp6JvWalk.gcd_pow_two_odd
#print axioms Fp6JvWalk.coprime_pow2_ker_trivial
#print axioms Fp6JvWalk.dlp_preserved_under_isogeny
#print axioms Fp6JvWalk.la_col_g_pivot_sound
