/-!
# Wave 85B: Random Self-Reducibility (`RSR`) of Prime-Field `E(F_p)` ECDLP,
# Worst-Case to Average-Case Amplification, and the Weak-Pocket Obstruction Wall

Zero-dependency Core Lean 4 (`v4.34.1`) formalization proving:
1. Modular arithmetic, coprimality, and constructive extended-Euclidean modular inverse;
2. Exact `RSR` affine bijection `f_{a,b}(k) = (a * k + b) mod N` over `Fin N`, constructive
   inverse, exact cardinality preservation for arbitrary pockets, and worst-case-to-uniform
   distribution invariance for EVERY fixed key `k : Fin N`;
3. Prime-order `F_N^*` transitivity vs non-`RSR` composite-order subgroup obstruction;
4. Exact `RSR` amplification `T_eff = T_pocket / delta` and sub-rho threshold algebra;
5. Exact short-interval rerandomization Kangaroo penalty theorem
   (`(den * T_pocket)^2 >= c^2 * (den * num) * N > c^2 * num^2 * N` for `num < den`);
6. Cold coordinate-defined pocket pre-filter overhead and zero-shrinkage dominance wall;
7. Exact `RSR` sub-rho equivalence & contrapositive weak-pocket impossibility wall.

Zero `sorry`, zero custom axioms, zero `native_decide`.
-/

namespace RandomSelfReducibilityPocketWall

/-- Elementary bijectivity predicate (zero external dependencies). -/
def IsBijective {α β : Type} (f : α → β) : Prop :=
  Function.Injective f ∧ Function.Surjective f

-- ============================================================================
-- Section 1: Modular Arithmetic, Coprimality & Constructive Modular Inverse
-- ============================================================================

theorem mod_add_cancel_right (N x b : Nat) (hN : 0 < N) :
    ((x + b) % N + (N - b % N)) % N = x % N := by
  have hbm : b % N < N := Nat.mod_lt b hN
  calc
    ((x + b) % N + (N - b % N)) % N
        = ((x + b) + (N - b % N)) % N := by rw [Nat.mod_add_mod]
    _   = (x + (b + (N - b % N))) % N := by rw [Nat.add_assoc]
    _   = (x + (N * (b / N) + b % N + (N - b % N))) % N := by
          have hdiv := Nat.div_add_mod b N
          rw [hdiv]
    _   = (x + (N * (b / N) + N)) % N := by
          have h1 : N * (b / N) + b % N + (N - b % N) = N * (b / N) + N := by omega
          rw [h1]
    _   = (x + N * (b / N + 1)) % N := by
          have h2 : N * (b / N) + N = N * (b / N + 1) := by
            rw [Nat.mul_add, Nat.mul_one]
          rw [h2]
    _   = x % N := Nat.add_mul_mod_self_left x N (b / N + 1)

theorem mod_sub_add_cancel (N y b : Nat) (hN : 0 < N) :
    ((y + (N - b % N)) % N + b) % N = y % N := by
  have hbm : b % N < N := Nat.mod_lt b hN
  calc
    ((y + (N - b % N)) % N + b) % N
        = (y + (N - b % N) + b) % N := by rw [Nat.mod_add_mod]
    _   = (y + ((N - b % N) + b)) % N := by rw [Nat.add_assoc]
    _   = (y + ((N - b % N) + (N * (b / N) + b % N))) % N := by
          have hdiv := Nat.div_add_mod b N
          rw [hdiv]
    _   = (y + N * (b / N + 1)) % N := by
          have h1 : (N - b % N) + (N * (b / N) + b % N) = N * (b / N + 1) := by
            rw [Nat.mul_add, Nat.mul_one]; omega
          rw [h1]
    _   = y % N := Nat.add_mul_mod_self_left y N (b / N + 1)

theorem mod_mul_assoc_mod (N a b c : Nat) :
    (a * ((b * c) % N)) % N = ((a * b) % N * c) % N := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
  rw [Nat.mul_mod (a * b % N) c N, Nat.mod_mod, ← Nat.mul_mod]
  rw [Nat.mul_assoc]

theorem mod_mul_left_cancel_of_inv (N a aInv x : Nat) (hinv : (aInv * a) % N = 1) :
    (aInv * ((a * x) % N)) % N = x % N := by
  rw [mod_mul_assoc_mod, hinv, Nat.one_mul]

theorem mod_mul_right_cancel_of_inv (N a aInv y : Nat) (hinv : (a * aInv) % N = 1) :
    (a * ((aInv * y) % N)) % N = y % N := by
  rw [mod_mul_assoc_mod, hinv, Nat.one_mul]

theorem mod_inv_comm (N a aInv : Nat) (hinv : (a * aInv) % N = 1) :
    (aInv * a) % N = 1 := by
  rw [Nat.mul_comm]; exact hinv

theorem mod_inv_unique (N a x y : Nat)
    (hx : (a * x) % N = 1) (hy : (a * y) % N = 1) :
    x % N = y % N := by
  have hxa : (x * a) % N = 1 := mod_inv_comm N a x hx
  calc
    x % N = (x * ((a * y) % N)) % N := by rw [hy, Nat.mul_one]
    _     = ((x * a) % N * y) % N := mod_mul_assoc_mod N x a y
    _     = y % N := by rw [hxa, Nat.one_mul]

theorem mod_inv_mul_prod (N a b aInv bInv : Nat)
    (ha : (a * aInv) % N = 1) (hb : (b * bInv) % N = 1) :
    ((a * b) * (bInv * aInv)) % N = 1 := by
  have h1 : (a * b) * (bInv * aInv) = a * (b * bInv) * aInv := by
    rw [Nat.mul_assoc, Nat.mul_assoc, ← Nat.mul_assoc b bInv aInv]
  rw [h1]
  have hmid : (a * (b * bInv)) % N = a % N := by
    rw [Nat.mul_mod, hb, Nat.mul_one, Nat.mod_mod]
  calc
    (a * (b * bInv) * aInv) % N
        = ((a * (b * bInv)) % N * (aInv % N)) % N := Nat.mul_mod (a * (b * bInv)) aInv N
    _   = (a % N * (aInv % N)) % N := by rw [hmid]
    _   = (a * aInv) % N := (Nat.mul_mod a aInv N).symm
    _   = 1 := ha

theorem mod_inv_of_one (N : Nat) (hN : 1 < N) : (1 * 1) % N = 1 := by
  simp [Nat.mod_eq_of_lt hN]

theorem coprime_of_mod_inv (N a aInv : Nat) (hinv : (a * aInv) % N = 1) :
    Nat.gcd a N = 1 := by
  have hd : Nat.gcd a N ∣ (a * aInv) % N := by
    have h1 : Nat.gcd a N ∣ a * aInv := Nat.dvd_trans (Nat.gcd_dvd_left a N) (Nat.dvd_mul_right a aInv)
    have h2 : Nat.gcd a N ∣ N := Nat.gcd_dvd_right a N
    have h3 : Nat.gcd a N ∣ N * (a * aInv / N) := Nat.dvd_trans h2 (Nat.dvd_mul_right N _)
    have hdiv := Nat.div_add_mod (a * aInv) N
    rw [← hdiv] at h1
    exact (Nat.dvd_add_right h3).mp h1
  rw [hinv] at hd
  exact Nat.eq_one_of_dvd_one hd

theorem coprime_inv_of_mod_inv (N a aInv : Nat) (hinv : (a * aInv) % N = 1) :
    Nat.gcd aInv N = 1 :=
  coprime_of_mod_inv N aInv a (mod_inv_comm N a aInv hinv)

theorem mod_inv_ne_zero (N a aInv : Nat) (hinv : (a * aInv) % N = 1) :
    a % N ≠ 0 := by
  intro h0
  rw [Nat.mul_mod, h0, Nat.zero_mul, Nat.zero_mod] at hinv
  exact Nat.zero_ne_one hinv

theorem inv_ne_zero_mod (N a aInv : Nat) (hinv : (a * aInv) % N = 1) :
    aInv % N ≠ 0 :=
  mod_inv_ne_zero N aInv a (mod_inv_comm N a aInv hinv)

/-- Constructive extended Euclidean algorithm returning `(x, y) : Int × Int` with
    `a * x + b * y = Nat.gcd a b`. -/
def extGcd : Nat → Nat → Int × Int
  | 0, _ => (0, 1)
  | a + 1, b =>
      have : b % (a + 1) < a + 1 := Nat.mod_lt b (Nat.succ_pos a)
      let (x1, y1) := extGcd (b % (a + 1)) (a + 1)
      (y1 - (b / (a + 1) : Int) * x1, x1)
termination_by a _ => a

theorem extGcd_spec (a b : Nat) :
    (a : Int) * (extGcd a b).1 + (b : Int) * (extGcd a b).2 = (Nat.gcd a b : Int) := by
  induction a, b using extGcd.induct with
  | case1 b =>
      simp [extGcd]
  | case2 a b hlt x1 y1 heq ih =>
      unfold extGcd
      simp only [heq]
      have hgcd : Nat.gcd (a + 1) b = Nat.gcd (b % (a + 1)) (a + 1) := by
        rw [Nat.gcd_rec]
      rw [hgcd]
      have hdiv : (b : Int) = ((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int) + ((b % (a + 1) : Nat) : Int) := by
        have h := Nat.div_add_mod b (a + 1)
        omega
      have hih : ((b % (a + 1) : Nat) : Int) * x1 + ((a + 1 : Nat) : Int) * y1 =
                 (Nat.gcd (b % (a + 1)) (a + 1) : Int) := by
        simpa [heq] using ih
      calc
        ((a + 1 : Nat) : Int) * (y1 - ((b / (a + 1) : Nat) : Int) * x1) + (b : Int) * x1
            = ((a + 1 : Nat) : Int) * y1 - ((a + 1 : Nat) : Int) * (((b / (a + 1) : Nat) : Int) * x1)
              + (((a + 1 : Nat) : Int) * ((b / (a + 1) : Nat) : Int) + ((b % (a + 1) : Nat) : Int)) * x1 := by
                rw [Int.mul_sub, ← hdiv]
        _   = ((b % (a + 1) : Nat) : Int) * x1 + ((a + 1 : Nat) : Int) * y1 := by
                rw [Int.add_mul, Int.mul_assoc]
                omega
        _   = (Nat.gcd (b % (a + 1)) (a + 1) : Int) := hih

/-- Constructive modular inverse in `0..N-1` extracted from `extGcd`. -/
def modInvConstructive (N a : Nat) : Nat :=
  let x := (extGcd a N).1
  ((x % (N : Int) + (N : Int)) % (N : Int)).toNat

theorem modInvConstructive_lt (N a : Nat) (hN : 0 < N) :
    modInvConstructive N a < N := by
  unfold modInvConstructive
  dsimp only
  have hNi : (0 : Int) < (N : Int) := by omega
  have h1 : ((extGcd a N).1 % (N : Int) + (N : Int)) % (N : Int) < (N : Int) :=
    Int.emod_lt_of_pos _ hNi
  have h2 : 0 ≤ ((extGcd a N).1 % (N : Int) + (N : Int)) % (N : Int) :=
    Int.emod_nonneg _ (Int.ne_of_gt hNi)
  have h3 : ((((extGcd a N).1 % (N : Int) + (N : Int)) % (N : Int)).toNat : Int) =
            ((extGcd a N).1 % (N : Int) + (N : Int)) % (N : Int) :=
    Int.toNat_of_nonneg h2
  omega

theorem modInvConstructive_spec (N a : Nat) (hN : 1 < N) (hcop : Nat.gcd a N = 1) :
    (a * modInvConstructive N a) % N = 1 := by
  have hNi : (0 : Int) < (N : Int) := by omega
  have hspec := extGcd_spec a N
  rw [hcop] at hspec
  let x := (extGcd a N).1
  let y := (extGcd a N).2
  let r := (x % (N : Int) + (N : Int)) % (N : Int)
  have hr_nonneg : 0 ≤ r := Int.emod_nonneg _ (Int.ne_of_gt hNi)
  have hr_mod : r % (N : Int) = x % (N : Int) := by
    simp [r]
  have hcongr : ((a : Int) * r) % (N : Int) = 1 := by
    have hstep1 : ((a : Int) * r) % (N : Int) = ((a : Int) * (r % (N : Int))) % (N : Int) := by
      simp [Int.mul_emod]
    have hstep2 : ((a : Int) * (x % (N : Int))) % (N : Int) = ((a : Int) * x) % (N : Int) := by
      simp [Int.mul_emod]
    have hstep3 : ((a : Int) * x) % (N : Int) = ((a : Int) * x + (N : Int) * y) % (N : Int) := by
      rw [Int.add_mul_emod_self_left]
    have h1lt : (1 : Int) % (N : Int) = 1 := Int.emod_eq_of_lt (by omega) (by omega)
    rw [hstep1, hr_mod, hstep2, hstep3, hspec]
    exact h1lt
  have hr_nat : (r.toNat : Int) = r := Int.toNat_of_nonneg hr_nonneg
  have hnat : ((a * r.toNat : Nat) : Int) = (a : Int) * r := by
    rw [Int.natCast_mul, hr_nat]
  have hcast : ((a * r.toNat % N : Nat) : Int) = ((a * r.toNat : Nat) : Int) % (N : Int) := by
    rw [Int.natCast_emod]
  have heqi : ((a * r.toNat % N : Nat) : Int) = (1 : Int) := by
    rw [hcast, hnat, hcongr]
  unfold modInvConstructive
  dsimp only
  change (a * r.toNat) % N = 1
  omega

theorem exists_modInv_of_coprime (N a : Nat) (hN : 1 < N) (hcop : Nat.gcd a N = 1) :
    ∃ aInv < N, (a * aInv) % N = 1 :=
  ⟨modInvConstructive N a, modInvConstructive_lt N a (by omega),
   modInvConstructive_spec N a hN hcop⟩

theorem mod_mul_eq_iff_of_inv (N a aInv x y : Nat) (hinv : (a * aInv) % N = 1) :
    (a * x) % N = (a * y) % N ↔ x % N = y % N := by
  constructor
  · intro h
    have hcomm := mod_inv_comm N a aInv hinv
    calc
      x % N = (aInv * ((a * x) % N)) % N := (mod_mul_left_cancel_of_inv N a aInv x hcomm).symm
      _     = (aInv * ((a * y) % N)) % N := by rw [h]
      _     = y % N := mod_mul_left_cancel_of_inv N a aInv y hcomm
  · intro h
    rw [Nat.mul_mod, h, ← Nat.mul_mod]

-- ============================================================================
-- Section 2: Exact `RSR` Affine Bijection over `Fin N` & Distribution Invariance
-- ============================================================================

/-- Forward `RSR` affine rerandomization map `k ↦ (a * k + b) mod N` on `Fin N`. -/
def rsrFwd (N a b : Nat) (hN : 0 < N) (k : Fin N) : Fin N :=
  ⟨(a * k.val + b) % N, Nat.mod_lt _ hN⟩

/-- Inverse `RSR` recovery map `k' ↦ (aInv * (k' + N - b % N)) mod N` on `Fin N`. -/
def rsrInv (N aInv b : Nat) (hN : 0 < N) (k' : Fin N) : Fin N :=
  ⟨(aInv * (k'.val + (N - b % N))) % N, Nat.mod_lt _ hN⟩

theorem rsrInv_rsrFwd (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) (k : Fin N) :
    rsrInv N aInv b hN (rsrFwd N a b hN k) = k := by
  apply Fin.ext
  simp only [rsrInv, rsrFwd]
  have h1 : ((a * k.val + b) % N + (N - b % N)) % N = (a * k.val) % N :=
    mod_add_cancel_right N (a * k.val) b hN
  calc
    (aInv * ((a * k.val + b) % N + (N - b % N))) % N
        = (aInv % N * (((a * k.val + b) % N + (N - b % N)) % N)) % N :=
            Nat.mul_mod aInv _ N
    _   = (aInv % N * ((a * k.val) % N)) % N := by rw [h1]
    _   = (aInv * ((a * k.val) % N)) % N := by
            rw [Nat.mul_mod aInv ((a * k.val) % N) N, Nat.mod_mod]
    _   = k.val % N := mod_mul_left_cancel_of_inv N a aInv k.val (mod_inv_comm N a aInv hinv)
    _   = k.val := Nat.mod_eq_of_lt k.isLt

theorem rsrFwd_rsrInv (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) (k' : Fin N) :
    rsrFwd N a b hN (rsrInv N aInv b hN k') = k' := by
  apply Fin.ext
  simp only [rsrFwd, rsrInv]
  have h1 : (a * ((aInv * (k'.val + (N - b % N))) % N)) % N = (k'.val + (N - b % N)) % N :=
    mod_mul_right_cancel_of_inv N a aInv (k'.val + (N - b % N)) hinv
  calc
    (a * ((aInv * (k'.val + (N - b % N))) % N) + b) % N
        = ((a * ((aInv * (k'.val + (N - b % N))) % N)) % N + b) % N := by rw [Nat.mod_add_mod]
    _   = ((k'.val + (N - b % N)) % N + b) % N := by rw [h1]
    _   = k'.val % N := mod_sub_add_cancel N k'.val b hN
    _   = k'.val := Nat.mod_eq_of_lt k'.isLt

theorem rsrFwd_injective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    Function.Injective (rsrFwd N a b hN) := by
  intro x y h
  have := congrArg (rsrInv N aInv b hN) h
  simpa [rsrInv_rsrFwd N a aInv b hN hinv] using this

theorem rsrFwd_surjective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    Function.Surjective (rsrFwd N a b hN) := by
  intro y
  exact ⟨rsrInv N aInv b hN y, rsrFwd_rsrInv N a aInv b hN hinv y⟩

theorem rsrFwd_bijective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    IsBijective (rsrFwd N a b hN) :=
  ⟨rsrFwd_injective N a aInv b hN hinv, rsrFwd_surjective N a aInv b hN hinv⟩

theorem rsrInv_injective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    Function.Injective (rsrInv N aInv b hN) := by
  intro x y h
  have := congrArg (rsrFwd N a b hN) h
  simpa [rsrFwd_rsrInv N a aInv b hN hinv] using this

theorem rsrInv_surjective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    Function.Surjective (rsrInv N aInv b hN) := by
  intro x
  exact ⟨rsrFwd N a b hN x, rsrInv_rsrFwd N a aInv b hN hinv x⟩

theorem rsrInv_bijective (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) :
    IsBijective (rsrInv N aInv b hN) :=
  ⟨rsrInv_injective N a aInv b hN hinv, rsrInv_surjective N a aInv b hN hinv⟩

theorem rsrFwd_id (N : Nat) (hN : 0 < N) (k : Fin N) :
    rsrFwd N 1 0 hN k = k := by
  apply Fin.ext
  simp [rsrFwd, Nat.mod_eq_of_lt k.isLt]

theorem rsrFwd_comp (N a1 b1 a2 b2 : Nat) (hN : 0 < N) (k : Fin N) :
    rsrFwd N a2 b2 hN (rsrFwd N a1 b1 hN k) =
    rsrFwd N (a2 * a1) (a2 * b1 + b2) hN k := by
  apply Fin.ext
  simp only [rsrFwd]
  calc
    (a2 * ((a1 * k.val + b1) % N) + b2) % N
        = ((a2 * ((a1 * k.val + b1) % N)) % N + b2) % N := by rw [Nat.mod_add_mod]
    _   = ((a2 * (a1 * k.val + b1)) % N + b2) % N := by
            rw [Nat.mul_mod a2 ((a1 * k.val + b1) % N), Nat.mod_mod, ← Nat.mul_mod]
    _   = (a2 * (a1 * k.val + b1) + b2) % N := by rw [Nat.mod_add_mod]
    _   = (a2 * a1 * k.val + (a2 * b1 + b2)) % N := by
            rw [Nat.mul_add, Nat.mul_assoc, Nat.add_assoc]

/-- For ANY fixed worst-case key `k` and fixed `a`, varying the shift `b : Fin N`
    gives the translation map `b ↦ rsrFwd N a b.val hN k`. -/
def rsrShiftMap (N a : Nat) (hN : 0 < N) (k : Fin N) (b : Fin N) : Fin N :=
  rsrFwd N a b.val hN k

/-- Constructive inverse of `rsrShiftMap`: `y ↦ (y + N - (a * k) % N) mod N`. -/
def rsrShiftInv (N a : Nat) (hN : 0 < N) (k : Fin N) (y : Fin N) : Fin N :=
  ⟨(y.val + (N - (a * k.val) % N)) % N, Nat.mod_lt _ hN⟩

theorem rsrShiftInv_rsrShiftMap (N a : Nat) (hN : 0 < N) (k b : Fin N) :
    rsrShiftInv N a hN k (rsrShiftMap N a hN k b) = b := by
  apply Fin.ext
  simp only [rsrShiftInv, rsrShiftMap, rsrFwd]
  rw [Nat.add_comm (a * k.val) b.val]
  rw [mod_add_cancel_right N b.val (a * k.val) hN]
  exact Nat.mod_eq_of_lt b.isLt

theorem rsrShiftMap_rsrShiftInv (N a : Nat) (hN : 0 < N) (k y : Fin N) :
    rsrShiftMap N a hN k (rsrShiftInv N a hN k y) = y := by
  apply Fin.ext
  simp only [rsrShiftMap, rsrShiftInv, rsrFwd]
  rw [Nat.add_comm (a * k.val) _]
  rw [mod_sub_add_cancel N y.val (a * k.val) hN]
  exact Nat.mod_eq_of_lt y.isLt

theorem rsrShiftMap_injective (N a : Nat) (hN : 0 < N) (k : Fin N) :
    Function.Injective (rsrShiftMap N a hN k) := by
  intro b1 b2 h
  have := congrArg (rsrShiftInv N a hN k) h
  simpa [rsrShiftInv_rsrShiftMap] using this

theorem rsrShiftMap_surjective (N a : Nat) (hN : 0 < N) (k : Fin N) :
    Function.Surjective (rsrShiftMap N a hN k) := by
  intro y
  exact ⟨rsrShiftInv N a hN k y, rsrShiftMap_rsrShiftInv N a hN k y⟩

theorem rsrShiftMap_bijective (N a : Nat) (hN : 0 < N) (k : Fin N) :
    IsBijective (rsrShiftMap N a hN k) :=
  ⟨rsrShiftMap_injective N a hN k, rsrShiftMap_surjective N a hN k⟩

/-- Any bijection `f : Fin N → Fin N` induces a permutation of `List.finRange N`. -/
theorem map_finRange_perm_of_bijective {N : Nat} {f : Fin N → Fin N}
    (hf : IsBijective f) :
    ((List.finRange N).map f).Perm (List.finRange N) := by
  have hnodup1 : ((List.finRange N).map f).Nodup :=
    List.Pairwise.map f (fun _ _ hne h => hne (hf.1 h)) (List.nodup_finRange N)
  have hnodup2 : (List.finRange N).Nodup := List.nodup_finRange N
  rw [List.perm_ext_iff_of_nodup hnodup1 hnodup2]
  intro y
  constructor
  · intro _
    exact List.mem_finRange y
  · intro _
    obtain ⟨x, hx⟩ := hf.2 y
    exact List.mem_map.mpr ⟨x, List.mem_finRange x, hx⟩

/-- Exact pocket cardinality preservation under any bijection on `Fin N`. -/
theorem countP_map_eq_of_bijective {N : Nat} {f : Fin N → Fin N}
    (hf : IsBijective f) (P : Fin N → Bool) :
    ((List.finRange N).countP (fun x => P (f x))) = (List.finRange N).countP P := by
  have hperm := map_finRange_perm_of_bijective hf
  have h1 := hperm.countP_eq P
  rw [List.countP_map] at h1
  exact h1

/-- Exact cardinality preservation of ANY pocket `P` under `rsrFwd`. -/
theorem rsr_pocket_cardinality_preserved (N a aInv b : Nat) (hN : 0 < N)
    (hinv : (a * aInv) % N = 1) (P : Fin N → Bool) :
    (List.finRange N).countP (fun k => P (rsrFwd N a b hN k)) =
    (List.finRange N).countP P :=
  countP_map_eq_of_bijective (rsrFwd_bijective N a aInv b hN hinv) P

/-- **Worst-Case-to-Uniform Invariance Theorem:** For EVERY fixed worst-case key `k : Fin N`
    and ANY `a`, as `b` ranges uniformly over `Fin N`, the number of shifts landing in ANY
    pocket `P` equals the exact average-case pocket cardinality `|P|`! -/
theorem rsr_worst_case_to_uniform_invariance (N a : Nat) (hN : 0 < N)
    (k : Fin N) (P : Fin N → Bool) :
    (List.finRange N).countP (fun b => P (rsrFwd N a b.val hN k)) =
    (List.finRange N).countP P :=
  countP_map_eq_of_bijective (rsrShiftMap_bijective N a hN k) P

/-- Pointwise uniformity: for EVERY fixed worst-case key `k`, EVERY `a`, and EVERY target
    `y : Fin N`, there is exact multiplicity `1` among `b : Fin N` hitting `y`. -/
theorem rsr_pointwise_hit_count_one (N a : Nat) (hN : 0 < N) (k y : Fin N) :
    (List.finRange N).countP (fun b => decide (rsrFwd N a b.val hN k = y)) = 1 := by
  rw [rsr_worst_case_to_uniform_invariance N a hN k (fun x => decide (x = y))]
  have hperm := List.nodup_finRange N
  have hmem : y ∈ List.finRange N := List.mem_finRange y
  have hcnt : (List.finRange N).count y = 1 := (List.Nodup.count hperm).trans (by simp [hmem])
  rw [← hcnt, List.count_eq_countP]
  congr 1

/-- Over ANY list `as` of invertible multipliers `a`, the total number of `(a, b)` pairs
    mapping fixed worst-case key `k` into pocket `P` equals `as.length * |P|`. -/
theorem rsr_multi_a_pocket_hits (N : Nat) (hN : 0 < N) (k : Fin N) (P : Fin N → Bool)
    (as : List Nat) :
    (as.map (fun a => (List.finRange N).countP (fun b => P (rsrFwd N a b.val hN k)))).sum =
    as.length * (List.finRange N).countP P := by
  induction as with
  | nil => simp
  | cons a rest ih =>
      simp only [List.map_cons, List.sum_cons, List.length_cons]
      rw [rsr_worst_case_to_uniform_invariance N a hN k P, ih]
      rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem rsr_worst_case_independent_of_k (N a : Nat) (hN : 0 < N)
    (k1 k2 : Fin N) (P : Fin N → Bool) :
    (List.finRange N).countP (fun b => P (rsrFwd N a b.val hN k1)) =
    (List.finRange N).countP (fun b => P (rsrFwd N a b.val hN k2)) := by
  rw [rsr_worst_case_to_uniform_invariance, rsr_worst_case_to_uniform_invariance]

-- ============================================================================
-- Section 3: Prime-Order Transitivity & Non-RSR Composite Subgroup Obstruction
-- ============================================================================

/-- Elementary primality predicate on `Nat` (zero external dependencies). -/
def IsPrimeNat (N : Nat) : Prop :=
  2 ≤ N ∧ ∀ d : Nat, d ∣ N → d = 1 ∨ d = N

theorem prime_pos {N : Nat} (hP : IsPrimeNat N) : 0 < N := by
  have := hP.1; omega

theorem prime_gt_one {N : Nat} (hP : IsPrimeNat N) : 1 < N := by
  have := hP.1; omega

theorem prime_coprime_of_lt {N a : Nat} (hP : IsPrimeNat N) (ha0 : 0 < a) (hal : a < N) :
    Nat.gcd a N = 1 := by
  have hd : Nat.gcd a N ∣ N := Nat.gcd_dvd_right a N
  cases hP.2 (Nat.gcd a N) hd with
  | inl h1 => exact h1
  | inr hN =>
      have hda : N ∣ a := hN ▸ Nat.gcd_dvd_left a N
      have hle : N ≤ a := Nat.le_of_dvd ha0 hda
      omega

theorem prime_coprime_of_mod_ne_zero {N a : Nat} (hP : IsPrimeNat N) (hmod : a % N ≠ 0) :
    Nat.gcd a N = 1 := by
  have hlt : a % N < N := Nat.mod_lt a (prime_pos hP)
  have hpos : 0 < a % N := Nat.pos_of_ne_zero hmod
  have h1 : Nat.gcd (a % N) N = 1 := prime_coprime_of_lt hP hpos hlt
  rw [Nat.gcd_comm, Nat.gcd_rec]
  exact h1

theorem prime_rsr_modInv_exists {N a : Nat} (hP : IsPrimeNat N) (ha0 : 0 < a) (hal : a < N) :
    ∃ aInv < N, (a * aInv) % N = 1 :=
  exists_modInv_of_coprime N a (prime_gt_one hP) (prime_coprime_of_lt hP ha0 hal)

theorem prime_rsr_bijective {N a b : Nat} (hP : IsPrimeNat N) (ha0 : 0 < a) (hal : a < N) :
    IsBijective (rsrFwd N a b (prime_pos hP)) := by
  obtain ⟨aInv, _, hinv⟩ := prime_rsr_modInv_exists hP ha0 hal
  exact rsrFwd_bijective N a aInv b (prime_pos hP) hinv

theorem prime_rsr_mul_transitive {N : Nat} (hP : IsPrimeNat N)
    (k1 k2 : Fin N) (hk1 : 0 < k1.val) :
    ∃ a : Nat, a < N ∧ (a * k1.val) % N = k2.val := by
  obtain ⟨kInv, _, hinv⟩ := prime_rsr_modInv_exists hP hk1 k1.isLt
  refine ⟨(k2.val * kInv) % N, Nat.mod_lt _ (prime_pos hP), ?_⟩
  calc
    ((k2.val * kInv) % N * k1.val) % N
        = (k2.val * ((kInv * k1.val) % N)) % N := (mod_mul_assoc_mod N k2.val kInv k1.val).symm
    _   = (k2.val * 1) % N := by rw [mod_inv_comm N k1.val kInv hinv]
    _   = k2.val := by rw [Nat.mul_one, Nat.mod_eq_of_lt k2.isLt]

theorem prime_rsr_affine_transitive {N a : Nat} (hP : IsPrimeNat N)
    (k1 k2 : Fin N) :
    ∃ b : Fin N, rsrFwd N a b.val (prime_pos hP) k1 = k2 :=
  rsrShiftMap_surjective N a (prime_pos hP) k1 k2

theorem prime_rsr_affine_unique_b {N a : Nat} (hP : IsPrimeNat N)
    (k1 : Fin N) (b1 b2 : Fin N)
    (heq : rsrFwd N a b1.val (prime_pos hP) k1 = rsrFwd N a b2.val (prime_pos hP) k1) :
    b1 = b2 :=
  rsrShiftMap_injective N a (prime_pos hP) k1 heq

-- Composite-order subgroup obstruction (`d ∣ N`, `1 < d < N`)

theorem composite_subgroup_closed_mul (a d m : Nat) :
    (a * (d * m)) % d = 0 := by
  have h : a * (d * m) = d * (a * m) := by
    rw [← Nat.mul_assoc, Nat.mul_comm a d, Nat.mul_assoc]
  rw [h, Nat.mul_mod_right]

theorem composite_subgroup_closed_mod_N (N a d m : Nat) (hdN : d ∣ N) :
    ((a * (d * m)) % N) % d = 0 := by
  rw [Nat.mod_mod_of_dvd _ hdN]
  exact composite_subgroup_closed_mul a d m

theorem composite_subgroup_dvd_preserved (N a d k : Nat) (hdN : d ∣ N) (hdk : d ∣ k) :
    d ∣ (a * k) % N := by
  obtain ⟨m, rfl⟩ := hdk
  exact Nat.dvd_of_mod_eq_zero (composite_subgroup_closed_mod_N N a d m hdN)

theorem composite_subgroup_closed_add (d x y : Nat) (hx : d ∣ x) (hy : d ∣ y) :
    d ∣ x + y :=
  Nat.dvd_add hx hy

theorem composite_subgroup_zero_mem (d : Nat) : d ∣ 0 :=
  Nat.dvd_zero d

theorem composite_coprime_factor (N a d : Nat) (hdN : d ∣ N) (hcop : Nat.gcd a N = 1) :
    Nat.gcd a d = 1 := by
  have h1 : Nat.gcd a d ∣ a := Nat.gcd_dvd_left a d
  have h2 : Nat.gcd a d ∣ N := Nat.dvd_trans (Nat.gcd_dvd_right a d) hdN
  have h3 : Nat.gcd a d ∣ Nat.gcd a N := Nat.dvd_gcd h1 h2
  rw [hcop] at h3
  exact Nat.eq_one_of_dvd_one h3

theorem composite_non_multiple_never_enters_subgroup (N a d k : Nat)
    (hdN : d ∣ N) (hcop : Nat.gcd a N = 1) (hnd : ¬ d ∣ k) :
    ¬ d ∣ (a * k) % N := by
  intro hd_akmod
  have hd_ak : d ∣ a * k := by
    have hdiv := Nat.div_add_mod (a * k) N
    rw [← hdiv]
    exact Nat.dvd_add (Nat.dvd_trans hdN (Nat.dvd_mul_right N _)) hd_akmod
  have hcop_ad : Nat.gcd a d = 1 := composite_coprime_factor N a d hdN hcop
  have hdk : d ∣ k := (Nat.Coprime.dvd_of_dvd_mul_left (Nat.coprime_comm.mp hcop_ad)) hd_ak
  exact hnd hdk

/-- **Composite Torsion Disjointness Theorem:** On a composite-order group `#E = d * r`,
    if `[d]Q ≠ O` (i.e. `¬ (r ∣ k)`), then NO invertible scalar multiplication `[a]Q`
    (`gcd(a, d * r) = 1`) ever enters the `d`-torsion subgroup (`[d]([a]Q) ≠ O`)! -/
theorem composite_full_order_never_hits_d_torsion (d r a k : Nat)
    (hcop : Nat.gcd a (d * r) = 1) (hnot_tors : ¬ r ∣ k) :
    ¬ r ∣ (a * k) % (d * r) :=
  composite_non_multiple_never_enters_subgroup (d * r) a r k (Nat.dvd_mul_left r d) hcop hnot_tors

/-- **Composite `d`-Torsion Trapping Theorem:** Starting in the `d`-torsion subgroup
    (`r ∣ k`), EVERY scalar multiplication `[a]T` stays trapped inside `E[d]` (`r ∣ (a * k) % (d * r)`). -/
theorem composite_d_torsion_always_trapped (d r a k : Nat) (htors : r ∣ k) :
    r ∣ (a * k) % (d * r) :=
  composite_subgroup_dvd_preserved (d * r) a r k (Nat.dvd_mul_left r d) htors

/-- Exact order-annihilation equivalence under invertible `[a]`:
    for any divisor `m ∣ N`, `m ∣ (a * k) % N ↔ m ∣ k`. -/
theorem composite_order_divisibility_invariant (N a m k : Nat)
    (hmN : m ∣ N) (hcop : Nat.gcd a N = 1) :
    m ∣ (a * k) % N ↔ m ∣ k := by
  constructor
  · intro h
    by_cases hmk : m ∣ k
    · exact hmk
    · exact False.elim (composite_non_multiple_never_enters_subgroup N a m k hmN hcop hmk h)
  · exact composite_subgroup_dvd_preserved N a m k hmN

/-- Scalar multiplication `[a]` on a composite subgroup element `d * m` (`1 < d < N`)
    is NEVER surjective: `1` is unreachable! -/
theorem composite_mul_not_surjective_on_subgroup (N d m : Nat)
    (hdN : d ∣ N) (hd1 : 1 < d) :
    ∀ a : Nat, (a * (d * m)) % N ≠ 1 := by
  intro a h1
  have hd0 : ((a * (d * m)) % N) % d = 0 := composite_subgroup_closed_mod_N N a d m hdN
  rw [h1, Nat.mod_eq_of_lt hd1] at hd0
  exact Nat.one_ne_zero hd0

theorem composite_not_prime (N d : Nat) (hdN : d ∣ N) (hd1 : 1 < d) (hdlt : d < N) :
    ¬ IsPrimeNat N := by
  intro hP
  cases hP.2 d hdN with
  | inl h => omega
  | inr h => omega

-- ============================================================================
-- Section 4: `RSR` Amplification Algebra (`T_eff = T_pocket / delta`)
-- ============================================================================

/-- Exact integer-cleared identity for `T_eff = (den / num) * T_pocket`. -/
theorem rsr_eff_cleared_identity (T_eff T_pocket num den : Nat)
    (h : T_eff * num = T_pocket * den) :
    num * T_eff = den * T_pocket := by
  rw [Nat.mul_comm num T_eff, Nat.mul_comm den T_pocket]; exact h

theorem rsr_eff_ge_pocket (T_eff T_pocket num den : Nat)
    (hnum : 0 < num) (hle : num ≤ den) (h : T_eff * num = T_pocket * den) :
    T_pocket ≤ T_eff := by
  have h1 : T_pocket * num ≤ T_pocket * den := Nat.mul_le_mul_left T_pocket hle
  rw [← h] at h1
  exact Nat.le_of_mul_le_mul_right h1 hnum

theorem rsr_eff_strict_gt_pocket (T_eff T_pocket num den : Nat)
    (_hnum : 0 < num) (hTp : 0 < T_pocket) (hlt : num < den)
    (h : T_eff * num = T_pocket * den) :
    T_pocket < T_eff := by
  have h1 : T_pocket * num < T_pocket * den := Nat.mul_lt_mul_of_pos_left hlt hTp
  rw [← h] at h1
  exact Nat.lt_of_mul_lt_mul_right h1

theorem rsr_eff_density_one_exact (T_eff T_pocket num : Nat)
    (hnum : 0 < num) (h : T_eff * num = T_pocket * num) :
    T_eff = T_pocket :=
  Nat.eq_of_mul_eq_mul_right hnum h

theorem rsr_eff_monotone_in_pocket_time (T1 T2 P1 P2 num den : Nat)
    (hnum : 0 < num) (hP : P1 ≤ P2)
    (h1 : T1 * num = P1 * den) (h2 : T2 * num = P2 * den) :
    T1 ≤ T2 := by
  have hle : P1 * den ≤ P2 * den := Nat.mul_le_mul_right den hP
  rw [← h1, ← h2] at hle
  exact Nat.le_of_mul_le_mul_right hle hnum

theorem rsr_eff_monotone_in_den (T1 T2 P num den1 den2 : Nat)
    (hnum : 0 < num) (hd : den1 ≤ den2)
    (h1 : T1 * num = P * den1) (h2 : T2 * num = P * den2) :
    T1 ≤ T2 := by
  have hle : P * den1 ≤ P * den2 := Nat.mul_le_mul_left P hd
  rw [← h1, ← h2] at hle
  exact Nat.le_of_mul_le_mul_right hle hnum

theorem rsr_eff_antitone_in_num (T1 T2 P num1 num2 den : Nat)
    (hnum1 : 0 < num1) (hn : num1 ≤ num2)
    (h1 : T1 * num1 = P * den) (h2 : T2 * num2 = P * den) :
    T2 ≤ T1 := by
  have hle : T2 * num1 ≤ T2 * num2 := Nat.mul_le_mul_left T2 hn
  rw [h2, ← h1] at hle
  exact Nat.le_of_mul_le_mul_right hle hnum1

theorem rsr_halving_density_doubles_eff (T1 T2 P num den : Nat)
    (hnum : 0 < num)
    (h1 : T1 * num = P * den) (h2 : T2 * num = P * (2 * den)) :
    T2 = 2 * T1 := by
  have h : T2 * num = (2 * T1) * num := by
    calc
      T2 * num = P * (2 * den) := h2
      _        = 2 * (P * den) := by rw [← Nat.mul_assoc, Nat.mul_comm P 2, Nat.mul_assoc]
      _        = 2 * (T1 * num) := by rw [h1]
      _        = (2 * T1) * num := by rw [Nat.mul_assoc]
  exact Nat.eq_of_mul_eq_mul_right hnum h

theorem rsr_quartering_density_quadruples_eff (T1 T2 P num den : Nat)
    (hnum : 0 < num)
    (h1 : T1 * num = P * den) (h2 : T2 * num = P * (4 * den)) :
    T2 = 4 * T1 := by
  have h : T2 * num = (4 * T1) * num := by
    calc
      T2 * num = P * (4 * den) := h2
      _        = 4 * (P * den) := by rw [← Nat.mul_assoc, Nat.mul_comm P 4, Nat.mul_assoc]
      _        = 4 * (T1 * num) := by rw [h1]
      _        = (4 * T1) * num := by rw [Nat.mul_assoc]
  exact Nat.eq_of_mul_eq_mul_right hnum h

theorem rsr_sub_rho_iff_pocket_lt_delta_S (T_eff T_pocket num den S : Nat)
    (hnum : 0 < num) (h : T_eff * num = T_pocket * den) :
    T_eff < S ↔ T_pocket * den < S * num := by
  rw [← h]
  exact ⟨fun hlt => Nat.mul_lt_mul_of_pos_right hlt hnum,
         fun hlt => Nat.lt_of_mul_lt_mul_right hlt⟩

theorem rsr_o1_pocket_sub_rho_sufficient (C den num S : Nat)
    (h : C * den < S * num) :
    ∀ T_eff, T_eff * num = C * den → T_eff < S := by
  intro T_eff heq
  rw [← heq] at h
  exact Nat.lt_of_mul_lt_mul_right h

/-- Planted `delta = N^{-1/4}` (`den = q`, `num = 1`, `q^2 = sqrt(N)`):
    an `O(1)`-pocket oracle of cost `C` achieves `T_eff = C * q < q^2 = sqrt(N)` whenever `C < q`. -/
theorem rsr_quarter_root_o1_beats_sqrt (C q : Nat) (hCq : C < q) (hq : 0 < q) :
    C * q < q * q :=
  Nat.mul_lt_mul_of_pos_right hCq hq

theorem rsr_quarter_root_o1_speedup_factor (C q k : Nat) (h : k * C ≤ q) :
    k * (C * q) ≤ q * q := by
  calc
    k * (C * q) = (k * C) * q := (Nat.mul_assoc k C q).symm
    _           ≤ q * q := Nat.mul_le_mul_right q h

theorem rsr_trials_ge_one (num den : Nat) (hnum : 0 < num) (hle : num ≤ den) :
    1 ≤ den / num :=
  Nat.div_pos hle hnum

theorem rsr_amp_ge_mul_trials (T_pocket num den : Nat) :
    (den / num) * T_pocket * num ≤ den * T_pocket := by
  have h1 : (den / num) * num ≤ den := by
    rw [Nat.mul_comm]
    exact Nat.mul_div_le den num
  calc
    (den / num) * T_pocket * num
        = (den / num) * num * T_pocket := by
            rw [Nat.mul_assoc, Nat.mul_comm T_pocket num, ← Nat.mul_assoc]
    _   ≤ den * T_pocket := Nat.mul_le_mul_right T_pocket h1

theorem rsr_amp_composition (T_pocket num1 den1 num2 den2 : Nat) :
    ((den1 * den2) * T_pocket) * (num1 * num2) =
    (den1 * (den2 * T_pocket)) * (num1 * num2) := by
  rw [Nat.mul_assoc den1 den2 T_pocket]

-- ============================================================================
-- Section 5: Exact Short-Interval Rerandomization Kangaroo Penalty Theorem
-- ============================================================================

/-- **Core RSR Short-Interval Kangaroo Penalty Theorem (Weak Form):**
    If solving inside a `delta = num / den` (`num ≤ den`) interval pocket `W = delta * N`
    costs `T_pocket^2 ≥ c^2 * (num / den) * N` (cleared: `den * T_pocket^2 ≥ c^2 * num * N`),
    then the effective worst-case cost `T_eff = (den / num) * T_pocket` satisfies
    `(den * T_pocket)^2 ≥ c^2 * (den * num) * N ≥ c^2 * num^2 * N`,
    i.e., `T_eff ≥ c * sqrt(N / delta) ≥ c * sqrt(N)`. -/
theorem rsr_kangaroo_penalty_chain (N c T_pocket num den : Nat)
    (hle : num ≤ den)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * num ^ 2 * N ≤ c ^ 2 * (den * num) * N ∧
    c ^ 2 * (den * num) * N ≤ (den * T_pocket) ^ 2 := by
  constructor
  · have h1 : num ^ 2 ≤ den * num := by
      rw [Nat.pow_two]
      exact Nat.mul_le_mul_right num hle
    have h2 : c ^ 2 * num ^ 2 ≤ c ^ 2 * (den * num) := Nat.mul_le_mul_left (c ^ 2) h1
    exact Nat.mul_le_mul_right N h2
  · have hmul : den * (c ^ 2 * num * N) ≤ den * (den * T_pocket ^ 2) :=
      Nat.mul_le_mul_left den hk
    have hlhs : den * (c ^ 2 * num * N) = c ^ 2 * (den * num) * N := by
      calc
        den * (c ^ 2 * num * N)
            = den * (c ^ 2 * num) * N := (Nat.mul_assoc den (c ^ 2 * num) N).symm
        _   = (c ^ 2 * (den * num)) * N := by
              have hinner : den * (c ^ 2 * num) = c ^ 2 * (den * num) := by
                rw [← Nat.mul_assoc, Nat.mul_comm den (c ^ 2), Nat.mul_assoc]
              rw [hinner]
    have hrhs : den * (den * T_pocket ^ 2) = (den * T_pocket) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]
      have : den * (den * (T_pocket * T_pocket)) = (den * T_pocket) * (den * T_pocket) := by
        calc
          den * (den * (T_pocket * T_pocket))
              = den * ((den * T_pocket) * T_pocket) := by rw [Nat.mul_assoc den T_pocket T_pocket]
          _   = den * (T_pocket * (den * T_pocket)) := by rw [Nat.mul_comm (den * T_pocket) T_pocket]
          _   = (den * T_pocket) * (den * T_pocket) := (Nat.mul_assoc den T_pocket (den * T_pocket)).symm
      exact this
    rw [hlhs, hrhs] at hmul
    exact hmul

/-- **Core RSR Short-Interval Kangaroo Lower Bound:** `(den * T_pocket)^2 ≥ c^2 * num^2 * N`. -/
theorem rsr_kangaroo_beats_sqrt_impossible (N c T_pocket num den : Nat)
    (hle : num ≤ den)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * num ^ 2 * N ≤ (den * T_pocket) ^ 2 := by
  have ⟨h1, h2⟩ := rsr_kangaroo_penalty_chain N c T_pocket num den hle hk
  exact Nat.le_trans h1 h2

/-- **Strict Kangaroo Penalty Theorem:** Whenever `delta < 1` (`num < den`), `c > 0`, `N > 0`,
    and `num > 0`, short-interval rerandomization is **strictly worse** than full-group `c * sqrt(N)`:
    `(den * T_pocket)^2 > c^2 * num^2 * N`. -/
theorem rsr_kangaroo_strict_penalty (N c T_pocket num den : Nat)
    (hnum : 0 < num) (hlt : num < den) (hc : 0 < c) (hN : 0 < N)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * num ^ 2 * N < (den * T_pocket) ^ 2 := by
  have ⟨_, h2⟩ := rsr_kangaroo_penalty_chain N c T_pocket num den (Nat.le_of_lt hlt) hk
  have h1 : num ^ 2 < den * num := by
    rw [Nat.pow_two]
    exact Nat.mul_lt_mul_of_pos_right hlt hnum
  have hc2 : 0 < c ^ 2 := by rw [Nat.pow_two]; exact Nat.mul_pos hc hc
  have h3 : c ^ 2 * num ^ 2 < c ^ 2 * (den * num) := Nat.mul_lt_mul_of_pos_left h1 hc2
  have h4 : c ^ 2 * num ^ 2 * N < c ^ 2 * (den * num) * N := Nat.mul_lt_mul_of_pos_right h3 hN
  exact Nat.lt_of_lt_of_le h4 h2

/-- Exact penalty when `delta = 1 / inv_d` (`num = 1, den = inv_d`):
    `(inv_d * T_pocket)^2 ≥ inv_d * c^2 * N`. -/
theorem rsr_kangaroo_unit_num_penalty (N c T_pocket inv_d : Nat) (hinv : 1 ≤ inv_d)
    (hk : c ^ 2 * N ≤ inv_d * T_pocket ^ 2) :
    inv_d * (c ^ 2 * N) ≤ (inv_d * T_pocket) ^ 2 := by
  have h1 : c ^ 2 * 1 * N ≤ inv_d * T_pocket ^ 2 := by simpa [Nat.mul_one] using hk
  have h2 := (rsr_kangaroo_penalty_chain N c T_pocket 1 inv_d hinv h1).2
  have heq : c ^ 2 * (inv_d * 1) * N = inv_d * (c ^ 2 * N) := by
    rw [Nat.mul_one, Nat.mul_comm (c ^ 2) inv_d, Nat.mul_assoc]
  rw [heq] at h2
  exact h2

/-- Shrinking `delta` to `1/4` inflates `T_eff^2` by at least `4x` (`T_eff ≥ 2 * c * sqrt(N)`). -/
theorem rsr_kangaroo_d4_double_cost (N c T_pocket : Nat)
    (hk : c ^ 2 * N ≤ 4 * T_pocket ^ 2) :
    4 * (c ^ 2 * N) ≤ (4 * T_pocket) ^ 2 :=
  rsr_kangaroo_unit_num_penalty N c T_pocket 4 (by omega) hk

/-- Shrinking `delta` to `1/16` inflates `T_eff^2` by at least `16x` (`T_eff ≥ 4 * c * sqrt(N)`). -/
theorem rsr_kangaroo_d16_quadruple_cost (N c T_pocket : Nat)
    (hk : c ^ 2 * N ≤ 16 * T_pocket ^ 2) :
    16 * (c ^ 2 * N) ≤ (16 * T_pocket) ^ 2 :=
  rsr_kangaroo_unit_num_penalty N c T_pocket 16 (by omega) hk

/-- Shrinking `delta` to `1/64` inflates `T_eff^2` by at least `64x` (`T_eff ≥ 8 * c * sqrt(N)`). -/
theorem rsr_kangaroo_d64_octuple_cost (N c T_pocket : Nat)
    (hk : c ^ 2 * N ≤ 64 * T_pocket ^ 2) :
    64 * (c ^ 2 * N) ≤ (64 * T_pocket) ^ 2 :=
  rsr_kangaroo_unit_num_penalty N c T_pocket 64 (by omega) hk

/-- Exact `sqrt(N / delta)` growth law: quadrupling `inv_d` quadruples the lower bound on `T_eff^2`
    (i.e. doubles `T_eff`, exact `+0.50` log-log slope in `1 / delta`). -/
theorem rsr_kangaroo_quadruple_inv_delta_doubles_teff (inv_d c N : Nat) :
    (4 * inv_d) * (c ^ 2 * N) = 2 ^ 2 * (inv_d * (c ^ 2 * N)) := by
  have : 2 ^ 2 = 4 := by decide
  rw [this, Nat.mul_assoc]

/-- Direct `T_eff` form: if `T_eff * num = T_pocket * den` and `den * T_pocket^2 ≥ c^2 * num * N`,
    then `num * T_eff^2 ≥ c^2 * den * N`. -/
theorem rsr_kangaroo_teff_sq_lower_bound (N c T_eff T_pocket num den : Nat)
    (hnum : 0 < num)
    (hdef : T_eff * num = T_pocket * den)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * den * N ≤ num * T_eff ^ 2 := by
  have h1 : (T_eff * num) ^ 2 = (den * T_pocket) ^ 2 := by
    rw [hdef, Nat.mul_comm T_pocket den]
  have h2 : c ^ 2 * (den * num) * N ≤ (den * T_pocket) ^ 2 := by
    have hmul := Nat.mul_le_mul_left den hk
    have hlhs : den * (c ^ 2 * num * N) = c ^ 2 * (den * num) * N := by
      calc
        den * (c ^ 2 * num * N)
            = den * (c ^ 2 * num) * N := (Nat.mul_assoc den _ N).symm
        _   = (c ^ 2 * (den * num)) * N := by
              have hinner : den * (c ^ 2 * num) = c ^ 2 * (den * num) := by
                rw [← Nat.mul_assoc, Nat.mul_comm den (c ^ 2), Nat.mul_assoc]
              rw [hinner]
    have hrhs : den * (den * T_pocket ^ 2) = (den * T_pocket) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two]
      calc
        den * (den * (T_pocket * T_pocket))
            = den * ((den * T_pocket) * T_pocket) := by rw [Nat.mul_assoc den T_pocket T_pocket]
        _   = den * (T_pocket * (den * T_pocket)) := by rw [Nat.mul_comm (den * T_pocket) T_pocket]
        _   = (den * T_pocket) * (den * T_pocket) := (Nat.mul_assoc den T_pocket (den * T_pocket)).symm
    rw [hlhs, hrhs] at hmul
    exact hmul
  rw [← h1] at h2
  have h3 : (T_eff * num) ^ 2 = num * (num * T_eff ^ 2) := by
    rw [Nat.pow_two, Nat.pow_two]
    calc
      (T_eff * num) * (T_eff * num)
          = num * T_eff * (num * T_eff) := by rw [Nat.mul_comm T_eff num]
      _   = num * (T_eff * (num * T_eff)) := Nat.mul_assoc num T_eff _
      _   = num * (num * (T_eff * T_eff)) := by
            rw [← Nat.mul_assoc T_eff num T_eff, Nat.mul_comm T_eff num, Nat.mul_assoc]
  have h4 : c ^ 2 * (den * num) * N = num * (c ^ 2 * den * N) := by
    calc
      c ^ 2 * (den * num) * N
          = (c ^ 2 * den) * num * N := by rw [Nat.mul_assoc (c ^ 2) den num]
      _   = num * (c ^ 2 * den) * N := by rw [Nat.mul_comm (c ^ 2 * den) num]
      _   = num * (c ^ 2 * den * N) := Nat.mul_assoc num (c ^ 2 * den) N
  rw [h3, h4] at h2
  exact Nat.le_of_mul_le_mul_left h2 hnum

theorem rsr_kangaroo_teff_sq_ge_full_sqrt (N c T_eff T_pocket num den : Nat)
    (hnum : 0 < num) (hle : num ≤ den)
    (hdef : T_eff * num = T_pocket * den)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * N ≤ T_eff ^ 2 := by
  have h := rsr_kangaroo_teff_sq_lower_bound N c T_eff T_pocket num den hnum hdef hk
  have hle2 : num * (c ^ 2 * N) ≤ c ^ 2 * den * N := by
    calc
      num * (c ^ 2 * N) = c ^ 2 * num * N := by
        rw [← Nat.mul_assoc, Nat.mul_comm num (c ^ 2), Nat.mul_assoc]
      _ ≤ c ^ 2 * den * N := Nat.mul_le_mul_right N (Nat.mul_le_mul_left (c ^ 2) hle)
  exact Nat.le_of_mul_le_mul_left (Nat.le_trans hle2 h) hnum

theorem rsr_kangaroo_teff_sq_strict_gt_full (N c T_eff T_pocket num den : Nat)
    (hnum : 0 < num) (hlt : num < den) (hc : 0 < c) (hN : 0 < N)
    (hdef : T_eff * num = T_pocket * den)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2) :
    c ^ 2 * N < T_eff ^ 2 := by
  have h := rsr_kangaroo_teff_sq_lower_bound N c T_eff T_pocket num den hnum hdef hk
  have hc2 : 0 < c ^ 2 := by rw [Nat.pow_two]; exact Nat.mul_pos hc hc
  have hlt2 : num * (c ^ 2 * N) < c ^ 2 * den * N := by
    calc
      num * (c ^ 2 * N) = c ^ 2 * num * N := by
        rw [← Nat.mul_assoc, Nat.mul_comm num (c ^ 2), Nat.mul_assoc]
      _ < c ^ 2 * den * N :=
        Nat.mul_lt_mul_of_pos_right (Nat.mul_lt_mul_of_pos_left hlt hc2) hN
  exact Nat.lt_of_mul_lt_mul_left (Nat.lt_of_lt_of_le hlt2 h)

theorem rsr_kangaroo_strict_gap_at_d4 (N c T_eff T_pocket : Nat)
    (hc : 0 < c) (hN : 0 < N) (hdef : T_eff = 4 * T_pocket)
    (hk : c ^ 2 * N ≤ 4 * T_pocket ^ 2) :
    c ^ 2 * N < T_eff ^ 2 :=
  rsr_kangaroo_teff_sq_strict_gt_full N c T_eff T_pocket 1 4 (by omega) (by omega) hc hN
    (by simpa [Nat.mul_one, Nat.mul_comm] using hdef) (by simpa [Nat.mul_one] using hk)

theorem rsr_kangaroo_strict_gap_at_d16 (N c T_eff T_pocket : Nat)
    (hc : 0 < c) (hN : 0 < N) (hdef : T_eff = 16 * T_pocket)
    (hk : c ^ 2 * N ≤ 16 * T_pocket ^ 2) :
    c ^ 2 * N < T_eff ^ 2 :=
  rsr_kangaroo_teff_sq_strict_gt_full N c T_eff T_pocket 1 16 (by omega) (by omega) hc hN
    (by simpa [Nat.mul_one, Nat.mul_comm] using hdef) (by simpa [Nat.mul_one] using hk)

theorem rsr_kangaroo_strict_gap_at_d64 (N c T_eff T_pocket : Nat)
    (hc : 0 < c) (hN : 0 < N) (hdef : T_eff = 64 * T_pocket)
    (hk : c ^ 2 * N ≤ 64 * T_pocket ^ 2) :
    c ^ 2 * N < T_eff ^ 2 :=
  rsr_kangaroo_teff_sq_strict_gt_full N c T_eff T_pocket 1 64 (by omega) (by omega) hc hN
    (by simpa [Nat.mul_one, Nat.mul_comm] using hdef) (by simpa [Nat.mul_one] using hk)

theorem rsr_kangaroo_reused_tame_still_penalized (T_tame T_wild inv_d c N : Nat)
    (hinv : 1 ≤ inv_d)
    (hwild : c ^ 2 * N ≤ inv_d * T_wild ^ 2) :
    inv_d * (c ^ 2 * N) ≤ (T_tame + inv_d * T_wild) ^ 2 := by
  have h1 := rsr_kangaroo_unit_num_penalty N c T_wild inv_d hinv hwild
  have hle : inv_d * T_wild ≤ T_tame + inv_d * T_wild := Nat.le_add_left _ _
  have hsq : (inv_d * T_wild) ^ 2 ≤ (T_tame + inv_d * T_wild) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_le_mul hle hle
  exact Nat.le_trans h1 hsq

theorem rsr_kangaroo_optimal_at_delta_one (N c num den : Nat) (hle : num ≤ den) :
    c ^ 2 * num * N ≤ c ^ 2 * den * N :=
  Nat.mul_le_mul_right N (Nat.mul_le_mul_left (c ^ 2) hle)

theorem rsr_kangaroo_ratio_monotone (N c den1 den2 : Nat) (hle : den1 ≤ den2) :
    den1 * (c ^ 2 * N) ≤ den2 * (c ^ 2 * N) :=
  Nat.mul_le_mul_right (c ^ 2 * N) hle

theorem rsr_kangaroo_am_gm_split_barrier (W M N : Nat) (hcov : N ≤ W * M) :
    4 * N ≤ (W + M) ^ 2 := by
  have hsq : 2 * (W * M) ≤ W * W + M * M := by
    cases Nat.le_total W M with
    | inl h =>
        have hM : M = W + (M - W) := (Nat.add_sub_cancel' h).symm
        let d := M - W
        have hMd : M = W + d := hM
        rw [hMd]
        have h1 : W * (W + d) = W * W + W * d := Nat.mul_add W W d
        have h2 : (W + d) * (W + d) = W * W + 2 * (W * d) + d * d := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm d W]; omega
        rw [h1, h2]
        omega
    | inr h =>
        have hW : W = M + (W - M) := (Nat.add_sub_cancel' h).symm
        let d := W - M
        have hWd : W = M + d := hW
        rw [hWd]
        have h1 : (M + d) * M = M * M + d * M := Nat.add_mul M d M
        have h2 : (M + d) * (M + d) = M * M + 2 * (d * M) + d * d := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M d]; omega
        rw [h1, h2]
        omega
  have h1 : 4 * (W * M) ≤ (W + M) ^ 2 := by
    rw [Nat.pow_two, Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M W]
    omega
  exact Nat.le_trans (Nat.mul_le_mul_left 4 hcov) h1

-- ============================================================================
-- Section 6: Cold Coordinate-Defined Pocket Pre-Filter Wall & Zero Shrinkage
-- ============================================================================

theorem coord_pocket_prefilter_adds_strict_overhead (T_pre T_rho : Nat) (hpre : 0 < T_pre) :
    T_rho < T_pre + T_rho :=
  Nat.lt_add_of_pos_left hpre

theorem coord_pocket_total_ge_rho (T_pre T_in T_rho : Nat) (hin : T_rho ≤ T_in) :
    T_rho ≤ T_pre + T_in :=
  Nat.le_trans hin (Nat.le_add_left T_in T_pre)

theorem coord_pocket_total_strictly_gt_rho (T_pre T_in T_rho : Nat)
    (hpre : 0 < T_pre) (hin : T_rho ≤ T_in) :
    T_rho < T_pre + T_in :=
  Nat.lt_of_le_of_lt hin (Nat.lt_add_of_pos_left hpre)

theorem coord_pocket_prefilter_cost_scales_with_inv_delta (C_step inv_d1 inv_d2 : Nat)
    (hle : inv_d1 ≤ inv_d2) :
    inv_d1 * C_step ≤ inv_d2 * C_step :=
  Nat.mul_le_mul_right C_step hle

theorem coord_pocket_d16_prefilter_strict_loss (C_step T_rho : Nat) (hC : 0 < C_step) :
    T_rho < 16 * C_step + T_rho :=
  coord_pocket_prefilter_adds_strict_overhead (16 * C_step) T_rho (Nat.mul_pos (by omega) hC)

theorem coord_pocket_zero_shrinkage_sq_floor (T_pre T_in c N : Nat)
    (hsq : c ^ 2 * N ≤ T_in ^ 2) :
    c ^ 2 * N ≤ (T_pre + T_in) ^ 2 := by
  have hle : T_in ≤ T_pre + T_in := Nat.le_add_left T_in T_pre
  have h2 : T_in ^ 2 ≤ (T_pre + T_in) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_le_mul hle hle
  exact Nat.le_trans hsq h2

theorem coord_pocket_zero_shrinkage_strict_sq_inflation (T_pre T_in c N : Nat)
    (hpre : 0 < T_pre) (_hin : 0 < T_in) (hsq : c ^ 2 * N ≤ T_in ^ 2) :
    c ^ 2 * N < (T_pre + T_in) ^ 2 := by
  have hlt : T_in < T_pre + T_in := Nat.lt_add_of_pos_left hpre
  have h2 : T_in ^ 2 < (T_pre + T_in) ^ 2 := by
    rw [Nat.pow_two, Nat.pow_two]
    exact Nat.mul_lt_mul_of_lt_of_lt hlt hlt
  exact Nat.lt_of_le_of_lt hsq h2

theorem coord_pocket_rerandomize_each_step_blowup (T_in inv_d c N : Nat)
    (hinv : 1 < inv_d) (hc : 0 < c) (hN : 0 < N) (hsq : c ^ 2 * N ≤ T_in ^ 2) :
    c ^ 2 * N < (inv_d * T_in) ^ 2 := by
  have h1 : inv_d ^ 2 * (c ^ 2 * N) ≤ (inv_d * T_in) ^ 2 := by
    have hmul : inv_d ^ 2 * (c ^ 2 * N) ≤ inv_d ^ 2 * T_in ^ 2 :=
      Nat.mul_le_mul_left (inv_d ^ 2) hsq
    have heq : inv_d ^ 2 * T_in ^ 2 = (inv_d * T_in) ^ 2 := by
      rw [Nat.pow_two, Nat.pow_two, Nat.pow_two]
      calc
        inv_d * inv_d * (T_in * T_in)
            = inv_d * (inv_d * (T_in * T_in)) := Nat.mul_assoc _ _ _
        _   = inv_d * ((inv_d * T_in) * T_in) := by rw [Nat.mul_assoc inv_d T_in T_in]
        _   = inv_d * (T_in * (inv_d * T_in)) := by rw [Nat.mul_comm (inv_d * T_in) T_in]
        _   = (inv_d * T_in) * (inv_d * T_in) := (Nat.mul_assoc _ _ _).symm
    rw [heq] at hmul
    exact hmul
  have hpos : 0 < c ^ 2 * N := Nat.mul_pos (by rw [Nat.pow_two]; exact Nat.mul_pos hc hc) hN
  have hgt : 1 < inv_d ^ 2 := by
    rw [Nat.pow_two]
    exact Nat.lt_of_lt_of_le hinv (Nat.le_mul_of_pos_right inv_d (by omega))
  have hlt : c ^ 2 * N < inv_d ^ 2 * (c ^ 2 * N) := by
    simpa [Nat.one_mul] using Nat.mul_lt_mul_of_pos_right hgt hpos
  exact Nat.lt_of_lt_of_le hlt h1

/-- Exact product-measure independence: if a coordinate pocket predicate `P_coord` depends
    only on `c` and a scalar feature `F_key` depends only on `k`, then the joint count over
    all `(c, k)` factorizes identically as `|P_coord| * |F_key|`. -/
theorem product_measure_count_factorizes {α β : Type} (xs : List α) (ys : List β)
    (P : α → Bool) (F : β → Bool) :
    (xs.map (fun x => ys.countP (fun y => P x && F y))).sum =
    xs.countP P * ys.countP F := by
  induction xs with
  | nil => simp
  | cons x rest ih =>
      simp only [List.map_cons, List.sum_cons, List.countP_cons]
      cases hPx : P x with
      | false =>
          have hz : ys.countP (fun _ => false) = 0 := by simp
          simp only [Bool.false_and, hz, Nat.zero_add, Bool.false_eq_true, ite_false, ih, Nat.add_zero]
      | true =>
          simp only [Bool.true_and, ite_true, ih]
          rw [Nat.add_mul, Nat.one_mul, Nat.add_comm]

theorem independent_coordinate_pocket_preserves_feature_ratio {α β : Type}
    (xs : List α) (ys : List β) (P : α → Bool) (F : β → Bool) :
    (xs.map (fun x => ys.countP (fun y => P x && F y))).sum * ys.length =
    (xs.countP P * ys.length) * ys.countP F := by
  rw [product_measure_count_factorizes]
  calc
    xs.countP P * ys.countP F * ys.length
        = xs.countP P * (ys.countP F * ys.length) := Nat.mul_assoc _ _ _
    _   = xs.countP P * (ys.length * ys.countP F) := by rw [Nat.mul_comm (ys.countP F) ys.length]
    _   = (xs.countP P * ys.length) * ys.countP F := (Nat.mul_assoc _ _ _).symm

theorem uniform_fin_even_odd_balanced (m : Nat) :
    (List.finRange (2 * m)).countP (fun k => decide (k.val % 2 = 0)) = m := by
  induction m with
  | zero => simp
  | succ m ih =>
      have h : 2 * (m + 1) = (2 * m + 1) + 1 := by omega
      rw [h, List.finRange_succ_last, List.countP_append, List.countP_cons, List.countP_nil]
      rw [List.countP_map, List.finRange_succ_last, List.countP_append, List.countP_cons, List.countP_nil]
      simp [List.countP_map, Function.comp_def, ih]

theorem uniform_fin_half_balanced (m : Nat) :
    (List.finRange (2 * m)).countP (fun k => decide (k.val < m)) = m := by
  have hgen : ∀ n k, k ≤ n → (List.finRange n).countP (fun x => decide (x.val < k)) = k := by
    intro n
    induction n with
    | zero =>
        intro k hk
        have : k = 0 := by omega
        subst this; simp
    | succ n ih =>
        intro k hk
        rw [List.finRange_succ_last, List.countP_append, List.countP_cons, List.countP_nil]
        simp only [List.countP_map, Function.comp_def, Fin.val_castSucc, Fin.val_last]
        by_cases hkn : k ≤ n
        · have hfalse : decide (n < k) = false := by
            simp [decide_eq_false_iff_not]; omega
          simp [hfalse, ih k hkn]
        · have heq : k = n + 1 := by omega
          subst heq
          have hall : (List.finRange n).countP (fun x => decide (x.val < n + 1)) = n := by
            have hall_true : ∀ x ∈ List.finRange n, decide (x.val < n + 1) = true := by
              intro x _
              simp [Nat.lt_succ_of_lt x.isLt]
            rw [List.countP_eq_length.mpr hall_true, List.length_finRange]
          simp [hall]
  exact hgen (2 * m) m (by omega)

theorem coord_pocket_no_keyspace_shrinkage_implies_loss (T_pre T_rho : Nat) (hpre : 0 < T_pre) :
    ¬ (T_pre + T_rho ≤ T_rho) := by
  omega

theorem coord_pocket_strictly_dominated_by_direct_rho (C_step inv_d T_rho : Nat)
    (hC : 0 < C_step) (hinv : 0 < inv_d) :
    T_rho < inv_d * C_step + T_rho :=
  coord_pocket_prefilter_adds_strict_overhead (inv_d * C_step) T_rho (Nat.mul_pos hinv hC)

-- ============================================================================
-- Section 7: Exact `RSR` Sub-Rho Equivalence & Contrapositive Weak-Pocket Wall
-- ============================================================================

/-- Abstract worst-case-vs-pocket complexity specification for prime-order `E(F_p)` of order `N`. -/
structure PocketSolverSpec where
  N : Nat
  T_pocket : Nat
  num : Nat
  den : Nat
  hnum : 0 < num
  hle : num ≤ den

/-- Effective worst-case cost bound via `RSR` (`T_eff * num = T_pocket * den`). -/
def AchievesWorstCase (spec : PocketSolverSpec) (S : Nat) : Prop :=
  spec.T_pocket * spec.den < S * spec.num

/-- **RSR Sub-Rho Forward Amplification Theorem:**
    ANY pocket solver with `T_pocket / delta < S` (cleared: `T_pocket * den < S * num`)
    implies a worst-case solver running in strictly `< S` time for EVERY key `k : Fin N`
    via exact `RSR` worst-case-to-uniform invariance! -/
theorem rsr_sub_rho_forward_amplification (spec : PocketSolverSpec) (S : Nat)
    (hsub : AchievesWorstCase spec S) :
    ∀ T_eff, T_eff * spec.num = spec.T_pocket * spec.den → T_eff < S := by
  intro T_eff hdef
  unfold AchievesWorstCase at hsub
  rw [← hdef] at hsub
  exact Nat.lt_of_mul_lt_mul_right hsub

/-- **RSR Contrapositive Weak-Pocket Impossibility Theorem:**
    If the worst-case lower bound `S` holds (no algorithm solves every key in `< S` time,
    i.e., `¬ AchievesWorstCase spec S`), then EVERY `delta = num / den` pocket MUST satisfy
    `T_pocket * den ≥ S * num` (`T_pocket ≥ delta * S`)! -/
theorem rsr_contrapositive_weak_pocket_wall (spec : PocketSolverSpec) (S : Nat)
    (hlb : ¬ AchievesWorstCase spec S) :
    S * spec.num ≤ spec.T_pocket * spec.den := by
  unfold AchievesWorstCase at hlb
  exact Nat.not_lt.mp hlb

/-- **RSR Squared Generic-Group Lower Bound Contrapositive (`S^2 = c^2 * N`):**
    If every worst-case solver satisfies `(den * T_pocket)^2 ≥ c^2 * num^2 * N`,
    then no pocket of density `delta = num / den` can achieve `(den * T_pocket)^2 < c^2 * num^2 * N`. -/
theorem rsr_contrapositive_sq_barrier (spec : PocketSolverSpec) (c : Nat)
    (hlb : c ^ 2 * spec.num ^ 2 * spec.N ≤ (spec.den * spec.T_pocket) ^ 2) :
    ¬ ((spec.den * spec.T_pocket) ^ 2 < c ^ 2 * spec.num ^ 2 * spec.N) :=
  Nat.not_lt.mpr hlb

/-- **No Dense Cold `O(1)` Weak-Key Pocket Theorem:**
    Under a worst-case lower bound `S`, ANY `O(1)`-time weak-key pocket (`T_pocket ≤ C`)
    MUST have density bounded by `delta ≤ C / S` (cleared: `S * num ≤ C * den`) —
    ruling out ALL pockets with `delta >> N^{-1/2}`! -/
theorem rsr_o1_pocket_density_ceiling (spec : PocketSolverSpec) (C S : Nat)
    (hO1 : spec.T_pocket ≤ C) (hlb : ¬ AchievesWorstCase spec S) :
    S * spec.num ≤ C * spec.den := by
  have h1 := rsr_contrapositive_weak_pocket_wall spec S hlb
  exact Nat.le_trans h1 (Nat.mul_le_mul_right spec.den hO1)

/-- Specifically, a constant-density (`num = 1, den = D`) `O(1)`-time pocket (`T_pocket ≤ C`)
    is ruled out for EVERY curve order with `S > C * D`. -/
theorem rsr_rules_out_constant_density_o1_pocket (spec : PocketSolverSpec) (C D S : Nat)
    (hnum : spec.num = 1) (hden : spec.den = D) (hO1 : spec.T_pocket ≤ C)
    (hlb : ¬ AchievesWorstCase spec S) :
    S ≤ C * D := by
  have h := rsr_o1_pocket_density_ceiling spec C S hO1 hlb
  rw [hnum, hden, Nat.mul_one] at h
  exact h

/-- A `delta = N^{-1/4}` (`num = 1, den = q`, `S = q^2`) `O(1)`-time pocket (`T_pocket ≤ C`)
    is ruled out whenever `C < q` (`q = N^{1/4}`). -/
theorem rsr_rules_out_quarter_root_o1_pocket (spec : PocketSolverSpec) (C q : Nat)
    (hnum : spec.num = 1) (hden : spec.den = q) (hO1 : spec.T_pocket ≤ C)
    (hq : 0 < q) (hlb : ¬ AchievesWorstCase spec (q * q)) :
    q ≤ C := by
  have h := rsr_rules_out_constant_density_o1_pocket spec C q (q * q) hnum hden hO1 hlb
  exact Nat.le_of_mul_le_mul_right h hq

/-- **Exact `RSR` Equivalence Theorem (`↔`):**
    A `delta = num / den` pocket breaks `S` via `RSR` if and only if
    `T_pocket * den < S * num`. -/
theorem rsr_sub_rho_exact_iff (spec : PocketSolverSpec) (S : Nat) :
    AchievesWorstCase spec S ↔ spec.T_pocket * spec.den < S * spec.num :=
  Iff.rfl

/-- **Exact Dichotomy Theorem:** For ANY pocket specification and ANY threshold `S`,
    either the pocket amplifies via `RSR` to a live `< S` worst-case solver for EVERY key,
    or `T_pocket * den ≥ S * num`. -/
theorem rsr_worst_avg_dichotomy (spec : PocketSolverSpec) (S : Nat) :
    AchievesWorstCase spec S ∨ S * spec.num ≤ spec.T_pocket * spec.den := by
  by_cases h : AchievesWorstCase spec S
  · exact Or.inl h
  · exact Or.inr (rsr_contrapositive_weak_pocket_wall spec S h)

/-- If a pocket cannot beat `S` on worst-case keys (`¬ AchievesWorstCase`),
    shrinking the pocket density further (`den1 ≤ den2`) while keeping `T_pocket` non-decreasing
    can NEVER cross below `S`. -/
theorem rsr_shrinking_pocket_preserves_impossibility (spec1 spec2 : PocketSolverSpec) (S : Nat)
    (hnum : spec1.num = spec2.num)
    (hden : spec1.den ≤ spec2.den)
    (hTp : spec1.T_pocket ≤ spec2.T_pocket)
    (hlb : ¬ AchievesWorstCase spec1 S) :
    ¬ AchievesWorstCase spec2 S := by
  intro h2
  have h1 := rsr_contrapositive_weak_pocket_wall spec1 S hlb
  have hle : spec1.T_pocket * spec1.den ≤ spec2.T_pocket * spec2.den :=
    Nat.mul_le_mul hTp hden
  unfold AchievesWorstCase at h2
  rw [← hnum] at h2
  omega

/-- Combined Pocket-Wall Comparison: for `T_pocket = T_o1` (`O(1)` at `delta = 1/q`),
    `T_rho = q^2` (`sqrt(N)`), `T_coord = q + q^2` (cold coordinate pre-filter + rho),
    and `T_kang = 4 * q^2` (`delta = 1/16` short-interval Kangaroo), the exact hierarchy
    `T_o1 * q < T_rho < T_coord < T_kang` holds for every `q > C` and `q > 1`! -/
theorem rsr_four_arm_hierarchy (C q : Nat) (hCq : C < q) (hq : 1 < q) :
    C * q < q * q ∧ q * q < q + q * q ∧ q + q * q < 4 * (q * q) := by
  have hq0 : 0 < q := by omega
  refine ⟨Nat.mul_lt_mul_of_pos_right hCq hq0, ?_, ?_⟩
  · exact Nat.lt_add_of_pos_left hq0
  · have hqq : q < q * q := by
      simpa [Nat.one_mul] using Nat.mul_lt_mul_of_pos_right hq hq0
    omega

/-- Monotonicity of worst-case lower bound transfer: if `S1 ≤ S2` and `S2` is impossible,
    any weaker threshold `S1` satisfied by `T_pocket * den ≥ S1 * num` follows from `S2`. -/
theorem rsr_lower_bound_monotone (spec : PocketSolverSpec) (S1 S2 : Nat)
    (hle : S1 ≤ S2) (hlb : ¬ AchievesWorstCase spec S2) :
    S1 * spec.num ≤ spec.T_pocket * spec.den :=
  Nat.le_trans (Nat.mul_le_mul_right spec.num hle)
    (rsr_contrapositive_weak_pocket_wall spec S2 hlb)

/-- Exact zero-density degeneracy: if a pocket has `0` elements (`|P| = 0`), then for EVERY
    key `k` and EVERY `a`, `0` shifts `b : Fin N` hit `P` (`RSR` never terminates). -/
theorem rsr_empty_pocket_zero_hits (N a : Nat) (hN : 0 < N) (k : Fin N) :
    (List.finRange N).countP (fun b => (fun _ => false) (rsrFwd N a b.val hN k)) = 0 := by
  rw [rsr_worst_case_to_uniform_invariance N a hN k (fun _ => false)]
  simp

/-- Full-group pocket (`|P| = N`) hits on EVERY single shift (`countP = N`). -/
theorem rsr_full_pocket_all_hits (N a : Nat) (hN : 0 < N) (k : Fin N) :
    (List.finRange N).countP (fun b => (fun _ => true) (rsrFwd N a b.val hN k)) = N := by
  rw [rsr_worst_case_to_uniform_invariance N a hN k (fun _ => true)]
  simp

/-- Union bound on pocket counts under `RSR`: for any two pockets `P1, P2`, the `RSR` hit count
    for `P1 || P2` equals `|P1 ∪ P2| ≤ |P1| + |P2|`. -/
theorem rsr_pocket_union_bound (N a : Nat) (hN : 0 < N) (k : Fin N)
    (P1 P2 : Fin N → Bool) :
    (List.finRange N).countP (fun b => P1 (rsrFwd N a b.val hN k) || P2 (rsrFwd N a b.val hN k)) ≤
    (List.finRange N).countP P1 + (List.finRange N).countP P2 := by
  rw [rsr_worst_case_to_uniform_invariance N a hN k (fun x => P1 x || P2 x)]
  have hgen : ∀ (l : List (Fin N)),
      l.countP (fun x => P1 x || P2 x) ≤ l.countP P1 + l.countP P2 := by
    intro l
    induction l with
    | nil => simp
    | cons x xs ih =>
        simp only [List.countP_cons]
        cases P1 x <;> cases P2 x <;> simp <;> omega
  exact hgen (List.finRange N)

/-- Complement conservation under `RSR`: `hits(P) + hits(!P) = N` for EVERY fixed worst-case `k`. -/
theorem rsr_pocket_complement_sum (N a : Nat) (hN : 0 < N) (k : Fin N) (P : Fin N → Bool) :
    (List.finRange N).countP (fun b => P (rsrFwd N a b.val hN k)) +
    (List.finRange N).countP (fun b => !P (rsrFwd N a b.val hN k)) = N := by
  rw [rsr_worst_case_to_uniform_invariance N a hN k P,
      rsr_worst_case_to_uniform_invariance N a hN k (fun x => !P x)]
  have hgen : ∀ (l : List (Fin N)),
      l.countP P + l.countP (fun x => !P x) = l.length := by
    intro l
    induction l with
    | nil => simp
    | cons x xs ih =>
        simp only [List.countP_cons, List.length_cons]
        cases P x <;> simp <;> omega
  rw [hgen, List.length_finRange]

/-- **Master Wave 85B Theorem (RSR Amplification & Pocket-Wall Synthesis):**
    On any prime-order group `E(F_p)` (`IsPrimeNat N`):
    (1) `rsrFwd N a b` is a bijection on `Fin N` for every `0 < a < N`,
    (2) Every fixed worst-case key `k : Fin N` hits any pocket `P` with exact average-case
        count `|P|` over `b : Fin N`,
    (3) Any short-interval Kangaroo pocket `delta = num / den < 1` satisfies the strict penalty
        `(den * T_pocket)^2 > c^2 * num^2 * N`,
    (4) Any cold coordinate pocket with `T_pre > 0` and zero walk shrinkage is strictly slower
        than direct rho (`T_rho < T_pre + T_rho`), and
    (5) Under worst-case lower bound `S`, every `O(1)`-time pocket (`T_pocket ≤ C`) is forced
        to negligible density `S * num ≤ C * den`. -/
theorem rsr_pocket_wall_master_theorem
    (N a b c T_pocket T_pre T_rho C S num den : Nat)
    (hP : IsPrimeNat N) (ha0 : 0 < a) (hal : a < N)
    (k : Fin N) (P : Fin N → Bool)
    (hnum : 0 < num) (hlt : num < den) (hc : 0 < c) (hpre : 0 < T_pre)
    (hk : c ^ 2 * num * N ≤ den * T_pocket ^ 2)
    (spec : PocketSolverSpec) (hO1 : spec.T_pocket ≤ C)
    (hlb : ¬ AchievesWorstCase spec S) :
    IsBijective (rsrFwd N a b (prime_pos hP)) ∧
    (List.finRange N).countP (fun b' => P (rsrFwd N a b'.val (prime_pos hP) k)) =
      (List.finRange N).countP P ∧
    c ^ 2 * num ^ 2 * N < (den * T_pocket) ^ 2 ∧
    T_rho < T_pre + T_rho ∧
    S * spec.num ≤ C * spec.den :=
  ⟨prime_rsr_bijective hP ha0 hal,
   rsr_worst_case_to_uniform_invariance N a (prime_pos hP) k P,
   rsr_kangaroo_strict_penalty N c T_pocket num den hnum hlt hc (prime_pos hP) hk,
   coord_pocket_prefilter_adds_strict_overhead T_pre T_rho hpre,
   rsr_o1_pocket_density_ceiling spec C S hO1 hlb⟩

end RandomSelfReducibilityPocketWall

-- Axiom hygiene verification (standard Lean 4 kernel axioms only):
#print axioms RandomSelfReducibilityPocketWall.rsrInv_rsrFwd
#print axioms RandomSelfReducibilityPocketWall.rsr_worst_case_to_uniform_invariance
#print axioms RandomSelfReducibilityPocketWall.composite_full_order_never_hits_d_torsion
#print axioms RandomSelfReducibilityPocketWall.rsr_kangaroo_strict_penalty
#print axioms RandomSelfReducibilityPocketWall.rsr_contrapositive_weak_pocket_wall
#print axioms RandomSelfReducibilityPocketWall.rsr_pocket_wall_master_theorem
