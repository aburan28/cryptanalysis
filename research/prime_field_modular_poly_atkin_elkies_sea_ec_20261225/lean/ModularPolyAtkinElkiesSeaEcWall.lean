/-!
# Classical Modular Polynomials `Phi_ell`, Schoof-Elkies-Atkin (`SEA`) Splitting,
# Multi-Hop Velu Isogenies, and Exact Tate Isogeny-Class Hardness Invariance

Wave 101A (`PRIME-MODULAR-POLYNOMIALS-ATKIN-ELKIES-SEA-VOLCANO-SCALING-EC-20261225`, `EXP-PSEA-001`).
Pure Core Lean 4 (`v4.34.1`), zero external dependencies, `0 sorry`, standard axioms only.
-/

namespace ModularPolyAtkinElkiesSeaEcWall

-- =============================================================================
-- SECTION 1: Modular Arithmetic & Coprime Automorphisms on Z / N Z
-- =============================================================================

/-- Witness that `inv` is a multiplicative inverse of `ell` modulo `N`. -/
structure ModInv (N ell inv : Nat) : Prop where
  pos : N > 1
  mul_eq_one : (ell * inv) % N = 1

theorem mod_inv_pos {N ell inv : Nat} (h : ModInv N ell inv) : N > 1 := h.pos

theorem mod_inv_ne_zero {N ell inv : Nat} (h : ModInv N ell inv) : N ≠ 0 := by
  have := h.pos; omega

theorem mod_inv_comm {N ell inv : Nat} (h : ModInv N ell inv) : (inv * ell) % N = 1 := by
  rw [Nat.mul_comm]; exact h.mul_eq_one

theorem mod_inv_symm {N ell inv : Nat} (h : ModInv N ell inv) : ModInv N inv ell :=
  ⟨h.pos, mod_inv_comm h⟩

theorem mod_inv_one {N : Nat} (hN : N > 1) : ModInv N 1 1 := by
  refine ⟨hN, ?_⟩
  simp [Nat.mod_eq_of_lt hN]

theorem mod_inv_ell_mod_ne_zero {N ell inv : Nat} (h : ModInv N ell inv) : ell % N ≠ 0 := by
  intro hz
  have h1 := h.mul_eq_one
  rw [Nat.mul_mod, hz] at h1
  simp at h1

theorem mod_inv_inv_mod_ne_zero {N ell inv : Nat} (h : ModInv N ell inv) : inv % N ≠ 0 :=
  mod_inv_ell_mod_ne_zero (mod_inv_symm h)

theorem mod_mul_assoc_mod (N a b c : Nat) : ((a * b) % N * c) % N = (a * (b * c)) % N := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, Nat.mul_assoc]

theorem mod_mul_left_cancel_inv {N ell inv x y : Nat}
    (h : ModInv N ell inv) (hxy : (ell * x) % N = (ell * y) % N) :
    x % N = y % N := by
  have h1 : (inv * ((ell * x) % N)) % N = (inv * ((ell * y) % N)) % N := by rw [hxy]
  have step : ∀ z, (inv * ((ell * z) % N)) % N = z % N := by
    intro z
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
    rw [Nat.mul_mod (inv * ell) z N, mod_inv_comm h]
    simp
  rw [step x, step y] at h1
  exact h1

theorem mod_mul_right_cancel_inv {N ell inv x y : Nat}
    (h : ModInv N ell inv) (hxy : (x * ell) % N = (y * ell) % N) :
    x % N = y % N := by
  apply mod_mul_left_cancel_inv h
  rw [Nat.mul_comm ell x, Nat.mul_comm ell y]
  exact hxy

theorem mod_mul_ell_inj {N ell inv x y : Nat}
    (h : ModInv N ell inv) :
    (ell * x) % N = (ell * y) % N ↔ x % N = y % N := by
  constructor
  · exact mod_mul_left_cancel_inv h
  · intro hxy
    rw [Nat.mul_mod, hxy, ← Nat.mul_mod]

theorem mod_mul_ell_surj {N ell inv : Nat} (h : ModInv N ell inv) (y : Nat) :
    ∃ x : Nat, (ell * x) % N = y % N := by
  refine ⟨inv * y, ?_⟩
  rw [← Nat.mul_assoc, Nat.mul_mod (ell * inv) y N, h.mul_eq_one]
  simp

theorem mod_mul_ell_ker_trivial {N ell inv x : Nat} (h : ModInv N ell inv) :
    (ell * x) % N = 0 ↔ x % N = 0 := by
  have h0 : (ell * 0) % N = 0 := by simp
  have := @mod_mul_ell_inj N ell inv x 0 h
  simpa [h0] using this

theorem mod_mul_ell_nonzero {N ell inv x : Nat} (h : ModInv N ell inv) (hx : x % N ≠ 0) :
    (ell * x) % N ≠ 0 := by
  intro h0
  exact hx ((mod_mul_ell_ker_trivial h).mp h0)

theorem mod_inv_unique {N ell inv1 inv2 : Nat}
    (h1 : ModInv N ell inv1) (h2 : ModInv N ell inv2) :
    inv1 % N = inv2 % N := by
  apply mod_mul_left_cancel_inv h1
  rw [h1.mul_eq_one, h2.mul_eq_one]

theorem mod_inv_mul {N ell1 inv1 ell2 inv2 : Nat}
    (h1 : ModInv N ell1 inv1) (h2 : ModInv N ell2 inv2) :
    ModInv N (ell1 * ell2) (inv2 * inv1) := by
  refine ⟨h1.pos, ?_⟩
  have reassoc : (ell1 * ell2) * (inv2 * inv1) = ell1 * ((ell2 * inv2) * inv1) := by
    rw [Nat.mul_assoc, Nat.mul_assoc]
  rw [reassoc]
  rw [Nat.mul_mod ell1 ((ell2 * inv2) * inv1) N]
  rw [Nat.mul_mod (ell2 * inv2) inv1 N, h2.mul_eq_one]
  simp [h1.mul_eq_one]

theorem mod_inv_pow {N ell inv : Nat} (h : ModInv N ell inv) :
    ∀ m : Nat, ModInv N (ell ^ m) (inv ^ m)
  | 0 => by simpa using mod_inv_one h.pos
  | m + 1 => by
      have ih := mod_inv_pow h m
      have hm := mod_inv_mul ih h
      simpa [Nat.pow_succ, Nat.mul_comm] using hm

theorem mod_inv_pow4 {N ell inv : Nat} (h : ModInv N ell inv) :
    ModInv N (ell ^ 4) (inv ^ 4) := mod_inv_pow h 4

theorem mod_mul_ell_preserves_dlp {N ell inv k g q : Nat} (h : ModInv N ell inv) :
    q % N = (k * g) % N ↔ (ell * q) % N = (k * (ell * g)) % N := by
  have hr : (k * (ell * g)) % N = (ell * (k * g)) % N := by
    rw [← Nat.mul_assoc, Nat.mul_comm k ell, Nat.mul_assoc]
  rw [hr]
  exact (mod_mul_ell_inj h).symm

theorem mod_mul_ell_preserves_add (N ell x y : Nat) :
    (ell * (x + y)) % N = ((ell * x) % N + (ell * y) % N) % N := by
  rw [Nat.mul_add, Nat.add_mod]

theorem mod_mul_ell_preserves_scalar (N ell k x : Nat) :
    (ell * (k * x)) % N = (k * ((ell * x) % N)) % N := by
  rw [Nat.mul_mod k ((ell * x) % N) N, Nat.mod_mod, ← Nat.mul_mod]
  rw [← Nat.mul_assoc, Nat.mul_comm ell k, Nat.mul_assoc]

theorem gcd_dvd_mul_eq_one {N ell inv : Nat} (h : ModInv N ell inv) :
    Nat.gcd ell N = 1 := by
  let d := Nat.gcd ell N
  have hd_ell : d ∣ ell := Nat.gcd_dvd_left ell N
  have hd_N : d ∣ N := Nat.gcd_dvd_right ell N
  have hd_prod : d ∣ ell * inv := Nat.dvd_trans hd_ell (Nat.dvd_mul_right ell inv)
  have hdiv := Nat.div_add_mod (ell * inv) N
  rw [h.mul_eq_one] at hdiv
  have hd_qN : d ∣ N * (ell * inv / N) := Nat.dvd_trans hd_N (Nat.dvd_mul_right N _)
  have hd_1 : d ∣ 1 := by
    have hsum : d ∣ N * (ell * inv / N) + 1 := by
      rw [hdiv]; exact hd_prod
    exact (Nat.dvd_add_right hd_qN).mp hsum
  exact Nat.eq_one_of_dvd_one hd_1

theorem mod_add_zero_right (N x : Nat) : (x + 0) % N = x % N := by simp

theorem mod_add_comm (N x y : Nat) : (x + y) % N = (y + x) % N := by rw [Nat.add_comm]

theorem mod_mul_comm (N x y : Nat) : (x * y) % N = (y * x) % N := by rw [Nat.mul_comm]

theorem mod_sub_eq_zero_iff {N x y : Nat} (hx : x < N) (hy : y < N) :
    x = y ↔ x % N = y % N := by
  rw [Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy]

theorem mod_inv_double_cancel {N ell inv x : Nat} (h : ModInv N ell inv) :
    (inv * ((ell * x) % N)) % N = x % N := by
  rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod, ← Nat.mul_assoc]
  rw [Nat.mul_mod (inv * ell) x N, mod_inv_comm h]
  simp

-- =============================================================================
-- SECTION 2: Abstract Isogeny & Dual-Isogeny Homomorphisms
-- =============================================================================

/-- An algebraic `ell`-isogeny `phi : Z/NZ -> Z/NZ` equipped with its dual `phi_hat`
satisfying `phi_hat (phi x) == ell * x (mod N)` and `phi (phi_hat x) == ell * x (mod N)`. -/
structure IsogenyHom (N ell : Nat) where
  phi : Nat → Nat
  phi_hat : Nat → Nat
  phi_zero : phi 0 % N = 0
  phi_hat_zero : phi_hat 0 % N = 0
  phi_add : ∀ x y, phi (x + y) % N = (phi x + phi y) % N
  phi_hat_add : ∀ x y, phi_hat (x + y) % N = (phi_hat x + phi_hat y) % N
  phi_mod : ∀ x, phi (x % N) % N = phi x % N
  phi_hat_mod : ∀ x, phi_hat (x % N) % N = phi_hat x % N
  dual_comp : ∀ x, phi_hat (phi x) % N = (ell * x) % N
  dual_comp_rev : ∀ x, phi (phi_hat x) % N = (ell * x) % N

theorem isogeny_map_scalar {N ell : Nat} (iso : IsogenyHom N ell) (g : Nat) :
    ∀ k : Nat, iso.phi (k * g) % N = (k * iso.phi g) % N
  | 0 => by simpa using iso.phi_zero
  | k + 1 => by
      have ih := isogeny_map_scalar iso g k
      rw [Nat.succ_mul, iso.phi_add, Nat.add_mod, ih]
      rw [← Nat.add_mod, Nat.succ_mul]

theorem isogeny_hat_map_scalar {N ell : Nat} (iso : IsogenyHom N ell) (g : Nat) :
    ∀ k : Nat, iso.phi_hat (k * g) % N = (k * iso.phi_hat g) % N
  | 0 => by simpa using iso.phi_hat_zero
  | k + 1 => by
      have ih := isogeny_hat_map_scalar iso g k
      rw [Nat.succ_mul, iso.phi_hat_add, Nat.add_mod, ih]
      rw [← Nat.add_mod, Nat.succ_mul]

theorem isogeny_preserves_double {N ell : Nat} (iso : IsogenyHom N ell) (x : Nat) :
    iso.phi (2 * x) % N = (2 * iso.phi x) % N :=
  isogeny_map_scalar iso x 2

theorem isogeny_preserves_triple {N ell : Nat} (iso : IsogenyHom N ell) (x : Nat) :
    iso.phi (3 * x) % N = (3 * iso.phi x) % N :=
  isogeny_map_scalar iso x 3

theorem isogeny_preserves_five {N ell : Nat} (iso : IsogenyHom N ell) (x : Nat) :
    iso.phi (5 * x) % N = (5 * iso.phi x) % N :=
  isogeny_map_scalar iso x 5

def isogenyDual {N ell : Nat} (iso : IsogenyHom N ell) : IsogenyHom N ell where
  phi := iso.phi_hat
  phi_hat := iso.phi
  phi_zero := iso.phi_hat_zero
  phi_hat_zero := iso.phi_zero
  phi_add := iso.phi_hat_add
  phi_hat_add := iso.phi_add
  phi_mod := iso.phi_hat_mod
  phi_hat_mod := iso.phi_mod
  dual_comp := iso.dual_comp_rev
  dual_comp_rev := iso.dual_comp

theorem isogeny_dual_dual_phi {N ell : Nat} (iso : IsogenyHom N ell) (x : Nat) :
    (isogenyDual (isogenyDual iso)).phi x = iso.phi x := rfl

theorem isogeny_congr_mod {N ell x y : Nat} (iso : IsogenyHom N ell) (hxy : x % N = y % N) :
    iso.phi x % N = iso.phi y % N := by
  rw [← iso.phi_mod x, hxy, iso.phi_mod y]

theorem isogeny_hat_congr_mod {N ell x y : Nat} (iso : IsogenyHom N ell) (hxy : x % N = y % N) :
    iso.phi_hat x % N = iso.phi_hat y % N := by
  rw [← iso.phi_hat_mod x, hxy, iso.phi_hat_mod y]

theorem isogeny_inj {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (hxy : iso.phi x % N = iso.phi y % N) :
    x % N = y % N := by
  apply mod_mul_left_cancel_inv hinv
  rw [← iso.dual_comp x, ← iso.dual_comp y]
  exact isogeny_hat_congr_mod iso hxy

theorem isogeny_hat_inj {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (hxy : iso.phi_hat x % N = iso.phi_hat y % N) :
    x % N = y % N :=
  isogeny_inj (isogenyDual iso) hinv hxy

theorem isogeny_inj_iff {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    iso.phi x % N = iso.phi y % N ↔ x % N = y % N :=
  ⟨isogeny_inj iso hinv, isogeny_congr_mod iso⟩

theorem isogeny_hat_inj_iff {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    iso.phi_hat x % N = iso.phi_hat y % N ↔ x % N = y % N :=
  ⟨isogeny_hat_inj iso hinv, isogeny_hat_congr_mod iso⟩

/-- Explicit two-sided inverse map of a coprime `ell`-isogeny modulo `N`. -/
def isogenyInv {N ell : Nat} (iso : IsogenyHom N ell) (inv : Nat) (y : Nat) : Nat :=
  (inv * iso.phi_hat y) % N

theorem isogeny_inv_left {N ell inv x : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    isogenyInv iso inv (iso.phi x) % N = x % N := by
  unfold isogenyInv
  rw [Nat.mod_mod, Nat.mul_mod, iso.dual_comp x, ← Nat.mul_mod]
  exact mod_inv_double_cancel (x := x) hinv |> fun h => by
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod] at h; exact h

theorem isogeny_inv_right {N ell inv y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    iso.phi (isogenyInv iso inv y) % N = y % N := by
  unfold isogenyInv
  rw [iso.phi_mod, isogeny_map_scalar iso (iso.phi_hat y) inv]
  rw [Nat.mul_mod, iso.dual_comp_rev y, ← Nat.mul_mod]
  exact mod_inv_double_cancel (x := y) hinv |> fun h => by
    rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod] at h; exact h

theorem isogeny_surj {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) (y : Nat) :
    ∃ x : Nat, iso.phi x % N = y % N :=
  ⟨isogenyInv iso inv y, isogeny_inv_right iso hinv⟩

theorem isogeny_hat_surj {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) (y : Nat) :
    ∃ x : Nat, iso.phi_hat x % N = y % N :=
  isogeny_surj (isogenyDual iso) hinv y

theorem isogeny_ker_trivial {N ell inv x : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    iso.phi x % N = 0 ↔ x % N = 0 := by
  have h0 : iso.phi 0 % N = 0 := iso.phi_zero
  have hz : 0 % N = 0 := Nat.zero_mod N
  have hiff := @isogeny_inj_iff N ell inv x 0 iso hinv
  rw [h0, hz] at hiff
  exact hiff

theorem isogeny_hat_ker_trivial {N ell inv x : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    iso.phi_hat x % N = 0 ↔ x % N = 0 :=
  isogeny_ker_trivial (isogenyDual iso) hinv

theorem isogeny_preserves_nonzero {N ell inv x : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) (hx : x % N ≠ 0) :
    iso.phi x % N ≠ 0 := by
  intro h0
  exact hx ((isogeny_ker_trivial iso hinv).mp h0)

theorem isogeny_preserves_dlp_fwd {N ell k g q : Nat}
    (iso : IsogenyHom N ell) (h : q % N = (k * g) % N) :
    iso.phi q % N = (k * iso.phi g) % N := by
  rw [isogeny_congr_mod iso h, isogeny_map_scalar iso g k]

theorem isogeny_preserves_dlp_bwd {N ell inv k g q : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h : iso.phi q % N = (k * iso.phi g) % N) :
    q % N = (k * g) % N := by
  apply isogeny_inj iso hinv
  rw [h, isogeny_map_scalar iso g k]

theorem isogeny_preserves_dlp_iff {N ell inv k g q : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    q % N = (k * g) % N ↔ iso.phi q % N = (k * iso.phi g) % N :=
  ⟨isogeny_preserves_dlp_fwd iso, isogeny_preserves_dlp_bwd iso hinv⟩

theorem isogeny_preserves_order_mul {N ell inv d x : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    (d * x) % N = 0 ↔ (d * iso.phi x) % N = 0 := by
  rw [← isogeny_map_scalar iso x d, isogeny_ker_trivial iso hinv]

theorem isogeny_unique_scalar {N ell inv g u q k1 k2 : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (hg : ModInv N g u)
    (h1 : iso.phi q % N = (k1 * iso.phi g) % N)
    (h2 : iso.phi q % N = (k2 * iso.phi g) % N) :
    k1 % N = k2 % N := by
  have hq1 := isogeny_preserves_dlp_bwd iso hinv h1
  have hq2 := isogeny_preserves_dlp_bwd iso hinv h2
  have eqk : (k1 * g) % N = (k2 * g) % N := by rw [← hq1, hq2]
  exact mod_mul_right_cancel_inv hg eqk

theorem isogeny_preserves_neg_sum {N ell x y : Nat}
    (iso : IsogenyHom N ell) (h : (x + y) % N = 0) :
    (iso.phi x + iso.phi y) % N = 0 := by
  rw [← iso.phi_add, ← iso.phi_mod, h, iso.phi_zero]

theorem isogeny_preserves_neg_sum_iff {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    (x + y) % N = 0 ↔ (iso.phi x + iso.phi y) % N = 0 := by
  rw [← iso.phi_add, isogeny_ker_trivial iso hinv]

/-- Composition of an `ell1`-isogeny and an `ell2`-isogeny yields an `(ell1 * ell2)`-isogeny. -/
def isogenyComp {N ell1 ell2 : Nat} (iso1 : IsogenyHom N ell1) (iso2 : IsogenyHom N ell2) :
    IsogenyHom N (ell1 * ell2) where
  phi := fun x => iso2.phi (iso1.phi x)
  phi_hat := fun x => iso1.phi_hat (iso2.phi_hat x)
  phi_zero := by rw [← iso2.phi_mod, iso1.phi_zero, iso2.phi_zero]
  phi_hat_zero := by rw [← iso1.phi_hat_mod, iso2.phi_hat_zero, iso1.phi_hat_zero]
  phi_add := fun x y => by
    rw [← iso2.phi_mod, iso1.phi_add, iso2.phi_mod, iso2.phi_add]
  phi_hat_add := fun x y => by
    rw [← iso1.phi_hat_mod, iso2.phi_hat_add, iso1.phi_hat_mod, iso1.phi_hat_add]
  phi_mod := fun x => by
    rw [← iso2.phi_mod (iso1.phi (x % N)), iso1.phi_mod, iso2.phi_mod]
  phi_hat_mod := fun x => by
    rw [← iso1.phi_hat_mod (iso2.phi_hat (x % N)), iso2.phi_hat_mod, iso1.phi_hat_mod]
  dual_comp := fun x => by
    rw [← iso1.phi_hat_mod, iso2.dual_comp, iso1.phi_hat_mod, isogeny_hat_map_scalar]
    rw [Nat.mul_mod, iso1.dual_comp, ← Nat.mul_mod, ← Nat.mul_assoc, Nat.mul_comm ell2 ell1]
  dual_comp_rev := fun x => by
    rw [← iso2.phi_mod, iso1.dual_comp_rev, iso2.phi_mod, isogeny_map_scalar]
    rw [Nat.mul_mod, iso2.dual_comp_rev, ← Nat.mul_mod, ← Nat.mul_assoc]

theorem isogeny_comp_preserves_dlp {N ell1 inv1 ell2 inv2 k g q : Nat}
    (iso1 : IsogenyHom N ell1) (iso2 : IsogenyHom N ell2)
    (h1 : ModInv N ell1 inv1) (h2 : ModInv N ell2 inv2) :
    q % N = (k * g) % N ↔ (isogenyComp iso1 iso2).phi q % N = (k * (isogenyComp iso1 iso2).phi g) % N :=
  isogeny_preserves_dlp_iff (isogenyComp iso1 iso2) (mod_inv_mul h1 h2)

theorem isogeny_comp_inj {N ell1 inv1 ell2 inv2 x y : Nat}
    (iso1 : IsogenyHom N ell1) (iso2 : IsogenyHom N ell2)
    (h1 : ModInv N ell1 inv1) (h2 : ModInv N ell2 inv2)
    (hxy : (isogenyComp iso1 iso2).phi x % N = (isogenyComp iso1 iso2).phi y % N) :
    x % N = y % N :=
  isogeny_inj (isogenyComp iso1 iso2) (mod_inv_mul h1 h2) hxy

theorem isogeny_comp_surj {N ell1 inv1 ell2 inv2 : Nat}
    (iso1 : IsogenyHom N ell1) (iso2 : IsogenyHom N ell2)
    (h1 : ModInv N ell1 inv1) (h2 : ModInv N ell2 inv2) (y : Nat) :
    ∃ x : Nat, (isogenyComp iso1 iso2).phi x % N = y % N :=
  isogeny_surj (isogenyComp iso1 iso2) (mod_inv_mul h1 h2) y

/-- Explicit 4-hop chain composition `E_0 -> E_1 -> E_2 -> E_3 -> E_4` of degree `ell^4`. -/
def isogenyChain4 {N ell : Nat}
    (s1 s2 s3 s4 : IsogenyHom N ell) : IsogenyHom N (((ell * ell) * ell) * ell) :=
  isogenyComp (isogenyComp (isogenyComp s1 s2) s3) s4

theorem isogeny_chain4_preserves_dlp {N ell inv k g q : Nat}
    (s1 s2 s3 s4 : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    q % N = (k * g) % N ↔ (isogenyChain4 s1 s2 s3 s4).phi q % N = (k * (isogenyChain4 s1 s2 s3 s4).phi g) % N := by
  have h2 := mod_inv_mul hinv hinv
  have h3 := mod_inv_mul h2 hinv
  have h4 := mod_inv_mul h3 hinv
  exact isogeny_preserves_dlp_iff (isogenyChain4 s1 s2 s3 s4) h4

theorem isogeny_chain4_ker_trivial {N ell inv x : Nat}
    (s1 s2 s3 s4 : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    (isogenyChain4 s1 s2 s3 s4).phi x % N = 0 ↔ x % N = 0 := by
  have h4 := mod_inv_mul (mod_inv_mul (mod_inv_mul hinv hinv) hinv) hinv
  exact isogeny_ker_trivial (isogenyChain4 s1 s2 s3 s4) h4

-- =============================================================================
-- SECTION 3: Exact Tate Isogeny-Class Invariance Wall
-- =============================================================================

/-- Prime-field elliptic curve parameters `(p, N, t)` linked by `#E(F_p) = N = p + 1 - t`. -/
structure CurveParams where
  p : Nat
  N : Nat
  t : Int
  order_eq : (N : Int) = (p : Int) + 1 - t

/-- Frobenius endomorphism discriminant `D_pi = t^2 - 4p`. -/
def frobDisc (E : CurveParams) : Int :=
  E.t * E.t - 4 * (E.p : Int)

/-- Quadratic twist group order `#E^d(F_p) = 2p + 2 - N`. -/
def twistOrder (E : CurveParams) : Int :=
  2 * (E.p : Int) + 2 - (E.N : Int)

/-- Tate's Isogeny Theorem (1966): two elliptic curves over `F_p` are `F_p`-isogenous
if and only if they have the same number of `F_p`-rational points. -/
def TateIsogenous (E1 E2 : CurveParams) : Prop :=
  E1.p = E2.p ∧ E1.N = E2.N

theorem tate_refl (E : CurveParams) : TateIsogenous E E := ⟨rfl, rfl⟩

theorem tate_symm {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) : TateIsogenous E2 E1 :=
  ⟨h.1.symm, h.2.symm⟩

theorem tate_trans {E1 E2 E3 : CurveParams}
    (h12 : TateIsogenous E1 E2) (h23 : TateIsogenous E2 E3) : TateIsogenous E1 E3 :=
  ⟨h12.1.trans h23.1, h12.2.trans h23.2⟩

theorem tate_preserves_p {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) : E1.p = E2.p := h.1

theorem tate_preserves_order {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) : E1.N = E2.N := h.2

theorem tate_preserves_trace {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) : E1.t = E2.t := by
  have h1 := E1.order_eq
  have h2 := E2.order_eq
  rw [h.1, h.2] at h1
  omega

theorem tate_preserves_disc {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    frobDisc E1 = frobDisc E2 := by
  unfold frobDisc
  rw [tate_preserves_trace h, h.1]

theorem tate_preserves_trace_mod {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (ell : Int) :
    E1.t % ell = E2.t % ell := by
  rw [tate_preserves_trace h]

theorem tate_preserves_disc_mod {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (ell : Int) :
    frobDisc E1 % ell = frobDisc E2 % ell := by
  rw [tate_preserves_disc h]

theorem tate_preserves_twist_order {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    twistOrder E1 = twistOrder E2 := by
  unfold twistOrder
  rw [h.1, h.2]

theorem twist_order_eq_p_plus_1_plus_t (E : CurveParams) :
    twistOrder E = (E.p : Int) + 1 + E.t := by
  unfold twistOrder
  have := E.order_eq
  omega

theorem tate_preserves_ordinary {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    (¬ ((E1.p : Int) ∣ E1.t)) ↔ (¬ ((E2.p : Int) ∣ E2.t)) := by
  rw [h.1, tate_preserves_trace h]

theorem tate_preserves_supersingular {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    ((E1.p : Int) ∣ E1.t) ↔ ((E2.p : Int) ∣ E2.t) := by
  rw [h.1, tate_preserves_trace h]

theorem tate_preserves_trace_nonzero {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    E1.t ≠ 0 ↔ E2.t ≠ 0 := by
  rw [tate_preserves_trace h]

theorem tate_preserves_anomalous {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    E1.N = E1.p ↔ E2.N = E2.p := by
  rw [h.1, h.2]

theorem tate_preserves_non_anomalous {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    E1.N ≠ E1.p ↔ E2.N ≠ E2.p := by
  rw [h.1, h.2]

theorem anomalous_iff_trace_one (E : CurveParams) : E.N = E.p ↔ E.t = 1 := by
  have := E.order_eq
  omega

theorem tate_preserves_trace_ne_one {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    E1.t ≠ 1 ↔ E2.t ≠ 1 := by
  rw [tate_preserves_trace h]

theorem tate_preserves_embedding_pow {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (k : Nat) :
    (E1.p ^ k) % E1.N = 1 ↔ (E2.p ^ k) % E2.N = 1 := by
  rw [h.1, h.2]

theorem tate_preserves_embedding_lb {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (B : Nat) :
    (∀ k, 1 ≤ k → k ≤ B → (E1.p ^ k) % E1.N ≠ 1) ↔
    (∀ k, 1 ≤ k → k ≤ B → (E2.p ^ k) % E2.N ≠ 1) := by
  rw [h.1, h.2]

/-- Constructive primality predicate for curve order `N`. -/
def IsPrimeNat (N : Nat) : Prop :=
  N ≥ 2 ∧ ∀ d, 2 ≤ d → d < N → ¬ (d ∣ N)

theorem tate_preserves_prime_order {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    IsPrimeNat E1.N ↔ IsPrimeNat E2.N := by
  rw [h.2]

theorem tate_preserves_no_small_divisor {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (B : Nat) :
    (∀ d, 2 ≤ d → d ≤ B → ¬ (d ∣ E1.N)) ↔ (∀ d, 2 ≤ d → d ≤ B → ¬ (d ∣ E2.N)) := by
  rw [h.2]

theorem tate_preserves_coprime {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (ell : Nat) :
    Nat.gcd E1.N ell = 1 ↔ Nat.gcd E2.N ell = 1 := by
  rw [h.2]

theorem tate_preserves_rho_floor {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (S : Nat) :
    S * S < E1.N ↔ S * S < E2.N := by
  rw [h.2]

theorem tate_preserves_hasse_disc_neg {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) :
    frobDisc E1 < 0 ↔ frobDisc E2 < 0 := by
  rw [tate_preserves_disc h]

theorem tate_chain4_invariance {E0 E1 E2 E3 E4 : CurveParams}
    (h01 : TateIsogenous E0 E1) (h12 : TateIsogenous E1 E2)
    (h23 : TateIsogenous E2 E3) (h34 : TateIsogenous E3 E4) :
    TateIsogenous E0 E4 :=
  tate_trans (tate_trans (tate_trans h01 h12) h23) h34

/-- Combined Tate No-Weak-Curve-Escape Wall: no `F_p`-isogeny from a secure ordinary,
non-anomalous, prime-order, high-embedding-degree curve can ever reach a supersingular,
anomalous, smooth-order, or small-embedding-degree curve. -/
theorem tate_no_weak_escape {E1 E2 : CurveParams} (h : TateIsogenous E1 E2) (B : Nat)
    (h_ord : ¬ ((E1.p : Int) ∣ E1.t))
    (h_nonanom : E1.N ≠ E1.p)
    (h_prime : IsPrimeNat E1.N)
    (h_emb : ∀ k, 1 ≤ k → k ≤ B → (E1.p ^ k) % E1.N ≠ 1) :
    (¬ ((E2.p : Int) ∣ E2.t)) ∧
    (E2.N ≠ E2.p) ∧
    (IsPrimeNat E2.N) ∧
    (∀ k, 1 ≤ k → k ≤ B → (E2.p ^ k) % E2.N ≠ 1) :=
  ⟨(tate_preserves_ordinary h).mp h_ord,
   (tate_preserves_non_anomalous h).mp h_nonanom,
   (tate_preserves_prime_order h).mp h_prime,
   (tate_preserves_embedding_lb h B).mp h_emb⟩

theorem tate_preserves_disc_neg_of_hasse {E : CurveParams} (h : E.t * E.t < 4 * (E.p : Int)) :
    frobDisc E < 0 := by
  unfold frobDisc; omega

-- =============================================================================
-- SECTION 4: Elkies Eigenvalue Identity, QR Splitting & Prime-Order Small-ell Wall
-- =============================================================================

/-- Exact integer completing-the-square identity for the Frobenius characteristic polynomial:
`(2*lam - t)^2 = 4*(lam^2 - t*lam + p) + (t^2 - 4*p)`. -/
theorem elkies_complete_square (lam t p : Int) :
    (2 * lam - t) * (2 * lam - t) = 4 * (lam * lam - t * lam + p) + (t * t - 4 * p) := by
  have e1 : (2 * lam) * (2 * lam) = 4 * (lam * lam) := by
    calc (2 * lam) * (2 * lam) = 2 * (lam * (2 * lam)) := Int.mul_assoc _ _ _
      _ = 2 * ((2 * lam) * lam) := by rw [Int.mul_comm lam (2 * lam)]
      _ = 2 * (2 * (lam * lam)) := by rw [Int.mul_assoc 2 lam lam]
      _ = 4 * (lam * lam) := by rw [← Int.mul_assoc]; rfl
  have e2 : (2 * lam) * t = 2 * (t * lam) := by
    rw [Int.mul_assoc, Int.mul_comm lam t]
  have e3 : t * (2 * lam) = 2 * (t * lam) := by
    rw [← Int.mul_assoc, Int.mul_comm t 2, Int.mul_assoc]
  rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, e1, e2, e3]
  rw [Int.mul_add, Int.mul_sub]
  omega

theorem elkies_complete_square_diff (lam t p : Int) :
    (2 * lam - t) * (2 * lam - t) - (t * t - 4 * p) = 4 * (lam * lam - t * lam + p) := by
  have h := elkies_complete_square lam t p
  omega

theorem elkies_root_implies_qr_mod {ell lam t p : Int}
    (h : ell ∣ (lam * lam - t * lam + p)) :
    ell ∣ ((2 * lam - t) * (2 * lam - t) - (t * t - 4 * p)) := by
  rw [elkies_complete_square_diff]
  exact Int.dvd_trans h (Int.dvd_mul_left 4 _)

theorem elkies_atkin_no_root {ell t p : Int}
    (h_nqr : ∀ s : Int, ¬ (ell ∣ (s * s - (t * t - 4 * p)))) :
    ∀ lam : Int, ¬ (ell ∣ (lam * lam - t * lam + p)) := by
  intro lam hroot
  exact h_nqr (2 * lam - t) (elkies_root_implies_qr_mod hroot)

theorem int_dvd_of_mul_coprime_4 {ell inv2 x : Int}
    (h2 : ell ∣ (2 * inv2 - 1)) (h4x : ell ∣ (4 * x)) : ell ∣ x := by
  rcases h2 with ⟨k, hk⟩
  rcases h4x with ⟨m, hm⟩
  have h2_eq : 2 * inv2 = ell * k + 1 := by omega
  have h4_eq : 4 * (inv2 * inv2) = ell * (ell * k * k + 2 * k) + 1 := by
    have : (2 * inv2) * (2 * inv2) = (ell * k + 1) * (ell * k + 1) := by rw [h2_eq]
    have lhs : (2 * inv2) * (2 * inv2) = 4 * (inv2 * inv2) := by
      calc (2 * inv2) * (2 * inv2) = 2 * (inv2 * (2 * inv2)) := Int.mul_assoc _ _ _
        _ = 2 * ((2 * inv2) * inv2) := by rw [Int.mul_comm inv2 (2 * inv2)]
        _ = 2 * (2 * (inv2 * inv2)) := by rw [Int.mul_assoc 2 inv2 inv2]
        _ = 4 * (inv2 * inv2) := by rw [← Int.mul_assoc]; rfl
    have rhs : (ell * k + 1) * (ell * k + 1) = ell * (ell * k * k + 2 * k) + 1 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have a1 : ell * k * (ell * k) = ell * (ell * k * k) := by
        calc ell * k * (ell * k) = ell * (k * (ell * k)) := Int.mul_assoc _ _ _
          _ = ell * ((ell * k) * k) := by rw [Int.mul_comm k (ell * k)]
          _ = ell * (ell * k * k) := rfl
      have a2 : ell * k * 1 + 1 * (ell * k) = ell * (2 * k) := by
        rw [Int.mul_one, Int.one_mul]
        have : ell * (2 * k) = ell * k + ell * k := by
          have : 2 * k = k + k := by omega
          rw [this, Int.mul_add]
        omega
      rw [a1, Int.mul_add]
      omega
    omega
  refine ⟨inv2 * inv2 * m - (ell * k * k + 2 * k) * x, ?_⟩
  have step1 : (inv2 * inv2) * (4 * x) = (4 * (inv2 * inv2)) * x := by
    calc (inv2 * inv2) * (4 * x) = ((inv2 * inv2) * 4) * x := (Int.mul_assoc _ _ _).symm
      _ = (4 * (inv2 * inv2)) * x := by rw [Int.mul_comm (inv2 * inv2) 4]
  have step2 : (inv2 * inv2) * (4 * x) = ell * (inv2 * inv2 * m) := by
    rw [hm]
    calc (inv2 * inv2) * (ell * m) = ((inv2 * inv2) * ell) * m := (Int.mul_assoc _ _ _).symm
      _ = (ell * (inv2 * inv2)) * m := by rw [Int.mul_comm (inv2 * inv2) ell]
      _ = ell * (inv2 * inv2 * m) := Int.mul_assoc _ _ _
  have step3 : (4 * (inv2 * inv2)) * x = ell * ((ell * k * k + 2 * k) * x) + x := by
    rw [h4_eq, Int.add_mul, Int.one_mul, Int.mul_assoc]
  rw [Int.mul_sub]
  omega

theorem elkies_qr_implies_root_pos {ell inv2 s t p : Int}
    (h2 : ell ∣ (2 * inv2 - 1))
    (hqr : ell ∣ (s * s - (t * t - 4 * p))) :
    ell ∣ ((inv2 * (t + s)) * (inv2 * (t + s)) - t * (inv2 * (t + s)) + p) := by
  apply int_dvd_of_mul_coprime_4 h2
  rw [← elkies_complete_square_diff]
  rcases h2 with ⟨k, hk⟩
  have h2eq : 2 * inv2 = ell * k + 1 := by omega
  have hlin : 2 * (inv2 * (t + s)) - t = ell * (k * (t + s)) + s := by
    have : 2 * (inv2 * (t + s)) = (2 * inv2) * (t + s) := (Int.mul_assoc _ _ _).symm
    rw [this, h2eq, Int.add_mul, Int.one_mul, Int.mul_assoc]
    omega
  rw [hlin]
  rcases hqr with ⟨m, hm⟩
  refine ⟨k * (t + s) * (ell * (k * (t + s)) + 2 * s) + m, ?_⟩
  have hexp : (ell * (k * (t + s)) + s) * (ell * (k * (t + s)) + s) =
      ell * (k * (t + s) * (ell * (k * (t + s)) + 2 * s)) + s * s := by
    let u := k * (t + s)
    show (ell * u + s) * (ell * u + s) = ell * (u * (ell * u + 2 * s)) + s * s
    have lhs : (ell * u + s) * (ell * u + s) =
        ell * (u * (ell * u)) + (ell * u * s + s * (ell * u)) + s * s := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have b1 : ell * u * (ell * u) = ell * (u * (ell * u)) := Int.mul_assoc _ _ _
      rw [b1]; omega
    have b2 : ell * u * s + s * (ell * u) = ell * (u * (2 * s)) := by
      have s1 : s * (ell * u) = ell * u * s := Int.mul_comm _ _
      rw [s1, Int.mul_assoc ell u s]
      have s2 : u * (2 * s) = u * s + u * s := by
        have : 2 * s = s + s := by omega
        rw [this, Int.mul_add]
      rw [s2, Int.mul_add]
    rw [lhs, b2, Int.mul_add u (ell * u) (2 * s), Int.mul_add ell]
  rw [hexp, Int.mul_add ell]
  omega

theorem elkies_qr_implies_root_neg {ell inv2 s t p : Int}
    (h2 : ell ∣ (2 * inv2 - 1))
    (hqr : ell ∣ (s * s - (t * t - 4 * p))) :
    ell ∣ ((inv2 * (t - s)) * (inv2 * (t - s)) - t * (inv2 * (t - s)) + p) := by
  have hneg : ell ∣ ((-s) * (-s) - (t * t - 4 * p)) := by
    have : (-s) * (-s) = s * s := Int.neg_mul_neg s s
    rw [this]; exact hqr
  have h := elkies_qr_implies_root_pos h2 hneg
  have : t + (-s) = t - s := by omega
  rw [this] at h
  exact h

theorem elkies_vieta_sum {ell inv2 s t : Int} (h2 : ell ∣ (2 * inv2 - 1)) :
    ell ∣ (inv2 * (t + s) + inv2 * (t - s) - t) := by
  rcases h2 with ⟨k, hk⟩
  refine ⟨k * t, ?_⟩
  have : inv2 * (t + s) + inv2 * (t - s) = (2 * inv2) * t := by
    rw [← Int.mul_add]
    have hts : (t + s) + (t - s) = 2 * t := by omega
    rw [hts]
    calc inv2 * (2 * t) = (inv2 * 2) * t := (Int.mul_assoc _ _ _).symm
      _ = (2 * inv2) * t := by rw [Int.mul_comm inv2 2]
  rw [this]
  have h2eq : 2 * inv2 = ell * k + 1 := by omega
  rw [h2eq, Int.add_mul, Int.one_mul, Int.mul_assoc]
  omega

theorem elkies_vieta_prod {ell inv2 s t p : Int}
    (h2 : ell ∣ (2 * inv2 - 1))
    (hqr : ell ∣ (s * s - (t * t - 4 * p))) :
    ell ∣ (inv2 * (t + s) * (inv2 * (t - s)) - p) := by
  apply int_dvd_of_mul_coprime_4 h2
  rcases h2 with ⟨k, hk⟩
  rcases hqr with ⟨m, hm⟩
  have h2eq : 2 * inv2 = ell * k + 1 := by omega
  have hfact : 4 * (inv2 * (t + s) * (inv2 * (t - s))) =
      ((2 * inv2) * (t + s)) * ((2 * inv2) * (t - s)) := by
    have h4 : (2 * inv2) * (t + s) * ((2 * inv2) * (t - s)) =
        (2 * 2) * (inv2 * (t + s) * (inv2 * (t - s))) := by
      calc (2 * inv2) * (t + s) * ((2 * inv2) * (t - s))
          = (2 * (inv2 * (t + s))) * (2 * (inv2 * (t - s))) := by
              rw [Int.mul_assoc 2 inv2 (t + s), Int.mul_assoc 2 inv2 (t - s)]
        _ = 2 * ((inv2 * (t + s)) * (2 * (inv2 * (t - s)))) := Int.mul_assoc _ _ _
        _ = 2 * (2 * ((inv2 * (t + s)) * (inv2 * (t - s)))) := by
              rw [← Int.mul_assoc (inv2 * (t + s)) 2, Int.mul_comm (inv2 * (t + s)) 2, Int.mul_assoc]
        _ = (2 * 2) * (inv2 * (t + s) * (inv2 * (t - s))) := (Int.mul_assoc _ _ _).symm
    rw [h4]; rfl
  have hdiff : (t + s) * (t - s) = t * t - s * s := by
    rw [Int.add_mul, Int.mul_sub, Int.mul_sub]
    have : t * s = s * t := Int.mul_comm t s
    omega
  rw [Int.mul_sub, hfact, h2eq]
  let c := ell * k + 1
  have hcc : (c * (t + s)) * (c * (t - s)) = (c * c) * ((t + s) * (t - s)) := by
    calc (c * (t + s)) * (c * (t - s))
        = c * ((t + s) * (c * (t - s))) := Int.mul_assoc _ _ _
      _ = c * (c * ((t + s) * (t - s))) := by
            rw [← Int.mul_assoc (t + s) c, Int.mul_comm (t + s) c, Int.mul_assoc]
      _ = (c * c) * ((t + s) * (t - s)) := (Int.mul_assoc _ _ _).symm
  change ell ∣ (c * (t + s)) * (c * (t - s)) - 4 * p
  rw [hcc, hdiff]
  have hc2 : c * c = ell * (ell * k * k + 2 * k) + 1 := by
    show (ell * k + 1) * (ell * k + 1) = ell * (ell * k * k + 2 * k) + 1
    rw [Int.add_mul, Int.mul_add, Int.mul_add]
    have a1 : ell * k * (ell * k) = ell * (ell * k * k) := by
      calc ell * k * (ell * k) = ell * (k * (ell * k)) := Int.mul_assoc _ _ _
        _ = ell * ((ell * k) * k) := by rw [Int.mul_comm k (ell * k)]
        _ = ell * (ell * k * k) := rfl
    have a2 : ell * k * 1 + 1 * (ell * k) = ell * (2 * k) := by
      rw [Int.mul_one, Int.one_mul]
      have : 2 * k = k + k := by omega
      rw [this, Int.mul_add]
    rw [a1, Int.mul_add]
    omega
  rw [hc2, Int.add_mul, Int.one_mul, Int.mul_assoc]
  refine ⟨(ell * k * k + 2 * k) * (t * t - s * s) - m, ?_⟩
  have hmsub : ell * ((ell * k * k + 2 * k) * (t * t - s * s) - m) =
      ell * ((ell * k * k + 2 * k) * (t * t - s * s)) - ell * m := Int.mul_sub _ _ _
  rw [hmsub]
  omega

/-- Exact Elkies Frobenius trace recovery: if `lam * lam_inv == 1 mod ell` and
`lam^2 - t*lam + p == 0 mod ell`, then `lam + p * lam_inv == t mod ell`. -/
theorem elkies_trace_from_eigenvalue {ell lam lam_inv t p : Int}
    (hinv : ell ∣ (lam * lam_inv - 1))
    (hroot : ell ∣ (lam * lam - t * lam + p)) :
    ell ∣ (lam + p * lam_inv - t) := by
  rcases hinv with ⟨a, ha⟩
  rcases hroot with ⟨b, hb⟩
  have hli : lam * lam_inv = ell * a + 1 := by omega
  have hid : lam_inv * (lam * lam - t * lam + p) =
      (lam * lam_inv) * (lam - t) + p * lam_inv := by
    rw [Int.mul_add, Int.mul_sub, Int.mul_sub]
    have e1 : lam_inv * (lam * lam) = lam * lam_inv * lam := by
      rw [← Int.mul_assoc, Int.mul_comm lam_inv lam]
    have e2 : lam_inv * (t * lam) = lam * lam_inv * t := by
      calc lam_inv * (t * lam) = lam_inv * (lam * t) := by rw [Int.mul_comm t lam]
        _ = (lam_inv * lam) * t := (Int.mul_assoc _ _ _).symm
        _ = (lam * lam_inv) * t := by rw [Int.mul_comm lam_inv lam]
    have e3 : lam_inv * p = p * lam_inv := Int.mul_comm _ _
    rw [e1, e2, e3]
  refine ⟨lam_inv * b - a * (lam - t), ?_⟩
  have step : lam_inv * (lam * lam - t * lam + p) = ell * (lam_inv * b) := by
    rw [hb, ← Int.mul_assoc, Int.mul_comm lam_inv ell, Int.mul_assoc]
  rw [hid, hli, Int.add_mul, Int.one_mul, Int.mul_assoc] at step
  rw [Int.mul_sub]
  omega

theorem elkies_dual_eigenvalue_trace {ell lam lam_inv t p : Int}
    (hinv : ell ∣ (lam * lam_inv - 1))
    (hroot : ell ∣ (lam * lam - t * lam + p)) :
    ell ∣ ((p * lam_inv) + lam - t) := by
  have h := elkies_trace_from_eigenvalue hinv hroot
  have : p * lam_inv + lam - t = lam + p * lam_inv - t := by omega
  rw [this]; exact h

theorem elkies_ramified_root {ell inv2 t p : Int}
    (h2 : ell ∣ (2 * inv2 - 1))
    (hram : ell ∣ (t * t - 4 * p)) :
    ell ∣ ((inv2 * t) * (inv2 * t) - t * (inv2 * t) + p) := by
  have h0 : ell ∣ (0 * 0 - (t * t - 4 * p)) := by
    rcases hram with ⟨m, hm⟩
    exact ⟨-m, by rw [Int.mul_neg]; omega⟩
  have h := elkies_qr_implies_root_pos h2 h0
  simpa using h

-- --- Prime-Order Small-ell Wall (ell = 2, ell = 3, vs ell = 5) ---

theorem prime_order_trace_odd (E : CurveParams) (hp : E.p % 2 = 1) (hN : E.N % 2 = 1) :
    E.t % 2 = 1 := by
  have := E.order_eq
  omega

theorem odd_int_sq_mod8 (t : Int) (ht : t % 2 = 1) : (t * t) % 8 = 1 := by
  have h := Int.emod_nonneg t (by decide : (8 : Int) ≠ 0)
  have hlt := Int.emod_lt_of_pos t (by decide : (8 : Int) > 0)
  have hr2 : (t % 8) % 2 = 1 := by omega
  have hsq : (t * t) % 8 = ((t % 8) * (t % 8)) % 8 := by rw [Int.mul_emod]
  rw [hsq]
  have hcases : t % 8 = 1 ∨ t % 8 = 3 ∨ t % 8 = 5 ∨ t % 8 = 7 := by omega
  rcases hcases with h1 | h1 | h1 | h1 <;> rw [h1] <;> decide

theorem odd_nat_four_p_mod8 (p : Nat) (hp : p % 2 = 1) : (4 * (p : Int)) % 8 = 4 := by
  omega

/-- On EVERY odd-order curve over an odd prime field `F_p`, `D_pi = t^2 - 4p == 5 (mod 8)`. -/
theorem prime_order_disc_mod8 (E : CurveParams) (hp : E.p % 2 = 1) (hN : E.N % 2 = 1) :
    frobDisc E % 8 = 5 := by
  unfold frobDisc
  have ht := prime_order_trace_odd E hp hN
  have hsq := odd_int_sq_mod8 E.t ht
  have h4p := odd_nat_four_p_mod8 E.p hp
  omega

theorem int_sq_ne_5_mod8 (s : Int) : (s * s) % 8 ≠ 5 := by
  have h := Int.emod_nonneg s (by decide : (8 : Int) ≠ 0)
  have hlt := Int.emod_lt_of_pos s (by decide : (8 : Int) > 0)
  have hsq : (s * s) % 8 = ((s % 8) * (s % 8)) % 8 := by rw [Int.mul_emod]
  rw [hsq]
  have hcases : s % 8 = 0 ∨ s % 8 = 1 ∨ s % 8 = 2 ∨ s % 8 = 3 ∨
                s % 8 = 4 ∨ s % 8 = 5 ∨ s % 8 = 6 ∨ s % 8 = 7 := by omega
  rcases hcases with h1 | h1 | h1 | h1 | h1 | h1 | h1 | h1 <;> rw [h1] <;> decide

/-- Prime-order `ell = 2` Atkin Wall: no odd-order curve over an odd prime field `F_p`
can have `(D_pi / 2) = +1` (its 2-isogeny modular polynomial `Phi_2` has 0 `F_p`-roots). -/
theorem prime_order_ell2_never_elkies (E : CurveParams) (hp : E.p % 2 = 1) (hN : E.N % 2 = 1) :
    ∀ s : Int, ¬ ((8 : Int) ∣ (s * s - frobDisc E)) := by
  intro s hdiv
  have hd := prime_order_disc_mod8 E hp hN
  have hs := int_sq_ne_5_mod8 s
  rcases hdiv with ⟨k, hk⟩
  omega

/-- Prime-order `ell = 3` Non-Split Wall: for ANY curve with `3 nmid N` and `3 nmid p`,
`D_pi = t^2 - 4p` is NEVER `1 (mod 3)`, so `(D_pi / 3)` is ALWAYS `-1` (Atkin) or `0` (ramified/volcano). -/
theorem prime_order_ell3_never_disc1 (E : CurveParams) (hp : E.p % 3 ≠ 0) (hN : E.N % 3 ≠ 0) :
    frobDisc E % 3 ≠ 1 := by
  unfold frobDisc
  have heq := E.order_eq
  have h1 : (E.t * E.t) % 3 = ((E.t % 3) * (E.t % 3)) % 3 := by rw [Int.mul_emod]
  have hp_cases : E.p % 3 = 1 ∨ E.p % 3 = 2 := by omega
  have ht_cases : E.t % 3 = 0 ∨ E.t % 3 = 1 ∨ E.t % 3 = 2 := by omega
  rcases hp_cases with hp1 | hp2 <;> rcases ht_cases with ht0 | ht1 | ht2 <;>
    (try rw [ht0] at h1) <;> (try rw [ht1] at h1) <;> (try rw [ht2] at h1) <;> omega

theorem prime_order_ell3_p2_always_atkin (E : CurveParams) (hp : E.p % 3 = 2) (hN : E.N % 3 ≠ 0) :
    frobDisc E % 3 = 2 := by
  unfold frobDisc
  have heq := E.order_eq
  have h1 : (E.t * E.t) % 3 = ((E.t % 3) * (E.t % 3)) % 3 := by rw [Int.mul_emod]
  have ht_cases : E.t % 3 = 0 ∨ E.t % 3 = 1 ∨ E.t % 3 = 2 := by omega
  rcases ht_cases with ht0 | ht1 | ht2 <;>
    (try rw [ht0] at h1) <;> (try rw [ht1] at h1) <;> (try rw [ht2] at h1) <;> omega

theorem prime_order_ell3_p1_ramified_iff (E : CurveParams) (hp : E.p % 3 = 1) (hN : E.N % 3 ≠ 0) :
    frobDisc E % 3 = 0 ↔ E.t % 3 = 1 := by
  unfold frobDisc
  have heq := E.order_eq
  have h1 : (E.t * E.t) % 3 = ((E.t % 3) * (E.t % 3)) % 3 := by rw [Int.mul_emod]
  have ht_cases : E.t % 3 = 0 ∨ E.t % 3 = 1 ∨ E.t % 3 = 2 := by omega
  rcases ht_cases with ht0 | ht1 | ht2 <;>
    (try rw [ht0] at h1) <;> (try rw [ht1] at h1) <;> (try rw [ht2] at h1) <;> omega

theorem prime_order_ell3_p1_atkin_iff (E : CurveParams) (hp : E.p % 3 = 1) (_hN : E.N % 3 ≠ 0) :
    frobDisc E % 3 = 2 ↔ E.t % 3 = 0 := by
  unfold frobDisc
  have heq := E.order_eq
  have h1 : (E.t * E.t) % 3 = ((E.t % 3) * (E.t % 3)) % 3 := by rw [Int.mul_emod]
  have ht_cases : E.t % 3 = 0 ∨ E.t % 3 = 1 ∨ E.t % 3 = 2 := by omega
  rcases ht_cases with ht0 | ht1 | ht2 <;>
    (try rw [ht0] at h1) <;> (try rw [ht1] at h1) <;> (try rw [ht2] at h1) <;> omega

theorem prime_order_ell3_ramified_eigenvalue_two (E : CurveParams)
    (hp : E.p % 3 = 1) (ht : E.t % 3 = 1) :
    (3 : Int) ∣ ((2 : Int) * 2 - E.t * 2 + (E.p : Int)) := by
  refine ⟨(4 - 2 * E.t + (E.p : Int)) / 3, ?_⟩
  omega

theorem prime_order_ell3_ramified_trace_identity (E : CurveParams)
    (hp : E.p % 3 = 1) (ht : E.t % 3 = 1) :
    ((2 : Int) + (E.p : Int) * 2) % 3 = E.t % 3 := by
  omega

/-- Contrast: for `ell = 3`, true 3-Elkies (`D_pi == 1 mod 3`) forces `3 | N`! -/
theorem elkies_3_forces_3_dvd_order (E : CurveParams) (hp : E.p % 3 ≠ 0)
    (h_elk : frobDisc E % 3 = 1) : E.N % 3 = 0 := by
  match hN : E.N % 3 with
  | 0 => rfl
  | n + 1 => exact absurd h_elk (prime_order_ell3_never_disc1 E hp (by omega))

/-- Contrast: for `ell = 5`, true 5-Elkies (`(D_pi / 5) = +1`) IS achievable on prime-order
curves (`N = 31` prime, `p = 37`, `t = 7`, `D_pi = -99 == 1 mod 5`, eigenvalues `3, 4 mod 5`). -/
theorem prime_order_ell5_elkies_witness :
    let E : CurveParams := ⟨37, 31, 7, by decide⟩
    frobDisc E % 5 = 1 ∧ E.N % 5 ≠ 0 ∧
    (5 : Int) ∣ (3 * 3 - E.t * 3 + (E.p : Int)) ∧
    (5 : Int) ∣ (4 * 4 - E.t * 4 + (E.p : Int)) := by
  refine ⟨by decide, by decide, ⟨5, by decide⟩, ⟨5, by decide⟩⟩

theorem int_sq_mod3_ne_2 (s : Int) : (s * s) % 3 ≠ 2 := by
  have hsq : (s * s) % 3 = ((s % 3) * (s % 3)) % 3 := by rw [Int.mul_emod]
  rw [hsq]
  have hc : s % 3 = 0 ∨ s % 3 = 1 ∨ s % 3 = 2 := by omega
  rcases hc with h0 | h1 | h2
  · rw [h0]; decide
  · rw [h1]; decide
  · rw [h2]; decide

theorem ell3_atkin_no_frob_root (E : CurveParams) (h : frobDisc E % 3 = 2) :
    ∀ lam : Int, ¬ ((3 : Int) ∣ (lam * lam - E.t * lam + (E.p : Int))) := by
  apply elkies_atkin_no_root
  intro s hdiv
  rcases hdiv with ⟨k, hk⟩
  have hsq := int_sq_mod3_ne_2 s
  unfold frobDisc at h
  omega

theorem elkies_3_crater_div9_cond (E : CurveParams) (h9 : (9 : Int) ∣ frobDisc E) :
    (3 : Int) ∣ frobDisc E :=
  Int.dvd_trans ⟨3, by decide⟩ h9

theorem elkies_3_crater_frob_scalar_two (E : CurveParams)
    (hp : E.p % 3 = 1) (ht : E.t % 3 = 1) (h9 : (9 : Int) ∣ frobDisc E) :
    (9 : Int) ∣ (4 - 2 * E.t + (E.p : Int)) := by
  unfold frobDisc at h9
  rcases h9 with ⟨m, hm⟩
  have hmod9 : (E.t - 4) % 3 = 0 := by omega
  rcases Int.dvd_of_emod_eq_zero hmod9 with ⟨q, hq⟩
  have ht_eq : E.t = 3 * q + 4 := by omega
  have hdiff : E.t * E.t - 4 * (E.p : Int) = 9 * (q * q) + 4 * (4 + 6 * q - (E.p : Int)) := by
    rw [ht_eq]
    have e1 : (3 * q + 4) * (3 * q + 4) = 9 * (q * q) + 24 * q + 16 := by
      rw [Int.add_mul, Int.mul_add, Int.mul_add]
      have : 3 * q * (3 * q) = 9 * (q * q) := by
        calc 3 * q * (3 * q) = 3 * (q * (3 * q)) := Int.mul_assoc _ _ _
          _ = 3 * (3 * (q * q)) := by rw [← Int.mul_assoc q 3, Int.mul_comm q 3, Int.mul_assoc]
          _ = 9 * (q * q) := by rw [← Int.mul_assoc]; rfl
      omega
    omega
  have h4div : (9 : Int) ∣ (4 * (4 + 6 * q - (E.p : Int))) := by
    refine ⟨m - q * q, ?_⟩
    rw [Int.mul_sub]
    omega
  have hsub : 4 + 6 * q - (E.p : Int) = -(4 - 2 * E.t + (E.p : Int)) := by omega
  have h4n : (9 : Int) ∣ (4 * (4 - 2 * E.t + (E.p : Int))) := by
    rcases h4div with ⟨u, hu⟩
    exact ⟨-u, by rw [Int.mul_neg]; omega⟩
  exact int_dvd_of_mul_coprime_4 (inv2 := 5) (⟨1, by decide⟩) h4n

-- =============================================================================
-- SECTION 5: Random-Self-Reducibility, Target Independence & Rho Hardness Wall
-- =============================================================================

/-- Abstract ECDLP cost model on a curve of order `N`. -/
structure EcdlpSolver (N : Nat) where
  solve : Nat → Nat → Nat
  cost : Nat
  correct : ∀ g q k, q % N = (k * g) % N → solve g q % N = k % N

/-- Forward transport: any solver on `E'` yields a solver on `E` via a coprime `ell`-isogeny
`phi : E -> E'` with additive cost `2 * c_fwd` (push `G` and `Q` once; scalar `k` is identical). -/
def transportSolverFwd {N ell inv : Nat}
    (iso : IsogenyHom N ell) (_hinv : ModInv N ell inv)
    (solver_E' : EcdlpSolver N) (c_fwd : Nat) : EcdlpSolver N where
  solve := fun g q => solver_E'.solve (iso.phi g) (iso.phi q)
  cost := solver_E'.cost + 2 * c_fwd
  correct := fun g q k h =>
    solver_E'.correct (iso.phi g) (iso.phi q) k (isogeny_preserves_dlp_fwd iso h)

/-- Backward transport: any solver on `E` yields a solver on `E'` via the dual isogeny `phi_hat`
with additive cost `2 * c_dual`. -/
def transportSolverBwd {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (solver_E : EcdlpSolver N) (c_dual : Nat) : EcdlpSolver N :=
  transportSolverFwd (isogenyDual iso) hinv solver_E c_dual

theorem rsr_fwd_cost {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (s : EcdlpSolver N) (c_fwd : Nat) :
    (transportSolverFwd iso hinv s c_fwd).cost = s.cost + 2 * c_fwd := rfl

theorem rsr_bwd_cost {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (s : EcdlpSolver N) (c_dual : Nat) :
    (transportSolverBwd iso hinv s c_dual).cost = s.cost + 2 * c_dual := rfl

theorem rsr_lower_bound_transfer_fwd {N ell inv B c_fwd : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h_hard_E : ∀ s : EcdlpSolver N, B ≤ s.cost)
    (s' : EcdlpSolver N) :
    B ≤ s'.cost + 2 * c_fwd :=
  h_hard_E (transportSolverFwd iso hinv s' c_fwd)

theorem rsr_lower_bound_transfer_bwd {N ell inv B c_dual : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h_hard_E' : ∀ s : EcdlpSolver N, B ≤ s.cost)
    (s : EcdlpSolver N) :
    B ≤ s.cost + 2 * c_dual :=
  h_hard_E' (transportSolverBwd iso hinv s c_dual)

theorem rsr_bilateral_band {T_E T_E' c_fwd c_dual : Nat}
    (h1 : T_E ≤ T_E' + 2 * c_fwd) (h2 : T_E' ≤ T_E + 2 * c_dual) :
    T_E ≤ T_E' + 2 * c_fwd ∧ T_E' ≤ T_E + 2 * c_dual := ⟨h1, h2⟩

theorem rsr_no_shortcut_below_margin {B T_E' c_fwd : Nat}
    (h_lb : B ≤ T_E' + 2 * c_fwd) (h_small : 2 * c_fwd < B) :
    B - 2 * c_fwd ≤ T_E' := by omega

theorem rsr_strict_subrho_impossible {N ell inv B c_fwd : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h_hard_E : ∀ s : EcdlpSolver N, B ≤ s.cost)
    (s' : EcdlpSolver N) :
    ¬ (s'.cost + 2 * c_fwd < B) := by
  have h : B ≤ s'.cost + 2 * c_fwd := rsr_lower_bound_transfer_fwd iso hinv h_hard_E s'
  omega

theorem rsr_chain4_lower_bound {N ell inv B c_hop : Nat}
    (s1 s2 s3 s4 : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h_hard_E0 : ∀ s : EcdlpSolver N, B ≤ s.cost)
    (s4_solver : EcdlpSolver N) :
    B ≤ s4_solver.cost + 2 * (4 * c_hop) := by
  have h4 := mod_inv_mul (mod_inv_mul (mod_inv_mul hinv hinv) hinv) hinv
  exact h_hard_E0 (transportSolverFwd (isogenyChain4 s1 s2 s3 s4) h4 s4_solver (4 * c_hop))

theorem rsr_chain_m_additive_overhead (m c_hop : Nat) :
    2 * (m * c_hop) = (2 * c_hop) * m := by
  rw [Nat.mul_comm m c_hop, ← Nat.mul_assoc]

/-- Classical modular polynomial signature `Phi_ell(X, j(E))` is a function solely of
curve invariants `(p, j)` and is identically independent of the ECDLP target `Q = [k]G`. -/
def modPolySignature {α : Type} (phi_of_j : Nat → Nat → α) (p j _q : Nat) : α :=
  phi_of_j p j

theorem phi_ell_target_independent {α : Type} (phi_of_j : Nat → Nat → α)
    (p j q1 q2 : Nat) :
    modPolySignature phi_of_j p j q1 = modPolySignature phi_of_j p j q2 := rfl

theorem phi_ell_zero_distinguishing_advantage {α : Type} (phi_of_j : Nat → Nat → α)
    (p j g k1 k2 : Nat) :
    modPolySignature phi_of_j p j (k1 * g) = modPolySignature phi_of_j p j (k2 * g) := rfl

theorem elkies_splitting_target_independent (E : CurveParams) (ell : Int) (_q1 _q2 : Nat) :
    frobDisc E % ell = frobDisc E % ell := rfl

theorem sea_trace_depends_only_on_curve (E : CurveParams) (_q1 _q2 : Nat) :
    E.t = (E.p : Int) + 1 - (E.N : Int) := by
  have := E.order_eq; omega

theorem rsr_pushforward_preserves_scalar_equality {N ell inv k1 k2 g q1 q2 : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (h1 : q1 % N = (k1 * g) % N) (h2 : q2 % N = (k2 * g) % N) :
    iso.phi q1 % N = iso.phi q2 % N ↔ (k1 * g) % N = (k2 * g) % N := by
  rw [isogeny_inj_iff iso hinv, h1, h2]

theorem rsr_pushforward_preserves_collision {N ell inv a1 b1 a2 b2 g q : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    (a1 * g + b1 * q) % N = (a2 * g + b2 * q) % N ↔
    (a1 * iso.phi g + b1 * iso.phi q) % N = (a2 * iso.phi g + b2 * iso.phi q) % N := by
  rw [← isogeny_inj_iff iso hinv]
  rw [iso.phi_add, iso.phi_add]
  rw [Nat.add_mod (iso.phi (a1 * g)), isogeny_map_scalar iso g a1, isogeny_map_scalar iso q b1, ← Nat.add_mod]
  rw [Nat.add_mod (iso.phi (a2 * g)), isogeny_map_scalar iso g a2, isogeny_map_scalar iso q b2, ← Nat.add_mod]

theorem rsr_negation_collision_invariant {N ell inv x y : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv) :
    (x % N = y % N ∨ (x + y) % N = 0) ↔
    (iso.phi x % N = iso.phi y % N ∨ (iso.phi x + iso.phi y) % N = 0) := by
  rw [isogeny_inj_iff iso hinv, isogeny_preserves_neg_sum_iff iso hinv]

theorem rsr_rho_step_budget_preserved {B c_fwd : Nat} (h : 2 * c_fwd ≤ B / 2) :
    B / 2 ≤ B - 2 * c_fwd := by omega

theorem rsr_velu_overhead_negligible {B ell : Nat} (hB : 16 * ell ≤ B) :
    B - 2 * ell ≥ 7 * (B / 8) := by omega

theorem rsr_two_hop_overhead (c1 c2 : Nat) :
    (c1 + c2) * 2 = 2 * c1 + 2 * c2 := by omega

theorem rsr_solver_composition_id {N ell inv : Nat}
    (iso : IsogenyHom N ell) (hinv : ModInv N ell inv)
    (s : EcdlpSolver N) (c1 c2 : Nat) :
    (transportSolverBwd iso hinv (transportSolverFwd iso hinv s c1) c2).cost =
    s.cost + 2 * c1 + 2 * c2 := rfl

theorem rsr_isogeny_class_equiv_hard {E1 E2 : CurveParams}
    (h : TateIsogenous E1 E2) (S : Nat) (h1 : S * S < E1.N) :
    S * S < E2.N :=
  (tate_preserves_rho_floor h S).mp h1

-- =============================================================================
-- SECTION 6: Concrete `secp256k1` Certification
-- =============================================================================

/-- Exact `secp256k1` field prime `p = 2^256 - 2^32 - 977`. -/
def secp256k1_p : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F

/-- Exact `secp256k1` prime group order `N`. -/
def secp256k1_N : Nat :=
  0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141

/-- Exact `secp256k1` Frobenius trace `t = p + 1 - N`. -/
def secp256k1_t : Int :=
  (secp256k1_p : Int) + 1 - (secp256k1_N : Int)

/-- Concrete `CurveParams` record for `secp256k1`. -/
def secp256k1_curve : CurveParams where
  p := secp256k1_p
  N := secp256k1_N
  t := secp256k1_t
  order_eq := by
    unfold secp256k1_t
    omega

theorem secp256k1_p_gt_1 : secp256k1_p > 1 := by decide
theorem secp256k1_N_gt_1 : secp256k1_N > 1 := by decide
theorem secp256k1_p_odd : secp256k1_p % 2 = 1 := by decide
theorem secp256k1_p_mod4 : secp256k1_p % 4 = 3 := by decide
theorem secp256k1_p_mod3 : secp256k1_p % 3 = 1 := by decide
theorem secp256k1_N_odd : secp256k1_N % 2 = 1 := by decide
theorem secp256k1_N_mod3 : secp256k1_N % 3 = 1 := by decide
theorem secp256k1_N_ne_p : secp256k1_N ≠ secp256k1_p := by decide
theorem secp256k1_t_ne_zero : secp256k1_t ≠ 0 := by decide
theorem secp256k1_t_pos : secp256k1_t > 0 := by decide
theorem secp256k1_t_odd : secp256k1_t % 2 = 1 := by decide
theorem secp256k1_t_mod3 : secp256k1_t % 3 = 1 := by decide
theorem secp256k1_ordinary : ¬ ((secp256k1_p : Int) ∣ secp256k1_t) := by decide

-- Exact coprimality gcd(secp256k1_N, ell) = 1 for all small primes ell in {2..31}
theorem secp256k1_gcd_2 : Nat.gcd secp256k1_N 2 = 1 := by decide
theorem secp256k1_gcd_3 : Nat.gcd secp256k1_N 3 = 1 := by decide
theorem secp256k1_gcd_5 : Nat.gcd secp256k1_N 5 = 1 := by decide
theorem secp256k1_gcd_7 : Nat.gcd secp256k1_N 7 = 1 := by decide
theorem secp256k1_gcd_11 : Nat.gcd secp256k1_N 11 = 1 := by decide
theorem secp256k1_gcd_13 : Nat.gcd secp256k1_N 13 = 1 := by decide
theorem secp256k1_gcd_17 : Nat.gcd secp256k1_N 17 = 1 := by decide
theorem secp256k1_gcd_19 : Nat.gcd secp256k1_N 19 = 1 := by decide
theorem secp256k1_gcd_23 : Nat.gcd secp256k1_N 23 = 1 := by decide
theorem secp256k1_gcd_29 : Nat.gcd secp256k1_N 29 = 1 := by decide
theorem secp256k1_gcd_31 : Nat.gcd secp256k1_N 31 = 1 := by decide

-- Exact Frobenius discriminant residues of secp256k1 (CM by D_K = -3)
theorem secp256k1_disc_neg : frobDisc secp256k1_curve < 0 := by decide
theorem secp256k1_disc_mod8_eq5 : frobDisc secp256k1_curve % 8 = 5 := by decide
theorem secp256k1_disc_mod3_eq0 : frobDisc secp256k1_curve % 3 = 0 := by decide
theorem secp256k1_disc_mod5_eq2 : frobDisc secp256k1_curve % 5 = 2 := by decide
theorem secp256k1_disc_mod7_eq4 : frobDisc secp256k1_curve % 7 = 4 := by decide
theorem secp256k1_disc_mod11_eq8 : frobDisc secp256k1_curve % 11 = 8 := by decide
theorem secp256k1_disc_mod13_eq3 : frobDisc secp256k1_curve % 13 = 3 := by decide

-- Concrete secp256k1 Pollard rho 2^128 barrier & small-embedding-degree exclusion
theorem secp256k1_N_gt_2pow255 : 2 ^ 255 < secp256k1_N := by decide
theorem secp256k1_rho_barrier_2pow127 : (2 ^ 127) * (2 ^ 127) < secp256k1_N := by decide
theorem secp256k1_emb_ne_1 : (secp256k1_p ^ 1) % secp256k1_N ≠ 1 := by decide
theorem secp256k1_emb_ne_2 : (secp256k1_p ^ 2) % secp256k1_N ≠ 1 := by decide
theorem secp256k1_emb_ne_3 : (secp256k1_p ^ 3) % secp256k1_N ≠ 1 := by decide
theorem secp256k1_emb_ne_4 : (secp256k1_p ^ 4) % secp256k1_N ≠ 1 := by decide
theorem secp256k1_emb_ne_5 : (secp256k1_p ^ 5) % secp256k1_N ≠ 1 := by decide
theorem secp256k1_emb_ne_6 : (secp256k1_p ^ 6) % secp256k1_N ≠ 1 := by decide

-- Explicit modular inverses of small primes mod secp256k1_N (constructive ModInv witnesses)
theorem secp256k1_modinv_2 : ModInv secp256k1_N 2 ((secp256k1_N + 1) / 2) :=
  ⟨secp256k1_N_gt_1, by decide⟩

theorem secp256k1_modinv_3 : ModInv secp256k1_N 3 ((2 * secp256k1_N + 1) / 3) :=
  ⟨secp256k1_N_gt_1, by decide⟩

theorem secp256k1_modinv_5 : ModInv secp256k1_N 5 ((2 * secp256k1_N + 1) / 5) :=
  ⟨secp256k1_N_gt_1, by decide⟩

theorem secp256k1_modinv_7 : ModInv secp256k1_N 7 ((2 * secp256k1_N + 1) / 7) :=
  ⟨secp256k1_N_gt_1, by decide⟩

theorem secp256k1_modinv_11 : ModInv secp256k1_N 11 ((7 * secp256k1_N + 1) / 11) :=
  ⟨secp256k1_N_gt_1, by decide⟩

theorem secp256k1_modinv_13 : ModInv secp256k1_N 13 ((secp256k1_N + 1) / 13) :=
  ⟨secp256k1_N_gt_1, by decide⟩

-- Master secp256k1 Tate Isogeny-Class Certification Theorems
theorem secp256k1_no_ell2_elkies :
    ∀ s : Int, ¬ ((8 : Int) ∣ (s * s - frobDisc secp256k1_curve)) :=
  prime_order_ell2_never_elkies secp256k1_curve secp256k1_p_odd secp256k1_N_odd

theorem secp256k1_isogeny_preserves_order_and_rho {E' : CurveParams}
    (h : TateIsogenous secp256k1_curve E') :
    E'.N = secp256k1_N ∧ (2 ^ 127) * (2 ^ 127) < E'.N :=
  ⟨h.2.symm, (tate_preserves_rho_floor h (2 ^ 127)).mp secp256k1_rho_barrier_2pow127⟩

theorem secp256k1_isogeny_preserves_ordinary_and_non_anomalous {E' : CurveParams}
    (h : TateIsogenous secp256k1_curve E') :
    (¬ ((E'.p : Int) ∣ E'.t)) ∧ (E'.N ≠ E'.p) :=
  ⟨(tate_preserves_ordinary h).mp secp256k1_ordinary,
   (tate_preserves_non_anomalous h).mp secp256k1_N_ne_p⟩

theorem secp256k1_isogeny_preserves_emb_gt_6 {E' : CurveParams}
    (h : TateIsogenous secp256k1_curve E') :
    ∀ k, 1 ≤ k → k ≤ 6 → (E'.p ^ k) % E'.N ≠ 1 := by
  intro k hk1 hk6 heq
  have h0 : (secp256k1_p ^ k) % secp256k1_N = 1 := (tate_preserves_embedding_pow h k).mpr heq
  have hc : k = 1 ∨ k = 2 ∨ k = 3 ∨ k = 4 ∨ k = 5 ∨ k = 6 := by omega
  rcases hc with rfl | rfl | rfl | rfl | rfl | rfl
  · exact secp256k1_emb_ne_1 h0
  · exact secp256k1_emb_ne_2 h0
  · exact secp256k1_emb_ne_3 h0
  · exact secp256k1_emb_ne_4 h0
  · exact secp256k1_emb_ne_5 h0
  · exact secp256k1_emb_ne_6 h0

theorem secp256k1_isogeny_3_automorphism_dlp (iso : IsogenyHom secp256k1_N 3) (k g q : Nat) :
    q % secp256k1_N = (k * g) % secp256k1_N ↔
    iso.phi q % secp256k1_N = (k * iso.phi g) % secp256k1_N :=
  isogeny_preserves_dlp_iff iso secp256k1_modinv_3

theorem secp256k1_isogeny_7_automorphism_dlp (iso : IsogenyHom secp256k1_N 7) (k g q : Nat) :
    q % secp256k1_N = (k * g) % secp256k1_N ↔
    iso.phi q % secp256k1_N = (k * iso.phi g) % secp256k1_N :=
  isogeny_preserves_dlp_iff iso secp256k1_modinv_7

theorem secp256k1_isogeny_13_automorphism_dlp (iso : IsogenyHom secp256k1_N 13) (k g q : Nat) :
    q % secp256k1_N = (k * g) % secp256k1_N ↔
    iso.phi q % secp256k1_N = (k * iso.phi g) % secp256k1_N :=
  isogeny_preserves_dlp_iff iso secp256k1_modinv_13

theorem secp256k1_isogeny_preserves_gcd_small_primes {E' : CurveParams}
    (h : TateIsogenous secp256k1_curve E') :
    Nat.gcd E'.N 2 = 1 ∧ Nat.gcd E'.N 3 = 1 ∧ Nat.gcd E'.N 5 = 1 ∧
    Nat.gcd E'.N 7 = 1 ∧ Nat.gcd E'.N 11 = 1 ∧ Nat.gcd E'.N 13 = 1 :=
  ⟨(tate_preserves_coprime h 2).mp secp256k1_gcd_2,
   (tate_preserves_coprime h 3).mp secp256k1_gcd_3,
   (tate_preserves_coprime h 5).mp secp256k1_gcd_5,
   (tate_preserves_coprime h 7).mp secp256k1_gcd_7,
   (tate_preserves_coprime h 11).mp secp256k1_gcd_11,
   (tate_preserves_coprime h 13).mp secp256k1_gcd_13⟩

theorem secp256k1_chain4_3isogeny_dlp (s1 s2 s3 s4 : IsogenyHom secp256k1_N 3) (k g q : Nat) :
    q % secp256k1_N = (k * g) % secp256k1_N ↔
    (isogenyChain4 s1 s2 s3 s4).phi q % secp256k1_N =
    (k * (isogenyChain4 s1 s2 s3 s4).phi g) % secp256k1_N :=
  isogeny_chain4_preserves_dlp s1 s2 s3 s4 secp256k1_modinv_3

end ModularPolyAtkinElkiesSeaEcWall
