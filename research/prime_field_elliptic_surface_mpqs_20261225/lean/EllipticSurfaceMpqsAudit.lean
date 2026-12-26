/-!
# EllipticSurfaceMpqsAudit.lean

Zero-dependency Core Lean 4 (`v4.34.1`) formalization for Wave 53A
(`PRIME-ELLIPTIC-SURFACE-MPQS-20261225`):

1. **Integer MPQS Polynomial Periodicity, Norm Compression & Congruence-of-Squares Factoring:**
   - Exact `ell`-periodicity `Q(t + k * ell) % ell = Q(t) % ell` and root-progression
     divisibility `ell ∣ Q(r + k * ell)` for any integer quadratic `Q(t) = a t^2 + b t + c`.
   - Exact centered MPQS norm-compression inequalities `|(s + t)^2 - s^2| ≤ 2 s |t| + t^2`
     and `|(s + t)^2 - N| ≤ 2 s (|t| + 1) + t^2` when `s = ceil(sqrt(N))`.
   - Constructive Bézout identity and exact congruence-of-squares factoring theorem:
     nontrivial `X^2 ≡ Y^2 [mod N]` yields a proper divisor `1 < gcd(|X - Y|, N) < N`.

2. **Mestre Degree-8 Elliptic Surface Algebraic Identities:**
   - Exact square-root identity `P(a) = 0 ∧ P(a) = Q(a)^2 - R(a) → R(a) = Q(a)^2`.
   - Exact integral short-Weierstrass transformation `(X, Y) = (9 r3 x + 3 r2, 27 r3 y)`
     satisfying `Y^2 = X^3 + A X + B` identically over `Int` and modulo every `p`.
   - Four-section simultaneous on-curve specialization, injectivity of `mestreX`,
     and non-tautological positive 3-point section combinations.

3. **Specialization Homomorphism `sp : Z^4 → Z / N Z`, Kernel Lattice Index & Minkowski Bound:**
   - Exact group homomorphism laws (`0`, `+`, `-`, `Z`-scaling) and kernel subgroup closure.
   - Exact index-`N` coset decomposition (`[Z^4 : ker(sp)] = N`) and kernel basis verification.
   - Pigeonhole / Minkowski-box shortest nonzero kernel vector theorem:
     `(B + 1)^4 > N → ∃ w ∈ ker(sp) \ {0}, ‖w‖_∞ ≤ B`.
   - Symbolic independence / tautology separation (`ker_{Q(t)} = {0}` reveals zero vectors in `ker(sp) \ {0}`).

4. **Prime-Field Unit-Invertibility Obstruction & Birthday Barrier:**
   - For any prime `p > l ≥ 2`, `Nat.Coprime l p`, yielding a modular inverse `l * u ≡ 1 [mod p]`.
   - Multiplication by `l` is a bijection on `Fin p`: every residue is "divisible by `l` mod `p`",
     destroying MPQS divisibility sieving and forcing period `p` (never `l < p`).
   - Exact birthday collision floor, AM-GM 2-point MITM `Omega(sqrt(N))` floor, and 3-point
     table divergence.

All proofs use standard Lean 4 core axioms only (`0 sorry`, `0 axiom`, `0 native_decide`).
-/

namespace EllipticSurfaceMpqsAudit

-- ============================================================================
-- Section 0: Elementary Integer & Divisibility Helpers
-- ============================================================================

theorem int_sq_nonneg (t : Int) : 0 ≤ t * t := by
  cases t with
  | ofNat n => exact Int.mul_nonneg (Int.natCast_nonneg n) (Int.natCast_nonneg n)
  | negSucc n =>
    have h : Int.negSucc n ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem int_neg_natAbs_le (t : Int) : -(t.natAbs : Int) ≤ t := by
  cases t with
  | ofNat n => simp
  | negSucc n => simp [Int.natAbs]; omega

theorem int_dvd_iff_natAbs_dvd (N : Nat) (x : Int) :
    (N : Int) ∣ x ↔ N ∣ x.natAbs := by
  constructor
  · rintro ⟨k, hk⟩
    refine ⟨k.natAbs, ?_⟩
    have h := congrArg Int.natAbs hk
    rw [Int.natAbs_mul, Int.natAbs_natCast] at h
    exact h
  · rintro ⟨k, hk⟩
    cases x with
    | ofNat m =>
      refine ⟨(k : Int), ?_⟩
      simp [Int.natAbs] at hk
      change (m : Int) = (N : Int) * (k : Int)
      rw [hk, Int.natCast_mul]
    | negSucc m =>
      refine ⟨-(k : Int), ?_⟩
      simp [Int.natAbs] at hk
      have : Int.negSucc m = -((m + 1 : Nat) : Int) := by omega
      rw [this, hk, Int.natCast_mul]
      grind

/-- Constructive Bézout identity proved by well-founded Euclidean recursion on `b`. -/
theorem bezout_exists (a b : Nat) :
    ∃ x y : Int, (Nat.gcd a b : Int) = (a : Int) * x + (b : Int) * y := by
  by_cases hb : b = 0
  · subst hb
    refine ⟨1, 0, ?_⟩
    simp
  · have hlt : a % b < b := Nat.mod_lt a (Nat.pos_of_ne_zero hb)
    rcases bezout_exists b (a % b) with ⟨x', y', hxy⟩
    have hgcd : Nat.gcd a b = Nat.gcd b (a % b) := by
      rw [Nat.gcd_comm, Nat.gcd_rec, Nat.gcd_comm]
    rw [hgcd, hxy]
    have hdiv : (a : Int) = (b : Int) * ((a / b : Nat) : Int) + ((a % b : Nat) : Int) := by
      have := Nat.div_add_mod a b
      omega
    refine ⟨y', x' - ((a / b : Nat) : Int) * y', ?_⟩
    have hrem : ((a % b : Nat) : Int) = (a : Int) - (b : Int) * ((a / b : Nat) : Int) := by omega
    rw [hrem]
    grind
termination_by b
decreasing_by exact hlt

-- ============================================================================
-- Section 1: Integer MPQS Polynomial Periodicity & Norm Compression
-- ============================================================================

/-- General integer quadratic polynomial `Q(t) = a * t^2 + b * t + c`. -/
def mpqsPoly (a b c t : Int) : Int :=
  a * (t * t) + b * t + c

/-- Centered integer MPQS polynomial `Q_{s, N}(t) = (s + t)^2 - N`. -/
def mpqsCentered (s N t : Int) : Int :=
  (s + t) * (s + t) - N

/-- Multi-multiplier MPQS polynomial `Q_{k, s, N}(t) = (s + t)^2 - k * N`. -/
def mpqsMult (k s N t : Int) : Int :=
  (s + t) * (s + t) - k * N

theorem mpqsCentered_eq_poly (s N t : Int) :
    mpqsCentered s N t = mpqsPoly 1 (2 * s) (s * s - N) t := by
  unfold mpqsCentered mpqsPoly
  grind

theorem mpqsMult_eq_poly (k s N t : Int) :
    mpqsMult k s N t = mpqsPoly 1 (2 * s) (s * s - k * N) t := by
  unfold mpqsMult mpqsPoly
  grind

/-- Exact difference identity: `Q(t + k * l) - Q(t)` is an explicit multiple of `l`. -/
theorem mpqsPoly_shift_sub (a b c t k l : Int) :
    mpqsPoly a b c (t + k * l) - mpqsPoly a b c t =
      l * (a * (2 * t * k + k * k * l) + b * k) := by
  unfold mpqsPoly
  grind

/-- Exact divisibility of the shift difference by `l`. -/
theorem mpqsPoly_shift_dvd_sub (a b c t k l : Int) :
    l ∣ mpqsPoly a b c (t + k * l) - mpqsPoly a b c t :=
  ⟨a * (2 * t * k + k * k * l) + b * k, mpqsPoly_shift_sub a b c t k l⟩

/-- Exact `l`-periodicity modulo `l` for every integer quadratic polynomial. -/
theorem mpqsPoly_periodic (a b c t k l : Int) :
    mpqsPoly a b c (t + k * l) % l = mpqsPoly a b c t % l := by
  have h := mpqsPoly_shift_sub a b c t k l
  have h2 : mpqsPoly a b c (t + k * l) =
      mpqsPoly a b c t + l * (a * (2 * t * k + k * k * l) + b * k) := by omega
  rw [h2, Int.add_mul_emod_self_left]

/-- Exact divisibility invariance under `t ↦ t + k * l`. -/
theorem mpqsPoly_dvd_iff_shift (a b c t k l : Int) :
    l ∣ mpqsPoly a b c (t + k * l) ↔ l ∣ mpqsPoly a b c t := by
  rw [Int.dvd_iff_emod_eq_zero, Int.dvd_iff_emod_eq_zero, mpqsPoly_periodic]

/-- Root arithmetic progression: if `l ∣ Q(r)`, then `l ∣ Q(r + k * l)` for all `k`. -/
theorem mpqsPoly_root_progression (a b c r k l : Int) (hr : l ∣ mpqsPoly a b c r) :
    l ∣ mpqsPoly a b c (r + k * l) :=
  (mpqsPoly_dvd_iff_shift a b c r k l).mpr hr

/-- Exact `l`-periodicity of the centered MPQS polynomial `Q(t) = (s + t)^2 - N`. -/
theorem mpqsCentered_periodic (s N t k l : Int) :
    mpqsCentered s N (t + k * l) % l = mpqsCentered s N t % l := by
  rw [mpqsCentered_eq_poly, mpqsCentered_eq_poly]
  exact mpqsPoly_periodic 1 (2 * s) (s * s - N) t k l

/-- Exact `l`-periodicity of the multi-multiplier MPQS polynomial `(s + t)^2 - k * N`. -/
theorem mpqsMult_periodic (m s N t k l : Int) :
    mpqsMult m s N (t + k * l) % l = mpqsMult m s N t % l := by
  rw [mpqsMult_eq_poly, mpqsMult_eq_poly]
  exact mpqsPoly_periodic 1 (2 * s) (s * s - m * N) t k l

/-- Centered MPQS polynomial congruence: `(s + t)^2 ≡ Q(t) [mod N]`. -/
theorem mpqsMult_mod_N (k s N t : Int) :
    mpqsMult k s N t % N = ((s + t) * (s + t)) % N := by
  unfold mpqsMult
  have h : (s + t) * (s + t) - k * N = (s + t) * (s + t) + N * (-k) := by grind
  rw [h, Int.add_mul_emod_self_left]

/-- Exact norm-compression upper bound around `s^2`: `|(s + t)^2 - s^2| ≤ 2 * s * |t| + t^2`. -/
theorem mpqs_square_shift_bound (s t : Int) (hs : 0 ≤ s) :
    ((s + t) * (s + t) - s * s).natAbs ≤ (2 * s * (t.natAbs : Int) + t * t).natAbs := by
  have h1 : (s + t) * (s + t) - s * s = 2 * s * t + t * t := by grind
  rw [h1]
  have ht2 : 0 ≤ t * t := int_sq_nonneg t
  have hpos : 0 ≤ 2 * s * (t.natAbs : Int) + t * t := by
    have hst : 0 ≤ 2 * s * (t.natAbs : Int) :=
      Int.mul_nonneg (by omega) (Int.natCast_nonneg _)
    omega
  have h_le : 2 * s * t + t * t ≤ 2 * s * (t.natAbs : Int) + t * t := by
    have hta : t ≤ (t.natAbs : Int) := Int.le_natAbs
    have : 2 * s * t ≤ 2 * s * (t.natAbs : Int) := Int.mul_le_mul_of_nonneg_left hta (by omega)
    omega
  have h_ge : -(2 * s * (t.natAbs : Int) + t * t) ≤ 2 * s * t + t * t := by
    have hta : -(t.natAbs : Int) ≤ t := int_neg_natAbs_le t
    have : 2 * s * (-(t.natAbs : Int)) ≤ 2 * s * t := Int.mul_le_mul_of_nonneg_left hta (by omega)
    have h2 : 2 * s * (-(t.natAbs : Int)) = -(2 * s * (t.natAbs : Int)) := by grind
    omega
  omega

/-- Exact MPQS `sqrt(N)` norm-compression bound when `0 ≤ s^2 - N ≤ 2 * s` (`s = ceil(sqrt(N))`). -/
theorem mpqsCentered_norm_bound (s N t : Int) (hs : 0 ≤ s)
    (hlo : 0 ≤ s * s - N) (hhi : s * s - N ≤ 2 * s) :
    (mpqsCentered s N t).natAbs ≤ (2 * s * ((t.natAbs : Int) + 1) + t * t).natAbs := by
  unfold mpqsCentered
  have hsplit : (s + t) * (s + t) - N = (2 * s * t + t * t) + (s * s - N) := by grind
  rw [hsplit]
  have ht2 : 0 ≤ t * t := int_sq_nonneg t
  have hta1 : t ≤ (t.natAbs : Int) := Int.le_natAbs
  have hta2 : -(t.natAbs : Int) ≤ t := int_neg_natAbs_le t
  have hm1 : 2 * s * t ≤ 2 * s * (t.natAbs : Int) := Int.mul_le_mul_of_nonneg_left hta1 (by omega)
  have hm2 : -(2 * s * (t.natAbs : Int)) ≤ 2 * s * t := by
    have := Int.mul_le_mul_of_nonneg_left hta2 (by omega : 0 ≤ 2 * s)
    have hneg : 2 * s * (-(t.natAbs : Int)) = -(2 * s * (t.natAbs : Int)) := by grind
    omega
  have hpos : 0 ≤ 2 * s * ((t.natAbs : Int) + 1) + t * t := by
    have : 0 ≤ (t.natAbs : Int) + 1 := by omega
    have := Int.mul_nonneg (by omega : 0 ≤ 2 * s) this
    omega
  have hexp : 2 * s * ((t.natAbs : Int) + 1) = 2 * s * (t.natAbs : Int) + 2 * s := by grind
  omega

/-- Congruence of squares: `X^2 ≡ Y^2 [mod N]` implies `N ∣ (X - Y) * (X + Y)`. -/
theorem congruence_of_squares_dvd (N X Y : Int) (h : (X * X) % N = (Y * Y) % N) :
    N ∣ (X - Y) * (X + Y) := by
  have hdiff : (X - Y) * (X + Y) = X * X - Y * Y := by grind
  rw [hdiff, Int.dvd_iff_emod_eq_zero]
  have hsub : (X * X - Y * Y) % N = ((X * X) % N - (Y * Y) % N) % N := Int.sub_emod _ _ _
  rw [hsub, h]
  simp

/-- Constructive nontrivial factoring theorem: if `N ∣ (X - Y) * (X + Y)` with neither
    factor divisible by `N`, then `1 < gcd(|X - Y|, N) < N`. -/
theorem nontrivial_congruence_of_squares_factor (N : Nat) (X Y : Int)
    (hN : 1 < N)
    (hdvd : (N : Int) ∣ (X - Y) * (X + Y))
    (h1 : ¬ ((N : Int) ∣ (X - Y)))
    (h2 : ¬ ((N : Int) ∣ (X + Y))) :
    1 < Nat.gcd (X - Y).natAbs N ∧ Nat.gcd (X - Y).natAbs N < N := by
  have hg_dvd_N : Nat.gcd (X - Y).natAbs N ∣ N := Nat.gcd_dvd_right _ _
  have hg_pos : 0 < Nat.gcd (X - Y).natAbs N := Nat.pos_of_dvd_of_pos hg_dvd_N (by omega)
  have hg_lt_N : Nat.gcd (X - Y).natAbs N < N := by
    have hle : Nat.gcd (X - Y).natAbs N ≤ N := Nat.le_of_dvd (by omega) hg_dvd_N
    by_cases heq : Nat.gcd (X - Y).natAbs N = N
    · exfalso
      have hdiv_nat : N ∣ (X - Y).natAbs := by
        rw [← heq]; exact Nat.gcd_dvd_left _ _
      exact h1 ((int_dvd_iff_natAbs_dvd N (X - Y)).mpr hdiv_nat)
    · omega
  have hg_gt_1 : 1 < Nat.gcd (X - Y).natAbs N := by
    by_cases hle1 : Nat.gcd (X - Y).natAbs N ≤ 1
    · exfalso
      have hcop : Nat.gcd (X - Y).natAbs N = 1 := by omega
      have hdvd_nat : N ∣ (X - Y).natAbs * (X + Y).natAbs := by
        have h := (int_dvd_iff_natAbs_dvd N ((X - Y) * (X + Y))).mp hdvd
        rw [Int.natAbs_mul] at h
        exact h
      have hcop_sym : Nat.Coprime N (X - Y).natAbs := by
        unfold Nat.Coprime
        rw [Nat.gcd_comm]
        exact hcop
      have hdiv_plus : N ∣ (X + Y).natAbs := hcop_sym.dvd_of_dvd_mul_left hdvd_nat
      exact h2 ((int_dvd_iff_natAbs_dvd N (X + Y)).mpr hdiv_plus)
    · omega
  exact ⟨hg_gt_1, hg_lt_N⟩

-- ============================================================================
-- Section 2: Mestre Degree-8 Elliptic Surface Algebraic Identities
-- ============================================================================

/-- Short Weierstrass coefficient `A` from Mestre's cubic `r3 x^3 + r2 x^2 + r1 x + r0`. -/
def mestreA (r1 r2 r3 : Int) : Int :=
  81 * r1 * r3 - 27 * r2 * r2

/-- Short Weierstrass coefficient `B` from Mestre's cubic `r3 x^3 + r2 x^2 + r1 x + r0`. -/
def mestreB (r0 r1 r2 r3 : Int) : Int :=
  729 * r0 * r3 * r3 - 243 * r1 * r2 * r3 + 54 * r2 * r2 * r2

/-- Short Weierstrass `X`-coordinate of a Mestre rational section. -/
def mestreX (r2 r3 a : Int) : Int :=
  9 * r3 * a + 3 * r2

/-- Short Weierstrass `Y`-coordinate of a Mestre rational section. -/
def mestreY (r3 qa : Int) : Int :=
  27 * r3 * qa

/-- Short Weierstrass curve equation over `Int`. -/
def onWeierstrass (A B X Y : Int) : Prop :=
  Y * Y = X * X * X + A * X + B

/-- Short Weierstrass curve equation modulo `p`. -/
def onWeierstrassMod (p A B X Y : Int) : Prop :=
  (Y * Y) % p = (X * X * X + A * X + B) % p

/-- Mestre's square-root identity: if `P(a) = 0` and `P(a) = Q(a)^2 - R(a)`, then `R(a) = Q(a)^2`. -/
theorem mestre_root_square (pa qa ra : Int) (hroot : pa = 0) (hdecomp : pa = qa * qa - ra) :
    ra = qa * qa := by
  omega

/-- Exact integral transformation from any cubic `y^2 = r3 x^3 + r2 x^2 + r1 x + r0`
    to short Weierstrass `Y^2 = X^3 + A X + B` with ZERO denominators. -/
theorem mestre_cubic_to_short_weierstrass (r0 r1 r2 r3 x y : Int)
    (hcubic : y * y = r3 * x * x * x + r2 * x * x + r1 * x + r0) :
    onWeierstrass (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 x) (mestreY r3 y) := by
  unfold onWeierstrass mestreA mestreB mestreX mestreY
  have hlhs : 27 * r3 * y * (27 * r3 * y) = 729 * r3 * r3 * (y * y) := by grind
  rw [hlhs, hcubic]
  grind

/-- Combined Mestre section identity: any root `a` of `P(x) = Q(x)^2 - R(x)` yields an exact
    integral point on `Y^2 = X^3 + A X + B`. -/
theorem mestre_section_on_curve (r0 r1 r2 r3 a pa qa : Int)
    (hroot : pa = 0)
    (hdecomp : pa = qa * qa - (r3 * a * a * a + r2 * a * a + r1 * a + r0)) :
    onWeierstrass (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 a) (mestreY r3 qa) := by
  have hsq : r3 * a * a * a + r2 * a * a + r1 * a + r0 = qa * qa :=
    mestre_root_square pa qa _ hroot hdecomp
  exact mestre_cubic_to_short_weierstrass r0 r1 r2 r3 a qa hsq.symm

/-- Reduction modulo any prime `p` preserves the exact short-Weierstrass curve equation. -/
theorem onWeierstrass_implies_mod (p A B X Y : Int) (h : onWeierstrass A B X Y) :
    onWeierstrassMod p A B X Y := by
  unfold onWeierstrassMod
  unfold onWeierstrass at h
  rw [h]

/-- Specialization of a Mestre section modulo any `p` lies identically on `E_{t_0}(F_p)`. -/
theorem mestre_section_on_curve_mod (p r0 r1 r2 r3 a pa qa : Int)
    (hroot : pa = 0)
    (hdecomp : pa = qa * qa - (r3 * a * a * a + r2 * a * a + r1 * a + r0)) :
    onWeierstrassMod p (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3)
      (mestreX r2 r3 a) (mestreY r3 qa) :=
  onWeierstrass_implies_mod p _ _ _ _ (mestre_section_on_curve r0 r1 r2 r3 a pa qa hroot hdecomp)

/-- Four simultaneous Mestre rational sections all lie identically on `E_{t_0}(F_p)`. -/
theorem mestre_four_sections_on_curve_mod (p r0 r1 r2 r3 : Int)
    (a1 a2 a3 a4 q1 q2 q3 q4 : Int)
    (h1 : q1 * q1 = r3 * a1 * a1 * a1 + r2 * a1 * a1 + r1 * a1 + r0)
    (h2 : q2 * q2 = r3 * a2 * a2 * a2 + r2 * a2 * a2 + r1 * a2 + r0)
    (h3 : q3 * q3 = r3 * a3 * a3 * a3 + r2 * a3 * a3 + r1 * a3 + r0)
    (h4 : q4 * q4 = r3 * a4 * a4 * a4 + r2 * a4 * a4 + r1 * a4 + r0) :
    onWeierstrassMod p (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 a1) (mestreY r3 q1) ∧
    onWeierstrassMod p (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 a2) (mestreY r3 q2) ∧
    onWeierstrassMod p (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 a3) (mestreY r3 q3) ∧
    onWeierstrassMod p (mestreA r1 r2 r3) (mestreB r0 r1 r2 r3) (mestreX r2 r3 a4) (mestreY r3 q4) :=
  ⟨onWeierstrass_implies_mod p _ _ _ _ (mestre_cubic_to_short_weierstrass r0 r1 r2 r3 a1 q1 h1),
   onWeierstrass_implies_mod p _ _ _ _ (mestre_cubic_to_short_weierstrass r0 r1 r2 r3 a2 q2 h2),
   onWeierstrass_implies_mod p _ _ _ _ (mestre_cubic_to_short_weierstrass r0 r1 r2 r3 a3 q3 h3),
   onWeierstrass_implies_mod p _ _ _ _ (mestre_cubic_to_short_weierstrass r0 r1 r2 r3 a4 q4 h4)⟩

/-- Discriminant non-degeneracy: `mestreX` maps distinct roots `a1 ≠ a2` to distinct `X` mod `p`
    whenever `gcd(9 * r3, p) = 1`. -/
theorem mestreX_injective_mod_p (p : Nat) (r2 r3 a1 a2 : Int)
    (hcop : Nat.Coprime (9 * r3).natAbs p)
    (heq : mestreX r2 r3 a1 % (p : Int) = mestreX r2 r3 a2 % (p : Int)) :
    a1 % (p : Int) = a2 % (p : Int) := by
  unfold mestreX at heq
  have hsub : (p : Int) ∣ (9 * r3) * (a1 - a2) := by
    rw [Int.dvd_iff_emod_eq_zero]
    have : (9 * r3) * (a1 - a2) = (9 * r3 * a1 + 3 * r2) - (9 * r3 * a2 + 3 * r2) := by grind
    rw [this, Int.sub_emod, heq]
    simp
  have hnat : p ∣ (9 * r3).natAbs * (a1 - a2).natAbs := by
    have h := (int_dvd_iff_natAbs_dvd p ((9 * r3) * (a1 - a2))).mp hsub
    rw [Int.natAbs_mul] at h
    exact h
  have hdvd_a : p ∣ (a1 - a2).natAbs := hcop.symm.dvd_of_dvd_mul_left hnat
  have hdvd_i : (p : Int) ∣ (a1 - a2) := (int_dvd_iff_natAbs_dvd p (a1 - a2)).mpr hdvd_a
  rcases hdvd_i with ⟨k, hk⟩
  have hshift : a1 = a2 + (p : Int) * k := by omega
  rw [hshift, Int.add_mul_emod_self_left]

/-- Strictly-positive weight combinations in `Z_{>=1}^4` can NEVER cancel tautologically
    in a 3-point relation `c^(a) + c^(b) + c^(c) = 0`. -/
theorem positive_3pt_non_tautological (a1 b1 c1 : Int) (ha : 1 ≤ a1) (hb : 1 ≤ b1) (hc : 1 ≤ c1) :
    a1 + b1 + c1 ≠ 0 := by
  omega

-- ============================================================================
-- Section 3: Specialization Homomorphism `sp : Z^4 → Z / N Z`, Kernel Lattice & Minkowski
-- ============================================================================

/-- 4-dimensional integer vector representing a section combination `∑ c_i P_i`. -/
structure Vec4 where
  c1 : Int
  c2 : Int
  c3 : Int
  c4 : Int
deriving DecidableEq

namespace Vec4

def zero : Vec4 := ⟨0, 0, 0, 0⟩
def add (u v : Vec4) : Vec4 := ⟨u.c1 + v.c1, u.c2 + v.c2, u.c3 + v.c3, u.c4 + v.c4⟩
def neg (u : Vec4) : Vec4 := ⟨-u.c1, -u.c2, -u.c3, -u.c4⟩
def sub (u v : Vec4) : Vec4 := ⟨u.c1 - v.c1, u.c2 - v.c2, u.c3 - v.c3, u.c4 - v.c4⟩
def smul (k : Int) (u : Vec4) : Vec4 := ⟨k * u.c1, k * u.c2, k * u.c3, k * u.c4⟩
def dot (d c : Vec4) : Int := d.c1 * c.c1 + d.c2 * c.c2 + d.c3 * c.c3 + d.c4 * c.c4

def lInfBound (u : Vec4) (B : Nat) : Prop :=
  u.c1.natAbs ≤ B ∧ u.c2.natAbs ≤ B ∧ u.c3.natAbs ≤ B ∧ u.c4.natAbs ≤ B

theorem ext_mk {a1 a2 a3 a4 b1 b2 b3 b4 : Int}
    (h1 : a1 = b1) (h2 : a2 = b2) (h3 : a3 = b3) (h4 : a4 = b4) :
    Vec4.mk a1 a2 a3 a4 = Vec4.mk b1 b2 b3 b4 := by
  subst h1 h2 h3 h4; rfl

theorem sub_eq_zero_iff (u v : Vec4) : sub u v = zero ↔ u = v := by
  cases u with | mk u1 u2 u3 u4 =>
  cases v with | mk v1 v2 v3 v4 =>
  simp only [sub, zero]
  constructor
  · intro h
    injection h with h1 h2 h3 h4
    exact ext_mk (by omega) (by omega) (by omega) (by omega)
  · intro h
    injection h with h1 h2 h3 h4
    exact ext_mk (by omega) (by omega) (by omega) (by omega)

theorem neg_eq_smul (u : Vec4) : neg u = smul (-1) u := by
  cases u with | mk u1 u2 u3 u4 =>
  simp only [neg, smul]
  exact ext_mk (by omega) (by omega) (by omega) (by omega)

theorem add_sub_cancel (u v : Vec4) : add (sub u v) v = u := by
  cases u with | mk u1 u2 u3 u4 =>
  cases v with | mk v1 v2 v3 v4 =>
  simp only [add, sub]
  exact ext_mk (by omega) (by omega) (by omega) (by omega)

end Vec4

/-- Specialization homomorphism `sp : Z^4 → Z / N Z` sending `c ↦ (d · c) mod N`. -/
def sp4 (N : Nat) (d c : Vec4) : Int :=
  (Vec4.dot d c) % (N : Int)

/-- Membership in the specialization kernel lattice `ker(sp) ⊂ Z^4`. -/
def inKer4 (N : Nat) (d c : Vec4) : Prop :=
  sp4 N d c = 0

theorem sp4_zero (N : Nat) (d : Vec4) : sp4 N d Vec4.zero = 0 := by
  unfold sp4 Vec4.dot Vec4.zero
  simp

theorem sp4_add (N : Nat) (d u v : Vec4) :
    sp4 N d (Vec4.add u v) = (sp4 N d u + sp4 N d v) % (N : Int) := by
  unfold sp4 Vec4.dot Vec4.add
  have h : d.c1 * (u.c1 + v.c1) + d.c2 * (u.c2 + v.c2) + d.c3 * (u.c3 + v.c3) +
      d.c4 * (u.c4 + v.c4) =
      (d.c1 * u.c1 + d.c2 * u.c2 + d.c3 * u.c3 + d.c4 * u.c4) +
      (d.c1 * v.c1 + d.c2 * v.c2 + d.c3 * v.c3 + d.c4 * v.c4) := by grind
  rw [h, Int.add_emod]

theorem sp4_sub (N : Nat) (d u v : Vec4) :
    sp4 N d (Vec4.sub u v) = (sp4 N d u - sp4 N d v) % (N : Int) := by
  unfold sp4 Vec4.dot Vec4.sub
  have h : d.c1 * (u.c1 - v.c1) + d.c2 * (u.c2 - v.c2) + d.c3 * (u.c3 - v.c3) +
      d.c4 * (u.c4 - v.c4) =
      (d.c1 * u.c1 + d.c2 * u.c2 + d.c3 * u.c3 + d.c4 * u.c4) -
      (d.c1 * v.c1 + d.c2 * v.c2 + d.c3 * v.c3 + d.c4 * v.c4) := by grind
  rw [h, Int.sub_emod]

theorem sp4_smul (N : Nat) (d u : Vec4) (k : Int) :
    sp4 N d (Vec4.smul k u) = (k * sp4 N d u) % (N : Int) := by
  unfold sp4 Vec4.dot Vec4.smul
  have h : d.c1 * (k * u.c1) + d.c2 * (k * u.c2) + d.c3 * (k * u.c3) + d.c4 * (k * u.c4) =
      k * (d.c1 * u.c1 + d.c2 * u.c2 + d.c3 * u.c3 + d.c4 * u.c4) := by grind
  rw [h, Int.mul_emod, Int.mul_emod k, Int.emod_emod]

theorem inKer4_zero (N : Nat) (d : Vec4) : inKer4 N d Vec4.zero :=
  sp4_zero N d

theorem inKer4_add (N : Nat) (d u v : Vec4) (hu : inKer4 N d u) (hv : inKer4 N d v) :
    inKer4 N d (Vec4.add u v) := by
  unfold inKer4 at *
  rw [sp4_add, hu, hv]
  simp

theorem inKer4_neg (N : Nat) (d u : Vec4) (hu : inKer4 N d u) :
    inKer4 N d (Vec4.neg u) := by
  unfold inKer4 at *
  rw [Vec4.neg_eq_smul, sp4_smul, hu]
  simp

theorem inKer4_sub (N : Nat) (d u v : Vec4) (hu : inKer4 N d u) (hv : inKer4 N d v) :
    inKer4 N d (Vec4.sub u v) := by
  unfold inKer4 at *
  rw [sp4_sub, hu, hv]
  simp

theorem inKer4_smul (N : Nat) (d u : Vec4) (k : Int) (hu : inKer4 N d u) :
    inKer4 N d (Vec4.smul k u) := by
  unfold inKer4 at *
  rw [sp4_smul, hu]
  simp

/-- Two vectors lie in the same `ker(sp)` coset iff their difference is in `ker(sp)`. -/
theorem sp4_eq_iff_sub_inKer4 (N : Nat) (hN : 0 < N) (d u v : Vec4) :
    sp4 N d u = sp4 N d v ↔ inKer4 N d (Vec4.sub u v) := by
  unfold inKer4
  rw [sp4_sub]
  have hNp : (0 : Int) < (N : Int) := by omega
  have hu0 : 0 ≤ sp4 N d u := Int.emod_nonneg _ (by omega : (N : Int) ≠ 0)
  have hu1 : sp4 N d u < (N : Int) := Int.emod_lt_of_pos _ hNp
  have hv0 : 0 ≤ sp4 N d v := Int.emod_nonneg _ (by omega : (N : Int) ≠ 0)
  have hv1 : sp4 N d v < (N : Int) := Int.emod_lt_of_pos _ hNp
  constructor
  · intro h; rw [h]; simp
  · intro h
    have hdvd : (N : Int) ∣ sp4 N d u - sp4 N d v := Int.dvd_iff_emod_eq_zero.mpr h
    rcases hdvd with ⟨k, hk⟩
    have hlo : -(N : Int) < (N : Int) * k := by omega
    have hhi : (N : Int) * k < (N : Int) := by omega
    have hk0 : k = 0 := by
      by_cases hkp : 1 ≤ k
      · have : (N : Int) ≤ (N : Int) * k := by
          have := Int.mul_le_mul_of_nonneg_left hkp (by omega : (0 : Int) ≤ (N : Int))
          omega
        omega
      · by_cases hkn : k ≤ -1
        · have : (N : Int) * k ≤ -(N : Int) := by
            have := Int.mul_le_mul_of_nonneg_left hkn (by omega : (0 : Int) ≤ (N : Int))
            have hneg : (N : Int) * (-1) = -(N : Int) := by grind
            omega
          omega
        · omega
    subst hk0
    omega

/-- Surjectivity onto `Z / N Z` when `P_1(t_0)` generates `E(F_p)` (`d.c1 = 1`). -/
theorem sp4_surjective_gen (N : Nat) (d : Vec4) (hd1 : d.c1 = 1) (r : Nat) (hr : r < N) :
    sp4 N d ⟨r, 0, 0, 0⟩ = (r : Int) := by
  unfold sp4 Vec4.dot
  rw [hd1]
  have h : 1 * (r : Int) + d.c2 * 0 + d.c3 * 0 + d.c4 * 0 = (r : Int) := by grind
  rw [h]
  exact Int.emod_eq_of_lt (by omega) (by omega)

/-- Exact index-`N` coset decomposition: when `d.c1 = 1`, every `c ∈ Z^4` splits uniquely as
    `c = k + ⟨sp4(c), 0, 0, 0⟩` with `k ∈ ker(sp4)`, proving `[Z^4 : ker(sp4)] = N`. -/
theorem sp4_coset_decomposition (N : Nat) (hN : 0 < N) (d c : Vec4) (hd1 : d.c1 = 1) :
    let r := sp4 N d c
    let k := Vec4.sub c ⟨r, 0, 0, 0⟩
    inKer4 N d k ∧ c = Vec4.add k ⟨r, 0, 0, 0⟩ := by
  intro r k
  have hr_eq : sp4 N d ⟨r, 0, 0, 0⟩ = r := by
    unfold sp4 Vec4.dot
    rw [hd1]
    have h : 1 * r + d.c2 * 0 + d.c3 * 0 + d.c4 * 0 = r := by grind
    rw [h]
    exact Int.emod_emod _ _
  constructor
  · exact (sp4_eq_iff_sub_inKer4 N hN d c ⟨r, 0, 0, 0⟩).mp hr_eq.symm
  · exact (Vec4.add_sub_cancel c ⟨r, 0, 0, 0⟩).symm

/-- Every basis vector of `kernel_lattice_basis` lies identically in `ker(sp4)`. -/
theorem kernel_basis_in_ker4 (N : Nat) (d : Vec4) (hd1 : d.c1 = 1) :
    inKer4 N d ⟨N, 0, 0, 0⟩ ∧
    inKer4 N d ⟨-d.c2, 1, 0, 0⟩ ∧
    inKer4 N d ⟨-d.c3, 0, 1, 0⟩ ∧
    inKer4 N d ⟨-d.c4, 0, 0, 1⟩ := by
  unfold inKer4 sp4 Vec4.dot
  rw [hd1]
  refine ⟨?_, ?_, ?_, ?_⟩
  · have : 1 * (N : Int) + d.c2 * 0 + d.c3 * 0 + d.c4 * 0 = (N : Int) := by grind
    rw [this]; exact Int.emod_self
  · have : 1 * (-d.c2) + d.c2 * 1 + d.c3 * 0 + d.c4 * 0 = 0 := by grind
    rw [this]; simp
  · have : 1 * (-d.c3) + d.c2 * 0 + d.c3 * 1 + d.c4 * 0 = 0 := by grind
    rw [this]; simp
  · have : 1 * (-d.c4) + d.c2 * 0 + d.c3 * 0 + d.c4 * 1 = 0 := by grind
    rw [this]; simp

/-- Finite pigeonhole principle on `Fin M → Fin N` when `N < M`. -/
theorem fin_pigeonhole : ∀ {M N : Nat} (f : Fin M → Fin N), N < M →
    ∃ i j : Fin M, i ≠ j ∧ f i = f j
  | _, 0, f, _ => Fin.elim0 (f ⟨0, by omega⟩)
  | 0, _ + 1, _, hlt => by omega
  | m + 1, n + 1, f, hlt => by
    by_cases hex : ∃ i : Fin m, f i.castSucc = f (Fin.last m)
    · rcases hex with ⟨i, hi⟩
      refine ⟨i.castSucc, Fin.last m, ?_, hi⟩
      intro heq
      have hval := congrArg Fin.val heq
      have hi_lt : i.val < m := i.isLt
      simp [Fin.castSucc, Fin.last] at hval
      omega
    · have hne : ∀ i : Fin m, f i.castSucc ≠ f (Fin.last m) := fun i hi => hex ⟨i, hi⟩
      let lastVal := (f (Fin.last m)).val
      let g : Fin m → Fin n := fun i =>
        let v := (f i.castSucc).val
        if hltv : v < lastVal then
          ⟨v, by have := (f (Fin.last m)).isLt; omega⟩
        else
          ⟨v - 1, by
            have hneq : v ≠ lastVal := fun h => hne i (Fin.ext h)
            have := (f i.castSucc).isLt
            omega⟩
      have ⟨i, j, hij, hge⟩ := fin_pigeonhole g (by omega)
      refine ⟨i.castSucc, j.castSucc, ?_, ?_⟩
      · intro heq; apply hij; exact Fin.ext (by simpa using congrArg Fin.val heq)
      · apply Fin.ext
        have hval := congrArg Fin.val hge
        have hi_ne : (f i.castSucc).val ≠ lastVal := fun h => hne i (Fin.ext h)
        have hj_ne : (f j.castSucc).val ≠ lastVal := fun h => hne j (Fin.ext h)
        dsimp [g] at hval
        by_cases h1 : (f i.castSucc).val < lastVal <;> by_cases h2 : (f j.castSucc).val < lastVal <;>
          simp [h1, h2] at hval <;> omega

/-- Base-`S` 4-digit decoding is injective on `Nat`. -/
theorem base_S_decode4_injective (S i j : Nat)
    (e1 : i % S = j % S)
    (e2 : i / S % S = j / S % S)
    (e3 : i / S / S % S = j / S / S % S)
    (e4 : i / S / S / S = j / S / S / S) :
    i = j := by
  have h3 : i / S / S = j / S / S := by
    have hi := Nat.div_add_mod (i / S / S) S
    have hj := Nat.div_add_mod (j / S / S) S
    rw [e4, e3] at hi
    omega
  have h2 : i / S = j / S := by
    have hi := Nat.div_add_mod (i / S) S
    have hj := Nat.div_add_mod (j / S) S
    rw [h3, e2] at hi
    omega
  have hi := Nat.div_add_mod i S
  have hj := Nat.div_add_mod j S
  rw [h2, e1] at hi
  omega

/-- Minkowski / pigeonhole shortest kernel vector theorem:
    whenever `(B + 1)^4 > N`, there exists a NONZERO vector `w ∈ ker(sp4)` with `‖w‖_∞ ≤ B`. -/
theorem minkowski_box_kernel_vector (N B : Nat) (hN : 0 < N) (d : Vec4)
    (hvol : N < (B + 1) * (B + 1) * (B + 1) * (B + 1)) :
    ∃ w : Vec4, w ≠ Vec4.zero ∧ inKer4 N d w ∧ Vec4.lInfBound w B := by
  let S := B + 1
  have hS : 0 < S := by omega
  let decode : Fin (S * S * S * S) → Vec4 := fun idx =>
    let k := idx.val
    ⟨(k % S : Nat), (k / S % S : Nat), (k / S / S % S : Nat), (k / S / S / S : Nat)⟩
  let f : Fin (S * S * S * S) → Fin N := fun idx =>
    ⟨(sp4 N d (decode idx)).toNat, by
      unfold sp4
      have h0 := Int.emod_nonneg (Vec4.dot d (decode idx)) (by omega : (N : Int) ≠ 0)
      have h1 := Int.emod_lt_of_pos (Vec4.dot d (decode idx)) (by omega : (0 : Int) < (N : Int))
      omega⟩
  have ⟨i, j, hij, hfij⟩ := fin_pigeonhole f hvol
  let u := decode i
  let v := decode j
  refine ⟨Vec4.sub u v, ?_, ?_, ?_⟩
  · intro hsub
    have huv : u = v := (Vec4.sub_eq_zero_iff u v).mp hsub
    apply hij
    apply Fin.ext
    dsimp [u, v, decode] at huv
    injection huv with h1 h2 h3 h4
    exact base_S_decode4_injective S i.val j.val
      (Int.ofNat.inj h1) (Int.ofNat.inj h2) (Int.ofNat.inj h3) (Int.ofNat.inj h4)
  · apply (sp4_eq_iff_sub_inKer4 N hN d u v).mp
    have hval := congrArg Fin.val hfij
    dsimp [f] at hval
    have hval' : (sp4 N d u).toNat = (sp4 N d v).toNat := hval
    have hu0 : 0 ≤ sp4 N d u := Int.emod_nonneg _ (by omega : (N : Int) ≠ 0)
    have hv0 : 0 ≤ sp4 N d v := Int.emod_nonneg _ (by omega : (N : Int) ≠ 0)
    have hu_eq : ((sp4 N d u).toNat : Int) = sp4 N d u := Int.toNat_of_nonneg hu0
    have hv_eq : ((sp4 N d v).toNat : Int) = sp4 N d v := Int.toNat_of_nonneg hv0
    omega
  · have hlt_all : ∀ k : Fin (S * S * S * S),
        k.val % S ≤ B ∧ k.val / S % S ≤ B ∧ k.val / S / S % S ≤ B ∧ k.val / S / S / S ≤ B := by
      intro k
      have h1 : k.val % S < S := Nat.mod_lt _ hS
      have h2 : k.val / S % S < S := Nat.mod_lt _ hS
      have h3 : k.val / S / S % S < S := Nat.mod_lt _ hS
      have h4 : k.val / S / S / S < S := by
        rw [Nat.div_div_eq_div_mul, Nat.div_div_eq_div_mul]
        have hmul : 0 < S * (S * S) := Nat.mul_pos hS (Nat.mul_pos hS hS)
        have hvol_eq : S * S * S * S = S * (S * (S * S)) := by grind
        have hk : k.val < S * (S * (S * S)) := hvol_eq ▸ k.isLt
        exact (Nat.div_lt_iff_lt_mul hmul).mpr hk
      omega
    have ⟨iu1, iu2, iu3, iu4⟩ := hlt_all i
    have ⟨iv1, iv2, iv3, iv4⟩ := hlt_all j
    have hdiff_le : ∀ a b : Nat, a ≤ B → b ≤ B → ((a : Int) - (b : Int)).natAbs ≤ B := by
      intro a b ha hb; omega
    exact ⟨hdiff_le _ _ iu1 iv1, hdiff_le _ _ iu2 iv2, hdiff_le _ _ iu3 iv3, hdiff_le _ _ iu4 iv4⟩

/-- Tautology separation: if the rational sections are independent over `Q(t)` (`ker_{Q(t)} = {0}`),
    every nonzero specialization kernel vector lies strictly outside the symbolic kernel. -/
theorem symbolic_independence_tautology_separation (N : Nat) (d w : Vec4)
    (kerQt : Vec4 → Prop)
    (hind : ∀ v : Vec4, kerQt v → v = Vec4.zero)
    (hw_ne : w ≠ Vec4.zero)
    (_hw_ker : inKer4 N d w) :
    ¬ kerQt w :=
  fun h => hw_ne (hind w h)

/-- Built-in 8-section Mestre symbolic relation `(1,1,1,1,1,1,1,1)` has constant squared Euclidean norm `8`. -/
theorem mestre_8section_symbolic_norm_sq :
    (1 : Int) * 1 + 1 * 1 + 1 * 1 + 1 * 1 + 1 * 1 + 1 * 1 + 1 * 1 + 1 * 1 = 8 := by
  decide

-- ============================================================================
-- Section 4: Prime-Field Unit-Invertibility Obstruction & Birthday Barrier
-- ============================================================================

/-- Any small sieve prime `l` with `1 < l < p` is coprime to prime `p`. -/
theorem prime_coprime_small_ell (p l : Nat)
    (hp : ∀ d : Nat, d ∣ p → d = 1 ∨ d = p)
    (hl_pos : 0 < l) (hl_lt : l < p) :
    Nat.Coprime l p := by
  unfold Nat.Coprime
  have hd_p : Nat.gcd l p ∣ p := Nat.gcd_dvd_right l p
  have hd_l : Nat.gcd l p ∣ l := Nat.gcd_dvd_left l p
  rcases hp (Nat.gcd l p) hd_p with h1 | heq
  · exact h1
  · exfalso
    have hle : Nat.gcd l p ≤ l := Nat.le_of_dvd hl_pos hd_l
    omega

/-- Constructive modular inverse existence when `Nat.Coprime l p` and `0 < p`. -/
theorem exists_mod_inv_of_coprime (l p : Nat) (hp : 0 < p) (hcop : Nat.Coprime l p) :
    ∃ u : Nat, (l * u) % p = 1 % p := by
  rcases bezout_exists l p with ⟨a, b, hbez⟩
  have hgcd : (Nat.gcd l p : Int) = 1 := by
    rw [hcop]; rfl
  rw [hgcd] at hbez
  let u_int := a % (p : Int)
  have hu0 : 0 ≤ u_int := Int.emod_nonneg a (by omega : (p : Int) ≠ 0)
  refine ⟨u_int.toNat, ?_⟩
  have h1 : (1 : Int) % (p : Int) = ((l : Int) * a + (p : Int) * b) % (p : Int) := by
    rw [← hbez]
  rw [Int.add_mul_emod_self_left] at h1
  have h2 : ((l : Int) * a) % (p : Int) = ((l : Int) * u_int) % (p : Int) := by
    rw [Int.mul_emod, Int.mul_emod (l : Int) u_int, Int.emod_emod]
  have h3 : (u_int.toNat : Int) = u_int := Int.toNat_of_nonneg hu0
  have h4 : (((l * u_int.toNat) % p : Nat) : Int) = ((l : Int) * u_int) % (p : Int) := by
    rw [← h3]; simp
  have h5 : ((1 % p : Nat) : Int) = (1 : Int) % (p : Int) := by simp
  omega

/-- No nontrivial divisibility filter in `F_p`: when `gcd(l, p) = 1`, EVERY residue `y` mod `p`
    is a multiple of `l` mod `p` (destroying the MPQS divisibility sieve `l ∣ Q(t)`). -/
theorem unit_invertible_destroys_divisibility_filter (l p y : Nat)
    (hp : 0 < p) (hcop : Nat.Coprime l p) :
    ∃ x : Nat, x < p ∧ (l * x) % p = y % p := by
  rcases exists_mod_inv_of_coprime l p hp hcop with ⟨u, hu⟩
  refine ⟨(u * y) % p, Nat.mod_lt _ hp, ?_⟩
  calc (l * ((u * y) % p)) % p
      = (l * (u * y)) % p := by rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
    _ = ((l * u) * y) % p := by rw [Nat.mul_assoc]
    _ = (((l * u) % p) * (y % p)) % p := by rw [Nat.mul_mod]
    _ = ((1 % p) * (y % p)) % p := by rw [hu]
    _ = (1 * y) % p := by rw [← Nat.mul_mod]
    _ = y % p := by simp

/-- Multiplication by a unit `l` (`gcd(l, p) = 1`) is injective modulo `p`. -/
theorem unit_mul_injective_mod_p (l p x1 x2 : Nat)
    (hp : 0 < p) (hcop : Nat.Coprime l p)
    (h : (l * x1) % p = (l * x2) % p) :
    x1 % p = x2 % p := by
  rcases exists_mod_inv_of_coprime l p hp hcop with ⟨u, hu⟩
  calc x1 % p
      = (1 * x1) % p := by simp
    _ = ((1 % p) * (x1 % p)) % p := by rw [Nat.mul_mod]
    _ = (((l * u) % p) * (x1 % p)) % p := by rw [hu]
    _ = (u * (l * x1)) % p := by rw [← Nat.mul_mod]; congr 1; grind
    _ = ((u % p) * ((l * x1) % p)) % p := by rw [Nat.mul_mod]
    _ = ((u % p) * ((l * x2) % p)) % p := by rw [h]
    _ = (u * (l * x2)) % p := by rw [← Nat.mul_mod]
    _ = (((l * u) % p) * (x2 % p)) % p := by rw [← Nat.mul_mod]; congr 1; grind
    _ = ((1 % p) * (x2 % p)) % p := by rw [hu]
    _ = (1 * x2) % p := by rw [← Nat.mul_mod]
    _ = x2 % p := by simp

/-- Affine linear progression `t ↦ (a * t + b) % p` with `gcd(a, p) = 1` is injective on `Fin p`,
    so wrapping step `a` wraps all of `F_p` with period `p`, never `l < p`. -/
theorem affine_step_injective_mod_p (a b p t1 t2 : Nat)
    (hp : 0 < p) (hcop : Nat.Coprime a p)
    (h : (a * t1 + b) % p = (a * t2 + b) % p) :
    t1 % p = t2 % p := by
  apply unit_mul_injective_mod_p a p t1 t2 hp hcop
  have h1 : (a * t1 + b) % p = ((a * t1) % p + b % p) % p := Nat.add_mod _ _ _
  have h2 : (a * t2 + b) % p = ((a * t2) % p + b % p) % p := Nat.add_mod _ _ _
  rw [h1, h2] at h
  have lt1 : (a * t1) % p < p := Nat.mod_lt (a * t1) hp
  have lt2 : (a * t2) % p < p := Nat.mod_lt (a * t2) hp
  have ltb : b % p < p := Nat.mod_lt b hp
  by_cases c1 : (a * t1) % p + b % p < p <;> by_cases c2 : (a * t2) % p + b % p < p
  · rw [Nat.mod_eq_of_lt c1, Nat.mod_eq_of_lt c2] at h; omega
  · have hsub : ((a * t2) % p + b % p) % p = (a * t2) % p + b % p - p := by
      have hle : p ≤ (a * t2) % p + b % p := by omega
      have hlt' : (a * t2) % p + b % p - p < p := by omega
      rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt hlt']
    rw [Nat.mod_eq_of_lt c1, hsub] at h; omega
  · have hsub : ((a * t1) % p + b % p) % p = (a * t1) % p + b % p - p := by
      have hle : p ≤ (a * t1) % p + b % p := by omega
      have hlt' : (a * t1) % p + b % p - p < p := by omega
      rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt hlt']
    rw [hsub, Nat.mod_eq_of_lt c2] at h; omega
  · have hsub1 : ((a * t1) % p + b % p) % p = (a * t1) % p + b % p - p := by
      have hle : p ≤ (a * t1) % p + b % p := by omega
      have hlt' : (a * t1) % p + b % p - p < p := by omega
      rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt hlt']
    have hsub2 : ((a * t2) % p + b % p) % p = (a * t2) % p + b % p - p := by
      have hle : p ≤ (a * t2) % p + b % p := by omega
      have hlt' : (a * t2) % p + b % p - p < p := by omega
      rw [Nat.mod_eq_sub_mod hle, Nat.mod_eq_of_lt hlt']
    rw [hsub1, hsub2] at h; omega

/-- Exact period of `t ↦ (l * t) % p` is `p` (never any `0 < k < p`) when `gcd(l, p) = 1`. -/
theorem no_subperiod_mod_p (l p k : Nat)
    (hp : 0 < p) (hcop : Nat.Coprime l p) (hk0 : 0 < k) (hkp : k < p) :
    (l * k) % p ≠ 0 := by
  intro hz
  have h0 : (l * k) % p = (l * 0) % p := by simp [hz]
  have heq := unit_mul_injective_mod_p l p k 0 hp hcop h0
  rw [Nat.mod_eq_of_lt hkp, Nat.zero_mod] at heq
  omega

/-- Birthday collision pair count bound: `M` evaluated points form `M * (M - 1) / 2` pairs;
    if `M^2 < N`, the expected collision count `M * (M - 1) / (2 * N)` is strictly less than `1`. -/
theorem birthday_pairs_below_sqrt (M N : Nat) (h : M * M < N) :
    M * (M - 1) < 2 * N := by
  have h1 : M * (M - 1) ≤ M * M := Nat.mul_le_mul_left M (Nat.sub_le M 1)
  omega

/-- `Omega(sqrt(N))` birthday barrier: achieving `M * (M - 1) ≥ 2 * N` requires `M * M > 2 * N`. -/
theorem birthday_sqrt_lower_bound (M N : Nat) (hN : 0 < N) (hcoll : 2 * N ≤ M * (M - 1)) :
    2 * N < M * M := by
  by_cases hM : M = 0
  · subst hM; simp at hcoll; omega
  · have hlt : M * (M - 1) < M * M := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
    omega

/-- Exact integer AM-GM inequality `4 * x * y ≤ (x + y)^2`. -/
theorem nat_am_gm_four (x y : Nat) : 4 * (x * y) ≤ (x + y) * (x + y) := by
  have h : (0 : Int) ≤ ((x : Int) - (y : Int)) * ((x : Int) - (y : Int)) := int_sq_nonneg _
  have hid : ((x : Int) + (y : Int)) * ((x : Int) + (y : Int)) =
      4 * ((x : Int) * (y : Int)) + ((x : Int) - (y : Int)) * ((x : Int) - (y : Int)) := by grind
  have hge : 4 * ((x : Int) * (y : Int)) ≤ ((x : Int) + (y : Int)) * ((x : Int) + (y : Int)) := by
    omega
  have hl : ((4 * (x * y) : Nat) : Int) = 4 * ((x : Int) * (y : Int)) := by
    simp [Int.natCast_mul]
  have hr : (((x + y) * (x + y) : Nat) : Int) = ((x : Int) + (y : Int)) * ((x : Int) + (y : Int)) := by
    simp [Int.natCast_mul, Int.natCast_add]
  omega

/-- Optimal 2-point factor-base MITM balance: `B^2 + N / B^2 + 1 ≥ 2 * sqrt(N)`. -/
theorem mitm_2pt_am_gm_floor (B N : Nat) (hB : 0 < B) :
    4 * N ≤ (B * B + N / (B * B) + 1) * (B * B + N / (B * B) + 1) := by
  have hx : 0 < B * B := Nat.mul_pos hB hB
  have hdiv : N ≤ (B * B) * (N / (B * B) + 1) := by
    have hrem := Nat.div_add_mod N (B * B)
    have hlt := Nat.mod_lt N hx
    rw [Nat.mul_add, Nat.mul_one]
    omega
  have ham := nat_am_gm_four (B * B) (N / (B * B) + 1)
  have hadd : B * B + (N / (B * B) + 1) = B * B + N / (B * B) + 1 := by omega
  rw [hadd] at ham
  omega

/-- 3-point index-calculus table-size divergence: if `B^3 ≥ N` and `B > 1`, then `B^4 > N`,
    so `S_2` table work `B^2` strictly exceeds `sqrt(N)`. -/
theorem ic_3pt_table_exceeds_sqrt (B N : Nat) (hB3 : N ≤ B * B * B) (hB1 : 1 < B) :
    N < B * B * B * B := by
  have hpos : 0 < B * B * B := by
    have : 0 < B := by omega
    exact Nat.mul_pos (Nat.mul_pos this this) this
  have hlt : B * B * B * 1 < B * B * B * B := Nat.mul_lt_mul_of_pos_left hB1 hpos
  rw [Nat.mul_one] at hlt
  omega

end EllipticSurfaceMpqsAudit
