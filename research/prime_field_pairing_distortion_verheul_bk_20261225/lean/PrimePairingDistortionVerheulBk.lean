/-
  Wave 60D: Prime-Field E(F_p) Weil/Tate/Ate Pairing Degeneracy,
  Verheul's Ordinary Distortion-Map Impossibility,
  Balasubramanian-Koblitz k = ord_N(p) Extension-Field Lower Bounds,
  and MOV / Frey-Ruck Reduction Soundness.

  Zero external dependencies (core Lean 4 v4.34.1 only), 0 sorry,
  standard axioms only.
-/

namespace PrimePairingDistortionVerheulBk

/-! ## Section 1: Abstract Additive and Multiplicative Group Laws -/

structure AddGroupLike (G : Type) where
  zero : G
  add : G -> G -> G
  neg : G -> G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  zero_add : ∀ a : G, add zero a = a
  add_zero : ∀ a : G, add a zero = a
  add_neg : ∀ a : G, add a (neg a) = zero
  neg_add : ∀ a : G, add (neg a) a = zero
  add_comm : ∀ a b : G, add a b = add b a

structure MulGroupLike (M : Type) where
  one : M
  mul : M -> M -> M
  inv : M -> M
  mul_assoc : ∀ a b c : M, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a : M, mul one a = a
  mul_one : ∀ a : M, mul a one = a
  mul_inv : ∀ a : M, mul a (inv a) = one
  inv_mul : ∀ a : M, mul (inv a) a = one
  mul_comm : ∀ a b : M, mul a b = mul b a

def nsmul {G : Type} (ag : AddGroupLike G) : Nat -> G -> G
  | 0, _ => ag.zero
  | n + 1, x => ag.add (nsmul ag n x) x

def zsmul {G : Type} (ag : AddGroupLike G) : Int -> G -> G
  | Int.ofNat n, x => nsmul ag n x
  | Int.negSucc n, x => ag.neg (nsmul ag (n + 1) x)

def npow {M : Type} (mg : MulGroupLike M) : M -> Nat -> M
  | _, 0 => mg.one
  | m, n + 1 => mg.mul (npow mg m n) m

def zpow {M : Type} (mg : MulGroupLike M) : M -> Int -> M
  | m, Int.ofNat n => npow mg m n
  | m, Int.negSucc n => mg.inv (npow mg m (n + 1))

theorem add_left_cancel {G : Type} (ag : AddGroupLike G) {a b c : G}
    (h : ag.add a b = ag.add a c) : b = c := by
  have h1 := congrArg (ag.add (ag.neg a)) h
  rw [← ag.add_assoc, ag.neg_add, ag.zero_add, ← ag.add_assoc, ag.neg_add, ag.zero_add] at h1
  exact h1

theorem mul_left_cancel {M : Type} (mg : MulGroupLike M) {a b c : M}
    (h : mg.mul a b = mg.mul a c) : b = c := by
  have h1 := congrArg (mg.mul (mg.inv a)) h
  rw [← mg.mul_assoc, mg.inv_mul, mg.one_mul, ← mg.mul_assoc, mg.inv_mul, mg.one_mul] at h1
  exact h1

theorem mul_eq_self_imp_one {M : Type} (mg : MulGroupLike M) {a b : M}
    (h : mg.mul a b = a) : b = mg.one := by
  apply mul_left_cancel mg (a := a)
  rw [h, mg.mul_one]

theorem inv_one_eq_one {M : Type} (mg : MulGroupLike M) : mg.inv mg.one = mg.one := by
  have h : mg.mul mg.one (mg.inv mg.one) = mg.one := mg.mul_inv mg.one
  rw [mg.one_mul] at h
  exact h

theorem inv_unique {M : Type} (mg : MulGroupLike M) {a b : M}
    (h : mg.mul a b = mg.one) : b = mg.inv a := by
  apply mul_left_cancel mg (a := a)
  rw [h, mg.mul_inv]

theorem neg_zero_eq_zero {G : Type} (ag : AddGroupLike G) : ag.neg ag.zero = ag.zero := by
  have h : ag.add ag.zero (ag.neg ag.zero) = ag.zero := ag.add_neg ag.zero
  rw [ag.zero_add] at h
  exact h

theorem neg_unique {G : Type} (ag : AddGroupLike G) {a b : G}
    (h : ag.add a b = ag.zero) : b = ag.neg a := by
  apply add_left_cancel ag (a := a)
  rw [h, ag.add_neg]

theorem nsmul_zero_scalar {G : Type} (ag : AddGroupLike G) (x : G) :
    nsmul ag 0 x = ag.zero := rfl

theorem nsmul_one_scalar {G : Type} (ag : AddGroupLike G) (x : G) :
    nsmul ag 1 x = x := by
  simp [nsmul, ag.zero_add]

theorem nsmul_zero_elem {G : Type} (ag : AddGroupLike G) (n : Nat) :
    nsmul ag n ag.zero = ag.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [nsmul, ih, ag.add_zero]

theorem nsmul_add_scalar {G : Type} (ag : AddGroupLike G) (a b : Nat) (x : G) :
    nsmul ag (a + b) x = ag.add (nsmul ag a x) (nsmul ag b x) := by
  induction b with
  | zero => simp [nsmul, ag.add_zero]
  | succ k ih =>
    rw [Nat.add_succ, nsmul, ih, nsmul, ag.add_assoc]

theorem nsmul_mul_scalar {G : Type} (ag : AddGroupLike G) (a b : Nat) (x : G) :
    nsmul ag (a * b) x = nsmul ag b (nsmul ag a x) := by
  induction b with
  | zero => simp [nsmul]
  | succ k ih =>
    rw [Nat.mul_succ, nsmul_add_scalar, ih, nsmul]

theorem npow_zero_exp {M : Type} (mg : MulGroupLike M) (m : M) :
    npow mg m 0 = mg.one := rfl

theorem npow_one_exp {M : Type} (mg : MulGroupLike M) (m : M) :
    npow mg m 1 = m := by
  simp [npow, mg.one_mul]

theorem npow_one_base {M : Type} (mg : MulGroupLike M) (n : Nat) :
    npow mg mg.one n = mg.one := by
  induction n with
  | zero => rfl
  | succ k ih => simp [npow, ih, mg.mul_one]

theorem zpow_one_base {M : Type} (mg : MulGroupLike M) (z : Int) :
    zpow mg mg.one z = mg.one := by
  cases z with
  | ofNat n => exact npow_one_base mg n
  | negSucc n =>
    simp [zpow, npow_one_base, inv_one_eq_one]

theorem npow_add_exp {M : Type} (mg : MulGroupLike M) (m : M) (a b : Nat) :
    npow mg m (a + b) = mg.mul (npow mg m a) (npow mg m b) := by
  induction b with
  | zero => simp [npow, mg.mul_one]
  | succ k ih =>
    rw [Nat.add_succ, npow, ih, npow, mg.mul_assoc]

theorem npow_mul_exp {M : Type} (mg : MulGroupLike M) (m : M) (a b : Nat) :
    npow mg m (a * b) = npow mg (npow mg m a) b := by
  induction b with
  | zero => simp [npow]
  | succ k ih =>
    rw [Nat.mul_succ, npow_add_exp, ih, npow]

theorem npow_mul_base {M : Type} (mg : MulGroupLike M) (a b : M) (n : Nat) :
    npow mg (mg.mul a b) n = mg.mul (npow mg a n) (npow mg b n) := by
  induction n with
  | zero => simp [npow, mg.one_mul]
  | succ k ih =>
    simp only [npow, ih]
    rw [mg.mul_assoc, ← mg.mul_assoc (npow mg b k), mg.mul_comm (npow mg b k) a,
      mg.mul_assoc a, ← mg.mul_assoc]

theorem npow_mod_eq {M : Type} (mg : MulGroupLike M) {g : M} {r : Nat}
    (hr : npow mg g r = mg.one) (e : Nat) :
    npow mg g e = npow mg g (e % r) := by
  have hdiv : e = r * (e / r) + e % r := (Nat.div_add_mod e r).symm
  conv => lhs; rw [hdiv]
  rw [npow_add_exp, npow_mul_exp, hr, npow_one_base, mg.one_mul]

/-! ## Section 2: Bilinear & Alternating Pairings + Exact Self-Pairing Degeneracy -/

structure BilinearPairing {G M : Type} (ag : AddGroupLike G) (mg : MulGroupLike M) where
  eval : G -> G -> M
  bilin_left : ∀ x y z : G, eval (ag.add x y) z = mg.mul (eval x z) (eval y z)
  bilin_right : ∀ x y z : G, eval x (ag.add y z) = mg.mul (eval x y) (eval x z)

structure AlternatingPairing {G M : Type} (ag : AddGroupLike G) (mg : MulGroupLike M)
    extends BilinearPairing ag mg where
  alt : ∀ x : G, eval x x = mg.one

theorem pairing_zero_left {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (y : G) : e.eval ag.zero y = mg.one := by
  have h : mg.mul (e.eval ag.zero y) (e.eval ag.zero y) = e.eval ag.zero y := by
    rw [← e.bilin_left, ag.zero_add]
  exact mul_eq_self_imp_one mg h

theorem pairing_zero_right {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (x : G) : e.eval x ag.zero = mg.one := by
  have h : mg.mul (e.eval x ag.zero) (e.eval x ag.zero) = e.eval x ag.zero := by
    rw [← e.bilin_right, ag.zero_add]
  exact mul_eq_self_imp_one mg h

theorem pairing_neg_left {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (x y : G) : e.eval (ag.neg x) y = mg.inv (e.eval x y) := by
  apply inv_unique mg
  rw [← e.bilin_left, ag.add_neg, pairing_zero_left]

theorem pairing_neg_right {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (x y : G) : e.eval x (ag.neg y) = mg.inv (e.eval x y) := by
  apply inv_unique mg
  rw [← e.bilin_right, ag.add_neg, pairing_zero_right]

theorem pairing_nsmul_left {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (n : Nat) (x y : G) :
    e.eval (nsmul ag n x) y = npow mg (e.eval x y) n := by
  induction n with
  | zero => exact pairing_zero_left e y
  | succ k ih =>
    rw [nsmul, e.bilin_left, ih, npow]

theorem pairing_nsmul_right {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (n : Nat) (x y : G) :
    e.eval x (nsmul ag n y) = npow mg (e.eval x y) n := by
  induction n with
  | zero => exact pairing_zero_right e x
  | succ k ih =>
    rw [nsmul, e.bilin_right, ih, npow]

theorem pairing_nsmul_both {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (a b : Nat) (x y : G) :
    e.eval (nsmul ag a x) (nsmul ag b y) = npow mg (e.eval x y) (a * b) := by
  rw [pairing_nsmul_left, pairing_nsmul_right, ← npow_mul_exp, Nat.mul_comm]

theorem pairing_zsmul_left {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (z : Int) (x y : G) :
    e.eval (zsmul ag z x) y = zpow mg (e.eval x y) z := by
  cases z with
  | ofNat n => exact pairing_nsmul_left e n x y
  | negSucc n =>
    simp only [zsmul, zpow]
    rw [pairing_neg_left, pairing_nsmul_left]

theorem pairing_zsmul_right {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (z : Int) (x y : G) :
    e.eval x (zsmul ag z y) = zpow mg (e.eval x y) z := by
  cases z with
  | ofNat n => exact pairing_nsmul_right e n x y
  | negSucc n =>
    simp only [zsmul, zpow]
    rw [pairing_neg_right, pairing_nsmul_right]

theorem pairing_torsion_order {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) {N : Nat} {x : G} (hx : nsmul ag N x = ag.zero) (y : G) :
    npow mg (e.eval x y) N = mg.one := by
  rw [← pairing_nsmul_left, hx, pairing_zero_left]

theorem pairing_torsion_order_right {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) {N : Nat} {y : G} (hy : nsmul ag N y = ag.zero) (x : G) :
    npow mg (e.eval x y) N = mg.one := by
  rw [← pairing_nsmul_right, hy, pairing_zero_right]

/-- Exact Alternating-Bilinear Self-Pairing Degeneracy over Nat scalars. -/
theorem alternating_self_nsmul {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (c : Nat) (x : G) :
    e.eval x (nsmul ag c x) = mg.one := by
  rw [pairing_nsmul_right, e.alt, npow_one_base]

/-- Exact Alternating-Bilinear Self-Pairing Degeneracy over all Int scalars. -/
theorem alternating_self_zsmul {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (c : Int) (x : G) :
    e.eval x (zsmul ag c x) = mg.one := by
  rw [pairing_zsmul_right, e.alt, zpow_one_base]

/-- Collinear points in any cyclic subgroup always pair to 1. -/
theorem alternating_collinear_vanishes {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (a b : Nat) (x : G) :
    e.eval (nsmul ag a x) (nsmul ag b x) = mg.one := by
  rw [pairing_nsmul_both, e.alt, npow_one_base]

/-- Collinear integer multiples always pair to 1. -/
theorem alternating_collinear_zsmul_vanishes {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (a b : Int) (x : G) :
    e.eval (zsmul ag a x) (zsmul ag b x) = mg.one := by
  rw [pairing_zsmul_left, alternating_self_zsmul, zpow_one_base]

/-- Alternating pairings are antisymmetric: e(x, y) * e(y, x) = 1. -/
theorem alternating_antisymmetry {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (x y : G) :
    mg.mul (e.eval x y) (e.eval y x) = mg.one := by
  have h : e.eval (ag.add x y) (ag.add x y) = mg.one := e.alt (ag.add x y)
  rw [e.bilin_left, e.bilin_right, e.bilin_right, e.alt x, e.alt y, mg.one_mul, mg.mul_one] at h
  exact h

/-- Alternating antisymmetry in inverse form: e(y, x) = e(x, y)^{-1}. -/
theorem alternating_swap_inv {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (x y : G) :
    e.eval y x = mg.inv (e.eval x y) :=
  inv_unique mg (alternating_antisymmetry e x y)

/-- On any cyclic subgroup <P>, an alternating pairing is identically 1 on <P> x <P>. -/
theorem alternating_cyclic_subgroup_trivial {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (P x y : G)
    (hx : ∃ a : Nat, x = nsmul ag a P) (hy : ∃ b : Nat, y = nsmul ag b P) :
    e.eval x y = mg.one := by
  rcases hx with ⟨a, rfl⟩
  rcases hy with ⟨b, rfl⟩
  exact alternating_collinear_vanishes e a b P

/-- Galois-equivariant Tate self-pairing degeneracy when k > 1 (mu_r(F_p^*) = {1}). -/
theorem galois_equivariant_fp_degeneracy {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (frobG : G -> G) (frobM : M -> M) (r : Nat)
    (hequiv : ∀ u v : G, frobM (e.eval u v) = e.eval (frobG u) (frobG v))
    (hmu1 : ∀ m : M, frobM m = m -> npow mg m r = mg.one -> m = mg.one)
    {x y : G} (hx : frobG x = x) (hy : frobG y = y) (htor : nsmul ag r x = ag.zero) :
    e.eval x y = mg.one := by
  apply hmu1
  · rw [hequiv, hx, hy]
  · exact pairing_torsion_order e htor y

/-! ## Section 3: Verheul's Commutative-Endomorphism Distortion Impossibility -/

structure Endomorphism {G : Type} (ag : AddGroupLike G) where
  fn : G -> G
  map_add : ∀ x y : G, fn (ag.add x y) = ag.add (fn x) (fn y)

theorem endo_map_zero {G : Type} {ag : AddGroupLike G} (psi : Endomorphism ag) :
    psi.fn ag.zero = ag.zero := by
  have h : ag.add (psi.fn ag.zero) (psi.fn ag.zero) = ag.add (psi.fn ag.zero) ag.zero := by
    rw [← psi.map_add, ag.zero_add, ag.add_zero]
  exact add_left_cancel ag h

theorem endo_map_neg {G : Type} {ag : AddGroupLike G} (psi : Endomorphism ag) (x : G) :
    psi.fn (ag.neg x) = ag.neg (psi.fn x) := by
  apply neg_unique ag
  rw [← psi.map_add, ag.add_neg, endo_map_zero]

theorem endo_map_nsmul {G : Type} {ag : AddGroupLike G} (psi : Endomorphism ag) (n : Nat) (x : G) :
    psi.fn (nsmul ag n x) = nsmul ag n (psi.fn x) := by
  induction n with
  | zero => exact endo_map_zero psi
  | succ k ih =>
    rw [nsmul, psi.map_add, ih, nsmul]

theorem endo_map_zsmul {G : Type} {ag : AddGroupLike G} (psi : Endomorphism ag) (z : Int) (x : G) :
    psi.fn (zsmul ag z x) = zsmul ag z (psi.fn x) := by
  cases z with
  | ofNat n => exact endo_map_nsmul psi n x
  | negSucc n =>
    simp only [zsmul]
    rw [endo_map_neg, endo_map_nsmul]

/-- Every endomorphism preserves N-torsion: [N]x = 0 -> [N]psi(x) = 0. -/
theorem endo_preserves_torsion {G : Type} {ag : AddGroupLike G} (psi : Endomorphism ag)
    {N : Nat} {x : G} (hx : nsmul ag N x = ag.zero) :
    nsmul ag N (psi.fn x) = ag.zero := by
  rw [← endo_map_nsmul, hx, endo_map_zero]

def Commutes {G : Type} {ag : AddGroupLike G} (psi frob : Endomorphism ag) : Prop :=
  ∀ x : G, psi.fn (frob.fn x) = frob.fn (psi.fn x)

def IsRational {G : Type} {ag : AddGroupLike G} (frob : Endomorphism ag) (x : G) : Prop :=
  frob.fn x = x

def IsRationalTorsion {G : Type} {ag : AddGroupLike G}
    (frob : Endomorphism ag) (N : Nat) (x : G) : Prop :=
  IsRational frob x ∧ nsmul ag N x = ag.zero

/-- Core Verheul Lemma 1: Any endomorphism commuting with Frobenius preserves E(F_p) = ker(Frob - id). -/
theorem commuting_endo_preserves_rational {G : Type} {ag : AddGroupLike G}
    (psi frob : Endomorphism ag) (hcomm : Commutes psi frob)
    {x : G} (hrat : IsRational frob x) :
    IsRational frob (psi.fn x) := by
  unfold IsRational at *
  rw [← hcomm x, hrat]

/-- Core Verheul Lemma 2: Any endomorphism commuting with Frobenius maps E(F_p)[N] into E(F_p)[N]. -/
theorem commuting_endo_preserves_rational_torsion {G : Type} {ag : AddGroupLike G}
    (psi frob : Endomorphism ag) (hcomm : Commutes psi frob)
    {N : Nat} {x : G} (hxt : IsRationalTorsion frob N x) :
    IsRationalTorsion frob N (psi.fn x) :=
  ⟨commuting_endo_preserves_rational psi frob hcomm hxt.1,
   endo_preserves_torsion psi hxt.2⟩

/-- Core Verheul Lemma 3: On a cyclic prime-order subgroup E(F_p)[N] = <P>, every
    Frob-commuting endomorphism acts as a scalar multiple [lambda]P on P. -/
theorem verheul_endo_is_scalar_on_cyclic_torsion {G : Type} {ag : AddGroupLike G}
    (psi frob : Endomorphism ag) (N : Nat) (P : G)
    (hcomm : Commutes psi frob)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P) :
    ∃ lam : Nat, psi.fn P = nsmul ag lam P :=
  hcyc (psi.fn P) (commuting_endo_preserves_rational_torsion psi frob hcomm hP)

/-- VERHEUL'S DISTORTION-MAP IMPOSSIBILITY THEOREM:
    If psi commutes with Frobenius and E(F_p)[N] = <P> is cyclic, then for EVERY
    alternating bilinear pairing e, the self-pairing e(P, psi(P)) = 1 IDENTICALLY. -/
theorem verheul_distortion_impossibility {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (psi frob : Endomorphism ag) (N : Nat) (P : G)
    (hcomm : Commutes psi frob)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P) :
    e.eval P (psi.fn P) = mg.one := by
  rcases verheul_endo_is_scalar_on_cyclic_torsion psi frob N P hcomm hP hcyc with ⟨lam, hlam⟩
  rw [hlam]
  exact alternating_self_nsmul e lam P

/-- Verheul's Impossibility extends to all scalar multiples: e(a*P, psi(b*P)) = 1. -/
theorem verheul_distortion_impossibility_all_multiples {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (psi frob : Endomorphism ag) (N : Nat) (P : G)
    (hcomm : Commutes psi frob)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P)
    (a b : Nat) :
    e.eval (nsmul ag a P) (psi.fn (nsmul ag b P)) = mg.one := by
  rcases verheul_endo_is_scalar_on_cyclic_torsion psi frob N P hcomm hP hcyc with ⟨lam, hlam⟩
  rw [endo_map_nsmul, hlam, ← nsmul_mul_scalar]
  exact alternating_collinear_vanishes e a (lam * b) P

/-- Verheul's Impossibility also holds for Galois-equivariant Tate pairings when k > 1. -/
theorem verheul_tate_impossibility {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (psi frob : Endomorphism ag) (frobM : M -> M) (N : Nat) (P : G)
    (hcomm : Commutes psi frob)
    (hequiv : ∀ u v : G, frobM (e.eval u v) = e.eval (frob.fn u) (frob.fn v))
    (hmu1 : ∀ m : M, frobM m = m -> npow mg m N = mg.one -> m = mg.one)
    (hP : IsRationalTorsion frob N P) :
    e.eval P (psi.fn P) = mg.one :=
  galois_equivariant_fp_degeneracy e frob.fn frobM N hequiv hmu1 hP.1
    (commuting_endo_preserves_rational psi frob hcomm hP.1) hP.2

/-- Converse Necessity of Non-Commutativity (Supersingularity):
    If phi is a genuine distortion map (e(P, phi(P)) != 1), then phi CANNOT commute with Frob. -/
theorem distortion_requires_noncommuting_endo {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (phi frob : Endomorphism ag) (N : Nat) (P : G)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P)
    (hdist : e.eval P (phi.fn P) ≠ mg.one) :
    ¬ Commutes phi frob := by
  intro hcomm
  exact hdist (verheul_distortion_impossibility e phi frob N P hcomm hP hcyc)

/-- Commutative End(E) implies EVERY endomorphism commutes with Frob, killing ALL distortion maps. -/
theorem commutative_end_ring_no_distortion {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (frob : Endomorphism ag) (N : Nat) (P : G)
    (hEndComm : ∀ phi1 phi2 : Endomorphism ag, Commutes phi1 phi2)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P)
    (psi : Endomorphism ag) :
    e.eval P (psi.fn P) = mg.one :=
  verheul_distortion_impossibility e psi frob N P (hEndComm psi frob) hP hcyc

/-! ### Closure of Frob-Commuting Endomorphisms under Composition, Sum, Negation, and Iteration -/

def endoId {G : Type} (ag : AddGroupLike G) : Endomorphism ag where
  fn := fun x => x
  map_add := fun _ _ => rfl

def endoComp {G : Type} {ag : AddGroupLike G}
    (f g : Endomorphism ag) : Endomorphism ag where
  fn := fun x => f.fn (g.fn x)
  map_add := fun x y => by rw [g.map_add, f.map_add]

def endoAdd {G : Type} {ag : AddGroupLike G}
    (f g : Endomorphism ag) : Endomorphism ag where
  fn := fun x => ag.add (f.fn x) (g.fn x)
  map_add := fun x y => by
    rw [f.map_add, g.map_add, ag.add_assoc, ← ag.add_assoc (f.fn y),
      ag.add_comm (f.fn y) (g.fn x), ag.add_assoc (g.fn x), ← ag.add_assoc]

def endoNeg {G : Type} {ag : AddGroupLike G}
    (f : Endomorphism ag) : Endomorphism ag where
  fn := fun x => ag.neg (f.fn x)
  map_add := fun x y => by
    rw [f.map_add]
    symm
    apply neg_unique ag
    rw [ag.add_assoc, ← ag.add_assoc (f.fn y), ag.add_comm (f.fn y) (ag.neg (f.fn x)),
      ag.add_assoc (ag.neg (f.fn x)), ag.add_neg, ag.add_zero, ag.add_neg]

def endoIter {G : Type} {ag : AddGroupLike G} (f : Endomorphism ag) : Nat -> Endomorphism ag
  | 0 => endoId ag
  | n + 1 => endoComp f (endoIter f n)

theorem commutes_id {G : Type} {ag : AddGroupLike G} (frob : Endomorphism ag) :
    Commutes (endoId ag) frob := fun _ => rfl

theorem commutes_self {G : Type} {ag : AddGroupLike G} (frob : Endomorphism ag) :
    Commutes frob frob := fun _ => rfl

theorem commutes_comp {G : Type} {ag : AddGroupLike G}
    {f g frob : Endomorphism ag} (hf : Commutes f frob) (hg : Commutes g frob) :
    Commutes (endoComp f g) frob := by
  intro x
  simp only [endoComp]
  rw [hg x, hf (g.fn x)]

theorem commutes_add {G : Type} {ag : AddGroupLike G}
    {f g frob : Endomorphism ag} (hf : Commutes f frob) (hg : Commutes g frob) :
    Commutes (endoAdd f g) frob := by
  intro x
  simp only [endoAdd]
  rw [frob.map_add, hf x, hg x]

theorem commutes_neg {G : Type} {ag : AddGroupLike G}
    {f frob : Endomorphism ag} (hf : Commutes f frob) :
    Commutes (endoNeg f) frob := by
  intro x
  simp only [endoNeg]
  rw [endo_map_neg, hf x]

theorem commutes_iter {G : Type} {ag : AddGroupLike G}
    {f frob : Endomorphism ag} (hf : Commutes f frob) (m : Nat) :
    Commutes (endoIter f m) frob := by
  induction m with
  | zero => exact commutes_id frob
  | succ k ih => exact commutes_comp hf ih

theorem verheul_poly_endo_annihilates_pairing {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (psi frob : Endomorphism ag) (N : Nat) (P : G)
    (hcomm : Commutes psi frob) (m : Nat)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P) :
    e.eval P ((endoIter psi m).fn P) = mg.one :=
  verheul_distortion_impossibility e (endoIter psi m) frob N P (commutes_iter hcomm m) hP hcyc

/-! ## Section 4: Exact MOV / Frey-Ruck Reduction Soundness & Uniqueness -/

def HasExactOrder {M : Type} (mg : MulGroupLike M) (g : M) (r : Nat) : Prop :=
  0 < r ∧ npow mg g r = mg.one ∧ ∀ d : Nat, 0 < d -> d < r -> npow mg g d ≠ mg.one

theorem exact_order_ne_one {M : Type} {mg : MulGroupLike M} {g : M} {r : Nat}
    (hord : HasExactOrder mg g r) (hr2 : 1 < r) : g ≠ mg.one := by
  have h := hord.2.2 1 (by omega) hr2
  rw [npow_one_exp] at h
  exact h

theorem exact_order_pow_inj {M : Type} {mg : MulGroupLike M} {g : M} {r : Nat}
    (hord : HasExactOrder mg g r) {a b : Nat} (ha : a < r) (hb : b < r)
    (heq : npow mg g a = npow mg g b) : a = b := by
  rcases Nat.lt_trichotomy a b with hlt | heq' | hgt
  · exfalso
    have hdiff : b = a + (b - a) := (Nat.add_sub_of_le (Nat.le_of_lt hlt)).symm
    rw [hdiff, npow_add_exp] at heq
    have h1 : npow mg g (b - a) = mg.one := mul_eq_self_imp_one mg heq.symm
    exact hord.2.2 (b - a) (by omega) (by omega) h1
  · exact heq'
  · exfalso
    have hdiff : a = b + (a - b) := (Nat.add_sub_of_le (Nat.le_of_lt hgt)).symm
    rw [hdiff, npow_add_exp] at heq
    have h1 : npow mg g (a - b) = mg.one := mul_eq_self_imp_one mg heq
    exact hord.2.2 (a - b) (by omega) (by omega) h1

theorem exact_order_pow_eq_iff_mod {M : Type} {mg : MulGroupLike M} {g : M} {r : Nat}
    (hord : HasExactOrder mg g r) (a b : Nat) :
    npow mg g a = npow mg g b ↔ a % r = b % r := by
  constructor
  · intro heq
    rw [npow_mod_eq mg hord.2.1 a, npow_mod_eq mg hord.2.1 b] at heq
    exact exact_order_pow_inj hord (Nat.mod_lt a hord.1) (Nat.mod_lt b hord.1) heq
  · intro hmod
    rw [npow_mod_eq mg hord.2.1 a, npow_mod_eq mg hord.2.1 b, hmod]

/-- Exact MOV / Frey-Ruck Reduction Soundness:
    If g = e(P, R) has exact order N and Q = [k]P with k < N, then e(Q, R) = g^k
    and k is uniquely determined mod N. -/
theorem mov_reduction_soundness {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (P R Q : G) (N k : Nat)
    (hord : HasExactOrder mg (e.eval P R) N)
    (hk : k < N) (hQ : Q = nsmul ag k P) :
    e.eval Q R = npow mg (e.eval P R) k ∧
    ∀ k' : Nat, k' < N -> npow mg (e.eval P R) k' = e.eval Q R -> k' = k := by
  have heval : e.eval Q R = npow mg (e.eval P R) k := by
    rw [hQ, pairing_nsmul_left]
  refine ⟨heval, ?_⟩
  intro k' hk' hmatch
  rw [heval] at hmatch
  exact exact_order_pow_inj hord hk' hk hmatch

/-- Exact MOV Reduction with Distortion Map phi (Control 1A, supersingular k = 2):
    If g = e(P, phi(P)) has exact order N and Q = [k]P, then e(P, phi(Q)) = g^k
    uniquely determines k < N. -/
theorem mov_distortion_soundness {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (phi : Endomorphism ag) (P Q : G) (N k : Nat)
    (hord : HasExactOrder mg (e.eval P (phi.fn P)) N)
    (hk : k < N) (hQ : Q = nsmul ag k P) :
    e.eval P (phi.fn Q) = npow mg (e.eval P (phi.fn P)) k ∧
    ∀ k' : Nat, k' < N -> npow mg (e.eval P (phi.fn P)) k' = e.eval P (phi.fn Q) -> k' = k := by
  have heval : e.eval P (phi.fn Q) = npow mg (e.eval P (phi.fn P)) k := by
    rw [hQ, endo_map_nsmul, pairing_nsmul_right]
  refine ⟨heval, ?_⟩
  intro k' hk' hmatch
  rw [heval] at hmatch
  exact exact_order_pow_inj hord hk' hk hmatch

/-- Total information collapse under pairing degeneracy: e(P, R) = 1 -> e([k1]P, R) = e([k2]P, R). -/
theorem mov_collapses_under_degeneracy {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : BilinearPairing ag mg) (P R : G) (hdeg : e.eval P R = mg.one) (k1 k2 : Nat) :
    e.eval (nsmul ag k1 P) R = e.eval (nsmul ag k2 P) R := by
  rw [pairing_nsmul_left, pairing_nsmul_left, hdeg, npow_one_base, npow_one_base]

/-- Bilinear non-degeneracy on P requires R not in <P> for an alternating pairing. -/
theorem nondegenerate_implies_outside_cyclic {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    (e : AlternatingPairing ag mg) (P R : G) (hnd : e.eval P R ≠ mg.one) :
    ∀ c : Nat, R ≠ nsmul ag c P := by
  intro c hR
  apply hnd
  rw [hR]
  exact alternating_self_nsmul e c P

/-! ## Section 5: Balasubramanian-Koblitz Embedding Degree & Extension-Field Lower Bounds -/

def IsEmbeddingDegree (p N k : Nat) : Prop :=
  0 < k ∧ p ^ k % N = 1 % N ∧ ∀ d : Nat, 0 < d -> d < k -> p ^ d % N ≠ 1 % N

theorem pow_mod_mul (p N a b : Nat) :
    (p ^ (a + b)) % N = ((p ^ a % N) * (p ^ b % N)) % N := by
  rw [Nat.pow_add, Nat.mul_mod]

theorem pow_mod_one_mul (p N a m : Nat) (ha : p ^ a % N = 1 % N) :
    p ^ (a * m) % N = 1 % N := by
  induction m with
  | zero => simp
  | succ q ih =>
    rw [Nat.mul_succ, pow_mod_mul, ih, ha, ← Nat.mul_mod, Nat.one_mul]

theorem pow_mod_reduce (p N k e : Nat) (hk : p ^ k % N = 1 % N) :
    p ^ e % N = p ^ (e % k) % N := by
  have hdiv : e = k * (e / k) + e % k := (Nat.div_add_mod e k).symm
  conv => lhs; rw [hdiv]
  rw [pow_mod_mul, pow_mod_one_mul p N k (e / k) hk, ← Nat.mul_mod, Nat.one_mul]

/-- Order divisibility: if k = ord_N(p) and p^m = 1 (mod N), then k | m. -/
theorem embedding_degree_dvd {p N k m : Nat}
    (hk : IsEmbeddingDegree p N k) (hm : p ^ m % N = 1 % N) : k ∣ m := by
  by_cases hrem : m % k = 0
  · exact Nat.dvd_of_mod_eq_zero hrem
  · exfalso
    have hlt : m % k < k := Nat.mod_lt m hk.1
    have hpos : 0 < m % k := Nat.pos_of_ne_zero hrem
    have hmod : p ^ (m % k) % N = 1 % N := by
      rw [← pow_mod_reduce p N k m hk.2.1]
      exact hm
    exact hk.2.2 (m % k) hpos hlt hmod

/-- If N does not divide p - 1 (i.e. p != 1 mod N), then k = ord_N(p) >= 2. -/
theorem embedding_degree_ge_two {p N k : Nat}
    (hk : IsEmbeddingDegree p N k) (h1 : p % N ≠ 1 % N) : 2 ≤ k := by
  have hne1 : k ≠ 1 := by
    intro heq
    have h := hk.2.1
    rw [heq, Nat.pow_one] at h
    exact h1 h
  have hpos := hk.1
  omega

/-- Supersingular trace-zero curves with N | (p + 1) and N >= 3 have exact embedding degree k = 2. -/
theorem supersingular_k_eq_two {p N : Nat} (hN3 : 3 ≤ N) (hdiv : N ∣ p + 1) :
    IsEmbeddingDegree p N 2 := by
  rcases hdiv with ⟨q, hq⟩
  have h1mod : 1 % N = 1 := Nat.mod_eq_of_lt (by omega)
  have h2mod : 2 % N = 2 := Nat.mod_eq_of_lt (by omega)
  have hmodp1 : (p + 1) % N = 0 := by
    rw [hq]
    exact Nat.mul_mod_right N q
  have hp1 : p % N ≠ 1 % N := by
    intro h
    rw [h1mod] at h
    have h2 : (p + 1) % N = (p % N + 1 % N) % N := Nat.add_mod p 1 N
    rw [hmodp1, h, h1mod] at h2
    have : (1 + 1) % N = 2 := h2mod
    omega
  have hp_pos : 1 ≤ p := by
    cases p with
    | zero =>
      have : N ∣ 1 := ⟨q, hq⟩
      have hle : N ≤ 1 := Nat.le_of_dvd (by omega) this
      omega
    | succ _ => omega
  have hp2 : p ^ 2 % N = 1 % N := by
    have hdiff : p ^ 2 - 1 = (p + 1) * (p - 1) := by
      cases p with
      | zero => omega
      | succ m =>
        have hsq : (m + 1) ^ 2 = (m + 1) * (m + 1) := Nat.pow_two (m + 1)
        rw [hsq]
        simp only [Nat.succ_sub_one]
        have hL : (m + 1) * (m + 1) = m * m + 2 * m + 1 := by
          rw [Nat.add_mul, Nat.mul_add, Nat.mul_one, Nat.one_mul]
          omega
        have hR : (m + 1 + 1) * m = m * m + 2 * m := by
          rw [Nat.add_mul, Nat.add_mul, Nat.one_mul]
          omega
        rw [hL, hR]
        omega
    have hfac : N ∣ p ^ 2 - 1 := by
      rw [hdiff, hq, Nat.mul_assoc]
      exact Nat.dvd_mul_right N (q * (p - 1))
    rcases hfac with ⟨m, hm⟩
    have hp2_ge1 : 1 ≤ p ^ 2 := by
      have : 1 * 1 ≤ p * p := Nat.mul_le_mul hp_pos hp_pos
      rw [Nat.pow_two]
      omega
    have hrew : p ^ 2 = N * m + 1 := by omega
    rw [hrew, Nat.add_mod, Nat.mul_mod_right, Nat.zero_add, Nat.mod_mod]
  refine ⟨by omega, hp2, ?_⟩
  intro d hd1 hd2
  have hd_eq : d = 1 := by omega
  rw [hd_eq, Nat.pow_one]
  exact hp1

/-- Embedding degree k = ord_N(p) is unique. -/
theorem embedding_degree_unique {p N k1 k2 : Nat}
    (h1 : IsEmbeddingDegree p N k1) (h2 : IsEmbeddingDegree p N k2) : k1 = k2 := by
  have hd1 : k1 ∣ k2 := embedding_degree_dvd h1 h2.2.1
  have hd2 : k2 ∣ k1 := embedding_degree_dvd h2 h1.2.1
  exact Nat.dvd_antisymm hd1 hd2

/-- Final exponentiation annihilates all base-field F_p^* factors whenever k >= 2 and N | (p^k - 1)/(p - 1). -/
theorem final_exp_kills_base_field {M : Type} {mg : MulGroupLike M}
    {a : M} {p k N Q : Nat}
    (hfp : npow mg a (p - 1) = mg.one)
    (hdiv : Q = (p - 1) * ((p ^ k - 1) / (N * (p - 1)))) :
    npow mg a Q = mg.one := by
  rw [hdiv, npow_mul_exp, hfp, npow_one_base]

/-- Exact extension-field cardinality scaling: (2^b)^k = 2^(k * b). -/
theorem ext_field_card_pow (b k : Nat) : (2 ^ b) ^ k = 2 ^ (b * k) :=
  (Nat.pow_mul 2 b k).symm

/-- Bit-length of an F_{p^k} element is linear in k: k >= 1 and b >= 1 -> k * b >= k. -/
theorem ext_field_bits_ge_k {k b : Nat} (hb : 1 ≤ b) : k ≤ k * b :=
  Nat.le_mul_of_pos_right k hb

/-- Balasubramanian-Koblitz linear embedding-degree lower bound on F_{p^k} bit-length:
    if k * c >= N (i.e. k >= N / c), then the single-element bit-length B_ext = k * b
    satisfies c * B_ext >= N * b (Omega(N log p) bits per field element!). -/
theorem bk_linear_k_representation_lower_bound {k c N b : Nat}
    (hk : N ≤ k * c) : N * b ≤ c * (k * b) := by
  calc
    N * b ≤ (k * c) * b := Nat.mul_le_mul_right b hk
    _ = c * (k * b) := by rw [Nat.mul_comm k c, Nat.mul_assoc]

/-- Helper: (c * c) * (A * N) = A * c * c * N. -/
theorem mul_sq_reorder_left (c A N : Nat) : (c * c) * (A * N) = A * c * c * N := by
  calc
    (c * c) * (A * N)
        = (A * N) * (c * c) := Nat.mul_comm _ _
    _ = A * (N * (c * c)) := Nat.mul_assoc _ _ _
    _ = A * ((c * c) * N) := by rw [Nat.mul_comm N (c * c)]
    _ = (A * (c * c)) * N := (Nat.mul_assoc _ _ _).symm
    _ = A * c * c * N := by rw [Nat.mul_assoc A c c]

/-- Helper: (c * c) * (x * x) = (x * c) * (x * c). -/
theorem mul_sq_reorder_right (c x : Nat) : (c * c) * (x * x) = (x * c) * (x * c) := by
  calc
    (c * c) * (x * x)
        = c * (c * (x * x)) := Nat.mul_assoc _ _ _
    _ = c * ((c * x) * x) := by rw [← Nat.mul_assoc c x x]
    _ = c * ((x * c) * x) := by rw [Nat.mul_comm c x]
    _ = (c * (x * c)) * x := (Nat.mul_assoc _ _ _).symm
    _ = ((x * c) * c) * x := by rw [Nat.mul_comm c (x * c)]
    _ = (x * c) * (c * x) := Nat.mul_assoc _ _ _
    _ = (x * c) * (x * c) := by rw [Nat.mul_comm c x]

/-- Comparison against O(sqrt(N)) Pollard rho:
    if k * c >= N, b >= 1, and N >= 4 * c^2, then even writing down ONE element of F_{p^k}
    takes k * b bits with (k * b)^2 >= 4 * N (i.e. k * b >= 2 * sqrt(N))! -/
theorem bk_representation_exceeds_twice_sqrt {k c N b : Nat}
    (hc : 0 < c) (hb : 1 ≤ b) (hk : N ≤ k * c) (hN : 4 * c * c ≤ N) :
    4 * N ≤ (k * b) * (k * b) := by
  have h1 : N ≤ k * b * c :=
    Nat.le_trans hk (Nat.mul_le_mul_right c (Nat.le_mul_of_pos_right k hb))
  have h2 : 4 * c * c * N ≤ N * N := Nat.mul_le_mul_right N hN
  have h3 : N * N ≤ (k * b * c) * (k * b * c) := Nat.mul_le_mul h1 h1
  have h4 : 4 * c * c * N ≤ (k * b * c) * (k * b * c) := Nat.le_trans h2 h3
  have h5 : (c * c) * (4 * N) ≤ (c * c) * ((k * b) * (k * b)) := by
    rw [mul_sq_reorder_left c 4 N, mul_sq_reorder_right c (k * b)]
    exact h4
  exact Nat.le_of_mul_le_mul_left h5 (Nat.mul_pos hc hc)

/-- Asymptotic separation: for any factor M, once N >= M^2 * c^2, a single F_{p^k}
    element representation (k * b bits) exceeds M * sqrt(N) in bit-length alone! -/
theorem bk_representation_exceeds_arbitrary_multiple_sqrt {k c N b M : Nat}
    (hc : 0 < c) (hb : 1 ≤ b) (hk : N ≤ k * c) (hN : M * M * c * c ≤ N) :
    M * M * N ≤ (k * b) * (k * b) := by
  have h1 : N ≤ k * b * c :=
    Nat.le_trans hk (Nat.mul_le_mul_right c (Nat.le_mul_of_pos_right k hb))
  have h2 : M * M * c * c * N ≤ N * N := Nat.mul_le_mul_right N hN
  have h3 : N * N ≤ (k * b * c) * (k * b * c) := Nat.mul_le_mul h1 h1
  have h4 : M * M * c * c * N ≤ (k * b * c) * (k * b * c) := Nat.le_trans h2 h3
  have h5 : (c * c) * (M * M * N) ≤ (c * c) * ((k * b) * (k * b)) := by
    rw [mul_sq_reorder_left c (M * M) N, mul_sq_reorder_right c (k * b)]
    exact h4
  exact Nat.le_of_mul_le_mul_left h5 (Nat.mul_pos hc hc)

/-- Strict quadratic-vs-linear cost gap: when k >= N / 2 and b >= 2, k * b >= N (exponential in log N). -/
theorem bk_half_order_forces_linear_N_bits {k N b : Nat}
    (hk : N ≤ 2 * k) (hb : 2 ≤ b) : N ≤ k * b := by
  calc
    N ≤ 2 * k := hk
    _ = k * 2 := Nat.mul_comm 2 k
    _ ≤ k * b := Nat.mul_le_mul_left k hb

/-- Primitive-root case k = N - 1: single element of F_{p^k} requires (N - 1) * b bits. -/
theorem bk_primitive_root_bits {N b : Nat} : (N - 1) * b + b = N * b ∨ N = 0 := by
  cases N with
  | zero => exact Or.inr rfl
  | succ m =>
    left
    simp only [Nat.succ_sub_one]
    rw [Nat.succ_mul]

/-- Subexponential L_{p^k}(1/3) exponent scaling: for k >= c_0 * N, the input bit-length
    L = k * b satisfies L >= c_0 * N * b, so L^(1/3) dominates (log N) exponentially. -/
theorem bk_nfs_cube_root_lower_bound {k N b T : Nat}
    (hk : N ≤ k) (hb : 1 ≤ b) (hT : T * T * T ≤ N) :
    T * T * T ≤ k * b :=
  Nat.le_trans hT (Nat.le_trans hk (Nat.le_mul_of_pos_right k hb))

/-! ## Section 6: Truncated / Unexponentiated Miller Function & Rational Function Obstructions -/

def IsHomomorphism {G M : Type} (ag : AddGroupLike G) (mg : MulGroupLike M)
    (f : G -> M) : Prop :=
  ∀ x y : G, f (ag.add x y) = mg.mul (f x) (f y)

theorem hom_maps_zero_to_one {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} (hf : IsHomomorphism ag mg f) : f ag.zero = mg.one := by
  have h : mg.mul (f ag.zero) (f ag.zero) = f ag.zero := by
    rw [← hf ag.zero ag.zero, ag.zero_add]
  exact mul_eq_self_imp_one mg h

theorem hom_maps_nsmul_to_npow {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} (hf : IsHomomorphism ag mg f) (n : Nat) (x : G) :
    f (nsmul ag n x) = npow mg (f x) n := by
  induction n with
  | zero => exact hom_maps_zero_to_one hf
  | succ k ih =>
    rw [nsmul, hf, ih, npow]

/-- A single bilinearity failure witness refutes homomorphism property globally. -/
theorem single_mismatch_refutes_hom {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} {x y : G} (hneq : f (ag.add x y) ≠ mg.mul (f x) (f y)) :
    ¬ IsHomomorphism ag mg f := by
  intro hf
  exact hneq (hf x y)

/-- Any homomorphism from an N-torsion group into M maps into mu_N(M). -/
theorem hom_into_target_has_torsion_image {G M : Type} {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} (hf : IsHomomorphism ag mg f) {N : Nat} {x : G}
    (hx : nsmul ag N x = ag.zero) : npow mg (f x) N = mg.one := by
  rw [← hom_maps_nsmul_to_npow hf, hx, hom_maps_zero_to_one hf]

/-- Obstruction for F_p^*-valued homomorphisms when k > 1 (N does not divide p - 1):
    if gcd(N, p - 1) = 1 so every m in F_p^* with m^N = 1 is 1, then EVERY
    group homomorphism f : E(F_p)[N] -> F_p^* is identically 1! -/
theorem no_nontrivial_fp_homomorphism_when_k_gt_1 {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} (hf : IsHomomorphism ag mg f) {N : Nat}
    (hcoprime : ∀ m : M, npow mg m N = mg.one -> m = mg.one)
    {x : G} (hx : nsmul ag N x = ag.zero) :
    f x = mg.one :=
  hcoprime (f x) (hom_into_target_has_torsion_image hf hx)

/-- Contrapositive for truncated F_p-only Miller functions:
    if k > 1 (so mu_N(F_p^*) = {1}) and f_{m,P} takes ANY non-1 value on E(F_p)[N],
    then f_{m,P} CANNOT be a group homomorphism (bilinearity MUST fail)! -/
theorem nontrivial_fp_miller_cannot_be_homomorphism {G M : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M}
    {f : G -> M} {N : Nat}
    (hcoprime : ∀ m : M, npow mg m N = mg.one -> m = mg.one)
    {x : G} (hx : nsmul ag N x = ag.zero) (hval : f x ≠ mg.one) :
    ¬ IsHomomorphism ag mg f := by
  intro hf
  exact hval (no_nontrivial_fp_homomorphism_when_k_gt_1 hf hcoprime hx)

/-- Miller-smooth m = 2 factor-base AM-GM barrier: a factor base of size B generates
    at most B^2 unordered signed sums, so achieving single-target coverage needs B^2 >= N
    and multi-trial total work B + T with T * B^2 >= N still forces B + T >= 2 * sqrt(N)?
    Specifically, for balanced factor-base sampling + search (B * M >= N), B + M >= 2 * sqrt(N). -/
theorem am_gm_factor_base_barrier (B M : Nat) : 4 * (B * M) ≤ (B + M) * (B + M) := by
  have h : (B + M) * (B + M) = B * B + 2 * (B * M) + M * M := by
    rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm M B]
    omega
  rw [h]
  by_cases hle : B ≤ M
  · have hd : M = B + (M - B) := (Nat.add_sub_of_le hle).symm
    rw [hd]
    have hexp : (B + (M - B)) * (B + (M - B)) = B * B + 2 * (B * (M - B)) + (M - B) * (M - B) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (M - B) B]
      omega
    have hmul : B * (B + (M - B)) = B * B + B * (M - B) := Nat.mul_add B B (M - B)
    rw [hexp, hmul]
    omega
  · have hlt : M ≤ B := Nat.le_of_not_le hle
    have hd : B = M + (B - M) := (Nat.add_sub_of_le hlt).symm
    rw [hd]
    have hexp : (M + (B - M)) * (M + (B - M)) = M * M + 2 * (M * (B - M)) + (B - M) * (B - M) := by
      rw [Nat.add_mul, Nat.mul_add, Nat.mul_add, Nat.mul_comm (B - M) M]
      omega
    have hmul : (M + (B - M)) * M = M * M + (B - M) * M := Nat.add_mul M (B - M) M
    rw [hexp, hmul, Nat.mul_comm (B - M) M]
    omega

theorem miller_fb_sqrt_lower_bound {B M N s : Nat}
    (hs : s * s ≤ N) (hcov : N ≤ B * M) : 2 * s ≤ B + M := by
  have h1 : (2 * s) * (2 * s) ≤ (B + M) * (B + M) := by
    calc
      (2 * s) * (2 * s) = 4 * (s * s) := by
        rw [Nat.mul_assoc 2 s, ← Nat.mul_assoc s 2 s, Nat.mul_comm s 2,
          Nat.mul_assoc 2 s s, ← Nat.mul_assoc 2 2 (s * s)]
      _ ≤ 4 * N := Nat.mul_le_mul_left 4 hs
      _ ≤ 4 * (B * M) := Nat.mul_le_mul_left 4 hcov
      _ ≤ (B + M) * (B + M) := am_gm_factor_base_barrier B M
  rcases Nat.lt_or_ge (B + M) (2 * s) with hlt | hge
  · exfalso
    have hsq : (B + M) * (B + M) < (2 * s) * (2 * s) := Nat.mul_lt_mul_of_lt_of_lt hlt hlt
    omega
  · exact hge

/-- Rejection sampling overhead: if fraction 1/d passes Miller-smoothness filter L = p/d,
    sampling B smooth elements requires d * B evaluations, strictly inflating cost by factor d. -/
theorem miller_smooth_sampling_overhead {B d : Nat} (hd : 1 ≤ d) : B ≤ d * B :=
  Nat.le_mul_of_pos_left B hd

theorem miller_smooth_strict_overhead {B d : Nat} (hB : 0 < B) (hd : 2 ≤ d) : B < d * B := by
  have h1 : 1 * B < d * B := Nat.mul_lt_mul_of_pos_right (by omega) hB
  rw [Nat.one_mul] at h1
  exact h1

/-! ## Section 7: Concrete Prime-Order Modular Arithmetic Witness (k > 1 Coprime Kernel) -/

theorem coprime_pow_eq_one_imp_one {M : Type} {mg : MulGroupLike M}
    {m : M} {N P1 u v : Nat}
    (hN : npow mg m N = mg.one)
    (hP1 : npow mg m P1 = mg.one)
    (hbez : u * N = v * P1 + 1) :
    m = mg.one := by
  have h1 : npow mg m (u * N) = mg.one := by
    rw [Nat.mul_comm, npow_mul_exp, hN, npow_one_base]
  have h2 : npow mg m (v * P1 + 1) = m := by
    rw [npow_add_exp, Nat.mul_comm, npow_mul_exp, hP1, npow_one_base, mg.one_mul, npow_one_exp]
  rw [hbez] at h1
  rw [← h2, h1]

/-- Complete Synthesis Theorem: On any ordinary prime-order curve with commutative End(E),
    cyclic E(F_p)[N] = <P>, embedding degree k >= 2 (coprime to p - 1), and linear k >= N / c:
    (1) Every endomorphism psi annihilates every alternating self-pairing e(P, psi(P)) = 1;
    (2) Every F_p^*-valued non-constant map (such as truncated f_{m,P}) fails to be a homomorphism;
    (3) Any genuine extension-field element in F_{p^k} requires Omega(N log p) bits. -/
theorem wave60d_complete_obstruction_synthesis {G M Fp : Type}
    {ag : AddGroupLike G} {mg : MulGroupLike M} {mfg : MulGroupLike Fp}
    (e : AlternatingPairing ag mg) (frob : Endomorphism ag) (N : Nat) (P : G)
    (hEndComm : ∀ phi1 phi2 : Endomorphism ag, Commutes phi1 phi2)
    (hP : IsRationalTorsion frob N P)
    (hcyc : ∀ y : G, IsRationalTorsion frob N y -> ∃ lam : Nat, y = nsmul ag lam P)
    (f : G -> Fp)
    (hcoprime : ∀ m : Fp, npow mfg m N = mfg.one -> m = mfg.one)
    (hfval : f P ≠ mfg.one)
    {k c b : Nat} (hk : N ≤ k * c) :
    (∀ psi : Endomorphism ag, e.eval P (psi.fn P) = mg.one) ∧
    (¬ IsHomomorphism ag mfg f) ∧
    (N * b ≤ c * (k * b)) :=
  ⟨fun psi => commutative_end_ring_no_distortion e frob N P hEndComm hP hcyc psi,
   nontrivial_fp_miller_cannot_be_homomorphism hcoprime hP.2 hfval,
   bk_linear_k_representation_lower_bound hk⟩

end PrimePairingDistortionVerheulBk
