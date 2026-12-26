/-!
# Wave 66C: Prime-Field `E(F_p)` Same-Field Higher-Genus (`g >= 2`) Covers & Prym Embeddings
## Machine-Checked Proof of the `2 - 2/g >= 1 > 1/2` Dimension-Blowup Paradox

Zero-dependency core Lean 4 (`v4.34.1`) formalization proving:
1. Exact Same-Field Higher-Genus Paradox (`g >= 2`):
   - `e_IC(g) = 2 - 2/g < g/2 = e_rho(Jac, g)` iff `(g - 2)^2 > 0` (holds for all `g >= 3`),
   - YET `e_IC(g) >= 1 > 1/2 = e_rho(E)` for EVERY `g >= 2` (monotonically increasing in `[1, 2)`),
   - So transferring `E(F_p)` into `Jac(C_g)(F_p)` over the SAME prime field `F_p` strictly worsens
     asymptotic complexity by at least `p^{1/2}` (`g = 2`), `p^{5/6}` (`g = 3`), and up to `p^{3/2}`.
2. GTTD Double-Large-Prime Relation-vs-LA Balance (exact 2- and 3-variable AM-GM lower bounds),
   Plain Gaudry Comparison (`2 - 2/g < 2g/(g+1)`), and Smoothness Dimension Blowup (`rho^g / g!`).
3. Abstract Abelian Group Pullback Homomorphisms (`pi^*`), Injectivity on Prime-Order Subgroups,
   Exact DLP Transfer Equivalence, Prym Kernel Cancellation mod `N`, and the Bielliptic
   Pure-Pullback Disjoint-Fiber Tautology Obstruction.
4. Extension-Field Weil Descent (`E(F_{q^n})` over `F_q`) Dichotomy:
   `e_WD(g, n) < 1/2 <-> 4*(g - 1) < g * n`, showing constructive sub-rho witnesses for `n >= 3`
   while proving impossibility for prime fields (`n = 1`) and quadratic extensions (`n = 2`).

Standard axioms only (`propext`, `Quot.sound` at most); zero `sorry`, zero custom axioms.
-/

namespace SameFieldHigherGenusPrym

-- ============================================================================
-- Section 0: Core Integer Helpers
-- ============================================================================

theorem int_sq_nonneg (x : Int) : 0 ≤ x * x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hneg : x ≤ 0 := by omega
    have hpos : 0 ≤ -x := by omega
    have hmul : 0 ≤ (-x) * (-x) := Int.mul_nonneg hpos hpos
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [heq] at hmul
    exact hmul

theorem int_sq_pos_of_ne_zero {x : Int} (h : x ≠ 0) : 0 < x * x := by
  by_cases hp : 0 < x
  · exact Int.mul_pos hp hp
  · have hpos : 0 < -x := by omega
    have hmul : 0 < (-x) * (-x) := Int.mul_pos hpos hpos
    have heq : (-x) * (-x) = x * x := Int.neg_mul_neg x x
    rw [heq] at hmul
    exact hmul

-- ============================================================================
-- Section 1: Exact Nonnegative Rational Exponents (Zero External Dependencies)
-- ============================================================================

structure RatFrac where
  num : Nat
  den : Nat
  den_pos : 0 < den

namespace RatFrac

def le (x y : RatFrac) : Prop := x.num * y.den ≤ y.num * x.den
def lt (x y : RatFrac) : Prop := x.num * y.den < y.num * x.den
def equiv (x y : RatFrac) : Prop := x.num * y.den = y.num * x.den

def ofNat (n : Nat) : RatFrac := ⟨n, 1, Nat.zero_lt_one⟩
def half : RatFrac := ⟨1, 2, by omega⟩
def one : RatFrac := ofNat 1
def two : RatFrac := ofNat 2

def add (x y : RatFrac) : RatFrac :=
  ⟨x.num * y.den + y.num * x.den, x.den * y.den, Nat.mul_pos x.den_pos y.den_pos⟩

def mul (x y : RatFrac) : RatFrac :=
  ⟨x.num * y.num, x.den * y.den, Nat.mul_pos x.den_pos y.den_pos⟩

theorem le_refl (x : RatFrac) : le x x := Nat.le_refl _

theorem le_of_lt {x y : RatFrac} (h : lt x y) : le x y := Nat.le_of_lt h

theorem equiv_refl (x : RatFrac) : equiv x x := rfl

theorem equiv_symm {x y : RatFrac} (h : equiv x y) : equiv y x := h.symm

theorem le_of_equiv {x y : RatFrac} (h : equiv x y) : le x y := Nat.le_of_eq h

theorem le_trans {x y z : RatFrac} (hxy : le x y) (hyz : le y z) : le x z := by
  unfold le at *
  have h1 : x.num * y.den * z.den ≤ y.num * x.den * z.den := Nat.mul_le_mul_right z.den hxy
  have h2 : y.num * z.den * x.den ≤ z.num * y.den * x.den := Nat.mul_le_mul_right x.den hyz
  have h3 : y.num * x.den * z.den = y.num * z.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den z.den, ← Nat.mul_assoc]
  have h4 : x.num * z.den * y.den = x.num * y.den * z.den := by
    rw [Nat.mul_assoc, Nat.mul_comm z.den y.den, ← Nat.mul_assoc]
  have h5 : z.num * x.den * y.den = z.num * y.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den y.den, ← Nat.mul_assoc]
  have h6 : x.num * z.den * y.den ≤ z.num * x.den * y.den := by
    rw [h4, h5]
    exact Nat.le_trans h1 (h3 ▸ h2)
  exact Nat.le_of_mul_le_mul_right h6 y.den_pos

theorem lt_of_le_of_lt {x y z : RatFrac} (hxy : le x y) (hyz : lt y z) : lt x z := by
  unfold le lt at *
  have h1 : x.num * y.den * z.den ≤ y.num * x.den * z.den := Nat.mul_le_mul_right z.den hxy
  have h2 : y.num * z.den * x.den < z.num * y.den * x.den := Nat.mul_lt_mul_of_pos_right hyz x.den_pos
  have h3 : y.num * x.den * z.den = y.num * z.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den z.den, ← Nat.mul_assoc]
  have h4 : x.num * z.den * y.den = x.num * y.den * z.den := by
    rw [Nat.mul_assoc, Nat.mul_comm z.den y.den, ← Nat.mul_assoc]
  have h5 : z.num * x.den * y.den = z.num * y.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den y.den, ← Nat.mul_assoc]
  have h6 : x.num * z.den * y.den < z.num * x.den * y.den := by
    rw [h4, h5]
    exact Nat.lt_of_le_of_lt h1 (h3 ▸ h2)
  exact Nat.lt_of_mul_lt_mul_right h6

theorem lt_of_lt_of_le {x y z : RatFrac} (hxy : lt x y) (hyz : le y z) : lt x z := by
  unfold le lt at *
  have h1 : x.num * y.den * z.den < y.num * x.den * z.den := Nat.mul_lt_mul_of_pos_right hxy z.den_pos
  have h2 : y.num * z.den * x.den ≤ z.num * y.den * x.den := Nat.mul_le_mul_right x.den hyz
  have h3 : y.num * x.den * z.den = y.num * z.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den z.den, ← Nat.mul_assoc]
  have h4 : x.num * z.den * y.den = x.num * y.den * z.den := by
    rw [Nat.mul_assoc, Nat.mul_comm z.den y.den, ← Nat.mul_assoc]
  have h5 : z.num * x.den * y.den = z.num * y.den * x.den := by
    rw [Nat.mul_assoc, Nat.mul_comm x.den y.den, ← Nat.mul_assoc]
  have h6 : x.num * z.den * y.den < z.num * x.den * y.den := by
    rw [h4, h5]
    exact Nat.lt_of_lt_of_le h1 (h3 ▸ h2)
  exact Nat.lt_of_mul_lt_mul_right h6

theorem lt_trans {x y z : RatFrac} (hxy : lt x y) (hyz : lt y z) : lt x z :=
  lt_of_lt_of_le hxy (le_of_lt hyz)

theorem lt_irrefl (x : RatFrac) : ¬ lt x x := Nat.lt_irrefl _

theorem not_lt_of_le {x y : RatFrac} (h : le x y) : ¬ lt y x := by
  unfold le lt at *
  omega

theorem half_lt_one : lt half one := by
  unfold lt half one ofNat
  simp only
  omega

theorem one_lt_two : lt one two := by
  unfold lt one two ofNat
  simp only
  omega

theorem two_mul_half_equiv_one : equiv (mul two half) one := by
  unfold equiv mul two half one ofNat
  simp only

theorem mul_le_mul {a b c d : RatFrac} (hab : le a b) (hcd : le c d) :
    le (mul a c) (mul b d) := by
  unfold le mul at *
  simp only
  have h1 : a.num * b.den * (c.num * d.den) ≤ b.num * a.den * (d.num * c.den) :=
    Nat.mul_le_mul hab hcd
  have hl : a.num * c.num * (b.den * d.den) = a.num * b.den * (c.num * d.den) := by
    calc a.num * c.num * (b.den * d.den)
        = a.num * (c.num * b.den) * d.den := by rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]
      _ = a.num * (b.den * c.num) * d.den := by rw [Nat.mul_comm c.num b.den]
      _ = a.num * b.den * (c.num * d.den) := by rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]
  have hr : b.num * d.num * (a.den * c.den) = b.num * a.den * (d.num * c.den) := by
    calc b.num * d.num * (a.den * c.den)
        = b.num * (d.num * a.den) * c.den := by rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]
      _ = b.num * (a.den * d.num) * c.den := by rw [Nat.mul_comm d.num a.den]
      _ = b.num * a.den * (d.num * c.den) := by rw [Nat.mul_assoc, Nat.mul_assoc, Nat.mul_assoc]
  rw [hl, hr]
  exact h1

theorem mul_le_left_of_le_one {x y : RatFrac} (hy : le y one) : le (mul x y) x := by
  unfold le mul one ofNat at *
  simp only at *
  have h1 : y.num ≤ y.den := by omega
  have h2 : x.num * y.num * x.den ≤ x.num * y.den * x.den :=
    Nat.mul_le_mul_right x.den (Nat.mul_le_mul_left x.num h1)
  have h3 : x.num * y.den * x.den = x.num * (x.den * y.den) := by
    rw [Nat.mul_assoc, Nat.mul_comm y.den x.den]
  rw [h3] at h2
  exact h2

end RatFrac

-- ============================================================================
-- Section 2: Exact Complexity Exponents & The Same-Field Higher-Genus Paradox
-- ============================================================================

/-- GTTD index-calculus exponent in p for genus g >= 1: e_IC(g) = (2g - 2) / g = 2 - 2/g. -/
def eIC (g : Nat) (hg : 0 < g) : RatFrac := ⟨2 * g - 2, g, hg⟩

/-- Jac(C_g)(F_p) Pollard rho exponent in p: e_rho(Jac, g) = g / 2 (since |Jac| ~ p^g). -/
def eRhoJac (g : Nat) : RatFrac := ⟨g, 2, by omega⟩

/-- Direct E(F_p) Pollard rho exponent in p: e_rho(E) = 1 / 2. -/
def eRhoE : RatFrac := RatFrac.half

/-- Plain Gaudry (2000, no large prime) sparse-LA exponent in p: 2g / (g + 1). -/
def ePlainGaudry (g : Nat) : RatFrac := ⟨2 * g, g + 1, Nat.succ_pos g⟩

/-- Theriault single-large-prime (1LP) g = 3 exponent in p: 10 / 7. -/
def eTheriault1LP_g3 : RatFrac := ⟨10, 7, by omega⟩

/-- GTTD exponent normalized by |Jac(C_g)| ~ p^g: (2g - 2) / g^2. -/
def eIC_in_Jac (g : Nat) (hg : 0 < g) : RatFrac :=
  ⟨2 * g - 2, g * g, Nat.mul_pos hg hg⟩

/-- Exact algebraic characterization: 2 - 2/g < g/2 iff (g - 2)^2 > 0 (for g >= 1). -/
theorem ic_lt_rho_jac_iff_sq_pos (g : Nat) (hg : 0 < g) :
    RatFrac.lt (eIC g hg) (eRhoJac g) ↔ 0 < ((g : Int) - 2) * ((g : Int) - 2) := by
  unfold RatFrac.lt eIC eRhoJac
  simp only
  constructor
  · intro h
    have hi : ((g : Int) - 2) * ((g : Int) - 2) = (g : Int) * (g : Int) - 4 * (g : Int) + 4 := by
      rw [Int.sub_mul, Int.mul_sub, Int.mul_sub]
      omega
    have hnat : 4 * g - 4 < g * g := by omega
    have hcast : ((g * g : Nat) : Int) = (g : Int) * (g : Int) := Int.natCast_mul g g
    omega
  · intro h
    have hne : g ≠ 2 := by
      intro heq
      subst heq
      omega
    have hcases : g = 1 ∨ g ≥ 3 := by omega
    rcases hcases with rfl | h3
    · omega
    · have hpos : (g - 2) * (g - 2) ≥ 1 := Nat.mul_pos (by omega) (by omega)
      have hsq : g * g = (g - 2) * (g - 2) + 4 * g - 4 := by
        have h2 : g = (g - 2) + 2 := by omega
        calc g * g = ((g - 2) + 2) * ((g - 2) + 2) := by rw [← h2]
          _ = (g - 2) * (g - 2) + 4 * (g - 2) + 4 := by
            rw [Nat.add_mul, Nat.mul_add, Nat.mul_add]
            omega
          _ = (g - 2) * (g - 2) + 4 * g - 4 := by omega
      omega

/-- Paradox Part 1: For every genus g >= 3, GTTD IC strictly beats Jac(C_g) Pollard rho. -/
theorem paradox_ic_beats_jac_rho (g : Nat) (hg : 3 ≤ g) :
    RatFrac.lt (eIC g (by omega)) (eRhoJac g) := by
  rw [ic_lt_rho_jac_iff_sq_pos]
  have h1 : (0 : Int) < (g : Int) - 2 := by omega
  exact Int.mul_pos h1 h1

/-- At g = 2, GTTD IC matches Jac(C_2) Pollard rho exactly (both equal 1). -/
theorem g2_ic_equiv_jac_rho :
    RatFrac.equiv (eIC 2 (by omega)) (eRhoJac 2) := by
  unfold RatFrac.equiv eIC eRhoJac
  simp only

/-- At g = 2, e_IC(2) = 1 exactly. -/
theorem g2_ic_equiv_one :
    RatFrac.equiv (eIC 2 (by omega)) RatFrac.one := by
  unfold RatFrac.equiv eIC RatFrac.one RatFrac.ofNat
  simp only

/-- At g = 3, e_IC(3) = 4/3 exactly. -/
theorem g3_ic_equiv_four_thirds :
    RatFrac.equiv (eIC 3 (by omega)) ⟨4, 3, by omega⟩ := by
  unfold RatFrac.equiv eIC
  simp only

/-- At g = 3, e_rho(Jac, 3) = 3/2 exactly. -/
theorem g3_rho_jac_equiv_three_halves :
    RatFrac.equiv (eRhoJac 3) ⟨3, 2, by omega⟩ := by
  unfold RatFrac.equiv eRhoJac
  simp only

/-- At g = 3, GTTD 2LP (4/3) < Theriault 1LP (10/7) < Jac(C_3) Pollard rho (3/2). -/
theorem g3_hierarchy_2lp_1lp_rho :
    RatFrac.lt (eIC 3 (by omega)) eTheriault1LP_g3 ∧
    RatFrac.lt eTheriault1LP_g3 (eRhoJac 3) := by
  unfold RatFrac.lt eIC eTheriault1LP_g3 eRhoJac
  simp only
  omega

/-- At g = 3, normalized in |Jac| ~ p^3, e_IC = 4/9 < 1/2 = e_rho(Jac). -/
theorem g3_ic_in_jac_lt_half :
    RatFrac.lt (eIC_in_Jac 3 (by omega)) RatFrac.half := by
  unfold RatFrac.lt eIC_in_Jac RatFrac.half
  simp only
  omega

/-- At g = 2, normalized in |Jac| ~ p^2, e_IC = 1/2 (equals Jac rho). -/
theorem g2_ic_in_jac_equiv_half :
    RatFrac.equiv (eIC_in_Jac 2 (by omega)) RatFrac.half := by
  unfold RatFrac.equiv eIC_in_Jac RatFrac.half
  simp only

/-- For EVERY g >= 3, normalized in |Jac| ~ p^g, e_IC_in_Jac(g) < 1/2. -/
theorem ic_in_jac_lt_half_of_g_ge_3 (g : Nat) (hg : 3 ≤ g) :
    RatFrac.lt (eIC_in_Jac g (by omega)) RatFrac.half := by
  unfold RatFrac.lt eIC_in_Jac RatFrac.half
  simp only
  have h := paradox_ic_beats_jac_rho g hg
  unfold RatFrac.lt eIC eRhoJac at h
  simp only at h
  omega

/-- Paradox Part 2: For EVERY genus g >= 2, e_IC(g) >= 1. -/
theorem paradox_ic_ge_one (g : Nat) (hg : 2 ≤ g) :
    RatFrac.le RatFrac.one (eIC g (by omega)) := by
  unfold RatFrac.le RatFrac.one RatFrac.ofNat eIC
  simp only
  omega

/-- Paradox Part 3: For EVERY genus g >= 2, e_IC(g) is STRICTLY greater than e_rho(E) = 1/2. -/
theorem paradox_ic_strictly_worse_than_ec_rho (g : Nat) (hg : 2 ≤ g) :
    RatFrac.lt eRhoE (eIC g (by omega)) :=
  RatFrac.lt_of_lt_of_le RatFrac.half_lt_one (paradox_ic_ge_one g hg)

/-- Even stronger: For EVERY g >= 2, e_IC(g) >= 2 * e_rho(E) (at least double the exponent). -/
theorem paradox_ic_ge_twice_ec_rho (g : Nat) (hg : 2 ≤ g) :
    RatFrac.le (RatFrac.mul RatFrac.two eRhoE) (eIC g (by omega)) := by
  unfold RatFrac.le RatFrac.mul RatFrac.two RatFrac.ofNat eRhoE RatFrac.half eIC
  simp only
  omega

/-- For every g >= 1, e_IC(g) < 2 strictly. -/
theorem paradox_ic_lt_two (g : Nat) (hg : 0 < g) :
    RatFrac.lt (eIC g hg) RatFrac.two := by
  unfold RatFrac.lt eIC RatFrac.two RatFrac.ofNat
  simp only
  omega

/-- Monotonicity: e_IC(g) is strictly increasing with genus g >= 1. -/
theorem paradox_ic_strictly_increasing (g1 g2 : Nat) (h1 : 0 < g1) (h12 : g1 < g2) :
    RatFrac.lt (eIC g1 h1) (eIC g2 (by omega)) := by
  unfold RatFrac.lt eIC
  simp only
  have ha : (2 * g1 - 2) * g2 = 2 * g1 * g2 - 2 * g2 := by rw [Nat.sub_mul]
  have hb : (2 * g2 - 2) * g1 = 2 * g1 * g2 - 2 * g1 := by
    rw [Nat.sub_mul]
    have hc : 2 * g2 * g1 = 2 * g1 * g2 := by
      rw [Nat.mul_assoc, Nat.mul_comm g2 g1, ← Nat.mul_assoc]
    rw [hc]
  have hle : 2 * g2 ≤ 2 * g1 * g2 := by
    have : 2 * 1 * g2 ≤ 2 * g1 * g2 := Nat.mul_le_mul_right g2 (Nat.mul_le_mul_left 2 h1)
    omega
  omega

/-- For g = 2, the divergence gap e_IC(2) - 1/2 is exactly 1/2. -/
theorem paradox_g2_divergence_exact_half :
    RatFrac.equiv (RatFrac.add eRhoE RatFrac.half) (eIC 2 (by omega)) := by
  unfold RatFrac.equiv RatFrac.add eRhoE RatFrac.half eIC
  simp only

/-- For g = 3, the divergence gap e_IC(3) - 1/2 is exactly 5/6. -/
theorem paradox_g3_divergence_exact_five_sixths :
    RatFrac.equiv (RatFrac.add eRhoE ⟨5, 6, by omega⟩) (eIC 3 (by omega)) := by
  unfold RatFrac.equiv RatFrac.add eRhoE RatFrac.half eIC
  simp only

/-- For g >= 3, the divergence gap e_IC(g) - 1/2 is at least 5/6. -/
theorem paradox_g_ge_3_divergence_at_least_five_sixths (g : Nat) (hg : 3 ≤ g) :
    RatFrac.le (RatFrac.add eRhoE ⟨5, 6, by omega⟩) (eIC g (by omega)) := by
  unfold RatFrac.le RatFrac.add eRhoE RatFrac.half eIC
  simp only
  omega

/-- For g >= 4, the divergence gap e_IC(g) - 1/2 is at least 1 (i.e., 3/2 <= e_IC(g)). -/
theorem paradox_g_ge_4_divergence_at_least_one (g : Nat) (hg : 4 ≤ g) :
    RatFrac.le (RatFrac.add eRhoE RatFrac.one) (eIC g (by omega)) := by
  unfold RatFrac.le RatFrac.add eRhoE RatFrac.half RatFrac.one RatFrac.ofNat eIC
  simp only
  omega

/-- No genus g >= 2 can ever make e_IC(g) <= e_rho(E). -/
theorem no_same_field_genus_beats_ec_rho (g : Nat) (hg : 2 ≤ g) :
    ¬ RatFrac.le (eIC g (by omega)) eRhoE := by
  intro hle
  exact RatFrac.not_lt_of_le hle (paradox_ic_strictly_worse_than_ec_rho g hg)

/-- Master Combined Same-Field Higher-Genus Paradox Theorem for all g >= 3:
    1/2 = e_rho(E) < 1 <= e_IC(g) < e_rho(Jac, g) AND e_IC(g) < 2. -/
theorem master_same_field_higher_genus_paradox (g : Nat) (hg : 3 ≤ g) :
    RatFrac.lt eRhoE (eIC g (by omega)) ∧
    RatFrac.le RatFrac.one (eIC g (by omega)) ∧
    RatFrac.lt (eIC g (by omega)) (eRhoJac g) ∧
    RatFrac.lt (eIC g (by omega)) RatFrac.two :=
  ⟨paradox_ic_strictly_worse_than_ec_rho g (by omega),
   paradox_ic_ge_one g (by omega),
   paradox_ic_beats_jac_rho g hg,
   paradox_ic_lt_two g (by omega)⟩

-- ============================================================================
-- Section 3: GTTD vs Plain Gaudry, AM-GM Relation-LA Balance & Smoothness Blowup
-- ============================================================================

/-- GTTD strictly beats plain no-LP Gaudry (2 - 2/g < 2g/(g+1)) for every g >= 1. -/
theorem gttd_strictly_beats_plain_gaudry (g : Nat) (hg : 0 < g) :
    RatFrac.lt (eIC g hg) (ePlainGaudry g) := by
  unfold RatFrac.lt eIC ePlainGaudry
  simp only
  have h1 : (2 * g - 2) * (g + 1) = 2 * g * g - 2 := by
    rw [Nat.sub_mul, Nat.mul_add, Nat.mul_one]
    have hle : 2 * g ≤ 2 * g * g := by
      have : 2 * g * 1 ≤ 2 * g * g := Nat.mul_le_mul_left (2 * g) hg
      omega
    omega
  have h2 : 2 * g * g ≥ 2 := by
    have : 1 ≤ g * g := Nat.mul_pos hg hg
    rw [Nat.mul_assoc]
    omega
  rw [h1]
  omega

/-- Plain Gaudry (no LP) equals Jac(C_3) Pollard rho at g = 3 (both equal 3/2!). -/
theorem plain_gaudry_g3_equals_jac_rho :
    RatFrac.equiv (ePlainGaudry 3) (eRhoJac 3) := by
  unfold RatFrac.equiv ePlainGaudry eRhoJac
  simp only

/-- Plain Gaudry is strictly WORSE than Jac(C_2) Pollard rho at g = 2 (4/3 > 1). -/
theorem plain_gaudry_g2_worse_than_jac_rho :
    RatFrac.lt (eRhoJac 2) (ePlainGaudry 2) := by
  unfold RatFrac.lt eRhoJac ePlainGaudry
  simp only
  omega

/-- Plain Gaudry is >= 4/3 for every g >= 2. -/
theorem plain_gaudry_ge_four_thirds (g : Nat) (hg : 2 ≤ g) :
    RatFrac.le ⟨4, 3, by omega⟩ (ePlainGaudry g) := by
  unfold RatFrac.le ePlainGaudry
  simp only
  omega

/-- Plain Gaudry strictly loses to direct E(F_p) Pollard rho for all g >= 1. -/
theorem plain_gaudry_worse_than_ec_rho (g : Nat) (hg : 1 ≤ g) :
    RatFrac.lt eRhoE (ePlainGaudry g) := by
  unfold RatFrac.lt eRhoE RatFrac.half ePlainGaudry
  simp only
  omega

/-- Exact 2-variable AM-GM on Int: 4 * a * b <= (a + b)^2. -/
theorem am_gm_two_int (a b : Int) : 4 * a * b ≤ (a + b) * (a + b) := by
  have hsq : 0 ≤ (a - b) * (a - b) := int_sq_nonneg (a - b)
  have hc : b * a = a * b := Int.mul_comm b a
  have h1 : (a + b) * (a + b) = a * a + 2 * (a * b) + b * b := by
    rw [Int.add_mul, Int.mul_add, Int.mul_add, hc]; omega
  have h2 : (a - b) * (a - b) = a * a - 2 * (a * b) + b * b := by
    rw [Int.sub_mul, Int.mul_sub, Int.mul_sub, hc]; omega
  have h4 : 4 * a * b = 4 * (a * b) := Int.mul_assoc 4 a b
  omega

/-- Exact 2-variable AM-GM on Nat: 4 * a * b <= (a + b)^2. -/
theorem am_gm_two_nat (a b : Nat) : 4 * a * b ≤ (a + b) * (a + b) := by
  have hi := am_gm_two_int (a : Int) (b : Int)
  have h1 : (((a + b) * (a + b) : Nat) : Int) = ((a : Int) + (b : Int)) * ((a : Int) + (b : Int)) := by
    rw [Int.natCast_mul, Int.natCast_add]
  have h2 : ((4 * a * b : Nat) : Int) = 4 * (a : Int) * (b : Int) := by
    rw [Int.natCast_mul, Int.natCast_mul]
    rfl
  omega

/-- Exact cubic AM-GM identity in Int (sum of squares times nonnegative linear factors). -/
private theorem cube_amgm_identity (x y z : Int) :
    2 * ((x + y + z) * (x + y + z) * (x + y + z) - 27 * x * y * z) =
    (x + y + z) * ((x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)) +
    6 * (x * ((y - z) * (y - z)) + y * ((z - x) * (z - x)) + z * ((x - y) * (x - y))) := by
  grind

/-- Exact 3-variable AM-GM on Nat: 27 * a * b * c <= (a + b + c)^3. -/
theorem am_gm_three_nat (a b c : Nat) :
    27 * a * b * c ≤ (a + b + c) * (a + b + c) * (a + b + c) := by
  let x : Int := a
  let y : Int := b
  let z : Int := c
  have hx : 0 ≤ x := Int.natCast_nonneg a
  have hy : 0 ≤ y := Int.natCast_nonneg b
  have hz : 0 ≤ z := Int.natCast_nonneg c
  have h1 : 0 ≤ (x - y) * (x - y) := int_sq_nonneg _
  have h2 : 0 ≤ (y - z) * (y - z) := int_sq_nonneg _
  have h3 : 0 ≤ (z - x) * (z - x) := int_sq_nonneg _
  have hterm1 : 0 ≤ (x + y + z) * ((x - y) * (x - y) + (y - z) * (y - z) + (z - x) * (z - x)) :=
    Int.mul_nonneg (by omega) (by omega)
  have hterm2 : 0 ≤ x * ((y - z) * (y - z)) := Int.mul_nonneg hx h2
  have hterm3 : 0 ≤ y * ((z - x) * (z - x)) := Int.mul_nonneg hy h3
  have hterm4 : 0 ≤ z * ((x - y) * (x - y)) := Int.mul_nonneg hz h1
  have hid := cube_amgm_identity x y z
  have hge : 27 * x * y * z ≤ (x + y + z) * (x + y + z) * (x + y + z) := by omega
  have hcL : ((27 * a * b * c : Nat) : Int) = 27 * x * y * z := by
    simp only [x, y, z, Int.natCast_mul]; rfl
  have hcR : (((a + b + c) * (a + b + c) * (a + b + c) : Nat) : Int) =
      (x + y + z) * (x + y + z) * (x + y + z) := by
    simp only [x, y, z, Int.natCast_mul, Int.natCast_add]
  omega

/-- Genus-2 GTTD relation-vs-LA lower bound: if R >= p and L = m^2, then R + L >= p (O(p^1) floor). -/
theorem g2_gttd_linear_in_p_floor (R L p : Nat) (hR : p ≤ R) : p ≤ R + L := by omega

/-- Genus-3 GTTD 2LP exact weighted AM-GM lower bound:
    If relation cost satisfies R * m >= p^2 and sparse LA cost is L >= m^2,
    then 4 * (R + L)^3 >= 27 * p^4, i.e., total work R + L = Omega(p^{4/3})! -/
theorem g3_gttd_weighted_amgm_four_thirds (R L m p : Nat)
    (hRel : p * p ≤ R * m) (hLA : m * m ≤ L) :
    27 * (p * p) * (p * p) ≤ 4 * (R + L) * (R + L) * (R + L) := by
  have h3 := am_gm_three_nat R R (2 * L)
  have hsum : R + R + 2 * L = 2 * (R + L) := by omega
  rw [hsum] at h3
  let S := R + L
  have hrhs : 2 * S * (2 * S) * (2 * S) = 8 * S * S * S := by
    calc 2 * S * (2 * S) * (2 * S)
        = (2 * 2) * (S * S) * (2 * S) := by
          have h : 2 * S * (2 * S) = 2 * 2 * (S * S) := by
            calc 2 * S * (2 * S) = 2 * (S * (2 * S)) := Nat.mul_assoc 2 S (2 * S)
              _ = 2 * (2 * (S * S)) := by
                rw [← Nat.mul_assoc S 2 S, Nat.mul_comm S 2, Nat.mul_assoc 2 S S]
              _ = 2 * 2 * (S * S) := (Nat.mul_assoc 2 2 (S * S)).symm
          rw [h]
      _ = 4 * ((S * S) * (2 * S)) := Nat.mul_assoc 4 (S * S) (2 * S)
      _ = 4 * (2 * ((S * S) * S)) := by
          rw [← Nat.mul_assoc (S * S) 2 S, Nat.mul_comm (S * S) 2, Nat.mul_assoc 2 (S * S) S]
      _ = 8 * S * S * S := by
          rw [← Nat.mul_assoc 4 2, ← Nat.mul_assoc 8 (S * S) S, ← Nat.mul_assoc 8 S S]
  change 27 * R * R * (2 * L) ≤ 2 * S * (2 * S) * (2 * S) at h3
  rw [hrhs] at h3
  have hprod : (p * p) * (p * p) ≤ R * R * L := by
    have hsq : (p * p) * (p * p) ≤ (R * m) * (R * m) := Nat.mul_le_mul hRel hRel
    have hrm : (R * m) * (R * m) = (R * R) * (m * m) := by
      calc (R * m) * (R * m) = R * (m * (R * m)) := Nat.mul_assoc R m (R * m)
        _ = R * (R * (m * m)) := by
          rw [← Nat.mul_assoc m R m, Nat.mul_comm m R, Nat.mul_assoc R m m]
        _ = (R * R) * (m * m) := (Nat.mul_assoc R R (m * m)).symm
    rw [hrm] at hsq
    exact Nat.le_trans hsq (Nat.mul_le_mul_left (R * R) hLA)
  have hlhs : 2 * (27 * (p * p) * (p * p)) ≤ 27 * R * R * (2 * L) := by
    have hscale := Nat.mul_le_mul_left 54 hprod
    have hL : 2 * (27 * (p * p) * (p * p)) = 54 * ((p * p) * (p * p)) := by
      rw [← Nat.mul_assoc 2, ← Nat.mul_assoc 2, Nat.mul_assoc 54]
    have hR : 27 * R * R * (2 * L) = 54 * (R * R * L) := by
      calc 27 * R * R * (2 * L) = 27 * (R * R) * (2 * L) := by rw [Nat.mul_assoc 27 R R]
        _ = 27 * ((R * R) * (2 * L)) := Nat.mul_assoc 27 (R * R) (2 * L)
        _ = 27 * (2 * ((R * R) * L)) := by
          rw [← Nat.mul_assoc (R * R) 2 L, Nat.mul_comm (R * R) 2, Nat.mul_assoc 2 (R * R) L]
        _ = 54 * (R * R * L) := (Nat.mul_assoc 27 2 (R * R * L)).symm
    rw [hL, hR]
    exact hscale
  have h8 : 8 * S * S * S = 2 * (4 * S * S * S) := by
    have t : 8 = 2 * 4 := rfl
    rw [t, Nat.mul_assoc 2 4 S, Nat.mul_assoc 2 (4 * S) S, Nat.mul_assoc 2 (4 * S * S) S]
  have hfin : 2 * (27 * (p * p) * (p * p)) ≤ 2 * (4 * S * S * S) :=
    Nat.le_trans hlhs (h8 ▸ h3)
  exact Nat.le_of_mul_le_mul_left hfin (by omega)

/-- Plain Gaudry (no LP) at g = 3 hits O(p^{3/2}) floor (matching Jac(C_3) Pollard rho):
    If R * m^2 >= p^3 and L >= m^2, then 4 * p^3 <= (R + L)^2! -/
theorem g3_plain_gaudry_three_halves_floor (R L m p : Nat)
    (hRel : p * p * p ≤ R * (m * m)) (hLA : m * m ≤ L) :
    4 * (p * p * p) ≤ (R + L) * (R + L) := by
  have h1 : p * p * p ≤ R * L := Nat.le_trans hRel (Nat.mul_le_mul_left R hLA)
  have h2 := am_gm_two_nat R L
  have h3 : 4 * (p * p * p) ≤ 4 * R * L := by
    rw [Nat.mul_assoc 4 R L]
    exact Nat.mul_le_mul_left 4 h1
  exact Nat.le_trans h3 h2

/-- Factorial for smoothness denominator g!. -/
def fact : Nat → Nat
  | 0 => 1
  | n + 1 => (n + 1) * fact n

theorem fact_pos : ∀ n : Nat, 0 < fact n
  | 0 => Nat.zero_lt_one
  | n + 1 => Nat.mul_pos (Nat.succ_pos n) (fact_pos n)

theorem fact_two : fact 2 = 2 := rfl
theorem fact_three : fact 3 = 6 := rfl

theorem fact_mono {a b : Nat} (h : a ≤ b) : fact a ≤ fact b := by
  induction h with
  | refl => exact Nat.le_refl _
  | @step m _ ih =>
    change fact a ≤ (m + 1) * fact m
    have hm : 1 ≤ m + 1 := Nat.succ_pos m
    have hmul : 1 * fact m ≤ (m + 1) * fact m := Nat.mul_le_mul_right (fact m) hm
    rw [Nat.one_mul] at hmul
    exact Nat.le_trans ih hmul

/-- Power of a RatFrac: x^g. -/
def ratPow (x : RatFrac) : Nat → RatFrac
  | 0 => RatFrac.one
  | n + 1 => RatFrac.mul x (ratPow x n)

theorem ratPow_le_one {x : RatFrac} (hx : RatFrac.le x RatFrac.one) :
    ∀ n : Nat, RatFrac.le (ratPow x n) RatFrac.one
  | 0 => RatFrac.le_refl _
  | n + 1 => by
    change RatFrac.le (RatFrac.mul x (ratPow x n)) RatFrac.one
    have ih := ratPow_le_one hx n
    have h1 := RatFrac.mul_le_mul hx ih
    have h2 : RatFrac.le (RatFrac.mul RatFrac.one RatFrac.one) RatFrac.one := by
      unfold RatFrac.le RatFrac.mul RatFrac.one RatFrac.ofNat
      simp only
      omega
    exact RatFrac.le_trans h1 h2

/-- Smoothness dimension blowup: for factor-base density rho <= 1, rho^{g+1} <= rho^g. -/
theorem ratPow_antitone {x : RatFrac} (hx : RatFrac.le x RatFrac.one) (g : Nat) :
    RatFrac.le (ratPow x (g + 1)) (ratPow x g) := by
  change RatFrac.le (RatFrac.mul x (ratPow x g)) (ratPow x g)
  have hcomm : RatFrac.le (RatFrac.mul x (ratPow x g)) (RatFrac.mul (ratPow x g) x) := by
    unfold RatFrac.le RatFrac.mul
    simp only
    rw [Nat.mul_comm x.num, Nat.mul_comm x.den]
    exact Nat.le_refl _
  exact RatFrac.le_trans hcomm (RatFrac.mul_le_left_of_le_one hx)

/-- Smoothness probability P_smooth(rho, g) = rho^g / g!. -/
def smoothProb (rho : RatFrac) (g : Nat) : RatFrac :=
  RatFrac.mul (ratPow rho g) ⟨1, fact g, fact_pos g⟩

/-- Higher genus strictly depresses smoothness: for rho <= 1, smoothProb rho (g+1) <= smoothProb rho g. -/
theorem smoothProb_antitone {rho : RatFrac} (hrho : RatFrac.le rho RatFrac.one) (g : Nat) :
    RatFrac.le (smoothProb rho (g + 1)) (smoothProb rho g) := by
  unfold smoothProb
  have h1 := ratPow_antitone hrho g
  have h2 : RatFrac.le ⟨1, fact (g + 1), fact_pos (g + 1)⟩ ⟨1, fact g, fact_pos g⟩ := by
    unfold RatFrac.le
    simp only [Nat.one_mul]
    exact fact_mono (Nat.le_succ g)
  exact RatFrac.mul_le_mul h1 h2

/-- For g = 2 and rho = 1/2, exact smooth probability is 1/8. -/
theorem smoothProb_g2_half_equiv_one_eighth :
    RatFrac.equiv (smoothProb RatFrac.half 2) ⟨1, 8, by omega⟩ := by
  rfl

/-- For g = 3 and rho = 1/2, exact smooth probability is 1/48. -/
theorem smoothProb_g3_half_equiv_one_48th :
    RatFrac.equiv (smoothProb RatFrac.half 3) ⟨1, 48, by omega⟩ := by
  rfl

/-- Smoothness collapse ratio between g = 2 and g = 3 at rho = 1/2: 6x fewer smooth divisors! -/
theorem smoothProb_g3_six_times_smaller_than_g2_at_half :
    RatFrac.equiv (RatFrac.mul (RatFrac.ofNat 6) (smoothProb RatFrac.half 3))
                  (smoothProb RatFrac.half 2) := by
  rfl

-- ============================================================================
-- Section 4: Pullback Homomorphisms, Injectivity, DLP Transfer & Prym Kernel
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  add_comm : ∀ a b, add a b = add b a
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero

namespace AbGroup

def smul {G : Type} (ag : AbGroup G) : Nat → G → G
  | 0, _ => ag.zero
  | n + 1, x => ag.add (smul ag n x) x

theorem add_zero {G : Type} (ag : AbGroup G) (a : G) : ag.add a ag.zero = a := by
  rw [ag.add_comm, ag.zero_add]

theorem neg_add {G : Type} (ag : AbGroup G) (a : G) : ag.add (ag.neg a) a = ag.zero := by
  rw [ag.add_comm, ag.add_neg]

theorem add_left_cancel {G : Type} (ag : AbGroup G) {a b c : G}
    (h : ag.add a b = ag.add a c) : b = c := by
  have h1 := congrArg (ag.add (ag.neg a)) h
  rw [← ag.add_assoc, ← ag.add_assoc, ag.neg_add, ag.zero_add, ag.zero_add] at h1
  exact h1

theorem smul_zero {G : Type} (ag : AbGroup G) : ∀ n : Nat, ag.smul n ag.zero = ag.zero
  | 0 => rfl
  | n + 1 => by
    change ag.add (ag.smul n ag.zero) ag.zero = ag.zero
    rw [smul_zero ag n, ag.zero_add]

theorem smul_one {G : Type} (ag : AbGroup G) (x : G) : ag.smul 1 x = x := by
  change ag.add ag.zero x = x
  exact ag.zero_add x

theorem smul_add_nat {G : Type} (ag : AbGroup G) (m n : Nat) (x : G) :
    ag.smul (m + n) x = ag.add (ag.smul m x) (ag.smul n x) := by
  induction n with
  | zero =>
    rw [Nat.add_zero]
    change ag.smul m x = ag.add (ag.smul m x) ag.zero
    rw [ag.add_zero]
  | succ k ih =>
    rw [Nat.add_succ]
    change ag.add (ag.smul (m + k) x) x = ag.add (ag.smul m x) (ag.add (ag.smul k x) x)
    rw [ih, ag.add_assoc]

theorem smul_mul_nat {G : Type} (ag : AbGroup G) (m n : Nat) (x : G) :
    ag.smul (m * n) x = ag.smul n (ag.smul m x) := by
  induction n with
  | zero => rw [Nat.mul_zero]; rfl
  | succ k ih =>
    rw [Nat.mul_succ, smul_add_nat, ih]
    rfl

theorem smul_add_elem {G : Type} (ag : AbGroup G) (n : Nat) (x y : G) :
    ag.smul n (ag.add x y) = ag.add (ag.smul n x) (ag.smul n y) := by
  induction n with
  | zero =>
    change ag.zero = ag.add ag.zero ag.zero
    rw [ag.zero_add]
  | succ k ih =>
    change ag.add (ag.smul k (ag.add x y)) (ag.add x y) =
      ag.add (ag.add (ag.smul k x) x) (ag.add (ag.smul k y) y)
    rw [ih]
    calc ag.add (ag.add (ag.smul k x) (ag.smul k y)) (ag.add x y)
        = ag.add (ag.smul k x) (ag.add (ag.smul k y) (ag.add x y)) := ag.add_assoc _ _ _
      _ = ag.add (ag.smul k x) (ag.add (ag.add (ag.smul k y) x) y) := by
          rw [← ag.add_assoc (ag.smul k y) x y]
      _ = ag.add (ag.smul k x) (ag.add (ag.add x (ag.smul k y)) y) := by
          rw [ag.add_comm (ag.smul k y) x]
      _ = ag.add (ag.smul k x) (ag.add x (ag.add (ag.smul k y) y)) := by
          rw [ag.add_assoc x (ag.smul k y) y]
      _ = ag.add (ag.add (ag.smul k x) x) (ag.add (ag.smul k y) y) := by
          rw [← ag.add_assoc (ag.smul k x) x (ag.add (ag.smul k y) y)]

theorem smul_mod_order {G : Type} (ag : AbGroup G) (N : Nat)
    (hord : ∀ x, ag.smul N x = ag.zero) (q r : Nat) (x : G) :
    ag.smul (q * N + r) x = ag.smul r x := by
  rw [smul_add_nat, Nat.mul_comm q N, smul_mul_nat, hord, smul_zero, ag.zero_add]

theorem smul_cancel_of_coprime {G : Type} (ag : AbGroup G) (N d : Nat)
    (hord : ∀ x, ag.smul N x = ag.zero)
    (u q : Nat) (hinv : u * d = q * N + 1) {x : G}
    (hdx : ag.smul d x = ag.zero) : x = ag.zero := by
  have h1 : ag.smul (u * d) x = ag.zero := by
    rw [Nat.mul_comm u d, smul_mul_nat, hdx, smul_zero]
  rw [hinv, smul_mod_order ag N hord q 1 x, smul_one] at h1
  exact h1

end AbGroup

structure GroupHom {A B : Type} (ga : AbGroup A) (gb : AbGroup B) where
  fn : A → B
  map_zero : fn ga.zero = gb.zero
  map_add : ∀ x y, fn (ga.add x y) = gb.add (fn x) (fn y)

namespace GroupHom

theorem map_neg {A B : Type} {ga : AbGroup A} {gb : AbGroup B}
    (phi : GroupHom ga gb) (x : A) :
    phi.fn (ga.neg x) = gb.neg (phi.fn x) := by
  apply gb.add_left_cancel (a := phi.fn x)
  rw [← phi.map_add, ga.add_neg, phi.map_zero, gb.add_neg]

theorem map_smul {A B : Type} {ga : AbGroup A} {gb : AbGroup B}
    (phi : GroupHom ga gb) (n : Nat) (x : A) :
    phi.fn (ga.smul n x) = gb.smul n (phi.fn x) := by
  induction n with
  | zero => exact phi.map_zero
  | succ k ih =>
    change phi.fn (ga.add (ga.smul k x) x) = gb.add (gb.smul k (phi.fn x)) (phi.fn x)
    rw [phi.map_add, ih]

/-- Pullback injectivity: if pi_* o pi^* = [d] on E and u*d = q*N + 1 (gcd(d, N) = 1),
    then pi^* : E -> Jac(C_g) is strictly injective! -/
theorem pullback_injective {E J : Type} {ge : AbGroup E} {gj : AbGroup J}
    (pull : GroupHom ge gj) (push : GroupHom gj ge)
    (d N u q : Nat) (hord : ∀ x, ge.smul N x = ge.zero)
    (hdeg : ∀ x, push.fn (pull.fn x) = ge.smul d x)
    (hinv : u * d = q * N + 1) :
    ∀ x y, pull.fn x = pull.fn y → x = y := by
  intro x y hxy
  have hdiff : pull.fn (ge.add x (ge.neg y)) = gj.zero := by
    rw [pull.map_add, pull.map_neg, hxy, gj.add_neg]
  have hd : ge.smul d (ge.add x (ge.neg y)) = ge.zero := by
    rw [← hdeg, hdiff, push.map_zero]
  have h0 := AbGroup.smul_cancel_of_coprime ge N d hord u q hinv hd
  have hadd : ge.add (ge.add x (ge.neg y)) y = ge.add ge.zero y := congrArg (fun z => ge.add z y) h0
  rw [ge.add_assoc, ge.neg_add, ge.add_zero, ge.zero_add] at hadd
  exact hadd

/-- Exact DLP transfer equivalence under injective pullback homomorphism. -/
theorem dlp_transfer_iff {E J : Type} {ge : AbGroup E} {gj : AbGroup J}
    (pull : GroupHom ge gj)
    (hinj : ∀ x y, pull.fn x = pull.fn y → x = y)
    (G Q : E) (k : Nat) :
    pull.fn Q = gj.smul k (pull.fn G) ↔ Q = ge.smul k G := by
  constructor
  · intro h
    rw [← pull.map_smul] at h
    exact hinj Q (ge.smul k G) h
  · intro h
    rw [h, pull.map_smul]

/-- Prym kernel cancellation modulo N:
    If [A] pi^*(G) + [B] pi^*(Q) + [C] D_Prym = [N] R in Jac(C_g) with D_Prym in ker(pi_*),
    and pi_* o pi^* = [d] with gcd(d, N) = 1, then [A] G + [B] Q = 0 in E! -/
theorem prym_kernel_projection_mod_N {E J : Type} {ge : AbGroup E} {gj : AbGroup J}
    (pull : GroupHom ge gj) (push : GroupHom gj ge)
    (d N u q : Nat) (hord : ∀ x, ge.smul N x = ge.zero)
    (hdeg : ∀ x, push.fn (pull.fn x) = ge.smul d x)
    (hinv : u * d = q * N + 1)
    (G Q : E) (D_prym R : J) (A B C : Nat)
    (hprym : push.fn D_prym = ge.zero)
    (hrel : gj.add (gj.add (gj.smul A (pull.fn G)) (gj.smul B (pull.fn Q)))
                   (gj.smul C D_prym) = gj.smul N R) :
    ge.add (ge.smul A G) (ge.smul B Q) = ge.zero := by
  have hpush := congrArg push.fn hrel
  rw [push.map_add, push.map_add, push.map_smul, push.map_smul, push.map_smul,
      push.map_smul, hdeg, hdeg, hprym, ge.smul_zero, ge.add_zero, hord] at hpush
  have hpull_d : ge.smul d (ge.add (ge.smul A G) (ge.smul B Q)) = ge.zero := by
    rw [ge.smul_add_elem, ← ge.smul_mul_nat, ← ge.smul_mul_nat,
        Nat.mul_comm A d, Nat.mul_comm B d, ge.smul_mul_nat, ge.smul_mul_nat]
    exact hpush
  exact AbGroup.smul_cancel_of_coprime ge N d hord u q hinv hpull_d

end GroupHom

/-- Bielliptic pure-pullback disjoint-fiber tautology obstruction:
    Sharing ANY single non-zero root between two fibers x^2 - X_i x + d = 0 forces X_1 = X_2. -/
theorem bielliptic_pure_pullback_disjoint_fibers
    (d r s r' s' X1 X2 : Int)
    (hr_ne : r ≠ 0)
    (hprod1 : r * s = d) (hsum1 : r + s = X1)
    (hprod2 : r' * s' = d) (hsum2 : r' + s' = X2)
    (hshared : r = r' ∨ r = s') :
    X1 = X2 := by
  rcases hshared with hrr | hrs
  · subst hrr
    have hs : r * s = r * s' := hprod1.trans hprod2.symm
    have heq : s = s' := Int.eq_of_mul_eq_mul_left hr_ne hs
    rw [← hsum1, ← hsum2, heq]
  · subst hrs
    have hprod2' : r * r' = d := (Int.mul_comm r r').trans hprod2
    have hs : r * s = r * r' := hprod1.trans hprod2'.symm
    have heq : s = r' := Int.eq_of_mul_eq_mul_left hr_ne hs
    rw [← hsum1, ← hsum2, heq]
    omega

/-- Contrapositive: Distinct abscissas X_1 != X_2 on E produce COMPLETELY DISJOINT non-zero
    root fibers in pi_2^*(E) (zero cross-point factor-base collisions!). -/
theorem bielliptic_distinct_abscissas_zero_shared_roots
    (d r s r' s' X1 X2 : Int)
    (hr_ne : r ≠ 0)
    (hprod1 : r * s = d) (hsum1 : r + s = X1)
    (hprod2 : r' * s' = d) (hsum2 : r' + s' = X2)
    (hdist : X1 ≠ X2) :
    r ≠ r' ∧ r ≠ s' := by
  constructor
  · intro heq
    exact hdist (bielliptic_pure_pullback_disjoint_fibers d r s r' s' X1 X2 hr_ne hprod1 hsum1 hprod2 hsum2 (Or.inl heq))
  · intro heq
    exact hdist (bielliptic_pure_pullback_disjoint_fibers d r s r' s' X1 X2 hr_ne hprod1 hsum1 hprod2 hsum2 (Or.inr heq))

-- ============================================================================
-- Section 5: Same-Field Prime-Degree (n = 1) No-Subfield Obstruction vs
--            Extension-Field (n >= 2) Weil Descent
-- ============================================================================

/-- Extension-field Weil descent GTTD exponent relative to total group size |E(F_{q^n})| ~ q^n:
    e_WD(g, n) = (2 - 2/g) / n = (2g - 2) / (g * n). -/
def eWeilDescent (g n : Nat) (hg : 0 < g) (hn : 0 < n) : RatFrac :=
  ⟨2 * g - 2, g * n, Nat.mul_pos hg hn⟩

/-- At n = 1 (same prime field F_p), Weil descent reduces identically to same-field e_IC(g). -/
theorem weil_descent_n1_equiv_same_field (g : Nat) (hg : 0 < g) :
    RatFrac.equiv (eWeilDescent g 1 hg Nat.zero_lt_one) (eIC g hg) := by
  unfold RatFrac.equiv eWeilDescent eIC
  simp only [Nat.mul_one]

/-- Exact necessary and sufficient condition for Weil descent over F_{q^n}/F_q to beat
    E(F_{q^n}) Pollard rho (exponent 1/2): e_WD(g, n) < 1/2 <-> 4*(g - 1) < g * n. -/
theorem weil_descent_beats_rho_iff (g n : Nat) (hg : 0 < g) (hn : 0 < n) :
    RatFrac.lt (eWeilDescent g n hg hn) eRhoE ↔ 4 * (g - 1) < g * n := by
  unfold RatFrac.lt eWeilDescent eRhoE RatFrac.half
  simp only
  omega

/-- Prime-field (n = 1) impossibility: for EVERY genus g >= 2, Weil descent over F_p
    CANNOT beat Pollard rho! -/
theorem weil_descent_impossible_prime_field (g : Nat) (hg : 2 ≤ g) :
    ¬ RatFrac.lt (eWeilDescent g 1 (by omega) Nat.zero_lt_one) eRhoE := by
  rw [weil_descent_beats_rho_iff]
  omega

/-- Even quadratic extensions (n = 2) cannot beat Pollard rho for ANY genus g >= 2! -/
theorem weil_descent_impossible_quadratic_ext (g : Nat) (hg : 2 ≤ g) :
    ¬ RatFrac.lt (eWeilDescent g 2 (by omega) (by omega)) eRhoE := by
  rw [weil_descent_beats_rho_iff]
  omega

/-- Necessary extension degree bound: beating Pollard rho via any genus g >= 2 cover
    REQUIRES extension degree n >= 3! -/
theorem weil_descent_requires_degree_ge_3 (g n : Nat) (hg : 2 ≤ g) (hn : 0 < n)
    (hwin : RatFrac.lt (eWeilDescent g n (by omega) hn) eRhoE) :
    3 ≤ n := by
  rw [weil_descent_beats_rho_iff] at hwin
  have h1 : n ≠ 1 := by
    intro h; subst h; omega
  have h2 : n ≠ 2 := by
    intro h; subst h; omega
  omega

/-- Even stronger genus-dependent lower bound: e_WD(g, n) < 1/2 forces n >= 4 for all g >= 4! -/
theorem weil_descent_g_ge_4_requires_n_ge_4 (g n : Nat) (hg : 4 ≤ g) (hn : 0 < n)
    (hwin : RatFrac.lt (eWeilDescent g n (by omega) hn) eRhoE) :
    4 ≤ n := by
  have hge3 := weil_descent_requires_degree_ge_3 g n (by omega) hn hwin
  rw [weil_descent_beats_rho_iff] at hwin
  have h3 : n ≠ 3 := by
    intro h; subst h; omega
  omega

/-- Constructive positive witness 1 (n = 3, g = 2): e_WD(2, 3) = 1/3 < 1/2! -/
theorem weil_descent_witness_n3_g2 :
    RatFrac.lt (eWeilDescent 2 3 (by omega) (by omega)) eRhoE ∧
    RatFrac.equiv (eWeilDescent 2 3 (by omega) (by omega)) ⟨1, 3, by omega⟩ := by
  unfold RatFrac.lt RatFrac.equiv eWeilDescent eRhoE RatFrac.half
  exact ⟨by decide, rfl⟩

/-- Constructive positive witness 2 (n = 4, g = 3): e_WD(3, 4) = 1/3 < 1/2! -/
theorem weil_descent_witness_n4_g3 :
    RatFrac.lt (eWeilDescent 3 4 (by omega) (by omega)) eRhoE ∧
    RatFrac.equiv (eWeilDescent 3 4 (by omega) (by omega)) ⟨1, 3, by omega⟩ := by
  unfold RatFrac.lt RatFrac.equiv eWeilDescent eRhoE RatFrac.half
  exact ⟨by decide, rfl⟩

/-- Constructive positive witness 3 (n = 5, g = 4): e_WD(4, 5) = 3/10 < 1/2! -/
theorem weil_descent_witness_n5_g4 :
    RatFrac.lt (eWeilDescent 4 5 (by omega) (by omega)) eRhoE ∧
    RatFrac.equiv (eWeilDescent 4 5 (by omega) (by omega)) ⟨3, 10, by omega⟩ := by
  unfold RatFrac.lt RatFrac.equiv eWeilDescent eRhoE RatFrac.half
  exact ⟨by decide, rfl⟩

/-- For ANY n >= 4 and ANY g >= 2, Weil descent over F_{q^n}/F_q strictly beats Pollard rho! -/
theorem weil_descent_succeeds_for_n_ge_4 (g n : Nat) (hg : 2 ≤ g) (hn : 4 ≤ n) :
    RatFrac.lt (eWeilDescent g n (by omega) (by omega)) eRhoE := by
  rw [weil_descent_beats_rho_iff]
  have h1 : 4 * g ≤ g * n := by
    rw [Nat.mul_comm g n]
    exact Nat.mul_le_mul_right g hn
  omega

/-- Monotonicity of Weil descent in extension degree n: larger n strictly lowers the exponent
    (for g >= 2). -/
theorem weil_descent_strictly_decreasing_in_n (g n1 n2 : Nat)
    (hg : 2 ≤ g) (hn1 : 0 < n1) (hn12 : n1 < n2) :
    RatFrac.lt (eWeilDescent g n2 (by omega) (by omega)) (eWeilDescent g n1 (by omega) hn1) := by
  unfold RatFrac.lt eWeilDescent
  simp only
  have hpos : 0 < 2 * g - 2 := by omega
  have hm : g * n1 < g * n2 := Nat.mul_lt_mul_of_pos_left hn12 (by omega)
  exact Nat.mul_lt_mul_of_pos_left hm hpos

/-- Prime-field degree-1 subfield rigidity: the only positive divisor of extension degree 1 is 1,
    so no proper subfield descent exists for E(F_p). -/
theorem prime_field_degree_one_no_proper_divisor (d : Nat) (hd : d ∣ 1) : d = 1 :=
  Nat.eq_one_of_dvd_one hd

/-- Complete Same-Field vs Extension-Field Dichotomy Theorem:
    (a) Over F_p (n = 1), EVERY genus g >= 2 satisfies e_IC(g) > 1/2 = e_rho(E);
    (b) Over F_p (n = 1), EVERY genus g >= 3 satisfies e_IC(g) < e_rho(Jac, g);
    (c) Over F_p (n = 1), Weil descent NEVER beats Pollard rho for any g >= 2;
    (d) Over F_{q^n} with n >= 4, Weil descent ALWAYS beats Pollard rho for every g >= 2. -/
theorem complete_same_field_vs_weil_descent_dichotomy :
    (∀ g (hg : 2 ≤ g), RatFrac.lt eRhoE (eIC g (Nat.lt_of_lt_of_le (by omega) hg))) ∧
    (∀ g (hg : 3 ≤ g), RatFrac.lt (eIC g (Nat.lt_of_lt_of_le (by omega) hg)) (eRhoJac g)) ∧
    (∀ g (hg : 2 ≤ g), ¬ RatFrac.lt (eWeilDescent g 1 (Nat.lt_of_lt_of_le (by omega) hg) Nat.zero_lt_one) eRhoE) ∧
    (∀ g n (hg : 2 ≤ g) (hn : 4 ≤ n),
      RatFrac.lt (eWeilDescent g n (Nat.lt_of_lt_of_le (by omega) hg) (Nat.lt_of_lt_of_le (by omega) hn)) eRhoE) :=
  ⟨fun g hg => paradox_ic_strictly_worse_than_ec_rho g hg,
   fun g hg => paradox_ic_beats_jac_rho g hg,
   fun g hg => weil_descent_impossible_prime_field g hg,
   fun g n hg hn => weil_descent_succeeds_for_n_ge_4 g n hg hn⟩

end SameFieldHigherGenusPrym
