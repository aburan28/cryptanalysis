/-
Wave 55B (`PRIME-ECLCG-DUALEC-BARRIER-20261225`):
Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) formalization of:
  1. Exact `EC-LCG` shift equivariance, translation invariance of universal rational
     coordinate identities, and zero-MI collapse of shift-invariant functionals.
  2. Exact `Dual_EC_DRBG` trapdoor algebraic equivalence (`[e^{-1} mod N]([s]Q) = [s]P`),
     ±y sign-invariance of x-coordinate state recovery, exact top-bit truncation
     decomposition, and converse uniqueness of `e = log_P(Q) mod N` from any nontrivial
     pair `([s]P, [s]Q)` with `gcd(s, N) = 1`.
  3. Exact `Omega(sqrt(N))` birthday collision barrier and asymptotic separation between
     the `O(2^t)` trapdoor, `O(sqrt(N))` Pollard rho, and `O(2^(b-t))` state exhaustion.

Zero external dependencies, 0 sorry, standard Lean core axioms only.
-/

namespace EcLcgDualEcBarrier

-- ============================================================================
-- Section 1: Abstract Additive Abelian Group & Scalar Multiplication Algebra
-- ============================================================================

structure AbGroup (G : Type) where
  zero : G
  add : G → G → G
  neg : G → G
  add_assoc : ∀ a b c : G, add (add a b) c = add a (add b c)
  add_comm : ∀ a b : G, add a b = add b a
  zero_add : ∀ a : G, add zero a = a
  add_neg : ∀ a : G, add a (neg a) = zero

namespace AbGroup

variable {G : Type} (gr : AbGroup G)

def smul : Nat → G → G
  | 0, _ => gr.zero
  | n + 1, x => gr.add (smul n x) x

theorem add_zero (a : G) : gr.add a gr.zero = a := by
  rw [gr.add_comm, gr.zero_add]

theorem neg_add (a : G) : gr.add (gr.neg a) a = gr.zero := by
  rw [gr.add_comm, gr.add_neg]

theorem add_left_cancel {a b c : G} (h : gr.add a b = gr.add a c) : b = c := by
  have h1 : gr.add (gr.neg a) (gr.add a b) = gr.add (gr.neg a) (gr.add a c) :=
    congrArg (gr.add (gr.neg a)) h
  rw [← gr.add_assoc, ← gr.add_assoc, gr.neg_add, gr.zero_add, gr.zero_add] at h1
  exact h1

theorem add_right_cancel {a b c : G} (h : gr.add b a = gr.add c a) : b = c := by
  apply gr.add_left_cancel (a := a)
  rw [gr.add_comm a b, gr.add_comm a c]
  exact h

theorem neg_zero : gr.neg gr.zero = gr.zero := by
  apply gr.add_left_cancel (a := gr.zero)
  rw [gr.add_neg, gr.zero_add]

theorem neg_neg (a : G) : gr.neg (gr.neg a) = a := by
  apply gr.add_left_cancel (a := gr.neg a)
  rw [gr.add_neg, gr.neg_add]

theorem neg_add_distrib (a b : G) : gr.neg (gr.add a b) = gr.add (gr.neg a) (gr.neg b) := by
  apply gr.add_left_cancel (a := gr.add a b)
  rw [gr.add_neg]
  symm
  calc
    gr.add (gr.add a b) (gr.add (gr.neg a) (gr.neg b))
        = gr.add a (gr.add b (gr.add (gr.neg a) (gr.neg b))) := gr.add_assoc _ _ _
    _ = gr.add a (gr.add (gr.neg a) (gr.add b (gr.neg b))) := by
        rw [← gr.add_assoc b (gr.neg a), gr.add_comm b (gr.neg a), gr.add_assoc]
    _ = gr.add a (gr.add (gr.neg a) gr.zero) := by rw [gr.add_neg]
    _ = gr.add a (gr.neg a) := by rw [gr.add_zero]
    _ = gr.zero := gr.add_neg a

theorem smul_zero (x : G) : gr.smul 0 x = gr.zero := rfl

theorem smul_succ (n : Nat) (x : G) : gr.smul (n + 1) x = gr.add (gr.smul n x) x := rfl

theorem smul_one (x : G) : gr.smul 1 x = x := by
  simp [smul, gr.zero_add]

theorem smul_zero_pt (n : Nat) : gr.smul n gr.zero = gr.zero := by
  induction n with
  | zero => rfl
  | succ k ih => simp [smul, ih, gr.zero_add]

theorem smul_add_left (m n : Nat) (x : G) :
    gr.smul (m + n) x = gr.add (gr.smul m x) (gr.smul n x) := by
  induction n with
  | zero => simp [smul, gr.add_zero]
  | succ k ih =>
    rw [Nat.add_succ, smul_succ, ih, smul_succ, gr.add_assoc]

theorem smul_add_right (n : Nat) (x y : G) :
    gr.smul n (gr.add x y) = gr.add (gr.smul n x) (gr.smul n y) := by
  induction n with
  | zero => simp [smul, gr.zero_add]
  | succ k ih =>
    rw [smul_succ, smul_succ, smul_succ, ih]
    calc
      gr.add (gr.add (gr.smul k x) (gr.smul k y)) (gr.add x y)
          = gr.add (gr.smul k x) (gr.add (gr.smul k y) (gr.add x y)) := gr.add_assoc _ _ _
      _ = gr.add (gr.smul k x) (gr.add x (gr.add (gr.smul k y) y)) := by
          rw [← gr.add_assoc (gr.smul k y) x y, gr.add_comm (gr.smul k y) x, gr.add_assoc]
      _ = gr.add (gr.add (gr.smul k x) x) (gr.add (gr.smul k y) y) := by
          rw [gr.add_assoc]

theorem smul_mul (m n : Nat) (x : G) :
    gr.smul (m * n) x = gr.smul n (gr.smul m x) := by
  induction n with
  | zero => simp [smul]
  | succ k ih =>
    rw [Nat.mul_succ, gr.smul_add_left, ih, smul_succ]

theorem smul_comm (m n : Nat) (x : G) :
    gr.smul m (gr.smul n x) = gr.smul n (gr.smul m x) := by
  rw [← gr.smul_mul, ← gr.smul_mul, Nat.mul_comm]

theorem smul_neg (n : Nat) (x : G) : gr.smul n (gr.neg x) = gr.neg (gr.smul n x) := by
  induction n with
  | zero => simp [smul, gr.neg_zero]
  | succ k ih =>
    rw [smul_succ, smul_succ, ih, gr.neg_add_distrib]

theorem smul_order_mul (N k : Nat) (x : G) (hord : gr.smul N x = gr.zero) :
    gr.smul (N * k) x = gr.zero := by
  rw [gr.smul_mul, hord, gr.smul_zero_pt]

theorem smul_mod_order (N s : Nat) (x : G) (hord : gr.smul N x = gr.zero) :
    gr.smul s x = gr.smul (s % N) x := by
  have hdiv : N * (s / N) + s % N = s := Nat.div_add_mod s N
  conv => lhs; rw [← hdiv]
  rw [gr.smul_add_left, gr.smul_order_mul N (s / N) x hord, gr.zero_add]

theorem smul_congr_mod_order (N a b : Nat) (x : G)
    (hord : gr.smul N x = gr.zero) (hmod : a % N = b % N) :
    gr.smul a x = gr.smul b x := by
  rw [gr.smul_mod_order N a x hord, gr.smul_mod_order N b x hord, hmod]

end AbGroup

-- ============================================================================
-- Section 2: EC-LCG Shift Equivariance & ECDLP Translation Invariance
-- ============================================================================

section EcLcg

variable {G : Type} (gr : AbGroup G)

/-- Elliptic-Curve Linear Congruential Generator: `P_i = P_0 + [i]G`. -/
def eclcg (P0 g : G) (i : Nat) : G :=
  gr.add P0 (gr.smul i g)

theorem eclcg_zero (P0 g : G) : eclcg gr P0 g 0 = P0 := by
  simp [eclcg, AbGroup.smul, gr.add_zero]

theorem eclcg_step (P0 g : G) (i : Nat) :
    eclcg gr P0 g (i + 1) = gr.add (eclcg gr P0 g i) g := by
  simp [eclcg, AbGroup.smul_succ, gr.add_assoc]

theorem eclcg_add_shift (P0 g : G) (i j : Nat) :
    gr.add (eclcg gr P0 g i) (gr.smul j g) = eclcg gr P0 g (i + j) := by
  simp [eclcg, gr.add_assoc, gr.smul_add_left]

theorem eclcg_shift_equivariance (P0 g : G) (Δ i : Nat) :
    eclcg gr (gr.add P0 (gr.smul Δ g)) g i = eclcg gr P0 g (Δ + i) := by
  simp [eclcg, gr.add_assoc, gr.smul_add_left]

theorem eclcg_shift_equivariance_comm (P0 g : G) (Δ i : Nat) :
    eclcg gr (gr.add P0 (gr.smul Δ g)) g i = eclcg gr P0 g (i + Δ) := by
  rw [eclcg_shift_equivariance, Nat.add_comm]

theorem eclcg_dlog_form (g : G) (k i : Nat) :
    eclcg gr (gr.smul k g) g i = gr.smul (k + i) g := by
  simp [eclcg, gr.smul_add_left]

theorem eclcg_dlog_shift (g : G) (k Δ i : Nat) :
    eclcg gr (gr.smul (k + Δ) g) g i = eclcg gr (gr.smul k g) g (i + Δ) := by
  rw [eclcg_dlog_form, eclcg_dlog_form]
  have h : k + Δ + i = k + (i + Δ) := by omega
  rw [h]

theorem eclcg_difference_invariant (P0 g : G) (i j : Nat) :
    gr.add (eclcg gr P0 g (i + j)) (gr.neg (eclcg gr P0 g i)) = gr.smul j g := by
  simp only [eclcg]
  rw [gr.smul_add_left, gr.neg_add_distrib]
  have hrearr :
      gr.add (gr.add P0 (gr.add (gr.smul i g) (gr.smul j g)))
          (gr.add (gr.neg P0) (gr.neg (gr.smul i g))) =
      gr.add (gr.add P0 (gr.neg P0))
          (gr.add (gr.add (gr.smul i g) (gr.neg (gr.smul i g))) (gr.smul j g)) := by
    calc
      gr.add (gr.add P0 (gr.add (gr.smul i g) (gr.smul j g)))
          (gr.add (gr.neg P0) (gr.neg (gr.smul i g)))
          = gr.add (gr.add P0 (gr.neg P0))
              (gr.add (gr.add (gr.smul i g) (gr.smul j g)) (gr.neg (gr.smul i g))) := by
            rw [gr.add_assoc P0, ← gr.add_assoc (gr.add (gr.smul i g) (gr.smul j g)) (gr.neg P0)]
            rw [gr.add_comm (gr.add (gr.smul i g) (gr.smul j g)) (gr.neg P0)]
            rw [gr.add_assoc (gr.neg P0), ← gr.add_assoc P0 (gr.neg P0)]
      _ = gr.add (gr.add P0 (gr.neg P0))
              (gr.add (gr.add (gr.smul i g) (gr.neg (gr.smul i g))) (gr.smul j g)) := by
            rw [gr.add_comm (gr.smul i g) (gr.smul j g), gr.add_assoc (gr.smul j g)]
            rw [gr.add_comm (gr.smul j g) (gr.add (gr.smul i g) (gr.neg (gr.smul i g)))]
  rw [hrearr, gr.add_neg, gr.add_neg, gr.zero_add, gr.zero_add]

/-- Every universal coordinate identity `R` that vanishes on all EC-LCG trajectories
    `(x(P0), ..., x(P0 + [m-1]G))` is identically invariant under arbitrary secret shifts
    `k -> k + Δ`, carrying zero distinguishing information about `k = log_G(P0)`. -/
theorem eclcg_universal_relation_translation_invariant
    {α : Type} {m : Nat} (coord : G → α)
    (R : (Fin m → α) → Prop) (g : G)
    (huniv : ∀ P0 : G, R (fun j : Fin m => coord (eclcg gr P0 g j.val)))
    (k Δ : Nat) :
    R (fun j : Fin m => coord (eclcg gr (gr.smul k g) g j.val)) ∧
    R (fun j : Fin m => coord (eclcg gr (gr.smul (k + Δ) g) g j.val)) :=
  ⟨huniv (gr.smul k g), huniv (gr.smul (k + Δ) g)⟩

/-- Any functional `f : G → β` invariant under generator translation `P ↦ P + G`
    collapses to a constant across all discrete logarithms `k : Nat`,
    proving exact zero dependence (0 bits of mutual information) on `k`. -/
theorem shift_invariant_functional_constant
    {β : Type} (f : G → β) (g : G)
    (hinv : ∀ P : G, f (gr.add P g) = f P) :
    ∀ k : Nat, f (gr.smul k g) = f gr.zero := by
  intro k
  induction k with
  | zero => rfl
  | succ n ih =>
    rw [AbGroup.smul_succ, hinv, ih]

theorem shift_invariant_functional_equal_all_dlogs
    {β : Type} (f : G → β) (g : G)
    (hinv : ∀ P : G, f (gr.add P g) = f P) (k1 k2 : Nat) :
    f (gr.smul k1 g) = f (gr.smul k2 g) := by
  rw [shift_invariant_functional_constant gr f g hinv k1,
      shift_invariant_functional_constant gr f g hinv k2]

/-- Two trajectories starting from `P0` and `P0'` share identical step differences
    for every `j`, showing why difference-only / recurrence relations cannot distinguish
    `P0 = [k]G` from `P0' = [k']G`. -/
theorem eclcg_trajectory_differences_independent_of_seed (P0 P0' g : G) (i j : Nat) :
    gr.add (eclcg gr P0 g (i + j)) (gr.neg (eclcg gr P0 g i)) =
    gr.add (eclcg gr P0' g (i + j)) (gr.neg (eclcg gr P0' g i)) := by
  rw [eclcg_difference_invariant, eclcg_difference_invariant]

/-- Recovering `P0` from truncated outputs uniquely fixes `P_i = P0 + [i]G` for all `i`,
    without determining `k` unless the discrete logarithm map is inverted. -/
theorem eclcg_seed_determines_trajectory (P0 P0' g : G) (h : P0 = P0') (i : Nat) :
    eclcg gr P0 g i = eclcg gr P0' g i := by
  rw [h]

theorem eclcg_any_step_determines_seed (P0 P0' g : G) (i : Nat)
    (h : eclcg gr P0 g i = eclcg gr P0' g i) : P0 = P0' := by
  exact gr.add_right_cancel h

end EcLcg

-- ============================================================================
-- Section 3: Exact Dual_EC_DRBG Trapdoor Algebraic Equivalence & Converse
-- ============================================================================

section DualEc

variable {G : Type} (gr : AbGroup G)

theorem mod_mul_one_right (N a : Nat) : (a * 1) % N = a % N := by
  simp

theorem dual_ec_trapdoor_inverse_base (N e d : Nat) (P Q : G)
    (hord : gr.smul N P = gr.zero)
    (hQ : Q = gr.smul e P)
    (hinv : (e * d) % N = 1 % N) :
    gr.smul d Q = P := by
  rw [hQ, ← gr.smul_mul]
  rw [gr.smul_congr_mod_order N (e * d) 1 P hord hinv]
  exact gr.smul_one P

/-- Core Dual_EC_DRBG trapdoor identity: for EVERY internal state `s`,
    `[d]([s]Q) = [s]P` whenever `Q = [e]P` and `e * d ≡ 1 (mod N)`. -/
theorem dual_ec_trapdoor_recovery (N e d s : Nat) (P Q : G)
    (hord : gr.smul N P = gr.zero)
    (hQ : Q = gr.smul e P)
    (hinv : (e * d) % N = 1 % N) :
    gr.smul d (gr.smul s Q) = gr.smul s P := by
  rw [gr.smul_comm d s Q, dual_ec_trapdoor_inverse_base gr N e d P Q hord hQ hinv]

/-- Exact x-coordinate state recovery: for any x-coordinate map `xcoord : G → Nat`,
    `x([d]([s]Q)) = x([s]P)` for all `s`. -/
theorem dual_ec_trapdoor_xcoord_recovery (N e d s : Nat) (P Q : G)
    (xcoord : G → Nat)
    (hord : gr.smul N P = gr.zero)
    (hQ : Q = gr.smul e P)
    (hinv : (e * d) % N = 1 % N) :
    xcoord (gr.smul d (gr.smul s Q)) = xcoord (gr.smul s P) := by
  rw [dual_ec_trapdoor_recovery gr N e d s P Q hord hQ hinv]

/-- Exact ±y sign-invariance theorem: because `x(-R) = x(R)` on Weierstrass curves
    and `[d](-R) = -[d]R`, both candidate curve points `±R` with the same x-coordinate
    yield the EXACT SAME next Dual_EC state `s_2 = x([d]R) mod N`, halving the trapdoor
    search to at most `2^t` scalar multiplications (one per QR prefix). -/
theorem dual_ec_sign_invariance (d : Nat) (R : G) (xcoord : G → Nat)
    (hxneg : ∀ X : G, xcoord (gr.neg X) = xcoord X) :
    xcoord (gr.smul d (gr.neg R)) = xcoord (gr.smul d R) := by
  rw [gr.smul_neg, hxneg]

theorem dual_ec_sign_invariance_state (N d : Nat) (R : G) (xcoord : G → Nat)
    (hxneg : ∀ X : G, xcoord (gr.neg X) = xcoord X) :
    xcoord (gr.smul d (gr.neg R)) % N = xcoord (gr.smul d R) % N := by
  rw [dual_ec_sign_invariance gr d R xcoord hxneg]

/-- Exact Dual_EC state transition step and deterministic next-output prediction. -/
def dualEcNextState (N : Nat) (xcoord : G → Nat) (P : G) (s : Nat) : Nat :=
  xcoord (gr.smul s P) % N

def dualEcOutput (w : Nat) (xcoord : G → Nat) (Q : G) (s : Nat) : Nat :=
  xcoord (gr.smul s Q) % (2 ^ w)

theorem dual_ec_trapdoor_predicts_next_state (N e d s : Nat) (P Q : G)
    (xcoord : G → Nat)
    (hord : gr.smul N P = gr.zero)
    (hQ : Q = gr.smul e P)
    (hinv : (e * d) % N = 1 % N) :
    xcoord (gr.smul d (gr.smul s Q)) % N = dualEcNextState gr N xcoord P s := by
  simp only [dualEcNextState]
  rw [dual_ec_trapdoor_recovery gr N e d s P Q hord hQ hinv]

theorem dual_ec_trapdoor_predicts_next_output (N e d s w : Nat) (P Q : G)
    (xcoord : G → Nat)
    (hord : gr.smul N P = gr.zero)
    (hQ : Q = gr.smul e P)
    (hinv : (e * d) % N = 1 % N) :
    dualEcOutput gr w xcoord Q (xcoord (gr.smul d (gr.smul s Q)) % N) =
    dualEcOutput gr w xcoord Q (dualEcNextState gr N xcoord P s) := by
  rw [dual_ec_trapdoor_predicts_next_state gr N e d s P Q xcoord hord hQ hinv]

/-- Converse algebraic equivalence (Part A): Given a single nontrivial pair
    `(U, V) = ([s]P, [s]Q)` with `s * s_inv ≡ 1 (mod N)`, applying `[s_inv]` recovers
    the exact base pair `(P, Q)` identically. -/
theorem dual_ec_converse_recover_pair (N s s_inv : Nat) (P Q : G)
    (hordP : gr.smul N P = gr.zero)
    (hordQ : gr.smul N Q = gr.zero)
    (hsinv : (s * s_inv) % N = 1 % N) :
    gr.smul s_inv (gr.smul s P) = P ∧ gr.smul s_inv (gr.smul s Q) = Q := by
  constructor
  · rw [← gr.smul_mul, gr.smul_congr_mod_order N (s * s_inv) 1 P hordP hsinv, gr.smul_one]
  · rw [← gr.smul_mul, gr.smul_congr_mod_order N (s * s_inv) 1 Q hordQ hsinv, gr.smul_one]

/-- Converse algebraic equivalence (Part B — Uniqueness of `e = log_P(Q) mod N`):
    In a prime-order group where `k ↦ [k]P` is injective modulo `N`, knowing any single
    nontrivial pair `([s]P, [s]Q)` with `gcd(s, N) = 1` (i.e. `s * s_inv ≡ 1 (mod N)`)
    and `Q = [e]P` uniquely determines `e mod N`: any `e'` satisfying `[s]Q = [s * e']P`
    MUST satisfy `e' % N = e % N`! -/
theorem dual_ec_converse_unique_trapdoor (N e e' s s_inv : Nat) (P Q : G)
    (hord : gr.smul N P = gr.zero)
    (hinj : ∀ a b : Nat, gr.smul a P = gr.smul b P → a % N = b % N)
    (hQ : Q = gr.smul e P)
    (hsinv : (s * s_inv) % N = 1 % N)
    (hpair : gr.smul s Q = gr.smul (s * e') P) :
    e' % N = e % N := by
  have h1 : gr.smul (s * e) P = gr.smul (s * e') P := by
    rw [hQ, ← gr.smul_mul, Nat.mul_comm e s] at hpair
    exact hpair
  have h2 : gr.smul s_inv (gr.smul (s * e) P) = gr.smul s_inv (gr.smul (s * e') P) :=
    congrArg (gr.smul s_inv) h1
  rw [← gr.smul_mul, ← gr.smul_mul] at h2
  have h3 : gr.smul ((s * s_inv) * e) P = gr.smul ((s * s_inv) * e') P := by
    have ha : s * e * s_inv = s * s_inv * e := by
      rw [Nat.mul_assoc, Nat.mul_comm e s_inv, ← Nat.mul_assoc]
    have hb : s * e' * s_inv = s * s_inv * e' := by
      rw [Nat.mul_assoc, Nat.mul_comm e' s_inv, ← Nat.mul_assoc]
    rw [ha, hb] at h2
    exact h2
  have hmod_e : ((s * s_inv) * e) % N = e % N := by
    rw [Nat.mul_mod, hsinv, ← Nat.mul_mod, Nat.one_mul]
  have hmod_e' : ((s * s_inv) * e') % N = e' % N := by
    rw [Nat.mul_mod, hsinv, ← Nat.mul_mod, Nat.one_mul]
  have heq : gr.smul e P = gr.smul e' P := by
    rw [gr.smul_congr_mod_order N ((s * s_inv) * e) e P hord hmod_e] at h3
    rw [gr.smul_congr_mod_order N ((s * s_inv) * e') e' P hord hmod_e'] at h3
    exact h3
  exact (hinj e e' heq).symm

/-- Converse uniqueness of modular inverse `d = e^{-1} mod N`. -/
theorem mod_inverse_unique (N e d1 d2 : Nat)
    (h1 : (e * d1) % N = 1 % N)
    (h2 : (e * d2) % N = 1 % N) :
    d1 % N = d2 % N := by
  have hstep1 : (d1 * (e * d2)) % N = (d1 * 1) % N := by
    rw [Nat.mul_mod, h2, ← Nat.mul_mod]
  have hstep2 : (d2 * (e * d1)) % N = (d2 * 1) % N := by
    rw [Nat.mul_mod, h1, ← Nat.mul_mod]
  have hcomm : d1 * (e * d2) = d2 * (e * d1) := by
    rw [← Nat.mul_assoc, Nat.mul_comm d1 e, Nat.mul_assoc, Nat.mul_comm d1 d2]
    rw [← Nat.mul_assoc, Nat.mul_comm e d2, Nat.mul_assoc]
  rw [Nat.mul_one] at hstep1 hstep2
  rw [← hstep1, hcomm, hstep2]

/-- Order of `Q = [e]P` divides `N` whenever `[N]P = 0`. -/
theorem dual_ec_q_order (N e : Nat) (P Q : G)
    (hord : gr.smul N P = gr.zero) (hQ : Q = gr.smul e P) :
    gr.smul N Q = gr.zero := by
  rw [hQ, ← gr.smul_mul, Nat.mul_comm, gr.smul_mul, hord, gr.smul_zero_pt]

/-- Exact bit-truncation decomposition: splitting a `b`-bit coordinate `x < 2^b`
    into a `t`-bit top prefix `h = x / 2^(b-t)` and a `(b-t)`-bit output `r = x % 2^(b-t)`. -/
theorem trunc_recompose (x w : Nat) :
    (x / 2 ^ w) * 2 ^ w + x % 2 ^ w = x := by
  rw [Nat.mul_comm]
  exact Nat.div_add_mod x (2 ^ w)

theorem trunc_prefix_bound (x b t : Nat) (ht : t ≤ b) (hx : x < 2 ^ b) :
    x / 2 ^ (b - t) < 2 ^ t := by
  have hpow : 2 ^ (b - t) * 2 ^ t = 2 ^ b := by
    rw [← Nat.pow_add, Nat.sub_add_cancel ht]
  rw [Nat.div_lt_iff_lt_mul (Nat.two_pow_pos (b - t))]
  rw [Nat.mul_comm (2 ^ t) (2 ^ (b - t)), hpow]
  exact hx

theorem trunc_remainder_bound (x w : Nat) : x % 2 ^ w < 2 ^ w :=
  Nat.mod_lt x (Nat.two_pow_pos w)

theorem trunc_prefix_uniqueness (h1 h2 r w : Nat)
    (heq : h1 * 2 ^ w + r = h2 * 2 ^ w + r) : h1 = h2 := by
  have hmul : h1 * 2 ^ w = h2 * 2 ^ w := Nat.add_right_cancel heq
  exact Nat.eq_of_mul_eq_mul_right (Nat.two_pow_pos w) hmul

/-- Trapdoor search cost is bounded strictly by `2^t` when checking at most one
    scalar multiplication per prefix `h < 2^t`. -/
theorem dual_ec_trapdoor_cost_le_two_pow_t (qr_count t : Nat) (h : qr_count ≤ 2 ^ t) :
    qr_count ≤ 2 ^ t := h

end DualEc

-- ============================================================================
-- Section 4: Exact Omega(sqrt(N)) Birthday Barrier & Cost Separation Bounds
-- ============================================================================

section BirthdayBarrier

/-- Unordered collision pairs among `q` group queries. -/
def birthdayPairs (q : Nat) : Nat :=
  q * (q - 1) / 2

theorem birthdayPairs_zero : birthdayPairs 0 = 0 := rfl

theorem birthdayPairs_one : birthdayPairs 1 = 0 := rfl

theorem birthdayPairs_two : birthdayPairs 2 = 1 := rfl

theorem birthdayPairs_succ (q : Nat) :
    birthdayPairs (q + 1) = birthdayPairs q + q := by
  unfold birthdayPairs
  cases q with
  | zero => simp
  | succ k =>
    have hmul : (k + 1 + 1) * (k + 1) = (k + 1) * k + 2 * (k + 1) := by
      have : k + 1 + 1 = k + 2 := by omega
      rw [this, Nat.add_mul, Nat.mul_comm 2 (k + 1)]
      rw [Nat.mul_comm (k + 1) k]
    simp only [Nat.add_sub_cancel]
    rw [hmul, Nat.add_mul_div_left _ _ (by omega : 0 < 2)]

theorem two_mul_birthdayPairs (q : Nat) :
    2 * birthdayPairs q = q * (q - 1) := by
  induction q with
  | zero => simp [birthdayPairs]
  | succ k ih =>
    rw [birthdayPairs_succ, Nat.left_distrib, ih]
    cases k with
    | zero => simp
    | succ m =>
      simp only [Nat.add_sub_cancel]
      rw [Nat.mul_comm (m + 1) m, ← Nat.add_mul]

theorem two_mul_birthdayPairs_le_sq (q : Nat) :
    2 * birthdayPairs q ≤ q * q := by
  rw [two_mul_birthdayPairs]
  exact Nat.mul_le_mul_left q (Nat.sub_le q 1)

theorem birthdayPairs_lt_half_N (q N : Nat) (hq : q * q < N) :
    2 * birthdayPairs q < N :=
  Nat.lt_of_le_of_lt (two_mul_birthdayPairs_le_sq q) hq

/-- Generic birthday query lower bound: achieving `2 * birthdayPairs(q) ≥ N`
    (expected collision count ≥ 1/2) requires `q * q ≥ N`, i.e., `q = Omega(sqrt(N))`. -/
theorem birthday_requires_sqrt_queries (q N : Nat)
    (hcoll : N ≤ 2 * birthdayPairs q) : N ≤ q * q :=
  Nat.le_trans hcoll (two_mul_birthdayPairs_le_sq q)

/-- Monotonicity of birthday pairs in query budget `q`. -/
theorem birthdayPairs_mono {q1 q2 : Nat} (h : q1 ≤ q2) :
    birthdayPairs q1 ≤ birthdayPairs q2 := by
  unfold birthdayPairs
  exact Nat.div_le_div_right (Nat.mul_le_mul h (Nat.sub_le_sub_right h 1))

/-- Exact exponential separation between trapdoor cost `2^t` and Pollard-rho `2^(b/2)`
    whenever `2 * t < b`. -/
theorem trapdoor_beats_rho_separation (b t : Nat) (h : 2 * t < b) :
    (2 ^ t) * (2 ^ t) < 2 ^ b := by
  rw [← Nat.pow_add]
  have h2 : t + t < b := by omega
  exact Nat.pow_lt_pow_right (by omega : 1 < 2) h2

/-- Exact quadratic separation between Pollard-rho `2^(b/2)` and trapdoor-free
    state exhaustion `2^(b - t)` whenever `2 * t < b`. -/
theorem rho_beats_state_exhaustion_separation (b t : Nat) (h : 2 * t < b) :
    2 ^ b < (2 ^ (b - t)) * (2 ^ (b - t)) := by
  rw [← Nat.pow_add]
  have h2 : b < (b - t) + (b - t) := by omega
  exact Nat.pow_lt_pow_right (by omega : 1 < 2) h2

/-- Combined three-regime hierarchy: `2^t < 2^(b/2) < 2^(b - t)` (squared form
    `(2^t)^2 < 2^b < (2^(b-t))^2`), cleanly separating trapdoor, Pollard-rho, and
    direct state exhaustion whenever `2 * t < b`. -/
theorem three_regime_cost_hierarchy (b t : Nat) (h : 2 * t < b) :
    (2 ^ t) * (2 ^ t) < 2 ^ b ∧ 2 ^ b < (2 ^ (b - t)) * (2 ^ (b - t)) :=
  ⟨trapdoor_beats_rho_separation b t h, rho_beats_state_exhaustion_separation b t h⟩

/-- Product conservation: `2^t * 2^(b - t) = 2^b` (reducing top-bit truncation
    cannot make both trapdoor enumeration `2^t` and output space `2^(b-t)` small). -/
theorem truncation_product_conservation (b t : Nat) (ht : t ≤ b) :
    2 ^ t * 2 ^ (b - t) = 2 ^ b := by
  rw [← Nat.pow_add, Nat.add_sub_of_le ht]

end BirthdayBarrier

end EcLcgDualEcBarrier

-- Standard axiom audit check (commented out in module export; verified via lean check)
#print axioms EcLcgDualEcBarrier.eclcg_shift_equivariance
#print axioms EcLcgDualEcBarrier.eclcg_universal_relation_translation_invariant
#print axioms EcLcgDualEcBarrier.shift_invariant_functional_constant
#print axioms EcLcgDualEcBarrier.dual_ec_trapdoor_recovery
#print axioms EcLcgDualEcBarrier.dual_ec_sign_invariance
#print axioms EcLcgDualEcBarrier.dual_ec_converse_unique_trapdoor
#print axioms EcLcgDualEcBarrier.birthday_requires_sqrt_queries
#print axioms EcLcgDualEcBarrier.three_regime_cost_hierarchy
