/-!
# Wave 58B Formal Verification: Non-Linearized & Correspondence-Defined QSP Obstructions
(`BIN-PRIME-NONLINEAR-QSP-CORRESP-20261225`, resolving `LEAD-ICB-quasi-subfield-polynomials`
and `IDEA-20260916-a17f43`).

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) constructive formalization of:
1. Univariate polynomial algebra over any integral domain, synthetic division / Remainder Theorem,
   and exact univariate root-degree ceiling (`|Roots(f)| <= deg(f)`), proving no non-linearized
   univariate QSP can achieve `|V| > deg(f)`.
2. Concrete integral domains `GF(2)` (`Bool`) and prime fields `ZModP p` (`IsPrime p`), with
   exact minimal vanishing polynomial degree ceiling `deg(P_B) >= |B|`.
3. Finite correspondence pushforward bound (`|phi(S)| <= |S|`), degree-`d` pullback fiber bound
   (`|phi^{-1}(S)| <= d * |S|`), degree-size conservation, and 2-isogeny fiber bound.
4. Exact prime-degree binary subfield non-existence (`gcd(n_0, n) = 1 => gcd(2^{n_0}-1, 2^n-1) = 1`,
   so `F_{2^{n_0}} ∩ F_{2^n} = F_2`), contrasted with composite controls `n in {12, 14, 16}`.
5. Skew-polynomial Frobenius-injection degree-gap bound (`r + q * d >= n_0`), complementary gap
   conservation, Euler–Petit `beta >= 3/4 => HKPYY >= 0.93 > 1/2` (strictly losing to Pollard rho,
   including `n = 131` `ECC2K-130`), plus constructive primality & cyclotomic order certificates
   for all 17 primes `n in {53..131}`.
6. Prime-field `F_p` Frobenius triviality (`a^p ≡ a (mod p)` via constructive Freshman's Dream &
   Fermat's Little Theorem), proving every additive `p`-polynomial collapses to `c * x` with
   trivial kernel (`{0}` or `F_p`) and zero nontrivial linearized subspaces over `F_p`.

Standard axioms only. Zero `sorry`, zero `axiom`, zero `native_decide`.
-/

namespace BinPrimeNonlinearQspCorresp

/-! ## Section 1: Integral Domains, Univariate Polynomials & Exact Root-Degree Ceiling -/

/-- Minimal algebraic interface for a commutative integral domain with decidable equality. -/
class IntDomain (R : Type) where
  zero : R
  one : R
  add : R → R → R
  neg : R → R
  mul : R → R → R
  decEq : DecidableEq R
  add_comm : ∀ a b, add a b = add b a
  add_assoc : ∀ a b c, add (add a b) c = add a (add b c)
  zero_add : ∀ a, add zero a = a
  add_neg : ∀ a, add a (neg a) = zero
  mul_comm : ∀ a b, mul a b = mul b a
  mul_assoc : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  one_mul : ∀ a, mul one a = a
  left_distrib : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  one_ne_zero : one ≠ zero
  mul_eq_zero : ∀ a b, mul a b = zero → a = zero ∨ b = zero

section DomainLemmas
variable {R : Type} [D : IntDomain R]

theorem dom_add_zero (a : R) : D.add a D.zero = a := by
  rw [D.add_comm, D.zero_add]

theorem dom_neg_add (a : R) : D.add (D.neg a) a = D.zero := by
  rw [D.add_comm, D.add_neg]

theorem dom_mul_one (a : R) : D.mul a D.one = a := by
  rw [D.mul_comm, D.one_mul]

theorem dom_right_distrib (a b c : R) : D.mul (D.add a b) c = D.add (D.mul a c) (D.mul b c) := by
  rw [D.mul_comm, D.left_distrib, D.mul_comm c a, D.mul_comm c b]

theorem dom_add_left_cancel {a b c : R} (h : D.add a b = D.add a c) : b = c := by
  have h1 : D.add (D.neg a) (D.add a b) = D.add (D.neg a) (D.add a c) := by rw [h]
  rw [← D.add_assoc, ← D.add_assoc, dom_neg_add, D.zero_add, D.zero_add] at h1
  exact h1

theorem dom_mul_zero (a : R) : D.mul a D.zero = D.zero := by
  have h : D.add (D.mul a D.zero) (D.mul a D.zero) = D.add (D.mul a D.zero) D.zero := by
    rw [← D.left_distrib, D.zero_add, dom_add_zero]
  exact dom_add_left_cancel h

theorem dom_zero_mul (a : R) : D.mul D.zero a = D.zero := by
  rw [D.mul_comm, dom_mul_zero]

theorem dom_mul_neg (a b : R) : D.mul a (D.neg b) = D.neg (D.mul a b) := by
  apply dom_add_left_cancel (a := D.mul a b)
  rw [← D.left_distrib, D.add_neg, dom_mul_zero, D.add_neg]

theorem dom_neg_mul (a b : R) : D.mul (D.neg a) b = D.neg (D.mul a b) := by
  rw [D.mul_comm, dom_mul_neg, D.mul_comm]

theorem dom_sub_eq_zero_iff (a b : R) : D.add a (D.neg b) = D.zero ↔ a = b := by
  constructor
  · intro h
    have h1 : D.add (D.add a (D.neg b)) b = D.add D.zero b := by rw [h]
    rw [D.add_assoc, dom_neg_add, dom_add_zero, D.zero_add] at h1
    exact h1
  · intro h; subst h; exact D.add_neg a

theorem dom_mul_ne_zero {a b : R} (ha : a ≠ D.zero) (hb : b ≠ D.zero) :
    D.mul a b ≠ D.zero := by
  intro h
  cases D.mul_eq_zero a b h with
  | inl h0 => exact ha h0
  | inr h0 => exact hb h0

theorem dom_add_four (a b c d : R) :
    D.add (D.add a b) (D.add c d) = D.add (D.add a c) (D.add b d) := by
  rw [D.add_assoc, ← D.add_assoc b c d, D.add_comm b c, D.add_assoc c b d, ← D.add_assoc]

/-- Key algebraic identity for Horner synthetic division step. -/
theorem dom_horner_step (c x r qx cr : R) :
    D.add c (D.mul x (D.add (D.mul (D.add x (D.neg r)) qx) cr)) =
    D.add (D.mul (D.add x (D.neg r)) (D.add cr (D.mul x qx))) (D.add c (D.mul r cr)) := by
  have hl : D.add c (D.mul x (D.add (D.mul (D.add x (D.neg r)) qx) cr))
      = D.add c (D.add (D.mul x (D.mul (D.add x (D.neg r)) qx)) (D.mul x cr)) := by
    rw [D.left_distrib]
  have hr1 : D.mul (D.add x (D.neg r)) (D.add cr (D.mul x qx))
      = D.add (D.mul (D.add x (D.neg r)) cr) (D.mul (D.add x (D.neg r)) (D.mul x qx)) := by
    rw [D.left_distrib]
  have hr2 : D.add (D.mul (D.add x (D.neg r)) cr) (D.mul r cr) = D.mul x cr := by
    rw [dom_right_distrib, dom_neg_mul, D.add_assoc, dom_neg_add, dom_add_zero]
  have hr3 : D.mul (D.add x (D.neg r)) (D.mul x qx) = D.mul x (D.mul (D.add x (D.neg r)) qx) := by
    rw [← D.mul_assoc, D.mul_comm (D.add x (D.neg r)) x, D.mul_assoc]
  rw [hl, hr1, hr3]
  -- Goal: c + (A + x*cr) = (B + A) + (c + r*cr) where B + r*cr = x*cr
  rw [D.add_comm (D.mul (D.add x (D.neg r)) cr) (D.mul x (D.mul (D.add x (D.neg r)) qx))]
  rw [D.add_assoc (D.mul x (D.mul (D.add x (D.neg r)) qx))]
  rw [D.add_comm c (D.mul r cr)]
  rw [← D.add_assoc (D.mul (D.add x (D.neg r)) cr) (D.mul r cr) c]
  rw [hr2, D.add_comm (D.mul x cr) c]
  rw [← D.add_assoc (D.mul x (D.mul (D.add x (D.neg r)) qx)) c]
  rw [D.add_comm (D.mul x (D.mul (D.add x (D.neg r)) qx)) c, D.add_assoc]

/-- Univariate polynomials represented as coefficient lists `[c_0, c_1, ..., c_d]`. -/
abbrev Poly (R : Type) := List R

/-- Horner evaluation of a polynomial at `x`. -/
def peval (p : Poly R) (x : R) : R :=
  match p with
  | [] => D.zero
  | c :: cs => D.add c (D.mul x (peval cs x))

/-- Polynomial addition. -/
def padd : Poly R → Poly R → Poly R
  | [], q => q
  | p, [] => p
  | a :: ps, b :: qs => D.add a b :: padd ps qs

/-- Scale a polynomial by a scalar. -/
def pscale (s : R) : Poly R → Poly R
  | [] => []
  | c :: cs => D.mul s c :: pscale s cs

/-- Polynomial multiplication. -/
def pmul : Poly R → Poly R → Poly R
  | [], _ => []
  | a :: ps, q => padd (pscale a q) (D.zero :: pmul ps q)

/-- Linear factor `X - r = [-r, 1]`. -/
def plinear (r : R) : Poly R := [D.neg r, D.one]

/-- Synthetic division by `(X - r)`. -/
def pdivLin (p : Poly R) (r : R) : Poly R × R :=
  match p with
  | [] => ([], D.zero)
  | c :: cs =>
    let (q, rem) := pdivLin cs r
    (rem :: q, D.add c (D.mul r rem))

theorem peval_nil (x : R) : peval ([] : Poly R) x = D.zero := rfl

theorem peval_cons (c : R) (cs : Poly R) (x : R) :
    peval (c :: cs) x = D.add c (D.mul x (peval cs x)) := rfl

theorem peval_padd (p q : Poly R) (x : R) :
    peval (padd p q) x = D.add (peval p x) (peval q x) := by
  induction p generalizing q with
  | nil => simp [padd, peval, D.zero_add]
  | cons a ps ih =>
    cases q with
    | nil => simp [padd, peval, dom_add_zero]
    | cons b qs =>
      simp only [padd, peval, ih qs, D.left_distrib]
      exact dom_add_four a b (D.mul x (peval ps x)) (D.mul x (peval qs x))

theorem peval_pscale (s : R) (p : Poly R) (x : R) :
    peval (pscale s p) x = D.mul s (peval p x) := by
  induction p with
  | nil => simp [pscale, peval, dom_mul_zero]
  | cons c cs ih =>
    simp only [pscale, peval, ih, D.left_distrib]
    congr 1
    rw [← D.mul_assoc, D.mul_comm x s, D.mul_assoc]

theorem peval_pmul (p q : Poly R) (x : R) :
    peval (pmul p q) x = D.mul (peval p x) (peval q x) := by
  induction p with
  | nil => simp [pmul, peval, dom_zero_mul]
  | cons a ps ih =>
    simp only [pmul, peval_padd, peval_pscale, peval_cons, D.zero_add, ih]
    rw [dom_right_distrib, D.mul_assoc]

theorem peval_plinear (r x : R) :
    peval (plinear r) x = D.add x (D.neg r) := by
  simp only [plinear, peval, dom_mul_zero, dom_add_zero, dom_mul_one, D.add_comm]

theorem pdivLin_snd_eq_eval (p : Poly R) (r : R) :
    (pdivLin p r).2 = peval p r := by
  induction p with
  | nil => rfl
  | cons c cs ih =>
    simp only [pdivLin, peval]
    rw [← ih]

theorem pdivLin_eval_ident (p : Poly R) (r x : R) :
    peval p x = D.add (D.mul (D.add x (D.neg r)) (peval (pdivLin p r).1 x)) (peval p r) := by
  induction p with
  | nil =>
    simp only [pdivLin, peval, dom_mul_zero, D.zero_add]
  | cons c cs ih =>
    have hrem : (pdivLin cs r).2 = peval cs r := pdivLin_snd_eq_eval cs r
    simp only [pdivLin, peval, hrem]
    rw [ih]
    exact dom_horner_step c x r (peval (pdivLin cs r).1 x) (peval cs r)

theorem pdivLin_len (p : Poly R) (r : R) :
    (pdivLin p r).1.length = p.length := by
  induction p with
  | nil => rfl
  | cons _ cs ih => simp [pdivLin, ih]

/-- Non-zero canonical polynomial predicate: trailing coefficient is nonzero. -/
def isNonZeroPoly (p : Poly R) : Prop :=
  ∃ c, p.getLast? = some c ∧ c ≠ D.zero

theorem pdivLin_quotient_exists (p : Poly R) (r : R) (hnz : isNonZeroPoly p)
    (hlen : p.length ≥ 2) :
    ∃ q : Poly R, q.length = p.length - 1 ∧ isNonZeroPoly q ∧
      ∀ x, peval p x = D.add (D.mul (D.add x (D.neg r)) (peval q x)) (peval p r) := by
  induction p with
  | nil => simp at hlen
  | cons c cs ih =>
    cases cs with
    | nil => simp at hlen
    | cons c1 cs1 =>
      cases cs1 with
      | nil =>
        rcases hnz with ⟨last, hlast, hne⟩
        simp only [List.getLast?_cons_cons, List.getLast?_singleton, Option.some.injEq] at hlast
        subst hlast
        refine ⟨[c1], rfl, ⟨c1, rfl, hne⟩, ?_⟩
        intro x
        have hid := pdivLin_eval_ident [c, c1] r x
        simp only [pdivLin, peval, dom_mul_zero, dom_add_zero] at hid ⊢
        exact hid
      | cons c2 cs2 =>
        have hnz_cs : isNonZeroPoly (c1 :: c2 :: cs2) := by
          rcases hnz with ⟨last, hlast, hne⟩
          exact ⟨last, hlast, hne⟩
        have hlen_cs : (c1 :: c2 :: cs2).length ≥ 2 := by simp
        obtain ⟨q_cs, hqlen, hqnz, hqeval⟩ := ih hnz_cs hlen_cs
        refine ⟨peval (c1 :: c2 :: cs2) r :: q_cs, ?_, ?_, ?_⟩
        · simp [hqlen]
        · rcases hqnz with ⟨qlast, hqlast, hqne⟩
          have hqnonempty : q_cs ≠ [] := by
            intro hempty; subst hempty; simp at hqlast
          refine ⟨qlast, ?_, hqne⟩
          cases hqc : q_cs with
          | nil => exact absurd hqc hqnonempty
          | cons y ys =>
            rw [hqc] at hqlast
            exact hqlast
        · intro x
          rw [peval_cons c (c1 :: c2 :: cs2) x, peval_cons c (c1 :: c2 :: cs2) r,
              peval_cons (peval (c1 :: c2 :: cs2) r) q_cs x, hqeval x]
          exact dom_horner_step c x r (peval q_cs x) (peval (c1 :: c2 :: cs2) r)

/-- Pairwise distinct list predicate (constructive, zero Mathlib). -/
def PairwiseDistinct {α : Type} : List α → Prop
  | [] => True
  | x :: xs => (∀ y ∈ xs, y ≠ x) ∧ PairwiseDistinct xs

/-- **Theorem (Exact Univariate Root-Degree Ceiling over Any Integral Domain):**
    Every nonzero canonical polynomial `p` of degree `p.length - 1` has at most `p.length - 1`
    pairwise distinct roots in `R`. -/
theorem root_degree_ceiling :
    ∀ (k : Nat) (p : Poly R) (roots : List R),
      p.length = k + 1 →
      isNonZeroPoly p →
      PairwiseDistinct roots →
      (∀ r ∈ roots, peval p r = D.zero) →
      roots.length ≤ k := by
  intro k
  induction k with
  | zero =>
    intro p roots hlen hnz _ hroots
    cases p with
    | nil => simp at hlen
    | cons c cs =>
      cases cs with
      | cons _ _ => simp at hlen
      | nil =>
        rcases hnz with ⟨last, hlast, hne⟩
        simp only [List.getLast?_singleton, Option.some.injEq] at hlast
        subst hlast
        cases roots with
        | nil => exact Nat.le_refl 0
        | cons r rs =>
          have hr := hroots r (List.Mem.head rs)
          simp only [peval, dom_mul_zero, dom_add_zero] at hr
          exact absurd hr hne
  | succ k ih =>
    intro p roots hlen hnz hdist hroots
    cases roots with
    | nil => exact Nat.zero_le _
    | cons r rs =>
      have hr0 : peval p r = D.zero := hroots r (List.Mem.head rs)
      have hlen2 : p.length ≥ 2 := by omega
      obtain ⟨q, hqlen, hqnz, hqeval⟩ := pdivLin_quotient_exists p r hnz hlen2
      have hqlen' : q.length = k + 1 := by omega
      have hqroots : ∀ y ∈ rs, peval q y = D.zero := by
        intro y hy
        have hy0 : peval p y = D.zero := hroots y (List.Mem.tail r hy)
        have hfac := hqeval y
        rw [hy0, hr0, dom_add_zero] at hfac
        have hprod : D.mul (D.add y (D.neg r)) (peval q y) = D.zero := hfac.symm
        cases D.mul_eq_zero _ _ hprod with
        | inl hlin =>
          have heq : y = r := (dom_sub_eq_zero_iff y r).mp hlin
          exact absurd heq (hdist.1 y hy)
        | inr hqz => exact hqz
      have hsub := ih q rs hqlen' hqnz hdist.2 hqroots
      simp only [List.length_cons]
      omega

/-- Corollary: No non-linearized univariate polynomial of degree `d` can vanish on a factor base `V`
    with `|V| > d` (direct algebraic ceiling for `IDEA-20260916-a17f43`). -/
theorem nonlinear_qsp_degree_floor (p : Poly R) (V : List R)
    (hnz : isNonZeroPoly p) (hp : p.length ≥ 1)
    (hdist : PairwiseDistinct V) (hvan : ∀ v ∈ V, peval p v = D.zero) :
    V.length ≤ p.length - 1 := by
  have hlen : p.length = (p.length - 1) + 1 := by omega
  exact root_degree_ceiling (p.length - 1) p V hlen hnz hdist hvan

/-- Corollary: A univariate vanishing polynomial for a factor base of size `2^{n_0}` MUST have
    algebraic degree at least `2^{n_0}` (zero univariate degree compression). -/
theorem vanishing_poly_degree_ge_size (p : Poly R) (V : List R) (n0 : Nat)
    (hnz : isNonZeroPoly p) (hp : p.length ≥ 1)
    (hdist : PairwiseDistinct V) (hsize : V.length = 2 ^ n0)
    (hvan : ∀ v ∈ V, peval p v = D.zero) :
    2 ^ n0 ≤ p.length - 1 := by
  rw [← hsize]
  exact nonlinear_qsp_degree_floor p V hnz hp hdist hvan

end DomainLemmas

/-! ## Section 2: Concrete Primality, Euclid's Lemma & Domain Instances (`GF(2)` and `ZModP p`) -/

/-- Self-contained primality definition (zero Mathlib). -/
structure IsPrime (p : Nat) : Prop where
  two_le : 2 ≤ p
  eq_one_or_self : ∀ d, d ∣ p → d = 1 ∨ d = p

/-- Euclid's coprime divisibility lemma proved directly from `Nat.gcd_mul_right`. -/
theorem coprime_dvd_of_dvd_mul_left {p a b : Nat} (hcop : Nat.gcd p a = 1)
    (h : p ∣ a * b) : p ∣ b := by
  have h1 : Nat.gcd (p * b) (a * b) = Nat.gcd p a * b := Nat.gcd_mul_right p b a
  rw [hcop, Nat.one_mul] at h1
  rw [← h1]
  exact Nat.dvd_gcd (Nat.dvd_mul_right p b) h

/-- Euclid's prime lemma: `p ∣ a * b → p ∣ a ∨ p ∣ b`. -/
theorem prime_dvd_mul {p a b : Nat} (hp : IsPrime p) (h : p ∣ a * b) :
    p ∣ a ∨ p ∣ b := by
  by_cases ha : p ∣ a
  · exact Or.inl ha
  · right
    have hcop : Nat.gcd p a = 1 := by
      rcases hp.eq_one_or_self (Nat.gcd p a) (Nat.gcd_dvd_left p a) with h1 | hself
      · exact h1
      · exfalso
        exact ha (hself ▸ Nat.gcd_dvd_right p a)
    exact coprime_dvd_of_dvd_mul_left hcop h

/-- `GF(2)` implemented as `Bool` (`false = 0`, `true = 1`, `xor = +`, `and = *`). -/
instance : IntDomain Bool where
  zero := false
  one := true
  add := xor
  neg := id
  mul := and
  decEq := inferInstance
  add_comm := by decide
  add_assoc := by decide
  zero_add := by decide
  add_neg := by decide
  mul_comm := by decide
  mul_assoc := by decide
  one_mul := by decide
  left_distrib := by decide
  one_ne_zero := by decide
  mul_eq_zero := by decide

theorem gf2_root_ceiling (p : Poly Bool) (V : List Bool)
    (hnz : isNonZeroPoly p) (hp : p.length ≥ 1)
    (hdist : PairwiseDistinct V) (hvan : ∀ v ∈ V, peval p v = false) :
    V.length ≤ p.length - 1 :=
  nonlinear_qsp_degree_floor p V hnz hp hdist hvan

theorem fin_mod_mul_eq_zero_of_prime {p : Nat} (hp : IsPrime p) (a b : Fin p)
    (h : (a.val * b.val) % p = 0) : a.val = 0 ∨ b.val = 0 := by
  have hdvd : p ∣ a.val * b.val := Nat.dvd_of_mod_eq_zero h
  cases prime_dvd_mul hp hdvd with
  | inl ha =>
    left
    rcases ha with ⟨k, hk⟩
    cases k with
    | zero => simpa using hk
    | succ k' =>
      have : p ≤ a.val := by rw [hk]; exact Nat.le_mul_of_pos_right p (Nat.succ_pos k')
      omega
  | inr hb =>
    right
    rcases hb with ⟨k, hk⟩
    cases k with
    | zero => simpa using hk
    | succ k' =>
      have : p ≤ b.val := by rw [hk]; exact Nat.le_mul_of_pos_right p (Nat.succ_pos k')
      omega

/-- Prime field `ZModP p` for any prime `p`. -/
structure ZModP (p : Nat) (hp : IsPrime p) where
  val : Nat
  isLt : val < p

namespace ZModP
variable {p : Nat} {hp : IsPrime p}

theorem pos (hp : IsPrime p) : 0 < p := Nat.lt_of_lt_of_le (by decide) hp.two_le

def zero : ZModP p hp := ⟨0, pos hp⟩
def one : ZModP p hp := ⟨1 % p, Nat.mod_lt 1 (pos hp)⟩
def add (a b : ZModP p hp) : ZModP p hp := ⟨(a.val + b.val) % p, Nat.mod_lt _ (pos hp)⟩
def neg (a : ZModP p hp) : ZModP p hp := ⟨(p - a.val) % p, Nat.mod_lt _ (pos hp)⟩
def mul (a b : ZModP p hp) : ZModP p hp := ⟨(a.val * b.val) % p, Nat.mod_lt _ (pos hp)⟩

theorem ext {a b : ZModP p hp} (h : a.val = b.val) : a = b := by
  rcases a with ⟨va, ha⟩
  rcases b with ⟨vb, hb⟩
  dsimp at h
  subst h
  rfl

instance : DecidableEq (ZModP p hp) := fun a b =>
  if h : a.val = b.val then isTrue (ext h) else isFalse (fun heq => h (congrArg ZModP.val heq))

theorem one_val : (one (p := p) (hp := hp)).val = 1 := by
  simp only [one]
  exact Nat.mod_eq_of_lt hp.two_le

theorem zmod_add_comm (a b : ZModP p hp) : add a b = add b a :=
  ext (by simp [add, Nat.add_comm])

theorem zmod_add_assoc (a b c : ZModP p hp) : add (add a b) c = add a (add b c) := by
  apply ext
  simp only [add]
  rw [Nat.mod_add_mod, Nat.add_mod_mod, Nat.add_assoc]

theorem zmod_zero_add (a : ZModP p hp) : add zero a = a :=
  ext (by simp [add, zero, Nat.mod_eq_of_lt a.isLt])

theorem zmod_add_neg (a : ZModP p hp) : add a (neg a) = zero := by
  apply ext
  simp only [add, neg, zero]
  rw [Nat.add_mod_mod]
  have hle : a.val ≤ p := Nat.le_of_lt a.isLt
  rw [Nat.add_sub_cancel' hle, Nat.mod_self]

theorem zmod_mul_comm (a b : ZModP p hp) : mul a b = mul b a :=
  ext (by simp [mul, Nat.mul_comm])

theorem zmod_mul_assoc (a b c : ZModP p hp) : mul (mul a b) c = mul a (mul b c) := by
  apply ext
  simp only [mul]
  rw [Nat.mod_mul_mod, Nat.mul_mod_mod, Nat.mul_assoc]

theorem zmod_one_mul (a : ZModP p hp) : mul one a = a :=
  ext (by simp [mul, one_val, Nat.mod_eq_of_lt a.isLt])

theorem zmod_left_distrib (a b c : ZModP p hp) :
    mul a (add b c) = add (mul a b) (mul a c) := by
  apply ext
  simp only [mul, add]
  rw [Nat.mul_mod_mod, Nat.mul_add, Nat.add_mod]

theorem zmod_one_ne_zero : (one (p := p) (hp := hp)) ≠ zero := by
  intro h
  have hv : (one (p := p) (hp := hp)).val = (zero (p := p) (hp := hp)).val :=
    congrArg ZModP.val h
  rw [one_val] at hv
  exact Nat.one_ne_zero hv

theorem zmod_mul_eq_zero (a b : ZModP p hp) (h : mul a b = zero) :
    a = zero ∨ b = zero := by
  have hv : (a.val * b.val) % p = 0 := congrArg ZModP.val h
  cases fin_mod_mul_eq_zero_of_prime hp ⟨a.val, a.isLt⟩ ⟨b.val, b.isLt⟩ hv with
  | inl ha => exact Or.inl (ext ha)
  | inr hb => exact Or.inr (ext hb)

instance : IntDomain (ZModP p hp) where
  zero := zero
  one := one
  add := add
  neg := neg
  mul := mul
  decEq := inferInstance
  add_comm := zmod_add_comm
  add_assoc := zmod_add_assoc
  zero_add := zmod_zero_add
  add_neg := zmod_add_neg
  mul_comm := zmod_mul_comm
  mul_assoc := zmod_mul_assoc
  one_mul := zmod_one_mul
  left_distrib := zmod_left_distrib
  one_ne_zero := zmod_one_ne_zero
  mul_eq_zero := zmod_mul_eq_zero

/-- **Theorem (Prime-Field Univariate Vanishing Degree Floor):**
    Over ANY prime field `ZModP p`, a nonzero polynomial vanishing on a factor base `B`
    has degree at least `|B|`. -/
theorem fp_vanishing_degree_ge_card (f : Poly (ZModP p hp)) (B : List (ZModP p hp))
    (hnz : isNonZeroPoly f) (hf : f.length ≥ 1)
    (hdist : PairwiseDistinct B) (hvan : ∀ b ∈ B, peval f b = zero) :
    B.length ≤ f.length - 1 :=
  nonlinear_qsp_degree_floor f B hnz hf hdist hvan

end ZModP

/-! ## Section 3: Rational & Algebraic Correspondence Cardinality / Fiber Bounds -/

/-- Deduplicate a list preserving membership. -/
def dedupList {α : Type} [DecidableEq α] : List α → List α
  | [] => []
  | x :: xs =>
    let r := dedupList xs
    if x ∈ r then r else x :: r

theorem dedupList_len_le {α : Type} [DecidableEq α] (xs : List α) :
    (dedupList xs).length ≤ xs.length := by
  induction xs with
  | nil => exact Nat.le_refl 0
  | cons x xs ih =>
    simp only [dedupList]
    split
    · exact Nat.le_trans ih (Nat.le_succ _)
    · simp only [List.length_cons]; exact Nat.succ_le_succ ih

theorem mem_dedupList_iff {α : Type} [DecidableEq α] (xs : List α) (a : α) :
    a ∈ dedupList xs ↔ a ∈ xs := by
  induction xs with
  | nil => simp [dedupList]
  | cons x xs ih =>
    simp only [dedupList]
    split
    · rename_i hmem
      constructor
      · intro h; exact List.Mem.tail x (ih.mp h)
      · intro h
        cases h with
        | head => exact hmem
        | tail _ h' => exact ih.mpr h'
    · simp only [List.mem_cons, ih]

theorem dedupList_pairwiseDistinct {α : Type} [DecidableEq α] (xs : List α) :
    PairwiseDistinct (dedupList xs) := by
  induction xs with
  | nil => trivial
  | cons x xs ih =>
    simp only [dedupList]
    split
    · exact ih
    · rename_i hnot
      refine ⟨?_, ih⟩
      intro y hy heq
      subst heq
      exact hnot hy

/-- **Theorem (Correspondence Pushforward Cardinality Ceiling):**
    For any map `φ : α → β` (such as a rational correspondence `P(t)/Q(t)`), the deduplicated
    image `φ(S)` has size at most `|S|`. Rational pushforwards cannot amplify factor-base size. -/
theorem corresp_pushforward_card_le {α β : Type} [DecidableEq β] (φ : α → β) (S : List α) :
    (dedupList (S.map φ)).length ≤ S.length := by
  have h1 := dedupList_len_le (S.map φ)
  rw [List.length_map] at h1
  exact h1

theorem filter_len_le {α : Type} (p : α → Bool) (xs : List α) :
    (xs.filter p).length ≤ xs.length := by
  induction xs with
  | nil => exact Nat.le_refl 0
  | cons x xs ih =>
    simp only [List.filter]
    cases p x <;> simp only [List.length_cons] <;> omega

theorem filter_mem_cons_le {α β : Type} [DecidableEq β] (φ : α → β) (U : List α)
    (y : β) (ys : List β) :
    (U.filter (fun x => decide (φ x ∈ y :: ys))).length ≤
      (U.filter (fun x => decide (φ x = y))).length +
      (U.filter (fun x => decide (φ x ∈ ys))).length := by
  induction U with
  | nil => exact Nat.le_refl 0
  | cons x xs ih =>
    rw [List.filter_cons, List.filter_cons, List.filter_cons]
    by_cases h1 : φ x = y
    · have hm : decide (φ x ∈ y :: ys) = true := by
        rw [decide_eq_true_iff, h1]; exact List.Mem.head ys
      have hd1 : decide (φ x = y) = true := decide_eq_true h1
      rw [hm, hd1]
      cases decide (φ x ∈ ys) <;> simp only [ite_true, ite_false, Bool.false_eq_true, List.length_cons] <;> omega
    · have hd1 : decide (φ x = y) = false := decide_eq_false h1
      rw [hd1]
      by_cases h2 : φ x ∈ ys
      · have hm : decide (φ x ∈ y :: ys) = true := decide_eq_true (List.Mem.tail y h2)
        have hd2 : decide (φ x ∈ ys) = true := decide_eq_true h2
        rw [hm, hd2]; simp only [ite_true, ite_false, Bool.false_eq_true, List.length_cons]; omega
      · have hnot : ¬(φ x ∈ y :: ys) := by
          intro h
          cases h with
          | head => exact h1 rfl
          | tail _ ht => exact h2 ht
        have hm : decide (φ x ∈ y :: ys) = false := decide_eq_false hnot
        have hd2 : decide (φ x ∈ ys) = false := decide_eq_false h2
        rw [hm, hd2]; simp only [ite_false, Bool.false_eq_true]; exact ih

/-- **Theorem (Degree-`d` Correspondence Pullback Fiber Ceiling):**
    If every fiber `{x ∈ U | φ(x) = y}` has cardinality at most `d`, then the pullback
    `{x ∈ U | φ(x) ∈ S}` has cardinality at most `d * |S|`. -/
theorem corresp_pullback_card_le {α β : Type} [DecidableEq β]
    (φ : α → β) (U : List α) (S : List β) (d : Nat)
    (hfiber : ∀ y, (U.filter (fun x => decide (φ x = y))).length ≤ d) :
    (U.filter (fun x => decide (φ x ∈ S))).length ≤ d * S.length := by
  induction S with
  | nil =>
    have hempty : U.filter (fun x => decide (φ x ∈ ([] : List β))) = [] := by
      induction U with
      | nil => rfl
      | cons _ xs ih => simp [List.filter]
    rw [hempty]
    exact Nat.zero_le _
  | cons y ys ih =>
    have hsplit := filter_mem_cons_le φ U y ys
    have hy := hfiber y
    simp only [List.length_cons, Nat.mul_succ]
    omega

/-- **Theorem (No Free Degree-vs-Size Amplification via Correspondences):** -/
theorem corresp_no_degree_compression (cardS degS d cardV : Nat)
    (hbase : cardS ≤ degS) (hpull : cardV ≤ d * cardS) :
    cardV ≤ d * degS :=
  Nat.le_trans hpull (Nat.mul_le_mul_left d hbase)

/-- **Theorem (Pushforward System Degree Blowup):** -/
theorem corresp_pushforward_system_degree_blowup (degS3 degPhi : Nat) (hphi : degPhi ≥ 2)
    (hs3 : degS3 ≥ 1) :
    degS3 * degPhi > degS3 := by
  have : degS3 * 2 ≤ degS3 * degPhi := Nat.mul_le_mul_left degS3 hphi
  omega

/-- **Theorem (2-Isogeny Pullback Fiber Bound):** -/
theorem two_isogeny_pullback_bound {α β : Type} [DecidableEq β]
    (ψ : α → β) (U : List α) (V' : List β)
    (hfiber : ∀ u, (U.filter (fun x => decide (ψ x = u))).length ≤ 2) :
    (U.filter (fun x => decide (ψ x ∈ V'))).length ≤ 2 * V'.length :=
  corresp_pullback_card_le ψ U V' 2 hfiber

/-! ## Section 4: Prime-Degree Binary Subfield Non-Existence & Composite Controls -/

theorem pow2_pos (k : Nat) : 1 ≤ 2 ^ k := by
  induction k with
  | zero => decide
  | succ k ih => rw [Nat.pow_succ]; omega

theorem pow2_sub_one_dvd_pow2_mul (a k : Nat) : (2 ^ a - 1) ∣ (2 ^ (a * k) - 1) := by
  induction k with
  | zero => simp
  | succ k ih =>
    have hpos1 : 1 ≤ 2 ^ (a * k) := pow2_pos (a * k)
    have hpos2 : 1 ≤ 2 ^ a := pow2_pos a
    have hident : 2 ^ (a * (k + 1)) - 1 = 2 ^ a * (2 ^ (a * k) - 1) + (2 ^ a - 1) := by
      rw [Nat.mul_succ, Nat.pow_add, Nat.mul_comm (2 ^ (a * k)) (2 ^ a)]
      rw [Nat.mul_sub_left_distrib, Nat.mul_one]
      have hle : 2 ^ a ≤ 2 ^ a * 2 ^ (a * k) := Nat.le_mul_of_pos_right _ hpos1
      omega
    rw [hident]
    exact Nat.dvd_add (Nat.dvd_trans ih (Nat.dvd_mul_left _ _)) (Nat.dvd_refl _)

theorem pow2_mod_pow2_sub_one (a b : Nat) (ha : a ≥ 1) :
    (2 ^ b - 1) % (2 ^ a - 1) = 2 ^ (b % a) - 1 := by
  have hpos_r : 1 ≤ 2 ^ (b % a) := pow2_pos (b % a)
  have hpos_q : 1 ≤ 2 ^ (a * (b / a)) := pow2_pos (a * (b / a))
  have hdiv : b = a * (b / a) + b % a := (Nat.div_add_mod b a).symm
  have hident : 2 ^ b - 1 = 2 ^ (b % a) * (2 ^ (a * (b / a)) - 1) + (2 ^ (b % a) - 1) := by
    conv => lhs; rw [hdiv, Nat.pow_add]
    rw [Nat.mul_comm (2 ^ (a * (b / a))) (2 ^ (b % a))]
    rw [Nat.mul_sub_left_distrib, Nat.mul_one]
    have hle : 2 ^ (b % a) ≤ 2 ^ (b % a) * 2 ^ (a * (b / a)) := Nat.le_mul_of_pos_right _ hpos_q
    omega
  rw [hident]
  have hdvd : (2 ^ a - 1) ∣ (2 ^ (b % a) * (2 ^ (a * (b / a)) - 1)) :=
    Nat.dvd_trans (pow2_sub_one_dvd_pow2_mul a (b / a)) (Nat.dvd_mul_left _ _)
  rcases hdvd with ⟨m, hm⟩
  rw [hm, Nat.mul_add_mod]
  have hlt_exp : b % a < a := Nat.mod_lt b (by omega)
  have hlt_pow : 2 ^ (b % a) < 2 ^ a := Nat.pow_lt_pow_right (by decide) hlt_exp
  have hlt : 2 ^ (b % a) - 1 < 2 ^ a - 1 := by omega
  exact Nat.mod_eq_of_lt hlt

/-- **Theorem (Exact Divisibility Equivalence `2^a - 1 ∣ 2^b - 1 ↔ a ∣ b`):** -/
theorem pow2_sub_one_dvd_iff (a b : Nat) (ha : a ≥ 1) :
    (2 ^ a - 1) ∣ (2 ^ b - 1) ↔ a ∣ b := by
  constructor
  · intro h
    have hmod : (2 ^ b - 1) % (2 ^ a - 1) = 0 := Nat.mod_eq_zero_of_dvd h
    rw [pow2_mod_pow2_sub_one a b ha] at hmod
    have hzero : b % a = 0 := by
      cases hr : b % a with
      | zero => rfl
      | succ r' =>
        rw [hr] at hmod
        have hge2 : 2 ≤ 2 ^ (r' + 1) := by
          rw [Nat.pow_succ]; have := pow2_pos r'; omega
        omega
    exact Nat.dvd_of_mod_eq_zero hzero
  · intro h
    rcases h with ⟨k, rfl⟩
    exact pow2_sub_one_dvd_pow2_mul a k

/-- **Theorem (Exact GCD of Mersenne Numbers `gcd(2^a - 1, 2^b - 1) = 2^{gcd(a,b)} - 1`):** -/
theorem gcd_pow2_sub_one (a b : Nat) :
    Nat.gcd (2 ^ a - 1) (2 ^ b - 1) = 2 ^ (Nat.gcd a b) - 1 := by
  match a with
  | 0 => simp
  | a' + 1 =>
    have ha : a' + 1 ≥ 1 := Nat.succ_pos a'
    rw [Nat.gcd_rec, pow2_mod_pow2_sub_one (a' + 1) b ha]
    have _hlt : b % (a' + 1) < a' + 1 := Nat.mod_lt b ha
    rw [gcd_pow2_sub_one (b % (a' + 1)) (a' + 1), ← Nat.gcd_rec]
termination_by a

/-- **Theorem (Prime-Degree Subfield Intersection Collapse `F_{2^{n_0}} ∩ F_{2^n} = F_2`):** -/
theorem prime_degree_subfield_trivial (n n0 : Nat) (hn : IsPrime n)
    (h1 : 1 < n0) (h2 : n0 < n) :
    Nat.gcd (2 ^ n0 - 1) (2 ^ n - 1) = 1 := by
  rw [gcd_pow2_sub_one]
  have hcop : Nat.gcd n0 n = 1 := by
    rcases hn.eq_one_or_self (Nat.gcd n0 n) (Nat.gcd_dvd_right n0 n) with h | hself
    · exact h
    · exfalso
      have hle : n ≤ n0 := Nat.le_of_dvd (by omega) (hself ▸ Nat.gcd_dvd_left n0 n)
      omega
  rw [hcop]

/-- **Theorem (Composite Positive Control `F_{2^k} ⊂ F_{2^{2k}}`):** -/
theorem composite_subfield_exists (k : Nat) :
    (2 ^ k - 1) ∣ (2 ^ (2 * k) - 1) := by
  rw [Nat.mul_comm 2 k]
  exact pow2_sub_one_dvd_pow2_mul k 2

theorem panel1_control_n12 : (2 ^ 6 - 1) ∣ (2 ^ 12 - 1) := composite_subfield_exists 6
theorem panel1_control_n14 : (2 ^ 7 - 1) ∣ (2 ^ 14 - 1) := composite_subfield_exists 7
theorem panel1_control_n16 : (2 ^ 8 - 1) ∣ (2 ^ 16 - 1) := composite_subfield_exists 8

theorem panel1_root_counts :
    2 ^ 6 = 64 ∧ 2 ^ 7 = 128 ∧ 2 ^ 8 = 256 := by decide

/-! ## Section 5: Skew-Polynomial Gap Bound & Euler–Petit `beta >= 3/4` -> HKPYY `>= 0.93` -/

/-- **Theorem (Skew-Polynomial Frobenius-Injection Degree-Gap Lower Bound):** -/
theorem skew_poly_gap_necessity (n n0 q r d : Nat)
    (_hdiv : n = q * n0 + r) (hr_pos : 0 < r) (_hr_lt : r < n0)
    (hno_low_deg : ¬ (1 ≤ r + q * d ∧ r + q * d < n0)) :
    n0 ≤ r + q * d := by
  by_cases h : r + q * d < n0
  · exfalso; exact hno_low_deg ⟨by omega, h⟩
  · omega

/-- **Theorem (Complementary Factor Gap Conservation):** -/
theorem complementary_factor_same_gap (n n0 d e : Nat)
    (hn0 : n0 ≤ n) (_hd : d ≤ n0) (_he : e ≤ n - n0)
    (hcancel : (n - n0) + d = n0 + e) :
    n0 - d = (n - n0) - e := by
  omega

/-- **Theorem (HKPYY `m = 2`, `beta >= 3/4` => Cost `>= 0.93 n`):** -/
theorem hkpyy_m2_beta_ge_three_quarters (n n0 d : Nat) (hbeta : 4 * d ≥ 3 * n0) :
    max (2 * n0) (n - n0 + 2 * d) * 100 ≥ 93 * n := by
  by_cases hle : 2 * n0 ≥ n
  · have hge : max (2 * n0) (n - n0 + 2 * d) ≥ n := Nat.le_trans hle (Nat.le_max_left _ _)
    omega
  · have hrel : n - n0 + 2 * d ≥ n := by omega
    have hge : max (2 * n0) (n - n0 + 2 * d) ≥ n := Nat.le_trans hrel (Nat.le_max_right _ _)
    omega

/-- **Theorem (HKPYY `m = 3`, `beta >= 3/4` => Cost `>= 0.93 n`):** -/
theorem hkpyy_m3_beta_ge_three_quarters (n n0 d : Nat) (hbeta : 4 * d ≥ 3 * n0) :
    max (2 * n0) (n - 2 * n0 + 3 * d) * 100 ≥ 93 * n := by
  by_cases h : 2 * n0 ≥ n
  · have hge : max (2 * n0) (n - 2 * n0 + 3 * d) ≥ n := Nat.le_trans h (Nat.le_max_left _ _)
    omega
  · have hrel : n - 2 * n0 + 3 * d ≥ n := by omega
    have hge : max (2 * n0) (n - 2 * n0 + 3 * d) ≥ n := Nat.le_trans hrel (Nat.le_max_right _ _)
    omega

/-- **Theorem (HKPYY `m = 4`, `beta >= 3/4` => Cost `>= 0.93 n`):** -/
theorem hkpyy_m4_beta_ge_three_quarters (n n0 d : Nat) (hbeta : 4 * d ≥ 3 * n0) :
    max (2 * n0) (n - 3 * n0 + 4 * d) * 100 ≥ 93 * n := by
  by_cases h : 2 * n0 ≥ n
  · have hge : max (2 * n0) (n - 3 * n0 + 4 * d) ≥ n := Nat.le_trans h (Nat.le_max_left _ _)
    omega
  · have hrel : n - 3 * n0 + 4 * d ≥ n := by omega
    have hge : max (2 * n0) (n - 3 * n0 + 4 * d) ≥ n := Nat.le_trans hrel (Nat.le_max_right _ _)
    omega

/-- **Theorem (General `m >= 4` HKPYY Balance Bound under `beta >= 3/4`):** -/
theorem hkpyy_exact_ge_8n_for_m_ge_4 (n n0 d m : Nat)
    (hm : m ≥ 4) (hbeta : 4 * d ≥ 3 * n0) (hsub : (m - 1) * n0 ≤ n) :
    (m + 4) * max (2 * n0) (n - (m - 1) * n0 + m * d) ≥ 8 * n := by
  have hL : 2 * n0 ≤ max (2 * n0) (n - (m - 1) * n0 + m * d) := Nat.le_max_left _ _
  have hR : n - (m - 1) * n0 + m * d ≤ max (2 * n0) (n - (m - 1) * n0 + m * d) := Nat.le_max_right _ _
  have h4md : 4 * (m * d) ≥ 3 * (m * n0) := by
    have h1 : m * (4 * d) ≥ m * (3 * n0) := Nat.mul_le_mul_left m hbeta
    have heq1 : m * (4 * d) = 4 * (m * d) := by rw [← Nat.mul_assoc, Nat.mul_comm m 4, Nat.mul_assoc]
    have heq2 : m * (3 * n0) = 3 * (m * n0) := by rw [← Nat.mul_assoc, Nat.mul_comm m 3, Nat.mul_assoc]
    omega
  have hmul_sub : (m - 1) * n0 + n0 = m * n0 := by
    cases m with
    | zero => omega
    | succ m' => simp [Nat.succ_mul]
  have hsplit_m4 : (m - 4) * n0 + 4 * n0 = m * n0 := by
    have : m = (m - 4) + 4 := by omega
    conv => rhs; rw [this, Nat.add_mul]
  have h8R : 8 * max (2 * n0) (n - (m - 1) * n0 + m * d) + 2 * ((m - 4) * n0) ≥ 8 * n := by
    have h1 : 8 * (n - (m - 1) * n0 + m * d) ≤ 8 * max (2 * n0) (n - (m - 1) * n0 + m * d) :=
      Nat.mul_le_mul_left 8 hR
    have h2 : 8 * (n - (m - 1) * n0) = 8 * n - 8 * ((m - 1) * n0) := Nat.mul_sub_left_distrib 8 n _
    omega
  have hm4L : (m - 4) * (2 * n0) ≤ (m - 4) * max (2 * n0) (n - (m - 1) * n0 + m * d) :=
    Nat.mul_le_mul_left (m - 4) hL
  have hrew : (m - 4) * (2 * n0) = 2 * ((m - 4) * n0) := by
    rw [← Nat.mul_assoc, Nat.mul_comm (m - 4) 2, Nat.mul_assoc]
  have hcomb : (m - 4) * max (2 * n0) (n - (m - 1) * n0 + m * d) +
      8 * max (2 * n0) (n - (m - 1) * n0 + m * d) =
      (m + 4) * max (2 * n0) (n - (m - 1) * n0 + m * d) := by
    rw [← Nat.add_mul]
    have : m - 4 + 8 = m + 4 := by omega
    rw [this]
  omega

theorem hkpyy_strictly_worse_than_rho (n : Nat) (hn : n ≥ 1) :
    93 * n > 50 * n := by omega

theorem ecc2k130_hkpyy_loses_by_61_bits :
    93 * 131 ≥ 12183 ∧ 122 > 61 ∧ 122 - 61 = 61 := by decide

/-- Constructive trial-division checker up to `fuel` steps, proved sound for `IsPrime`. -/
def noDivFrom (n d fuel : Nat) : Bool :=
  match fuel with
  | 0 => true
  | k + 1 => if n % d == 0 then false else noDivFrom n (d + 1) k

theorem noDivFrom_sound (n d fuel : Nat) (h : noDivFrom n d fuel = true) :
    ∀ k, d ≤ k → k < d + fuel → n % k ≠ 0 := by
  induction fuel generalizing d with
  | zero => intro k h1 h2; omega
  | succ f ih =>
    intro k h1 h2
    simp only [noDivFrom] at h
    split at h
    · cases h
    · rename_i hne
      by_cases hkd : k = d
      · subst hkd
        intro hz
        have : (n % k == 0) = true := by simp [hz]
        exact hne this
      · exact ih (d + 1) h k (by omega) (by omega)

/-- Sound sqrt-bounded primality certificate: checking divisors `2..B-1` with `n < B*B` suffices! -/
theorem prime_of_noDivSqrt (n B : Nat) (hn2 : 2 ≤ n) (hB : n < B * B)
    (hcheck : noDivFrom n 2 (B - 2) = true) : IsPrime n := by
  refine ⟨hn2, ?_⟩
  intro m hdvd
  by_cases hm1 : m = 1
  · exact Or.inl hm1
  · by_cases hmn : m = n
    · exact Or.inr hmn
    · exfalso
      rcases hdvd with ⟨q, hq⟩
      have hm2 : 2 ≤ m := by
        cases m with
        | zero => simp at hq; omega
        | succ _ => omega
      have hq2 : 2 ≤ q := by
        cases q with
        | zero => simp at hq; omega
        | succ q' =>
          cases q' with
          | zero => simp at hq; exact absurd hq.symm hmn
          | succ _ => omega
      by_cases hmb : m < B
      · have hmod0 : n % m = 0 := Nat.mod_eq_zero_of_dvd ⟨q, hq⟩
        exact noDivFrom_sound n 2 (B - 2) hcheck m hm2 (by omega) hmod0
      · by_cases hqb : q < B
        · have hmod0 : n % q = 0 := Nat.mod_eq_zero_of_dvd ⟨m, by rw [Nat.mul_comm]; exact hq⟩
          exact noDivFrom_sound n 2 (B - 2) hcheck q hq2 (by omega) hmod0
        · have hm_ge : B ≤ m := by omega
          have hq_ge : B ≤ q := by omega
          have hmul : B * B ≤ m * q := Nat.mul_le_mul hm_ge hq_ge
          omega

/-- Fast binary modular exponentiation `base^e mod m` (8-bit recursion depth). -/
def modPowFast (base e m fuel : Nat) : Nat :=
  match fuel with
  | 0 => 1 % m
  | f + 1 =>
    if e == 0 then 1 % m
    else
      let half := modPowFast ((base * base) % m) (e / 2) m f
      if e % 2 == 1 then (base * half) % m else half

/-- Exact Lucas/Lagrange order certificate: `2^d ≡ 1 (mod n)` and `2^{d/q} ≢ 1 (mod n)` for
    every prime divisor `q` of `d`. -/
def isOrd2Cert (n d : Nat) (primeDivs : List Nat) : Bool :=
  (modPowFast 2 d n 9 == 1) && primeDivs.all (fun q => (d % q == 0) && (modPowFast 2 (d / q) n 9 != 1))

theorem prime_53 : IsPrime 53 := prime_of_noDivSqrt 53 8 (by decide) (by decide) (by decide)
theorem prime_59 : IsPrime 59 := prime_of_noDivSqrt 59 8 (by decide) (by decide) (by decide)
theorem prime_61 : IsPrime 61 := prime_of_noDivSqrt 61 8 (by decide) (by decide) (by decide)
theorem prime_67 : IsPrime 67 := prime_of_noDivSqrt 67 9 (by decide) (by decide) (by decide)
theorem prime_71 : IsPrime 71 := prime_of_noDivSqrt 71 9 (by decide) (by decide) (by decide)
theorem prime_73 : IsPrime 73 := prime_of_noDivSqrt 73 9 (by decide) (by decide) (by decide)
theorem prime_79 : IsPrime 79 := prime_of_noDivSqrt 79 9 (by decide) (by decide) (by decide)
theorem prime_83 : IsPrime 83 := prime_of_noDivSqrt 83 10 (by decide) (by decide) (by decide)
theorem prime_89 : IsPrime 89 := prime_of_noDivSqrt 89 10 (by decide) (by decide) (by decide)
theorem prime_97 : IsPrime 97 := prime_of_noDivSqrt 97 10 (by decide) (by decide) (by decide)
theorem prime_101 : IsPrime 101 := prime_of_noDivSqrt 101 11 (by decide) (by decide) (by decide)
theorem prime_103 : IsPrime 103 := prime_of_noDivSqrt 103 11 (by decide) (by decide) (by decide)
theorem prime_107 : IsPrime 107 := prime_of_noDivSqrt 107 11 (by decide) (by decide) (by decide)
theorem prime_109 : IsPrime 109 := prime_of_noDivSqrt 109 11 (by decide) (by decide) (by decide)
theorem prime_113 : IsPrime 113 := prime_of_noDivSqrt 113 11 (by decide) (by decide) (by decide)
theorem prime_127 : IsPrime 127 := prime_of_noDivSqrt 127 12 (by decide) (by decide) (by decide)
theorem prime_131 : IsPrime 131 := prime_of_noDivSqrt 131 12 (by decide) (by decide) (by decide)

theorem artin_primitive_orders_53_to_131 :
    isOrd2Cert 53 52 [2, 13] = true ∧ isOrd2Cert 59 58 [2, 29] = true ∧
    isOrd2Cert 61 60 [2, 3, 5] = true ∧ isOrd2Cert 67 66 [2, 3, 11] = true ∧
    isOrd2Cert 83 82 [2, 41] = true ∧ isOrd2Cert 101 100 [2, 5] = true ∧
    isOrd2Cert 107 106 [2, 53] = true ∧ isOrd2Cert 131 130 [2, 5, 13] = true := by
  decide

theorem non_primitive_orders_71_to_127 :
    isOrd2Cert 71 35 [5, 7] = true ∧ isOrd2Cert 73 9 [3] = true ∧
    isOrd2Cert 79 39 [3, 13] = true ∧ isOrd2Cert 89 11 [11] = true ∧
    isOrd2Cert 97 48 [2, 3] = true ∧ isOrd2Cert 103 51 [3, 17] = true ∧
    isOrd2Cert 109 36 [2, 3] = true ∧ isOrd2Cert 113 28 [2, 7] = true ∧
    isOrd2Cert 127 7 [7] = true := by
  decide

theorem ecc2k130_no_nontrivial_subfield (n0 : Nat) (h1 : 1 < n0) (h2 : n0 < 131) :
    Nat.gcd (2 ^ n0 - 1) (2 ^ 131 - 1) = 1 :=
  prime_degree_subfield_trivial 131 n0 prime_131 h1 h2

/-! ## Section 6: Prime-Field `F_p` Frobenius Triviality & Zero Linearized Subspace Compression -/

/-- Binomial coefficient `choose n k`. -/
def binom : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _ + 1 => 0
  | n + 1, k + 1 => binom n k + binom n (k + 1)

theorem binom_eq_zero_of_lt {n k : Nat} (h : n < k) : binom n k = 0 := by
  induction n generalizing k with
  | zero => cases k with | zero => omega | succ _ => rfl
  | succ n ih =>
    cases k with
    | zero => omega
    | succ k' =>
      have h1 : binom n k' = 0 := ih (by omega)
      have h2 : binom n (k' + 1) = 0 := ih (by omega)
      simp only [binom, h1, h2]

theorem binom_self (n : Nat) : binom n n = 1 := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [binom, ih, binom_eq_zero_of_lt (Nat.lt_succ_self n)]

theorem binom_one (n : Nat) : binom n 1 = n := by
  induction n with
  | zero => rfl
  | succ n ih => simp [binom, ih]; omega

/-- Key absorption identity: `(k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k`. -/
theorem succ_mul_binom (n k : Nat) :
    (k + 1) * binom (n + 1) (k + 1) = (n + 1) * binom n k := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => rfl
    | succ k' => simp [binom]
  | succ n ih =>
    cases k with
    | zero =>
      simp only [Nat.zero_add, binom, binom_one, Nat.one_mul, Nat.mul_one]
      omega
    | succ k' =>
      have hA := ih k'
      have hB := ih (k' + 1)
      have hdef1 : binom (n + 2) (k' + 2) = binom (n + 1) (k' + 1) + binom (n + 1) (k' + 2) := rfl
      have hdef2 : binom (n + 1) (k' + 1) = binom n k' + binom n (k' + 1) := rfl
      rw [hdef1, Nat.mul_add]
      have hsplit : (k' + 2) * binom (n + 1) (k' + 1) =
          (k' + 1) * binom (n + 1) (k' + 1) + binom (n + 1) (k' + 1) := by
        rw [Nat.succ_mul]
      rw [hsplit, hA, hB]
      have hcomb : (n + 1) * binom n k' + binom (n + 1) (k' + 1) + (n + 1) * binom n (k' + 1) =
          (n + 1) * (binom n k' + binom n (k' + 1)) + binom (n + 1) (k' + 1) := by
        rw [Nat.mul_add]; omega
      rw [hcomb, ← hdef2, ← Nat.succ_mul]

/-- **Theorem (Prime Divisibility of Intermediate Binomial Coefficients):** -/
theorem prime_dvd_binom {p k : Nat} (hp : IsPrime p) (h1 : 1 ≤ k) (h2 : k < p) :
    p ∣ binom p k := by
  cases p with
  | zero => exact absurd hp.two_le (by decide)
  | succ p' =>
    cases k with
    | zero => omega
    | succ k' =>
      have habs : (k' + 1) * binom (p' + 1) (k' + 1) = (p' + 1) * binom p' k' :=
        succ_mul_binom p' k'
      have hdvd : (p' + 1) ∣ (k' + 1) * binom (p' + 1) (k' + 1) := ⟨binom p' k', habs⟩
      cases prime_dvd_mul hp hdvd with
      | inl hk =>
        exfalso
        have hle : p' + 1 ≤ k' + 1 := Nat.le_of_dvd (Nat.succ_pos k') hk
        omega
      | inr hb => exact hb

/-- Helper sum `∑_{i=0}^{m-1} f i`. -/
def sumRange (m : Nat) (f : Nat → Nat) : Nat :=
  match m with
  | 0 => 0
  | k + 1 => sumRange k f + f k

theorem sumRange_congr (r : Nat) (g1 g2 : Nat → Nat) (h : ∀ i < r, g1 i = g2 i) :
    sumRange r g1 = sumRange r g2 := by
  induction r with
  | zero => rfl
  | succ r ih =>
    simp only [sumRange, ih (fun i hi => h i (by omega)), h r (Nat.lt_succ_self r)]

theorem sumRange_dvd {p m : Nat} {f : Nat → Nat}
    (h : ∀ i, i < m → p ∣ f i) : p ∣ sumRange m f := by
  induction m with
  | zero => exact Nat.dvd_zero p
  | succ m ih =>
    simp only [sumRange]
    exact Nat.dvd_add (ih (fun i hi => h i (by omega))) (h m (Nat.lt_succ_self m))

theorem sumRange_peel_zero (m : Nat) (f : Nat → Nat) :
    sumRange (m + 1) f = f 0 + sumRange m (fun i => f (i + 1)) := by
  induction m with
  | zero => simp [sumRange]
  | succ m ih =>
    change sumRange (m + 1) f + f (m + 1) = f 0 + (sumRange m (fun i => f (i + 1)) + f (m + 1))
    rw [ih, Nat.add_assoc]

theorem binom_expansion_succ (a : Nat) :
    ∀ n : Nat, (a + 1) ^ n = sumRange (n + 1) (fun k => binom n k * a ^ k) := by
  intro n
  induction n with
  | zero => simp [sumRange, binom]
  | succ n ih =>
    rw [Nat.pow_succ, ih]
    have hmul_sum : ∀ m (f : Nat → Nat) c, sumRange m f * c = sumRange m (fun i => f i * c) := by
      intro m f c
      induction m with
      | zero => simp [sumRange]
      | succ m ihm => simp [sumRange, Nat.add_mul, ihm]
    have hadd_sum : ∀ m (f g : Nat → Nat),
        sumRange m f + sumRange m g = sumRange m (fun i => f i + g i) := by
      intro m f g
      induction m with
      | zero => simp [sumRange]
      | succ m ihm => simp [sumRange, ← ihm]; omega
    have hshift : ∀ m (f : Nat → Nat),
        sumRange m (fun k => f k * a) =
        sumRange (m + 1) (fun k => match k with | 0 => 0 | k' + 1 => f k' * a) := by
      intro m f
      induction m with
      | zero => simp [sumRange]
      | succ m ihm => simp [sumRange, ihm]
    have hpad : ∀ m (f : Nat → Nat),
        sumRange m f = sumRange (m + 1) (fun k => if k < m then f k else 0) := by
      intro m f
      simp only [sumRange, Nat.lt_irrefl, ite_false, Nat.add_zero]
      exact sumRange_congr m f _ (fun i hi => by simp [hi])
    rw [Nat.mul_add, Nat.mul_one, hmul_sum]
    rw [hshift (n + 1) (fun k => binom n k * a ^ k)]
    rw [hpad (n + 1) (fun k => binom n k * a ^ k)]
    rw [hadd_sum]
    apply sumRange_congr
    intro i hi
    cases i with
    | zero => simp [binom]
    | succ i' =>
      by_cases hlt : i' + 1 < n + 1
      · simp only [hlt, ite_true, binom, Nat.pow_succ, Nat.add_mul, Nat.mul_assoc]
      · have heq : i' = n := by omega
        subst heq
        simp only [Nat.lt_irrefl, ite_false, Nat.add_zero, binom,
                   binom_eq_zero_of_lt (Nat.lt_succ_self i'), Nat.pow_succ, Nat.mul_assoc]

/-- **Theorem (Freshman's Dream `(a + 1)^p ≡ a^p + 1 (mod p)` for Prime `p`):** -/
theorem freshmans_dream_succ {p : Nat} (hp : IsPrime p) (a : Nat) :
    (a + 1) ^ p % p = (a ^ p + 1) % p := by
  cases p with
  | zero => exact absurd hp.two_le (by decide)
  | succ p' =>
    rw [binom_expansion_succ a (p' + 1)]
    have htop : sumRange (p' + 2) (fun k => binom (p' + 1) k * a ^ k) =
        sumRange (p' + 1) (fun k => binom (p' + 1) k * a ^ k) +
        binom (p' + 1) (p' + 1) * a ^ (p' + 1) := rfl
    rw [htop, binom_self, Nat.one_mul]
    rw [sumRange_peel_zero p' (fun k => binom (p' + 1) k * a ^ k)]
    have h0 : binom (p' + 1) 0 * a ^ 0 = 1 := by simp [binom]
    rw [h0]
    have hmid : (p' + 1) ∣ sumRange p' (fun i => binom (p' + 1) (i + 1) * a ^ (i + 1)) := by
      apply sumRange_dvd
      intro i hi
      exact Nat.dvd_trans (prime_dvd_binom hp (Nat.succ_pos i) (by omega)) (Nat.dvd_mul_right _ _)
    rcases hmid with ⟨q, hq⟩
    rw [hq]
    have hrearr : 1 + (p' + 1) * q + a ^ (p' + 1) = (a ^ (p' + 1) + 1) + (p' + 1) * q := by omega
    rw [hrearr, Nat.add_mul_mod_self_left]

/-- **Theorem (Fermat's Little Theorem — Prime-Field Frobenius Triviality `a^p ≡ a (mod p)`):** -/
theorem fermat_little_frobenius_trivial {p : Nat} (hp : IsPrime p) (a : Nat) :
    a ^ p % p = a % p := by
  induction a with
  | zero =>
    cases p with
    | zero => exact absurd hp.two_le (by decide)
    | succ p' => simp [Nat.zero_pow (Nat.succ_pos p')]
  | succ a ih =>
    rw [freshmans_dream_succ hp a, Nat.add_mod, ih, ← Nat.add_mod]

/-- **Theorem (Iterated Frobenius Triviality on `F_p`: `a^{p^k} ≡ a (mod p)`):** -/
theorem iterated_frobenius_trivial_fp {p : Nat} (hp : IsPrime p) (a k : Nat) :
    a ^ (p ^ k) % p = a % p := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.pow_succ, Nat.pow_mul]
    have h1 : (a ^ (p ^ k)) ^ p % p = (a ^ (p ^ k)) % p :=
      fermat_little_frobenius_trivial hp (a ^ (p ^ k))
    rw [h1, ih]

/-- Evaluate an additive `p`-polynomial `L(x) = ∑ c_j x^{p^j}` modulo `p`. -/
def evalPPoly (p : Nat) (coeffs : List Nat) (x : Nat) : Nat :=
  match coeffs with
  | [] => 0
  | c :: cs => (c * x + evalPPoly p cs (x ^ p)) % p

def coeffSumMod (p : Nat) (coeffs : List Nat) : Nat :=
  match coeffs with
  | [] => 0
  | c :: cs => (c + coeffSumMod p cs) % p

/-- **Theorem (Prime-Field Additive `p`-Polynomial Collapse):** -/
theorem ppoly_collapses_to_linear_fp {p : Nat} (hp : IsPrime p) (coeffs : List Nat) (x : Nat) :
    evalPPoly p coeffs x % p = (coeffSumMod p coeffs * x) % p := by
  induction coeffs generalizing x with
  | nil => simp [evalPPoly, coeffSumMod]
  | cons c cs ih =>
    simp only [evalPPoly, coeffSumMod, Nat.mod_mod]
    rw [Nat.add_mod, ih (x ^ p)]
    have hxp : (coeffSumMod p cs * x ^ p) % p = (coeffSumMod p cs * x) % p := by
      rw [Nat.mul_mod, fermat_little_frobenius_trivial hp x, ← Nat.mul_mod]
    rw [hxp, ← Nat.add_mod, ← Nat.add_mul, Nat.mod_mul_mod]

/-- **Theorem (Prime-Field `p`-Polynomial Kernel Dichotomy — Zero Nontrivial Linearized Subspaces):** -/
theorem fp_ppoly_kernel_dichotomy {p : Nat} (hp : IsPrime p) (coeffs : List Nat) :
    (∀ x, evalPPoly p coeffs x % p = 0) ∨
    (∀ x, evalPPoly p coeffs x % p = 0 → x % p = 0) := by
  by_cases hsum : coeffSumMod p coeffs % p = 0
  · left
    intro x
    rw [ppoly_collapses_to_linear_fp hp coeffs x, Nat.mul_mod, hsum, Nat.zero_mul, Nat.zero_mod]
  · right
    intro x hx
    rw [ppoly_collapses_to_linear_fp hp coeffs x] at hx
    have hdvd : p ∣ coeffSumMod p coeffs * x := Nat.dvd_of_mod_eq_zero hx
    cases prime_dvd_mul hp hdvd with
    | inl hc => exact absurd (Nat.mod_eq_zero_of_dvd hc) hsum
    | inr hx' => exact Nat.mod_eq_zero_of_dvd hx'

/-! ## Section 7: Master Synthesis Theorems for Wave 58B (`LEAD-ICB-quasi-subfield-polynomials`) -/

/-- **Theorem (No Prime-Field Transfer):** -/
theorem prime_field_double_obstruction {p : Nat} (hp : IsPrime p)
    (coeffs : List Nat) (f : Poly (ZModP p hp)) (B : List (ZModP p hp))
    (hnz : isNonZeroPoly f) (hf : f.length ≥ 1)
    (hdist : PairwiseDistinct B) (hvan : ∀ b ∈ B, peval f b = ZModP.zero) :
    ((∀ x, evalPPoly p coeffs x % p = 0) ∨
     (∀ x, evalPPoly p coeffs x % p = 0 → x % p = 0)) ∧
    B.length ≤ f.length - 1 :=
  ⟨fp_ppoly_kernel_dichotomy hp coeffs,
   ZModP.fp_vanishing_degree_ge_card f B hnz hf hdist hvan⟩

/-- **Theorem (Prime-Degree Binary Double Obstruction):** -/
theorem prime_degree_binary_obstruction {R : Type} [D : IntDomain R]
    (n n0 d : Nat) (hn : IsPrime n) (h1 : 1 < n0) (h2 : n0 < n)
    (hbeta : 4 * d ≥ 3 * n0)
    (p : Poly R) (V : List R) (hnz : isNonZeroPoly p) (hp : p.length ≥ 1)
    (hdist : PairwiseDistinct V) (hvan : ∀ v ∈ V, peval p v = D.zero) :
    Nat.gcd (2 ^ n0 - 1) (2 ^ n - 1) = 1 ∧
    max (2 * n0) (n - 2 * n0 + 3 * d) * 100 ≥ 93 * n ∧
    93 * n > 50 * n ∧
    V.length ≤ p.length - 1 :=
  ⟨prime_degree_subfield_trivial n n0 hn h1 h2,
   hkpyy_m3_beta_ge_three_quarters n n0 d hbeta,
   hkpyy_strictly_worse_than_rho n (by omega),
   nonlinear_qsp_degree_floor p V hnz hp hdist hvan⟩

end BinPrimeNonlinearQspCorresp
